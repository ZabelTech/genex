"""Runtime config + read-only SQLite access. Every source is OPTIONAL — a missing
file raises NotFound at the accessor, which tools convert to a structured error.

Paths are resolved **per call** (lazily), so a new upload (GENOME_DB) or a changed
env var is picked up without restarting the process."""

from __future__ import annotations

import asyncio
import hashlib
import os
import sqlite3
import threading
from collections.abc import AsyncIterator, Callable, Iterator, Mapping
from contextlib import asynccontextmanager, closing, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse

from . import artifacts, publication
from .publication import require_genome_schema as require_genome_schema
from .publication import upload_publication as upload_publication
from .errors import GenoscopeError, NotFound, ReconnectRequired

SCRIPT_DIR = Path(__file__).resolve().parent.parent  # repo root (mcp_server/ lives under it)
ACMG_PATH = os.path.join(os.path.dirname(__file__), "acmg_sf.json")
PGX_PANEL_PATH = os.path.join(os.path.dirname(__file__), "pgx_panel.json")


def upload_published_ns(path: Path) -> int | None:
    stamp = upload_publication(path)
    return stamp if isinstance(stamp, int) else None


def resolve_selection() -> publication.Selection:
    """Fresh snapshot, independent of any current request."""
    if path := os.environ.get("GENOME_DB"):
        return publication.direct(path)
    return publication.resolve(SCRIPT_DIR / "uploads", timeout=publication.READ_TIMEOUT)


_inputs_resolver = ContextVar[Callable[[], "SessionInputs"] | None](
    "genome_inputs", default=None)


def current_inputs() -> SessionInputs:
    """One view of the selection, its corpus and its full-text manifest."""
    return (_inputs_resolver.get() or SessionInputs.capture)()


def current_selection() -> publication.Selection:
    """Use a request pin, even if a different upload is now active."""
    if resolver := _inputs_resolver.get():
        return resolver().selected
    return resolve_selection()


@contextmanager
def genome_scope(selection: publication.Selection | None = None, *,
                 inputs: SessionInputs | None = None) -> Iterator[None]:
    """Resolve once, even across nested calls and concurrent to_thread readers."""
    parent = _inputs_resolver.get() or SessionInputs.capture
    lock = threading.Lock()

    def once() -> SessionInputs:
        nonlocal inputs
        with lock:
            if inputs is None:
                inputs = SessionInputs.capture(selection) if selection else parent()
            return inputs

    token = _inputs_resolver.set(once)
    try:
        yield
    finally:
        _inputs_resolver.reset(token)


def genome_db_path() -> str | None:
    """Return the path for builders. Serving a direct database also checks its build."""
    return current_selection().path


def genome_demographics() -> dict:
    """Read optional name, sex and age from the selected genome, best effort."""
    try:
        with closing(connect_ro("genome")) as c:
            rows = dict(c.execute(
                "SELECT key,value FROM meta WHERE key IN "
                "('subject_name','subject_sex','subject_age')"))
    except (GenoscopeError, sqlite3.Error):
        return {}
    out = {}
    for key, label in (("subject_name", "name"), ("subject_sex", "sex"),
                       ("subject_age", "age")):
        if rows.get(key):
            out[label] = rows[key]
    return out


def annotation_reference_paths() -> tuple[Path, Path]:
    """The GRCh37/chr FASTA and normalized dbSNP cache deployed together."""
    reference = (SCRIPT_DIR / "ref").resolve()
    return reference / "GRCh37_chr.fa.gz", reference / "dbsnp_GRCh37_chr.vcf.gz"


def allele_freq_sites_path() -> str:
    """The prepared 1000 Genomes sites file build_allele_freq.py reads (prepared once by
    setup.sh): $ALLELE_FREQ_SITES, else ref/1000G_phase3_sites_GRCh37_chr.vcf.gz."""
    return os.environ.get("ALLELE_FREQ_SITES") or str(
        SCRIPT_DIR / "ref" / "1000G_phase3_sites_GRCh37_chr.vcf.gz")


def snpedia_db_path() -> str:
    return os.environ.get("SNPEDIA_DB") or str(SCRIPT_DIR / "data" / "snpedia.db")


def prs_db_path() -> str:
    """The PRS source the polygenic_scores tool reads ([[prs-scoring]]) — published PGS
    Catalog weights + topics + reference distributions, built by build_prs_models.py /
    build_prs_distributions.py. $PRS_DB, else data/prs.db. Optional (NotFound when absent)."""
    return os.environ.get("PRS_DB") or str(SCRIPT_DIR / "data" / "prs.db")


def prs_performance_db_path() -> str:
    """PGS Catalog performance metadata (published evaluations per score), built by
    build_prs_performance.py into its own small file so prs.db (and every genome's
    catalog_sig-stamped precompute) is untouched. $PRS_PERF_DB, else
    data/prs_performance.db. Optional: when absent `validation` is null."""
    return os.environ.get("PRS_PERF_DB") or str(SCRIPT_DIR / "data" / "prs_performance.db")


def clinvar_db_path() -> str:
    """The ClinVar P/LP catalog clinical_variants reads (built by build_clinvar.py).
    $CLINVAR_DB, else data/clinvar.db. Optional (NotFound when absent)."""
    return os.environ.get("CLINVAR_DB") or str(SCRIPT_DIR / "data" / "clinvar.db")


def finer_ancestry_db_path() -> str:
    """The finer-ancestry reference panel lineage()'s finer_ancestry section reads (built by
    build_finer_ancestry.py). $FINER_ANCESTRY_DB, else data/finer_ancestry.db. Optional
    (section reports unavailable when absent)."""
    return os.environ.get("FINER_ANCESTRY_DB") or str(SCRIPT_DIR / "data" / "finer_ancestry.db")


def gwas_db_path() -> str:
    """The GWAS Catalog replicated-association mirror `discover` reads (built by
    build_gwas.py). $GWAS_DB, else data/gwas.db. Optional (NotFound when absent): without
    it SNPedia insights simply carry no GWAS statement."""
    return os.environ.get("GWAS_DB") or str(SCRIPT_DIR / "data" / "gwas.db")


def catalog_sig(path: str) -> str:
    """Detect in-place writes within a second and same-size file replacements.

    Replacing a catalog can preserve its mtime. The file identity distinguishes
    such swaps. The timestamps also catch updates within the same inode.
    """
    st = os.stat(path)
    return f"{st.st_dev}:{st.st_ino}:{st.st_size}:{st.st_mtime_ns}:{st.st_ctime_ns}"


@dataclass(frozen=True)
class CatalogText:
    """One opened edition of a small bundled JSON reference."""
    text: str
    error: str | None
    digest: str

    @classmethod
    def read(cls, path: str) -> CatalogText:
        try:
            raw = Path(path).read_bytes()
            return cls(raw.decode("utf-8"), None, hashlib.blake2s(raw).hexdigest())
        except (OSError, UnicodeDecodeError) as exc:
            return cls("", type(exc).__name__, "")


_documents = ContextVar[Mapping[str, CatalogText] | None]("catalog_documents", default=None)


def catalog_text(path: str) -> CatalogText:
    documents = _documents.get()
    if documents and path in documents:
        return documents[path]
    return CatalogText.read(path)


@contextmanager
def document_scope(documents: Mapping[str, CatalogText]) -> Iterator[None]:
    token = _documents.set(documents)
    try:
        yield
    finally:
        _documents.reset(token)


@dataclass(frozen=True)
class _Source:
    path: Path | None
    local: bool
    identity: tuple[int, int, int] | None
    wrong_job: bool = False
    upload: tuple[Path, str] | None = None

    @staticmethod
    def identify(path: Path | None) -> tuple[int, int, int] | None:
        if path is not None:
            try:
                info = path.stat()
                return info.st_dev, info.st_ino, info.st_ctime_ns
            except OSError:
                pass
        return None

    def permitted(self) -> bool:
        if self.upload is None:
            return True
        job, stage = self.upload
        return self.identity is not None and artifacts.available(artifacts.read(job), stage)

    def check(self) -> None:
        if self.wrong_job or self.identify(self.path) != self.identity:
            raise ReconnectRequired()


def _source(selected: publication.Selection, env: str, sibling: str,
            default: Path | None = None) -> _Source:
    directory = Path(selected.path).parent if selected.path else None
    local = directory / sibling if directory else None
    path: Path | None
    if override := os.getenv(env):
        path = Path(override)
    elif default and default.is_file():
        path = default
    else:
        path = local
    if path is None:
        # Even a session initialized with no genome must not acquire its first
        # job's corpus or manifest on a subsequent request.
        return _Source(default, True, None)
    try:
        resolved = path.resolve()
        uploads = (SCRIPT_DIR / "uploads").resolve()
        in_uploads = (resolved.is_relative_to(uploads)
                      or path.absolute().is_relative_to((SCRIPT_DIR / "uploads").absolute()))
        same_job = bool(directory and directory.resolve().parent == uploads
                        and resolved.is_relative_to(directory.resolve()))
        is_local = in_uploads or bool(local and resolved == local.resolve())
        if in_uploads and same_job and directory and local:
            # Even explicit overrides within this upload need proof. Never
            # accept a scratch file or redirect a sibling through a symlink.
            if resolved != directory.resolve() / sibling:
                return _Source(None, True, None)
            stage = "metadata" if env == "PUBMED_DB" else "fulltext"
            return _Source(local, True, _Source.identify(local), upload=(directory, stage))
        return _Source(path, is_local, _Source.identify(path), in_uploads and not same_job)
    except (OSError, RuntimeError):
        return _Source(path, True, None, wrong_job=True)


@dataclass(frozen=True)
class SessionInputs:
    selected: publication.Selection
    corpus: _Source
    manifest: _Source

    @classmethod
    def capture(cls, selected: publication.Selection | None = None) -> SessionInputs:
        selected = selected or resolve_selection()
        corpus = _source(selected, "PUBMED_DB", "pubmed.sqlite", SCRIPT_DIR / "data/pubmed.sqlite")
        manifest = _source(selected, "FULLTEXT_MANIFEST", "fulltext/manifest.sqlite")
        return cls(selected, corpus, manifest)

    def genome_bound(self, name: str, arguments: Mapping[str, object]) -> bool:
        if name == "genome://prs/topics":
            return False
        if name == "list_vocabulary":
            return arguments.get("kind") == "mesh" and self.corpus.local
        if name == "genome://mesh":
            return self.corpus.local
        if name == "search_literature":
            return self.corpus.local or (arguments.get("pmid") is None and self.manifest.local)
        return True


@dataclass
class GenomeSession:
    inputs: SessionInputs | None = None

    def initialize(self) -> None:
        # A second initialize on the same connection cannot rebind it.
        if self.inputs is None:
            self.inputs = SessionInputs.capture()


@dataclass
class _Read:
    """One validated, in-flight request. Nested tools share this object."""
    inputs: SessionInputs
    checked: bool = False
    used: dict[_Source, bool] = field(default_factory=dict)

    def begin(self, name: str, arguments: Mapping[str, object]) -> None:
        if not self.checked and self.inputs.genome_bound(name, arguments):
            fresh = resolve_selection()
            if fresh.generation != self.inputs.selected.generation:
                raise ReconnectRequired()
            if fresh.state == "busy":
                fresh.connect()  # transient, the session can retry
            if fresh != self.inputs.selected:
                raise ReconnectRequired()
            if fresh.state not in ("active", "direct"):
                fresh.connect()  # preserve empty, migration and unavailable errors
            self.checked = True

    def finish(self) -> None:
        # Optional feature probes can catch GenoscopeError. Never allow one
        # to turn a disappeared input into a seemingly successful partial read.
        if self.checked:
            self.inputs.selected.connect().close()
        for source, permitted in self.used.items():
            source.check()
            if source.permitted() != permitted:
                raise ReconnectRequired()


_session = ContextVar[GenomeSession | None]("genome_session", default=None)
_read = ContextVar[_Read | None]("genome_read", default=None)


@contextmanager
def session_scope() -> Iterator[GenomeSession]:
    session = GenomeSession()
    token = _session.set(session)
    try:
        yield session
    finally:
        session.inputs = None
        _session.reset(token)


@asynccontextmanager
async def request_scope(name: str, arguments: Mapping[str, object]) -> AsyncIterator[None]:
    session = _session.get()
    if session is None:
        # Direct Python and offline builder callers have no transport session.
        with genome_scope():
            yield
        return
    if session.inputs is None:
        raise ReconnectRequired()
    outer = _read.get()
    read = outer or _Read(session.inputs)
    await asyncio.to_thread(read.begin, name, arguments)
    token = _read.set(read)
    try:
        with genome_scope(inputs=read.inputs):
            yield
            if outer is None:
                await asyncio.to_thread(read.finish)
    finally:
        _read.reset(token)


def _source_path(source: _Source) -> str | None:
    # Defer proof lookup until a tool actually uses this upload's literature.
    permitted = source.permitted()
    if read := _read.get():
        if read.used.setdefault(source, permitted) != permitted:
            raise ReconnectRequired()
    source.check()
    return str(source.path) if source.path and permitted else None


def pubmed_db_path() -> str:
    """Explicit override, shared mirror, then the pinned upload's corpus."""
    return _source_path(current_inputs().corpus) or ""


def manifest_db_path() -> str | None:
    """The full-text manifest is selected independently from the corpus."""
    return _source_path(current_inputs().manifest)


def liftover_chain_path() -> str:
    """UCSC GRCh38->GRCh37 chain for query_variant's build= path (mcp.spec.md §8).
    Optional — only read when a GRCh38 coordinate is queried."""
    return (os.environ.get("LIFTOVER_CHAIN")
            or str(SCRIPT_DIR / "ref" / "hg38ToHg19.over.chain.gz"))


# ─── OAuth / auth gate (public-mcp-auth.spec.md) ────────────────────────────
_FALSEY = {"0", "false", "no", "off"}


def require_auth() -> bool:
    """Whether the HTTP MCP surface requires OAuth (public-mcp-auth.spec.md §2).

    **Fail-closed: default True.** Required unless $GENOSCOPE_REQUIRE_AUTH is set to an
    explicit falsey value (`0`/`false`/`no`/`off`); unset or empty -> required. The
    bypass is the deliberate, named opt-out for the local single-user context — the
    secure mode needs no configuration. No source-IP/peer reasoning anywhere, so there
    is no spoofable signal in this decision."""
    v = os.environ.get("GENOSCOPE_REQUIRE_AUTH")
    return True if v is None else v.strip().lower() not in _FALSEY


def oauth_issuer() -> str | None:
    """The OAuth authorization server issuer URL — advertised in the protected-resource
    metadata and checked as the JWT `iss`. When the AS is self-hosted ([[self-hosted-
    oauth-as]]) this is our own public base URL. $GENOSCOPE_OAUTH_ISSUER."""
    return os.environ.get("GENOSCOPE_OAUTH_ISSUER")


def oauth_jwks_url() -> str | None:
    """The IdP JWKS endpoint the token signatures are verified against.
    $GENOSCOPE_OAUTH_JWKS_URL."""
    return os.environ.get("GENOSCOPE_OAUTH_JWKS_URL")


def oauth_resource_url() -> str | None:
    """This resource server's public URL (the `/mcp` endpoint) — the JWT `aud` and the
    resource named in the protected-resource metadata (RFC 8707/9728).
    $GENOSCOPE_OAUTH_RESOURCE."""
    return os.environ.get("GENOSCOPE_OAUTH_RESOURCE")


def allowed_subjects() -> set[str]:
    """The single-subject allowlist (public-mcp-auth.spec.md §2 step 3): the token
    `sub`(s) permitted to reach the genome. Comma-separated $GENOSCOPE_ALLOWED_SUBJECTS.
    Empty -> nobody passes the gate (authentication alone is never authorization)."""
    raw = os.environ.get("GENOSCOPE_ALLOWED_SUBJECTS", "")
    return {s.strip() for s in raw.split(",") if s.strip()}


# ─── self-hosted authorization server (self-hosted-oauth-as.spec.md) ─────────
def as_enabled() -> bool:
    """Whether the in-process OAuth authorization server mounts (default off — on for the
    public deploy, off for the local auth-bypassed run). $GENOSCOPE_AS_ENABLED."""
    return (os.environ.get("GENOSCOPE_AS_ENABLED") or "").strip().lower() in {
        "1", "true", "yes", "on"}


def as_username() -> str | None:
    """The single fixed account's username; also the `sub` the AS stamps into tokens
    (so $GENOSCOPE_ALLOWED_SUBJECTS should equal it). $GENOSCOPE_AS_USERNAME."""
    return os.environ.get("GENOSCOPE_AS_USERNAME")


def as_password_hash() -> str | None:
    """The fixed password as a `pbkdf2_sha256$rounds$salt$dk` hash (auth_server.
    hash_password) — never the plaintext, never in git. $GENOSCOPE_AS_PASSWORD_HASH."""
    return os.environ.get("GENOSCOPE_AS_PASSWORD_HASH")


def as_signing_key() -> str | None:
    """PEM RSA private key the AS signs tokens with; stable across restarts so issued
    tokens survive a redeploy. $GENOSCOPE_AS_SIGNING_KEY."""
    return os.environ.get("GENOSCOPE_AS_SIGNING_KEY")


def as_token_ttl() -> int:
    """Webapp session-cookie lifetime in seconds (default 8 h). $GENOSCOPE_AS_TOKEN_TTL.

    The OAuth adapter uses as_access_ttl() for access tokens in both refresh modes.
    """
    v = os.environ.get("GENOSCOPE_AS_TOKEN_TTL")
    try:
        return int(v) if v else 28_800
    except ValueError:
        return 28_800


def as_refresh_enabled() -> bool:
    """Whether the AS issues refresh tokens so clients renew without re-login (default off).
    $GENOSCOPE_AS_REFRESH_ENABLED."""
    return (os.environ.get("GENOSCOPE_AS_REFRESH_ENABLED") or "").strip().lower() in {
        "1", "true", "yes", "on"}


def as_refresh_rotation() -> bool:
    """Rotate refresh tokens with reuse detection (True) vs a static non-rotating token
    (False, default). The package implements only the static path for now.
    $GENOSCOPE_AS_REFRESH_ROTATION."""
    return (os.environ.get("GENOSCOPE_AS_REFRESH_ROTATION") or "").strip().lower() in {
        "1", "true", "yes", "on"}


def as_access_ttl() -> int:
    """Lifetime of newly issued OAuth access tokens in either refresh mode.
    A positive GENOSCOPE_AS_ACCESS_TTL overrides one hour. Previously signed
    tokens retain their own expiry until the signing key is retired.
    """
    default = 3600
    try:
        seconds = int(os.environ.get("GENOSCOPE_AS_ACCESS_TTL", default))
    except ValueError:
        return default
    return seconds if seconds > 0 else default


def as_refresh_ttl() -> int:
    """Refresh-token lifetime in seconds (default 30 d). $GENOSCOPE_AS_REFRESH_TTL."""
    v = os.environ.get("GENOSCOPE_AS_REFRESH_TTL")
    try:
        return int(v) if v else 2_592_000
    except ValueError:
        return 2_592_000


def mcp_allowed_hosts() -> list[str]:
    """`Host` values the streamable-HTTP transport accepts (the SDK's DNS-rebinding
    protection, on by default for a 127.0.0.1 bind). localhost always; the public
    resource host derived from GENOSCOPE_OAUTH_RESOURCE when set (so a tunnel/Fly
    hostname is trusted automatically); plus any comma-separated
    $GENOSCOPE_MCP_ALLOWED_HOSTS. Without this a public Host -> 421 Misdirected."""
    hosts = ["127.0.0.1:*", "localhost:*", "[::1]:*"]
    res = oauth_resource_url()
    if res and (netloc := urlparse(res).netloc):
        hosts += [netloc, netloc.split(":")[0] + ":*"]
    hosts += [h.strip() for h in
              os.environ.get("GENOSCOPE_MCP_ALLOWED_HOSTS", "").split(",") if h.strip()]
    return hosts


def mcp_allowed_origins() -> list[str]:
    """`Origin` values the transport accepts. Server-to-server clients (e.g. Claude)
    send none (absent passes); browsers send one, so allow localhost and the public
    origin derived from GENOSCOPE_OAUTH_RESOURCE."""
    origins = ["http://127.0.0.1:*", "http://localhost:*",
               "https://127.0.0.1:*", "https://localhost:*"]
    res = oauth_resource_url()
    if res and (p := urlparse(res)).scheme and p.netloc:
        origins.append(f"{p.scheme}://{p.netloc}")
    return origins


class _AnyHost(set):
    """A host set that reports every host as a member.

    `mcp_oauth`'s CIMD path gates its `client_id` fetch on
    `u.netloc not in provider().as_client_id_allowlist()`, so a membership test that
    always succeeds removes that gate. Implemented as a `set` subclass rather than a
    sentinel string so every other use of the return value (iteration, `len`, `repr`,
    the type annotation) keeps working and still shows the configured hosts.
    """

    def __contains__(self, item: object) -> bool:
        return True


def as_client_id_allowlist() -> set[str]:
    """Hosts whose CIMD `client_id` URLs the AS will fetch.

    The host check is disabled by owner decision (2026-12-13): this returns an allow-all
    set, so the AS accepts any `client_id` host and will fetch that caller-supplied URL.
    That removes the SSRF guard the host check provided — an unauthenticated caller can
    now make the server issue an HTTPS request to a host of their choosing, including
    private addresses reachable from the deployment. $GENOSCOPE_AS_CLIENT_ID_ALLOWLIST is
    still parsed, so the configured hosts remain visible to an operator, but it no longer
    restricts registration.
    """
    raw = os.environ.get("GENOSCOPE_AS_CLIENT_ID_ALLOWLIST", "")
    return _AnyHost(h.strip() for h in raw.split(",") if h.strip())


def max_response_chars() -> int:
    """Ceiling on a tool response's serialized JSON length (response-size-limit
    spec). $GENOSCOPE_MAX_RESPONSE_CHARS, else 100_000 (raised from 50_000 by owner
    decision, 2026-12-13). Resolved per call so a test or operator can retune it without
    a restart. A non-integer value degrades to the default rather than crashing the tool
    edge."""
    v = os.environ.get("GENOSCOPE_MAX_RESPONSE_CHARS")
    try:
        return int(v) if v else 100_000
    except ValueError:
        return 100_000


def usage_log_args() -> bool:
    """Explicit opt-in to retaining potentially sensitive query values."""
    return os.environ.get("GENOSCOPE_USAGE_LOG_ARGS", "").strip() == "1"


def usage_log_path() -> str | None:
    """Path the usage log appends one JSON line per tool/resource call to
    ([[usage-logging]]). **On by default:** $GENOSCOPE_USAGE_LOG unset -> data/usage.jsonl.
    A falsey value — empty or one of _FALSEY (`0`/`false`/`no`/`off`) — disables logging
    (-> None, emit is a no-op). Any other value is used as the path. Mirrors
    require_auth's falsey handling, inverted to default-on. Resolved per call so it can be
    retuned without a restart."""
    v = os.environ.get("GENOSCOPE_USAGE_LOG")
    if v is None:
        return str(SCRIPT_DIR / "data" / "usage.jsonl")
    v = v.strip()
    if not v or v.lower() in _FALSEY:
        return None
    return v


_RESOLVE = {"snpedia": snpedia_db_path,
            "pubmed": pubmed_db_path, "prs": prs_db_path,
            "prs_performance": prs_performance_db_path, "clinvar": clinvar_db_path,
            "gwas": gwas_db_path}
_ENV = {"snpedia": "SNPEDIA_DB", "pubmed": "PUBMED_DB",
        "prs": "PRS_DB", "prs_performance": "PRS_PERF_DB", "clinvar": "CLINVAR_DB",
        "gwas": "GWAS_DB"}


type CatalogOpener = Callable[[str, str], sqlite3.Connection]
_catalog_opener = ContextVar[CatalogOpener | None]("catalog_opener", default=None)


@contextmanager
def catalog_scope(opener: CatalogOpener | None) -> Iterator[None]:
    token = _catalog_opener.set(opener)
    try:
        yield
    finally:
        _catalog_opener.reset(token)


def connect_ro(label: str) -> sqlite3.Connection:
    """Open a read-only connection to the data source named by `label`
    ('genome'|'snpedia'|'pubmed'), resolving its path now. Caller closes.
    check_same_thread=False so it can be used from an asyncio.to_thread worker."""
    if label == "genome":
        return current_selection().connect()
    path = _RESOLVE[label]()
    return (_catalog_opener.get() or open_catalog)(label, path)


def open_catalog(label: str, path: str) -> sqlite3.Connection:
    if not path or not os.path.exists(path):
        raise NotFound(f"{label} data is not available on this server",
                       entity=label,
                       suggestion=f"set ${_ENV[label]} to a valid path")
    try:
        conn = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True,
                               check_same_thread=False)
    except (sqlite3.Error, OSError) as exc:
        if label == "pubmed":
            raise GenoscopeError("Literature corpus unavailable", entity="pubmed") from exc
        raise
    try:
        conn.row_factory = sqlite3.Row
        if label == "pubmed" and _inputs_resolver.get():
            current_inputs().corpus.check()
    except BaseException:
        conn.close()
        raise
    return conn
