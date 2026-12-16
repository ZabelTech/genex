#!/usr/bin/env python3
"""Overlapping download + stream-ingest of the full PGS Catalog into prs.db on the USB
stick (/mnt/prs). Parallel atomic downloads feed a single ingester that inserts each
scoring file and then DELETES it (stream-and-delete), so scoring files never accumulate
— the binding disk cost is prs.db itself. A disk-space guard stops cleanly before the
stick fills (the build is resumable + per-file committed, so we keep whatever fit).

EUR distributions are a separate later phase (needs a 1000G panel covering the union of
positions); this phase only builds prs.db. Reuses build_prs_models's tested parser.
"""
import csv, os, shutil, sys, threading, time, urllib.request
import sqlite3
from contextlib import closing
import build_prs_models as bm

# All paths/limits are env-configurable so a second instance can target the internal disk
# concurrently with the USB one (separate PRS_ROOT => separate scores/done/db/log).
ROOT = os.environ.get("PRS_ROOT", "/mnt/prs")
SCORES = f"{ROOT}/scores"
DONE = f"{ROOT}/done"
DB = f"{ROOT}/prs.db"
LOG = f"{ROOT}/build.log"
META = "/tmp/pgs_meta.csv"
CATS = "data/pgs_categories.json"
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores"
MIN_FREE_GB = float(os.environ.get("PRS_MIN_FREE_GB", "8"))  # stop before the disk fills
MAX_PENDING = int(os.environ.get("PRS_MAX_PENDING", "12"))   # cap un-ingested scratch files
ORDER = os.environ.get("PRS_ORDER", "big")        # "big"=genome-wide first (keep them if
                                                  # disk-limited); "small"=skip the monsters
VAR_BUDGET = int(os.environ.get("PRS_VAR_BUDGET", "0"))  # stop after N variants (0 = no cap)
N_DL = 8              # parallel download threads

stop = threading.Event()           # set on disk-limit / fatal -> graceful shutdown
done_downloading = threading.Event()
pending = threading.Semaphore(MAX_PENDING)
_lock = threading.Lock()
stat = {"dl": 0, "dl_fail": 0, "ingested": 0, "skipped": 0, "deferred": 0, "variants": 0}


def log(msg):
    # File only — the launcher redirects stderr here too, so printing would double lines.
    with open(LOG, "a") as fh:
        fh.write(f"{time.strftime('%H:%M:%S')} {msg}\n")


def free_gb():
    return shutil.disk_usage(ROOT).free / 1e9


def url(pid):
    return f"{BASE}/{pid}/ScoringFiles/Harmonized/{pid}_hmPOS_GRCh37.txt.gz"


def load_manifest():
    """Ingestible PGS ids (weight type accepted by build_prs_models). ORDER='big' puts the
    genome-wide scores first (so a disk-limit drops the small tail); ORDER='small' puts
    them last (so a variant budget keeps the most scores and never touches the monsters)."""
    rows = list(csv.DictReader(open(META)))
    out = []
    for r in rows:
        pid = r["Polygenic Score (PGS) ID"]
        wt = (r.get("Type of Variant Weight") or "").strip().lower()
        if wt not in bm._WEIGHT_CANON:
            continue
        try:
            nv = int((r.get("Number of Variants") or "0").replace(",", ""))
        except ValueError:
            nv = 0
        out.append((pid, nv))
    out.sort(key=lambda x: x[1] if ORDER == "small" else -x[1])
    return out


def downloader(pid):
    dst = os.path.join(SCORES, f"{pid}_hmPOS_GRCh37.txt.gz")
    if os.path.exists(os.path.join(DONE, pid)) or os.path.exists(dst):
        return
    if stop.is_set() or free_gb() < MIN_FREE_GB:
        stop.set(); return
    if not pending.acquire(timeout=300):          # backpressure on the ingester
        return
    if stop.is_set():
        pending.release(); return
    tmp = dst + ".part"
    err = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url(pid), headers={"User-Agent": "prs-build"})
            with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            os.replace(tmp, dst)                   # atomic: ingester only sees complete files
            with _lock:
                stat["dl"] += 1
            return
        except Exception as e:                     # noqa: BLE001 - network is best-effort
            err = e
            try:
                os.unlink(tmp)
            except OSError:
                pass
            time.sleep(2 * (attempt + 1))
    pending.release()                              # never ingested -> give the slot back
    with _lock:
        stat["dl_fail"] += 1
    log(f"  download failed {pid}: {err}")


def _completed_markers():
    """Requeue legacy metadata-only scores even if a retry wrote a done marker."""
    done = set(os.listdir(DONE))
    if done and os.path.exists(DB):
        with closing(sqlite3.connect(DB, timeout=60)) as conn:
            if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                            "AND name='prs_scores'").fetchone():
                recorded = {r[0] for r in conn.execute("SELECT score_id FROM prs_scores")}
                for sid in (recorded & done) - bm.complete_scores(conn):
                    os.unlink(os.path.join(DONE, sid))
                    done.remove(sid)
    return done


def ingester():
    """Single DB-owning thread: only retire files after the score is committed."""
    with closing(sqlite3.connect(DB, timeout=60)) as conn:
        _ingest_ready(conn)


def _ingest_ready(conn):
    if not conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                        "AND name='prs_scores'").fetchone():
        bm.create_schema(conn)
        conn.executescript(bm._INDEXES)            # maintained during inserts: steady growth,
        conn.commit()                              # no end-of-build index spike on the tight disk
    existing = bm.complete_scores(conn)
    cats = bm._load_categories(CATS)
    deferred = set()
    while not stop.is_set():
        if free_gb() < MIN_FREE_GB:
            log(f"DISK LIMIT: {free_gb():.1f}GB free < {MIN_FREE_GB}GB — stopping ingest")
            stop.set(); break
        ready = [f for f in os.listdir(SCORES) if f.endswith(".txt.gz") and f not in deferred]
        if not ready:
            if done_downloading.is_set():
                break
            time.sleep(1); continue
        for fname in ready:
            if stop.is_set():
                break
            path = os.path.join(SCORES, fname)
            try:
                meta, variants = bm.parse_scorefile(path)
            except Exception as e:                 # partial/corrupt -> leave for a retry
                log(f"  defer {fname}: {type(e).__name__}")
                with _lock:
                    stat["deferred"] += 1
                deferred.add(fname)
                pending.release()
                continue
            sid = meta.get("pgs_id") or fname.split("_")[0]
            try:
                complete = _insert(conn, sid, meta, variants, cats, existing)
            except sqlite3.Error as e:  # transaction rolled back, leave the input for retry
                log(f"SQLITE STOP at {sid}: {e}")
                stop.set(); break
            if complete:
                open(os.path.join(DONE, sid), "w").close()
                os.unlink(path)                    # stream-and-delete
            else:
                deferred.add(fname)
            pending.release()
            if VAR_BUDGET and stat["variants"] >= VAR_BUDGET:
                log(f"VARIANT BUDGET reached: {stat['variants']:,} >= {VAR_BUDGET:,} "
                    f"after {stat['ingested']} scores — stopping")
                stop.set(); break


def _insert(conn, sid, meta, variants, cats, existing):
    if sid in existing:
        return True
    wtype = bm._WEIGHT_CANON.get((meta.get("weight_type") or "").strip().lower())
    if wtype is None or not variants:
        with _lock:
            stat["skipped"] += 1
        return False
    bm.insert_score(conn, sid, meta, variants, cats, wtype)
    existing.add(sid)
    with _lock:
        stat["ingested"] += 1
        stat["variants"] += len(variants)
    return True


def reporter(total):
    while not stop.is_set():
        with _lock:
            s = dict(stat)
        log(f"  progress: dl={s['dl']}/{total} ingested={s['ingested']} "
            f"skipped={s['skipped']} deferred={s['deferred']} "
            f"variants={s['variants']:,} free={free_gb():.0f}GB")
        for _ in range(30):
            if stop.is_set():
                return
            time.sleep(1)


def main():
    os.makedirs(SCORES, exist_ok=True)
    os.makedirs(DONE, exist_ok=True)
    manifest = load_manifest()
    total = len(manifest)
    done = _completed_markers()
    todo = [pid for pid, _ in manifest if pid not in done]
    log(f"START: {total} ingestible scores ({len(done)} already done), "
        f"{sum(nv for _, nv in manifest):,} variants target, {free_gb():.0f}GB free")

    ing = threading.Thread(target=ingester, daemon=True); ing.start()
    rep = threading.Thread(target=reporter, args=(total,), daemon=True); rep.start()

    import concurrent.futures as cf
    with cf.ThreadPoolExecutor(max_workers=N_DL) as ex:
        futs = [ex.submit(downloader, pid) for pid in todo]
        for f in cf.as_completed(futs):
            if stop.is_set():
                break
    done_downloading.set()
    ing.join()
    stop.set()
    with _lock:
        s = dict(stat)
    log(f"END: ingested={s['ingested']} skipped={s['skipped']} dl_fail={s['dl_fail']} "
        f"variants={s['variants']:,} free={free_gb():.0f}GB  (db={DB})")


if __name__ == "__main__":
    main()
