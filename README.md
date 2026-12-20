# Genoscope

Genoscope turns a single-sample VCF into a local SQLite genome. Its web app
manages uploads and downloads, and its Model Context Protocol (MCP) server
provides read-only queries for variants, annotations, literature, ancestry,
polygenic scores and pharmacogenomics.

## Try a synthetic query

From a clean checkout, use Python 3.12 and Git. The install downloads pinned
Python dependencies. The example uses a temporary SQLite fixture, disables
usage logging, and runs an in-process MCP tool call with external Python
network calls blocked. It needs no credentials, reference files or catalogs.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -c constraints.txt -r requirements.txt -r requirements-dev.txt
env -i PATH="$PATH" PYTHONPATH="$PWD/tests/isolated:$PWD" GENOSCOPE_USAGE_LOG=off python - <<'PY'
import asyncio
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from mcp_server.server import mcp
from tests.test_tools import _build_genome

async def main():
    with TemporaryDirectory() as tmp:
        genome = Path(tmp) / "genome.sqlite"
        _build_genome(genome)
        os.environ["GENOME_DB"] = str(genome)
        for rsid in ("rs53576", "rs999999"):
            _, response = await mcp.call_tool("query_variant", {"rsid": rsid})
            result = response.get("result", response)
            if result.get("error"):
                print(rsid, result["error_type"], result["entity"])
            else:
                print(rsid, result["variants"][0]["gt"])

asyncio.run(main())
PY
```

Expect `rs53576 1/1` followed by `rs999999 not_found variant`. The latter
reproduces a lookup without a matching variant or usable coverage. Run its
[owning test](tests/test_tools.py) with the same fixture.

```sh
env -i PATH="$PATH" PYTHONPATH="$PWD/tests/isolated:$PWD" GENOSCOPE_USAGE_LOG=off \
  python -m unittest -v tests.test_tools.ToolTests.test_variant_not_found_is_structured_error
```

## Inputs and interpretation

- Upload one GRCh37 VCF, plain or gzip. The upload API also accepts a
  matching plain or gzipped coverage BED. The upload requires
  `chr`-prefixed contigs, a declared
  `chr1` length of 249,250,621, and matching local FASTA and normalized dbSNP
  references with indexes. Each file has a 500 MiB limit. Name, sex and age
  are optional. [Upload contract](specs/userbackend.spec.md#3-upload-handling-post-upload)
- Existing installations can set `GENOME_DB` to an uploader-schema SQLite
  database with valid GRCh37 build metadata. GRCh38 coordinate queries require
  a local liftover chain. Storage and uploads use GRCh37.
  [MCP contract](specs/mcp.spec.md#14-configuration)
- A missing row can reflect limited coverage, unresolved placement or a
  missing source. Inspect call status, coverage provenance and returned
  alleles before interpreting it. Associations and evidence grades describe
  the available evidence. Scores depend on variant coverage and reference
  population, and stale reference distributions withhold percentiles.
  Genoscope asks clients to answer directly, distinguish observations
  from assumptions and inferences, and cite the evidence. A PRS percentile can
  remain visible when the score is excluded from comparisons. Check
  `selection_eligible` and the reason before promoting it. In pharmacogenomics,
  `sites_measured` counts resolved genotype rows. References inferred from
  supplied regional coverage and other assumptions have separate counts.
  Inference alone supports at most moderate confidence and no prescribing
  insight. A quoted
  guideline describes published guidance. It does not tell you to start,
  stop or change medication. Clients can ignore these instructions.
  Use these results for exploration and confirm health or medication
  decisions with a qualified clinician and appropriate testing.
  [Interpretation and troubleshooting](docs/architecture.md#troubleshooting)

The evidence policy is provisional pending product and qualified domain review.
The tracked normalization control covers 24 source records and 25 normalized
rows from one interval. Its input, truth and catalog share ancestry. Synthetic
checks exercise software behavior. Accuracy, sensitivity, specificity,
abstention performance and generalization claims remain held for unmeasured
populations and assay types.
[Evidence policy](specs/plans/evidence-policy.md) · [Evaluation gates](specs/plans/evidence-evaluation.md)

## Data leaving the server

Upload processing and tool data lookups use local files by default. Each
upload can independently allow these literature requests.

| Upload permission | Data and destination |
| --- | --- |
| `remote_dbsnp` | rsIDs to NCBI dbSNP when both local paper indexes are absent |
| `remote_metadata` | PMIDs to NCBI PubMed |
| `remote_fulltext` | PMIDs to the NCBI ID Converter as needed and PMCIDs to PMC Open Access on Amazon S3 |

A configured keep-awake request separately contacts the app's health URL.
MCP responses go to the connected client and downloads to the requesting
browser or client. Review their data handling before using personal genomes.
The usage log records call metadata on disk and omits argument values by
default. [Usage logs and retention](DEPLOY.md#usage-logs-and-retention)

The assistant controls its own web search outside the server's upload
permissions and visibility. Genoscope asks it to skip search by default and
to send only a general public topic if it can do so without sharing personal
context. Keep raw tool outputs, genotypes, coordinates, variant and subject
identifiers, quoted unique text and combinations that identify a person out of
search arguments. Disable web search for genome conversations if the client
cannot keep the query separate. Search privacy remains unverified for the
clients and versions in the connection guide.
[Client verification protocol](specs/original-feel/spec.md#client-search-verification)

## Contribute or operate

- [Architecture and troubleshooting](docs/architecture.md)
- [Decision owners](docs/architecture.md#decision-map) and [focused regression checks](tests/README.md#focused-checks)
- [Changing evidence rules](specs/mcp.spec.md#changing-evidence-rules)
- [Deployment, upgrade and rollback](DEPLOY.md#deploying-the-current-upload-format)
