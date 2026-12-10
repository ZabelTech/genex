#!/usr/bin/env bash
set -euo pipefail

# One-stop setup for the rsID annotation pipeline. Builds:
#   ref/GRCh37_chr.fa.gz     — reference FASTA (chr-prefixed)
#   dbsnp_GRCh37_chr.vcf.gz  — dbSNP cache, renamed AND normalized so indels
#                              match the same-canonical representation used
#                              by bcftools norm on the inputs (lifts indel
#                              hit rate from ~40% to ~95%).
#
# Idempotent: each output is checked; existing ones are not rebuilt. Resume-
# friendly: partial downloads pick up via curl -C -.
#
# Step 6 (1000 Genomes allele-frequency sites for build_allele_freq.py) also runs on a
# machine whose dbSNP cache already exists. Overrides (all optional):
#   FREQ_ONLY=1   run only step 6 (no reference prep, no dbSNP, no samtools check)
#   FREQ_RAW=...  local bgzip sites VCF (+ .tbi beside it) instead of the download
#   FREQ_REF=...  FASTA for norm (uncompressed or bgzip; default ref/GRCh37_chr.fa.gz)
#   FREQ_OUT=...  final output (default ref/1000G_phase3_sites_GRCh37_chr.vcf.gz)
#
# Hardcoded for GRCh37 + chr-style naming, matching prepare_reference.sh.
# Cost: ~10 min for ref + 1-3 h dbSNP download + 60-90 min normalize, one-time.
# Disk: ~28 GB final (ref ~750 MB + dbSNP norm ~25 GB), peaks at ~60 GB during
# rename + norm steps when raw + intermediate + final coexist.

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
THREADS=$(nproc 2>/dev/null || echo 4)

REF="$SCRIPT_DIR/ref/GRCh37_chr.fa.gz"
DBSNP="$SCRIPT_DIR/ref/dbsnp_GRCh37_chr.vcf.gz"
RAW="$SCRIPT_DIR/ref/dbsnp_GRCh37_chr.raw.vcf.gz"        # NCBI RefSeq names
RENAMED="$SCRIPT_DIR/ref/dbsnp_GRCh37_chr.renamed.vcf.gz" # chr-prefixed, NOT normed
URL="https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz"

FREQ_ONLY="${FREQ_ONLY:-0}"
FREQ_OUT="${FREQ_OUT:-$SCRIPT_DIR/ref/1000G_phase3_sites_GRCh37_chr.vcf.gz}"
FREQ_REF="${FREQ_REF:-$REF}"
FREQ_MAP=""; FREQ_HDR=""
trap 'rm -f "$FREQ_MAP" "$FREQ_HDR"' EXIT
SKIP_DBSNP=0
tools="curl bcftools samtools awk"
if [[ "$FREQ_ONLY" == 1 ]]; then
    SKIP_DBSNP=1; tools="bcftools"
    [[ -n "${FREQ_RAW:-}" ]] || tools="curl bcftools"   # a local FREQ_RAW never downloads
fi

for cmd in $tools; do
    command -v "$cmd" >/dev/null || { echo "ERROR: $cmd not installed" >&2; exit 1; }
done

# ─── 1. Reference FASTA ───────────────────────────────────────────────
if [[ "$FREQ_ONLY" != 1 ]]; then
echo "=== Step 1: reference FASTA ==="
if [[ -f "$REF" && -f "$REF.fai" && -f "$REF.gzi" ]]; then
    echo "Reference already prepared: $REF"
else
    bash "$SCRIPT_DIR/prepare_reference.sh"
fi
echo

# ─── 2. dbSNP raw download (resumable) ────────────────────────────────
echo "=== Step 2: dbSNP raw download ==="
if [[ -f "$DBSNP" && -f "$DBSNP.tbi" ]]; then
    echo "Final cache exists, skipping all dbSNP steps: $DBSNP"
    echo
    SKIP_DBSNP=1
fi
fi

# Steps 2-5 (the dbSNP cache) are skipped when it already exists or under FREQ_ONLY.
if [[ "$SKIP_DBSNP" == 0 ]]; then

if [[ ! -f "$RAW" ]]; then
    echo "Downloading dbSNP raw (~25 GB, may take 1-3 h)..."
    curl -L --fail -C - --retry 20 --retry-delay 10 --retry-all-errors \
        --progress-bar -o "$RAW" "$URL"
else
    # Curl handles resumption naturally via -C -. If file is already complete,
    # the server returns 416 and curl exits 0 immediately.
    echo "Resuming dbSNP raw download (may already be complete)..."
    curl -L --fail -C - --retry 20 --retry-delay 10 --retry-all-errors \
        --progress-bar -o "$RAW" "$URL" || true
fi
if [[ ! -f "$RAW.tbi" ]]; then
    echo "Downloading dbSNP raw .tbi..."
    curl -L --fail -C - --retry 20 --retry-delay 10 --retry-all-errors \
        --progress-bar -o "$RAW.tbi" "$URL.tbi"
fi
echo

# ─── 3. Rename chromosomes (RefSeq → chr-style) ───────────────────────
echo "=== Step 3: rename chromosomes RefSeq -> chr-style ==="
if [[ -f "$RENAMED" && -f "$RENAMED.tbi" ]]; then
    echo "Renamed intermediate already exists: $RENAMED"
else
    CHRMAP=$(mktemp)
    cat > "$CHRMAP" <<'EOF'
NC_000001.10	chr1
NC_000002.11	chr2
NC_000003.11	chr3
NC_000004.11	chr4
NC_000005.9	chr5
NC_000006.11	chr6
NC_000007.13	chr7
NC_000008.10	chr8
NC_000009.11	chr9
NC_000010.10	chr10
NC_000011.9	chr11
NC_000012.11	chr12
NC_000013.10	chr13
NC_000014.8	chr14
NC_000015.9	chr15
NC_000016.9	chr16
NC_000017.10	chr17
NC_000018.9	chr18
NC_000019.9	chr19
NC_000020.10	chr20
NC_000021.8	chr21
NC_000022.10	chr22
NC_000023.10	chrX
NC_000024.9	chrY
NC_012920.1	chrM
EOF
    echo "Renaming (writing to $RENAMED, this takes ~30 min)..."
    bcftools annotate --threads "$THREADS" --rename-chrs "$CHRMAP" \
        -O z -o "$RENAMED.partial" "$RAW"
    mv "$RENAMED.partial" "$RENAMED"
    bcftools index -t --threads "$THREADS" "$RENAMED"
    rm -f "$CHRMAP"
fi
echo

# ─── 4. Normalize against reference ───────────────────────────────────
# dbSNP contains records on NCBI patch/scaffold contigs (NT_*, NW_*) that
# aren't in the b37 reference. bcftools norm aborts fatally when it can't
# find a contig in the FASTA, so we pre-filter to only the contigs present
# in the reference (chr1-22, chrX, chrY, chrM, plus GL000* decoys that
# usually have no dbSNP records anyway).
echo "=== Step 4: filter to reference contigs + normalize against $REF ==="
echo "Splitting multi-allelics + left-aligning indels (~60-90 min)..."
REGIONS=$(cut -f1 "$REF.fai" | paste -sd, -)
bcftools view --threads "$THREADS" -r "$REGIONS" -O u "$RENAMED" \
    | bcftools norm --threads "$THREADS" -f "$REF" -m -any -c w \
        -O z -o "$DBSNP.partial"
mv "$DBSNP.partial" "$DBSNP"
bcftools index -t --threads "$THREADS" "$DBSNP"
echo

# ─── 5. Cleanup intermediates ─────────────────────────────────────────
echo "=== Step 5: cleanup ==="
# Keep raw download — useful for re-runs if rename/norm needs to change.
# Comment out to save ~25 GB. Renamed intermediate is no longer needed.
rm -f "$RENAMED" "$RENAMED.tbi"
echo "Kept:    $RAW (re-rename / re-norm without re-download)"
echo "Removed: $RENAMED"
echo
fi   # SKIP_DBSNP

# ─── 6. 1000 Genomes allele-frequency sites (for build_allele_freq.py) ─────────
# Prepared once: SVs dropped, only AC/AN/AF + the five superpopulation AFs kept,
# chr-prefixed, split and left-aligned against $FREQ_REF. Never touches the dbSNP files.
echo "=== Step 6: 1000 Genomes allele-frequency sites ==="
FREQ_PIN=1458224240   # bytes of the EBI v5c file (no md5 is published)
FREQ_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
if [[ -f "$FREQ_OUT" && -f "$FREQ_OUT.tbi" ]]; then
    echo "1000 Genomes sites already prepared: $FREQ_OUT"
else
    mkdir -p "$(dirname "$FREQ_OUT")"
    if [[ -n "${FREQ_RAW:-}" ]]; then
        # Supplied input: never download, no size check.
        FRAW="$FREQ_RAW"
        [[ -f "$FRAW" ]] || { echo "ERROR: FREQ_RAW file not found: $FRAW" >&2; exit 1; }
        [[ -f "$FRAW.tbi" ]] || { echo "ERROR: index not found: $FRAW.tbi" >&2; exit 1; }
    else
        FRAW="$SCRIPT_DIR/ref/1000G_phase3_sites.raw.vcf.gz"
        mkdir -p "$(dirname "$FRAW")"
        # A complete file must not reach curl: -C - on it gets HTTP 416, which aborts here.
        if [[ -f "$FRAW" && "$(stat -c %s "$FRAW")" == "$FREQ_PIN" ]]; then
            echo "Raw 1000 Genomes sites file already downloaded: $FRAW"
        else
            echo "Downloading 1000 Genomes sites (~1.4 GB)..."
            curl -L --fail -C - --retry 20 --retry-delay 10 --retry-all-errors \
                --progress-bar -o "$FRAW" "$FREQ_URL"
            got=$(stat -c %s "$FRAW")
            if [[ "$got" != "$FREQ_PIN" ]]; then
                echo "ERROR: $FRAW is $got bytes, expected $FREQ_PIN" >&2
                exit 1
            fi
        fi
        if [[ ! -f "$FRAW.tbi" ]]; then
            # to .partial then mv: an interrupted download must not look complete
            curl -L --fail -C - --retry 20 --retry-delay 10 --retry-all-errors \
                --progress-bar -o "$FRAW.tbi.partial" "$FREQ_URL.tbi"
            mv "$FRAW.tbi.partial" "$FRAW.tbi"
        fi
        [[ -f "$FRAW.tbi" ]] || { echo "ERROR: could not download $FRAW.tbi" >&2; exit 1; }
    fi
    # Contigs to keep: 1..22,X,Y that the header declares (drops MT, GL*, decoys). Read
    # from the header, not `bcftools index -s`: the EBI .tbi carries no count metadata
    # and `index -s` fails on it. A declared contig with no records is harmless to -r.
    have=$(bcftools view -h "$FRAW" | grep '^##contig=<ID=' | cut -d= -f3 | cut -d, -f1 | cut -d'>' -f1)
    FREQ_CONTIGS=""
    for c in $(seq 1 22) X Y; do
        if grep -qx "$c" <<<"$have"; then FREQ_CONTIGS="${FREQ_CONTIGS:+$FREQ_CONTIGS,}$c"; fi
    done
    [[ -n "$FREQ_CONTIGS" ]] || { echo "ERROR: no usable contigs in $FRAW" >&2; exit 1; }
    FREQ_MAP=$(mktemp); FREQ_HDR=$(mktemp)
    for c in ${FREQ_CONTIGS//,/ }; do printf '%s\tchr%s\n' "$c" "$c"; done > "$FREQ_MAP"
    {
        echo "##genoscope_freq_source=1000 Genomes phase 3 (v5c)"
        echo "##genoscope_freq_samples=2504"
        echo "##genoscope_freq_prepared=$(date -u +%Y-%m-%d)"
    } > "$FREQ_HDR"
    echo "Preparing (contigs $FREQ_CONTIGS, reference $FREQ_REF)..."
    bcftools view -r "$FREQ_CONTIGS" -v snps,indels,mnps -O u "$FRAW" \
        | bcftools annotate -x '^INFO/AC,INFO/AN,INFO/AF,INFO/EAS_AF,INFO/AMR_AF,INFO/AFR_AF,INFO/EUR_AF,INFO/SAS_AF' -O u \
        | bcftools annotate --rename-chrs "$FREQ_MAP" -O u \
        | bcftools norm -f "$FREQ_REF" -m -any -c w -O u \
        | bcftools annotate -h "$FREQ_HDR" -O z -o "$FREQ_OUT.partial"
    bcftools index -t "$FREQ_OUT.partial"
    mv "$FREQ_OUT.partial" "$FREQ_OUT"
    mv "$FREQ_OUT.partial.tbi" "$FREQ_OUT.tbi"
fi
echo

echo "Setup complete."
echo "Outputs:"
if [[ "$FREQ_ONLY" == 1 ]]; then
    ls -lh "$FREQ_OUT" "$FREQ_OUT.tbi" 2>/dev/null | awk '{print "  "$5"\t"$9}' || true
else
    ls -lh "$REF" "$REF.fai" "$REF.gzi" "$DBSNP" "$DBSNP.tbi" "$FREQ_OUT" "$FREQ_OUT.tbi" \
        2>/dev/null | awk '{print "  "$5"\t"$9}' || true
fi
