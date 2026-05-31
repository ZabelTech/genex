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

for cmd in curl bcftools samtools awk; do
    command -v "$cmd" >/dev/null || { echo "ERROR: $cmd not installed" >&2; exit 1; }
done

# ─── 1. Reference FASTA ───────────────────────────────────────────────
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
    echo "Setup complete."
    exit 0
fi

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

echo "Setup complete."
echo "Outputs:"
ls -lh "$REF" "$REF.fai" "$REF.gzi" "$DBSNP" "$DBSNP.tbi" 2>/dev/null \
    | awk '{print "  "$5"\t"$9}'
