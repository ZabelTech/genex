#!/usr/bin/env bash
set -euo pipefail

# One-shot: fetch GRCh37/b37 reference FASTA, rename contigs to chr-style
# (chr1..22, chrX, chrY, chrM, GL000* unchanged) to match DeepVariant VCFs
# produced against an hg19-flavored b37 reference. Writes ref/GRCh37_chr.fa.gz
# plus .fai and .gzi. Idempotent: re-running with existing output is a no-op.

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REF_DIR="$SCRIPT_DIR/ref"
OUT="$REF_DIR/GRCh37_chr.fa.gz"
RAW="$REF_DIR/human_g1k_v37.fasta.gz"
THREADS=$(nproc 2>/dev/null || echo 4)

# Source: 1000 Genomes EBI mirror. b37 with rCRS MT (16569 bp) + GL000* decoys.
# This is the same reference DeepVariant pipelines typically run against.
URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/human_g1k_v37.fasta.gz"

for cmd in curl gunzip bgzip samtools awk; do
    command -v "$cmd" >/dev/null || { echo "ERROR: $cmd not installed" >&2; exit 1; }
done

if [[ -f "$OUT" && -f "$OUT.fai" && -f "$OUT.gzi" ]]; then
    echo "Reference already prepared: $OUT"
    echo "Contigs:"
    cut -f1,2 "$OUT.fai" | head -30
    exit 0
fi

mkdir -p "$REF_DIR"

# ─── Download ─────────────────────────────────────────────────────────
# -C - resumes a partial download if the script is re-run. No gzip -t check:
# the EBI file has trailing garbage that makes gzip -t scan forever. The
# downstream gunzip in the pipeline will fail loudly on a real corruption.
if [[ ! -f "$RAW" ]]; then
    echo "[1/3] Downloading b37 FASTA (~830 MB)..."
    curl -L --fail -C - --progress-bar -o "$RAW" "$URL"
else
    echo "[1/3] Using existing raw download: $RAW"
fi

# Wrapper: gunzip on EBI b37 exits 2 (trailing garbage) after fully outputting
# the FASTA. With pipefail that kills the whole pipeline. Swallow exit 2 only.
# Note: `gunzip -c X; ec=$?` would trip set -e before reaching the assignment.
# `cmd || ec=$?` is the bash-safe pattern.
gunzip_lenient() {
    local ec=0
    gunzip -c "$1" || ec=$?
    if [[ $ec -ne 0 && $ec -ne 2 ]]; then
        return $ec
    fi
}

# ─── Rename headers + re-bgzip ────────────────────────────────────────
# b37 headers look like:  >1 dna:chromosome chromosome:GRCh37:1:1:249250621:1
# We keep only the first whitespace-delimited token and apply chr prefixing.
# Anything that isn't an autosome, X/Y, or MT (e.g. GL000*) passes through.
echo "[2/3] Streaming gunzip | rename headers | bgzip (uses ${THREADS} threads)..."
gunzip_lenient "$RAW" \
    | awk '
        /^>/ {
            split($0, a, /[ \t]/)
            name = substr(a[1], 2)
            if (name ~ /^([0-9]+|X|Y)$/) print ">chr" name
            else if (name == "MT")       print ">chrM"
            else                          print ">" name
            next
        }
        { print }
    ' \
    | bgzip --threads "$THREADS" -c > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"

# ─── Index ────────────────────────────────────────────────────────────
echo "[3/3] Building .fai + .gzi..."
samtools faidx "$OUT"

# ─── Verify against short.vcf contig set, if present ──────────────────
if [[ -f "$SCRIPT_DIR/short.vcf" ]]; then
    echo
    echo "Verifying short.vcf contigs are present in reference..."
    missing=$(
        comm -23 \
            <(bcftools view -h "$SCRIPT_DIR/short.vcf" \
                | grep -oP '^##contig=<ID=\K[^,]+' | sort -u) \
            <(cut -f1 "$OUT.fai" | sort -u)
    )
    if [[ -n "$missing" ]]; then
        echo "WARNING: contigs declared in short.vcf but absent from reference:"
        printf '  %s\n' $missing
        echo "(This is only a problem if variants actually land on those contigs.)"
    else
        echo "OK — all short.vcf contigs present in reference."
    fi
fi

# Clean up raw download to save ~830 MB
rm -f "$RAW"

echo
echo "Done: $OUT"
echo "      $OUT.fai"
echo "      $OUT.gzi"
ls -lh "$OUT"* | awk '{print "      "$5"\t"$9}'
