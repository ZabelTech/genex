#!/usr/bin/env bash
set -euo pipefail

# Annotate a DeepVariant VCF with dbSNP rsIDs end-to-end.
#
# Pipeline:
#   1. bcftools view -f PASS         drop RefCall etc.
#   2. bcftools norm -f ref -m -any  left-align, split multi-allelics.
#                                    Uses the same flags setup.sh used on
#                                    the dbSNP cache so indel keys match.
#   3. bcftools annotate -c ID       per-contig parallel; -r restricted to
#                                    the input's actual position span so
#                                    bcftools tabix-seeks the matching slice
#                                    of dbSNP rather than full-scanning it.
#
# Reference and dbSNP cache must be pre-built by setup.sh.

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
THREADS=$(nproc 2>/dev/null || echo 4)
DEFAULT_REF="$SCRIPT_DIR/ref/GRCh37_chr.fa.gz"
DEFAULT_DBSNP="$SCRIPT_DIR/ref/dbsnp_GRCh37_chr.vcf.gz"

TMPDIR=$(mktemp -d -t annotate_vcf.XXXXXX)
trap 'rm -rf "$TMPDIR"' EXIT

usage() {
    cat >&2 <<EOF
Usage: $0 <input.vcf[.gz]> [output.vcf.gz] [ref.fa.gz] [dbsnp.vcf.gz]

  input.vcf[.gz]   Input VCF (typically DeepVariant output)
  output.vcf.gz    Output (default: <input>.rsid.vcf.gz)
  ref.fa.gz        Reference FASTA (default: $DEFAULT_REF)
  dbsnp.vcf.gz     dbSNP cache  (default: $DEFAULT_DBSNP)

Defaults assume setup.sh has been run.
EOF
    exit 1
}

[[ $# -lt 1 || $# -gt 4 ]] && usage

INPUT="$1"
OUTPUT_ARG="${2:-}"
REF="${3:-$DEFAULT_REF}"
DBSNP="${4:-$DEFAULT_DBSNP}"

command -v bcftools >/dev/null || { echo "ERROR: bcftools not installed" >&2; exit 1; }
[[ -f "$INPUT"   ]] || { echo "ERROR: input not found: $INPUT" >&2; exit 1; }
[[ -f "$REF"     ]] || { echo "ERROR: reference not found: $REF (run setup.sh?)" >&2; exit 1; }
[[ -f "$REF.fai" ]] || { echo "ERROR: missing $REF.fai (run samtools faidx $REF)" >&2; exit 1; }
[[ -f "$DBSNP"   ]] || { echo "ERROR: dbSNP not found: $DBSNP (run setup.sh?)" >&2; exit 1; }
[[ -f "$DBSNP.tbi" || -f "$DBSNP.csi" ]] || {
    echo "ERROR: dbSNP missing index (.tbi/.csi). Run: bcftools index -t $DBSNP" >&2
    exit 1
}

OUTPUT="${OUTPUT_ARG:-${INPUT%.vcf*}.rsid.vcf.gz}"

# ─── Build + naming detection ─────────────────────────────────────────

detect_build() {
    local len
    len=$(bcftools view -h "$1" | grep -oP 'ID=(chr)?1,length=\K[0-9]+' | head -1)
    case "$len" in
        248956422) echo "GRCh38" ;;
        249250621) echo "GRCh37" ;;
        "")        echo "UNKNOWN_NO_CONTIG" ;;
        *)         echo "UNKNOWN_LEN_$len" ;;
    esac
}

detect_chr_style() {
    local first
    # Only look at ##contig lines — INFO/FORMAT/FILTER also use ID= and
    # often appear before ##contig in the header.
    first=$(bcftools view -h "$1" | grep '^##contig=' \
            | grep -oP 'ID=\K[^,>]+' \
            | grep -E '^(chr)?([0-9]+|X|Y|MT?)$' | head -1)
    [[ "$first" == chr* ]] && echo "chr" || echo "nochr"
}

INPUT_BUILD=$(detect_build "$INPUT")
INPUT_STYLE=$(detect_chr_style "$INPUT")
DBSNP_BUILD=$(detect_build "$DBSNP")
DBSNP_STYLE=$(detect_chr_style "$DBSNP")

echo "Input  : $INPUT (build=$INPUT_BUILD, naming=$INPUT_STYLE)"
echo "Ref    : $REF"
echo "dbSNP  : $DBSNP (build=$DBSNP_BUILD, naming=$DBSNP_STYLE)"
echo "Output : $OUTPUT"
echo

if [[ "$INPUT_BUILD" == UNKNOWN* || "$DBSNP_BUILD" == UNKNOWN* ]]; then
    echo "WARNING: build could not be confirmed — proceeding, verify annotation rate" >&2
elif [[ "$INPUT_BUILD" != "$DBSNP_BUILD" ]]; then
    echo "ERROR: build mismatch ($INPUT_BUILD vs $DBSNP_BUILD)" >&2
    exit 1
fi
if [[ "$INPUT_STYLE" != "$DBSNP_STYLE" ]]; then
    echo "ERROR: chromosome naming mismatch ($INPUT_STYLE vs $DBSNP_STYLE)" >&2
    exit 1
fi

# ─── Stage 1: PASS-filter + normalize ─────────────────────────────────

echo "=== Stage 1: PASS-filter + normalize ==="
PREP="$TMPDIR/prepped.vcf.gz"
bcftools view --threads "$THREADS" -f PASS -O u "$INPUT" \
    | bcftools norm --threads "$THREADS" -f "$REF" -m -any -c w \
        -O z -o "$PREP"
bcftools index -t --threads "$THREADS" "$PREP"
echo

# ─── Stage 2: rsID annotation ─────────────────────────────────────────

echo "=== Stage 2: rsID annotation ==="

read -r TOTAL WITH_ID_BEFORE < <(
    bcftools view -H "$PREP" \
    | awk '{n++; if($3!="" && $3!=".") k++} END{print n+0, k+0}'
)
printf "Variants after PASS+norm: %d (already had ID: %d)\n" "$TOTAL" "$WITH_ID_BEFORE"

# Contigs that actually contain variants, in original header order.
# Using the index is O(contigs), not O(variants).
mapfile -t CONTIGS < <(bcftools index -s "$PREP" | awk '$3 > 0 {print $1}')
N_CONTIGS=${#CONTIGS[@]}
WORKERS="$THREADS"
[[ "$WORKERS" -gt "$N_CONTIGS" ]] && WORKERS="$N_CONTIGS"

# Per-contig min/max position. Restricting -r to the exact span avoids a
# full-file scan of dbSNP when the input doesn't cover the whole contig
# (single chromosome, exome, panel, small VCF). Negligible cost: one pass
# over the input's CHROM/POS columns.
declare -A CONTIG_RANGE
while IFS=$'\t' read -r _chr _lo _hi; do
    CONTIG_RANGE["$_chr"]="$_chr:$_lo-$_hi"
done < <(
    bcftools query -f '%CHROM\t%POS\n' "$PREP" \
    | awk -F'\t' '
        { if (!(($1) in lo) || $2 < lo[$1]) lo[$1] = $2
          if (!(($1) in hi) || $2 > hi[$1]) hi[$1] = $2 }
        END { for (c in lo) print c"\t"lo[c]"\t"hi[c] }'
)

if [[ "$N_CONTIGS" -le 1 || "$WORKERS" -le 1 ]]; then
    REGIONS=""
    for chr in "${CONTIGS[@]}"; do
        REGIONS+="${CONTIG_RANGE[$chr]},"
    done
    REGIONS="${REGIONS%,}"
    echo "Annotating (single pass, $N_CONTIGS contig(s), region: $REGIONS)..."
    bcftools annotate --threads "$THREADS" -a "$DBSNP" -c ID \
        -r "$REGIONS" \
        -O z -o "$OUTPUT" "$PREP"
else
    echo "Annotating in parallel: $WORKERS workers across $N_CONTIGS contigs"

    # xargs subshells need these — exported, not interpolated, so contig
    # names with shell metacharacters can't break out.
    export DBSNP_ENV="$DBSNP"
    export TMP_ENV="$TMPDIR"
    export INPUT_ENV="$PREP"

    # TSV of (chr, range) — xargs -L 1 reads one line per call, whitespace
    # splits the two fields into $1, $2.
    : > "$TMPDIR/contigs.tsv"
    for chr in "${CONTIGS[@]}"; do
        printf '%s\t%s\n' "$chr" "${CONTIG_RANGE[$chr]}" >> "$TMPDIR/contigs.tsv"
    done

    # Per-worker bcftools runs single-threaded — WORKERS already equals
    # the core count, so passing --threads here would oversubscribe.
    xargs -P "$WORKERS" -L 1 -a "$TMPDIR/contigs.tsv" bash -c '
        chr="$1"
        range="$2"
        safe="${chr//[^A-Za-z0-9_.-]/_}"
        bcftools annotate -a "$DBSNP_ENV" -c ID -r "$range" \
            -O z -o "$TMP_ENV/part.${safe}.vcf.gz" "$INPUT_ENV"
    ' _

    # Concat in original contig order. Files don't overlap, so default
    # mode is fine (no --allow-overlaps / no resort needed).
    : > "$TMPDIR/concat.txt"
    for chr in "${CONTIGS[@]}"; do
        safe="${chr//[^A-Za-z0-9_.-]/_}"
        echo "$TMPDIR/part.${safe}.vcf.gz" >> "$TMPDIR/concat.txt"
    done

    bcftools concat --threads "$THREADS" -f "$TMPDIR/concat.txt" \
        -O z -o "$OUTPUT"
fi

bcftools index -t --threads "$THREADS" "$OUTPUT"

WITH_ID_AFTER=$(
    bcftools view -H "$OUTPUT" \
    | awk '{if($3!="" && $3!=".") k++} END{print k+0}'
)
unset DBSNP_ENV TMP_ENV INPUT_ENV 2>/dev/null || true
ADDED=$((WITH_ID_AFTER - WITH_ID_BEFORE))
# Explicit </dev/null + exit: awk with only BEGIN in $( ) would otherwise
# block on stdin and silently produce no output.
RATE=$(awk -v a="$WITH_ID_AFTER" -v t="$TOTAL" 'BEGIN{
    if (t > 0) printf "%.1f", (a/t)*100; else printf "0.0"
    exit
}' < /dev/null)

printf "Done   : %s\n" "$OUTPUT"
printf "         with ID after: %d (+%d new)\n" "$WITH_ID_AFTER" "$ADDED"
printf "         annotation rate: %s%%\n" "$RATE"

if [[ "$TOTAL" -gt 100 && "$ADDED" -eq 0 ]]; then
    echo "WARNING: zero new rsIDs assigned. Check positions or normalization." >&2
    exit 2
fi
