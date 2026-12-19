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
[[ -s "$REF.fai" ]] || { echo "ERROR: missing or empty $REF.fai (run samtools faidx $REF)" >&2; exit 1; }
[[ "$REF" != *.gz || -f "$REF.gzi" ]] || {
    echo "ERROR: missing $REF.gzi (run samtools faidx $REF)" >&2
    exit 1
}
[[ -f "$DBSNP"   ]] || { echo "ERROR: dbSNP not found: $DBSNP (run setup.sh?)" >&2; exit 1; }
[[ -f "$DBSNP.tbi" || -f "$DBSNP.csi" ]] || {
    echo "ERROR: dbSNP missing index (.tbi/.csi). Run: bcftools index -t $DBSNP" >&2
    exit 1
}

OUTPUT="${OUTPUT_ARG:-${INPUT%.vcf*}.rsid.vcf.gz}"

# ─── Build + naming detection ─────────────────────────────────────────

# Read each header once. Keep the chr1/1 lengths and naming from its contig records.
contigs() {
    bcftools view -h "$1" | awk -F '[<,>]' '
        /^##contig=</ {
            name = len = ""
            for (i = 2; i <= NF; i++) {
                if ($i ~ /^ID=/) name = substr($i, 4)
                if ($i ~ /^length=[0-9]+$/) len = substr($i, 8)
            }
            if (name != "") print name "\t" len
        }'
}

detect_build() {
    case "$1" in
        248956422) echo "GRCh38" ;;
        249250621) echo "GRCh37" ;;
        "")        echo "UNKNOWN_NO_CONTIG" ;;
        *)         echo "UNKNOWN_LEN_$1" ;;
    esac
}

detect_chr_style() {
    awk -F '\t' '
        $1 ~ /^chr([0-9]+|X|Y|MT?)$/ { prefix = 1 }
        $1 ~ /^([0-9]+|X|Y|MT?)$/ { plain = 1 }
        END { print prefix ? (plain ? "mixed" : "chr") : "nochr" }' <<< "$1"
}

check_ref_lengths() {
    local source="$1"
    # dbSNP retains unused scaffold definitions after filtering to reference contigs.
    awk -F '\t' -v source="$source" '
        NR == FNR { ref[$1] = $2; next }
        !$1 { next }
        !($1 in ref) && (source == "input" || $1 ~ /^(chr)?1$/) {
            printf "ERROR: reference missing %s contig %s\n", source, $1 > "/dev/stderr"
            exit 1
        }
        ($1 in ref) && $2 != "" && $2 != ref[$1] {
            printf "ERROR: reference length mismatch for %s (%s %s, FASTA %s)\n", $1, source, $2, ref[$1] > "/dev/stderr"
            exit 1
        }' "$REF.fai" -
}

INPUT_CONTIGS=$(contigs "$INPUT")
DBSNP_CONTIGS=$(contigs "$DBSNP")
INPUT_BUILD=$(detect_build "$(awk -F '\t' '$1 ~ /^(chr)?1$/ {print $2; exit}' <<< "$INPUT_CONTIGS")")
DBSNP_BUILD=$(detect_build "$(awk -F '\t' '$1 ~ /^(chr)?1$/ {print $2; exit}' <<< "$DBSNP_CONTIGS")")
INPUT_STYLE=$(detect_chr_style "$INPUT_CONTIGS")
DBSNP_STYLE=$(detect_chr_style "$DBSNP_CONTIGS")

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
if [[ "$INPUT_STYLE" == mixed || "$DBSNP_STYLE" == mixed || "$INPUT_STYLE" != "$DBSNP_STYLE" ]]; then
    echo "ERROR: chromosome naming mismatch ($INPUT_STYLE vs $DBSNP_STYLE)" >&2
    exit 1
fi
check_ref_lengths input <<< "$INPUT_CONTIGS"
check_ref_lengths dbSNP <<< "$DBSNP_CONTIGS"

# ─── Stage 1: PASS-filter + normalize ─────────────────────────────────

echo "=== Stage 1: PASS-filter + normalize ==="
PREP="$TMPDIR/prepped.vcf.gz"
# Identify this local deployment, including replacements under the same name.
# Hash file metadata (not the 25 GB catalog) without publishing local paths.
bundle_version() {
    stat -Lc '%d:%i:%s:%y:%z' "$REF" "$DBSNP" | sha256sum | cut -d' ' -f1
}
BUNDLE=$(bundle_version)

# Carry the original ID through splitting as one escaped INFO string. Clear
# every working ID before either annotation path. No upload can supply the
# reserved header or INFO field, including records without an ID.
preserve_ids() {
    awk -v bundle="$BUNDLE" '
        BEGIN { FS = OFS = "\t" }
        function collision() {
            print "ERROR: reserved Genoscope identifier provenance field" > "/dev/stderr"
            exit 1
        }
        /^##GenoscopeDbSnpBundle=/ || /^##INFO=<ID=GENOSCOPE_ID[,>]/ { collision() }
        /^#CHROM/ {
            print "##GenoscopeDbSnpBundle=" bundle
            print "##INFO=<ID=GENOSCOPE_ID,Number=1,Type=String,Description=\"Percent-escaped submitted VCF ID (unverified). ID column contains only normalized dbSNP matches or dot for no match.\">"
        }
        !/^#/ {
            if ($8 ~ /(^|;)GENOSCOPE_ID([=;]|$)/) collision()
            if ($3 != ".") {
                gsub(/%/, "%25", $3)
                gsub(/;/, "%3B", $3)
                gsub(/,/, "%2C", $3)
                gsub(/=/, "%3D", $3)
                $8 = ($8 == "." ? "" : $8 ";") "GENOSCOPE_ID=" $3
                $3 = "."
            }
        }
        { print }'
}

# PASS says nothing about agreement with this FASTA. Fail the whole upload.
# Strip the site and alleles from the diagnostic before it reaches run.log.
# pipefail propagates other failures even if bcftools changes its wording.
bcftools view --threads "$THREADS" -f PASS -O v "$INPUT" \
    | preserve_ids \
    | bcftools norm --threads "$THREADS" -f "$REF" -m -any -c e \
        -O z -o "$PREP" 2>&1 \
    | awk '/^Reference allele mismatch/ {
               print "ERROR: reference allele mismatch during normalization"
               exit 3
           }
           { print }' >&2
bcftools index -t --threads "$THREADS" "$PREP"
echo

# ─── Stage 2: rsID annotation ─────────────────────────────────────────

echo "=== Stage 2: rsID annotation ==="

TOTAL=$(bcftools index -n "$PREP")
printf "Variants after PASS+norm: %d\n" "$TOTAL"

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

# Require compatible REF and ALT. "some" also handles a catalog with the
# matching ALT among multiple alleles at this site.
if [[ "$N_CONTIGS" -le 1 || "$WORKERS" -le 1 ]]; then
    REGIONS=""
    for chr in "${CONTIGS[@]}"; do
        REGIONS+="${CONTIG_RANGE[$chr]},"
    done
    REGIONS="${REGIONS%,}"
    echo "Annotating (single pass, $N_CONTIGS contig(s), region: $REGIONS)..."
    bcftools annotate --threads "$THREADS" -a "$DBSNP" --pair-logic some -c ID \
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
        bcftools annotate -a "$DBSNP_ENV" --pair-logic some -c ID -r "$range" \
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

if [[ "$(bundle_version)" != "$BUNDLE" ]]; then
    echo "ERROR: reference bundle changed during annotation" >&2
    exit 1
fi
bcftools index -t --threads "$THREADS" "$OUTPUT"

# Count rows with a canonical catalog rsID once, including merged records.
ADDED=$(
    bcftools view -H "$OUTPUT" \
    | awk '$3 ~ /(^|;)rs[1-9][0-9]*(;|$)/ { k++ } END { print k+0 }'
)
unset DBSNP_ENV TMP_ENV INPUT_ENV 2>/dev/null || true
# Explicit </dev/null + exit: awk with only BEGIN in $( ) would otherwise
# block on stdin and silently produce no output.
RATE=$(awk -v a="$ADDED" -v t="$TOTAL" 'BEGIN{
    if (t > 0) printf "%.1f", (a/t)*100; else printf "0.0"
    exit
}' < /dev/null)

printf "Done   : %s\n" "$OUTPUT"
printf "         matched dbSNP rows: %d (+%d new)\n" "$ADDED" "$ADDED"
printf "         annotation rate: %s%%\n" "$RATE"

if [[ "$TOTAL" -gt 100 && "$ADDED" -eq 0 ]]; then
    echo "WARNING: zero new rsIDs assigned. Check positions or normalization." >&2
    exit 2
fi
