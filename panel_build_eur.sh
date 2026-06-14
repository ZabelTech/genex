#!/bin/bash
# Build a full-sites EUR 1000G GRCh37 reference panel for the PRS distribution phase.
# Same source as the existing panel (data/1000g_large/_worker.sh). Per chrom: download the
# full-sample chrom VCF to internal /tmp (keeps USB I/O sequential-write-only), subset to
# EUR's 503 samples keeping ALL sites, index, delete the source. Then concat 1-22 into one
# panel. Resumable: skips chroms already finished. Logs to $OUT/panel_build.log.
set -u
cd /media/old/home/robert/robert/annotate
OUT=/mnt/prs/1000g_eur
SCRATCH=/tmp
SAMPLES=data/1000g_large/samples.panel
EUR="$OUT/eur_samples.txt"
BASE="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
LOG="$OUT/panel_build.log"
mkdir -p "$OUT"
say(){ echo "$(date +%T) $*" >> "$LOG"; }

awk -F'\t' 'NR>1 && $3=="EUR"{print $1}' "$SAMPLES" > "$EUR"
say "START EUR panel build; EUR samples: $(wc -l < "$EUR"); chr1-22"

for N in $(seq 1 22); do
  OUTC="$OUT/chr$N.eur.vcf.gz"
  if [ -s "$OUTC" ] && [ -s "$OUTC.tbi" ]; then say "chr$N already done"; continue; fi
  URL="$BASE/ALL.chr${N}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  SRC="$SCRATCH/src_$N.vcf.gz"
  say "chr$N: downloading"
  if ! curl -sSL --retry 3 --max-time 5400 -o "$SRC" "$URL"; then
    say "chr$N: DOWNLOAD FAILED"; rm -f "$SRC"; continue
  fi
  say "chr$N: subsetting to EUR ($(du -h "$SRC" 2>/dev/null | cut -f1) src)"
  if bcftools view -S "$EUR" --force-samples -Oz -o "$OUTC" "$SRC" && bcftools index -t "$OUTC"; then
    say "chr$N: done ($(du -h "$OUTC" 2>/dev/null | cut -f1))"
  else
    say "chr$N: SUBSET FAILED"; rm -f "$OUTC" "$OUTC.tbi"
  fi
  rm -f "$SRC"
done

MISSING=0
for N in $(seq 1 22); do [ -s "$OUT/chr$N.eur.vcf.gz" ] || MISSING=1; done
if [ "$MISSING" = "0" ]; then
  say "concatenating chr1-22 -> panel.eur.vcf.gz"
  FILES=""; for N in $(seq 1 22); do FILES="$FILES $OUT/chr$N.eur.vcf.gz"; done
  if bcftools concat -Oz -o "$OUT/panel.eur.vcf.gz" $FILES && bcftools index -t "$OUT/panel.eur.vcf.gz"; then
    say "DONE: panel.eur.vcf.gz ($(du -h "$OUT/panel.eur.vcf.gz" 2>/dev/null | cut -f1))"
  else
    say "CONCAT FAILED"
  fi
else
  say "INCOMPLETE: some chroms missing — fix and re-run (resumable)"
fi
