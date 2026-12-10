# Decisions: allele-frequencies (binding)

Taken by the orchestrator on the research's judgement calls.

- **D1. Source: 1000 Genomes phase 3 sites only.** No dbSNP `FREQ` (no ancestry
  breakdown, and the split rows in the existing cache cannot be mapped to their
  allele), no gnomAD (0.5 TB for GRCh37, no South Asian group).
- **D2. Lookup: pure-Python streaming join** per contig against the prepared file.
  No bcftools at per-genome time, no prebuilt 6.8 GB catalog.
- **D3. Storage: rows only for variants seen** in the reference set, in a new table
  `variant_freq` in the genome's `result.sqlite`. "Not seen" versus "no reference
  for this contig" is derived from the set of contigs the build recorded as covered.
- **D4. Duplicate reference records** for the same chrom/pos/ref/alt: keep the one
  with the highest allele count and count the collisions in the build output.
- **D5. Bands:** common ≥ 5%, low-frequency 1–5%, rare 0.1–1%, very rare < 0.1%
  (including AC=0 records, labelled as such), not seen. The thresholds are named
  constants in one place.
- **D6. chrM (and any contig the file does not carry) has no reference data in v1**
  and reports `no_reference`; it is never counted as "not seen".
- **D7. Wording:** "not seen among 2,504 people in the 1000 Genomes reference set";
  the word "novel" is not used anywhere, and the indel caveat accompanies every
  not-seen count.
- **D8. Existing genomes** get the table by running the build script once per
  genome at deploy (documented in `DEPLOY.md`); until then every consumer reports
  `not_built` plainly.
- **D9. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D10. The population view in `genome_summary` is shown whenever a
  superpopulation is inferred**, with the inference confidence beside the counts.
  No confidence threshold. (Settles the spec reviewer's escalation.)
- **D11. No headline view in this stream.** The overall (global) and the
  population counts are reported side by side, unranked; stream S7 decides which
  one any ranking uses. (Settles the spec reviewer's escalation.)
