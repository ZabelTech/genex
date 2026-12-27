"""Sex consistency checks and messages shared by summary, clinical and lineage reads."""

from collections.abc import Mapping

from .schemas import SexCheck

# Sex-check bands (D8). With two X chromosomes the het share among non-reference calls
# on non-PAR X is expected near the autosomal share (ratio near 1); with one X every het
# call is a diploid-calling artefact (paralogous / X-transposed regions), measured 0.28 on
# the one male genome available. The edges leave a wide gap either side of that single
# measurement and chrY must agree. Bands rest on one male genome plus this reasoning, are
# reported as "inferred" only, and never alter any other result.
X_RATIO_MALE_MAX = 0.4
X_RATIO_FEMALE_MIN = 0.7
Y_CALLS_MALE_MIN = 1000
NO_RSID_NOTE = ("variants not matched to a dbSNP record by the annotation step; this "
                 "includes genuinely uncatalogued variants and annotation misses, so it "
                 "is not a count of novel or private mutations.")


def _sex_kind(recorded: str | None) -> str:
    r = (recorded or "").strip().lower()
    if not r:
        return "missing"
    return "male" if r in ("m", "male") else "female" if r in ("f", "female") else "other"


def sex_check(sx: Mapping[str, int], recorded: str | None) -> SexCheck:
    """Inferred sex from non-PAR X het share vs autosomes and the non-PAR chrY row
    count (spec 1.4). A heuristic hint beside the recorded value, never a label."""
    x_called = sx["x_het"] + sx["x_homalt"] + sx["x_hap"]
    a_called = sx["a_het"] + sx["a_homalt"]
    ratio = None
    if x_called and a_called and sx["a_het"]:
        ratio = round((sx["x_het"] / x_called) / (sx["a_het"] / a_called), 3)
    y = sx["y_calls"]
    if sx["x_rows"] == 0:
        inferred = None
    elif ratio is None:
        inferred = "undetermined"
    elif ratio < X_RATIO_MALE_MAX and y >= Y_CALLS_MALE_MIN:
        inferred = "male"
    elif ratio >= X_RATIO_FEMALE_MIN and y < Y_CALLS_MALE_MIN:
        inferred = "female"
    else:
        inferred = "undetermined"
    kind = _sex_kind(recorded)
    rec = recorded if (recorded or "").strip() else None
    I = inferred
    if kind in ("male", "female"):
        if I in ("male", "female"):
            note = (f"inferred sex ({I}) matches the recorded sex" if I == kind else
                    f"inferred sex ({I}) differs from the recorded sex ({kind}); the "
                    "inference is heuristic (X heterozygosity and chrY call count), so "
                    "treat a mismatch as a prompt to check the sample, not as a finding")
        elif I == "undetermined":
            note = (f"recorded sex is {kind}; the chrX/chrY signal is ambiguous, so it "
                    "can neither confirm nor contradict it")
        else:
            note = f"recorded sex is {kind}; the genome has no chrX rows to infer from"
    elif kind == "other":
        if I in ("male", "female"):
            note = (f"recorded sex '{rec}' is not recognised; inferred sex from "
                    f"chrX/chrY is {I} (heuristic)")
        elif I == "undetermined":
            note = f"recorded sex '{rec}' is not recognised; the chrX/chrY signal is ambiguous"
        else:
            note = (f"recorded sex '{rec}' is not recognised and the genome has no "
                    "chrX rows to infer from")
    else:
        if I in ("male", "female"):
            note = ("no sex recorded for this genome; inferred sex from chrX/chrY is "
                    f"{I} (heuristic)")
        elif I == "undetermined":
            note = "no sex recorded for this genome; the chrX/chrY signal is ambiguous"
        else:
            note = ("no sex recorded for this genome and it has no chrX rows to infer "
                    "from")
    consistent = (I == kind) if kind in ("male", "female") and I in ("male", "female") \
        else None
    return SexCheck(recorded=rec, inferred=I, x_het_ratio=ratio, y_calls=y,
                    x_haploid_calls=sx["x_hap"], consistent=consistent, note=note)


LIVE_NOTE = ("variant statistics were computed live because they are not precomputed "
              "for this genome (or are out of date); run `python "
              "build_genome_summary.py --genome <path>` to precompute them")
