"""Per-study (study, h5ad, annotation dir) for the F1 scripts.

Default: <h5ad_dir>/<s>/<s>.h5ad and <annotation_dir>/<s> for each study given (the v2.1.2 layout).
If PSY_COHORTS names a TSV of study, h5ad, annotation dir (no header), its rows are used instead,
so cohorts from different downloads and annotation runs can be combined (ten-cohort v2.2.0 run, 2026-12)."""
import os


def cohort_paths(h5ad_dir, annotation_dir, studies):
    f = os.environ.get("PSY_COHORTS")
    if not f:
        return [(s, os.path.join(h5ad_dir, s, f"{s}.h5ad"), os.path.join(annotation_dir, s)) for s in studies]
    return [tuple(line.rstrip("\n").split("\t")) for line in open(f) if line.strip()]
