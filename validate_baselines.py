"""Compare a new run's primary metrics against archived matched outputs."""
import argparse
from math import isclose
from pathlib import Path

from prepare_models import rows


def metrics(root, panel, method, linking):
    if panel == "blood":
        comparison = "Blood_matched"
    else:
        comparison = "K562_GM12878_" + ("linking" if linking else "ovl")
    suffix = "geneLinking" if linking else "variantOverlap"
    path = root / "plots/thresholdedPerformanceComparison" / f"{comparison}.{suffix}.tsv"
    records = [r for r in rows(path) if r["method"] == method]
    fields = (["nCredibleSetsTotal", "recall", "precision"] if linking else
              ["nVariantsTotal", "nVariantsOverlappingEnhancers", "nCommonVariantsTotal",
               "nCommonVariantsOverlappingEnhancers", "recall", "enrichment"])
    expected = ["FALSE", "TRUE"] if linking else ["NA"]
    if sorted(r.get("intersectPoPS", "NA") for r in records) != expected:
        raise ValueError(f"Unexpected {method} rows in {path}")
    return {(r.get("intersectPoPS", "NA"), k): float(r[k]) for r in records for k in fields}


def validate(panel, archive, current):
    methods = ["scE2G_multiome"]
    if panel == "lines":
        methods.append("DNase_ENCODE_rE2G")
    for method in methods:
        for linking in (False, True):
            reference = metrics(archive, panel, method, linking)
            observed = metrics(current, panel, method, linking)
            for key, value in reference.items():
                if not isclose(value, observed[key], rel_tol=1e-10, abs_tol=1e-12):
                    raise ValueError(f"{method} {key}: expected {value}, got {observed[key]}")
        print(f"{method} matched archived overlap and linking metrics")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=["lines", "blood"])
    parser.add_argument("archive", type=Path)
    parser.add_argument("current", type=Path)
    args = parser.parse_args()
    validate(args.panel, args.archive, args.current)
