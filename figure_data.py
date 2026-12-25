"""Extract aggregate GWAS results only. Emit headerless plot records on stdout."""
import argparse
import csv
import gzip
from math import isclose
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import zipfile

PANELS = {
    "matched": ("2025_0323_hd_pred", "Blood_matched", "Blood_matched"),
    "coarse": ("2025_0323_sg_pred", "Blood_all", "Blood_all"),
    "single": ("2025_0323_sg_pred", "K562_GM12878_ovl", "K562_GM12878_linking"),
    "lines": ("2025_0323_scE2G_versus_bulk", "K562_GM12878_ovl", "K562_GM12878_linking"),
}


def encode(path):
    with zipfile.ZipFile(path) as z:
        strings = ["".join(n.itertext()) for n in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for i, kind in [(1, "overlap"), (2, "link")]:
            data = ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml")).find("{*}sheetData")
            for row in data[1:]:
                r = {c.get("r").rstrip("0123456789"): strings[int(v)] if c.get("t") == "s" else v
                     for c in row if (v := c.findtext("{*}v")) is not None}
                if "A" not in r:
                    continue
                x, y, dx, dy = [float(r[k]) for k in ("DBEC" if i == 1 else "DCFE")]
                yield ["encode", kind, r["A"], x, y, x-dx, x+dx, y-dy, y+dy,
                       "NA" if i == 1 else r["B"], "NA"]


def records(root, panel, methods=()):
    _, ov, link = PANELS[panel]
    plots = root / "plots"
    tables = plots / "thresholdedPerformanceComparison"
    for kind, path in [
        ("curve", plots / "enrichmentRecallCurves" / f"{ov}.values.tsv.gz"),
        ("overlap", tables / f"{ov}.variantOverlap.tsv"),
        ("link", tables / f"{link}.geneLinking.tsv"),
    ]:
        with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                method = r["method"]
                if methods and method not in methods:
                    continue
                label = kind
                if kind == "curve":
                    if r["trait"] != "all_matched" or r["biosample"] != "all_matched":
                        continue
                    if float(r["threshold"]) == float(r["score_threshold"]):
                        label = "chosen"
                    elif method == "AG2_release":
                        continue
                    elif int(r["n_points"]) <= 2:
                        if not float(r["threshold"]):
                            continue
                        label = "binary"
                if kind == "link":
                    if r["intersectPoPS"] not in ("TRUE", "FALSE"):
                        continue
                    label = "pops" if r["intersectPoPS"] == "TRUE" else "link"
                y, ci, n = (("precision", "precision", "nCredibleSetsTotal") if kind == "link"
                            else ("enrichment", "enr", "nVariantsTotal"))
                yield [panel, label, method, r["recall"], r[y], r["CI_recall_low"],
                       r["CI_recall_high"], r[f"CI_{ci}_low"], r[f"CI_{ci}_high"],
                       r[n], r.get("threshold", "NA")]


def overlay(archive, root, panel, method):
    def summary(source, key):
        result = {}
        for row in records(source, panel, [key]):
            if row[1] in {"chosen", "link", "pops"}:
                if row[1] in result:
                    raise ValueError(f"Duplicate {row[1]} for {key}")
                result[row[1]] = tuple(map(float, [row[3], row[4], row[9]]))
        if len(result) != 3:
            raise ValueError(f"Missing operating points for {key} in {panel}")
        return result

    ref = summary(archive / PANELS[panel][0], "scE2G_multiome")
    baseline = summary(root, "scE2G_multiome")
    candidate = summary(root, method)
    for kind, expected in ref.items():
        if not all(isclose(x, y, abs_tol=1e-12) for x, y in zip(expected, baseline[kind])):
            raise ValueError(f"Baseline mismatch for {kind} in {panel}")
        if candidate[kind][-1] != expected[-1]:
            raise ValueError(f"Unequal denominators for {method} in {kind}")
    yield from records(root, panel, [method])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--table7", type=Path)
    parser.add_argument("--overlay", nargs=3, action="append", default=[],
                        metavar=("PANEL", "RESULTS", "METHOD"))
    args = parser.parse_args()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if args.archive:
        for panel, (folder, _, _) in PANELS.items():
            out.writerows(records(args.archive / folder, panel))
    if args.table7:
        out.writerows(encode(args.table7))
    for panel, root, method in args.overlay:
        if not args.archive:
            parser.error("--overlay requires --archive to verify the reference points")
        out.writerows(overlay(args.archive, Path(root), panel, method))
