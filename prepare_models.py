"""Build a fresh GWAS comparison from Maya's archived run configs."""
import argparse
import csv
import gzip
import math
from pathlib import Path
import re

import yaml

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "config/mine"


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, records):
    with path.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def panel(name):
    source = "hd_pred" if name == "blood" else "sc_bulk"
    cfg = yaml.safe_load((ARCHIVE / f"config_{source}.yml").read_text())
    comparisons = rows(ROOT / cfg["comparisonsTable"])
    groups = cfg["biosampleGroups"]
    needed = {row["biosample"] for row in comparisons}
    cfg["biosampleGroups"] = {k: v for k, v in groups.items() if k in needed}
    samples = sorted({s for key in needed for s in groups.get(key, [key])})
    return cfg, samples


def check(path, score):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        cols = stream.readline().lstrip("#").rstrip("\r\n").split("\t")
        for col in ("chr", "start", "end", "TargetGene", score):
            if cols.count(col) != 1:
                raise ValueError(f"{path} needs exactly one {col} column")
        first = stream.readline().rstrip("\r\n").split("\t")
        if len(first) != len(cols) or not math.isfinite(float(first[cols.index(score)])):
            raise ValueError(f"Missing or invalid first score in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=["blood", "lines"])
    parser.add_argument("--run", help="fresh directory name under runs/")
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--background", type=Path)
    parser.add_argument("--baseline", action="append", default=[])
    parser.add_argument("--march-atac", action="store_true",
                        help="Use March 2025 scATAC files for scE2G_ATAC and scABC")
    parser.add_argument("--model", action="append", nargs=4, default=[],
                        metavar=("ID", "COLUMN", "CUTOFF", "DIRECTORY"))
    args = parser.parse_args()
    cfg, samples = panel(args.panel)
    if not args.run:
        print("\n".join(samples))
        return
    if not (args.model or args.baseline) or not args.scratch or not re.fullmatch(r"[\w-]+", args.run):
        parser.error("Supply --model or --baseline, --scratch and a simple run name")
    out = ROOT / "runs" / args.run
    paths = {s: {"biosample": s} for s in samples}
    archived = {r["biosample"]: r for r in rows(ROOT / cfg["predictionsTable"])}
    methods = {r["method"]: r for r in rows(ROOT / cfg["methodsTable"])}
    selected = []
    for key in args.baseline:
        if key not in methods or key in paths[samples[0]]:
            parser.error(f"Unknown or duplicate baseline {key}")
        selected.append(methods[key])
        for sample in samples:
            path = archived[sample].get(key)
            if args.march_atac and key in ("scE2G_ATAC", "scABC"):
                source = archived[sample]["scE2G_multiome"]
                if "2025_0318_" not in source or "/multiome_powerlaw_v3/" not in source:
                    parser.error(f"Unexpected March source for {sample}")
                path = source.replace("/multiome_powerlaw_v3/", "/scATAC_powerlaw_v3/")
            if not path:
                parser.error(f"No archived {key} for {sample}")
            paths[sample][key] = path
    for i, (key, score, cutoff, directory) in enumerate(args.model):
        if (not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", key)
                or key in methods or key in paths[samples[0]]
                or not re.fullmatch(r"[\w.-]+", score) or not math.isfinite(float(cutoff))):
            parser.error(f"Invalid method, cutoff or score column for {key}")
        color = ("#0072B2", "#E69F00", "#009E73", "#CC79A7")[i % 4]
        selected.append(dict(method=key, boolean="FALSE", inverse_predictor="FALSE",
                             pred_name_long=key, threshold=cutoff, score_col=score, color=color))
        for sample in samples:
            paths[sample][key] = str(Path(directory).resolve() / f"{sample}.tsv.gz")
    background = args.background or Path(cfg["bgVariants"])
    # Upstream shell commands interpolate paths without quoting.
    for path in [ROOT, args.scratch.resolve(), background.resolve(),
                 *(p for row in paths.values() for k, p in row.items() if k != "biosample")]:
        if not re.fullmatch(r"[A-Za-z0-9_./+-]+", str(path)):
            parser.error(f"Unsafe workflow path: {path}")
    if not background.is_file():
        parser.error(f"Missing background {background}")
    for row in paths.values():
        for method in selected:
            check(Path(row[method["method"]]), method["score_col"])
    cfg.update(baseDir=str(ROOT), scratchDir=str(args.scratch.resolve()),
               results=f"runs/{args.run}/results", bgVariants=str(background.resolve()),
               methods=[m["method"] for m in selected],
               methodsTable=str(out / "methods.tsv"), predictionsTable=str(out / "predictions.tsv"))
    out.mkdir(parents=True, exist_ok=False)
    write(out / "methods.tsv", selected)
    write(out / "predictions.tsv", list(paths.values()))
    (out / "config.yml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    print(out / "config.yml")


if __name__ == "__main__":
    main()
