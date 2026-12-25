"""Exercise the archived DAG with tiny synthetic prediction files, without scoring."""
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

from prepare_models import ROOT, panel

for name in ("lines", "blood"):
    with tempfile.TemporaryDirectory() as folder:
        for sample in panel(name)[1]:
            with gzip.open(Path(folder) / f"{sample}.tsv.gz", "wt") as handle:
                handle.write("chr\tstart\tend\tTargetGene\tScore\nchrToy\t1\t5\tToy\t0.5\n")
        bg = Path(folder) / "background.bed"
        bg.write_text("chrToy\t1\t2\n")
        cfg = subprocess.check_output([
            sys.executable, "prepare_models.py", name, "--run", "smoke_" + Path(folder).name,
            "--scratch", folder, "--background", str(bg),
            "--model", "ToyA", "Score", "0.3", folder,
            "--model", "AG2_release", "Score", "0", folder,
        ], text=True, cwd=ROOT).strip()
        subprocess.run(["snakemake", "all", "--cores", "1", "--dry-run", "--quiet",
                        "--configfile", cfg], check=True, cwd=ROOT)
        if name == "blood":
            target = Path(cfg).parent / "results/plots/thresholdedPerformanceComparison/Blood_matched.scatter.pdf"
            subprocess.run(["snakemake", str(target), "--cores", "1", "--dry-run", "--quiet",
                            "--configfile", cfg], check=True, cwd=ROOT)
        print(f"{name} dry run passed")
