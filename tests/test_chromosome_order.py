"""Exercise the workflow's background overlap rule with prebuilt intermediates."""
import gzip
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


WORKFLOW = Path(__file__).resolve().parents[1] / "workflow"
ORDER = ("chr1", "chr2", "chr10")
LEXICAL = ("chr1", "chr10", "chr2")
OUTPUT = "results/toy/variant_overlap/bgOverlap.enhancerSetSize.thresholdedPredictions.tsv"


def write_bed(path, chromosomes, extra=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as bed:
        for chrom in chromosomes:
            bed.write(f"{chrom}\t1\t2{extra}\n")


class ChromosomeOrderTest(unittest.TestCase):
    def run_rule(self, sample=ORDER, group=ORDER):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "sizes").write_text("".join(f"{chrom}\t100\n" for chrom in ORDER))
            write_bed(root / "scratch/variants/bgVariants.distalNoncoding.bed.gz", ORDER, "\trs")
            write_bed(root / "scratch/toy/biosamples/A/enhancerPredictions.thresholded.bed.gz",
                      sample, "\tA\tgene\t0.5")
            write_bed(root / "scratch/toy/biosampleGroups/ALL/enhancerPredictions.thresholded.merged.bed.gz",
                      group)
            # Use the real rule without requiring a full prediction dataset.
            (root / "Snakefile").write_text(f"""
SCRATCH_DIR = "scratch"
RESULTS_DIR = "results"
SCRIPTS_DIR = "{WORKFLOW}/scripts"
ENV_DIR = "{WORKFLOW}/envs"
config.update(chrSizes="sizes", traitGroups={{}}, thresholdPval=0.05)
methods_config = dict(biosamples=["A"], biosampleGroups=["ALL"])
determine_mem_mb = 100
def get_col2_from_col1(table, key, method, column):
    return table[column]

include: "{WORKFLOW}/rules/overlap_variants_predictions.smk"
""")
            # Support BSD zcat platforms without overriding Snakemake's strict shell mode.
            zcat = root / "zcat"
            zcat.write_text('#!/bin/sh\nexec gzip -dc "$@"\n')
            zcat.chmod(0o700)
            result = subprocess.run(["snakemake", "--cores", "1", OUTPUT], cwd=root,
                                    env=dict(os.environ, PATH=tmp + os.pathsep + os.environ["PATH"]),
                                    text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            output = root / OUTPUT
            return result, output.read_text() if output.exists() else None

    def test_reference_order(self):
        result, output = self.run_rule()
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(output.split(), [
            "biosample", "bp_enhancers", "bg_variant_count", "A", "3", "3", "ALL", "3", "3"
        ])

    def test_wrong_order_fails_without_leaving_counts(self):
        for source in ("sample", "group"):
            with self.subTest(source=source):
                result, output = self.run_rule(**{source: LEXICAL})
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("sort order", result.stdout)
                self.assertIsNone(output)


if __name__ == "__main__":
    unittest.main()
