import gzip
from pathlib import Path
import tempfile
import unittest

import polars as pl

from ag2_links import CONDITIONS, export
from prepare_models import rows


class TestRelease(unittest.TestCase):
    def test_export(self):
        with tempfile.TemporaryDirectory() as folder:
            src = Path(folder) / "toy.parquet"
            dest = Path(folder) / "release"
            conditions = sorted(set(CONDITIONS.values()))
            self.assertEqual(len(conditions), 22)
            toy = pl.DataFrame({"condition": conditions}).with_columns(
                biosample_name=pl.col("condition"), chromosome=pl.lit("chrToy"),
                enhancer_start=1, enhancer_end=4, gene_name=pl.lit("Toy"), gradient_score=0.2)
            toy.slice(1).write_parquet(src)
            with self.assertRaisesRegex(ValueError, "Missing"):
                export(src, dest)
            toy.with_columns(gradient_score=float("nan")).write_parquet(src)
            with self.assertRaisesRegex(ValueError, "Invalid"):
                export(src, dest)
            pl.concat([toy, toy.with_columns(gradient_score=0.8)]).with_columns(
                pl.col(pl.String).cast(pl.Categorical)).write_parquet(src)
            export(src, dest)
            mapping = rows(dest / "mapping.tsv")
            self.assertEqual(len(mapping), 23)
            for record in mapping:
                self.assertEqual(record["pairs"], "1")
                with gzip.open(dest / (record["sample"] + ".tsv.gz"), "rt") as handle:
                    self.assertEqual(handle.read().splitlines(), [
                        "chr\tstart\tend\tTargetGene\tgradient_score", "chrToy\t1\t4\tToy\t0.8"])
            with self.assertRaises(FileExistsError):
                export(src, dest)
