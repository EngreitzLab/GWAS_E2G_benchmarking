import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml
import prepare_models as pm
from validate_baselines import validate


class TestPanels(unittest.TestCase):
    def test_regression(self):
        with tempfile.TemporaryDirectory() as folder:
            archive, current = Path(folder) / "old", Path(folder) / "new"
            for root in (archive, current):
                plots = root / "plots/thresholdedPerformanceComparison"
                plots.mkdir(parents=True)
                pm.write(plots / "Blood_matched.variantOverlap.tsv", [
                    dict(method="scE2G_multiome", nVariantsTotal=2, nVariantsOverlappingEnhancers=1,
                         nCommonVariantsTotal=4, nCommonVariantsOverlappingEnhancers=1,
                         recall=0.5, enrichment=2)])
                link = plots / "Blood_matched.geneLinking.tsv"
                pm.write(link, [dict(method="scE2G_multiome", intersectPoPS=flag,
                                     nCredibleSetsTotal=2, recall=0.5, precision=1)
                                for flag in ("TRUE", "FALSE")])
            validate("blood", archive, current)
            link.write_text(link.read_text().replace("0.5", "0.4"))
            with self.assertRaisesRegex(ValueError, "recall"):
                validate("blood", archive, current)

    def test_baseline_only(self):
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            (tmp / "config").symlink_to(pm.ROOT / "config")
            argv = ["prepare_models.py", "lines", "--run", "baseline", "--scratch", folder,
                    "--background", str(pm.ROOT / "README.md"), "--baseline", "scE2G_multiome",
                    "--baseline", "DNase_ENCODE_rE2G"]
            with patch.object(pm, "ROOT", tmp), patch.object(sys, "argv", argv), \
                    patch.object(pm, "check") as check:
                pm.main()
                self.assertEqual(check.call_count, 4)
                cfg = yaml.safe_load((tmp / "runs/baseline/config.yml").read_text())
                self.assertEqual(cfg["methods"], ["scE2G_multiome", "DNase_ENCODE_rE2G"])

    def test_configs(self):
        for panel, count in [("lines", 2), ("blood", 23)]:
            with self.subTest(panel=panel), tempfile.TemporaryDirectory() as folder:
                tmp = Path(folder)
                (tmp / "config").symlink_to(pm.ROOT / "config")
                for sample in pm.panel(panel)[1]:
                    with gzip.open(tmp / f"{sample}.tsv.gz", "wt") as f:
                        f.write("chr\tstart\tend\tTargetGene\tScore\tOther\nchrToy\t1\t5\tToy\t0.5\t1\n")
                argv = ["prepare_models.py", panel, "--run", "test", "--scratch", folder,
                        "--background", str(pm.ROOT / "README.md"),
                        "--model", "AG2", "Score", "0.4", folder,
                        "--model", "Candidate", "Other", "0.1", folder]
                with patch.object(pm, "ROOT", tmp), patch.object(sys, "argv", argv):
                    pm.main()
                    cfg = yaml.safe_load((tmp / "runs/test/config.yml").read_text())
                    self.assertEqual(cfg["methods"], ["AG2", "Candidate"])
                    self.assertEqual(len(pm.rows(Path(cfg["predictionsTable"]))), count)
                    with self.assertRaises(FileExistsError):
                        pm.main()
                    argv[-1] = str(tmp / "missing")
                    with self.assertRaises(FileNotFoundError):
                        pm.main()
                    argv[-1] = folder
                    argv[-3] = "bad_column"
                    with self.assertRaises(ValueError):
                        pm.main()
