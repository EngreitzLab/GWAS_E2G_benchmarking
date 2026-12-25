import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from figure_data import overlay, records
from prepare_models import write


class TestPlotData(unittest.TestCase):
    def test_release_and_candidate(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            er = root / "plots/enrichmentRecallCurves"
            pr = root / "plots/thresholdedPerformanceComparison"
            er.mkdir(parents=True)
            pr.mkdir()
            models = ["AG2_release", "Candidate", "scE2G_multiome"]
            base = dict(recall=.1, CI_recall_low=.08, CI_recall_high=.12)
            overlap = dict(**base, enrichment=4, CI_enr_low=3, CI_enr_high=5, nVariantsTotal=100)
            link = dict(**base, precision=.4, CI_precision_low=.3, CI_precision_high=.5,
                        nCredibleSetsTotal=30)
            write(pr / "Blood_matched.variantOverlap.tsv",
                  [dict(**overlap, method=m) for m in models])
            write(pr / "Blood_matched.geneLinking.tsv",
                  [dict(**link, method=m, intersectPoPS=flag)
                   for m in models for flag in ["TRUE", "FALSE"]])
            temp = er / "toy.tsv"
            write(temp, [dict(**overlap, method=m, threshold=t, score_threshold=0,
                              n_points=3, trait=trait, biosample="all_matched")
                         for m in models for t in [0, .3, .6] for trait in ["all_matched", "Lym"]])
            with gzip.open(er / "Blood_matched.values.tsv.gz", "wb") as stream:
                stream.write(temp.read_bytes())
            for model in models:
                rows = list(records(root, "matched", [model]))
                self.assertEqual({r[2] for r in rows}, {model})
                kinds = [r[1] for r in rows]
                self.assertEqual(kinds.count("curve"), 0 if model == "AG2_release" else 2)
                for kind in ("chosen", "overlap", "link", "pops"):
                    self.assertEqual(kinds.count(kind), 1)
            (root / "2025_0323_hd_pred").mkdir()
            (root / "2025_0323_hd_pred/plots").symlink_to(root / "plots")
            self.assertEqual(len(list(overlay(root, root, "matched", "AG2_release"))), 4)
            table = pr / "Blood_matched.geneLinking.tsv"
            table.write_text(table.read_text().replace("30\tAG2_release", "29\tAG2_release"))
            with self.assertRaisesRegex(ValueError, "Unequal denominators"):
                list(overlay(root, root, "matched", "AG2_release"))

