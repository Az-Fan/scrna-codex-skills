"""Test isolated compact GSEA review without performing a new test."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ENTRY = Path(__file__).resolve().parents[1] / "skills/07-scrna-pathway-enrichment/scripts/run.py"


class CompactReview(unittest.TestCase):
    def test_selection_and_missing_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            table = root / "input.tsv"
            with table.open("w") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow("ID Description database method population comparison_id NES p.adjust core_enrichment".split())
                for gene_set, nes, q in [("A", 2, .001), ("B", 1, .01), ("C", -2, .02),
                                         ("D", 1, .4), ("E", "NA", .001)]:
                    writer.writerow([gene_set, gene_set, "HALLMARK", "GSEA", "P", "t", nes, q, "1/2/3"])
            config = root / "review.json"
            config.write_text(json.dumps({"output_dir": tmp, "compact": {
                "table": str(table), "comparisons": ["t", "absent"],
                "focus": {"HALLMARK:D": "D", "HALLMARK:F": "F"}}}))
            cmd = [sys.executable, str(ENTRY), "--stage", "compact", "--config", str(config)]
            subprocess.run(cmd, check=True)
            out = root / "compact"
            self.assertFalse(out.exists())
            subprocess.run(cmd + ["--execute"], check=True)
            with (out / "tables/representative_pathways.tsv").open() as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual({row["key"] for row in rows}, {"HALLMARK:" + i for i in "ACDF"})
            self.assertTrue(all(not r["NES"] for r in rows if r["comparison"] == "absent"))
            self.assertEqual(len(list((out / "figures").glob("*.pdf"))), 1)
            self.assertTrue((out / "supplement/gsea.tsv.gz").is_file())


if __name__ == "__main__":
    unittest.main()
