"""Run with python -B development/ont_qc/test_stats.py in the ONT scan environment."""
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"py_scripts"))
from ont_read_stats import read_metrics
from ont_read_report import summarize, parse_model


class Reads(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name)

    def test_concatenated_gzip_and_quality(self):
        raw = (gzip.compress(b"@r1 runid=a\nAA\n+\n!I\n") +
               gzip.compress(b"@r2 runid=b\r\nACGT\r\n+\r\n5555\r\n"))
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as fh:
            read_metrics(fh, self.out, "mix", 1, 3)
        with np.load(self.out/"metrics.npz") as data:
            np.testing.assert_allclose(data["q"], [-10*np.log10(.50005),20])
            np.testing.assert_array_equal(data["bp"], [2,4])
        self.assertEqual(len((self.out/"sources.tsv").read_text().splitlines()), 3)
        self.assertEqual(json.loads((self.out/"scan.json").read_text())["sample_reads"], 1)

    def test_malformed(self):
        for raw in (b"", b"@a\nAC\n+\n!", b"@a\nN\n+\n \n", b"@b\nT\n-\n!",
                    b"@b\nX\n+\n!", b"a\nT\n+\n!"):
            with self.subTest(raw=raw), self.assertRaises(ValueError):
                read_metrics(io.BytesIO(raw), self.out, "bad", 10, 9)

    def test_reservoir(self):
        raw = b"@a\nA\n+\n!\n"*100
        def sample():
            read_metrics(io.BytesIO(raw), self.out, "rep", 8, 3)
            return (self.out/"sample.fastq").read_bytes()
        data = sample()
        self.assertEqual(sample(), data)
        self.assertEqual(len(set(data.splitlines()[::4])),8)

    def test_all_cutoffs(self):
        bp = np.array([1,999,1000,5000,10000,100000,100001])
        scores = np.array([0.,7.,9.,10.,15.,20.,26.])
        stats, rows = summarize(bp, scores, 50000, 100000)
        self.assertEqual(len(rows),80)
        self.assertEqual(stats["n50_bp"], 100000)
        for row in rows:
            selected = bp[(bp>=row["min_bp"]) & (scores>=row["min_read_q"])]
            self.assertEqual((row["reads"],row["bases"]),(len(selected),sum(selected)))
            self.assertAlmostEqual(row["depth_min"],sum(selected)/100000,places=3)
            self.assertAlmostEqual(row["depth_max"],sum(selected)/50000,places=3)

    def test_half_boundary_and_missing_size(self):
        stats, rows = summarize(np.array([1,1,2]),np.ones(3),None,None)
        self.assertEqual(stats["n50_bp"],2)
        self.assertEqual(rows[0]["depth_min"],"NA")

    def test_model(self):
        (self.out/"summary.txt").write_text("Genome Haploid Length   100,010 bp   100,020 bp\n")
        (self.out/"exitcode.txt").write_text("0\n")
        self.assertEqual(parse_model(self.out)[0]["haploid_bp"], [100010,100020])
        (self.out/"exitcode.txt").write_text("1\n")
        self.assertFalse(parse_model(self.out)[0])
        self.assertFalse(parse_model(None)[0])


if __name__ == "__main__":
    unittest.main()
