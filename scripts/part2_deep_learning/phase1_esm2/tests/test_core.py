"""Stdlib checks for parsing, windows, thresholds, and the named-product rule."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import common
from metrics import per_term_threshold


class ParseTests(unittest.TestCase):
    def test_pfam_and_go_regex(self):
        self.assertEqual(common.parse_ids("PF06650;PF09333;PF06650", common.PFAM_RE), ["PF06650", "PF09333"])
        self.assertEqual(common.parse_ids("GO:0005509, GO:0005515", common.GO_RE), ["GO:0005509", "GO:0005515"])
        self.assertEqual(common.parse_ids("-", common.GO_RE), [])
        self.assertEqual(common.parse_ids(None, common.PFAM_RE), [])

    def test_clean_and_hash(self):
        self.assertEqual(common.clean_sequence("AC*U*"), "ACXX")
        self.assertEqual(common.clean_sequence("MK*"), "MK")
        self.assertEqual(common.protein_length("MK*"), 2)
        self.assertEqual(len(common.seq_hash("MK*")), 32)

    def test_windows_cover_and_step(self):
        self.assertEqual(common.windows(10, 1022, 511), [(0, 10)])
        self.assertEqual(common.windows(1022, 1022, 511), [(0, 1022)])
        spans = common.windows(2000, 1022, 511)
        self.assertEqual(spans[0], (0, 1022))
        self.assertEqual(spans[1][0] - spans[0][0], 511)
        self.assertEqual(spans[-1], (2000 - 1022, 2000))
        covered = np.zeros(2000, dtype=bool)
        for start, end in spans:
            covered[start:end] = True
        self.assertTrue(covered.all())

    def test_fasta_header_rule(self):
        text = ">XP_1 description here\nMK\nTN\n>XP_2\nAA*\n"
        path = Path("/tmp/teleost_fasta_test.fa")
        path.write_text(text)
        ids, seqs = common.load_species_fasta(path)
        self.assertEqual(ids, ["XP_1", "XP_2"])
        self.assertEqual(seqs, ["MKTN", "AA*"])

    def test_named_product(self):
        import re

        pattern = re.compile(
            r"uncharacteriz|hypothetical|unnamed|^LOC\d+$|predicted protein|unknown|open reading frame|DUF|protein of unknown function",
            re.I,
        )
        self.assertFalse(common.is_named_product("uncharacterized protein LOC105", pattern))
        self.assertFalse(common.is_named_product("LOC105011348", pattern))
        self.assertFalse(common.is_named_product("", pattern))
        self.assertTrue(common.is_named_product("nucleobindin-1 isoform X1", pattern))

    def test_threshold_picks_smallest(self):
        scores = np.array([0.95, 0.9, 0.4, 0.2, 0.1], dtype=np.float64)
        labels = np.array([1, 1, 1, 0, 0])
        # At 0.4: TP=3 FP=0 precision=1, TP>=2. Smaller thresholds add negatives.
        # At 0.2: TP=3 FP=1 precision=0.75 < 0.8, so 0.4 is the smallest that holds.
        found = per_term_threshold(scores, labels, min_precision=0.8, min_tp=2)
        self.assertTrue(found["enabled"])
        self.assertAlmostEqual(found["threshold"], 0.4)
        too_strict = per_term_threshold(scores, labels, min_precision=0.8, min_tp=20)
        self.assertFalse(too_strict["enabled"])

    def test_jaccard_empty(self):
        self.assertEqual(common.jaccard(set(), set()), 1.0)
        self.assertAlmostEqual(common.jaccard({"A"}, {"A", "B"}), 0.5)


if __name__ == "__main__":
    unittest.main()
