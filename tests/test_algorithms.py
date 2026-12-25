"""Check the 17 examples in the four numbered project folders."""

import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]

D = ["TAC", "ACG", "GAC"]

P = {
    "A": [0.7, 0.1],
    "C": [0.1, 0.7],
    "G": [0.1, 0.1],
    "T": [0.1, 0.1],
}


def load(folder, number):
    """Find one script by its folder and file numbers."""
    pattern = f"{folder}.*/{number}.*.py"
    files = list(ROOT.glob(pattern))

    if len(files) != 1:
        raise ValueError(
            f"Expected one file for {pattern}, found {len(files)}"
        )

    # Handle scripts that require keyboard input.
    with patch("builtins.input", return_value="AAGC"), redirect_stdout(StringIO()):
        return run_path(str(files[0]))


class TestAlgorithms(unittest.TestCase):

    # 1. Pattern Matching

    def test_01_frequent_words(self):
        f = load(1, 1)["FrequentWords"]
        self.assertCountEqual(f("ATATA", 2), ["AT", "TA"])
        self.assertEqual(f("AAAA", 2), ["AA"])

    def test_02_reverse_complement(self):
        f = load(1, 2)["ReverseComplement"]
        self.assertEqual(f("AAGC"), "GCTT")

    def test_03_pattern_matching(self):
        f = load(1, 3)["PatternMatching"]
        self.assertEqual(f("ATA", "ATATA"), [0, 2])

    # 2. Genome Analysis

    def test_04_approximate_matches(self):
        f = load(2, 1)["ApproximatePatternMatching"]
        self.assertEqual(f("ATACA", "ATA", 1), [0, 2])

    def test_05_symbol_array(self):
        f = load(2, 2)["SymbolArray"]
        self.assertEqual(
            f("ATTA", "A"),
            {0: 1, 1: 0, 2: 1, 3: 2}
        )

    def test_06_faster_symbol_array(self):
        f = load(2, 3)["FasterSymbolArray"]
        self.assertEqual(
            f("ATTA", "A"),
            {0: 1, 1: 0, 2: 1, 3: 2}
        )

    def test_07_minimum_skew(self):
        f = load(2, 4)["MinimumSkew"]
        self.assertEqual(f("CAG"), [1, 2])

    # 3. Motif Finding

    def test_08_profile(self):
        f = load(3, 1)["Profile"]
        self.assertEqual(f(["AC", "AT"])["C"], [0.0, 0.5])

    def test_09_consensus_and_score(self):
        script = load(3, 2)
        words = ["AC", "AT", "AC"]

        self.assertEqual(script["Consensus"](words), "AC")
        self.assertEqual(script["Score"](words), 1)

    def test_10_most_probable_pair(self):
        f = load(3, 3)["ProfileMostProbableKmer"]
        self.assertEqual(f("TAC", 2, P), "AC")

    def test_11_greedy_search(self):
        f = load(3, 4)["GreedyMotifSearch"]
        self.assertEqual(f(D, 2, 3), ["AC", "AC", "AC"])

    # 4. Pseudocounts and Randomized Algorithms

    def test_12_profile_with_pseudocounts(self):
        f = load(4, 1)["ProfileWithPseudocounts"]
        self.assertEqual(
            f(["AC", "AT", "AC", "AT"])["C"],
            [0.125, 0.375]
        )

    def test_13_greedy_with_pseudocounts(self):
        f = load(4, 2)["GreedyMotifSearchWithPseudocounts"]
        self.assertEqual(f(D, 2, 3), ["AC", "AC", "AC"])

    def test_14_profile_search(self):
        f = load(4, 3)["Motifs"]
        self.assertEqual(f(P, D), ["AC", "AC", "AC"])

    def check_pairs(self, result):
        self.assertIsInstance(result, list)
        self.assertEqual(len(result), len(D))

        for pair, text in zip(result, D):
            self.assertIsInstance(pair, str)
            self.assertEqual(len(pair), 2)
            self.assertIn(pair, text)

    def test_15_randomized_search(self):
        f = load(4, 4)["RandomizedMotifSearch"]
        self.check_pairs(f(D, 2, 3))

    def test_16_weighted_sampling(self):
        f = load(4, 5)["ProfileGeneratedString"]
        self.assertIn(f("TAC", P, 2), ["TA", "AC"])

    def test_17_gibbs_sampler(self):
        f = load(4, 6)["GibbsSampler"]
        self.check_pairs(f(D, 2, 3, 10))


if __name__ == "__main__":
    unittest.main(verbosity=2)
