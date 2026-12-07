"""Tests for the matched-region comparison.

The batched scorer must agree exactly with scoring one sequence at a time, or
every transfer number is its own separate implementation.  And the length
matching is tested directly, because the statistic is the best window in a
region and the best of many windows beats the best of few for no reason but the
count.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import REGION_NT, pwm, transfer

UNIFORM = np.full(4, 0.25)


def a_matrix(motif="ACGTTGCA"):
    return pwm.log_odds(pwm.frequency_matrix(pwm.count_matrix([motif] * 40)),
                        UNIFORM)


def test_region_takes_the_250_nt_closest_to_the_start_codon():
    window = "P" * 300 + "ATG" + "C" * 297
    promoter = transfer.region(window, upstream=300, kind="promoter")
    assert len(promoter) == REGION_NT
    assert set(promoter) == {"P"}


def test_the_coding_region_starts_past_the_first_codons():
    window = "P" * 300 + "ATG" + "X" * 47 + "C" * 250
    coding = transfer.region(window, upstream=300, kind="coding")
    assert len(coding) == REGION_NT
    assert set(coding) == {"C"}, "the first 50 nt of the gene must be skipped"


def test_a_region_that_does_not_fit_is_refused():
    assert transfer.region("ACGT" * 10, upstream=300, kind="promoter") is None
    assert transfer.region("A" * 320, upstream=300, kind="coding") is None


def test_an_unknown_region_name_raises():
    with pytest.raises(ValueError, match="unknown region"):
        transfer.region("A" * 600, upstream=300, kind="intergenic")


def test_batched_scoring_equals_scoring_one_at_a_time():
    rng = np.random.default_rng(5)
    matrix = a_matrix()
    sequences = ["".join(rng.choice(list("ACGT"), 60)) for _ in range(25)]
    batched = transfer.best_scores(matrix, sequences)
    singly = np.array([pwm.scan(matrix, s).max() for s in sequences])
    assert np.allclose(batched, singly)


def test_batched_scoring_on_one_strand_also_agrees():
    rng = np.random.default_rng(6)
    matrix = a_matrix()
    sequences = ["".join(rng.choice(list("ACGT"), 40)) for _ in range(10)]
    batched = transfer.best_scores(matrix, sequences, both_strands=False)
    singly = np.array([pwm.scan(matrix, s, both_strands=False).max()
                       for s in sequences])
    assert np.allclose(batched, singly)


def test_regions_of_different_lengths_are_refused():
    with pytest.raises(ValueError, match="not one length"):
        transfer.best_scores(a_matrix(), ["A" * 40, "A" * 39])


def test_a_sequence_of_only_ambiguous_bases_cannot_score():
    scores = transfer.best_scores(a_matrix(), ["N" * 40, "ACGTTGCA" + "A" * 32])
    assert scores[0] == pwm.NEG
    assert scores[1] > 0
    assert transfer.usable(scores).size == 1


def test_a_region_shorter_than_the_matrix_cannot_score():
    assert np.all(transfer.best_scores(a_matrix(), ["ACGT"]) == pwm.NEG)


def test_the_best_of_more_windows_wins_for_no_other_reason():
    """Why both regions must be the same length.

    The same random sequence, scanned over 250 nt and over 50 nt, gives a
    higher best score over the longer stretch with no change in composition.
    """
    rng = np.random.default_rng(9)
    matrix = a_matrix()
    long_regions, short_regions = [], []
    for _ in range(200):
        drawn = "".join(rng.choice(list("ACGT"), 250))
        long_regions.append(drawn)
        short_regions.append(drawn[:50])
    assert (transfer.best_scores(matrix, long_regions).mean()
            > transfer.best_scores(matrix, short_regions).mean() + 1.0)


def test_shuffling_keeps_composition_and_loses_arrangement():
    rng = np.random.default_rng(4)
    regions = ["ACGTTGCA" * 30, "AAAACCCCGGGGTTTT" * 15]
    shuffled = transfer.shuffle_regions(regions, rng)
    for before, after in zip(regions, shuffled):
        assert len(before) == len(after)
        assert sorted(before) == sorted(after)
    assert shuffled != regions


def test_gc_fraction_ignores_ambiguous_bases():
    assert transfer.gc_fraction(["GCGC"]) == pytest.approx(1.0)
    assert transfer.gc_fraction(["ATAT"]) == pytest.approx(0.0)
    assert transfer.gc_fraction(["GCATNNNN"]) == pytest.approx(0.5)
