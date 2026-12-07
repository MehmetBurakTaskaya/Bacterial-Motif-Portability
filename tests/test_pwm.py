"""Tests for the matrices and the scanner.

The two things worth pinning are the background convention, because a relative
entropy against a skewed background is not ``2 - H`` and the difference decides
which matrices are admitted, and the both-strands scan, because scoring with a
reverse-complemented matrix must give exactly what reverse-complementing the
sequence would.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import pwm, sites

UNIFORM = np.full(4, 0.25)


def test_encode_marks_ambiguous_bases():
    assert list(pwm.encode("ACGT")) == [0, 1, 2, 3]
    assert list(pwm.encode("acgt")) == [0, 1, 2, 3]
    assert pwm.encode("ANRT")[1] == -1 and pwm.encode("ANRT")[2] == -1


def test_base_composition_sums_to_one_and_ignores_ambiguity():
    comp = pwm.base_composition("AAAANNNN", pseudocount=0.0)
    assert comp.sum() == pytest.approx(1.0)
    assert comp[0] == pytest.approx(1.0)


def test_count_matrix_refuses_mixed_widths():
    with pytest.raises(ValueError, match="not one width"):
        pwm.count_matrix(["ACGT", "ACG"])


def test_a_fixed_column_carries_two_bits_against_a_uniform_background():
    counts = pwm.count_matrix(["A"] * 400, pseudocount=0.0)
    freq = pwm.frequency_matrix(counts)
    assert pwm.information_content(freq, UNIFORM)[0] == pytest.approx(2.0)


def test_a_column_matching_the_background_carries_none():
    background = np.array([0.1, 0.4, 0.4, 0.1])
    sites_at_background = ["A"] * 100 + ["C"] * 400 + ["G"] * 400 + ["T"] * 100
    freq = pwm.frequency_matrix(pwm.count_matrix(sites_at_background, 0.0))
    assert pwm.information_content(freq, background)[0] == pytest.approx(0.0, abs=1e-12)
    assert np.allclose(pwm.log_odds(freq, background), 0.0, atol=1e-12)


def test_information_content_differs_from_two_minus_entropy_off_uniform():
    """The reason the background convention is not cosmetic.

    A column of pure G says two bits in a balanced genome but much less in a
    GC-rich one, where G was likely anyway.
    """
    freq = pwm.frequency_matrix(pwm.count_matrix(["G"] * 400, 0.0))
    gc_rich = np.array([0.17, 0.33, 0.33, 0.17])
    assert pwm.information_content(freq, UNIFORM)[0] == pytest.approx(2.0)
    assert pwm.information_content(freq, gc_rich)[0] < 1.7


def test_reverse_complement_matrix_is_an_involution():
    matrix = np.arange(24, dtype=float).reshape(4, 6)
    back = pwm.reverse_complement_matrix(pwm.reverse_complement_matrix(matrix))
    assert np.array_equal(back, matrix)


def test_scan_puts_the_best_window_on_the_planted_site():
    motif = "ACGTACGT"
    freq = pwm.frequency_matrix(pwm.count_matrix([motif] * 50))
    matrix = pwm.log_odds(freq, UNIFORM)
    sequence = "A" * 30 + motif + "A" * 30
    scores = pwm.scan(matrix, sequence)
    assert int(scores.argmax()) == 30


def test_scanning_the_reverse_matrix_equals_reverse_complementing_the_sequence():
    motif = "ACGGGTTA"
    freq = pwm.frequency_matrix(pwm.count_matrix([motif] * 50))
    matrix = pwm.log_odds(freq, UNIFORM)
    sequence = "TTGCAGGCATTACCCGTGGCATAC"
    both = pwm.scan(matrix, sequence, both_strands=True)
    forward = pwm.scan(matrix, sequence, both_strands=False)
    on_rc = pwm.scan(matrix, sites.reverse_complement(sequence),
                     both_strands=False)[::-1]
    assert np.allclose(both, np.maximum(forward, on_rc))


def test_a_site_only_on_the_minus_strand_is_still_found():
    motif = "ACGGGTTA"
    freq = pwm.frequency_matrix(pwm.count_matrix([motif] * 50))
    matrix = pwm.log_odds(freq, UNIFORM)
    planted = sites.reverse_complement(motif)
    sequence = "A" * 20 + planted + "A" * 20
    assert int(pwm.scan(matrix, sequence).argmax()) == 20
    assert pwm.scan(matrix, sequence, both_strands=False).argmax() != 20


def test_windows_with_an_ambiguous_base_cannot_win():
    motif = "ACGTACGT"
    freq = pwm.frequency_matrix(pwm.count_matrix([motif] * 50))
    matrix = pwm.log_odds(freq, UNIFORM)
    scores = pwm.scan(matrix, "NNNNNNNN" + "A" * 20)
    assert scores[0] == pwm.NEG
    assert pwm.best_score(matrix, "NNNN") == pwm.NEG


def test_motif_recovers_its_own_consensus_and_reports_its_material():
    planted = ["ACGTTGCA", "ACGTTGCA", "ACGTTGCT", "ACGATGCA"] * 6
    motif = pwm.Motif("TestR", "Test organism", "NC_000000.1", planted, UNIFORM)
    assert motif.consensus() == "ACGTTGCA"
    assert motif.width == 8 and motif.n_sites == 24
    assert motif.total_ic > 10
    assert motif.admitted(min_width=8, min_ic=6.0)
    assert not motif.admitted(min_width=9, min_ic=6.0)


def test_a_half_site_is_not_admitted():
    motif = pwm.Motif("ShortR", "Test organism", "NC_000000.1",
                      ["GGATGA"] * 20, UNIFORM)
    assert motif.width == 6
    assert not motif.admitted(min_width=8, min_ic=6.0)
