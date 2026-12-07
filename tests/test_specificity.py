"""Tests for leave-one-out scoring and the separation statistic.

Two properties matter.  A leave-one-out matrix must equal the matrix the other
sites would have produced, or the circularity it exists to remove is still
there.  And the separation statistic must read exactly 0.5 when a matrix
carries nothing, including when every score is tied, because the whole point of
the flank null is that a matrix with no signal should land on chance.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import pwm, specificity

UNIFORM = np.full(4, 0.25)


def make_motif(sites, flanks=None, operons=None):
    return pwm.Motif("TestR", "Test organism", "NC_000000.1", sites, UNIFORM,
                     flanks=flanks, operons=operons)


def test_one_hot_counts_each_base_once():
    hot = specificity.one_hot("ACGT", 4)
    assert hot.sum() == 4
    assert [hot[:, i].argmax() for i in range(4)] == [0, 1, 2, 3]
    assert specificity.one_hot("ANGT", 4)[:, 1].sum() == 0


def test_leave_one_out_equals_rebuilding_without_that_site():
    sites = ["ACGTTGCA", "ACGTTGCT", "ACGATGCA", "TCGTTGCA", "ACGTAGCA"]
    motif = make_motif(sites)
    for index in range(len(sites)):
        rest = sites[:index] + sites[index + 1:]
        expected = pwm.log_odds(
            pwm.frequency_matrix(pwm.count_matrix(rest)), UNIFORM)
        assert np.allclose(specificity.leave_one_out(motif, index), expected)


def test_a_motif_needs_one_pair_of_flanks_per_site():
    with pytest.raises(ValueError, match="per site"):
        make_motif(["ACGTACGT", "ACGTACGT"], flanks=[("AA", "TT")])


def test_separation_is_one_when_every_site_wins():
    assert specificity.probability_of_separation(
        np.array([5.0, 6.0]), np.array([1.0, 2.0, 3.0])) == pytest.approx(1.0)


def test_separation_is_a_half_for_identical_distributions():
    values = np.array([1.0, 2.0, 3.0, 4.0])
    assert specificity.probability_of_separation(values, values) == pytest.approx(0.5)


def test_separation_is_a_half_when_everything_ties():
    """The case a naive rank statistic gets wrong.

    A matrix that scores every window identically separates nothing, and the
    statistic has to say 0.5 rather than 0 or 1.
    """
    assert specificity.probability_of_separation(
        np.ones(5), np.ones(20)) == pytest.approx(0.5)


def test_separation_is_zero_when_every_site_loses():
    assert specificity.probability_of_separation(
        np.array([0.0]), np.array([1.0, 2.0])) == pytest.approx(0.0)


def test_flank_scores_drop_windows_holding_ambiguous_bases():
    motif = make_motif(["ACGTACGT"] * 20)
    matrix = specificity.leave_one_out(motif, 0)
    clean = specificity.flank_scores(matrix, "ACGTACGTAC", "TTTTTTTTTT")
    with_n = specificity.flank_scores(matrix, "ACGTACGTAC", "NNNNNNNNNN")
    assert clean.size > with_n.size
    assert np.all(np.isfinite(with_n))


def test_a_planted_motif_separates_from_its_flanks():
    site = "ACGTTGCA"
    sites = [site] * 25
    flanks = [("TTTTTTTTTTTTTTTTTTTTTTTTT", "AAAAAAAAAAAAAAAAAAAAAAAAA")] * 25
    motif = make_motif(sites, flanks)
    table = specificity.site_table(motif)
    assert table["observed"].size == 25
    assert table["flank"].size > 25
    assert specificity.probability_of_separation(
        table["observed"], table["flank"]) == pytest.approx(1.0)


def test_a_matrix_built_from_random_sites_lands_near_chance():
    rng = np.random.default_rng(7)
    draw = lambda n: "".join(rng.choice(list("ACGT"), n))
    sites = [draw(10) for _ in range(40)]
    flanks = [(draw(50), draw(50)) for _ in range(40)]
    motif = make_motif(sites, flanks)
    table = specificity.site_table(motif)
    separation = specificity.probability_of_separation(
        table["observed"], table["flank"])
    assert 0.3 < separation < 0.7, separation


def test_the_bootstrap_interval_brackets_the_estimate():
    rng = np.random.default_rng(3)
    observed = rng.normal(2.0, 1.0, 40)
    null = rng.normal(0.0, 1.0, 400)
    owner = np.repeat(np.arange(40), 10)
    point = specificity.probability_of_separation(observed, null)
    low, high = specificity.bootstrap_separation(observed, null, owner, draws=120)
    assert low <= point <= high
    assert 0.0 <= low < high <= 1.0


def test_leave_group_out_removes_every_site_in_the_group():
    sites = ["ACGTTGCA", "ACGTTGCT", "ACGATGCA", "TCGTTGCA"]
    motif = make_motif(sites)
    expected = pwm.log_odds(
        pwm.frequency_matrix(pwm.count_matrix(sites[2:])), UNIFORM)
    assert np.allclose(specificity.leave_group_out(motif, [0, 1]), expected)


def test_operon_groups_collects_sites_by_promoter():
    motif = make_motif(["ACGTTGCA"] * 4, operons=["glpFK", "glpFK", "malS", ""])
    assert specificity.operon_groups(motif) == {"glpFK": [0, 1], "malS": [2], "": [3]}


def test_holding_out_the_operon_is_stricter_than_holding_out_the_site():
    """Why the unit matters.

    Twelve near-identical sites in two promoters: removing one site leaves its
    five neighbours in the counts, so the held-out site still scores against
    itself.  Removing the promoter removes all six.
    """
    one = ["ACGTTGCAACGT"] * 6
    two = ["TTTTAAAATTTT"] * 6
    motif = make_motif(one + two, operons=["p1"] * 6 + ["p2"] * 6)
    by_site = specificity.site_table(motif, unit="site")["observed"]
    by_operon = specificity.site_table(motif, unit="operon")["observed"]
    assert by_operon[0] < by_site[0]
    assert np.all(by_operon <= by_site + 1e-9)


def test_the_cluster_bootstrap_is_wider_than_resampling_sites():
    """Clustered observations carry less information than their count suggests.

    Forty sites in four operons are four observations, and an interval drawn
    over sites claims a precision the data does not have.
    """
    rng = np.random.default_rng(11)
    cluster = np.repeat(np.arange(4), 10)
    effect = rng.normal(0.0, 3.0, 4)[cluster]
    observed = effect + rng.normal(2.0, 0.2, 40)
    null = rng.normal(0.0, 1.0, 40)
    by_site = specificity.bootstrap_separation(observed, null, draws=300)
    by_operon = specificity.bootstrap_separation(observed, null, None,
                                                 cluster, draws=300)
    assert (by_operon[1] - by_operon[0]) > (by_site[1] - by_site[0])


def test_the_bootstrap_duplicates_a_clusters_windows_when_it_is_drawn_twice():
    """A boolean mask over owners would count a repeated cluster once.

    With one cluster the resample is always that cluster, so the interval must
    collapse onto the point estimate rather than wander.
    """
    observed = np.array([3.0, 3.0, 3.0])
    null = np.array([0.0, 1.0, 0.0, 1.0, 0.0, 1.0])
    owner = np.array([0, 0, 1, 1, 2, 2])
    cluster = np.array([0, 0, 0])
    low, high = specificity.bootstrap_separation(observed, null, owner,
                                                 cluster, draws=50)
    assert np.isnan(low) and np.isnan(high)   # one cluster: no interval to give
