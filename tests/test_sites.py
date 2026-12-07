"""Tests for loading and placing published binding sites.

The locator's hard case is a short site that occurs more than once inside the
search window: the published occurrence is not always the first one, and an
earlier chance match used to be taken instead.  The regression test below fixes
that behaviour, and the flank tests fix the orientation convention on both
strands, which is the other thing easy to get silently wrong.
"""
from __future__ import annotations

import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import FLANK, sites


def row(sequence, start, strand="original", left="", right=""):
    return dict(sequence=sequence, start_published=start, strand_word=strand,
                left_flank=left, right_flank=right)


def test_reverse_complement_round_trips():
    seq = "ACGTTTGCANAC"
    assert sites.reverse_complement(sites.reverse_complement(seq)) == seq
    assert sites.reverse_complement("AACGT") == "ACGTT"


def test_occurrences_finds_every_overlapping_hit():
    assert sites._occurrences("AAAA", "AA") == [0, 1, 2]
    assert sites._occurrences("ACGT", "TT") == []


def test_locate_takes_the_nearest_occurrence_not_the_first():
    """A chance copy upstream must not win over the published position.

    ``GGATGA`` sits at index 5 and again at index 65.  The published start
    points at index 64, so with the +1 convention the real site is the second
    copy; the first is 59 nt away and is what a plain ``find`` would return.
    """
    genome = ("NN" * 2 + "N" + "GGATGA" + "N" * 54 + "GGATGA" + "N" * 40)
    assert genome[5:11] == "GGATGA" and genome[65:71] == "GGATGA"
    found = sites.locate(genome, row("GGATGA", start=65))
    assert found["located"]
    assert found["start_real"] == 65
    assert found["offset"] == 1


def test_locate_reports_absence_rather_than_guessing():
    found = sites.locate("A" * 200, row("GGGGGGGGGG", start=100))
    assert found["located"] is False
    assert found["flank_check"] == "absent"


def test_locate_reads_a_minus_strand_site():
    site = "ACGTACGTAC"
    genome = "N" * 100 + sites.reverse_complement(site) + "N" * 100
    found = sites.locate(genome, row(site, start=100, strand="complementary"))
    assert found["strand_observed"] == "minus"
    assert found["start_real"] == 100


def test_locate_flags_a_palindrome_as_ambiguous():
    site = "AACGTT"                      # its own reverse complement
    genome = "N" * 60 + site + "N" * 60
    found = sites.locate(genome, row(site, start=60))
    assert found["ambiguous"] is True


def test_flank_convention_on_the_plus_strand():
    left, site, right = "A" * FLANK, "GGGGGGGG", "C" * FLANK
    genome = "N" * 20 + left + site + right + "N" * 20
    at = 20 + FLANK
    found = sites.locate(genome, row(site, start=at, left=left, right=right))
    assert found["start_real"] == at
    assert found["flank_check"] == "left=5' right=3'"


def test_flank_convention_is_read_in_the_factors_orientation():
    """On the minus strand the 5' flank is downstream on the plus strand.

    A checker that compared plus-strand neighbours directly would call this
    pair swapped; in the factor's own reading frame they are the right way
    round, which is what the mirror's columns mean.
    """
    left, site, right = "A" * FLANK, "GGGGTTTT", "C" * FLANK
    plus = (sites.reverse_complement(right) + sites.reverse_complement(site)
            + sites.reverse_complement(left))
    genome = "N" * 20 + plus + "N" * 20
    at = 20 + FLANK
    found = sites.locate(genome, row(site, start=at, strand="complementary",
                                     left=left, right=right))
    assert found["strand_observed"] == "minus"
    assert found["flank_check"] == "left=5' right=3'"


def test_every_source_file_has_a_pinned_assembly():
    mirror = pathlib.Path(__file__).resolve().parents[1] / "data/raw/prodoric-mirror"
    if not mirror.exists():
        pytest.skip("mirror not present")
    stems = {p.stem for p in mirror.glob("*.csv")}
    assert stems == set(sites.SOURCES)
    for source in sites.SOURCES.values():
        assert "." in source.accession, "the version must be pinned, not bare"


def test_the_mislabelled_source_is_recorded_as_such():
    staph = sites.SOURCES["Synechococcus sp. (strain PCC 7942)"]
    assert staph.label_matches is False
    assert "Staphylococcus" in staph.organism
    assert all(s.label_matches for name, s in sites.SOURCES.items()
               if name != "Synechococcus sp. (strain PCC 7942)")
