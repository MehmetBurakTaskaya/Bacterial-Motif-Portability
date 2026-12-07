"""Tests for the one-directional ortholog check.

The point of these is the asymmetry: a genome with no symbols at all must give
``None``, not ``False``, because nothing was asked.  Reading absence as absence
would turn how well studied an organism is into a biological claim about it.
"""
from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import orthologs


def test_symbols_are_lowercased_and_blanks_dropped():
    assert orthologs.symbols_present(["Fur", " lexA ", "", None]) == {"fur", "lexa"}


def test_a_matching_symbol_is_found():
    assert orthologs.found("Fur", {"fur", "reca"}) is True


def test_a_genome_with_symbols_but_not_this_one_is_a_negative():
    assert orthologs.found("Fur", {"reca", "gyra"}) is False


def test_a_genome_with_no_symbols_is_unanswerable_not_negative():
    assert orthologs.found("Fur", set()) is None


def test_a_factor_with_no_listed_symbol_is_unanswerable():
    assert orthologs.found("NotAFactor", {"fur"}) is None


def test_either_subunit_counts_for_a_two_subunit_factor():
    assert orthologs.found("IHF", {"ihfa"}) is True
    assert orthologs.found("IHF", {"ihfb"}) is True


def test_a_clade_synonym_counts():
    assert orthologs.found("ArgR", {"ahrc"}) is True


def test_annotation_depth_is_a_fraction_of_coding_sequences():
    assert orthologs.annotation_depth(["fur", "lexa"], 10) == 0.2
    assert orthologs.annotation_depth([], 0) == 0.0
