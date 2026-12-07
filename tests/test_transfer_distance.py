"""Tests for the taxonomic distance used to summarise transfer."""
from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from analyse_transfer import taxonomic_distance

COLI = dict(phylum="Pseudomonadota", tax_class="Gammaproteobacteria",
            order="Enterobacterales")


def test_the_same_order_is_distance_zero():
    assert taxonomic_distance(COLI, dict(COLI)) == 0


def test_a_different_order_in_the_same_class_is_one():
    other = dict(COLI, order="Pseudomonadales")
    assert taxonomic_distance(COLI, other) == 1


def test_a_different_class_in_the_same_phylum_is_two():
    other = dict(phylum="Pseudomonadota", tax_class="Alphaproteobacteria",
                 order="Rhodobacterales")
    assert taxonomic_distance(COLI, other) == 2


def test_a_different_phylum_is_three():
    other = dict(phylum="Bacillota", tax_class="Bacilli",
                 order="Caryophanales")
    assert taxonomic_distance(COLI, other) == 3


def test_missing_ranks_do_not_count_as_a_match():
    """An unranked test genome must not be called a relative by default."""
    assert taxonomic_distance(COLI, {}) == 3
    assert taxonomic_distance({}, COLI) == 3
    assert taxonomic_distance(dict(COLI, order=None),
                              dict(COLI, order=None)) == 1
