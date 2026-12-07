"""Tests for feature-table parsing and promoter extraction.

The trap is the minus strand.  A feature table writes a minus-strand feature
start-greater-than-end, so the start codon is at the higher coordinate; placing
it at the lower one puts every minus-strand promoter inside its gene, and
nothing downstream raises an error, scores just come out lower for half the
genome.  Both strands are therefore pinned here, and the window convention is
pinned too: the start codon begins at offset ``upstream`` whichever strand the
gene is on.
"""
from __future__ import annotations

import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import promoters
from tfclade.sites import reverse_complement

TABLE = """>Feature ref|NC_000000.1|
337\t2799\tgene
\t\t\tgene\tthrA
337\t2799\tCDS
\t\t\tproduct\taspartate kinase
\t\t\tlocus_tag\tb0002
5000\t4001\tgene
\t\t\tgene\tyaaX
5000\t4001\tCDS
\t\t\tproduct\tsome protein
\t\t\tlocus_tag\tb0003
"""


def test_a_plus_strand_cds_is_placed_on_its_first_base():
    plus = promoters.parse_features(TABLE)[0]
    assert plus.strand == "plus"
    assert plus.low == 336 and plus.high == 2799
    assert plus.start_codon == 336          # 1-based 337 -> 0-based 336
    assert plus.gene == "thrA" and plus.locus_tag == "b0002"


def test_a_minus_strand_cds_is_placed_at_the_higher_coordinate():
    minus = promoters.parse_features(TABLE)[1]
    assert minus.strand == "minus"
    assert minus.low == 4000 and minus.high == 5000
    # the codon occupies 1-based 4998..5000, i.e. 0-based 4997..4999
    assert minus.start_codon == 4997
    assert minus.start_codon + 3 == minus.high


def test_only_the_requested_key_is_returned():
    assert len(promoters.parse_features(TABLE, key="CDS")) == 2
    assert len(promoters.parse_features(TABLE, key="gene")) == 2
    assert promoters.parse_features(TABLE, key="protein_bind") == []


def test_upstream_is_negative_on_both_strands():
    plus, minus = promoters.parse_features(TABLE)
    before_plus, which = promoters.signed_distance_to_nearest_start(286, [plus])
    assert before_plus == -50 and which is plus
    before_minus, which = promoters.signed_distance_to_nearest_start(5047, [minus])
    assert before_minus == -50 and which is minus


def test_inside_the_gene_is_positive():
    plus, minus = promoters.parse_features(TABLE)
    assert promoters.signed_distance_to_nearest_start(436, [plus])[0] == 100
    assert promoters.signed_distance_to_nearest_start(4897, [minus])[0] == 100


def test_the_start_codon_sits_at_offset_upstream_on_the_plus_strand():
    genome = "N" * 100 + "ATG" + "C" * 100
    coding = promoters.Coding(start_codon=100, low=100, high=160,
                              strand="plus", product="", gene="", locus_tag="")
    window = promoters.promoter_window(genome, coding, upstream=40, downstream=10)
    assert len(window) == 50
    assert window[40:43] == "ATG"


def test_the_start_codon_sits_at_offset_upstream_on_the_minus_strand():
    """The same convention, read in the gene's own direction."""
    genome = "G" * 100 + reverse_complement("ATG") + "A" * 100
    coding = promoters.Coding(start_codon=100, low=40, high=103,
                              strand="minus", product="", gene="", locus_tag="")
    window = promoters.promoter_window(genome, coding, upstream=40, downstream=10)
    assert len(window) == 50
    assert window[40:43] == "ATG"
    assert set(window[:40]) == {"T"}        # revcomp of the downstream A run


def test_a_window_running_off_the_end_is_refused_rather_than_truncated():
    genome = "ACGT" * 10
    coding = promoters.Coding(start_codon=2, low=2, high=20, strand="plus",
                              product="", gene="", locus_tag="")
    assert promoters.promoter_window(genome, coding, 40, 10) is None
    late = promoters.Coding(start_codon=38, low=38, high=40, strand="plus",
                            product="", gene="", locus_tag="")
    assert promoters.promoter_window(genome, late, 10, 20) is None
