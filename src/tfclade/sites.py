"""Loading the published binding sites and pinning each one to a real genome.

The mirror ships one CSV per source organism with, for every site, the bound
factor, the site sequence, a coordinate pair, fifty nucleotides of flanking
sequence on each side and the direction of regulation.  Three things about it
cannot be taken on trust and are therefore measured here:

* **Which assembly the coordinates were written against.**  They are not all
  current.  Each file's accession is tested version by version against the site
  sequences themselves, and the version that reproduces them is the one used.
* **What the coordinate convention is.**  The published span is one longer than
  the sequence it names, so the offset is found rather than assumed.
* **Whether the organism label is right.**  One file's accession belongs to a
  different species from the one its name claims.

Nothing is repaired silently: every site carries the version it was pinned to,
the offset that was needed and the outcome of the flank check.
"""
from __future__ import annotations

import csv
import dataclasses
import pathlib

from . import FLANK

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


@dataclasses.dataclass(frozen=True)
class Source:
    """One source organism, with the assembly its coordinates actually match."""
    accession: str          # pinned by sequence match, not by the file's say-so
    taxid: int
    organism: str           # as NCBI reports it for that accession
    declared: str           # as the mirror's file name calls it
    label_matches: bool     # False where the two are different species


#: Established by matching site sequences against candidate versions and by
#: reading each accession's own record.  ``NC_002951.2`` is *Staphylococcus
#: aureus* COL; the file calling it *Synechococcus* is mislabelled, and its one
#: factor, SarA, is a staphylococcal regulator, which agrees with the accession
#: and not with the file name.  *Bradyrhizobium japonicum* USDA 110 has since
#: been renamed *B. diazoefficiens*: a rename, not an error.
SOURCES: dict[str, Source] = {
    "Bacillus subtilis (strain 168)": Source(
        "NC_000964.3", 224308, "Bacillus subtilis subsp. subtilis str. 168",
        "Bacillus subtilis (strain 168)", True),
    "Bradyrhizobium japonicum (strain USDA 110)": Source(
        "NC_004463.1", 224911, "Bradyrhizobium diazoefficiens USDA 110",
        "Bradyrhizobium japonicum (strain USDA 110)", True),
    "Escherichia coli (strain K12)": Source(
        "NC_000913.2", 511145, "Escherichia coli str. K-12 substr. MG1655",
        "Escherichia coli (strain K12)", True),
    "Mycobacterium tuberculosis (strain H37Rv)": Source(
        "NC_018143.1", 83332, "Mycobacterium tuberculosis H37Rv",
        "Mycobacterium tuberculosis (strain H37Rv)", True),
    "Pseudomonas aeruginosa (strain ATCC 15692 - PAO1)": Source(
        "NC_002516.2", 208964, "Pseudomonas aeruginosa PAO1",
        "Pseudomonas aeruginosa (strain ATCC 15692 - PAO1)", True),
    "Rhodobacter sphaeroides (strain ATCC 17023  2.4.1  NCIB 8253  DSM 158)": Source(
        "NC_007493.1", 272943, "Rhodobacter sphaeroides 2.4.1 chromosome 1",
        "Rhodobacter sphaeroides (strain ATCC 17023 2.4.1 NCIB 8253 DSM 158)", True),
    "Synechococcus sp. (strain PCC 7942)": Source(
        "NC_002951.2", 93062, "Staphylococcus aureus subsp. aureus COL",
        "Synechococcus sp. (strain PCC 7942)", False),
}

#: The mirror's strand words, and what they turn out to mean.
STRAND_WORDS = {"original": "plus", "complementary": "minus"}


def load_mirror(directory: pathlib.Path) -> list[dict]:
    """Every row of every source CSV, with its file of origin attached."""
    rows: list[dict] = []
    for path in sorted(directory.glob("*.csv")):
        stem = path.stem
        if stem not in SOURCES:
            raise KeyError(f"no pinned assembly for {stem!r}")
        with path.open(encoding="utf-8", errors="replace") as handle:
            for index, row in enumerate(csv.DictReader(handle)):
                rows.append(dict(
                    source=stem,
                    row_in_file=index,
                    genome_as_published=row["Genome"],
                    tf=row["TF"].strip(),
                    operon=row.get("Operon", "").strip(),
                    strand_word=row["Strand"].strip(),
                    sequence=row["Sequence"].strip().upper(),
                    start_published=int(row["StartPos"]),
                    end_published=int(row["EndPos"]),
                    left_flank=row.get("LeftFlank", "").strip().upper(),
                    right_flank=row.get("RightFlank", "").strip().upper(),
                    regulation=row.get("Regulation", "").strip(),
                ))
    return rows


def _occurrences(window: str, needle: str) -> list[int]:
    found, at = [], window.find(needle)
    while at >= 0:
        found.append(at)
        at = window.find(needle, at + 1)
    return found


def locate(genome: str, row: dict, search: int = 60, expected: int = 1) -> dict:
    """Find a published site in the genome it was published against.

    The published coordinate is treated as a hint, not as truth: the site
    sequence is searched for in a window around it and the offset that was
    needed is recorded.  ``offset`` is how far the real position lies from
    ``start_published - 1`` read as a 0-based index.

    Short sites occur several times by chance inside the search window, so the
    first hit is not necessarily the published one: every occurrence on both
    strands is collected and the one nearest ``expected`` wins.  A palindromic
    site matches both strands at the same position and the declared strand is
    then the only thing that separates them, so it breaks the tie.
    """
    seq = row["sequence"]
    anchor = row["start_published"] - 1
    lo = max(0, anchor - search)
    window = genome[lo:anchor + len(seq) + search]
    declared = STRAND_WORDS.get(row["strand_word"].lower(), "")

    candidates = []
    for strand, needle in (("plus", seq), ("minus", reverse_complement(seq))):
        for at in _occurrences(window, needle):
            offset = lo + at - anchor
            candidates.append((abs(offset - expected), strand != declared,
                               abs(offset), strand, lo + at))
    if not candidates:
        return dict(located=False, strand_observed="", offset=None,
                    start_real=None, end_real=None, flank_check="absent",
                    ambiguous=False)

    candidates.sort()
    _, _, _, strand, at = candidates[0]
    best_offset = candidates[0][0]
    ambiguous = sum(1 for c in candidates if c[0] == best_offset) > 1

    return dict(located=True, strand_observed=strand, offset=at - anchor,
                start_real=at, end_real=at + len(seq), ambiguous=ambiguous,
                flank_check=_flank_check(genome, at, len(seq), row, strand))


def _flank_check(genome: str, at: int, width: int, row: dict, strand: str) -> str:
    """Which published flank column sits 5' of the site in the genome.

    The mirror's column names are not self-evident, so the answer is read off
    the genome rather than assumed.  On the minus strand the site reads in the
    other direction, so the flank 5' *of the factor's own view* is the one that
    follows the site on the plus strand, reverse-complemented.
    """
    upstream = genome[max(0, at - FLANK):at]
    downstream = genome[at + width:at + width + FLANK]
    if strand == "minus":
        upstream, downstream = (reverse_complement(downstream),
                                reverse_complement(upstream))
    left, right = row["left_flank"], row["right_flank"]
    if not left and not right:
        return "no flanks"
    if upstream == left and downstream == right:
        return "left=5' right=3'"
    if upstream == right and downstream == left:
        return "right=5' left=3'"
    if upstream in (left, right) or downstream in (left, right):
        return "one flank matches"
    return "neither flank matches"
