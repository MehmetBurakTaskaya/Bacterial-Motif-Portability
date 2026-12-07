"""Coding starts read from a feature table, and promoter windows cut from them.

Two coordinate traps live here and are handled explicitly.

A feature table writes a minus-strand feature with its start greater than its
end, so the start codon of a minus-strand gene is at the *higher* coordinate.
Taking the lower one would put every minus-strand promoter inside the gene, and
nothing downstream would complain: scores would simply be lower for half the
genome.

The coordinates are 1-based and inclusive, and everything in this package works
on 0-based Python slices, so the conversion happens once, here.
"""
from __future__ import annotations

import dataclasses
import re

from .sites import reverse_complement

HEADER = re.compile(r"^>Feature")
INTERVAL = re.compile(r"^[<>]?(\d+)\t[<>]?(\d+)\t(\S+)")
QUALIFIER = re.compile(r"^\t\t\t(\S+)\t?(.*)$")


@dataclasses.dataclass(frozen=True)
class Coding:
    """One CDS, with its start codon placed on the right end."""
    start_codon: int        # 0-based coordinate of the first base of the codon
    low: int                # 0-based, inclusive
    high: int               # 0-based, exclusive
    strand: str             # "plus" or "minus"
    product: str
    gene: str
    locus_tag: str

    @property
    def length(self) -> int:
        return self.high - self.low


def parse_table(table: str) -> list[dict]:
    """Every feature in a feature table, as intervals with their qualifiers."""
    out: list[dict] = []
    current: dict | None = None
    for line in table.split("\n"):
        interval = INTERVAL.match(line)
        if interval:
            if current is not None:
                out.append(current)
            first, second = int(interval.group(1)), int(interval.group(2))
            plus = first <= second
            current = dict(
                key=interval.group(3),
                strand="plus" if plus else "minus",
                low=min(first, second) - 1,            # to 0-based inclusive
                high=max(first, second),               # to 0-based exclusive
                # on the minus strand the start codon is the higher coordinate,
                # so the codon's lowest index is three below the feature's end
                start_codon=(first - 1) if plus else (first - 3),
                qualifiers={})
            continue
        qualifier = QUALIFIER.match(line)
        if qualifier and current is not None:
            name, value = qualifier.group(1), qualifier.group(2)
            current["qualifiers"].setdefault(name, value)
    if current is not None:
        out.append(current)
    return out


def parse_features(table: str, key: str = "CDS") -> list[Coding]:
    """Features of ``key``, with the overlapping ``gene`` feature merged in.

    NCBI writes the gene symbol and locus tag on the ``gene`` feature and the
    product on the ``CDS`` feature at the same interval, so a parser that reads
    only one of them loses half of each record.  The gene symbol is what names
    a transcription factor, so it is carried across here.
    """
    features = parse_table(table)
    names: dict[tuple[int, int, str], dict] = {}
    for feature in features:
        if feature["key"] == "gene":
            names[(feature["low"], feature["high"], feature["strand"])] = \
                feature["qualifiers"]

    out: list[Coding] = []
    for feature in features:
        if feature["key"] != key:
            continue
        q = dict(names.get((feature["low"], feature["high"],
                            feature["strand"]), {}))
        q.update(feature["qualifiers"])      # the feature's own wins on a clash
        out.append(Coding(
            start_codon=feature["start_codon"], low=feature["low"],
            high=feature["high"], strand=feature["strand"],
            product=q.get("product", ""), gene=q.get("gene", ""),
            locus_tag=q.get("locus_tag", "")))
    return out


def starts_by_strand(codings: list[Coding]) -> dict[str, list[int]]:
    plus = sorted(c.start_codon for c in codings if c.strand == "plus")
    minus = sorted(c.start_codon for c in codings if c.strand == "minus")
    return {"plus": plus, "minus": minus}


def signed_distance_to_nearest_start(position: int,
                                     codings: list[Coding]) -> tuple[int, Coding | None]:
    """How far a position lies 5' of the nearest coding start, and which one.

    Negative means upstream of the start in that gene's own reading direction,
    which is where a promoter sits.  Both strands are considered and the gene
    whose start is nearest in its own direction wins.
    """
    best: tuple[int, Coding | None] = (10 ** 9, None)
    for coding in codings:
        if coding.strand == "plus":
            distance = position - coding.start_codon
        else:
            distance = coding.start_codon - position
        if abs(distance) < abs(best[0]):
            best = (distance, coding)
    return best


def promoter_window(sequence: str, coding: Coding, upstream: int,
                    downstream: int) -> str | None:
    """The DNA around a start codon, in the gene's own reading direction."""
    if coding.strand == "plus":
        lo = coding.start_codon - upstream
        hi = coding.start_codon + downstream
        if lo < 0 or hi > len(sequence):
            return None
        return sequence[lo:hi]
    lo = coding.start_codon + 3 - downstream
    hi = coding.start_codon + 3 + upstream
    if lo < 0 or hi > len(sequence):
        return None
    return reverse_complement(sequence[lo:hi])
