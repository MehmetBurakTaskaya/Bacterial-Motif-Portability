"""Scoring a matrix in a genome it was not built in.

There are no known binding sites in the test frame, so transfer cannot be
measured as sites against non-sites.  What can be measured is whether a matrix
finds in real promoters something it does not find in sequence matched to those
promoters, and two matched comparisons are used because they fail differently.

**Against a dinucleotide-preserving shuffle of the same promoter.**  This holds
base and neighbour-pair composition fixed and destroys arrangement.  It is the
conventional test, and it has a known weakness: bacterial promoters are
AT-rich, several of these matrices are AT-rich, and a shuffle of an AT-rich
promoter is still an AT-rich promoter only in a different order, so a matrix
can clear this bar without recognising anything that matters.

**Against interior coding sequence of the same genome.**  This changes
composition in the direction that matters, because coding sequence is less
AT-rich, and asks whether the matrix prefers promoters specifically.

**The statistic is a tail, not an area under a curve.**  An area under the
curve over all of a genome's promoters was the pre-registered statistic and it
failed its positive control: run in the three genomes the matrices were built
in, where the sites are known to be there, it reads 0.521 against a shuffle,
which is what it reads across the whole frame.  The reason is dilution.  A
factor regulates tens of promoters in a genome of four thousand genes, 155 of
4,320 for Crp and 4 of 4,320 for GlpR, so almost every promoter in the sample
genuinely has no site and an average over all of them cannot see the few that
do.  What does see them is the upper tail: how many more promoters clear the
99th percentile of their own null than the one in a hundred expected.  In the
same control that reads 1.73 in the median and 4.72 for Crp.  Both statistics
are reported for every pair; the tail is the one the conclusions rest on, and
the switch was decided from the source genomes, not from the frame.

The two regions compared are the same length, 250 nt, which is not cosmetic:
the statistic is the best window in a region, and the best of 235 windows beats
the best of 31 for no reason but the count.  The promoter region is the 250 nt
immediately 5' of the start codon; the coding region starts 50 nt into the gene,
past the compositionally atypical first codons.
"""
from __future__ import annotations

import numpy as np

from . import REGION_NT
from .nulls import dinucleotide_shuffle
from .pwm import NEG, encode, reverse_complement_matrix


def region(window: str, upstream: int, kind: str,
           width: int = REGION_NT) -> str | None:
    """One matched region of a promoter window, or None if it does not fit."""
    if kind == "promoter":
        start, stop = upstream - width, upstream
    elif kind == "coding":
        start, stop = upstream + 50, upstream + 50 + width
    else:
        raise ValueError(f"unknown region {kind!r}")
    if start < 0 or stop > len(window):
        return None
    return window[start:stop]


def shuffle_regions(regions: list[str], rng: np.random.Generator) -> list[str]:
    """One dinucleotide-preserving shuffle per region.

    Shuffled once per region and reused for every matrix: the null depends on
    the sequence, not on the matrix, and reshuffling per matrix would only add
    noise that differs between matrices.
    """
    return [dinucleotide_shuffle(r, rng) for r in regions]


def best_scores(matrix: np.ndarray, sequences: list[str],
                both_strands: bool = True) -> np.ndarray:
    """The best window score in each sequence, scored in one batch.

    Every sequence must be the same length, which the matched regions are.
    """
    if not sequences:
        return np.empty(0)
    lengths = {len(s) for s in sequences}
    if len(lengths) != 1:
        raise ValueError(f"regions are not one length: {sorted(lengths)}")
    length = lengths.pop()
    width = matrix.shape[1]
    if length < width:
        return np.full(len(sequences), NEG)

    codes = np.stack([encode(s) for s in sequences])          # (n, length)
    windows = np.lib.stride_tricks.sliding_window_view(codes, width, axis=1)
    bad = (windows < 0).any(axis=2)
    safe = np.where(windows < 0, 0, windows)
    columns = np.arange(width)

    forward = matrix[safe, columns].sum(axis=2)
    if both_strands:
        reverse = reverse_complement_matrix(matrix)[safe, columns].sum(axis=2)
        scores = np.maximum(forward, reverse)
    else:
        scores = forward
    scores = np.where(bad, NEG, scores)
    best = scores.max(axis=1)
    return np.where(np.all(bad, axis=1), NEG, best)


def usable(scores: np.ndarray) -> np.ndarray:
    return scores[scores > NEG]


def gc_fraction(sequences: list[str]) -> float:
    joined = "".join(sequences)
    codes = encode(joined)
    good = codes[codes >= 0]
    if good.size == 0:
        return float("nan")
    return float(((good == 1) | (good == 2)).mean())


def enrichment_at_tail(observed: np.ndarray, null: np.ndarray,
                       percentile: float = 99.0) -> dict:
    """How many more promoters clear the null's upper tail than chance gives.

    1.0 is chance.  The threshold comes from the null drawn for these same
    promoters, so it adapts to the genome's composition rather than being a
    fixed score that means different things in a GC-rich and an AT-rich genome.
    """
    if observed.size == 0 or null.size == 0:
        return dict(enrichment=float("nan"), hits=0, expected=0.0,
                    threshold=float("nan"))
    threshold = float(np.percentile(null, percentile))
    expected_rate = (100.0 - percentile) / 100.0
    hits = int((observed > threshold).sum())
    expected = expected_rate * observed.size
    return dict(enrichment=(hits / expected) if expected else float("nan"),
                hits=hits, expected=expected, threshold=threshold)


def bootstrap_enrichment(observed: np.ndarray, null: np.ndarray,
                         percentile: float = 99.0, draws: int = 400,
                         seed: int = 0) -> tuple[float, float]:
    """Percentile interval from resampling promoters with their paired nulls."""
    n = observed.size
    if n < 2 or null.size == 0:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    values = np.empty(draws)
    for draw in range(draws):
        pick = rng.integers(0, n, n)
        values[draw] = enrichment_at_tail(observed[pick], null[pick],
                                          percentile)["enrichment"]
    return (float(np.nanpercentile(values, 2.5)),
            float(np.nanpercentile(values, 97.5)))
