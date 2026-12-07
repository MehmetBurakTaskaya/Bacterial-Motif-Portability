"""Position weight matrices, scored against the background they will be used on.

Two choices here decide what every later number means, so both are written out.

**The background is the genome's own base composition, not a uniform quarter.**
The source genomes run from 43 % GC (*Bacillus subtilis*) to 66 % (*Pseudomonas
aeruginosa*).  A GC-rich motif scored against a uniform background in a GC-rich
genome scores well for the trivial reason that its bases are common there, and
a scan reported that way measures composition rather than recognition.  The
log-odds matrix therefore divides by the composition of the sequence being
scanned, and the information content below is a relative entropy against that
same background rather than ``2 - H``.

**A site is scored on both strands.**  Most bacterial factors bind as dimers at
sites with no strand of their own, and the mirror's own strand column shows
sites on both.  The score of a window is the better of the two orientations,
obtained by scoring with the reverse-complemented matrix rather than by
reverse-complementing the sequence.
"""
from __future__ import annotations

import numpy as np

from . import PSEUDOCOUNT

BASES = "ACGT"
INDEX = {base: i for i, base in enumerate(BASES)}
NEG = -1e9                      # a window containing an ambiguous base cannot score


def encode(sequence: str) -> np.ndarray:
    """0..3 for A, C, G, T and -1 for anything else."""
    table = np.full(256, -1, dtype=np.int8)
    for base, i in INDEX.items():
        table[ord(base)] = i
        table[ord(base.lower())] = i
    return table[np.frombuffer(sequence.encode("ascii", "replace"), dtype=np.uint8)]


def base_composition(sequence: str, pseudocount: float = 1.0) -> np.ndarray:
    """Mononucleotide frequencies of a sequence, ambiguous bases excluded."""
    codes = encode(sequence)
    counts = np.bincount(codes[codes >= 0], minlength=4).astype(float)
    counts += pseudocount
    return counts / counts.sum()


def count_matrix(sites: list[str], pseudocount: float = PSEUDOCOUNT) -> np.ndarray:
    """A 4 x width count matrix. Every site must already be the same width."""
    widths = {len(s) for s in sites}
    if len(widths) != 1:
        raise ValueError(f"sites are not one width: {sorted(widths)}")
    width = widths.pop()
    counts = np.full((4, width), float(pseudocount))
    for site in sites:
        codes = encode(site)
        for position, code in enumerate(codes):
            if code >= 0:
                counts[code, position] += 1.0
    return counts


def frequency_matrix(counts: np.ndarray) -> np.ndarray:
    return counts / counts.sum(axis=0, keepdims=True)


def log_odds(frequencies: np.ndarray, background: np.ndarray) -> np.ndarray:
    """Log2 odds against the background.

    A base absent from a column would give minus infinity, so every matrix
    built through :class:`Motif` carries a pseudocount; frequencies passed in
    directly are the caller's responsibility.
    """
    with np.errstate(divide="ignore"):
        return np.log2(frequencies / background[:, None])


def information_content(frequencies: np.ndarray,
                        background: np.ndarray) -> np.ndarray:
    """Relative entropy of each column against the background, in bits.

    Against a uniform background this is the familiar ``2 - H``; against a
    skewed one it is the quantity that actually says how much a column tells
    you beyond what the genome's composition already would.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        term = frequencies * np.log2(frequencies / background[:, None])
    # a base absent from a column contributes nothing: 0 * log2(0) is 0 here,
    # not the nan that the expression above returns for it
    return np.where(frequencies > 0, term, 0.0).sum(axis=0)


def reverse_complement_matrix(matrix: np.ndarray) -> np.ndarray:
    return matrix[::-1, ::-1]


def scan(matrix: np.ndarray, sequence: str,
         both_strands: bool = True) -> np.ndarray:
    """Log-odds score of every window of the matrix's width.

    Returns one score per start position; windows holding an ambiguous base get
    ``NEG``.  With ``both_strands`` the better orientation is kept.
    """
    width = matrix.shape[1]
    codes = encode(sequence)
    if codes.size < width:
        return np.empty(0)
    windows = np.lib.stride_tricks.sliding_window_view(codes, width)
    bad = (windows < 0).any(axis=1)
    safe = np.where(windows < 0, 0, windows)
    columns = np.arange(width)

    forward = matrix[safe, columns].sum(axis=1)
    if both_strands:
        reverse = reverse_complement_matrix(matrix)[safe, columns].sum(axis=1)
        scores = np.maximum(forward, reverse)
    else:
        scores = forward
    return np.where(bad, NEG, scores)


def best_score(matrix: np.ndarray, sequence: str,
               both_strands: bool = True) -> float:
    scores = scan(matrix, sequence, both_strands)
    return float(scores.max()) if scores.size else NEG


def max_possible(matrix: np.ndarray) -> float:
    return float(matrix.max(axis=0).sum())


class Motif:
    """One factor's matrix, with the material it was built from kept alongside."""

    def __init__(self, factor: str, organism: str, accession: str,
                 sites: list[str], background: np.ndarray,
                 pseudocount: float = PSEUDOCOUNT,
                 flanks: list[tuple[str, str]] | None = None,
                 operons: list[str] | None = None):
        self.factor = factor
        self.organism = organism
        self.accession = accession
        self.sites = list(sites)
        #: the DNA on each side of each site, in the factor's own orientation,
        #: kept because it is the null the matrix is judged against
        self.flanks = list(flanks) if flanks is not None else [("", "")] * len(self.sites)
        if len(self.flanks) != len(self.sites):
            raise ValueError("one pair of flanks is needed per site")
        #: the operon each site was reported for.  Several sites in one
        #: promoter are one observation of the motif, not several, so this is
        #: the unit that leave-one-out and the bootstrap work on.
        self.operons = ([str(o) for o in operons] if operons is not None
                        else [f"site{i}" for i in range(len(self.sites))])
        if len(self.operons) != len(self.sites):
            raise ValueError("one operon label is needed per site")
        self.background = np.asarray(background, dtype=float)
        self.counts = count_matrix(self.sites, pseudocount)
        self.frequencies = frequency_matrix(self.counts)
        self.matrix = log_odds(self.frequencies, self.background)
        self.ic = information_content(self.frequencies, self.background)

    @property
    def width(self) -> int:
        return self.counts.shape[1]

    @property
    def n_sites(self) -> int:
        return len(self.sites)

    @property
    def n_operons(self) -> int:
        return len(set(self.operons))

    @property
    def total_ic(self) -> float:
        return float(self.ic.sum())

    def consensus(self) -> str:
        return "".join(BASES[i] for i in self.frequencies.argmax(axis=0))

    def admitted(self, min_width: int, min_ic: float) -> bool:
        return self.width >= min_width and self.total_ic >= min_ic

    def __repr__(self) -> str:
        return (f"Motif({self.factor} in {self.organism.split()[0]}, "
                f"n={self.n_sites} in {self.n_operons} operons, w={self.width}, "
                f"IC={self.total_ic:.1f} bits, {self.consensus()})")
