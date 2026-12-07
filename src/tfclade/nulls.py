"""Null models for sequence motif enrichment.

Three nulls, in increasing strictness:

``mononucleotide``
    Shuffle each window independently.  Preserves each window's base
    composition, destroys all order.

``dinucleotide``
    Altschul--Erickson shuffle: preserves every dinucleotide count of the
    window, and its first and last base.  This is the null that matters for
    purine-rich motifs, because AGG-type k-mers are partly explained by a
    genome's dinucleotide bias alone.

``column``
    Shuffle the rows within each alignment column.  Preserves the
    position-specific base composition across the dataset and destroys
    linkage between positions, so it tests whether a motif is more than the
    product of its per-position frequencies.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np


def mononucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    a = np.frombuffer(seq.encode(), dtype="S1")
    return b"".join(rng.permutation(a)).decode()


def dinucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    """Altschul--Erickson doublet-preserving shuffle.

    Returns a sequence with exactly the same dinucleotide counts, the same
    first base and the same last base as ``seq``.
    """
    if len(seq) < 3:
        return seq
    first, last = seq[0], seq[-1]

    out_edges: dict[str, list[str]] = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        out_edges[a].append(b)

    # Reserve, for every vertex but the last, a final departing edge such that
    # following those edges from anywhere reaches the last vertex.  Without
    # this the random walk can strand itself and not use every edge.
    for _ in range(1000):
        reserved = {v: rng.choice(e) for v, e in out_edges.items() if v != last}
        if _reaches_last(reserved, last):
            break
    else:  # pragma: no cover - 4 letters converge long before this
        raise RuntimeError("could not find a connected set of last edges")

    walk_order: dict[str, list[str]] = {}
    for v, e in out_edges.items():
        rest = list(e)
        if v in reserved:
            rest.remove(reserved[v])
            rng.shuffle(rest)
            rest.append(reserved[v])
        else:
            rng.shuffle(rest)
        walk_order[v] = rest

    pos = dict.fromkeys(walk_order, 0)
    out = [first]
    cur = first
    for _ in range(len(seq) - 1):
        nxt = walk_order[cur][pos[cur]]
        pos[cur] += 1
        out.append(nxt)
        cur = nxt
    return "".join(out)


def _reaches_last(reserved: dict[str, str], last: str) -> bool:
    for v in reserved:
        seen = {v}
        u = v
        while u != last:
            u = reserved.get(u)
            if u is None or u in seen:
                return False
            seen.add(u)
    return True


def column_shuffle(windows: list[str], rng: np.random.Generator) -> list[str]:
    arr = np.array([list(w) for w in windows])
    for j in range(arr.shape[1]):
        arr[:, j] = rng.permutation(arr[:, j])
    return ["".join(row) for row in arr]


SHUFFLERS = {"mononucleotide": mononucleotide_shuffle,
             "dinucleotide": dinucleotide_shuffle}


def shuffled_sets(windows: list[str], kind: str, n: int, seed: int):
    """Yield ``n`` shuffled copies of ``windows`` under the named null."""
    rng = np.random.default_rng(seed)
    if kind == "column":
        for _ in range(n):
            yield column_shuffle(windows, rng)
        return
    shuffle = SHUFFLERS[kind]
    for _ in range(n):
        yield [shuffle(w, rng) for w in windows]
