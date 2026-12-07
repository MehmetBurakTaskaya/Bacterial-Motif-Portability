"""Does a matrix separate its own sites from the DNA immediately around them?

A matrix scored on the sites it was built from will always look good, so every
score here is a leave-one-out score: the site being scored is removed from the
counts first.  Subtracting its one-hot encoding from the full count matrix
gives exactly the matrix the other n-1 sites would have produced.

Two nulls are used, and they ask different questions.

**The local-flank null** scores the fifty nucleotides on each side of the site,
scanned separately so that no window overlaps the site.  This is DNA from the
same locus, the same replication strand and the same local composition as the
site, which a genome-wide shuffle is not.  If a matrix cannot tell its own site
from the hundred bases touching it, a genome-wide scan with it is noise.

**The dinucleotide null** shuffles each site while preserving its dinucleotide
composition, which keeps the base and neighbour-pair statistics the motif's own
sequence carries and destroys only the arrangement.

Both are summarised as the probability that a site outscores a null window,
which is 0.5 when a matrix carries nothing and 1.0 when it separates perfectly.
Uncertainty comes from a bootstrap over sites, not over windows: the sixty-odd
flank windows around one site are not sixty independent observations.
"""
from __future__ import annotations

import numpy as np

from . import FLANK, NULL_DRAWS, SEED
from .nulls import dinucleotide_shuffle
from .pwm import (NEG, encode, frequency_matrix, log_odds, scan)


def one_hot(site: str, width: int) -> np.ndarray:
    counts = np.zeros((4, width))
    for position, code in enumerate(encode(site)):
        if code >= 0:
            counts[code, position] += 1.0
    return counts


def leave_one_out(motif, index: int) -> np.ndarray:
    """The matrix the other sites would have given, as a log-odds matrix."""
    return leave_group_out(motif, [index])


def leave_group_out(motif, indices) -> np.ndarray:
    """The matrix left after removing every site in ``indices``."""
    counts = motif.counts.copy()
    for index in indices:
        counts -= one_hot(motif.sites[index], motif.width)
    if (counts <= 0).any():
        counts = np.clip(counts, 1e-9, None)
    return log_odds(frequency_matrix(counts), motif.background)


def operon_groups(motif) -> dict[str, list[int]]:
    groups: dict[str, list[int]] = {}
    for index, operon in enumerate(motif.operons):
        groups.setdefault(operon, []).append(index)
    return groups


def flank_scores(matrix: np.ndarray, left: str, right: str) -> np.ndarray:
    """Windows from each flank, scanned separately so none touches the site."""
    pieces = [scan(matrix, side) for side in (left, right) if side]
    if not pieces:
        return np.empty(0)
    scores = np.concatenate(pieces)
    return scores[scores > NEG]


def probability_of_separation(observed: np.ndarray,
                              null: np.ndarray) -> float:
    """P(a site outscores a null window), ties counted as half.

    This is the Mann-Whitney statistic, which equals the area under the ROC
    curve; it is reported rather than a p-value because it says how much
    separation there is and not only that there is some.
    """
    if observed.size == 0 or null.size == 0:
        return float("nan")
    joint = np.concatenate([observed, null])
    order = joint.argsort(kind="mergesort")
    ranks = np.empty(joint.size, dtype=float)
    ranks[order] = np.arange(1, joint.size + 1)
    # average the ranks of tied values, so a flat matrix gives exactly 0.5
    unique, inverse, counts = np.unique(joint, return_inverse=True,
                                        return_counts=True)
    sums = np.bincount(inverse, weights=ranks)
    ranks = (sums / counts)[inverse]
    n, m = observed.size, null.size
    u = ranks[:n].sum() - n * (n + 1) / 2
    return float(u / (n * m))


def site_table(motif, unit: str = "operon") -> dict[str, np.ndarray]:
    """Held-out scores for every site and for both of its nulls.

    With ``unit="operon"`` the whole promoter is removed before a site in it is
    scored.  Several sites in one promoter are near-copies of each other, and
    leaving only the scored one out still leaves its neighbours in the counts:
    GlpR's twenty sites sit in four operons, so site-level leave-one-out scores
    it against a matrix built largely from the same promoters.
    """
    rng = np.random.default_rng(SEED)
    groups = operon_groups(motif)
    held = ({i: groups[motif.operons[i]] for i in range(len(motif.sites))}
            if unit == "operon" else
            {i: [i] for i in range(len(motif.sites))})
    observed, flank, shuffled, owner = [], [], [], []
    for index, site in enumerate(motif.sites):
        matrix = leave_group_out(motif, held[index])
        observed.append(scan(matrix, site).max())
        left, right = motif.flanks[index]
        local = flank_scores(matrix, left, right)
        flank.append(local)
        owner.append(np.full(local.size, index))
        shuffled.append(scan(matrix, dinucleotide_shuffle(site, rng)).max())
    operon_index = np.array([sorted(groups).index(o) for o in motif.operons])
    return dict(observed=np.asarray(observed, dtype=float),
                flank=np.concatenate(flank) if flank else np.empty(0),
                flank_owner=np.concatenate(owner) if owner else np.empty(0, int),
                shuffled=np.asarray(shuffled, dtype=float),
                operon=operon_index)


def bootstrap_separation(observed: np.ndarray, null: np.ndarray,
                         owner: np.ndarray | None = None,
                         cluster: np.ndarray | None = None,
                         draws: int = NULL_DRAWS,
                         seed: int = SEED) -> tuple[float, float]:
    """A percentile interval from resampling clusters, not windows.

    ``cluster`` names the independent unit, normally the operon; whole clusters
    are drawn with replacement and every site and null window inside a drawn
    cluster comes with it.  Resampling windows, or even sites, would report an
    interval from more independent observations than the matrix rests on: for a
    factor with twenty sites in four operons the honest n is four.
    """
    rng = np.random.default_rng(seed)
    if observed.size < 2 or null.size == 0:
        return (float("nan"), float("nan"))
    if cluster is None:
        cluster = np.arange(observed.size)
    units = np.unique(cluster)
    if units.size < 2:
        return (float("nan"), float("nan"))
    members = {u: np.flatnonzero(cluster == u) for u in units}

    values = np.empty(draws)
    for draw in range(draws):
        pick = rng.choice(units, units.size, replace=True)
        rows = np.concatenate([members[u] for u in pick])
        if owner is None:
            values[draw] = probability_of_separation(observed[rows],
                                                     null[rows])
        else:
            # one block per drawn row, so a cluster drawn twice contributes
            # its windows twice; a boolean mask would count it once
            chosen = np.concatenate([null[owner == row] for row in rows])
            values[draw] = probability_of_separation(observed[rows], chosen)
    return (float(np.percentile(values, 2.5)),
            float(np.percentile(values, 97.5)))
