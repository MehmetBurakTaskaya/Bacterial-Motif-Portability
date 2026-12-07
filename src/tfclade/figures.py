"""The figures, each built by a function that returns its matplotlib figure.

Style is set here in plain matplotlib rather than through any external helper,
so the figures come out the same on anyone's machine after ``pip install -e .``

Conventions kept throughout: chance is drawn as a dashed rule in every panel
that has one, 0.5 for an area under a curve and 1.0 for an enrichment; the
three source genomes keep one colour each; a matrix that clears its calibrated
bar in its own genome is drawn filled and one that does not is drawn grey, in
every panel where the distinction exists; and the unit of replication is named
in the panel, because these numbers are computed over promoters within a
replicon and summarised over replicons.
"""
from __future__ import annotations

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

PAGE, COLUMN = 7.2, 3.5          # inches: a journal page width and one column
CHANCE = 0.5

FOCAL = "#8f2d6e"
SOURCE_COLOUR = {"Escherichia": "#2f6f8f", "Bacillus": "#6b7a3a",
                 "Pseudomonas": "#b4844f"}
NULL_GREY = "#9aa0a6"
META_GREY = "#5f6368"
ADMITTED, EXCLUDED = "#2f6f8f", "#c9ced4"


def apply_style(base: int = 9) -> None:
    mpl.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base - 1,
        "legend.fontsize": base - 1, "xtick.labelsize": base - 2,
        "ytick.labelsize": base - 2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def _letter(ax, letter: str = "", dx: float = -0.17, dy: float = 1.04) -> None:
    if letter:
        ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold",
                fontsize=mpl.rcParams["font.size"] + 1, va="bottom", ha="left")


def _rule(ax, value: float, axis: str = "y") -> None:
    line = ax.axhline if axis == "y" else ax.axvline
    line(value, color=META_GREY, lw=0.8, ls=(0, (4, 3)), zorder=0)


def _source(name: str) -> str:
    return str(name).split()[0]


def _colour(name: str) -> str:
    return SOURCE_COLOUR.get(_source(name), NULL_GREY)


def _small() -> float:
    return mpl.rcParams["font.size"] - 2


def _tiny() -> float:
    return max(7.0, mpl.rcParams["font.size"] - 3)


# --------------------------------------------------------------------------
def collection(motifs: pd.DataFrame, lineages: pd.DataFrame, min_sites: int):
    """What the published collection can and cannot support."""
    fig, axes = plt.subplots(1, 3, figsize=(PAGE, 2.6),
                             gridspec_kw=dict(wspace=0.5,
                                              width_ratios=[1.05, 1.0, 1.15]))

    ax = axes[0]
    ordered = motifs.sort_values("sites_used", ascending=False,
                                 ignore_index=True)
    colours = [ADMITTED if a else EXCLUDED for a in ordered["admitted"]]
    ax.bar(np.arange(len(ordered)), ordered["sites_used"], color=colours,
           width=0.85, lw=0)
    ax.axhline(min_sites, color=FOCAL, lw=0.9, ls=(0, (4, 3)))
    ax.text(len(ordered) * 0.45, min_sites * 1.35, f"{min_sites} sites",
            color=FOCAL, fontsize=_small())
    ax.set_yscale("log")
    ax.set_xlabel(f"factor-genome pair ({len(ordered)})")
    ax.set_ylabel("verified sites of one width")
    ax.set_title(f"{int(ordered['admitted'].sum())} of {len(ordered)} pairs"
                 "\nclear the floor")
    ax.margins(x=0.02)
    _letter(ax, "a")

    ax = axes[1]
    admitted = motifs[motifs["admitted"]]
    rejected = motifs[~motifs["admitted"] & motifs["total_ic"].notna()]
    ax.scatter(rejected["sites_used"], rejected["total_ic"], s=16,
               facecolor="none", edgecolor=NULL_GREY, lw=0.8, zorder=2)
    ax.scatter(admitted["sites_used"], admitted["total_ic"], s=18, zorder=3,
               color=[_colour(o) for o in admitted["organism"]], lw=0)
    for _, row in motifs.iterrows():
        if row["factor"] in ("Fis", "Crp") and pd.notna(row["total_ic"]):
            ax.annotate(row["factor"], (row["sites_used"], row["total_ic"]),
                        textcoords="offset points", xytext=(4, -1),
                        fontsize=_tiny(), color=META_GREY)
    ax.set_xscale("log")
    ax.set_xlabel("sites the matrix rests on")
    ax.set_ylabel("information content (bits)")
    ax.set_title("more sites is not" "\nmore information")
    ax.margins(0.08)
    _letter(ax, "b")

    ax = axes[2]
    counts = lineages["phylum"].value_counts()
    source_phyla = {"Pseudomonadota", "Bacillota"}
    colours = [FOCAL if p in source_phyla else EXCLUDED for p in counts.index]
    ax.bar(np.arange(len(counts)), counts.to_numpy(), color=colours,
           width=0.9, lw=0)
    inside = int(counts[[p for p in counts.index if p in source_phyla]].sum())
    ax.set_xlabel(f"phylum of the test frame ({len(counts)})")
    ax.set_ylabel("replicons (one per order)")
    ax.set_title(f"every matrix comes from 2 phyla;"
                 f"\n{len(counts)} are tested")
    ax.annotate(f"{inside} of {int(counts.sum())} replicons"
                "\nin a source phylum",
                (2.0, counts.max() * 0.68), color=FOCAL, fontsize=_small())
    ax.margins(x=0.02)
    _letter(ax, "c")
    return fig


# --------------------------------------------------------------------------
def own_flanks(specificity: pd.DataFrame):
    """Every matrix separates its own sites from the DNA touching them."""
    fig, axes = plt.subplots(1, 2, figsize=(PAGE, 2.8),
                             gridspec_kw=dict(wspace=0.36,
                                              width_ratios=[1.25, 1.0]))

    ax = axes[0]
    order = specificity.sort_values("separation_flank", ignore_index=True)
    y = np.arange(len(order))
    ax.hlines(y, order["flank_ci_low"], order["flank_ci_high"],
              color=[_colour(o) for o in order["organism"]], lw=1.6)
    ax.scatter(order["separation_flank"], y, s=14, zorder=3,
               color=[_colour(o) for o in order["organism"]], lw=0)
    _rule(ax, CHANCE, axis="x")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.factor} ({_source(r.organism)[:4]})"
                        for r in order.itertuples()], fontsize=_small())
    ax.set_xlabel("P(site outscores a window of its own flanks)")
    ax.set_title("all 18 matrices hold at home"
                 "\npromoter held out; interval over operons")
    ax.set_xlim(0.45, 1.03)
    ax.margins(y=0.02)
    _letter(ax, "a", dx=-0.46)

    ax = axes[1]
    ax.plot([0.6, 1.02], [0.6, 1.02], color=META_GREY, lw=0.8, ls=(0, (4, 3)),
            zorder=0)
    ax.scatter(specificity["separation_flank"],
               specificity["separation_shuffle"], s=20, lw=0,
               color=[_colour(o) for o in specificity["organism"]])
    for _, row in specificity.iterrows():
        if row["separation_flank"] - row["separation_shuffle"] > 0.12:
            ax.annotate(row["factor"],
                        (row["separation_flank"], row["separation_shuffle"]),
                        textcoords="offset points", xytext=(5, 5), ha="left",
                        fontsize=_tiny(), color=META_GREY)
    ax.set_xlabel("against its own flanks")
    ax.set_ylabel("against a shuffle of the site")
    ax.set_title("the two nulls disagree" "\nfor AT-rich boxes")
    ax.set_xlim(0.84, 1.02)
    ax.set_ylim(0.66, 1.02)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=s)
               for s, c in SOURCE_COLOUR.items()]
    ax.legend(handles=handles, loc="lower right", handletextpad=0.3,
              fontsize=_small())
    _letter(ax, "b")
    return fig


# --------------------------------------------------------------------------
def calibration(control: pd.DataFrame, random: pd.DataFrame):
    """Why the statistic changed, and what bar a matrix has to clear."""
    fig, axes = plt.subplots(1, 2, figsize=(PAGE, 2.9),
                             gridspec_kw=dict(wspace=0.34))

    ax = axes[0]
    ax.scatter(control["sep_shuffle"], control["enrichment_shuffle"], s=22,
               lw=0, color=[_colour(o) for o in control["organism"]])
    _rule(ax, CHANCE, axis="x")
    _rule(ax, 1.0)
    top = control.nlargest(5, "enrichment_shuffle")
    for position, (_, row) in enumerate(top.iterrows()):
        ax.annotate(row["factor"],
                    (row["sep_shuffle"], row["enrichment_shuffle"]),
                    textcoords="offset points",
                    xytext=(5, 4) if position % 2 == 0 else (5, -9),
                    fontsize=_tiny(), color=META_GREY)
    ax.set_xlabel("area under the curve over all promoters")
    ax.set_ylabel("tail enrichment at the 99th percentile")
    ax.set_title("in the genome the matrix came from,"
                 "\nonly the tail sees the sites")
    ax.margins(0.09)
    _letter(ax, "a")

    ax = axes[1]
    merged = control.merge(random, left_on=["factor", "organism"],
                           right_on=["matched_to", "organism"], how="inner")
    limit = float(max(merged["enrichment_shuffle"].max(),
                      merged["p95"].max())) * 1.3
    ax.plot([0, limit], [0, limit], color=META_GREY, lw=0.8, ls=(0, (4, 3)),
            zorder=0)
    above = merged["enrichment_shuffle"] > merged["p95"]
    ax.scatter(merged.loc[above, "p95"],
               merged.loc[above, "enrichment_shuffle"], s=22, lw=0,
               color=ADMITTED, label=f"above ({int(above.sum())})")
    ax.scatter(merged.loc[~above, "p95"],
               merged.loc[~above, "enrichment_shuffle"], s=22,
               facecolor="none", edgecolor=NULL_GREY, lw=0.9,
               label=f"below ({int((~above).sum())})")
    named = pd.concat([merged.nlargest(3, "enrichment_shuffle"),
                       merged.nsmallest(1, "enrichment_shuffle")])
    for position, (_, row) in enumerate(named.iterrows()):
        ax.annotate(row["factor"], (row["p95"], row["enrichment_shuffle"]),
                    textcoords="offset points",
                    # the last one is the weakest matrix and sits low, so it
                    # is labelled above the point to clear the axis title
                    xytext=(0, 9) if position == len(named) - 1 else
                           ((6, 3) if position % 2 == 0 else (-6, 6)),
                    ha="center" if position == len(named) - 1 else
                       ("left" if position % 2 == 0 else "right"),
                    fontsize=_tiny(), color=META_GREY)
    ax.set_xlabel("a random matrix of the same shape (95th percentile)")
    ax.set_ylabel("the published matrix")
    ax.set_title(f"{int(above.sum())} of {len(merged)} published matrices beat"
                 "\nrandom sequence in their own genome")
    ax.set_xlim(0, float(merged["p95"].max()) * 1.25)
    ax.set_ylim(0, float(merged["enrichment_shuffle"].max()) * 1.15)
    ax.legend(loc="upper left", handletextpad=0.3, fontsize=_small())
    _letter(ax, "b")
    return fig


# --------------------------------------------------------------------------
def across_the_tree(summary: pd.DataFrame, expected: float = 0.05):
    """How far the ones that work at home carry across the tree."""
    fig, ax = plt.subplots(figsize=(PAGE * 0.66, 3.3))
    order = summary.sort_values(["works_at_home", "fraction_of_orders"],
                               ascending=[True, True], ignore_index=True)
    y = np.arange(len(order))
    colours = [ADMITTED if w else NULL_GREY for w in order["works_at_home"]]
    ax.barh(y, order["fraction_of_orders"], color=colours, height=0.74, lw=0)
    ax.axvline(expected, color=FOCAL, lw=1.0, ls=(0, (4, 3)), zorder=3)
    # set out in clear space to the right, with a thin leader back to the rule
    ax.annotate(f"{expected:.0%} expected" "\nwith no signal",
                xy=(expected, 6.4), xytext=(0.082, 6.4), color=FOCAL,
                fontsize=_small(), va="center", ha="left",
                arrowprops=dict(arrowstyle="-", color=FOCAL, lw=0.7,
                                shrinkA=2, shrinkB=1))
    ax.set_yticks(y)
    ax.set_yticklabels(order["matrix"], fontsize=_small())
    ax.set_xlabel("orders of 231 where the matrix clears its calibrated bar")
    ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))
    ax.set_title("even the matrices that work at home reach"
                 "\nonly part of the tree")
    handles = [plt.Line2D([], [], marker="s", ls="", color=ADMITTED,
                          label="works in its own genome"),
               plt.Line2D([], [], marker="s", ls="", color=NULL_GREY,
                          label="does not")]
    ax.legend(handles=handles, loc="lower right", handletextpad=0.3,
              fontsize=_small())
    ax.margins(y=0.02)
    return fig


# --------------------------------------------------------------------------
def composition(calibrated: pd.DataFrame, summary: pd.DataFrame,
                rho_at: float, rho_gc_median: float):
    """What is left once the genome's own composition is accounted for."""
    fig, axes = plt.subplots(1, 2, figsize=(PAGE, 2.9),
                             gridspec_kw=dict(wspace=0.38))

    ax = axes[0]
    ax.scatter(summary["motif_at"], summary["fraction_of_orders"], s=22, lw=0,
               color=[ADMITTED if w else NULL_GREY
                      for w in summary["works_at_home"]])
    named = summary.nlargest(4, "fraction_of_orders")
    for position, (_, row) in enumerate(named.iterrows()):
        ax.annotate(row["factor"],
                    (row["motif_at"], row["fraction_of_orders"]),
                    textcoords="offset points",
                    xytext=(6, 1) if position % 2 == 0 else (-6, 1),
                    ha="left" if position % 2 == 0 else "right",
                    fontsize=_tiny(), color=META_GREY)
    ax.set_xlabel("AT content of the matrix")
    ax.set_ylabel("orders cleared")
    ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))
    ax.set_title(f"against a shape-matched null, AT content"
                 f"\nexplains little: Spearman {rho_at:+.2f}, 18 matrices")
    ax.margins(0.1)
    _letter(ax, "a")

    ax = axes[1]
    at = dict(zip(summary["matrix"], summary["motif_at"]))
    cmap = mpl.colormaps["cividis"]
    norm = mpl.colors.Normalize(min(at.values()), max(at.values()))
    for matrix, part in calibrated.groupby("matrix"):
        part = part.sort_values("gc_promoter")
        smooth = part["ratio_to_random"].rolling(
            25, center=True, min_periods=8).mean()
        ax.plot(part["gc_promoter"], smooth, lw=1.0, alpha=0.9,
                color=cmap(norm(at.get(matrix, 0.65))))
    _rule(ax, 1.0)
    ax.set_xlabel("GC of the test genome's promoters")
    ax.set_ylabel("real enrichment / random, same shape")
    ax.set_title(f"and the GC trend is small once the null"
                 f"\nis matched: median Spearman {rho_gc_median:+.2f}")
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                       pad=0.03, fraction=0.05)
    bar.set_label("matrix AT content", fontsize=mpl.rcParams["font.size"] - 1)
    bar.ax.tick_params(labelsize=_small())
    _letter(ax, "b")
    return fig
