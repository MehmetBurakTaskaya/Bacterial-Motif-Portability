"""The result, with every matrix judged against a random matrix of its own shape.

A tail enrichment is not interpretable on its own.  Matrices built from random
stretches of a genome's own promoters already read about 1.2 in the median, and
higher in GC-rich genomes, so the bar a real matrix has to clear depends on its
shape and on the genome it is scanned in.  ``control_frame_random.py`` measured
that bar: five random matrices of each shape in each of the 231 replicons.

The threshold used here is the 95th percentile of those random values, taken
within a decile of promoter GC so that it adapts to composition rather than
being one number for the whole tree.  It is a percentile of the single
replicate draws, not of their per-replicon medians: a real matrix contributes
one value, and the distribution of medians-of-five is narrower, which would set
the bar too low and count noise as transfer.  A matrix "works" in a replicon
when its real enrichment exceeds that threshold, so 5 % of pairs are expected
to clear it with no signal at all and that is the number the result is read
against.

The same rule is applied to the three source genomes, where the sites are known
to be present, so that transfer is read against what the matrix manages at
home rather than against an absolute standard.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
TRANSFER = ROOT / "results" / "transfer.csv"
FRAME_RANDOM = ROOT / "results" / "frame_random.csv"
SOURCE_CONTROL = ROOT / "results" / "control_source_genomes.csv"
SOURCE_RANDOM = ROOT / "results" / "control_random_matrices.csv"
OUT_CSV = ROOT / "results" / "calibrated.csv"
OUT_SUMMARY = ROOT / "results" / "calibrated_summary.csv"
OUT_JSON = ROOT / "results" / "calibrated.json"
DECILES = 10
PERCENTILE = 95


def _benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.clip(ranked, 0, 1)
    return out


def thresholds(random: pd.DataFrame, gc: pd.Series) -> pd.DataFrame:
    """The 95th percentile of single random draws, per shape and GC decile."""
    random = random.merge(gc.rename("gc_promoter"), left_on="test_accession",
                          right_index=True, how="left")
    random["gc_bin"] = pd.qcut(random["gc_promoter"], DECILES,
                               labels=False, duplicates="drop")
    # one row per replicate: the bar is a percentile of what a single random
    # matrix reads, which is what a real matrix is being compared with
    random["replicate_values"] = random["replicate_values"].map(json.loads)
    singles = random.explode("replicate_values")
    singles["value"] = pd.to_numeric(singles["replicate_values"],
                                     errors="coerce")
    grouped = singles.groupby(["matrix", "gc_bin"], observed=True)
    return grouped.agg(
        threshold=("value",
                   lambda s: float(np.nanpercentile(s, PERCENTILE))),
        random_median=("value", "median"),
        draws=("value", "size")).reset_index()


def main() -> None:
    frame = pd.read_csv(TRANSFER)
    frame["matrix"] = (frame["factor"] + " ("
                       + frame["source"].str.split().str[0] + ")")
    random = pd.read_csv(FRAME_RANDOM)
    gc = frame.groupby("test_accession")["gc_promoter"].first()

    bars = thresholds(random, gc)
    frame["gc_bin"] = pd.qcut(frame["gc_promoter"].map(
        lambda v: v), DECILES, labels=False, duplicates="drop")
    merged = frame.merge(bars, on=["matrix", "gc_bin"], how="left")
    merged["works"] = merged["enrich_shuffle"] > merged["threshold"]
    merged["ratio_to_random"] = (merged["enrich_shuffle"]
                                 / merged["random_median"])
    merged.to_csv(OUT_CSV, index=False)

    # ---- how often does each matrix clear its own shape's bar? -----------
    summary = merged.groupby("matrix").agg(
        factor=("factor", "first"),
        source=("source", "first"),
        n_sites=("n_sites", "first"), n_operons=("n_operons", "first"),
        total_ic=("total_ic", "first"), motif_at=("motif_at", "first"),
        orders=("test_accession", "nunique"),
        works=("works", "sum"),
        median_enrichment=("enrich_shuffle", "median"),
        median_threshold=("threshold", "median"),
        median_ratio=("ratio_to_random", "median")).reset_index()

    # ---- the same rule at home ------------------------------------------
    home = pd.read_csv(SOURCE_CONTROL)
    home["matrix"] = (home["factor"] + " ("
                      + home["organism"].str.split().str[0] + ")")
    home_random = pd.read_csv(SOURCE_RANDOM)
    home_random["matrix"] = (home_random["matched_to"] + " ("
                             + home_random["organism"].str.split().str[0] + ")")
    home = home.merge(home_random[["matrix", "median", "p95"]], on="matrix",
                      how="left", suffixes=("", "_random"))
    home["works_at_home"] = home["enrichment_shuffle"] > home["p95"]
    summary = summary.merge(
        home[["matrix", "enrichment_shuffle", "p95", "works_at_home"]],
        on="matrix", how="left")
    summary = summary.rename(columns={"enrichment_shuffle": "home_enrichment",
                                      "p95": "home_random_p95"})
    summary["fraction_of_orders"] = summary["works"] / summary["orders"]
    summary = summary.sort_values(["works_at_home", "works"],
                                  ascending=[False, False],
                                  kind="mergesort", ignore_index=True)

    # the bar is a 95th percentile, so 5 % of orders clear it with no signal;
    # a matrix is above that rate only if the count says so
    expected_rate = (100 - PERCENTILE) / 100
    summary["p_above_chance"] = [
        stats.binomtest(int(w), int(n), expected_rate,
                        alternative="greater").pvalue
        for w, n in zip(summary["works"], summary["orders"])]
    summary["q_above_chance"] = _benjamini_hochberg(
        summary["p_above_chance"].to_numpy())
    summary["above_chance"] = summary["q_above_chance"] < 0.05


    print(f"{'matrix':24s} {'n':>4s} {'IC':>5s} {'home':>6s} {'rand':>6s} "
          f"{'at home':>8s} {'frame median':>13s} {'orders clearing':>16s}")
    for r in summary.to_dict("records"):
        print(f"{r['matrix']:24s} {r['n_sites']:>4d} {r['total_ic']:>5.1f} "
              f"{r['home_enrichment']:>6.2f} {r['home_random_p95']:>6.2f} "
              f"{'yes' if r['works_at_home'] else 'no':>8s} "
              f"{r['median_enrichment']:>7.2f}x vs {r['median_threshold']:.2f} "
              f"{int(r['works']):>6d}/{int(r['orders'])} "
              f"({r['fraction_of_orders']:>4.0%}) "
              f"q={r['q_above_chance']:.2g}"
              f"{' *' if r['above_chance'] else ''}")

    OUT_SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUT_SUMMARY, index=False)

    # what is left of P3 once the null is matched to the matrix's shape
    rho_at = stats.spearmanr(summary["motif_at"],
                             summary["fraction_of_orders"], nan_policy="omit")
    slopes = []
    for matrix, part in merged.groupby("matrix"):
        part = part.dropna(subset=["ratio_to_random"])
        if part["gc_promoter"].nunique() < 5:
            continue
        slopes.append(stats.spearmanr(part["gc_promoter"],
                                      part["ratio_to_random"]).statistic)
    slopes = pd.Series(slopes, dtype=float)

    works_home = summary[summary["works_at_home"] == True]
    report = dict(
        matrices=int(len(summary)),
        work_at_home=int(summary["works_at_home"].sum()),
        median_frame_enrichment=float(summary["median_enrichment"].median()),
        median_frame_threshold=float(summary["median_threshold"].median()),
        above_chance=int(summary["above_chance"].sum()),
        above_chance_matrices=summary.loc[summary["above_chance"],
                                          "matrix"].tolist(),
        orders_cleared_total=int(summary["works"].sum()),
        orders_possible=int(summary["orders"].sum()),
        fraction_cleared=float(summary["works"].sum() / summary["orders"].sum()),
        among_matrices_that_work_at_home=dict(
            matrices=int(len(works_home)),
            median_fraction_of_orders=float(
                works_home["fraction_of_orders"].median()),
            best=works_home.nlargest(3, "works")[
                ["matrix", "works", "orders"]].to_dict("records")),
    )
    report["spearman_at_vs_orders"] = float(rho_at.statistic)
    report["p_at_vs_orders"] = float(rho_at.pvalue)
    report["median_rho_gc_vs_ratio"] = float(slopes.median())
    report["negative_gc_slopes"] = int((slopes < 0).sum())
    report["gc_slope_matrices"] = int(len(slopes))
    report["expected_rate"] = (100 - PERCENTILE) / 100
    if len(summary) > 2:
        report["spearman_home_vs_frame"] = float(stats.spearmanr(
            summary["home_enrichment"], summary["fraction_of_orders"],
            nan_policy="omit").statistic)

    print(f"\n{report['above_chance']}/{report['matrices']} matrices clear the "
          f"bar in more orders than the 5 % false-positive rate allows "
          f"(Benjamini-Hochberg q < 0.05): "
          f"{', '.join(report['above_chance_matrices']) or 'none'}")
    print(f"{report['work_at_home']}/{report['matrices']} matrices clear a "
          f"random matrix of their own shape in their own genome")
    print(f"across the frame, real matrices clear the bar in "
          f"{report['orders_cleared_total']}/{report['orders_possible']} "
          f"matrix-replicon pairs ({report['fraction_cleared']:.1%})")
    print(f"among the ones that work at home, the median matrix clears it in "
          f"{report['among_matrices_that_work_at_home']['median_fraction_of_orders']:.0%}"
          f" of orders, against {report['expected_rate']:.0%} expected")
    print(f"matrix AT content against orders cleared: Spearman "
          f"{rho_at.statistic:+.2f} (p={rho_at.pvalue:.3g})")
    print(f"ratio to random against test-genome GC: negative in "
          f"{int((slopes < 0).sum())}/{len(slopes)} matrices, median "
          f"{slopes.median():+.2f}")
    OUT_JSON.write_text(json.dumps(report, indent=2))
    print(f"wrote {OUT_CSV.relative_to(ROOT)} and {OUT_JSON.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
