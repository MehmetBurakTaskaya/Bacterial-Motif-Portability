"""Hold each pre-registered prediction against the result, in writing.

``docs/prediction.md`` was committed before any matrix was scored outside its
source genome.  Every prediction is reported here with the direction it went,
in the same format whether it held or not.

One thing changed after that file was written, and it is stated wherever it
matters.  The pre-registered statistic, an area under the curve over all of a
genome's promoters, failed its positive control: run in the three genomes the
matrices were built in, where the sites are known to be present, it reads 0.521
in the median against a shuffle, which is what it reads across the whole frame.
A factor regulates tens of promoters out of four thousand genes, so an average
over all of them cannot see the few that carry a site.  The conclusions
therefore rest on the upper tail, how many more promoters clear the 99th
percentile of their own null than chance gives, which reads 1.73 in the median
in that same control.  The decision was made from the source genomes, not from
the frame, and both statistics are reported for every prediction.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
TRANSFER = ROOT / "results" / "transfer.csv"
CONTROL = ROOT / "results" / "control_source_genomes.csv"
OUT = ROOT / "results" / "predictions.json"
BREADTH = ROOT / "results" / "breadth.csv"

#: (column, breadth flag, chance value, label).  The tail is primary.
STATISTICS = [
    ("enrich_shuffle", "enriched_shuffle", 1.0, "tail vs shuffle"),
    ("enrich_coding", "enriched_coding", 1.0, "tail vs coding"),
    ("sep_shuffle", "transfers_shuffle", 0.5, "AUC vs shuffle"),
    ("sep_coding", "transfers_coding", 0.5, "AUC vs coding"),
]
PRIMARY = "enrich_shuffle"
PRIMARY_FLAG = "enriched_shuffle"


def main() -> None:
    frame = pd.read_csv(TRANSFER)
    frame["matrix"] = (frame["factor"] + " ("
                       + frame["source"].str.split().str[0] + ")")
    control = pd.read_csv(CONTROL) if CONTROL.exists() else None
    print(f"matrix-replicon pairs: {len(frame)}   "
          f"matrices: {frame['matrix'].nunique()}   "
          f"replicons: {frame['test_accession'].nunique()}")
    if control is not None:
        print(f"positive control in the source genomes: median AUC "
              f"{control['sep_shuffle'].median():.3f}, median tail enrichment "
              f"{control['enrichment_shuffle'].median():.2f}x")

    report: dict = {}
    if control is not None:
        report["control"] = dict(
            genomes=int(control["accession"].nunique()),
            median_auc_shuffle=float(control["sep_shuffle"].median()),
            median_enrichment_shuffle=float(
                control["enrichment_shuffle"].median()),
            note="the pre-registered AUC reads chance even where the sites are "
                 "known to be present, so the tail is the primary statistic")

    # ---- breadth per matrix, for every statistic -------------------------
    aggregation = dict(
        factor=("factor", "first"), source=("source", "first"),
        n_sites=("n_sites", "first"), n_operons=("n_operons", "first"),
        total_ic=("total_ic", "first"), motif_at=("motif_at", "first"),
        width=("width", "first"), orders_tested=("test_accession", "nunique"))
    for column, flag, _, _ in STATISTICS:
        aggregation[f"orders_{column}"] = (flag, "sum")
        aggregation[f"median_{column}"] = (column, "median")
    breadth = frame.groupby("matrix").agg(**aggregation).reset_index()
    breadth = breadth.sort_values(f"orders_{PRIMARY}", ascending=False,
                                  kind="mergesort", ignore_index=True)
    breadth.to_csv(BREADTH, index=False)

    print("\n--- breadth per matrix: orders reached / 231 (median statistic) ---")
    print(f"{'matrix':24s} {'n':>4s} {'op':>3s} {'IC':>5s} {'AT':>5s} "
          f"{'tail|shuffle':>16s} {'tail|coding':>16s} {'AUC|shuf':>9s}")
    for r in breadth.to_dict("records"):
        print(f"{r['matrix']:24s} {r['n_sites']:>4d} {r['n_operons']:>3d} "
              f"{r['total_ic']:>5.1f} {r['motif_at']:>5.2f} "
              f"{r['orders_enrich_shuffle']:>5d} ({r['median_enrich_shuffle']:>5.2f}x) "
              f"{r['orders_enrich_coding']:>5d} ({r['median_enrich_coding']:>5.2f}x) "
              f"{r['median_sep_shuffle']:>9.3f}")

    # ---- P1: decay with taxonomic distance -------------------------------
    report["P1"] = {}
    print("\n--- P1: higher inside the source phylum, for >=12 of 18 ---")
    for column, _, chance, label in STATISTICS:
        rows = []
        for matrix, part in frame.groupby("matrix"):
            near = part.loc[part["distance"] <= 2, column].dropna()
            far = part.loc[part["distance"] == 3, column].dropna()
            if near.empty or far.empty:
                continue
            rows.append(near.median() - far.median())
        if not rows:
            raise SystemExit("P1 cannot be evaluated: no matrix has replicons "
                             "both inside and outside its source phylum")
        series = pd.Series(rows)
        positive = int((series > 0).sum())
        report["P1"][label] = dict(matrices_positive=positive,
                                   matrices_tested=int(len(series)),
                                   threshold=12, held=bool(positive >= 12),
                                   median_difference=float(series.median()))
        print(f"  {label:16s} positive in {positive:2d}/{len(series)}  "
              f"median difference {series.median():+.4f}  "
              f"{'HELD' if positive >= 12 else 'FAILED'}")

    # ---- P2: information content against site count ----------------------
    report["P2"] = {}
    print("\n--- P2: what predicts how many orders a matrix reaches ---")
    for column, _, _, label in STATISTICS:
        reached = breadth[f"orders_{column}"]
        ic = stats.spearmanr(breadth["total_ic"], reached)
        ns = stats.spearmanr(breadth["n_sites"], reached)
        op = stats.spearmanr(breadth["n_operons"], reached)
        report["P2"][label] = dict(
            spearman_ic=float(ic.statistic), p_ic=float(ic.pvalue),
            spearman_sites=float(ns.statistic), p_sites=float(ns.pvalue),
            spearman_operons=float(op.statistic), p_operons=float(op.pvalue),
            held=bool(ic.statistic > ns.statistic))
        print(f"  {label:16s} IC {ic.statistic:+.2f} (p={ic.pvalue:.3g})   "
              f"sites {ns.statistic:+.2f} (p={ns.pvalue:.3g})   "
              f"operons {op.statistic:+.2f}   "
              f"{'HELD' if ic.statistic > ns.statistic else 'FAILED'}")

    # ---- P3: composition rather than recognition -------------------------
    report["P3"] = {}
    print("\n--- P3: AT-rich matrices reach more orders; GC of the test "
          "genome works against them ---")
    for column, _, _, label in STATISTICS:
        at = stats.spearmanr(breadth["motif_at"], breadth[f"orders_{column}"])
        slopes = []
        for matrix, part in frame.groupby("matrix"):
            part = part.dropna(subset=[column])
            if part["gc_promoter"].nunique() < 5:
                continue
            slopes.append(stats.spearmanr(part["gc_promoter"],
                                          part[column]).statistic)
        slopes = pd.Series(slopes)
        report["P3"][label] = dict(
            spearman_at_vs_breadth=float(at.statistic), p=float(at.pvalue),
            held=bool(at.statistic > 0),
            negative_gc_slopes=int((slopes < 0).sum()),
            matrices=int(len(slopes)),
            median_rho_gc=float(slopes.median()))
        print(f"  {label:16s} AT vs orders {at.statistic:+.2f} "
              f"(p={at.pvalue:.3g}) {'HELD' if at.statistic > 0 else 'FAILED'};"
              f"  GC slope negative in {int((slopes < 0).sum())}/{len(slopes)},"
              f" median {slopes.median():+.2f}")

    # ---- P4: the two Fur matrices ----------------------------------------
    fur = frame[frame["factor"] == "Fur"]
    pair = sorted(fur["matrix"].unique())
    report["P4"] = dict(pair=pair)
    print(f"\n--- P4: {pair[0]} against {pair[1]} across orders ---")
    if len(pair) == 2:
        a = fur[fur["matrix"] == pair[0]].set_index("test_accession")
        b = fur[fur["matrix"] == pair[1]].set_index("test_accession")
        shared = a.index.intersection(b.index)
        report["P4"]["orders"] = int(len(shared))
        for column, _, _, label in STATISTICS:
            rho = stats.spearmanr(a.loc[shared, column], b.loc[shared, column],
                                  nan_policy="omit")
            report["P4"][label] = dict(spearman=float(rho.statistic),
                                       p=float(rho.pvalue),
                                       held=bool(rho.statistic > 0.5))
            print(f"  {label:16s} rho {rho.statistic:+.2f} "
                  f"(p={rho.pvalue:.3g})  "
                  f"{'HELD' if rho.statistic > 0.5 else 'FAILED'}")

    # ---- P5 ---------------------------------------------------------------
    report["P5"] = dict(
        held=None, outcome="untested",
        reason="product strings do not separate factors even in Escherichia "
               "coli, where crp and soxS carry one identical product string; "
               "gene symbols are specific but absent for most genes outside "
               "model organisms, so absence tracks study effort; and the frame "
               "samples about 11 % of each replicon, so a factor's own gene "
               "usually falls outside it. See src/tfclade/orthologs.py.")
    print("\n--- P5: untested ---\n  " + report["P5"]["reason"])

    OUT.write_text(json.dumps(report, indent=2))
    print(f"\nwrote {OUT.relative_to(ROOT)} and {BREADTH.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
