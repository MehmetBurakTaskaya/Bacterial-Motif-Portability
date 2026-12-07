"""Can each matrix tell its own sites from the DNA touching them?

Every score is leave-one-out.  Three numbers are reported per matrix:

* separation against the local-flank null, the probability that a site
  outscores a window drawn from its own fifty-nucleotide flanks, with a 95 %
  interval from resampling sites;
* separation against a dinucleotide-preserving shuffle of the site itself;
* the fraction of sites whose score clears the 95th percentile of their own
  flank windows, with a sign test across sites.  Sites are the independent
  unit here, not windows: the sixty-odd windows around one site come from one
  observation and a test over windows would be anticonservative.

p-values are corrected across the eighteen matrices with Benjamini-Hochberg.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
from scipy import stats

from tfclade import NULL_DRAWS, SEED, pwm, specificity
from tfclade.stats import benjamini_hochberg

ROOT = pathlib.Path(__file__).resolve().parents[1]
MOTIFS = ROOT / "data" / "processed" / "motifs.json"
OUT_CSV = ROOT / "results" / "specificity.csv"
OUT_JSON = ROOT / "results" / "specificity.json"
SCORES = ROOT / "data" / "processed" / "site_scores.csv"


def load_motifs() -> list[pwm.Motif]:
    payload = json.loads(MOTIFS.read_text())
    motifs = []
    for record in payload["motifs"]:
        motif = pwm.Motif(record["factor"], record["organism"],
                          record["accession"], record["sites"],
                          np.asarray(record["background"]),
                          flanks=[tuple(f) for f in record["flanks"]],
                          operons=record["operons"])
        motifs.append(motif)
    return motifs


def main() -> None:
    motifs = load_motifs()
    print(f"matrices: {len(motifs)}")

    rows, per_site = [], []
    for motif in motifs:
        table = specificity.site_table(motif)
        observed = table["observed"]
        flank, owner = table["flank"], table["flank_owner"]
        shuffled = table["shuffled"]
        cluster = table["operon"]

        sep_flank = specificity.probability_of_separation(observed, flank)
        low, high = specificity.bootstrap_separation(
            observed, flank, owner, cluster, draws=NULL_DRAWS, seed=SEED)
        sep_shuffle = specificity.probability_of_separation(observed, shuffled)
        s_low, s_high = specificity.bootstrap_separation(
            observed, shuffled, None, cluster, draws=NULL_DRAWS, seed=SEED)

        # per-site: does the site clear the 95th percentile of its own flanks?
        clears = []
        for index in range(observed.size):
            mine = flank[owner == index]
            threshold = np.percentile(mine, 95) if mine.size else np.inf
            clears.append(bool(observed[index] > threshold))
            per_site.append(dict(
                factor=motif.factor, organism=motif.organism,
                site=motif.sites[index], score=float(observed[index]),
                flank_p95=float(threshold) if np.isfinite(threshold) else None,
                flank_median=float(np.median(mine)) if mine.size else None,
                clears_flank_p95=clears[-1]))
        clears = np.asarray(clears)
        # the sign test counts operons, not sites: an operon counts as a win
        # when any of its sites clears its own flanks
        per_operon = [bool(clears[cluster == u].any())
                      for u in np.unique(cluster)]
        test = stats.binomtest(int(sum(per_operon)), len(per_operon), 0.05,
                               alternative="greater")

        rows.append(dict(
            factor=motif.factor, organism=motif.organism,
            accession=motif.accession, n_sites=motif.n_sites,
            n_operons=motif.n_operons, width=motif.width, total_ic=round(motif.total_ic, 3),
            separation_flank=round(sep_flank, 4),
            flank_ci_low=round(low, 4), flank_ci_high=round(high, 4),
            separation_shuffle=round(sep_shuffle, 4),
            shuffle_ci_low=round(s_low, 4), shuffle_ci_high=round(s_high, 4),
            sites_clearing_flank_p95=int(clears.sum()),
            fraction_clearing=round(float(clears.mean()), 4),
            operons_clearing=int(sum(per_operon)),
            fraction_operons_clearing=round(
                float(sum(per_operon) / len(per_operon)), 4),
            p_sign_test=test.pvalue))

    table = pd.DataFrame(rows)
    table["q_sign_test"] = benjamini_hochberg(table["p_sign_test"].to_numpy())
    table["separates_flank"] = table["flank_ci_low"] > 0.5
    table = table.sort_values("separation_flank", ascending=False,
                              kind="mergesort", ignore_index=True)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT_CSV, index=False)
    pd.DataFrame(per_site).to_csv(SCORES, index=False)

    print(f"\n{'factor':7s} {'source':13s} {'n':>4s} {'op':>3s} {'IC':>5s} "
          f"{'flank':>6s} {'95% CI':>14s} {'shuffle':>8s} {'>p95':>6s} {'q':>8s}")
    for r in table.to_dict("records"):
        print(f"{r['factor']:7s} {r['organism'].split()[0][:13]:13s} "
              f"{r['n_sites']:>4d} {r['n_operons']:>3d} {r['total_ic']:>5.1f} "
              f"{r['separation_flank']:>6.3f} "
              f"[{r['flank_ci_low']:.3f},{r['flank_ci_high']:.3f}] "
              f"{r['separation_shuffle']:>8.3f} "
              f"{r['fraction_clearing']:>6.2f} {r['q_sign_test']:>8.1e}")

    summary = dict(
        matrices=len(table),
        separate_from_flanks=int(table["separates_flank"].sum()),
        significant_sign_test=int((table["q_sign_test"] < 0.05).sum()),
        median_separation_flank=float(table["separation_flank"].median()),
        median_separation_shuffle=float(table["separation_shuffle"].median()),
        spearman_ic_vs_flank=float(stats.spearmanr(
            table["total_ic"], table["separation_flank"]).statistic),
        spearman_nsites_vs_flank=float(stats.spearmanr(
            table["n_sites"], table["separation_flank"]).statistic),
        spearman_noperons_vs_flank=float(stats.spearmanr(
            table["n_operons"], table["separation_flank"]).statistic),
    )
    OUT_JSON.write_text(json.dumps(summary, indent=2))
    print(f"\n{summary['separate_from_flanks']}/{len(table)} matrices have a "
          f"lower confidence bound above chance against their own flanks")
    print(f"median separation: flank {summary['median_separation_flank']:.3f}, "
          f"shuffle {summary['median_separation_shuffle']:.3f}")
    print(f"Spearman with separation: information content "
          f"{summary['spearman_ic_vs_flank']:+.2f}, "
          f"site count {summary['spearman_nsites_vs_flank']:+.2f}, "
          f"operon count {summary['spearman_noperons_vs_flank']:+.2f}")


if __name__ == "__main__":
    main()
