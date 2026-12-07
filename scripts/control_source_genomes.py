"""The control the transfer result depends on: does the statistic work at home?

Every matrix separates its own sites from their own flanks at 0.98, so the
scoring is sound.  But the transfer test asks a different question of it: it
takes the best window in each of ~400 promoters of a genome and compares that
with the best window in a shuffle of the same promoter.  A factor regulates
perhaps tens of promoters in a genome of four thousand genes, so in a sample of
four hundred only a handful carry a real site, and an area-under-curve over all
four hundred is diluted by the rest whether or not the handful is found.

So the same pipeline is run on the three genomes the matrices were built in,
where the sites are known to be present.  If separation is near chance there
too, the statistic is too blunt for the question and the near-chance result
across the frame says nothing about transfer.  A tail statistic is reported
beside it: how many more promoters clear the 99th percentile of the null than
the one in a hundred expected.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from tfclade import (PROMOTER_DOWNSTREAM, PROMOTER_UPSTREAM, SEED, ncbi,
                     promoters, pwm, sites, transfer)
from tfclade.specificity import probability_of_separation

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENOMES = ROOT / "data" / "raw" / "genomes"
FEATURES = ROOT / "data" / "raw" / "features"
MOTIFS = ROOT / "data" / "processed" / "motifs.json"
OUT = ROOT / "results" / "control_source_genomes.csv"
TAIL = 99.0


def enrichment_at_tail(observed: np.ndarray, null: np.ndarray,
                       percentile: float = TAIL) -> tuple[float, int, float]:
    """How many more promoters clear the null's upper tail than chance gives."""
    threshold = np.percentile(null, percentile)
    expected = (100.0 - percentile) / 100.0
    hits = int((observed > threshold).sum())
    rate = hits / observed.size
    return (rate / expected if expected else float("nan"), hits,
            expected * observed.size)


def main() -> None:
    payload = json.loads(MOTIFS.read_text())
    by_accession: dict[str, list[pwm.Motif]] = {}
    for record in payload["motifs"]:
        motif = pwm.Motif(record["factor"], record["organism"],
                          record["accession"], record["sites"],
                          np.asarray(record["background"]),
                          flanks=[tuple(f) for f in record["flanks"]],
                          operons=record["operons"])
        by_accession.setdefault(record["accession"], []).append(motif)

    rows = []
    for accession, motifs in by_accession.items():
        sequence = ncbi.replicon(accession, GENOMES)
        table = ncbi.feature_table(accession, FEATURES)
        codings = promoters.parse_features(table)

        windows = []
        for coding in codings:
            window = promoters.promoter_window(
                sequence, coding, PROMOTER_UPSTREAM, PROMOTER_DOWNSTREAM)
            if window is not None:
                windows.append(window)
        promoter_regions = [transfer.region(w, PROMOTER_UPSTREAM, "promoter")
                            for w in windows]
        coding_regions = [transfer.region(w, PROMOTER_UPSTREAM, "coding")
                          for w in windows]
        pairs = [(p, c) for p, c in zip(promoter_regions, coding_regions)
                 if p and c]
        promoter_regions = [p for p, _ in pairs]
        coding_regions = [c for _, c in pairs]
        rng = np.random.default_rng(SEED)
        shuffled = transfer.shuffle_regions(promoter_regions, rng)
        organism = next(s.organism for s in sites.SOURCES.values()
                        if s.accession == accession)
        print(f"{accession} {organism[:44]:46s} "
              f"{len(promoter_regions):5d} promoters, whole replicon",
              flush=True)

        for motif in motifs:
            s_prom = transfer.best_scores(motif.matrix, promoter_regions)
            s_shuf = transfer.best_scores(motif.matrix, shuffled)
            s_cod = transfer.best_scores(motif.matrix, coding_regions)
            keep = (s_prom > pwm.NEG) & (s_shuf > pwm.NEG) & (s_cod > pwm.NEG)
            s_prom, s_shuf, s_cod = s_prom[keep], s_shuf[keep], s_cod[keep]

            enrich_shuffle, hits, expected = enrichment_at_tail(s_prom, s_shuf)
            enrich_coding, hits_c, _ = enrichment_at_tail(s_prom, s_cod)
            rows.append(dict(
                factor=motif.factor, organism=organism, accession=accession,
                n_sites=motif.n_sites, n_operons=motif.n_operons,
                total_ic=round(motif.total_ic, 3),
                promoters=int(s_prom.size),
                sites_as_fraction_of_promoters=round(
                    motif.n_operons / s_prom.size, 5),
                sep_shuffle=round(probability_of_separation(s_prom, s_shuf), 4),
                sep_coding=round(probability_of_separation(s_prom, s_cod), 4),
                enrichment_shuffle=round(enrich_shuffle, 2),
                tail_hits=hits, tail_expected=round(expected, 1),
                enrichment_coding=round(enrich_coding, 2)))

    table = pd.DataFrame(rows).sort_values("enrichment_shuffle",
                                           ascending=False, ignore_index=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, index=False)

    print(f"\n{'factor':7s} {'source':13s} {'regulated/prom':>14s} "
          f"{'AUC shuf':>9s} {'enrich':>7s} {'hits/exp':>10s} {'AUC cod':>8s}")
    for r in table.to_dict("records"):
        print(f"{r['factor']:7s} {r['organism'].split()[0][:13]:13s} "
              f"{r['n_operons']:>4d}/{r['promoters']:<9d} "
              f"{r['sep_shuffle']:>9.3f} {r['enrichment_shuffle']:>7.2f} "
              f"{r['tail_hits']:>4d}/{r['tail_expected']:<5.1f} "
              f"{r['sep_coding']:>8.3f}")
    print(f"\nmedian AUC against a shuffle, in the matrix's own genome: "
          f"{table['sep_shuffle'].median():.3f}")
    print(f"median tail enrichment, same genomes: "
          f"{table['enrichment_shuffle'].median():.2f}x")
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
