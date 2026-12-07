"""Score every admitted matrix in every replicon of the frame.

For each matrix and each of the 231 replicons, one per bacterial order, the
best window score in each promoter is compared with two matched alternatives:
a dinucleotide-preserving shuffle of that same promoter, and interior coding
sequence from the same gene.  Both regions are 250 nt, like the promoter
region, because the statistic is the best window in a region.

The comparisons are paired by promoter, so the bootstrap resamples promoters
and carries each promoter's own shuffle and coding region with it.

Nothing here filters on whether the factor's ortholog is present.  That is
recorded separately and treated as a covariate: a matrix can score in a genome
whose regulator is absent, which is the thing worth finding out rather than
assuming away.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from tfclade import PROMOTER_UPSTREAM, SEED, pwm, sites, transfer
from tfclade.specificity import probability_of_separation

ROOT = pathlib.Path(__file__).resolve().parents[1]
MOTIFS = ROOT / "data" / "processed" / "motifs.json"
PROMOTERS = ROOT / "data" / "interim" / "promoters"
SOURCE_LINEAGES = ROOT / "data" / "raw" / "source_lineages.json"
OUT = ROOT / "results" / "transfer.csv"
BOOTSTRAP_DRAWS = 400

RANKS = ("order", "tax_class", "phylum")


def taxonomic_distance(source: dict, test: dict) -> int:
    """0 same order, 1 same class, 2 same phylum, 3 different phylum."""
    for level, rank in enumerate(RANKS):
        if source.get(rank) and source.get(rank) == test.get(rank):
            return level
    return 3


def bootstrap_auc(observed: np.ndarray, null: np.ndarray,
                  draws: int, rng: np.random.Generator) -> tuple[float, float]:
    """Interval from resampling promoters, each carrying its paired null."""
    n = observed.size
    if n < 2:
        return (float("nan"), float("nan"))
    values = np.empty(draws)
    for draw in range(draws):
        pick = rng.integers(0, n, n)
        values[draw] = probability_of_separation(observed[pick], null[pick])
    return (float(np.percentile(values, 2.5)),
            float(np.percentile(values, 97.5)))


def main() -> None:
    payload = json.loads(MOTIFS.read_text())
    source_lineages = json.loads(SOURCE_LINEAGES.read_text())
    motifs = []
    for record in payload["motifs"]:
        motif = pwm.Motif(record["factor"], record["organism"],
                          record["accession"], record["sites"],
                          np.asarray(record["background"]),
                          flanks=[tuple(f) for f in record["flanks"]],
                          operons=record["operons"])
        taxid = next(s.taxid for s in sites.SOURCES.values()
                     if s.accession == record["accession"])
        motif.source_lineage = source_lineages[str(taxid)]
        motifs.append(motif)

    files = sorted(PROMOTERS.glob("*.json"))
    print(f"matrices: {len(motifs)}   replicons: {len(files)}", flush=True)

    rows = []
    for position, path in enumerate(files, start=1):
        genome = json.loads(path.read_text())
        lineage = genome.get("lineage", {})
        upstream = genome.get("upstream", PROMOTER_UPSTREAM)

        promoter_regions, coding_regions = [], []
        for record in genome["windows"]:
            prom = transfer.region(record["window"], upstream, "promoter")
            cod = transfer.region(record["window"], upstream, "coding")
            if prom is None or cod is None:
                continue
            promoter_regions.append(prom)
            coding_regions.append(cod)
        if len(promoter_regions) < 30:
            print(f"[{position}/{len(files)}] {genome['accession']}: "
                  f"only {len(promoter_regions)} promoters, skipped", flush=True)
            continue

        rng = np.random.default_rng(SEED + position)
        shuffled = transfer.shuffle_regions(promoter_regions, rng)
        gc_promoter = transfer.gc_fraction(promoter_regions)
        gc_coding = transfer.gc_fraction(coding_regions)

        for motif in motifs:
            s_prom = transfer.best_scores(motif.matrix, promoter_regions)
            s_shuf = transfer.best_scores(motif.matrix, shuffled)
            s_cod = transfer.best_scores(motif.matrix, coding_regions)
            keep = (s_prom > pwm.NEG) & (s_shuf > pwm.NEG) & (s_cod > pwm.NEG)
            s_prom, s_shuf, s_cod = s_prom[keep], s_shuf[keep], s_cod[keep]
            if s_prom.size < 30:
                continue

            boot = np.random.default_rng(SEED + position)
            sep_shuffle = probability_of_separation(s_prom, s_shuf)
            low, high = bootstrap_auc(s_prom, s_shuf, BOOTSTRAP_DRAWS, boot)
            sep_coding = probability_of_separation(s_prom, s_cod)
            c_low, c_high = bootstrap_auc(s_prom, s_cod, BOOTSTRAP_DRAWS,
                                          np.random.default_rng(SEED + position))

            tail_shuffle = transfer.enrichment_at_tail(s_prom, s_shuf)
            e_low, e_high = transfer.bootstrap_enrichment(
                s_prom, s_shuf, draws=BOOTSTRAP_DRAWS, seed=SEED + position)
            tail_coding = transfer.enrichment_at_tail(s_prom, s_cod)
            c_e_low, c_e_high = transfer.bootstrap_enrichment(
                s_prom, s_cod, draws=BOOTSTRAP_DRAWS, seed=SEED + position)

            rows.append(dict(
                factor=motif.factor, source=motif.organism,
                source_accession=motif.accession,
                source_phylum=motif.source_lineage.get("phylum"),
                source_class=motif.source_lineage.get("tax_class"),
                source_order=motif.source_lineage.get("order"),
                width=motif.width, n_sites=motif.n_sites,
                n_operons=motif.n_operons,
                total_ic=round(motif.total_ic, 3),
                motif_at=round(1 - float(motif.frequencies[[1, 2]].sum()
                                         / motif.width), 4),
                test_accession=genome["accession"],
                test_order=lineage.get("order"),
                test_class=lineage.get("tax_class"),
                test_phylum=lineage.get("phylum"),
                test_species=lineage.get("name"),
                distance=taxonomic_distance(motif.source_lineage, lineage),
                promoters=int(s_prom.size),
                gc_promoter=round(gc_promoter, 4),
                gc_coding=round(gc_coding, 4),
                sep_shuffle=round(sep_shuffle, 4),
                shuffle_ci_low=round(low, 4), shuffle_ci_high=round(high, 4),
                sep_coding=round(sep_coding, 4),
                coding_ci_low=round(c_low, 4), coding_ci_high=round(c_high, 4),
                paired_win_shuffle=round(float((s_prom > s_shuf).mean()), 4),
                paired_win_coding=round(float((s_prom > s_cod).mean()), 4),
                enrich_shuffle=round(tail_shuffle["enrichment"], 4),
                enrich_shuffle_ci_low=round(e_low, 4),
                enrich_shuffle_ci_high=round(e_high, 4),
                tail_hits_shuffle=tail_shuffle["hits"],
                tail_expected=round(tail_shuffle["expected"], 2),
                enrich_coding=round(tail_coding["enrichment"], 4),
                enrich_coding_ci_low=round(c_e_low, 4),
                enrich_coding_ci_high=round(c_e_high, 4),
                tail_hits_coding=tail_coding["hits"],
            ))
        if position % 20 == 0 or position == len(files):
            print(f"[{position}/{len(files)}] {genome['accession']} "
                  f"{len(promoter_regions):4d} promoters", flush=True)

    table = pd.DataFrame(rows)
    table["transfers_shuffle"] = table["shuffle_ci_low"] > 0.5
    table["transfers_coding"] = table["coding_ci_low"] > 0.5
    # the statistic the conclusions rest on: the pre-registered area under the
    # curve failed its positive control (see tfclade.transfer)
    table["enriched_shuffle"] = table["enrich_shuffle_ci_low"] > 1.0
    table["enriched_coding"] = table["enrich_coding_ci_low"] > 1.0
    table = table.sort_values(["factor", "source", "test_accession"],
                              kind="mergesort", ignore_index=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, index=False)
    print(f"\nwrote {OUT.relative_to(ROOT)}: {len(table)} matrix-replicon pairs",
          flush=True)


if __name__ == "__main__":
    main()
