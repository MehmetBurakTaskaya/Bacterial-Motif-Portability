"""What the tail statistic reads for a matrix that is not a motif.

The positive control shows the tail sees real sites in the genome they were
found in.  This is the other side: matrices built the same way, from the same
number of sequences of the same width, drawn at random from that genome's own
promoters.  Such a matrix is not a motif, so its tail enrichment bounds what
the statistic reports for nothing at all.

The draw is from real promoter sequence rather than from a uniform alphabet on
purpose: a uniform-random matrix would be an easy control, because it shares no
composition with the promoters it is scored against, and the question here is
whether promoter-like composition alone clears the bar.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from tfclade import (PROMOTER_UPSTREAM, SEED, ncbi, promoters, pwm, sites,
                     transfer)

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENOMES = ROOT / "data" / "raw" / "genomes"
FEATURES = ROOT / "data" / "raw" / "features"
MOTIFS = ROOT / "data" / "processed" / "motifs.json"
OUT = ROOT / "results" / "control_random_matrices.csv"
REPLICATES = 20


def main() -> None:
    payload = json.loads(MOTIFS.read_text())
    shapes = [(m["factor"], m["accession"], m["width"], m["n_sites"])
              for m in payload["motifs"]]
    by_accession: dict[str, list[tuple]] = {}
    for shape in shapes:
        by_accession.setdefault(shape[1], []).append(shape)

    rows = []
    for accession, group in by_accession.items():
        sequence = ncbi.replicon(accession, GENOMES)
        codings = promoters.parse_features(
            ncbi.feature_table(accession, FEATURES))
        regions = []
        for coding in codings:
            window = promoters.promoter_window(sequence, coding,
                                               PROMOTER_UPSTREAM, 300)
            if window is None:
                continue
            region = transfer.region(window, PROMOTER_UPSTREAM, "promoter")
            if region:
                regions.append(region)
        rng = np.random.default_rng(SEED)
        shuffled = transfer.shuffle_regions(regions, rng)
        background = pwm.base_composition(sequence)
        organism = next(s.organism for s in sites.SOURCES.values()
                        if s.accession == accession)
        print(f"{accession} {organism[:40]:42s} {len(regions):5d} promoters",
              flush=True)

        for factor, _, width, n_sites in group:
            draw = np.random.default_rng(SEED + width * 1000 + n_sites)
            values = []
            for replicate in range(REPLICATES):
                picks = []
                for _ in range(n_sites):
                    region = regions[draw.integers(0, len(regions))]
                    start = draw.integers(0, len(region) - width + 1)
                    picks.append(region[start:start + width])
                fake = pwm.Motif(f"random-{factor}", organism, accession,
                                 picks, background)
                observed = transfer.best_scores(fake.matrix, regions)
                null = transfer.best_scores(fake.matrix, shuffled)
                keep = (observed > pwm.NEG) & (null > pwm.NEG)
                values.append(transfer.enrichment_at_tail(
                    observed[keep], null[keep])["enrichment"])
            rows.append(dict(matched_to=factor, organism=organism,
                             accession=accession, width=width,
                             n_sites=n_sites, replicates=REPLICATES,
                             median=round(float(np.median(values)), 3),
                             p95=round(float(np.percentile(values, 95)), 3),
                             maximum=round(float(np.max(values)), 3)))

    table = pd.DataFrame(rows).sort_values("p95", ascending=False,
                                           ignore_index=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, index=False)
    print(f"\n{'matched to':10s} {'source':13s} {'w':>3s} {'n':>4s} "
          f"{'median':>7s} {'95th':>6s} {'max':>6s}")
    for r in table.to_dict("records"):
        print(f"{r['matched_to']:10s} {r['organism'].split()[0][:13]:13s} "
              f"{r['width']:>3d} {r['n_sites']:>4d} "
              f"{r['median']:>7.2f} {r['p95']:>6.2f} {r['maximum']:>6.2f}")
    print(f"\nacross {len(table)} shapes x {REPLICATES} replicates: median "
          f"{table['median'].median():.2f}x, highest 95th percentile "
          f"{table['p95'].max():.2f}x")
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
