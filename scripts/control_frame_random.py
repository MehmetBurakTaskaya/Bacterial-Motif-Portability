"""A shape-matched random matrix in every replicon of the frame.

A tail enrichment on its own says nothing: a matrix built from random stretches
of a genome's own promoters already reads about 1.2 in the median and reaches
2.2 at the 95th percentile, because promoter-like composition alone clears part
of the bar.  So every real matrix needs a null of the same shape, in the same
genome, scored against the same promoters.

For each replicon and each of the eighteen matrix shapes, five matrices are
built from stretches drawn at random out of that replicon's own promoters and
scored exactly as the real one is.  Every replicate is written out, not just
their median: a real matrix contributes one value, so the bar it has to clear
is a percentile of the distribution of single random draws, and a percentile of
the distribution of medians-of-five is narrower and sets the bar too low.

Resumable per replicon.
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from tfclade import PROMOTER_UPSTREAM, SEED, pwm, transfer

ROOT = pathlib.Path(__file__).resolve().parents[1]
MOTIFS = ROOT / "data" / "processed" / "motifs.json"
PROMOTERS = ROOT / "data" / "interim" / "promoters"
PARTS = ROOT / "data" / "interim" / "frame_random"
OUT = ROOT / "results" / "frame_random.csv"
REPLICATES = 5


def main() -> None:
    payload = json.loads(MOTIFS.read_text())
    shapes = [(m["factor"], m["organism"].split()[0], m["width"], m["n_sites"])
              for m in payload["motifs"]]
    PARTS.mkdir(parents=True, exist_ok=True)
    files = sorted(PROMOTERS.glob("*.json"))
    print(f"shapes: {len(shapes)}   replicons: {len(files)}   "
          f"replicates: {REPLICATES}", flush=True)

    for position, path in enumerate(files, start=1):
        part = PARTS / path.name
        if part.exists():
            continue
        genome = json.loads(path.read_text())
        upstream = genome.get("upstream", PROMOTER_UPSTREAM)
        regions = []
        for record in genome["windows"]:
            region = transfer.region(record["window"], upstream, "promoter")
            coding = transfer.region(record["window"], upstream, "coding")
            if region and coding:
                regions.append(region)
        if len(regions) < 30:
            part.write_text(json.dumps([]))
            continue

        rng = np.random.default_rng(SEED + position)
        shuffled = transfer.shuffle_regions(regions, rng)
        background = pwm.base_composition("".join(regions))
        draw = np.random.default_rng(SEED * 2 + position)

        rows = []
        for factor, source, width, n_sites in shapes:
            values = []
            for _ in range(REPLICATES):
                picks = []
                for _ in range(n_sites):
                    region = regions[draw.integers(0, len(regions))]
                    start = draw.integers(0, len(region) - width + 1)
                    picks.append(region[start:start + width])
                fake = pwm.Motif("random", "random", genome["accession"],
                                 picks, background)
                observed = transfer.best_scores(fake.matrix, regions)
                null = transfer.best_scores(fake.matrix, shuffled)
                keep = (observed > pwm.NEG) & (null > pwm.NEG)
                values.append(transfer.enrichment_at_tail(
                    observed[keep], null[keep])["enrichment"])
            values = np.asarray(values, dtype=float)
            rows.append(dict(
                test_accession=genome["accession"],
                matrix=f"{factor} ({source})", width=width, n_sites=n_sites,
                promoters=len(regions),
                random_median=round(float(np.nanmedian(values)), 4),
                random_max=round(float(np.nanmax(values)), 4),
                random_mean=round(float(np.nanmean(values)), 4),
                replicate_values=[round(float(v), 4) for v in values]))
        part.write_text(json.dumps(rows))
        if position % 20 == 0 or position == len(files):
            print(f"[{position}/{len(files)}] {genome['accession']}", flush=True)

    rows = []
    for part in sorted(PARTS.glob("*.json")):
        rows.extend(json.loads(part.read_text()))
    table = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, index=False)
    print(f"\nwrote {OUT.relative_to(ROOT)}: {len(table)} shape-replicon pairs")
    singles = np.concatenate([np.asarray(v, dtype=float)
                              for v in table["replicate_values"]])
    print(f"random matrices read, across the frame: median of single draws "
          f"{np.nanmedian(singles):.2f}x, 95th percentile "
          f"{np.nanpercentile(singles, 95):.2f}x "
          f"({singles.size:,} draws)")


if __name__ == "__main__":
    main()
