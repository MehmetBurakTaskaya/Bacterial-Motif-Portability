"""Build one matrix per factor and genome, and record what was left out.

A factor earns a matrix when it has at least ``MIN_SITES_PWM`` verified,
non-duplicate sites of one width, and the matrix is admitted when it is at
least ``MIN_WIDTH`` wide and carries at least ``MIN_IC_BITS`` of information
against its own genome's composition.  Those three numbers were fixed before
any matrix was built and are not tuned to the result.

Every factor that fails is listed with its reason, because which factors are
representable is itself part of the answer: a collection whose matrices come
from two phyla cannot support a claim about bacteria.
"""
from __future__ import annotations

import collections
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd

from tfclade import (MIN_IC_BITS, MIN_SITES_PWM, MIN_WIDTH, PSEUDOCOUNT,
                     ncbi, pwm, sites)

ROOT = pathlib.Path(__file__).resolve().parents[1]
GENOMES = ROOT / "data" / "raw" / "genomes"
SITES = ROOT / "data" / "processed" / "verified_sites.csv"
OUT_JSON = ROOT / "data" / "processed" / "motifs.json"
OUT_CSV = ROOT / "results" / "motifs.csv"


def main() -> None:
    frame = pd.read_csv(SITES)
    unique = frame[frame["is_first_of_group"] & frame["located"]]
    print(f"verified non-duplicate sites: {len(unique)}")

    backgrounds: dict[str, np.ndarray] = {}
    for source in sites.SOURCES.values():
        sequence = ncbi.replicon(source.accession, GENOMES)
        backgrounds[source.accession] = pwm.base_composition(sequence)
        gc = backgrounds[source.accession][[1, 2]].sum()
        print(f"  {source.accession:14s} GC {gc:5.1%}  {source.organism[:46]}")

    admitted: list[pwm.Motif] = []
    rows, excluded = [], []
    for (organism, factor), part in unique.groupby(["organism", "tf"], sort=True):
        accession = part["accession"].iloc[0]
        widths = collections.Counter(part["sequence"].str.len())
        width, at_width = widths.most_common(1)[0]
        keep = part[part["sequence"].str.len() == width]
        chosen = list(keep["sequence"])
        chosen_flanks = [(str(l), str(r)) for l, r in
                         zip(keep["left_flank"].fillna(""),
                             keep["right_flank"].fillna(""))]
        chosen_operons = [str(o) for o in keep["operon"].fillna("")]

        reason = ""
        if at_width < MIN_SITES_PWM:
            reason = f"{at_width} sites of one width (needs {MIN_SITES_PWM})"
        motif = None
        if not reason:
            motif = pwm.Motif(factor, organism, accession, chosen,
                              backgrounds[accession], PSEUDOCOUNT,
                              flanks=chosen_flanks,
                              operons=chosen_operons)
            if motif.width < MIN_WIDTH:
                reason = f"width {motif.width} (needs {MIN_WIDTH})"
            elif motif.total_ic < MIN_IC_BITS:
                reason = f"{motif.total_ic:.1f} bits (needs {MIN_IC_BITS})"

        record = dict(factor=factor, organism=organism, accession=accession,
                      sites_verified=int(len(part)), sites_used=int(at_width),
                      operons=int(keep["operon"].fillna("").nunique()),
                      width=int(width),
                      widths=json.dumps(dict(sorted(widths.items()))),
                      total_ic=round(motif.total_ic, 3) if motif else None,
                      bits_per_column=round(motif.total_ic / motif.width, 3)
                      if motif else None,
                      consensus=motif.consensus() if motif else "",
                      admitted=not reason, excluded_because=reason)
        rows.append(record)
        if reason:
            excluded.append(record)
        else:
            admitted.append(motif)

    table = pd.DataFrame(rows).sort_values(
        ["admitted", "sites_used"], ascending=[False, False],
        kind="mergesort", ignore_index=True)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT_CSV, index=False)

    payload = {
        "parameters": dict(min_sites=MIN_SITES_PWM, min_width=MIN_WIDTH,
                           min_ic_bits=MIN_IC_BITS, pseudocount=PSEUDOCOUNT),
        "motifs": [dict(factor=m.factor, organism=m.organism,
                        accession=m.accession, width=m.width,
                        n_sites=m.n_sites, n_operons=m.n_operons,
                        consensus=m.consensus(),
                        total_ic=m.total_ic, ic=m.ic.tolist(),
                        background=m.background.tolist(),
                        counts=m.counts.tolist(), sites=m.sites,
                        flanks=[list(f) for f in m.flanks],
                        operons=m.operons)
                   for m in admitted],
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=1))

    print(f"\nadmitted {len(admitted)} of {len(rows)} factor-genome pairs, "
          f"{sum(m.n_sites for m in admitted)} sites")
    for m in sorted(admitted, key=lambda m: -m.total_ic):
        print(f"  {m.factor:6s} {m.organism.split()[0][:12]:12s} n={m.n_sites:3d} "
              f"op={m.n_operons:3d} w={m.width:2d} IC={m.total_ic:5.1f} bits "
              f"({m.total_ic / m.width:4.2f}/col)  {m.consensus()}")
    print(f"\nexcluded {len(excluded)}:")
    for r in excluded:
        print(f"  {r['factor']:8s} {r['organism'].split()[0][:12]:12s} "
              f"{r['excluded_because']}")
    phyla = collections.Counter(m.organism.split()[0] for m in admitted)
    print(f"\nsource genomes behind the admitted matrices: {dict(phyla)}")
    print(f"wrote {OUT_CSV.relative_to(ROOT)} and {OUT_JSON.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
