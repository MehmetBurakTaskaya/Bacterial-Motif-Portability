"""Pin every published site to the assembly it was written against, and verify it.

Writes ``data/processed/verified_sites.csv``: one row per published site with
the accession and version it was pinned to, the real 0-based coordinates, the
strand read off the genome, the offset the published coordinate needed and the
outcome of the flank check.  Writes ``results/audit_sites.json`` with the
per-source tallies that the README quotes.
"""
from __future__ import annotations

import collections
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from tfclade import ncbi, sites

ROOT = pathlib.Path(__file__).resolve().parents[1]
MIRROR = ROOT / "data" / "raw" / "prodoric-mirror"
GENOMES = ROOT / "data" / "raw" / "genomes"
OUT_CSV = ROOT / "data" / "processed" / "verified_sites.csv"
OUT_JSON = ROOT / "results" / "audit_sites.json"


def main() -> None:
    rows = sites.load_mirror(MIRROR)
    print(f"published sites read: {len(rows)} from {len(sites.SOURCES)} source files")

    cache: dict[str, str] = {}
    for name, source in sites.SOURCES.items():
        cache[name] = ncbi.replicon(source.accession, GENOMES)
        print(f"  {source.accession:14s} {len(cache[name]):>9,} nt  {source.organism[:52]}")

    records = []
    for row in rows:
        source = sites.SOURCES[row["source"]]
        found = sites.locate(cache[row["source"]], row)
        declared = sites.STRAND_WORDS.get(row["strand_word"].lower(), "unknown")
        records.append(dict(
            row,
            accession=source.accession,
            taxid=source.taxid,
            organism=source.organism,
            label_matches=source.label_matches,
            strand_declared=declared,
            strand_agrees=(found["strand_observed"] == declared),
            **found,
        ))

    frame = pd.DataFrame.from_records(records)
    frame = frame.sort_values(["organism", "tf", "start_real"],
                              kind="mergesort", ignore_index=True)
    # the coordinate convention, measured rather than assumed
    span = frame["end_published"] - frame["start_published"] + 1
    seqlen = frame["sequence"].str.len()

    # exact duplicate records: the same factor, sequence and coordinates listed
    # more than once.  Left in place they would count twice in a matrix column,
    # which is pseudoreplication inside the source data.
    key = ["source", "tf", "sequence", "start_published", "end_published"]
    duplicated = frame.duplicated(subset=key, keep=False)
    groups = frame[duplicated].groupby(key, sort=False).size()
    frame["duplicate_group_size"] = 1
    sizes = frame.groupby(key, sort=False)["tf"].transform("size")
    frame["duplicate_group_size"] = sizes
    frame["is_first_of_group"] = ~frame.duplicated(subset=key, keep="first")

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT_CSV, index=False)

    report: dict = {"sites_published": len(frame), "by_source": {}}
    report["coordinate_convention"] = dict(
        span_minus_sequence_length=dict(
            sorted((int(k), int(v)) for k, v in (span - seqlen).value_counts().items())),
        offset_from_naive_one_based=dict(sorted(collections.Counter(
            int(o) for o in frame.loc[frame["located"], "offset"]).items())),
    )
    report["duplicates"] = dict(
        rows_in_a_duplicate_group=int(duplicated.sum()),
        duplicate_groups=int(len(groups)),
        largest_group=int(groups.max()) if len(groups) else 0,
        unique_records=int(frame["is_first_of_group"].sum()),
    )
    report["ambiguous_placements"] = int(frame["ambiguous"].sum())
    for organism, part in frame.groupby("organism", sort=True):
        offsets = collections.Counter(
            int(o) for o in part.loc[part["located"], "offset"])
        report["by_source"][organism] = dict(
            accession=part["accession"].iloc[0],
            declared_label=part["declared"].iloc[0] if "declared" in part else
                            sites.SOURCES[part["source"].iloc[0]].declared,
            label_matches=bool(part["label_matches"].iloc[0]),
            sites=int(len(part)),
            located=int(part["located"].sum()),
            factors=int(part["tf"].nunique()),
            offsets=dict(sorted(offsets.items())),
            strand_agreement=int(part["strand_agrees"].sum()),
            flank_checks=dict(collections.Counter(part["flank_check"])),
        )
    report["totals"] = dict(
        located=int(frame["located"].sum()),
        strand_agreement=int(frame["strand_agrees"].sum()),
        factors=int(frame["tf"].nunique()),
        offsets=dict(sorted(collections.Counter(
            int(o) for o in frame.loc[frame["located"], "offset"]).items())),
        flank_checks=dict(collections.Counter(frame["flank_check"])),
    )
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2, sort_keys=True))

    print(f"\nlocated {report['totals']['located']}/{len(frame)} sites; "
          f"{report['totals']['factors']} distinct factors")
    print(f"offsets needed: {report['totals']['offsets']}")
    print(f"strand word agrees with the genome in "
          f"{report['totals']['strand_agreement']}/{len(frame)}")
    print(f"flank checks: {report['totals']['flank_checks']}")
    print(f"span minus sequence length: "
          f"{report['coordinate_convention']['span_minus_sequence_length']}")
    print(f"ambiguous placements: {report['ambiguous_placements']}")
    d = report["duplicates"]
    print(f"exact duplicate records: {d['rows_in_a_duplicate_group']} rows in "
          f"{d['duplicate_groups']} groups (largest {d['largest_group']}); "
          f"{d['unique_records']} unique records remain")
    print(f"\nwrote {OUT_CSV.relative_to(ROOT)} and {OUT_JSON.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
