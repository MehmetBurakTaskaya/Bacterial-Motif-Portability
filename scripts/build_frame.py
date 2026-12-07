"""Cut promoter windows from the 231-replicon test frame.

The frame is one complete replicon per bacterial order, chosen by the written
sampling rule of the earlier repository this work cites, and it is used here
unchanged: re-choosing it after seeing any result would be choosing the test
set to suit the answer.

Three 150 kb slices are taken from each replicon, at a fifth, a half and four
fifths of its length, so that the sample is not all from one side of the
origin.  Within each slice every coding start with a complete window is kept: 300 nt
upstream and 300 nt downstream, in the gene's own reading direction.  The
downstream half is kept because promoters are AT-rich relative to coding
sequence, so a matrix can score above chance against a shuffled promoter for
that reason alone; interior coding sequence from the same genome is the control
that separates composition from recognition, and it has to come from the same
fetch.

The product string of each coding sequence is kept too.  Gene symbols are
present for 99 % of Escherichia coli's genes and for 0 % of Mycobacterium
tuberculosis H37Rv's, so a symbol cannot carry an ortholog assignment across
this frame and the product text has to.

The run is resumable: a replicon whose file already exists is skipped.
"""
from __future__ import annotations

import json
import pathlib
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from tfclade import (PROMOTER_DOWNSTREAM, PROMOTER_UPSTREAM, SLICE_FRACTIONS,
                     SLICE_NT, promoters)

ROOT = pathlib.Path(__file__).resolve().parents[1]
CHOSEN = ROOT / "data" / "raw" / "frame_chosen.json"
LINEAGES = ROOT / "data" / "raw" / "frame_lineages.json"
OUT = ROOT / "data" / "interim" / "promoters"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
PAUSE = 0.36


def fetch(retries: int = 4, **params) -> str:
    url = EUTILS + urllib.parse.urlencode(params)
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=240) as response:
                return response.read().decode()
        except Exception as exc:
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


def slice_bounds(length: int) -> list[tuple[int, int]]:
    bounds = []
    for fraction in SLICE_FRACTIONS:
        start = max(1, int(length * fraction))
        stop = min(length, start + SLICE_NT - 1)
        if stop - start + 1 >= PROMOTER_UPSTREAM + PROMOTER_DOWNSTREAM:
            bounds.append((start, stop))
    return bounds


def harvest(accession: str, length: int) -> list[dict]:
    windows: list[dict] = []
    for start, stop in slice_bounds(length):
        fasta = fetch(db="nuccore", id=accession, rettype="fasta",
                      retmode="text", seq_start=start, seq_stop=stop)
        time.sleep(PAUSE)
        table = fetch(db="nuccore", id=accession, rettype="ft",
                      retmode="text", seq_start=start, seq_stop=stop)
        time.sleep(PAUSE)
        sequence = "".join(fasta.split("\n")[1:]).upper()
        for coding in promoters.parse_features(table):
            window = promoters.promoter_window(
                sequence, coding, PROMOTER_UPSTREAM, PROMOTER_DOWNSTREAM)
            if window is None:
                continue
            windows.append(dict(
                slice_start=start, strand=coding.strand,
                start_codon=coding.start_codon + start - 1,
                product=coding.product, gene=coding.gene,
                locus_tag=coding.locus_tag, window=window))
    return windows


def main() -> None:
    chosen = json.loads(CHOSEN.read_text())
    lineages = json.loads(LINEAGES.read_text())
    OUT.mkdir(parents=True, exist_ok=True)

    order_taxids = sorted(chosen, key=lambda k: int(k))
    done = skipped = 0
    for position, taxid in enumerate(order_taxids, start=1):
        record = chosen[taxid]
        accession = record["accession"]
        path = OUT / f"{accession}.json"
        if path.exists():
            skipped += 1
            continue
        try:
            windows = harvest(accession, record["length"])
        except Exception as exc:
            print(f"[{position}/{len(order_taxids)}] {accession}: failed, {exc}",
                  flush=True)
            continue
        payload = dict(order_taxid=int(taxid), accession=accession,
                       replicon_length=record["length"],
                       taxid=record.get("taxid"),
                       # frame_lineages.json is keyed by the species taxid of
                       # the chosen replicon, not by the order taxid that keys
                       # frame_chosen.json
                       lineage=lineages.get(str(record.get("taxid")), {}),
                       upstream=PROMOTER_UPSTREAM,
                       downstream=PROMOTER_DOWNSTREAM,
                       windows=windows)
        path.write_text(json.dumps(payload))
        done += 1
        if position % 10 == 0 or position == len(order_taxids):
            print(f"[{position}/{len(order_taxids)}] {accession} "
                  f"{len(windows):4d} windows (new {done}, cached {skipped})",
                  flush=True)
    print(f"finished: {done} fetched, {skipped} already present", flush=True)


if __name__ == "__main__":
    main()
