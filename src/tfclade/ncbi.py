"""Plain GET requests to NCBI E-utilities, one at a time, with a pause.

Whole replicons are fetched once and cached on disk.  Verifying 1,525 sites by
asking NCBI for 1,525 short windows would be 1,525 requests for sequence that
fits in seven files, so the sequence is fetched whole and searched locally.
"""
from __future__ import annotations

import json
import pathlib
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PAUSE = 0.36            # NCBI allows three requests a second without a key


def request(endpoint: str, retmode: str = "json", retries: int = 4, **params):
    params["retmode"] = retmode
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=180) as response:
                raw = response.read()
            return json.loads(raw) if retmode == "json" else raw.decode()
        except Exception as exc:        # transient 429/5xx or a dropped socket
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


def replicon(accession: str, cache: pathlib.Path) -> str:
    """The whole replicon as an uppercase string, fetched once and kept."""
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / f"{accession}.txt"
    if path.exists():
        return path.read_text()
    text = request("efetch.fcgi", retmode="text", db="nuccore",
                   id=accession, rettype="fasta")
    sequence = "".join(text.split("\n")[1:]).upper()
    path.write_text(sequence)
    time.sleep(PAUSE)
    return sequence


def feature_table(accession: str, cache: pathlib.Path) -> str:
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / f"{accession}.ft"
    if path.exists():
        return path.read_text()
    text = request("efetch.fcgi", retmode="text", db="nuccore",
                   id=accession, rettype="ft")
    path.write_text(text)
    time.sleep(PAUSE)
    return text


def summaries(accessions: list[str], db: str = "nuccore") -> dict[str, dict]:
    js = request("esummary.fcgi", db=db, id=",".join(accessions))
    result = js["result"]
    return {result[uid].get("accessionversion", uid): result[uid]
            for uid in result["uids"]}
