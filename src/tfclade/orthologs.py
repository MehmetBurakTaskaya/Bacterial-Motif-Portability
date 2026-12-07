"""Is the factor itself present in a test genome?  Only sometimes answerable.

The plan was to find each factor's ortholog from the product strings of a test
genome's coding sequences, because gene symbols are missing for most genes
outside model organisms.  Measuring what the product strings actually say
settled that this cannot work:

* In *Escherichia coli* K-12, the best-annotated bacterial genome there is,
  ``crp`` and ``soxS`` carry the identical product string, "DNA-binding
  transcriptional dual regulator".  So do several others.  Product text does
  not separate factors even in the genome the matrices came from.
* The same factor carries unrelated text in different genomes: *E. coli* Fur
  is "DNA-binding transcriptional dual regulator of siderophore biosynthesis",
  *Pseudomonas aeruginosa* Fur is "ferric uptake regulation protein".

What is left is the gene symbol, which is specific when it is there and absent
for most genes when it is not: 99 % of *E. coli*'s coding sequences carry one
and 0 % of *Mycobacterium tuberculosis* H37Rv's.  A symbol match is therefore
read in one direction only.  **Presence is evidence; absence is not.**  Absence
of a symbol tracks how well studied the organism is, and reading it as absence
of the gene would turn annotation effort into biology.

A third limit is the sampling, not the annotation.  The frame is sampled as
three 150 kb slices per replicon, about 11 % of a 4 Mb genome, so a factor's own
gene falls outside the sample most of the time whatever its symbol says.  Of 67
replicons examined, a symbol for LexA was found in 7 and for most factors in
none, which is close to what chance alone predicts.

Taken together these three measurements say the covariate cannot be built from
the data in hand.  Establishing ortholog presence would need a protein-level
search of each whole genome, which is a different piece of work from this one;
prediction P5 is therefore reported as untested rather than answered, and this
module stands as the record of why.

The symbols below are the ones the source genomes use, with the few well-known
synonyms in other clades.  A distant ortholog under a name not listed here
counts as not found, which is the same limitation stated again.
"""
from __future__ import annotations

SYMBOLS: dict[str, set[str]] = {
    "ArcA": {"arca"},
    "ArgR": {"argr", "ahrc"},            # ahrC is the Bacillus counterpart
    "CcpA": {"ccpa"},
    "Crp": {"crp", "cap", "catabolite"},
    "DnaA": {"dnaa"},
    "Fnr": {"fnr"},
    "Fur": {"fur"},
    "GlpR": {"glpr"},
    "IHF": {"ihfa", "ihfb"},             # two subunits, either one counts
    "LexA": {"lexa"},
    "Lrp": {"lrp"},
    "MarA": {"mara"},
    "MetJ": {"metj"},
    "PvdS": {"pvds"},
    "SigB": {"sigb"},
    "SoxS": {"soxs"},
    "Spo0A": {"spo0a"},
}


def symbols_present(genes: list[str]) -> set[str]:
    """Lower-cased gene symbols of a genome, blanks dropped."""
    return {g.strip().lower() for g in genes if g and g.strip()}


def found(factor: str, present: set[str]) -> bool | None:
    """True when a symbol for the factor is there, None when unanswerable.

    ``None`` rather than ``False`` when the genome carries no symbols at all:
    there is nothing to have matched, so the question was never asked.
    """
    if not present:
        return None
    wanted = SYMBOLS.get(factor)
    if not wanted:
        return None
    return bool(wanted & present)


def annotation_depth(genes: list[str], total: int) -> float:
    """Fraction of coding sequences carrying a gene symbol."""
    if total == 0:
        return 0.0
    return len(symbols_present(genes)) / total
