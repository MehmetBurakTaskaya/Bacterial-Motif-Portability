# Predictions, written before the transfer tests were run

This file was committed before any matrix was scored against the 231-replicon
frame. What was already known when it was written is listed first, so that the
predictions can be read against the right baseline rather than against
hindsight.

## What was already established

* 1,525 published sites were pinned to the assemblies their coordinates were
  written against and every one was recovered. Two assemblies were not the
  current ones, one source file names the wrong species, and 114 rows are exact
  duplicates of another row.
* 18 of 50 factor-genome pairs clear a floor of 20 non-duplicate sites of one
  width, width 8 and 6 bits. Thirteen come from *Escherichia coli*, three from
  *Bacillus subtilis*, two from *Pseudomonas aeruginosa*.
* All 18 separate their own sites from the 50 nt flanking each site, median
  probability 0.981, with the whole promoter held out and the bootstrap taken
  over operons. So these matrices are not composition artefacts.
* Across those 18, separation from the flanks tracks information content
  (Spearman +0.76) and not site count (+0.07).

Nothing was known about the frame. No matrix had been scored outside its source
genome.

## The test to come

For each of the 18 matrices and each of the 231 replicons, one per bacterial
order, two separations are computed over that replicon's promoter windows
(300 nt upstream, 50 nt downstream of each coding start):

* **promoter against shuffle** — the best window score per promoter against the
  best score in a dinucleotide-preserving shuffle of that same promoter;
* **promoter against coding** — the same promoter scores against scores from
  interior coding sequence of the same genome.

Both read 0.5 when a matrix carries nothing in that genome. Uncertainty is
taken over promoters within a genome, and across-genome summaries are taken
over orders, which are the independent units of the frame.

## Predictions

**P1. Transfer decays with taxonomic distance.** For a matrix built in genome
*G*, the median promoter-against-shuffle separation will be higher in replicons
sharing *G*'s phylum than in replicons of other phyla. Stated so it can fail:
the difference in medians will be positive for at least 12 of the 18 matrices.

**P2. Information content predicts breadth; site count does not.** Counting, per
matrix, the number of orders in which the lower confidence bound of
promoter-against-shuffle separation exceeds 0.5, the Spearman correlation of
that count with total information content will be larger than its correlation
with the number of sites the matrix was built from. This is the prediction most
likely to be wrong, and it is the reason for the exercise: frequency and
quality are different quantities, and a collection ranked by how many sites a
factor has may not be ranked by how much its matrix is worth.

**P3. A large part of any apparent transfer is promoter composition, not
recognition.** Bacterial promoters are AT-rich relative to coding sequence, and
several admitted matrices are AT-rich and carry little information per column
(Lrp 0.48 bits, SigB 0.55, Crp 0.46). For these, promoter-against-shuffle
separation will exceed 0.5 in most of the 231 orders, including orders with no
plausible ortholog of the factor, and separation will fall as the test genome's
GC content rises. Stated so it can fail: across the 18 matrices, the
correlation between a matrix's AT content and the number of orders it
"transfers" to will be positive. If P3 holds, promoter-against-shuffle cannot
be read as transfer on its own and the promoter-against-coding comparison is
the one that carries the claim.

**P4. The two Fur matrices agree where it matters.** *E. coli* Fur and
*P. aeruginosa* Fur were built from independent site sets in genomes 16 points
apart in GC and give the same 19-base consensus. Their per-order separations
across the frame will correlate at Spearman > 0.5. A weaker correlation would
mean the shared consensus is superficial and that what a matrix does in a
foreign genome depends more on where it was built than on what it recognises.

**P5. Ortholog presence adds little.** Whether a plausible ortholog of the
factor can be found in a test genome's product strings will explain little of
the variation in separation once the genome's GC content is accounted for.
A motif can persist without its regulator and a regulator without a
recognisable product string; product-text assignment is also unreliable outside
model organisms, where gene symbols are absent for most genes. This prediction
is therefore partly about the method and is reported as such.

## What will be reported either way

Every one of the five, held against the result, with the direction it went.
A prediction that fails is reported in the same place and the same words as one
that holds. The thresholds above and those in `src/tfclade/__init__.py` are not
revised after seeing the result; if a different threshold would change a
conclusion, that is reported rather than applied.
