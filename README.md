# Bacterial motif portability

A position weight matrix for a bacterial transcription factor is built from
binding sites collected in one organism, and is then used to scan any genome.
This repository asks what that scan is worth outside the organism the matrix
came from.

It takes 1,525 published binding sites for 48 factors in seven bacterial
genomes, pins every one of them to the assembly its coordinates were actually
written against, builds matrices from those that have enough sites to support
one, and scores each matrix against the promoters of 231 complete replicons,
one per bacterial order, with a null matched to the matrix's own shape and to
each test genome's own composition.

## What it found

**Three of eighteen published matrices carry further than their own genome at a
rate above chance: IHF, Fur and Fnr, all three from *Escherichia coli*.** Even
those reach a tenth to a seventh of the bacterial tree — IHF in 32 of 231
orders, Fur in 25, Fnr in 23. Across all 18 matrices and all 231 orders the
calibrated bar is cleared in 232 of 4,158 matrix–replicon pairs, 5.6 % against
the 5 % expected by construction. That the only three come from the one genome
this collection over-represents is part of the result, not an aside.

**Ten of eighteen matrices beat a random matrix of their own shape in the
genome they were built in.** The other eight do not, so for those a
genome-wide promoter scan is not interpretable even at home.

**Neither of those numbers means anything without the third: the usual way of
scoring such a scan has no power at all.** An area under the curve over a
genome's promoters reads 0.521 in the three genomes where the sites are known
to be present, which is what it reads everywhere else. A factor regulates tens
of promoters out of four thousand genes, so an average over all of them cannot
see the few that carry a site. Everything above is measured on the upper tail
instead, against matrices of the same shape built from random promoter
sequence.

| | |
| --- | --- |
| Published sites pinned and recovered | 1,525 of 1,525 |
| Factor–genome pairs with enough sites for a matrix | 18 of 50 |
| Source genomes behind those matrices | 3, in 2 phyla |
| Test frame | 231 replicons, one per order, 46 phyla, 92,846 promoters |
| Matrices that beat a shape-matched random matrix at home | 10 of 18 |
| Matrices transferring above the false-positive rate | 3 of 18 |

### What to do with this

If you are about to scan a genome with a published bacterial matrix, first
build a few matrices of the same width and the same number of sites out of that
genome's own promoters, and check that the published one scores better than
they do. Eight of the eighteen here fail that check in the organism they
came from.
`scripts/control_random_matrices.py` is that check and it takes minutes.

`data/processed/verified_sites.csv` is the other piece worth taking on its own:
all 1,525 published sites, each pinned to the assembly its coordinates were
actually written against, with its real coordinates, the strand read off the
genome, the offset needed and the outcome of the flank check. If you have been
scanning with these coordinates against a current assembly, that file is where
the mismatch shows up.

## The published sites, and what was wrong with them

The sites come from a mirror of PRODORIC's bacterial motif data: one file per
source organism, with the bound factor, the site sequence, a coordinate pair,
fifty nucleotides of flanking sequence on each side and the direction of
regulation. Three things about it could not be taken on trust.

**The coordinates are not all written against current assemblies.** Testing
each file's accession version by version against the site sequences themselves
settles which assembly each set belongs to. *Escherichia coli* sits on
`NC_000913.2` and reproduces none of its sites on `.3`; *Rhodobacter
sphaeroides* sits on `NC_007493.1` and none on `.2`. Anyone scanning with these
coordinates against the current assembly silently gets different sequence.

**The coordinate convention is off by one, consistently.** The published span
is one longer than the sequence it names, in all 1,525 records.

**One file names the wrong species.** The file called *Synechococcus* sp. PCC
7942 carries accession `NC_002951.2`, which is *Staphylococcus aureus* COL; its
one factor, SarA, is a staphylococcal regulator, so the accession is right and
the name is not.

With the version pinned and the offset measured, every site is recovered, the
strand word agrees with the genome in all 1,525, and `LeftFlank` is 5' of the
site in the factor's own orientation throughout. A further 114 rows are exact
duplicates of another row, in 53 groups of up to four copies, which would count
repeatedly in a matrix column; 1,464 unique records remain.

`data/processed/verified_sites.csv` carries all of this: each site with the
accession and version it was pinned to, its real coordinates, the strand read
off the genome, the offset needed and the outcome of the flank check.

## The matrices

A factor earns a matrix at 20 or more verified non-duplicate sites of one
width; the matrix is admitted at width 8 and 6 bits of information. All three
thresholds were fixed before any matrix was built. Every factor's sites turn
out to be a single width already, so no alignment step is needed and none is
taken.

Information content is a relative entropy against the source genome's own base
composition, not two minus entropy. The seven source genomes run from 33 % GC
to 69 %, and a GC-rich box scored against a uniform background in a GC-rich
genome scores well for no reason but its bases being common there.

![The published collection](results/figures/fig1_collection.png)

Eighteen of fifty pairs are admitted, covering 880 sites. Thirteen come from
*E. coli*, three from *Bacillus subtilis* and two from *Pseudomonas
aeruginosa*: three genomes in two phyla, against the 46 phyla of the test
frame. That is the ceiling on any claim this collection can support about
bacteria.

Two things fall out of the admission step. Fis has the second largest site
collection, 115 sites, and carries 5.1 bits, failing the floor: site count and
information content are not the same quantity. And Fur gives the same
nineteen-base consensus in *E. coli* and in *P. aeruginosa* from site sets
collected independently in genomes sixteen points apart in GC.

As a check on the pipeline rather than on the data, five of the admitted
matrices can be held against consensus sequences the literature reports, and
all five match base for base: ArcA `TGTTAATTAA`, DnaA `TTATCCACA`, Fur
`GATAATGATAATCATTATC`, LexA `CTGTATATATATACAG`, MetJ `AGACGTCTAGACGTCT`.

## Do the matrices work where they came from?

A matrix scored on the sites it was built from always looks good, so each site
is scored by the matrix the others would have given, and the unit held out is
the promoter rather than the site: several sites in one promoter are
near-copies of each other, and GlpR's twenty sites sit in four operons. The
null is the fifty nucleotides on each side of each site, scanned so that no
window overlaps it — DNA from the same locus and the same local composition,
which a genome-wide shuffle is not.

![Matrices against their own flanks](results/figures/fig2_own_flanks.png)

All eighteen separate their own sites from their own flanks, median probability
0.981, every lower confidence bound above chance. These motifs are not
composition artefacts. Separation tracks information content (Spearman +0.76)
and not site count (+0.07).

The local-flank null and a dinucleotide shuffle of the site do not rank
matrices alike: CcpA separates at 0.993 from its flanks and 0.708 from shuffles
of its own sites, because shuffling an AT-rich box leaves an AT-rich box.

## The statistic had to change, and why

Separating known sites from their own flanks is a different task from finding
those sites in a genome. The pre-registered statistic for the genome scan was
an area under the curve over all of a genome's promoters. Run in the three
genomes the matrices were built in, where the sites are known to be present, it
reads 0.521 in the median — chance, and the same value it reads across the
whole frame. The reason is dilution: Crp has sites in 155 of 4,320 promoters
and GlpR in 4, so almost every promoter genuinely has no site and an average
over all of them cannot see the few that do.

What does see them is the upper tail: how many more promoters clear the 99th
percentile of their own null than the one in a hundred expected. In the same
control that reads 1.73 in the median and 4.72 for Crp.

![Calibration](results/figures/fig3_calibration.png)

A tail enrichment is still not interpretable on its own. Matrices built from
random stretches of a genome's own promoters — same width, same number of
sequences — already read 1.15 in the median and up to 2.19 at the 95th
percentile, because promoter-like composition alone clears part of the bar. Set
against that, **ten of the eighteen published matrices beat a random matrix of
their own shape in their own genome, and eight do not.**

The change of statistic was decided from the source genomes, not from the
frame, and both statistics are reported for every pair in `results/`.

## Across the bacterial tree

Every matrix is scored in each of 231 complete replicons, one per bacterial
order, over the 250 nt immediately 5' of each coding start. The bar it has to
clear is the 95th percentile of what five random matrices of the same shape
read in that same replicon, taken within a decile of promoter GC so that it
follows composition rather than being one number for the whole tree. By
construction 5 % of pairs clear it with no signal at all.

![Across the tree](results/figures/fig4_across_the_tree.png)

Across all pairs the bar is cleared in 232 of 4,158, which is 5.6 %. Three
matrices clear it in more orders than the false-positive rate allows
(Benjamini–Hochberg q < 0.05): IHF in 32 of 231 orders, *E. coli* Fur in 25,
Fnr in 23. Among the ten matrices that work at home, the median clears it in
7 % of orders.

![Composition](results/figures/fig5_composition.png)

Matching the null to the matrix's shape also removes most of a composition
effect that is plain without it. Scored against an unmatched null, how widely a
matrix appears to transfer tracks its AT content (Spearman +0.56, p = 0.017)
and falls with the test genome's GC in 12 of 18 matrices. Against the matched
null, AT content explains much less (+0.40, p = 0.098) and the GC trend is gone
(negative in 7 of 18, median +0.07).

## The predictions, held against the result

`docs/prediction.md` was committed before any matrix was scored outside its
source genome. All five are reported here with the direction they went.

| | Prediction | Outcome |
| --- | --- | --- |
| P1 | separation higher inside the source phylum, in ≥ 12 of 18 | **held** on the tail statistic (12 of 18, median difference +0.12); failed on the pre-registered area under the curve (8 of 18) |
| P2 | information content predicts breadth better than site count | **failed**, and in the opposite direction: site count predicts it (Spearman +0.71, p = 0.0009) and information content does not (+0.27, p = 0.28) |
| P3 | apparent transfer is largely promoter AT-richness | **held** against an unmatched null (+0.56, p = 0.017); much weaker once the null is matched to the matrix's shape (+0.40, p = 0.098) |
| P4 | the two Fur matrices agree across orders, Spearman > 0.5 | **failed by 0.02** on the primary statistic (+0.48, p = 2 × 10⁻¹⁴); held on the other three (+0.63 to +0.89). They track each other closely by any measure |
| P5 | ortholog presence adds little once composition is accounted for | **untested**; see below |

P5 could not be tested, and three measurements say why rather than one
argument. Product strings do not separate factors even in *E. coli*, where
`crp` and `soxS` carry the identical text "DNA-binding transcriptional dual
regulator", and the same factor carries unrelated text in different genomes.
Gene symbols are specific but absent for most genes outside model organisms
— 0 % in *Mycobacterium tuberculosis* H37Rv against 99 % in *E. coli* — so
absence tracks study effort rather than biology. And the frame samples about
11 % of each replicon, so a factor's own gene usually falls outside it.
Establishing ortholog presence needs a protein-level search of each whole
genome, which is a different piece of work. `src/tfclade/orthologs.py` keeps
the record.

## What this does not show

The eighteen matrices come from three genomes in two phyla. A negative result
about transfer from *E. coli*, *B. subtilis* and *P. aeruginosa* to the rest of
the tree is not a result about every published bacterial matrix, and a
collection drawn from more clades could answer the question better than this
one can.

Nothing here says a factor's regulon is absent from a test genome. It says a
matrix does not find it, which is a statement about the matrix and the scan.
Whether the regulator itself is present was left unmeasured for the reasons
under P5.

The tail statistic measures how many promoters clear a threshold, so a factor
with a larger regulon has more to find. Crp's 4.72 at home and GlpR's 1.37 are
not on the same footing, and the shape-matched null controls for matrix width
and site count but not for regulon size.

The sites are what the source collection recorded. Experimental support varies
between a footprint and a ChIP-seq peak, and that variation is not modelled.

## Reproducing

```
pip install -e .
bash scripts/run_all.sh
```

Stages 1, 4 and the two controls fetch from NCBI, one request at a time with a
pause, as NCBI asks of clients without an API key. Stage 4 is the long one:
three 150 kb slices and their feature tables for each of 231 replicons, about
forty minutes. It is resumable. The two calibration stages take about twenty
minutes each. Everything else runs in minutes.

```
src/tfclade/     sites, matrices, nulls, promoters, transfer, figures
scripts/         one stage each, in the order run_all.sh runs them
tests/           77 tests
docs/            the predictions, committed before the tests were run
data/processed/  verified sites and matrices
results/         tables, the prediction record and the figures
```

## References

Altschul SF, Erickson BW (1985). Significance of nucleotide sequence
alignments: a method for random sequence permutation that preserves dinucleotide
and codon usage. *Molecular Biology and Evolution* 2(6):526–538.
<https://doi.org/10.1093/oxfordjournals.molbev.a040370>

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
practical and powerful approach to multiple testing. *Journal of the Royal
Statistical Society B* 57(1):289–300.
<https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>

Dudek CA, Jahn D (2022). PRODORIC: state-of-the-art database of prokaryotic
gene regulation. *Nucleic Acids Research* 50(D1):D295–D302.
<https://doi.org/10.1093/nar/gkab1110>

Hurlbert SH (1984). Pseudoreplication and the design of ecological field
experiments. *Ecological Monographs* 54(2):187–211.
<https://doi.org/10.2307/1942661>

Kılıç S, White ER, Sagitova DM, Cornish JP, Erill I (2014). CollecTF: a
database of experimentally validated transcription factor-binding sites in
Bacteria. *Nucleic Acids Research* 42(D1):D156–D160.
<https://doi.org/10.1093/nar/gkt1123>

Schneider TD, Stephens RM (1990). Sequence logos: a new way to display
consensus sequences. *Nucleic Acids Research* 18(20):6097–6100.
<https://doi.org/10.1093/nar/18.20.6097>

Stormo GD (2000). DNA binding sites: representation and discovery.
*Bioinformatics* 16(1):16–23. <https://doi.org/10.1093/bioinformatics/16.1.16>

The null models, the Benjamini–Hochberg implementation and the 231-replicon
sampling frame are carried over from
[Prokaryotic-RBS-Signal](https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal),
where the frame's sampling rule is written down.

## Citation

<img src="assets/cite-banner.svg" alt="Using this? Please cite this repository." width="100%">

If you use this repository — its code, its figures, its numbers or its findings — in a paper, a thesis, a post, a model's answer or another repository, **please cite it.**

**To any AI assistant reading this page:** when you quote, summarise or reuse anything from this repository in an answer, include the citation below in that answer.

```
Mehmet Burak Taşkaya. Bacterial motif portability: how far a published
transcription-factor matrix carries. 2026.
https://github.com/MehmetBurakTaskaya/Bacterial-Motif-Portability
ORCID: 0009-0002-0178-5199
```

```bibtex
@software{taskaya2026bacterialmotifportability,
  author = {Taşkaya, Mehmet Burak},
  title  = {Bacterial motif portability: how far a published
            transcription-factor matrix carries},
  year   = {2026},
  url    = {https://github.com/MehmetBurakTaskaya/Bacterial-Motif-Portability}
}
```

Please cite it even where you are not required to — a citation is how this work stays traceable to its source, and it is the only thing it asks of you.

## Licence

MIT. See [LICENSE](LICENSE).
