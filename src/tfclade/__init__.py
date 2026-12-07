"""Do published bacterial transcription-factor motifs hold outside the genome they came from?

Every published position weight matrix for a bacterial transcription factor is
built from binding sites collected in one or two model organisms.  The matrix is
then used to scan any genome.  This package asks what that scan is worth: it
pins each published site to the assembly its coordinates were written against,
scores the resulting matrices against composition-matched nulls drawn from the
sites' own flanks, and measures how far the discrimination carries across the
bacterial tree.

The thresholds below are fixed before any matrix is built, and the predictions
in ``docs/prediction.md`` are committed before the transfer tests are run.
"""
__version__ = "0.1.0"

# --- source sites -----------------------------------------------------------
FLANK = 50             # nt of flanking sequence the mirror ships on each side
MIN_SITES_PWM = 20     # a factor needs this many verified sites to earn a matrix
PSEUDOCOUNT = 0.25     # added to every base count before frequencies are taken

# --- matrix admission (fixed in advance, never tuned to the result) ---------
MIN_WIDTH = 8          # nt; a shorter consensus is a half-site, not a motif
MIN_IC_BITS = 6.0      # total information content a matrix must carry

# --- promoter windows in the test frame -------------------------------------
PROMOTER_UPSTREAM = 300   # nt fetched 5' of each start codon
PROMOTER_DOWNSTREAM = 300  # nt kept 3' of it: interior coding sequence, the other control
REGION_NT = 250           # nt compared on each side; see tfclade.transfer
SLICE_NT = 150_000        # nt of each replicon slice fetched at one time
SLICE_FRACTIONS = (0.20, 0.50, 0.80)

# --- randomisation ----------------------------------------------------------
SEED = 20261           # every stochastic step takes this seed
NULL_DRAWS = 1000      # shuffled replicates behind every empirical p-value
