#!/usr/bin/env bash
# Every step, in order, from an empty data directory to the figures.
#
# Stages 1 and 4 fetch from NCBI, one request at a time with a pause, as NCBI
# asks of clients without an API key.  Stage 4 is the long one: three 150 kb
# slices and their feature tables for each of 231 replicons, about forty
# minutes.  It is resumable, so an interrupted run can be restarted and will
# skip what it already has.
#
# Stage 5 writes docs/prediction.md's commit into the history before stages 6
# and 7 are run.  That ordering is the point of the file and the script keeps
# it: re-running stage 6 or 7 does not revise it.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "== 1. pin and verify the published sites =========================="
python3 -I scripts/audit_sites.py

echo "== 2. build the matrices =========================================="
python3 -I scripts/build_motifs.py

echo "== 3. separate each matrix from its own flanks ====================="
python3 -I scripts/analyse_specificity.py

echo "== 4. cut promoter windows from the 231-replicon frame ============="
python3 -I scripts/build_frame.py

echo "== 5. predictions were committed here, before stages 6 and 7 ======="
git log --oneline --  docs/prediction.md | tail -1 || true

echo "== 6. score every matrix in every replicon ========================="
python3 -I scripts/analyse_transfer.py

echo "== 7. hold each prediction against the result ======================"
python3 -I scripts/analyse_predictions.py

echo "== 7a. does the statistic work where the sites are known to be? ===="
python3 -I scripts/control_source_genomes.py
python3 -I scripts/control_random_matrices.py

echo "== 7b. a shape-matched random matrix in every replicon ============="
python3 -I scripts/control_frame_random.py

echo "== 7c. the result, calibrated against that control ================="
python3 -I scripts/analyse_calibrated.py

echo "== 8. figures ======================================================"
python3 -I scripts/make_figures.py

echo "== 9. tests ========================================================"
python3 -m pytest tests/ -q
