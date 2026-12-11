#!/bin/bash
# Submit the cohort-level k-fold for entries 84 and 85. Built 2026-12-11.
#
#   bash _scripts/submit-kfold-cohort.sh kfc     # whole-cohort mask, entries 86-95
#   bash _scripts/submit-kfold-cohort.sh kfa     # level-anchored mask, entries 96-105
#   bash _scripts/submit-kfold-cohort.sh both    # kfa queued behind kfc
#
# It prints the sbatch line and submits it. Nothing here chooses the design;
# that is `_scripts/kfold-cohort-folds.R` (the folds) and entries 86-105 of
# `_scripts/wockner-fit.R` (the masks).
#
# THE THROTTLE IS NOT OPTIONAL. Each task is 64 CPUs and 64 GB, and the
# half-node budget is 128 CPUs / 515,670 MB, so %2 is exactly the budget:
#   M = floor( min(128/64, 515670/65536) ) = floor( min(2, 7.8) ) = 2
# The 2026-12-10 exception that allowed 3 at once ENDED with SLURM 35767.
# Raising %2 needs a fresh exception from Lucas AND an empty node.
#
# COST, from the full-data fits (entry 85 3.84 h, entry 84 8.81 h, slowest
# chain; a fold trains on ~80% of the data so each is a little quicker):
#   one mask  = 5 x (3.84 + 8.81) = 63 h of fit time, ~32 h wall at %2
#   both      = ~126 h of fit time, ~63 h wall at %2
#
# READ THEM WITH
#   Rscript --vanilla _scripts/read-kfold-cohort.R > _data/read-kfold-cohort-<date>.txt
# which defaults to the suffix set below.
set -euo pipefail

MASK="${1:-}"
SEED=20261209                   # the seed entries 83, 84 and 85 passed the gate under
SUFFIX="-pinned-s${SEED}"

case "$MASK" in
    kfc)  ARRAYS=("86-95") ;;
    kfa)  ARRAYS=("96-105") ;;
    both) ARRAYS=("86-95" "96-105") ;;
    *) echo "usage: $0 kfc|kfa|both" >&2; exit 2 ;;
esac

cd "$(dirname "$0")/.."
echo "node state before submitting:"
sinfo -N -o "%N %C %m" || true
squeue -u "$USER" || true
echo

DEP=""
for A in "${ARRAYS[@]}"; do
    CMD=(sbatch --array="${A}%2" --cpus-per-task=64 --mem=64G
         --export=ALL,WOCKFIT_CHAINS=8,WOCKFIT_SEED=${SEED},WOCKFIT_SUFFIX=${SUFFIX}
         _scripts/wockner-fit-pinned.sh)
    [ -n "$DEP" ] && CMD=("${CMD[@]:0:1}" --dependency="afterany:${DEP}" "${CMD[@]:1}")
    echo "+ ${CMD[*]}"
    OUT=$("${CMD[@]}")
    echo "$OUT"
    DEP=$(awk '{print $NF}' <<< "$OUT")
done

echo
echo "suffix ${SUFFIX}; read with"
echo "  KFOLD_SUFFIX=${SUFFIX} Rscript --vanilla _scripts/read-kfold-cohort.R"
