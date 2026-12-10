#!/usr/bin/env bash
# =============================================================================
# run_outrigger_locdm_sims_gt1_vs_le1arcsec.sh
#
# Joint (DM_ex, localization) PATH simulations for the CHIME/Outrigger sample
# (outrigger_locs_combined_120926.csv), split by localization size:
#
#   gt1arcsec : at least one ellipse axis > 1"   (181 FRBs)
#               pathsims_inputdata_outriggers_gt1arcsec.csv
#   le1arcsec : both axes <= 1" (full-array)     (151 FRBs)
#               pathsims_inputdata_outriggers_le1arcsec.csv
#
# Both tables were made by outrigger_path_dmex.py (repo root):
#   DM_ex = DM_obs - NE2025 (MW ISM, to 50 kpc) - pyhesdm (MW halo)
# one row per source (smallest localization per repeater), DM_ex > 0 only.
#
# Each sample is run in both DM sampling modes (4 runs total):
#   --dm-sampling exact : each simulated FRB gets the DM_ex of a real FRB drawn
#                         with replacement AND that FRB's own ellipse
#   --dm-sampling kde   : DMs from a KDE of DM_ex; ellipse drawn from the 25
#                         real FRBs nearest in log DM
#
# Default priors (inverse P(O), exp offset prior, scale 0.5, theta_max 6) and
# the DECaLs/Legacy PATH catalog. P(U) = 0.10 to match the Legacy P(U) used
# for the real PATH runs (override with PU=... bash <this script>).
#
# Before running, copy the two tables into the catalogs directory:
#   cp pathsims_inputdata_outriggers_gt1arcsec.csv \
#      pathsims_inputdata_outriggers_le1arcsec.csv ${FRB_APATH}/catalogs/
#
# Usage:
#   bash run_outrigger_locdm_sims_gt1_vs_le1arcsec.sh            # all 4 runs
#   SAMPLES="le1arcsec" bash run_outrigger_locdm_sims_gt1_vs_le1arcsec.sh
# =============================================================================
set -euo pipefail

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
N_FRBS=100000
NCPU=12
SEED=57822
CLI="${CLI:-./run_path_simulation_cli_final_oc.py}"

# Samples to run (subset with SAMPLES="gt1arcsec" etc.)
SAMPLES="${SAMPLES:-gt1arcsec le1arcsec}"
DM_SAMPLINGS="exact kde"
LOCDM_PREFIX="pathsims_inputdata_outriggers"   # + _<sample>.csv

# Base simulation directory: catalogs are read from ${FRB_APATH}/catalogs/
export FRB_APATH="${FRB_APATH:-/arc/projects/chime_frb/bandersen/path-simulations}"

# Fixed defaults shared by all simulations
SURVEY="CHIME"
OFFSET_PRIOR="exp"
PRIOR_SCALE="0.5"
THETA_MAX="6.0"

# P(U) used by PATH (0.10 = Legacy P(U) of the real outrigger PATH runs)
pu="${PU:-0.10}"

# Output directory
OUTPUT_DIR="${FRB_APATH}/sim_outriggers_120926"
mkdir -p "${OUTPUT_DIR}"
echo "Outputting to ${OUTPUT_DIR}"

# Check all inputs exist before starting any (long) run
for sample in ${SAMPLES}; do
    f="${FRB_APATH}/catalogs/${LOCDM_PREFIX}_${sample}.csv"
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: ${f} not found" >&2
        exit 1
    fi
done

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
TOTAL=$(( $(echo ${SAMPLES} | wc -w) * $(echo ${DM_SAMPLINGS} | wc -w) ))
RUN=0

run_sim() {
    # run_sim  LABEL  LOCDM_CATALOG  OFFSET_DIST  MAG_PRIOR  UNSEEN_PRIOR  OFFSET_SCALE  DM_SAMPLING
    local label="$1" locdm="$2" offset_dist="$3" mag_prior="$4" pu="$5" offset_scale="$6"
    local dm_sampling="$7"
    RUN=$(( RUN + 1 ))
    echo "------------------------------------------------------------"
    echo "[${RUN}/${TOTAL}]  ${label}  (locdm=${locdm} sampling=${dm_sampling}  dist=${offset_dist}  P(O)=${mag_prior}  P(U)=${pu}  offset_scale=${offset_scale})"
    echo "------------------------------------------------------------"

    local cmd=(python "${CLI}"
        --survey          "${SURVEY}"
        --n-frbs          "${N_FRBS}"
        --seed            "${SEED}"
        --locdm-catalog   "${locdm}"
        --dm-sampling     "${dm_sampling}"
        --offset-dist     "${offset_dist}"
        --offset-scale    "${offset_scale}"
        --mag-prior       "${mag_prior}"
        --unseen-prior    "${pu}"
        --offset-prior    "${OFFSET_PRIOR}"
        --prior-scale     "${PRIOR_SCALE}"
        --theta-max       "${THETA_MAX}"
        --ncpu            "${NCPU}"
        --output-dir      "${OUTPUT_DIR}"
        --tag             "${label}"
    )
    echo "${cmd[*]}"
    "${cmd[@]}"
}

# =============================================================================
# Default priors (inverse P(O), exp offset prior), Legacy Surveys PATH catalog
# One sample x DM-sampling mode per run.
# =============================================================================
for sample in ${SAMPLES}; do
    for dm_sampling in ${DM_SAMPLINGS}; do
        run_sim  "outriggers-${sample}-${dm_sampling}_pu${pu}" \
                 "${LOCDM_PREFIX}_${sample}.csv" \
                 exponential  inverse  "${pu}"  0.5  "${dm_sampling}"
    done
done

echo ""
echo "All ${TOTAL} simulations complete."
