#!/usr/bin/env bash
# =============================================================================
# run_all_simulations_final_oc.sh
#
# Runs ONE simulation setup (default priors, P(U)=0.15, DECaLs/Legacy Surveys
# catalog) using the real (DM_ex, a, b, PA) pairings in
# pathsims_inputdata_oc1and2.csv (81 FRBs), in both DM sampling modes:
#   --dm-sampling exact : each simulated FRB gets the DM_ex of a real FRB drawn
#                         with replacement AND that FRB's own ellipse
#   --dm-sampling kde   : DMs from a KDE of DM_ex; ellipse drawn from the 25
#                         real FRBs nearest in log DM
#
# Before running, copy the table into the catalogs directory:
#   cp pathsims_inputdata_oc1and2.csv ${FRB_APATH}/catalogs/
#
# Usage:
#   bash run_all_simulations_final_oc.sh
# =============================================================================
set -euo pipefail

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
N_FRBS=100000
NCPU=12
SEED=57822
CLI="${CLI:-./run_path_simulation_cli_final_oc.py}"

# Real (DM_ex, localization) pairings; looked up in ${FRB_APATH}/catalogs/
LOCDM_CATALOG="pathsims_inputdata_oc1and2.csv"

# Base simulation directory: catalogs are read from ${FRB_APATH}/catalogs/
export FRB_APATH="/arc/projects/chime_frb/bandersen/path-simulations"

# Fixed defaults shared by all simulations
SURVEY="CHIME"
OFFSET_PRIOR="exp"
PRIOR_SCALE="0.5"
THETA_MAX="6.0"

# P(U) used by PATH
pu=0.15
# Output directory
OUTPUT_DIR="${FRB_APATH}/sim_paper_oc"
mkdir -p "${OUTPUT_DIR}"
echo "Outputting to ${OUTPUT_DIR}"

if [[ ! -f "${FRB_APATH}/catalogs/${LOCDM_CATALOG}" ]]; then
    echo "ERROR: ${FRB_APATH}/catalogs/${LOCDM_CATALOG} not found" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# Total run counter for progress reporting
TOTAL=2
RUN=0

run_sim() {
    # run_sim  LABEL  OFFSET_DIST  MAG_PRIOR  UNSEEN_PRIOR  OFFSET_SCALE  DM_SAMPLING
    local label="$1" offset_dist="$2" mag_prior="$3" pu="$4" offset_scale="$5"
    local dm_sampling="$6"
    RUN=$(( RUN + 1 ))
    echo "------------------------------------------------------------"
    echo "[${RUN}/${TOTAL}]  ${label}  (locdm=${LOCDM_CATALOG} sampling=${dm_sampling}  dist=${offset_dist}  P(O)=${mag_prior}  P(U)=${pu}  offset_scale=${offset_scale})"
    echo "------------------------------------------------------------"

    local cmd=(python "${CLI}"
        --survey          "${SURVEY}"
        --n-frbs          "${N_FRBS}"
        --seed            "${SEED}"
        --locdm-catalog   "${LOCDM_CATALOG}"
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
# Default priors (inverse P(O), exp offset prior), P(U) = 0.15, Legacy Surveys
# Same simulation in both DM sampling modes:
#   exact: real (DM_ex, a, b, PA) rows resampled with replacement
#   kde:   DMs from a KDE of DM_ex; ellipse from the 25 nearest real FRBs in log DM
# 2 runs
# =============================================================================
run_sim  "default-OC-exact_pu${pu}"  exponential  inverse  "${pu}" 0.5  exact
run_sim  "default-OC-kde_pu${pu}"    exponential  inverse  "${pu}" 0.5  kde

echo ""
echo "All ${TOTAL} simulations complete."
