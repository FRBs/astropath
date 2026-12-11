#!/usr/bin/env bash
# =============================================================================
# run_basecat2_zdm_grid_sims.sh
#
# Joint (DM_ex, localization) PATH simulations for CHIME/FRB basecat2
# (basecat2_dmloc_catalog_clean.parquet, 1740 FRBs), testing how the z-DM
# grid used to draw z | DM changes the association rate and the low-z /
# bright-host population. Four runs:
#
#   1) j23cells    : built-in James+23 grid
#                    (data/simulations/CHIME_progenitors_james23_case_bestfit.npz)
#   2) j23nodes    : James+23 high-resolution node grid
#                    (CHIME_james23_zdm_nodes.npz)
#   3) j23nodes-dmjit10 : as 2), but z is drawn given DM_ex + N(0, 10) pc/cm3,
#                    to test sensitivity to the DM_MW error. The localization
#                    pairing still uses the real DM_ex.
#   4) h26nodes    : Hoffmann+26 high-resolution node grid
#                    (CHIME_hoffmann26_zdm_nodes.npz)
#
# All runs use --dm-sampling exact (each simulated FRB gets a real FRB's DM_ex
# AND that FRB's own ellipse), the usual priors (exponential offsets, inverse
# P(O), exp offset prior, scale 0.5, theta_max 6), the default Legacy Surveys
# PATH catalog, P(U) = 0.10, and the SAME seed, so the four runs share DMs,
# ellipses and M_r; only z (and hence m_r and the host) differs.
#
# Before running, put these in ${FRB_APATH}/catalogs/:
#   basecat2_dmloc_catalog_clean.parquet
#   CHIME_james23_zdm_nodes.npz
#   CHIME_hoffmann26_zdm_nodes.npz
#
# Usage:
#   bash run_basecat2_zdm_grid_sims.sh                  # all 4 runs
#   RUNS="h26nodes" bash run_basecat2_zdm_grid_sims.sh  # a subset
# =============================================================================
set -euo pipefail

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
N_FRBS=10000
NCPU=12
SEED=57822
CLI="${CLI:-./run_path_simulation_cli_final_oc.py}"

# Runs to do (subset with RUNS="j23nodes h26nodes" etc.)
RUNS="${RUNS:-j23cells j23nodes j23nodes-dmjit10 h26nodes}"

# Base simulation directory: catalogs are read from ${FRB_APATH}/catalogs/
export FRB_APATH="${FRB_APATH:-/arc/projects/chime_frb/bandersen/path-simulations}"
CATDIR="${FRB_APATH}/catalogs"

LOCDM_CATALOG="basecat2_dmloc_catalog_clean.parquet"
J23_NODES="${CATDIR}/CHIME_james23_zdm_nodes.npz"
H26_NODES="${CATDIR}/CHIME_hoffmann26_zdm_nodes.npz"
DM_JITTER=10

# Fixed defaults shared by all simulations
SURVEY="CHIME"
DM_SAMPLING="exact"
OFFSET_DIST="exponential"
OFFSET_SCALE="0.5"
MAG_PRIOR="inverse"
OFFSET_PRIOR="exp"
PRIOR_SCALE="0.5"
THETA_MAX="6.0"

# P(U) used by PATH (0.10 = Legacy Surveys P(U))
pu="${PU:-0.10}"

# Output directory
OUTPUT_DIR="${FRB_APATH}/sim_basecat2_zdm_grids_121126"
mkdir -p "${OUTPUT_DIR}"
echo "Outputting to ${OUTPUT_DIR}"

# Check all inputs exist before starting any (long) run
for f in "${CATDIR}/${LOCDM_CATALOG}" "${J23_NODES}" "${H26_NODES}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: ${f} not found" >&2
        exit 1
    fi
done

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
TOTAL=$(( $(echo ${RUNS} | wc -w) ))
RUN=0

run_sim() {
    # run_sim  LABEL  [extra CLI args ...]
    local label="$1"; shift
    RUN=$(( RUN + 1 ))
    echo "------------------------------------------------------------"
    echo "[${RUN}/${TOTAL}]  ${label}  (locdm=${LOCDM_CATALOG} sampling=${DM_SAMPLING}  P(U)=${pu}  extra: $*)"
    echo "------------------------------------------------------------"

    local cmd=(python "${CLI}"
        --survey          "${SURVEY}"
        --n-frbs          "${N_FRBS}"
        --seed            "${SEED}"
        --locdm-catalog   "${LOCDM_CATALOG}"
        --dm-sampling     "${DM_SAMPLING}"
        --offset-dist     "${OFFSET_DIST}"
        --offset-scale    "${OFFSET_SCALE}"
        --mag-prior       "${MAG_PRIOR}"
        --unseen-prior    "${pu}"
        --offset-prior    "${OFFSET_PRIOR}"
        --prior-scale     "${PRIOR_SCALE}"
        --theta-max       "${THETA_MAX}"
        --ncpu            "${NCPU}"
        --output-dir      "${OUTPUT_DIR}"
        --tag             "basecat2-${label}_pu${pu}"
        "$@"
    )
    echo "${cmd[*]}"
    "${cmd[@]}"
}

# =============================================================================
# Runs
# =============================================================================
for r in ${RUNS}; do
    case "${r}" in
        j23cells)          run_sim "${r}" ;;
        j23nodes)          run_sim "${r}" --zdm-nodes "${J23_NODES}" ;;
        j23nodes-dmjit10)  run_sim "${r}" --zdm-nodes "${J23_NODES}" --dm-jitter "${DM_JITTER}" ;;
        h26nodes)          run_sim "${r}" --zdm-nodes "${H26_NODES}" ;;
        *) echo "ERROR: unknown run '${r}'" >&2; exit 1 ;;
    esac
done

echo ""
echo "All ${TOTAL} simulations complete."
