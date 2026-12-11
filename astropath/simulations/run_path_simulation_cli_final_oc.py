#!/usr/bin/env python3
"""
run_path_simulation_cli_final_oc.py
===================================
Command-line interface for running end-to-end PATH host-association simulations
in which every simulated FRB carries a (DM_ex, localization) PAIR taken from a
table of real FRBs (default: pathsims_inputdata_oc1and2.csv).

This is the run_path_simulation_cli_final.py pipeline with a fixed localization
ellipse replaced by real (DM, a, b, PA) pairings.

Pipeline
--------
  1. Generate a synthetic FRB population (DM, z, M_r, m_r):
       --dm-sampling exact (default): draw whole rows of the real table with
           replacement. Each simulated FRB gets that FRB's DM_ex exactly and
           its (a, b, PA) ellipse, so the observed DM-localization pairing is
           kept exactly. z is drawn from P(z|DM) for the CHIME grid.
       --dm-sampling kde: draw DMs from a KDE of the real DM_ex values, and
           give each FRB the ellipse of one of the --dm-neighbors real FRBs
           nearest in log DM (the original --locdm-catalog behaviour).
  2. Load a wide-field galaxy catalog and assign FRBs to host galaxies.
  3. Run PATH on every simulated scenario (optionally parallelised).
  4. Build a "digest" DataFrame summarising all results and write it to disk.

Input table
-----------
CSV or parquet with either the native column names
    'TNS Name', 'a (arcsec)', 'b (arcsec)', 'PA (deg E of N)', 'DM_extragalactic (pc/cc)'
or the internal names 'DM_ex', 'a_err', 'b_err', 'pa'. a and b are treated as
1-sigma Gaussian widths along PA and PA+90 (same convention as --loc-a/--loc-b
in run_path_simulation_cli_final.py). DM must be EXTRAGALACTIC (MW disk + halo removed).
The path is used as given if it exists; otherwise it is looked up in
$FRB_APATH/catalogs/.

Quick example
-------------
export FRB_APATH=/path/to/simulation/base/dir/   # contains catalogs/
python run_path_simulation_cli_final_oc.py --survey CHIME --n-frbs 500 --locdm-catalog pathsims_inputdata_oc1and2.csv --offset-dist exponential --offset-scale 0.5 --mag-prior inverse --unseen-prior 0.10 --offset-prior exp --prior-scale 0.5 --theta-max 6.0 --ncpu 4 --output-dir ./results
"""

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units

from scipy.stats import gaussian_kde
from astropath import priors as pathpriors
import multiprocessing
from scipy.interpolate import UnivariateSpline

# FRB_APATH must be set by the user to the BASE simulation directory: catalogs
# are read from $FRB_APATH/catalogs/ (the same convention as
# astropath.simulations.load_galaxy_catalog). main() exits if it is not set.

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

VALID_SURVEYS = [
    "CHIME", "DSA", "ASKAP", "CRAFT",
    "CRAFT_ICS_1300", "CRAFT_ICS_892", "CRAFT_ICS_1632",
    "Parkes", "FAST",
]

VALID_OFFSET_DISTS   = ["exponential", "exponential_incorrect", "uniform_1d", "uniform_2d"]
VALID_MAG_PRIORS     = ["inverse", "inverse_diff", "identical", "user", "updated_driver", "updated_driver_diff"]
VALID_OFFSET_PRIORS  = ["exp", "core", "uniform"]

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_HECATE_galaxies_hecatecut.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_dudxmmlss_hecate_DECaL.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_PS1_HECATE_galaxies_hecatecut.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_dudxmmlss_hecate_Pan-STARRS.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_HECATE_galaxies_hecatecut_sga20.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_dudxmmlss_hecate_DECaL_sga20.parquet"
# DEFAULT_LOCDM_CATALOG = "basecat2_dmloc_catalog.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_SGA_hosts_clean_iter4.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_dudxmmlss_SGA_DECaL_clean_iter4.parquet"
# DEFAULT_LOCDM_CATALOG = "basecat2_dmloc_catalog.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_SGA_hosts_clean_iter8.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_hscwide_SGA_DECaL_clean_iter8.parquet"
# DEFAULT_LOCDM_CATALOG = "basecat2_dmloc_catalog.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_SGA_hosts_clean_iter9.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_hscwide_SGA_DECaL_clean_iter9.parquet"
# DEFAULT_LOCDM_CATALOG = "basecat2_dmloc_catalog.parquet"

# DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_SGA_hosts_clean_iter10.parquet"
# DEFAULT_PATH_CATALOG  = "catalog_hscwide_SGA_DECaL_clean_iter10.parquet"
# DEFAULT_LOCDM_CATALOG = "basecat2_dmloc_catalog.parquet"

DEFAULT_HOST_CATALOG  = "combined_HSC_DECaLs_SGA_hosts_clean_iter11.parquet"
DEFAULT_PATH_CATALOG  = "catalog_hscwide_SGA_DECaL_clean_iter11.parquet"
DEFAULT_LOCDM_CATALOG = "pathsims_inputdata_oc1and2.csv"

# Native column names of pathsims_inputdata_oc1and2.csv -> internal names
LOCDM_COLUMN_MAP = {
    "TNS Name":                 "name",
    "a (arcsec)":               "a_err",
    "b (arcsec)":               "b_err",
    "PA (deg E of N)":          "pa",
    "DM_extragalactic (pc/cc)": "DM_ex",
}
LOCDM_REQUIRED = ["DM_ex", "a_err", "b_err", "pa"]
VALID_DM_SAMPLING = ["exact", "kde"]

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog=Path(sys.argv[0]).name,
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # ---- FRB generation ----
    gen = p.add_argument_group("FRB generation")
    gen.add_argument(
        "--survey",
        required=True,
        choices=VALID_SURVEYS,
        metavar="SURVEY",
        help=(
            "Radio survey whose P(DM,z) grid is used to generate FRBs. "
            f"Choices: {VALID_SURVEYS}"
        ),
    )
    gen.add_argument(
        "--n-frbs",
        type=_positive_int,
        default=1000,
        metavar="N",
        help="Number of FRBs to simulate (default: 1000).",
    )
    gen.add_argument(
        "--seed",
        type=int,
        default=None,
        metavar="SEED",
        help="Global random seed for reproducibility (default: None).",
    )
    gen.add_argument(
        "--zdm-nodes",
        default=None,
        metavar="NPZ",
        help=(
            "Path to a z-DM node grid (e.g. CHIME_hoffmann26_zdm_nodes.npz) to draw "
            "z | DM from. Default: the built-in James+23 cell grid."
        ),
    )
    gen.add_argument(
        "--dm-jitter",
        type=float,
        default=0.0,
        metavar="SIGMA",
        help=(
            "If > 0, draw z given DM_ex + N(0, SIGMA) pc/cm3 instead of DM_ex (tests "
            "sensitivity to the DM_MW estimate). Localization pairing still uses the "
            "unjittered DM_ex. Default: 0 (off)."
        ),
    )

    # ---- Host galaxy catalog (assign step) ----
    cat = p.add_argument_group("Host galaxy catalog (assign step)")
    cat.add_argument(
        "--host-catalog",
        default=DEFAULT_HOST_CATALOG,
        metavar="FILENAME",
        help=(
            "Filename of the wide-field galaxy catalog used to assign FRBs to hosts. "
            "Looked up in $FRB_APATH/catalogs/. "
            f"Default: {DEFAULT_HOST_CATALOG}"
        ),
    )

    # ---- Localization / DM pairings ----
    loc = p.add_argument_group("Real (DM, localization) pairings to emulate")
    loc.add_argument(
        "--locdm-catalog",
        default=DEFAULT_LOCDM_CATALOG,
        metavar="FILENAME",
        help=(
            "CSV or parquet table of real FRBs whose (DM_ex, a, b, PA) pairings are "
            "emulated (see module docstring for accepted column names). Used as "
            "given if the path exists, else looked up in $FRB_APATH/catalogs/. "
            f"Default: {DEFAULT_LOCDM_CATALOG}."
        ),
    )
    loc.add_argument(
        "--dm-sampling",
        choices=VALID_DM_SAMPLING,
        default="exact",
        help=(
            "'exact': resample whole real rows, so each FRB has a real DM and that "
            "FRB's own ellipse. 'kde': draw DMs from a KDE of the real DMs and match "
            "ellipses by nearest DM (see --dm-neighbors). Default: exact."
        ),
    )
    loc.add_argument(
        "--dm-neighbors",
        type=_positive_int,
        default=25,
        metavar="K",
        help=(
            "Only with --dm-sampling kde: draw each ellipse from the K real FRBs "
            "nearest in log DM. Default: 25 (the assign_frbs_to_hosts default)."
        ),
    )

    # ---- Intrinsic offset distribution ----
    off = p.add_argument_group("Intrinsic galactocentric offset distribution")
    off.add_argument(
        "--offset-dist",
        choices=VALID_OFFSET_DISTS,
        default="exponential",
        metavar="DIST",
        help=(
            "Intrinsic FRB offset distribution within the host galaxy. "
            f"Choices: {VALID_OFFSET_DISTS}. Default: exponential."
        ),
    )
    off.add_argument(
        "--offset-scale",
        type=_positive_float,
        default=0.5,
        metavar="SCALE",
        help=(
            "Scale parameter for the intrinsic offset distribution "
            "(in units of the host half-light radius). Default: 0.5."
        ),
    )

    # ---- PATH priors ----
    pri = p.add_argument_group("PATH priors")
    pri.add_argument(
        "--mag-prior",
        choices=VALID_MAG_PRIORS,
        default="inverse",
        metavar="PRIOR",
        help=(
            "Magnitude prior P(O_i) for PATH. "
            f"Choices: {VALID_MAG_PRIORS}. Default: inverse."
        ),
    )
    pri.add_argument(
        "--unseen-prior",
        type=_unit_float,
        default=0.15,
        metavar="PU",
        help=(
            "Prior probability that the host galaxy is unseen in the catalog, P(U). "
            "Must be in [0, 1). Default: 0.15."
        ),
    )
    pri.add_argument(
        "--offset-prior",
        choices=VALID_OFFSET_PRIORS,
        default="exp",
        metavar="PRIOR",
        help=(
            "Galactocentric offset prior shape for PATH. "
            f"Choices: {VALID_OFFSET_PRIORS}. Default: exp."
        ),
    )
    pri.add_argument(
        "--prior-scale",
        type=_positive_float,
        default=0.5,
        metavar="SCALE",
        help=(
            "Scale parameter of the PATH offset prior "
            "(multiplicative scaling of galaxy half-light radius). Default: 0.5."
        ),
    )
    pri.add_argument(
        "--theta-max",
        type=_positive_float,
        default=6.0,
        metavar="TMAX",
        help=(
            "Maximum cutoff for the PATH offset prior, where θ/φ < theta_max. "
            "Default: 6.0."
        ),
    )

    # ---- PATH execution ----
    run = p.add_argument_group("PATH execution")
    run.add_argument(
        "--ncpu",
        type=_positive_int,
        default=4,
        metavar="N",
        help="Number of CPUs for parallel PATH execution (default: 4).",
    )
    run.add_argument(
        "--path-catalog",
        default=DEFAULT_PATH_CATALOG,
        metavar="FILENAME",
        help=(
            "Filename of the pre-queried galaxy catalog used by PATH. "
            "Looked up in $FRB_APATH/catalogs/. "
            f"Default: {DEFAULT_PATH_CATALOG}"
        ),
    )
    run.add_argument(
        "--no-multi",
        action="store_true",
        default=False,
        help="Disable multiprocessing (run serially). Useful for debugging.",
    )
    run.add_argument(
        "--debug",
        action="store_true",
        default=False,
        help="Run in debug mode (only processes the first 100 FRBs).",
    )
    run.add_argument(
        "--random-locs",
        type=_str2bool,
        nargs="?",
        const=True,
        default=False,
        metavar="BOOL",
        help=(
            "Place FRBs randomly on the sky (in the XMM-LSS HSC-SSP field) instead of "
            "within host galaxies. '--random-locs' alone or '--random-locs True' "
            "turns it on. Default: False."
        ),
    )

    # ---- Output ----
    out = p.add_argument_group("Output")
    out.add_argument(
        "--output-dir",
        default="./",
        metavar="DIR",
        help="Directory for all output files (default: current directory).",
    )
    out.add_argument(
        "--full-output",
        default=None,
        metavar="FILENAME",
        help=(
            "Parquet filename for the raw PATH results table (final_sims). "
            "If not set, a name is auto-generated from simulation parameters."
        ),
    )
    out.add_argument(
        "--digest-output",
        default=None,
        metavar="FILENAME",
        help=(
            "Parquet filename for the simulation digest. "
            "If not set, a name is auto-generated from simulation parameters."
        ),
    )
    out.add_argument(
        "--tag",
        default="sim",
        help=(
            "A tag for the output simulation name."
        ),
    )
    out.add_argument(
        "--save-full-output",
        type=_str2bool,
        nargs="?",
        const=True,
        default=True,
        metavar="BOOL",
        help=(
            "Whether to save the raw PATH results for every simulated FRB (can "
            "produce large files). Use '--save-full-output False' to skip. Default: True."
        ),
    )

    return p


# ---------------------------------------------------------------------------
# Custom type validators
# ---------------------------------------------------------------------------

def _positive_int(val: str) -> int:
    v = int(val)
    if v <= 0:
        raise argparse.ArgumentTypeError(f"{val!r} must be a positive integer.")
    return v


def _positive_float(val: str) -> float:
    v = float(val)
    if v <= 0.0:
        raise argparse.ArgumentTypeError(f"{val!r} must be a positive float.")
    return v


def _str2bool(val) -> bool:
    """Parse a command-line boolean ('True'/'False', 'yes'/'no', '1'/'0')."""
    if isinstance(val, bool):
        return val
    v = str(val).strip().lower()
    if v in ("true", "t", "yes", "y", "1"):
        return True
    if v in ("false", "f", "no", "n", "0"):
        return False
    raise argparse.ArgumentTypeError(f"{val!r} is not a boolean (use True or False).")


def _unit_float(val: str) -> float:
    v = float(val)
    if not (0.0 <= v <= 1.0):
        raise argparse.ArgumentTypeError(f"{val!r} must be between 0 and 1.")
    return v


# ---------------------------------------------------------------------------
# Auto-generated filename helpers
# ---------------------------------------------------------------------------

def _loc_tag(args: argparse.Namespace) -> str:
    """Short tag naming the (DM, localization) table and how it was sampled."""
    tag = f"locdm-{Path(args.locdm_catalog).stem}-{args.dm_sampling}"
    if args.dm_sampling == "kde":
        tag += f"k{args.dm_neighbors}"
    return tag


def _zdm_tag(zdm_nodes: str) -> str:
    """'.../CHIME_hoffmann26_zdm_nodes.npz' -> 'hoffmann26'."""
    return Path(zdm_nodes).stem.replace("CHIME_", "").replace("_zdm_nodes", "")


def _make_output_names(args: argparse.Namespace) -> tuple[str, str]:
    """Return (full_output_path, digest_output_path) derived from CLI args."""
    out_dir = Path(args.output_dir)
    loc_tag = _loc_tag(args)

    # Stem shared by both files:
    #   <loc>_<offset_dist>_<offset_prior>_<mag_prior>_pu<unseen>_<path_catalog_stem>_<nfrb>
    path_cat_stem = Path(args.path_catalog).stem
    stem = (
        f"{loc_tag}_{args.offset_dist}_{args.offset_prior}"
        f"_{args.mag_prior}_{path_cat_stem}_{args.n_frbs}"
    )
    # Only non-default z-DM options change the name (default names unchanged)
    if args.zdm_nodes:
        stem += f"_zdm-{_zdm_tag(args.zdm_nodes)}"
    if args.dm_jitter > 0:
        stem += f"_dmjit{args.dm_jitter:g}"

    full_fn    = args.full_output   or str(out_dir / f"full_path_results_{args.tag}_{stem}_seed{args.seed}.parquet")
    digest_fn  = args.digest_output or str(out_dir / f"digest_{args.tag}_{stem}_seed{args.seed}.parquet")
    return full_fn, digest_fn


# ---------------------------------------------------------------------------
# Mock catalog factory (used when real catalogs are unavailable)
# ---------------------------------------------------------------------------

def _make_mock_host_catalog(n: int = 5000, seed: int = 42) -> pd.DataFrame:
    """
    Create a minimal synthetic galaxy catalog suitable for testing.
    Columns match what assign_frbs_to_hosts() expects:
      ra, dec, mag, half_light, ID
    """
    rng = np.random.default_rng(seed)
    ra        = rng.uniform(150.0, 152.0, n)
    dec       = rng.uniform(2.0,   4.0,   n)
    mag       = np.clip(rng.beta(2, 5, n) * 8 + 18, 18.0, 26.0)
    half_light = np.clip(rng.lognormal(np.log(0.5), 0.5, n), 0.1, 3.0)
    return pd.DataFrame({
        "ra":         ra,
        "dec":        dec,
        "mag":        mag,
        "half_light": half_light,
        "ID":         np.arange(n, dtype=int),
    })


def _make_mock_path_catalog(n: int = 20000, seed: int = 99) -> pd.DataFrame:
    """
    Create a minimal synthetic catalog for the PATH step.
    Columns: ra, dec, mag, ang_size, ID
    """
    rng = np.random.default_rng(seed)
    ra       = rng.uniform(149.5, 152.5, n)
    dec      = rng.uniform(1.5,   4.5,   n)
    mag      = np.clip(rng.beta(2, 5, n) * 8 + 18, 14.0, 26.0)
    ang_size = np.clip(rng.lognormal(np.log(0.4), 0.6, n), 0.05, 5.0)
    return pd.DataFrame({
        "ra":       ra,
        "dec":      dec,
        "mag":      mag,
        "ang_size": ang_size,
        "ID":       np.arange(n, dtype=int),
    })


# ---------------------------------------------------------------------------
# Catalog loading
# ---------------------------------------------------------------------------

def _load_catalog(filename: str, kind: str) -> pd.DataFrame:
    """
    Try to load a catalog from $FRB_APATH/catalogs/<filename>.
    Falls back to an appropriate mock catalog when the file is absent.
    Prints a clear message either way.
    """
    frb_apath = os.environ.get("FRB_APATH")
    if frb_apath:
        path = Path(frb_apath) / "catalogs" / filename
        if path.exists():
            print(f"[catalog] Loading {kind} catalog from:\n  {path}")
            return pd.read_parquet(path)
        else:
            print(
                f"[catalog] WARNING: {kind} catalog not found at {path}.\n"
                f"          Falling back to a mock catalog for testing purposes."
            )
    else:
        print(
            f"[catalog] WARNING: $FRB_APATH is not set; cannot locate {kind} catalog.\n"
            f"          Falling back to a mock catalog for testing purposes."
        )

    if kind == "host":
        return _make_mock_host_catalog()
    else:  # path
        return _make_mock_path_catalog()


def _load_table(filename: str, kind: str) -> pd.DataFrame:
    """
    Load a localization/DM table (parquet or CSV). `filename` is used as given
    if it exists, otherwise looked up in $FRB_APATH/catalogs/. There is no
    mock fallback: a missing file raises FileNotFoundError.
    """
    path = Path(filename)
    if not path.exists():
        frb_apath = os.environ.get("FRB_APATH")
        if not frb_apath:
            raise FileNotFoundError(f"$FRB_APATH is not set; cannot locate {kind} table {filename}")
        path = Path(frb_apath) / "catalogs" / filename
    if not path.exists():
        raise FileNotFoundError(f"{kind} table not found at {filename} or {path}")
    print(f"[catalog] Loading {kind} table from:\n  {path}")
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_parquet(path)


def _load_locdm_table(filename: str) -> pd.DataFrame:
    """
    Load the real (DM, a, b, PA) table, rename native columns to the internal
    names (DM_ex, a_err, b_err, pa) and drop invalid rows exactly as
    localizations_from_errors does, so DMs and ellipses stay row-aligned.
    """
    tab = _load_table(filename, kind="localization/DM")
    tab = tab.rename(columns={k: v for k, v in LOCDM_COLUMN_MAP.items() if k in tab.columns})
    missing = [c for c in LOCDM_REQUIRED if c not in tab.columns]
    if missing:
        raise ValueError(
            f"Localization/DM table {filename} is missing columns {missing}; got "
            f"{list(tab.columns)}. Expected {list(LOCDM_COLUMN_MAP)} or {LOCDM_REQUIRED}."
        )
    for c in LOCDM_REQUIRED:
        tab[c] = pd.to_numeric(tab[c], errors="coerce")
    keep = (
        np.isfinite(tab[LOCDM_REQUIRED]).all(axis=1)
        & (tab["DM_ex"] > 0) & (tab["a_err"] > 0) & (tab["b_err"] > 0)
    )
    if (~keep).any():
        print(f"  Dropped {int((~keep).sum())}/{len(tab)} rows with invalid DM/a/b/PA.")
    tab = tab[keep].reset_index(drop=True)
    if len(tab) == 0:
        raise ValueError(f"No valid rows in localization/DM table {filename}")
    if tab["DM_ex"].duplicated().any():
        # Exact mode matches localizations back to rows by DM; duplicated DMs
        # would let a FRB pick up the ellipse of the other FRB with the same DM.
        print("  WARNING: duplicated DM_ex values in table; exact pairing is "
              "ambiguous for those rows.")
    print(
        f"  {len(tab)} real FRBs: DM_ex median {tab['DM_ex'].median():.0f} pc/cm3 "
        f"[{tab['DM_ex'].min():.0f}, {tab['DM_ex'].max():.0f}], "
        f"a median {tab['a_err'].median():.1f}\", b median {tab['b_err'].median():.2f}\""
    )
    return tab


def _generate_frbs_exact_pairs(locdm: pd.DataFrame, n_frbs: int, survey: str, seed=None,
                               zdm_nodes=None, dm_jitter=0.0) -> pd.DataFrame:
    """
    Same as generate_frbs(dm_catalog=...) except that DMs are NOT drawn from a
    KDE: whole rows of `locdm` are drawn with replacement and their DM_ex is
    used exactly. z | DM, M_r and m_r are drawn exactly as in generate_frbs
    (same RNG stream layout). zdm_nodes / dm_jitter: see generate_frbs.
    """
    import random
    from importlib.resources import files
    from frb.dm import prob_dmz
    import importlib
    gf = importlib.import_module("astropath.simulations.generate_frbs")  # package __init__ shadows the module name with the function

    if survey not in gf.SURVEY_GRIDS:
        raise ValueError(f"Unknown survey: {survey}")

    seed_seq = np.random.SeedSequence(seed)
    rng_dm, rng_z, rng_mr = (np.random.default_rng(s) for s in seed_seq.spawn(3))
    if seed is not None:
        random.seed(seed)

    if survey == "CHIME":
        grid_data = np.load(files("astropath.data") / "simulations" / "CHIME_progenitors_james23_case_bestfit.npz")
    else:
        grid_data = prob_dmz.grab_repo_grid(gf.SURVEY_GRIDS[survey])
    zvals, dmvals, pzdm = grid_data["z"], grid_data["DM"], grid_data["pzdm"]

    print("Sampling (DM, localization) rows with replacement")
    rows = rng_dm.integers(0, len(locdm), size=n_frbs)
    dm_samples = locdm["DM_ex"].values[rows]
    n_used = len(np.unique(rows))
    print(f"  {n_used}/{len(locdm)} real FRBs used; mean reuse {n_frbs / n_used:.0f}x per FRB")

    print("Sampling redshifts")
    dm_for_z = dm_samples
    if dm_jitter > 0:
        dm_for_z = gf.jitter_dm_for_z(dm_samples, dm_jitter, seed_seq)
        print(f"  z drawn given DM + N(0, {dm_jitter}) (clipped at 1 pc/cm3)")
    if zdm_nodes is not None:
        print(f"  z | DM from node grid {zdm_nodes}")
        zs = gf.sample_redshifts_from_nodes(dm_for_z, zdm_nodes, rng=rng_z)
    else:
        zs = gf.sample_redshifts_from_grid(dm_for_z, pzdm, zvals, dmvals, rng=rng_z)
    print("Sampling host galaxy absolute magnitudes")
    Mr_samples = gf.sample_host_Mr(n_frbs, rng=rng_mr)
    mr_samples = gf.calculate_apparent_mag(Mr_samples, zs, cosmo=gf.DEFAULT_COSMO)

    out = pd.DataFrame({"DMeg": dm_samples, "z": zs, "M_r": Mr_samples, "m_r": mr_samples})
    if dm_jitter > 0:
        out["DMeg_zsample"] = dm_for_z
    return out


# ---------------------------------------------------------------------------
# Main simulation driver
# ---------------------------------------------------------------------------

def run_simulation(args: argparse.Namespace) -> None:
    # Lazy imports — keep them here so the module-level CLI is fast
    from astropath.simulations.generate_frbs  import generate_frbs
    from astropath.simulations.assign_host    import assign_frbs_to_hosts, assign_frbs_random_box, localizations_from_errors
    from astropath.simulations               import run_path
    from astropath.simulations               import utils as sim_utils

    t0 = time.perf_counter()
    print("=" * 60)
    print("PATH SIMULATION")
    print("=" * 60)
    _print_config(args)

    # ------------------------------------------------------------------
    # Step 1 – Generate FRB population
    # ------------------------------------------------------------------
    print("\n[step 1] Generating FRB population ...")
    print('Reading catalog: {}'.format(args.locdm_catalog))
    locdm_catalog = _load_locdm_table(args.locdm_catalog)

    if args.dm_sampling == "exact":
        frbs = _generate_frbs_exact_pairs(
            locdm   = locdm_catalog,
            n_frbs  = args.n_frbs,
            survey  = args.survey,
            seed    = args.seed,
            zdm_nodes = args.zdm_nodes,
            dm_jitter = args.dm_jitter,
        )
    else:
        frbs = generate_frbs(
            n_frbs     = args.n_frbs,
            survey     = args.survey,
            dm_catalog = locdm_catalog['DM_ex'].values,
            seed       = args.seed,
            zdm_nodes  = args.zdm_nodes,
            dm_jitter  = args.dm_jitter,
        )
    print(f"  Generated {len(frbs)} FRBs.")

    # ------------------------------------------------------------------
    # Step 2 – Load host-galaxy catalog and assign FRBs to hosts
    # ------------------------------------------------------------------
    print("\n[step 2] Loading host-galaxy catalog ...")
    host_catalog = _load_catalog(args.host_catalog, kind="host")
    print(f"  {len(host_catalog):,} galaxies loaded.")

    # (N, 4) array of (DM, a, b, PA), one row per real FRB
    localizations = localizations_from_errors(
        locdm_catalog['a_err'].values,
        locdm_catalog['b_err'].values,
        pa = locdm_catalog['pa'].values,
        dm = locdm_catalog['DM_ex'].values,
    )
    # exact: every simulated DM IS a real DM, so the single nearest real FRB in
    # DM is the row the DM was drawn from -> its own ellipse (exact pairing).
    # kde: draw from the dm_neighbors nearest real FRBs in log DM.
    dm_neighbors = 1 if args.dm_sampling == "exact" else args.dm_neighbors

    if args.random_locs:
        print("\n[step 2] Assigning FRBs to random sky locations ...")
        assignments  = assign_frbs_random_box(
            frb_df          = frbs,
            galaxy_catalog  = host_catalog.iloc[:0],
            localization    = localizations,
            offset_function = args.offset_dist,
            scale           = args.offset_scale,
            dm_neighbors    = dm_neighbors,
            seed            = args.seed,
            include_boxes=[((33.575+0.5, 37.795-0.5), (-6.103+0.5, -3.191-0.5))],   # XMM-LSS HSC-SSP field
            debug=True,
        )
    else:
        print("\n[step 2] Assigning FRBs to host galaxies ...")
        assignments  = assign_frbs_to_hosts(
            frb_df          = frbs,
            galaxy_catalog  = host_catalog,
            localization    = localizations,
            offset_function = args.offset_dist,
            scale           = args.offset_scale,
            dm_neighbors    = dm_neighbors,
            seed            = args.seed,
        )
    print(f"  Successfully assigned {len(assignments)} FRBs.")

    # ------------------------------------------------------------------
    # Step 3 – Load PATH galaxy catalog and run PATH
    # ------------------------------------------------------------------
    print("\n[step 3] Loading PATH galaxy catalog ...")
    path_catalog = _load_catalog(args.path_catalog, kind="path")
    print(f"  {len(path_catalog):,} galaxies loaded.")

    # Allowing input magnitude distribution to use as prior
    if args.mag_prior == "user":
        print("\n[step 3a] Setting up P(m_r) prior")
        assert multiprocessing.get_start_method() == "fork", \
            "USR_raw_prior_Oi will not reach worker processes under this start method"
        
        # p_host(m): host apparent-magnitude PDF over ALL FRBs, seen and unseen
        _m = frbs['m_r'].values
        _m = _m[np.isfinite(_m)]
        _kde  = gaussian_kde(_m, bw_method=0.15)
        _grid = np.linspace(5., 35., 3000)
        _pdf  = np.clip(_kde(_grid), 0., None)
        _pdf /= np.trapezoid(_pdf, _grid)          # np.trapz on older numpy
        
        def _p_host(mag):
            return np.interp(np.asarray(mag, float), _grid, _pdf,
                           left=1e-12, right=1e-12).clip(1e-12)
        
        # --- RUN 2 only: own fit to Driver+16 Table 3 differential counts ---
        _MY_DRIVER_SPL = UnivariateSpline._from_tck((
            np.array([10., 10., 10., 10., 30., 30., 30., 30.]),
            np.array([-2.24409004, 1.72855560, 5.13784270, 5.97024269,
                    0., 0., 0., 0.]), 3))
        
        def _rho_mine(mag):
            m = np.clip(np.asarray(mag, float), 10., 30.)
            return 10**_MY_DRIVER_SPL(m) / 3600.**2     # sq deg -> sq arcsec
        assert abs(_rho_mine(20.) / 8.4735e-05 - 1.) < 0.01, "rho has wrong units"
        # -------------------------------------------------------------------

        # print("PATH Default Galaxy Counts")
        print("Custom Driver+16-fit Galaxy Counts")
        def _usr_prior(mag, ang_size, rho_m):
            # RUN 1: use PATH's rho, which arrives as rho_m
            # return _p_host(mag) / np.clip(rho_m, 1e-30, None)
            # RUN 2: comment out the line above, uncomment the line below
            return _p_host(mag) / np.clip(_rho_mine(mag), 1e-30, None)
        
        pathpriors.USR_raw_prior_Oi = _usr_prior
        print(f"  Registered p_host prior from {_m.size} FRB magnitudes")
    
    prior_dict = {
        "P_O_method": args.mag_prior,
        "PU":         args.unseen_prior,
        "theta_PDF":  args.offset_prior,
        "scale":      args.prior_scale,
        "theta_max":  args.theta_max,
    }
    print("\n[step 4] Running PATH ...")
    print(f"  Priors: {prior_dict}")

    final_sims = run_path.full(
        frbs     = assignments,
        catalog  = path_catalog,
        prior_dict = prior_dict,
        multi    = not args.no_multi,
        ncpu     = args.ncpu,
        debug    = args.debug,
    )

    # ------------------------------------------------------------------
    # Step 4 – Save raw PATH results
    # ------------------------------------------------------------------
    full_fn, digest_fn = _make_output_names(args)
    Path(full_fn).parent.mkdir(parents=True, exist_ok=True)

    if args.save_full_output:
        print(f"\n[step 4] Saving raw PATH results to:\n  {full_fn}")
        final_sims.to_parquet(full_fn, index=False)

    # ------------------------------------------------------------------
    # Step 5 – Build and save digest
    # ------------------------------------------------------------------
    print("\n[step 5] Building simulation digest ...")
    digest = sim_utils.build_digest(
        raw_sim_results  = final_sims,
        frbs             = frbs,
        hosts            = assignments,
        combined_catalog = host_catalog,
    )
    # Record non-default z-DM options (default runs keep the usual columns)
    if args.zdm_nodes:
        digest["zdm_grid"] = _zdm_tag(args.zdm_nodes)
    if args.dm_jitter > 0:
        digest["dm_jitter"] = args.dm_jitter

    print(f"\n[step 5] Saving digest to:\n  {digest_fn}")
    Path(digest_fn).parent.mkdir(parents=True, exist_ok=True)
    digest.to_parquet(digest_fn, index=False)

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 60)
    print("SIMULATION COMPLETE")
    print(f"  Total time       : {elapsed/60:.1f} min ({elapsed:.0f} s)")
    print(f"  FRBs simulated   : {len(digest)}")
    if "correct_association" in digest.columns:
        P_Ox_thresh = 0.9
        correct_mask = digest['correct_association'] & (digest['P_Ox'] > P_Ox_thresh)
        incorrect_mask = ~digest['correct_association'] & (digest['P_Ox'] > P_Ox_thresh)
        nonassociation_mask = digest['P_Ox'] < P_Ox_thresh
        print(f"\nOverall Performance Metrics: {len(digest)} Simulated Scenarios, (P(O|x) > {P_Ox_thresh:.2f})")
        print(f"  Correct Associations:   {len(digest[correct_mask])} ({100*len(digest[correct_mask])/len(digest):.2f}%)")
        print(f"  Incorrect Associations:   {len(digest[incorrect_mask])} ({100*len(digest[incorrect_mask])/len(digest):.2f}%)")
        print(f"  Non-Associations:   {len(digest[nonassociation_mask])} ({100*len(digest[nonassociation_mask])/len(digest):.2f}%)")
    print(f"  Raw results      : {full_fn}")
    print(f"  Digest           : {digest_fn}")
    print("=" * 60)


# ---------------------------------------------------------------------------
# Pretty-print helpers
# ---------------------------------------------------------------------------

def _print_config(args: argparse.Namespace) -> None:
    print(f"  Survey           : {args.survey}")
    print(f"  N FRBs           : {args.n_frbs}")
    print(f"  Seed             : {args.seed}")
    print(f"  z-DM grid        : {args.zdm_nodes or 'built-in James+23 cells'}")
    if args.dm_jitter > 0:
        print(f"  DM jitter for z  : {args.dm_jitter} pc/cm3")
    print(f"  Random?          : {args.random_locs}")
    print(f"  Host catalog     : {args.host_catalog}")
    print(f"  PATH catalog     : {args.path_catalog}")
    print(f"  Loc/DM catalog   : {args.locdm_catalog}")
    print(f"  DM sampling      : {args.dm_sampling}"
          + (f"  (dm_neighbors={args.dm_neighbors})" if args.dm_sampling == "kde" else "  (exact real pairings)"))
    print(f"  Offset dist.     : {args.offset_dist}  (scale={args.offset_scale})")
    print(f"  Magnitude prior  : {args.mag_prior}")
    print(f"  Unseen prior P(U): {args.unseen_prior}")
    print(f"  Offset prior     : {args.offset_prior}  (scale={args.prior_scale}, θ_max={args.theta_max})")
    print(f"  ncpu             : {args.ncpu}")
    print(f"  Output dir       : {args.output_dir}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(argv=None):
    parser = build_parser()
    args   = parser.parse_args(argv)
    if not os.environ.get("FRB_APATH"):
        parser.error("FRB_APATH is not set. Set it to your base simulation directory, "
                     "the one containing the 'catalogs' subdirectory, e.g.\n"
                     "  export FRB_APATH=/path/to/simulation/base/dir/")

    # Ensure output directory exists
    Path(args.output_dir).mkdir(parents=True, exist_ok=True)

    run_simulation(args)


if __name__ == "__main__":
    main()
