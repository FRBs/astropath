"""
Module for generating simulated FRB populations with properties (DM, z, Mr, mr)
for different surveys (CHIME, DSA, ASKAP).

This module samples from survey-specific P(DM,z) grids and host galaxy
magnitude distributions to generate realistic FRB populations.
"""

import numpy as np
import pandas
from importlib.resources import files
from scipy.interpolate import interp1d
from scipy.integrate import cumulative_trapezoid
from scipy import stats
import random

from astropy import units
from astropy.cosmology.realizations import Planck18

from frb.dm import prob_dmz

import warnings

# Survey-specific telescope grid mappings
# Maps survey name to the grid filename used in frb.dm.prob_dmz
SURVEY_GRIDS = {
    'CHIME': 'CHIME_pzdm.npz',
    'DSA': 'DSA_pzdm.npz',
    'ASKAP': 'CRAFT_class_I_and_II_pzdm.npz',
    'CRAFT': 'CRAFT_class_I_and_II_pzdm.npz',
    'CRAFT_ICS_1300': 'CRAFT_ICS_1300_pzdm.npz',
    'CRAFT_ICS_892': 'CRAFT_ICS_892_pzdm.npz',
    'CRAFT_ICS_1632': 'CRAFT_ICS_1632_pzdm.npz',
    'Parkes': 'parkes_mb_class_I_and_II_pzdm.npz',
    'FAST': 'FAST_pzdm.npz',
}

# Default cosmology for distance modulus calculations
DEFAULT_COSMO = Planck18


def _build_cumulative_interpolator(values, pdf):
    """
    Build a cumulative distribution interpolator for inverse transform sampling.

    Args:
        values (np.ndarray): Array of values (e.g., DM or Mr)
        pdf (np.ndarray): Probability density values at each point

    Returns:
        scipy.interpolate.interp1d: Interpolator mapping uniform [0,1] -> values
    """
    cum = cumulative_trapezoid(pdf, values, initial=0.)   # uses actual dx
    cum /= cum[-1]
    return interp1d(cum, values, bounds_error=False, fill_value=(values[0], values[-1]))


def kde_dm(data, c=60., npts=1400, dm_max=5000.):
    """KDE for DM_EG via y = log10(DM + c). Returns (DM_axis, pdf_in_DM)."""
    y = np.log10(data + c)
    kernel = stats.gaussian_kde(y)
    x = np.concatenate([np.linspace(0., 50., 200, endpoint=False),
                        np.geomspace(50., dm_max, npts)])
    pdf = kernel(np.log10(x + c)) / ((x + c) * np.log(10))   # Jacobian
    return x, pdf


def sample_dm_from_catalog(dm_values, n_samples,
                           n_kde_points=2000, seed=None, rng=None):
    """
    Sample DM values from a KDE fit to observed catalog DMs.

    The KDE is built in log10(DM + 60) space and evaluated from 0 to
    5000 pc/cm^3 (see `kde_dm`).

    Args:
        dm_values (np.ndarray): Observed DM values from a catalog
        n_samples (int): Number of samples to generate
        n_kde_points (int): Number of geometric KDE evaluation points above 50 pc/cm^3
        seed (int, optional): Random seed for reproducibility (ignored if `rng` is given)
        rng (np.random.Generator, optional): Random generator to use

    Returns:
        np.ndarray: Sampled DM values
    """
    if rng is None:
        rng = np.random.default_rng(seed)

    # Build KDE from observed DMs
    dm_grid, dm_pdf = kde_dm(dm_values, c=60., npts=n_kde_points)

    # Build interpolator and sample
    f_dm = _build_cumulative_interpolator(dm_grid, dm_pdf)
    return f_dm(rng.uniform(size=n_samples))


def _cell_edges(centres):
    """
    Convert cell-centre coordinates to the n+1 cell edges.

    Handles non-uniform grids by placing interior edges at the midpoints and
    reflecting the first and last half-widths.

    Args:
        centres (np.ndarray): Monotonically increasing cell centres, length n.

    Returns:
        np.ndarray: Edges, length n+1.
    """
    c = np.asarray(centres, dtype=float)
    if c.ndim != 1 or c.size < 2:
        raise ValueError(f"centres must be 1-D with >=2 entries, got shape {c.shape}")
    if np.any(np.diff(c) <= 0):
        raise ValueError("centres must be strictly increasing")
    mid = 0.5 * (c[1:] + c[:-1])
    return np.concatenate([[c[0] - (mid[0] - c[0])], mid, [c[-1] + (c[-1] - mid[-1])]])


def build_z_cdf(pzdm, zvals, z_floor=0.0):
    """
    Build the per-DM cumulative distribution of z, evaluated at CELL EDGES.

    Args:
        pzdm (np.ndarray): Probability mass grid, shape (n_z, n_DM). Does not
            need to be normalized; each column is normalized independently.
        zvals (np.ndarray): Redshift cell centres, length n_z.
        z_floor (float): Lower bound clamped onto the first edge. The CHIME grid
            starts at z = 0.01 with dz = 0.01, so the first edge is 0.005; set
            `z_floor=0.01` if you would rather not sample below the grid's
            stated minimum. Default 0.0 (no clamping beyond non-negativity).

    Returns:
        tuple:
            - z_edges (np.ndarray): length n_z + 1
            - cdf (np.ndarray): shape (n_z + 1, n_DM), cdf[0, :] = 0,
              cdf[-1, :] = 1 for usable columns
            - empty (np.ndarray): bool mask, True for DM columns carrying no
              probability at all
    """
    pzdm = np.asarray(pzdm, dtype=float)
    zvals = np.asarray(zvals, dtype=float)
    if pzdm.ndim != 2:
        raise ValueError(f"pzdm must be 2-D (n_z, n_DM), got shape {pzdm.shape}")
    if pzdm.shape[0] != zvals.size:
        raise ValueError(
            f"pzdm has {pzdm.shape[0]} z rows but zvals has {zvals.size} entries. "
            "The grid may be transposed."
        )
    if np.any(pzdm < 0):
        raise ValueError("pzdm contains negative values")

    z_edges = _cell_edges(zvals)
    z_edges[0] = max(z_edges[0], z_floor, 0.0)

    # pzdm is MASS per cell -> cumsum gives the CDF at the right edge of each
    # cell. Prepending a zero gives the CDF at the left edge of the first cell,
    # so cdf and z_edges line up index for index.
    cdf = np.vstack([np.zeros((1, pzdm.shape[1])), np.cumsum(pzdm, axis=0)])

    total = cdf[-1, :].copy()
    empty = total <= 0
    total[empty] = 1.0                      # avoid divide-by-zero; masked below
    cdf /= total[None, :]

    if empty.any():
        warnings.warn(
            f"{empty.sum()} of {pzdm.shape[1]} DM columns carry no probability; "
            "draws against them return NaN.",
            stacklevel=2,
        )
    return z_edges, cdf, empty


def sample_redshifts_from_grid(dm_samples, pzdm, zvals, dmvals,
                               z_floor=0.0, rng=None, seed=None):
    """
    Sample one redshift per DM by inverting P(z | DM).

    Each DM is assigned to the grid cell that CONTAINS it, then z is drawn by
    inverse-CDF with linear interpolation across the containing z cell (i.e. a
    uniform density within the cell), so the result is continuous rather than
    snapped to grid points.

    Args:
        dm_samples (array): Extragalactic DM per FRB.
        pzdm (np.ndarray): Probability mass grid, shape (n_z, n_DM).
        zvals (np.ndarray): Redshift cell centres.
        dmvals (np.ndarray): DM cell centres.
        z_floor (float): See `build_z_cdf`.
        rng (np.random.Generator, optional): Preferred over `seed`.
        seed (int, optional): Used only if `rng` is None. Note this seeds a
            local Generator and does NOT touch the global numpy state, unlike
            the original `np.random.seed`.

    Returns:
        np.ndarray: Sampled redshifts, same length as `dm_samples`. Entries are
        NaN where the corresponding DM column carries no probability.

    Example:
        >>> d = np.load('CHIME_pzdm.npz')
        >>> z = sample_redshifts_from_grid(dm_cat, d['pzdm'], d['z'], d['DM'],
        ...                                seed=42)
    """
    if rng is None:
        rng = np.random.default_rng(seed)

    dm_samples = np.asarray(dm_samples, dtype=float)
    dmvals = np.asarray(dmvals, dtype=float)
    if pzdm.shape[1] != dmvals.size:
        raise ValueError(
            f"pzdm has {pzdm.shape[1]} DM columns but dmvals has {dmvals.size} entries."
        )
    if not np.all(np.isfinite(dm_samples)):
        raise ValueError("dm_samples contains non-finite values")

    z_edges, cdf, empty = build_z_cdf(pzdm, zvals, z_floor=z_floor)

    # Containing DM cell (identical to nearest-centre on a uniform grid, but
    # correct on a non-uniform one). Values outside the grid clamp to the ends.
    dm_edges = _cell_edges(dmvals)
    col = np.clip(np.searchsorted(dm_edges, dm_samples, side='right') - 1,
                  0, dmvals.size - 1)

    n_out = int(np.sum((dm_samples < dm_edges[0]) | (dm_samples > dm_edges[-1])))
    if n_out:
        warnings.warn(
            f"{n_out} DM values fall outside the grid range "
            f"[{dm_edges[0]:.1f}, {dm_edges[-1]:.1f}]; clamped to the edge columns.",
            stacklevel=2,
        )

    u = rng.uniform(size=dm_samples.size)
    out = np.full(dm_samples.size, np.nan)

    # Vectorize within each distinct DM column: the number of distinct columns
    # is at most n_DM regardless of how many FRBs are drawn.
    for j in np.unique(col):
        if empty[j]:
            continue
        sel = np.flatnonzero(col == j)
        c = cdf[:, j]
        i = np.clip(np.searchsorted(c, u[sel], side='right') - 1, 0, c.size - 2)
        width = c[i + 1] - c[i]
        # width == 0 only inside a flat stretch, which searchsorted cannot land
        # on with side='right'; guard anyway.
        frac = np.where(width > 0, (u[sel] - c[i]) / np.where(width > 0, width, 1.0), 0.0)
        out[sel] = z_edges[i] + frac * (z_edges[i + 1] - z_edges[i])

    return out


# ---------------------------------------------------------------------------
# z-DM node grids (density tabulated at zdm's evaluation points, z <= 3,
# DM_EG <= 5000), built by zdm_node_grid.build_node_grid. Optional: used only
# when a node-grid file is passed via `zdm_nodes`.
# ---------------------------------------------------------------------------
def load_node_grid(fn, which='progenitors'):
    """Return (z_nodes, dm_nodes, density) with density shape (n_z, n_dm).

    which: 'progenitors' (singles + reps), 'singles' or 'reps'.
    """
    d = np.load(fn)
    if which == 'progenitors':
        dens = d['singles'] + d['reps']
    elif which in ('singles', 'reps'):
        dens = d[which]
    else:
        raise ValueError(which)
    return d['z_nodes'], d['dm_nodes'], dens


def _node_column_cdfs(z, dens):
    """Trapezoid CDF along z for every DM column: (n_z, n_dm), plus column totals."""
    seg = 0.5 * (dens[1:] + dens[:-1]) * np.diff(z)[:, None]
    cdf = np.vstack([np.zeros((1, dens.shape[1])), np.cumsum(seg, axis=0)])
    return cdf, cdf[-1].copy()


def sample_z_given_dm_nodes(dm_samples, z, dm_nodes, dens, rng=None, seed=None):
    """Draw one redshift per DM from the bilinear node-grid density p(z | DM).

    Linear in DM = mixture of the two neighbouring DM columns (weights
    (1-t) N_k and t N_{k+1}); within a column z is drawn from the
    piecewise-linear density by exact inversion. DMs outside the node range
    are clamped to the end columns. Columns with no probability give NaN.
    """
    if rng is None:
        rng = np.random.default_rng(seed)
    dm = np.asarray(dm_samples, dtype=float)
    cdf, tot = _node_column_cdfs(z, dens)

    k = np.clip(np.searchsorted(dm_nodes, dm, side='right') - 1, 0, dm_nodes.size - 2)
    t = np.clip((dm - dm_nodes[k]) / (dm_nodes[k + 1] - dm_nodes[k]), 0., 1.)
    w_lo, w_hi = (1 - t) * tot[k], t * tot[k + 1]
    pick_hi = rng.uniform(size=dm.size) * (w_lo + w_hi) < w_hi
    col = np.where(pick_hi, k + 1, k)

    u = rng.uniform(size=dm.size)
    out = np.full(dm.size, np.nan)
    dz = np.diff(z)
    for j in np.unique(col):
        if tot[j] <= 0:
            continue
        sel = np.flatnonzero(col == j)
        c = cdf[:, j]
        target = u[sel] * tot[j]
        i = np.clip(np.searchsorted(c, target, side='right') - 1, 0, z.size - 2)
        f0, f1 = dens[i, j], dens[i + 1, j]
        slope = (f1 - f0) / dz[i]
        rem = target - c[i]
        # solve f0 x + slope x^2 / 2 = rem for x in [0, dz] (stable form)
        disc = np.sqrt(np.maximum(f0 * f0 + 2 * slope * rem, 0.))
        denom = f0 + disc
        x = np.where(denom > 0, 2 * rem / np.where(denom > 0, denom, 1.), 0.)
        out[sel] = z[i] + np.clip(x, 0., dz[i])
    return out


def sample_redshifts_from_nodes(dm_samples, zdm_nodes, rng=None):
    """Load the node grid at path `zdm_nodes` and draw z | DM for each DM."""
    zn, dmn, dens = load_node_grid(zdm_nodes)
    zs = sample_z_given_dm_nodes(dm_samples, zn, dmn, dens, rng=rng)
    if np.isnan(zs).any():
        raise RuntimeError(f"node grid {zdm_nodes} returned NaN redshifts")
    return zs


def jitter_dm_for_z(dm_samples, dm_jitter, seed_seq, dm_floor=1.0):
    """DMs used for z | DM when testing sensitivity to the DM_MW estimate.

    Adds N(0, dm_jitter) to each DM (clipped at `dm_floor`), so z is drawn
    from p(z | DM_true) with DM_true = DM_obs + noise. The noise comes from a
    fresh child of `seed_seq`, so the DM, z and M_r streams are the same as
    in an un-jittered run with the same seed.
    """
    rng_jit = np.random.default_rng(seed_seq.spawn(1)[0])
    dm = np.asarray(dm_samples, dtype=float)
    return np.clip(dm + rng_jit.normal(0., dm_jitter, size=dm.size), dm_floor, None)


def sample_host_Mr(n_samples, Mr_pdf=None,
                   Mr_range=(-26., -13.), n_kde_points=1000, rng=None, seed=None):
    """
    Sample host galaxy absolute r-band magnitudes.

    Uses the provided (Mr, PDF) distribution if given. Otherwise fits a
    Gaussian KDE (bandwidth 0.3) to the absolute magnitudes of the published
    FRB host sample in data/simulations/published_frb_hosts_100726.csv
    (Dong+26), computed from their r-band magnitudes and redshifts with
    Planck18 luminosity distances.

    Args:
        n_samples (int): Number of samples to generate
        Mr_pdf (tuple, optional): (Mr_array, pdf_array) pre-computed distribution
        Mr_range (tuple): (min, max) Mr range for KDE evaluation
        n_kde_points (int): Number of points for KDE evaluation
        rng (np.random.Generator, optional): Random generator to use
        seed (int, optional): Random seed for reproducibility (ignored if `rng` is given)

    Returns:
        np.ndarray: Sampled absolute magnitude values
    """
    if rng is None:
        rng = np.random.default_rng(seed)

    if Mr_pdf is not None:
        # Use provided PDF
        Mr_grid, pdf = Mr_pdf
    else:
        print("Building a KDE of published FRB host absolute magnitudes")
        # Load up Lz values
        # Old file of 44 hosts from Alexa Gordon, complete up to Shannon+24
        # print("Using Gordon host sample")
        # host_file = files('astropath.data') / 'frb_surveys' / 'Lz_host_data.csv'
        # New file of 111 hosts from Vic Dong
        print("Using Dong+26 host sample")
        host_file = files('astropath.data') / 'simulations' / 'published_frb_hosts_100726.csv'
        df = pandas.read_csv(host_file)
        # Scale mrs with z's to find distribution of Mrs
        mrs = np.array(df['r-band'])
        zs_mrs = np.array(df['redshift'])

        # Get luminosity distance
        ds = Planck18.luminosity_distance(zs_mrs).to(units.parsec).value

        # Calculate absolute magnitudes
        Mr_values = mrs - 5. * np.log10(ds) + 5
        Mr_values = Mr_values[np.isfinite(Mr_values)]

        # Build KDE from observed values
        kernel = stats.gaussian_kde(Mr_values, bw_method=0.3)
        Mr_grid = np.linspace(Mr_range[0], Mr_range[1], n_kde_points)
        pdf = kernel(Mr_grid)

    # Build interpolator and sample
    f_Mr = _build_cumulative_interpolator(Mr_grid, pdf)
    return f_Mr(rng.uniform(size=n_samples))


def calculate_apparent_mag(Mr, z, cosmo=None):
    """
    Calculate apparent magnitude from absolute magnitude and redshift.

    Args:
        Mr (np.ndarray): Absolute r-band magnitudes
        z (np.ndarray): Redshifts
        cosmo (astropy.cosmology, optional): Cosmology for distance modulus

    Returns:
        np.ndarray: Apparent r-band magnitudes
    """
    if cosmo is None:
        cosmo = DEFAULT_COSMO

    dist_mod = cosmo.distmod(z).value
    return dist_mod + Mr


def generate_frbs(n_frbs, survey, dm_catalog=None, 
    cosmo=None, seed=None, zdm_nodes=None, dm_jitter=0.0):
    """
    Generate a population of simulated FRBs with DM, z, Mr, and mr.

    This function generates FRBs by:
    1. Sampling DM from a KDE fit to observed catalog DMs (if provided)
       or jointly with z directly from the P(DM,z) grid
    2. Sampling redshifts from the survey-specific P(z|DM) grid (when DMs
       come from the catalog)
    3. Sampling host galaxy absolute magnitudes from the published FRB host
       distribution (see `sample_host_Mr`)
    4. Computing apparent magnitudes from z and Mr

    For 'CHIME' the P(DM,z) grid is the James+23 best-fit grid in
    data/simulations/CHIME_progenitors_james23_case_bestfit.npz; for the other
    surveys it is taken from the frb package (frb.dm.prob_dmz).

    Args:
        n_frbs (int): Number of FRBs to generate
        survey (str): Survey name; one of the keys of SURVEY_GRIDS
        dm_catalog (np.ndarray, optional): Observed extragalactic DM values.
            If None, samples DM and z jointly from the P(DM,z) grid.
        cosmo (astropy.cosmology, optional): Cosmology for the distance
            modulus. Defaults to Planck18.
        seed (int, optional): Random seed for reproducibility
        zdm_nodes (str, optional): Path to a z-DM node grid npz (from
            zdm_node_grid.build_node_grid). If given, z | DM is drawn from it
            instead of the built-in grid. Requires dm_catalog.
        dm_jitter (float, optional): If > 0, z is drawn given DM + N(0,
            dm_jitter) (clipped at 1 pc/cm^3) instead of the sampled DM, to
            test sensitivity to the DM_MW estimate. The returned 'DMeg' is the
            unjittered DM; the jittered one is in 'DMeg_zsample'. Requires
            dm_catalog. Default 0 (off).

    Returns:
        pandas.DataFrame: DataFrame with columns:
            - 'DMeg': Extragalactic dispersion measure (pc/cm^3)
            - 'z': Redshift
            - 'M_r': Host galaxy absolute r-band magnitude
            - 'm_r': Host galaxy apparent r-band magnitude

    Raises:
        ValueError: If survey is not recognized

    Example:
        >>> df = generate_frbs(1000, 'CHIME')
        >>> print(df.head())
    """

    if survey not in SURVEY_GRIDS:
        raise ValueError(f"Unknown survey: {survey}. "
                        f"Available surveys: {list(SURVEY_GRIDS.keys())}")

    if (zdm_nodes is not None or dm_jitter > 0) and dm_catalog is None:
        raise ValueError("zdm_nodes and dm_jitter require dm_catalog (joint DM,z "
                         "sampling from the grid is not supported with them)")

    if cosmo is None:
        cosmo = DEFAULT_COSMO

    # Set master seed if provided
    seed_seq = np.random.SeedSequence(seed)
    rng_dm, rng_z, rng_mr = (np.random.default_rng(s) for s in seed_seq.spawn(3))
    if seed is not None:
        random.seed(seed)

    # Load the survey-specific P(z,DM) grid
    if survey == 'CHIME':
        pzdm_james23_fn = files('astropath.data') / 'simulations' / 'CHIME_progenitors_james23_case_bestfit.npz'
        grid_data = np.load(pzdm_james23_fn)
    else:
        grid_data = prob_dmz.grab_repo_grid(SURVEY_GRIDS[survey])
    zvals = grid_data['z']
    dmvals = grid_data['DM']
    pzdm = grid_data['pzdm']

    # Step 1: Sample DM values
    print("Sampling DM values")
    if dm_catalog is not None:
        # Sample from KDE of observed DMs
        dm_samples = sample_dm_from_catalog(
            dm_catalog, n_frbs,
            rng=rng_dm,
        )
    else:
        # Sample directly from the P(DM,z) grid 
        grid_dict = {'pzdm': pzdm, 'z': zvals, 'DM': dmvals}
        df_temp = gen_random_FRBs(grid_dict, n_frbs, rng=rng_dm)#, seed=seed)
        dm_samples = df_temp['DM'].values

    # Step 2: Sample redshifts given DMs
    print("Sampling redshifts")
    if dm_catalog is not None:
        # Need to sample z from P(z|DM) for each DM
        dm_for_z = dm_samples
        if dm_jitter > 0:
            dm_for_z = jitter_dm_for_z(dm_samples, dm_jitter, seed_seq)
        if zdm_nodes is not None:
            zs = sample_redshifts_from_nodes(dm_for_z, zdm_nodes, rng=rng_z)
        else:
            zs = sample_redshifts_from_grid(dm_for_z, pzdm, zvals, dmvals, rng=rng_z)#, seed=seed)
    else:
        # Already sampled z along with DM
        zs = df_temp['z'].values

    # Step 3: Sample host galaxy absolute magnitudes
    # Load the Mr PDF from frb package
    print("Sampling host galaxy absolute magnitudes")
    #Mr_grid, Mr_pdf_vals = hosts_mod.load_Mr_pdf()
    Mr_samples = sample_host_Mr(
        n_frbs,
        rng=rng_mr,
        #Mr_pdf=(Mr_grid, Mr_pdf_vals),
        #seed=seed
    )

    # Step 4: Calculate apparent magnitudes
    mr_samples = calculate_apparent_mag(Mr_samples, zs, cosmo=cosmo)

    # Build output DataFrame
    df_frbs = pandas.DataFrame({
        'DMeg': dm_samples,
        'z': zs,
        'M_r': Mr_samples,
        'm_r': mr_samples
    })
    if dm_catalog is not None and dm_jitter > 0:
        df_frbs['DMeg_zsample'] = dm_for_z

    return df_frbs

def gen_random_FRBs(grid:dict, nFRBs:int, seed:int=None, rng=None):
    """
    Generate random Fast Radio Bursts (FRBs) based on a given probability grid.

    Parameters:
    -----------
    grid : dict
        A dictionary containing the probability grid with keys 'pzdm', 'z', and 'DM'.
        - 'pzdm' : 2D array-like, probability distribution over redshift (z) and dispersion measure (DM).
        - 'z' : 1D array-like, redshift values.
        - 'DM' : 1D array-like, dispersion measure values.
    nFRBs : int
        The number of random FRBs to generate.
    seed : int, optional
        Seed for the random number generator to ensure reproducibility. Default is None.

    Returns:
    --------
    pandas.DataFrame
        A DataFrame containing the generated FRBs with columns 'z' (redshift) and 'DM' (dispersion measure).
    """

    # Seed?
    if rng is None:
        rng = np.random.default_rng(seed)

    # Flatten 
    pzDM = grid['pzdm'].flatten()

    # Cum sum
    cum_sum = np.cumsum(pzDM)
    cum_sum /= cum_sum[-1]  # Normalize

    # Random numbers
    randu = rng.uniform(size=nFRBs)

    # Assign to pzDM
    uidx = []
    for irand in randu:
        uidx.append(np.argmin(np.abs(irand-cum_sum)))
    # Unravel
    idx = np.unravel_index(uidx, grid['pzdm'].shape)

    # Generate the arrays
    z = grid['z'][idx[0]]
    DM = grid['DM'][idx[1]]

    # Pandas table
    df = pandas.DataFrame({'z':z, 'DM':DM})

    # Return
    return df

def load_chime_cat2_DMeg(cut_snr=12., dm_halo=30.):
    """ 
    Load the extragalactic DMs of the non-repeating CHIME/FRB Catalog 2 bursts
    with bonsai S/N > cut_snr.

    DM_EG is the mean of the NE2001 and YMW16 Galactic-ISM-subtracted DMs,
    minus a Milky Way halo contribution of dm_halo; bursts with DM_EG <= 0
    are dropped.

    Args:
        cut_snr (float): Keep bursts with bonsai_snr > cut_snr. Default: 12
        dm_halo (float): Milky Way halo DM to subtract (pc/cm^3). Default: 30

    Returns:
    --------
    np.ndarray: extragalactic DMs (pc/cm^3)
    """
    # Load CHIME Catalog 2
    chime_cat_file = files('astropath.data') / 'frb_surveys' / 'chimefrbcat2.csv'
    df_dr2 = pandas.read_csv(chime_cat_file)

    # Make cut based on bonsai S/N
    snr_cut = df_dr2['bonsai_snr'] > cut_snr
    repeater_cut = df_dr2['repeater_name'].isna()
    df_dr2 = df_dr2[snr_cut & repeater_cut].copy()

    # Subtract MW ISM component
    DMeg = np.nanmean([df_dr2['dm_exc_ne2001'].values,
        df_dr2['dm_exc_ymw16'].values], axis=0) - dm_halo # Minus MW halo component

    # Remove FRBs for which the strict halo subtraction over-estimates
    DMeg = DMeg[DMeg > 0.]

    # Return
    return DMeg
