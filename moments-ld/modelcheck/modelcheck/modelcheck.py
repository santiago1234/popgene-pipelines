from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import demes
import tskit
import tszip


def load_and_concatenate_ts(ts_files):
    """Load multiple tszip tree sequences and concatenate them in order."""
    if not ts_files:
        raise ValueError("ts_files is empty.")

    trees = tszip.load(str(ts_files[0]))
    for ts_file in ts_files[1:]:
        trees = trees.concatenate(tszip.load(str(ts_file)))
    return trees


def _population_nodes_simulation(ts, population):
    """
    Get sample node IDs for a named population in a simulated tree sequence.
    """
    for pid, pop in enumerate(ts.populations()):
        if pop.metadata.get("name") == population:
            return ts.samples(population=pid)
    raise ValueError(f"Population name not found in ts metadata: {population}")


def _population_nodes_data(ts, population):
    """
    Get node IDs for individuals whose metadata['population'] == population
    (SINGER-inferred tree sequences).
    """
    nodes = []
    for ind in ts.individuals():
        if ind.metadata.get("population") == population:
            nodes.extend(ind.nodes.tolist())
    return nodes


def population_nodes(ts, population):
    """
    Get sample node IDs for a named population in a tree sequence.
    """
    # auto: prefer data-style first (works for SINGER-inferred),
    # but if individual metadata is bytes (common in simulations), fall back.
    try:
        nodes = _population_nodes_data(ts, population)
        if nodes:
            return nodes
    except AttributeError as e:
        # Typical: ind.metadata is bytes -> no .get()
        if "bytes" not in str(e) or "get" not in str(e):
            raise

    # fallback to simulation-style
    return _population_nodes_simulation(ts, population)


def get_sfs(ts, population):
    """
    Compute the site-frequency spectrum for a named population.
    """
    S = population_nodes(ts, population)
    return ts.allele_frequency_spectrum(
        sample_sets=[S],
        polarised=True,
        mode="branch",
        span_normalise=False,
        windows=None,
    )


def sfs_df(ts: tskit.TreeSequence, population: str) -> pd.DataFrame:
    """
    Compute the (branch) site-frequency spectrum (SFS) for `population`
    and return it as a tidy DataFrame.

    Columns:
      - Population: population name
      - k: allele-count bin index (0..len(sfs)-1)
      - sfs: SFS value

    Uses get_sfs(ts, population) defined in this module.
    """
    sfs = np.asarray(get_sfs(ts, population), dtype=float).reshape(-1)

    return pd.DataFrame(
        {
            "Population": [population] * sfs.size,
            "k": np.arange(sfs.size, dtype=int),
            "sfs": sfs,
        }
    )


def make_time_windows(
    gen_time_years: float = 28,
    y1_end: int = 15_000,
    y2_end: int = 30_000,
    y3_end: int = 100_000,
    step1: int = 250,
    step2: int = 4_000,
    step3: int = 10_000,
) -> np.ndarray:
    def years_to_gen(y):
        return y / gen_time_years

    w1 = np.arange(0,      y1_end + step1, step1)
    w2 = np.arange(y1_end, y2_end + step2, step2)
    w3 = np.arange(y2_end, y3_end + step3, step3)

    tw_years = np.unique(np.concatenate([w1, w2, w3, [np.inf]])).astype(float)
    tw_gen = tw_years.copy()
    finite = np.isfinite(tw_gen)
    tw_gen[finite] = years_to_gen(tw_gen[finite])

    tw_gen[0] = 0
    tw_gen[-1] = np.inf
    return tw_gen


def rolling_median(x: np.ndarray, k: int = 3) -> np.ndarray:
    """
    Rolling median with a centered window of size k (odd).
    Uses edge windows truncated to available points.
    Preserves NaNs where the window has no finite values.
    """
    if k < 1 or k % 2 == 0:
        raise ValueError("k must be an odd integer >= 1")

    x = np.asarray(x, dtype=float)
    n = x.size
    half = k // 2
    out = np.full(n, np.nan, dtype=float)

    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        w = x[lo:hi]
        w = w[np.isfinite(w)]
        if w.size:
            out[i] = np.median(w)

    return out


def coal_rate_df(
    ts: tskit.TreeSequence,
    population: str,
    make_time_windows_fn=None,
) -> pd.DataFrame:
    """
    Compute within-population coalescence rates for a named population.

    Returns one row per time bin with:
      Population, t0_gen, t1_gen, tmid_gen, coal_rate, coal_rate_smooth

    coal_rate_smooth is a rolling median with k=3.
    """
    S = population_nodes(ts, population)

    time_w = (
        make_time_windows()
        if make_time_windows_fn is None
        else np.asarray(make_time_windows_fn(), dtype=float)
    )

    rates = ts.pair_coalescence_rates(
        time_windows=time_w,
        sample_sets=[S],
        indexes=[(0, 0)],
    )

    # expected shape: (1, n_bins)
    coal_rate = rates[0]

    coal_rate_smooth = rolling_median(coal_rate)

    df = pd.DataFrame(
        {
            "Population": [population] * (len(time_w) - 1),
            "t0_gen": time_w[:-1],
            "t1_gen": time_w[1:],
            "coal_rate": coal_rate,
            "coal_rate_smooth": coal_rate_smooth,
        }
    )

    df["tmid_gen"] = (df["t0_gen"] + df["t1_gen"]) / 2.0
    df.loc[~np.isfinite(df["tmid_gen"]), "tmid_gen"] = np.nan

    return df


def cross_coal_rates_df(
    ts: tskit.TreeSequence,
    popA: str,
    popB: str,
    make_time_windows_fn=None,
) -> pd.DataFrame:
    """
    Wide DF of pair coalescence rates for two populations.

    Ensures popA/popB are alphabetically ordered in the output.
    Returns one row per time bin with:
      popA, popB, t0_gen, t1_gen, tmid_gen,
      rate_AA, rate_AB, rate_BB, RCCR, RCCR_smooth

    RCCR is always constrained to [0, 1] (MSMC-like).
    RCCR_smooth is a rolling median with (also clipped to [0,1]).
    """
    if popA == popB:
        raise ValueError("popA and popB must be different for cross rates.")

    # Enforce alphabetical order on names for output consistency
    a_name, b_name = sorted([popA, popB])

    A = population_nodes(ts, a_name)
    B = population_nodes(ts, b_name)

    if len(A) == 0:
        raise ValueError(f"No sample nodes found for popA='{a_name}'")
    if len(B) == 0:
        raise ValueError(f"No sample nodes found for popB='{b_name}'")

    time_w = (
        make_time_windows()
        if make_time_windows_fn is None
        else np.asarray(make_time_windows_fn(), dtype=float)
    )

    # AA, AB, BB
    rates = ts.pair_coalescence_rates(
        time_windows=time_w,
        sample_sets=[A, B],
        indexes=[(0, 0), (0, 1), (1, 1)],
    )
    rate_AA = rates[0]
    rate_AB = rates[1]
    rate_BB = rates[2]

    denom = rate_AA + rate_BB
    with np.errstate(divide="ignore", invalid="ignore"):
        rccr = (2.0 * rate_AB) / denom

    # Always clip RCCR to [0, 1], keeping NaNs as NaN
    finite = np.isfinite(rccr)
    rccr = rccr.copy()
    rccr[finite] = np.clip(rccr[finite], 0.0, 1.0)

    # Rolling median smoothing + clip
    rccr_smooth = rolling_median(rccr)
    finite_s = np.isfinite(rccr_smooth)
    rccr_smooth = rccr_smooth.copy()
    rccr_smooth[finite_s] = np.clip(rccr_smooth[finite_s], 0.0, 1.0)

    df = pd.DataFrame(
        {
            "popA": a_name,
            "popB": b_name,
            "t0_gen": time_w[:-1],
            "t1_gen": time_w[1:],
            "rate_AA": rate_AA,
            "rate_AB": rate_AB,
            "rate_BB": rate_BB,
            "RCCR": rccr,
            "RCCR_smooth": rccr_smooth,
        }
    )

    df["tmid_gen"] = (df["t0_gen"] + df["t1_gen"]) / 2.0
    df.loc[~np.isfinite(df["tmid_gen"]), "tmid_gen"] = np.nan

    return df
