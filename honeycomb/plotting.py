"""honeycomb/plotting.py

Spectrum plots, cut comparisons, and summary tables.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
plt.rcParams['figure.dpi'] = 150


def _event_energy_keV(hits_df):
    """Sum Edep per event and convert eV to keV."""
    return hits_df.groupby("EventNum")["Edep"].sum() / 1000.0


def spectrum(hits_df, bins=100, erange=None, log_y=True, log_x=False,
             title="Event energy spectrum", ax=None):
    """Histogram of total deposited energy per event in keV.

    Parameters
    ----------
    hits_df : DataFrame
        Hit-level data with EventNum and Edep columns.
    bins : int
        Number of histogram bins.
    erange : tuple or None
        (min_keV, max_keV) range. If None, auto from data.
    log_y : bool
        Log scale on y-axis.
    log_x : bool
        Log scale on x-axis. If True, bins are log-spaced.
    title : str
        Plot title.
    ax : matplotlib Axes or None
        Axes to draw on. If None, creates a new figure.
    """
    energy = _event_energy_keV(hits_df)

    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 5))

    if erange is None:
        lo = energy[energy > 0].min() if log_x else energy.min()
        hi = energy.max()
    else:
        lo, hi = erange

    if log_x:
        bin_edges = np.logspace(np.log10(max(lo, 1e-6)), np.log10(hi), bins)
        ax.set_xscale("log")
    else:
        bin_edges = np.linspace(lo, hi, bins)

    ax.hist(energy, bins=bin_edges, edgecolor="black", linewidth=0.3)

    if log_y:
        ax.set_yscale("log")

    ax.set_xlabel("Event energy [keV]")
    ax.set_ylabel("Counts")
    ax.set_title(title)
    ax.grid(True, which="both", alpha=0.3)
    plt.tight_layout()

    return ax


def spectrum_comparison(stages, bins=100, erange=None, log_y=True,
                        log_x=False, title="Cut comparison spectrum"):
    """Overlay event energy spectra for multiple cut stages.

    Parameters
    ----------
    stages : list of (str, DataFrame)
        Each entry is (label, hits_df).
    bins : int
        Number of histogram bins.
    erange : tuple or None
        (min_keV, max_keV) range. If None, auto from first stage.
    log_y : bool
        Log scale on y-axis.
    log_x : bool
        Log scale on x-axis.
    title : str
        Plot title.
    """
    fig, ax = plt.subplots(figsize=(9, 5))

    energies = [_event_energy_keV(hdf) for _, hdf in stages]

    if erange is None:
        all_e = pd.concat(energies)
        lo = all_e[all_e > 0].min() if log_x else all_e.min()
        hi = all_e.max()
    else:
        lo, hi = erange

    if log_x:
        bin_edges = np.logspace(np.log10(max(lo, 1e-6)), np.log10(hi), bins)
        ax.set_xscale("log")
    else:
        bin_edges = np.linspace(lo, hi, bins)

    for (label, _), energy in zip(stages, energies):
        n_events = len(energy)
        ax.hist(energy, bins=bin_edges, alpha=0.6, label=f"{label} ({n_events})",
                edgecolor="black", linewidth=0.2)

    if log_y:
        ax.set_yscale("log")

    ax.set_xlabel("Event energy [keV]")
    ax.set_ylabel("Counts")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    plt.tight_layout()

    return ax


def wafer_multiplicity(hits_df, title="Wafer multiplicity per event"):
    """Bar chart of how many wafers each event deposits energy in.

    Parameters
    ----------
    hits_df : DataFrame
        Hit-level data with EventNum and DetNum columns.
    title : str
        Plot title.
    """
    n_wafers = hits_df.groupby("EventNum")["DetNum"].nunique()
    counts = n_wafers.value_counts().sort_index()

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(counts.index, counts.values, edgecolor="black", linewidth=0.5)
    ax.set_xlabel("Number of wafers hit")
    ax.set_ylabel("Number of events")
    ax.set_title(title)
    ax.set_xticks(counts.index)
    ax.grid(True, axis="y", alpha=0.3)
    plt.tight_layout()

    return ax


def survival_table(stages):
    """Print a summary table of how many events survive each cut stage.

    Parameters
    ----------
    stages : list of (str, DataFrame)
        Each entry is (label, hits_df). First entry is the starting point.

    Returns
    -------
    DataFrame with columns: Cut, Events, Removed, % Kept, Cumulative % Kept.
    """
    rows = []
    n_start = None

    for i, (label, hdf) in enumerate(stages):
        n = hdf.groupby("EventNum").ngroups

        if i == 0:
            n_start = n
            removed = 0
            pct_kept = 100.0
        else:
            removed = prev_n - n
            pct_kept = 100.0 * n / prev_n if prev_n > 0 else 0.0

        cum_pct = 100.0 * n / n_start if n_start > 0 else 0.0

        rows.append({
            "Cut": label,
            "Events": n,
            "Removed": removed,
            "% Kept": f"{pct_kept:.1f}",
            "Cumulative %": f"{cum_pct:.1f}",
        })
        prev_n = n

    df = pd.DataFrame(rows)
    return df


def event_summary(hits_df, event_df=None):
    """Per-event summary table

    For each surviving event, shows total energy, number of hits,
    wafers hit, and first-hit position and energy.

    Parameters
    ----------
    hits_df : DataFrame
        Hit-level data (already cut).
    event_df : DataFrame or None
        Event-level data. If provided, merges HitsPerEvent and ZipsPerEvent.

    Returns
    -------
    DataFrame with one row per event.
    """
    grouped = hits_df.groupby("EventNum")

    total_energy = grouped["Edep"].sum() / 1000.0
    n_hits = grouped.size()
    n_wafers = grouped["DetNum"].nunique()
    wafers = grouped["DetNum"].apply(lambda s: sorted(s.unique().tolist()))

    first_hit_idx = grouped["Time1"].idxmin()
    first_hits = hits_df.loc[first_hit_idx, ["EventNum", "Edep", "X1", "Y1", "Z1",
                                              "Time1", "DetNum", "Process"]].copy()
    first_hits = first_hits.set_index("EventNum")
    first_hits.columns = ["FirstHit_Edep_eV", "FirstHit_X1_m", "FirstHit_Y1_m",
                          "FirstHit_Z1_m", "FirstHit_Time1_ns", "FirstHit_DetNum",
                          "FirstHit_Process"]

    summary = pd.DataFrame({
        "TotalEnergy_keV": total_energy,
        "NumHits": n_hits,
        "NumWafers": n_wafers,
        "Wafers": wafers,
    })
    summary = summary.join(first_hits)

    if event_df is not None:
        extra = event_df.set_index("EventNum")[["HitsPerEvent", "ZipsPerEvent"]]
        summary = summary.join(extra, how="left")

    return summary.reset_index()
