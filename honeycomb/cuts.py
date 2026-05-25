"""honeycomb/cuts.py

Event selection cuts for Honeycomb detector analysis.
Each cut function takes (event_df, hits_df) and returns filtered copies of both.
"""

import numpy as np
import pandas as pd


def multiples(event_df, hits_df):
    """Remove events that deposited energy in more than one wafer.

    Keeps only events where all hits land in a single DetNum.
    """
    wafers_per_event = hits_df.groupby("EventNum")["DetNum"].nunique()
    single_wafer_events = wafers_per_event[wafers_per_event == 1].index

    n_before = len(event_df)
    event_df = event_df[event_df["EventNum"].isin(single_wafer_events)].copy()
    hits_df = hits_df[hits_df["EventNum"].isin(single_wafer_events)].copy()
    n_after = len(event_df)

    print(f"Multiples cut: {n_before} -> {n_after} events "
          f"({n_before - n_after} removed, {100 * n_after / n_before:.1f}% kept)")

    return event_df, hits_df


def grid(event_df, hits_df, side_cm=1.0):
    """Remove events whose hits span more than one grid cell.

    Lays a square grid of given side length over the wafer xy-plane.
    An event passes only if every hit falls in the same grid cell.

    Grid edges are at 0, +/-side_cm, +/-2*side_cm, ... (aligned to origin).
    Positions used: X1, Y1 (start of step), which are in meters.

    Parameters
    ----------
    side_cm : float
        Grid cell side length in cm (default 1.0).
    """
    side_m = side_cm / 100.0

    cell_x = np.floor(hits_df["X1"] / side_m).astype(int)
    cell_y = np.floor(hits_df["Y1"] / side_m).astype(int)

    hits_temp = hits_df[["EventNum"]].copy()
    hits_temp["cell_x"] = cell_x
    hits_temp["cell_y"] = cell_y

    cells_per_event = hits_temp.groupby("EventNum")[["cell_x", "cell_y"]].nunique()
    single_cell = (cells_per_event["cell_x"] == 1) & (cells_per_event["cell_y"] == 1)
    passing_events = single_cell[single_cell].index

    n_before = len(event_df)
    event_df = event_df[event_df["EventNum"].isin(passing_events)].copy()
    hits_df = hits_df[hits_df["EventNum"].isin(passing_events)].copy()
    n_after = len(event_df)

    print(f"Grid cut ({side_cm} cm): {n_before} -> {n_after} events "
          f"({n_before - n_after} removed, {100 * n_after / n_before:.1f}% kept)")

    return event_df, hits_df


def energy(event_df, hits_df, max_eV=100.0):
    """Remove events whose total deposited energy exceeds a threshold.

    Sums Edep (in eV) across all hits in each event and keeps only
    those with total energy strictly less than max_eV.

    Parameters
    ----------
    max_eV : float
        Maximum total event energy in eV (default 100.0).
    """
    event_total = hits_df.groupby("EventNum")["Edep"].sum()
    passing_events = event_total[event_total < max_eV].index

    n_before = len(event_df)
    event_df = event_df[event_df["EventNum"].isin(passing_events)].copy()
    hits_df = hits_df[hits_df["EventNum"].isin(passing_events)].copy()
    n_after = len(event_df)

    print(f"Energy cut (<{max_eV} eV): {n_before} -> {n_after} events "
          f"({n_before - n_after} removed, {100 * n_after / n_before:.1f}% kept)")

    return event_df, hits_df


def volume(event_df, hits_df,
           inner_zips=(3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
           half_side_m=0.02):
    """Fiducial volume cut: keep only events whose hits are all in the inner
    wafers and within a central square on the wafer face.

    Removes events with any hit in outer wafers (1,2,13,14) or outside
    the central square defined by |x| < half_side_m and |y| < half_side_m..
    """
    outer_events = hits_df[~hits_df["DetNum"].isin(inner_zips)]["EventNum"].unique()
    outside_events = hits_df[
        (hits_df["X1"].abs() > half_side_m) | (hits_df["Y1"].abs() > half_side_m)
    ]["EventNum"].unique()

    bad_events = np.union1d(outer_events, outside_events)

    n_before = len(event_df)
    event_df = event_df[~event_df["EventNum"].isin(bad_events)].copy()
    hits_df = hits_df[~hits_df["EventNum"].isin(bad_events)].copy()
    n_after = len(event_df)

    print(f"Volume cut: {n_before} -> {n_after} events "
          f"({n_before - n_after} removed, {100 * n_after / n_before:.1f}% kept)")

    return event_df, hits_df
