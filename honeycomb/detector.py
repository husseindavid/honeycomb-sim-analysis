"""honeycomb/detector.py

Detector response effects applied to simulation hits before event selection.

Each function takes (event_df, hits_df) and returns filtered copies of both, so it
chains in the same pipeline as the cuts (but it should run fisrt).
"""

import numpy as np


def dead_streets(event_df, hits_df, pitch_cm=1.0, street_mm=1.0):
    """Remove hits that land on dead TES streets.

    Models the gaps between TES channels as dead streets that register no
    energy. A square grid of the given pitch is laid over the wafer xy-plane
    (origin aligned). A street of width street_mm is centred on every grid line, so
    each cell loses street_mm/2 from each edge. Any hit falling in a street is
    deleted, as if the detector never saw it.

    Events that lose ALL of their hits to the streets are dropped from
    event_df. Events that already had no hits are left untouched.
    """
    pitch_m = pitch_cm / 100.0
    half_m = (street_mm / 1000.0) / 2.0

    rem_x = np.mod(hits_df["X1"].to_numpy(), pitch_m)
    rem_y = np.mod(hits_df["Y1"].to_numpy(), pitch_m)

    in_street = (
        (rem_x < half_m) | (rem_x > pitch_m - half_m)
        | (rem_y < half_m) | (rem_y > pitch_m - half_m)
    )

    n_hits_before = len(hits_df)
    events_before = hits_df["EventNum"].unique()

    hits_df = hits_df[~in_street].copy()

    n_hits_after = len(hits_df)
    events_after = hits_df["EventNum"].unique()

    fully_masked = np.setdiff1d(events_before, events_after)
    n_ev_before = len(event_df)
    event_df = event_df[~event_df["EventNum"].isin(fully_masked)].copy()
    n_ev_after = len(event_df)

    print(f"Dead streets ({street_mm} mm streets, {pitch_cm} cm pitch): "
          f"{n_hits_before} -> {n_hits_after} hits "
          f"({n_hits_before - n_hits_after} removed); "
          f"{n_ev_before} -> {n_ev_after} events "
          f"({len(fully_masked)} fully masked, dropped)")

    return event_df, hits_df
