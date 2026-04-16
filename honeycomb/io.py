"""honeycomb/io.py

Load CombineTrees-merged SuperSim ROOT output into Python.
"""

from pathlib import Path
import awkward as ak
import numpy as np
import pandas as pd
import uproot

# branches we pull from mcmerged
_EVENT_FIELDS = [
    "EventNum", "Elapsed", "ThreadID",
    "HitsPerEvent", "ZipsPerEvent", "VetoPerEvent",
    "BkgPerEvent", "ZipsHit",
]

_HIT_PREFIX = "allzips"
_HIT_FIELDS = [
    "DetNum", "DetType", "ChanNum", "ChanType",
    "Edep", "Yield", "Parent", "Track", "Step",
    "PType", "PName",
    "X1", "Y1", "Z1", "Time1",
    "X3", "Y3", "Z3", "Time3",
    "KE", "KE3", "StepLen", "Depth",
    "Process",
]


def load(merged_path, hit_fields=None):
    """Load a CombineTrees-merged ROOT file into DataFrames.

    Parameters
    ----------
    merged_path : str or Path
        Path to a *_merged.root file produced by CombineTrees.
    hit_fields : list of str or None
        Which allzips branches to load. Defaults to _HIT_FIELDS.

    Returns
    -------
    dict with:
        "event_df"  -- one row per event (scalar branches)
        "hits_df"   -- one row per detector hit (allzips branches),
                       with EventNum column for joining
        "n_events"  -- total number of events
    """
    merged_path = Path(merged_path)
    if not merged_path.exists():
        raise FileNotFoundError(f"Merged file not found: {merged_path}")

    if hit_fields is None:
        hit_fields = _HIT_FIELDS

    prefixed = [f"{_HIT_PREFIX}.{f}" for f in hit_fields]

    with uproot.open(merged_path) as f:
        tree = f["mcmerged"]

        # event-level scalars
        event_df = tree.arrays(_EVENT_FIELDS, library="pd")

        # hit-level jagged arrays
        hit_arrs = tree.arrays(
            ["EventNum", f"{_HIT_PREFIX}.nhits"] + prefixed,
            library="ak",
        )

    # flatten the jagged hit arrays into a single DataFrame
    event_nums = hit_arrs["EventNum"]
    nhits = hit_arrs[f"{_HIT_PREFIX}.nhits"]

    flat_evnum = np.repeat(
        ak.to_numpy(event_nums),
        ak.to_numpy(nhits),
    )

    flat_data = {"EventNum": flat_evnum}
    for field in hit_fields:
        col = ak.flatten(hit_arrs[f"{_HIT_PREFIX}.{field}"])
        flat_data[field] = ak.to_numpy(col)

    hits_df = pd.DataFrame(flat_data)

    return {
        "event_df": event_df,
        "hits_df": hits_df,
        "n_events": len(event_df),
    }
