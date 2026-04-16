# honeycomb-analysis

Analysis tools for Honeycomb detector simulations.

The Honeycomb detector is a stack of 14 silicon wafers (4-inch diameter, 4 mm thick, 1 mm gaps) enclosed in a copper box. This package provides reusable tools for analyzing SuperSim ROOT output from Honeycomb simulations with any source.

## Setup

Requires Python 3 with the following packages:

pip install -r requirements.txt

On Fir, these are available inside the Apptainer container after `module load scdms`.

## Package overview

- `honeycomb/io.py` — Load SuperSim ROOT files into DataFrames
- `honeycomb/cuts.py` — Event selection cuts (volume, cluster, etc.)
- `honeycomb/plotting.py` — Spectrum and diagnostic plots
- `honeycomb/geometry.py` — Detector constants and geometry utilities

## Usage

```python
from honeycomb import io, cuts, plotting
```

Example notebooks are in `notebooks/`.

## Input data

This package expects SuperSim ROOT output (raw or CombineTrees-merged).

