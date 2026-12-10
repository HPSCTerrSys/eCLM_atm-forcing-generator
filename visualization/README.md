# Visualization

Utilities for inspecting eCLM atmospheric forcing files (`YYYY-MM.nc`) and
comparing forcing data sets.  All scripts read NetCDF files and do **not**
modify them.

## Install

```bash
pip install -r visualization/requirements.txt
```

## Which script should I use?

| Task | Script |
|---|---|
| Quickly plot one or more variables | `plot_forcing.py` |
| Interactively explore one forcing data set | `forcing_dashboard.py` |
| Compare two data sets in a browser report | `compare_forcing.py` |
| Check numerically whether two data sets differ | `diff_forcing.py` |
| Look up variable labels and display units | `forcing_var_map.py` |

Run the examples below from the repository root.

## `plot_forcing.py` — quick static plots

Creates a matplotlib time series for selected variables, or for all
time-dependent variables if `--var` is omitted.

```bash
# List variables and their file/display units
python visualization/plot_forcing.py visualization/DE-RuS/2020-01.nc --list

# Plot selected variables
python visualization/plot_forcing.py visualization/DE-RuS/2020-01.nc \
    --var PRECTmms TBOT PSRF QBOT --output forcing.png --no-show

# Plot several consecutive monthly files
python visualization/plot_forcing.py \
    visualization/DE-RuS/2020-01.nc visualization/DE-RuS/2020-02.nc \
    --var FSDS --output radiation.png
```

Multiple input files must not overlap in time.

## `forcing_dashboard.py` — interactive exploration

Provides an overview of all variables, KPI cards, a variable-detail view,
daily/weekly/monthly tables and a data-quality summary.  It is served with
Panel or can be saved as a standalone HTML file.

```bash
# Start the dashboard in a browser
python visualization/forcing_dashboard.py visualization/DE-RuS/2020-01.nc

# Save a standalone HTML file
python visualization/forcing_dashboard.py visualization/DE-RuS/2020-01.nc \
    --save dashboard.html

# Load all matching files in a directory and select a period
python visualization/forcing_dashboard.py --dir ./forcings --pattern "*.nc" \
    --start 2026-01-15 --end 2026-02-15
```

By default the dashboard runs at `http://localhost:5006`.

## `compare_forcing.py` — visual comparison of two data sets

Writes an interactive HTML report plus a companion `*_figures/` directory.
Use it for control-vs-experiment runs or for comparing two sites.

```bash
# Two files or two directories
python visualization/compare_forcing.py path/to/control path/to/experiment \
    --label-a control --label-b experiment --output comparison.html

# Explicit multi-file sets
python visualization/compare_forcing.py \
    --a a/2026-01.nc a/2026-02.nc \
    --b b/2026-01.nc b/2026-02.nc \
    --var TBOT FSDS --output comparison.html
```

## `diff_forcing.py` — text comparison

Prints a text summary of variables that exist in only one data set and of
numerical differences in shared variables.  Useful in terminals and scripts.

```bash
python visualization/diff_forcing.py path/to/a path/to/b

# Only selected variables, compact output
python visualization/diff_forcing.py path/to/a path/to/b --var TBOT --summary

# Adjust the absolute tolerance
python visualization/diff_forcing.py path/to/a path/to/b --tol 1e-6
```

## `forcing_var_map.py` — labels and units

The authoritative lookup table for variable names, labels and display units.
It is used by `plot_forcing.py` and `forcing_dashboard.py`.

```bash
# Print the full mapping table
python visualization/forcing_var_map.py

# Print selected variables
python visualization/forcing_var_map.py PRECTmms TBOT
```

Main display units:

| Variable(s) | Display unit |
|---|---|
| `PRECTmms` | mm/day |
| `TBOT`, `TDEW`, `t2m`, `d2m` | °C |
| `PSRF` | hPa |
| `SHUM`, `QBOT`, `q2m` | g/kg |
| `FSDS`, `FSDSdif`, `FSDSdir`, `FLDS` | W/m² |
| `WIND`, `u10`, `v10` | m/s |

Conversions are display-only.  Precipitation totals remain in mm; the daily
mean of the `mm/day` rate equals the daily total in mm.  Variables not listed
in the map are passed through with their NetCDF attributes.
