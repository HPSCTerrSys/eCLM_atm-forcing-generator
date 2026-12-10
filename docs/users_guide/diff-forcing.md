(diffforcing)=
# Comparing Atmospheric Forcing Files

`visualization/diff_forcing.py` compares two eCLM atmospheric forcing file
sets and prints a text report.  It follows the same general output structure as
`diff_surfdata.py` from the eCLM static-file generator.

A file set may contain a single file or several consecutive monthly files.
Directories are expanded automatically using `--pattern` (default: `*.nc`).

## What It Compares

1. File-set and time-coverage summary.
2. Variables only present in set A.
3. Variables only present in set B.
4. Variables present in both sets but with differing values.

For each shared variable with differences, the script reports:

- number and percentage of differing elements,
- number of finite-value differences and NaN mismatches,
- mean difference, mean absolute difference, maximum absolute difference,
  and RMSE,
- element-level details for single-site files,
- per-time-slice statistics for regional files.

## Usage

```bash
# Two single files
python visualization/diff_forcing.py FILE_A.nc FILE_B.nc

# Two directories of monthly files
python visualization/diff_forcing.py DIR_A DIR_B

# Explicit multi-file sets
python visualization/diff_forcing.py \
    --a a/2026-01.nc a/2026-02.nc \
    --b b/2026-01.nc b/2026-02.nc

# Restrict to selected variables and use a looser tolerance
python visualization/diff_forcing.py --a DIR_A --b DIR_B \
    --var TBOT FSDS PRECTmms --tol 1e-6
```

## Single-site and regional files

For single-site forcing files (`nj=1`, `ni=1`), differences are printed
element by element with time labels.

For regional files, the default output is a per-time-slice summary over the
grid:

```text
[t=2026-01-01 00:00]  120/400 cells  mean Δ=+0.12  max|Δ|=0.8  RMSE=0.21
```

Use `--verbose` to additionally print cell-level rows inside each time slice.

## Options

| Option | Description |
|---|---|
| `--a`, `--b` | Explicit file and/or directory lists for set A and B |
| `--pattern` | Glob pattern for directories (default: `*.nc`) |
| `--var` | Compare only selected variables |
| `--tol` | Absolute tolerance for numerical differences (default: `1e-8`) |
| `--verbose` | Show file lists, one-sided variable values, and regional cell details |
| `--summary` | Suppress per-element and per-slice details |
| `--max-rows` | Max element or slice rows per variable (default: 50; `0` = unlimited) |

## Time handling

Files within each set must not overlap in time.  The two sets may cover
different periods; the comparison is performed on their common time steps,
and the report lists time steps that occur only in A or only in B.

## Requirements

The script requires `xarray`, `pandas`, and `numpy`, which are already listed
in `visualization/requirements.txt`.
