(compareforcing)=
# Visual Comparison of Atmospheric Forcing Files

`visualization/compare_forcing.py` creates an interactive HTML report that
compares two eCLM atmospheric forcing file sets visually.

A file set may contain a single file or several consecutive monthly files.
Directories are expanded automatically using `--pattern` (default: `*.nc`).

## Report Contents

- Summary KPI cards, including total precipitation, mean temperature,
  mean wind, and total shortwave radiation.
- A per-variable metrics table with means, bias, RMSE, MAE, correlation,
  and the number of common time steps.
- Raw time-series comparison for all shared time-dependent variables.
- Pointwise difference time series (`B − A`).
- Daily, weekly, or monthly aggregated comparisons.
- Period precipitation totals.
- Distribution comparison using boxplots.
- 1:1 scatter comparison for each variable.
- Time-mean difference maps for regional input.
- Metadata and a list of variables present in only one file set.

## Usage

```bash
# Two single files
python visualization/compare_forcing.py FILE_A.nc FILE_B.nc

# Two directories with consecutive monthly files
python visualization/compare_forcing.py DIR_A DIR_B \
    --label-a control --label-b experiment

# Explicit multi-file sets
python visualization/compare_forcing.py \
    --a a/2026-01.nc a/2026-02.nc \
    --b b/2026-01.nc b/2026-02.nc \
    --label-a control --label-b perturbed

# Only selected variables and all aggregation levels
python visualization/compare_forcing.py DIR_A DIR_B \
    --var TBOT FSDS PRECTmms --aggregation all
```

## Output

The report is written to an HTML file.  A companion directory named
`<report>_figures/` contains each interactive Plotly figure separately.

The default output name is:

```text
comparison_<label-a>_vs_<label-b>.html
```

Use `-o/--output` to choose a different path.

The combined HTML report embeds Plotly JavaScript and the figure data so it
can be opened offline.  Reports can therefore be several megabytes in size.
The individual figure HTML files load Plotly from a CDN.

## Options

| Option | Description |
|---|---|
| `--a`, `--b` | Explicit file and/or directory lists for set A and B |
| `--label-a`, `--label-b` | Labels used in the report and legends |
| `--pattern` | Glob pattern for directories (default: `*.nc`) |
| `--var` | Compare only selected variables |
| `--aggregation` | `none`, `daily`, `weekly`, `monthly`, or `all` |
| `-o`, `--output` | Output HTML report path |
| `--title` | Custom report title |

## Time handling

The two file sets may cover different periods.  The visual comparison uses
their common time steps; the report header shows how many steps occur only
in A or only in B.

For regional input, raw time series and metrics use the domain mean.  The
regional map section shows the time-mean difference field for each variable.

## Requirements

The script requires `plotly`, `xarray`, `pandas`, and `numpy`.  These are
listed in `visualization/requirements.txt`.
