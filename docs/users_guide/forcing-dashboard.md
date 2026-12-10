(forcingdashboard)=
# Interactive Forcing Dashboard

`visualization/forcing_dashboard.py` provides an interactive overview of
eCLM atmospheric forcing files.  It complements the static plots produced by
`visualization/plot_forcing.py`.

## Features

- Plotly time series for every time-dependent variable in the forcing files.
- Interactive date-range selection.
- Raw data together with daily, weekly or monthly means.
- Side-by-side raw and aggregated time series for a selected variable.
- Aggregated daily, weekly and monthly tables with CSV download.
- Key diagnostics, including:
  - total precipitation over the selected period,
  - number of rainy days (daily total >= 0.1 mm) and maximum daily
    precipitation,
  - mean, minimum and maximum temperature,
  - mean and maximum wind speed,
  - mean surface pressure and humidity,
  - total shortwave energy and mean longwave radiation,
  - data completeness.
- A compact data-quality summary with missing values, time gaps, duplicate
  timestamps and negative radiation/precipitation values.

## Requirements

The dashboard requires `panel`, `plotly`, `xarray`, `pandas` and `numpy`:

```bash
pip install -r visualization/requirements.txt
```

## Usage

```bash
# Single file
python visualization/forcing_dashboard.py 2026-01.nc

# Several files and a date range
python visualization/forcing_dashboard.py 2026-01.nc 2026-02.nc \
    --start 2026-01-15 --end 2026-02-15

# All matching files in a directory
python visualization/forcing_dashboard.py --dir ./forcings --pattern "*.nc"

# Save a standalone HTML file instead of starting a server
python visualization/forcing_dashboard.py 2026-01.nc --save dashboard.html
```

By default the dashboard is served at `http://localhost:5006`.  Use
`--port` to choose another port and `--no-browser` to suppress automatic
browser opening.

## Units

Variable labels and display units are defined in
`visualization/forcing_var_map.py`, following the same pattern as
`eclm_var_map.py` in the post-processing scripts.  Conversions are
display-only; the forcing files themselves are not modified.

The main mappings are:

| Variable(s) | File unit | Display unit |
|---|---|---|
| `FSDS`, `FSDSdif`, `FSDSdir`, `FLDS` | W m-2 | W/m² |
| `PRECTmms` | kg m-2 s-1 (≡ mm/s) | mm/day |
| `PSRF` | Pa | hPa |
| `RH` | % | % |
| `SHUM`, `QBOT`, `q2m` | kg kg-1 | g/kg |
| `TBOT`, `TDEW`, `t2m`, `d2m` | K | °C |
| `WIND`, `u10`, `v10` | m s-1 | m/s |
| `ZBOT` | m | m |

Print the complete table with:

```bash
python visualization/forcing_var_map.py
```

## Aggregation

The aggregation selector controls the line overlaid on the time series:

- **Raw only**: no aggregated line,
- **Daily**: daily mean,
- **Weekly**: weekly mean with Monday-start weeks,
- **Monthly**: calendar-month mean.

For precipitation, the time-series overlay shows the mean rate in mm/day.
The daily mean of this rate equals the daily total in millimetres, and the
integrated period total is reported in the KPI cards and aggregated tables.

The **Variable detail** tab shows the raw series and the selected aggregated
series side by side.  The **Aggregated tables** tab contains all three
aggregation levels for the selected variable.

## Notes

- The date picker works at day resolution; the end date is inclusive.
- Files with overlapping time periods are rejected.
- If a variable has more than one grid cell, the dashboard uses the spatial
  mean for the time series and tables.
- Static variables such as `ZBOT` are shown in the header rather than as time
  series.
