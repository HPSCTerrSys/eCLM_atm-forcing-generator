#!/usr/bin/env python3
"""
Interactive dashboard for eCLM atmospheric forcing files.

The dashboard provides:
  - an overview figure with time series of all time-dependent variables,
  - daily, weekly and monthly mean values alongside the raw time series,
  - key diagnostics such as total precipitation over the selected period,
  - aggregated tables and a compact data-quality summary.

Requirements:
    - panel
    - plotly
    - xarray
    - pandas
    - numpy

Usage:
    python forcing_dashboard.py 2026-01.nc
    python forcing_dashboard.py 2026-01.nc 2026-02.nc \\
        --start 2026-01-15 --end 2026-02-15
    python forcing_dashboard.py --dir ./forcings --pattern "*.nc"
    python forcing_dashboard.py 2026-01.nc --save dashboard.html

The interactive dashboard is served with Panel by default.  Use --save to
write a standalone HTML file instead of starting a server.

Variable labels and display units are defined in forcing_var_map.py.
Conversions are display-only; the forcing files are not modified.
"""

from __future__ import annotations

import argparse
import html
import io
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import panel as pn
import plotly.graph_objects as go
import xarray as xr
from plotly.subplots import make_subplots

try:
    from forcing_var_map import get_amount_info, get_conversion, get_info
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from forcing_var_map import get_amount_info, get_conversion, get_info

pn.extension("plotly", sizing_mode="stretch_width")


# ---------------------------------------------------------------------------
# Variable metadata
# ---------------------------------------------------------------------------

FORCING_VARIABLES = (
    "FSDS",
    "FSDSdif",
    "FSDSdir",
    "FLDS",
    "PRECTmms",
    "PSRF",
    "RH",
    "SHUM",
    "QBOT",
    "TDEW",
    "TBOT",
    "WIND",
)

DERIVED_VARIABLES = ("t2m", "d2m", "q2m", "u10", "v10")

NON_TIMESERIES_VARIABLES = {"ZBOT", "xc_bnds", "yc_bnds"}

# Labels, display units and conversions live in forcing_var_map.py.

AGGREGATION_FREQS = {
    "Daily": "D",
    "Weekly": "W-MON",
    "Monthly": "MS",
}

AGGREGATION_LABELS = {
    "Daily": "daily",
    "Weekly": "weekly",
    "Monthly": "monthly",
}

PLOT_COLORS = (
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
    "#4c78a8",
    "#f58518",
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def _as_float(value):
    """Return a finite float or None."""
    if value is None:
        return None
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if np.isfinite(value) else None


def _safe_min(values):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    return float(finite.min()) if finite.size else None


def _safe_max(values):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    return float(finite.max()) if finite.size else None


def _safe_mean(values):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    return float(finite.mean()) if finite.size else None


def _freq_for(label: str) -> str | None:
    return AGGREGATION_FREQS.get(label)


def _category(name: str) -> str:
    if name in DERIVED_VARIABLES:
        return "derived"
    if name in FORCING_VARIABLES:
        return "forcing"
    return "other"


def _variable_info(ds: xr.Dataset, name: str) -> "VariableInfo":
    var = ds[name]
    file_units = str(var.attrs.get("units", "") or "")
    mapped = get_info(name)

    if mapped is None:
        long_name = var.attrs.get("long_name") or name
        return VariableInfo(
            name=name,
            long_name=str(long_name),
            units=file_units,
            category=_category(name),
            unit_in=file_units,
        )

    conversion = get_conversion(name, file_units)
    units = conversion[2] if conversion is not None else mapped.unit_out
    amount_unit, amount_factor = get_amount_info(name, file_units)
    return VariableInfo(
        name=name,
        long_name=mapped.label,
        units=units,
        category=_category(name),
        unit_in=file_units or mapped.unit_in,
        amount_unit=amount_unit,
        amount_factor=amount_factor,
    )


def _convert_series(name: str, series: pd.Series, input_units: str) -> pd.Series:
    """Apply the display-unit conversion to a pandas Series."""
    conversion = get_conversion(name, input_units)
    if conversion is None:
        return series
    factor, offset, _, _ = conversion
    if factor == 1.0 and offset == 0.0:
        return series
    return series * factor + offset


def _location_info(ds: xr.Dataset):
    """Return (latitude, longitude) using common coordinate names."""
    lat = lon = None

    if "lat" in ds and "lon" in ds:
        lat = float(np.asarray(ds["lat"].values).flatten()[0])
        lon = float(np.asarray(ds["lon"].values).flatten()[0])
    elif "latitude" in ds and "longitude" in ds:
        lat = float(np.asarray(ds["latitude"].values).flatten()[0])
        lon = float(np.asarray(ds["longitude"].values).flatten()[0])
    elif "yc" in ds and "xc" in ds:
        lat = float(np.asarray(ds["yc"].values).flatten()[0])
        lon = float(np.asarray(ds["xc"].values).flatten()[0])

    return lat, lon


def _dataset_source(ds: xr.Dataset) -> str:
    for key in ("institution", "author", "source", "contact"):
        value = ds.attrs.get(key)
        if value:
            return str(value)
    return ""


def _time_diffs_seconds(index: pd.DatetimeIndex) -> np.ndarray:
    """Return consecutive time differences in seconds.

    ``DatetimeIndex.asi8`` is expressed in the resolution of the index dtype,
    which is nanoseconds on older pandas but may be microseconds on newer
    versions.  Converting through ``timedelta64[ns]`` keeps this independent
    of the pandas default resolution.
    """
    if len(index) < 2:
        return np.array([], dtype=float)
    values = np.asarray(index)
    diffs = np.diff(values).astype("timedelta64[ns]").astype(np.int64)
    return diffs / 1e9


def _step_seconds(index: pd.DatetimeIndex, fallback: float = 3600.0) -> float:
    """Estimate the nominal time step in seconds."""
    if len(index) < 2:
        return fallback
    diffs = _time_diffs_seconds(index)
    diffs = diffs[diffs > 0]
    if not len(diffs):
        return fallback
    return float(np.median(diffs))


def _step_weights(
    index: pd.DatetimeIndex, fallback_seconds: float
) -> np.ndarray:
    """Return the duration represented by each timestamp."""
    n = len(index)
    if n == 0:
        return np.array([], dtype=float)
    if n == 1:
        return np.array([fallback_seconds], dtype=float)

    diffs = _time_diffs_seconds(index)
    diffs = np.where(diffs > 0, diffs, fallback_seconds)
    last = diffs[-1] if diffs.size else fallback_seconds
    weights = np.empty(n, dtype=float)
    weights[:-1] = diffs
    weights[-1] = last
    return weights


def _to_series(ds: xr.Dataset, name: str) -> pd.Series:
    """Extract one variable and reduce any non-time dimensions."""
    var = ds[name]
    extra_dims = [dim for dim in var.dims if dim != "time"]
    if extra_dims:
        var = var.mean(dim=extra_dims, skipna=True)
    var = var.squeeze(drop=True)
    if var.ndim != 1 or "time" not in var.dims:
        return pd.Series(dtype=float)

    series = var.to_pandas()
    if not isinstance(series.index, pd.DatetimeIndex):
        series.index = pd.to_datetime(series.index)
    series = series[~series.index.duplicated(keep="first")].sort_index()
    return series.astype(float)


def _integration_series(
    series: pd.Series,
    step_seconds: float,
    scale: float = 1.0,
) -> pd.Series:
    """Convert a rate series to an amount represented by each timestamp."""
    if series.empty:
        return series
    weights = _step_weights(series.index, step_seconds)
    return pd.Series(
        series.to_numpy(dtype=float) * scale * weights,
        index=series.index,
        name=series.name,
    )


def _integrate(
    series: pd.Series,
    step_seconds: float,
    scale: float = 1.0,
) -> float | None:
    if series.empty:
        return None
    values = series.to_numpy(dtype=float) * scale
    weights = _step_weights(series.index, step_seconds)
    total = np.nansum(values * weights)
    return _as_float(total)


def _aggregate_mean(series: pd.Series, freq: str) -> pd.Series:
    if series.empty:
        return series
    return series.resample(freq, label="left", closed="left").mean()


def _aggregate_stats(
    series: pd.Series,
    freq: str,
    step_seconds: float,
    include_total: bool = False,
    amount_factor: float = 1.0,
    total_label: str = "Total",
) -> pd.DataFrame:
    if series.empty:
        return pd.DataFrame()

    resampler = series.resample(freq, label="left", closed="left")
    stats = pd.DataFrame(
        {
            "Mean": resampler.mean(),
            "Min": resampler.min(),
            "Max": resampler.max(),
            "Count": resampler.count(),
        }
    )

    if include_total:
        amounts = _integration_series(series, step_seconds, scale=amount_factor)
        stats[total_label] = amounts.resample(
            freq, label="left", closed="left"
        ).sum(min_count=1)

    stats = stats[stats["Count"] > 0]
    stats.index.name = "Period"
    return stats


def _parse_timestamp(value: str, is_end: bool = False) -> pd.Timestamp:
    timestamp = pd.Timestamp(value)
    if is_end and timestamp == timestamp.normalize():
        timestamp = timestamp + pd.Timedelta(days=1) - pd.Timedelta(
            nanoseconds=1
        )
    return timestamp


def _resolve_input_files(
    files: Sequence[str], directory: str | None, pattern: str
) -> list[Path]:
    paths = [Path(path).expanduser() for path in files]

    if directory:
        base = Path(directory).expanduser()
        if not base.is_dir():
            raise FileNotFoundError(f"Forcing directory not found: {base}")
        paths.extend(sorted(base.glob(pattern)))

    # Remove duplicates while preserving order.
    unique_paths: list[Path] = []
    seen = set()
    for path in paths:
        resolved = path.resolve()
        if resolved not in seen:
            seen.add(resolved)
            unique_paths.append(resolved)

    if not unique_paths:
        raise FileNotFoundError("No forcing files were specified or found.")

    missing = [str(path) for path in unique_paths if not path.exists()]
    if missing:
        raise FileNotFoundError("Forcing file(s) not found: " + ", ".join(missing))

    return unique_paths


def _filter_paths_by_period(
    paths: Sequence[Path],
    start: pd.Timestamp | None,
    end: pd.Timestamp | None,
) -> list[Path]:
    """Keep only files that intersect the requested period."""
    if start is None and end is None:
        return list(paths)

    selected = []
    for path in paths:
        with xr.open_dataset(path) as ds:
            times = pd.to_datetime(ds["time"].values)
            file_start, file_end = times.min(), times.max()
        if start is not None and file_end < start:
            continue
        if end is not None and file_start > end:
            continue
        selected.append(path)
    return selected


def _check_file_overlaps(paths: Sequence[Path]) -> None:
    """Raise if the input files contain overlapping time periods."""
    ranges = []
    for path in paths:
        with xr.open_dataset(path) as ds:
            if "time" not in ds:
                raise ValueError(f"No 'time' coordinate in {path}")
            times = pd.to_datetime(ds["time"].values)
            ranges.append((times.min(), times.max(), path.name))

    ranges.sort(key=lambda item: item[0])
    for previous, current in zip(ranges, ranges[1:]):
        if previous[1] >= current[0]:
            raise ValueError(
                "Time overlap detected between input files: "
                f"{previous[2]} and {current[2]}"
            )


def load_forcing_files(paths: Sequence[Path]) -> xr.Dataset:
    """Load one or more forcing files without requiring dask."""
    _check_file_overlaps(paths)

    datasets = [xr.open_dataset(path) for path in paths]
    try:
        if len(datasets) == 1:
            ds = datasets[0]
        else:
            ds = xr.combine_by_coords(
                datasets,
                data_vars="minimal",
                coords="minimal",
                compat="override",
                combine_attrs="override",
            )
        ds = ds.sortby("time")

        # Remove duplicate timestamps, if any.
        _, unique_indices = np.unique(ds["time"].values, return_index=True)
        if len(unique_indices) < ds.sizes["time"]:
            ds = ds.isel(time=np.sort(unique_indices))

        # Keep the time-dependent variables plus small static metadata used
        # by the dashboard.  This avoids loading large unused fields.
        keep = [
            name for name in ds.data_vars if "time" in ds[name].dims
        ]
        if "ZBOT" in ds and "ZBOT" not in keep:
            keep.append("ZBOT")
        ds = ds[keep]

        ds.load()
        return ds
    finally:
        for dataset in datasets:
            dataset.close()


# ---------------------------------------------------------------------------
# Dashboard data model
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class VariableInfo:
    name: str
    long_name: str
    units: str
    category: str
    unit_in: str = ""
    amount_unit: str = ""
    amount_factor: float = 1.0


class ForcingDashboard:
    """Build the interactive Panel dashboard."""

    def __init__(
        self,
        ds: xr.Dataset,
        files: Sequence[Path],
        initial_start: pd.Timestamp | None = None,
        initial_end: pd.Timestamp | None = None,
    ):
        self.ds = ds
        self.files = list(files)
        self.time = pd.to_datetime(ds["time"].values)
        self.data_start = self.time.min()
        self.data_end = self.time.max()
        self.step_seconds = _step_seconds(self.time)

        self.infos = [
            _variable_info(ds, name)
            for name in ds.data_vars
            if "time" in ds[name].dims
            and name not in NON_TIMESERIES_VARIABLES
        ]
        self.series = {
            info.name: _convert_series(
                info.name,
                _to_series(ds, info.name),
                info.unit_in,
            )
            for info in self.infos
        }

        self.initial_start = self._clip_start(initial_start)
        self.initial_end = self._clip_end(initial_end)
        if self.initial_end < self.initial_start:
            self.initial_start, self.initial_end = (
                self.initial_end,
                self.initial_start,
            )

        self.date_range = pn.widgets.DatetimeRangePicker(
            name="Date range",
            start=self.data_start.normalize().to_pydatetime(),
            end=self.data_end.normalize().to_pydatetime(),
            value=(
                self.initial_start.normalize().to_pydatetime(),
                self.initial_end.normalize().to_pydatetime(),
            ),
            enable_time=False,
            width=280,
        )
        self.reset_button = pn.widgets.Button(
            name="Reset to full period", button_type="default", width=280
        )
        self.reset_button.on_click(self._reset_date_range)

        self.aggregation = pn.widgets.RadioButtonGroup(
            name="Aggregation",
            options=["Raw only", "Daily", "Weekly", "Monthly"],
            value="Daily",
            button_type="primary",
            orientation="vertical",
            width=280,
        )
        self.show_raw = pn.widgets.Checkbox(
            name="Show raw time series", value=True, width=280
        )
        self.show_derived = pn.widgets.Checkbox(
            name="Show derived ERA5 variables", value=True, width=280
        )
        self.detail_variable = pn.widgets.Select(
            name="Variable",
            options=[info.name for info in self.infos],
            value=self.infos[0].name if self.infos else None,
            width=280,
        )

        self.app = self._build_app()

    # -- selection helpers -------------------------------------------------

    def _clip_start(self, value: pd.Timestamp | None) -> pd.Timestamp:
        if value is None:
            return self.data_start
        value = pd.Timestamp(value)
        return min(max(value, self.data_start), self.data_end)

    def _clip_end(self, value: pd.Timestamp | None) -> pd.Timestamp:
        if value is None:
            return self.data_end
        value = pd.Timestamp(value)
        return min(max(value, self.data_start), self.data_end)

    def _reset_date_range(self, _event=None):
        self.date_range.value = (
            self.data_start.normalize().to_pydatetime(),
            self.data_end.normalize().to_pydatetime(),
        )

    def _selected_bounds(self) -> tuple[pd.Timestamp, pd.Timestamp]:
        value = self.date_range.value
        if not value or len(value) != 2:
            return self.data_start, self.data_end

        start = pd.Timestamp(value[0])
        end = pd.Timestamp(value[1])

        # The picker works at day resolution.  Treat the end date as
        # inclusive, i.e. through the end of that day.
        if end == end.normalize():
            end = end + pd.Timedelta(days=1) - pd.Timedelta(nanoseconds=1)

        if end < start:
            start, end = end, start
        return start, end

    def _selected_series(self, name: str) -> pd.Series:
        start, end = self._selected_bounds()
        series = self.series.get(name, pd.Series(dtype=float))
        return series.loc[start:end]

    def _selected_time_count(self) -> int:
        start, end = self._selected_bounds()
        return int(((self.time >= start) & (self.time <= end)).sum())

    def _selected_period_label(self) -> str:
        start, end = self._selected_bounds()
        end_display = end - pd.Timedelta(nanoseconds=1)
        if start.date() == end_display.date():
            return f"{start:%Y-%m-%d}"
        return f"{start:%Y-%m-%d} – {end_display:%Y-%m-%d}"

    def _expected_time_count(self) -> int:
        start, end = self._selected_bounds()
        seconds = (end - start).total_seconds()
        if seconds < 0:
            return 0
        return int(math.floor(seconds / self.step_seconds)) + 1

    def _preferred_series(self, *names: str) -> pd.Series:
        for name in names:
            series = self._selected_series(name)
            if not series.empty:
                return series
        return pd.Series(dtype=float)

    def _preferred_info(self, *names: str) -> VariableInfo | None:
        for name in names:
            for info in self.infos:
                if info.name == name:
                    return info
        return None

    def _wind_series(self) -> tuple[pd.Series, str]:
        wind = self._selected_series("WIND")
        if not wind.empty:
            info = self._preferred_info("WIND")
            return wind, info.units if info else "m/s"

        u = self._selected_series("u10")
        v = self._selected_series("v10")
        if not u.empty and not v.empty:
            aligned = pd.concat([u, v], axis=1, keys=["u", "v"]).dropna()
            speed = np.sqrt(aligned["u"] ** 2 + aligned["v"] ** 2)
            speed.name = "WIND"
            return speed, "m/s"

        return pd.Series(dtype=float), "m/s"

    # -- KPI cards ---------------------------------------------------------

    @staticmethod
    def _kpi_card(
        name: str,
        value,
        unit: str,
        color: str,
        decimals: int = 1,
    ):
        if value is None or not np.isfinite(value):
            value = np.nan
        return pn.indicators.Number(
            name=f"{name} [{unit}]" if unit else name,
            value=value,
            format=f"{{value:.{decimals}f}}",
            nan_format="—",
            default_color=color,
            font_size="22pt",
            title_size="11pt",
            width=185,
            height=105,
        )

    def _build_kpis(self, _date_range_value=None):
        precip = self._selected_series("PRECTmms")
        precip_info = self._preferred_info("PRECTmms")
        if precip_info is not None and precip_info.amount_unit:
            total_precip = _integrate(
                precip,
                self.step_seconds,
                scale=precip_info.amount_factor,
            )
            total_precip_unit = precip_info.amount_unit
            total_column = f"Total [{precip_info.amount_unit}]"
            daily_precip = _aggregate_stats(
                precip,
                "D",
                self.step_seconds,
                include_total=True,
                amount_factor=precip_info.amount_factor,
                total_label=total_column,
            )
        else:
            total_precip = None
            total_precip_unit = "mm"
            total_column = ""
            daily_precip = _aggregate_stats(
                precip, "D", self.step_seconds
            )

        if daily_precip.empty or not total_column or total_column not in daily_precip:
            rainy_days = None
            max_daily_precip = None
        else:
            daily_totals = daily_precip[total_column].dropna()
            rainy_days = (
                int((daily_totals >= 0.1).sum())
                if not daily_totals.empty
                else 0
            )
            max_daily_precip = _safe_max(daily_totals.to_numpy())

        temp = self._preferred_series("TBOT", "t2m")
        temp_info = self._preferred_info("TBOT", "t2m")
        temp_values = temp.to_numpy(dtype=float)
        temp_unit = temp_info.units if temp_info else ""

        wind, wind_unit = self._wind_series()
        pressure = self._preferred_series("PSRF")
        pressure_info = self._preferred_info("PSRF")
        pressure_values = pressure.to_numpy(dtype=float)
        pressure_unit = pressure_info.units if pressure_info else ""

        humidity = self._preferred_series("QBOT", "q2m", "SHUM", "RH")
        humidity_info = self._preferred_info("QBOT", "q2m", "SHUM", "RH")
        humidity_values = humidity.to_numpy(dtype=float)
        humidity_unit = humidity_info.units if humidity_info else ""

        fsds = self._selected_series("FSDS")
        fsds_info = self._preferred_info("FSDS")
        if fsds_info is not None and fsds_info.amount_unit:
            shortwave_value = _integrate(
                fsds,
                self.step_seconds,
                scale=fsds_info.amount_factor,
            )
            shortwave_unit = fsds_info.amount_unit
            shortwave_name = "Total shortwave"
        else:
            shortwave_value = _safe_mean(fsds.to_numpy(dtype=float))
            shortwave_unit = fsds_info.units if fsds_info else ""
            shortwave_name = "Mean shortwave"

        flds = self._selected_series("FLDS")
        flds_info = self._preferred_info("FLDS")
        flds_unit = flds_info.units if flds_info else ""

        actual_count = self._selected_time_count()
        expected_count = self._expected_time_count()
        completeness = (
            100.0 * actual_count / expected_count if expected_count else None
        )
        completeness = min(completeness, 100.0) if completeness is not None else None

        cards = [
            self._kpi_card(
                "Total precipitation",
                total_precip,
                total_precip_unit,
                "#0b7285",
                1,
            ),
            self._kpi_card("Rainy days", rainy_days, "days", "#2b8a3e", 0),
            self._kpi_card(
                "Max daily precipitation", max_daily_precip, "mm", "#2b8a3e", 1
            ),
            self._kpi_card(
                "Mean temperature",
                _safe_mean(temp_values),
                temp_unit,
                "#c92a2a",
                1,
            ),
            self._kpi_card(
                "Min temperature",
                _safe_min(temp_values),
                temp_unit,
                "#c92a2a",
                1,
            ),
            self._kpi_card(
                "Max temperature",
                _safe_max(temp_values),
                temp_unit,
                "#c92a2a",
                1,
            ),
            self._kpi_card(
                "Mean wind", _safe_mean(wind.to_numpy(dtype=float)),
                wind_unit, "#5f3dc4", 1,
            ),
            self._kpi_card(
                "Max wind", _safe_max(wind.to_numpy(dtype=float)),
                wind_unit, "#5f3dc4", 1,
            ),
            self._kpi_card(
                "Mean pressure",
                _safe_mean(pressure_values),
                pressure_unit,
                "#1864ab",
                0,
            ),
            self._kpi_card(
                "Mean humidity",
                _safe_mean(humidity_values),
                humidity_unit,
                "#0c8599",
                1,
            ),
            self._kpi_card(
                shortwave_name,
                shortwave_value,
                shortwave_unit,
                "#e67700",
                1,
            ),
            self._kpi_card(
                "Mean longwave",
                _safe_mean(flds.to_numpy(dtype=float)),
                flds_unit,
                "#e67700",
                0,
            ),
            self._kpi_card(
                "Data completeness", completeness, "%", "#495057", 1
            ),
        ]

        return pn.FlexBox(
            *cards,
            flex_wrap="wrap",
            sizing_mode="stretch_width",
        )

    # -- header ------------------------------------------------------------

    def _build_header(self, _date_range_value=None):
        lat, lon = _location_info(self.ds)
        source = _dataset_source(self.ds)
        if lat is not None and lon is not None:
            location = f"{lat:.3f}°N, {lon:.3f}°E"
        else:
            location = "location not available"

        zbot = self.ds["ZBOT"] if "ZBOT" in self.ds else None
        height = ""
        if zbot is not None:
            height_value = _safe_mean(zbot.values)
            if height_value is not None:
                height = f"ZBOT {height_value:.1f} m"

        details = [
            html.escape(location),
            html.escape(self._selected_period_label()),
            f"{len(self.files)} file(s)",
            f"{self._selected_time_count():,} time steps",
            f"step {self.step_seconds / 60:.0f} min",
        ]
        if source:
            details.append(html.escape(source))
        if height:
            details.append(html.escape(height))

        detail_text = " · ".join(part for part in details if part)
        return pn.pane.HTML(
            f"""
            <div style="padding: 4px 0 10px 0;">
              <div style="font-size: 1.55rem; font-weight: 700;">
                eCLM Forcing Dashboard
              </div>
              <div style="color: #495057; font-size: 0.95rem;">
                {detail_text}
              </div>
            </div>
            """
        )

    # -- overview figure ---------------------------------------------------

    def _visible_infos(self, show_derived: bool):
        if show_derived:
            return self.infos
        return [info for info in self.infos if info.category != "derived"]

    def _build_overview(
        self,
        _date_range_value=None,
        aggregation: str = "Daily",
        show_raw: bool = True,
        show_derived: bool = True,
    ):
        infos = self._visible_infos(show_derived)
        if not infos:
            return pn.pane.Markdown(
                "No time-dependent variables are available for the selected "
                "display options."
            )

        freq = _freq_for(aggregation)
        cols = 2 if len(infos) > 1 else 1
        rows = math.ceil(len(infos) / cols)
        titles = []
        for idx in range(rows * cols):
            if idx < len(infos):
                info = infos[idx]
                titles.append(
                    f"{info.name}: {info.long_name}"
                    + (f" [{info.units}]" if info.units else "")
                )
            else:
                titles.append("")

        fig = make_subplots(
            rows=rows,
            cols=cols,
            subplot_titles=titles,
            vertical_spacing=0.07,
            horizontal_spacing=0.08,
        )

        for idx, info in enumerate(infos):
            row = idx // cols + 1
            col = idx % cols + 1
            series = self._selected_series(info.name)
            color = PLOT_COLORS[idx % len(PLOT_COLORS)]
            show_legend = idx == 0

            if show_raw and not series.empty:
                fig.add_trace(
                    go.Scattergl(
                        x=series.index,
                        y=series.to_numpy(dtype=float),
                        mode="lines",
                        name="Raw",
                        line=dict(color="rgba(90, 90, 90, 0.55)", width=1),
                        showlegend=show_legend,
                        hovertemplate=(
                            "%{x|%Y-%m-%d %H:%M}<br>"
                            "%{y:.4g} " + info.units + "<extra>Raw</extra>"
                        ),
                    ),
                    row=row,
                    col=col,
                )

            if freq and not series.empty:
                aggregated = _aggregate_mean(series, freq)
                fig.add_trace(
                    go.Scatter(
                        x=aggregated.index,
                        y=aggregated.to_numpy(dtype=float),
                        mode="lines+markers",
                        name=f"{aggregation} mean",
                        line=dict(color=color, width=2.2),
                        marker=dict(size=3.5),
                        showlegend=show_legend,
                        hovertemplate=(
                            "%{x|%Y-%m-%d}<br>"
                            "%{y:.4g} " + info.units
                            + f"<extra>{aggregation} mean</extra>"
                        ),
                    ),
                    row=row,
                    col=col,
                )

            fig.update_yaxes(
                title_text=info.units,
                title_font=dict(size=10),
                row=row,
                col=col,
                showgrid=True,
                gridcolor="rgba(0, 0, 0, 0.08)",
                zeroline=False,
            )

        # Hide unused axes in the last row.
        for idx in range(len(infos), rows * cols):
            row = idx // cols + 1
            col = idx % cols + 1
            fig.update_xaxes(visible=False, row=row, col=col)
            fig.update_yaxes(visible=False, row=row, col=col)

        fig.update_xaxes(
            showgrid=True,
            gridcolor="rgba(0, 0, 0, 0.06)",
            zeroline=False,
        )
        fig.update_layout(
            height=max(500, rows * 235),
            margin=dict(l=55, r=20, t=70, b=45),
            template="plotly_white",
            hovermode="x unified",
            legend=dict(
                orientation="h",
                yanchor="bottom",
                y=1.015,
                xanchor="right",
                x=1,
            ),
            title=None,
        )

        if aggregation == "Raw only":
            note = "Thin line: raw time series."
        else:
            note = (
                f"Thin line: raw time series; thick line: "
                f"{AGGREGATION_LABELS[aggregation]} mean."
            )
        precip_info = self._preferred_info("PRECTmms")
        if precip_info is not None:
            amount_unit = precip_info.amount_unit or "mm"
            note += (
                f" Precipitation is shown as a rate in {precip_info.units}; "
                f"its daily mean equals the daily total in {amount_unit}. "
                "Integrated totals are shown in the KPI cards and aggregated "
                "tables."
            )

        return pn.Column(
            pn.pane.Markdown(f"**{note}**"),
            pn.pane.Plotly(
                fig,
                config={"responsive": True, "displaylogo": False},
                sizing_mode="stretch_width",
            ),
            sizing_mode="stretch_width",
        )

    # -- variable detail ---------------------------------------------------

    def _build_detail(
        self,
        _date_range_value=None,
        variable: str | None = None,
        aggregation: str = "Daily",
    ):
        if not variable or variable not in self.series:
            return pn.pane.Markdown("Select a variable.")

        info = next(info for info in self.infos if info.name == variable)
        series = self._selected_series(variable)
        freq = _freq_for(aggregation)
        agg_label = AGGREGATION_LABELS.get(aggregation, "")

        if freq:
            fig = make_subplots(
                rows=1,
                cols=2,
                subplot_titles=(
                    "Raw time series",
                    f"{agg_label.capitalize()} mean",
                ),
                horizontal_spacing=0.08,
            )
        else:
            fig = make_subplots(
                rows=1,
                cols=1,
                subplot_titles=("Raw time series",),
            )

        fig.add_trace(
            go.Scattergl(
                x=series.index,
                y=series.to_numpy(dtype=float),
                mode="lines",
                name="Raw",
                line=dict(color=PLOT_COLORS[0], width=1.2),
                hovertemplate=(
                    "%{x|%Y-%m-%d %H:%M}<br>"
                    "%{y:.4g} " + info.units + "<extra></extra>"
                ),
            ),
            row=1,
            col=1,
        )
        fig.update_yaxes(
            title_text=info.units,
            row=1,
            col=1,
            showgrid=True,
            gridcolor="rgba(0, 0, 0, 0.08)",
            zeroline=False,
        )
        fig.update_xaxes(
            showgrid=True,
            gridcolor="rgba(0, 0, 0, 0.06)",
            zeroline=False,
            rangeselector=dict(
                buttons=[
                    dict(count=1, label="1d", step="day", stepmode="backward"),
                    dict(count=7, label="7d", step="day", stepmode="backward"),
                    dict(count=1, label="1m", step="month", stepmode="backward"),
                    dict(step="all", label="all"),
                ]
            ),
            row=1,
            col=1,
        )

        if freq:
            aggregated = _aggregate_mean(series, freq)
            fig.add_trace(
                go.Scatter(
                    x=aggregated.index,
                    y=aggregated.to_numpy(dtype=float),
                    mode="lines+markers",
                    name=f"{aggregation} mean",
                    line=dict(color=PLOT_COLORS[1], width=2.2),
                    marker=dict(size=5),
                    hovertemplate=(
                        "%{x|%Y-%m-%d}<br>"
                        "%{y:.4g} " + info.units
                        + f"<extra>{aggregation} mean</extra>"
                    ),
                ),
                row=1,
                col=2,
            )
            fig.update_yaxes(
                title_text=info.units,
                row=1,
                col=2,
                showgrid=True,
                gridcolor="rgba(0, 0, 0, 0.08)",
                zeroline=False,
            )
            fig.update_xaxes(
                showgrid=True,
                gridcolor="rgba(0, 0, 0, 0.06)",
                zeroline=False,
                row=1,
                col=2,
            )

        fig.update_layout(
            height=450,
            margin=dict(l=55, r=20, t=55, b=45),
            template="plotly_white",
            hovermode="x unified",
            showlegend=False,
            title=None,
        )

        content: list = [
            pn.pane.Markdown(
                f"**{info.name}** — {info.long_name}"
                + (f" [{info.units}]" if info.units else "")
                + f" · {self._selected_period_label()}"
            ),
            pn.pane.Plotly(
                fig,
                config={"responsive": True, "displaylogo": False},
                sizing_mode="stretch_width",
            ),
        ]

        if freq:
            include_total = info.amount_unit == "mm"
            stats = _aggregate_stats(
                series,
                freq,
                self.step_seconds,
                include_total=include_total,
                amount_factor=info.amount_factor,
                total_label=(
                    f"Total [{info.amount_unit}]" if include_total else "Total"
                ),
            )
            content.append(self._table_pane(stats, info, aggregation))

        return pn.Column(*content, sizing_mode="stretch_width")

    # -- aggregated tables -------------------------------------------------

    def _format_stats_table(
        self, stats: pd.DataFrame, info: VariableInfo
    ) -> pd.DataFrame:
        if stats.empty:
            return stats

        display = stats.reset_index()
        display["Period"] = pd.to_datetime(display["Period"]).dt.strftime(
            "%Y-%m-%d"
        )
        rename = {}
        for column in ("Mean", "Min", "Max"):
            if column in display:
                rename[column] = (
                    f"{column} [{info.units}]" if info.units else column
                )
        display = display.rename(columns=rename)
        numeric_columns = display.select_dtypes(include=[np.number]).columns
        display[numeric_columns] = display[numeric_columns].round(4)
        return display

    def _table_pane(
        self,
        stats: pd.DataFrame,
        info: VariableInfo,
        aggregation: str,
    ):
        if stats.empty:
            return pn.pane.Markdown("No data in the selected period.")

        display = self._format_stats_table(stats, info)
        table = pn.widgets.Tabulator(
            display,
            show_index=False,
            pagination="local",
            page_size=15,
            sizing_mode="stretch_width",
            header_filters=False,
        )
        csv_bytes = stats.to_csv().encode("utf-8")
        download = pn.widgets.FileDownload(
            file=io.BytesIO(csv_bytes),
            filename=(
                f"{info.name}_{aggregation.lower()}_"
                f"{self._selected_period_label().replace(' ', '_')}.csv"
            ),
            label="Download CSV",
            button_type="default",
            width=160,
        )
        return pn.Column(
            pn.pane.Markdown(f"**{aggregation} values — {info.name}**"),
            table,
            download,
            sizing_mode="stretch_width",
        )

    def _build_tables(
        self,
        _date_range_value=None,
        variable: str | None = None,
    ):
        if not variable or variable not in self.series:
            return pn.pane.Markdown("Select a variable.")

        info = next(info for info in self.infos if info.name == variable)
        series = self._selected_series(variable)
        include_total = info.amount_unit == "mm"
        total_label = (
            f"Total [{info.amount_unit}]" if include_total else "Total"
        )
        tabs = []
        for aggregation, freq in AGGREGATION_FREQS.items():
            stats = _aggregate_stats(
                series,
                freq,
                self.step_seconds,
                include_total=include_total,
                amount_factor=info.amount_factor,
                total_label=total_label,
            )
            tabs.append(
                (
                    aggregation,
                    self._table_pane(stats, info, aggregation),
                )
            )

        return pn.Tabs(*tabs, dynamic=True)

    # -- data quality ------------------------------------------------------

    def _build_quality(self, _date_range_value=None):
        start, end = self._selected_bounds()
        selected_times = self.time[(self.time >= start) & (self.time <= end)]
        diffs = _time_diffs_seconds(selected_times)
        gap_count = int((diffs > self.step_seconds * 1.5).sum())
        duplicate_count = int(selected_times.duplicated().sum())

        rows = []
        for info in self.infos:
            series = self._selected_series(info.name)
            values = series.to_numpy(dtype=float)
            finite = np.isfinite(values)
            finite_values = values[finite]
            rows.append(
                {
                    "Variable": info.name,
                    "Long name": info.long_name,
                    "Input units": info.unit_in,
                    "Units": info.units,
                    "N": int(values.size),
                    "Missing/NaN": int((~finite).sum()),
                    "Min": _safe_min(finite_values),
                    "Max": _safe_max(finite_values),
                    "Mean": _safe_mean(finite_values),
                    "Constant": bool(
                        finite_values.size > 1
                        and np.nanmax(finite_values) == np.nanmin(finite_values)
                    ),
                }
            )

        expected_count = self._expected_time_count()
        present_count = self._selected_time_count()
        missing_count = max(0, expected_count - present_count)
        summary = (
            f"**Selected period:** {self._selected_period_label()}  \n"
            f"**Expected time steps:** {expected_count:,}  \n"
            f"**Present time steps:** {present_count:,}  \n"
            f"**Missing expected steps:** {missing_count:,}  \n"
            f"**Internal gaps (> 1.5 × nominal step):** {gap_count}  \n"
            f"**Duplicate timestamps:** {duplicate_count}"
        )

        negative_lines = []
        for name in ("FSDS", "FLDS", "PRECTmms"):
            series = self._selected_series(name)
            if not series.empty:
                negative = int((series < 0).sum())
                if negative:
                    negative_lines.append(
                        f"- **{name}:** {negative} negative value(s)"
                    )
        if negative_lines:
            negative_text = "\n".join(negative_lines)
        else:
            negative_text = "No negative values found in FSDS, FLDS or PRECTmms."

        table = pn.widgets.Tabulator(
            pd.DataFrame(rows),
            show_index=False,
            pagination="local",
            page_size=20,
            sizing_mode="stretch_width",
            header_filters=False,
        )

        return pn.Column(
            pn.pane.Markdown(summary),
            pn.pane.Markdown(negative_text),
            table,
            sizing_mode="stretch_width",
        )

    # -- application layout ------------------------------------------------

    def _file_summary(self) -> str:
        lines = ["### Files"]
        for path in self.files:
            lines.append(f"- `{path.name}`")
        lines.append("")
        lines.append(
            f"Full data range: {self.data_start:%Y-%m-%d %H:%M} – "
            f"{self.data_end:%Y-%m-%d %H:%M}"
        )
        return "\n".join(lines)

    def _build_app(self):
        sidebar = pn.Column(
            pn.pane.Markdown("### Selection"),
            self.date_range,
            self.reset_button,
            pn.layout.Divider(),
            pn.pane.Markdown("### Display"),
            self.aggregation,
            self.show_raw,
            self.show_derived,
            pn.layout.Divider(),
            pn.pane.Markdown("### Variable"),
            self.detail_variable,
            pn.layout.Divider(),
            pn.pane.Markdown(self._file_summary()),
            width=300,
            sizing_mode="stretch_height",
        )

        overview = pn.Column(
            pn.bind(
                self._build_overview,
                self.date_range,
                self.aggregation,
                self.show_raw,
                self.show_derived,
            ),
            sizing_mode="stretch_width",
        )
        detail = pn.Column(
            pn.bind(
                self._build_detail,
                self.date_range,
                self.detail_variable,
                self.aggregation,
            ),
            sizing_mode="stretch_width",
        )
        tables = pn.Column(
            pn.bind(
                self._build_tables,
                self.date_range,
                self.detail_variable,
            ),
            sizing_mode="stretch_width",
        )
        quality = pn.Column(
            pn.bind(self._build_quality, self.date_range),
            sizing_mode="stretch_width",
        )

        tabs = pn.Tabs(
            ("Overview", overview),
            ("Variable detail", detail),
            ("Aggregated tables", tables),
            ("Data quality", quality),
            dynamic=True,
        )

        return pn.template.FastListTemplate(
            title="eCLM Forcing Dashboard",
            sidebar=[sidebar],
            main=[
                pn.Column(
                    pn.bind(self._build_header, self.date_range),
                    pn.bind(self._build_kpis, self.date_range),
                    tabs,
                    sizing_mode="stretch_width",
                )
            ],
            header_background="#1f4e79",
            accent_base_color="#1f77b4",
            main_max_width="1500px",
            sidebar_width=320,
        )


# ---------------------------------------------------------------------------
# Command-line entry point
# ---------------------------------------------------------------------------


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Interactive eCLM atmospheric forcing dashboard with Plotly "
            "time series, aggregates and diagnostics."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "forcing_files",
        nargs="*",
        help="Path(s) to forcing NetCDF file(s)",
    )
    parser.add_argument(
        "--dir",
        dest="forcing_dir",
        default=None,
        help="Directory containing forcing NetCDF files",
    )
    parser.add_argument(
        "--pattern",
        default="*.nc",
        help="Glob pattern used with --dir (default: *.nc)",
    )
    parser.add_argument(
        "--start",
        default=None,
        help="Initial start date (YYYY-MM-DD)",
    )
    parser.add_argument(
        "--end",
        default=None,
        help="Initial end date, inclusive (YYYY-MM-DD)",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=5006,
        help="Port for the Panel server (default: 5006)",
    )
    parser.add_argument(
        "--address",
        default=None,
        help="Address for the Panel server",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not open a browser window when serving",
    )
    parser.add_argument(
        "--save",
        default=None,
        metavar="HTML",
        help="Save a standalone HTML dashboard instead of serving",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)

    try:
        paths = _resolve_input_files(
            args.forcing_files, args.forcing_dir, args.pattern
        )

        start = _parse_timestamp(args.start, is_end=False) if args.start else None
        end = _parse_timestamp(args.end, is_end=True) if args.end else None
        paths = _filter_paths_by_period(paths, start, end)
        if not paths:
            raise ValueError(
                "No forcing files intersect the requested date range."
            )

        print(f"Loading {len(paths)} forcing file(s):")
        for path in paths:
            print(f"  {path}")

        ds = load_forcing_files(paths)
        if "time" not in ds:
            raise ValueError("The forcing data has no 'time' coordinate.")

        dashboard = ForcingDashboard(ds, paths, start, end)
        print(
            f"Data range: {dashboard.data_start:%Y-%m-%d %H:%M} – "
            f"{dashboard.data_end:%Y-%m-%d %H:%M}"
        )

        if args.save:
            output = Path(args.save).expanduser()
            output.parent.mkdir(parents=True, exist_ok=True)
            dashboard.app.save(
                str(output), title="eCLM Forcing Dashboard"
            )
            print(f"Dashboard saved to: {output}")
            return 0

        print(f"Serving dashboard at http://localhost:{args.port}")
        pn.serve(
            dashboard.app,
            port=args.port,
            address=args.address,
            show=not args.no_browser,
            title="eCLM Forcing Dashboard",
            verbose=True,
        )
        return 0
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
