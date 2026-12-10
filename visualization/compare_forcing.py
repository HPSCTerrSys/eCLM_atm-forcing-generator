#!/usr/bin/env python3
"""
Visual comparison of two eCLM atmospheric forcing file sets.

The script creates an interactive HTML report with:
  - key comparison metrics,
  - raw time series for both sets,
  - difference time series,
  - daily/weekly/monthly aggregated comparisons,
  - distribution and 1:1 scatter comparisons,
  - regional difference maps when the input contains a horizontal grid.

A file set may contain one file or several consecutive monthly files.
Directories are expanded using --pattern (default: *.nc).

Usage:
    compare_forcing.py FILE_A.nc FILE_B.nc
    compare_forcing.py DIR_A DIR_B --label-a control --label-b experiment
    compare_forcing.py --a a/2026-01.nc a/2026-02.nc
                       --b b/2026-01.nc b/2026-02.nc
                       --label-a control --label-b perturbed
    compare_forcing.py DIR_A DIR_B --var TBOT FSDS --aggregation all

The report is written to an HTML file; individual interactive figures are
also written to a companion *_figures/ directory.
"""

from __future__ import annotations

import argparse
import html
import math
import re
import sys
from datetime import datetime
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.offline as plotly_offline
from plotly.subplots import make_subplots

# Reuse the forcing-set loading and time handling from the text diff tool.
try:
    from diff_forcing import _load_side, _resolve_side, _time_index
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from diff_forcing import _load_side, _resolve_side, _time_index

COLOR_A = "#1f77b4"
COLOR_B = "#ff7f0e"
COLOR_DIFF = "#c92a2a"
COLOR_GRID = "rgba(0, 0, 0, 0.08)"

STANDARD_VARIABLES = [
    "FSDS", "FSDSdif", "FSDSdir", "FLDS", "PRECTmms", "PSRF",
    "RH", "SHUM", "QBOT", "TDEW", "TBOT", "WIND",
]
DERIVED_VARIABLES = ["t2m", "d2m", "q2m", "u10", "v10"]

AGGREGATION_FREQS = {
    "daily": "D",
    "weekly": "W-MON",
    "monthly": "MS",
}

SPATIAL_DIMS = {"nj", "ni", "lat", "lon", "lsmlat", "lsmlon"}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def _slug(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", text.strip())
    return cleaned.strip("_") or "comparison"


def _default_label(
    specs: Sequence[str], paths: Sequence[Path], side: str = "A"
) -> str:
    if len(specs) == 1:
        path = Path(specs[0]).expanduser()
        return path.stem if path.is_file() else path.name
    parents = {path.parent.name for path in paths if path.parent.name}
    if len(parents) == 1:
        return parents.pop()
    return f"set_{side}"


def _variable_order(ds) -> list[str]:
    names = [
        name for name in ds.data_vars
        if "time" in ds[name].dims
    ]
    order = {name: idx for idx, name in enumerate(STANDARD_VARIABLES)}
    order.update({name: idx + 100 for idx, name in enumerate(DERIVED_VARIABLES)})
    return sorted(names, key=lambda name: (order.get(name, 200), name))


def _metadata(ds) -> dict:
    lat = lon = None
    for lat_name, lon_name in (
        ("lat", "lon"),
        ("latitude", "longitude"),
        ("yc", "xc"),
    ):
        if lat_name in ds and lon_name in ds:
            lat = float(np.asarray(ds[lat_name].values).flatten()[0])
            lon = float(np.asarray(ds[lon_name].values).flatten()[0])
            break

    source = ""
    for key in ("institution", "author", "source", "contact"):
        if ds.attrs.get(key):
            source = str(ds.attrs[key])
            break

    zbot = None
    if "ZBOT" in ds:
        zbot = float(np.nanmean(np.asarray(ds["ZBOT"].values, dtype=float)))

    return {"lat": lat, "lon": lon, "source": source, "zbot": zbot}


def _has_spatial_grid(ds) -> bool:
    return any(
        dim in ds.sizes and ds.sizes[dim] > 1 for dim in SPATIAL_DIMS
    )


def _spatial_reduce(var):
    spatial_dims = [dim for dim in var.dims if dim in SPATIAL_DIMS]
    if spatial_dims:
        var = var.mean(dim=spatial_dims, skipna=True)
    return var.squeeze(drop=True)


def _series(ds, name: str, common_times) -> pd.Series:
    var = ds[name]
    if "time" in var.dims:
        var = var.sel(time=common_times)
    var = _spatial_reduce(var)
    if var.ndim != 1 or "time" not in var.dims:
        return pd.Series(dtype=float)

    series = var.to_pandas()
    if not isinstance(series.index, pd.DatetimeIndex):
        series.index = pd.to_datetime(series.index)
    series = series[~series.index.duplicated(keep="first")].sort_index()
    return series.astype(float)


def _step_seconds(index: pd.DatetimeIndex, fallback: float = 3600.0) -> float:
    if len(index) < 2:
        return fallback
    diffs = np.diff(index.asi8) / 1e9
    diffs = diffs[diffs > 0]
    if not len(diffs):
        return fallback
    return float(np.median(diffs))


def _integrate(series: pd.Series, step_seconds: float) -> float | None:
    if series.empty:
        return None
    n = len(series)
    weights = np.full(n, step_seconds, dtype=float)
    if n > 1:
        diffs = np.diff(series.index.asi8) / 1e9
        diffs = np.where(diffs > 0, diffs, step_seconds)
        weights[:-1] = diffs
        weights[-1] = diffs[-1]
    return float(np.nansum(series.to_numpy(dtype=float) * weights))


def _mean_field(ds, name: str, common_times):
    var = ds[name]
    if "time" not in var.dims:
        return None
    var = var.sel(time=common_times)
    spatial_dims = [dim for dim in var.dims if dim in SPATIAL_DIMS]
    if not spatial_dims:
        return None
    extra_dims = [
        dim for dim in var.dims if dim not in SPATIAL_DIMS and dim != "time"
    ]
    if extra_dims:
        var = var.mean(dim=extra_dims, skipna=True)
    return var.mean(dim="time", skipna=True)


def _map_coordinates(ds, field):
    """Return 1-D x/y coordinates for a 2-D field, or index arrays."""
    n_j, n_i = field.shape[-2], field.shape[-1]

    for lat_name, lon_name in (
        ("lat", "lon"),
        ("latitude", "longitude"),
        ("yc", "xc"),
    ):
        if lat_name not in ds or lon_name not in ds:
            continue
        lat = np.asarray(ds[lat_name].values, dtype=float)
        lon = np.asarray(ds[lon_name].values, dtype=float)
        if lat.ndim == 1 and lon.ndim == 1:
            if len(lat) == n_j and len(lon) == n_i:
                return lon, lat
        elif lat.ndim == 2 and lon.ndim == 2 and lat.shape == field.shape:
            if (
                np.allclose(lon, lon[0:1, :], equal_nan=True)
                and np.allclose(lat, lat[:, 0:1], equal_nan=True)
            ):
                return lon[0, :], lat[:, 0]
    return np.arange(n_i), np.arange(n_j)


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------


def _metrics(sa: pd.Series, sb: pd.Series) -> dict:
    both = pd.concat([sa, sb], axis=1, keys=["a", "b"]).dropna()
    n = len(both)
    if n == 0:
        return {
            "n": 0,
            "mean_a": None,
            "mean_b": None,
            "bias": None,
            "rmse": None,
            "mae": None,
            "corr": None,
        }

    a = both["a"].to_numpy(dtype=float)
    b = both["b"].to_numpy(dtype=float)
    diff = b - a
    corr = None
    if n > 1 and np.std(a) > 0 and np.std(b) > 0:
        corr = float(np.corrcoef(a, b)[0, 1])
    return {
        "n": n,
        "mean_a": float(np.mean(a)),
        "mean_b": float(np.mean(b)),
        "bias": float(np.mean(diff)),
        "rmse": float(np.sqrt(np.mean(diff ** 2))),
        "mae": float(np.mean(np.abs(diff))),
        "corr": corr,
    }


def _metric_table_rows(ds_a, ds_b, names, common_times, step_seconds):
    rows = []
    for name in names:
        sa = _series(ds_a, name, common_times)
        sb = _series(ds_b, name, common_times)
        metrics = _metrics(sa, sb)
        units = ds_a[name].attrs.get("units", "")
        if name == "PRECTmms":
            total_a = _integrate(sa, step_seconds)
            total_b = _integrate(sb, step_seconds)
        elif name == "FSDS":
            total_a = _integrate(sa, step_seconds)
            total_b = _integrate(sb, step_seconds)
            if total_a is not None:
                total_a /= 3.6e6
            if total_b is not None:
                total_b /= 3.6e6
        else:
            total_a = total_b = None
        rows.append({
            "name": name,
            "units": units,
            "metrics": metrics,
            "total_a": total_a,
            "total_b": total_b,
        })
    return rows


def _fmt(value, digits=4):
    if value is None or not np.isfinite(value):
        return "—"
    return f"{value:.{digits}g}"


def _metric_table_html(rows, label_a, label_b):
    html_rows = []
    for row in rows:
        metrics = row["metrics"]
        html_rows.append(
            "<tr>"
            f"<td><code>{html.escape(row['name'])}</code></td>"
            f"<td>{html.escape(row['units'])}</td>"
            f"<td>{metrics['n']:,}</td>"
            f"<td>{_fmt(metrics['mean_a'])}</td>"
            f"<td>{_fmt(metrics['mean_b'])}</td>"
            f"<td>{_fmt(metrics['bias'])}</td>"
            f"<td>{_fmt(metrics['rmse'])}</td>"
            f"<td>{_fmt(metrics['mae'])}</td>"
            f"<td>{_fmt(metrics['corr'], 3)}</td>"
            "</tr>"
        )

    return (
        "<table class=\"metrics-table\">"
        "<thead><tr>"
        "<th>Variable</th><th>Units</th><th>N</th>"
        f"<th>Mean {html.escape(label_a)}</th>"
        f"<th>Mean {html.escape(label_b)}</th>"
        "<th>Bias</th><th>RMSE</th><th>MAE</th><th>Correlation</th>"
        "</tr></thead><tbody>"
        + "".join(html_rows)
        + "</tbody></table>"
    )


# ---------------------------------------------------------------------------
# Plotly figures
# ---------------------------------------------------------------------------


def _empty_figure(message: str):
    fig = go.Figure()
    fig.add_annotation(
        text=message,
        x=0.5,
        y=0.5,
        xref="paper",
        yref="paper",
        showarrow=False,
        font=dict(size=14, color="#666"),
    )
    fig.update_layout(
        template="plotly_white",
        height=300,
        margin=dict(l=20, r=20, t=40, b=20),
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
    )
    return fig


def _finish_subplot_figure(fig, rows, height_per_row=220):
    fig.update_xaxes(
        showgrid=True,
        gridcolor=COLOR_GRID,
        zeroline=False,
    )
    fig.update_yaxes(
        showgrid=True,
        gridcolor=COLOR_GRID,
        zeroline=False,
    )
    fig.update_layout(
        height=max(500, rows * height_per_row),
        margin=dict(l=55, r=20, t=65, b=45),
        template="plotly_white",
        hovermode="x unified",
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.015,
            xanchor="right",
            x=1,
        ),
    )
    return fig


def _timeseries_figure(ds_a, ds_b, names, common_times, label_a, label_b):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    cols = 2 if len(names) > 1 else 1
    rows = math.ceil(len(names) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(names):
            name = names[idx]
            units = ds_a[name].attrs.get("units", "")
            titles.append(f"{name} [{units}]" if units else name)
        else:
            titles.append("")

    fig = make_subplots(
        rows=rows,
        cols=cols,
        subplot_titles=titles,
        vertical_spacing=0.07,
        horizontal_spacing=0.08,
    )

    for idx, name in enumerate(names):
        row = idx // cols + 1
        col = idx % cols + 1
        sa = _series(ds_a, name, common_times)
        sb = _series(ds_b, name, common_times)
        units = ds_a[name].attrs.get("units", "")
        show_legend = idx == 0

        fig.add_trace(
            go.Scattergl(
                x=sa.index,
                y=sa.to_numpy(dtype=float),
                mode="lines",
                name=label_a,
                line=dict(color=COLOR_A, width=1.2),
                showlegend=show_legend,
                hovertemplate=(
                    "%{x|%Y-%m-%d %H:%M}<br>"
                    "%{y:.4g} " + units + "<extra>" + label_a + "</extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.add_trace(
            go.Scattergl(
                x=sb.index,
                y=sb.to_numpy(dtype=float),
                mode="lines",
                name=label_b,
                line=dict(color=COLOR_B, width=1.2),
                showlegend=show_legend,
                hovertemplate=(
                    "%{x|%Y-%m-%d %H:%M}<br>"
                    "%{y:.4g} " + units + "<extra>" + label_b + "</extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text=units,
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(names), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows)


def _difference_figure(ds_a, ds_b, names, common_times, label_a, label_b):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    cols = 2 if len(names) > 1 else 1
    rows = math.ceil(len(names) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(names):
            name = names[idx]
            units = ds_a[name].attrs.get("units", "")
            titles.append(f"Δ {name} [{units}]" if units else f"Δ {name}")
        else:
            titles.append("")

    fig = make_subplots(
        rows=rows,
        cols=cols,
        subplot_titles=titles,
        vertical_spacing=0.07,
        horizontal_spacing=0.08,
    )

    for idx, name in enumerate(names):
        row = idx // cols + 1
        col = idx % cols + 1
        sa = _series(ds_a, name, common_times)
        sb = _series(ds_b, name, common_times)
        diff = sb - sa
        units = ds_a[name].attrs.get("units", "")
        fig.add_trace(
            go.Scattergl(
                x=diff.index,
                y=diff.to_numpy(dtype=float),
                mode="lines",
                name=f"{label_b} − {label_a}",
                line=dict(color=COLOR_DIFF, width=1),
                showlegend=idx == 0,
                hovertemplate=(
                    "%{x|%Y-%m-%d %H:%M}<br>"
                    "%{y:.4g} " + units + "<extra>Δ</extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.add_hline(
            y=0,
            line=dict(color="rgba(0,0,0,0.35)", width=1, dash="dot"),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text=units,
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(names), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows)


def _aggregate_series(series: pd.Series, aggregation: str) -> pd.Series:
    freq = AGGREGATION_FREQS[aggregation]
    return series.resample(freq, label="left", closed="left").mean()


def _aggregation_figure(
    ds_a, ds_b, names, common_times, label_a, label_b, aggregation
):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    cols = 2 if len(names) > 1 else 1
    rows = math.ceil(len(names) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(names):
            name = names[idx]
            units = ds_a[name].attrs.get("units", "")
            titles.append(
                f"{name} ({aggregation} mean) [{units}]"
                if units else f"{name} ({aggregation} mean)"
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

    for idx, name in enumerate(names):
        row = idx // cols + 1
        col = idx % cols + 1
        sa = _aggregate_series(
            _series(ds_a, name, common_times), aggregation
        )
        sb = _aggregate_series(
            _series(ds_b, name, common_times), aggregation
        )
        units = ds_a[name].attrs.get("units", "")
        fig.add_trace(
            go.Scatter(
                x=sa.index,
                y=sa.to_numpy(dtype=float),
                mode="lines+markers",
                name=label_a,
                line=dict(color=COLOR_A, width=2),
                marker=dict(size=4),
                showlegend=idx == 0,
                hovertemplate=(
                    "%{x|%Y-%m-%d}<br>%{y:.4g} " + units
                    + "<extra>" + label_a + "</extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.add_trace(
            go.Scatter(
                x=sb.index,
                y=sb.to_numpy(dtype=float),
                mode="lines+markers",
                name=label_b,
                line=dict(color=COLOR_B, width=2),
                marker=dict(size=4),
                showlegend=idx == 0,
                hovertemplate=(
                    "%{x|%Y-%m-%d}<br>%{y:.4g} " + units
                    + "<extra>" + label_b + "</extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text=units,
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(names), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows)


def _precip_totals_figure(
    ds_a, ds_b, common_times, step_seconds, label_a, label_b, aggregation
):
    if "PRECTmms" not in ds_a or "PRECTmms" not in ds_b:
        return None

    freq = AGGREGATION_FREQS[aggregation]
    sa = _series(ds_a, "PRECTmms", common_times)
    sb = _series(ds_b, "PRECTmms", common_times)
    if sa.empty or sb.empty:
        return None

    amount_a = pd.Series(
        sa.to_numpy(dtype=float) * step_seconds, index=sa.index
    )
    amount_b = pd.Series(
        sb.to_numpy(dtype=float) * step_seconds, index=sb.index
    )
    total_a = amount_a.resample(
        freq, label="left", closed="left"
    ).sum(min_count=1)
    total_b = amount_b.resample(
        freq, label="left", closed="left"
    ).sum(min_count=1)

    fig = go.Figure()
    fig.add_trace(
        go.Bar(
            x=total_a.index,
            y=total_a.to_numpy(dtype=float),
            name=label_a,
            marker_color=COLOR_A,
            hovertemplate=(
                "%{x|%Y-%m-%d}<br>%{y:.2f} mm<extra>"
                + label_a + "</extra>"
            ),
        )
    )
    fig.add_trace(
        go.Bar(
            x=total_b.index,
            y=total_b.to_numpy(dtype=float),
            name=label_b,
            marker_color=COLOR_B,
            hovertemplate=(
                "%{x|%Y-%m-%d}<br>%{y:.2f} mm<extra>"
                + label_b + "</extra>"
            ),
        )
    )
    fig.update_layout(
        title=f"Precipitation totals ({aggregation})",
        barmode="group",
        template="plotly_white",
        height=430,
        margin=dict(l=55, r=20, t=55, b=45),
        yaxis_title="mm",
        hovermode="x unified",
        legend=dict(orientation="h"),
    )
    return fig


def _distribution_figure(ds_a, ds_b, names, common_times, label_a, label_b):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    cols = 2 if len(names) > 1 else 1
    rows = math.ceil(len(names) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(names):
            name = names[idx]
            units = ds_a[name].attrs.get("units", "")
            titles.append(f"{name} [{units}]" if units else name)
        else:
            titles.append("")

    fig = make_subplots(
        rows=rows,
        cols=cols,
        subplot_titles=titles,
        vertical_spacing=0.07,
        horizontal_spacing=0.08,
    )

    for idx, name in enumerate(names):
        row = idx // cols + 1
        col = idx % cols + 1
        sa = _series(ds_a, name, common_times)
        sb = _series(ds_b, name, common_times)
        fig.add_trace(
            go.Box(
                y=sa.to_numpy(dtype=float),
                name=label_a,
                marker_color=COLOR_A,
                line_color=COLOR_A,
                boxpoints=False,
                showlegend=idx == 0,
            ),
            row=row,
            col=col,
        )
        fig.add_trace(
            go.Box(
                y=sb.to_numpy(dtype=float),
                name=label_b,
                marker_color=COLOR_B,
                line_color=COLOR_B,
                boxpoints=False,
                showlegend=idx == 0,
            ),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text=ds_a[name].attrs.get("units", ""),
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(names), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows)


def _scatter_figure(ds_a, ds_b, names, common_times, label_a, label_b):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    cols = 2 if len(names) > 1 else 1
    rows = math.ceil(len(names) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(names):
            name = names[idx]
            units = ds_a[name].attrs.get("units", "")
            titles.append(f"{name} [{units}]" if units else name)
        else:
            titles.append("")

    fig = make_subplots(
        rows=rows,
        cols=cols,
        subplot_titles=titles,
        vertical_spacing=0.07,
        horizontal_spacing=0.08,
    )

    for idx, name in enumerate(names):
        row = idx // cols + 1
        col = idx % cols + 1
        sa = _series(ds_a, name, common_times)
        sb = _series(ds_b, name, common_times)
        both = pd.concat([sa, sb], axis=1, keys=["a", "b"]).dropna()
        if both.empty:
            continue

        values = np.concatenate([
            both["a"].to_numpy(dtype=float),
            both["b"].to_numpy(dtype=float),
        ])
        finite = values[np.isfinite(values)]
        if finite.size == 0:
            continue
        lo = float(np.min(finite))
        hi = float(np.max(finite))
        if lo == hi:
            lo -= 1.0
            hi += 1.0

        fig.add_trace(
            go.Scattergl(
                x=both["a"],
                y=both["b"],
                mode="markers",
                name=f"{label_b} vs {label_a}",
                marker=dict(size=3, opacity=0.35, color=COLOR_B),
                showlegend=idx == 0,
                hovertemplate=(
                    f"{label_a}: %{{x:.4g}}<br>"
                    f"{label_b}: %{{y:.4g}}<extra></extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.add_trace(
            go.Scatter(
                x=[lo, hi],
                y=[lo, hi],
                mode="lines",
                line=dict(color="rgba(0,0,0,0.45)", dash="dash"),
                showlegend=False,
                hoverinfo="skip",
            ),
            row=row,
            col=col,
        )
        fig.update_xaxes(
            title_text=label_a,
            title_font=dict(size=10),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text=label_b,
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(names), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows)


def _regional_map_figure(ds_a, ds_b, names, common_times, label_a, label_b):
    if not names:
        return _empty_figure("No shared time-dependent variables.")

    plots = []
    for name in names:
        field_a = _mean_field(ds_a, name, common_times)
        field_b = _mean_field(ds_b, name, common_times)
        if field_a is None or field_b is None:
            continue
        field_a = field_a.squeeze(drop=True)
        field_b = field_b.squeeze(drop=True)
        if field_a.ndim != 2 or field_b.ndim != 2:
            continue
        if field_a.shape != field_b.shape:
            continue
        diff = field_b - field_a
        plots.append((name, diff))

    if not plots:
        return _empty_figure("No regional 2-D fields available for maps.")

    cols = 2 if len(plots) > 1 else 1
    rows = math.ceil(len(plots) / cols)
    titles = []
    for idx in range(rows * cols):
        if idx < len(plots):
            name, diff = plots[idx]
            units = ds_a[name].attrs.get("units", "")
            finite = np.isfinite(diff.values)
            max_abs = (
                float(np.max(np.abs(diff.values[finite])))
                if np.any(finite)
                else float("nan")
            )
            titles.append(
                f"Δ {name} [{units}]  max|Δ|={max_abs:.4g}"
            )
        else:
            titles.append("")

    fig = make_subplots(
        rows=rows,
        cols=cols,
        subplot_titles=titles,
        vertical_spacing=0.08,
        horizontal_spacing=0.08,
    )

    for idx, (name, diff) in enumerate(plots):
        row = idx // cols + 1
        col = idx % cols + 1
        x, y = _map_coordinates(ds_a, diff)
        fig.add_trace(
            go.Heatmap(
                z=diff.values,
                x=x,
                y=y,
                colorscale="RdBu",
                zmid=0,
                showscale=False,
                hovertemplate=(
                    "x=%{x}<br>y=%{y}<br>Δ=%{z:.4g}<extra></extra>"
                ),
            ),
            row=row,
            col=col,
        )
        fig.update_xaxes(
            title_text="x" if len(x) == diff.shape[-1] else "i",
            title_font=dict(size=10),
            row=row,
            col=col,
        )
        fig.update_yaxes(
            title_text="y" if len(y) == diff.shape[-2] else "j",
            title_font=dict(size=10),
            row=row,
            col=col,
        )

    for idx in range(len(plots), rows * cols):
        row = idx // cols + 1
        col = idx % cols + 1
        fig.update_xaxes(visible=False, row=row, col=col)
        fig.update_yaxes(visible=False, row=row, col=col)

    return _finish_subplot_figure(fig, rows, height_per_row=300)


# ---------------------------------------------------------------------------
# Report helpers
# ---------------------------------------------------------------------------


def _row_by_name(rows, *names):
    for name in names:
        for row in rows:
            if row["name"] == name:
                return row
    return None


def _kpi_card(label, value_a, value_b, unit, digits=1, diff=True):
    if value_a is None or not np.isfinite(value_a):
        value_a_text = "—"
    else:
        value_a_text = f"{value_a:.{digits}f}"
    if value_b is None or not np.isfinite(value_b):
        value_b_text = "—"
    else:
        value_b_text = f"{value_b:.{digits}f}"

    diff_html = ""
    if diff and value_a is not None and value_b is not None:
        delta = value_b - value_a
        diff_html = (
            f'<div class="kpi-diff">Δ {delta:+.{digits}f} {unit}</div>'
        )

    return f"""
    <div class="kpi-card">
      <div class="kpi-label">{html.escape(label)}</div>
      <div class="kpi-values">
        <span class="kpi-a">A: {value_a_text}</span>
        <span class="kpi-b">B: {value_b_text}</span>
      </div>
      <div class="kpi-unit">{html.escape(unit)}</div>
      {diff_html}
    </div>
    """


def _summary_cards(rows, common_times, only_times_a, only_times_b):
    precip = _row_by_name(rows, "PRECTmms")
    temp = _row_by_name(rows, "TBOT", "t2m")
    wind = _row_by_name(rows, "WIND")
    shortwave = _row_by_name(rows, "FSDS")

    total_precip_a = precip["total_a"] if precip else None
    total_precip_b = precip["total_b"] if precip else None
    mean_temp_a = temp["metrics"]["mean_a"] if temp else None
    mean_temp_b = temp["metrics"]["mean_b"] if temp else None

    if wind:
        mean_wind_a = wind["metrics"]["mean_a"]
        mean_wind_b = wind["metrics"]["mean_b"]
    else:
        mean_wind_a = mean_wind_b = None

    if shortwave:
        total_shortwave_a = shortwave["total_a"]
        total_shortwave_b = shortwave["total_b"]
    else:
        total_shortwave_a = total_shortwave_b = None

    return [
        _kpi_card(
            "Total precipitation",
            total_precip_a,
            total_precip_b,
            "mm",
            1,
        ),
        _kpi_card("Mean temperature", mean_temp_a, mean_temp_b, "K", 2),
        _kpi_card("Mean wind", mean_wind_a, mean_wind_b, "m s-1", 2),
        _kpi_card(
            "Total shortwave",
            total_shortwave_a,
            total_shortwave_b,
            "kWh m-2",
            1,
        ),
        _kpi_card(
            "Common time steps",
            float(len(common_times)),
            float(len(common_times)),
            "steps",
            0,
            diff=False,
        ),
        _kpi_card(
            "Only-in-A / only-in-B time steps",
            float(len(only_times_a)),
            float(len(only_times_b)),
            "steps",
            0,
            diff=False,
        ),
    ]


def _one_sided_html(ds_a, ds_b, label_a, label_b):
    only_a = sorted(set(ds_a.data_vars) - set(ds_b.data_vars))
    only_b = sorted(set(ds_b.data_vars) - set(ds_a.data_vars))
    items = []
    if only_a:
        items.append(
            f"<p><strong>Only in {html.escape(label_a)}:</strong> "
            + ", ".join(f"<code>{html.escape(v)}</code>" for v in only_a)
            + "</p>"
        )
    if only_b:
        items.append(
            f"<p><strong>Only in {html.escape(label_b)}:</strong> "
            + ", ".join(f"<code>{html.escape(v)}</code>" for v in only_b)
            + "</p>"
        )
    return "".join(items) if items else "<p>No one-sided variables.</p>"


def _metadata_table(meta_a, meta_b, label_a, label_b):
    def fmt_meta(meta):
        parts = []
        if meta["lat"] is not None and meta["lon"] is not None:
            parts.append(f"Location: {meta['lat']:.3f}°N, {meta['lon']:.3f}°E")
        if meta["zbot"] is not None:
            parts.append(f"ZBOT: {meta['zbot']:.1f} m")
        if meta["source"]:
            parts.append(f"Source: {meta['source']}")
        return "<br>".join(html.escape(part) for part in parts) or "—"

    return f"""
    <table class="metadata-table">
      <thead>
        <tr>
          <th>Metadata</th>
          <th>{html.escape(label_a)}</th>
          <th>{html.escape(label_b)}</th>
        </tr>
      </thead>
      <tbody>
        <tr>
          <td>Dataset</td>
          <td>{fmt_meta(meta_a)}</td>
          <td>{fmt_meta(meta_b)}</td>
        </tr>
      </tbody>
    </table>
    """


def _fig_html(fig, div_id, config=None):
    return fig.to_html(
        full_html=False,
        include_plotlyjs=False,
        div_id=div_id,
        config=config or {"responsive": True, "displaylogo": False},
    )


def _build_html_report(
    title,
    label_a,
    label_b,
    paths_a,
    paths_b,
    time_a,
    time_b,
    common_times,
    only_times_a,
    only_times_b,
    sections,
    output_path,
    figures_dir,
):
    nav_links = "".join(
        f'<li><a href="#{section["id"]}">{html.escape(section["title"])}</a></li>'
        for section in sections
    )

    sections_html = []
    for section in sections:
        figure_parts = []
        for fig_info in section.get("figures", []):
            fig_html = _fig_html(
                fig_info["fig"],
                f'{section["id"]}_{fig_info["key"]}',
            )
            figure_link = (
                f'{figures_dir.name}/{fig_info["filename"]}'
            )
            figure_parts.append(
                f"""
                <div class="figure-block">
                  {fig_html}
                  <p class="figure-caption">{html.escape(fig_info["caption"])}</p>
                  <a class="figure-link" href="{figure_link}">
                    Open interactive figure
                  </a>
                </div>
                """
            )

        sections_html.append(
            f"""
            <section class="section" id="{section["id"]}">
              <h2>{html.escape(section["title"])}</h2>
              <p class="section-description">
                {html.escape(section.get("description", ""))}
              </p>
              {section.get("html", "")}
              {''.join(figure_parts)}
            </section>
            """
        )

    file_a_text = "<br>".join(
        html.escape(path.name) for path in paths_a[:10]
    )
    if len(paths_a) > 10:
        file_a_text += f"<br>… ({len(paths_a) - 10} more)"
    file_b_text = "<br>".join(
        html.escape(path.name) for path in paths_b[:10]
    )
    if len(paths_b) > 10:
        file_b_text += f"<br>… ({len(paths_b) - 10} more)"

    time_a_text = (
        f"{time_a.min():%Y-%m-%d %H:%M} – {time_a.max():%Y-%m-%d %H:%M}"
        if len(time_a) else "empty"
    )
    time_b_text = (
        f"{time_b.min():%Y-%m-%d %H:%M} – {time_b.max():%Y-%m-%d %H:%M}"
        if len(time_b) else "empty"
    )

    template = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; padding: 24px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: linear-gradient(135deg, #eef2ff 0%, #fdf2f8 100%);
    color: #1f2937;
  }}
  .container {{ max-width: 1500px; margin: 0 auto; }}
  header, section, nav {{
    background: rgba(255,255,255,0.96);
    border-radius: 16px;
    box-shadow: 0 10px 35px rgba(30, 41, 59, 0.12);
    margin-bottom: 24px;
    padding: 26px;
  }}
  h1 {{ margin: 0 0 6px 0; font-size: 2rem; }}
  h2 {{ margin-top: 0; border-bottom: 3px solid #4f46e5; padding-bottom: 8px; }}
  .subtitle {{ color: #6b7280; }}
  .file-grid {{
    display: grid; grid-template-columns: 1fr 1fr;
    gap: 18px; margin-top: 18px;
  }}
  .file-card {{
    padding: 16px; border-radius: 12px;
    color: white; font-size: 0.9rem;
  }}
  .file-a {{ background: linear-gradient(135deg, #2563eb, #1e40af); }}
  .file-b {{ background: linear-gradient(135deg, #f97316, #c2410c); }}
  .file-card strong {{
    display: block; font-size: 1.1rem; margin-bottom: 6px;
  }}
  .meta-line {{
    margin-top: 10px; color: #4b5563; font-size: 0.9rem;
  }}
  .nav ul {{
    display: flex; flex-wrap: wrap; gap: 10px;
    list-style: none; padding: 0; margin: 0;
  }}
  .nav a {{
    display: inline-block; padding: 8px 14px; border-radius: 999px;
    background: #4f46e5; color: white; text-decoration: none; font-size: 0.9rem;
  }}
  .nav a:hover {{ background: #3730a3; }}
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
    gap: 14px; margin-bottom: 20px;
  }}
  .kpi-card {{
    background: #f8fafc; border: 1px solid #e5e7eb;
    border-radius: 12px; padding: 14px;
  }}
  .kpi-label {{
    color: #6b7280; font-size: 0.85rem; min-height: 2.2em;
  }}
  .kpi-values {{
    display: flex; justify-content: space-between;
    gap: 8px; margin-top: 6px; font-weight: 700;
  }}
  .kpi-a {{ color: #2563eb; }}
  .kpi-b {{ color: #ea580c; }}
  .kpi-unit {{
    color: #9ca3af; font-size: 0.8rem; margin-top: 2px;
  }}
  .kpi-diff {{
    color: #b91c1c; font-size: 0.85rem; margin-top: 6px;
  }}
  .metrics-table, .metadata-table {{
    width: 100%; border-collapse: collapse;
    font-size: 0.85rem; margin-top: 12px;
  }}
  .metrics-table th, .metadata-table th {{
    background: #4f46e5; color: white; text-align: left; padding: 8px;
  }}
  .metrics-table td, .metadata-table td {{
    border-bottom: 1px solid #e5e7eb; padding: 6px 8px;
  }}
  .metrics-table tr:nth-child(even) {{ background: #f8fafc; }}
  .section-description {{ color: #6b7280; }}
  .figure-block {{
    margin-top: 22px; padding: 10px;
    background: #f8fafc; border-radius: 12px;
  }}
  .figure-caption {{
    color: #4b5563; font-size: 0.9rem; margin: 8px 4px;
  }}
  .figure-link {{
    display: inline-block; padding: 6px 12px; border-radius: 6px;
    background: #10b981; color: white; text-decoration: none; font-size: 0.85rem;
  }}
  footer {{
    text-align: center; color: #6b7280;
    font-size: 0.85rem; padding: 10px 0 20px;
  }}
  @media (max-width: 800px) {{
    body {{ padding: 10px; }}
    .file-grid {{ grid-template-columns: 1fr; }}
  }}
</style>
<script type="text/javascript">{plotly_js}</script>
</head>
<body>
<div class="container">
  <header>
    <h1>{title}</h1>
    <p class="subtitle">
      Interactive comparison of two eCLM atmospheric forcing file sets
    </p>
    <div class="file-grid">
      <div class="file-card file-a">
        <strong>{label_a}</strong>
        {file_a_text}<br>
        <span>{time_a_text}</span>
      </div>
      <div class="file-card file-b">
        <strong>{label_b}</strong>
        {file_b_text}<br>
        <span>{time_b_text}</span>
      </div>
    </div>
    <p class="meta-line">
      Common time steps: <strong>{n_common:,}</strong> ·
      Only in A: <strong>{n_only_a:,}</strong> ·
      Only in B: <strong>{n_only_b:,}</strong> ·
      Generated: {generated}
    </p>
  </header>

  <nav class="nav">
    <ul>{nav_links}</ul>
  </nav>

  {sections}

  <footer>Generated by eCLM atmospheric forcing visual comparison</footer>
</div>
</body>
</html>"""

    content = template.format(
        title=html.escape(title),
        label_a=html.escape(label_a),
        label_b=html.escape(label_b),
        file_a_text=file_a_text,
        file_b_text=file_b_text,
        time_a_text=time_a_text,
        time_b_text=time_b_text,
        n_common=len(common_times),
        n_only_a=len(only_times_a),
        n_only_b=len(only_times_b),
        generated=datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        nav_links=nav_links,
        sections="".join(sections_html),
        plotly_js=plotly_offline.get_plotlyjs(),
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(content, encoding="utf-8")
    return output_path


def _add_figure(section, key, fig, caption, figures_dir):
    if fig is None:
        return
    filename = f"{key}.html"
    fig.write_html(
        str(figures_dir / filename),
        include_plotlyjs="cdn",
        full_html=True,
        config={"responsive": True, "displaylogo": False},
    )
    section["figures"].append({
        "key": key,
        "filename": filename,
        "fig": fig,
        "caption": caption,
    })


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "paths",
        nargs="*",
        metavar="PATH",
        help=(
            "Simple form: two files or directories.  For explicit multi-file "
            "sets use --a and --b instead."
        ),
    )
    parser.add_argument(
        "--a",
        nargs="+",
        metavar="PATH",
        help="Files and/or directories for file set A",
    )
    parser.add_argument(
        "--b",
        nargs="+",
        metavar="PATH",
        help="Files and/or directories for file set B",
    )
    parser.add_argument(
        "--label-a",
        default=None,
        help="Label for file set A (default: derived from the path)",
    )
    parser.add_argument(
        "--label-b",
        default=None,
        help="Label for file set B (default: derived from the path)",
    )
    parser.add_argument(
        "--pattern",
        default="*.nc",
        help="Glob pattern used when a directory is supplied (default: *.nc)",
    )
    parser.add_argument(
        "--var",
        nargs="+",
        metavar="VAR",
        help="Only compare these variables.",
    )
    parser.add_argument(
        "--aggregation",
        choices=["none", "daily", "weekly", "monthly", "all"],
        default="daily",
        help="Aggregated comparison section (default: daily)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=None,
        metavar="HTML",
        help="Output HTML report path",
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Custom report title",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.a or args.b:
        if args.paths:
            parser.error("Use either positional paths or --a/--b, not both.")
        if not args.a or not args.b:
            parser.error("Both --a and --b must be given.")
        specs_a, specs_b = args.a, args.b
    else:
        if len(args.paths) != 2:
            parser.error(
                "Give exactly two paths (files or directories), or use "
                "--a ... --b ... for multi-file sets."
            )
        specs_a, specs_b = [args.paths[0]], [args.paths[1]]

    try:
        paths_a = _resolve_side(specs_a, args.pattern)
        paths_b = _resolve_side(specs_b, args.pattern)

        label_a = args.label_a or _default_label(specs_a, paths_a, "A")
        label_b = args.label_b or _default_label(specs_b, paths_b, "B")

        print(f"Loading file set A ({label_a}): {len(paths_a)} file(s)")
        ds_a = _load_side(paths_a)
        print(f"Loading file set B ({label_b}): {len(paths_b)} file(s)")
        ds_b = _load_side(paths_b)

        time_a = _time_index(ds_a)
        time_b = _time_index(ds_b)
        common_times = time_a.intersection(time_b)
        only_times_a = time_a.difference(time_b)
        only_times_b = time_b.difference(time_a)
        step_seconds = _step_seconds(
            common_times if len(common_times) else time_a
        )

        shared = set(ds_a.data_vars) & set(ds_b.data_vars)
        names = [
            name for name in _variable_order(ds_a)
            if name in shared
            and "time" in ds_a[name].dims
            and "time" in ds_b[name].dims
        ]
        if args.var:
            wanted = set(args.var)
            names = [name for name in names if name in wanted]

        rows = _metric_table_rows(
            ds_a, ds_b, names, common_times, step_seconds
        )

        if args.output:
            output_path = Path(args.output).expanduser()
            if output_path.suffix.lower() not in {".html", ".htm"}:
                output_path = output_path.with_suffix(".html")
        else:
            base_dir = Path(paths_a[0]).parent
            output_path = base_dir / (
                f"comparison_{_slug(label_a)}_vs_{_slug(label_b)}.html"
            )

        figures_dir = output_path.parent / f"{output_path.stem}_figures"
        figures_dir.mkdir(parents=True, exist_ok=True)

        title = args.title or (
            f"Atmospheric Forcing Comparison: {label_a} vs {label_b}"
        )

        meta_a = _metadata(ds_a)
        meta_b = _metadata(ds_b)

        sections = []
        summary_html = (
            '<div class="kpi-grid">'
            + "".join(_summary_cards(
                rows, common_times, only_times_a, only_times_b
            ))
            + "</div>"
            + "<h3>Variable metrics</h3>"
            + _metric_table_html(rows, label_a, label_b)
            + "<h3>Metadata</h3>"
            + _metadata_table(meta_a, meta_b, label_a, label_b)
            + "<h3>One-sided variables</h3>"
            + _one_sided_html(ds_a, ds_b, label_a, label_b)
        )
        sections.append({
            "id": "summary",
            "title": "Summary and Metrics",
            "description": (
                "Key comparison metrics, dataset metadata and variables "
                "present in only one file set."
            ),
            "html": summary_html,
            "figures": [],
        })

        if not names:
            sections.append({
                "id": "no-variables",
                "title": "No Shared Time Series",
                "description": (
                    "No shared time-dependent variables were found for the "
                    "selected variables."
                ),
                "html": "",
                "figures": [],
            })
        else:
            timeseries_section = {
                "id": "time-series",
                "title": "Time Series Comparison",
                "description": (
                    f"Raw time series of {label_a} and {label_b}, reduced "
                    "to the domain mean for regional input."
                ),
                "html": "",
                "figures": [],
            }
            _add_figure(
                timeseries_section,
                "timeseries",
                _timeseries_figure(
                    ds_a, ds_b, names, common_times, label_a, label_b
                ),
                "Raw time series for all shared time-dependent variables.",
                figures_dir,
            )
            sections.append(timeseries_section)

            difference_section = {
                "id": "difference-series",
                "title": "Difference Time Series",
                "description": (
                    f"Pointwise difference {label_b} − {label_a} for all "
                    "shared time-dependent variables."
                ),
                "html": "",
                "figures": [],
            }
            _add_figure(
                difference_section,
                "difference",
                _difference_figure(
                    ds_a, ds_b, names, common_times, label_a, label_b
                ),
                f"Difference time series ({label_b} − {label_a}).",
                figures_dir,
            )
            sections.append(difference_section)

            aggregation_labels = (
                list(AGGREGATION_FREQS)
                if args.aggregation == "all"
                else []
                if args.aggregation == "none"
                else [args.aggregation]
            )
            for aggregation in aggregation_labels:
                section = {
                    "id": f"aggregation-{aggregation}",
                    "title": f"{aggregation.capitalize()} Aggregates",
                    "description": (
                        f"Comparison of {aggregation} means and "
                        f"{aggregation} precipitation totals."
                    ),
                    "html": "",
                    "figures": [],
                }
                _add_figure(
                    section,
                    f"aggregation_{aggregation}",
                    _aggregation_figure(
                        ds_a,
                        ds_b,
                        names,
                        common_times,
                        label_a,
                        label_b,
                        aggregation,
                    ),
                    f"{aggregation.capitalize()} mean comparison.",
                    figures_dir,
                )
                if "PRECTmms" in names:
                    _add_figure(
                        section,
                        f"precip_{aggregation}",
                        _precip_totals_figure(
                            ds_a,
                            ds_b,
                            common_times,
                            step_seconds,
                            label_a,
                            label_b,
                            aggregation,
                        ),
                        f"{aggregation.capitalize()} precipitation totals.",
                        figures_dir,
                    )
                sections.append(section)

            distribution_section = {
                "id": "distributions",
                "title": "Distribution Comparison",
                "description": (
                    "Boxplots of all shared time-dependent variables."
                ),
                "html": "",
                "figures": [],
            }
            _add_figure(
                distribution_section,
                "distribution",
                _distribution_figure(
                    ds_a, ds_b, names, common_times, label_a, label_b
                ),
                "Distribution comparison.",
                figures_dir,
            )
            sections.append(distribution_section)

            scatter_section = {
                "id": "scatter",
                "title": "Scatter Comparison",
                "description": (
                    f"1:1 scatter of {label_b} versus {label_a}. "
                    "The dashed line is the identity line."
                ),
                "html": "",
                "figures": [],
            }
            _add_figure(
                scatter_section,
                "scatter",
                _scatter_figure(
                    ds_a, ds_b, names, common_times, label_a, label_b
                ),
                "1:1 scatter comparison.",
                figures_dir,
            )
            sections.append(scatter_section)

            if _has_spatial_grid(ds_a) or _has_spatial_grid(ds_b):
                map_section = {
                    "id": "regional-maps",
                    "title": "Regional Difference Maps",
                    "description": (
                        f"Time-mean field difference {label_b} − {label_a}. "
                        "Red indicates an increase, blue a decrease."
                    ),
                    "html": "",
                    "figures": [],
                }
                _add_figure(
                    map_section,
                    "regional_maps",
                    _regional_map_figure(
                        ds_a,
                        ds_b,
                        names,
                        common_times,
                        label_a,
                        label_b,
                    ),
                    "Time-mean difference maps.",
                    figures_dir,
                )
                sections.append(map_section)

        _build_html_report(
            title,
            label_a,
            label_b,
            paths_a,
            paths_b,
            time_a,
            time_b,
            common_times,
            only_times_a,
            only_times_b,
            sections,
            output_path,
            figures_dir,
        )

        print(f"Report written to: {output_path}")
        print(f"Figures written to: {figures_dir}")
        print(
            f"Compared {len(names)} shared time-dependent variable(s) over "
            f"{len(common_times):,} common time step(s)."
        )
        return 0
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())



