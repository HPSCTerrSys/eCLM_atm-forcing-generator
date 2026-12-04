#!/usr/bin/env python3
"""
Compare two eCLM atmospheric forcing file sets (text output).

Output sections:
  1. File-set and time-coverage summary
  2. Variables only in file set A
  3. Variables only in file set B
  4. Variables present in both but with differing values

A "file set" may contain one file or several consecutive monthly files.
Directories are expanded using --pattern (default: *.nc).

For single-site files (nj=1, ni=1), differences are shown element-by-element
with time labels.  For regional files, per-time-slice statistics are printed
by default:
  [t=…]  N/M cells  mean Δ=…  max|Δ|=…  RMSE=…
Use --verbose to print cell-level rows inside each regional time slice.

Usage:
    diff_forcing.py FILE_A.nc FILE_B.nc
    diff_forcing.py DIR_A DIR_B
    diff_forcing.py --a a/2026-01.nc a/2026-02.nc
                    --b b/2026-01.nc b/2026-02.nc
    diff_forcing.py --a DIR_A --b DIR_B --var TBOT FSDS
    diff_forcing.py --a DIR_A --b DIR_B --tol 1e-6
    diff_forcing.py --a DIR_A --b DIR_B --summary
    diff_forcing.py --a DIR_A --b DIR_B --max-rows 0
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import xarray as xr

# Dimensions that describe the horizontal grid.  Atmospheric forcing files
# commonly use nj/ni; lat/lon and the surface-data names are included for
# compatibility with remapped or combined files.
SPATIAL_DIMS = {"nj", "ni", "lat", "lon", "lsmlat", "lsmlon"}


# ---------------------------------------------------------------------------
# Input files and time handling
# ---------------------------------------------------------------------------


def _time_index(ds: xr.Dataset) -> pd.DatetimeIndex:
    """Return the time coordinate as a pandas DatetimeIndex."""
    if "time" not in ds:
        raise ValueError("Input file has no 'time' coordinate.")
    index = ds.indexes["time"]
    if isinstance(index, xr.CFTimeIndex):
        index = index.to_datetimeindex(unsafe=True)
    return pd.DatetimeIndex(index)


def _resolve_side(specs: Sequence[str], pattern: str) -> list[Path]:
    """Expand files and directories into a sorted list of NetCDF paths."""
    paths: list[Path] = []
    for spec in specs:
        path = Path(spec).expanduser()
        if path.is_dir():
            paths.extend(sorted(path.glob(pattern)))
        else:
            paths.append(path)

    unique: list[Path] = []
    seen = set()
    for path in paths:
        resolved = path.resolve()
        if resolved not in seen:
            seen.add(resolved)
            unique.append(resolved)

    if not unique:
        raise FileNotFoundError("No forcing files found.")
    missing = [str(path) for path in unique if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Forcing file(s) not found: " + ", ".join(missing)
        )
    return unique


def _check_side_overlaps(paths: Sequence[Path]) -> None:
    """Raise if files within one side have overlapping time ranges."""
    ranges = []
    for path in paths:
        with xr.open_dataset(path) as ds:
            times = _time_index(ds)
            ranges.append((times.min(), times.max(), str(path)))

    ranges.sort(key=lambda item: item[0])
    for previous, current in zip(ranges, ranges[1:]):
        if previous[1] >= current[0]:
            raise ValueError(
                "Time overlap within one file set: "
                f"{previous[2]} and {current[2]}"
            )


def _load_side(paths: Sequence[Path]) -> xr.Dataset:
    """Load and concatenate one file set without requiring dask."""
    _check_side_overlaps(paths)
    datasets = [xr.open_dataset(path) for path in paths]
    try:
        datasets.sort(key=lambda dataset: _time_index(dataset).min())
        if len(datasets) == 1:
            ds = datasets[0]
        else:
            ds = xr.concat(
                datasets,
                dim="time",
                data_vars="minimal",
                coords="minimal",
                compat="override",
                combine_attrs="override",
                join="outer",
            )

        ds = ds.sortby("time")
        _, unique_indices = np.unique(ds["time"].values, return_index=True)
        if len(unique_indices) < ds.sizes["time"]:
            ds = ds.isel(time=np.sort(unique_indices))

        ds.load()
        return ds
    finally:
        for dataset in datasets:
            dataset.close()


def _format_time_range(index: pd.DatetimeIndex) -> str:
    if len(index) == 0:
        return "empty"
    return f"{index.min():%Y-%m-%d %H:%M} – {index.max():%Y-%m-%d %H:%M}"


def _format_time_examples(index: pd.DatetimeIndex, limit: int = 3) -> str:
    if len(index) == 0:
        return ""
    parts = [f"{value:%Y-%m-%d %H:%M}" for value in index[:limit]]
    if len(index) > limit:
        parts.append("…")
    return ", ".join(parts)


# ---------------------------------------------------------------------------
# Variable metadata and labels
# ---------------------------------------------------------------------------


def _variable_label(ds: xr.Dataset, name: str) -> str:
    """Return 'VARNAME  long_name [units]  (dim×…)'."""
    var = ds[name]
    long_name = var.attrs.get("long_name", "")
    units = var.attrs.get("units", "")
    dims_str = " × ".join(
        f"{dim}({ds.sizes[dim]})" for dim in var.dims if dim in ds.sizes
    )

    parts = []
    if long_name:
        parts.append(str(long_name))
    if units:
        parts.append(f"[{units}]")
    if dims_str:
        parts.append(f"({dims_str})")
    return f"{name}  " + "  ".join(parts) if parts else name


def _coord_values(ds: xr.Dataset, var, common_times) -> dict:
    """Map dimension names to coordinate values for readable labels."""
    values = {}
    for dim in var.dims:
        if dim == "time":
            values[dim] = common_times
        elif dim in var.coords:
            values[dim] = np.asarray(var.coords[dim].values)
        elif dim in ds.coords:
            values[dim] = np.asarray(ds.coords[dim].values)
        else:
            values[dim] = None
    return values


def _dim_label(dim: str, idx: int, coord_values: dict) -> str:
    if dim == "time":
        times = coord_values.get("time")
        if times is not None and idx < len(times):
            return f"t={pd.Timestamp(times[idx]):%Y-%m-%d %H:%M}"
        return f"t={idx}"

    coords = coord_values.get(dim)
    if coords is not None and idx < len(coords):
        value = coords[idx]
        if isinstance(value, (np.integer, int)):
            return f"{dim}={idx}({int(value)})"
        if isinstance(value, (np.floating, float)):
            return f"{dim}={idx}({float(value):.6g})"
    return f"{dim}={idx}"


def _format_index(dims, idx, coord_values, shape=None) -> str:
    parts = []
    for axis, (dim, i) in enumerate(zip(dims, idx)):
        if shape is not None and shape[axis] == 1:
            continue
        parts.append(_dim_label(dim, i, coord_values))
    return ", ".join(parts)


# ---------------------------------------------------------------------------
# Array comparison helpers
# ---------------------------------------------------------------------------


def _extract_values(var):
    """Return a comparison-ready array and its kind."""
    raw = np.asarray(var.values)
    if raw.dtype.kind in {"S", "U", "O"}:
        return raw, "string"
    if raw.dtype.kind == "M":
        return raw.astype("datetime64[ns]").astype("int64").astype(float), (
            "datetime"
        )
    if raw.dtype.kind == "m":
        return raw.astype("timedelta64[ns]").astype("int64").astype(float), (
            "timedelta"
        )
    return raw.astype(float), "numeric"


def _difference_mask(fa, fb, tol: float, kind: str):
    if kind == "string":
        return np.asarray(fa != fb, dtype=bool)
    both_nan = np.isnan(fa) & np.isnan(fb)
    return ~both_nan & ~np.isclose(
        fa, fb, rtol=0, atol=tol, equal_nan=True
    )


def _difference_stats(fa, fb, mask):
    """Return summary statistics for numeric arrays."""
    if not np.any(mask):
        return None

    nan_mismatch = int(
        np.sum((np.isnan(fa) != np.isnan(fb)) & mask)
    )
    finite_mask = mask & np.isfinite(fa) & np.isfinite(fb)
    finite_count = int(finite_mask.sum())
    diff = fb - fa
    if finite_count == 0:
        return {
            "n": int(mask.sum()),
            "finite": 0,
            "nan_mismatch": nan_mismatch,
            "mean": None,
            "mean_abs": None,
            "max_abs": None,
            "rmse": None,
        }

    values = diff[finite_mask]
    return {
        "n": int(mask.sum()),
        "finite": finite_count,
        "nan_mismatch": nan_mismatch,
        "mean": float(np.mean(values)),
        "mean_abs": float(np.mean(np.abs(values))),
        "max_abs": float(np.max(np.abs(values))),
        "rmse": float(np.sqrt(np.mean(values ** 2))),
    }


def _format_value(value) -> str:
    if isinstance(value, (str, bytes)):
        return repr(value)
    try:
        return f"{float(value):.8g}"
    except (TypeError, ValueError):
        return str(value)


def _print_element_diffs(dims, fa, fb, mask, coord_values, max_rows):
    """Print element-by-element differences."""
    if mask.ndim == 0:
        if not bool(mask):
            return 0
        va, vb = fa.item(), fb.item()
        if isinstance(va, (str, bytes)) or isinstance(vb, (str, bytes)):
            print(
                f"    [scalar]  {_format_value(va)}  →  "
                f"{_format_value(vb)}"
            )
        else:
            print(
                f"    [scalar]  {_format_value(va)}  →  "
                f"{_format_value(vb)}  (Δ={float(vb) - float(va):+.4g})"
            )
        return 1

    indices = list(zip(*np.where(mask)))
    limit = len(indices) if max_rows is None else max_rows

    for idx in indices[:limit]:
        label = _format_index(dims, idx, coord_values, fa.shape) or "scalar"
        va = fa[idx]
        vb = fb[idx]
        if isinstance(va, (str, bytes)) or isinstance(vb, (str, bytes)):
            print(f"    [{label}]  {_format_value(va)}  →  {_format_value(vb)}")
        else:
            try:
                delta = float(vb) - float(va)
                print(
                    f"    [{label}]  {_format_value(va)}  →  "
                    f"{_format_value(vb)}  (Δ={delta:+.4g})"
                )
            except (TypeError, ValueError):
                print(
                    f"    [{label}]  {_format_value(va)}  →  "
                    f"{_format_value(vb)}"
                )

    if max_rows is not None and len(indices) > max_rows:
        print(
            f"    ... ({len(indices) - max_rows} more element(s) not shown; "
            f"use --verbose or --max-rows 0)"
        )
    return len(indices)


def _print_regional_stats(
    dims,
    fa,
    fb,
    mask,
    coord_values,
    verbose,
    max_rows,
):
    """Print per-time-slice statistics for regional arrays."""
    spatial_axes = [(i, dim) for i, dim in enumerate(dims) if dim in SPATIAL_DIMS]
    non_spatial = [(i, dim) for i, dim in enumerate(dims) if dim not in SPATIAL_DIMS]
    non_spatial_names = [dim for _, dim in non_spatial]
    non_spatial_axes = [i for i, _ in non_spatial]
    non_spatial_shape = tuple(
        fa.shape[i] for i in non_spatial_axes
    )

    total_diffs = 0
    printed_slices = 0
    truncated = False

    for ns_idx in (np.ndindex(*non_spatial_shape) if non_spatial_shape else [()]):
        slices = [slice(None)] * len(dims)
        for pos, axis in enumerate(non_spatial_axes):
            slices[axis] = ns_idx[pos]
        slices = tuple(slices)

        diff_mask = mask[slices]
        n_diff = int(diff_mask.sum())
        if n_diff == 0:
            continue

        if max_rows is not None and printed_slices >= max_rows:
            truncated = True
            break

        total_diffs += n_diff
        sa = fa[slices]
        sb = fb[slices]
        diff = sb - sa
        finite = np.isfinite(diff)

        if non_spatial_names:
            slice_label = ", ".join(
                _dim_label(non_spatial_names[k], ns_idx[k], coord_values)
                for k in range(len(non_spatial_names))
            )
        else:
            slice_label = "all cells"

        if np.any(finite):
            values = diff[finite]
            print(
                f"    [{slice_label}]  {n_diff}/{sa.size} cells  "
                f"mean Δ={np.mean(values):+.4g}  "
                f"max|Δ|={np.max(np.abs(values)):.4g}  "
                f"RMSE={np.sqrt(np.mean(values ** 2)):.4g}"
            )
        else:
            print(f"    [{slice_label}]  {n_diff}/{sa.size} cells")

        if verbose:
            sp_axes = [i for i, _ in spatial_axes]
            printed = 0
            for cell_idx in zip(*np.where(diff_mask)):
                full = list(slices)
                for ci, spatial_axis in enumerate(sp_axes):
                    full[spatial_axis] = cell_idx[ci]
                label = _format_index(
                    dims, tuple(full), coord_values, fa.shape
                )
                va = fa[tuple(full)]
                vb = fb[tuple(full)]
                print(
                    f"      [{label}]  {_format_value(va)}  →  "
                    f"{_format_value(vb)}  (Δ={float(vb) - float(va):+.4g})"
                )
                printed += 1
                if max_rows is not None and printed >= max_rows:
                    remaining = n_diff - printed
                    if remaining > 0:
                        print(
                            f"      ... ({remaining} more cell(s) in this "
                            f"slice not shown; use --max-rows 0)"
                        )
                    break

        printed_slices += 1

    if truncated:
        print(
            f"    ... (additional slices not shown; "
            f"use --max-rows 0 to show all)"
        )
    return total_diffs


def _print_only_values(ds, name, verbose, max_rows):
    """Optionally print values of a variable present in only one file set."""
    if not verbose:
        return

    var = ds[name]
    values, _ = _extract_values(var)
    dims = tuple(var.dims)
    coord_values = _coord_values(ds, var, _time_index(ds))
    indices = list(np.ndindex(values.shape))
    limit = len(indices) if max_rows is None else max_rows

    for idx in indices[:limit]:
        label = _format_index(
            dims, idx, coord_values, values.shape
        ) or "scalar"
        print(f"    [{label}]  {_format_value(values[idx])}")
    if max_rows is not None and len(indices) > max_rows:
        print(
            f"    ... ({len(indices) - max_rows} more element(s) not shown; "
            f"use --max-rows 0)"
        )


def _align_variable(ds_a, ds_b, name, common_times):
    """Select one variable from both sides on the common time axis."""
    var_a = ds_a[name]
    var_b = ds_b[name]

    if "time" in var_a.dims or "time" in var_b.dims:
        if len(common_times) == 0:
            return None, None
        if "time" in var_a.dims:
            var_a = var_a.sel(time=common_times)
        if "time" in var_b.dims:
            var_b = var_b.sel(time=common_times)

    if set(var_a.dims) != set(var_b.dims):
        return var_a, var_b

    if var_a.dims != var_b.dims:
        var_b = var_b.transpose(*var_a.dims)
    return var_a, var_b


def compare(
    paths_a,
    paths_b,
    var_filter=None,
    tol=1e-8,
    verbose=False,
    summary=False,
    max_rows=50,
):
    """Compare two forcing file sets and print a text report."""
    print("Atmospheric forcing diff")
    print("=" * 70)
    print(f"File set A: {len(paths_a)} file(s)")
    print(f"File set B: {len(paths_b)} file(s)")
    if verbose:
        print("  A files:")
        for path in paths_a:
            print(f"    {path}")
        print("  B files:")
        for path in paths_b:
            print(f"    {path}")

    names_a = {path.name for path in paths_a}
    names_b = {path.name for path in paths_b}
    only_files_a = sorted(names_a - names_b)
    only_files_b = sorted(names_b - names_a)
    if only_files_a:
        print(f"Only in A (files): {', '.join(only_files_a)}")
    if only_files_b:
        print(f"Only in B (files): {', '.join(only_files_b)}")

    ds_a = _load_side(paths_a)
    ds_b = _load_side(paths_b)

    time_a = _time_index(ds_a)
    time_b = _time_index(ds_b)
    common_times = time_a.intersection(time_b)
    only_times_a = time_a.difference(time_b)
    only_times_b = time_b.difference(time_a)

    print(f"Time range A: {_format_time_range(time_a)}")
    print(f"Time range B: {_format_time_range(time_b)}")
    print(f"Common time steps: {len(common_times):,}")
    if len(only_times_a):
        print(
            f"Only in A (time): {len(only_times_a):,}  "
            f"({_format_time_examples(only_times_a)})"
        )
    if len(only_times_b):
        print(
            f"Only in B (time): {len(only_times_b):,}  "
            f"({_format_time_examples(only_times_b)})"
        )
    print(f"Tol: {tol:.2g}")

    vars_a = set(ds_a.variables) - {"time"}
    vars_b = set(ds_b.variables) - {"time"}
    if var_filter:
        vars_a &= set(var_filter)
        vars_b &= set(var_filter)

    only_a = sorted(vars_a - set(ds_b.variables))
    only_b = sorted(vars_b - set(ds_a.variables))

    print()
    if only_a:
        print(f"Only in A  ({len(only_a)}):")
        for name in only_a:
            print(f"  {_variable_label(ds_a, name)}")
            _print_only_values(ds_a, name, verbose, max_rows)
    else:
        print("No variables only in A")

    print()
    if only_b:
        print(f"Only in B  ({len(only_b)}):")
        for name in only_b:
            print(f"  {_variable_label(ds_b, name)}")
            _print_only_values(ds_b, name, verbose, max_rows)
    else:
        print("No variables only in B")

    shared = sorted((vars_a & vars_b) & set(ds_a.variables) & set(ds_b.variables))
    print(f"\nChecking {len(shared)} shared variable(s)…")

    n_diff_variables = 0
    n_diff_elements = 0
    incompatible = []

    for name in shared:
        var_a, var_b = _align_variable(ds_a, ds_b, name, common_times)
        if var_a is None:
            continue

        if set(var_a.dims) != set(var_b.dims):
            incompatible.append((name, tuple(var_a.dims), tuple(var_b.dims)))
            continue

        if "time" in var_a.dims and len(common_times) == 0:
            continue

        if var_a.shape != var_b.shape:
            incompatible.append((name, var_a.shape, var_b.shape))
            continue

        fa, kind_a = _extract_values(var_a)
        fb, kind_b = _extract_values(var_b)
        if kind_a != kind_b:
            incompatible.append((name, kind_a, kind_b))
            continue

        mask = _difference_mask(fa, fb, tol, kind_a)
        n_diff = int(mask.sum())
        if n_diff == 0:
            continue

        n_diff_variables += 1
        n_diff_elements += n_diff
        coord_values = _coord_values(ds_a, var_a, common_times)
        dims = tuple(var_a.dims)
        n_total = int(fa.size)
        pct = 100.0 * n_diff / n_total if n_total else 0.0
        print(f"\n  {_variable_label(ds_a, name)}")
        print(f"    {n_diff}/{n_total} element(s) differ ({pct:.2f}%)")

        if summary:
            continue

        if kind_a != "string":
            stats = _difference_stats(fa, fb, mask)
            if stats and stats["nan_mismatch"]:
                print(
                    f"    finite differences: {stats['finite']}  |  "
                    f"NaN mismatches: {stats['nan_mismatch']}"
                )
            if stats and stats["mean"] is not None:
                print(
                    f"    mean Δ={stats['mean']:+.4g}  "
                    f"mean|Δ|={stats['mean_abs']:.4g}  "
                    f"max|Δ|={stats['max_abs']:.4g}  "
                    f"RMSE={stats['rmse']:.4g}"
                )
        else:
            print("    string values differ")

        has_spatial = bool(set(dims) & SPATIAL_DIMS)
        regional = any(
            dim in ds_a.sizes and ds_a.sizes[dim] > 1 for dim in SPATIAL_DIMS
        ) or any(
            dim in ds_b.sizes and ds_b.sizes[dim] > 1 for dim in SPATIAL_DIMS
        )

        if regional and has_spatial:
            _print_regional_stats(
                dims,
                fa,
                fb,
                mask,
                coord_values,
                verbose,
                max_rows,
            )
        else:
            _print_element_diffs(
                dims,
                fa,
                fb,
                mask,
                coord_values,
                max_rows,
            )

    if incompatible:
        print("\nIncompatible shared variables:")
        for name, a, b in incompatible:
            print(f"  {name}: A={a}  B={b}")

    print(
        f"\nSummary: {len(only_a)} only-in-A  |  {len(only_b)} only-in-B"
        f"  |  {n_diff_variables} variable(s) with value differences"
        f"  |  {n_diff_elements:,} differing element(s)"
        f"  |  {len(only_times_a):,}/{len(only_times_b):,} time step(s)"
        f" only in A/B"
    )

    ds_a.close()
    ds_b.close()


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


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
        "--pattern",
        default="*.nc",
        help="Glob pattern used when a directory is supplied (default: *.nc)",
    )
    parser.add_argument(
        "--var",
        nargs="+",
        metavar="VAR",
        help="Only compare these variable(s), e.g. --var TBOT FSDS",
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=1e-8,
        metavar="TOL",
        help="Absolute tolerance for numerical comparisons (default: 1e-8)",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help=(
            "Print input file lists, values of variables present in only "
            "one set, and cell-level rows inside regional time slices."
        ),
    )
    parser.add_argument(
        "--summary",
        action="store_true",
        help=(
            "Print only variable headers and element counts; suppress "
            "per-element and per-slice output."
        ),
    )
    parser.add_argument(
        "--max-rows",
        type=int,
        default=50,
        metavar="N",
        help=(
            "Max element rows per variable or slice rows per variable "
            "(default: 50; use 0 for unlimited)."
        ),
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

    if args.max_rows < 0:
        parser.error("--max-rows must be >= 0")
    if args.tol < 0:
        parser.error("--tol must be >= 0")

    try:
        paths_a = _resolve_side(specs_a, args.pattern)
        paths_b = _resolve_side(specs_b, args.pattern)
        compare(
            paths_a,
            paths_b,
            var_filter=args.var,
            tol=args.tol,
            verbose=args.verbose,
            summary=args.summary,
            max_rows=None if args.max_rows == 0 else args.max_rows,
        )
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
