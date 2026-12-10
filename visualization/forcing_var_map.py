"""
forcing_var_map.py — eCLM atmospheric forcing variable name and unit mapping.

Maps DATM/eCLM atmospheric forcing variable names (as written in the
forcing ``.nc`` files) to human-readable labels and display units, and
applies unit conversions where appropriate.

Usage as a Python module
------------------------
    from forcing_var_map import get_label, get_unit, convert

    label = get_label("PRECTmms")   # "Precipitation rate"
    unit  = get_unit("PRECTmms")    # "mm/day"
    data  = convert("PRECTmms", data_array)   # kg m-2 s-1 -> mm/day

    # Apply all conversions to a dict {var: array}:
    from forcing_var_map import apply_map
    renamed = apply_map({"PRECTmms": arr, "TBOT": arr2})
    # renamed == {"Precipitation rate": arr * 86400,
    #             "Temperature at lowest level": arr2 - 273.15}

    # xarray DataArray / Dataset support:
    from forcing_var_map import convert_dataarray, convert_dataset
    da_precip = convert_dataarray("PRECTmms", ds["PRECTmms"])
    ds_out = convert_dataset(ds)
    # Pass cf_units=True to write UDUNITS-compatible unit strings into attrs:
    ds_cf = convert_dataset(ds, cf_units=True)

Usage from the command line
---------------------------
    python forcing_var_map.py                  # print the full mapping table
    python forcing_var_map.py PRECTmms TBOT    # selected variables only

Extending the map
-----------------
Add a new entry to VARIABLE_MAP:

    "NAME": VarInfo(
        label        = "Human-readable name",
        unit_in      = "original forcing unit",
        unit_out     = "display unit",
        unit_out_cf  = "UDUNITS string",   # optional; omit if same as unit_out
        convert      = lambda x: x,        # identity if no conversion needed
        unit_factor  = 1.0,                # multiplier for the xarray path
        unit_offset  = 0.0,                # offset for the xarray path
        note         = "optional free-text note",
    ),

Variables not present in VARIABLE_MAP are passed through unchanged:
get_label returns the raw forcing name, get_unit returns "", and convert
returns the array unmodified.

Unit conversions here are display-only: the forcing files themselves are
not modified.  For rate variables (precipitation, radiation) the optional
``amount_unit`` / ``amount_factor`` fields describe how a value in display
units is converted to an accumulated amount per second, so that time
integration remains correct after a rate has been rescaled.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional

import numpy as np


# ── Entry type ────────────────────────────────────────────────────────────────

@dataclass
class VarInfo:
    label: str                          # human-readable variable name
    unit_in: str                        # canonical forcing-file unit
    unit_out: str                       # display unit after conversion
    convert: Callable = field(default=lambda x: x, repr=False)
    unit_factor: float = 1.0            # scalar multiplier (file -> display)
    unit_offset: float = 0.0            # scalar offset (file -> display)
    unit_out_cf: Optional[str] = None   # UDUNITS/CF-compatible display unit
    note: str = ""                      # optional free-text remark
    is_rate: bool = False               # time integral of this variable is useful
    amount_unit: str = ""               # unit of the time-integrated amount
    amount_factor: float = 1.0          # display value -> amount per second


# ── Conversion helpers ────────────────────────────────────────────────────────

def _k_to_c(x):
    """Convert temperature from Kelvin to degrees Celsius."""
    return np.asarray(x, dtype=float) - 273.15


def _pa_to_hpa(x):
    """Convert pressure from pascal to hectopascal."""
    return np.asarray(x, dtype=float) * 0.01


def _kgkg_to_gkg(x):
    """Convert a mass fraction from kg/kg to g/kg."""
    return np.asarray(x, dtype=float) * 1000.0


def _per_s_to_per_day(x):
    """Convert a per-second rate to a per-day rate (multiply by 86400)."""
    return np.asarray(x, dtype=float) * 86400.0


# ── Input-unit normalisation and resolution ───────────────────────────────────

def _normalise_units(units) -> str:
    """Return a compact, lowercase spelling of a unit string.

    This handles the common spellings in forcing files (``W m**-2``,
    ``W m-2``, ``W/m²``, ``kg m**-2 s**-1``, ``kg kg-1``, …).
    """
    text = str(units or "").strip().lower()
    if not text:
        return ""
    text = text.replace("_", "").replace(" ", "")
    text = text.replace("**", "").replace("^", "")
    text = text.replace("²", "2").replace("⁻", "-")
    text = text.replace("degrees", "degree")
    text = text.replace("degreec", "degc")
    return text


# Recognised alternative input units, keyed by the display unit.
# Values are either a scalar factor or a (factor, offset) pair.
_INPUT_ALIASES: dict[str, dict[str, float | tuple[float, float]]] = {
    "W/m²": {
        "wm-2": 1.0, "w/m2": 1.0, "wm2": 1.0,
        "kwm-2": 1000.0, "kw/m2": 1000.0,
    },
    "mm/day": {
        "mmday-1": 1.0, "mm/day": 1.0, "mmd-1": 1.0, "mmday": 1.0,
        "kgm-2s-1": 86400.0, "kg/m2/s": 86400.0, "kgm2s1": 86400.0,
        "mms-1": 86400.0, "mm/s": 86400.0, "mms": 86400.0,
    },
    "hPa": {
        "hpa": 1.0, "hectopascal": 1.0,
        "pa": 0.01, "pascal": 0.01,
    },
    "°C": {
        "c": 1.0, "degc": 1.0, "°c": 1.0, "celsius": 1.0,
        "k": (1.0, -273.15), "kelvin": (1.0, -273.15),
    },
    "g/kg": {
        "gkg-1": 1.0, "g/kg": 1.0, "gkg": 1.0,
        "kgkg-1": 1000.0, "kg/kg": 1000.0, "1": 1000.0,
    },
    "%": {
        "%": 1.0, "percent": 1.0, "1": 100.0,
    },
    "m/s": {
        "ms-1": 1.0, "m/s": 1.0, "ms": 1.0,
        "kmh-1": 1.0 / 3.6, "km/h": 1.0 / 3.6,
    },
    "m": {
        "m": 1.0, "cm": 0.01, "mm": 0.001,
    },
}


def _passthrough(units: str):
    """Return an identity conversion that keeps the declared input units."""
    text = str(units or "")
    return 1.0, 0.0, text, text


def get_conversion(name: str, input_units: str | None = None):
    """Resolve the conversion for *name* given the declared input units.

    Returns ``(factor, offset, unit_out, unit_out_cf)`` or ``None`` when the
    variable is unknown.  Missing units are treated as the canonical forcing
    units from ``VARIABLE_MAP``.  If the declared units are already the
    display unit, the conversion is the identity.  Unrecognised non-empty
    units are passed through unchanged rather than guessed.
    """
    entry = VARIABLE_MAP.get(name)
    if entry is None:
        return None

    norm = _normalise_units(input_units)
    if norm == "":
        cf = entry.unit_out_cf or entry.unit_out
        return entry.unit_factor, entry.unit_offset, entry.unit_out, cf

    aliases = _INPUT_ALIASES.get(entry.unit_out)
    if aliases is None:
        cf = entry.unit_out_cf or entry.unit_out
        return entry.unit_factor, entry.unit_offset, entry.unit_out, cf

    if norm not in aliases:
        return _passthrough(input_units)

    value = aliases[norm]
    if isinstance(value, tuple):
        factor, offset = value
    else:
        factor, offset = value, 0.0
    cf = entry.unit_out_cf or entry.unit_out
    return factor, offset, entry.unit_out, cf


def get_amount_info(name: str, input_units: str | None = None):
    """Return ``(amount_unit, amount_factor)`` for time integration.

    A value in display units multiplied by ``amount_factor`` and by the time
    step in seconds gives the accumulated amount.  For example, precipitation
    in ``mm/day`` has ``amount_unit='mm'`` and ``amount_factor=1/86400``.
    Empty ``amount_unit`` means that no meaningful amount is defined.
    """
    entry = VARIABLE_MAP.get(name)
    if entry is None:
        return "", 1.0

    conversion = get_conversion(name, input_units)
    if conversion is None:
        return "", 1.0
    _, _, unit_out, _ = conversion

    if name == "PRECTmms":
        if unit_out == "mm/day":
            return "mm", 1.0 / 86400.0
        if _normalise_units(unit_out) in {"mms-1", "mm/s"}:
            return "mm", 1.0
        return "", 1.0

    if unit_out == "W/m²":
        # W/m² = J s-1 m-2; 1 kWh = 3.6e6 J.
        return "kWh/m²", 1.0 / 3.6e6

    return "", 1.0


# ── Variable map ──────────────────────────────────────────────────────────────
#
# Covers the standard DATM forcing variables, the optional radiation and
# humidity variables, and the derived ERA5 variables shown by the dashboard.
# Conversions are display-only; the forcing files keep their native units.

VARIABLE_MAP: dict[str, VarInfo] = {

    # ── Radiation ─────────────────────────────────────────────────────────────

    "FSDS": VarInfo(
        label="Incident solar radiation",
        unit_in="W m-2",
        unit_out="W/m²",
        unit_out_cf="W m-2",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
        is_rate=True,
        amount_unit="kWh/m²",
        amount_factor=1.0 / 3.6e6,
    ),
    "FSDSdif": VarInfo(
        label="Diffuse incident solar radiation",
        unit_in="W m-2",
        unit_out="W/m²",
        unit_out_cf="W m-2",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
        is_rate=True,
        amount_unit="kWh/m²",
        amount_factor=1.0 / 3.6e6,
    ),
    "FSDSdir": VarInfo(
        label="Direct incident solar radiation",
        unit_in="W m-2",
        unit_out="W/m²",
        unit_out_cf="W m-2",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
        is_rate=True,
        amount_unit="kWh/m²",
        amount_factor=1.0 / 3.6e6,
    ),
    "FLDS": VarInfo(
        label="Incident longwave radiation",
        unit_in="W m-2",
        unit_out="W/m²",
        unit_out_cf="W m-2",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
        is_rate=True,
        amount_unit="kWh/m²",
        amount_factor=1.0 / 3.6e6,
    ),

    # ── Precipitation ─────────────────────────────────────────────────────────

    "PRECTmms": VarInfo(
        label="Precipitation rate",
        unit_in="kg m-2 s-1",
        unit_out="mm/day",
        unit_out_cf="mm d-1",
        convert=_per_s_to_per_day,
        unit_factor=86400.0,
        unit_offset=0.0,
        note="The files store kg m-2 s-1, numerically identical to mm/s for "
             "liquid water.  86400 s/day converts the rate to mm/day. "
             "The daily mean of mm/day equals the daily total in mm.",
        is_rate=True,
        amount_unit="mm",
        amount_factor=1.0 / 86400.0,
    ),

    # ── Pressure ──────────────────────────────────────────────────────────────

    "PSRF": VarInfo(
        label="Surface pressure",
        unit_in="Pa",
        unit_out="hPa",
        unit_out_cf="hPa",
        convert=_pa_to_hpa,
        unit_factor=0.01,
        unit_offset=0.0,
    ),

    # ── Humidity ──────────────────────────────────────────────────────────────

    "RH": VarInfo(
        label="Relative humidity",
        unit_in="%",
        unit_out="%",
        unit_out_cf="percent",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
        note="Relative humidity stays in percent; it is not a specific "
             "humidity and must not be multiplied by 1000.",
    ),
    "SHUM": VarInfo(
        label="Specific humidity",
        unit_in="kg kg-1",
        unit_out="g/kg",
        unit_out_cf="g kg-1",
        convert=_kgkg_to_gkg,
        unit_factor=1000.0,
        unit_offset=0.0,
        note="Display convention only: specific humidity is dimensionless. "
             "1 kg/kg = 1000 g/kg.",
    ),
    "QBOT": VarInfo(
        label="Specific humidity at lowest level",
        unit_in="kg kg-1",
        unit_out="g/kg",
        unit_out_cf="g kg-1",
        convert=_kgkg_to_gkg,
        unit_factor=1000.0,
        unit_offset=0.0,
        note="Display convention only: specific humidity is dimensionless. "
             "1 kg/kg = 1000 g/kg.",
    ),
    "TDEW": VarInfo(
        label="Dew point temperature",
        unit_in="K",
        unit_out="°C",
        unit_out_cf="degC",
        convert=_k_to_c,
        unit_factor=1.0,
        unit_offset=-273.15,
    ),

    # ── Temperature ───────────────────────────────────────────────────────────

    "TBOT": VarInfo(
        label="Temperature at lowest level",
        unit_in="K",
        unit_out="°C",
        unit_out_cf="degC",
        convert=_k_to_c,
        unit_factor=1.0,
        unit_offset=-273.15,
    ),

    # ── Wind and height ───────────────────────────────────────────────────────

    "WIND": VarInfo(
        label="Wind speed at lowest level",
        unit_in="m s-1",
        unit_out="m/s",
        unit_out_cf="m s-1",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
    ),
    "ZBOT": VarInfo(
        label="Observation height",
        unit_in="m",
        unit_out="m",
        unit_out_cf="m",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
    ),

    # ── Derived ERA5 variables ────────────────────────────────────────────────

    "t2m": VarInfo(
        label="2 metre temperature",
        unit_in="K",
        unit_out="°C",
        unit_out_cf="degC",
        convert=_k_to_c,
        unit_factor=1.0,
        unit_offset=-273.15,
    ),
    "d2m": VarInfo(
        label="2 metre dew point temperature",
        unit_in="K",
        unit_out="°C",
        unit_out_cf="degC",
        convert=_k_to_c,
        unit_factor=1.0,
        unit_offset=-273.15,
    ),
    "q2m": VarInfo(
        label="Specific humidity at 2 m",
        unit_in="kg kg-1",
        unit_out="g/kg",
        unit_out_cf="g kg-1",
        convert=_kgkg_to_gkg,
        unit_factor=1000.0,
        unit_offset=0.0,
        note="Display convention only: specific humidity is dimensionless. "
             "1 kg/kg = 1000 g/kg.",
    ),
    "u10": VarInfo(
        label="10 metre U wind component",
        unit_in="m s-1",
        unit_out="m/s",
        unit_out_cf="m s-1",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
    ),
    "v10": VarInfo(
        label="10 metre V wind component",
        unit_in="m s-1",
        unit_out="m/s",
        unit_out_cf="m s-1",
        convert=lambda x: x,
        unit_factor=1.0,
        unit_offset=0.0,
    ),
}


# ── Public API ────────────────────────────────────────────────────────────────

def get_info(name: str) -> Optional[VarInfo]:
    """Return the :class:`VarInfo` for *name*, or ``None`` if unknown."""
    return VARIABLE_MAP.get(name)


def get_label(name: str) -> str:
    """Return the human-readable label for a forcing variable.

    Falls back to the raw forcing name if it is not in VARIABLE_MAP.
    """
    entry = VARIABLE_MAP.get(name)
    return entry.label if entry is not None else name


def get_unit(name: str) -> str:
    """Return the display unit for a forcing variable after conversion.

    Returns an empty string if the variable is not in VARIABLE_MAP.
    """
    entry = VARIABLE_MAP.get(name)
    return entry.unit_out if entry is not None else ""


def convert(name: str, data, input_units: str | None = None):
    """Apply the unit conversion for *name* to *data*.

    *data* may be a NumPy array, a scalar, or any array-like.  The optional
    *input_units* is the unit declared in the forcing file; when omitted the
    canonical ``unit_in`` from the map is assumed.  Returns *data* unchanged
    if *name* is not in VARIABLE_MAP.
    """
    conversion = get_conversion(name, input_units)
    if conversion is None:
        return data
    factor, offset, _, _ = conversion
    return np.asarray(data, dtype=float) * factor + offset


def apply_map(var_dict: dict) -> dict:
    """Rename keys and convert values in *var_dict*.

    Parameters
    ----------
    var_dict : dict
        Mapping of {forcing_name: array}.

    Returns
    -------
    dict
        Mapping of {human_readable_label: converted_array}.
        Variables not in VARIABLE_MAP keep their original key and value.
    """
    return {get_label(k): convert(k, v) for k, v in var_dict.items()}


def convert_dataarray(name: str, da, *, cf_units: bool = False,
                      input_units: str | None = None):
    """Apply the unit conversion for *name* to an xarray DataArray.

    Returns a new DataArray with converted values and updated attributes:
    ``long_name`` is set to the human-readable label, and ``units`` is set to
    the display unit (or the UDUNITS-compatible string when *cf_units=True*).
    All other attributes are preserved unchanged.

    The conversion uses ``unit_factor`` and ``unit_offset`` via xarray
    arithmetic so that dask-backed arrays remain lazy.
    """
    if input_units is None:
        input_units = da.attrs.get("units")
    conversion = get_conversion(name, input_units)
    if conversion is None:
        return da

    factor, offset, unit_out, unit_out_cf = conversion
    if factor == 1.0 and offset == 0.0:
        new_data = da
    else:
        new_data = da * factor + offset
    unit_str = unit_out_cf if cf_units else unit_out
    new_attrs = {
        **da.attrs,
        "long_name": get_label(name),
        "units": unit_str,
    }
    return new_data.assign_attrs(new_attrs)


def convert_dataset(ds, *, cf_units: bool = False, rename: bool = False):
    """Apply unit conversions to all recognised variables in a Dataset.

    Calls :func:`convert_dataarray` on each variable present in
    ``VARIABLE_MAP``; variables not in the map are passed through unchanged.

    Parameters
    ----------
    ds : xarray.Dataset
        Input Dataset with forcing variable names.
    cf_units : bool, optional
        Passed through to :func:`convert_dataarray`.  Default is False.
    rename : bool, optional
        If True, rename each converted variable to its human-readable label.
        Default is False (forcing names are kept as keys).
    """
    converted = {}
    for var in ds.data_vars:
        da_out = convert_dataarray(var, ds[var], cf_units=cf_units)
        key = get_label(var) if rename else var
        converted[key] = da_out
    if rename:
        return ds.drop_vars(list(ds.data_vars)).assign(converted)
    return ds.assign(converted)


# ── CLI ───────────────────────────────────────────────────────────────────────

def _print_table(names=None):
    from textwrap import shorten

    rows = [
        (k, v)
        for k, v in VARIABLE_MAP.items()
        if names is None or k in names
    ]
    if not rows:
        print("No matching variables found.")
        return

    col_w = [12, 42, 18, 14]
    header = ("Forcing name", "Label", "Unit in", "Unit out")
    sep = "  ".join("-" * w for w in col_w)
    fmt = "  ".join(f"{{:<{w}}}" for w in col_w)

    print(fmt.format(*header))
    print(sep)
    for name, info in rows:
        label = shorten(info.label, width=col_w[1], placeholder="…")
        print(fmt.format(name, label, info.unit_in, info.unit_out))
        if info.note:
            note = shorten(
                info.note, width=sum(col_w) + 6, placeholder="…"
            )
            print(f"    note: {note}")


if __name__ == "__main__":
    import sys

    names = sys.argv[1:] or None
    _print_table(names)
