#!/usr/bin/env python3
"""
Download ERA5 reanalysis data for eCLM atmospheric forcing generation.

By default, ERA5 single-level reanalysis data is read from the ECMWF ARCO
geochunked Zarr store, which is significantly faster than the CDS API
(~13 s vs. ~6 min for one month).  For datasets that are not available in
the ARCO store (e.g. SEAS5 seasonal forecasts), the script falls back to
the CDS API automatically.

Requirements:
    - Python >= 3.11
    - xarray, zarr, dask, fsspec, aiohttp  (ARCO path)
    - cdsapi                                (CDS fallback path)
    - netcdf4, numpy

Credentials:
    An API key is needed for ARCO access.  The key is resolved in this order:
    1. ARCO_API_KEY environment variable
    2. CDSAPI_KEY  environment variable
    3. ``key:`` field in ~/.cdsapirc (or the file pointed to by CDSAPI_CONFIG)

Usage:
    # ERA5 reanalysis (uses fast ARCO path):
    python download_ERA5_input.py --year 2017 --month 7 --dirout ./output

    # ERA5 reanalysis with a custom request file:
    python download_ERA5_input.py --year 2017 --month 7 --dirout ./output --request custom_request.py

    # Override the request area using an eCLM domain file:
    python download_ERA5_input.py --year 2017 --month 7 --dirout ./output \
        --domainfile domain.nc

    # SEAS5 seasonal forecast (uses CDS API fallback):
    python download_ERA5_input.py --year 2017 --month 7 --dirout ./output \\
        --dataset seasonal-original-single-levels --request seas5_request.py

    python download_ERA5_input.py --help
"""
import argparse
import calendar
import os
import tempfile
import zipfile

import numpy as np
import xarray as xr


ERA5_ZARR_URL = (
    "https://arco.datastores.ecmwf.int/cadl-arco-geo-002/arco/reanalysis_era5_single_levels/sfc/geoChunked.zarr"
)

# Mapping of CDS long variable names to (arco_short_name, output_name).
# ``arco_short_name`` is the variable key inside the ARCO Zarr store.
# ``output_name`` is the variable name written to the output NetCDF files;
# names prefixed with ``avg_`` are time-averaged (flux / rate) fields that
# require unit conversion from the ARCO hourly accumulations.
ERA5_VARIABLES = {
    "10m_u_component_of_wind": ("u10", "u10"),
    "10m_v_component_of_wind": ("v10", "v10"),
    "2m_dewpoint_temperature": ("d2m", "d2m"),
    "2m_temperature": ("t2m", "t2m"),
    "surface_pressure": ("sp", "sp"),
    "mean_surface_downward_long_wave_radiation_flux": ("strd", "avg_sdlwrf"),
    "mean_surface_downward_short_wave_radiation_flux": ("ssrd", "avg_sdswrf"),
    "mean_total_precipitation_rate": ("tp", "avg_tprate"),
}

# Legacy 4-variable subset used by the CDS API fallback path.  The ARCO path
# requests all 8 variables from ERA5_VARIABLES by default.
CDS_DEFAULT_VARIABLES = [
    "surface_pressure",
    "mean_surface_downward_long_wave_radiation_flux",
    "mean_surface_downward_short_wave_radiation_flux",
    "mean_total_precipitation_rate",
]

# Horizontal spacing of the regular lat/lon grids served by CDS, in degrees.
# A CDS ``area`` request is a crop performed on the archive grid, so the
# requested box has to span at least one grid spacing in latitude and
# longitude.  Otherwise MARS rejects the request with
# "Assertion failed: Area: non-empty area crop/mask (to at least one point)".
#   - ERA5 single levels:       0.25 deg grid
#   - SEAS5 seasonal forecasts: 1 deg grid (see the CDS dataset description)
CDS_DATASET_GRID_SPACING = {
    "reanalysis-era5-single-levels": 0.25,
    "seasonal-original-single-levels": 1.0,
}
DEFAULT_GRID_SPACING = 0.25


def default_request(year, monthstr, days, variables=None):
    """Return the default ERA5 request dictionary in CDS variable names.

    Args:
        year (int): Year of the request.
        monthstr (str): Month as zero-padded string (e.g. '07').
        days (list): List of day numbers to include.
        variables (list, optional): CDS long variable names to request.
            Defaults to all keys in ``ERA5_VARIABLES``.

    Returns:
        dict: A CDS-style request dictionary.
    """
    return {
        "product_type": ["reanalysis"],
        "variable": list(variables or ERA5_VARIABLES),
        "year": [str(year)],
        "month": [monthstr],
        "day": days,
        "time": [f"{hour:02d}:00" for hour in range(24)],
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": [74, -42, 20, 69],
    }


def generate_days(year, month):
    """Get the number of days in a given month and year.

    Args:
        year (int): Year
        month (int): Month (1-12)

    Returns:
        list: List of day numbers for the month
    """
    # Get the number of days in the given month
    num_days = calendar.monthrange(year, month)[1]

    # Generate the list of days as integers
    days = [day for day in range(1, num_days + 1)]

    return days


def get_arco_api_key():
    """Resolve the ARCO / CDS API key from the environment or config file.

    The key is looked up in the following order:
    1. ``ARCO_API_KEY`` environment variable
    2. ``CDSAPI_KEY`` environment variable
    3. The ``key:`` field in ``~/.cdsapirc`` (or the path given by
       ``CDSAPI_CONFIG``)

    Returns:
        str: The API key.

    Raises:
        RuntimeError: If no key could be found in any of the sources above.
    """
    api_key = os.environ.get("ARCO_API_KEY") or os.environ.get("CDSAPI_KEY")
    if api_key:
        return api_key

    config_path = os.environ.get("CDSAPI_CONFIG") or os.path.expanduser("~/.cdsapirc")
    try:
        with open(config_path, encoding="utf-8") as config_file:
            for line in config_file:
                name, separator, value = line.partition(":")
                if separator and name.strip() == "key":
                    api_key = value.strip().strip("'\"")
                    if api_key:
                        return api_key
    except FileNotFoundError:
        pass

    raise RuntimeError(
        "An API key is required for the ECMWF ARCO store; set ARCO_API_KEY "
        "or CDSAPI_KEY, or configure the key in ~/.cdsapirc."
    )


def detect_file_type(filepath):
    """Detect if downloaded file is NetCDF, GRIB or ZIP format.

    Args:
        filepath (str): Path to the downloaded file

    Returns:
        str: File extension ('.nc' for NetCDF, '.zip' for ZIP, '.grib' for GRIB)

    Raises:
        ValueError: If file format is not recognized as NetCDF, GRIB, or ZIP
    """
    # Read file magic bytes
    with open(filepath, 'rb') as f:
        magic = f.read(8)

    # ZIP files start with 'PK' (0x504B)
    if magic[:2] == b'PK':
        return '.zip'

    # NetCDF files start with 'CDF' (0x43444601 or 0x43444602) or HDF5 signature
    if magic[:3] == b'CDF' or magic[:4] == b'\x89HDF':
        return '.nc'

    # GRIB files start with 'GRIB'
    if magic[:4] == b'GRIB':
        return '.grib'

    # If we reach here, the file format is not recognized
    magic_hex = magic.hex()
    raise ValueError(
        f"Unrecognized file format for '{filepath}'. "
        f"Magic bytes: {magic_hex}. "
        f"Expected NetCDF (CDF/HDF5), GRIB, or ZIP (PK) format."
    )


def area_from_domainfile(domainfile, spacing=DEFAULT_GRID_SPACING):
    """Derive a CDS request area [north, west, south, east] from a domain file.

    The domain bounding box is padded by half the archive grid spacing, so the
    requested box always contains at least one grid point of the CDS dataset.
    For a single-point domain this reproduces the previously used
    single-grid-point requests: a 0.25 degree box for the 0.25 degree ERA5 grid
    and a 1 degree box for the 1 degree SEAS5 grid.

    Args:
        domainfile (str): Path to an eCLM domain NetCDF file.
        spacing (float): Grid spacing of the CDS dataset in degrees.  Half of
            this value is added as margin on each side.  The box must not be
            narrower than one grid spacing, otherwise MARS aborts the crop with
            "Area: non-empty area crop/mask (to at least one point)".

    Returns:
        list: CDS area in [north, west, south, east] order.
    """
    margin = float(spacing) / 2.0
    with xr.open_dataset(domainfile) as ds:
        lon = lat = None
        for lon_name, lat_name in (
            ("lon", "lat"),
            ("longitude", "latitude"),
            ("xc", "yc"),
            ("LONGXY", "LATIXY"),
        ):
            if lon_name in ds and lat_name in ds:
                lon = np.asarray(ds[lon_name].values, dtype=float)
                lat = np.asarray(ds[lat_name].values, dtype=float)
                break

        if lon is None or lat is None:
            raise ValueError(
                f"No longitude/latitude variables found in domain file "
                f"'{domainfile}'"
            )

        lon_min = float(np.nanmin(lon))
        lon_max = float(np.nanmax(lon))
        lat_min = float(np.nanmin(lat))
        lat_max = float(np.nanmax(lat))

    return [
        lat_max + margin,
        lon_min - margin,
        lat_min - margin,
        lon_max + margin,
    ]


def generate_datarequest(year, monthstr, days,
                         dataset="reanalysis-era5-single-levels",
                         request=None,
                         target=None,
                         domainfile=None,
                         grid_spacing=None):
    """Generate and execute ERA5 data download request.

    "ERA5 hourly data on single levels from 1940 to present":
    https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=overview

    Args:
        year (int): Year to download
        monthstr (str): Month as zero-padded string (e.g., '07')
        days (list): List of days in the month
        dataset (str, optional): CDS dataset name. Defaults to 'reanalysis-era5-single-levels'.
        request (dict, optional): Custom CDS request dictionary. If None, uses default request.
        target (str, optional): Output filename. If None, detects filetype and sets extension.
        domainfile (str, optional): Domain NetCDF file used to override request area.
        grid_spacing (float, optional): Grid spacing (degrees) of the CDS dataset
            used to derive the request area. If None, it is looked up in
            CDS_DATASET_GRID_SPACING for *dataset*.

    Returns:
        str: Path to downloaded file
    """

    import cdsapi

    # Active download client for the seasonal datasets that do not exist in
    # the ERA5 ARCO store.
    client = cdsapi.Client()

    # Default request if not provided
    if request is None:
        request = default_request(year, monthstr, days, CDS_DEFAULT_VARIABLES)
    else:
        request = request.copy()
        # Adapt year, month and day to input values
        request["year"] = [str(year)]
        request["month"] = [monthstr]
        if dataset == "seasonal-original-single-levels":
            # First day of month specified for SEAS5
            request["day"] = ["01"]
        else:
            request["day"] = days

    if domainfile:
        if grid_spacing is None:
            grid_spacing = CDS_DATASET_GRID_SPACING.get(
                dataset, DEFAULT_GRID_SPACING
            )
        request["area"] = area_from_domainfile(domainfile, grid_spacing)

    # Temporary filename w/o extension if not provided
    auto_detect_extension = target is None
    if auto_detect_extension:
        # Create a temporary file for download
        temp_fd, target = tempfile.mkstemp(
            prefix=f'download_era5_{year}_{monthstr}',
            dir='.')
        os.close(temp_fd)  # Close the file descriptor

    # Get the data from cds.  Do not leave the empty temporary file behind if
    # the request fails (e.g. a MARS area/interpolation error).
    try:
        client.retrieve(dataset, request, target)
    except Exception:
        if auto_detect_extension and os.path.exists(target):
            os.remove(target)
        raise

    # If target was not provided, detect the file type after download
    if auto_detect_extension:
        # Detect the actual file type
        extension = detect_file_type(target)

        # Rename to clean predictable filename with correct extension
        final_target = f'download_era5_{year}_{monthstr}{extension}'
        os.rename(target, final_target)
        target = final_target

    return target


def generate_arco_datarequest(year, monthstr, days, request=None,
                              domainfile=None, grid_spacing=None):
    """Read one month of ERA5 from the ARCO Zarr store and write a ZIP archive.

    The output ZIP contains two NetCDF files (``data_stream-oper_stepType-instant.nc``
    and ``data_stream-oper_stepType-avg.nc``), matching the layout produced by
    the CDS API so that downstream processing (``prepare_ERA5_input.sh``) works
    unchanged.

    ARCO stores ``ssrd``, ``strd`` and ``tp`` as hourly accumulations (J m-2 or
    metres of water), whereas the CDS request returns hourly mean fluxes (W m-2)
    or rates (kg m-2 s-1).  The conversion is applied here before writing.

    Note:
        The ARCO store provides the full global ERA5 grid.  This function
        selects the **centre point** of the requested bounding box and picks
        the nearest ERA5 grid point, so the output is a single-point dataset.

    Args:
        year (int): Year of the request.
        monthstr (str): Month as zero-padded string (e.g. '07').
        days (list): List of day numbers to include.
        request (dict, optional): CDS-style request dictionary.  If *None*,
            ``default_request()`` is used (all 8 ERA5 variables).
        domainfile (str, optional): Domain NetCDF file used to override
            request area.
        grid_spacing (float, optional): ERA5 grid spacing in degrees used to
            derive the request area.  Defaults to the ERA5 entry of
            CDS_DATASET_GRID_SPACING.

    Returns:
        str: Path to the output ZIP archive (in the current working directory).

    Raises:
        ValueError: If requested variables are not available in the ARCO store,
            or if the request area is missing / malformed.
    """
    if request is None:
        request = default_request(year, monthstr, days)
    else:
        request = request.copy()

    if domainfile:
        request["area"] = area_from_domainfile(
            domainfile,
            CDS_DATASET_GRID_SPACING["reanalysis-era5-single-levels"]
            if grid_spacing is None
            else grid_spacing,
        )

    api_key = get_arco_api_key()

    requested_variables = request.get("variable", list(ERA5_VARIABLES))
    unsupported = [name for name in requested_variables if name not in ERA5_VARIABLES]
    if unsupported:
        raise ValueError(f"Variables are not available in the ERA5 ARCO store: {unsupported}")

    # The CDS area is [north, west, south, east].  ARCO contains the full
    # grid, so preserve the old single-grid-point request by selecting its
    # centre and the nearest ERA5 grid point.
    area = request.get("area")
    if area is None or len(area) != 4:
        raise ValueError("An ERA5 request area [north, west, south, east] is required")
    latitude = (float(area[0]) + float(area[2])) / 2
    longitude = (float(area[1]) + float(area[3])) / 2

    dataset = xr.open_zarr(
        ERA5_ZARR_URL,
        consolidated=True,
        storage_options={"headers": {"Authorization": f"Bearer {api_key}"}},
        chunks={},
    )

    days = [int(day) for day in days]
    last_day = calendar.monthrange(year, int(monthstr))[1]
    start = f"{year}-{monthstr}-01T00:00"
    end = f"{year}-{monthstr}-{last_day:02d}T23:00"
    dataset = dataset.sel(time=slice(start, end))
    dataset = dataset.where(dataset.time.dt.day.isin(days), drop=True)

    requested_times = request.get("time")
    if requested_times:
        requested_hours = [
            int(str(value).split(":", 1)[0]) for value in requested_times
        ]
        dataset = dataset.where(dataset.time.dt.hour.isin(requested_hours), drop=True)

    selected = dataset.sel(latitude=latitude, longitude=longitude, method="nearest")
    selected_latitude = float(selected.latitude)
    selected_longitude = float(selected.longitude)
    selected = selected[[ERA5_VARIABLES[name][0] for name in requested_variables]]

    # Materialize the small point selection before closing the remote store;
    # this keeps all remote reads within this function and produces ordinary
    # NumPy-backed NetCDF output.
    selected = selected.load()
    selected = selected.expand_dims(
        latitude=[selected_latitude], longitude=[selected_longitude]
    ).transpose("time", "latitude", "longitude")
    # CDO needs CF metadata to recognize a one-point lon/lat grid. Without
    # units it treats the ARCO selection as a generic grid and gendis fails.
    selected["latitude"].attrs.update(
        {"standard_name": "latitude", "axis": "Y", "units": "degrees_north"}
    )
    selected["longitude"].attrs.update(
        {"standard_name": "longitude", "axis": "X", "units": "degrees_east"}
    )
    selected = selected.rename({"time": "valid_time"})
    selected["number"] = xr.DataArray(np.int32(0))
    selected["expver"] = xr.DataArray(
        np.full(selected.sizes["valid_time"], "0001"), dims="valid_time"
    )

    instant = {}
    average = {}
    for source_name in requested_variables:
        source, target = ERA5_VARIABLES[source_name]
        variable = selected[source]
        if target in {"avg_sdlwrf", "avg_sdswrf", "avg_tprate"}:
            # ARCO stores hourly accumulations: radiation in J m-2 and
            # precipitation in metres of water.  The CDS precipitation rate
            # is kg m-2 s-1, hence the water-density conversion for tp.
            variable = variable * (1000.0 if target == "avg_tprate" else 1.0) / 3600.0
            variable.attrs = dict(variable.attrs)
            variable.attrs["units"] = (
                "kg m**-2 s**-1" if target == "avg_tprate" else "W m**-2"
            )
            average[target] = variable
        else:
            instant[target] = variable

    output_base = f"download_era5_{year}_{monthstr}"
    archive_path = f"{output_base}.zip"
    with tempfile.TemporaryDirectory() as temp_dir:
        temp_path = os.path.abspath(temp_dir)
        instant_path = os.path.join(temp_path, "data_stream-oper_stepType-instant.nc")
        average_path = os.path.join(temp_path, "data_stream-oper_stepType-avg.nc")

        for variables, path in ((instant, instant_path), (average, average_path)):
            xr.Dataset(variables, coords={
                "valid_time": selected.valid_time,
                "latitude": selected.latitude,
                "longitude": selected.longitude,
                "number": selected.number,
                "expver": selected.expver,
            }).to_netcdf(path, engine="netcdf4")

        with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            archive.write(instant_path, os.path.basename(instant_path))
            archive.write(average_path, os.path.basename(average_path))

    return archive_path


if __name__ == "__main__":

    # Set up argument parser
    parser = argparse.ArgumentParser(
        description="Download ERA5 reanalysis data from Copernicus Climate Data Store (CDS)."
    )
    parser.add_argument(
        "--year",
        type=int,
        required=False,
        default=None,
        help="Year to download (e.g., 2017). Required for default request, optional for custom request (uses year from custom request if not provided).",
    )
    parser.add_argument(
        "--month",
        type=int,
        required=False,
        default=None,
        help="Month to download (1-12). Required for default request, optional for custom request (uses month from custom request if not provided)."
    )
    parser.add_argument(
        "--day",
        type=str,
        required=False,
        default=None,
        help="Day(s) to download as comma-separated values (e.g., '15' or '1,15,30'). If not provided, all days in the month are downloaded."
    )
    parser.add_argument(
        "--dirout",
        type=str,
        required=True,
        help="Output directory path"
    )
    parser.add_argument(
        "--request",
        type=str,
        required=False,
        help="Path to Python file defining custom 'request' variable"
    )
    parser.add_argument(
        "--dataset",
        type=str,
        required=False,
        default="reanalysis-era5-single-levels",
        help="CDS dataset name (default: reanalysis-era5-single-levels)"
    )
    parser.add_argument(
        "--domainfile",
        type=str,
        required=False,
        default=None,
        help=(
            "Optional eCLM domain NetCDF file. If given, the request area "
            "is derived from the domain grid instead of the custom request."
        ),
    )
    parser.add_argument(
        "--grid-spacing",
        type=float,
        required=False,
        default=None,
        help=(
            "Grid spacing in degrees of the CDS dataset's archive grid, used "
            "to derive the request area from --domainfile (half of it is added "
            "as margin). Defaults to a per-dataset value: 0.25 for ERA5, 1.0 "
            "for SEAS5 (seasonal-original-single-levels)."
        ),
    )

    # Parse command-line arguments
    args = parser.parse_args()
    year = args.year
    month = args.month
    dirout = args.dirout

    # Ensure the output directory exists, if not, create it
    if not os.path.exists(dirout):
        os.makedirs(dirout)

    # Resolve request path before changing directory
    request_path = os.path.abspath(args.request) if args.request else None
    domainfile_path = (
        os.path.abspath(args.domainfile) if args.domainfile else None
    )

    # change to output directory
    os.chdir(dirout)

    # Load custom request if provided
    custom_request = None
    custom_dataset = args.dataset
    if args.request:
        if not os.path.isfile(args.request):
            raise FileNotFoundError(f"Custom request file not found: {args.request}")

        import importlib.util
        spec = importlib.util.spec_from_file_location("custom_request_module", request_path)
        custom_module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(custom_module)
        if hasattr(custom_module, 'request'):
            custom_request = custom_module.request
            print(f"Loaded custom request from: {request_path}")
        else:
            print(f"Warning: No 'request' variable found in {request_path}, using default")
        if hasattr(custom_module, 'dataset'):
            custom_dataset = custom_module.dataset
            print(f"Loaded custom dataset from: {request_path}")

    # Handle year: extract from custom request if not provided
    if year is None:
        if custom_request and "year" in custom_request:
            year_from_request = custom_request["year"]
            if isinstance(year_from_request, list):
                year = int(year_from_request[0])
            else:
                year = int(year_from_request)
            print(f"Using year from custom request: {year}")
        else:
            raise ValueError(
                "Year is required. Provide it either as --year argument "
                "or in the custom request file."
            )

    # Handle month: extract from custom request if not provided
    if month is None:
        if custom_request and "month" in custom_request:
            month_from_request = custom_request["month"]
            if isinstance(month_from_request, list):
                month = int(month_from_request[0])
            else:
                month = int(month_from_request)
            print(f"Using month from custom request: {month}")
        else:
            raise ValueError(
                "Month is required. Provide it either as --month argument "
                "or in the custom request file."
            )

    # Format the month with a leading zero if needed
    monthstr = f"{month:02d}"

    # Handle day: parse from argument, extract from custom request, or compute all days
    if args.day is not None:
        # Parse comma-separated day values
        days = [int(d.strip()) for d in args.day.split(',')]
        print(f"Using days from argument: {days}")
    elif custom_request and "day" in custom_request:
        # Extract from custom request
        day_from_request = custom_request["day"]
        if isinstance(day_from_request, list):
            days = [int(d) for d in day_from_request]
        else:
            days = [int(day_from_request)]
        print(f"Using days from custom request: {days}")
    else:
        # Compute all days in the month
        days = generate_days(year, month)
        print(f"Using all days in month: {len(days)} days")

    print(f"Preparing ERA5 data for {year}-{monthstr}")
    print(f"Dataset: {custom_dataset}")
    print(f"Output directory: {os.getcwd()}")

    # ERA5 reanalysis → fast ARCO Zarr path; all other datasets (e.g. SEAS5
    # seasonal forecasts) → CDS API fallback, since they are not in ARCO.
    if custom_dataset == "reanalysis-era5-single-levels":
        target = generate_arco_datarequest(
            year,
            monthstr,
            days,
            request=custom_request,
            domainfile=domainfile_path,
            grid_spacing=args.grid_spacing,
        )
        print(f"ARCO read complete: {os.path.abspath(target)}")
    else:
        target = generate_datarequest(
            year,
            monthstr,
            days,
            dataset=custom_dataset,
            request=custom_request,
            domainfile=domainfile_path,
            grid_spacing=args.grid_spacing,
        )
        print(f"Download complete: {os.path.abspath(target)}")
