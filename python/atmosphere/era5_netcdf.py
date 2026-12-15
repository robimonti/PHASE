"""CDS NetCDF input adapter for PyAPS 0.3.7.

PyAPS reads ERA5 GRIB files through pygrib, which has no pip wheels for
Windows. CDS also delivers NetCDF: this module decodes it and returns the
pressure/height/temperature/vapour arrays PyAPS' own ERA reader would.
Vertical integration, refractivity, dry/wet delay and LOS interpolation
remain in PyAPS. Fields are found by variable name, never by message order.

install_reader() plugs read_ecmwf into PyAPS for the current (ERA5)
process only. validate_time() checks that a file holds the expected hour.
"""
import sys
import types
import zipfile

import numpy as np

PRESSURE_LEVELS = [1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250,
                   300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 775, 800, 825, 850,
                   875, 900, 925, 950, 975, 1000]

# Accepted spellings of the units of each variable (spaces removed).
UNITS = {'z': ('m**2s**-2', 'm2s-2', 'm^2s^-2'),
         't': ('k', 'kelvin'),
         'q': ('kgkg**-1', 'kgkg-1', 'kg/kg', '1')}


class Era5Error(ValueError):
    """Error raised by PHASE's ERA5 code. Its message never contains
    credentials or CDS account data, so it can be shown to the user."""


def open_datasets(filename):
    """Open the NetCDF file, or every .nc member when CDS returned a ZIP."""
    from netCDF4 import Dataset
    if not zipfile.is_zipfile(filename):
        return [Dataset(str(filename))]
    datasets = []
    try:
        with zipfile.ZipFile(filename) as archive:
            for name in archive.namelist():
                if name.lower().endswith('.nc'):
                    datasets.append(Dataset('inmemory.nc', memory=archive.read(name)))
    except BaseException:
        for dataset in datasets:
            dataset.close()
        raise
    return datasets


def read_field(dataset, name):
    """Return (data, pressure, lat, lon) of variable NAME, as level x lat x lon.

    Pressure is in hPa and ascending, latitude descending, longitude in
    [-180, 180) ascending; single time/version dimensions are dropped.
    """
    var = dataset[name]
    dims = list(var.dimensions)
    data = np.ma.filled(var[:], np.nan)

    # Axes, whatever their position in the variable.
    selected = []
    coords = []
    for aliases in (('pressure_level', 'level'), ('latitude',), ('longitude',)):
        found = next((v for v in aliases if v in dims), None)
        if found is None:
            raise Era5Error(f'Missing ERA5 axis: {aliases[0]}')
        selected.append(found)
        coords.append(np.asarray(dataset[found][:], dtype=float))
    for i in reversed(range(len(dims))):
        if dims[i] not in selected:
            if data.shape[i] != 1:
                raise Era5Error('Expected exactly one ERA5 time/version per cached hour.')
            data = np.take(data, 0, axis=i)
            dims.pop(i)
    data = np.transpose(data, [dims.index(v) for v in selected])

    pressure, lat, lon = coords
    units = str(getattr(dataset[selected[0]], 'units', '')).lower()
    if units == 'pa':
        pressure = pressure / 100
    elif units not in ('hpa', 'millibars', 'mbar'):
        raise Era5Error('Unrecognized ERA5 pressure units.')
    lon = (lon + 180) % 360 - 180
    order = [np.argsort(pressure), np.argsort(lat)[::-1], np.argsort(lon)]
    pressure, lat, lon = [v[o] for v, o in zip((pressure, lat, lon), order)]
    data = data[np.ix_(*order)]

    units = str(getattr(var, 'units', '')).replace(' ', '').lower()
    if units not in UNITS[name]:
        raise Era5Error(f'Unrecognized ERA5 {name} units.')
    return data, pressure, lat, lon


def read_ecmwf(model, filename, minlat, maxlat, minlon, maxlon, constants,
               humidity='Q', verbose=False):
    """Replacement of pyaps3.era.get_ecmwf for CDS NetCDF files.

    Returns pressure [Pa] per level, latitude and longitude grids, height
    (geopotential / g) [m], temperature [K] and water-vapour partial
    pressure [Pa] inside the requested bounds.
    """
    if model.upper() != 'ERA5' or humidity != 'Q':
        raise Era5Error('The PHASE NetCDF adapter supports ERA5 specific humidity only.')
    datasets = open_datasets(filename)
    try:
        if not datasets:
            raise Era5Error('CDS archive has no NetCDF pressure-level fields.')
        fields = {}
        axes = None
        for dataset in datasets:
            for name in ('z', 't', 'q'):
                if name not in dataset.variables:
                    continue
                if name in fields:
                    raise Era5Error(f'Duplicate ERA5 variable: {name}')
                data, pressure, lat, lon = read_field(dataset, name)
                if axes is not None and not all(np.array_equal(a, b)
                                                for a, b in zip(axes, (pressure, lat, lon))):
                    raise Era5Error('ERA5 fields do not share pressure and geographic axes.')
                axes = (pressure, lat, lon)
                fields[name] = data
        if set(fields) != {'z', 't', 'q'}:
            raise Era5Error('ERA5 requires geopotential, temperature and specific humidity.')
        pressure, lat, lon = axes
        if not np.array_equal(pressure, np.asarray(PRESSURE_LEVELS)):
            raise Era5Error('ERA5 is missing required pressure levels.')

        # Crop to the bounds requested by PyAPS (PS plus interpolation halo).
        yi = np.flatnonzero((lat > minlat) & (lat < maxlat))
        xi = np.flatnonzero((lon > minlon) & (lon < maxlon))
        if len(yi) < 2 or len(xi) < 2:
            raise Era5Error('ERA5 does not cover the PS and interpolation halo.')
        z, t, q = [fields[k][:, yi, :][:, :, xi] for k in ('z', 't', 'q')]
        if not all(np.isfinite(v).all() for v in (z, t, q)):
            raise Era5Error('Missing ERA5 pressure-level values.')
        if np.any(t <= 0) or np.any(q < 0) or np.any(q >= 1):
            raise Era5Error('Invalid ERA5 temperature or specific humidity.')

        # Vapour pressure from specific humidity, e = q p / (eps + (1 - eps) q)
        # with eps = Rd/Rv, written with alpha = Rv/Rd = 1/eps.
        gridlon, gridlat = np.meshgrid(lon[xi], lat[yi])
        p = pressure * 100
        alpha = constants['Rv'] / constants['Rd']
        vapour = q * p[:, None, None] * alpha / (1 + (alpha - 1) * q)
        return p, gridlat, gridlon, z / constants['g'], t, vapour
    finally:
        for dataset in datasets:
            dataset.close()


def install_reader():
    """Use PyAPS' ERA reader interface without importing the unused pygrib.

    This is confined to the ERA5 subprocess, pinned to the validated PyAPS
    release. It does not modify site-packages or any user's Python session.
    """
    import importlib.metadata
    if importlib.metadata.version('pyaps3') != '0.3.7':
        raise Era5Error('PHASE ERA5 requires the validated PyAPS 0.3.7 adapter.')
    import pyaps3
    module = types.ModuleType('pyaps3.era')
    module.get_ecmwf = read_ecmwf
    sys.modules['pyaps3.era'] = module
    pyaps3.era = module


def validate_time(filename, expected):
    """Reject a cached or downloaded file that is not for the UTC hour EXPECTED
    (a timezone-aware datetime), including each member of a ZIP bundle."""
    from datetime import datetime, timezone
    from netCDF4 import num2date
    datasets = open_datasets(filename)
    try:
        if not datasets:
            raise Era5Error('ERA5 contains no NetCDF fields.')
        for dataset in datasets:
            name = next((v for v in ('valid_time', 'time') if v in dataset.variables), None)
            if name is None:
                raise Era5Error('ERA5 acquisition hour metadata is missing.')
            var = dataset[name]
            if var.size != 1:
                raise Era5Error('ERA5 cache entry contains multiple hours.')
            dt = num2date(var[:], var.units, calendar=getattr(var, 'calendar', 'standard')).ravel()[0]
            actual = datetime(dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second,
                              tzinfo=timezone.utc)
            if abs((actual - expected).total_seconds()) > 0.001:
                raise Era5Error('ERA5 weather data do not match the requested UTC hour.')
    finally:
        for dataset in datasets:
            dataset.close()
