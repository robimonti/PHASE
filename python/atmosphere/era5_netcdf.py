"""CDS NetCDF input adapter for PyAPS 0.3.7.

Only file decoding and conversion to PyAPS' documented pressure/height/T/e
arrays are handled here. Vertical integration, refractivity, dry/wet delay and
LOS interpolation remain in PyAPS. NetCDF avoids its pygrib dependency, which
has no pip wheels for Windows. Fields are keyed by name, never message order.
"""
from pathlib import Path
import sys
import types
import zipfile

import numpy as np

PRESSURE_LEVELS = [1,2,3,5,7,10,20,30,50,70,100,125,150,175,200,225,250,
                   300,350,400,450,500,550,600,650,700,750,775,800,825,850,
                   875,900,925,950,975,1000]


def read_ecmwf(model, filename, minlat, maxlat, minlon, maxlon, constants,
               humidity='Q', verbose=False):
    if model.upper() != 'ERA5' or humidity != 'Q':
        raise ValueError('The PHASE NetCDF adapter supports ERA5 specific humidity only.')
    from netCDF4 import Dataset
    datasets = []
    try:
        if zipfile.is_zipfile(filename):
            with zipfile.ZipFile(filename) as archive:
                for name in archive.namelist():
                    if name.lower().endswith('.nc'):
                        datasets.append(Dataset('inmemory.nc', memory=archive.read(name)))
        else:
            datasets.append(Dataset(str(filename)))
        if not datasets:
            raise ValueError('CDS archive has no NetCDF pressure-level fields.')
        fields = {}; axes = None
        for dataset in datasets:
            for name in ('z', 't', 'q'):
                if name not in dataset.variables:
                    continue
                if name in fields:
                    raise ValueError(f'Duplicate ERA5 variable: {name}')
                var = dataset[name]; dims = list(var.dimensions)
                data = np.ma.filled(var[:], np.nan)
                coords = []
                selected = []
                for aliases in (('pressure_level', 'level'), ('latitude',), ('longitude',)):
                    found = next((v for v in aliases if v in dims), None)
                    if found is None:
                        raise ValueError(f'Missing ERA5 axis: {aliases[0]}')
                    selected.append(found); coords.append(np.asarray(dataset[found][:], dtype=float))
                for i in reversed(range(len(dims))):
                    if dims[i] not in selected:
                        if data.shape[i] != 1:
                            raise ValueError('Expected exactly one ERA5 time/version per cached hour.')
                        data = np.take(data, 0, axis=i); dims.pop(i)
                data = np.transpose(data, [dims.index(v) for v in selected])
                pressure, lat, lon = coords
                units = str(getattr(dataset[selected[0]], 'units', '')).lower()
                if units == 'pa': pressure = pressure / 100
                elif units not in ('hpa', 'millibars', 'mbar'):
                    raise ValueError('Unrecognized ERA5 pressure units.')
                lon = (lon + 180) % 360 - 180
                order = [np.argsort(pressure), np.argsort(lat)[::-1], np.argsort(lon)]
                pressure, lat, lon = [v[o] for v, o in zip((pressure, lat, lon), order)]
                data = data[np.ix_(*order)]
                if axes is not None and not all(np.array_equal(a,b) for a,b in zip(axes,(pressure,lat,lon))):
                    raise ValueError('ERA5 fields do not share pressure and geographic axes.')
                axes = (pressure, lat, lon)
                units = str(getattr(var, 'units', '')).replace(' ', '').lower()
                expected = {'z': ('m**2s**-2','m2s-2','m^2s^-2'), 't': ('k','kelvin'),
                            'q': ('kgkg**-1','kgkg-1','kg/kg','1')}
                if units not in expected[name]:
                    raise ValueError(f'Unrecognized ERA5 {name} units.')
                fields[name] = data
        if set(fields) != {'z','t','q'}:
            raise ValueError('ERA5 requires geopotential, temperature and specific humidity.')
        pressure, lat, lon = axes
        if not np.array_equal(pressure, np.asarray(PRESSURE_LEVELS)):
            raise ValueError('ERA5 is missing required pressure levels.')
        yi=np.flatnonzero((lat>minlat)&(lat<maxlat));xi=np.flatnonzero((lon>minlon)&(lon<maxlon))
        if len(yi)<2 or len(xi)<2:
            raise ValueError('ERA5 does not cover the PS and interpolation halo.')
        z,t,q=[fields[k][:,yi,:][:,:,xi] for k in ('z','t','q')]
        if not all(np.isfinite(v).all() for v in (z,t,q)):
            raise ValueError('Missing ERA5 pressure-level values.')
        if np.any(t<=0) or np.any(q<0) or np.any(q>=1):
            raise ValueError('Invalid ERA5 temperature or specific humidity.')
        gridlon,gridlat=np.meshgrid(lon[xi],lat[yi])
        p=pressure*100;alpha=constants['Rv']/constants['Rd']
        vapour=q*p[:,None,None]*alpha/(1+(alpha-1)*q)
        return p,gridlat,gridlon,z/constants['g'],t,vapour
    finally:
        for dataset in datasets: dataset.close()


def install_reader():
    """Use PyAPS' ERA reader interface without importing the unused pygrib.

    This is confined to the ERA5 subprocess, pinned to the validated PyAPS
    release. It does not modify site-packages or any user's Python session.
    """
    import importlib.metadata
    if importlib.metadata.version('pyaps3') != '0.3.7':
        raise RuntimeError('PHASE ERA5 requires the validated PyAPS 0.3.7 adapter.')
    import pyaps3
    module=types.ModuleType('pyaps3.era');module.get_ecmwf=read_ecmwf
    sys.modules['pyaps3.era']=module;pyaps3.era=module


def validate_time(filename, expected):
    """Reject cached/downloaded data for a different hour, including ZIP bundles."""
    from netCDF4 import Dataset, num2date
    from datetime import datetime, timezone
    datasets=[]
    try:
        if zipfile.is_zipfile(filename):
            with zipfile.ZipFile(filename) as archive:
                datasets=[Dataset('inmemory.nc',memory=archive.read(name))
                          for name in archive.namelist() if name.lower().endswith('.nc')]
        else:datasets=[Dataset(str(filename))]
        if not datasets:raise ValueError('ERA5 contains no NetCDF fields.')
        for dataset in datasets:
            name=next((v for v in ('valid_time','time') if v in dataset.variables),None)
            if name is None:raise ValueError('ERA5 acquisition hour metadata is missing.')
            var=dataset[name]
            if var.size!=1:raise ValueError('ERA5 cache entry contains multiple hours.')
            dt=num2date(var[:],var.units,calendar=getattr(var,'calendar','standard')).ravel()[0]
            actual=datetime(dt.year,dt.month,dt.day,dt.hour,dt.minute,dt.second,tzinfo=timezone.utc)
            if abs((actual-expected).total_seconds())>0.001:
                raise ValueError('ERA5 weather data do not match the requested UTC hour.')
    finally:
        for dataset in datasets:dataset.close()
