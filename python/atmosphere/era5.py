"""ERA5 pressure-level delays at PSI points, using CDS and PyAPS.

Input/output MAT files are an internal PHASE interface. Credentials are resolved from the PHASE user profile or existing CDS settings;
they never enter a project request or result file.
Positive excess path gives positive master-minus-slave interferometric phase,
as in TRAIN. ps_plot converts that phase to negative LOS displacement.
"""
import argparse
from datetime import datetime, timedelta, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import loadmat, savemat

LEVELS = [1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175,
          200, 225, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700,
          750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000]


def bracket(instant):
    """Hours and interpolation weight, including UTC day/year rollover."""
    lower = instant.replace(minute=0, second=0, microsecond=0)
    weight = (instant - lower).total_seconds() / 3600
    return lower, lower + timedelta(hours=1), weight


def cds_request(hour, bounds):
    return {'product_type': ['reanalysis'],
            'variable': ['geopotential', 'temperature', 'specific_humidity'],
            'pressure_level': [str(p) for p in LEVELS],
            'year': [hour.strftime('%Y')], 'month': [hour.strftime('%m')],
            'day': [hour.strftime('%d')], 'time': [hour.strftime('%H:00')],
            'area': bounds, 'data_format': 'netcdf', 'download_format': 'unarchived'}


def weather_file(hour, bounds, cache):
    """Content-addressed, atomic, verified downloads; partial files never reused."""
    request = cds_request(hour, bounds)
    key = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:20]
    path = cache / f'ERA5_{hour:%Y%m%d_%H}_{key}.nc'
    receipt = path.with_suffix('.json')
    if path.is_file() and receipt.is_file():
        saved = json.loads(receipt.read_text())
        if saved.get('sha256') == hashlib.sha256(path.read_bytes()).hexdigest():
            from era5_netcdf import validate_time
            validate_time(path,hour)
            return path
        raise ValueError(f'ERA5 cache integrity check failed: {path.name}. Remove this cache entry and retry.')
    import cdsapi
    from uuid import uuid4
    temporary = path.with_suffix(f'.{uuid4().hex}.part')
    try:
        print(f'ERA5: requesting {hour:%Y-%m-%d %H:00} UTC', flush=True)
        from cds_setup import create_client
        client = create_client()
        client.retrieve('reanalysis-era5-pressure-levels', request, str(temporary))
        # CDS may bundle the variables into separate NetCDF files.
        with temporary.open('rb') as stream:
            magic=stream.read(8)
        if not (magic.startswith(b'CDF') or magic.startswith(b'\x89HDF') or magic.startswith(b'PK')):
            raise ValueError('CDS did not return NetCDF pressure-level data.')
        from era5_netcdf import validate_time
        validate_time(temporary,hour)
        digest = hashlib.sha256(temporary.read_bytes()).hexdigest()
        temporary.replace(path)
        receipt.write_text(json.dumps({'request': request, 'sha256': digest}, indent=2))
    finally:
        temporary.unlink(missing_ok=True)
    return path


def point_delays(path, lon, lat, height, incidence):
    """PyAPS evaluates dry+wet excess path in metres along the actual LOS."""
    from era5_netcdf import install_reader
    install_reader()
    import pyaps3
    # One row, N points: no artificial spatial gridding or resampled topography.
    geometry = [np.asarray(v, dtype=float).reshape(1, -1).copy()
                for v in (height, lat, lon, incidence)]
    model = pyaps3.PyAPS(str(path), geometry[0], geometry[1], geometry[2],
                        inc=geometry[3], grib='era5', model='ERA5',
                        humidity='Q', Del='comb', verb=False)
    # PyAPS otherwise silently fills out-of-domain coordinates with zero or
    # clamps heights. Fail explicitly rather than calling those valid delays.
    if (np.min(height) < model.hgt.min() or np.max(height) + 100 >= model.hgt.max()
            or np.min(lat) < np.min(model.latlist) or np.max(lat) > np.max(model.latlist)
            or np.min(lon) < np.min(model.lonlist) or np.max(lon) > np.max(model.lonlist)):
        raise ValueError('PS geometry is outside the available ERA5 interpolation domain.')
    result = np.asarray(model.getdelay(wvl=4*np.pi, writeStations=False)).ravel()
    if result.size != len(lon) or not np.isfinite(result).all() or np.any(result <= 0):
        raise ValueError('ERA5 contains missing or invalid atmospheric delays; no zero-filled correction was applied.')
    return result


def interferometric_phase(delays, pairs, wavelength):
    """PAIR rows are zero-based master/slave indices; output is radians."""
    return (4*np.pi/wavelength) * (delays[:, pairs[:, 1]] - delays[:, pairs[:, 0]])


def run(request_path):
    request = json.loads(Path(request_path).read_text(encoding='utf-8'))
    geometry = loadmat(request['geometry'])
    lon, lat, height, incidence = [np.asarray(geometry[k], dtype=float).ravel()
                                   for k in ('lon', 'lat', 'height', 'incidenceDeg')]
    wavelength = float(request['wavelengthM'])
    if (not len(lon) or any(v.size != lon.size for v in (lat, height, incidence))
            or not all(np.isfinite(v).all() for v in (lon, lat, height, incidence))
            or np.any(abs(lat) > 90) or np.any(abs(lon) > 180)
            or np.any(incidence <= 0) or np.any(incidence >= 85)
            or not np.isfinite(wavelength) or wavelength <= 0):
        raise ValueError('ERA5 requires finite PS coordinates, heights, incidence angles (0–85 degrees) and a positive wavelength.')
    if np.ptp(lon) > 180:
        raise ValueError('An AOI crossing the antimeridian must be split before ERA5 processing.')
    times = [datetime.fromisoformat(t.replace('Z', '+00:00')).astimezone(timezone.utc)
             for t in request['acquisitionUtc']]
    if not times or any(a >= b for a,b in zip(times,times[1:])) or len(request['timeSources']) != len(times):
        raise ValueError('ERA5 acquisition times must be increasing and match their provenance.')
    pairs = np.asarray(geometry['pairs'], dtype=int).reshape(-1, 2) - 1
    if np.any(pairs < 0) or np.any(pairs >= len(times)):
        raise ValueError('Interferogram dates do not match ERA5 acquisition dates.')
    # PyAPS requires a 1.2-degree halo; request a conservative 2-degree halo.
    bounds = [min(90, np.ceil(lat.max()+2)), max(-180, np.floor(lon.min()-2)),
              max(-90, np.floor(lat.min()-2)), min(180, np.ceil(lon.max()+2))]
    cache = Path(request['cache']).expanduser(); cache.mkdir(parents=True, exist_ok=True)
    delays = np.empty((len(lon), len(times))); sources = []; memo = {}
    for i, instant in enumerate(times):
        low, high, weight = bracket(instant)
        values = []
        for hour in ([low] if weight == 0 else [low, high]):
            if hour not in memo:
                path = weather_file(hour, bounds, cache)
                memo[hour] = point_delays(path, lon, lat, height, incidence)
                sources.append({'hourUtc': hour.isoformat(), 'file': path.name,
                                'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
            values.append(memo[hour])
        delays[:, i] = values[0] if weight == 0 else (1-weight)*values[0] + weight*values[1]
        # Retain only adjacent hours; long time series must not accumulate N*epochs twice.
        memo = {k: v for k, v in memo.items() if k >= low}
        print(f'ERA5: delays {i+1}/{len(times)} acquisitions', flush=True)
    phase = interferometric_phase(delays, pairs, wavelength)
    output = Path(request['output']); temporary = output.with_suffix('.tmp.mat')
    savemat(temporary, {'ph_tropo_era5': phase}, appendmat=False, do_compression=True)
    temporary.replace(output)
    provenance = {'provider': 'ERA5 / PyAPS', 'dataset': 'reanalysis-era5-pressure-levels',
                  'pyapsVersion': importlib.metadata.version('pyaps3'),
                  'cdsapiVersion': importlib.metadata.version('cdsapi'),
                  'acquisitionUtc': request['acquisitionUtc'],
                  'timeSources': request['timeSources'], 'weatherFiles': sources,
                  'inputAdapter': 'CDS NetCDF / PHASE', 'components': 'hydrostatic + wet', 'timeInterpolation': 'linear between bracketing UTC hours',
                  'phaseConvention': '4*pi/lambda*(slave_LOS_path-master_LOS_path)',
                  'wavelengthM': wavelength, 'units': 'radians', 'nominalGridDegrees': 0.25}
    output.with_suffix('.json').write_text(json.dumps(provenance, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request', required=True)
    args = parser.parse_args()
    try:
        run(args.request)
    except Exception as exc:
        # Never echo third-party exceptions: CDS errors can contain account data.
        print(f'ERA5 failed ({type(exc).__name__}). Check CDS setup/licence, date availability, cache and geometry. '
              'No atmospheric correction was substituted.', file=sys.stderr)
        sys.exit(1)
