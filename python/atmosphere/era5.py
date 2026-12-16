"""ERA5 pressure-level delays at PSI points, using CDS and PyAPS.

Called by matlab/+phase_stamps/prepareAtmosphere.m as

    python era5.py --request <files/atmosphere/era5_request.json>

The request names a MAT file with the PS geometry (lon, lat, height,
incidenceDeg, 1-based interferogram pairs), the UTC time of each
acquisition, the radar wavelength, the cache folder and the output path.
The output is TRAIN's tca*.mat (variable ph_tropo_era5, radians) plus a
provenance JSON next to it. Both files are an internal PHASE interface.

For each acquisition the two ERA5 hours that bracket its UTC time are
downloaded (one CDS request per hour, cached and checked by SHA-256), PyAPS
computes the hydrostatic + wet delay along the LOS of every PS, and the two
hours are interpolated linearly in time.

Sign: positive excess path gives positive master-minus-slave phase, as in
TRAIN (ph_tropo = 4*pi/lambda*(slave - master) path); ps_plot converts that
phase to negative LOS displacement.

Credentials come from the PHASE user profile or an existing CDS setup (see
cds_setup.py); they never enter the request, the outputs or the log.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import loadmat, savemat

from era5_netcdf import Era5Error

LEVELS = [1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175,
          200, 225, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700,
          750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000]

# Concurrent CDS requests. CDS queues the requests of each user; a few in
# parallel shorten the wait without flooding the queue.
DOWNLOAD_WORKERS = 4


def bracket(instant):
    """Return the ERA5 hours before and after INSTANT and the time weight.

    The weight is the fraction of the hour elapsed (0 when INSTANT is on
    the hour). Day, month and year changes are handled by datetime.
    """
    lower = instant.replace(minute=0, second=0, microsecond=0)
    weight = (instant - lower).total_seconds() / 3600
    return lower, lower + timedelta(hours=1), weight


def cds_request(hour, bounds):
    """CDS request for one hour: geopotential, temperature and humidity on
    all 37 pressure levels, as NetCDF, over BOUNDS [north, west, south, east]."""
    return {'product_type': ['reanalysis'],
            'variable': ['geopotential', 'temperature', 'specific_humidity'],
            'pressure_level': [str(p) for p in LEVELS],
            'year': [hour.strftime('%Y')], 'month': [hour.strftime('%m')],
            'day': [hour.strftime('%d')], 'time': [hour.strftime('%H:00')],
            'area': bounds, 'data_format': 'netcdf', 'download_format': 'unarchived'}


def weather_file(hour, bounds, cache):
    """Return the cached ERA5 file of HOUR, downloading it when missing.

    The file name contains a hash of the request, so a different area never
    reuses it. A receipt JSON stores the request and the SHA-256 of the
    file: a mismatch stops the run. Downloads go to a temporary .part file
    and are moved into place only after the format and the hour are
    checked, so partial files are never reused.
    """
    from era5_netcdf import validate_time
    request = cds_request(hour, bounds)
    key = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:20]
    path = cache / f'ERA5_{hour:%Y%m%d_%H}_{key}.nc'
    receipt = path.with_suffix('.json')
    if path.is_file() and receipt.is_file():
        saved = json.loads(receipt.read_text())
        if saved.get('sha256') != hashlib.sha256(path.read_bytes()).hexdigest():
            raise Era5Error(f'ERA5 cache integrity check failed: {path.name}. '
                            'Remove this cache entry and retry.')
        validate_time(path, hour)
        return path

    from uuid import uuid4
    from cds_setup import create_client
    temporary = path.with_suffix(f'.{uuid4().hex}.part')
    try:
        print(f'ERA5: requesting {hour:%Y-%m-%d %H:00} UTC', flush=True)
        client = create_client()
        client.retrieve('reanalysis-era5-pressure-levels', request, str(temporary))
        # NetCDF3 ('CDF'), NetCDF4/HDF5, or a ZIP when CDS splits variables.
        with temporary.open('rb') as stream:
            magic = stream.read(8)
        if not (magic.startswith(b'CDF') or magic.startswith(b'\x89HDF') or magic.startswith(b'PK')):
            raise Era5Error('CDS did not return NetCDF pressure-level data.')
        validate_time(temporary, hour)
        digest = hashlib.sha256(temporary.read_bytes()).hexdigest()
        temporary.replace(path)
        receipt.write_text(json.dumps({'request': request, 'sha256': digest}, indent=2))
    finally:
        temporary.unlink(missing_ok=True)
    return path


def download_all(hours, bounds, cache):
    """Fetch every hour in HOURS (cache or CDS), DOWNLOAD_WORKERS at a time.

    Returns {hour: path}. The first failure cancels the requests not yet
    started and is raised after the running ones end.
    """
    with ThreadPoolExecutor(max_workers=DOWNLOAD_WORKERS) as pool:
        futures = {hour: pool.submit(weather_file, hour, bounds, cache) for hour in hours}
        try:
            return {hour: future.result() for hour, future in futures.items()}
        except BaseException:
            for future in futures.values():
                future.cancel()
            raise


def point_delays(path, lon, lat, height, incidence):
    """LOS delay (hydrostatic + wet) at each PS from one ERA5 file.

    PyAPS returns the excess path in metres along the LOS when the
    wavelength is given as 4*pi. The PS are passed as one row of points, so
    no grid or resampled topography is involved.
    """
    from era5_netcdf import install_reader
    install_reader()
    import pyaps3
    geometry = [np.asarray(v, dtype=float).reshape(1, -1).copy()
                for v in (height, lat, lon, incidence)]
    model = pyaps3.PyAPS(str(path), geometry[0], geometry[1], geometry[2],
                         inc=geometry[3], grib='era5', model='ERA5',
                         humidity='Q', Del='comb', verb=False)
    # PyAPS would silently fill out-of-domain points with zero or clamp the
    # heights: refuse instead of returning such delays.
    if (np.min(height) < model.hgt.min() or np.max(height) + 100 >= model.hgt.max()
            or np.min(lat) < np.min(model.latlist) or np.max(lat) > np.max(model.latlist)
            or np.min(lon) < np.min(model.lonlist) or np.max(lon) > np.max(model.lonlist)):
        raise Era5Error('PS geometry is outside the available ERA5 interpolation domain.')
    result = np.asarray(model.getdelay(wvl=4*np.pi, writeStations=False)).ravel()
    if result.size != len(lon) or not np.isfinite(result).all() or np.any(result <= 0):
        raise Era5Error('ERA5 contains missing or invalid atmospheric delays; '
                        'no zero-filled correction was applied.')
    return result


def interferometric_phase(delays, pairs, wavelength):
    """Phase [rad] of each interferogram from per-acquisition delays [m].

    DELAYS is N PS x M acquisitions; PAIRS rows are zero-based
    [master, slave] indices. Returns 4*pi/lambda*(slave - master).
    """
    return (4*np.pi/wavelength) * (delays[:, pairs[:, 1]] - delays[:, pairs[:, 0]])


def read_request(request_path):
    """Load and check the request and geometry written by MATLAB."""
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
        raise Era5Error('ERA5 requires finite PS coordinates, heights, incidence angles '
                        '(0–85 degrees) and a positive wavelength.')
    if np.ptp(lon) > 180:
        raise Era5Error('An AOI crossing the antimeridian must be split before ERA5 processing.')
    times = [datetime.fromisoformat(t.replace('Z', '+00:00')).astimezone(timezone.utc)
             for t in request['acquisitionUtc']]
    if (not times or any(a >= b for a, b in zip(times, times[1:]))
            or len(request['timeSources']) != len(times)):
        raise Era5Error('ERA5 acquisition times must be increasing and match their provenance.')
    pairs = np.asarray(geometry['pairs'], dtype=int).reshape(-1, 2) - 1
    if np.any(pairs < 0) or np.any(pairs >= len(times)):
        raise Era5Error('Interferogram dates do not match ERA5 acquisition dates.')
    return request, (lon, lat, height, incidence), times, pairs, wavelength


def run(request_path):
    """Compute the ERA5 interferometric phase and write tca*.mat + provenance."""
    request, (lon, lat, height, incidence), times, pairs, wavelength = read_request(request_path)

    # Area of the requests: PyAPS needs a 1.2-degree halo around the PS;
    # 2 degrees, rounded to whole degrees, keep the cache reusable.
    bounds = [min(90, np.ceil(lat.max()+2)), max(-180, np.floor(lon.min()-2)),
              max(-90, np.floor(lat.min()-2)), min(180, np.ceil(lon.max()+2))]
    cache = Path(request['cache']).expanduser()
    cache.mkdir(parents=True, exist_ok=True)

    # 1 - Weather files of every bracketing hour (parallel downloads).
    brackets = [bracket(instant) for instant in times]
    hours = sorted({h for low, high, w in brackets for h in ([low] if w == 0 else [low, high])})
    files = download_all(hours, bounds, cache)

    # 2 - Delays per acquisition, interpolated in time. Only the delays of
    # the current and following hours are kept in memory.
    delays = np.empty((len(lon), len(times)))
    sources = []
    memo = {}
    for i, (low, high, weight) in enumerate(brackets):
        values = []
        for hour in ([low] if weight == 0 else [low, high]):
            if hour not in memo:
                path = files[hour]
                memo[hour] = point_delays(path, lon, lat, height, incidence)
                sources.append({'hourUtc': hour.isoformat(), 'file': path.name,
                                'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
            values.append(memo[hour])
        delays[:, i] = values[0] if weight == 0 else (1-weight)*values[0] + weight*values[1]
        memo = {k: v for k, v in memo.items() if k >= low}
        print(f'ERA5: delays {i+1}/{len(times)} acquisitions', flush=True)

    # 3 - Interferometric phase for TRAIN/StaMPS step 7, written atomically.
    phase = interferometric_phase(delays, pairs, wavelength)
    output = Path(request['output'])
    temporary = output.with_suffix('.tmp.mat')
    savemat(temporary, {'ph_tropo_era5': phase}, appendmat=False, do_compression=True)
    temporary.replace(output)
    provenance = {'provider': 'ERA5 / PyAPS', 'dataset': 'reanalysis-era5-pressure-levels',
                  'pyapsVersion': importlib.metadata.version('pyaps3'),
                  'cdsapiVersion': importlib.metadata.version('cdsapi'),
                  'acquisitionUtc': request['acquisitionUtc'],
                  'timeSources': request['timeSources'], 'weatherFiles': sources,
                  'inputAdapter': 'CDS NetCDF / PHASE', 'components': 'hydrostatic + wet',
                  'timeInterpolation': 'linear between bracketing UTC hours',
                  'phaseConvention': '4*pi/lambda*(slave_LOS_path-master_LOS_path)',
                  'wavelengthM': wavelength, 'units': 'radians', 'nominalGridDegrees': 0.25}
    output.with_suffix('.json').write_text(json.dumps(provenance, indent=2))


def failure_message(exc):
    """Message for the PHASE log. Errors raised by PHASE (Era5Error) are
    shown as they are; third-party errors are never echoed, because CDS
    messages can contain account data, but a missing licence or a rejected
    token is recognised from the HTTP status or the text."""
    if isinstance(exc, Era5Error):
        return f'ERA5 failed: {exc} No atmospheric correction was substituted.'
    status = getattr(getattr(exc, 'response', None), 'status_code', None)
    text = str(exc).lower()
    if 'licen' in text or 'terms of use' in text:
        hint = ('CDS refused the request because the ERA5 pressure-level licence has not been '
                'accepted for this account. Accept it on the dataset download page and retry.')
    elif status == 401 or 'authentication' in text or 'unauthori' in text:
        hint = 'CDS rejected the credentials. Verify and save your CDS API key again in Atmospheric correction.'
    elif status == 403:
        hint = ('CDS refused the request (HTTP 403). Usually the ERA5 pressure-level licence '
                'has not been accepted for this account.')
    else:
        hint = 'Check CDS setup/licence, date availability, cache and geometry.'
    return f'ERA5 failed ({type(exc).__name__}). {hint} No atmospheric correction was substituted.'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--request', required=True)
    args = parser.parse_args()
    try:
        run(args.request)
    except Exception as exc:  # noqa: BLE001 (reported without third-party text)
        print(failure_message(exc), file=sys.stderr)
        sys.exit(1)
