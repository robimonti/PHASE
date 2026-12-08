"""Weather screening of COSMO-SkyMed master candidates over the AOI.

Precipitation and snow depth come from the Open-Meteo historical archive,
model "era5_seamless": snow depth from ERA5-Land (0.1 degree grid) and
precipitation from ERA5 (0.25 degree, about 25 km).  Every 0.1 degree cell
that touches the AOI is evaluated, up to a 5 x 5 sample for large areas; a
small AOI is covered by one or two cells and its precipitation by a single
ERA5 value, which is the resolution limit of the data.

For each candidate the 24 hours before the acquisition are screened, since
water on soil and vegetation persists after the rain stops, together with
the snow depth at the acquisition hour.  The AOI is classified as snow
covered or wet when at least half of its cells are.

Command line use (baseline preview from the PHASE interface):
    python phase_csk_weather.py --selection csk_master_selection.json --master YYYYMMDD
screens the five best-ranked acquisitions plus MASTER and stores the result
as the "selection" of that file, the same structure the master selector
writes during an automatic run.
"""

import argparse
import json
import math
import urllib.parse
import urllib.request
from datetime import datetime, timedelta

ARCHIVE_URL = 'https://archive-api.open-meteo.com/v1/archive'
CELL_DEGREES = 0.1        # ERA5-Land grid spacing (snow depth)
MAX_AXIS_POINTS = 5       # at most 5 x 5 cells per request
WET_MM = 0.1              # archive precipitation resolution
SNOW_M = 0.01             # 1 cm of snow
MAJORITY = 0.5


def grid_cells(bounds):
    """Centres (lon, lat) of the 0.1 degree cells that intersect the AOI."""
    lon_min, lon_max, lat_min, lat_max = [float(v) for v in bounds]

    def centres(low, high):
        """Cell centres along one axis, thinned to MAX_AXIS_POINTS."""
        first = math.ceil((low - CELL_DEGREES / 2) / CELL_DEGREES - 1e-9)
        last = math.floor((high + CELL_DEGREES / 2) / CELL_DEGREES + 1e-9)
        values = [round(i * CELL_DEGREES, 4) for i in range(first, last + 1)]
        if len(values) > MAX_AXIS_POINTS:
            step = (len(values) - 1) / (MAX_AXIS_POINTS - 1)
            values = [values[round(i * step)] for i in range(MAX_AXIS_POINTS)]
        return values or [round(round((low + high) / 2 / CELL_DEGREES) * CELL_DEGREES, 4)]

    return [(lon, lat) for lat in centres(lat_min, lat_max) for lon in centres(lon_min, lon_max)]


def acquisition_time(date, time='00:00:00'):
    """Datetime of an acquisition from YYYYMMDD and HH:MM:SS (UTC)."""
    return datetime.strptime(f'{date} {time or "00:00:00"}', '%Y%m%d %H:%M:%S')


def fetch(cells, moment, opener=None):
    """Hourly precipitation and snow depth for every cell around MOMENT."""
    opener = opener or urllib.request.urlopen
    query = {
        'latitude': ','.join(f'{lat:.4f}' for _, lat in cells),
        'longitude': ','.join(f'{lon:.4f}' for lon, _ in cells),
        'start_date': (moment - timedelta(days=1)).strftime('%Y-%m-%d'),
        'end_date': moment.strftime('%Y-%m-%d'),
        'hourly': 'precipitation,snow_depth',
        'models': 'era5_seamless',
        'timezone': 'GMT',
    }
    request = urllib.request.Request(f'{ARCHIVE_URL}?{urllib.parse.urlencode(query)}',
                                     headers={'User-Agent': 'PHASE-preprocessing'})
    with opener(request, timeout=20) as response:
        data = json.loads(response.read().decode())
    return data if isinstance(data, list) else [data]


def summarise_cell(location, moment):
    """24 h precipitation before MOMENT and snow depth at MOMENT for one cell."""
    hourly = location.get('hourly') or {}
    times = [datetime.strptime(t, '%Y-%m-%dT%H:%M') for t in hourly.get('time', [])]
    precipitation = hourly.get('precipitation') or []
    snow = hourly.get('snow_depth') or []
    # Each hourly precipitation value is the sum of the preceding hour.
    end = moment.replace(minute=0, second=0) + (timedelta(hours=1) if moment.minute or moment.second else timedelta())
    window = [p for t, p in zip(times, precipitation) if end - timedelta(hours=24) < t <= end]
    known = [p for p in window if p is not None]
    total = round(sum(known), 2) if window and len(known) == len(window) else None
    depth = None
    if times and snow:
        nearest = min(range(len(times)), key=lambda i: abs((times[i] - moment).total_seconds()))
        depth = snow[nearest] if nearest < len(snow) else None
    return {'lon': location.get('longitude'), 'lat': location.get('latitude'),
            'precipitation24h': total, 'snowDepth': depth}


def classify(cells):
    """AOI weather status (dry, wet, snow or unknown) and its statistics."""
    known = [c for c in cells if c['precipitation24h'] is not None]
    if not known:
        return {'status': 'unknown', 'meanPrecipitation24h': None, 'maxPrecipitation24h': None,
                'wetFraction': None, 'snowFraction': None}
    wet = sum(c['precipitation24h'] >= WET_MM for c in known) / len(known)
    snowy = [c for c in known if c['snowDepth'] is not None]
    snow = sum(c['snowDepth'] >= SNOW_M for c in snowy) / len(snowy) if snowy else 0.0
    status = 'snow' if snow >= MAJORITY else ('wet' if wet >= MAJORITY else 'dry')
    values = [c['precipitation24h'] for c in known]
    return {'status': status, 'meanPrecipitation24h': round(sum(values) / len(values), 2),
            'maxPrecipitation24h': max(values), 'wetFraction': round(wet, 2), 'snowFraction': round(snow, 2)}


def assess(bounds, candidates, opener=None, log=print):
    """Weather assessment for each candidate {'date', 'time'}."""
    cells = grid_cells(bounds)
    results = []
    for candidate in candidates:
        moment = acquisition_time(candidate['date'], candidate.get('time'))
        entry = {'date': candidate['date'], 'time': candidate.get('time') or '', 'cells': []}
        try:
            locations = fetch(cells, moment, opener)
            entry['cells'] = [summarise_cell(location, moment) for location in locations]
        except Exception as error:  # network failures leave the candidate unscreened
            entry['error'] = str(error)
            log(f"  -> {candidate['date']}: weather request failed ({error}).")
        entry.update(classify(entry['cells']))
        if 'error' not in entry:
            log(f"  -> {candidate['date']} {entry['time']} UTC: {entry['status']}, "
                f"24 h precipitation {entry['meanPrecipitation24h']} mm, "
                f"snow-covered cells {entry['snowFraction']}.")
        results.append(entry)
    return {'cellDegrees': CELL_DEGREES, 'source': 'Open-Meteo archive: ERA5 precipitation, ERA5-Land snow depth', 'candidates': results}


def choose(ranked, weather):
    """First dry candidate in coherence order; otherwise the least affected one."""
    by_date = {entry['date']: entry for entry in weather['candidates']}
    for date in ranked:
        if by_date.get(date, {}).get('status') == 'dry':
            return date, 'dry'
    screened = [d for d in ranked if by_date.get(d, {}).get('status') in ('wet', 'snow')]
    if not screened:
        return ranked[0], 'unscreened'
    best = min(screened, key=lambda d: (by_date[d]['snowFraction'], by_date[d]['wetFraction'],
                                        by_date[d]['meanPrecipitation24h'], ranked.index(d)))
    return best, 'least affected'


def main():
    """Command-line preview: screen the best candidates and store the selection."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--selection', required=True, help='csk_master_selection.json written by PHASE')
    parser.add_argument('--master', default='', help='manual master date YYYYMMDD, if any')
    arguments = parser.parse_args()
    with open(arguments.selection, 'r', encoding='utf-8') as handle:
        ranking = json.load(handle)
    if not ranking.get('available'):
        raise SystemExit(ranking.get('message') or 'No baseline ranking is available.')
    clock = {item['date']: item.get('time') for item in ranking.get('acquisitions') or []}
    candidates = list(ranking.get('ranking') or [])[:5]
    manual = arguments.master if arguments.master in clock else ''
    if manual and manual not in candidates:
        candidates.append(manual)
    weather = assess(ranking['bounds'], [{'date': d, 'time': clock.get(d)} for d in candidates])
    suggested, reason = choose(list(ranking.get('ranking') or [])[:5], weather)
    ranking['selection'] = {'mode': 'manual' if manual else 'preview', 'master': manual or suggested,
                            'suggested': suggested, 'reason': reason, 'candidates': candidates,
                            'weather': weather}
    with open(arguments.selection, 'w', encoding='utf-8') as handle:
        json.dump(ranking, handle, indent=2)


if __name__ == '__main__':
    main()
