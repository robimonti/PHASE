"""CSK master weather screening and orbit-ranked selection (no network)."""
from pathlib import Path
import io
import json
import os
import subprocess
import sys
import urllib.parse

import pytest

BIN = Path(__file__).resolve().parents[1] / 'PHASE_Preprocessing/snap2stamps/bin'
sys.path.insert(0, str(BIN))
import phase_csk_weather as weather  # noqa: E402


def hourly(start, precipitation, snow):
    """Open-Meteo style hourly block from START (YYYY-MM-DD) for 48 hours."""
    from datetime import datetime, timedelta
    origin = datetime.strptime(start, '%Y-%m-%d')
    times = [(origin + timedelta(hours=h)).strftime('%Y-%m-%dT%H:%M') for h in range(48)]
    return {'time': times, 'precipitation': precipitation, 'snow_depth': snow}


def fake_opener(conditions):
    """CONDITIONS maps the acquisition date (YYYY-MM-DD, end_date) to (rain mm/h, snow m)."""
    def opener(request, timeout=None):
        query = urllib.parse.parse_qs(urllib.parse.urlparse(request.full_url).query)
        assert query['models'] == ['era5_seamless']
        lats = query['latitude'][0].split(','); lons = query['longitude'][0].split(',')
        rain, snow = conditions[query['end_date'][0]]
        block = hourly(query['start_date'][0], [rain] * 48, [snow] * 48)
        data = [{'latitude': float(a), 'longitude': float(o), 'hourly': block} for a, o in zip(lats, lons)]
        return io.BytesIO(json.dumps(data if len(data) > 1 else data[0]).encode())
    return opener


def test_grid_cells_cover_aoi_and_cap_large_areas():
    assert weather.grid_cells([8.78, 8.82, 46.06, 46.08]) == [(8.8, 46.1)]
    assert len(weather.grid_cells([8.74, 8.86, 46.0, 46.0])) == 3
    assert len(weather.grid_cells([5.0, 12.0, 44.0, 47.0])) == 25


def test_window_is_the_24_hours_before_acquisition():
    from datetime import datetime
    precipitation = [0.0] * 48
    precipitation[29] = 2.0   # 2025-01-15T05:00, hour ending 05:00, inside
    precipitation[5] = 9.0    # 2025-01-14T05:00, more than 24 h before, outside
    cell = weather.summarise_cell({'latitude': 46.1, 'longitude': 8.8,
                                   'hourly': hourly('2025-01-14', precipitation, [0.2] * 48)},
                                  datetime(2025, 1, 15, 5, 12))
    assert cell['precipitation24h'] == 2.0 and cell['snowDepth'] == 0.2


def test_classification_and_choice_prefer_dry_then_least_affected():
    conditions = {'2025-06-01': (0.5, 0.0), '2025-07-01': (0.0, 0.0), '2025-02-01': (0.0, 0.3)}
    result = weather.assess([8.78, 8.82, 46.06, 46.08],
                            [{'date': '20250601', 'time': '05:12:00'}, {'date': '20250701', 'time': '05:12:00'},
                             {'date': '20250201', 'time': '05:12:00'}],
                            opener=fake_opener(conditions), log=lambda *_: None)
    status = {entry['date']: entry['status'] for entry in result['candidates']}
    assert status == {'20250601': 'wet', '20250701': 'dry', '20250201': 'snow'}
    assert weather.choose(['20250601', '20250701', '20250201'], result) == ('20250701', 'dry')
    assert weather.choose(['20250201', '20250601'], result) == ('20250601', 'least affected')


def test_failed_requests_leave_candidates_unscreened():
    def broken(*_, **__):
        raise OSError('offline')
    result = weather.assess([8.78, 8.82, 46.06, 46.08], [{'date': '20250601', 'time': '05:12:00'}],
                            opener=broken, log=lambda *_: None)
    assert result['candidates'][0]['status'] == 'unknown'
    assert weather.choose(['20250601'], result) == ('20250601', 'unscreened')


SELECTOR = r'''
import io, json, runpy, sys, urllib.parse, urllib.request
from pathlib import Path
target = Path(sys.argv[1]); config = sys.argv[2]; conditions = json.loads(sys.argv[3])
sys.path.insert(0, str(target.parent))
def opener(request, timeout=None):
    query = urllib.parse.parse_qs(urllib.parse.urlparse(request.full_url).query)
    rain = conditions[query['end_date'][0]]
    times = []
    from datetime import datetime, timedelta
    origin = datetime.strptime(query['start_date'][0], '%Y-%m-%d')
    times = [(origin + timedelta(hours=h)).strftime('%Y-%m-%dT%H:%M') for h in range(48)]
    block = {'time': times, 'precipitation': [rain] * 48, 'snow_depth': [0.0] * 48}
    return io.BytesIO(json.dumps({'latitude': 46.1, 'longitude': 8.8, 'hourly': block}).encode())
urllib.request.urlopen = opener
sys.argv = [str(target), config]
runpy.run_path(str(target), run_name='__main__')
'''


@pytest.mark.parametrize('auto', [True, False])
def test_selector_uses_orbit_ranking_and_records_selection(tmp_path, auto):
    project = tmp_path / 'CSK project'
    (project / 'slaves').mkdir(parents=True)
    dates = ['20250501', '20250601', '20250701']
    for date in dates:
        (project / 'slaves' / f'CSKS1_SCS_B_{date}051200_{date}051207.h5').write_bytes(b'HDF fixture')
    ranking = {'available': True, 'message': 'test ranking', 'bounds': [8.78, 8.82, 46.06, 46.08],
               'ranking': ['20250601', '20250701', '20250501'], 'recommended': '20250601',
               'acquisitions': [{'date': d, 'time': '05:12:00'} for d in dates]}
    (project / 'csk_master_selection.json').write_text(json.dumps(ranking))
    config = project / 'project_master.conf'
    config.write_text('\n'.join([f'PROJECTFOLDER={project}', 'LONMIN=8.78', 'LATMIN=46.06', 'LONMAX=8.82',
                                 'LATMAX=46.08', f'AUTO_MASTER={int(auto)}', 'MASTER_DATE=20250501']))
    conditions = {'2025-06-01': 1.0, '2025-07-01': 0.0, '2025-05-01': 0.0}
    result = subprocess.run([sys.executable, '-c', SELECTOR, str(BIN / 'CSK_master_selector.py'), str(config),
                             json.dumps(conditions)], capture_output=True, text=True, env=dict(os.environ))
    assert result.returncode == 0, result.stdout + result.stderr
    expected = '20250701' if auto else '20250501'
    assert len(list((project / 'master' / expected).glob('*.h5'))) == 1
    selection = json.loads((project / 'csk_master_selection.json').read_text())['selection']
    assert selection['master'] == expected
    assert selection['mode'] == ('automatic' if auto else 'manual')
    if auto:
        assert selection['reason'] == 'dry' and selection['candidates'][0] == '20250601'


def test_preview_cli_screens_top_candidates_and_manual_date(tmp_path):
    ranking = {'available': True, 'bounds': [8.78, 8.82, 46.06, 46.08],
               'ranking': [f'202501{d:02d}' for d in range(1, 8)],
               'acquisitions': [{'date': f'202501{d:02d}', 'time': '05:12:00'} for d in range(1, 8)]}
    path = tmp_path / 'csk_master_selection.json'
    path.write_text(json.dumps(ranking))
    runner = r'''
import sys, urllib.request
sys.path.insert(0, sys.argv[1])
def offline(*args, **kwargs):
    raise OSError('offline')
urllib.request.urlopen = offline
sys.argv = ['phase_csk_weather.py', '--selection', sys.argv[2], '--master', '20250107']
import phase_csk_weather
phase_csk_weather.main()
'''
    result = subprocess.run([sys.executable, '-c', runner, str(BIN), str(path)], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    selection = json.loads(path.read_text())['selection']
    assert selection['mode'] == 'manual' and selection['master'] == '20250107'
    assert selection['candidates'] == ['20250101', '20250102', '20250103', '20250104', '20250105', '20250107']
    assert selection['suggested'] == '20250101' and selection['reason'] == 'unscreened'
