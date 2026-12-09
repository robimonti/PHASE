"""COSMO-SkyMed master selection (preprocessing step 0).

With csk_master_selection.json (written by PHASE from the orbit metadata)
the candidates are the five acquisitions with the highest expected
coherence as master (temporal, perpendicular and Doppler baselines; Hooper
et al., 2007), screened for rain and snow over the AOI
(phase_csk_weather.py). Without it, the legacy rule applies: temporal
centre, late summer, and daily rain.

Usage: python CSK_master_selector.py project.conf
"""

import os
import sys
import glob
import shutil
import json
import urllib.request
import re
from datetime import datetime
from statistics import median
from phase_subprocess import log_console


def load_ranking(project):
    """Path of csk_master_selection.json and its content (None if unreadable)."""
    path = os.path.join(project, 'csk_master_selection.json')
    if not os.path.isfile(path):
        return path, None
    try:
        with open(path, 'r', encoding='utf-8') as handle:
            return path, json.load(handle)
    except (OSError, ValueError) as error:
        print(f"Warning: cannot read {path} ({error}).")
        return path, None


def save_selection(path, ranking, selection):
    """Store the final selection in the ranking file, when there is one."""
    if ranking is None:
        return
    ranking['selection'] = selection
    with open(path, 'w', encoding='utf-8') as handle:
        json.dump(ranking, handle, indent=2)


def acquisition_clock(ranking, date, files):
    """Acquisition time HH:MM:SS from the ranking, else from the file name."""
    for item in (ranking or {}).get('acquisitions') or []:
        if item.get('date') == date and item.get('time'):
            return item['time']
    match = re.search(r'_\d{8}(\d{2})(\d{2})(\d{2})_', os.path.basename(files[0]))
    return ':'.join(match.groups()) if match else '00:00:00'

inputfile = sys.argv[1]
bar_message = '\n#####################################################################\n'

print(bar_message)
print("################### CSK MASTER AUTO-SELECTION #######################")
print("## INPUT PARAMETERS ##")

try:
    with open(inputfile, 'r') as in_file:
        for line in in_file.readlines():
            if "PROJECTFOLDER" in line:
                PROJECT = line.split('=')[1].strip()
            if "LONMIN" in line:
                LONMIN = float(line.split('=')[1].strip())
            if "LATMIN" in line:
                LATMIN = float(line.split('=')[1].strip())
            if "LONMAX" in line:
                LONMAX = float(line.split('=')[1].strip())
            if "LATMAX" in line:
                LATMAX = float(line.split('=')[1].strip())
            if "AUTO_MASTER" in line:
                AUTO_MASTER = int(line.split('=')[1].strip())
            if "MASTER_DATE" in line:
                MANUAL_MASTER = line.split('=')[1].strip()
except Exception as e:
    print(f"Error reading config: {e}")
    sys.exit(1)

with log_console(os.path.join(PROJECT, 'logs', 'CSK_master_selection.log')):
    slaves_dir = os.path.join(PROJECT, 'slaves')
    master_dir = os.path.join(PROJECT, 'master')

    if not os.path.exists(master_dir):
        os.makedirs(master_dir)

    # 1. Manual Override Check
    if getattr(sys.modules[__name__], 'AUTO_MASTER', 1) == 0:
        print(f"\n- AUTO-SELECT DISABLED. User forced Master Date: {MANUAL_MASTER}")
        target_date = MANUAL_MASTER
        if not re.fullmatch(r'\d{8}', target_date):
            raise ValueError('Manual CSK master date must use YYYYMMDD.')
        # Recursive search for manual date
        files_to_move = glob.glob(os.path.join(slaves_dir, "**", f"*{target_date}*.h5"), recursive=True)
        matching = []
        for path in files_to_move:
            acquisition = re.search(r'_(\d{8})\d{6}_', os.path.basename(path))
            if acquisition and acquisition.group(1) == target_date:
                matching.append(path)
        files_to_move = matching
        if not files_to_move:
            raise ValueError(f'No CSK HDF5 acquisition found for manual master {target_date}.')
        destination = os.path.join(master_dir, target_date)
        os.makedirs(destination, exist_ok=True)
        for f in files_to_move:
            shutil.move(f, os.path.join(destination, os.path.basename(f)))
        print(f"Moved {len(files_to_move)} file(s) to master folder.")
        ranking_path, ranking = load_ranking(PROJECT)
        save_selection(ranking_path, ranking, {'mode': 'manual', 'master': target_date})
        sys.exit(0)

    print("\n- AUTO-SELECT ENABLED. Analyzing CSK stack...")

    # 2. Group downloaded acquisitions by date (Recursive search)
    h5_files = glob.glob(os.path.join(slaves_dir, "**", "*.h5"), recursive=True)
    if not h5_files:
        print("ERROR: No .h5 files found in the /slaves folder. Download may have failed.")
        sys.exit(1)

    date_to_files = {}
    for f in h5_files:
        filename = os.path.basename(f)
        match = re.search(r'_(\d{8})\d{6}_', filename)
        if match:
            date_str = match.group(1)
            if date_str not in date_to_files:
                date_to_files[date_str] = []
            date_to_files[date_str].append(f)
        else:
            print(f"Warning: Could not parse date from {filename}")

    if not date_to_files:
        sys.exit(1)

    # 3. Coherence ranking from the orbit metadata, screened for weather
    ranking_path, ranking = load_ranking(PROJECT)
    ranked = []
    if ranking and ranking.get('available'):
        ranked = [d for d in ranking.get('ranking') or [] if d in date_to_files][:5]
    if ranked:
        from phase_csk_weather import assess, choose
        print(f"  -> {ranking.get('message', '')}")
        print(f"\n- Highest expected coherence as master: {', '.join(ranked)}")
        print("- Screening rain (24 h before acquisition) and snow over the AOI (Open-Meteo archive)...")
        candidates = [{'date': d, 'time': acquisition_clock(ranking, d, date_to_files[d])} for d in ranked]
        weather = assess([LONMIN, LONMAX, LATMIN, LATMAX], candidates)
        best_date_str, reason = choose(ranked, weather)
        if reason == 'dry':
            print(f"\n*** CSK MASTER: {best_date_str} (rank {ranked.index(best_date_str) + 1} by coherence, dry) ***")
        elif reason == 'least affected':
            print(f"\n*** No dry candidate. CSK MASTER: {best_date_str} (least rain/snow among the top {len(ranked)}) ***")
        else:
            print(f"\n*** Weather unavailable. CSK MASTER: {best_date_str} (highest expected coherence) ***")
        save_selection(ranking_path, ranking, {'mode': 'automatic', 'master': best_date_str,
                                               'reason': reason, 'candidates': ranked, 'weather': weather})
        destination = os.path.join(master_dir, best_date_str)
        os.makedirs(destination, exist_ok=True)
        for f in date_to_files[best_date_str]:
            shutil.move(f, os.path.join(destination, os.path.basename(f)))
        print(f"Successfully staged {len(date_to_files[best_date_str])} file(s) for Master processing.")
        print(bar_message)
        sys.exit(0)

    print("  -> No orbit-based ranking available: using temporal centre, season and daily rain.")

    date_objects = [datetime.strptime(d, "%Y%m%d") for d in date_to_files.keys()]
    date_objects.sort()

    # 4. Legacy rule: calculate median date
    timestamps = [d.timestamp() for d in date_objects]
    median_timestamp = median(timestamps)
    median_date = datetime.fromtimestamp(median_timestamp)
    print(f"  -> Stack ranges from {date_objects[0].strftime('%Y-%m-%d')} to {date_objects[-1].strftime('%Y-%m-%d')}")
    print(f"  -> Ideal temporal center: {median_date.strftime('%Y-%m-%d')}")

    # 5. Filter for Late Summer and rank
    candidates = []
    for d in date_objects:
        days_from_median = abs((d - median_date).days)
        is_late_summer = d.month in [8, 9]
        candidates.append({
            'date_obj': d,
            'date_str': d.strftime("%Y%m%d"),
            'api_str': d.strftime("%Y-%m-%d"),
            'days_from_median': days_from_median,
            'is_late_summer': is_late_summer
        })

    candidates.sort(key=lambda x: (not x['is_late_summer'], x['days_from_median']))
    top_candidates = candidates[:5]
    print(f"\n- Querying Open-Meteo Historical API for top {len(top_candidates)} candidates...")

    center_lat = (LATMIN + LATMAX) / 2.0
    center_lon = (LONMIN + LONMAX) / 2.0

    # 6. Ping API and select optimal date
    best_date_str = None
    lowest_rain = 999.0

    for cand in top_candidates:
        api_url = f"https://archive-api.open-meteo.com/v1/archive?latitude={center_lat}&longitude={center_lon}&start_date={cand['api_str']}&end_date={cand['api_str']}&daily=precipitation_sum&timezone=GMT"

        try:
            req = urllib.request.Request(api_url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=15) as response:
                data = json.loads(response.read().decode())
            rain_mm = data['daily']['precipitation_sum'][0]
            if rain_mm is None: rain_mm = 0.0

            print(f"  -> {cand['api_str']} (Offset: {cand['days_from_median']} days): {rain_mm} mm precipitation.")

            if rain_mm == 0.0:
                best_date_str = cand['date_str']
                lowest_rain = 0.0  # THE FIX: Prevents ghost fallback message
                print(f"\n*** OPTIMAL CSK MASTER FOUND: {best_date_str} (0.0mm rain) ***")
                break
            elif rain_mm < lowest_rain:
                lowest_rain = rain_mm
                best_date_str = cand['date_str']

        except Exception as e:
            print(f"  -> {cand['api_str']}: API Request failed ({e}).")
            if best_date_str is None: best_date_str = cand['date_str']

    if best_date_str and best_date_str != candidates[0]['date_str'] and lowest_rain > 0:
        print(f"\n*** SUB-OPTIMAL WEATHER. Selecting driest candidate: {best_date_str} ({lowest_rain}mm rain) ***")

    # 7. Move the winning files into a date subfolder in /master
    print(f"\n- Moving Master acquisition {best_date_str} to /master folder...")
    files_to_move = date_to_files[best_date_str]

    # Creates the YYYYMMDD folder inside /master
    master_date_folder = os.path.join(master_dir, best_date_str)
    if not os.path.exists(master_date_folder):
        os.makedirs(master_date_folder)

    for f in files_to_move:
        shutil.move(f, os.path.join(master_date_folder, os.path.basename(f)))

    print(f"Successfully staged {len(files_to_move)} file(s) for Master processing.")
    print(bar_message)
