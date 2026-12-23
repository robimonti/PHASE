"""Sentinel-1 slaves: TOPSAR split over the AOI and orbit correction (step 2).

Usage: python SEN_splitting_slaves.py project.conf

Based on snap2stamps by Jose Manuel Delgado Blasco; adapted for PHASE by
Roberto Monti.
"""

import os
from pathlib import Path
import sys
import glob
import subprocess
import time
import zipfile
from phase_subprocess import live_popen
from phase_sentinel_swaths import (
    NO_OVERLAP, Failures, remove_product, swaths_over_aoi)

inputfile = sys.argv[1]

bar_message='\n#####################################################################\n'

print("############################# STEP 2 ################################\n")
print("## INPUT PARAMETERS ##")
try:
    MASTER = ''
    in_file = open(inputfile, 'r')
    for line in in_file.readlines():
        if "PROJECTFOLDER" in line:
            PROJECT = line.split('=')[1].strip()
            print("\n- PROJECT FOLDER: \n" + PROJECT)
        # We now expect a comma-separated list like SWATHS=IW1,IW2
        if "SWATHS" in line:
            SWATHS_STR = line.split('=')[1].strip()
            swaths = [s.strip() for s in SWATHS_STR.split(',')]
            print("\n- SWATHS TO CHECK: \n" + str(swaths))
        if line.startswith("MASTER="):
            MASTER = line.split('=')[1].strip()
        if "POLARISATION" in line:
            POLARISATION = line.split('=')[1].strip()
            print("\n- POLARIZATION: \n" + POLARISATION)
        if "LONMIN" in line:
            LONMIN = line.split('=')[1].strip()
        if "LATMIN" in line:
            LATMIN = line.split('=')[1].strip()
        if "LONMAX" in line:
            LONMAX = line.split('=')[1].strip()
        if "LATMAX" in line:
            LATMAX = line.split('=')[1].strip()
        if "GRAPHSFOLDER" in line:
            GRAPH = line.split('=')[1].strip()
        if "GPTBIN_PATH" in line:
            GPT = line.split('=')[1].strip()
        if "CACHE" in line:
            CACHE = line.split('=')[1].strip()
        if "CPU" in line:
            CPU = line.split('=')[1].strip()
finally:
    in_file.close()

# 1. Define the universal AOI Polygon
polygon = f"POLYGON (({LONMIN} {LATMIN},{LONMAX} {LATMIN},{LONMAX} {LATMAX},{LONMIN} {LATMAX},{LONMIN} {LATMIN}))"
print(f"\n- USING AOI POLYGON: \n{polygon}")
box = tuple(float(v) for v in (LONMIN, LATMIN, LONMAX, LATMAX))

#############################################################################
########### TOPSAR Splitting (Assembling) and Apply Orbit section ###########
#############################################################################
slavefolder=PROJECT+'/slaves'
splitfolder=PROJECT+'/split'
logfolder=PROJECT+'/logs'
graphfolder=PROJECT+'/graphs'

for f in [splitfolder, logfolder, graphfolder]:
    if not os.path.exists(f):
        os.makedirs(f)

graph2run=PROJECT+'/graphs/SEN_splitgraph2run.xml'
outlog=logfolder+'/SEN_split_proc_stdout.log'
out_file = open(outlog, 'a')
err_file=out_file

print(bar_message)
out_file.write(bar_message)
message='## TOPSAR Splitting and Apply Orbit (Slaves)\n'
print(message)
out_file.write(message)
print(bar_message)
out_file.write(bar_message)

failures = Failures('Slave split', out_file)

# Only the subswaths kept for the master can be coregistered.
master_swaths = [s for s in swaths if glob.glob(
    os.path.join(os.path.dirname(MASTER), f'*_split_{s}_Orb.dim'))]
if master_swaths:
    swaths = master_swaths

master_frames = len(glob.glob(os.path.join(os.path.dirname(MASTER), '*.zip')))

k = 0
for acdatefolder in sorted(os.listdir(slavefolder)):
    k += 1
    print(f'[{k}] Folder: {acdatefolder}')
    out_file.write(f'[{k}] Folder: {acdatefolder}\n')

    files = sorted(glob.glob(os.path.join(slavefolder, acdatefolder) + '/*.zip'))

    if len(files) == 0:
        continue
    if len(files) > 2:
        failures.add(acdatefolder, f'Error: {len(files)} ZIP files for this date; one or two are expected.', 1)
        continue

    if len(files) < master_frames:
        msg = (f"  -> WARNING: {acdatefolder} has one image but the master has two frames. "
               "The area of the missing frame will be empty for this date.\n")
        print(msg)
        out_file.write(msg)

    head, tail = os.path.split(str(files[0]))
    splitslavefolder=splitfolder+'/'+tail[17:25]

    if not os.path.exists(splitslavefolder):
        os.makedirs(splitslavefolder)

    # 2. Subswaths that can touch the AOI. The others are not an error.
    try:
        needed = swaths_over_aoi(files, box, swaths)
    except (zipfile.BadZipFile, OSError) as error:
        failures.add(acdatefolder, f'{type(error).__name__}: {error}', 1)
        continue
    for swath in swaths:
        if swath not in needed:
            msg = f"  -> {swath} not needed: it does not cover the AOI.\n"
            print(msg)
            out_file.write(msg)
    completed = []

    for swath in needed:
        outputname = f"{tail[17:25]}_{swath}.dim"
        output_path = os.path.join(splitslavefolder, outputname)

        print(f"  -> Splitting {swath}...")

        if len(files) == 1:
            graphxml=GRAPH+'/SEN_slave_split_applyorbit.xml'
            with open(graphxml, 'r') as file:
                filedata = file.read()
            filedata = filedata.replace('INPUTFILE', files[0])

        else:
            graphxml=GRAPH+'/SEN_slaves_assemble_split_applyorbit.xml'
            with open(graphxml, 'r') as file:
                filedata = file.read()
            filedata = filedata.replace('INPUTFILE1', files[0])
            filedata = filedata.replace('INPUTFILE2', files[1])

        # Dynamic variable replacement
        filedata = filedata.replace('IWs', swath)
        filedata = filedata.replace('POLARISATION', POLARISATION)
        filedata = filedata.replace('POLYGON', polygon)
        filedata = filedata.replace('OUTPUTFILE', output_path)

        with open(graph2run, 'w') as file:
            file.write(filedata)

        args = [GPT, graph2run, '-c', CACHE, '-q', CPU]

        process = live_popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             expected=(NO_OVERLAP, f"  -> {swath} has no burst over the AOI."))
        timeStarted = time.time()
        stdout = process.communicate()[0].decode('utf-8', errors='replace')
        timeDelta = time.time() - timeStarted

        # 3. No burst over the AOI is a normal outcome; anything else is an error
        if process.returncode == 0:
            completed.append(swath)
            msg = f"  -> Success: Split slave {swath} completed in {timeDelta:.2f}s.\n"
        elif NO_OVERLAP.search(stdout):
            remove_product(output_path)
            msg = f"  -> {swath} not needed: it does not cover the AOI.\n"
        else:
            remove_product(output_path)
            failures.add(f'{acdatefolder} {swath}', stdout, process.returncode)
            continue
        print(msg)
        out_file.write(msg)

    missing = [s for s in swaths if s not in completed]
    if master_swaths and missing and not any(i[0].startswith(acdatefolder) for i in failures.items):
        msg = (f"  -> WARNING: {acdatefolder} does not cover the AOI in {', '.join(missing)}, "
               "used by the master. " + ("That part of the AOI will be empty for this date.\n"
               if completed else "This date will be left out of the stack.\n"))
        print(msg)
        out_file.write(msg)

print(bar_message)
out_file.write(bar_message)
failures.finish()
out_file.close()
