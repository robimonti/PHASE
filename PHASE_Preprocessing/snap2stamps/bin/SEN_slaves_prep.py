"""Sort the Sentinel-1 slave images into one folder per date (step 1).

Usage: python SEN_slaves_prep.py project.conf

Based on snap2stamps by Jose Manuel Delgado Blasco; adapted for PHASE by
Roberto Monti.
"""

import os
from pathlib import Path
import shutil
import sys
import glob
import subprocess
import shlex
import time
inputfile = sys.argv[1]

bar_message='\n#####################################################################\n'

# Getting configuration variables from inputfile
print("############################# STEP 1 ################################\n")
print("## INPUT PARAMETERS ##")
try:
        in_file = open(inputfile, 'r')
        for line in in_file.readlines():
                if "PROJECTFOLDER" in line:
                        PROJECT = line.split('=')[1].strip()
                        print("\n- PROJECT FOLDER: ")
                        print(PROJECT)
finally:
        in_file.close()

##############################################################################
####################### Slaves sortering in folders ##########################
##############################################################################
logfolder=PROJECT+'/logs'
if not os.path.exists(logfolder):
                os.makedirs(logfolder)
errorlog=logfolder+'/SEN_split_proc_stderr.log'
outlog=logfolder+'/SEN_split_proc_stdout.log'

out_file = open(outlog, 'a')
err_file = open(errorlog, 'a')

directory=PROJECT+'/slaves'
for filename in os.listdir(directory):
    if filename.endswith(".zip") : 
        print((os.path.join(directory, filename)))
        head, tail = os.path.split(os.path.join(directory, filename))
        print(tail[17:25])
        subdirectory=directory+'/'+tail[17:25]
        if not os.path.exists(subdirectory):
            os.makedirs(subdirectory)
            #### Moving files
        source=os.path.join(directory, filename)
        destination=os.path.join(subdirectory, tail)
        print('Moving '+source+' to '+destination)
        shutil.move(source,destination)
    else:
        continue
