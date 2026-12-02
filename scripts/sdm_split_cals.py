#! /usr/bin/env python
import os
import shutil
import sys
import sdmpy
import argparse

# Makes a copy of a SDM with only the calibrator data included

par = argparse.ArgumentParser(description="Make of copy of the SDM including only the cal scans.")
par.add_argument("sdmname", help="Input SDM to process")
par.add_argument("-e", "--ext", default=".cals", help="Extension to apped to SDM name for output (default = .cals)")
args = par.parse_args()

sdmpath = args.sdmname.rstrip('/')
sdmname = os.path.split(sdmpath)[1]
sdm = sdmpy.SDM(sdmpath,use_xsd=False)

# Remove the target scans
for scan in sdm.scans():
    if ('OBSERVE_TARGET' in scan.intents 
            or 'SYSTEM_CONFIGURATION' in scan.intents):
        # Remove these scans from the data set by making
        # their BDFs "missing".
        scan._main.dataUID.EntityRef.attrib['entityId'] = 'uid://evla/bdf/X1'
        scan._main.dataSize = 0
        scan._main.numIntegration = 1

# Write out the new data set
sdmout = sdmname + args.ext
sdm.write(sdmout)
print("Writing to '%s'" % (sdmout))

# Copy the BDFs
bdfoutdir = sdmout + '/ASDMBinary'
try:
    os.mkdir(bdfoutdir)
except FileExistsError:
    pass
for scan in sdm.scans():
    if os.path.exists(scan.bdf_fname):
        shutil.copy2(scan.bdf_fname, bdfoutdir)
        print("cp %s %s" % (scan.bdf_fname, bdfoutdir))

