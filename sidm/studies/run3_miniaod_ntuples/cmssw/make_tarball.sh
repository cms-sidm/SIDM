#!/bin/bash
# Make the tarball run_job.sh unpacks on a condor worker, from a built release area (setup.sh).
#   bash make_tarball.sh <work_area> <output.tgz>        e.g. bash make_tarball.sh ../../area cmssw_area.tgz
# It holds CMSSW_16_0_10 without tmp/ (the build's object files), with the package directories src/SIDMNano and
# python/SIDMNano copied (the symbolic links setup.sh made are followed), without *.pyc and __pycache__.
set -e
W=$(cd "$1" && pwd)
OUT=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
TAR=${OUT%.tgz}.tar
cd "$W"
tar -cf "$TAR" --exclude=CMSSW_16_0_10/tmp --exclude=CMSSW_16_0_10/src/SIDMNano --exclude=CMSSW_16_0_10/python/SIDMNano CMSSW_16_0_10
tar -rhf "$TAR" --exclude='*.pyc' --exclude=__pycache__ CMSSW_16_0_10/src/SIDMNano CMSSW_16_0_10/python/SIDMNano
gzip -f "$TAR"
mv "$TAR.gz" "$OUT"
ls -la "$OUT"
