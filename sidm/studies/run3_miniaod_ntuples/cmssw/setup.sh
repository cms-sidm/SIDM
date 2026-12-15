#!/bin/bash
# Creates the CMSSW_16_0_10 release area in WORK_AREA (required), links the SIDMNano package into it, and builds.
# Run inside el8:  /cvmfs/cms.cern.ch/common/cmssw-el8 -B <the disk you work on> -- bash setup.sh WORK_AREA
set -e
[ -n "$1" ] || { echo "usage: bash setup.sh WORK_AREA"; exit 1; }
PKG_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$1"
W=$(cd "$1" && pwd)
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$W"
[ -r CMSSW_16_0_10/src ] || scram p CMSSW CMSSW_16_0_10
cd CMSSW_16_0_10/src
eval "$(scram runtime -sh)"
mkdir -p SIDMNano
[ -e SIDMNano/MiniAODDSA ] || ln -s "$PKG_DIR/SIDMNano/MiniAODDSA" SIDMNano/MiniAODDSA
scram b -j 4
