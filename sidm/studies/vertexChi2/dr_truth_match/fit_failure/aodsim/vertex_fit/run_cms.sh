#!/bin/bash
# Run DsaVtxDebug (inside cmssw-el7).
# usage: run_cms.sh CMSSW_AREA RUN_DIR <cmsRun args...>
#   AODSIM pairs: run_cms.sh AREA RUN mode=aod inputFiles=<slice of ../aod_files.txt, comma-separated> outPrefix=aod_00
#   refits from a pair file: run_cms.sh AREA RUN mode=csv inCsv=<pairs.txt> outPrefix=<name> fits=prod:full:10:0.01:0
#   (fits: name:covariance:iterations:maximum transverse shift in cm:3D-shift switch, comma-separated)
CM=$1; R=$2; shift 2
export SCRAM_ARCH=slc7_amd64_gcc700
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $CM/src && eval $(scram runtime -sh)
mkdir -p $R && cd $R
cmsRun $CM/src/VtxDebug/DsaVtxDebug/test/dsavtx_cfg.py "$@"
echo cmsrun-exit $?
