#!/bin/bash
# Build and run the pair refits.
# usage: run_refit.sh aod|mini WORK_DIR build [LLPNANOAOD_DIR]
#        run_refit.sh aod|mini WORK_DIR <cmsRun args: inputFiles=... maxEvents=-1 out=...>
#   aod:  CMSSW_10_6_29 (run inside cmssw-el7), with the RecoVertex_corrections of LLPNANOAOD_DIR, a clone of
#         github.com/cms-sidm/LLPNanoAOD (commit 14c5287 was used), as in the production of the 2018 ntuples
#   mini: CMSSW_16_0_10, the vertex fitter of the release
# Outputs for track_choice.py: aod18_<k>.txt for slices of ../../aodsim/aod_files.txt, and <sample>.txt for each
# sample of samples_2024.txt (its first six files).
H=$(cd "$(dirname "$0")" && pwd)
K=$1; W=$2; shift 2
source /cvmfs/cms.cern.ch/cmsset_default.sh
if [ "$K" = aod ]; then
  export SCRAM_ARCH=slc7_amd64_gcc700; R=CMSSW_10_6_29; P=PairRefit; CFG=pair_refit_cfg.py; B=BuildFile.xml
else
  export SCRAM_ARCH=el9_amd64_gcc13; R=CMSSW_16_0_10; P=PairRefitMini; CFG=pair_refit_mini_cfg.py; B=BuildFile_mini.xml
fi
cd $W
[ -d $R ] || scram p CMSSW $R
cd $R/src && eval $(scram runtime -sh)
if [ "$1" = build ]; then
  if [ "$K" = aod ]; then
    for p in VertexTools KalmanVertexFit KinematicFitPrimitives; do
      mkdir -p RecoVertex
      [ -d RecoVertex/$p ] || { cp -r $CMSSW_RELEASE_BASE/src/RecoVertex/$p RecoVertex/$p; chmod -R u+w RecoVertex/$p; }
      for d in src interface; do [ -d $2/RecoVertex_corrections/$p/$d ] && cp $2/RecoVertex_corrections/$p/$d/* RecoVertex/$p/$d/; done
    done
  fi
  mkdir -p TrackChoice/$P/plugins
  cp $H/$P.cc TrackChoice/$P/plugins/ && cp $H/$B TrackChoice/$P/plugins/BuildFile.xml
  scram b -j 6; echo build-exit $?
else
  cmsRun $H/$CFG "$@"; echo cmsrun-exit $?
fi
