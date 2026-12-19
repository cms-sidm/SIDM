#!/bin/bash
# Build the instrumented vertex fit (run inside cmssw-el7).
# usage: build.sh WORK_DIR LLPNANOAOD_DIR
#   WORK_DIR: where CMSSW_10_6_29 is created; LLPNANOAOD_DIR: a clone of github.com/cms-sidm/LLPNanoAOD
#   (commit 14c5287 was used), whose RecoVertex_corrections replace the stock RecoVertex sources.
# Then the instrumentation: SVFDebug.h/.cc, patch_fitter.py on SequentialVertexFitter.cc and
# KalmanVertexUpdator.cc, and the analyzer DsaVtxDebug with its configuration dsavtx_cfg.py.
set -e
H=$(cd "$(dirname "$0")" && pwd)
W=$1; C=$2/RecoVertex_corrections
export SCRAM_ARCH=slc7_amd64_gcc700
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $W
[ -d CMSSW_10_6_29 ] || scram p CMSSW CMSSW_10_6_29
cd CMSSW_10_6_29/src
eval $(scram runtime -sh)
for p in RecoVertex/VertexTools RecoVertex/KalmanVertexFit; do
  mkdir -p $p/src $p/interface
  for d in src interface; do cp -f $CMSSW_RELEASE_BASE/src/$p/$d/* $p/$d/ ; done
  [ -f $p/BuildFile.xml ] || cp $CMSSW_RELEASE_BASE/src/$p/BuildFile.xml $p/
done
chmod -R u+w RecoVertex
cp $C/VertexTools/src/* RecoVertex/VertexTools/src/
cp $C/VertexTools/interface/* RecoVertex/VertexTools/interface/
cp $C/KalmanVertexFit/src/* RecoVertex/KalmanVertexFit/src/
cp $H/SVFDebug.h RecoVertex/VertexTools/interface/
cp $H/SVFDebug.cc RecoVertex/VertexTools/src/
python $H/patch_fitter.py $PWD
mkdir -p VtxDebug/DsaVtxDebug/plugins VtxDebug/DsaVtxDebug/test
cp $H/DsaVtxDebug.cc $H/BuildFile.xml VtxDebug/DsaVtxDebug/plugins/
cp $H/dsavtx_cfg.py VtxDebug/DsaVtxDebug/test/
scram b -j 8 2>&1 | grep -E " error|Error |gmake: \*\*\*" | head -40
echo build-exit ${PIPESTATUS[0]}
