#!/bin/bash
# Refit the pairs of one input file with DsaVtxDebug (csv mode) from the host, through cmssw-el7.
# usage: harness.sh CMSSW_AREA RUN_DIR INPUT_LINES OUT_PREFIX [FITS]
H=$(cd "$(dirname "$0")/.." && pwd)
CM=$1; R=$2; IN=$3; OP=$4; FITS=${5:-prod:full:10:0.01:0}
mkdir -p $R
/cvmfs/cms.cern.ch/common/cmssw-el7 -B "$(dirname $CM)" -B "$R" -B "$(dirname $IN)" --command-to-run bash $H/run_cms.sh $CM $R mode=csv inCsv=$IN outPrefix=$OP fits=$FITS > $R/$OP.log 2>&1
tail -1 $R/$OP.log
