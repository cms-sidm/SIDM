#!/bin/bash
# inside cmssw-el7: cmsRun redsa_cfg.py on lines FIRST..FIRST+N-1 of the AOD list, then redsa_read.py,
# in the current directory.
# usage: run_redsa.sh CMSSW_AREA TAG FIRST N MAXEV   (CMSSW_AREA: a CMSSW_10_6_29 area)
H=$(cd "$(dirname "$0")" && pwd)
source /cvmfs/cms.cern.ch/cmsset_default.sh
pushd "$1/src" > /dev/null; eval $(scramv1 runtime -sh); popd > /dev/null
FL=$(sed -n "$3,$(( $3 + $4 - 1 ))p" "$H/../aod_files.txt" | paste -sd,)
cmsRun "$H/redsa_cfg.py" inputFiles=$FL outputFile=redsa_$2.root maxEvents=$5 > cmsrun_$2.log 2>&1
echo cmsRun exit $?
python "$H/redsa_read.py" redsa_$2.tsv redsa_$2*.root > read_$2.log 2>&1
echo read exit $?
