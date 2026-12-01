#!/bin/bash
# inside cmssw-el7: run aod_coll.py on a slice of the AOD file list.
# usage: run_aod.sh CMSSW_AREA OUT FIRST N   (CMSSW_AREA: a CMSSW_10_6_29 area)
H=$(cd "$(dirname "$0")" && pwd)
source /cvmfs/cms.cern.ch/cmsset_default.sh
pushd "$1/src" > /dev/null; eval $(scramv1 runtime -sh); popd > /dev/null
python "$H/aod_coll.py" $2 $(sed -n "$3,$(( $3 + $4 - 1 ))p" "$H/../aod_files.txt")
