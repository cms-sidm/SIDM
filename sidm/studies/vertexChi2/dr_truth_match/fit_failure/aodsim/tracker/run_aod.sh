#!/bin/bash
# Dump the generated decays and tracks of the AODSIM sample with aod_dump.py (inside cmssw-el7).
# usage: run_aod.sh CMSSW_AREA OUT.jsonl   (CMSSW_AREA: a CMSSW_10_6_29 area; AOD list: ../aod_files.txt)
H=$(cd "$(dirname "$0")" && pwd)
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$1/src" && eval $(scramv1 runtime -sh) && cd - > /dev/null
python "$H/aod_dump.py" "$H/../aod_files.txt" "$2"
