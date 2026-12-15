#!/bin/bash
# check_s5.sh [CLUSTERS] [SCHEDD] [SUBMIT_DIR]  -- read-only status of the miniaod_pilot jobs (README.md).
# CLUSTERS: comma-separated cluster ids (default: the two submissions); SUBMIT_DIR: the directory the jobs were
# submitted from, whose logs/ hold the jobs' .out files (default: the current directory).
# Per queue row of s5.sub beside this script: the job's condor state (condor_q, else condor_history), the events in
# the three files on EOS under run3_samplegen/miniaod_pilot/2024/<NAME>/ (MINIAODSIM, EXONanoAOD, ntuple; read with
# ROOT through xrootd, "-" = absent) and the job's SANITY3 line (from its .out).
# Exit 0 when every row has a job that completed with exit code 0, the three files hold NEV events each, and the
# SANITY3 line reports no missing column; 1 otherwise. Runs on an el9 node (sets up CMSSW_16_0_10 from cvmfs for ROOT
# and xrootd).
CLUSTERS=${1:-5212255,5212642}; SCHEDD=${2:-lpcschedd4.fnal.gov}; SUBDIR=${3:-.}
HERE=$(cd "$(dirname "$0")" && pwd)
EOSP=/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_pilot/2024
ERA=2024
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13
D=$(pwd); cd /cvmfs/cms.cern.ch/$SCRAM_ARCH/cms/cmssw/CMSSW_16_0_10/src && eval "$(scramv1 runtime -sh)"; cd "$D"

# job state per argument string ("MBs MDp CHAN CTAU ERA NEV JOBIDX 3"); condor_q first, history for finished jobs
declare -A STATE CL
st(){ case $1 in 1) echo idle;; 2) echo running;; 3) echo removed;; 4) echo "completed(exit=$2)";; 5) echo held;;
  6) echo transferring;; 7) echo suspended;; *) echo "status=$1";; esac; }
for c in ${CLUSTERS//,/ }; do
  while IFS=$'\t' read -r js ec args; do
    [ -n "$args" ] && [ -z "${STATE[$args]}" ] && { STATE[$args]=$(st "$js" "$ec"); CL[$args]=$c; }
  done < <(condor_q -name "$SCHEDD" "$c" -af:t JobStatus ExitCode Args 2>/dev/null
           condor_history -name "$SCHEDD" "$c" -af:t JobStatus ExitCode Args 2>/dev/null)
done

ROWS=$(sed -n '/^queue .* from (/,/^)/{/^ /p}' "$HERE/s5.sub")
# events per file: "<path> <entries>" or "<path> -"
FILES=$(while read -r mbs mdp chan ctau nev jidx name; do
  for s in _MINIAODSIM "" _SIDMNANO; do echo "$EOSP/$name/${name}_${ERA}_${jidx}$s.root"; done; done <<< "$ROWS")
declare -A NEVT
while read -r f n; do NEVT[$f]=$n; done < <(python3 - $FILES <<'PYEOF' 2>/dev/null
import sys, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
for p in sys.argv[1:]:
    f = ROOT.TFile.Open("root://cmseos.fnal.gov/" + p)
    t = f.Get("Events") if f and not f.IsZombie() else None
    print(p, int(t.GetEntries()) if t else "-")
PYEOF
)

n=0; nbad=0
printf "clusters %s on %s; EOS %s\n" "$CLUSTERS" "$SCHEDD" "$EOSP"
printf "%-48s %-5s %5s %-16s %8s %8s %8s  %s\n" NAME chunk NEV condor MINIAOD EXONANO SIDMNANO sanity
while read -r mbs mdp chan ctau nev jidx name; do
  n=$((n+1)); args="$mbs $mdp $chan $ctau $ERA $nev $jidx 3"
  s=${STATE[$args]:-NOT_FOUND}
  b=$EOSP/$name/${name}_${ERA}_${jidx}
  nm=${NEVT[${b}_MINIAODSIM.root]:--}; nn=${NEVT[${b}.root]:--}; ns=${NEVT[${b}_SIDMNANO.root]:--}
  out=$SUBDIR/logs/${chan}_${mbs}_${mdp}_${ctau}_${jidx}.${CL[$args]}.out
  san=$(grep -h "^SANITY3 " "$out" 2>/dev/null | tail -1); san=${san:-none}
  ok=1
  [ "$s" = "completed(exit=0)" ] || ok=0
  [ "$nm" = "$nev" ] && [ "$nn" = "$nev" ] && [ "$ns" = "$nev" ] || ok=0
  case "$san" in *"missing=[]"*) ;; *) ok=0;; esac
  [ $ok = 1 ] || nbad=$((nbad+1))
  printf "%-48s %-5s %5s %-16s %8s %8s %8s  %s\n" "$name" "$jidx" "$nev" "$s" "$nm" "$nn" "$ns" "${san#SANITY3 }"
done <<< "$ROWS"
echo "rows: $n; not complete: $nbad"
[ "$n" -gt 0 ] && [ "$nbad" -eq 0 ]
