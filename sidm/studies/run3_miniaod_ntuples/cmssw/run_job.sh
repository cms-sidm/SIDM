#!/bin/bash
# Condor worker (rhel8 image): unpack the release area (the tarball of make_tarball.sh, whatever its name), run
# <name>_cfg.py with cmsRun -j, and check that the events read equal the events written.
# args: <name> [<tarball>]; without <tarball> the one *.tgz in the sandbox is used (job.sub passes the base name of
# its area= file). The job's results are put into the directory <name>_out/, whose contents condor transfers back:
#   success: <name>.root;  failure: <name>.failed (one line: the reason and the exit code), and no <name>.root.
# The log, the /usr/bin/time record and the job report are transferred in either case.
# An output with 0 events is a good file: the log then says "WARNING: 0 events read" (a lumi mask can leave a file
# empty); find such jobs with zgrep -l "WARNING: 0 events read" <outdir>/*.log.gz.
# Exit codes: cmsRun's own on a cmsRun failure; 3 when the events read differ from the events written; 4 when the
# tarball cannot be unpacked or the release area cannot be entered (cmsRun's codes 80xx appear as 65-99 modulo 256,
# so they cannot be confused with 3 or 4).
N=$1
T=$2
echo "host=$(hostname) start=$(date)"
mkdir -p ${N}_out
# a failure before cmsRun: stay in the sandbox, return <name>.failed with the log, the time record and the report
setup_failed() {
  echo "$1" | tee ${N}_out/${N}.failed >> ${N}.log
  echo "exit=4" >> ${N}.log
  gzip -f ${N}.log
  touch ${N}_fjr.xml ${N}.time
  echo "end=$(date) exit=4"
  exit 4
}
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el8_amd64_gcc13
if [ -z "$T" ]; then
  T=$(ls *.tgz 2> /dev/null)
  [ $(echo "$T" | grep -c .) -eq 1 ] || setup_failed "release area: expected one *.tgz in the sandbox, found: '$T'"
fi
tar -xzf "$T" >> ${N}.log 2>&1 || setup_failed "release area: cannot unpack $T"
cd CMSSW_16_0_10/src 2>> ${N}.log || setup_failed "release area: no CMSSW_16_0_10/src after unpacking $T"
scramv1 b ProjectRename > /dev/null 2>&1
eval "$(scramv1 runtime -sh)" || { cd ../..; setup_failed "release area: scramv1 runtime failed"; }
cd ../..
/usr/bin/time -v cmsRun -j ${N}_fjr.xml ${N}_cfg.py >> ${N}.log 2> ${N}.time
rc=$?
reason="cmsRun exit code $rc"
if [ $rc -eq 0 ]; then
  nin=$(grep -o "<EventsRead>[0-9]*" ${N}_fjr.xml | cut -d'>' -f2 | awk '{s+=$1} END {print s+0}')
  nout=$(python3 -c "import ROOT; f = ROOT.TFile.Open('${N}.root'); print(int(f.Get('Events').GetEntries()))" 2>> ${N}.log)
  echo "events read $nin written $nout" >> ${N}.log
  [ "$nin" = "0" ] && echo "WARNING: 0 events read" >> ${N}.log
  if [ "$nin" != "$nout" ]; then rc=3; reason="events read $nin, written $nout"; fi
fi
if [ $rc -eq 0 ]; then
  mv ${N}.root ${N}_out/
else
  rm -f ${N}.root
  echo "$reason" > ${N}_out/${N}.failed
fi
echo "exit=$rc" >> ${N}.log
gzip -f ${N}.log
touch ${N}_fjr.xml ${N}.time
echo "end=$(date) exit=$rc"
exit $rc
