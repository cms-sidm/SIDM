#!/bin/bash
# closure.sh WORK_AREA AREA_TGZ OUT_DIR EOS_BASE...  -- the ntuple of a pilot job against the producer run standalone.
# Run inside el8 (/cvmfs/cms.cern.ch/common/cmssw-el8 -B <disk> -- bash closure.sh ...). WORK_AREA: the release area
# built with ../cmssw/setup.sh from the checkout the pilot's configuration was made in; AREA_TGZ: its tarball (the one
# the jobs ran); EOS_BASE: /store/.../<NAME>_2024_<JOBIDX>, the pilot's files without suffix.
# Per EOS_BASE, in OUT_DIR/<NAME>_2024_<JOBIDX>/: copy the MINIAODSIM and the job's ntuple (_SIDMNANO) from EOS, make the
# configuration with the pilot's settings (make_nano_job.py --kind mc2024 --window-scale 20 --process-name SIDMNANO
# --layout production --condor, local input), run it as a condor job would (../cmssw/run_job.sh, in a sandbox
# directory holding the tarball, the configuration and the input), and compare the two ntuples branch by branch
# (compare_ntuples.py). Exit 0 when every comparison has no difference.
# DEFINITION_TAG (environment): the definition tag the jobs' configuration carries (make_nano_job.py --definition-tag),
# when the checkout's HEAD has moved since; without it make_nano_job.py takes the HEAD.
set -u
AREA=$(cd "$1" && pwd); TGZ=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); OUT=$3; shift 3
HERE=$(cd "$(dirname "$0")" && pwd); CM=$(cd "$HERE/../cmssw" && pwd)
EOS=root://cmseos.fnal.gov/
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
rc=0
for base in "$@"; do
  tag=$(basename "$base"); d=$OUT/$tag
  mkdir -p "$d/sandbox"
  echo "=== $tag"
  ( source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el8_amd64_gcc13
    cd "$AREA/CMSSW_16_0_10/src" && eval "$(scramv1 runtime -sh)" || exit 1
    cd "$d"
    xrdcp -s -f "$EOS$base"_MINIAODSIM.root sandbox/${tag}_MINIAODSIM.root || exit 1
    xrdcp -s -f "$EOS$base"_SIDMNANO.root injob_SIDMNANO.root || exit 1
    python3 "$CM/make_nano_job.py" --kind mc2024 --window-scale 20 --process-name SIDMNANO --layout production \
      ${DEFINITION_TAG:+--definition-tag "$DEFINITION_TAG"} --condor --out-dir cfg --inputs sandbox/${tag}_MINIAODSIM.root || exit 1 )  || { echo "setup failed"; rc=1; continue; }
  name=${tag}_MINIAODSIM_production_ws20
  cp "$d/cfg/${name}_cfg.py" "$TGZ" "$d/sandbox/"
  # run_job.sh in a clean environment, as on a worker
  ( cd "$d/sandbox" && env -i HOME="$HOME" PATH=/usr/bin:/bin X509_USER_PROXY="${X509_USER_PROXY:-}" \
      bash "$CM/run_job.sh" "$name" "$(basename "$TGZ")" ) || { echo "run_job.sh failed"; rc=1; continue; }
  ( source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el8_amd64_gcc13
    cd "$AREA/CMSSW_16_0_10/src" && eval "$(scramv1 runtime -sh)" && cd "$d" &&
    python3 "$HERE/compare_ntuples.py" injob_SIDMNANO.root "sandbox/${name}_out/${name}.root" ) || rc=1
done
exit $rc
