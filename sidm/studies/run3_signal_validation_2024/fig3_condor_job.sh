#!/bin/bash
# Condor job of Fig. 3: fig3_run.sh on one sub-list, in the worker environment of the analysis (as
# condor/run_job.sh: CMSSW_14_1_0_pre4 and a venv from condor/requirements.txt + constraints.txt).
# usage: fig3_condor_job.sh LIST NSEG [PHOMAP]    (LIST transferred with the job; NSEG 1 for EXONanoAOD inputs, 0 for
#   SIDMNANO; PHOMAP 2018, the default, or run3: the photon bit positions, see fig3_run.sh)
# Returns out.tgz: the runs' cutflows, column lists, logs and done.txt (the .coffea outputs are left out).
set -x
LIST=$1; export NSEG=$2; export PHOMAP=${3:-2018}
cd "${_CONDOR_SCRATCH_DIR}"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
scramv1 project CMSSW CMSSW_14_1_0_pre4 > /dev/null
cd CMSSW_14_1_0_pre4/src && eval `scramv1 runtime -sh` && cd "${_CONDOR_SCRATCH_DIR}"
python3 -m venv venv --system-site-packages && source venv/bin/activate
export PIP_CACHE_DIR="${_CONDOR_SCRATCH_DIR}/pip_cache"
python -m pip install --upgrade pip setuptools wheel > pip.log 2>&1
python -m pip install --no-cache-dir -r requirements.txt -c constraints.txt >> pip.log 2>&1 || { tail -30 pip.log; exit 2; }
python -c "import coffea, awkward, uproot, scipy; print('coffea', coffea.__version__, 'awkward', awkward.__version__, 'uproot', uproot.__version__)" || exit 3
tar -xzf fig3_code.tar.gz
set +x
PY=python PKG=$PWD/code/pkg OUT=$PWD/out NPROC=1 bash code/fig3_run.sh "$LIST"
rc=$?
tar -czf out.tgz --exclude='*.coffea' out pip.log
tail -1 out/done.txt
exit $rc
