#!/bin/bash
# Condor job of the mass_point_spread records: the condor/run_job.sh environment
# (CMSSW_14_1_0_pre4 python, a venv from condor/requirements.txt and constraints.txt), the repository
# code (condor/sidm_code.tar.gz), then per manifest line
# extract_mid.py on the 10-file chunk and slim_mid.py (10 <= Lxy < 100 cm, gen dR 0.01-0.1).
# A chunk failing on one file is retried once without the file named in the exception.
# usage (by submit.sub): run.sh JOB MANIFEST
set -uo pipefail
set -x
JOB=$1; MANIFEST=$2
cd "${_CONDOR_SCRATCH_DIR}"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
scramv1 project CMSSW CMSSW_14_1_0_pre4
cd CMSSW_14_1_0_pre4/src; eval `scramv1 runtime -sh`; cd "${_CONDOR_SCRATCH_DIR}"
python3 -m venv sidm_venv --system-site-packages
source sidm_venv/bin/activate
export PIP_CACHE_DIR="${_CONDOR_SCRATCH_DIR}/pip_cache"
export TMPDIR="${_CONDOR_SCRATCH_DIR}/tmp"; mkdir -p "$TMPDIR"
python -m pip install --upgrade pip setuptools wheel
python -m pip install --no-cache-dir -r requirements.txt -c constraints.txt || exit 3
tar -xzf sidm_code.tar.gz
tar -xzf filelists.tgz
export PYTHONPATH="${_CONDOR_SCRATCH_DIR}:${PYTHONPATH:-}"
mkdir -p slim
while read -r SAMPLE CHUNK FL; do
  [ -z "$SAMPLE" ] && continue
  cp "$FL" "fl_${SAMPLE}_${CHUNK}.txt"
  for attempt in 1 2 3; do
    python extract_mid.py "$SAMPLE" "fl_${SAMPLE}_${CHUNK}.txt" "rec_${SAMPLE}_${CHUNK}.parquet" \
      --chunksize 50000 --nproc 1 > "ext_${SAMPLE}_${CHUNK}.log" 2>&1 < /dev/null
    rc=$?
    tail -n 2 "ext_${SAMPLE}_${CHUNK}.log"
    if [ $rc -eq 0 ] && [ -s "rec_${SAMPLE}_${CHUNK}.parquet" ]; then break; fi
    BAD=$(grep -o "filename='root://[^']*'" "ext_${SAMPLE}_${CHUNK}.log" | head -1 | sed "s/filename='root:\/\/[^/]*\///; s/'$//" | xargs -r basename)
    echo "CHUNKRETRY $SAMPLE $CHUNK attempt=$attempt rc=$rc bad=$BAD"
    [ -z "$BAD" ] && break
    grep -v "$BAD" "fl_${SAMPLE}_${CHUNK}.txt" > tmp_fl.txt && mv tmp_fl.txt "fl_${SAMPLE}_${CHUNK}.txt"
    echo "EXCLUDED $SAMPLE $CHUNK $BAD"
  done
  if [ $rc -ne 0 ] || [ ! -s "rec_${SAMPLE}_${CHUNK}.parquet" ]; then
    echo "CHUNKFAIL $SAMPLE $CHUNK rc=$rc"; tail -n 30 "ext_${SAMPLE}_${CHUNK}.log"; continue
  fi
  python slim_mid.py "rec_${SAMPLE}_${CHUNK}.parquet" "$SAMPLE" "$CHUNK" "slim/${SAMPLE}_${CHUNK}.parquet" < /dev/null \
    || echo "CHUNKFAIL $SAMPLE $CHUNK slim"
  rm -f "rec_${SAMPLE}_${CHUNK}.parquet"
done < "$(basename $MANIFEST)"
python - <<PYEOF
import glob, pandas as pd
fs = sorted(glob.glob("slim/*.parquet"))
df = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True) if fs else pd.DataFrame({"sample": []})
df.to_parquet("job_${JOB}.parquet", index=False)
print("MERGED", len(fs), "chunk files", len(df), "rows")
PYEOF
ls -l "job_${JOB}.parquet"
