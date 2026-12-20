#!/bin/bash
# Submit the Fig. 3 processor runs to condor: the samples of LIST split into NJOBS jobs of about equal file counts
# (a sample stays in one job), fig3_condor_job.sh per job.
# usage: PKG=<dir holding the sidm package> [PHOMAP=run3] fig3_submit.sh LIST NSEG NJOBS WORKDIR
#   NSEG 1 for EXONanoAOD inputs, 0 for SIDMNANO; PHOMAP the photon bit positions, 2018 by default (see fig3_run.sh);
#   WORKDIR gets lists/, logs/, results/<job>.tgz. The split depends only on LIST and NJOBS.
#   Needs requirements.txt and constraints.txt of the analysis's condor/ directory in WORKDIR, and a VOMS proxy in
#   X509_USER_PROXY on a path the schedd can read. Unpack with: for t in WORKDIR/results/*.tgz; do tar -xzf $t; done
set -eu
LIST=$(readlink -f "$1"); NSEG=$2; NJOBS=$3; W=$4
HERE=$(cd "$(dirname "$0")" && pwd)
: "${PKG:?set PKG}"
PHO=${PHOMAP:-2018}
case "$PHO" in 2018|run3) ;; *) echo "PHOMAP must be 2018 or run3"; exit 2;; esac
mkdir -p "$W/lists" "$W/logs" "$W/results" && cd "$W"
[ -s requirements.txt ] && [ -s constraints.txt ] || { echo "requirements.txt / constraints.txt missing in $W"; exit 2; }
STAGE=$(mktemp -d "$PWD/stage.XXXX")     # left in WORKDIR, a fresh one per call
mkdir -p "$STAGE/code/pkg"
cp "$HERE/fig3_run.sh" "$HERE/fig3_run_proc_variants.py" "$STAGE/code/"
tar -C "$PKG" --exclude=sidm/studies --exclude=sidm/test_notebooks --exclude=__pycache__ -cf - sidm | tar -C "$STAGE/code/pkg" -xf -
tar -C "$STAGE" -czf fig3_code.tar.gz code
cp "$HERE/fig3_condor_job.sh" .
# greedy split: largest samples first, each to the job with the fewest files so far
awk '{n[$2]++} END {for (s in n) print n[s], s}' "$LIST" | sort -k1,1nr -k2 | awk -v J="$NJOBS" '
  {best = 0; for (j = 1; j < J; j++) if (tot[j] < tot[best]) best = j; tot[best] += $1; print best, $2}' > split.txt
: > args.txt
for j in $(seq 0 $((NJOBS - 1))); do
  name=job_$(printf %02d "$j")
  awk -v j="$j" '$1==j{print $2}' split.txt | while read -r s; do awk -v s="$s" '$2==s' "$LIST"; done > "lists/$name.txt"
  [ -s "lists/$name.txt" ] && echo "$name $NSEG $PHO" >> args.txt
done
cat > submit.sub <<SUB
universe = vanilla
executable = fig3_condor_job.sh
arguments = \$(job).txt \$(nseg) \$(phomap)
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = fig3_code.tar.gz, requirements.txt, constraints.txt, lists/\$(job).txt
transfer_output_files = out.tgz
transfer_output_remaps = "out.tgz = results/\$(job).tgz"
output = logs/\$(job).out
error  = logs/\$(job).err
log    = logs/\$(job).log
request_cpus = 1
request_memory = 2GB
request_disk = 4GB
priority = 15
x509userproxy = \$ENV(X509_USER_PROXY)
queue job,nseg,phomap from args.txt
SUB
echo "jobs: $(wc -l < args.txt); files per job: $(cut -d' ' -f1 args.txt | while read -r n; do wc -l < "lists/$n.txt"; done | tr '\n' ' ')"
condor_submit submit.sub
