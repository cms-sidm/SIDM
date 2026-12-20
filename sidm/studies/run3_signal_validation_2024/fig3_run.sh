#!/bin/bash
# Processor runs of Fig. 3. Per sample, two runs of fig3_run_proc_variants.py (SidmProcessor, channels base, 4mu,
# 2mu2e and their signal-region versions, histogram collection muon_base, no corrections, photon bit positions of
# PHOMAP: 2018 by default, run3 for those of the Run 3 bitmap):
#   pix-stored  the muon-type lepton-jet cut "displaced" (at most 2 pixel hits on every muon) reads
#               Muon_trkNumPixelHits as stored: -1 for every muon of every Run 3 file, so the cut passes everything
#   pix-valid   Muon_numberOfValidPixelHits in its place
# usage: PKG=<dir holding the sidm package> OUT=<output dir> [NSEG=1] [PHOMAP=run3] [NPROC=6] [PY=python] bash fig3_run.sh LIST...
#   LIST lines: "label sample year file" (fig3_make_lists.py; or the EXONanoAOD lists of the selection check of the MiniAOD-ntuple study, whose /store paths
#   get the cmseos redirector). NSEG=1 adds --nseg-correction (DSAMuon nSegments := nDTSegments + ceil(CSC hits / 6)),
#   for EXONanoAOD inputs, whose stored count is twice nDTSegments; never for our SIDMNANO ntuples, whose count is
#   rebuilt from MiniAOD. Runs that ended with "RESULT: OK" are skipped, so the script resumes. Signal simulation
#   only: every file name must start with SIDM_BsTo2DpTo, or the script stops before any run. Exits 1 unless every
#   run ended OK. Run on the cmslpc login node at low priority, NPROC runs at a time.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
: "${PKG:?set PKG to the directory that holds the sidm package}" "${OUT:?set OUT to the output directory}"
[ $# -ge 1 ] || { echo "usage: PKG=... OUT=... bash fig3_run.sh LIST..."; exit 2; }
export PKG OUT HERE PY=${PY:-python}
export NS=""; [ "${NSEG:-0}" = 1 ] && NS=--nseg-correction
export PHO=${PHOMAP:-2018}
case "$PHO" in 2018|run3) ;; *) echo "PHOMAP must be 2018 or run3"; exit 2;; esac
mkdir -p "$OUT"
cat "$@" | awk '{u=$4; if (u ~ /^\/store\//) u="root://cmseos.fnal.gov/" u; print $1, $2, $3, u}' > "$OUT/list.txt"
bad=$(awk '{n=split($4, p, "/"); if (p[n] !~ /^SIDM_BsTo2DpTo/) print $4}' "$OUT/list.txt")
[ -z "$bad" ] || { echo "not a signal file: $(echo "$bad" | head -1)"; exit 2; }
one() {
  local S=$1 V=$2 P="$OUT/${1}_pix-${2}_pho-${PHO}"
  grep -q '^RESULT: OK' "$P.log" 2>/dev/null && return 0
  local FL=asprod; [ "$V" = valid ] && FL=asprod_pix
  local Y; Y=$(awk -v s="$S" '$2==s{print $3; exit}' "$OUT/list.txt")
  # shellcheck disable=SC2046
  PYTHONPATH=$PKG nice -n 19 "$PY" "$HERE/fig3_run_proc_variants.py" --flavour $FL $NS --phomap "$PHO" --sample "$S" \
    --year "$Y" --out "$P" $(awk -v s="$S" '$2==s{print $4}' "$OUT/list.txt") > "$P.log" 2>&1
  echo "$S $V $(grep -c '^RESULT: OK' "$P.log")" >> "$OUT/done.txt"
}
export -f one
for S in $(awk '{print $2}' "$OUT/list.txt" | sort -u); do echo "$S stored"; echo "$S valid"; done \
  | xargs -P "${NPROC:-6}" -n 2 bash -c 'one "$0" "$1"'
nok=$(grep -c ' 1$' "$OUT/done.txt"); nall=$(wc -l < "$OUT/done.txt")
echo "ALL DONE $nok OK of $nall" >> "$OUT/done.txt"
[ "$nok" -eq "$nall" ]
