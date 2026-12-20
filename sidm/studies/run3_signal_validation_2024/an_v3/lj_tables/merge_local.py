"""Sum the condor chunks of each sample in CHUNK_DIR into OUT_DIR/<sample>.coffea with
combine_normalized_chunks of sidm/scripts/merge_coffea_chunks_eos.py (that script reads and
writes EOS only). Refuses a sample whose chunk set differs from the job list.
    merge_local.py CHUNK_DIR JOB_ARGS OUT_DIR"""
import os, sys, glob, collections
import coffea.util
sys.path.insert(0, os.path.join(os.environ["SIDM_REPO"], "sidm", "scripts"))
from merge_coffea_chunks_eos import combine_normalized_chunks, parse_sample_chunk  # pylint: disable=import-error  # sidm/scripts of SIDM_REPO, on the path above

chunk_dir, job_args, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)
expected = collections.defaultdict(set)
for line in open(job_args):
    s, c, _ = line.split()
    expected[s].add(c)
have = collections.defaultdict(set)
for f in glob.glob(f"{chunk_dir}/*.coffea"):
    s, c = parse_sample_chunk(f)
    have[s].add(c)
bad = {s: (sorted(expected[s] - have[s]), sorted(have[s] - expected[s]))
       for s in set(expected) | set(have) if expected[s] != have[s]}
if bad:
    sys.exit(f"chunk sets differ from {job_args} (missing, extra): {bad}")
for s in sorted(expected):
    files = [f"{chunk_dir}/{s}_{c}.coffea" for c in sorted(expected[s], key=int)]
    merged = combine_normalized_chunks(coffea.util.load(f) for f in files)
    coffea.util.save(merged, f"{out_dir}/{s}.coffea")
    print(s, len(files))
print(f"merged {len(expected)} samples")
