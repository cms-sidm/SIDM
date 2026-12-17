"""Select the 10-file chunks of the nine (M, m_Zd) points of mass_point_spread.py from a job list in
the layout of condor/job_args_vtxlxydr.txt (sample chunk filelist) and group them into N jobs
balanced by file count (55 jobs were used).
Writes manifests/job_<k>.txt (sample chunk filelist) and jobs.txt (job manifest).
usage: python make_jobs.py JA10_ALL FILELIST_DIR N"""
import os
import sys

ja, fld, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
POINTS = {(100, "1p2"), (150, "1p2"), (200, "1p2"), (500, "1p2"), (800, "1p2"), (1000, "1p2"),
          (500, "5p0"), (800, "5p0"), (1000, "5p0")}
rows = []
for l in open(ja):
    if not l.strip():
        continue
    s, c, fl = l.split()
    p = s.split("_")
    if (int(p[1].replace("GeV", "")), p[2].replace("GeV", "")) in POINTS:
        rows.append([s, c, "filelists/" + os.path.basename(fl)])
nfiles = {r[2]: sum(1 for x in open(os.path.join(fld, os.path.basename(r[2]))) if x.strip()) for r in rows}
rows.sort(key=lambda r: -nfiles[r[2]])
load = [0] * N
jobs = [[] for _ in range(N)]
for r in rows:
    k = min(range(N), key=lambda i: load[i])
    jobs[k].append(r)
    load[k] += nfiles[r[2]]
os.makedirs("manifests", exist_ok=True)
with open("jobs.txt", "w") as out:
    for k, js in enumerate(jobs):
        m = f"manifests/job_{k}.txt"
        with open(m, "w") as f:
            for s, c, fl in js:
                f.write(f"{s} {c} {fl}\n")
        out.write(f"{k} {m}\n")
print("samples", len({r[0] for r in rows}), "chunks", len(rows), "jobs", N,
      "files per job min/max", min(load), max(load), "total", sum(load))
