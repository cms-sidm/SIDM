# Rows of the 2024 MiniAOD-route signal production: the v2 2024 column and grid DAG nodes (same points, NEV and
# chunk names), without m_XX (MBs) = 100 and 150 GeV. Output: rows.txt "MBs MDp CHAN CTAU NEV JOBIDX NAME",
# the first four chunks of every point first, then the remaining chunks of the high-statistics points.
import re
base = "/afs/cern.ch/work/m/musafdar/SIDM-run3v2/condor_v2"
rows = {}
for s in ("2024_column", "2024_grid"):
    for line in open(f"{base}/{s}/{s}.dag"):
        if not line.startswith("VARS "):
            continue
        v = dict(re.findall(r'(\w+)="([^"]*)"', line))
        if v["MBs"] in ("100", "150"):
            continue
        name = v["CKSUM"][: -len("_2024_" + v["JOBIDX"] + ".cksum")]
        key = (v["MBs"], v["MDp"], v["CHAN"], v["CTAU"], v["JOBIDX"])
        row = (v["MBs"], v["MDp"], v["CHAN"], v["CTAU"], v["NEV"], v["JOBIDX"], name)
        assert rows.get(key, row) == row, (key, rows[key], row)
        rows[key] = row
first = sorted(r for r in rows.values() if int(r[5][1:]) < 4)
rest = sorted((r for r in rows.values() if int(r[5][1:]) >= 4), key=lambda r: (int(r[5][1:]), r))
out = first + rest
open("rows.txt", "w").write("".join(" ".join(r) + "\n" for r in out))
pts = {r[6] for r in out}
hi = {r[6] for r in rest}
print(len(out), "rows;", len(pts), "points;", len(hi), "high-stat points;", sum(int(r[4]) for r in out), "events")
print("MBs:", sorted({int(r[0]) for r in out}),
      "chunks per hi point:", sorted({sum(1 for r in out if r[6] == p) for p in hi}),
      "per other point:", sorted({sum(1 for r in out if r[6] == p) for p in pts - hi}))
