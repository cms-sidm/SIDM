"""Number of distinct generated primary vertices (GenVtx_x, _y, _z) among the events that
gen_read_2024_vs_2018.py reads, per sample and per year, written to a json that fig1_beamspot_2024_vs_2018.py
quotes. In the 2018 v10 signal the jobs repeated one sequence of smeared vertices, so a whole sample holds
only a few hundred distinct vertices; the spread measured on the 2018 vertices has the statistical precision
of that number, not of the number of events.

The same pass checks that the generated events themselves do not repeat (a reused random seed would
repeat them, and every 2018 statistical uncertainty would be too small): per sample it also counts the
distinct values of the event's hard-process key, the (pT, eta, phi) of its two dark photons ordered by pT,
and stops if a sample has fewer distinct keys than events.

Usage (LPC, notebook venv, VOMS proxy): python -I count_distinct_vertices.py <out.json> [processes, default 16]
"""
import concurrent.futures as cf
import json
import os
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_read_2024_vs_2018 as G  # noqa: E402  # pylint: disable=wrong-import-position


def vertices(url):
    """Per event: the generated vertex (x, y, z) and the key (pT, eta, phi of the two dark photons)."""
    a = uproot.open(url, timeout=120)["Events"].arrays(["GenVtx_x", "GenVtx_y", "GenVtx_z", "GenPart_pdgId",
                                                         "GenPart_pt", "GenPart_eta", "GenPart_phi"])
    gp = ak.zip({c: a[f"GenPart_{c}"] for c in ("pdgId", "pt", "eta", "phi")})
    zd = gp[abs(gp.pdgId) == 32]
    zd = zd[ak.argsort(zd.pt, axis=1, ascending=False)]
    cols = [ak.to_numpy(ak.fill_none(ak.pad_none(zd[c], 2, clip=True)[:, i], -999.0))
            for i in range(2) for c in ("pt", "eta", "phi")]
    return np.stack([ak.to_numpy(a[f"GenVtx_{c}"]) for c in "xyz"], axis=1), np.stack(cols, axis=1)


def main():
    out, nproc = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 16
    res, per_year = {}, {}
    with cf.ProcessPoolExecutor(nproc) as ex:
        for year, lister in (("2018", G.files_2018), ("2024", G.files_2024)):
            for chan in G.CHANNELS:
                for mbs, ctau in G.POINTS:
                    parts = list(ex.map(vertices, lister(chan, mbs, ctau)))
                    v, key = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
                    res[f"{year}_{chan}_{mbs}"] = dict(events=len(v), distinct_vertices=len(np.unique(v, axis=0)),
                                                       distinct_generated_events=len(np.unique(key, axis=0)))
                    per_year.setdefault(year, []).append(v)
    for year, vs in per_year.items():
        v = np.concatenate(vs)
        u = np.unique(v, axis=0)
        res[year] = dict(events=len(v), distinct_vertices=len(u),
                         z_std_cm_all_events=round(float(v[:, 2].std()), 4),
                         z_std_cm_distinct_vertices=round(float(u[:, 2].std()), 4),
                         # standard error of a standard deviation estimated from n values, sigma / sqrt(2 (n - 1))
                         z_std_stat_error_cm=round(float(u[:, 2].std() / np.sqrt(2 * (len(u) - 1))), 4))
    print(json.dumps(res, indent=1))
    repeated = [k for k, r in res.items() if "distinct_generated_events" in r
                and r["distinct_generated_events"] < r["events"]]
    if repeated:                                       # no json for the figure to read
        raise SystemExit(f"generated events repeat in {repeated}")
    with open(out, "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
