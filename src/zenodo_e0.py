#!/usr/bin/env python3
"""Lowest logarithmic energy per N in the Zenodo catalogue 10.5281/zenodo.17923310 (Amore, Figueroa, Ramos; CC BY 4.0).
Reads the nested zips in memory. Output: results/zenodo_e0min.json, results/zenodo_counts.json"""
import zipfile, io, json, sys, os, re
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
z = zipfile.ZipFile(os.path.join(ROOT, "zenodo", "LocalMinima.zip"))
emin, cnt = {}, {}
def e0(v):
    th, ph = v[0::2], v[1::2]
    x = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 1)
    g = x @ x.T
    iu = np.triu_indices(len(x), 1)
    return -0.5 * np.sum(np.log(2 - 2 * g[iu]))
for name in sorted(z.namelist(), key=lambda s: int(re.sub(r"\D", "", s) or 0)):
    if not name.endswith(".zip"): continue
    N = int(re.sub(r"\D", "", os.path.basename(name)))
    zz = zipfile.ZipFile(io.BytesIO(z.read(name)))
    files = [f for f in zz.namelist() if not f.endswith("/")]
    best = None; n = 0; bad = 0
    for f in files:
        try:
            v = np.array(zz.read(f).decode("ascii", "ignore").replace(",", " ").replace("{", " ").replace("}", " ").replace("*^", "e").split(), float)
        except Exception:
            bad += 1; continue
        if len(v) != 2 * N: bad += 1; continue
        n += 1; e = e0(v)
        if best is None or e < best: best = e
    emin[N] = best; cnt[N] = n
    print(N, n, bad, best, files[:1], flush=True)
json.dump(emin, open(os.path.join(ROOT, "results", "zenodo_e0min.json"), "w"), indent=0)
json.dump(cnt, open(os.path.join(ROOT, "results", "zenodo_counts.json"), "w"), indent=0)
