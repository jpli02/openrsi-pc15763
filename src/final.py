#!/usr/bin/env python3
"""Final table (results/fraction.csv), decay-law fits (results/fits.txt) and figure (results/fraction.png).
N = 10..59: random-start catalogue (data/); N = 60..150: catalogue completed by perturbation search (data/hop/)."""
import os, re, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
P = lambda *a: os.path.join(ROOT, *a)
zen = {int(k): v for k, v in json.load(open(P("results", "zenodo_e0min.json"))).items()}
rows = []
for N in range(10, 151):
    d = "data/hop" if N >= 60 else "data"
    a = np.loadtxt(P(d, f"flow_{N}.txt"), ndmin=2)
    r = np.loadtxt(P("data", f"flow_{N}.txt"), ndmin=2)
    E0f, E0l, hits = a[:, 3], a[:, 11], a[:, 2]
    ed = float(re.findall(r"Emin=(-?[0-9.]+)", open(P("data", f"e0_{N}.log")).read())[-1])
    E0 = min(E0f.min(), E0l.min(), ed, zen[N])
    hf, hl = np.abs(E0f - E0) < 1e-8, np.abs(E0l - E0) < 1e-8
    M, k = len(a), int(hf.sum())
    rows.append(dict(N=N, M1=M, M1_random=len(r), k_flow=k, f_flow=k / M, f_flow_random=float((np.abs(r[:, 3] - E0) < 1e-8).mean()),
                     k_lbfgs=int(hl.sum()), f_lbfgs=hl.mean(), endpoints_differ=int((np.abs(E0f - E0l) > 1e-8).sum()),
                     E1min=a[:, 1].min(), E0min=E0, flow_reaches_gm=int(abs(E0f.min() - E0) < 1e-8),
                     direct_reaches_gm=int(abs(ed - E0) < 1e-8), zenodo_reaches_gm=int(abs(zen[N] - E0) < 1e-6)))
keys = list(rows[0])
with open(P("results", "fraction.csv"), "w") as f:
    f.write(",".join(keys) + "\n")
    for x in rows:
        f.write(",".join(f"{x[k]:.12f}" if k in ("E1min", "E0min") else f"{x[k]:.6g}" for k in keys) + "\n")
N = np.array([x["N"] for x in rows]); f_ = np.array([x["f_flow"] for x in rows]); k = np.array([x["k_flow"] for x in rows]); M = np.array([x["M1"] for x in rows])
out = []
out.append("E0 minimum confirmed: flow %d, direct search %d, Zenodo %d of %d N" % tuple([sum(x[c] for x in rows) for c in ("flow_reaches_gm", "direct_reaches_gm", "zenodo_reaches_gm")] + [len(rows)]))
out.append("N with f<0.01: " + ", ".join(f"{x['N']} ({x['f_flow']:.4f}, k={x['k_flow']}/{x['M1']})" for x in rows if x["f_flow"] < 0.01))
out.append("N with f_lbfgs<0.01: " + ", ".join(f"{x['N']} ({x['f_lbfgs']:.4f})" for x in rows if x["f_lbfgs"] < 0.01))
def fit(mask, X, y):
    A = np.stack([np.ones(mask.sum()), X[mask]], 1); c, *_ = np.linalg.lstsq(A, y[mask], rcond=None)
    res = y[mask] - A @ c; n = mask.sum()
    cov = np.linalg.inv(A.T @ A) * (res @ res) / (n - 2)
    return c, np.sqrt(np.diag(cov)), float(res @ res), n * np.log(res @ res / n) + 4
for lo in (30, 50, 70, 90, 110):
    m = N >= lo
    for name, X in (("exp   ln f = a - c N", N.astype(float)), ("power ln f = a - p ln N", np.log(N))):
        c, se, rss, aic = fit(m, X, np.log(f_))
        out.append(f"N>={lo:3d} {name}: a={c[0]:.3f}+-{se[0]:.3f} slope={c[1]:.5f}+-{se[1]:.5f} RSS={rss:.2f} AIC={aic:.1f}")
    c, se, *_ = fit(m, N.astype(float), np.log(M)); c2, se2, *_ = fit(m, N.astype(float), np.log(k))
    out.append(f"N>={lo:3d} growth: ln M1 slope={c[1]:.4f}+-{se[1]:.4f}  ln k slope={c2[1]:.4f}+-{se2[1]:.4f}")
for lo in range(30, 151, 20):
    m = (N >= lo) & (N < lo + 20 + (lo == 130))
    out.append(f"window N {lo}-{N[m].max()}: median f={np.median(f_[m]):.4f} geomean={np.exp(np.log(f_[m]).mean()):.4f} min={f_[m].min():.4f} max={f_[m].max():.4f}")
open(P("results", "fits.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
fig, ax = plt.subplots(figsize=(9, 4.5))
ax.semilogy(N, f_, "o", ms=3.5, label="Riemannian gradient flow")
ax.semilogy(N, [x["f_lbfgs"] for x in rows], "x", ms=3.5, alpha=.6, label="L-BFGS descent")
ax.axhline(0.01, color="gray", lw=.8, ls="--")
ax.set_xlabel("N"); ax.set_ylabel("fraction of Coulomb minima reaching the log-energy ground state"); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(P("results", "fraction.png"), dpi=150)
