#!/usr/bin/env python3
"""Per-N statistics for PC-15763 from data/flow_N.txt (+ optional data/e0_N.log, zenodo minima).

f_flow(N)  = fraction of distinct E_1 local minima whose Riemannian E_0 gradient flow ends at the
             lowest E_0 minimum known for that N;  f_lbfgs: same with plain L-BFGS as descent map.
Writes results/table.csv and prints it.
"""
import glob, os, re, sys, json
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
TOL = 1e-8


def load_flow(N):
    a = np.loadtxt(os.path.join(ROOT, "data", f"flow_{N}.txt"), ndmin=2)
    return dict(E1=a[:, 1], hits=a[:, 2].astype(np.int64), E0f=a[:, 3], I2f=a[:, 4], tend=a[:, 5],
                steps=a[:, 6], status=a[:, 8], E0l=a[:, 11], I2l=a[:, 12])


def ndistinct(E, I2):
    o = np.argsort(E); E = E[o]; I2 = I2[o]
    n = 1
    for k in range(1, len(E)):
        if not (abs(E[k] - E[k - 1]) < TOL and abs(I2[k] - I2[k - 1]) < 2e-6):
            n += 1
    return n


def e0_direct(N):
    """lowest E_0 from the independent s=0 random-start enumeration, if present"""
    p = os.path.join(ROOT, "data", f"e0_{N}.log")
    if not os.path.exists(p):
        return None
    m = re.findall(r"Emin=(-?[0-9.]+)", open(p).read())
    return float(m[-1]) if m else None


def main():
    Ns = sorted(int(re.search(r"flow_(\d+)\.txt", f).group(1)) for f in glob.glob(os.path.join(ROOT, "data", "flow_*.txt")))
    zen = {}
    zp = os.path.join(ROOT, "results", "zenodo_e0min.json")
    if os.path.exists(zp):
        zen = {int(k): v for k, v in json.load(open(zp)).items()}
    rows = []
    for N in Ns:
        d = load_flow(N)
        M = len(d["E1"])
        done = open(os.path.join(ROOT, "data", f"e1_{N}.done")).read()
        starts = int(re.search(r"total_starts=(\d+)", done).group(1))
        cands = [d["E0f"].min(), d["E0l"].min()]
        ed = e0_direct(N)
        if ed is not None: cands.append(ed)
        if N in zen: cands.append(zen[N])
        E0min = min(cands)
        src_ok = dict(flow=abs(d["E0f"].min() - E0min) < TOL, direct=(ed is not None and abs(ed - E0min) < TOL),
                      zen=(N in zen and abs(zen[N] - E0min) < 1e-6))
        hf = np.abs(d["E0f"] - E0min) < TOL
        hl = np.abs(d["E0l"] - E0min) < TOL
        o = np.argsort(d["E1"])
        gm_to_gm = bool(hf[o[0]])
        f1 = int((d["hits"] == 1).sum()); f2 = int((d["hits"] == 2).sum())
        chao = M + (f1 * f1 / (2.0 * f2) if f2 > 0 else f1 * (f1 - 1) / 2.0)
        # basin-volume weighted fraction (probability that a uniform random start, after E_1 descent then E_0 flow, hits the E_0 gm)
        w = d["hits"] / d["hits"].sum()
        # strata by hit count: rare minima (hits<=2) vs the rest
        rare = d["hits"] <= 2
        rows.append(dict(N=N, starts=starts, M1=M, singletons=f1, doubletons=f2, chao1=round(chao, 1),
                         E1min=d["E1"].min(), E0min=E0min, k_flow=int(hf.sum()), f_flow=hf.mean(),
                         k_lbfgs=int(hl.sum()), f_lbfgs=hl.mean(), maps_differ=int((np.abs(d["E0f"] - d["E0l"]) > TOL).sum()),
                         fw_flow=float((w * hf).sum()), n_rare=int(rare.sum()), k_rare=int(hf[rare].sum()),
                         M0_reached=ndistinct(d["E0f"], d["I2f"]), gm1_to_gm0=int(gm_to_gm),
                         e0_confirm="".join(k[0] for k, v in src_ok.items() if v), steplimit=int((d["status"] != 0).sum())))
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    keys = list(rows[0].keys())
    with open(os.path.join(ROOT, "results", "table.csv"), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(("%.12f" % r[k] if k in ("E1min", "E0min") else "%.6g" % r[k] if isinstance(r[k], float) else str(r[k])) for k in keys) + "\n")
    for r in rows:
        if len(sys.argv) > 1 and r["N"] < int(sys.argv[1]): continue
        print("N=%3d starts=%7d M1=%6d f1=%5d chao=%8.0f | flow %5d (%.4f) lbfgs %5d (%.4f) differ=%5d | fw=%.4f rare %d/%d | M0=%5d gm->gm=%d conf=%s lim=%d" % (
            r["N"], r["starts"], r["M1"], r["singletons"], r["chao1"], r["k_flow"], r["f_flow"], r["k_lbfgs"], r["f_lbfgs"], r["maps_differ"],
            r["fw_flow"], r["k_rare"], r["n_rare"], r["M0_reached"], r["gm1_to_gm0"], r["e0_confirm"], r["steplimit"]))


if __name__ == "__main__":
    main()
