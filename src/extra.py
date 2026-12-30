#!/usr/bin/env python3
"""Extra checks (results/extra.txt): flow vs L-BFGS, effect of catalogue completion, ground-state correspondence."""
import os, csv
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
rows = {int(r["N"]): r for r in csv.DictReader(open(os.path.join(ROOT, "results", "fraction.csv")))}
out = []
for lo, hi in ((10, 59), (60, 99), (100, 150)):
    R = [rows[n] for n in range(lo, hi + 1)]
    M = sum(int(r["M1"]) for r in R); Mr = sum(int(r["M1_random"]) for r in R)
    kf = sum(int(r["k_flow"]) for r in R); kl = sum(int(r["k_lbfgs"]) for r in R); d = sum(int(r["endpoints_differ"]) for r in R)
    up = sum(float(r["f_flow"]) > float(r["f_flow_random"]) + 1e-12 for r in R); dn = sum(float(r["f_flow"]) < float(r["f_flow_random"]) - 1e-12 for r in R)
    out.append(f"N {lo}-{hi}: minima {M} (random starts only {Mr}); endpoint differs flow/L-BFGS {d} ({d/M:.3f}); reaches ground state flow {kf} L-BFGS {kl}; completion raised f at {up} N, lowered at {dn} N")
bad = []
for N in range(10, 151):
    d = "data/hop" if N >= 60 else "data"
    a = np.loadtxt(os.path.join(ROOT, d, f"flow_{N}.txt"), ndmin=2)
    i = int(np.argmin(a[:, 1])); E0 = float(rows[N]["E0min"])
    if abs(a[i, 3] - E0) > 1e-8: bad.append(f"{N} (+{a[i,3]-E0:.2e})")
out.append("lowest Coulomb minimum does NOT flow to the lowest log minimum at N = " + ", ".join(bad))
open(os.path.join(ROOT, "results", "extra.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
