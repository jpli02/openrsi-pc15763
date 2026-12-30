#!/usr/bin/env python3
"""N=29 check: does the gradient flow from the Coulomb minimum end at a minimum or at a saddle of E_0?"""
import sys, os
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import load, grad_hess
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
N = int(sys.argv[1])
_, E, I2, hits, X = load(os.path.join(ROOT, "data", f"e1_{N}.bin"))
iu = np.triu_indices(N, 1)
def E0(x): return -0.5 * np.log(((x[:, None] - x[None]) ** 2).sum(-1)[iu]).sum()
def rhs(t, y):
    x = y.reshape(N, 3); x = x / np.linalg.norm(x, axis=1)[:, None]
    d = x[:, None] - x[None]; r2 = (d ** 2).sum(-1) + np.eye(N)
    F = (d / r2[:, :, None]).sum(1)
    return (F - (F * x).sum(1)[:, None] * x).ravel()
for m in range(len(E)):
    sol = solve_ivp(rhs, (0, 200), X[m].ravel(), method="DOP853", rtol=1e-12, atol=1e-13)
    x = sol.y[:, -1].reshape(N, 3); x /= np.linalg.norm(x, axis=1)[:, None]
    g, w = grad_hess(x, 0)
    print(f"minimum {m}: E0={E0(x):.12f} max_grad={g:.2e} negative_eigs={(w < -1e-7).sum()} zero_eigs={(np.abs(w) <= 1e-7).sum()} lowest={w[:6]}")
    # leave the point along a random tangent perturbation
    rng = np.random.default_rng(1)
    for trial in range(3):
        y = x + 1e-4 * rng.standard_normal(x.shape); y /= np.linalg.norm(y, axis=1)[:, None]
        s2 = solve_ivp(rhs, (0, 2000), y.ravel(), method="DOP853", rtol=1e-11, atol=1e-12)
        z = s2.y[:, -1].reshape(N, 3); z /= np.linalg.norm(z, axis=1)[:, None]
        print(f"   perturbed {trial}: E0={E0(z):.12f}")
