#!/usr/bin/env python3
"""Checks on the enumerated minima (data/e1_N.bin or data/e0_N.bin).

For each configuration: Riemannian gradient norm and Hessian spectrum on (S^2)^N.
A local minimum must have exactly 3 (numerically) zero eigenvalues (rotations) and 2N-3 positive ones.
Also reports the smallest energy gap between distinct minima (risk of merging two minima by tolerance).

usage: verify.py s N [maxconf]      -> prints one summary line
"""
import sys, os, struct
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


def load(path):
    d = open(path, "rb").read()
    N = struct.unpack("i", d[:4])[0]
    rec = 32 + 24 * N
    M = (len(d) - 4) // rec
    E = np.empty(M); I2 = np.empty(M); hits = np.empty(M, np.int64); X = np.empty((M, N, 3))
    for m in range(M):
        o = 4 + m * rec
        E[m], I2[m], hits[m], _ = struct.unpack("ddqq", d[o:o + 32])
        X[m] = np.frombuffer(d, float, 3 * N, o + 32).reshape(N, 3)
    return N, E, I2, hits, X


def grad_hess(x, s):
    N = len(x)
    d = x[:, None, :] - x[None, :, :]
    r2 = (d ** 2).sum(-1) + np.eye(N)
    if s == 1:
        a = -r2 ** -1.5            # grad coefficient: g_i = sum_j a_ij d_ij
        b = 3 * r2 ** -2.5         # second derivative: a I + b d d^T
    else:
        a = -1 / r2
        b = 2 / r2 ** 2
    a[np.diag_indices(N)] = 0; b[np.diag_indices(N)] = 0
    g = (a[:, :, None] * d).sum(1)
    blk = a[:, :, None, None] * np.eye(3) + b[:, :, None, None] * d[:, :, :, None] * d[:, :, None, :]   # d2E/dxi dxi contribution of pair
    H = np.zeros((N, 3, N, 3))
    H -= blk.transpose(0, 2, 1, 3)                      # off-diagonal blocks: -blk_ij
    for i in range(N):
        H[i, :, i, :] = blk[i].sum(0)
    # tangent basis
    ref = np.where(np.abs(x[:, [2]]) < 0.9, np.array([0, 0, 1.0]), np.array([1.0, 0, 0]))
    e1 = np.cross(ref, x); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(x, e1)
    T = np.zeros((N, 3, N, 2))
    for i in range(N):
        T[i, :, i, 0] = e1[i]; T[i, :, i, 1] = e2[i]
    T = T.reshape(3 * N, 2 * N)
    Hr = T.T @ H.reshape(3 * N, 3 * N) @ T
    xg = (x * g).sum(1)
    Hr -= np.kron(np.diag(xg), np.eye(2))
    gt = g - xg[:, None] * x
    return np.abs(gt).max(), np.linalg.eigvalsh(Hr)


def main():
    s = int(sys.argv[1]); N = int(sys.argv[2]); mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    N_, E, I2, hits, X = load(os.path.join(ROOT, os.environ.get("DATADIR", "data"), f"e{s}_{N}.bin"))
    M = len(E)
    idx = np.arange(M) if M <= mx else np.unique(np.concatenate([np.arange(min(50, M)), np.random.default_rng(0).choice(M, mx, replace=False)]))
    gmax = 0; minpos = np.inf; maxzero = 0; nbad = 0
    for m in idx:
        g, w = grad_hess(X[m], s)
        gmax = max(gmax, g)
        maxzero = max(maxzero, np.abs(w[:3]).max() if w[3] > 1e-7 else np.inf)
        minpos = min(minpos, w[3])
        if not (np.abs(w[:3]).max() < 1e-7 and w[3] > 1e-7): nbad += 1
    gap = np.diff(np.sort(E)).min() if M > 1 else float("nan")
    print(f"s={s} N={N} M={M} checked={len(idx)} not_minimum={nbad} max_grad={gmax:.2e} max|zero_eig|={maxzero:.2e} min_positive_eig={minpos:.3e} min_energy_gap={gap:.3e}")


if __name__ == "__main__":
    main()
