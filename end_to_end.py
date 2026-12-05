#!/usr/bin/env python3
"""End-to-end demo of the C23b construction at sizes a laptop can handle.

For a Sylvester Hadamard matrix of order m = 2^t and n = m - k:
  1. build the orthogonal n x n matrix M_T = D + C T (I - A T)^{-1} B for
     T = I (the AJM dilation) and for the best of 20 random sign vectors tau;
  2. round randomly: X_ij = +1 with probability (1 + M_ij/u)/2, else -1,
     where u = max |M_ij|, so that E X = M/u;
  3. report u*sqrt(m), the matrix-Bernstein quantity v = n - 1/u^2, the
     spectral error ||X - M/u|| scaled by u, and kappa(X).
The theorem is asymptotic (u*||Z|| < 1 needs n around 10^12 and beyond), so at
these sizes kappa(X) is still large; the point is that the random-sign feedback
lowers u and v exactly as the proof says, and with it u*||Z|| and kappa(X).
"""
import numpy as np, sys
def sylvester(t):
    H = np.array([[1.0]])
    for _ in range(t):
        H = np.block([[H, H], [H, -H]])
    return H
def build(H, k, tau):
    m = H.shape[0]; U = H / np.sqrt(m)
    A, B, C, D = U[:k, :k], U[:k, k:], U[k:, :k], U[k:, k:]
    T = np.diag(tau)
    return D + C @ T @ np.linalg.solve(np.eye(k) - A @ T, B)
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
t = int(sys.argv[2]) if len(sys.argv) > 2 else 12
H = sylvester(t); m = H.shape[0]
print(f"Sylvester order m = {m}")
print(f"{'k':>4} {'case':>5} {'u*sqrt(m)':>10} {'v/n':>7} {'u*||Z||':>9} {'kappa(X) median of 5':>22}")
for k in (16, 32, 64):
    n = m - k
    P, Q = H[k:, :k], H[:k, k:]
    best = None
    for _ in range(20):
        tau = rng.choice([-1.0, 1.0], k)
        s = np.abs((P * tau) @ Q).max()
        if best is None or s < best[0]:
            best = (s, tau)
    for label, tau in (("T=I", np.ones(k)), ("rand", best[1])):
        M = build(H, k, tau)
        assert np.abs(M.T @ M - np.eye(n)).max() < 1e-9
        u = np.abs(M).max()
        v = n - 1 / u**2
        kap, uz = [], []
        for _ in range(5):
            X = np.where(rng.random((n, n)) < (1 + M / u) / 2, 1.0, -1.0)
            sv = np.linalg.svd(X, compute_uv=False)
            kap.append(sv[0] / sv[-1])
            uz.append(u * np.linalg.norm(X - M / u, 2))
        print(f"{k:>4} {label:>5} {u*np.sqrt(m):>10.4f} {v/n:>7.4f} {np.median(uz):>9.4f} {np.median(kap):>22.4g}")
