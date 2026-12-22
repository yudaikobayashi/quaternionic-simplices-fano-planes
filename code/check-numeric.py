# Numeric checks: random phases (floating point), dimension of the space of deformations of the 28-point family,
# and the signature arithmetic in the proof of Theorem 5 for d < 200.
import numpy as np
from math import isqrt
from fractions import Fraction as Q
I4 = np.eye(4)
Ri = np.array([[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0.]]); Rj = np.array([[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0.]])
Rk = np.array([[0,0,0,-1],[0,0,1,0],[0,-1,0,0],[1,0,0,0.]])
def points(rng):
    X = []
    for B, eps in zip([(1,2,3),(0,2,3),(0,1,3),(0,1,2)], ['000','001','010','001']):
        th = rng.uniform(0, 2 * np.pi, 3)
        for t in range(7):
            v = np.zeros((4, 4))
            for i, c in enumerate(B):
                s = int(eps[i]); a = th[i] + 2 * np.pi * (-1) ** s * (1, 2, 4)[i] * t / 7
                v[c, 2 * s:2 * s + 2] = np.cos(a), np.sin(a)
            X.append(v.ravel() / np.sqrt(3))
    return np.array(X)
def deform(X):
    N, n = X.shape; d = n // 4; K = [np.kron(np.eye(d), T) for T in (I4, Ri, Rj, Rk)]; rows = []; err = 0
    for a in range(N):
        r = np.zeros((N, n)); r[a] = X[a]; rows.append(r.ravel())
        for b in range(a):
            r = np.zeros((N, n)); s2 = 0
            for k in K:
                s = X[a] @ k @ X[b]; s2 += s * s; r[a] += s * (k @ X[b]); r[b] += s * (X[a] @ k)
            err = max(err, abs(s2 - 2 / 9)); rows.append(r.ravel())
    sv = np.linalg.svd(np.array(rows), compute_uv=False); rk = int((sv > 1e-9).sum())
    return err, N * n - rk - 3 * N - d * (2 * d + 1), sv[rk - 1]
for seed in range(3):
    e, k, gap = deform(points(np.random.default_rng(seed)))
    print('random phases', seed, ': max error of |<x,y>|^2 = %.1e' % e, ', tangent dimension modulo Sp(4):', k, ', smallest nonzero singular value %.1e' % gap)
sq = lambda n: isqrt(n) ** 2 == n
for d in range(2, 200):
    N = d * (2 * d - 1); a2 = Q(N - d, d * (N - 1)); assert a2 == Q(2, 2 * d + 1) and not sq(a2.numerator * a2.denominator)
    M = 2 * d * d - 2 * d + 1; b2 = Q(M - d, d * (M - 1)); assert b2 == Q(2 * d - 1, 2 * d * d) and not sq(b2.numerator * b2.denominator)
    for q in range(1, d):
        s = d - 2 * q
        assert 2 * s * s - d < abs((2 * d - 1) * s) or 2 * s * s - d < 0
        for t in range(d + 1):
            S = Q(M * s, d); assert not (S.denominator == 1 and 2 * s * s - d - t + 1 >= abs(S))
print('Theorem 5, signature arithmetic for 2 <= d < 200: ok')
