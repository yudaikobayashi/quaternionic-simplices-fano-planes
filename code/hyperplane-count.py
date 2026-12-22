# Numerical invariant separating the three 28-point simplices in HP^3: the number of 4-subsets lying in a quaternionic hyperplane.
# Every member of the Fano family has 7 points on each of 4 hyperplanes, hence at least 4*C(7,4)=140 such subsets.
# A quaternion a+bj is the complex 2x2 matrix [[a,b],[-conj b, conj a]]. NumPy.
import itertools, os, importlib.util
import numpy as np
def Q(a, b=0): return np.array([[a, b], [-np.conj(b), np.conj(a)]], complex)
ip = lambda v, u: sum(p.conj().T @ q for p, q in zip(v, u))
def report(name, P):
    G = np.array([[np.linalg.det(ip(v, u)).real for u in P] for v in P]); off = G[~np.eye(len(P), dtype=bool)]
    hs = lambda vs: np.array([np.concatenate([q[:, i] for q in v]) for v in vs for i in (0, 1)])
    sv = np.sort([np.linalg.svd(hs([P[i] for i in S]), compute_uv=False)[-1] for S in itertools.combinations(range(len(P)), 4)])
    print(f'{name}: overlaps in [{off.min():.15f}, {off.max():.15f}] (2/9={2/9:.15f}); '
          f'4-subsets in a hyperplane: {(sv < 1e-8).sum()}, next smallest singular value {sv[sv > 1e-8].min():.4f}')
z7 = np.exp(2j*np.pi/7); Z = Q(0)
# Fano family, all phases 0
rows = [(None, 1, 2, 4), (1, None, 2, -4), (1, -2, None, 4), (1, 2, -4, None)]; jpos = [(), (3,), (1,), (2,)]
F = []
for r, J in zip(rows, jpos):
    for t in range(7):
        F.append([Z if e is None else (Q(0, z7**(e*t)) if c in J else Q(z7**(e*t))) / np.sqrt(3) for c, e in enumerate(r)])
report('Fano family', F)
# Orbit 7+21 of 7:3
s2, s3 = np.sqrt(2), np.sqrt(3); D = [1, z7, z7**2, z7**4]
x = [Q(s3)/np.sqrt(6)] + [Q(1)/np.sqrt(6)]*3
y = [Q(s3), Q(1, 2*s2), Q(1, -s2), Q(-1, s2)]; y = [q/np.sqrt(18) for q in y]
def act(v, m, c):
    w = [Q(D[k]**m) @ v[k] for k in range(4)]
    for _ in range(c): w = [w[0], w[3], w[1], w[2]]
    return w
report('orbit 7+21', [act(x, m, 0) for m in range(7)] + [act(y, m, c) for m in range(7) for c in range(3)])
# Orbit 27+1 of Z9:Z3, coefficients from check-orbit-27.py
spec = importlib.util.spec_from_file_location('o27', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check-orbit-27.py'))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)
from fractions import Fraction as Fr
V = []
for re_, im in eval(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'orbit-27-data.txt')).read()):
    s = X.C(0)
    for (p, q), b in zip(re_, X.B): s = s + b*Fr(p, q)
    for (p, q), b in zip(im, X.I): s = s + b*Fr(p, q)
    V.append(s.num())
A = np.array(V[:3]); Gc = np.array(V[3:]); a = A/np.sqrt(A[0].real); b = np.sqrt(21)/2*Gc/np.sqrt(A[0].real)
x = [Q(a[c]/3, b[c]/3) for c in range(3)] + [Q(s2/3)]
z9 = np.exp(2j*np.pi/9)
g = lambda v, k, l: [Q(z9**(k*(1+3*c))) @ v[(c-l) % 3] for c in range(3)] + [Q(z9**(3*k)) @ v[3]]
report('orbit 27+1', [g(x, k, l) for k in range(9) for l in range(3)] + [[Z, Z, Z, Q(1)]])
