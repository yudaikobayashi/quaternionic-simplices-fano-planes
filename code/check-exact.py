# Exact check, in Z[zeta_28], of the simplices of 28, 21 and 49 points (Theorem 1), of the sign patterns,
# and of the monomial form of the published 28-point example (Proposition 4).
# A quaternion is a pair (a, b) = a + b j with a, b in Z[zeta_28]; an element of Z[zeta_28] is a tuple of 12 integers.
import random
PHI = [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]
def red(c):
    c = list(c)
    for n in range(len(c) - 1, 11, -1):
        t = c[n]
        if t:
            for k in range(13): c[n - 12 + k] -= t * PHI[k]
    return tuple((c + [0] * 12)[:12])
def root(n):
    c = [0] * 28; c[n % 28] = 1; return red(c)
POW = [root(n) for n in range(28)]
O = (0,) * 12
add = lambda x, y: tuple(p + q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)
def mul(x, y):
    c = [0] * 23
    for i, p in enumerate(x):
        if p:
            for j, q in enumerate(y): c[i + j] += p * q
    return red(c)
def conj(x):
    r = O
    for n, p in enumerate(x):
        if p: r = add(r, tuple(p * t for t in POW[-n % 28]))
    return r
def qmul(p, q):
    (a, b), (c, d) = p, q
    return add(mul(a, c), neg(mul(b, conj(d)))), add(mul(a, d), mul(b, conj(c)))
qconj = lambda q: (conj(q[0]), neg(q[1]))
def square(v, w):
    s = (O, O)
    for p, q in zip(v, w):
        r = qmul(qconj(p), q); s = (add(s[0], r[0]), add(s[1], r[1]))
    return add(mul(s[0], conj(s[0])), mul(s[1], conj(s[1])))
def entry(n, e):  # zeta_28^n j^e
    return (POW[n % 28], O) if e == 0 else (O, POW[n % 28])
def simplex(d, blocks, eps, D, phase):
    X = []
    for m, B in enumerate(blocks):
        for t in range(7):
            v = [(O, O)] * d
            for c, e, g in zip(B, eps[m], D): v[c] = entry(phase[m][c] + 4 * (-1) ** e * g * t, e)
            X.append(v)
    return X
def check(name, X, k):
    N, d = len(X), len(X[0])
    off = {square(X[i], X[j]) for i in range(N) for j in range(i)}; dia = {square(x, x) for x in X}
    assert off == {(2,) + (0,) * 11} and dia == {(k * k,) + (0,) * 11}
    assert 2 * d * (N - 1) == k * k * (N - d)
    print(name, 'N', N, 'd', d, ': all squared overlaps 2/%d = (N-d)/(d(N-1))' % (k * k))
DATA = [
    ('four Fano planes', 4, [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)], ['000', '001', '010', '001'], (1, 2, 4)),
    ('three blocks', 6, [(0, 1, 2, 3), (0, 1, 4, 5), (2, 3, 4, 5)], ['0101', '0001', '0000'], (0, 3, 5, 6)),
]
def fano_pattern():
    lines = [{i % 7, (i + 1) % 7, (i + 3) % 7} for i in range(7)]
    return [tuple(c for c in range(7) if c not in L) for L in lines]
def patterns_ok(blocks, eps):
    for m in range(len(blocks)):
        for n in range(m):
            S = set(blocks[m]) & set(blocks[n]); assert len(S) == 2
            if sum(eps[m][blocks[m].index(c)] + eps[n][blocks[n].index(c)] for c in S) % 2 != 1: return False
    return True
def find(blocks):  # backtracking for a sign pattern, first sign of each block 0
    import itertools
    k = len(blocks[0]); out = []
    def rec():
        if len(out) == len(blocks): return True
        for e in itertools.product((0, 1), repeat=k - 1):
            out.append((0,) + e)
            if patterns_ok(blocks[:len(out)], out) and rec(): return True
            out.pop()
        return False
    return out if rec() else None
if __name__ == '__main__':
    B = fano_pattern(); eps = find(B)
    DATA.append(('Fano complement', 7, B, [''.join(map(str, e)) for e in eps], (0, 3, 5, 6)))
    print('pattern for the Fano complement:', list(zip(B, DATA[-1][3])))
    rnd = random.Random(1)
    for name, d, blocks, eps, D in DATA:
        eps = [tuple(map(int, e)) for e in eps]; assert patterns_ok(blocks, eps)
        for ph in ('zero', 'random'):
            phase = [[rnd.randrange(28) if ph == 'random' else 0 for _ in range(d)] for _ in blocks]
            check(name + ', phases ' + ph, simplex(d, blocks, eps, D, phase), len(D))
    # published example, monomial form: rows (exponent of i, exponent of j), diag(1, z, z^2, z^3)
    o, m, j, mj, z = entry(0, 0), entry(14, 0), entry(0, 1), entry(14, 1), (O, O)
    S = [(o, z, o, o), (mj, o, z, o), (m, o, j, z), (z, o, m, mj)]
    check('published example, monomial form', [[qmul((POW[4 * c * t % 28], O), s[c]) for c in range(4)] for s in S for t in range(7)], 3)
