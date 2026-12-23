# The 28-point family of Theorem 1 depends on the numbering of D_3 = {1,2,4} in each block. For each numbering: the group of diagonal
# matrices diag(zeta^a) that map every block to itself. Such a matrix sends x_{m,t} to x_{m,t+tau_m} zeta^{s_m} exactly if
#   a_c = +-(g_{mc} tau_m + s_m)  (sign - at the entries in Cj),  c in B_m,  over F_7,
# 12 equations in the 12 unknowns a_c, tau_m, s_m. The group has order 7^(nullity). Exact, no packages.
from collections import Counter
from itertools import permutations, product
B = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]; J = [(), (3,), (1,), (2,)]
def nullity(num):
    M = []
    for m in range(4):
        for i, c in enumerate(B[m]):
            r = [0]*12; e = -1 if c in J[m] else 1
            r[c] = 1; r[4+m] = -e*num[m][i] % 7; r[8+m] = -e % 7; M.append(r)
    rk = 0
    for c in range(12):
        q = next((i for i in range(rk, 12) if M[i][c] % 7), None)
        if q is None: continue
        M[rk], M[q] = M[q], M[rk]; v = pow(M[rk][c], -1, 7); M[rk] = [x*v % 7 for x in M[rk]]
        for i in range(12):
            if i != rk and M[i][c]: f = M[i][c]; M[i] = [(x-f*y) % 7 for x, y in zip(M[i], M[rk])]
        rk += 1
    return 12 - rk
P = list(permutations((1, 2, 4))); even = {(1, 2, 4), (2, 4, 1), (4, 1, 2)}
cnt = Counter(); byor = {}
for num in product(P, repeat=4):
    k = nullity(num); cnt[k] += 1
    byor.setdefault(tuple((n in even) != (num[0] in even) for n in num[1:]), set()).add(k)
print('all 6^4 numberings, nullity: number', dict(cnt))
for o, k in sorted(byor.items()): print('orientation of blocks 2,3,4 relative to block 1 reversed:', [int(x) for x in o], '-> order of the diagonal group', [7**x for x in k])
