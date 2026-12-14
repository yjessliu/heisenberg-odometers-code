# Heisenberg group H3(F_q), q = p^2: (a,b,c)(a',b',c') = (a+a', b+b', c+c'+ab').
# A = {(0,b,0)}, A' = {(0,b,b^p)} (twist by the Frobenius map, which is F_p-linear but not a multiplication).
# Checks: both are subgroups, Gassmann equivalent, not conjugate; and the Gassmann class of A splits into
# p^2 conjugacy classes (the twists of A by F_p-linear maps F_q -> F_q, modulo multiplications).
# Usage: python3 fq_check.py 2 3
import sys, itertools
from brute import G, table_from


def field(p):
    # F_{p^2} = F_p[i] with i^2 = i + 1 (p = 2) or i^2 = r, r a non-square (p odd); elements (x0, x1) = x0 + x1 i
    if p == 2:
        t, r = 1, 1
    else:
        r = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
        t = 0
    def add(x, y): return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)
    def mul(x, y):
        # (x0 + x1 i)(y0 + y1 i), i^2 = t i + r
        a0 = x0y0 = x[0] * y[0]; a1 = x[0] * y[1] + x[1] * y[0]; a2 = x[1] * y[1]
        return ((x0y0 + r * a2) % p, (a1 + t * a2) % p)
    F = list(itertools.product(range(p), repeat=2))
    def frob(x):
        y = (1, 0)
        for _ in range(p): y = mul(y, x)
        return y
    return F, add, mul, frob


def run(p):
    F, add, mul, frob = field(p)
    el = [(a, b, c) for a in F for b in F for c in F]
    m = lambda g, h: (add(g[0], h[0]), add(g[1], h[1]), add(add(g[2], h[2]), mul(g[0], h[1])))
    g = G(table_from(el, m))
    idx = {e: i for i, e in enumerate(el)}
    z = (0, 0)
    A = frozenset(idx[(z, b, z)] for b in F)
    A2 = frozenset(idx[(z, b, frob(b))] for b in F)
    is_sub = lambda S: all(g.T[x][y] in S for x in S for y in S)
    print('p=%d |G|=%d subgroups: %s Gassmann: %s conjugate: %s' % (
        p, g.n, is_sub(A) and is_sub(A2), g.vec(A) == g.vec(A2), g.conjugate(A, A2)))
    # all twists of A by F_p-linear maps T: F_q -> F_q (T given by images of 1 and i)
    basis = [(1, 0), (0, 1)]
    def lin(T, b):  # b = b0*1 + b1*i
        return add(tuple(b[0] * u % p for u in T[0]), tuple(b[1] * u % p for u in T[1]))
    twists = [frozenset(idx[(z, b, lin(T, b))] for b in F) for T in itertools.product(F, repeat=2)]
    gass = [B for B in twists if g.vec(B) == g.vec(A)]
    orbits = []
    for B in gass:
        if not any(B in o for o in orbits):
            orbits.append({frozenset(g.conj[h][x] for x in B) for h in range(g.n)})
    print('  twists of A that are Gassmann equivalent to A: %d of %d; conjugacy classes among them: %d (p^2 = %d)' % (
        len(gass), len(twists), len(orbits), p * p))


for a in sys.argv[1:] or ['2', '3']:
    run(int(a))
