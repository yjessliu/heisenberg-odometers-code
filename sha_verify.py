"""The order-729 group of Theorem 3: G = (Z/3)^4 x (Z/3)^2 with (v,z)(w,t) = (v+w, z+t+beta(v,w)), beta given by the
upper-triangular parts of the two matrices below. Checks by brute force that H1 = <(e4,0),(e2,0)> and
H2 = <(e4,0),(e2,(0,2))> are Gassmann equivalent and not conjugate."""
import itertools, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from groups import Group, conj_classes
p, r, s = 3, 4, 2
mats = [[[0, 0, 2, 0], [0, 0, 1, 0], [1, 2, 0, 1], [0, 0, 2, 0]], [[0, 1, 1, 2], [2, 0, 1, 0], [2, 2, 0, 0], [1, 0, 0, 0]]]
beta = lambda v, w: tuple(sum(v[i]*m[i][j]*w[j] for i in range(r) for j in range(i+1, r)) % p for m in mats)
def mul(x, y):
    v, z = x; w, t = y; b = beta(v, w)
    return (tuple((a+c) % p for a, c in zip(v, w)), tuple((a+c+d) % p for a, c, d in zip(z, t, b)))
E = [(v, z) for v in itertools.product(range(p), repeat=r) for z in itertools.product(range(p), repeat=s)]
G = Group('class2_729', E, mul, ((0,)*r, (0,)*s))
I = G.idx
e2, e4 = (0, 1, 0, 0), (0, 0, 0, 1)
H1 = G.gen([I[(e4, (0, 0))], I[(e2, (0, 0))]])
H2 = G.gen([I[(e4, (0, 0))], I[(e2, (0, 2))]])
cls = conj_classes(G)
gass = all(len(c & H1) == len(c & H2) for c in cls)
conjugate = any(frozenset(G.conj(g, h) for h in H1) == H2 for g in range(G.n))
centre = [x for x in range(G.n) if all(G.mul(x, y) == G.mul(y, x) for y in range(G.n))]
print('|G| =', G.n, '|Z(G)| =', len(centre), '#classes =', len(cls), '|H1| =', len(H1), '|H2| =', len(H2))
print('Gassmann:', gass, ' conjugate:', conjugate)
