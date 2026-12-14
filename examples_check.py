"""Checks every number in the small worked examples of the note.
(1) Section 2: in the group K of maps x -> u x + b of Z/8 (u odd), H1 = {x -> u x} and
    H2 = {x, 3x+4, 5x+4, 7x} are Gassmann equivalent and not conjugate; conjugacy classes listed.
(2) Section 4: in H3(Z/4), A = {(2a,2b,0)} and A' = {(2a,2b,2a)} are Gassmann equivalent and conjugate
    by g = (0,1,0).
(3) Section 5: in the order-729 group, the commutator maps v -> [v, e2] and v -> [v, e4] and the
    subgroups [G,p] for p in P = <e2, e4>, as computed by hand in the note."""
import itertools, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from groups import Group, conj_classes

# (1) the affine group of Z/8
K = Group('AGL(1,Z/8)', [(u, b) for u in (1, 3, 5, 7) for b in range(8)],
          lambda f, g: ((f[0]*g[0]) % 8, (f[0]*g[1] + f[1]) % 8), (1, 0))   # (f o g)(x) = f(g(x))
I = K.idx
H1 = frozenset(I[(u, 0)] for u in (1, 3, 5, 7))
H2 = frozenset(I[x] for x in [(1, 0), (3, 4), (5, 4), (7, 0)])
assert K.gen(H1) == H1 and K.gen(H2) == H2
cls = conj_classes(K)
print('K: order', K.n, ', classes:', len(cls))
for c in sorted(cls, key=lambda c: sorted(K.E[x] for x in c)):
    els = sorted(K.E[x] for x in c)
    if any(x in H1 or x in H2 for x in c):
        print('  class', els, ' |H1 cap C| =', len(c & H1), ' |H2 cap C| =', len(c & H2))
print('  Gassmann:', all(len(c & H1) == len(c & H2) for c in cls),
      ' conjugate:', any(frozenset(K.conj(g, h) for h in H1) == H2 for g in range(K.n)))
fix = lambda f: [x for x in range(8) if (f[0]*x + f[1]) % 8 == x]
print('  fixed points: 3x+4 ->', fix((3, 4)), ' 5x+4 ->', fix((5, 4)), ' common fixed points of H2:',
      [x for x in range(8) if all((K.E[h][0]*x + K.E[h][1]) % 8 == x for h in H2)])

# (2) H3(Z/4), (a,b,c)(a',b',c') = (a+a', b+b', c+c'+ab')
n = 4
G = Group('H3(Z/4)', itertools.product(range(n), repeat=3),
          lambda x, y: ((x[0]+y[0]) % n, (x[1]+y[1]) % n, (x[2]+y[2]+x[0]*y[1]) % n), (0, 0, 0))
J = G.idx
A = frozenset(J[(2*a % n, 2*b % n, 0)] for a in range(2) for b in range(2))
A2 = frozenset(J[(2*a % n, 2*b % n, 2*a % n)] for a in range(2) for b in range(2))
assert G.gen(A) == A and G.gen(A2) == A2 and A != A2
clsG = conj_classes(G)
g = J[(0, 1, 0)]
print('H3(Z/4): A =', sorted(G.E[x] for x in A), " A' =", sorted(G.E[x] for x in A2))
print('  Gassmann:', all(len(c & A) == len(c & A2) for c in clsG),
      ' g A g^-1 == A\' for g=(0,1,0):', frozenset(G.conj(g, x) for x in A) == A2)

# (3) the order-729 group
p, r = 3, 4
mats = [[[0, 0, 2, 0], [0, 0, 1, 0], [1, 2, 0, 1], [0, 0, 2, 0]], [[0, 1, 1, 2], [2, 0, 1, 0], [2, 2, 0, 0], [1, 0, 0, 0]]]
beta = lambda v, w: tuple(sum(v[i]*m[i][j]*w[j] for i in range(r) for j in range(i+1, r)) % p for m in mats)
# beta in coordinates v = (v1, v2, v3, v4), as written in the note
beta_note = lambda v, w: ((2*v[0]*w[2] + v[1]*w[2] + v[2]*w[3]) % 3, (v[0]*w[1] + v[0]*w[2] + 2*v[0]*w[3] + v[1]*w[2]) % 3)
V = list(itertools.product(range(3), repeat=4))
assert all(beta(v, w) == beta_note(v, w) for v in V for w in V)
om = lambda v, w: tuple((a - b) % 3 for a, b in zip(beta(v, w), beta(w, v)))
e2, e4 = (0, 1, 0, 0), (0, 0, 0, 1)
assert all(om(v, e2) == ((-v[2]) % 3, (v[0] - v[2]) % 3) for v in V)
assert all(om(v, e4) == (v[2] % 3, (2*v[0]) % 3) for v in V)
print('729 group: omega(v,e2) = (-v3, v1-v3), omega(v,e4) = (v3, 2 v1): True')
for a, b in itertools.product(range(3), repeat=2):
    pv = tuple((a*x + b*y) % 3 for x, y in zip(e2, e4))
    img = {om(v, pv) for v in V}
    delta = (0, (2*a) % 3)
    print('  p = %d e2 + %d e4: |[G,p]| = %d, delta(p) = %s in [G,p]: %s' % (a, b, len(img), delta, delta in img))
glob = [u for u in V if om(u, e2) == (0, 2) and om(u, e4) == (0, 0)]
print('  u with [u,e2] = (0,2) and [u,e4] = 0:', glob)
