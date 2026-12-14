# Independent brute force: enumerate ALL subgroups of H3(Z/n) by joining
# cyclic subgroups, then check: Gassmann equivalent (same |A ∩ C| for every conjugacy class C)
# ==> conjugate.  No structure theory used.
import sys, itertools
n = int(sys.argv[1])
els = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)]
idx = {e: i for i, e in enumerate(els)}
N = len(els)
def mul(x, y):
    return ((x[0]+y[0]) % n, (x[1]+y[1]) % n, (x[2]+y[2]+x[0]*y[1]) % n)
def inv(x):
    a, b, c = x
    return ((-a) % n, (-b) % n, (-c + a*b) % n)
M = [[idx[mul(els[i], els[j])] for j in range(N)] for i in range(N)]
I = [idx[inv(e)] for e in els]
e0 = idx[(0, 0, 0)]
def closure(gens):
    S = {e0}; frontier = [e0]
    gens = list(gens)
    while frontier:
        nf = []
        for s in frontier:
            for g in gens:
                t = M[s][g]
                if t not in S:
                    S.add(t); nf.append(t)
        frontier = nf
    return frozenset(S)
cyc = {}
for g in range(N):
    C = closure([g]); cyc[C] = g
cycs = list(cyc.items())
subs = set(cyc.keys())
# proper join: closure of A ∪ {g}; use generators = small gen set of A plus g
def gens_of(A):
    gs = []; cur = frozenset([e0])
    for x in sorted(A):
        if x not in cur:
            gs.append(x); cur = closure(gs)
            if cur == A: break
    return gs
gen_cache = {}
frontier = list(subs)
while frontier:
    nf = []
    for A in frontier:
        gA = gen_cache.get(A) or gens_of(A); gen_cache[A] = gA
        for C, g in cycs:
            if g in A: continue
            B = closure(gA + [g])
            if B not in subs:
                subs.add(B); nf.append(B); gen_cache[B] = gA + [g]
    frontier = nf
subs = list(subs)
# conjugacy classes of elements
classes = {}
cls_of = [None]*N
for x in range(N):
    if cls_of[x] is None:
        cl = frozenset(M[M[g][x]][I[g]] for g in range(N))
        k = len(classes); classes[k] = cl
        for y in cl: cls_of[y] = k
def gvec(A):
    v = [0]*len(classes)
    for x in A: v[cls_of[x]] += 1
    return tuple(v)
def conj_key(A):
    return min(tuple(sorted(M[M[g][x]][I[g]] for x in A)) for g in range(N))
groups = {}
for A in subs:
    groups.setdefault(gvec(A), []).append(A)
bad = 0; nontriv = 0
for v, L in groups.items():
    keys = set(conj_key(A) for A in L)
    if len(L) > 1 and len(keys) >= 1:
        pass
    if len(keys) > 1:
        bad += 1
    # count Gassmann classes containing >1 conjugacy class of subgroups
print(f"n={n} |G|={N} subgroups={len(subs)} gassmann_classes={len(groups)} "
      f"gassmann_classes_with_nonconjugate_members={bad}")
