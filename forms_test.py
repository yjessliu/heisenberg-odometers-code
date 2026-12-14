# Random test of "locally inner implies globally inner" for a cyclic target: V finite abelian, omega: V x V -> Z/n alternating bilinear,
# P = <g1,g2,g3> <= V, delta: P -> Z/n hom with delta(p) in omega(V,p) for all p  ==>  delta = omega(h,.)|P for some h.
import random, itertools, sys
from math import gcd
rng = random.Random(7)
def run(trials):
    tested = loc = 0
    for t in range(trials):
        n = rng.choice([2,3,4,6,8,9,12,16,27])
        k = rng.choice([2,3,4])
        nV = [rng.choice([d for d in range(2,n+1) if n % d == 0]) for _ in range(k)]
        V = list(itertools.product(*[range(m) for m in nV]))
        if len(V) > 3000: continue
        W = [[0]*k for _ in range(k)]
        for i in range(k):
            for j in range(i+1,k):
                g = gcd(nV[i], nV[j]); W[i][j] = (n//g)*rng.randrange(g); W[j][i] = (-W[i][j]) % n
        om = lambda v,w: sum(v[i]*w[j]*W[i][j] for i in range(k) for j in range(k)) % n
        add = lambda v,w,c1=1,c2=1: tuple((c1*v[i]+c2*w[i]) % nV[i] for i in range(k))
        r = rng.choice([1,2,3]); gens = [rng.choice(V) for _ in range(r)]
        # P as set with coordinates
        expo = max(nV)
        Pmap = {}
        for cs in itertools.product(range(expo), repeat=r):
            v = tuple(sum(cs[s]*gens[s][i] for s in range(r)) % nV[i] for i in range(k))
            Pmap.setdefault(v, cs)
        P = list(Pmap)
        img = {p: set(om(h,p) for h in V) for p in P}
        globals_ = set(tuple(om(h,p) for p in P) for h in V)
        for vals in itertools.product(range(n), repeat=r):
            # well-defined hom?
            d = {}
            ok = True
            for cs in itertools.product(range(expo), repeat=r):
                v = tuple(sum(cs[s]*gens[s][i] for s in range(r)) % nV[i] for i in range(k))
                x = sum(cs[s]*vals[s] for s in range(r)) % n
                if d.setdefault(v, x) != x: ok = False; break
            if not ok: continue
            tested += 1
            if all(d[p] in img[p] for p in P):
                loc += 1
                if tuple(d[p] for p in P) not in globals_:
                    print('COUNTEREXAMPLE', n, nV, W, gens, vals); return
    print('homs tested', tested, 'locally inner', loc, 'all globally inner; trials', trials)
run(int(sys.argv[1]))
