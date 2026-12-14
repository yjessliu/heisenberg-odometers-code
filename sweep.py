import sys, time, random
from brute import *

def partitions(n, maxpart=None):
    maxpart = maxpart or n
    if n == 0: yield []; return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n-k, k): yield [k]+rest

def shapes(p, k):
    for a in range(2, k):           # |V| = p^a, |C| = p^(k-a)
        for pv in partitions(a):
            if len(pv) < 2: continue
            for pc in partitions(k-a):
                yield [p**e for e in pv], [p**e for e in pc]

p, k, per, cap = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
rng = random.Random(1000*p+k)
t0 = time.time(); stats = {}; nbad_groups = 0; seen = set()
for nV, nC in shapes(p, k):
    for it in range(per):
        if time.time()-t0 > cap: break
        beta, carry = random_ext(nV, nC, rng)
        T, el = central_ext(nV, nC, beta, carry)
        # associativity spot check
        for _ in range(200):
            a,b,c = (rng.randrange(len(T)) for _ in range(3))
            assert T[T[a][b]][c] == T[a][T[b][c]]
        g = G(T)
        cl = g.nil_class()
        if cl != 2: continue
        D = g.derived(); Z = [z for z in range(g.n) if all(T[z][h]==T[h][z] for h in range(g.n))]
        # crude isomorphism invariant to count distinct groups seen
        ords = sorted(len(g.closure([x])) for x in range(g.n))
        inv = (len(D), g.is_cyclic(D), len(Z), g.ncls, tuple(ords))
        ns, ng, bad = g.gassmann_report()
        key = ('cycG\'' if g.is_cyclic(D) else 'noncycG\'')
        s = stats.setdefault(key, [0,0,set()]); s[0]+=1; s[1]+= (len(bad)>0); s[2].add(inv)
        if bad:
            nbad_groups += 1
            if nbad_groups <= 5:
                print('BAD', nV, nC, '|D|',len(D),'cyc',g.is_cyclic(D),'|Z|',len(Z),'classes',g.ncls, 'orders of bad subgroups', sorted({len(a) for a,_ in bad}), flush=True)
print('p=%d |G|=%d: '%(p,p**k), {k_:(v[0], v[1], len(v[2])) for k_,v in stats.items()}, '(groups tested, groups with a Gassmann non-conj pair, distinct invariant tuples)', '%.0fs'%(time.time()-t0))
