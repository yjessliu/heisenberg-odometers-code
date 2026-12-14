import time, random, itertools
from brute import *

def dual_numbers_group(p):
    # Heisenberg group over the dual numbers F_p[e]/(e^2): elements (w, x, c), w,x,c in F_p^2; (w,x,c)(w',x',c') = (w+w', x+x', c+c'+M_w x'), M_w = a I + b N, N=[[0,1],[0,0]]
    def Mw(w, x):
        a, b = w
        return ((a*x[0] + b*x[1]) % p, (a*x[1]) % p)
    def mul(g, h):
        (w,x,c),(w2,x2,c2) = g,h
        m = Mw(w, x2)
        return (((w[0]+w2[0])%p,(w[1]+w2[1])%p), ((x[0]+x2[0])%p,(x[1]+x2[1])%p), ((c[0]+c2[0]+m[0])%p,(c[1]+c2[1]+m[1])%p))
    V = list(itertools.product(range(p), repeat=2))
    return [(w,x,c) for w in V for x in V for c in V], mul, V

def dual_numbers_pair_check(p):
    elems, mul, V = dual_numbers_group(p)
    idx = {e:i for i,e in enumerate(elems)}
    n = len(elems)
    e = idx[((0,0),(0,0),(0,0))]
    inv = {}
    for g in elems:
        w,x,c = g
        # find inverse by search over candidates with -w,-x
        for cc in V:
            h = (((-w[0])%p,(-w[1])%p),((-x[0])%p,(-x[1])%p),cc)
            if mul(g,h) == elems[e]: inv[g]=h; break
    A  = [((0,0), x, (0,0)) for x in V]
    A2 = [((0,0), x, (x[0], 0)) for x in V]      # delta = E11
    A3 = [((0,0), x, (x[1], 0)) for x in V]      # delta = N (in S): should be conjugate
    def cls(g):
        return frozenset(mul(mul(h,g),inv[h]) for h in elems)
    def vec(S):
        d = {}
        for g in S:
            d[cls(g)] = d.get(cls(g),0)+1
        return d
    def conj(S1, S2):
        S2s = set(S2)
        return any(all(mul(mul(h,a),inv[h]) in S2s for a in S1) for h in elems)
    sub = lambda S: all(mul(a,b) in set(S) for a in S for b in S)
    # class 2 and G' check (generic)
    comms = set()
    for g in random.sample(elems, min(n,200)):
        for h in random.sample(elems, min(n,200)):
            comms.add(mul(mul(inv[g],inv[h]),mul(g,h)))
    center = [z for z in elems if all(mul(z,h)==mul(h,z) for h in elems)]
    return dict(order=n, subgroups=(sub(A),sub(A2),sub(A3)), comm_in_center=comms <= set(center), Gprime_size=len(comms), center=len(center),
                gassmann_A_A2=vec(A)==vec(A2), conj_A_A2=conj(A,A2), gassmann_A_A3=vec(A)==vec(A3), conj_A_A3=conj(A,A3))

if __name__ == '__main__':
    for p in (2,3,5):
        t=time.time(); print('dual-numbers example p=%d'%p, dual_numbers_pair_check(p), '%.1fs'%(time.time()-t), flush=True)
    # full structure-free enumeration on the p=2 example
    elems, mul, V = dual_numbers_group(2)
    g = G(table_from(elems, mul))
    t=time.time(); ns, ng, bad = g.gassmann_report()
    print('dual-numbers group p=2, all subgroups: class', g.nil_class(), '|G\'|', len(g.derived()), 'cyclic G\'', g.is_cyclic(g.derived()), 'subgroups', ns, 'Gassmann classes', ng, 'non-conj Gassmann classes', len(bad), 'orders', sorted({len(a) for a,_ in bad}), '%.1fs'%(time.time()-t))
    # affine group of Z/8: (b, a) : x -> a x + b, a in {1,3,5,7}
    el = [(b,a) for b in range(8) for a in (1,3,5,7)]
    m = lambda f,h: ((f[1]*h[0]+f[0])%8, (f[1]*h[1])%8)
    g = G(table_from(el, m))
    ns, ng, bad = g.gassmann_report()
    D = g.derived()
    print('Aff(Z/8): order', g.n, 'class', g.nil_class(), '|G\'|', len(D), 'cyclic', g.is_cyclic(D), 'subgroups', ns, 'Gassmann classes', ng, 'bad', len(bad), [(len(a), len(r)) for a,r in bad])
    for a, r in bad:
        print('  pair:', sorted(el[x] for x in a), '|', [sorted(el[x] for x in b) for b in r])
