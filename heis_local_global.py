"""Check of the rank-two lemma of the note (locally inner implies globally inner) for H3(Z/n).
For every subgroup P of (Z/n)^2, every quotient Z/n -> Z/m (m | n, D = mZ/nZ), every homomorphism phi: P -> Z/m:
  local:  phi(a,b) in gcd(a,b,n)*Z/m  for all (a,b) in P   (i.e. phi(h) in [h,G] + D)
  global: exists (x,y) with phi(a,b) = a*y - b*x mod m for all (a,b) in P   (phi = [.,g] mod D)
Claim: local => global. Prints counterexamples (each would give a Gassmann non-conjugate pair). Expected: 0 for all n."""
import sys, itertools, math
def run(n):
    els = list(itertools.product(range(n), repeat=2))
    add = lambda u, v: ((u[0]+v[0]) % n, (u[1]+v[1]) % n)
    def span(gens):
        S = {(0, 0)}; fr = [(0, 0)]
        while fr:
            nf = []
            for s in fr:
                for g in gens:
                    t = add(s, g)
                    if t not in S: S.add(t); nf.append(t)
            fr = nf
        return frozenset(S)
    subs = {}
    for u in els:
        for v in els:
            P = span([u, v]); subs.setdefault(P, (u, v))
    bad = 0; checked = 0
    for P, (u, v) in subs.items():
        for m in [d for d in range(1, n+1) if n % d == 0]:
            for al, be in itertools.product(range(m), repeat=2):
                phi = {}; ok = True
                for i in range(n):
                    for j in range(n):
                        e = ((i*u[0]+j*v[0]) % n, (i*u[1]+j*v[1]) % n); val = (i*al+j*be) % m
                        if phi.setdefault(e, val) != val: ok = False; break
                    if not ok: break
                if not ok: continue
                if any(phi[(a, b)] % math.gcd(math.gcd(a, b), m) for (a, b) in P):  # local fails
                    continue
                checked += 1
                if not any(all((a*y-b*x-phi[(a, b)]) % m == 0 for (a, b) in P) for x in range(n) for y in range(n)):
                    bad += 1; print('COUNTEREXAMPLE n=%d P=<%s,%s> m=%d phi(u)=%d phi(v)=%d' % (n, u, v, m, al, be))
    print('n=%d: %d subgroups of (Z/n)^2, %d locally-inner homs, %d not inner' % (n, len(subs), checked, bad), flush=True)
for n in [int(a) for a in sys.argv[1:]] or (2, 3, 4, 5, 6, 7, 8, 9, 12):
    run(n)
