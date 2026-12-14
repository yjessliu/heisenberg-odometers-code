# For each Gassmann class with non-conjugate members, count conjugacy classes of subgroups in it (prediction: p classes for the dual-numbers group, p^2 for H3(F_{p^2}); here p = 2)
from brute import *
from controls import dual_numbers_group
import burnside
for name, (el, mul) in [('H3(F_2[e]/e^2)', dual_numbers_group(2)[:2]), ('H3(F4)', (burnside.el, burnside.mul))]:
    g = G(table_from(el, mul)); subs = g.subgroups()
    byv = {}
    for H in subs: byv.setdefault(g.vec(H), []).append(H)
    out = []
    for v, L in byv.items():
        orbs = []
        for H in L:
            if not any(H in o for o in orbs):
                orbs.append({frozenset(g.conj[h][a] for a in H) for h in range(g.n)})
        if len(orbs) > 1: out.append((len(L[0]), len(L), len(orbs)))
    print(name, '(subgroup order, #subgroups, #conjugacy classes) per split Gassmann class:', out)
