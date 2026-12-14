# Heisenberg group over F_4 (order 64; Burnside-type, G' = F_4 non-cyclic): structure-free Gassmann check
from brute import *
# F_4 = {0,1,w,w^2} as 2-bit ints, mult table
def fm(a,b):
    r=0
    for i in range(2):
        if b>>i&1: r^=a<<i
    if r&4: r^=0b111
    return r
el=[(x,y,z) for x in range(4) for y in range(4) for z in range(4)]
mul=lambda g,h:(g[0]^h[0], g[1]^h[1], g[2]^h[2]^fm(g[0],h[1]))
g=G(table_from(el,mul)); ns,ng,bad=g.gassmann_report()
print('H3(F4): class',g.nil_class(),'|G\'|',len(g.derived()),'subgroups',ns,'Gassmann classes',ng,'non-conj',len(bad),sorted({len(a) for a,_ in bad}))
