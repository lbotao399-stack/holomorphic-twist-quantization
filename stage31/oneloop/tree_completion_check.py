import ol_engine as E
from step13_s0ct import SModes, MODES, LOOP, PLACE
from covariant_bb_g2_bubble import source
from step13_s0ct import cut, keep_external
from itertools import product
md=SModes(MODES)
S=md.S
colours=tuple(product(range(2),repeat=2))
spec='spec2'
(l1,l2),im,om=LOOP[spec]
checks=[]
for a,b in product(colours,repeat=2):
    md.set_colour('p1',(0,1));md.set_colour('p2',(1,0))
    md.set_colour(l1,a);md.set_colour(l2,b)
    full=E.free_derivation(md,om)(source(md,om))
    legacy={}
    for smodes,omodes,u in PLACE[spec]:
        for cu in colours:
            md.set_colour(u.lstrip('-'),cu)
            (i,j),(k,l)=(md.colour[m] for m in omodes)
            if j==k and l==i:
                O=md.tree_operator('b','','b','',*omodes)
                V=E.vertex(md,smodes,('pure_gauge',))
                legacy=S.add(legacy,keep_external(md,cut(md,u,V,O),om))
        md.set_colour('p1',(0,1));md.set_colour('p2',(1,0))
    checks.append((len(full),len(legacy),len(S.add(full,legacy))))
print(checks)
assert any(x[0] for x in checks) and all(x[2]==0 for x in checks)
