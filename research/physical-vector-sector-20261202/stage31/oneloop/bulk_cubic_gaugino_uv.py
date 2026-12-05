#!/usr/bin/env python3
"""Exact ordinary UV triangle in the gluino/gluon bulk cubic contact."""
import itertools
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E,MC,EXTERNAL,EXT_COLORS,COLORS,scalar_color
from sparse_physical_wick import SparseWick
from step13_s0ct import SModes


def run():
    md=SModes({**{f'k{i}':(1,0,0) for i in (1,2,3)},
               **{p:(0,0,0) for p in EXTERNAL}})
    S=md.S
    for mode,c in zip(EXTERNAL,EXT_COLORS):
        md.set_colour(mode,c)
    fields=('lambda_-','bar_lambda_dot-','V0')
    sig=tuple(md.gen(f,m) for f,m in zip(fields,EXTERNAL))
    tree=E.vertex(md,EXTERNAL,('pure_gauge',))[sig].sym()
    edges={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2,3)}
    dg={j:E.gf_derivation(md,f'k{j}','G0') for j in edges}
    W=SparseWick(md,E,edges,dg)
    moments=E.Integrator([[0]*4 for _ in (1,2,3)])
    total={}
    routes=[]
    for a,b,c in itertools.product(COLORS,repeat=3):
        pairs=((a,b),(b,c),(c,a))
        f=[scalar_color(x[::-1],y,z) for (x,y),z in zip(pairs,EXT_COLORS)]
        if not all(f):
            continue
        for i,x in enumerate((a,b,c),1):
            md.set_colour(f'k{i}',x)
        vertices=[]
        for i in range(3):
            p=EXTERNAL[i]
            inv=E.vertex(md,(f'-k{i+1}',f'k{1+(i+1)%3}',p),('pure_gauge',))
            vertices.append({m:v for m,v in inv.items() if sig[i] in m})
        A,B,C=vertices
        def remove_ext(m):
            return [MC.NAMES[v%MC.NP] for v in m if v not in sig]
        vector={}
        gluino={}
        rest={}
        for m,v in C.items():
            e=remove_ext(m)
            if all(f.startswith('V') and '^' not in f for f in e):
                vector[m]=v
            elif sum(f.startswith('lambda_') and '^' not in f for f in e)==1 and sum(f.startswith('bar_lambda_') and '^' not in f for f in e)==1:
                gluino[m]=v
            else:
                rest[m]=v
        U=W.cross(2,A,B)
        assert U==E.MK.cross_propagator(md,edges[2],dg[2],A,B)
        d={}
        for label,X in [('nonabelian',vector),('abelian_like',gluino),('other',rest)]:
            # The graph is computed once per unlabeled orientation. There
            # are 3! assignments of the three distinct external packets to
            # the bulk vertices and they cancel the expansion 1/3!.
            # Keep the Stage 31 bulk convention (step0_bubbles.py):
            # coefficient in the logarithm of exp(-S), not its negative.
            # Each insertion contributes -1 and each article propagator
            # is -legacy. These signs cancel for the three-vertex cycle.
            Y=W.cross_close(3,1,U,X)
            exact=MC.physical_propagator(md,edges[1],dg[1],
                         E.MK.cross_propagator(md,edges[3],dg[3],U,X))
            assert Y==exact
            Y=E.keep_external(md,Y,EXTERNAL)
            val=Y.get(sig,E.Exact.const(0))
            n=val.sym()
            assert sp.Poly(n,*E.QSYM).total_degree()<=2
            m=sp.expand(sum(sp.diff(n,q,2) for q in E.QSYM)/8)
            assert sp.expand(m-moments.un_log(val))==0
            assert not moments.un_div(val) and not moments.un_div2(val)
            total[label]=sp.expand(total.get(label,0)+m)
            d[label]={'ordinary_numerator':n,'logarithm':m}
        routes.append({'colors':(a,b,c),'structure_constants':f,'topologies':d})
    ratios={k:sp.cancel(v/(tree*E.GSYM**2)) for k,v in total.items()}
    print('tree',tree,'routes',len(routes))
    print('UV logarithms',total,'ratios',ratios)
    E.dump(E.OUT/'physical_bulk_cubic_gaugino_uv.json',
           {'tree':tree,'fields':fields,'routes':routes,'UV_log':total,'ratios':ratios})
    assert ratios=={'nonabelian':-6,'abelian_like':-2,'other':0}

if __name__=='__main__':
    run()
