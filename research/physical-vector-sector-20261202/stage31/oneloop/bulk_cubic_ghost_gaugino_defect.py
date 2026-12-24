#!/usr/bin/env python3
"""One physical three-point packet of the finite marked bulk heat QME defect."""
import itertools
import sys
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E,MC,COLORS,EXTERNAL,EXT_COLORS,scalar_color
from sparse_physical_wick import SparseWick
from step13_s0ct import SModes


def run():
    Q,B,C=E.QSYM,E.BSYM,E.CSYM
    md=SModes({'k1':(1,0,0),'k2':(1,-1,0),'k3':(1,-1,-1),
               'p1':(0,1,0),'p2':(0,0,1),'p3':(0,-1,-1)})
    S=md.S
    for m,c in zip(EXTERNAL,EXT_COLORS):
        md.set_colour(m,c)
    labels=('c','lambda_-','bar_lambda_dot-')
    rigid='--rigid' in sys.argv
    if rigid: labels=('V1','bar_lambda_dot-','V0')
    reverse='--reverse' in sys.argv
    if reverse: labels=labels[::-1]
    sig=tuple(md.gen(f,p) for f,p in zip(labels,EXTERNAL))
    edges={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2,3)}
    dg={j:E.gf_derivation(md,f'k{j}','G0') for j in edges}
    W=SparseWick(md,E,edges,dg)
    sums={j:{} for j in edges}
    reports=[]
    for a,b,c in itertools.product(COLORS,repeat=3):
        cs=(a,b,c)
        if not all(scalar_color(cs[i][::-1],cs[(i+1)%3],EXT_COLORS[i]) for i in range(3)):
            continue
        for j,col in enumerate(cs,1):
            md.set_colour(f'k{j}',col)
        verts=[]
        for i,p in enumerate(EXTERNAL):
            v=E.vertex(md,(f'-k{i+1}',f'k{(i+1)%3+1}',p),('pure_gauge',))
            verts.append({m:x for m,x in v.items() if sig[i] in m})
        X,Y,Z=verts
        A=W.cross(2,X,Y)
        Bmark=W.cross(2,X,Y,True)
        assert A==E.MK.cross_propagator(md,edges[2],dg[2],X,Y)
        assert Bmark==MC.physical_heat(md,edges[2],X,Y)
        per={}
        for j in edges:
            xx=Bmark if j==2 else A
            raw=W.cross_close(3,1,xx,Z,j==3,j==1)
            mid=MC.physical_heat(md,edges[3],xx,Z) if j==3 else E.MK.cross_propagator(md,edges[3],dg[3],xx,Z)
            slow=S.scale(-1,edges[1].laplacian(1)(mid)) if j==1 else MC.physical_propagator(md,edges[1],dg[1],mid)
            assert raw==slow
            # The explicit (-S) insertion has a minus; the two remaining
            # article propagators each have a minus relative to legacy.
            ans=S.scale(-1,E.keep_external(md,raw,EXTERNAL))
            assert not set(ans)-{sig}
            sums[j]=S.add(sums[j],ans)
            per[str(j)]=E.show(md,ans)
        reports.append({'routes':cs,'each_mark_numerator':per})
        print('routes',len(reports),{j:len(sums[j]) for j in edges},flush=True)
    moments=E.Integrator([[0]*4,list(B),[b+c for b,c in zip(B,C)]])
    fin={};div={};raw={}
    for j in edges:
        val=sums[j].get(sig,E.Exact.const(0))
        raw[str(j)]=val.sym()
        fin[str(j)]=moments.cut_fin(val,j)
        div[str(j)]=moments.cut_div(val,j)
        print(j,'finite',fin[str(j)],'power',div[str(j)],flush=True)
    result={'fields':labels,'numerators':raw,'finite':fin,'power':div,'routes':reports,
            'sum_finite':sp.expand(sum(fin.values())),'sum_power':sp.expand(sum(div.values()))}
    E.dump(E.OUT/(('physical_bulk_g3_rigid_packet_defect' if rigid else 'physical_bulk_g3_ghost_gaugino_defect')+('_reverse' if reverse else '')+'.json'),result)
    print('marked bulk sum',result['sum_finite'],result['sum_power'])

if __name__=='__main__':
    run()
