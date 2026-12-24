"""Exact two-loop vacuum Gaussian of the constant-momentum curvature-pair channel.

The output retains the two-loop determinant. Every paired loop index is contracted
with the inverse quadratic form extracted from the actual momentum routing.
"""
from pathlib import Path
import argparse,json
from itertools import combinations,product
from functools import lru_cache
import sympy as s
import marked_fan as fan
import two_letter as tl
from wick import Wick
def main(dest,indices,seg):
    gr,ml,sm=fan.GR,fan.ML,fan.SM
    keys=ml.install(seg,sm.T,'twosite_poly_')
    q=tuple(sm.ring.BASE[:8]); zero=(0,)*4
    ds=list(tl.diagrams())
    dest.mkdir(exist_ok=True,parents=True)
    for idx in indices:
        file=dest/f"gauss_{seg}_{idx:02d}.json"
        if file.is_file():continue
        G,emb=ds[idx];es=[(u[0],v[0]) for u,v in G['matching']]
        pair=next(c for c in combinations(range(len(es)),2) if tl.TP.connected(['O']+G['inter'],[e for j,e in enumerate(es) if j not in c]))
        pres={pair[0]:q[:4],pair[1]:q[4:]}
        g=gr.Graph(G,emb,pres,zero,zero,keys=())
        md=g.md; labs=g.labels; op,_=g.operator(('b','b'),dots=('',''))
        _,mom,_=gr.route(G,pres,zero,zero)
        route=s.Matrix([[s.expand(mom[e][0]).coeff(v) for v in (q[0],q[4])] for e in labs])
        times=s.symbols('u0:'+str(len(labs)))
        T=route.T*s.diag(*times)*route;U=T.det()
        av,bv,cv=s.symbols('A B C')
        mat=((av,bv),(bv,cv))
        @lru_cache(None)
        def pairings(powers):
            ids=tuple(i for i,n in enumerate(powers) for _ in range(n))
            if not ids:return s.S.One
            i=ids[0];v=0
            for j in set(ids[1:]):
                if i%4!=j%4:continue
                tail=list(powers);tail[i]-=1;tail[j]-=1
                v+=ids[1:].count(j)*mat[i//4][j//4]*pairings(tuple(tail))
            return v
        kernels={}
        for e in labs:
            ed=g.E[e]
            d,r,m=[ml.derivation(md,k,e,p) for k,p in zip(keys,(1,1,0))]
            kernels[e]={'P':ml.op_P(md,ed,d),'R':ml.op_P(md,ed,r),'M':ml.op_Pprime(md,ed,m),'K':ml.op_cut(md,ed)}
        wick=Wick(md,kernels,gr.Exact,gr.MC.NP)
        slots={md.idx['p1'],md.idx['p2']}
        steps=[([(mon,cf.sym()) for mon,cf in g.V[v].items() if all(j%gr.MC.NP==gr.QP.LETTER_REP['b'] for j in mon if j//gr.MC.NP in slots)],g.after[v]) for v in g.order]
        seq=sm.application_order(g); out={}
        for c,m in product(labs,repeat=2):
            choice={e:'P' for e in labs}
            if c==m:sgn=-1;choice[c]='R'
            else:sgn=(-1)**(seq.index(m)<seq.index(c));choice[c]='K';choice[m]='M'
            raw=s.expand(g.sign*sgn*sum(wick.evaluate(op,steps,choice).values()))
            n=len(es)-4
            moment=s.factor(sum(cf*pairings(p) for p,cf in s.Poly(raw,*q).terms() if sum(p)==2*n))
            out[c+'/'+('R' if c==m else m)]=[str(raw),str(moment)]
        file.write_text(json.dumps(dict(graph=idx,chords=pair,segment=seg,route=route.tolist(),U=str(U),
             covariances=[str(T[1,1]/(2*U)),str(-T[0,1]/(2*U)),str(T[0,0]/(2*U))],
             entries=out),default=str,separators=(',',':'))+'\n')
        print(idx,sum(r!='0' for r,_ in out.values()),sum(m!='0' for _,m in out.values()),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('dest',type=Path);p.add_argument('--indices',nargs='+',type=int,default=range(20));p.add_argument('--seg',type=int,default=1)
    a=p.parse_args();main(a.dest,a.indices,a.seg)
