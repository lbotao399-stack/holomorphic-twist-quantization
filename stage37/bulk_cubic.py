"""Attach the quadratic bulk amplitudes to a classical cubic vertex.

All momenta are incoming. At a tree edge the two ends carry opposite
momenta and transposed matrix units. The free and cubic BV variations
can be compared field by field before extracting a cubic primitive.
"""
from collections import defaultdict
from functools import lru_cache
import json,sys
from pathlib import Path
import sympy as s
from marked_bulk import cp,modes,sm
import bulk_family as fam

def graft(poly,points,swap=False,heat=0,kernel='K'):
    legs=list(points);out=defaultdict(int)
    for idx,leg in enumerate(legs):
        col={l:(j,(j+1)%3) for j,l in enumerate(legs)}
        md=modes({},points|{'h':points[leg]},col|{'h':col[leg]})
        i,j=legs[(idx+1)%3],legs[(idx+2)%3]
        cubic=md.vertex([i,j,'h']);edge=md.edge('h')
        k=tuple(cp.ring.BASE[4:8])
        substitution=dict(zip(k,[-v for v in points[leg]] if swap else points[leg]))
        repl={'p1':'-h','p2':leg} if swap else {'p1':leg,'p2':'-h'}
        heat_weight=(-sum(v*v for v in points[leg]))**heat/s.factorial(heat)
        for labels,coeff in poly:
            value=s.sympify(coeff).subs(substitution,simultaneous=True)*heat_weight
            if not value:continue
            mapped=[]
            for field in labels:
                name,old=field[:-1].split('(')
                mapped.append(f'{name}({repl[old]})')
            mon,sign=fam.names_to_mono(md,mapped)
            state={mon:cp.Exact.const(1)}
            if kernel=='K':
                ans=cp.MC.physical_heat(md,edge,cubic,state)
            else:
                keys=sm.ML.install(1,sm.T,'tree_cubic_')
                r=sm.ML.derivation(md,keys[1],'h',1)
                ans=sm.ML.op_P(md,edge,r)(md.S.mul(cubic,state))
            for m,cf in ans.items():out[m]+=sign*value*cf.sym()
    return fam.clean(out)

def main(work):
    base=work/'ordinary-bulk'
    q=json.load((work/'ordinary-symbolic/identity_2_1.json').open())
    marked=[json.load(p.open()) for p in sorted((work/'bulk-sparse').glob('bulk_3_1_*.json'))]
    ordrows=[json.load(p.open()) for p in sorted(base.glob('ordinary_3_1_*.json'))]
    points={p:tuple(v) for p,v in marked[0]['momenta'].items()}
    md,D,B,F,M,K,dt,diff=fam.analyze(points,ordrows,marked)
    # Positive external modes have the same indices before the extra h mode.
    def probe(vals):
        return [[md.describe(m),str(s.factor(v))] for m,v in sorted(vals.items())]
    out={}
    for name,key,lhs in [('ordinary','ordinary',M(D)),('marked','marked',diff(M(B),dt(D)))]:
        r=graft(q[key],points)
        rev=graft(q[key],points,True)
        print(name,'tree',len(r),'reversed equality',len(diff(r,rev)),flush=True)
        out[name]={}
        for sg in (1,-1,s.Rational(1,2),2):
            summ=diff(lhs,r,sg)
            out[name][str(sg)]=probe(summ)
            print(name,'coefficient',sg,'residuals',len(summ),probe(summ)[:1],flush=True)
    (base/'cubic_trees.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

if __name__=='__main__':main(Path(sys.argv[1]))
