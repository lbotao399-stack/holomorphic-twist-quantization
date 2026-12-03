"""Direct sigma-family graphs on the curvature pair and its cubic classical variation."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse,gzip,json,sys

import sympy as sp
import polynomial_wick as w
from marked_bulk import sm,oi,integrate
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage34/gauge_family'))
import op_sigma as op
import s0ct_sigma as so
import sigma_engine as se

def line_matrices():
    for kind,block in se.DATA.items():
        a=se.SF.data(kind,check=False)
        G=a['Gs'];dG=G.diff(se.SIG);X=a['Delta']
        mark=G*dG
        zero=lambda mat:all(sp.expand(v)==0 for v in mat)
        M=a['M0'];sq=se.SF.Q2
        assert zero(M*mark-mark*M-sq*dG)
        assert zero(dG*G+mark)
        # Two insertions on an ordinary, cut, boundary or marked line.
        for mid in (G,sp.eye(G.rows),dG,mark):
            for k in range(3):
                assert zero(se._prune((G*X)**k*mid*(X*G)**(2-k),a['names']))
        block['sigma_dot']=se._prune(dG,a['names'])
        block['sigma_mark']=se._prune(mark,a['names'])

def compute(which):
    line_matrices()
    raw=defaultdict(lambda:defaultdict(lambda:w.zero))
    edges_key={}
    @lru_cache(None)
    def kernels(md,edges):
        out={}
        for lab in edges:
            e=se.ES(md,lab)
            d,r,m=[md.S.derivation(md.lifted(se.DATA,z,[lab,'-'+lab])[0],p)
                   for z,p in [('Gs',1),('sigma_dot',1),('sigma_mark',0)]]
            out[lab]={'P':sm.ML.op_P(md,e,d),'R':sm.ML.op_P(md,e,r),
                      'M':sm.ML.op_Pprime(md,e,m),'K':sm.ML.op_cut(md,e)}
        return w.PolynomialWick(md,out,se.Exact,se.NP)
    def visit(md,kind,ins,vertices,lines,weight):
        graph=kind,tuple(sorted(ins));edges=tuple(lines);n=len(edges)
        edges_key[graph]=tuple(tuple(v) for v in se.shifts_of(md,edges))
        wk=kernels(md,edges)
        steps=[([(mon,w.from_exact(x)) for mon,x in vert.items()],(e,)) for vert,e in zip(vertices[1:],edges)]
        steps.append(([((),w.one)],(edges[-1],)))
        for c in range(n):
            for m in range(n):
                # -chain multiplies the operator graph, -R or the odd edge-order sign multiplies the mark.
                choices=dict.fromkeys(edges,'P');sign=(-1)**(m<c)
                if m==c:choices[edges[c]]='R';sign=-1
                else:choices[edges[c]]='K';choices[edges[m]]='M'
                key=graph+(c,m)
                block=raw[key]
                for mon,val in wk.evaluate(vertices[0],steps,choices).items():
                    block[tuple(md.describe(mon))]-=sign*w.from_exact(weight)*val
    if which=='O':op.run('b','','b','','matter',visit_graph=visit)
    else:so.run('b','','b','','matter',visit_graph=visit)
    data=[];total=defaultdict(int)
    for (kind,ins,c,m),block in sorted(raw.items()):
        shifts=edges_key[kind,ins];rr=[]
        for mon,val in sorted(block.items()):
            if not val:continue
            grouped=defaultdict(dict)
            for ex,cf in val.terms():grouped[ex[:4]][(0,)*4+ex[4:]]=cf
            vals=[sp.expand(sum(w.to_sym(w.ctx.from_dict(co))*integrate(q,shifts,c,m,pole)
                                for q,co in grouped.items())) for pole in (0,1)]
            if any(vals):rr.append([mon,str(w.to_sym(val)),*map(str,vals)])
            total[mon]+=vals[0]
        data.append([kind,ins,c,m,rr])
    output=dict(source=which,cuts=data,total=[[k,str(x)] for k,v in sorted(total.items()) if (x:=sp.expand(v))])
    with gzip.GzipFile(filename=str(HERE/'data'/('covariant_marked_'+which+'.json.gz')),mode='wb',mtime=0) as fp:
        fp.write(json.dumps(output,separators=(',',':')).encode())
    print(which,len(data),sum(bool(z[-1]) for z in data),len(output['total']),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',choices=['O','B']);compute(p.parse_args().source)
