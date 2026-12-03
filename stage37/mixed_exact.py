"""Exact colour network for the mixed-basis diagonal-gluon test."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

import sympy as s

HERE=Path(__file__).resolve().parent
ring_input=json.loads((HERE/"mixed_ring_input.json").read_text())
gens=[]
for i,j in ((0,1),(0,2),(1,2)):
    for v in (1,-s.I):
        M=s.zeros(3)
        M[i,j],M[j,i]=v/s.sqrt(2),s.conjugate(v)/s.sqrt(2)
        gens.append(M)
gens.extend([s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)])
F={(a,b,c):s.trace(gens[a]*(gens[b]*gens[c]-gens[c]*gens[b])).expand()
   for a,b,c in product(range(8),repeat=3)}
adj=[s.Matrix(8,8,lambda i,j:F[i,a,j]) for a in range(8)]
b1,c1,lb,ve=s.symbols("b1 c1 lbB2 VE1")

def calculate(antifundamental,rotated,transport_pairing=False):
    rho=[s.diag(a,t,-t.T) if antifundamental else s.diag(a,t) for a,t in zip(adj,gens)]
    n=rho[0].rows
    W=s.eye(n)
    if rotated:
        W[0,0]=W[8,8]=s.Rational(3,5)
        W[0,8]=W[8,0]=4*s.I/5
    rho=[(W*a*W.H).applyfunc(s.expand) for a in rho]
    def factor(rows,slots):
        return sorted([(dict(zip(slots,k)),v) for k,v in rows.items() if v and
                       all(k[i]==k[j] for i in range(len(k)) for j in range(i) if slots[i]==slots[j])],
                      key=lambda z:tuple(z[0].values()))
    sources={"F":{k:v for k,v in F.items() if v},
             "r":{(a,i,j):v for a,M in enumerate(rho) for (i,j),v in M.todok().items()},
             "eta":W[:,:8].todok()}
    @lru_cache(None)
    def network(ck,order):
        factors,deltas=ck
        slots=[]
        for f in factors:
            slots.append(("r",f[2:]) if f[0]=="r" else ("F",f))
        if order==2:
            # b1 -> i rho(E)_CX; on D=E the c1 -> -i F_XED term is zero.
            slots.append(("r",("E","output","C")))
        slots.append(("eta",("A","B")))
        fixed={"C" if order==3 else "output":9,"D":6,"E":6}
        if transport_pairing:
            # Split same-variance colour slots and evaluate the transformed
            # symmetric Majorana pairing on their two actual half-edges.
            for left,right in deltas:
                slots=[(typ,tuple(right if x==left else x for x in names)) for typ,names in slots]
            ends={}
            for i,(typ,names) in enumerate(slots):
                signs=({1:1,2:-1} if typ=='r' else {0:1} if typ=='eta' else {})
                for j,variance in signs.items():ends.setdefault(names[j],[]).append((i,j,variance))
            inv=(W*W.T).applyfunc(s.expand)
            sources['up_pair']=inv.todok();sources['down_pair']=inv.conjugate().todok()
            for label,ports in ends.items():
                if label in fixed:
                    # Selected scalar 9 is fixed by the rotation in the (0,8) plane.
                    assert len(ports)==1 and fixed[label]==9
                    continue
                assert len(ports)==2,(label,ports)
                (i,j,u),(k,l,v)=ports
                if u!=v:continue
                a,b=label+'a',label+'b'
                for row,col,new in ((i,j,a),(k,l,b)):
                    typ,names=slots[row];names=list(names);names[col]=new;slots[row]=(typ,tuple(names))
                slots.append(('down_pair' if u==1 else 'up_pair',(a,b)))
            deltas=()
        rows=[(fixed,s.Integer(1))]
        for typ,labels in sorted(slots,key=lambda z:-sum(l in fixed for l in z[1])):
            candidates=factor(sources[typ],labels)
            rows=[(a|b,v*w) for a,v in rows for b,w in candidates if
                  all(a.get(k,val)==val for k,val in b.items())]
        return s.expand(sum(v for a,v in rows if all(a.get(p,a.get(q))==a.get(q,a.get(p)) for p,q in deltas)))
    values={}
    for order in (2,3):
        graph=ring_input[str(order)]
        sub={}
        for label,colours in graph.items():
            v=sum(network((tuple(map(tuple,fs)),tuple(map(tuple,ds))),order)*s.expand(s.sympify(e)).coeff(lb).coeff(ve if order==3 else b1) for fs,ds,e in colours)
            sub[label]=s.simplify(v if order==3 else s.I*v)
        values[str(order)]={k:str(v) for k,v in sub.items()}
    T=[sum(map(s.sympify,values[str(k)].values())) for k in (2,3)]
    values["bracket"]=str(W[9,:8]*s.ones(8,1)) if any(W[9,:8]) else "0"
    assert values["bracket"]=="0"
    values["difference"]=str(s.simplify(T[1]-T[0]))
    return values
if __name__=="__main__":
    result={}
    for anti,rot in product((False,True),repeat=2):
        val=calculate(anti,rot)
        result[f"8+3{' + conjugate' if anti else ''}; {'rotated' if rot else 'block'}"]=val
        print(anti,rot,val["difference"],flush=True)
    for anti in (False,True):
        name=f"8+3{' + conjugate' if anti else ''}; transported pairing"
        values=calculate(anti,True,True)
        assert values==result[name.replace('transported pairing','block')]
        result[name]=values
        print(name,values['difference'],flush=True)
    (HERE/"mixed_exact.json").write_text(json.dumps(result,indent=2)+"\n")
