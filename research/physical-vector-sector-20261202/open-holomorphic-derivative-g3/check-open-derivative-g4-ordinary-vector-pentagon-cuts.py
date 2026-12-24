#!/usr/bin/env python3
"""Independent maximal box coefficients via one nonzero denominator at a time."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("vector_pentagon",str(H/"replay-open-derivative-g4-ordinary-vector-pentagons.py")).load_module()

def dist(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))

def box_key(rows):
    return "box_"+"_".join(map(str,min(tuple(dist(a,b) for a,b in combinations(p,2)) for p in permutations(rows))))

def conv(p,q):
    out=[S.S.Zero]*(len(p)+len(q)-1)
    for j,a in enumerate(p):
        for k,b in enumerate(q):out[j+k]+=a*b
    return out

def line_poly(num,v,w):
    # N(v + w*D) through the highest needed total degree.
    basis=[[[S.Integer(comb(n,k))*x**(n-k)*y**k for k in range(n+1)] for n in range(8)]
           for x,y in zip(v,w)]
    out=[S.S.Zero]*8
    for k,c in num:
        p=[S.S.One]
        for i,n in enumerate(k):
            if n:p=conv(p,basis[i][n])
        for j,a in enumerate(p):
            if a:out[j]+=c*a
    return list(map(S.expand,out))

def cut_moments(routes,i):
    kept=[j for j in range(5) if j!=i]
    r0=S.Matrix(routes[kept[0]])
    U=S.Matrix.hstack(*(S.Matrix(routes[j])-r0 for j in kept[1:]))
    g=(U.T*U).inv()
    q=U*g*S.Matrix([-U[:,j].dot(U[:,j])/2 for j in range(3)])
    d=S.Matrix(routes[i])-r0
    a=2*q.dot(d)+d.dot(d)
    r=-4*q.dot(q)*(d.dot(d)-(U.T*d).dot(g*U.T*d))
    return [sum(S.Integer(comb(n,j))*a**(n-j)*r**(j//2) for j in range(0,n+1,2)) for n in range(7)]

def direct(raw):
    data=defaultdict(lambda:S.S.Zero)
    receipts=[]
    for rows,num in raw.items():
        assert rows[0]==(0,0,0,0)
        A=S.Matrix(rows[1:])
        inv=A.inv()/2
        v=-inv*S.Matrix([dist(r,rows[0]) for r in rows[1:]])
        beta=S.Matrix(5,5,lambda a,b:dist(rows[a],rows[b])).inv()*S.ones(5,1)
        affine=[-inv*S.ones(4,1)]+[inv[:,i] for i in range(4)]
        per=[]
        for i,w in enumerate(affine):
            p=line_poly(num,v,w)
            bare=p[0]*beta[i]
            born=sum(a*m for a,m in zip(p[1:],cut_moments(rows,i)))
            key=box_key(rows[:i]+rows[i+1:])
            data[key]+=bare+born
            per.append([i,key,str(S.expand(bare)),str(S.expand(born))])
        receipts.append([rows,per])
    return {k:str(S.expand(v)) for k,v in sorted(data.items()) if S.expand(v)},receipts

def main():
    a=argparse.ArgumentParser()
    a.add_argument("prior",type=Path)
    a.add_argument("dest",type=Path)
    b=a.parse_args()
    full=R.matrix_chain(4)
    boxes,rows=direct(full)
    reference=json.loads(b.prior.read_text())["box_coefficients"]
    assert boxes==reference,{k:(boxes.get(k),reference.get(k)) for k in boxes.keys()|reference.keys() if boxes.get(k)!=reference.get(k)}
    b.dest.write_text(json.dumps(dict(boxes=boxes,routes=rows),indent=2)+"\n")
    print(len(rows),"pentagon orientations,",len(boxes),"nonzero box master coefficients exactly match full reduction.")

if __name__=="__main__":
    main()
