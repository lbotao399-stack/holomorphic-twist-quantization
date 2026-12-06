#!/usr/bin/env python3
"""Actual ordinary g4 lower-source finite terms at the established rank-three probe."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations,product
from math import prod
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
A=SourceFileLoader("lower_cut_verified",str(d/"check-bb-g4-full-transfer-lower-sewings.py")).load_module()
E=SourceFileLoader("bulk_dfs",str(d/"check-bb-g4-ordinary-bulk-endpoints.py")).load_module()
H=SourceFileLoader("legacy_taylor",str(d/"check-bb-g3-ordinary-upper-hats.py")).load_module()
K,B,L,M,F=A.K,E.B,E.L,E.M,E.F
P,V,C=A.P,A.V,A.C
Z=S.Integer(0)

def quadratic(i,j):
    # Physical phases are unchanged from the already checked box sewings.
    if C[i]==C[j]:return
    d0=next(k for k in (1,2,3) if k not in (C[i],C[j]))
    color=K.C.structure
    if i==0:
        k,l=[x for x in range(4) if x not in (i,j)]
        mom=np.array((P[0]+P[j],P[k],P[l]))
        factor=color(d0,C[k],C[l])*color(d0,C[j],C[0])
        ec=np.einsum("m,mab->ab",V[j],np.array([M.C4@g for g in M.GAM]))@V[0]
        for fam,a in (("source-minus",1),("bulk-plus",0),("bulk-minus",1)):
            phase=factor*L.num(ec[a])
            if phase:yield fam,mom,(np.zeros(4),V[k],V[l]),phase
    else:
        k=next(x for x in (1,2,3) if x not in (i,j))
        mom=np.array((P[0],P[i]+P[j],P[k]))
        factor=color(C[0],d0,C[k])*color(d0,C[i],C[j])
        vg=np.zeros(4,complex)
        for a in (0,1):
            vg[a]=-2*V[i]@K.A.U.jrigid(a).terms[0].tensor@V[j]
        ve=A.X.vector_gradient((-P[i]-P[j],P[i],P[j]),(V[i],V[j]))
        yield "gluino-pair",mom,(V[0],vg,V[k]),S.Integer(factor)
        yield "vector-antifield",mom,(V[0],np.array(ve,complex),V[k]),S.Integer(factor)

def quartic_gradient():
    # Signed Yang--Mills tree derivative. The second exterior source
    # slot is odd, so its graded variation cancels the Euler minus.
    src=E.C.W.g4
    term=next(t for t in src.terms if not any(s.hat for s in t.slots))
    amp=[]
    for e in np.eye(4,dtype=int):
        pol=(e,*V[1:])
        cs=(C[0],*C[1:])
        out=0j
        for perm in permutations(range(4)):
            cols=[cs[j] for j in perm]
            w=sum(K.C.structure(a,cols[0],cols[1])*K.C.structure(a,cols[2],cols[3])
                  for a in (1,2,3))
            if not w:continue
            x=term.tensor
            for j in perm:x=np.tensordot(x,pol[j],axes=(0,0))
            out+=w*x
        amp.append(L.num(out))
    return tuple(amp)

class Local(E.Bulk):
    def __init__(self,mom,pol,ext):
        super().__init__(mom,pol,ext,0,False)
        self.E=H.TaylorAtPoint(mom) if len(mom)==3 else B.Engine(len(mom),0)
        self.pole=self.hatfin=0j
    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        if key not in self.colors:self.colors[key]=E.C.weights(key,self.n)[0]
        w=self.colors[key]
        if not w:return
        project=self.projected(terms,assign)
        ee=[("X" if f=="V" else "Xd" if f=="Vd" else f,j,c) for f,j,c in ext]
        x=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,project,legs,lines,assign,ee,x)
        for _,vals in x.get(key,{}).items():
            self.pole+=w*self.projected_value(vals.get(0,0),ext)
            self.hatfin-=2*w*self.projected_value(vals.get(1,0),ext)
        self.sites+=1

def item(family,mom,pol,phase):
    n=len(mom)
    raw=defaultdict(lambda:defaultdict(lambda:Z))
    poles=hats=Z
    counts=[0,0,0]
    for name,src,seq,ext in E.C.census(n):
        if name!=family:continue
        b=E.Bulk(mom,np.array(pol,complex),ext,0,False)
        b.run(E.T.select(src),tuple(map(E.T.select,seq)),ext,order=n)
        for r,row in b.rows.items():
            for k,z in row.items():raw[r][k]+=phase*L.num(z)
        h=Local(mom,np.array(pol,complex),ext)
        h.run(src,seq,ext,order=n)
        poles+=phase*L.num(h.pole)
        hats+=phase*L.num(h.hatfin)
        counts[0]+=b.sites; counts[1]+=h.sites; counts[2]+=b.check
    out=[]
    for r,row in sorted(raw.items()):
        terms=[(k,str(z)) for k,z in sorted(row.items()) if z]
        if terms:out.append((r,terms))
    return out,{"local_pole":str(S.expand(poles)),"hat_finite":str(S.expand(hats)),
                "barred_wick_assignments":counts[0],"local_wick_assignments":counts[1],
                "barred_full_tensor_replays":counts[2],"routed_numerators":len(out),"tree_color_phase":str(phase)}

def lists():
    seq={}
    for i,j in combinations(range(4),2):
        seq[f"{i}{j}"]=list(quadratic(i,j))
    g=quartic_gradient()
    seq["123"]=[("vector-antifield",np.array((P[0],sum(P[1:]))),(V[0],np.array(g,complex)),S.Integer(1))]
    return seq,g

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=("raw","integrate"),required=True)
    p.add_argument("--pair",choices=("01","02","03","12","13","23","123"))
    args=p.parse_args()
    seq,g=lists()
    for label,items in seq.items():
        if args.pair and args.pair!=label:continue
        prefix=d/"out"/f"bb-g4-lower-finite-{label}"
        if args.stage=="raw":
            result={}
            for f,mom,pol,phase in items:
                rows,meta=item(f,mom,pol,phase)
                result[f]={"raw":rows,"checks":meta}
                print(label,f,meta,flush=True)
            if label=="123":print("Quartic vector variation",list(map(str,g)),flush=True)
            prefix.with_suffix(".raw.json").write_text(json.dumps(result,indent=1)+"\n")
        else:
            raw=json.loads(prefix.with_suffix(".raw.json").read_text())
            stats={}
            for fam,rows in raw.items():
                total=[Z,Z]
                for r,poly in rows["raw"]:
                    x=F.reduce(tuple(map(tuple,r)),[(tuple(k),S.expand(S.sympify(v))) for k,v in poly])
                    for j in range(2):total[j]+=x[j]
                pole,fin=map(S.expand,total)
                assert pole==S.sympify(rows["checks"]["local_pole"]),(label,fam,pole,rows["checks"])
                assert S.expand(fin.coeff(F.LOG)-pole)==0,(label,fam)
                stats[fam]={"pole":str(pole),"barred_finite":str(fin)}|rows["checks"]
                print("Integrated",label,fam,"pole",pole,"hat",rows["checks"]["hat_finite"],flush=True)
            prefix.with_suffix(".json").write_text(json.dumps(stats,indent=1)+"\n")
if __name__=="__main__":main()
