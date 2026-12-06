#!/usr/bin/env python3
"""Independent matrix-chain contraction for no-spectator ordinary source rings."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
import argparse,json
import numpy as np
d=Path(__file__).resolve().parent
U=SourceFileLoader("remaining_upper",str(d/"check-bb-g4-ordinary-remaining-upper.py")).load_module()
O,C,T,M=U.O,U.C,U.T,U.M
Z,E=O.Z,O.E
C3=tuple(range(1,4))
I=np.eye(3,dtype=complex)
QUART=next(x for x in C.W.g4.terms if not any(s.hat for s in x.slots)).tensor

@lru_cache(None)
def cubic_color(c):
    return np.array([[C.structure(a,b,c) for b in C3] for a in C3],dtype=complex)

def quartic(pol,cs):
    # Each term is lifted from the actual color and Lorentz four-vector
    # action vertex, keeping all 4! physical attachments, with no extra 1/2.
    m=np.zeros((12,12),complex)
    for perm in permutations(range(4)):
        tensor=QUART.transpose(perm)
        k=np.einsum("ijab,a,b->ij",tensor,pol[0],pol[1])
        if not np.any(k):continue
        color=np.zeros((3,3),complex)
        for a,b in product(C3,repeat=2):
            values=(a,b,*cs)
            # Tensor transpose maps output slots to original slots.
            inv=np.argsort(perm)
            v=[values[j] for j in inv]
            color[a-1,b-1]=sum(C.structure(x,v[0],v[1])*C.structure(x,v[2],v[3]) for x in C3)
        m+=np.kron(color,k)
    return {Z:m}

def blocks(n):
    seen=set()
    for p in permutations(range(n)):
        single=tuple((j,) for j in p)
        seen.add(single)
        for j in range(n-1):
            seen.add(single[:j]+(tuple(sorted(p[j:j+2])),)+single[j+2:])
    return sorted(seen)

def raw(name,mom,pol,probe):
    pol,sg=U.sewn(name,mom,pol)
    colors=C.PROBES[len(mom)][probe]
    src=M.f_part()[0].tensor
    key=0 if name=="bulk-plus" else 1
    rigid=C.A.U.jrigid(key).terms[0].tensor
    result=T.empty()
    n=0
    for seq in blocks(len(mom)):
        if name!="vector" and (0,) not in seq:continue
        chain={E[j]:-np.kron(I,src[:,j].reshape(1,4)) for j in range(4)}
        p=np.zeros(4,dtype=int)
        r=[Z]
        for block in seq:
            j=block[0]
            if len(block)==2:
                spl=quartic(tuple(pol[k] for k in block),tuple(colors[k] for k in block))
                p+=mom[block[0]]+mom[block[1]]
            elif j==0 and name!="vector":
                spl={Z:np.kron(cubic_color(colors[j]),rigid-rigid.T)}
                p+=mom[j]
            else:
                spl={k:np.kron(cubic_color(colors[j]),v) for k,v in O.vertex(p,mom[j],pol[j]).items()}
                p+=mom[j]
            chain=O.matprod(chain,spl)
            r.append(tuple(map(int,p)))
        right={E[j]:np.kron(I,src[:,j].reshape(4,1)) for j in range(4)}
        right[Z]=np.kron(I,(src@p).reshape(4,1))
        whole=O.matprod(chain,right)
        dat={k:sg*np.trace(v) for k,v in whole.items() if np.trace(v)!=0}
        if dat:
            n+=1
            rr=tuple(sorted(r))
            for k,z in dat.items():result[rr][k]+=z
    return result,n

def calibrate():
    mom=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0)))
    pol=np.array(((0,0,1,0),(1,0,0,1),(0,1,1,-1)))
    for name in ("vector","bulk-plus","bulk-minus"):
        a,n=raw(name,mom,pol,0)
        b,rc=U.raw_for(name,mom,pol,0,shortcut=False,interior=True)
        aa,bb=U.G.exact_raw(a),U.G.exact_raw(b)
        if aa!=bb:
            u,v=map(lambda x:{r:dict(p) for r,p in x},(aa,bb))
            for r in u.keys()|v.keys():
                if u.get(r)!=v.get(r):
                    k=next(x for x in u.get(r,{}).keys()|v.get(r,{}).keys()
                           if u.get(r,{}).get(x)!=v.get(r,{}).get(x))
                    raise AssertionError((name,r,k,u.get(r,{}).get(k),v.get(r,{}).get(k)))
        print("Exact full Wick g3 chain check",name,n,sum(len(row) for _,row in aa),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--calibrate",action="store_true")
    a=p.parse_args()
    if a.calibrate:calibrate()
    for name in ("vector","bulk-plus"):
        s,n=raw(name,T.MOM,T.POL,0)
        data=U.G.exact_raw(s)
        (d/"out"/f"bb-g4-upper-{name}-0-chain.raw.json").write_text(json.dumps(data,indent=1)+"\n")
        print("Matrix chain",name,n,"routes",len(data),"coefficients",sum(len(v) for _,v in data),flush=True)
if __name__=="__main__":main()
