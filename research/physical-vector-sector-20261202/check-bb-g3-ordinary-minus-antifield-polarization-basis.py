#!/usr/bin/env python3
"""Reconstruct the ordinary g3 minus-antifield spin and vector matrix at rank-three probes."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
def load(name):return SourceFileLoader(name,str(H/(name+".py"))).load_module()
B=load("check-bb-g3-ordinary-minus-antifield-bulk")
U=B.U
geometry=(U.geometry(1)[0],((1,0,2,1),(0,1,-1,3),(2,-2,0,1)))
spin_indices=(2,3)
def independent_moment_scales(pt):
    edges=[sum(pt[j][mu]*bits[j] for j in range(3)) for bits in list(product((0,1),repeat=3))[1:] for mu in range(4)]
    scales=[sum(x*x for x in edges[k:k+4]) for k in range(0,len(edges),4)]
    assert all(scales) and len(set(scales))==7
    assert S.Matrix(pt).rank()==3
    return scales

@lru_cache(None)
def bulk(p0,q0,r0,spin,mu):
    p,q,r=map(np.array,(p0,q0,r0))
    v,l=np.eye(4,dtype=int)[mu],np.eye(4,dtype=int)[spin]
    s0v=U.M.QV_bar_spinor()@l
    tree=B.B.tree_insert(U.s_minus("D"),(p,q,r),(s0v,1,v),("V","D","V"))
    common=B.B.K.LOG-S.log(int(p@p))
    out={"quadratic_rigid":(2*tree,2*tree*(2+common),0)}
    for which,rows in B.B.ordinary(np.array((-p-r,p,r)),(l,v)).items():
        phase=(-2 if which=="Euler" else 2)*U.L.num(U.M.KS)
        for name,row in rows.items():
            out[which+"_"+name]=tuple(S.expand(phase*t) for t in row)
    return out|B.other_spectator(p,q,r,l,v)

def row(job):
    k,spin,mu=job
    pt=geometry[k]
    scales=independent_moment_scales(pt)
    vv=tuple(int(j==mu) for j in range(4))
    U.geometry=lambda _unused:(pt,vv)
    m={}
    for section,packet,order in (("upper",U.cases,3),("lower",U.lower,2)):
        for name,ext,p,pol,af,sign in packet(spin):
            tally,_=U.all_amplitudes(ext,p,pol,af,order,sign)
            m[section+"/"+name]=tally
    m.update({f"bulk/{key}":vals for key,vals in bulk(*pt,spin,mu).items()})
    raw=[S.expand(sum(z[j] for z in m.values())) for j in range(3)]
    logs=sorted(set().union(*(S.sympify(z[1]).atoms(S.log) for z in m.values())),key=str)
    tags={x:S.Symbol("independent_log_"+str(i)) for i,x in enumerate(logs)}
    separated=S.expand(sum(S.sympify(z[1]).xreplace(tags) for z in m.values()))
    assert separated==raw[1] and not separated.free_symbols,(job,separated,raw)
    masters=set().union(*(S.sympify(z[1]).xreplace(tags).free_symbols for z in m.values()))
    mark=json.loads((H/"out/bb-g3-marked-minus-antifield-tensor.json").read_text())
    tensor=S.Matrix(4,4,list(map(S.sympify,mark["exterior_gluino_rows_vector_columns"])))
    physical=tensor[spin,mu]
    delta=S.expand(sum(raw[1:])-4*physical)
    assert raw[0]==delta==0,(job,raw,physical,delta)
    return {"geometry":k,"momenta":pt,"nonzero_subset_squared_norms":scales,"gluino_spin":spin,"vector_unit_component":mu,
            "ordinary":list(map(str,raw)),"literal_finite":str(physical),"difference":str(delta),
            "full_groups":{a:list(map(str,z)) for a,z in sorted(m.items())},
            "cancelled_terms":sorted(map(str,masters-set(tags.values())))+list(map(str,logs))}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--geometry",type=int,choices=(0,1),action="append")
    ap.add_argument("--parallel",type=int,default=4)
    ap.add_argument("--undotted",action="store_true",help="Evaluate both undotted gluino sectors instead")
    args=ap.parse_args()
    selected=sorted(set(args.geometry if args.geometry is not None else (0,1)))
    for k in selected:independent_moment_scales(geometry[k])
    selected_spins=(0,1) if args.undotted else spin_indices
    out=[]
    with ProcessPoolExecutor(args.parallel) as pool:
        pending={pool.submit(row,j):j for j in product(selected,selected_spins,range(4))}
        for future in as_completed(pending):
            print("completed",pending[future],flush=True)
            result=future.result()
            out.append(result)
            print("exact match",result["geometry"],result["gluino_spin"],result["vector_unit_component"],
                  result["ordinary"],result["literal_finite"],flush=True)
    out.sort(key=lambda x:(x["geometry"],x["gluino_spin"],x["vector_unit_component"]))
    suffix="-undotted" if args.undotted else ""
    (H/f"out/bb-g3-ordinary-minus-antifield-polarization-basis{suffix}.json").write_text(json.dumps({"rows":out},indent=2)+"\n")
if __name__=="__main__":main()
