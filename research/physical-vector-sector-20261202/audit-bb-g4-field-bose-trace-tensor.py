#!/usr/bin/env python3
"""Determine and verify the unique local quartic field tensor after color contraction."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from hashlib import sha256
from pathlib import Path
import json

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
TR=SourceFileLoader("local_trace",str(H/"bmhv-one-cycle-quartic-traces.py")).load_module()
C=SourceFileLoader("local_color",str(H/"audit-bb-higher-ordinary-color.py")).load_module()
X=(S.symbols("Lb0_0 Lb0_1"),*(S.symbols(f"Vp{i}_0 Vp{i}_1") for i in (1,2,3)))
Ts=S.symbols("trace_opposite_1:4")

def bracket(i,j):
    return X[i][0]*X[j][1]-X[i][1]*X[j][0]

def verify_symmetry():
    pair=[bracket(0,1)*bracket(2,3),bracket(0,2)*bracket(3,1),bracket(0,3)*bracket(1,2)]
    assert S.expand(sum(pair))==0
    form=S.expand(sum(Ts[j]*(pair[(j+1)%3]-pair[(j+2)%3]) for j in range(3)))
    c=S.symbols("c:6")
    generic=sum(Ts[i]*c[2*i+j]*pair[j] for i in range(3) for j in range(2))
    eq=[]
    for perm in permutations((1,2,3)):
        rename={X[i][a]:X[j][a] for i,j in zip((1,2,3),perm) for a in (0,1)}
        rename.update({Ts[i-1]:Ts[j-1] for i,j in zip((1,2,3),perm)})
        assert S.expand(form.xreplace(rename)-form)==0
        eq+=S.Poly(generic.xreplace(rename)-generic,*sum(X,()),*Ts).coeffs()
    rank=S.linear_eq_to_matrix(eq,c)[0].rank()
    assert rank==5
    return form,rank

@lru_cache(None)
def reduce_key(key):
    f,d=json.loads(key.replace('"B"','"A"'))
    fs,ds=tuple(map(tuple,f)),tuple(map(tuple,d))
    graph=fs,ds
    C.incidences(graph,4)
    coeffs=TR.coeffs(graph)[1]
    labels={x:i for i,x in enumerate(C.SYMBOLS)}
    cubic=np.array([C.structure(*(i+1 for i in xyz)) for xyz in product(range(3),repeat=3)]).reshape((3,)*3)
    args=[]
    for conn,r in [(x,cubic) for x in fs]+[(x,np.eye(3,dtype=int)) for x in ds]:
        args.extend([r,[labels.setdefault(x,len(labels)) for x in conn]])
    actual=np.einsum(*args,[0,1,2,3],optimize=True)
    for a,b,c,d in product(range(3),repeat=4):
        t0=int(a==b and c==d)+int(a==d and b==c)
        t1=int(a==b and c==d)+int(a==c and b==d)
        t2=int(a==c and b==d)+int(a==d and b==c)
        assert actual[a,b,c,d]==sum(x*y for x,y in zip(coeffs,(t0,t1,t2))),(graph,coeffs)
    return coeffs

def direct(mark):
    text=mark.read_bytes()
    obj=json.loads(text)
    canonical=sha256(json.dumps(obj,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    assert canonical=="6cf9c2869e7834ad866b7ffe524bcea2e516d10606b9a37652dd46658e237c0c"
    assert set(obj)=={"g4_LVVV","g4_LVVV_D0"} and not obj["g4_LVVV_D0"]
    amplitudes=[S.S.Zero]*3
    marked_families=defaultdict(lambda:[S.S.Zero]*3)
    for name,entries in obj["g4_LVVV"].items():
        for key,v in entries.items():
            assert S.sympify(v["pole"])==0
            finite=S.sympify(v["fin"])
            abc=reduce_key(key)
            # CDEG, CDGE, CEDG -> opposite slots (2,3,1); physical bb is -1/4.
            for j,a in zip((1,2,0),abc):
                amplitudes[j]-=a*finite/4
                marked_families[name.split(" :: ")[0]][j]-=a*finite/4
    return sum(t*S.expand(x) for t,x in zip(Ts,amplitudes)),canonical,marked_families

def cartesian_comparison(form,frac):
    ref=json.loads((H/"out/rank-four-separated/marked-traces.json").read_text())
    pol=ref["vector_polarizations"]
    vals=dict(zip(X[0],pol[0][2:]))
    for j in (1,2,3): vals.update(zip(X[j],map(C.L.num,(C.L.A4@pol[j])[:2])))
    tested=[]
    for rec in ref["marked_projections"]:
        colors=tuple(rec["colors"])
        traces=[C.trace(colors,w) for w in C.WORDS[4]]
        check=S.expand(frac*form.xreplace(vals|dict(zip(Ts,(traces[2],traces[0],traces[1])))))
        assert check==S.sympify(rec["literal_bb"])
        tested.append(str(check))
    return tested


def main():
    form,rank=verify_symmetry()
    mark=H/"out/bb-g4-independent-hat.json"
    amp,checksum,groups=direct(mark)
    frac=S.cancel(amp/form)
    assert frac==-S.Rational(3,8) and S.expand(amp-frac*form)==0
    by_topology=defaultdict(lambda:S.S.Zero)
    for key,vec in groups.items():
        by_topology[len(key.split("|"))+1]+=sum(t*v for t,v in zip(Ts,vec))
    coefficients={}
    for n,data in sorted(by_topology.items()):
        value=S.cancel(S.expand(data)/form)
        assert value.is_Rational
        coefficients[n]=value
    assert sum(coefficients.values())==frac
    out={"Bose_constraint_rank":rank,"Bose_invariant_dimension":6-rank,
         "canonical_marked_input_sha256":checksum,
         "unique_universal_color_Lorentz_tensor":str(form),"literal_over_invariant":str(frac),
         "ordered_vertex_groups_checked":len(groups),"one_cycle_color_keys_checked":reduce_key.cache_info().currsize,
         "SU2_exterior_tuples_contracted_per_color_key":81,
         "cartesian_probe_color_values":cartesian_comparison(form,frac),
         "literal_over_invariant_by_cycle_length":{k:str(v) for k,v in coefficients.items()}}
    print(json.dumps(out,indent=2))
    (H/"out/bb-g4-field-bose-trace-tensor.json").write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":main()
