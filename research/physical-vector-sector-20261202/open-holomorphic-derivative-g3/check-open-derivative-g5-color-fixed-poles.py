#!/usr/bin/env python3
"""Certify the corrected order-five bare pole without evaluating finite gauge hexagons."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
B=SourceFileLoader("bound",str(H/"bound-open-derivative-g5-gauge-uv-degree.py")).load_module()

def main():
    parser=ArgumentParser()
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    a=parser.parse_args()
    d=a.directory
    names={
        "gauge":"g5-color-fixed-gauge.jsonl",
        "rigid":"g5-color-fixed-rigid-summary.json",
        "independent_input_bulk":"g5-ordinary-complete-physical-pole-ledger.json",
    }
    blobs={k:(d/v).read_bytes() for k,v in names.items()}
    V,source=B.C.vertices_and_source("gauge")
    active=[("gauge",5,False,*q) for q in B.C.jobs(5,"gauge")
            if B.C.species_paths(V,source,*q,5,True)]
    expected=sha256(repr(("all-exterior-colors-pinned-v1",active)).encode()).hexdigest()
    raw={}
    for signature,r in map(json.loads,blobs["gauge"].splitlines()):
        assert signature==expected
        k=tuple(r[0]),r[1],r[2]
        assert k not in raw
        raw[k]=r
    rigid=json.loads(blobs["rigid"])
    ward=json.loads(blobs["independent_input_bulk"])
    # Only independently calculated input, bulk, and action fields from this
    # ledger are reused. Its legacy outgoing fields are deliberately ignored.
    p0,h0,pb,hb,pc=map(lambda x:S.sympify(ward[x]),
        ("input_pole","input_hat_finite","bulk_pole","bulk_hat_finite","action_ct_pole"))
    assert pc==-pb
    pr,hr=map(S.sympify,(rigid['pole'],rigid['explicit_hat_finite']))
    certified={}
    count=Counter()
    for word,order,valence in B.C.jobs(5,"gauge"):
        k=word,order,valence
        if not B.C.species_paths(V,source,*k,5,True):continue
        size=len(word)+1
        if size==6:
            terms=tuple(t for t in source.terms if t.order==order and len(t.slots)==valence)
            degree=B.max_degree(terms,tuple(V[x].terms for x in word))
            assert degree<2*size-4,(k,degree)
            if k in raw:
                assert not any(S.sympify(q[i]) for q in raw[k][6] for i in (2,3))
            values=(S.S.Zero,S.S.Zero)
            count[size,degree]+=1
        else:
            values=tuple(S.expand(-sum(S.sympify(q[i]) for q in raw[k][6])/4) for i in (2,3))
            count[size,None]+=1
        certified[k]=values
    assert set(raw)<=set(certified) and len(certified)==50
    pg,hg=[S.expand(sum(c[i] for c in certified.values())) for i in (0,1)]
    total=S.expand(p0+pb-pr-pg)
    ct=S.expand(-p0+pc+pr+pg)
    assert total==ct==0
    out={
        "units":"literal g^5/(4 pi)^2",
        "outgoing_sign_in_ward_sum":"subtract",
        "gauge_count_by_size_and_degree_bound":[[n,r,count[n,r]] for n,r in sorted(count)],
        "gauge_pole":str(pg),"gauge_explicit_hat_finite":str(hg),
        "rigid_pole":str(pr),"rigid_explicit_hat_finite":str(hr),
        "independent_input_pole":str(p0),"independent_bulk_pole":str(pb),
        "bare_ward_pole":str(total),"strict_barred_counterterm_pole":str(ct),
        "ordinary_explicit_hat_finite":str(S.expand(h0+hb-hr-hg)),
        "incoming_bulk_fields_previously_verified_used_only":True,
        "full_barred_finite_checked":False,
        "gauged_word_values":[[w,p,k,str(v),str(h)] for (w,p,k),(v,h) in sorted(certified.items())],
        "read_sha256":{k:sha256(b).hexdigest() for k,b in blobs.items()},
    }
    a.output.write_text(json.dumps(out,indent=1)+"\n")
    print({k:v for k,v in out.items() if k not in ("gauged_word_values","read_sha256")},flush=True)
if __name__=="__main__":main()
