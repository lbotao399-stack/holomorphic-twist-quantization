#!/usr/bin/env python3
"""Test a candidate local finite change in the projected relative pair only."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
from collections import defaultdict
from hashlib import sha256
import json
import sympy as S

from assemble_two_derivative_bare_ward import X, MODES, COLORS, eps

def v(c,k):
    return X[2*(c-1)+k]

def shift(u,b):
    terms=defaultdict(lambda:S.S.Zero)
    for x in COLORS:
        for s,k,sgn in ((0,1,1),(1,0,-1)):
            bos=((u,0),(b,0),(x,s))
            last=(x,k)
            for j,q in enumerate(bos):
                if q!=last:
                    aa,bb=sorted([q,last])
                    terms[aa,bb]+=-2*sgn*(1 if q<last else -1)*S.prod(v(*r) for i,r in enumerate(bos) if i!=j)
    return {k:S.expand(p) for k,p in terms.items()}

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("bare",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    raw=a.bare.read_bytes()
    base=json.loads(raw)
    pair={ (u,b):shift(u,b) for u,b in product(COLORS,repeat=2) }
    cf={w:sum(eps(w,e,f)*v(e,0)*v(f,1) for e,f in product(COLORS,repeat=2)) for w in COLORS}
    c,d=(1,0),(1,1)
    ward_shift=S.expand(-8*sum(eps(w,1,u)*cf[w]*pair[u,1].get((c,d),0)
                              for w,u in product(COLORS,repeat=2)))
    check=S.expand(48*sum(v(1,0)**2*v(e,0)*v(e,1)-v(1,0)*v(1,1)*v(e,0)**2 for e in (2,3)))
    assert ward_shift==check
    bare=next(S.sympify(val) for key,val in base["output_rows"] if key==[1,1,list(c),list(d)])
    assert bare+ward_shift/4==0
    mp=S.prod([v(1,0)**2,v(2,0),v(2,1)])
    out={"scope":"Projected finite-source change only; not a full BV lift or a choice of minimal renormalization.",
         "bare_receipt_sha256":sha256(raw).hexdigest(),"bare_polynomial":str(bare),
         "projected_candidate_shift_polynomial":str(ward_shift),
         "cancelled_polynomial_for_candidate_factor":"1/4",
         "selected_monomial":str(mp),"bare_selected_coefficient":str(bare.coeff(mp)),
         "shift_selected_coefficient":str(ward_shift.coeff(mp))}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(out,flush=True)
if __name__=="__main__":
    main()
