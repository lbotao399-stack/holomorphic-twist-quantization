#!/usr/bin/env python3
"""Exact SU(2) coefficient tensor of the cubic source endpoint Ward identity."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations_with_replacement,permutations,product
from pathlib import Path
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent
E=SourceFileLoader("endcuts",str(ROOT/"replay-open-derivative-g5-source-endpoint-ward-cuts.py")).load_module()
A=E.A

def pack(src,inputs,colors):
    # The first three axes are external gluino and two vector polarizations.
    # The final axes encode the coefficient of each unordered pair of
    # momentum-component variables in p_0,p_1,p_2.
    out=np.zeros((4,4,4,12,12),dtype=np.complex128)
    for t in src:
        if t.hat_mom or any(v.hat for v in t.slots):continue
        assert len(t.mom_slots)==2 and len(t.slots)==3 and t.tensor.shape==(4,)*5
        for j in permutations(range(3)):
            if tuple("LVV"[k] for k in j)!=tuple(x.f for x in t.slots):continue
            w=A.color_factor(t,tuple(colors[k] for k in j),inputs)
            if not w:continue
            y=t.tensor.transpose((*map(j.index,range(3)),3,4))
            var=tuple(j[k] for k in t.mom_slots)
            for mu,nu in product(range(4),repeat=2):
                i,k=sorted((4*var[0]+mu,4*var[1]+nu))
                out[:,:,:,i,k]+=w*y[:,:,:,mu,nu]
    # The fixed spin basis and all vertex coefficients here are Gaussian
    # dyadic numbers; multiplication by 16 gives bounded Gaussian integers.
    v=16*out
    assert float(np.max(np.abs(v))) < 2**20
    assert np.array_equal(v.real,np.rint(v.real)) and np.array_equal(v.imag,np.rint(v.imag))
    return (v.real.astype(np.int64),v.imag.astype(np.int64))

def main():
    sources=[E.linear_source("linear-vector").terms,E.linear_source("Euler-linear").terms,
             E.explicit_source().terms,[t for t in E.W.C.vertices_and_source("rigid")[1].terms if t.order==1 and len(t.slots)==3]]
    n=0;nonzero=[0]*4;maxdiff=0
    for a,b,c,d,e in product((1,2,3),repeat=5):
        got=[pack(t,(a,b),(c,d,e)) for t in sources]
        for i in range(2):
            target=sum(v[i] for v in got[:3])-got[3][i]
            maxdiff=max(maxdiff,int(np.abs(target).max()))
            assert not np.any(target),(a,b,c,d,e,i,np.argwhere(target)[0])
        n+=4**3*len(tuple(combinations_with_replacement(range(12),2)))
        for k,(re,im) in enumerate(got):nonzero[k]+=int(np.count_nonzero(re|im))
    receipt={"gauge_group":"SU(2)","variation_order_in_g":1,"external_fields":["Majorana gluino","gauge vector","gauge vector"],"independent_momentum_symbols":12,"checked_complex_coefficients":n,"nonzero_coefficients_in_each_term":nonzero,"largest_integer_difference_after_scaling_by_16":maxdiff}
    Path(sys.argv[1]).write_text(json.dumps(receipt,indent=2)+"\n")
    print(receipt)
if __name__=="__main__":main()
