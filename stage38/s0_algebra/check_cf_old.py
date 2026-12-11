import sys; sys.path.insert(0,'.')
from jet import *
from check_s1prime import d1f,d1cf
from check_cf import raw,K
def s1p_old(A,B):
    d1s0=P()
    for (AA,D_,E_,f) in NZ:
        if AA==A: d1s0=d1s0+fld('c',D_)*fld('c',E_)*d1f(B)*(g/2*f)
    for (C,BB,D_,f) in NZ:
        if BB==B: d1s0=d1s0-fld('c',A)*fld('c',D_)*d1f(C)*(g*f)
    return raw(A,B)+s0(d1cf(A,B))-d1s0
for (A,B) in [(0,1),(3,6)]:
    d=s1p_old(A,B)-K(A,B)
    byg={}
    for k,v in d.items(): byg[len(k)]=byg.get(len(k),0)+abs(v)**2
    print((A,B),'old convention: norm %.3f'%d.nrm(),{k:round(np.sqrt(v),3) for k,v in byg.items()})
