"""Export the two orientations of each amputated matter triangle and restoring bracket."""
import json
from itertools import permutations
from fractions import Fraction
import numpy as np
import sympy as s
from mixed_graphs import GF, GA, FC, HERE


def scalar(v):
    # Spin and loop tensors in the parent use complex128. Every projected
    # entry in this channel is rational in the standard complex spin frame.
    parts=[Fraction(float(a)).limit_denominator(10**4) for a in (v.real,v.imag)]
    ans=sum((s.I**k)*s.Rational(f.numerator,f.denominator) for k,f in enumerate(parts))
    assert abs(complex(ans)-v)<1e-13, (ans,v)
    return ans


def export():
    ans={}
    def add(key,src,defect=False):
        bucket=[]
        for ck,terms in src.items():
            spin=np.zeros((4,4,4),complex)
            for ee,dd in terms.items():
                if 1 not in dd:continue
                if defect:
                    if sum(ee)!=1 or ee.index(1)>=4:continue
                    spin[:,:,ee.index(1)] += 2j*np.asarray(dd[1])
                elif not any(ee):
                    spin += -2*np.asarray(dd[1])
            amp=GF.MD.KS*spin[GF.CV.L_MINUS,2:4,:]@GF.MH
            for cf,(facs,dps) in GA.factors(ck):
                pol=[[str(scalar(v)*cf) for v in row] for row in amp]
                if any(v!="0" for row in pol for v in row):
                    bucket.append([[f[1:] if f[0]=="F" else f for f in facs],dps,pol])
        ans[key]=bucket
    for gauge in (FC.PG,FC.SG):
        for seq in permutations((gauge,FC.Y2)):
            name="G3:"+">".join([FC.Y1.name,*(v.name for v in seq)])
            add(name,FC.ring_sum(FC.Y1,[seq],[FC.L0,FC.L1,FC.VV],0,2))
    for vertex in FC.DB:
        for seq in permutations((FC.Y1,FC.Y2)):
            name="CT:"+">".join([vertex.name,*(v.name for v in seq)])
            add(name,FC.ring_sum(vertex,[seq],[FC.L0,FC.L1,FC.CC],1,2),True)
    (HERE/"mixed_spectator_input.json").write_text(json.dumps(ans,indent=1)+"\n")
    print({k:len(v) for k,v in ans.items()})

if __name__=="__main__":export()
