"""Project the mixed-basis ring graphs onto an external colour outside im eta.

On equal external adjoint colours the commutator F_XDD is zero. A one-site
gaugino vertex with a spectator scalar has its scalar coefficient in im eta.
Both statements hold before any kinematic fit.
"""
from pathlib import Path
import json
import os
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
src=HERE.parent/"stage36/ch3_1_4"
sys.path.insert(0,str(src))
# The archived loaders resolve their raw amplitudes relative to the stage.
os.chdir(src)
import g3fin as GF
import g3analyze as GA
import fincount as FC

key=((0,1),0)

def contracted(T, eta):
    return np.einsum("ab,abcde->cde",eta,T[key])

def main():
    reps=FC.reps_all()
    result={}
    for base,mixed in (("su3_8+3","su3_(8+3)_mixed_basis"),("su3_8+3+3b","su3_(8+3+3b)_mixed_basis")):
        R0=reps[base]
        W=np.identity(len(R0["eta"]),dtype=complex)
        W[0,0]=W[8,8]=3/5
        W[0,8]=W[8,0]=4j/5
        R1=dict(R0,rho=W@R0["rho"]@W.conj().T,eta=W@R0["eta"])
        for tag,R in ((base,R0),(mixed,reps[mixed]),(base+"_rational_rotation",R1)):
            eta=R["eta"]
            projection=np.eye(len(eta))-eta@eta.conj().T
            P=contracted(GA.covariant_prediction_O1(GF.s2,R),eta)
            A=contracted(GA.actual_O1(GF.s3,R),eta)
            bracket=GF.bracket(-1j*GF.defect(R)[...,0,:],eta)[key]
            def outside(M):
                return np.einsum("ij,jde->ide",projection,M)
            T=outside(A+bracket-P)
            S=(T+T.transpose((0,2,1)))/2
            index=tuple(int(j) for j in np.unravel_index(abs(S).argmax(),S.shape))
            def read(M):
                c,d,e=index
                proj=outside(M)
                return (proj[c,d,e]+proj[c,e,d])/2
            parts={}
            for lab in GF.s3:
                val=read(contracted(GA.actual_O1(GF.s3,R,{lab}),eta))
                if abs(val)>1.e-11:
                    parts[lab]=[val.real,val.imag]
            result[tag]=dict(index=index,diagonal_max=float(abs(np.diagonal(T,axis1=1,axis2=2)).max()),
                symmetric_max=float(abs(S).max()),parts=parts,
                completion=[read(P).real,read(P).imag],
                bracket=[read(bracket).real,read(bracket).imag],
                remainder=[S[index].real,S[index].imag])
            print(tag,index,S[index],result[tag]["diagonal_max"],flush=True)
    (HERE/"mixed_channels.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    main()
