"""Check the possible three-gaugino channel of the physical ff insertion.
This uses the original Stage 36 off-shell reader (including its zero threshold).
Run from the repository root. The two cuts at m+n=1 take several minutes.
"""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'stage38'/'deriv_g3'))
import lib38 as T

for a,b,j in [((),(),0),((0,),(),0),((0,),(),1)]:
    emax=len(a)+len(b)-j
    ext=[('L',0,'C'),('L',1,'D'),('L',2,'E')]+([('V',3,'F')] if j else [])
    for X,seqs,sign in [(T.E_ff(a,b),T.L.sequences(T.ORD,3+j),1),
                        (T.O_ff(a,b),T.L.sequences(T.ORD,2+j,extra=T.D0),-1)]:
        out=T.L.run_family(X,seqs,ext,3+j,emax,sign=sign)
        if out:
            raise AssertionError((a,b,j,X.name,next(iter(out.items()))))
        print('PASS',a,b,j,X.name,'no surviving rows',flush=True)
