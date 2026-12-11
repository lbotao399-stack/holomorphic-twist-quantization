import sys; sys.path.insert(0,'.')
from jet import *
# units: 1/(16 pi^2) = 1
def s1f(B):   # paper (6.14)
    r=E(B)*(-2*g**2*C2)
    for (Bb,Dd,Ee,f) in NZ:
        if Bb==B:
            r=r+contr(lambda a:fld('V',Ee,a), lambda b:fld('lb',Dd,b))*(g**3*C2/2*f)
            r=r+fld('c',Dd)*fld('L',Ee)*(-1j*g**3*C2/2*f)
    return r
def d1f(B): return fld('L',B)*(2j*g**2*C2)
def pi(A,B):   # pair part of (6.17): -(g^2/16pi^2) C^A_EG k^GH C_BDH (V^E lb^D + i L^D c^E)
    r=P()
    for E_ in range(N):
        for D_ in range(N):
            col=sum(F[A,E_,G]*F[B,D_,G] for G in range(N))
            if abs(col)<1e-13: continue
            r=r+contr(lambda a:fld('V',E_,a), lambda b:fld('lb',D_,b))*(-g**2*col)
            r=r+fld('L',D_)*fld('c',E_)*(-1j*g**2*col)
    return r
def d1cf(A,B): return fld('c',A)*d1f(B)+pi(A,B)
# s1'(ft_A) = s1 ft_A + s0 d1 ft_A - d1(s0 ft_A),  s0 ft_A = g C^C_AB c^B ft_C
for A in [0,3,7]:
    d1s0=P()
    for (C,AA,B,f) in NZ:
        if AA==A: d1s0=d1s0+d1cf(B,C)*(g*f)
    res=s1f(A)+s0(d1f(A))-d1s0
    print("s1'(ft_%d): norm %.2e   (s1 ft norm %.2f)"%(A,res.nrm(),s1f(A).nrm()))
    # with the covariant shift only (no pair term) -> residual survives
    d1s0cov=P()
    for (C,AA,B,f) in NZ:
        if AA==A: d1s0cov=d1s0cov+fld('c',B)*d1f(C)*(g*f)
    print("   covariant shift only: norm %.2f"%(s1f(A)+s0(d1f(A))-d1s0cov).nrm())
