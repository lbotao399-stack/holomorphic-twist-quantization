import sys; sys.path.insert(0,'.')
from jet import *
from check_s1prime import s1f,d1f,pi,d1cf
def raw(A,B):   # paper (6.10): s1(c^A ft_B)
    r=fld('c',A)*s1f(B)*(-1)
    for E_ in range(N):
        for D_ in range(N):
            col2=sum(F[A,E_,G]*F[B,D_,G] for G in range(N))
            if abs(col2)>1e-13:
                r=r+E(D_)*fld('c',E_)*(g**2*col2)
                r=r+contr(lambda a:fld('lb',D_,a)*0+ONE, lambda b:ONE)*0
                # lb^{a D} d_a c^E = sum eps^{ab} lb_b^D d_a c^E
                for a in range(2):
                    for b in range(2):
                        if EPS[a,b]: r=r+fld('lb',D_,b)*D(fld('c',E_),a)*(g**2*col2*EPS[a,b])
                r=r+contr(lambda a:fld('lb',D_,a), lambda b:fld('lb',E_,b))*(2*g**2*col2)
            for F_ in range(N):
                col3=sum(F[A,E_,G]*F[B,D_,H]*F[G,H,F_] for G in range(N) for H in range(N))
                if abs(col3)>1e-13:
                    r=r+fld('L',D_)*fld('c',E_)*fld('c',F_)*(1j*g**3*col3)
    return r
def d1_ccf(D_,E_,B):   # two-body rule: c^D c^E d1 ft_B + c^D pi^{EB} - c^E pi^{DB}
    return fld('c',D_)*fld('c',E_)*d1f(B)+fld('c',D_)*pi(E_,B)-fld('c',E_)*pi(D_,B)
def s1p_cf(A,B):
    # s0(c^A ft_B) = (g/2) C^A_DE c^D c^E ft_B - g C^C_BD c^A c^D ft_C
    d1s0=P()
    for (AA,D_,E_,f) in NZ:
        if AA==A: d1s0=d1s0+d1_ccf(D_,E_,B)*(g/2*f)
    for (C,BB,D_,f) in NZ:
        if BB==B: d1s0=d1s0-d1_ccf(A,D_,C)*(g*f)
    return raw(A,B)+s0(d1cf(A,B))-d1s0
def K(A,B):   # (6.15): -(g^2/4pi^2) C^A_FC C^F_BE lb_a^C lb^{a E}
    r=P()
    for C_ in range(N):
        for E_ in range(N):
            col=sum(F[A,F_,C_]*F[F_,B,E_] for F_ in range(N))
            if abs(col)>1e-13: r=r+contr(lambda a:fld('lb',C_,a), lambda b:fld('lb',E_,b))*(-4*g**2*col)
    return r
if __name__=='__main__':
    for (A,B) in [(0,1),(2,2),(3,6),(7,4)]:
        d=s1p_cf(A,B)-K(A,B)
        print((A,B),"s1'(c ft)-K norm %.3e ; K norm %.2f"%(d.nrm(),K(A,B).nrm()))
        byg={}
        for k,v in d.items():
            nf=len(k); byg[nf]=byg.get(nf,0)+abs(v)**2
        print("   by field number:",{k:round(np.sqrt(v),4) for k,v in byg.items()})
