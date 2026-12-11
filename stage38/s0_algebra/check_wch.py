import sys; sys.path.insert(0,'.')
from jet import *
from check_s1prime import pi
def drop_cL(p): return P({k:v for k,v in p.items() if all(f[0] not in ('c','L') for f in k)})
def two_site_rot(A,B):
    r=P()
    for (C,AA,D_,f) in NZ:
        if AA==A: r=r+drop_cL(pi(D_,B))*fpp(C)*(g*f)
    for (C,BB,D_,f) in NZ:
        if BB==B: r=r+drop_cL(pi(D_,A))*fpp(C)*(g*f)
    return r
def chain(A,B,p,m,q): return sum(F[A,p,u]*F[m,u,v]*F[B,q,v] for u in range(N) for v in range(N))
def Wch(A,B):
    r=P()
    for x in range(N):
        for y in range(N):
            for z in range(N):
                co=chain(A,B,z,x,y)-chain(A,B,y,x,z)
                if abs(co)>1e-13:
                    r=r+contr(lambda a:fld('V',x,a), lambda b:fld('lb',y,b))*fpp(z)*(-g**3*co)
    return r
for (A,B) in [(0,1),(2,5),(3,3)]:
    t=two_site_rot(A,B); w=Wch(A,B)
    print((A,B),'rot image %.3f  Wch %.3f  diff %.2e  sum %.3f'%(t.nrm(),w.nrm(),(t-w).nrm(),(t+w).nrm()))
