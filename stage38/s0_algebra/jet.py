"""Minimal s_0 engine on holomorphic jets for pure N=1 SYM letters (Paper I conventions, kappa=delta).
Fields: c (odd, ghost), V (even, V_{+a}), lb (odd, lambda-bar_a), L (even, lambda^{ddagger -}).
Jets: derivative multi-index (n0,n1) of d_{+0}, d_{+1}. Coefficients: complex floats."""
import numpy as np, itertools
ODD={'c':True,'lb':True,'V':False,'L':False}
# su(3) structure constants
lam=np.zeros((8,3,3),complex)
lam[0][0,1]=lam[0][1,0]=1
lam[1][0,1]=-1j; lam[1][1,0]=1j
lam[2][0,0]=1; lam[2][1,1]=-1
lam[3][0,2]=lam[3][2,0]=1
lam[4][0,2]=-1j; lam[4][2,0]=1j
lam[5][1,2]=lam[5][2,1]=1
lam[6][1,2]=-1j; lam[6][2,1]=1j
lam[7][0,0]=lam[7][1,1]=1/np.sqrt(3); lam[7][2,2]=-2/np.sqrt(3)
F=np.zeros((8,8,8))
for a in range(8):
    for b in range(8):
        comm=lam[a]@lam[b]-lam[b]@lam[a]
        for c in range(8):
            F[a,b,c]=np.real(np.trace(comm@lam[c])/(4j))
N=8
NZ=[(a,b,c,F[a,b,c]) for a in range(N) for b in range(N) for c in range(N) if abs(F[a,b,c])>1e-12]
EPS=np.array([[0,1],[-1,0]])
def key(f): return f
def norm(factors):
    """sort factors, return (sign, tuple) or (0,None) if odd repeated"""
    fl=list(factors); sign=1
    # bubble sort with sign on odd swaps
    n=len(fl)
    for i in range(n):
        for j in range(n-1-i):
            if fl[j]>fl[j+1]:
                if ODD[fl[j][0]] and ODD[fl[j+1][0]]: sign=-sign
                fl[j],fl[j+1]=fl[j+1],fl[j]
    for j in range(n-1):
        if fl[j]==fl[j+1] and ODD[fl[j][0]]: return 0,None
    return sign,tuple(fl)
class P(dict):
    def __add__(s,o):
        r=P(s)
        for k,v in o.items(): r[k]=r.get(k,0)+v
        return r.clean()
    def __sub__(s,o): return s+o*(-1)
    def __mul__(s,o):
        if not isinstance(o,P):
            return P({k:v*o for k,v in s.items()}).clean()
        r=P()
        for k1,v1 in s.items():
            for k2,v2 in o.items():
                sg,m=norm(k1+k2)
                if sg: r[m]=r.get(m,0)+sg*v1*v2
        return r.clean()
    __rmul__=lambda s,o: s*o
    def clean(s,tol=1e-13):
        return P({k:v for k,v in s.items() if abs(v)>tol})
    def nrm(s): return np.sqrt(sum(abs(v)**2 for v in s.values()))
def fld(name,col,dot=None,n=(0,0)): return P({((name,col,-1 if dot is None else dot,n[0],n[1]),):1.0})
ONE=P({():1.0})
def dfac(f,i):
    n=[f[3],f[4]]; n[i]+=1; return (f[0],f[1],f[2],n[0],n[1])
def D(p,i):
    """holomorphic derivative d_{+i}, even derivation"""
    r=P()
    for k,v in p.items():
        for j in range(len(k)):
            sg,m=norm(k[:j]+(dfac(k[j],i),)+k[j+1:])
            if sg: r[m]=r.get(m,0)+sg*v
    return r.clean()
def Dn(p,n):
    for _ in range(n[0]): p=D(p,0)
    for _ in range(n[1]): p=D(p,1)
    return p
g=1.0
def s0base(name,col,dot):
    if name=='c':
        r=P()
        for (a,b,c,f) in NZ:
            if a==col: r=r+fld('c',b)*fld('c',c)*(g/2*f)
        return r
    if name=='V':
        r=fld('c',col)*0
        r=D(fld('c',col),dot)*(-1)
        for (a,b,c,f) in NZ:
            if a==col: r=r+fld('V',b,dot)*fld('c',c)*(-g*f)
        return r+fld('lb',col,dot)*(-2)
    if name=='lb':
        r=P()
        for (a,b,c,f) in NZ:
            if a==col: r=r+fld('c',b)*fld('lb',c,dot)*(g*f)
        return r
    if name=='L':
        r=E(col)*(-1j)
        for (C,A,B,f) in NZ:
            if A==col: r=r+fld('c',B)*fld('L',C)*(g*f)
        return r
_cache={}
def s0fac(f):
    if f not in _cache:
        _cache[f]=Dn(s0base(f[0],f[1],None if f[2]<0 else f[2]),(f[3],f[4]))
    return _cache[f]
def s0(p):
    r=P()
    for k,v in p.items():
        sgn=1
        for j,f in enumerate(k):
            left=P({k[:j]:sgn*v}) if j>0 else P({():sgn*v})
            right=P({k[j+1:]:1.0})
            r=r+left*s0fac(f)*right
            if ODD[f[0]]: sgn=-sgn
    return r.clean()
def contr(X,Y):
    """X_a Y^a = sum eps^{ab} X_a Y_b ; X,Y functions of dotted index"""
    r=P()
    for a in range(2):
        for b in range(2):
            if EPS[a,b]: r=r+X(a)*Y(b)*EPS[a,b]
    return r
def E(A):
    r=contr(lambda a:ONE, lambda b:ONE)*0
    r=P()
    for a in range(2):
        for b in range(2):
            if EPS[a,b]:
                r=r+D(fld('lb',A,b),a)*EPS[a,b]
                for (X,Dd,Ee,f) in NZ:
                    if X==A: r=r+fld('V',Dd,a)*fld('lb',Ee,b)*(g*f*EPS[a,b])
    return r
def fpp(A):
    r=P()
    for a in range(2):
        for b in range(2):
            if EPS[a,b]:
                r=r+D(fld('V',A,b),a)*EPS[a,b]
                for (X,B,C,f) in NZ:
                    if X==A: r=r+fld('V',B,a)*fld('V',C,b)*(g/2*f*EPS[a,b])
    return r
def ft(A): return fpp(A)+fld('L',A)*2j
C2=-np.einsum('mbn,mnc->bc',F,F)[0,0]
