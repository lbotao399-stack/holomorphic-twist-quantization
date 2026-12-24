#!/usr/bin/env python3
"""Exact rational/log/triangle equality on the full active shear."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import itertools
import sympy as S

d=Path(__file__).resolve().parent
A=SourceFileLoader("shear",str(d/"replay-open-derivative-continuum-shear.py")).load_module()
M=A.M
s=A.s
X=1+s*s
Y=1+(s+1)**2
log5,logX,logY=S.symbols("log_5 log_1_plus_s2 log_1_plus_s_plus_1_sq")

def separate_logs(expr):
    num,den=S.fraction(S.cancel(expr))
    def pol(x):
        k,fac=S.factor_list(x,s)
        assert k>0,(expr,k)
        assert S.factor(k)==5**S.factorint(int(k)).get(5,0),(expr,k)
        out=(S.factorint(int(k)).get(5,0))*log5
        for p,m in fac:
            if S.expand(p-X)==0:
                out+=m*logX
            elif S.expand(p-Y)==0:
                out+=m*logY
            else:
                raise ValueError((expr,p))
        return out
    return pol(num)-pol(den)

def vec(c,vs):
    return tuple(S.expand(sum(i*v[k] for i,v in zip(c,vs))) for k in range(4))

def Qform():
    return A.Q.A.C

def run(certificate=None):
    M.logs=separate_logs
    q=(1,s,2,2*s); p1=(0,1,0,2); p2=(1,-1,1,0)
    k=tuple(a+b for a,b in zip(q,p1))
    neg=tuple(-a for a in k)
    a_path=certificate if certificate is not None else A.root/"reconstructed.json"
    if not a_path.exists():
        assert certificate is None,certificate
        A.recover()
    rows=json.loads(a_path.read_text())
    pole=0
    finite=0
    sha=defaultdict(int)
    allrows=defaultdict(lambda:defaultdict(lambda:S.Integer(0)))
    zero=(0,0,0,0)
    for tag,rr,tt in rows:
        vs=(neg,q,p1) if tag.startswith("bulk:") else (q,p1,p2)
        rt=tuple(vec(c,vs) for c in rr)
        assert rt[0]==zero
        rt=tuple(sorted(rt,key=lambda r:(r!=zero,tuple(map(S.default_sort_key,r)))))
        terms=[(tuple(ex),S.sympify(v,locals={"s":s})) for ex,v in tt]
        unique=list(dict.fromkeys(rt))
        # Validate all route invariants formally, not by integer factoring.
        for a,b in itertools.combinations(unique,2):
            ss=S.expand(M.sq(a,b))
            assert ss in map(S.expand,(5,5*X,5*Y)),(tag,rt,ss)
        for ex,v in terms:
            allrows[rt][ex]+=v
        sha[len(rt),len(unique)]+=1
    hi=0
    for j,(rt,tab) in enumerate(allrows.items()):
        terms=[(ex,S.expand(v)) for ex,v in tab.items() if S.expand(v)!=0]
        pp,v=M.reduce_row(rt,terms)
        pole+=pp
        hi+=S.cancel(v)
        print(j,rt,"monomials",len(terms),"pole",S.cancel(pp),flush=True)
    hi=S.cancel(hi)
    assert S.cancel(hi.diff(M.TRI))==0
    c=3*s/2-15*S.I/2
    e=9*(1+s)/2-3*S.I/4
    b=9+12*s-33*S.I/2
    two=S.expand(c*(M.LOG-log5-logX)+e*(M.LOG-log5-logY)+b)
    tv=4*s+2-4*S.I
    td=-2*s+4*S.I
    bulk=3*tv*(2+M.LOG-log5-logX)+3*td*(1+M.LOG-log5-logX)
    assert S.cancel(pole+c+e+3*(tv+td))==0
    pieces=(M.TRI,log5,logX,logY,M.LOG)
    final=S.cancel(hi+two+bulk)
    for x in pieces:
        assert S.cancel(final.diff(x))==0,(x,S.factor(final.diff(x)))
    rational=-(83+28*s)/16-153*S.I/32
    assert S.cancel(final-rational)==0
    print("Route census:",dict(sorted(sha.items())),flush=True)
    print("Exact rational ordinary remainder",final,flush=True)
    print("No coefficient of the scalar triangle or any independent route logarithm.",flush=True)
    c_src=(20*s-5)/16-127*S.I/32
    c_bulk=12*(s+1)
    val=S.expand(final+c_src+c_bulk)
    assert S.expand(val-(13+23*s)/2+35*S.I/4)==0
    sub,var=Qform().P.substitutions((q,p1,p2))
    h=Qform().hats(d/"out",None,var)
    pp=sum(h[a] for a in ("plain","connection","anti"))-h["rigid"]-h["gauge"]
    assert S.expand(pp.xreplace(sub)-c_src)==0
    assert S.expand(Qform().mark(d/"out").xreplace(sub)-val)==0
    print("With hatted terms, equal to the independent marked result:",val,flush=True)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--certificate",type=Path)
    run(p.parse_args().certificate)
