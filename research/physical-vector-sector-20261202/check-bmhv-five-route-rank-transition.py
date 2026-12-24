#!/usr/bin/env python3
"""Verify the scalar and odd-tensor transition from rank four to rank three."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
d=Path(__file__).resolve().parent
R=SourceFileLoader("master_reduction",str(d/"bmhv-five-route-master-probe.py")).load_module()
Z=(0,0,0,0)
ODD=[((0,0,0,1),"1")]
EVEN=[((0,0,0,2),"1")]
UNIT=[(Z,"1")]

def routes(delta):
    return (Z,(1,0,0,0),(1,1,0,0),(1,1,1,0),(2,3,4,delta))

def exact_weights():
    t=S.Symbol("t")
    data=routes(S.sqrt(t))
    Y=S.Matrix(5,5,lambda i,j:R.sq(data[i],data[j]))
    num=S.Matrix([20+2*t,20+t,20+t,-80-3*t,20+t])
    den=(20+t)**2+3*t
    assert (Y*num-den*S.ones(5,1)).applyfunc(S.expand)==S.zeros(5,1)
    assert sum(num)==2*t
    assert tuple(num.subs(t,0)/den.subs(t,0))==R.affine_pinches(routes(0))
    print("Exact polynomial identity for all five weights and their sum.",flush=True)

def stable_odd_ratio(delta):
    r=routes(delta)
    t=delta**2
    coeff=(-17-t,3,3,-32-t,3)
    return sum(w*R.scalar_symbol(R.omit(r,j)) for j,w in enumerate(coeff))/(2*((20+t)**2+3*t))

def num_master(fin,n):
    D={x:R.integrate_direct(R.MASTER[x],UNIT,n) for x in fin.free_symbols if x in R.MASTER}
    assert R.LOG not in fin.free_symbols and fin.free_symbols==D.keys()
    return complex(fin.xreplace(D)).real

def run():
    exact_weights()
    zero=routes(0)
    assert R.reduce(zero,ODD)==(0,0)
    rt=zero+(zero[-1],)
    p,lf=R.reduce(rt,EVEN)
    assert p==0
    assert S.expand(-2*lf-stable_odd_ratio(0))==0
    limit=-2*num_master(lf,34)
    direct_limit=-2*R.integrate_direct(rt,EVEN,28).real
    assert abs(limit-direct_limit)<2e-8,(limit,direct_limit)
    print("Rank-three slope, reduced/direct:",limit,direct_limit,flush=True)
    rows=[]
    for q in (1,2,4,8,16):
        de=S.Rational(1,q)
        rt=routes(de)
        pole,f=R.reduce(rt,ODD)
        assert pole==0
        assert S.expand(f/de-stable_odd_ratio(de))==0
        negative=R.reduce(routes(-de),ODD)
        assert negative[0]==0 and S.expand(f+negative[1])==0
        val=num_master(f/de,34)
        direct=R.integrate_direct(rt,ODD,26).real/float(de)
        assert abs(val-direct)<2e-8,(q,val,direct)
        row={"delta":str(de),"scaled_reduced":val,"scaled_direct":direct,"distance_to_affine_limit":abs(val-limit)}
        rows.append(row)
        print(row,flush=True)
    # The leading correction is even and quadratic in delta.
    assert all(rows[i]["distance_to_affine_limit"]>3.7*rows[i+1]["distance_to_affine_limit"]
               for i in range(len(rows)-1))
    receipt={"affine_limit":limit,"direct_affine_limit":direct_limit,"rows":rows}
    (d/"out/bmhv-five-route-rank-transition.json").write_text(json.dumps(receipt,indent=1)+"\n")

if __name__=="__main__":
    run()
