"""Reconstruct the same SU(2) test from raw two-site ff cuts, independently of the cf descent."""
from probe import ROOT, HERE, colour, eps
from itertools import product
from math import factorial
from collections import Counter
import sympy as sp
import json

def ljet(slot,colour_id,n,m):
    # The coefficient of g^n in partial_0^n partial_1^m lambda_slot at the origin.
    if (slot==0 and m>0) or n<m: return 0
    z=[int(i==1+slot) for i in (1,2,3)]
    for _ in range(n):
        z=[z[1],-z[0],0]
    return z[colour_id-1]*(-1)**m*factorial(n)//factorial(n-m)

def lower(order):
    data=json.loads((ROOT/'stage38'/'deriv_g3'/'out'/f'g{order}_0_-.json').read_text())
    assert not data['D0']
    groups=Counter()
    for graph,entries in data['E'].items():
        for k,val in entries.items():
            assert val['pole']=='0'
            ck=tuple(tuple(map(tuple,grp)) for grp in json.loads(k))
            expr=sp.sympify(val['fin'])
            assert not expr.has(sp.Float)
            for term in sp.Add.make_args(sp.expand(expr)):
                fac=term.as_powers_dict()
                num=term
                pol=[]
                for i in range(order):
                    fields=sp.symbols(('Lb' if i==0 else 'Vp')+str(i)+'_0:2')
                    mom=sp.symbols(f'pp{i}_0:2')
                    a,= [a for a in range(2) if fac.get(fields[a],0)]
                    n,m=[int(fac.get(x,0)) for x in mom]
                    num /= fields[a]*(sp.I*mom[0])**n*(sp.I*mom[1])**m
                    pol.append((a,n,m))
                assert num.is_Rational
                for j in range(1,order):
                    if pol[0][0]==pol[j][0]:continue
                    if pol[0][1]+pol[j][1]!=4-order:continue
                    v=1
                    for i,(a,n,m) in enumerate(pol):
                        if i in (0,j):continue
                        v*= -1 if (a,n,m)==(0,0,1) else int((a,n,m)==(0,0,0))
                    if v==0:continue
                    for x,y in product([1,2,3],repeat=2):
                        cols=[1,2,x]+[3]*(order-1)
                        cols[2+j]=y
                        c=colour(ck,tuple(cols))
                        def read(i,u):
                            a,n,m=pol[i]
                            return ljet(a,u,n,m)
                        # The symmetric labelled V legs in Stage 38 give (order-1)! copies.
                        groups[graph.split(' :: ')[0]]+=(-4)*2*(-1)**pol[0][0]*v*c*read(0,x)*read(j,y)*num/factorial(order-1)
    print('g'+str(order),'families',dict(groups),'sum',sum(groups.values()))
    return sum(groups.values())

if __name__=='__main__':
    a=lower(2)
    b=lower(3)
    t=json.loads((HERE/'probe.json').read_text())
    d=sum(sp.Rational(x) for vals in t.values() for x in vals)
    print('g4',d,'raw',a+b+d,'redefined',a+b+d-8)
    assert a+b+d==-4
