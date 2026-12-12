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

def ghost_route():
    # Colour and Grassmann coefficients of zeta eta on the stated jets.
    indices=range(1,4)
    def wedge(c,d,n,m):
        return ljet(0,c,n,0)*ljet(1,d,m,0)+ljet(1,c,n,0)*ljet(0,d,m,0)
    def chain(k,x,y,z):
        return sum(eps(k,x,i)*eps(y,i,j)*eps(k,z,j)
                   for i,j in product(indices,repeat=2))
    parent=0
    mixed=[]
    for k in [1,2]:
        lin,div,cubic=0,0,0
        for c,d in product(indices,repeat=2):
            cc=sum(eps(k,c,i)*eps(k,d,i) for i in indices)
            if k==2:
                parent+=2*cc*(wedge(c,d,1,0)+wedge(c,d,0,1))
            lin+=cc*sp.Rational(2,3)*(wedge(c,d,1,0)+2*wedge(c,d,0,1))
            div-=4*cc*ljet(1,c,1,0)*ljet(0,d,0,0)
            amp=2*chain(k,c,d,3)+chain(k,3,c,d)+2*chain(k,c,3,d)
            cubic-=sp.Rational(1,3)*(amp*wedge(c,d,0,0)
                     -chain(k,c,3,d)*ljet(0,c,0,0)*ljet(1,d,0,0))
        mixed.append((lin,div,cubic))
    assert [x[2] for x in mixed]==[-sp.Rational(1,3),sp.Rational(1,3)]
    raw=-parent+sum(x[0]+x[2] for x in mixed)
    finite=-parent+sum(x[0]+x[1] for x in mixed)
    simple=sum(-4*(eps(2,x,i)*eps(i,2,y)+eps(2,y,i)*eps(i,2,x))
               *eps(x,d,3)*wedge(d,y,0,0) for x,i,y,d in product(indices,repeat=4))
    print('ghost route, raw and finite',raw,finite,'simple extrapolation',simple)
    return raw,finite,simple

if __name__=='__main__':
    a=lower(2)
    b=lower(3)
    t=json.loads((HERE/'probe.json').read_text())
    assert len(t)==80
    d=sum(sp.Rational(x) for vals in t.values() for x in vals)
    raw,finite,simple=ghost_route()
    print('g4',d,'raw',a+b+d,'redefined',a+b+d+finite)
    assert (a,b,d)==(sp.Rational(41,6),-sp.Rational(47,6),-3)
    assert a+b+d==raw==-4
    assert a+b+d+finite==-12 and simple==-8
    print('PASS: candidate minus computed variation',simple-(a+b+d+finite))
