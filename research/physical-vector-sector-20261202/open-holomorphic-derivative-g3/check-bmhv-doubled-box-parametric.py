#!/usr/bin/env python3
"""Doubled box: independent simplex IBP and endpoint-subtracted integrations."""
from itertools import permutations
from math import factorial
import numpy as np
import sympy as S

def cayley(routes):
    return S.Matrix(len(routes),len(routes),
                    lambda i,j:sum((x-y)**2 for x,y in zip(routes[i],routes[j])))

def beta(y):
    return y.inv()*S.ones(y.rows,1)

def low_terms(y):
    assert y.rows==3
    u=beta(y)
    # In d-2, a unit massless bubble equals -2(1-2eps)/s
    # times the same bubble in d. Its constants cancel in MS-bar.
    a=[]
    for j,c in enumerate(u):
        x,z=[i for i in range(3) if i!=j]
        a.append((-2*c/y[x,z],y[x,z]))
    return a

def angular_box_weight(routes,i):
    d=S.symbols("D:4")
    vec=S.Matrix.hstack(*(S.Matrix(r) for r in routes[1:]))
    gg=(vec.T*vec).inv()
    mu=vec*gg*S.Matrix([(d[j]-d[0]-sum(t*t for t in r))/2
                        for j,r in enumerate(routes[1:],1)])
    P=d[0]-mu.dot(mu)
    zero=dict.fromkeys(d,0)
    return -S.Rational(1,2)*(P.diff(d[i])/P).xreplace(zero)

def sector(y,n,dimension,doubled=None,singular=False):
    points,weights=np.polynomial.legendre.leggauss(n)
    grids=np.meshgrid(*([(points+1)/2]*(len(y)-1)),indexing="ij")
    wgrid=np.prod(np.meshgrid(*([weights/2]*(len(y)-1)),indexing="ij"),axis=0)
    t=grids[0]
    sizes=[np.ones_like(t)]
    for a in grids:sizes.append(sizes[-1]*a)
    den=sum(sizes)
    jac=prod_np(x**(len(y)-2-j) for j,x in enumerate(grids))
    power=len(y)+(doubled is not None)-dimension//2
    pole,fin=0.,0.
    for order in permutations(range(len(y))):
        qs=y[np.ix_(order,order)]
        F=sum(qs[i,j]*sizes[i]*sizes[j] for i in range(len(y)) for j in range(i+1,len(y)))/den**2
        mult=1. if doubled is None else sizes[order.index(doubled)]/den
        integrand=jac/den**len(y)*mult/F**power
        if singular and order[0]==doubled:
            f0=sum(qs[0,j]*prod_np(grids[1:j]) for j in range(1,len(y)))
            slope=prod_np(g**(len(y)-2-i) for i,g in enumerate(grids) if i>0)/f0**power
            pole-=np.sum(wgrid*slope)
            # F(t) = t f0 + O(t²); analytically integrate the t^-1-eps term.
            fin+=np.sum(wgrid*(integrand-slope/t+slope*np.log(f0)))
        else:
            fin+=np.sum(wgrid*integrand)
    gamma=factorial(power-1)
    # Exp[gamma_E eps] Gamma(power+eps) in MS-bar units.
    return gamma*pole,gamma*(fin+pole*sum(1/j for j in range(1,power)))

def prod_np(iterable):
    value=1.
    for x in iterable:value*=x
    return value

def test(routes):
    Y=cayley(routes)
    Y0=np.array(Y.tolist(),dtype=float)
    Yinv=Y.inv()
    weights=beta(Y)
    box6=sector(Y0,36,6)[1]
    box4=sector(Y0,40,4)[1]
    for i in range(4):
        assert angular_box_weight(routes,i)==weights[i],(routes,i)
        est6=-float(weights[i])*box6
        estp,est4=S.Integer(0),float(weights[i])*box4
        for j in range(4):
            face=[k for k in range(4) if k!=j]
            tri=Y.extract(face,face)
            est6+=float(Yinv[i,j])*sector(np.array(tri.tolist(),dtype=float),35,4)[1]
            for c,scale in low_terms(tri):
                r=float(Yinv[i,j]*c)
                estp+=Yinv[i,j]*c
                est4-=r*np.log(float(scale))
        direct6=sector(Y0,35,6,doubled=i)[1]
        pole,finite=sector(Y0,52,4,doubled=i,singular=True)
        assert abs(direct6-est6)<2e-8,(i,direct6,est6)
        assert abs(pole-float(estp))<2e-8 and abs(finite-est4)<2e-7,(i,pole,estp,finite,est4)
        print("route",i,"box coefficient",weights[i],"pole",str(estp),
              "6D agreement",abs(direct6-est6),"4D finite agreement",abs(finite-est4),flush=True)

if __name__=="__main__":
    test(((0,0,0,0),(1,0,0,0),(0,2,0,0),(0,0,3,0)))
    test(((0,0,0,0),(1,2,0,1),(-1,1,2,0),(0,1,-1,2)))
