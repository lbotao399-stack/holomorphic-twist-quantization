#!/usr/bin/env python3
"""Sparse exact ordinary UV-log map for a four-edge box of loop degree <=5."""
from math import prod
import sympy as sp


def sparse_log(coef, base, centroid):
    """Coefficient of the scalar proper-time logarithm after Gaussian contraction."""
    ans=sp.Integer(0)
    for part,extension in ((coef.a,1),(coef.b,sp.sqrt(2))):
        for exponents,value in part.t.items():
            loops=exponents[:4]
            d=sum(loops)
            assert d<=5
            if d<4:
                continue
            a=sp.Rational(value.re.numerator,value.re.denominator)
            a+=sp.I*sp.Rational(value.im.numerator,value.im.denominator)
            exterior=prod(v**n for v,n in zip(base[4:],exponents[4:]) if n)
            for j in range(4):
                for k in range(4):
                    remain=list(loops)
                    pref=remain[j]*(remain[j]-1)
                    remain[j]-=2
                    if not pref:
                        continue
                    pref*=remain[k]*(remain[k]-1)
                    remain[k]-=2
                    if not pref:
                        continue
                    assert min(remain)>=0 and sum(remain)<=1
                    ans+=extension*a*exterior*pref*prod(v**n for v,n in zip(centroid,remain) if n)
    return sp.expand(ans/192)
