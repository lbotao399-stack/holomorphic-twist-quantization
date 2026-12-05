#!/usr/bin/env python3
"""Check the null specialization of the generic Stage 25 propagator."""
from collections import defaultdict
from sympy import I, Rational, expand, symbols
from probe_ff_derivative import Probe, B, p_dir

def exact(z):
    z = complex(z)
    return Rational(z.real) + I*Rational(z.imag)

def generic_specialization(engine, routing):
    by_power = defaultdict(lambda: 0)
    k = symbols("k0:4")
    h = symbols(f"h0:{engine.NE}")
    coefficients = [exact(v) for v in p_dir]
    for (m, k_exp, h_exp), arr in B.Engine.inv_sq(engine, routing).t.items():
        value = exact(arr)
        for s, e in zip(k, k_exp):
            value *= s**e
        for j, scale in enumerate(h):
            for i, coefficient in enumerate(coefficients):
                value *= (scale*coefficient)**h_exp[4*j+i]
        by_power[m] += value
    return {m:expand(value) for m,value in by_power.items() if expand(value)}

def specialized(engine, routing):
    by_power = defaultdict(lambda: 0)
    k = symbols("k0:4")
    h = symbols(f"h0:{engine.NE}")
    for (m, k_exp, h_exp), arr in engine.inv_sq(routing).t.items():
        value = exact(arr)
        for s, e in zip(k,k_exp):
            value *= s**e
        for j,scale in enumerate(h):
            value *= scale**h_exp[4*j]
        by_power[m] += value
    return {m:expand(value) for m,value in by_power.items() if expand(value)}

if __name__ == "__main__":
    count = 0
    for degree in range(4):
        eng = Probe(2,degree)
        for routing in ((1,[1,1]),(-1,[1,-1]),(1,[0,1]),(-1,[1,0]),(1,[0,0])):
            actual = specialized(eng,routing)
            assert actual == generic_specialization(eng,routing), (degree,routing)
            k = symbols("k0:4")
            h = symbols("h0:2")
            u = 2*routing[0]*sum(a*b for a,b in zip(routing[1],h))*sum(exact(a)*b for a,b in zip(p_dir,k))
            series = {1+j:expand((-u)**j) for j in range(degree+1) if j == 0 or u}
            assert actual == series, (degree,routing)
            count += 1
    print(f"{count} propagator Taylor identities passed coefficient by coefficient")
