"""Gaussian extraction on the holomorphic momentum plane, with no Taylor cutoff."""
from collections import defaultdict
from functools import cache
from math import comb, factorial
import sympy as sp
from vertices import DP, AN
from tensor import decode


@cache
def shifts(sig):
    n,lines,slots = sig
    assert len(lines)==n
    assert all(abs(sk)==1 for sk,_ in lines)
    assert all(weight in ('1','s') and letter in ('X','Y') for letter,weight,_,_ in slots)
    K = tuple(sum(DP.xs[j]*sk*(b*AN.bp[a]+c*AN.cp[a]) for j,(sk,(b,c)) in enumerate(lines)) for a in range(2))
    zeta = tuple(sum(sk*(1 if weight=='1' else DP.s_)*(DP.al if letter=='X' else DP.be)[a]
                     for letter,weight,sk,_ in slots) for a in range(2))
    return K,zeta


@cache
def pair(K,z,u,v):
    # v! [t^v] (t-K)^u exp(i z t)
    return sum(comb(u,j)*(factorial(v)//factorial(v-j))*(-K)**(u-j)*(sp.I*z)**(v-j)
               for j in range(min(u,v)+1))


def pol(f,j,k):
    if f=='L':
        assert k in (1,2)
        return (AN.lb0 if j==0 else AN.lb1)[k-1]
    if f=='V':
        assert k in (1,2)
        return (AN.V0 if j==0 else AN.V1)[k-1]
    if f=='LP':
        assert k==1
        return DP.PSI_LEG[j]
    assert k==0 and f in ('c','SbP','FP')
    return 1


@cache
def monomial(w,code,sig,r):
    im,u0,u1,v0,v1,b0,b1,c0,c1,g,l0,l1 = decode(w)
    assert 2*(v0+v1)+r==2*sig[0]-4
    K,zeta = shifts(sig)
    a,b = code.split('.')
    return (sp.I**im * (-1)**v1 * DP.GEN_E[g] * pol(a,0,l0) * pol(b,1,l1)
            * AN.bp[0]**b0 * AN.bp[1]**b1 * AN.cp[0]**c0 * AN.cp[1]**c1
            * pair(K[0],zeta[0],u0,v1) * pair(K[1],zeta[1],u1,v0))


def evaluate(acc, npow=1, parts=None):
    out = defaultdict(lambda: defaultdict(int))
    for (code,label,ck,sig,r,p,e,d),poly in acc.items():
        if p!=npow or (parts is not None and label not in parts):
            continue
        # 1/2 from the marked loop. n_hat = -2 epsilon.
        factor = sp.S(-2)**p * sp.sqrt(2)**e * sp.S(2)**(-1-d-r//2)
        out[code][ck,sig] += factor * sum(v*monomial(w,code,sig,r) for w,v in poly.items())
    for channel in out.values():
        for key,val in channel.items():
            channel[key] = sp.expand(val)
            assert not channel[key].has(sp.Float)
    return out
