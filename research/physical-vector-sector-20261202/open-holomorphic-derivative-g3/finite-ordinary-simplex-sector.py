"""Compiled evaluation of the existing direct simplex rule for UV-finite cycles."""
import ctypes as ct
from functools import lru_cache
from itertools import permutations
from math import factorial,fsum
import os
from pathlib import Path
import subprocess
import numpy as np

@lru_cache(None)
def library():
    here=Path(__file__).resolve().parent
    src=here/'finite-ordinary-simplex-sector.c'
    dll=here/'out/finite-ordinary-simplex-sector.so'
    dll.parent.mkdir(exist_ok=True)
    # Only compile before spawning workers to keep a single compiler invocation.
    if not dll.exists() or dll.stat().st_mtime_ns<src.stat().st_mtime_ns:
        temp=dll.with_name(dll.name+'.'+str(os.getpid()))
        subprocess.run(['cc','-O3','-fPIC','-shared',str(src),'-o',str(temp)],check=True)
        os.replace(temp,dll)
    f=ct.CDLL(str(dll)).finite_sector
    p=ct.c_void_p
    f.argtypes=[ct.c_int,ct.c_size_t,p,p,p,p,ct.c_int,p,p,ct.POINTER(ct.c_double)]
    f.restype=ct.c_double
    return f

@lru_cache(None)
def radial_nodes(order,n):
    base,weights=np.polynomial.legendre.leggauss(order)
    cube=np.array(np.meshgrid(*([(1+base)/2]*(n-1)),indexing='ij')).reshape(n-1,-1)
    cw=np.prod(np.meshgrid(*([weights/2]*(n-1)),indexing='ij'),axis=0).reshape(-1)
    y=cube**2
    y[1:]*=y[0]
    scale=1+np.sum(y,axis=0)
    x=np.vstack((np.ones_like(scale),y))/scale
    w=cw*np.prod(2*cube,axis=0)*y[0]**(n-2)/scale**n
    return x,w

def rule(P,r,terms,order,radial=False):
    n=len(r)
    assert 3<=n<=6 and max(map(sum,terms))<=2*n-5
    assert len(set(map(tuple,r)))==n
    f=library()
    route=np.asarray(r,dtype=np.float64)
    x,w=radial_nodes(order,n) if radial else P.nodes(order,n-1)
    x=np.ascontiguousarray(x); w=np.ascontiguousarray(w)
    hp=P.heat_powers(terms)
    exps=[];coef=[]
    for j,p in enumerate(hp):
        if not p:continue
        z=n-2-j
        assert 1<=z<=n-2
        for k,c in sorted(p.items()):
            exps.append((*k,z))
            zc=complex(c)*factorial(z-1)
            coef.append((zc.real,zc.imag))
    exps=np.asarray(exps,dtype=np.int32)
    coef=np.asarray(coef,dtype=np.float64)
    vals=[]
    perms=((i,j,*(k for k in range(n) if k not in (i,j))) for i,j in permutations(range(n),2)) if radial else permutations(range(n))
    for perm in perms:
        rt=np.ascontiguousarray(route[list(perm)])
        ds=np.ascontiguousarray(np.sum((rt[:,None,:]-rt[None,:,:])**2,axis=2))
        im=ct.c_double()
        re=f(n,len(w),x.ctypes.data,w.ctypes.data,rt.ctypes.data,ds.ctypes.data,
             len(exps),exps.ctypes.data,coef.ctypes.data,ct.byref(im))
        vals.append(complex(re,im.value))
    return 0j,complex(fsum(z.real for z in vals),fsum(z.imag for z in vals))
