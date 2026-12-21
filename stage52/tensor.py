"""Exact sparse products in the eight momentum components, before shifting."""
from functools import lru_cache, cache
from itertools import product
from collections import defaultdict
from vertices import INVERSE, MD, cring

# Phase uses the bottom two bits. Each momentum exponent has four bits.
# Check the total degree before every closed product to rule out carries.
STEP = tuple(1 << (2 + 4*j) for j in range(11))
GEN = STEP[8]
# Additional external legs use new digits, preserving every two-leg key.
EXTRA = tuple(1 << (2 + 4*j) for j in range(11,17))
MOM = (STEP[4:6], STEP[6:8], EXTRA[:2], EXTRA[3:5])
POL = (*STEP[9:], EXTRA[2], EXTRA[5])
UNIT = {1: (0,1), -1: (0,-1), 1j: (1,1), -1j: (1,-1)}
BRIDGE = tuple(tuple(UNIT.get(complex(2*INVERSE[mu, j])) for j in range(4)) for mu in range(4))
assert all(row.count(None) == 2 for row in BRIDGE)


def decode(w):
    return (w & 1, *[(w // step) % 16 for step in STEP])


def add(d, k, v):
    if k & 2:
        k -= 2
        v = -v
    d[k] = d.get(k, 0) + v


@cache
def component(mu, momentum):
    sk, ext = momentum
    assert len(ext) <= len(MOM)
    d = []
    for j, elt in enumerate(BRIDGE[mu]):
        if elt is None:
            continue
        phase, coeff = elt
        if sk:
            d.append((STEP[j] + phase, coeff * sk))
        if j < 2:
            for slot,mult in enumerate(ext):
                if mult:
                    d.append((MOM[slot][j] + phase, coeff * mult))
    return tuple(d)


@cache
def external(f, leg, mu):
    if f == "V":
        return tuple((POL[leg] * (j+1) + q[0], q[1])
                     for j, q in enumerate(BRIDGE[mu][:2]) if q is not None)
    if f == "L":
        return ((POL[leg] * (mu-1), 1),) if mu in (2,3) else ()
    if f == "LP":
        return ((POL[leg], 1),) if mu == 0 else ()
    raise ValueError(f)


def freeze(matrix):
    return tuple((i,j,tuple((k,v) for k,v in d.items() if v)) for (i,j),d in matrix.items() if any(d.values()))


@lru_cache(maxsize=8192)
def vertex(term, left, right, assigned, momenta, basis=None):
    """Arguments are in the local slot order. Left and right follow the trace."""
    extfn = external if basis is None else basis.external
    momfn = component if basis is None else basis.component
    slots = term.slots
    axes = [j for j,s in enumerate(slots) if s.axis()]
    pos = {s:i for i,s in enumerate(axes)}
    ext = [(cring.fkey(slots[j]), leg, pos[j]) for j,leg in assigned if j in pos]
    shift = term.shift + len(momenta) + sum(f == 'V' for f,_,_ in ext)
    mat = defaultdict(dict)
    for idx, v, im in term.entries:
        i = idx[pos[left]] if left in pos else 0
        j = idx[pos[right]] if right in pos else 0
        w = int(im) + (GEN * idx[-1] if getattr(term, 'genE', False) else 0)
        factors = [extfn(f, leg, idx[a]) for f,leg,a in ext]
        factors.extend(momfn(idx[len(axes)+a], m) for a,m in enumerate(momenta))
        for z in product(*factors):
            k, coeff, phase = w & ~3, v, w & 1
            for dw, dv in z:
                k += dw & ~3
                phase += dw & 1
                coeff *= dv
            # A single primitive may have more than one factor of i.
            sign, phase = divmod(phase % 4, 2)
            add(mat[i,j], k | phase, -coeff if sign else coeff)
    return shift, freeze(mat)


@cache
def propagator(field, hatted, branch, transpose, momentum, basis=None):
    """Use the momentum at the earlier Wick slot. The final edge closes the trace."""
    momfn = component if basis is None else basis.component
    if field != 'L':
        dim = 4 if field == 'V' and not hatted else 1
        assert field in ('S','Sb','F','Fb','D','c','cb','V')
        coeff = -1 if field in ('F','Fb','D','cb') else 1
        return 0, tuple((i,i,((0,coeff),)) for i in range(dim))
    mat = defaultdict(dict)
    for i,j in product(range(4), repeat=2):
        u, v = (j,i) if transpose else (i,j)
        if branch:
            q = -1j * MD.G5CI[i,j] * momentum[0]
            if q:
                add(mat[u,v], *UNIT[q])
        else:
            for mu in range(4):
                q = -1j * MD.GCI[mu,i,j]
                if q:
                    phase, val = UNIT[q]
                    for k, coeff in momfn(mu, momentum):
                        add(mat[u,v], k + phase, coeff * val)
    return int(not branch), freeze(mat)


def multiply(a, b, last=False):
    out = defaultdict(dict)
    for i,j,au in a:
        for r,s,bv in b:
            if j != r or (last and i != s):
                continue
            d = out[i,s]
            for x,u in au:
                for y,v in bv:
                    add(d, x+y, u*v)
    return freeze(out)


def contract(verts, edges, degree):
    assert degree < 16
    blocks = [m for pair in zip(verts,edges,strict=True) for m in pair]
    shift = sum(d for d,_ in blocks)
    if not all(m for _,m in blocks):
        return shift, {}
    # Prefer the sparsest cut. Coefficients commute after Wick signs are fixed.
    start = min(range(len(blocks)), key=lambda i: len(blocks[i][1]))
    blocks = blocks[start:] + blocks[:start]
    acc = blocks[0][1]
    for k in range(1,len(blocks)):
        acc = multiply(acc, blocks[k][1], k+1 == len(blocks))
        if not acc:
            return shift, {}
    tr = {}
    for i,j,row in acc:
        assert i == j
        for x,v in row:
            add(tr,x,v)
    return shift, {k:v for k,v in tr.items() if v}
