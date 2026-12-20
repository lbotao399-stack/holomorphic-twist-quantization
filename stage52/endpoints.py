"""Direct integration by differentiating the divided difference. No cell IBP."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys
import sympy as sp
from compare import NC, NT, DP, CR, sweep, evaluate, ALL_CHANNELS, INPUTS

A,R,X,Y = sp.symbols('A R X Y')
b,c = NC.B,NC.C
det = b[0]*c[1]-b[1]*c[0]
# X=i(alpha-beta).b, Y=i(alpha-beta).c
offset = ((c[1]*X-b[1]*Y)/(sp.I*det), (b[0]*Y-c[0]*X)/(sp.I*det))
SUB = {DP.al[j]:DP.be[j]+offset[j] for j in range(2)}


@cache
def corner(cell,i,j):
    """Coefficient of each exponential in int y_C^i y_W^j exp(A y_C + R y_W)."""
    assert cell in ('T1','T2')
    out = {}
    for tag,left,right,fn in (('Z',0,0,1/(A*R)), ('C'+cell[1],1,0,1/(A*(A-R))),
                              ('W',0,1,1/(R*(R-A)))):
        for _ in range(i):
            fn = sp.diff(fn,A)+left*fn
        for _ in range(j):
            fn = sp.diff(fn,R)+right*fn
        out[tag] = sp.cancel(fn.subs({A:X if cell=='T1' else Y,R:X+Y}))
    return out


def differences(dr,hk):
    acc = defaultdict(int)
    for key in sorted(set(dr)|set(hk), key=str):
        delta = sp.expand(dr.get(key,0)-hk.get(key,0))
        if not delta:
            continue
        net,letters,cell = key
        dens = sp.cancel(delta.subs(SUB))
        if cell in ('P1','P2'):
            acc[net,letters,'C'+cell[1]] += dens
        else:
            for (i,j),coefficient in sp.Poly(dens,NC.YC,NC.YW).terms():
                for tag,w in corner(cell,i,j).items():
                    acc[net,letters,tag] += coefficient*w
    bad = {k:sp.expand(sp.together(v).as_numer_denom()[0]) for k,v in acc.items()}
    return len(acc),{k:v for k,v in bad.items() if v}


def densities(x,y,channels,acc,parts=None):
    pre = evaluate(acc,parts=parts)
    live = [code for code in channels if any(pre[code].values())]
    for code in live:
        for (_,sig),P in pre[code].items():
            if P:
                assert not DP.exponent(sig).has(DP.s_)
    return NC.dr_densities("gen",x,y,live,prefactors=lambda code:(CR.parse_channel(code),pre[code]))


def zero_jet(density):
    """Zeroth coefficient of the insertion exponentials."""
    out = defaultdict(int)
    for (net,l,cell),e in density.items():
        p = sp.expand(e.subs({v:0 for v in (*DP.al,*DP.be)}))
        if cell in ('P1','P2'):
            out[net,l] += p
        else:
            for (i,j),coef in sp.Poly(p,NC.YC,NC.YW).terms():
                out[net,l] += coef*sp.Rational(factorial(i)*factorial(j),factorial(i+j+2))
    return {k:sp.expand(v) for k,v in out.items() if sp.expand(v)!=0}


def record(x,y):
    channels = ALL_CHANNELS
    acc = sweep(x,y,channels,Counter())
    dr = densities(x,y,channels,acc)
    hkc = sorted({'.'.join('L' if f=='c' else f for f in s.split('.')) for s in channels})
    hk = NC.hk_densities(x,y,hkc,['P'])
    n,bad = differences(dr,hk)
    assert not bad,(x,y,bad)
    assert zero_jet(dr)==zero_jet(hk)
    terms = {}
    for part in sorted({k[1] for k in acc if k[5]==1}):
        components = densities(x,y,channels,acc,[part])
        if any(sp.expand(v)!=0 for v in components.values()):
            terms[part] = components
    if (x,y) in (('c','f'),('f','c')):
        assert set(terms)=={'E','E_mix'}
        for component in terms.values():
            assert zero_jet(component)=={k:sp.expand(v/2) for k,v in zero_jet(hk).items()}
            assert differences(component,hk)[1]
    if (x,y) in (('phib:P','Psi:P'),('Psi:P','phib:P')):
        assert set(terms)=={'DB'} and zero_jet(terms['DB'])
        assert differences({},hk)[1]
    rows = []
    for key in sorted(set(dr)|set(hk)|set().union(*(set(d) for d in terms.values())),key=str):
        entry = {p:str(sp.expand(d[key])) for p,d in terms.items() if sp.expand(d.get(key,0))!=0}
        assert sp.expand(dr.get(key,0)-sum(d.get(key,0) for d in terms.values()))==0
        if not entry and not sp.expand(hk.get(key,0)):
            continue
        (factors,deltas),letters,cell = key
        rows.append(dict(network=factors,deltas=deltas,
                         output=[str(letter) for letter,k in zip(NT.LETTERS,letters) for _ in range(k)],
                         cell=cell,BMHV=entry,HK=str(sp.expand(hk.get(key,0)))))
    print(x,y,'densities',len(rows),'mechanisms',','.join(terms) or '-','corner differences checked',n,flush=True)
    return rows,n


def main():
    data = {}
    total = 0
    for x,y in product(INPUTS,repeat=2):
        rows,n = record(x,y)
        data[x+' '+y] = rows
        total += n
    artifact = json.dumps(data,indent=1,sort_keys=True)+'\n'
    if len(sys.argv)==2:
        Path(sys.argv[1]).write_text(artifact)
    else:
        assert Path(__file__).with_name('densities.json').read_text()==artifact
    print('all exact, corner differences',total)


if __name__=='__main__':
    main()
