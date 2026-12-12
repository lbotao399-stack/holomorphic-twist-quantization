#!/usr/bin/env python3
"""Check UV rank bounds and the gauge species obstruction at full effective order five."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
W=SourceFileLoader('linear_all_rank',str(H/'replay-open-derivative-g5-nonlinear-incoming.py')).load_module()
C=W.M.C

def deg(t):return len(t.mom_slots)+len(t.hat_mom)
def fields(t):return tuple(sorted(s.f for s in t.slots))
def labels(t,ext):
    return {(t.slots[i].f,t.slots[j].f) for i,j in permutations(range(len(t.slots)),2)
            if all(s.f in ext and not s.hat for k,s in enumerate(t.slots) if k not in (i,j))}
def pairs(v,ext):
    return set().union(*(labels(t,ext) for t in v.terms))
def canline(a,b):
    return a==b and a in ('V','L') or {a,b}=={'c','cb'}
def cycle(src,seq,ext):
    live={r for l,r in pairs(src,ext) if l=='V'}
    for v in seq:live={r for l,r in pairs(v,ext) if any(canline(u,l) for u in live)}
    return 'V' in live

def main():
    p=ArgumentParser(description=__doc__);p.add_argument('output',type=Path);a=p.parse_args()
    YM=C.G.P.F.R.R
    cub,quart,gg,gh,mix,vdd=(YM.g3,YM.g4,C.M.gaugino_gluon(),C.M.ghost_gluon(),
                           C.M.mixing(),C.L.v_dd_vertex())
    rp,rm=(C.X.U.jrigid(i) for i in range(2))
    gp,gm=(C.X.U.jgauge(i) for i in range(2))
    ff,fa=(C.G.P.F.relative_sources(v) for v in (False,True))
    for typ,src in [('curvature',ff),('gluino-antifield',fa)]:
        for v in src.values():
            for t in v.terms:
                p0=t.order
                assert len(t.slots)==2+p0
                assert sum(s.f=='D' for s in t.slots)==(typ=='gluino-antifield')
                assert all(s.f in ('D','V') for s in t.slots)
                assert deg(t)==(3 if typ=='curvature' else 2)-p0
    for v,order,power,signature in (
        (cub,1,1,('V','V','V')), (quart,2,0,('V','V','V','V')),
        (gg,1,0,('L','L','V')), (gh,1,1,('V','c','cb')),
        (mix,0,1,('L','cb')), (vdd,1,0,('V','Vd','c')),
        (rp,1,0,('D','V','V')), (rm,1,0,('D','V','V')),
        (gp,1,0,('D','L','c')), (gm,1,0,('D','L','c'))):
        assert v.order==order and all(fields(t)==signature and deg(t)==power for t in v.terms),(v.name,signature)
    moments,_,_=W.E.M.V.R.settings(5)
    assert all(sum(int(x)**2 for x in moments[list(t)].sum(axis=0))>0
               for n in range(1,6) for t in combinations(range(5),n))
    expected={'source-minus':1,'rigid-plus':1,'rigid-minus':1,
              'two-gluino':1,'vector-antifield':2,'shifted-antighost':1}
    specs=(
        ('source-minus',fa,(),(cub,quart),('D','V','V','V','V')),
        ('rigid-plus',ff,(rp,),(cub,quart),('D','V','V','V','V')),
        ('rigid-minus',ff,(rm,),(cub,quart),('D','V','V','V','V')),
        ('gauge-plus',ff,(gp,mix),(cub,quart,gg,gh),('D','V','V','V','V')),
        ('gauge-minus',ff,(gm,mix),(cub,quart,gg,gh),('D','V','V','V','V')),
        ('two-gluino',ff,(gg,gg),(cub,quart,gg),('L','L','V','V','V')),
        ('vector-antifield',ff,(vdd,gg,mix),(cub,quart,gg,gh),('L','Vd','V','V','V')),
        ('shifted-antighost',ff,(gh,gg,mix),(cub,quart,gg,gh),('L','cb','V','V','V')))
    # Exact decomposition of the two rigid curvature coefficients in
    # the (weight +1, weight 0, weight -1) self-dual curvature basis.
    sig=[[np.array([z[i,j] for z in C.M.SIG]) for j in range(2)] for i in range(2)]
    def wedge(x,y):return np.outer(x,y)-np.outer(y,x)
    def column(a):
        return S.Matrix([S.Rational(complex(z).real)+S.I*S.Rational(complex(z).imag) for z in a.flat])
    u=S.Matrix.hstack(column(wedge(*sig[0])),
                      column(wedge(sig[0][0],sig[1][1])+wedge(sig[1][0],sig[0][1])),
                      column(wedge(*sig[1])))
    assert u.rank()==3
    weights=[list(u.gauss_jordan_solve(column(v.terms[0].tensor))[0]) for v in (rp,rm)]
    assert weights==[[0,S.I/4,0],[0,0,S.I/2]]
    rigid_four=Counter()
    for ch,src,seq,ext in W.four_census():
        if ch not in ('bulk-plus','bulk-minus'):continue
        assert tuple(f for f,_,_ in ext)==('D','V','V','V')
        assert 2*(1+len(seq))-4==max(map(deg,src.terms))+sum(deg(v.terms[0]) for v in seq)
        assert sum(len(v.terms[0].slots)==2 for v in seq)==0
        rigid_four[ch,len(seq)+1]+=1
    count=Counter()
    gauge=Counter()
    for family,sources,base,extras,ext in specs:
        budget=5-sum(v.order for v in base)
        seqs={seq for extra in C.L.sequences(extras,budget)
              if sum(v.order for v in extra)<=budget for seq in permutations(base+tuple(extra))}
        for seq in seqs:
            p0=5-sum(v.order for v in seq)
            for src in sources.values():
                tr=[t for t in src.terms if t.order==p0]
                if not tr:continue
                k=len(seq)+1
                if family.startswith('gauge-'):
                    assert not cycle(src,seq,ext)
                    gauge[family,k]+=1
                    continue
                le=sum(fields(v.terms[0]).count('L') for v in seq)-ext.count('L')
                assert le>=0 and le%2==0
                rank=max(map(deg,tr))+sum(deg(v.terms[0]) for v in seq)+le//2
                deficit=2*k-4-rank
                assert deficit==expected[family],(family,k,p0,deficit)
                count[family,k,deficit]+=1
    out={'scope':'All linear incoming mixed, two-gluino and gluino-antifield one-loop packets at effective g^5. Pure-vector source excluded.',
         'nonexceptional_subset_control':31,
         'rigid_curvature_coefficients_by_weights_plus_zero_minus':[list(map(str,w)) for w in weights],
         'nonlinear_rigid_effective_g4_log_words':[[*k,v] for k,v in sorted(rigid_four.items())],
         'typed_words_by_family_propagators_rank_deficit':[[*k,v] for k,v in sorted(count.items())],
         'gauge_words_excluded_by_species':[[*k,v] for k,v in sorted(gauge.items())]}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(sum(count.values()),sum(gauge.values()),flush=True)
if __name__=='__main__':main()
