#!/usr/bin/env python3
"""Physical standard-G0 quadratic bb source and three cubic bulk vertices."""
import json
import faulthandler
import sys
from itertools import product

import sympy as sp

from covariant_bb_g3_cubic_source_triangle import E, MC, COLORS, EXT_COLORS, compare
from covariant_bb_g2_bubble import trace3
from step13_s0ct import SModes
from check_covariant_bb_g3_cubic_source_triangle import odd
from sparse_physical_wick import SparseWick
from box_uv_log_sparse import sparse_log

Q,B,C,R=tuple(E.QSYM),tuple(E.BSYM),tuple(E.CSYM),tuple(E.BASE[16:20])
EXTERNAL=('p1','p2','p3')
PACKET=next((arg.split('=',1)[1].split(',') for arg in sys.argv if arg.startswith('--packet=')),None)
ZERO_EXTERNAL='--zero-exterior-uv' in sys.argv
TAG=('' if PACKET is None else '_'+('_'.join(PACKET)))+('_zero_ext' if ZERO_EXTERNAL else '')


class BoxModes(SModes):
    def __init__(self):
        super().__init__({'k1':(1,0,0),'k2':(1,-1,0),'k3':(1,-1,-1),'k4':(1,-1,-1),
                          'p1':(0,1,0),'p2':(0,0,1),'p3':(0,0,0)})
        assert len(E.BASE)==20
        for m,a in (('k4',-1),('p3',1)):
            self.mom[m]=tuple(x+a*E.Poly.var(i) for x,i in zip(self.mom[m],range(16,20)))
            self.momS[m]=tuple(x+a*r for x,r in zip(self.momS[m],R))
            self.mom['-'+m]=tuple(-x for x in self.mom[m])
            self.momS['-'+m]=tuple(-x for x in self.momS[m])
        if ZERO_EXTERNAL:
            assert '--ordinary-only' in sys.argv and PACKET is not None
            for m in self.modes:
                self.mom[m]=tuple(E.Poly({e:a for e,a in x.t.items() if not any(e[4:])})
                                  for x in self.mom[m])
                self.momS[m]=tuple(x.subs({p:0 for p in (*B,*C,*R)}) if hasattr(x,'subs') else x
                                   for x in self.momS[m])


def fast_show(md, poly):
    out=[]
    for m,c in poly.items():
        if not c:
            continue
        parts=[]
        for part, factor in ((c.a,1),(c.b,sp.sqrt(2))):
            for exponent,a in part.t.items():
                val=sp.Rational(a.re.numerator,a.re.denominator)
                val+=sp.I*sp.Rational(a.im.numerator,a.im.denominator)
                parts.append(val*factor*sp.Mul(*(x**i for x,i in zip(E.BASE,exponent) if i)))
        coeff=sp.Add(*parts)
        out.append({'fields':md.describe(m),'coefficient':str(coeff)})
    return out


def scalar_color(a,b,c):
    return trace3(a,b,c)-trace3(b,a,c)


def routing(md):
    S=md.S
    local=S.scale(2,S.mul(md.letter('b','k1',''),md.letter('b','-k4','')))
    edge={j:E.edge_space(md,[f'k{j}',f'-k{j}']) for j in (1,2,3,4)}
    dg={j:E.gf_derivation(md,f'k{j}','G0') for j in edge}
    cached={}
    checks={}
    def vertex(j,a,b):
        ext=EXT_COLORS[j-1]
        f=scalar_color(a[::-1],b,ext)
        assert f
        modes=(f'-k{j}',f'k{j+1}',f'p{j}')
        md.set_colour(f'k{j}',a)
        md.set_colour(f'k{j+1}',b)
        if j not in cached:
            cached[j]=S.scale(E.Exact.const(sp.Rational(1,f)),E.vertex(md,modes,('pure_gauge',)))
            checks[j]={(a,b)}
        V=S.scale(f,cached[j])
        if (a,b) not in checks[j] and len(checks[j])==1:
            # Use the full gauge-fixed vertex to test color factorization
            # on a distinct tuple; never discard opposite-mode source slots.
            assert V==E.vertex(md,modes,('pure_gauge',))
            checks[j].add((a,b))
        return V
    W=SparseWick(md,E,edge,dg)
    D=W.cross
    M=lambda j,F,G:W.cross(j,F,G,True)
    P=W.close
    routes=[]
    for a,b,c in product(COLORS,repeat=3):
        route=((a,b),(b,c),(c,a))
        fs=[scalar_color(x[::-1],y,z) for (x,y),z in zip(route,EXT_COLORS)]
        if not all(fs):
            continue
        for j,pair in enumerate(route,1):
            vertex(j,*pair)
        routes.append(fs[0]*fs[1]*fs[2])
    assert routes==[-1,-1]
    vertices=[cached[j] for j in (1,2,3)]
    if PACKET is not None:
        assert len(PACKET)==3
        vertices=[{m:v for m,v in rows.items() if md.gen(name,ext) in m}
                  for name,ext,rows in zip(PACKET,EXTERNAL,vertices)]
    v1,v2,v3=vertices
    print('vertex sizes:',[len(v) for v in vertices],flush=True)
    assert D(1,local,v1)==E.MK.cross_propagator(md,edge[1],dg[1],local,v1)
    assert M(1,local,v1)==MC.physical_heat(md,edge[1],local,v1)
    print('first edge and cubic color factorization checked',flush=True)
    p1=D(1,local,v1)
    cache={}
    total={f"mark{j}":{} for j in (1,2,3,4)}
    for j in ((0,) if "--ordinary-only" in sys.argv else (0,1,2,3,4)):
        label='ordinary' if j==0 else f'mark{j}'
        cp=E.OUT/f'physical_box_partial_{label}{TAG}.json'
        if cp.exists():
            rows=json.loads(cp.read_text())
            total[label]={tuple(md.gen(*f[:-1].split('(')) for f in row['fields']):
                          E.Exact.const(sp.sympify(row['coefficient'])) for row in rows}
            print('reloaded',label,len(total[label]),flush=True)
            continue
        slot=j if j in (1,4) else 0
        if slot not in cache:
            cache[slot]=W.cross(4,M(1,local,v1) if slot==1 else p1,v3,slot==4)
        z=cache[slot]
        print('assembled tree for',label,len(z),flush=True)
        if j in (0,2,3):
            # Compare independent successive contractions on an edge-complete shard.
            Z=dict(list(z.items())[:48])
            V=dict(list(v2.items())[:48])
            w=W.cross(2,Z,V,j==2)
            lhs=W.cross_close(2,3,Z,V,j==2,j==3)
            assert lhs==P(3,w,j==3)
            assert lhs==(S.scale(-1,edge[3].laplacian(1)(w)) if j==3 else
                         MC.physical_propagator(md,edge[3],dg[3],w))
        # Both color routes contribute -1; the two Wick conventions both
        # carry an overall minus for this topology.
        raw=W.cross_close(2,3,z,v2,j==2,j==3)
        v=S.scale(-sum(routes),E.keep_external(md,raw,EXTERNAL))
        total[label]=v
        if '--ordinary-only' in sys.argv and j==0:
            ctr=tuple((3*b+2*c+r)/4 for b,c,r in zip(B,C,R))
            log=[{'fields':md.describe(m),'coefficient':str(sparse_log(a,E.BASE,ctr))}
                 for m,a in v.items()]
            E.dump(E.OUT/f'physical_box_sparse_log{TAG}.json',log)
            print('saved sparse log for',label,flush=True)
        rows=fast_show(md,v)
        tmp=cp.with_suffix('.tmp')
        E.dump(tmp,rows)
        tmp.replace(cp)
        print('finished',label,len(v),flush=True)
    return total,len(routes),sum(len(v)-1 for v in checks.values())


def rowsym(rows):
    return {tuple(r['fields']):sp.sympify(r['coefficient']) for r in rows}


def sign_order(order):
    return (-1)**sum(order[i]>order[j] for i in range(3) for j in range(i+1,3))


def relabel(rows,order,reflect_loop=False):
    inv=[order.index(j) for j in range(3)]
    minus=sign_order(order)
    spaces=(B,C,R)
    repl={s:t for k,row in enumerate(spaces) for s,t in zip(row,spaces[order[k]])}
    if reflect_loop:
        repl.update(dict(zip(Q,(b+c+r-q for b,c,r,q in zip(B,C,R,Q)))))
    result={}
    for row in rows:
        names=[x[:-4] for x in row['fields']]
        fields=tuple(names[inv[j]]+f'(p{j+1})' for j in range(3))
        n=sum(order[i]>order[j] and odd(names[i]) and odd(names[j])
              for i in range(3) for j in range(i+1,3))
        val=sp.expand(minus*(-1)**n*sp.sympify(row['coefficient']).xreplace(repl))
        if val:
            result[fields]=val
    return result


def show(d):
    return [{'fields':k,'coefficient':str(v)} for k,v in sorted(d.items()) if v]


def run():
    md=BoxModes()
    for m,color in zip(EXTERNAL,EXT_COLORS):
        md.set_colour(m,color)
    S=md.S
    cp=E.OUT/f'covariant_bb_g3_quadratic_source_box{TAG}{"_ordinary_only" if "--ordinary-only" in sys.argv else ""}_numerators.json'
    if '--resume' in sys.argv and cp.exists():
        raw=json.loads(cp.read_text())
        n,cc=raw['internal_color_routes'],raw['explicit_color_factor_checks']
        def key(fields):
            return tuple(md.gen(*f[:-1].split('(')) for f in fields)
        total={k:{key(m):E.Exact.const(v) for m,v in rowsym(vals).items()} for k,vals in raw['numerators'].items()}
    else:
        total,n,cc=routing(md)
        raw={'internal_color_routes':n,'explicit_color_factor_checks':cc,
             'numerators':{k:fast_show(md,v) for k,v in total.items()}}
        E.dump(cp,raw)
    nums=raw['numerators']
    # On gl(2) the invariant exterior color is unique and alternating, as
    # each of the three bulk vertices is a commutator vertex.
    rev=(2,1,0)
    raw_checks=0
    if PACKET is None or PACKET==PACKET[::-1]:
        for a,b in [('ordinary','ordinary')]+[(f'mark{j}',f'mark{5-j}') for j in (1,2,3,4)]:
            compare(relabel(nums[a],rev,True),rowsym(nums[b]))
            raw_checks+=len(nums[a])
    print('raw reflection checks:',raw_checks,flush=True)
    if '--raw-only' in sys.argv or '--ordinary-only' in sys.argv:
        return
    shifts=[[0]*4,B,[x+y for x,y in zip(B,C)],[x+y+z for x,y,z in zip(B,C,R)]]
    t=E.Integrator(shifts)
    v=total['ordinary']
    integrated={k:E.show_sym(md,E.integrate_poly(S,v,getattr(t,f))) for k,f in (
                ('ordinary_log','un_log'),('ordinary_power','un_div'),('ordinary_double_power','un_div2'))}
    for j in (1,2,3,4):
        for f in ('cut_fin','cut_div'):
            d=E.integrate_poly(S,total[f'mark{j}'],lambda x:getattr(t,f)(x,j))
            integrated[f'{f}{j}']=E.show_sym(md,d)
        print('integrated edge',j,{k:len(integrated[k]) for k in (f'cut_fin{j}',f'cut_div{j}')},flush=True)
    ref_checks=0
    for a,b in [('ordinary_log','ordinary_log'),('ordinary_power','ordinary_power'),
                ('ordinary_double_power','ordinary_double_power')]+[(f'{f}{j}',f'{f}{5-j}')
                for f in ('cut_fin','cut_div') for j in (1,2,3,4)]:
        compare(relabel(integrated[a],rev),rowsym(integrated[b]))
        ref_checks+=len(integrated[a])
    measured=rowsym(integrated['ordinary_log'])
    centroid=dict(zip(Q,((3*b+2*c+r)/4 for b,c,r in zip(B,C,R))))
    for k,v in rowsym(nums['ordinary']).items():
        assert sp.Poly(v,*Q).total_degree()<=5
        lap=sum(sp.diff(v,x,2) for x in Q)
        lap2=sum(sp.diff(lap,x,2) for x in Q)
        u=sp.expand(lap2.xreplace(centroid)/192)
        assert sp.expand(u-measured.pop(k,0))==0
    assert not measured and not integrated['ordinary_power'] and not integrated['ordinary_double_power']
    summed_orders={}
    orders=((0,1,2),(0,2,1),(1,0,2))
    for order in (orders if PACKET is None else ()):
        for a in ('ordinary_log','ordinary_power','ordinary_double_power','finite_marks','power_marks'):
            dst=summed_orders.setdefault(a,{})
            # Relabel each edge separately: the same external tuple can
            # be present in several marked-edge lists.
            lists=[rows] if a.startswith('ordinary') else [
                integrated[('cut_fin' if a=='finite_marks' else 'cut_div')+str(j)] for j in (1,2,3,4)]
            for vals in lists:
                for k,v in relabel(vals,order).items():
                    dst[k]=sp.expand(dst.get(k,0)+v)
    result={**raw,'integrated_one_order':integrated,'three_order_sum':{k:show(v) for k,v in summed_orders.items()},
            'checks':{'raw_reflection':raw_checks,'integrated_reflection':ref_checks,
                      'independent_unmarked_log':len(nums['ordinary'])}}
    E.dump(E.OUT/f'covariant_bb_g3_quadratic_source_box{TAG}.json',result)
    print(result['checks'],{k:len(v) for k,v in result['three_order_sum'].items()},flush=True)


if __name__ == '__main__':
    faulthandler.dump_traceback_later(40,repeat=True)
    run()
