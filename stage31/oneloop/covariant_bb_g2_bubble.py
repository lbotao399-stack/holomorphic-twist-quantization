#!/usr/bin/env python3
"""Stage 31 standard-gauge two-leg bubbles from the cubic bb completion."""
from itertools import permutations, product
import sympy as sp
import ol_engine as E
from step13_s0ct import SModes, MODES, LOOP
from ol_engine import Exact, Integrator, keep_external, propagate, cut

MC=E.MC
W=Exact.const(sp.Rational(1,2))


def trace3(a,b,c):
    return int(a[1]==b[0] and b[1]==c[0] and c[1]==a[0])


def source(md,modes):
    # 2 tr((ig/2)[V_{+1},V_{+2}] * fhat_linear).
    S=md.S
    def vp(d,m):
        return {(md.idx[m]*MC.NP+mu,):Exact.const(MC.SIG[mu][0,d])
                for mu in range(4) if MC.SIG[mu][0,d]}
    result={}
    for a,b,c in permutations(modes):
        x,y,z=(md.colour[m] for m in (a,b,c))
        f=trace3(x,y,z)-trace3(y,x,z)
        if f:
            p=S.mul(S.mul(vp(0,a),vp(1,b)),md.letter('b',c,''))
            result=S.add(result,S.scale(Exact.const(sp.I*f)*MC.GAUGE,p))
    return result


def run():
    md=SModes(MODES)
    S=md.S
    md.set_colour('p1',(0,1)); md.set_colour('p2',(1,0))
    colours=tuple(product(range(2),repeat=2))
    un_all,cut_all,power_all={},{},{}
    raw={}
    def acc(d,terms):
        for field,val in terms.items():
            d[field]=sp.expand(d.get(field,0)+val)
    for spec,shift in [('spec2',E.BSYM),('spec1',E.CSYM)]:
        (l1,l2),im,om=LOOP[spec]
        un={}
        cs=[{},{}]
        for a,b in product(colours,repeat=2):
            md.set_colour(l1,a);md.set_colour(l2,b)
            O=source(md,om)
            if not O:
                continue
            I=E.vertex(md,im,('pure_gauge',))
            term=propagate(md,l1,'G0',propagate(md,l2,'G0',S.mul(O,I)))
            un=S.add(un,S.scale(-W,keep_external(md,term,['p1','p2'])))
            for j,(m,n) in enumerate([(l1,l2),(l2,l1)]):
                term=propagate(md,n,'G0',cut(md,m,I,O))
                cs[j]=S.add(cs[j],S.scale(W,keep_external(md,term,['p1','p2'])))
        t=Integrator([[0,0,0,0],shift])
        acc(un_all,E.integrate_poly(S,un,t.un_log))
        entry={'unmarked_numerator':E.show(md,un)}
        for j,c in enumerate(cs,1):
            entry[f'cut{j}_numerator']=E.show(md,c)
            fin=E.integrate_poly(S,c,lambda x:t.cut_fin(x,j))
            div=E.integrate_poly(S,c,lambda x:t.cut_div(x,j))
            entry[f'cut{j}_finite']=E.show_sym(md,fin)
            entry[f'cut{j}_power']=E.show_sym(md,div)
            acc(cut_all,fin);acc(power_all,div)
        raw[spec]=entry
    m=E.free_derivation(md,['p1','p2'])
    vary=m(E.to_exact(un_all))
    out={
      'normalization':'Stage 31 G0; plus trace; exterior E01 at p1 and E10 at p2; 1/(16 pi^2)',
      'source':'2 tr((ig/2)[V_{+1}, V_{+2}] fhat_linear)',
      'per_attachment':raw,
      'source_log':E.show_sym(md,un_all),
      'free_variation_source_log':E.show(md,vary),
      'cut_finite':E.show_sym(md,cut_all),
      'cut_power':E.show_sym(md,power_all),
    }
    E.dump(E.OUT/'covariant_bb_g2_bubble.json',out)
    print({k:len(out[k]) for k in ('source_log','free_variation_source_log','cut_finite','cut_power')},flush=True)


if __name__=='__main__':
    run()
