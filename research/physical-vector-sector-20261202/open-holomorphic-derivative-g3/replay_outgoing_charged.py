#!/usr/bin/env python3
"""Replay the two-quantum-leg outgoing Cartan source in ordinary gauge.

Use the pinned Stage 36 momentum/field and orientation normalization.
Compare each ring sequence, momentum monomial and hat tag separately.
"""
from collections import defaultdict
import json
import probe_ff_derivative as P

R, B, L, S = P.R, P.B, P.L, P.S
MD = R.MD
COLORS = dict(zip("ABCDEH", (0, 1, 2, 2, 2, 2)))
EXT = [("L", (0, 0, 0), "C"), ("V", (0, 1, 0), "D"), ("V", (0, 0, 1), "E")]
POWERS = {(0,0,0,0,n,0,0,0,2-n,0,0,0): (n,2-n) for n in range(3)}
CHARGED = [("H", "_pair_left", "_charge"), ("H", "_pair_right", "_charge")]

def rigid_full():
    raw = MD.product(MD.spinor_component(2, "_fermion_color"),
                     MD.f_part("_curv1_color"), "fermion-curv")
    both = MD.product(raw.terms, MD.f_part("_curv2_color"), "fermion-curvs")
    terms=[]
    for x in both.terms:
        for A,Bb,sign in [("A","B",1),("B","A",-1)]:
            col=[*x.colour,(A,"_fermion_color","_curv1_color"),
                 ("d",Bb,"_curv2_color")]
            terms.append(B.Term(x.slots,-2*sign*x.tensor,x.mom_slots,
                         x.hat_mom,x.bilinears,col,name=x.name,order=x.order+1))
    return B.Vertex("outgoing_tree",terms,0)



def gauge_full():
    terms = []
    for site, sign in (("A",1),("B",-1)):
        for kind in ("partial","connection"):
            _, op = R.sources(site,kind,0)
            for mark in ("A","B"):
                marked = []
                for x in op.terms:
                    color=[tuple("_open_color" if v==mark else v for v in z) for z in x.colour]
                    marked.append(B.Term(x.slots,x.tensor,x.mom_slots,x.hat_mom,x.bilinears,
                                         color,name=x.name,order=x.order))
                product=MD.product(MD.ghost_c("_classical_ghost"),marked,"gauge-var")
                for x in product.terms:
                    color=[*x.colour,(mark,"_classical_ghost","_open_color")]
                    terms.append(B.Term(x.slots,-sign*x.tensor,x.mom_slots,x.hat_mom,
                                        x.bilinears,color,name=x.name,order=x.order+1))
    return B.Vertex("classical_gauge_output",terms,0)



def rigid_pairs():
    # Stage 36 factors: -2 from tf g/2 and two i/2 curvature letters.
    yield "curvature spectator", 2, -2, (
        MD.spinor_component(2, "_pair_left"), MD.f_part("_pair_right"),
        MD.f_part("H")[:1])
    yield "gluino spectator", 0, 2, (
        MD.spinor_component(2, "H"), MD.f_part("_pair_left"),
        MD.f_part("_pair_right"))

def ghost_pairs():
    # The ordinary BRST sign in the engine is minus the adjoint action.
    active = (R.derivative(MD.f_part("_pair_right"), 0)
              + R.connection(MD.f_part, "_pair_right", 0))
    yield "curvature spectator", 2, 1, (
        MD.ghost_c("_pair_left"), active, MD.f_part("H")[:1])

def make_pairs(specs):
    terms, owners = [], {}
    for name, spectator, coefficient, factors in specs:
        # Preserve the original Grassmann order (one fermionic first factor).
        for first in factors[0]:
            for second in factors[1]:
                pair = MD.product([first], [second], "pair")
                for third in factors[2]:
                    product = MD.product(pair.terms, [third], "pair")
                    for t in product.terms:
                        term = B.Term(t.slots, coefficient*t.tensor, t.mom_slots,
                                      t.hat_mom, t.bilinears, [*t.colour, *CHARGED],
                                      name=name, order=t.order+1)
                        n0, n1, n2 = map(lambda x:len(x.slots), (first, second, third))
                        owners[id(term)] = ((0,)*n0+(1,)*n1+(2,)*n2, spectator)
                        terms.append(term)
    return B.Vertex("charged pairs", terms, 0), owners

class ChargedRing(L.P.PDRing):
    def __init__(self, eng, owners):
        super().__init__(MD.Model, eng)
        self.owners = owners

    def evaluate(self, terms, legs, lines, assign, externals, results):
        if self.owners:
            owner, spectator = self.owners[id(terms[0])]
            if sorted(owner[j] for j in legs[0]) != [i for i in range(3) if i != spectator]:
                return
        color = self.colour(terms, lines, assign, externals)
        if color is not None and P.su2(color[1], COLORS):
            super().evaluate(terms, legs, lines, assign, externals, results)

def collect(vertex, owners, seq):
    ring = ChargedRing(P.Probe(3,2), owners)
    ring.run(vertex, seq, EXT, order=3)
    results = defaultdict(lambda: S.S.Zero)
    for (terms,_), data in ring.store.items():
        for ck, coeffs in data.items():
            color = P.su2(ck, COLORS)
            for exp, powers in POWERS.items():
                for hats, arr in coeffs.get(exp,{}).items():
                    value = L.num(P.v_dir @ arr[2] @ P.v_dir)
                    results[(terms[0], powers, hats)] += color*value
    return {k:v for k,v in results.items() if v}

def total(results):
    out = defaultdict(lambda: S.S.Zero)
    for (_, powers, hats), value in results.items():
        out[(powers, hats)] += value
    return {k:v for k,v in out.items() if v}

def main(mode):
    R.enable_scaled_angular()
    P.Probe.uv = R.uv_scaled
    ghost = mode == "gauge"
    vertex, owners = make_pairs(ghost_pairs() if ghost else rigid_pairs())
    full = gauge_full() if ghost else rigid_full()
    opts = {"extra": MD.mixing()} if ghost else {}
    out, summed = [], defaultdict(lambda: S.S.Zero)
    for seq in L.sequences(R.R.ORD, 2, **opts):
        if sum(v.order for v in seq)>2:
            continue
        labels = tuple(v.name for v in seq)
        got = collect(vertex, owners, seq)
        expected = total(collect(full, {}, seq))
        assert total(got) == expected, (labels, got, expected)
        for key, value in expected.items():
            summed[key] += value
        out.append([labels, [[name, power, hat, str(value)]
                             for (name,power,hat),value in sorted(got.items())]])
        print(labels, got, flush=True)
        (L.OUT/f"outgoing-charged-{mode}.json").write_text(json.dumps(out,indent=2)+"\n")
    Q = S.Rational
    target = ({((1,1),0): Q(5,2), ((1,1),1): Q(7,12)} if ghost else
              {((1,1),0): -Q(5), ((1,1),1): -Q(5,12),
               ((0,2),1): Q(1,12), ((2,0),1): Q(1,12)})
    assert {key: value for key, value in summed.items() if value} == target
    if not ghost:
        # Independent ordinary-gauge Ward check, keeping the vector of
        # momentum zero as an external insertion.
        for degree in ((0,2), (2,0)):
            assert summed[degree,0] == 0
    print(mode, len(out), "sequence comparisons passed", target, flush=True)


if __name__ == "__main__":
    import sys
    for mode in sys.argv[1:] or ("rigid","gauge"):
        main(mode)
