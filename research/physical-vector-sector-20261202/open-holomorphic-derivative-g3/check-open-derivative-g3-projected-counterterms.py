#!/usr/bin/env python3
"""Separate input, action and output pole subtractions at the open g^3 probe."""
from pathlib import Path
from importlib.machinery import SourceFileLoader
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
B=SourceFileLoader("open_bulk",str(H/"replay-open-derivative-g3-ordinary-bulk.py")).load_module()
G,M,L=B.N.G,B.M,B.L

def read(n):
    return json.loads((H/f"out/{n}.json").read_text())

def main():
    p,q,r=map(np.array,G.MOM)
    lam,v,w=map(np.array,G.POL)
    A,Bc,C,D,E=G.COLOR
    aliases={"V":"V","D":"lambda^antifield"} # D labels the inert source antifield, not the auxiliary field
    source=(op for anti in (False,True) for op in G.P.F.relative_sources(anti).values())
    support={aliases[slot.f] for op in source for term in op.terms for slot in term.slots}
    assert support=={"V","lambda^antifield"}
    # Every canonical conjugate of a source variable is absent from the
    # pinned restoring action; it depends on the same polarization.
    opposite={"V":"V^antifield","lambda^antifield":"lambda"}
    assert not ({opposite[v] for v in support}&set(support))
    bulk=read("open-relative-g3-ordinary-bulk")
    tree=bulk["tree"]
    z=(p+r)
    fp=M.f_part()[0].tensor@z
    vals=[B.tree(False,(z,q),(row,v),(Bc,D),("V","V"),0,(A,Bc))["partial"]
          for row in np.eye(4)]
    sr,el=map(S.sympify,(tree["sews"]["rigid"],tree["sews"]["Euler"]))
    assert vals==[S.expand(sr*L.num(k)) for k in fp]
    assert el==B.tree(True,(z,q),(1,v),(Bc,D),("D","V"),0,(A,Bc))["partial"]
    gg=M.gaugino_gluon().terms[0]
    T=gg.tensor
    # Ordering is (Euler spinor, vector, exterior spinor); the two Majorana
    # slot permutations have cancelling Grassmann and color signs.
    e=B.N.C.OUT.O.eps((Bc,E,C))
    cubic_euler=S.expand(el*L.num(((T[1,:,:]+T[:,:,1].T)@lam)@w)*e)
    assert cubic_euler==(11-3*S.I)/2
    rigid=sum(S.sympify(x) for x in tree["V"].values())
    kinetic=sum(S.sympify(x) for x in tree["D"].values())
    assert rigid==-S.Rational(29,2)-S.I/2 and kinetic==7+3*S.I

    # Rebuild the actual local action counterterm from the pinned g, V,
    # V-antifield and gluino rescalings, not the negative of the bulk sum.
    a=S.Symbol("a") # one unit g^2 C_adj/(4*pi)^2 times the MS-bar pole factor
    Z={"g":1-3*a/2,"V":1+a/2,"Vd":1-a/2,"lambda":1-a/2}
    def ct(coef,slots):
        return S.expand(coef*S.prod(Z[x] for x in slots)).coeff(a)*2 # C_adj=2
    action={"two_point_rigid":ct(rigid,("Vd","lambda")),
            "two_point_euler":ct(kinetic,("lambda","lambda")),
            "three_point_euler":ct(cubic_euler,("g","V","lambda","lambda")),
            "three_point_rigid":S.S.Zero} # no local V^antifield lambda V seed
    check_cross=[S.sympify(v["sewn_bulk"][0]) for k,v in bulk["three_point"].items() if k.startswith("Euler")]
    assert S.expand(sum(check_cross)+action["three_point_euler"])==0
    assert S.expand(S.sympify(bulk["two_point"][0])+action["two_point_euler"]+action["two_point_rigid"])==0
    assert all(S.sympify(v["sewn_bulk"][0])==0 for k,v in bulk["three_point"].items() if k.startswith("rigid"))
    act=S.expand(sum(action.values()))

    early=read("open-relative-g3-incoming-generic-probe-amplitudes")["family"]
    additional=json.loads((H/"out/open-relative-g3-additional-upper/summary.json").read_text())["additional"]
    nonlinear=read("open-relative-g3-nonlinear-lower")["rows"]
    out=read("open-relative-g3-outgoing-generic-probe-amplitudes")["family"]
    graph_sets={"input_linear_early":early,"input_linear_additional":additional,
                "input_nonlinear":nonlinear,"outgoing":out}
    poles={n:{k:S.sympify(v["pole"]) for k,v in vals.items()} for n,vals in graph_sets.items()}
    totals={n:S.expand(sum(vals.values())) for n,vals in poles.items()}
    pin=S.expand(sum(v for k,v in totals.items() if k.startswith("input")))
    pout=totals["outgoing"]
    strict_bracket=S.expand(act-pin+pout)
    assert strict_bracket==0
    assert pin==-S.Rational(205,24)-S.I*35/8
    assert pout==-S.Rational(37,24)-S.I*43/8

    eps,c=S.symbols("epsilon MS_constant")
    alpha,beta,gamma=S.symbols("alpha_input alpha_action alpha_output")
    # Uniform physical projection: all sewings use barred tensor components,
    # fixed 4x4 Majorana matrices, and ordinary finite SU(2) color sums.
    # The graph coefficients are exactly independent of epsilon.
    local=S.cancel((-pin*(1-2*eps*alpha)+act*(1-2*eps*beta)+pout*(1-2*eps*gamma))*(1/eps+c))
    finite=S.limit(local,eps,0).expand()
    assert finite==S.expand(2*(alpha*pin-beta*act-gamma*pout))
    assert S.expand(finite.subs({alpha:gamma,beta:gamma}))==0
    bare=read("open-relative-g3-upper-hats")["assembly"]
    s1=S.expand(S.sympify(bare["summed_ordinary_finite"])+strict_bracket)
    assert s1==-S.Rational(77,12)-6*S.I
    print("input and output residues",pin,pout)
    print("action pole counterterm",act,action)
    print("strict projected MS-bar bracket",strict_bracket)
    print("restoring action direct bracket",0)
    print("finite shift of lifted counterterms",finite)
    print("same projected representative, literal relative two-b",S.expand(-s1/4))
    dest=H/"out/open-relative-g3-projected-counterterms.json"
    dest.write_text(json.dumps(dict(action_ct={k:str(v) for k,v in action.items()},
        graph_poles={k:{j:str(v) for j,v in row.items()} for k,row in poles.items()},
        graph_totals={k:str(v) for k,v in totals.items()},bare_input_pole=str(pin),bare_output_pole=str(pout),
        total_action_ct_pole=str(act),strict_barred_ct_bracket="0",finite_restoring_action_direct_bracket="0",
        finite_scalar_lift_bookkeeping=str(finite),projected_1pi_s1_signed_source=str(s1),
        projected_1pi_s1_literal_bb=str(S.expand(-s1/4))),indent=2)+"\n")

if __name__=="__main__":main()
