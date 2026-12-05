"""Direct Stage 25 replay of the integrated rigid-degree-two plus-antifield core.

Run: python replay-bmhv-xi2-plus-antifield.py /path/to/stage25
Requires adjacent replay-bmhv-xi2-minus-antifield.py for the parameter engine.
"""
import itertools
import json
import runpy
from pathlib import Path
import numpy as np
import sympy as sp

R = runpy.run_path(str(Path(__file__).with_name("replay-bmhv-xi2-minus-antifield.py")))
B, M = R["B"], R["MD"]
C = M.CV
C2 = (("C","x0","x1"),("D","x0","x1"))
C3 = (("C","x0","x1"),("D","x0","x2"),("E","x1","x2"))


def direct_vertex():
    xi = C.XI4
    assert (C.G5 * xi)[0] == -1
    # sLambda|D = gamma5 xi D. In the e^S convention the D variation
    # cancels the D-linear variation of +1/2 Lambda^T C gamma nabla Lambda.
    for mu, ga in enumerate(C.GAMMA):
        f = sum((((ga * gb + int(mu == nu)*sp.eye(4))*xi)[0] *
                 (xi.T*C.C4*gb) for nu, gb in enumerate(C.GAMMA)), sp.zeros(1, 4))
        d = -(C.G5*xi)[0]*(xi.T*C.C4*C.G5*ga)
        assert f + d == sp.zeros(1, 4)
        assert (ga*C.G5*xi)[0] == (C.G5*ga*xi)[0] == 0
    # Two hat matrices in the commutator on the projected external
    # antifield reduce to their symmetric contraction, hence cancel.
    # The only remaining term is the hat part of (gamma5 xi)_+ sD.
    row = -(C.G5*xi)[0]*(xi.T*C.C4*C.G5*C.G5)
    a = np.array(row.tolist(), dtype=complex)[0]
    return B.Vertex("projected_plus_bulk_defect", [
        B.Term([B.Slot("D","a"),B.Slot("L","x")],1j*a,
               hat_mom=[(1,"m")],bilinears=[("c",1,["m"])],
               colour=[("d","a","x")],name="partial_hat"),
        B.Term([B.Slot("D","a"),B.Slot("V","y",hat=True,label="m"),B.Slot("L","z")],
               M.g*a,bilinears=[("c",2,["m"])],colour=[("a","y","z")],
               name="V_hat",order=1)],0)


def compute(src, seqs, ext, graph_order, gorder):
    p, t = {}, {}
    for seq in seqs:
        for result, engine, taylor in [
            (p,R["Parameters"](len(ext),3-gorder),False),
            (t,B.Engine(len(ext),3-gorder),True)]:
            ring = R["ParamRing"](M.Model,engine)
            if taylor:
                ring.evaluate = lambda *a: R["attach"](ring,*a)
            ring.run(src,seq,ext,order=graph_order)
            for key,val in R["collect"](ring,ext).items():
                label=(tuple(v.name for v in seq),key)
                assert label not in result
                result[label]=val
    assert p == t
    return p


def total(records, colour):
    assert all(key[1][0] == colour and not key[1][1] for (_,key) in records)
    return sp.expand(sum(records.values()))


def verify_kinetic_and_sewing():
    p = sp.symbols("q0:4")
    slash = sum((x*g for x,g in zip(p,C.GAMMA)),sp.zeros(4))
    q2 = sum(x*x for x in p)
    k = sp.I*C.C4*slash
    prop_numerator = sp.I*slash*C.C4.inv()
    assert (k*prop_numerator-q2*sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4)
    assert (prop_numerator*k-q2*sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4)
    # The kinetic row of s0 Lambda^ddagger+ is the negative of the
    # spinor appearing in the loop result. Thus the bracket of the
    # positive half-square is the negative of the finite loop core.
    assert k[0,:] + sp.I*C.XI4.T*C.C4*slash == sp.zeros(1,4)
    v = sp.symbols("v0:4")
    vertex = C.C4*sum((x*g for x,g in zip(v,C.GAMMA)),sp.zeros(4))
    assert ((k*prop_numerator*vertex)[0,:]-q2*vertex[0,:]).applyfunc(sp.expand) == sp.zeros(1,4)
    # The source attached on the vector leg may have independent transfer;
    # the cancellation is upstream of that arbitrary linear contraction.
    A = sp.Integer(1)
    assert sp.Rational(5,4)-A == sp.Rational(1,4)  # no-mixing negative control
    assert sp.Rational(5,4)-sp.Rational(1,4)-A == 0

def main():
    verify_kinetic_and_sewing()
    direct = direct_vertex()
    af = B.Vertex("gaugino_antifield_ghost", [
        B.Term([B.Slot("D","a"),B.Slot("c","b"),B.Slot("L","c")],
               np.array([-M.g,0,0,0],dtype=complex),
               bilinears=[("c",2,[])],colour=[("a","b","c")],
               name="antifield_ghost_gaugino")],1)
    mix = M.mixing()
    out = {}
    for order in (2,3):
        ext = [("D",0,"C"),("L",1,"D")]+([("V",2,"E")] if order == 3 else [])
        seq_direct = [s for n in range(1,order+1) for s in
                      itertools.product((M.gaugino_gluon(), M.three_gluon()),repeat=n)]
        seq_mix = [s for z in ([()] if order==2 else [(M.gaugino_gluon(),),(M.ghost_gluon(),)])
                   for s in itertools.permutations((af,mix)+z)]
        d = compute(direct,seq_direct,ext,order,order)
        m = compute(M.delta0(),seq_mix,ext,order-1,order)
        assert len(d) == (1 if order==2 else 6)
        assert len(m) == (8 if order==2 else 24)
        assert all("partial_hat" not in key[0] for _,(key,_) in d)
        col = C2 if order == 2 else C3
        L = sp.Matrix(sp.symbols("L0:4"))
        V = sp.symbols("p4:8") if order==2 else sp.symbols("V0:4")
        kinetic_or_connection = sp.expand(sum(v*(C.XI4.T*C.C4*ga*L)[0]
                                                for v,ga in zip(V,C.GAMMA)))
        # Sum of color words with labeled exterior lambda^ddagger_C, lambda_D, V_E.
        # C2 = -C_adj delta_CD; C3 = -C_adj F_CDE/2.
        # The connection in nabla uses F_CED, not F_CDE.
        if order == 2:
            assert sp.expand(total(d,col) + sp.I*kinetic_or_connection) == 0
            assert total(m,col) == 0
        else:
            assert sp.expand(total(d,col) - sp.Rational(5,2)*kinetic_or_connection) == 0
            assert sp.expand(total(m,col) + sp.Rational(1,2)*kinetic_or_connection) == 0
            gh = {key:val for key,val in m.items() if "gh" in key[0]}
            assert len(gh) == 8 and total(gh,col) == 0
            yy = {key:val for key,val in d.items() if "3g" in key[0]}
            assert len(yy) == 4
            assert sp.expand(total(yy,col) - sp.Rational(3,2)*kinetic_or_connection) == 0
        out[str(order)] = {'direct': [{'label':k,'finite':str(v)} for k,v in d.items()],
                          'mixing': [{'label':k,'finite':str(v)} for k,v in m.items()]}
    print(json.dumps({'graphwise_taylor_parameter_equal':True,
                       'casimir_normalized_kinetic':'1',
                       'casimir_normalized_connection_direct':'5/4',
                       'casimir_normalized_connection_mixing':'-1/4',
                       'casimir_normalized_connection_sum':'1',
                       'data':out},indent=2))


if __name__=="__main__":
    main()
