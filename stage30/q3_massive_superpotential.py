#!/usr/bin/env python3
"""Original mass-insertion extension of one-loop pure-superpotential restoration.

This does not replace the massive BMHV fermion propagator by its physical
four-dimensional value.  All 256 ordered bilinear mass/background words
are retained, and the complete auxiliary Hessian remains present.
"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
from itertools import product
import json
from pathlib import Path

import sympy as sp

from q3_chiral_review import EPSILON,formal_word,angular_average

HERE=Path(__file__).resolve().parent


def cyclic(word):
    return min(word[j:]+word[:j] for j in range(len(word)))


def all_mass_words():
    letters=("m","y_phi","bar_m","bar_y_barphi")
    chirality={"m":"H","y_phi":"H","bar_m":"A","bar_y_barphi":"A"}
    records=[];cycles=defaultdict(lambda:sp.Integer(0));poles=defaultdict(lambda:sp.Integer(0))
    for word in product(letters,repeat=4):
        actual="".join(chirality[x] for x in word)
        averaged=angular_average(formal_word(actual))
        finite=sp.factor(-sp.diff(averaged,EPSILON).subs(EPSILON,0)/8)
        pole=-averaged.subs(EPSILON,0)/8
        degree=sum(x in ("y_phi","bar_y_barphi") for x in word)
        records.append({"original_ordered_word":word,"chirality_word":actual,
                        "scalar_field_degree":degree,"bilinear_mass_insertions":4-degree,
                        "fermion_pole":str(pole),"finite":str(finite)})
        cycles[cyclic(word)]+=finite
        poles[cyclic(word)]+=pole
    counts=Counter(row["scalar_field_degree"] for row in records)
    assert counts=={0:16,1:64,2:96,3:64,4:16}
    assert len(cycles)==70
    # Original full bosonic Hessian closed paths: two original auxiliary
    # and two scalar propagators.  Each background/mass matrix is chosen
    # independently at its original ordered position.
    edges={0:(3,"A",-1),3:(0,"H",1),1:(2,"H",-1),2:(1,"A",1)}
    boson=[]
    for start in range(4):
        for field_choices in product((False,True),repeat=4):
            at=start;word=[];weight=sp.Rational(1,8)
            for choose_field in field_choices:
                following,chiral,sign=edges[at]
                word.append(("y_phi" if choose_field else "m") if chiral=="H"
                            else ("bar_y_barphi" if choose_field else "bar_m"))
                weight*=sign;at=following
            assert at==start
            poles[cyclic(tuple(word))]+=weight
            boson.append({"start_block":start,"ordered_word":word,"pole":str(weight)})
    assert len(boson)==64
    assert all(value==0 for value in poles.values())
    # Distinct noncommuting symmetric matrices verify the full mass and
    # scalar-background polynomial, with two independent background values.
    m=sp.Matrix([[1,2],[2,-1]])
    mb=sp.Matrix([[3,-1],[-1,2]])
    y=sp.Matrix([[2,1],[1,4]])
    yb=sp.Matrix([[-2,3],[3,1]])
    assert m*mb!=mb*m and y*yb!=yb*y
    phi,phib=sp.symbols("phi bar_phi")
    matrices={"m":m,"bar_m":mb,"y_phi":phi*y,"bar_y_barphi":phib*yb}
    from_words=0
    for row in records:
        value=sp.eye(2)
        for letter in row["original_ordered_word"]:
            value=value*matrices[letter]
        from_words+=sp.sympify(row["finite"])*sp.trace(value)
    hol=m+phi*y;anti=mb+phib*yb
    from_substitution=sp.trace((hol**4+anti**4)/24
        -(hol**3*anti+hol*anti**3+hol**2*anti**2)/3
        -sp.Rational(5,12)*hol*anti*hol*anti)
    assert sp.expand(from_words-from_substitution)==0
    single_m,single_mb,single_y,single_yb=sp.symbols("m bar_m y bar_y")
    single_letters={"m":single_m,"bar_m":single_mb,
                    "y_phi":single_y*phi,"bar_y_barphi":single_yb*phib}
    single=sp.expand(sum(sp.sympify(row["finite"])*sp.prod(
        single_letters[letter] for letter in row["original_ordered_word"])
        for row in records))
    single_coefficients=[]
    for degree in range(5):
        for holomorphic in range(degree+1):
            antiholomorphic=degree-holomorphic
            coefficient=sp.factor(single.coeff(phi,holomorphic).coeff(phib,antiholomorphic))
            single_coefficients.append({"phi_degree":holomorphic,
                                        "barphi_degree":antiholomorphic,
                                        "coefficient":str(coefficient)})
    assert len(single_coefficients)==15
    return {"ordered_mass_background_words":records,
            "cyclic_finite_coefficients":[{"word":list(word),"coefficient":str(value)}
                                         for word,value in sorted(cycles.items())],
            "word_counts_by_scalar_degree":dict(sorted(counts.items())),
            "all_original_auxiliary_closed_paths":boson,
            "every_original_mass_word_pole_cancels":True,
            "noncommuting_matrix_polynomial":str(sp.expand(from_substitution)),
            "complete_one_flavour_scalar_coefficients":single_coefficients}


def full_massive_covariance():
    squared=sp.Symbol("k_squared",positive=True)
    m=sp.Matrix([[1,2],[2,-1]])
    mb=sp.Matrix([[3,-1],[-1,2]])
    zero=sp.zeros(2);one=sp.eye(2)
    hessian=sp.BlockMatrix([
        [zero,-squared*one,m,zero],
        [-squared*one,zero,zero,mb],
        [m,zero,zero,one],
        [zero,mb,one,zero],
    ]).as_explicit()
    grading=sp.diag(one,-one,-one,one)
    assert grading*hessian*grading==-hessian
    covariance=-hessian.inv()
    assert (grading*covariance*grading+covariance).applyfunc(sp.factor)==sp.zeros(8)
    assert (hessian*covariance+sp.eye(8)).applyfunc(sp.factor)==sp.zeros(8)
    labels=("phi","barphi","F","barF")
    blocks={}
    for a,b in product(range(4),repeat=2):
        value=covariance[2*a:2*a+2,2*b:2*b+2].applyfunc(sp.factor)
        blocks[f"{labels[a]}/{labels[b]}"]={
            "zero":value==zero,"matrix":[[str(v) for v in row] for row in value.tolist()]}
    expected_zero={"phi/phi","barphi/barphi","F/F","barF/barF",
                   "phi/barF","barF/phi","barphi/F","F/barphi"}
    assert {name for name,value in blocks.items() if value["zero"]}==expected_zero
    # The functional derivative with respect to an off-shell auxiliary
    # background inserts a scalar-scalar Hessian block.  Both auxiliaries
    # and their propagators are still present in this full 8x8 trace.
    variation_F=sp.zeros(8);variation_barF=sp.zeros(8)
    variation_F[:2,:2]=sp.Matrix([[2,3],[3,-1]])
    variation_barF[2:4,2:4]=sp.Matrix([[1,-2],[-2,4]])
    assert sp.trace(covariance*variation_F)==0
    assert sp.trace(covariance*variation_barF)==0
    assert sp.trace(covariance*variation_F*covariance*variation_F)==0
    assert sp.trace(covariance*variation_barF*covariance*variation_barF)==0
    assert sp.factor(sp.trace(covariance*variation_F*covariance*variation_barF))!=0
    return {"all_full_covariance_blocks":blocks,
            "general_proof":"The full original Hessian anticommutes with diag(+1,-1,-1,+1) on (phi,barphi,F,barF); so does its inverse. No auxiliary equation is used.",
            "noncommuting_mass_matrices_retained":True,
            "F_linear_and_same_chirality_quadratic_determinant_derivatives":0,
            "mixed_F_barF_derivative_retained_nonzero":True}


VERTICES={"W_aux":("F","phi","phi"),"Wbar_aux":("barF","barphi","barphi"),
          "W_yukawa":("phi","psi","psi"),
          "Wbar_yukawa":("barphi","barpsi","barpsi")}


def massive_pairings(slots,fields):
    if not slots:
        yield [];return
    first,*rest=slots
    for j,second in enumerate(rest):
        left,right=fields[first],fields[second]
        allowed=(left in ("psi","barpsi") and right in ("psi","barpsi")) or frozenset((left,right)) in (
            frozenset(("phi","barphi")),frozenset(("F","barF")),
            frozenset(("phi","F")),frozenset(("barphi","barF")))
        if allowed:
            for tail in massive_pairings(rest[:j]+rest[j+1:],fields):
                yield [(first,second)]+tail


def massive_census(external):
    count=len(external);answers=[]
    for names in product(VERTICES,repeat=count):
        fields={(v,j):kind for v,name in enumerate(names) for j,kind in enumerate(VERTICES[name])}
        for positions in product(range(3),repeat=count):
            outside=[(v,positions[v]) for v in range(count)]
            if Counter(fields[x] for x in outside)!=Counter(external):
                continue
            inside=[x for x in fields if x not in outside]
            for edges in massive_pairings(inside,fields):
                vertex_edges=sorted(tuple(sorted((a[0],b[0]))) for a,b in edges)
                expected=[(0,1),(0,1)] if count==2 else [(0,1),(0,2),(1,2)]
                if vertex_edges==expected:
                    answers.append({"vertices":names,"outside":outside,"edges":edges})
    return answers


def run():
    words=all_mass_words()
    covariance=full_massive_covariance()
    graphs={}
    zero_outputs=[("F","phi"),("F","barphi"),("barF","phi"),("barF","barphi"),
                  ("F","F"),("barF","barF"),("psi","psi"),("barpsi","barpsi")]
    zero_outputs.extend((aux,first,second) for aux in ("F","barF")
                        for first,second in (("phi","phi"),("phi","barphi"),("barphi","barphi")))
    zero_outputs.extend((fermion,fermion,scalar) for fermion in ("psi","barpsi")
                        for scalar in ("phi","barphi"))
    for external in zero_outputs:
        rows=massive_census(external)
        assert not rows,(external,rows)
        graphs["/".join(external)]=0
    nonzero={}
    for external in (("F","barF"),("psi","barpsi"),
                     ("psi","barpsi","phi"),("psi","barpsi","barphi")):
        rows=massive_census(external)
        assert rows
        nonzero["/".join(external)]=len(rows)
    return {"schema":"stage30-original-renormalizable-superpotential-mass-extension-v1",
            "superpotential":"w_i phi^i + m_ij phi^i phi^j/2 + y_ijk phi^i phi^j phi^k/6, with independent barred counterpart",
            "gauge_coupling":0,
            "original_mass_insertion_potential":words,
            "complete_auxiliary_covariance":covariance,
            "massive_original_1PI_zero_channels":graphs,
            "nonzero_massive_channels_not_discarded":nonzero,
            "linear_superpotential":"Does not enter the original Hessian. Its one-ended interaction cannot be inside a loop 1PI graph.",
            "finite_restoring_action":"Same derivative terms as chiral_quadratic.md, and minus the original local determinant polynomial in chiral_quartic.md with W_ij=m_ij+y_ijk phi^k and its independent barred counterpart. The field-independent constant is an independent vacuum normalization.",
            "scope":"Physical local one-loop pure-superpotential bulk restoration for arbitrary renormalizable W, in the original linear off-shell convention. No mixed gauge terms, composite-source normalizations, complete Q1-Q3, or use of a physically reduced massive fermion propagator.",
            "all_checks_pass":True}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args();result=run()
    text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text()==text,"massive superpotential certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"all_checks_pass":True,"ordered_mass_background_words":256,
                      "original_auxiliary_paths":64,"zero_massive_channels":len(result["massive_original_1PI_zero_channels"])}))


if __name__=="__main__":
    main()
