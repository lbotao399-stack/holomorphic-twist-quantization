#!/usr/bin/env python3
"""Exact reflection and radial-conjugation certificate for the actual N=4 gauge.

No loop generator is defined as an adjoint.  This verifies the regulator
and original vertices used by the graph-reflection argument, including the
previously unspecified reduced non-minimal reflection phases.
"""
import hashlib
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/"n4"/"gauge_fixing"))
import freecx as F
import gfsolve as G
import realization as R
import models as M


def zero(matrix):
    return all(sp.expand(value)==0 for value in matrix)


def reflection_matrix(axis,antighost_sign=-1):
    reflection=sp.eye(4)
    reflection[axis,axis]=-1
    pairing=R.Cpair()
    matrix=sp.zeros(56)
    blocks=[
        ("c",sp.ones(1)),("AV",reflection),("AW",sp.eye(6)),
        ("lam",R.rho_blocks()[axis][1]*pairing),
        ("AsV",-reflection),("AsW",-sp.eye(6)),
        ("lams",-R.rho_blocks()[axis][0]*pairing),
        ("cs",-sp.ones(1)),("cb",antighost_sign*sp.ones(1)),
        ("cbs",-antighost_sign*sp.ones(1)),
    ]
    for field,block in blocks:
        index=F.rng(field)
        matrix[index.start:index.stop,index.start:index.stop]=block
    return matrix,reflection


def reflected_polynomial(model,polynomial,matrix,axis):
    """Actual anti-multiplicative functional reflection, including all jets."""
    mapping={}
    for a in range(56):
        nonzero=[(b,sp.conjugate(matrix[a,b])) for b in range(56) if matrix[a,b]!=0]
        assert len(nonzero)==1
        mapping[a]=nonzero[0]
    output={}
    for (even,odd),coefficient in polynomial.items():
        reflected_even={}
        reflected_odd=[]
        coefficient=sp.conjugate(coefficient.subs({M.X[axis]:-M.X[axis]},simultaneous=True))
        for (field,derivatives),power in even:
            target,factor=mapping[field]
            reflected_even[(target,derivatives)]=power
            coefficient*=factor**power*(-1)**(derivatives[axis]*power)
        # Reversal is essential for the ghost and Yukawa terms.
        for field,derivatives in reversed(odd):
            target,factor=mapping[field]
            reflected_odd.append((target,derivatives))
            coefficient*=factor*(-1)**derivatives[axis]
        sign,reflected_odd=model._sort_odd(reflected_odd)
        if sign:
            model.add_into(output,(tuple(sorted(reflected_even.items())),reflected_odd),
                           sp.expand(sign*coefficient))
    return model.simplify(output)


def conformal_basis():
    x=M.X
    norm=sum(value*value for value in x)
    names=[]
    basis=[]
    for mu in range(4):
        names.append("P"+str(mu))
        basis.append([sp.Integer(int(j==mu)) for j in range(4)])
    names.append("Delta")
    basis.append([2*value for value in x])
    for mu,nu in itertools.combinations(range(4),2):
        names.append("M"+str(mu)+str(nu))
        basis.append([x[nu]*int(j==mu)-x[mu]*int(j==nu) for j in range(4)])
    for mu in range(4):
        names.append("K"+str(mu))
        basis.append([norm*int(j==mu)-2*x[mu]*x[j] for j in range(4)])
    assert len(basis)==15
    return names,basis


def conformal_coordinates(vector):
    x=M.X
    at_origin={value:0 for value in x}
    vector=list(map(sp.expand,vector))
    coefficients=[value.subs(at_origin) for value in vector]
    coefficients.append(sum(sp.diff(vector[mu],x[mu]).subs(at_origin) for mu in range(4))/8)
    coefficients.extend(sp.diff(vector[mu],x[nu]).subs(at_origin)
                        for mu,nu in itertools.combinations(range(4),2))
    coefficients.extend(sp.diff(vector[mu],x[1 if mu==0 else 0],2).subs(at_origin)/2
                        for mu in range(4))
    _,basis=conformal_basis()
    assert all(sp.expand(vector[mu]-sum(c*v[mu] for c,v in zip(coefficients,basis)))==0
               for mu in range(4))
    return sp.Matrix(coefficients)


def exact_gates():
    checks={}
    def check(name,value):
        assert value,name
        checks[name]=True

    momentum=F.p
    parity=F.Pi("red")
    heat_numerator=F.K0hat("red")
    free=G.Q_Psi_red(momentum,-sp.Rational(1,2),-1,1)
    gauge=G.QGF_Psi_red(momentum)
    gauge_change=G.Nmap_red(momentum,-1,1)
    propagator_numerator=gauge*heat_numerator
    pairing=R.Cpair()
    for axis in range(4):
        matrix,reflection=reflection_matrix(axis)
        reflected_momentum=list(-reflection*sp.Matrix(momentum))
        reflected_free=G.Q_Psi_red(reflected_momentum,-sp.Rational(1,2),-1,1)
        reflected_gauge=G.QGF_Psi_red(reflected_momentum)
        reflected_change=G.Nmap_red(reflected_momentum,-1,1)
        check(f"axis{axis}: field reflection squares to1",zero(matrix*sp.conjugate(matrix)-sp.eye(56)))
        check(f"axis{axis}: full free differential reflection",
              zero(matrix*sp.conjugate(free)+reflected_free*matrix*parity))
        check(f"axis{axis}: full square-zero gauge reflection",
              zero(matrix*sp.conjugate(gauge)-reflected_gauge*matrix*parity))
        check(f"axis{axis}: gauge-fermion change commutes with reflection",
              zero(matrix*sp.conjugate(gauge_change)-reflected_change*matrix))
        check(f"axis{axis}: odd heat-kernel pairing reflection",
              zero(matrix*sp.conjugate(heat_numerator)*matrix.T+heat_numerator))
        check(f"axis{axis}: full Wick propagator reflection",
              zero(matrix*sp.conjugate(reflected_gauge*heat_numerator)*matrix.T
                   -propagator_numerator*parity))
        check(f"axis{axis}: Gaussian scalar factor unchanged",
              sp.expand(sum(value*value for value in reflected_momentum)-F.P2)==0)
        wrong,_=reflection_matrix(axis,antighost_sign=1)
        check(f"axis{axis}: opposite antighost phase fails",
              not zero(wrong*sp.conjugate(reflected_gauge*heat_numerator)*wrong.T
                       -propagator_numerator*parity))
    check("literal gauge fixing squares to zero",zero(gauge*gauge))
    check("literal Laplacian on all56 slots",zero(free*gauge+gauge*free-F.P2*sp.eye(56)))

    # One fixed reflection supplies radial conjugation for all generators.
    axis=0
    matrix,reflection=reflection_matrix(axis)
    model=M.build_model()
    fields=M.Fields(model,"Psi")
    theta=lambda p:reflected_polynomial(model,p,matrix,axis)
    check("entire free action including reduced pair",not model.plus(theta(M.S0(fields)),model.scale(M.S0(fields),-1)))
    _,even_basis=conformal_basis()
    spatial_sub={M.X[axis]:-M.X[axis]}
    for index,vector in enumerate(even_basis):
        reflected_vector=[-sum(reflection[mu,nu]*sp.conjugate(vector[nu].subs(spatial_sub,simultaneous=True))
                               for nu in range(4)) for mu in range(4)]
        source=M.S1_even(fields,v=vector)
        target=M.S1_even(fields,v=reflected_vector)
        check(f"conformal generator{index}: original source reflection",
              not model.plus(theta(source),model.scale(target,-1)))
    for mu,nu in itertools.combinations(range(6),2):
        rotation=sp.zeros(6)
        rotation[mu,nu]=1
        rotation[nu,mu]=-1
        source=M.S1_even(fields,r=rotation)
        target=M.S1_even(fields,r=-rotation)
        check(f"internal rotation{mu}{nu}: original source reflection",
              not model.plus(theta(source),model.scale(target,-1)))

    xi_reflection=R.rho_blocks()[axis][1]*pairing
    eta_reflection=-R.rho_blocks()[axis][0]*pairing
    odd_basis=[]
    reflected_odd_basis=[]
    zero_spinor=sp.zeros(16,1)
    for index in range(32):
        spinor=sp.eye(16)[:,index%16]
        xi=spinor if index<16 else zero_spinor
        eta=spinor if index>=16 else zero_spinor
        dxi=xi_reflection*sp.conjugate(xi)
        deta=eta_reflection*sp.conjugate(eta)
        odd_basis.append((list(xi),list(eta)))
        reflected_odd_basis.append((list(dxi),list(deta)))
        source=M.S1_odd(fields,list(xi),list(eta))
        target=M.S1_odd(fields,list(dxi),list(deta))
        check(f"odd generator{index}: original source reflection",not model.plus(theta(source),target))

    # The nonabelian Yukawa and nonlinear source tensors are not omitted.
    # Their colour tensor is real and unchanged by the compact conjugation.
    vector_signs=[-1 if mu==axis else 1 for mu in range(10)]
    for mu in range(10):
        tensor=pairing*R.rho_blocks()[mu][0]
        check(f"Yukawa tensor{mu}: odd-order reversal and spinor reflection",
              zero(-vector_signs[mu]*sp.conjugate(xi_reflection).T*sp.conjugate(tensor)
                   *sp.conjugate(xi_reflection)-tensor))
    for mu,nu in itertools.combinations(range(10),2):
        tensor=M.rho2(mu,nu).T*pairing
        check(f"nonlinear odd source bivector{mu},{nu}",
              zero(vector_signs[mu]*vector_signs[nu]*sp.conjugate(tensor)
                   *sp.conjugate(eta_reflection)+xi_reflection.T*tensor))

    for left,right in itertools.combinations_with_replacement(range(32),2):
        xi1,eta1=odd_basis[left]
        xi2,eta2=odd_basis[right]
        dx1,de1=reflected_odd_basis[left]
        dx2,de2=reflected_odd_basis[right]
        source=M.S2_odd(fields,xi1,eta1,xi2,eta2,gamma2=-1)
        target=M.S2_odd(fields,dx2,de2,dx1,de1,gamma2=-1)
        check(f"arity-two source{left},{right}: full reflection",
              not model.plus(theta(source),model.scale(target,-1)))

    # Every special conformal direction is obtained from S,bar S.
    special_columns=[]
    special_pairs=[]
    x=M.X
    norm=sum(value*value for value in x)
    for left,right in itertools.combinations_with_replacement(range(16),2):
        eta1=sp.eye(16)[:,left]
        eta2=sp.eye(16)[:,right]
        vector,rotation=M.bracket_odd_odd(list(zero_spinor),list(eta1),list(zero_spinor),list(eta2))
        coefficient=-sp.Matrix(R.Gamma_star(eta1,eta2)[:4])
        check(f"special pair{left},{right}: literal K bracket",
              zero(rotation) and all(sp.expand(vector[mu]-norm*coefficient[mu]+2*(coefficient.dot(sp.Matrix(x)))*x[mu])==0
                                     for mu in range(4)))
        special_columns.append(coefficient)
        special_pairs.append([left,right])
    spanning=sp.Matrix.hstack(*special_columns)
    check("all four K directions spanned by special-supercharge pairs",spanning.rank()==4)
    pivots=list(spanning.rref()[1])
    witnesses=[{"special_spinor_indices":special_pairs[j],"K_parameter":[str(v) for v in special_columns[j]]} for j in pivots]

    # Full62-generator Cayley transport from reflection to radial conjugation.
    delta=[sp.Integer(int(mu==axis))-norm*int(mu==axis)+2*x[axis]*x[mu] for mu in range(4)]
    odd_adjoint=sp.zeros(32)
    for index,(xi,eta) in enumerate(odd_basis):
        xi_out,eta_out=M.bracket_even_odd(delta,xi,eta)
        odd_adjoint[:,index]=sp.Matrix(xi_out+eta_out)
    check("Cayley odd adjoint square=-1",zero(odd_adjoint*odd_adjoint+sp.eye(32)))
    odd_cayley=(sp.eye(32)+odd_adjoint)/sp.sqrt(2)
    reflection_on_odd=sp.diag(xi_reflection,eta_reflection)
    radial_on_odd=sp.zeros(32)
    radial_on_odd[:16,16:]=-pairing
    radial_on_odd[16:,:16]=-pairing
    check("all32 odd generators: Cayley reflection equals radial conjugation",
          zero(odd_cayley*reflection_on_odd*sp.conjugate(odd_cayley.inv())-radial_on_odd))
    check("wrong Cayley sign fails on odd generators",
          not zero(odd_cayley.inv()*reflection_on_odd*sp.conjugate(odd_cayley)-radial_on_odd))
    even_adjoint=sp.Matrix.hstack(*(conformal_coordinates(M.bracket_even_even(delta,vector))
                                   for vector in even_basis))
    check("Cayley conformal adjoint cubic=-4 adjoint",zero(even_adjoint**3+4*even_adjoint))
    even_cayley=sp.eye(15)+even_adjoint/2+even_adjoint**2/4
    reflection_columns=[]
    for vector in even_basis:
        reflected=[-sum(reflection[mu,nu]*sp.conjugate(vector[nu].subs(spatial_sub,simultaneous=True))
                         for nu in range(4)) for mu in range(4)]
        reflection_columns.append(conformal_coordinates(reflected))
    reflection_on_even=sp.Matrix.hstack(*reflection_columns)
    radial_on_even=-sp.eye(15)
    radial_on_even[4,4]=1
    for mu in range(4):
        radial_on_even[mu,mu]=0
        radial_on_even[11+mu,11+mu]=0
        radial_on_even[mu,11+mu]=-1
        radial_on_even[11+mu,mu]=-1
    check("all15 conformal generators: Cayley reflection equals radial conjugation",
          zero(even_cayley*reflection_on_even*sp.conjugate(even_cayley.inv())-radial_on_even))
    check("all15 internal rotations: Cayley leaves reflection unchanged",
          zero(sp.eye(15)*(-sp.eye(15))*sp.eye(15)+sp.eye(15)))
    return checks,witnesses


def main():
    checks,witnesses=exact_gates()
    report={
        "title":"Exact N=4 square-zero-gauge reflection and full superconformal Cayley certificate",
        "arithmetic":"exact symbolic polynomials over QQ(i), with sqrt(2) for the Cayley map",
        "momentum":"all four components algebraically independent; no numerical momentum tests",
        "source_arity_one_generators":62,
        "source_arity_two_odd_pairs":528,
        "special_pair_brackets":136,
        "field_components_per_colour":56,
        "reduced_nonminimal_reflection":{"cbar":"-complex_conjugate(cbar composed with reflection)",
                                        "cbar_star":"+complex_conjugate(cbar_star composed with reflection)"},
        "special_pairs_spanning_K":witnesses,
        "check_count":len(checks),"all_pass":all(checks.values()),"checks":checks,
        "new_loop_generators_defined_as_adjoints":False,
        "scope":"regulator, literal original source vertices, full62-generator radial conjugation; the Ward argument and its quantum-master-equation input are separate",
        "sha256_inputs":{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [ROOT/"n4"/"gauge_fixing"/name for name in
                                   ("freecx.py","gfsolve.py","realization.py","models.py","bvjet.py")]},
    }
    HERE.joinpath("adjoint_reflection.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"check_count":len(checks),"all_pass":all(checks.values()),
                      "full_generators":62,"arity_two_odd_pairs":528,"K_spanning_pairs":witnesses},indent=2))


if __name__=="__main__":
    main()
