#!/usr/bin/env python3
"""Original one-Yukawa derivative outputs of phi^i completed-psi_+^j.

Literal Majorana source and partner bubbles, independent original
action-breaking bubbles, and their full continued momentum integrals.
No auxiliary equation, external momentum restriction, or spinor trace
is used to replace an open output.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q1_gauge_matter_source as GRAPHS
OPEN,CV=GRAPHS.OPEN,GRAPHS.CV


def sign(order):
    return (-1)**sum(a>b for j,a in enumerate(order) for b in order[j+1:])


def census():
    vertices={"holomorphic_yukawa":("P","M","M"),
              "antiholomorphic_yukawa":("Pb","M","M"),
              "holomorphic_auxiliary":("F","P","P"),
              "antiholomorphic_auxiliary":("Fb","Pb","Pb")}
    ordinary={name:list(GRAPHS.cycles((("P","M"),vertex),("M",))) for name,vertex in vertices.items()}
    assert {name:len(rows) for name,rows in ordinary.items() if rows}=={"antiholomorphic_yukawa":2}
    partner={name:list(GRAPHS.cycles((("M","M"),vertex),("P",) if name.startswith("holomorphic") else ("Pb",))) for name,vertex in vertices.items()}
    assert {name:len(rows) for name,rows in partner.items() if rows}=={"holomorphic_yukawa":2,"antiholomorphic_yukawa":2}
    defects={"holomorphic_scalar_derivative":("P","Pb","M"),
             "antiholomorphic_scalar_derivative":("Pb","Pb","M"),
             "holomorphic_three_fermions":("M","M","M")}
    raw={name:list(GRAPHS.cycles((("P","M"),vertex),("P",) if name=="holomorphic_scalar_derivative" else ("Pb",))) for name,vertex in defects.items()}
    assert {name:len(rows) for name,rows in raw.items() if rows}=={"holomorphic_scalar_derivative":1,"antiholomorphic_scalar_derivative":2}
    auxiliary_source={name:list(GRAPHS.cycles((("P","FbA"),vertex),("P",))) for name,vertex in vertices.items()}
    auxiliary_partner={name:list(GRAPHS.cycles((("M","FbA"),vertex),("P",))) for name,vertex in vertices.items()}
    assert all(not rows for rows in auxiliary_source.values())
    assert all(not rows for rows in auxiliary_partner.values())
    return {"ordinary_source_pools":ordinary,"classical_two_fermion_partner_pools":partner,
            "original_action_breaking_pools":raw,"explicit_auxiliary_source_pools":auxiliary_source,
            "auxiliary_antifield_partner_pools":auxiliary_partner,
            "surviving_original_matchings":9,
            "classical_scalar_partner_tadpole":"The two free contractions of phi^i barphi_m barphi_n leave a scalar tadpole independent of the external momentum. Its second momentum derivative is identically zero; the massless tadpole itself vanishes in DR.",
            "direct_bulk_bracket":"A bracket with the original bilinear source retains at least one of its fields or its external auxiliary antifield. At one Yukawa coupling it cannot give a single scalar with two external derivatives. The original gaugeless supersymmetry antifield vertices have one quantum endpoint and give no loop1PI contribution to this output."}


def replay(hats,state_number):
    hat=OPEN.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    left=sp.kronecker_product((sp.eye(4)+CV.G5)/2,sp.eye(hs));right=sp.eye(charge.rows)-left
    source_plus=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    source_minus=sp.kronecker_product(sp.eye(4)[1,:],state.T)
    xi=sp.kronecker_product(CV.XI4,state)
    hol=charge*left/2;anti=-charge*right/2
    ordinary_vertices=(("P","M"),("Pb","M","M"))
    ordinary_rows=list(GRAPHS.cycles(ordinary_vertices,("M",)))
    partner_vertices=(("M","M"),("Pb","M","M"))
    partner_rows=list(GRAPHS.cycles(partner_vertices,("Pb",)))
    ordinary=[];records=[];entries=0
    for momentum,g in enumerate(gamma):
        propagator=-sp.I*g*charge.inv()
        total=sp.zeros(1,charge.rows)
        for row in ordinary_rows:
            external=next(slot for slot in row["external_slots"] if slot[0]==1 and slot[1] in (1,2))
            internal=1 if external[1]==2 else 2
            permutation=[0,internal,external[1]]
            matrix=anti if internal==1 else anti.T
            total+=sign(permutation)*source_plus*propagator*matrix
            if momentum==0:records.append({"family":"ordinary_antiY_source","internal_pairs":row["internal_pairs"],"odd_permutation":permutation,"Wick_sign":sign(permutation),"Majorana_half":"1/2"})
        expected=sp.I*source_plus*g*right
        assert total==expected
        if momentum>=4:assert total==sp.zeros(1,charge.rows)
        ordinary.append(total);entries+=charge.rows

    partner={"holomorphic":sp.zeros(len(gamma)),"antiholomorphic":sp.zeros(len(gamma))}
    # Source-factor routing: the psi_- produced from the original phi
    # carries p-k; the original source psi_+ carries k.  Put r=k-p.
    # P(p-k)=+i slash(r) C^-1, P(k)=-i slash(k) C^-1.
    for first,second in product(range(len(gamma)),repeat=2):
        first_prop=sp.I*gamma[first]*charge.inv()
        second_prop=-sp.I*gamma[second]*charge.inv()
        for name,vertex in (("holomorphic",hol),("antiholomorphic",anti)):
            actual=sp.Integer(0)
            for row in partner_rows:
                first_end=next(b if a==(0,0) else a for a,b in row["internal_pairs"] if (0,0) in (a,b))
                second_end=next(b if a==(0,1) else a for a,b in row["internal_pairs"] if (0,1) in (a,b))
                permutation=[0,first_end[1]+1,1,second_end[1]+1]
                matrix=vertex if first_end[1]==1 else vertex.T
                actual+=sign(permutation)*(source_minus*first_prop*matrix*second_prop.T*source_plus.T)[0]
                if first==second==0:records.append({"family":name+"_two_fermion_partner","internal_pairs":row["internal_pairs"],"odd_permutation":permutation,"Wick_sign":sign(permutation),"Majorana_half":"1/2"})
            chiral=left if name=="holomorphic" else right
            expected=(-1 if name=="holomorphic" else 1)*(source_minus*gamma[first]*chiral*gamma[second]*charge.inv()*source_plus.T)[0]
            assert sp.expand(actual-expected)==0
            partner[name][first,second]=actual;entries+=1
        derivative=(-sp.sqrt(2)*gamma[second]*xi)
        actual=(ordinary[first]*derivative)[0]/2
        reverse=(ordinary[second]*(-sp.sqrt(2)*gamma[first]*xi))[0]/2
        expected=-sp.I*sp.sqrt(2)/2 if first==second and first<4 else 0
        assert sp.simplify((actual+reverse)/2-expected)==0
        entries+=1
    for name,matrix in partner.items():
        for first,second in product(range(len(gamma)),repeat=2):
            expected=(-1 if name=="antiholomorphic" else 1) if first==second and ((first<4)==(name=="antiholomorphic")) else 0
            assert sp.simplify((matrix[first,second]+matrix[second,first])/2-expected)==0
            entries+=1

    # Independent action-breaking insertion.  The original coefficient
    # -i sqrt(2)*phi*dhat(barphi)*Xi^T C gammahat L Psi contributes
    # +sqrt(2) times the differentiated scalar momentum.  Source-first
    # insertion has its actual Ward sign minus.
    raw=[]
    for fermion_direction,derivative_direction in product(range(len(gamma)),range(4,len(gamma))):
        propagator=-sp.I*gamma[fermion_direction]*charge.inv()
        row=xi.T*charge*gamma[derivative_direction]*left
        actual=(-sp.sqrt(2)*source_plus*propagator*row.T)[0]
        expected=sp.I*sp.sqrt(2) if fermion_direction==derivative_direction else 0
        assert sp.expand(actual-expected)==0
        entries+=1
        raw.append({"fermion_momentum_index":fermion_direction,"original_hat_derivative_index":derivative_direction,"coefficient":str(actual)})
    for g in gamma[4:]:
        assert (source_plus*g*xi)[0]==0
        entries+=1
    return {"hat_directions":hats,"original_constant_state":state_number,
            "open_entries_checked":entries,"literal_original_records":records,
            "ordinary_antiY_source_numerator":"+i s_+ bar-slash(k) R",
            "partner_holomorphic_full_tensor":[[str(x) for x in partner["holomorphic"][i,:]] for i in range(len(gamma))],
            "partner_antiholomorphic_full_tensor":[[str(x) for x in partner["antiholomorphic"][i,:]] for i in range(len(gamma))],
            "independent_original_action_breaking_rows":raw,
            "original_source_hat_defect_constant_word":0}


def run():
    replays=[replay(hats,state) for hats,state in product((1,3),(0,1))]
    e,L,pbar,phat=sp.symbols("epsilon logarithm bar_p_squared hat_p_squared")
    beta0=sp.gamma(1-e)**2/sp.gamma(2-2*e)
    x2=sp.gamma(3-e)*sp.gamma(1-e)/sp.gamma(4-2*e)/beta0
    radial=sp.gamma(e-1)*sp.gamma(2-e)**2/(2*sp.gamma(e)*sp.gamma(4-2*e)*beta0)
    x2=sp.simplify(sp.expand_func(x2));radial=sp.simplify(sp.expand_func(radial))
    assert sp.simplify(x2-(2-e)/(2*(3-2*e)))==0
    assert sp.simplify(radial+1/(4*(3-2*e)))==0
    k_squared_hat=sp.simplify((-2*e)*(pbar+phat)*radial+x2*phat)
    k_times_shifted_hat=sp.simplify(k_squared_hat-phat/2)
    k_times_shifted_bar=sp.simplify(4*(pbar+phat)*radial+(x2-sp.Rational(1,2))*pbar)
    anti_partner=((3-e)*pbar+2*phat)/(2*(3-2*e))
    anti_ward=(e*pbar+2*phat)/(2*(3-2*e))
    hol_ward=(e*pbar+(2*e-1)*phat)/(2*(3-2*e))
    assert sp.simplify(-k_times_shifted_bar-anti_partner)==0
    assert sp.simplify(-pbar/2+anti_partner-anti_ward)==0
    assert sp.simplify(k_squared_hat-anti_ward)==0
    assert sp.simplify(k_times_shifted_hat-hol_ward)==0
    bubble=sp.exp((sp.EulerGamma-L)*e)*sp.gamma(e)*sp.gamma(1-e)**2/sp.gamma(2-2*e)
    bubble_expansion=sp.series(bubble,e,0,1).removeO().expand()
    assert sp.simplify(bubble_expansion-(1/e+2-L))==0
    anti_expansion=sp.series(anti_ward*(1/e+2-L),e,0,1).removeO().expand()
    hol_expansion=sp.series(hol_ward*(1/e+2-L),e,0,1).removeO().expand()
    assert sp.simplify(anti_expansion-(phat/(3*e)+pbar/6+phat*(sp.Rational(8,9)-L/3)))==0
    assert sp.simplify(hol_expansion-(-phat/(6*e)+pbar/6+phat*(L/6-sp.Rational(1,9))))==0
    return {"schema":"stage30-original-chiral-completed-pair-one-Yukawa-derivative-v1",
            "source":"phi^i*(psi_+^j+i sqrt(2)barF-antifield^j)",
            "scope":"one loop, one original holomorphic or antiholomorphic Yukawa coupling, scalar output with two derivatives; full continued massless bubble. The barred local two-derivative coefficient is mass-independent by ultraviolet degree.",
            "normalization":"strict full continued source and classical-partner pole subtraction; zero independent homogeneous finite source/partner counterterms; original e^S Majorana convention",
            "original_census":census(),"literal_open_replays":replays,
            "source_factor_routing":"external output momentum p; original source phi factor carries p-k and original completed-psi factor carries k; denominator k^2*(k-p)^2",
            "ordinary_antiY_source_kernel":"+i bar_y^{ijD} s_+ bar-slash(k) R Psi_D/[k^2*(k-p)^2]; integrated +i/2 bar_y^{ijD} s_+ bar-slash(p) R Psi_D B(p)",
            "ordinary_holY_source_kernel":"zero by original scalar species",
            "classical_partner":"-i sqrt(2)psi_-^i psi_+^j+2psi_-^i barF-antifield^j-i sqrt(2)phi^i barW'^j; the original constant one-hat source defect is exactly zero",
            "ordinary_antiY_partner_kernel":"-bar_y^{ijD} bar_k dot(bar_k-bar_p)/[k^2*(k-p)^2] barphi_D after the exact symmetric tensor integration; the uncontracted original antisymmetric numerator is retained in the matrix replay",
            "ordinary_holY_partner_kernel":"+y_ijD hat_k dot(hat_k-hat_p)/[k^2*(k-p)^2] phi^D",
            "raw_antiY_breaking_attachments":["+i sqrt(2)bar_y^{ijD} hat_k dot(hat_k-hat_p)/[k^2*(k-p)^2] barphi_D, derivative on the contracted scalar",
                                                "+i sqrt(2)bar_y^{ijD} hat_k dot(hat_p)/[k^2*(k-p)^2] barphi_D, derivative on the external scalar"],
            "raw_holY_breaking_kernel":"+i sqrt(2)y_ijD hat_k dot(hat_k-hat_p)/[k^2*(k-p)^2] phi^D",
            "exact_scalar_bubble":"B(p)=exp(EulerGamma*epsilon)/(16*pi^2)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(1-epsilon)^2/Gamma(2-2epsilon)",
            "exact_rank_two_integral":"integral k_M k_N/[k^2*(k-p)^2] = [-p^2 delta_MN/(4*(3-2epsilon))+(2-epsilon)p_M p_N/(2*(3-2epsilon))]*B(p)",
            "complete_antiY_Ward_kernel":"+i sqrt(2)bar_y^{ijD}*[epsilon*bar_p^2+2*hat_p^2]/[2*(3-2epsilon)]*B(p)*barphi_D",
            "complete_holY_Ward_kernel":"+i sqrt(2)y_ijD*[epsilon*bar_p^2+(2epsilon-1)*hat_p^2]/[2*(3-2epsilon)]*B(p)*phi^D",
            "antiY_Laurent_in_units_i_sqrt2_bary_over_16pi2":"hat_p^2/(3epsilon)+bar_p^2/6+hat_p^2*(8/9-log(p^2/mu^2)/3)",
            "holY_Laurent_in_units_i_sqrt2_y_over_16pi2":"-hat_p^2/(6epsilon)+bar_p^2/6+hat_p^2*(log(p^2/mu^2)/6-1/9)",
            "finite_barred_local_coordinate_result":"-i sqrt(2)/(96*pi^2) [y_ijD bar-partial^2 phi^D+bar_y^{ijD} bar-partial^2 barphi_D]",
            "output_boundary":"The displayed hatted poles are subtracted and the exact finite continued hatted remainders are retained. This packet does not set any external hatted momentum to zero or identify the two different hatted kernels. It supplies only this derivative channel of the open completed pair, not its higher-coupling scalar/mass polynomials or a full gauge-theory charge.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"chiral completed-pair derivative certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"full_open_replays":4,"original_matchings":9,
                      "open_entries":sum(row["open_entries_checked"] for row in report["literal_open_replays"])}))


if __name__=="__main__":main()
