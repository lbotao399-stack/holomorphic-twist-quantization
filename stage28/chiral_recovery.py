#!/usr/bin/env python3
"""Independent Clifford replay and finite source restoration.

No ring evaluator, hat-word evaluator, heat-kernel coefficient or tensor
backend is called here.  The input JSON is compared only after the
explicit matrix/Taylor calculation has been performed.
"""
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'stage25'))
import conventions as CV


def hat_clifford(count):
    if count==1:return [sp.Matrix([[0,1],[-1,0]])]
    assert count==3
    return [sp.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]),
            sp.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]),
            sp.Matrix([[0,0,0,-1],[0,0,-1,0],[0,1,0,0],[1,0,0,0]])]


def setup(count):
    hats=hat_clifford(count);size=hats[0].rows
    one=sp.eye(size);constant=one[:,0]
    for a,b in itertools.product(range(count),repeat=2):
        assert hats[a]*hats[b]+hats[b]*hats[a]==-2*int(a==b)*one
    assert all((g.T+g).is_zero_matrix for g in hats)
    gamma=[sp.kronecker_product(g,one) for g in CV.GAMMA]
    gamma += [sp.kronecker_product(CV.G5,g) for g in hats]
    charge=sp.kronecker_product(CV.C4,one)
    chirality=sp.kronecker_product(CV.G5,one)
    xi=sp.kronecker_product(CV.XI4,constant)
    right=sp.kronecker_product(sp.diag(0,0,1,1),one)
    external=[sp.kronecker_product(sp.eye(4)[:,a],constant) for a in range(4)]
    return gamma,charge,chirality,xi,right,external


def matrix_entries(matrix):return [str(x) for x in matrix]


def susy_clifford(rho_a,rho_b,count,component=0):
    gamma,charge,chirality,xi,right,external=setup(count)
    source=external[component].T
    n=rho_a.rows
    def defect(rho,end):
        vector=(rho-rho.T)/2;axial=(rho+rho.T)/2
        matrix=sp.zeros(charge.rows*n)
        for j,g in enumerate(gamma):
            kinetic=sp.kronecker_product(charge*g,vector)
            if j<4:kinetic+=sp.kronecker_product(charge*g*chirality,axial)
            matrix+=-sp.I/2*kinetic*(xi.T*charge*g*end)[0]
        matrix+=-2*sp.I*sp.kronecker_product((charge*right*end)*(xi.T*charge),rho)
        return matrix-matrix.T
    da=[defect(rho_a,e) for e in external]
    db=[defect(rho_b,e) for e in external]
    directions=[]
    for g in gamma:
        prop=sp.kronecker_product(-sp.I*g*charge.inv(),sp.eye(n))
        out=sp.zeros(4)
        for a,b in itertools.product(range(4),repeat=2):
            for i in range(n):
                left=sp.kronecker_product(source,sp.eye(n)[:,i].T)*prop
                right_b=prop*sp.kronecker_product(charge*right*external[b],rho_b[:,i])
                right_a=prop*sp.kronecker_product(charge*right*external[a],rho_a[:,i])
                out[a,b]+=(left*da[a]*right_b)[0]-(left*db[b]*right_a)[0]
        directions.append(out)
    physical=sum(directions[:4],sp.zeros(4))
    assert physical.is_zero_matrix
    target=sp.zeros(4)
    if component==0:target[2:4,2:4]=-4*sp.I*sp.trace(rho_a.T*rho_b)*CV.EPS_UP
    assert all(g==target for g in directions[4:])
    return {'hat_dimension':count,'source_component':component,
            'rho_A':[[str(x) for x in row] for row in rho_a.tolist()],
            'rho_B':[[str(x) for x in row] for row in rho_b.tolist()],
            'complete_bar_sum':matrix_entries(physical),
            'complete_hat_direction_outputs':[matrix_entries(g) for g in directions[4:]],
            'checked_entries':16*(count+1)}


def gauge_clifford(count,component):
    gamma,charge,chirality,xi,right,external=setup(count)
    source=external[component].T
    numerator=[];denominator=[];finite=[]
    for mu in range(4):
        first=sp.zeros(1,charge.rows)
        shift=sp.zeros(1,charge.rows)
        for hat in gamma[4:]:
            first+=source*hat*hat*chirality*gamma[mu]*right
            shift+=source*(hat*hat*chirality*gamma[mu]+gamma[mu]*hat*chirality*hat)*right
        assert shift.is_zero_matrix
        assert first==-count*source*chirality*gamma[mu]*right
        # The two matter matchings give 2i; rho_axial contributes 1/2
        # to each of the two independently retained trace structures.
        n=sp.Symbol('n')
        angular=[sp.cancel(sp.I*(first*e)[0]*n/count/(4+n)) for e in external]
        physical=[sp.expand(-2*sp.diff(v,n).subs(n,0)) for v in angular]
        expected=[(sp.I/2*source*gamma[mu]*right*e)[0] for e in external]
        assert physical==expected
        numerator.append([str(v) for v in angular])
        denominator.append([str((shift*e)[0]) for e in external])
        finite.append([str(v) for v in physical])
    return {'hat_dimension':count,'source_component':component,
            'complete_ghost_momentum_angular_coefficients':numerator,
            'complete_denominator_shift_zero':denominator,
            'complete_ghost_momentum_finite_coefficients':finite,
            'complete_gaugino_momentum_finite_coefficients':[['0']*4 for _ in range(4)],
            'checked_entries':4*4*3}


def majorana_identities():
    gamma,charge,chirality,xi,right,external=setup(1)
    elementary=[]
    for i,j in itertools.product(range(2),repeat=2):
        t=sp.zeros(2);t[i,j]=1;elementary.append(t)
    checks=0
    for rho in elementary:
        v=(rho-rho.T)/2;a=(rho+rho.T)/2
        generator=sp.kronecker_product(sp.eye(charge.rows),v)+sp.kronecker_product(chirality,a)
        for mu,g in enumerate(gamma):
            kinetic=sp.kronecker_product(charge*g,sp.eye(2))
            defect=generator.T*kinetic+kinetic*generator
            expected=sp.zeros(defect.rows) if mu<4 else 2*sp.kronecker_product(charge*g*chirality,a)
            assert defect==expected;checks+=1
            if mu>=4:
                interaction=sp.kronecker_product(charge*g*chirality,a)
                assert interaction==interaction.T;checks+=1
    nonlinear=[]
    for ra,rb in itertools.product(elementary,repeat=2):
        va,aa=(ra-ra.T)/2,(ra+ra.T)/2
        vb,ab=(rb-rb.T)/2,(rb+rb.T)/2
        comm=rb*ra-ra*rb
        comm_vector=(comm-comm.T)/2
        assert comm_vector-(vb*va-va*vb)==ab*aa-aa*ab
        for g in gamma[4:]:
            k=sp.kronecker_product(charge*g,sp.eye(2))
            gen=sp.kronecker_product(sp.eye(charge.rows),va)+sp.kronecker_product(chirality,aa)
            vector_b=sp.kronecker_product(sp.eye(charge.rows),vb)
            direct=sp.kronecker_product(charge*g,comm_vector)-gen.T*k*vector_b-k*vector_b*gen
            expected=sp.kronecker_product(charge*g,ab*aa-aa*ab)-sp.kronecker_product(charge*g*chirality,aa*vb+vb*aa)
            assert direct==expected;checks+=1
            nonlinear.append(0)
    return {'matrix_checks':checks,'bar_kinetic_gauge_variation':'0',
            'hat_kinetic_gauge_variation':'2*C_d*gammahat^m*gamma5*rho_axial',
            'axial_hat_gauge_vertex':'Its complete spinor-times-colour matrix is symmetric, so its Grassmann quadratic is identically zero.',
            'BRST_breaking':'-g*c^A*Psi^T*C_d*gammahat^m*gamma5*(rho_A+rho_A^T)/2*partialhat_m*Psi',
            'quartic_BRST_breaking':'g^2/2*c^A*Vhat_m^B*Psi^T*C_d*gammahat^m*([rho_axial_B,rho_axial_A]-gamma5*{rho_axial_A,rho_vector_B})*Psi',
            'complete_quartic_identity_residuals':nonlinear}


def recovery_and_compare(replay):
    data=json.loads((HERE/'chiral_konishi.json').read_text())
    n=sp.Symbol('n')
    checks=0
    for row in data['results']:
        kind=row['kind'];component=row['original_source_component']
        lookup={}
        for output in row['complete_output']:
            key=(output['colour'],tuple(output['external_momentum_powers']))
            lookup[key]={tuple(e['index']):sp.sympify(e['finite']) for e in output['entries']}
            assert all(sp.sympify(e['pole'])==0 for e in output['entries'])
        if kind=='susy':
            for colour in ('trace','transpose_trace'):
                values=lookup.get((colour,(0,)*8),{})
                for a,b in itertools.product(range(4),repeat=2):
                    target=2*sp.I*CV.EPS_UP[a-2,b-2] if component==0 and colour=='transpose_trace' and a>=2 and b>=2 else 0
                    assert values.get((a,b),0)==target;checks+=1
        else:
            independent=next(r for r in replay if r['hat_dimension']==1 and r['source_component']==component)
            for colour,leg,mu,a in itertools.product(('trace','transpose_trace'),range(2),range(4),range(4)):
                powers=[0]*8;powers[4*leg+mu]=1
                expected=sp.sympify(independent['complete_ghost_momentum_finite_coefficients'][mu][a]) if leg==0 else 0
                assert lookup.get((colour,tuple(powers)),{}).get((a,),0)==expected;checks+=1
    ghost_symbol=sp.zeros(4,4)
    q_vector=sp.zeros(2)
    for mu,a,b in itertools.product(range(4),range(2),range(2)):
        ghost_symbol[mu,2+b]+=sp.I*CV.SIG[mu][0,a]*CV.EPS_UP[a,b]
    for a,b in itertools.product(range(2),repeat=2):
        q_vector[a,b]=-sum(CV.SIG[mu][0,a]*CV.SIG[mu][1,c]*CV.EPS_UP[c,b] for mu,c in itertools.product(range(4),range(2)))
    assert q_vector==-2*sp.eye(2)
    independent=next(r for r in replay if r['hat_dimension']==1 and r['source_component']==0)
    assert sp.Matrix(independent['complete_ghost_momentum_finite_coefficients'])==-sp.I/2*ghost_symbol
    tr,tt=sp.symbols('trace transpose_trace')
    raw=sp.I*tt
    primitive=sp.I/2*(tr+tt)
    restored=sp.expand(raw-2*primitive)
    assert restored==-sp.I*tr
    # Non-real unitary basis change of a real semisimple representation.
    real=[sp.Matrix(3,3,lambda i,j:sp.LeviCivita(i,a,j)) for a in range(3)]
    u=sp.diag(1,sp.I,1)
    assert u*u.conjugate().T==sp.eye(3)
    changed=[u*t*u.conjugate().T for t in real]
    raw_before=sp.Matrix(3,3,lambda a,b:sp.I*sp.trace(real[a].T*real[b]))
    raw_after=sp.Matrix(3,3,lambda a,b:sp.I*sp.trace(changed[a].T*changed[b]))
    original=sp.Matrix(3,3,lambda a,b:-sp.I*sp.trace(real[a]*real[b]))
    fixed=sp.Matrix(3,3,lambda a,b:-sp.I*sp.trace(changed[a]*changed[b]))
    assert raw_before!=raw_after and original==fixed
    return {'independent_full_output_comparisons':checks,
            'ordinary_BRST_density':'-i/2*(Tr(rho_A*rho_B)+Tr(rho_A^T*rho_B))*(partial_(+ dot a)c^A)*barlambda_B^(dot a)',
            'finite_source_primitive':str(primitive)+' times V_(+ dot a)^A*barlambda_B^(dot a)',
            'Q_minus_V_plus':[[str(v) for v in row] for row in q_vector.tolist()],
            'raw_SUSY_density_coefficient':str(raw),
            'restored_SUSY_density_coefficient':str(restored),
            'manuscript_t_equals_i_rho':'-Tr(rho_A*rho_B)=Tr(t_A*t_B)',
            'nonreal_unitary_control':{'unitary':[[str(v) for v in row] for row in u.tolist()],
                'raw_before':matrix_entries(raw_before),'raw_after':matrix_entries(raw_after),
                'restored_before':matrix_entries(original),'restored_after':matrix_entries(fixed),
                'raw_basis_dependence_detected':True,'restored_basis_covariance':True}}


def main():
    units=[]
    for i,j in itertools.product(range(2),repeat=2):
        t=sp.zeros(2);t[i,j]=1;units.append(t)
    susy=[susy_clifford(a,b,1) for a,b in itertools.product(units,repeat=2)]
    a=sp.Matrix([[0,1],[-1,0]]);u=sp.diag(1,sp.I);b=u*a*u.conjugate().T
    susy += [susy_clifford(a,a,3),susy_clifford(b,b,3),susy_clifford(a,a,3,1)]
    gauge=[gauge_clifford(n,c) for n,c in itertools.product((1,3),(0,1))]
    report={'title':'Independent general-matter BMHV source recovery',
            'majorana':majorana_identities(),'susy_actual_clifford':susy,
            'gauge_actual_clifford_and_Taylor':gauge,'recovery':recovery_and_compare(gauge),
            'exact_original_spinor_entries':sum(r['checked_entries'] for r in susy+gauge),
            'all_pass':True,
            'scope':'Leading g^2 completed singlet source, two-gaugino and ordinary-ghost/gaugino outputs. No all-source, all-coupling or two-loop claim.'}
    (HERE/'chiral_recovery.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'all_pass':True,'exact_original_spinor_entries':report['exact_original_spinor_entries'],
                      'recovery_comparisons':report['recovery']['independent_full_output_comparisons']},indent=2))


if __name__=='__main__':main()
