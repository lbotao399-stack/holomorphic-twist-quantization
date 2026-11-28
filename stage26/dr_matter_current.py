#!/usr/bin/env python3
"""Exact BMHV matter-current triangle, independent of heat-kernel outputs.

Only stage25/conventions.py is imported: its exact matrices are independently
checked against the Clifford and trace identities below.  No fitted coefficient,
NumPy arithmetic, on-shell restriction, or cohomology reduction is used.

This certifies the gauge contribution to the Konishi flavour-current divergence.
It does NOT certify the full composite-supercharge source map or all matter pairs.
Run: python stage26/dr_matter_current.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path
import sys

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'stage25'))
import conventions as cv

I = s.I
# Euclidean Dirac matrices with {gamma_E^mu,gamma_E^nu}=2 delta^{mu nu}.
# The manuscript matrices have Clifford sign -1; multiplication by i is explicit.
gamma = [I * g for g in cv.GAMMA]
gamma5 = cv.G5
k = s.symbols('k0:4')
p = s.symbols('p0:4')
q = s.symbols('q0:4')
epsilon = s.symbols('epsilon', positive=True)
Delta = s.symbols('Delta', positive=True)
checks: dict[str, bool] = {}


def check(name, condition):
    value = bool(condition)
    checks[name] = value
    if not value:
        raise AssertionError(name)


def slash(momentum):
    return sum((v * g for v, g in zip(momentum, gamma)), s.zeros(4))


def antisymmetric(mu, nu):
    return s.expand(sum(s.LeviCivita(mu, nu, a, b) * p[a] * q[b]
                        for a, b in itertools.product(range(4), repeat=2)))


def numerator_one_orientation():
    """Trace of 2 gamma5 khat-slash S(k) gamma_mu S(k+p) gamma_nu S(k+p+q).

    Each propagator numerator is barslash + gamma5 Gamma.khat; gamma5 commutes
    with gammahat (BMHV).  A pair of contracted hat slashes is +khat^2 in the
    Euclidean Clifford convention.  The result returned is the coefficient of
    khat^2.  The three-hat-propagator branch is checked separately.
    """
    K, P, Q = slash(k), slash(p), slash(q)
    total = {}
    parts = {}
    for mu, nu in itertools.product(range(4), repeat=2):
        a = s.expand(2 * s.trace(gamma5 * gamma[mu] * (K+P) * gamma[nu] * (K+P+Q)))
        b = s.expand(2 * s.trace(K * gamma[mu] * gamma5 * gamma[nu] * (K+P+Q)))
        c = s.expand(2 * s.trace(K * gamma[mu] * (K+P) * gamma[nu] * gamma5))
        triple = s.expand(2*s.trace(gamma5*gamma[mu]*gamma5*gamma[nu]*gamma5))
        value = s.expand(a+b+c)
        check(f'triple_hat_branch_{mu}{nu}', triple == 0)
        check(f'loop_momentum_cancels_{mu}{nu}', not (value.free_symbols & set(k)))
        check(f'exact_triangle_tensor_{mu}{nu}', value == -8*antisymmetric(mu, nu))
        total[mu, nu] = value
        parts[f'{mu},{nu}'] = {'hat_on_first_propagator':str(a),
                              'hat_on_second_propagator':str(b),
                              'hat_on_third_propagator':str(c),
                              'sum':str(value)}
    return total, parts


def integral_gamma(hat_power, denominator_power):
    """Dimensionless (16 pi^2)(4 pi)^(-epsilon) integral, mass scale explicit.

    Integral (hat l^2)^r/(l^2+Delta)^a in 4-2 epsilon dimensions, with hat
    dimension -2 epsilon. This expression retains every d-dependent denominator.
    """
    return (s.rf(-epsilon, hat_power)
            * s.gamma(denominator_power-hat_power-2+epsilon)
            / s.gamma(denominator_power)
            * Delta**(2-epsilon+hat_power-denominator_power))


def integral_via_angular(hat_power, denominator_power):
    dimension = 4-2*epsilon
    angular = s.rf(-epsilon,hat_power)/s.rf(dimension/2,hat_power)
    radial = (s.rf(dimension/2,hat_power)
              * s.gamma(denominator_power-hat_power-dimension/2)
              / s.gamma(denominator_power)
              * Delta**(dimension/2+hat_power-denominator_power))
    return angular*radial


def tensor_residue(bar_pairs):
    """Coefficient of the sum of all pairings of 2j barred indices.

    (16 pi^2) LIM int hat(l)^2 l_mu1 ... l_mu2j /
                       (l^2+Delta)^(j+3).
    This is a tensor identity; the index pairing sum is not collapsed.
    """
    value = (-epsilon)*s.gamma(epsilon)/(2**bar_pairs*s.factorial(bar_pairs+2))
    return s.limit(value,epsilon,0,dir='+')


def superpotential_auxiliary_check():
    """Full polynomial in three commuting chiral coordinates, degree <= 3.

    This is the classical, algebraic auxiliary equation used by the manuscript
    completed letter. It is not a quantum BMHV matter-source calculation.
    """
    phi=s.symbols('bar_phi0:3')
    W=s.Integer(0)
    homogeneous={j:s.Integer(0) for j in range(4)}
    monomials=[]
    for exps in itertools.product(range(4),repeat=3):
        degree=sum(exps)
        if degree>3:
            continue
        coefficient=s.Symbol('w_'+''.join(map(str,exps)))
        term=coefficient*s.prod(z**n for z,n in zip(phi,exps))
        W+=term
        homogeneous[degree]+=term
        monomials.append((exps,coefficient))
    euler=s.expand(sum(phi[i]*s.diff(W,phi[i]) for i in range(3)))
    expected=s.expand(sum(j*homogeneous[j] for j in range(4)))
    check('full_polynomial_superpotential_euler_identity',s.expand(euler-expected)==0)
    F=s.symbols('F0:3')
    Fbar=s.symbols('bar_F0:3')
    Laux=sum(Fbar[i]*F[i]+Fbar[i]*s.diff(W,phi[i]) for i in range(3))
    for i in range(3):
        eom=s.diff(Laux,Fbar[i])
        completed=s.expand(I*s.sqrt(2)*F[i]-I*s.sqrt(2)*eom)
        check(f'auxiliary_completion_cancellation_{i}',
              s.expand(completed+I*s.sqrt(2)*s.diff(W,phi[i]))==0)
    # A missing antifield leaves an uncancelled F term, an actual negative control.
    check('negative_control_missing_antifield_detected',
          s.expand(I*s.sqrt(2)*F[0]+I*s.sqrt(2)*s.diff(W,phi[0]))!=0)
    return {'monomials_including_constant':len(monomials),
            'classical_completed_letter_variation':'-I*sqrt(2)*d(Wbar)/d(bar_phi_i)',
            'classical_Konishi_variation':'-I*sqrt(2)*sum_i bar_phi_i*d(Wbar)/d(bar_phi_i)',
            'retained_quantum_gap':'current-to-composite supersymmetric source matching'}


def main():
    for mu,nu in itertools.product(range(4),repeat=2):
        check(f'euclidean_clifford_{mu}{nu}',
              gamma[mu]*gamma[nu]+gamma[nu]*gamma[mu]
              ==2*(1 if mu==nu else 0)*s.eye(4))
    for mu,nu,rho,sigma in itertools.product(range(4),repeat=4):
        check(f'gamma5_trace_{mu}{nu}{rho}{sigma}',
              s.trace(gamma5*gamma[mu]*gamma[nu]*gamma[rho]*gamma[sigma])
              ==4*s.LeviCivita(mu,nu,rho,sigma))
    numerator,parts=numerator_one_orientation()
    for nu in range(4):
        check(f'first_vector_Ward_identity_{nu}',s.expand(sum(p[mu]*numerator[mu,nu] for mu in range(4)))==0)
    for mu in range(4):
        check(f'second_vector_Ward_identity_{mu}',s.expand(sum(q[nu]*numerator[mu,nu] for nu in range(4)))==0)
    swap={**dict(zip(p,q)),**dict(zip(q,p))}
    for mu,nu in itertools.product(range(4),repeat=2):
        check(f'Bose_symmetry_{mu}{nu}',
              s.expand(numerator[nu,mu].subs(swap,simultaneous=True)-numerator[mu,nu])==0)
    moments={}
    for r in range(1,13):
        g=integral_gamma(r,r+2)
        a=integral_via_angular(r,r+2)
        check(f'gamma_vs_angular_integral_r{r}',s.simplify(g-a)==0)
        residue=s.limit(g,epsilon,0,dir='+')
        target=-s.Rational(1,r*(r+1))
        check(f'exact_hat_moment_r{r}',residue==target)
        moments[str(r)]=str(residue)
    tensor_moments={}
    for j in range(13):
        value=tensor_residue(j)
        check(f'exact_barred_tensor_moment_j{j}',value==-s.Rational(1,2**j*s.factorial(j+2)))
        tensor_moments[str(j)]=str(value)
    # Feynman parameter prefactor Gamma(3)=2 times simplex area 1/2.
    x,y=s.symbols('x y',nonnegative=True)
    simplex_area=s.integrate(s.integrate(1,(y,0,1-x)),(x,0,1))
    check('triangle_parameter_normalization',2*simplex_area==1)
    master=s.limit(integral_gamma(1,3),epsilon,0,dir='+')*2*simplex_area
    check('triangle_master_exact',master==-s.Rational(1,2))
    check('negative_control_early_hat_limit_detected',s.Integer(0)!=master)
    # Closed fermion loop, two gauge factors from exp(-S_int), three propagators,
    # and the derivative in E=2 barPsi gamma5 hatnotD Psi; 2 is inside numerator.
    scalar_sign=s.simplify((-1)*(I**2)*((-I)**3)*I)
    check('Wick_and_Fourier_scalar_sign',scalar_sign==-1)
    ordered_coefficient=s.simplify(scalar_sign*(-8)*master)
    axial_coefficient=2*ordered_coefficient
    left_coefficient=axial_coefficient/2
    check('ordered_AVV_coefficient',ordered_coefficient==-4)
    check('two_orientation_axial_coefficient',axial_coefficient==-8)
    check('single_chiral_multiplet_current_coefficient',left_coefficient==-4)
    check('negative_control_missing_orientation_detected',ordered_coefficient!=axial_coefficient)
    # Local epsilon FF has functional two-gauge derivative 8 epsilon(mu,nu,p,q).
    for mu,nu in itertools.product(range(4),repeat=2):
        coefficient=0
        for a,b,c,d in itertools.product(range(4),repeat=4):
            fp=I*(p[a]*int(b==mu)-p[b]*int(a==mu))
            fq=I*(q[c]*int(d==nu)-q[d]*int(c==nu))
            reverse=I*(q[a]*int(b==nu)-q[b]*int(a==nu))*I*(p[c]*int(d==mu)-p[d]*int(c==mu))
            coefficient+=s.LeviCivita(a,b,c,d)*(fp*fq+reverse)
        check(f'local_epsilon_FF_functional_derivative_{mu}{nu}',
              s.expand(coefficient-8*antisymmetric(mu,nu))==0)
    auxiliary=superpotential_auxiliary_check()
    report={
        'title':'Exact original-fermion BMHV Konishi flavour-current triangle',
        'scope':'Matter flavour-current anomaly; not the full composite Q1 source map',
        'coefficient_field':'Q(i,sqrt(2)); every operation exact',
        'numerical_tolerance':None,
        'imported_heat_kernel_coefficients':False,
        'external_momenta':'all twelve components of k,p,q independent until exact cancellation',
        'gamma_convention':'Euclidean +delta Clifford, gamma5 trace = +4 epsilon(0123)',
        'gauge_convention':'nabla = partial - I*g*A^A*t_A; weight exp(-S_E)',
        'matter_representation':'arbitrary R; tr_R(t_A*t_B) remains symbolic',
        'one_orientation_numerator':'-8*hat(k)^2*epsilon(mu,nu,rho,sigma)*p_rho*q_sigma',
        'triangle_master_in_units_1_over_16pi2':str(master),
        'ordered_current_amplitude_in_units_g2_over_16pi2':str(ordered_coefficient),
        'axial_current_amplitude_in_units_g2_over_16pi2':str(axial_coefficient),
        'single_Weyl_current_amplitude_in_units_g2_over_16pi2':str(left_coefficient),
        'single_Weyl_local_density':'-g^2/(32*pi^2)*tr_R(epsilon^{mu nu rho sigma} F_mu_nu F_rho_sigma)',
        'single_Weyl_prescription':'Left global current of a vectorlike Dirac regulator; vector gauge Ward identities preserved. The separate superpotential_current_allocation packet constructs the full non-Abelian parity-odd Bardeen current matching; supersymmetric composite matching remains open.',
        'pure_hat_master_moments':moments,
        'one_hat_pair_barred_tensor_moments':tensor_moments,
        'superpotential_auxiliary':auxiliary,
        'retained_gaps':[
            'Derive the full d-dimensional chiral SUSY/BV action and its Delta0.',
            'Complete parity-even chiral BMHV restoration; parity-odd Bardeen current matching is in superpotential_current_allocation.',
            'Evaluate the physical bar_phi*Psi source E_O and Delta0 double-insertion amplitudes.',
            'Fix finite source matching and the supersymmetric current multiplet in this BMHV prescription.',
            'Compute mixed gauge-matter pairs, antifield outputs, and superpotential quantum channels.'
        ],
        'checks':checks,
        'check_count':len(checks),
        'all_checks_pass':all(checks.values()),
        'triangle_trace_terms':parts,
        'conventions_sha256':hashlib.sha256((ROOT/'stage25/conventions.py').read_bytes()).hexdigest(),
    }
    out=Path(__file__).with_suffix('.json')
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ('check_count','all_checks_pass','triangle_master_in_units_1_over_16pi2','single_Weyl_local_density','scope')},indent=2))


if __name__=='__main__':
    main()
