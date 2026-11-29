#!/usr/bin/env python3
"""Independent full-spinor Wick replay of the adjoint Konishi triangle.

This program does not call Ring, hat_value, a tensor contraction from
Stage26, or any heat-kernel coefficient.  It contracts the two allowed
matter Wick matchings explicitly in actual Clifford representations for
one and three hat directions.  All four original external spinor indices
are evaluated.  No intermediate open spinor word is replaced by a trace.
"""
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage25"))
import conventions as CV


def hat_clifford(count):
    if count == 1:
        return [sp.Matrix([[0,1],[-1,0]])]
    if count == 3:
        # Left multiplication by the imaginary quaternion units.
        return [sp.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]),
                sp.Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]),
                sp.Matrix([[0,0,0,-1],[0,0,-1,0],[0,1,0,0],[1,0,0,0]])]
    raise ValueError(count)


def evaluate(count, source_component):
    hat = hat_clifford(count)
    size = hat[0].rows
    identity = sp.eye(size)
    constant = sp.eye(size)[:,0]
    for i,j in itertools.product(range(count),repeat=2):
        assert hat[i]*hat[j]+hat[j]*hat[i] == -2*int(i==j)*identity
        assert hat[i].T == -hat[i]
        assert (constant.T*hat[i]*constant)[0] == 0
    gamma = [sp.kronecker_product(g,identity) for g in CV.GAMMA]
    gamma += [sp.kronecker_product(CV.G5,g) for g in hat]
    charge = sp.kronecker_product(CV.C4,identity)
    inverse = charge.inv()
    xi = sp.kronecker_product(CV.XI4,constant)
    source = sp.kronecker_product(sp.eye(4)[:,source_component],constant).T
    right = sp.kronecker_product(sp.diag(0,0,1,1),identity)
    original = [sp.kronecker_product(sp.eye(4)[:,j],constant) for j in range(4)]
    evanescent_source=[]
    scalar_breaking=[]
    for g in gamma[4:]:
        source_value=(source*g*xi)[0]
        assert source_value==0
        evanescent_source.append(str(source_value))
        row=[(xi.T*charge*g*sp.kronecker_product(sp.diag(1,1,0,0),identity)*external)[0]
             for external in original]
        assert row==[0,0,0,0]
        scalar_breaking.append([str(v) for v in row])
    # Source chi and both external gauginos are original four-dimensional
    # spinors.  Internal spinors are unrestricted 4*size components.
    defect = []
    for external in original:
        vector = sum((-sp.I/2*(charge*g)*(xi.T*charge*g*external)[0]
                      for g in gamma),sp.zeros(4*size))
        yukawa = -2*sp.I*(charge*right*external)*(xi.T*charge)
        defect.append(vector+yukawa)
    by_direction = []
    for g in gamma:
        propagator = -sp.I*g*inverse
        first_line = source*propagator
        last_lines = [propagator*charge*right*external for external in original]
        matrix = sp.zeros(4)
        for j,m in itertools.product(range(4),repeat=2):
            # The two possible source-to-Delta matter contractions have
            # opposite Wick signs and opposite adjoint color signs.  Thus
            # the middle tensor is symmetrized, with no numerical half.
            first = (first_line*(defect[j]+defect[j].T)*last_lines[m])[0]
            second = (first_line*(defect[m]+defect[m].T)*last_lines[j])[0]
            # -Delta insertion (odd source), the -sqrt(2) antichiral
            # Yukawa, and F_{B C x}F_{x D B}=-F_{Cxy}F_{Dxy} fix this sign.
            matrix[j,m] = sp.expand(-first+second)
        by_direction.append(matrix)
    bar_sum = sum(by_direction[:4],sp.zeros(4))
    hat_sum = sum(by_direction[4:],sp.zeros(4))
    target = sp.zeros(4)
    if source_component == 0:
        target[2:4,2:4] = -4*sp.I*CV.EPS_UP
    assert bar_sum.is_zero_matrix
    assert all(matrix == target for matrix in by_direction[4:])
    return {"hat_dimension":count,"original_source_component":source_component,
            "internal_spinor_dimension":4*size,
            "bar_direction_sum":[str(v) for v in bar_sum],
            "evanescent_source_full_spinor_values":evanescent_source,
            "scalar_derivative_breaking_full_external_spinor_values":scalar_breaking,
            "each_hat_direction":[[str(v) for v in matrix] for matrix in by_direction[4:]],
            "total_unaveraged_rank_two_numerator":[str(v) for v in bar_sum+hat_sum],
            "original_spinor_entries_checked":16*(1+count)}


def main():
    results=[evaluate(count,source) for count,source in itertools.product((1,3),(0,1))]
    n=sp.Symbol("n")
    # Only two internal slash numerators occur.  Every individual hat
    # direction gives the same coefficient by Gamma_m^2=-1 and the zero
    # antisymmetric constant bilinear.  The Clifford replay therefore
    # establishes a linear n dependence, rather than interpolating data.
    angular=-4*sp.I*n/(4+n)
    pole=sp.expand(angular.subs(n,0))
    finite=-2*sp.diff(angular,n).subs(n,0)
    assert pole==0 and finite==2*sp.I
    checks=sum(r["original_spinor_entries_checked"] for r in results)
    report={"title":"Independent actual-Clifford Wick replay of the closed adjoint source",
            "results":results,"exact_original_tensor_entries_checked":checks,
            "unaveraged_numerator":"-4*i*n*epsilon^(dot_b dot_c)",
            "rank_two_angular_denominator":"4+n",
            "ordinary_pole":str(pole),"finite_coefficient":str(finite),
            "units":"sqrt(2)*g^2*F_(Cxy)*F_(Dxy)/(16*pi^2)",
            "all_pass":True,
            "no_engine_imports":"No Ring/hat_value/checked-tensor or heat-kernel amplitude imported",
            "analytic_dimension_argument":"Two slash numerators: the bar-direction sum is zero, each hat direction contributes -4i epsilon; Gamma_m^2=-1 and s^T Gamma_m s=0 suffice for each direction."}
    (HERE/"matter_wick_replay.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"exact_original_tensor_entries_checked":checks,"all_pass":True,
                      "finite_coefficient":str(finite)},indent=2))


if __name__=="__main__":
    main()
