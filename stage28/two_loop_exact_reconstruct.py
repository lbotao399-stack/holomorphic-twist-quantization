#!/usr/bin/env python3
"""Recover complete local Lorentz coefficients from the exact graph sum.

The input is the complete exact original-output enumeration, never a
restricted external-state amplitude.  All sixteen original entries and
every external bidegree are checked after coefficient recovery.  This
does not identify a graph preparation with the restored physical Q_2.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path

import sympy as sp

import derivative_q2_ansatz as ANSATZ

HERE = Path(__file__).resolve().parent


def literal(value):
    result = sp.sympify(value,locals={'I':sp.I})
    if result.atoms(sp.Float):
        raise ValueError('a graph coefficient contains a float')
    real,imaginary = result.as_real_imag()
    if real.is_Rational is not True or imaginary.is_Rational is not True:
        raise ValueError('an exact Gaussian-rational graph coefficient is required')
    return result


def run(path):
    if not path.exists():
        alternate = path.with_suffix('') if path.suffix == '.gz' else Path(str(path)+'.gz')
        if alternate.exists():
            path = alternate
    content = path.read_bytes()
    if path.suffix == '.gz':
        content = gzip.decompress(content)
    data = json.loads(content)
    assert data.get('complete') is True,'partial graph data cannot reconstruct the complete source coefficient'
    assert data['original_wick_contraction_census'] == {'E':25968,'Delta0':576}
    assert len(data['jobs']) == data['complete_canonical_graph_count']
    assert sum(job['original_contraction_multiplicity'] for job in data['jobs']) == 26544
    totals = {}
    for family,rows in data['families'].items():
        for row in rows:
            colour = json.dumps(row['colour'],separators=(',',':'))
            degree = tuple(row['external_degrees'])
            for coefficient in row['coefficients']:
                key = (colour,degree,coefficient['epsilon_order'],tuple(coefficient['scalar_monomial']))
                value = sp.Matrix([[literal(entry) for entry in line] for line in coefficient['tensor']])
                assert value.shape == (4,4)
                totals[key] = totals.get(key,sp.zeros(4))+value

    first,second = data['external_momenta']
    basis = ANSATZ.full_tensors(ANSATZ.plus(first),ANSATZ.plus(second))
    sampling = [(2,0),(2,1),(3,0),(3,1)]
    coefficient_matrix = sp.Matrix([[tensor[i,j] for tensor in basis] for i,j in sampling])
    assert coefficient_matrix.det() != 0
    inverse = coefficient_matrix.inv()
    degrees = [(3,1),(2,2),(2,2),(1,3)]
    checks = {}
    output = []
    for colour in sorted({key[0] for key in totals}):
        all_orders = sorted({(order,monomial) for ck,degree,order,monomial in totals if ck == colour})
        entries = []
        for order,monomial in all_orders:
            value = sum((tensor for (ck,degree,ep,mono),tensor in totals.items()
                         if ck == colour and ep == order and mono == monomial),sp.zeros(4))
            coefficients = inverse*sp.Matrix([value[i,j] for i,j in sampling])
            for degree in [(i,4-i) for i in range(5)]:
                actual = totals.get((colour,degree,order,monomial),sp.zeros(4))
                rebuilt = sum((coefficient*tensor for coefficient,tensor,bidegree
                               in zip(coefficients,basis,degrees) if bidegree == degree),sp.zeros(4))
                for i,j in itertools.product(range(4),repeat=2):
                    name = f'complete_tensor_{len(output)}_{order}_{monomial}_{degree}_{i}_{j}'
                    checks[name] = sp.expand(actual[i,j]-rebuilt[i,j]) == 0
                    assert checks[name],name
            entries.append({'epsilon_order':order,'scalar_monomial':list(monomial),
                            'four_original_Lorentz_coefficients':[str(sp.factor(x)) for x in coefficients]})
        output.append({'unreduced_colour':json.loads(colour),'coefficients':entries})
    return {'scope':'complete graph preparation in the four-tensor original-field Lorentz basis',
            'physical_Q2_identification':'Identified with the selected rigid-ghost, antifield-degree-zero g^3 s2(fff)->Lambda,V coefficient by chiral_source_matching.md in the declared b=rV=0 and zero independent finite source/partner prescription; full Noether-current identification remains separate',
            'input_sha256':hashlib.sha256(content).hexdigest(),
            'external_momenta':data['external_momenta'],
            'momentum_assignment':{'p':'original external gaugino momentum',
                                   'v':'original external vector momentum'},
            'source_colour_labels':['A','B','E'],
            'external_colour_labels':{'gaugino':'C','vector':'D'},
            'common_coupling_and_loop_factor':'g**3/(16*pi**2)**2',
            'basis_reference':'derivative_forest_review.md section 3 and derivative_q2_ansatz.py',
            'spinor_conventions':'epsilon is EPS_UP and V_(+ dot a)=sigma^mu_(+ dot a) V_mu from stage25/conventions.py',
            'four_full_spinor_expressions':[
                r'(\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b})(\epsilon^{\dot c\dot d}p_{+\dot c}\bar\lambda^C_{\dot d}(p))(\epsilon^{\dot e\dot f}p_{+\dot e}V^D_{+\dot f}(v))',
                r'(\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b})(\epsilon^{\dot c\dot d}p_{+\dot c}\bar\lambda^C_{\dot d}(p))(\epsilon^{\dot e\dot f}v_{+\dot e}V^D_{+\dot f}(v))',
                r'(\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b})(\epsilon^{\dot c\dot d}v_{+\dot c}\bar\lambda^C_{\dot d}(p))(\epsilon^{\dot e\dot f}p_{+\dot e}V^D_{+\dot f}(v))',
                r'(\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b})(\epsilon^{\dot c\dot d}v_{+\dot c}\bar\lambda^C_{\dot d}(p))(\epsilon^{\dot e\dot f}v_{+\dot e}V^D_{+\dot f}(v))'],
            'basis_bidegrees':[list(degree) for degree in degrees],
            'all_original_spinor_vector_entries_checked':16,
            'original_source_colours_retained':True,
            'overall_pole_subtraction':'the displayed epsilon^-1 tensor is removed by overall minimal subtraction; no overall finite term is supplied here',
            'coefficient_matrix_determinant':str(coefficient_matrix.det()),
            'checks':checks,'colour_tensors':output}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,default=HERE/'two_loop_exact_all.json.gz')
    parser.add_argument('--output',type=Path,default=HERE/'two_loop_exact_coefficients.json')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = run(args.input)
    encoded = json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert args.output.read_text() == encoded,'exact coefficient reconstruction changed'
    else:
        args.output.write_text(encoded)
    print(f"Recovered {len(result['colour_tensors'])} unreduced colour tensors; "
          f"{len(result['checks'])} complete-output identities")
