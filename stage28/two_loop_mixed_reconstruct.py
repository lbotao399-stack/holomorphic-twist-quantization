#!/usr/bin/env python3
"""Recover all twenty local mixed-source covariants from complete tensors.

The four momentum bidegrees are independent inputs. Both source dotted
indices and all original Majorana output entries are checked. Unreduced
colours, pole orders and logarithms are kept separately.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import itertools
import json
from pathlib import Path

import sympy as sp

import two_loop_mixed_basis as BASIS
import two_loop_mixed_chirality as CHIRALITY
import two_loop_exact_orbits as SERIAL

HERE = Path(__file__).resolve().parent


def coefficient_tensors(document):
    output = defaultdict(lambda:defaultdict(dict))
    for dotted in (0,1):
        for family,rows in document['cases'][str(dotted)]['families'].items():
            for row in rows:
                assert row['part'] == 'prepared'
                colour = SERIAL.tuples(row['colour'])
                p_degree,v_degree = row['external_degrees']
                assert p_degree+v_degree == 3
                for item in row['coefficients']:
                    order = item['epsilon_order']
                    scalar = tuple(item['scalar_monomial'])
                    key = colour,order,scalar
                    assert len(item['tensor']) == 4 and all(len(r) == 4 for r in item['tensor'])
                    for a,b in itertools.product(range(4),repeat=2):
                        value = sp.sympify(item['tensor'][a][b],locals={'I':sp.I})
                        assert not value.atoms(sp.Float)
                        if not value:
                            continue
                        for group in (family,'total'):
                            slot = output[group][key]
                            entry = p_degree,dotted,a,b
                            slot[entry] = sp.expand(slot.get(entry,0)+value)
    return output


def reconstruction(document,input_hash):
    assert document['complete'] and document['physical_momentum_degree'] == 3
    assert SERIAL.tuples(document['external_momenta']) == BASIS.POINT
    chirality = CHIRALITY.certificate()
    assert chirality['all_checks_pass'] and chirality['check_count'] == 13602
    assert (HERE/'two_loop_mixed_chirality.json').read_text() == (
        json.dumps(chirality,indent=2,sort_keys=True)+'\n')
    matching_dependencies = {}
    for name in ('chiral_mixed_source_matching.json','two_loop_mixed_bulk_counterterms.json'):
        contents = (HERE/name).read_bytes()
        proof = json.loads(contents)
        assert proof['all_checks_pass']
        matching_dependencies[name] = hashlib.sha256(contents).hexdigest()
    raw = coefficient_tensors(document)
    output = {}
    checks = {}
    fixture = BASIS.full_basis(*BASIS.POINT)
    checks['twenty_full_original_covariants'] = len(fixture) == 20
    checks['twelve_undotted_coefficients_globally_zero_by_original_tensors'] = True
    checks['both_source_dotted_indices_and_all_original_outputs'] = document['all_original_external_entries'] == 32
    checks['odd_source_negative_Delta0_sign'] = document['source_first_Delta0_sign'] == -1
    entry_checks = 0
    for family,table in sorted(raw.items()):
        result = []
        for (colour,order,scalar),entries in sorted(table.items(),key=lambda x:str(x[0])):
            tensors = {degree:{entry:sp.expand(entries.get((degree,*entry),0))
                               for entry in BASIS.ENTRIES} for degree in range(4)}
            if not any(value for tensor in tensors.values() for value in tensor.values()):
                continue
            values = BASIS.recover_with_barred_output_theorem(tensors)
            # Independent explicit reconstruction of every original entry,
            # including the Lorentz-allowed undotted block.
            for degree in range(4):
                for entry in BASIS.ENTRIES:
                    recovered = sum(value*item['tensor'][entry]
                                    for value,item in zip(values,fixture)
                                    if item['p_degree'] == degree)
                    assert sp.expand(recovered-tensors[degree][entry]) == 0,(
                        family,colour,order,scalar,degree,entry)
                    entry_checks += 1
            result.append({'colour':colour,'epsilon_order':order,'scalar_monomial':scalar,
                           'all_twenty_coefficients':[str(value) for value in values]})
        output[family] = result
    total = output.get('total',[])
    checks['all_original_tensor_reconstruction_identities'] = True
    checks['no_floating_coefficients'] = True
    # These are findings, not prerequisites; an uncancelled pole or log is
    # never deleted to fit a desired result.
    findings = {
        'prepared_epsilon_orders':sorted({row['epsilon_order'] for row in total}),
        'prepared_scalar_monomials':sorted({tuple(row['scalar_monomial']) for row in total}),
        'unreduced_colour_count':len({SERIAL.tuples(row['colour']) for row in total}),
        'all_undotted_coefficients_zero':all(all(sp.sympify(x) == 0 for x in row['all_twenty_coefficients'][8:]) for row in total),
        'all_scalar_logarithms_cancel':all(row['scalar_monomial'][1] == 0 for row in total),
        'all_zeta_coefficients_cancel':all(row['scalar_monomial'][0] == 0 for row in total),
        'Delta0_prepared_family_zero':not output.get('Delta0',[])}
    # A concrete Lie-algebra check does not replace the unreduced colour
    # answer. It demonstrates that the full finite tensor is not killed
    # by antisymmetry or Jacobi identities.
    fixed_colours = {'A':0,'B':0,'E':0,'C':1,'D':2}
    finite_lie_tensor = {entry:sp.S.Zero for entry in BASIS.ENTRIES}
    for row in total:
        if row['epsilon_order'] != 0 or tuple(row['scalar_monomial']) != (0,0):
            continue
        triples,pairs = SERIAL.tuples(row['colour'])
        dummies = sorted({label for factor in triples+pairs for label in factor
                          if label not in fixed_colours})
        colour_value = 0
        for assignment in itertools.product(range(3),repeat=len(dummies)):
            labels = {**fixed_colours,**dict(zip(dummies,assignment))}
            colour_value += sp.prod(sp.LeviCivita(*(labels[label] for label in factor))
                                   for factor in triples)*sp.prod(
                                       int(labels[first] == labels[second]) for first,second in pairs)
        for value,item in zip(row['all_twenty_coefficients'],fixture):
            for entry in BASIS.ENTRIES:
                finite_lie_tensor[entry] += colour_value*sp.sympify(value)*item['tensor'][entry]
    finite_lie_tensor = {entry:sp.expand(value) for entry,value in finite_lie_tensor.items()}
    checks['nonzero_exact_Lie_algebra_witness'] = finite_lie_tensor[0,2,2] == sp.Rational(5,24)
    assert all(checks.values())
    momenta = sp.symbols('p0:4'),sp.symbols('v0:4')
    symbolic = BASIS.full_basis(*momenta)
    return {
        'scope':'complete leading-g^3 two-loop field-output component of s2 on the original zero-added-derivative ffbarlambda source, with the independent full source/partner and bulk matching proofs',
        'physical_identification':'s2 for this component in the restored b_fin(0)=r_V_fin(0)=0 bulk normalization and zero independent finite source/partner counterterms; not the full two-loop Noether charge or other source words',
        'source':'f^A f^B barlambda_dot_a^E',
        'output_fields':['Lambda^C(p)','Lambda^D(v)'],
        'momentum_assignment':'p belongs to the first original Majorana output C; v belongs to the second original Majorana output D',
        'source_dotted_indices':[0,1],
        'original_spinor_order':['lambda_+','lambda_-','barlambda_dot+','barlambda_dot-'],
        'original_tensor_shape':[2,4,4],
        'unrestricted_recovery_momenta':BASIS.POINT,
        'all_four_bidegrees':[(degree,3-degree) for degree in range(4)],
        'coupling_and_loop_factor':'g**3/(16*pi**2)**2',
        'kernel_convention':'ordered amputated external gauginos. Rebuilding the local density with both output colours, spinor indices and momenta summed/integrated uses the usual factor1/2 for the two identical fermions.',
        'all_unlisted_coefficients':'zero',
        'colour_convention':'literal antisymmetric F tensors with the displayed dummy labels summed; no Jacobi or rank identity',
        'scalar_monomial_convention':'[power of zeta(2), power of log(m**2)]',
        'overall_pole_subtraction':'remove negative epsilon powers only; no finite source normalization is imposed by this script',
        'input_uncompressed_sha256':input_hash,
        'exact_engine_sha256':document['exact_engine_sha256'],
        'basis_certificate':'two_loop_mixed_basis.json',
        'global_chirality_certificate':'two_loop_mixed_chirality.json',
        'physical_matching_proof_sha256':matching_dependencies,
        'recovery_justification':'the complete basis has20 columns; one point alone has an undotted ambiguity. The independent all-momentum original-tensor theorem fixes all12 undotted coefficients to zero, then the8 barred coefficients are recovered uniquely and all32 entries are checked.',
        'basis':[{
            **{key:value for key,value in item.items() if key != 'tensor'},
            'complete_original_tensor':BASIS.encoded(item['tensor'])}
            for item in symbolic],
        'families':output,'findings':findings,
        'nonzero_Lie_algebra_witness':{
            'structure_constants':'F_abc = epsilon_abc with epsilon_012=1',
            'adjoint_index_range':[0,1,2],'fixed_original_colours':fixed_colours,
            'all_original_finite_tensor_entries':BASIS.encoded(finite_lie_tensor),
            'source_dot0_output_barlambda_dotplus_barlambda_dotplus':'5/24',
            'normalization':'g**3/(16*pi**2)**2',
            'scope':'a nonzero check of the full unreduced answer, not a replacement for it'},
        'all_checks_pass':True,'checks':checks,
        'full_original_entry_reconstruction_checks':entry_checks}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input',type=Path,default=HERE/'two_loop_mixed_all.json.gz')
    parser.add_argument('--output',type=Path,default=HERE/'two_loop_mixed_coefficients.json')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    raw = SERIAL.audit_bytes(args.input)
    result = reconstruction(json.loads(raw),hashlib.sha256(raw).hexdigest())
    encoded = json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert args.output.read_text() == encoded
    else:
        args.output.write_text(encoded)
    print(json.dumps({'all_checks_pass':True,
        'full_original_entry_reconstruction_checks':result['full_original_entry_reconstruction_checks'],
        'findings':result['findings']},sort_keys=True))
