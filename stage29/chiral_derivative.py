#!/usr/bin/env python3
"""Original BMHV matter triangles with arbitrary holomorphic source derivatives.

Every directed matrix word and external spinor entry is retained.  This
module evaluates graph contributions; source Ward completion is stated
separately in the accompanying note.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'stage28'))
import chiral_backend as C
import chiral_open_colour as O
import exact_fp_engine as F
import derivative_q1 as D


class OpenMatterFPRing(C.M.MatterRing, F.ExactFPRing):
    evaluate = C.M.clone_function(F.ExactFPRing.evaluate, PARITY=C.M.PARITY)
    colour = O.OpenColourRing.colour
    lfactor = F.ExactFPRing.lfactor
    record_raw_degree = F.ExactFPRing.record_raw_degree

    def __init__(self, word):
        F.ExactFPRing.__init__(self, C.E.Model, F.ExactFPEngine(2, nx=3), ldeg=1)
        self.word = word
        self.contractions = set()

    def den_line(self, slot):
        return slot.f not in ('F', 'Fb')


def calculate(kind, component=0):
    assert kind in ('susy', 'gauge')
    source = C.source(component)
    source.terms[0].colour = [('source_derivative', 'y', 'x')]
    source.terms[0].letter = ['X', 'Y']
    source.terms[0].weight = ['1', '1']
    source.terms[0].genE = False
    defect = C.supersymmetry_defect() if kind == 'susy' else C.gauge_defect()
    yukawa = C.yukawa_bar()
    external = [('L', 0, 'A'), ('L', 1, 'B')] if kind == 'susy' else [('c', 0, 'A'), ('L', 1, 'B')]
    total = {}
    census = []
    for word in O.WORDS:
        ring = OpenMatterFPRing(word)
        for sequence in ((defect, yukawa), (yukawa, defect)):
            output = ring.run(source, list(sequence), external, order=2)
            for key, polynomial in output.items():
                for powers, dimensional in polynomial.items():
                    slot = total.setdefault(key, {}).setdefault(powers, {})
                    for ndegree, tensor in dimensional.items():
                        slot[ndegree] = slot[ndegree] - tensor if ndegree in slot else -tensor
        census.append({'word': O.word_name(word),
                       'angular_ranks': sorted(ring.E.angular_ranks),
                       'delta_powers': sorted(ring.E.delta_powers),
                       'barred_degrees_with_hatted_factor': sorted(ring.E.raw_barred_degrees_in_evanescent_branches)})
    return {'results': {'Delta': total}, 'mons': ring.mons, 'census': census,
            'kind': kind, 'component': component}


def coefficients(data, left_word=(), right_word=(), dimensional_power=1):
    return D.evaluate_words(data, tuple(left_word), tuple(right_word), dimensional_power=dimensional_power)


def uniform_moment(left_word=(), right_word=(), exchange=False):
    """Twice the full triangle-simplex moment in unrestricted momenta."""
    momenta = sp.symbols('p0:8')
    x0, x1, x2 = sp.symbols('x0:3')
    p = [sum(F.CV.SIG[mu][0, a] * momenta[mu] for mu in range(4)) for a in range(2)]
    q = [sum(F.CV.SIG[mu][0, a] * momenta[4 + mu] for mu in range(4)) for a in range(2)]
    if exchange:
        p, q = q, p
    value = sp.prod(sp.I * (x0*p[a] + (x0+x1)*q[a]) for a in left_word)
    value *= sp.prod(sp.I * ((x1+x2)*p[a] + x2*q[a]) for a in right_word)
    return 2 * D.dirichlet(value, (x0, x1, x2))


def canonical_density(data):
    """Bring each original routing to the same triangle by parameter relabeling.

    This compares the entire generating density, rather than deducing the
    all-derivative assertion from finitely many derivative examples.
    """
    p = sp.symbols('p0:8')
    x = sp.symbols('x0:3')
    output = {}
    permutations_seen = set()
    for (colour, signature), polynomial in data['results']['Delta'].items():
        if not any(not tensor.is_zero for dimensional in polynomial.values() for tensor in dimensional.values()):
            continue
        _, _, shifted = D.shifted_slot_momenta(signature)
        exchange = colour.startswith('rho_B')
        pplus = [sum(F.CV.SIG[mu][0, a] * p[mu + 4*exchange] for mu in range(4)) for a in range(2)]
        qplus = [sum(F.CV.SIG[mu][0, a] * p[mu + 4*(not exchange)] for mu in range(4)) for a in range(2)]
        target = [[x[0]*pplus[a] + (x[0]+x[1])*qplus[a] for a in range(2)],
                  [(x[1]+x[2])*pplus[a] + x[2]*qplus[a] for a in range(2)]]
        valid = []
        for perm in itertools.permutations(range(3)):
            sub = {x[j]: x[perm[j]] for j in range(3)}
            if all(sp.expand((shifted[slot][a].subs(sub, simultaneous=True)-target[slot][a]).subs(x[2],1-x[0]-x[1])) == 0
                   for slot, a in itertools.product(range(2), repeat=2)):
                valid.append(perm)
        assert len(valid) == 1, (colour, signature, valid)
        perm = valid[0]
        permutations_seen.add(perm)
        for powers, dimensional in polynomial.items():
            multiplier = sp.prod(v**a for v, a in zip(p, powers[:8]))
            multiplier *= sp.prod(x[perm[j]]**powers[8+j] for j in range(3))
            for ndegree, tensor in dimensional.items():
                for index in itertools.product(*(range(n) for n in tensor.shape)):
                    value = tensor[index]
                    if not value:
                        continue
                    key = (colour, index, ndegree)
                    output[key] = output.get(key, 0) + multiplier*F.expression(value)
    output = {key:sp.expand(value.subs(x[2],1-x[0]-x[1])) for key,value in output.items()
              if sp.expand(value.subs(x[2],1-x[0]-x[1])) != 0}
    return output, sorted(permutations_seen)


def certificate():
    checks = {}
    def check(name, condition):
        checks[name] = bool(condition)
        assert condition, name
    p = sp.symbols('p0:8')
    # The physical action breaking is zero before either propagator or
    # source derivative is attached. This covers every derivative-loop
    # degree of the n^0 branches, not merely the ldeg=1 evaluation.
    original=C.supersymmetry_defect().terms
    for i,j,k in itertools.product(range(4),repeat=3):
        value=(F.expression(original[0].tensor[i,j,k])+F.expression(original[1].tensor[i,j,k])
               +F.expression(original[0].tensor[k,j,i])-F.expression(original[1].tensor[k,j,i]))/2
        value+=F.expression(original[3].tensor[i,j,k])
        check('preintegration_physical_Fierz_'+str((i,j,k)),sp.expand(value)==0)
    datasets = {kind:calculate(kind) for kind in ('susy','gauge')}
    densities = {}
    for kind,data in datasets.items():
        density, permutations = canonical_density(data)
        densities[kind] = {'parameter_permutations':permutations,
            'full_nonzero_density':[{'colour':key[0],'spinor_genE_genL':key[1],
                'dimensional_power':key[2],'value':str(value)} for key,value in sorted(density.items())]}
        shape = (4,4) if kind=='susy' else (4,)
        for word in O.WORDS:
            colour = O.word_name(word)
            for spinor in itertools.product(range(4),repeat=len(shape)):
                for genL in range(len(data['mons'])):
                    for ndegree in (0,1,2):
                        expected = 0
                        if genL == 0 and ndegree == 1:
                            if kind=='susy' and word in (('AB',True,False),('BA',True,False)) and min(spinor)>=2:
                                expected = -sp.I*F.CV.EPS_UP[spinor[0]-2,spinor[1]-2]
                            if kind=='gauge' and word in (('AB',False,False),('AB',True,False)):
                                expected = -sp.I/2*sum(p[mu]*(sp.eye(4)[0,:]*F.CV.GAMMA[mu]*sp.diag(0,0,1,1))[spinor[0]] for mu in range(4))
                        actual = density.get((colour,spinor+(0,genL),ndegree),0)
                        check('complete_density_'+str((kind,word,spinor,genL,ndegree)),sp.expand(actual-expected)==0)
        check(kind+'_no_connection_axis',all(key[1][-2]==0 for key in density))
        check(kind+'_no_unchecked_dimension_degree',all(key[2] in (0,1,2) for key in density))
    # Independent explicit parameter integration checks selected words of
    # both dotted components, without a momentum specialization.
    words=[((),()),((0,),()),((),(0,)),((0,),(1,)),((1,0),(0,1)),((0,0,1),(1,)),((),(1,0,1))]
    examples=[]
    for left,right in words:
        for kind,data in datasets.items():
            actual=coefficients(data,left,right)
            moment=uniform_moment(left,right)
            exchange=uniform_moment(left,right,True)
            shape=(4,4) if kind=='susy' else (4,)
            for word in O.WORDS:
                colour=O.word_name(word)
                for spinor in itertools.product(range(4),repeat=len(shape)):
                    expected=0
                    if kind=='susy' and word in (('AB',True,False),('BA',True,False)) and min(spinor)>=2:
                        expected=sp.I*F.CV.EPS_UP[spinor[0]-2,spinor[1]-2]*(moment if word[0]=='AB' else exchange)
                    if kind=='gauge' and word in (('AB',False,False),('AB',True,False)):
                        expected=sp.I/2*moment*sum(p[mu]*(sp.eye(4)[0,:]*F.CV.GAMMA[mu]*sp.diag(0,0,1,1))[spinor[0]] for mu in range(4))
                    check('word_'+str((kind,left,right,word,spinor)),sp.expand(actual.get((colour,spinor),0)-expected)==0)
            check('pole_'+str((kind,left,right)),not coefficients(data,left,right,0))
        examples.append({'left_word':left,'right_word':right,'uniform_moment':str(moment),'exchanged_moment':str(exchange)})
    # The counterterm has exactly the same derivative polynomial on its
    # original vector and gaugino. Its BRST variation replaces V by ip c.
    # Its Q variation replaces V by the original XIV C gamma Lambda row.
    vector_Q=[F.CV.XIV.T*F.CV.C4*gamma for gamma in F.CV.GAMMA]
    for a,b in itertools.product(range(4),repeat=2):
        value=sum(vector_Q[mu][a]*(sp.eye(4)[0,:]*F.CV.GAMMA[mu]*sp.diag(0,0,1,1))[b] for mu in range(4))
        target=2*sp.I*F.CV.EPS_UP[a-2,b-2] if a>=2 and b>=2 else 0
        check('original_QV_full_spinor_'+str((a,b)),sp.expand(value-target)==0)
    return {'title':'Exact original BMHV two-gaugino source triangles for every finite holomorphic derivative word',
            'units':'sqrt(2)*g^2/(16*pi^2)',
            'density_proof':'Every original routing is relabeled onto one common triangle; all source-loop generating terms cancel as full tensors. The surviving density is independent of all Feynman parameters. The complete original physical action-breaking Fierz tensor is zero before any propagator/source derivative, covering all n^0 generator degrees.',
            'densities':densities,'examples':examples,'check_count':len(checks),'all_checks_pass':all(checks.values()),'checks':checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    output = certificate()
    path = Path(__file__).with_suffix('.json')
    content = json.dumps(output, indent=2) + '\n'
    if args.check:
        assert path.read_text() == content
    else:
        path.write_text(content)
    print(json.dumps({'check_count':output['check_count'],'all_checks_pass':output['all_checks_pass']}))


if __name__ == '__main__':
    main()
