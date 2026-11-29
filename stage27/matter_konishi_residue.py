#!/usr/bin/env python3
"""Exact original-source one-loop adjoint Konishi two-gaugino amplitude.

This is a direct amplitude calculation in the BMHV continuation constructed
in matter_bmhv.py.  It does not read the heat-kernel or current-anomaly
coefficient.  Both original external four-component spinor indices and
uncontracted color tensors are retained until the separate comparison.
"""
from collections import defaultdict
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import sympy as sp

import matter_bmhv as M

E, B = M.E, M.B
HERE = Path(__file__).resolve().parent


class RecordedRing(M.MatterRing):
    def __init__(self):
        super().__init__(E.Model, E.ExactEngine(n_ext=2, emax=0))
        self.colour_basis = set()

    def colour(self, terms, line_pairs, assign, externals):
        result = super().colour(terms, line_pairs, assign, externals)
        if result is not None:
            self.colour_basis.add(result[1])
        return result


def add_result(total, result, weight=1):
    for colour, momentum in result.items():
        destination = total.setdefault(colour, {})
        for powers in momentum.values():
            for power, tensor in powers.items():
                destination[power] = destination.get(power, 0) + tensor*weight


def add_accumulator(total, result, weight=1):
    for colour, powers in result.items():
        destination = total.setdefault(colour, {})
        for power, tensor in powers.items():
            destination[power] = destination.get(power, 0) + tensor*weight


def retain_zeros(accumulator, basis):
    for colour in basis:
        if colour not in accumulator or not accumulator[colour]:
            accumulator[colour] = {0: np.array([[E.N_RING.zero]*4 for _ in range(4)], dtype=object)}


def scalar(value):
    return str(sp.expand(E.polynomial_expression(value)))


def serialize(accumulator):
    return [{"colour_tensor": colour,
             "hat_powers": [{"power": power, "shape": list(tensor.shape),
                              "entries": [scalar(v) for v in tensor.flat]}
                             for power, tensor in sorted(powers.items())]}
            for colour, powers in sorted(accumulator.items())]


def residues(accumulator):
    output = []
    poles_zero = True
    nonzero_finite = 0
    for colour, powers in sorted(accumulator.items()):
        pole = np.empty((4,4), dtype=object)
        finite = np.empty((4,4), dtype=object)
        numerator = np.empty((4,4), dtype=object)
        for index in np.ndindex((4,4)):
            expression = sum((tensor[index]*E.N**power for power, tensor in powers.items()), E.N_RING.zero)
            numerator[index] = scalar(expression)
            pole[index], finite[index] = E.laurent_local_parts(expression)
        nzp = [{"indices": list(index), "value": str(pole[index])}
               for index in np.ndindex((4,4)) if pole[index] != 0]
        nzf = [{"indices": list(index), "value": str(finite[index])}
               for index in np.ndindex((4,4)) if finite[index] != 0]
        poles_zero &= not nzp
        nonzero_finite += len(nzf)
        output.append({"colour_tensor": colour, "shape": [4,4],
                       "numerator": list(numerator.flat),
                       "pole": [str(x) for x in pole.flat],
                       "finite": [str(x) for x in finite.flat],
                       "nonzero_pole_entries": nzp, "nonzero_finite_entries": nzf})
    return {"residues": output, "all_poles_zero": poles_zero,
            "nonzero_finite_entries": nonzero_finite}


def calculate(component=0, closed=False):
    insertion = M.operator(component, closed)
    evanescent = M.E_operator(component, closed)
    yukawas = (M.Yukawa(False), M.Yukawa(True))
    defects = (M.Delta_three_fermions(), M.Delta_scalar_derivative())
    external = [("L",0,"C"),("L",1,"D")]
    categories = {}
    total = {}
    # Each piece carries sqrt(2)g^2.  In E*Ybar*Ybar there are three
    # sqrt(2)'s rather than one, hence the additional exact factor 2.
    configurations = [("E", evanescent, [list(pair) for pair in itertools.product(yukawas, repeat=2)], 2)]
    for delta in defects:
        sequences = []
        for yukawa in yukawas:
            sequences += [[delta,yukawa],[yukawa,delta]]
        configurations.append((delta.name, insertion, sequences, -1))
    for name, source, sequences, weight in configurations:
        accumulated = {}
        sequence_results = []
        ring = RecordedRing()
        for sequence in sequences:
            ring.colour_basis.clear()
            local = {}
            add_result(local, ring.run(source,sequence,external,order=2), weight)
            retain_zeros(local,ring.colour_basis)
            add_accumulator(accumulated,local)
            local_residues=residues(local)
            assert local_residues["all_poles_zero"],(component,closed,name,[v.name for v in sequence])
            sequence_results.append({"vertices":[v.name for v in sequence],
                                     "raw_numerator":serialize(local),**local_residues})
        part = residues(accumulated)
        assert part["all_poles_zero"]
        assert ring.E.uv_degrees_seen <= {1}, (name,ring.E.uv_degrees_seen)
        categories[name] = {"angular_half_ranks_seen":sorted(ring.E.uv_degrees_seen),
                            "sqrt2_g2_weight":weight,
                            "sequences":sequence_results,
                            "raw_numerator":serialize(accumulated), **part}
        add_accumulator(total,accumulated)
        print(f"component={component} closed={closed} {name}: "
              f"poles_zero={part['all_poles_zero']}, nonzero={part['nonzero_finite_entries']}", flush=True)
    return {"original_source_component":component,
            "source_component_name":"psi_plus+i*sqrt(2)*barF_antifield" if component==0 else "psi_minus (no antifield completion)",
            "closed_adjoint_trace":closed,
            "categories":categories,"raw_numerator":serialize(total), **residues(total)}


def negative_controls():
    source=M.operator(0,True)
    yukawa=M.Yukawa(True)
    defect=M.Delta_three_fermions()
    external=[("L",0,"C"),("L",1,"D")]
    omitted=M.vertex("wrong_defect_without_Qphi_Yukawa",defect.terms[:2],1)
    wrong={}
    ring=RecordedRing()
    for sequence in ((omitted,yukawa),(yukawa,omitted)):
        add_result(wrong,ring.run(source,sequence,external,order=2),-1)
    missing_yukawa=residues(wrong)
    assert not missing_yukawa["all_poles_zero"],"Omitting Qphi variation failed to expose the ordinary pole"

    class NoHatPropagator(RecordedRing):
        def propagator(self,left,right,momentum,axis_left,axis_right):
            branches=super().propagator(left,right,momentum,axis_left,axis_right)
            return branches[:1] if left.f=="M" else branches

    wrong={}
    ring=NoHatPropagator()
    for sequence in ((defect,yukawa),(yukawa,defect)):
        add_result(wrong,ring.run(source,sequence,external,order=2),-1)
    missing_hat=residues(wrong)
    assert missing_hat["all_poles_zero"] and missing_hat["nonzero_finite_entries"]==0
    return {"omit_Qphi_Yukawa_variation":{"ordinary_pole_is_nonzero":True,
               "pole_entries":[entry for row in missing_yukawa["residues"] for entry in row["nonzero_pole_entries"]],
               "finite_coefficient_not_interpreted":"Nonzero R0; angular pole-factor finite term is not a full finite amplitude"},
            "omit_all_hatted_matter_propagators":{"incorrectly_erases_nonzero_anomaly":True},
            "wrong_source_component":"barphi*psi_minus is computed separately and vanishes in all original external entries"}


def main():
    conventions = M.exact_convention_checks()
    result = {str((component,closed)): calculate(component,closed)
              for component,closed in itertools.product((0,1),(False,True))}
    assert all(value["all_poles_zero"] for value in result.values())
    assert result["(0, True)"]["nonzero_finite_entries"]==2
    assert result["(0, False)"]["nonzero_finite_entries"]==4
    assert result["(1, True)"]["nonzero_finite_entries"]==0
    assert result["(1, False)"]["nonzero_finite_entries"]==0
    report = {"title":"Original adjoint chiral BMHV source amplitude, W=0, two-gaugino sector",
              "source":"barphi^A (psi_+^B+i sqrt(2) barF^ddagger,B), and its adjoint color trace",
              "units":"sqrt(2)*g^2/(16*pi^2)",
              "external_fields":"Lambda_i^C Lambda_j^D with both i,j=0,1,2,3 retained",
              "source_ordering":"E_O minus Delta0 tensor O because the source is odd",
              "loop_order":1,"coupling_order":2,"external_momentum_degree":0,
              "convention_checks":conventions,"results":result,
              "negative_controls":negative_controls(),
              "sha256_inputs":{str(path.relative_to(M.ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                               for path in (HERE/"matter_bmhv.py",M.ROOT/"stage25"/"bmhv.py",
                                            M.ROOT/"stage22"/"homotopy-bridge-manuscript.py",
                                            M.ROOT/"stage25"/"conventions.py",M.ROOT/"stage26"/"dr_g3_engine.py",
                                            M.ROOT/"stage26"/"dr_g3_tensors.py")},
              "all_pass":True,
              "status":"Exact amplitude established; connected topology and finite-source scope are checked separately in matter_konishi_scope.py, and the independent comparison is in matter_konishi_compare.py. No full matter-sector or nonzero-superpotential result is claimed."}
    (HERE/"matter_konishi_residue.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({key:{"all_poles_zero":value["all_poles_zero"],
                           "nonzero_finite_entries":value["nonzero_finite_entries"],
                           "residues":value["residues"]} for key,value in result.items()},indent=2))


if __name__ == "__main__":
    main()
