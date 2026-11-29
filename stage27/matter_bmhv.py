#!/usr/bin/env python3
"""Literal adjoint chiral multiplet: exact BMHV source vertices.

The four-dimensional conventions and the checked Gaussian-rational tensor
arithmetic are inherited from Stages 25--26.  The old gauge model is not
changed.  M is the original matter fermion (psi_a,barpsi_dot_a); P and Pb
are phi and barphi.  They are distinct from the original gaugino L.

Every Yukawa below has its common sqrt(2) suppressed in its rational
tensor and recorded as ``sqrt2_power=1``.  No result from another regulator
is used in the construction.
"""
import ast
import hashlib
import importlib.util
import inspect
import itertools
import sys
import textwrap
import types
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage26"))
import dr_g3_engine as E

B, CV = E.B, E.CV
PARITY = dict(B.PARITY, M=1, P=0, Pb=0, F=0, Fb=0)
HAS_AXIS = dict(B.HAS_AXIS, M=True, P=False, Pb=False, F=False, Fb=False)
FERMIONS = frozenset(("L", "M"))


class Slot(B.Slot):
    def axis(self):
        return HAS_AXIS[self.f] and not self.hat


class Term:
    def __init__(self, slots, tensor, mom_slots=(), hat_mom=(), bilinears=(),
                 colour=(), name="", order=0):
        self.slots = list(slots)
        self.tensor = E.array(tensor)
        self.mom_slots = list(mom_slots)
        self.hat_mom = list(hat_mom)
        self.bilinears = list(bilinears)
        self.colour = list(colour)
        self.name, self.order = name, order
        assert self.tensor.ndim == sum(s.axis() for s in self.slots) + len(self.mom_slots)
        used = [end for a, b, _ in bilinears for end in (a, b) if end != "c"]
        expected = [i for i, s in enumerate(slots) if s.f in FERMIONS]
        assert sorted(used) == expected, (name, used, expected)


def vertex(name, terms, order, sqrt2_power=0):
    v = B.Vertex(name, terms, order)
    v.sqrt2_power = sqrt2_power
    return v


def can_line(left, right):
    if left.f == right.f and left.f in FERMIONS:
        return True
    if {left.f, right.f} in ({"P", "Pb"}, {"F", "Fb"}):
        return True
    return B.can_line(left, right)


def clone_function(function, **extra_globals):
    namespace = dict(function.__globals__)
    namespace.update(extra_globals)
    return types.FunctionType(function.__code__, namespace, function.__name__,
                              function.__defaults__, function.__closure__)


def lift_hat_method():
    source = textwrap.dedent(inspect.getsource(B.Ring.hat))
    tree = ast.parse(source)

    class MatterSpinors(ast.NodeTransformer):
        replacements = 0

        def visit_Compare(self, node):
            self.generic_visit(node)
            if (len(node.ops) == len(node.comparators) == 1
                    and isinstance(node.comparators[0], ast.Constant)
                    and node.comparators[0].value == "L"
                    and isinstance(node.ops[0], (ast.Eq, ast.NotEq))):
                self.replacements += 1
                node.ops[0] = ast.In() if isinstance(node.ops[0], ast.Eq) else ast.NotIn()
                node.comparators[0] = ast.Name(id="FERMIONS", ctx=ast.Load())
            return node

    lift = MatterSpinors()
    tree = ast.fix_missing_locations(lift.visit(tree))
    assert lift.replacements == 3, lift.replacements
    namespace = dict(B.__dict__, FERMIONS=FERMIONS)
    exec(compile(tree, str(Path(__file__)) + ":matter_hat_chains", "exec"), namespace)
    return namespace["hat"], hashlib.sha256(source.encode()).hexdigest()


class MatterRing(E.ExactRing):
    run = clone_function(B.Ring.run, can_line=can_line)
    evaluate = clone_function(E.ExactRing.evaluate, PARITY=PARITY)

    def propagator(self, left, right, momentum, axis_left, axis_right):
        if left.f == "M":
            assert right.f == "M"
            return super().propagator(Slot("L", left.col), Slot("L", right.col),
                                      momentum, axis_left, axis_right)
        if {left.f, right.f} == {"P", "Pb"}:
            return [(self.E.inv_sq(momentum), [], False)]
        if {left.f, right.f} == {"F", "Fb"}:
            return [(self.E.scalar(-1), [], False)]
        return super().propagator(left, right, momentum, axis_left, axis_right)


MatterRing.hat, ORIGINAL_HAT_CHAIN_SHA256 = lift_hat_method()


def Yukawa(antichiral):
    """Original sqrt(2)g F_xyz M_x^T C (P_L barphi_z-P_R phi_z) L_y.

    Here the constant diagonal matrices only encode the manuscript's
    original Weyl field species in its four-component kinetic packaging.
    They do not restrict, contract or discard any external output index.
    """
    matrix = CV.C4 * sp.diag(0, 0, -1, -1) if antichiral else CV.C4 * sp.diag(1, 1, 0, 0)
    scalar = "P" if antichiral else "Pb"
    return vertex("Ybar" if antichiral else "Y", [
        Term([Slot("M", "x"), Slot("L", "y"), Slot(scalar, "z")],
             matrix.tolist(), bilinears=[(0, 1, [])], colour=[("x", "y", "z")],
             name="antichiral_Yukawa" if antichiral else "chiral_Yukawa")], 1, 1)


def operator(component=0, closed=False):
    assert component in (0, 1)
    tensor = [int(j == component) for j in range(4)]
    colour = [("d", "x", "y")] if closed else [("d", "x", "A"), ("d", "y", "B")]
    return vertex("barphi_Psi_plus" if component == 0 else "barphi_psi_minus_control", [
        Term([Slot("Pb", "x"), Slot("M", "y")], tensor,
             bilinears=[("c", 1, [])], colour=colour, name="barphi_psi")], 0)


def E_operator(component=0, closed=False):
    """barphi i sqrt(2)(gammahat^m Xi)_component nabla_hat_m barphi.

    Both constant spinor ends of this formal hat word are retained.
    This routine does not discard its odd word before graph assembly.
    """
    assert component in (0, 1)
    coefficient = (CV.G5 * CV.XI4)[component]
    colour = [("d", "x", "y")] if closed else [("d", "x", "A"), ("d", "y", "B")]
    linear = Term([Slot("Pb", "x"), Slot("Pb", "y")], -coefficient,
                  hat_mom=[(1, "m")], bilinears=[("c", "c", ["m"])],
                  colour=colour, name="E_barphiPsi_linear")
    # For the open pair the A label belongs to the spectator barphi and B
    # to the covariant derivative.  The closed expression contracts them.
    nonlinear_colour = [("x", "v", "z")] if closed else [("d", "x", "A"), ("B", "v", "z")]
    nonlinear = Term([Slot("Pb", "x"), Slot("V", "v", True, "m"), Slot("Pb", "z")],
                     sp.I * coefficient, bilinears=[("c", "c", ["m"])],
                     colour=nonlinear_colour, name="E_barphiPsi_nonlinear", order=1)
    return vertex("E_barphi_Psi", [linear, nonlinear], 0, 1)


def Delta_three_fermions():
    """The complete g*M*L*M part of Q_d S_matter, with all Wick orders.

    Gauge variation of 1/2 M C gamma^M nabla_M M gives the first two
    branches.  Qphi in the antichiral Yukawa gives the last branch.
    Their four-dimensional limit cancels by the matter Fierz identity;
    their hat-word contractions are different and must not be identified.
    """
    bar = np.empty((4, 4, 4), dtype=object)
    hat = np.empty((4, 4, 4), dtype=object)
    yukawa = np.empty((4, 4, 4), dtype=object)
    right = sp.diag(0, 0, 1, 1)
    for i, j, k in itertools.product(range(4), repeat=3):
        bar[i, j, k] = -sp.I/2 * sum((CV.C4*g)[i, k]*(CV.XI4.T*CV.C4*g)[j] for g in CV.GAMMA)
        hat[i, j, k] = -sp.I/2 * (CV.C4*CV.G5)[i, k]*(CV.XI4.T*CV.C4*CV.G5)[j]
        yukawa[i, j, k] = -2*sp.I*(CV.C4*right)[i, j]*(CV.XI4.T*CV.C4)[k]
    slots = [Slot("M", "x"), Slot("L", "y"), Slot("M", "z")]
    colours = [("x", "y", "z")]
    return vertex("Delta_MLM", [
        Term(slots, bar, bilinears=[(0, 2, []), ("c", 1, [])], colour=colours, name="Delta_MLM_vector_bar"),
        Term(slots, hat, bilinears=[(0, 2, ["m"]), ("c", 1, ["m"])], colour=colours, name="Delta_MLM_vector_hat"),
        Term(slots, yukawa, bilinears=[(0, 1, []), ("c", 2, [])], colour=colours, name="Delta_MLM_Qphi_Yukawa")], 1)


def Delta_scalar_derivative():
    """Complete g*L*scalar*scalar derivative sector, modulo a total derivative.

    Q of scalar kinetic + D coupling + Q_M of Yukawa gives
    -2ig F_abc (nabla_M barphi^a)(phi^c+barphi^c)
        Xi^T C gamma^M P_L Lambda^b.
    Its bar part is identically zero because Xi is left-handed, whereas
    its hat part is retained with the original free gaugino index.
    """
    left = sp.diag(1, 1, 0, 0)
    row = CV.XI4.T * CV.C4 * CV.G5 * left
    return vertex("Delta_scalar_derivative", [
        Term([Slot("Pb", "x"), Slot("L", "y"), Slot(scalar, "z")],
             (2*row).tolist()[0], hat_mom=[(0, "m")],
             bilinears=[("c", 1, ["m"])], colour=[("x", "y", "z")],
             name="Delta_dbarphi_L_"+scalar)
        for scalar in ("P", "Pb")], 1)


def exact_convention_checks():
    """Verify the continuation's original field transformations and Fierz signs."""
    checks = []
    qphi = sp.I*sp.sqrt(2)*CV.XI4.T*CV.C4
    assert qphi == sp.Matrix([[0, -sp.I*sp.sqrt(2), 0, 0]])
    checks.append("Qphi exactly equals -i sqrt(2) xi^a psi_a")
    assert -sp.I*sp.sqrt(2)*CV.XI4 == sp.Matrix([sp.I*sp.sqrt(2), 0, 0, 0])
    checks.append("Qpsi auxiliary term and Psi antifield completion have the manuscript normalization")
    for mu in range(4):
        actual = sp.I*sp.sqrt(2)*CV.GAMMA[mu]*CV.XI4
        expected = sp.Matrix([0, 0] + [sp.sqrt(2)*CV.SIG[mu][1, j] for j in range(2)])
        assert actual == expected
        checks.append("Qbarpsi derivative mu="+str(mu))
        actual = sp.I*sp.sqrt(2)*CV.XI4.T*CV.C4*CV.GAMMA[mu]
        expected = sp.zeros(1, 4)
        for a, b in itertools.product(range(2), repeat=2):
            expected[2+b] += -sp.sqrt(2)*CV.SIG[mu][1, a]*CV.EPS_UP[a, b]
        assert actual == expected
        checks.append("QbarF derivative mu="+str(mu))
    parts = Delta_three_fermions().terms
    total = np.asarray(parts[0].tensor, dtype=object)+np.asarray(parts[2].tensor, dtype=object)
    for i, j, k in itertools.product(range(4), repeat=3):
        assert total[i, j, k]+total[k, j, i] == E.QQ_I.zero
        checks.append("matter Fierz "+str((i,j,k)))
    for mu in range(4):
        assert (CV.XI4.T*CV.C4*CV.GAMMA[mu]*sp.diag(1,1,0,0)).is_zero_matrix
        checks.append("bar scalar-derivative breaking vanishes mu="+str(mu))
    # Read only the literal free action and its BV differential, not a
    # transferred field, homotopy, anomaly table or normalization map.
    specification=importlib.util.spec_from_file_location(
        "matter_original_free_action",ROOT/"stage22"/"homotopy-bridge-manuscript.py")
    original=importlib.util.module_from_spec(specification)
    specification.loader.exec_module(original)
    matrix,*_=original.matrices(original.model("chiral"))
    matrix=matrix.subs({original.xi1:0,original.xi2:1})
    assert matrix[:,1]==sp.Matrix([0,0,0,sp.I*sp.sqrt(2)]+[0]*12)
    assert matrix[:,15]==sp.Matrix([0,0,0,-1]+[0]*12)
    assert matrix[:,2].is_zero_matrix
    for value in matrix[:,1]+sp.I*sp.sqrt(2)*matrix[:,15]:
        assert value==0
        checks.append("literal original BV completion psi_plus+i sqrt(2) barF_antifield")
    return checks


if __name__ == "__main__":
    print("Exact convention checks:", len(exact_convention_checks()))
