#!/usr/bin/env python3
"""Exact Gaussian-rational version of the existing BMHV ring at zero
external Taylor degree, retaining the full (4+n)(6+n) angular denominator.

The physical vertices are rebuilt directly from the exact manuscript
Clifford matrices. Tensors use checked integer real/imaginary arrays and an
exact denominator; dimensional polynomials use QQ(i)[n]. Every integer
contraction has a proved range bound before the machine operation.

The existing enumeration of Wick signs, colours and hat words is unchanged.
Its sole floating literal, the ring orientation factor 0.5, is replaced
by the exact rational half by an asserted AST transformation.
"""
import ast
import hashlib
import inspect
import sys
import textwrap
from pathlib import Path
from itertools import product

import numpy as np
import sympy as sp
from sympy.polys.domains import QQ_I
from dr_g3_tensors import Tensor

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage25"))
import bmhv as B
import conventions as CV

EXACT_HALF = QQ_I.from_sympy(sp.Rational(1, 2))
EXACT_I = QQ_I.from_sympy(sp.I)
N_RING = QQ_I.poly_ring("n")
N = N_RING.gens[0]
COMMON_DENOMINATOR = (N + 4) * (N + 6)


def array(values):
    return Tensor.from_values(values)


def zero(shape):
    return Tensor.zeros(shape)


def term(slots, tensor, **kwargs):
    # Term's original constructor only validates the slot metadata/shape.
    # The placeholder carries no physical coefficient.
    exact = array(tensor)
    result = B.Term(slots, np.zeros(exact.shape, dtype=complex), **kwargs)
    result.tensor = exact
    return result


class Model:
    GCI = array([(g * CV.C4.inv()).tolist() for g in CV.GAMMA])
    G5CI = array((CV.G5 * CV.C4.inv()).tolist())


class ExactEngine(B.Engine):
    def __init__(self, n_ext=3, emax=0):
        assert emax == 0, "This certificate computes the momentum-independent local coefficient only."
        super().__init__(n_ext, emax)
        self.uv_degrees_seen = set()

    def mul(self, left, right, contract=()):
        ia = [left.axes.index(a) for a, b in contract]
        ib = [right.axes.index(b) for a, b in contract]
        axes = [a for j, a in enumerate(left.axes) if j not in ia] + [
            b for j, b in enumerate(right.axes) if j not in ib]
        output = {}
        for (m1, k1, e1), x in left.t.items():
            for (m2, k2, e2), y in right.t.items():
                if sum(e1) + sum(e2) > self.EMAX:
                    continue
                if x.is_zero or y.is_zero:
                    continue
                value = x.contract(y, ia, ib)
                if value.is_zero:
                    continue
                key = (m1 + m2, tuple(p + q for p, q in zip(k1, k2)),
                       tuple(p + q for p, q in zip(e1, e2)))
                output[key] = output[key] + value if key in output else value
        output = {key: value for key, value in output.items() if not value.is_zero}
        return B.PT(axes, output)

    def scalar(self, c=1):
        return B.PT([], {(0, self.zero_k, self.zero_e): array(c)})

    def momvec(self, mom, axis):
        sk, _ = mom
        if not sk:
            return B.PT([axis], {})
        out = {}
        for mu in range(4):
            power = [0] * 4
            power[mu] = 1
            v = zero((4,))
            v[mu] = QQ_I(sk)
            out[(0, tuple(power), self.zero_e)] = v
        return B.PT([axis], out)

    def inv_sq(self, mom):
        assert mom[0] in (-1, 1)
        return B.PT([], {(1, self.zero_k, self.zero_e): array(1)})

    def uv(self, polynomial, hat_count):
        """Return the exact numerator with common angular denominator.

        A rank-2j angular moment has denominator prod_(i<j)(4+n+2i).
        j=0,1,2 occur for the g^3 channels. Keeping its quotient into the
        common denominator avoids dropping an evanescent finite term.
        """
        out = {}
        for (m, ke, ee), value in polynomial.t.items():
            degree = sum(ke)
            if (degree + hat_count) % 2 or degree + hat_count + 4 != 2*m:
                continue
            if any(power % 2 for power in ke):
                continue
            j = (degree + hat_count) // 2
            assert 0 <= j <= 2, (m, ke, hat_count)
            self.uv_degrees_seen.add(j)
            factor = N_RING.one
            for power in ke:
                factor *= B.dfact(power - 1)
            for i in range(j, 2):
                factor *= N + 4 + 2*i
            # Force the polynomial domain here; earlier tensor contractions
            # stay in its smaller exact coefficient field QQ(i).
            converted = np.empty(value.shape, dtype=object)
            for idx in np.ndindex(value.shape):
                converted[idx] = N_RING(value[idx]) * factor
            out[ee] = out.get(ee, 0) + converted
        return out


class ExactRing(B.Ring):
    def propagator(self, sa, sb, mom_first, ax_a, ax_b):
        E = self.E
        den = E.inv_sq(mom_first)
        if sa.f == "V":
            if sa.hat:
                return [(den, [], True)]
            gauge = B.PT([ax_a, ax_b], {
                (0, E.zero_k, E.zero_e): array(sp.eye(4).tolist())})
            return [(E.mul(gauge, den), [], False)]
        if sa.f == "L":
            momentum = E.momvec(mom_first, "_mu")
            tensor = B.PT(["_mu", ax_a, ax_b], {
                (0, E.zero_k, E.zero_e): self.M.GCI * (-EXACT_I)})
            bar = E.mul(E.mul(momentum, tensor, [("_mu", "_mu")]), den)
            hat = B.PT([ax_a, ax_b], {
                (0, E.zero_k, E.zero_e):
                    self.M.G5CI * (-EXACT_I) * mom_first[0]})
            return [(bar, [], False), (E.mul(hat, den), [("K",)], False)]
        if (sa.f, sb.f) == ("c", "cb"):
            return [(den, [], False)]
        if (sa.f, sb.f) == ("cb", "c"):
            return [(E.scale(den, -1), [], False)]
        raise ValueError((sa.f, sb.f))


def _lift_evaluate():
    source = textwrap.dedent(inspect.getsource(B.Ring.evaluate))
    tree = ast.parse(source)
    floating = [node.value for node in ast.walk(tree)
                if isinstance(node, ast.Constant) and isinstance(node.value, float)]
    assert floating == [0.5], floating

    class ExactLiteral(ast.NodeTransformer):
        def visit_Constant(self, node):
            if isinstance(node.value, float):
                assert node.value == 0.5
                return ast.copy_location(ast.Name(id="EXACT_HALF", ctx=ast.Load()), node)
            return node

    tree = ast.fix_missing_locations(ExactLiteral().visit(tree))
    namespace = dict(B.__dict__)
    namespace["EXACT_HALF"] = EXACT_HALF
    exec(compile(tree, str(Path(__file__)) + ":exact_Wick_evaluate", "exec"), namespace)
    return namespace["evaluate"], hashlib.sha256(source.encode()).hexdigest()


ExactRing.evaluate, ORIGINAL_WICK_EVALUATOR_SHA256 = _lift_evaluate()


def exact_vertices():
    C, gamma, chirality, xi = CV.C4, CV.GAMMA, CV.G5, CV.XI4
    bar_tensor = np.empty((4, 4, 4), dtype=object)
    delta_bar = np.empty((4, 4, 4), dtype=object)
    delta_hat = np.empty((4, 4, 4), dtype=object)
    for i, mu, j in product(range(4), repeat=3):
        bar_tensor[i, mu, j] = (C * gamma[mu])[i, j] / 2
    for i, b, j in product(range(4), repeat=3):
        delta_bar[i, b, j] = -sp.I / 2 * sum(
            (C * gamma[mu])[i, j] * (xi.T * C * gamma[mu])[b]
            for mu in range(4))
        delta_hat[i, b, j] = -sp.I / 2 * (C * chirality)[i, j] * (xi.T * C * chirality)[b]
    gg = B.Vertex("gg", [
        term([B.Slot("L", "x"), B.Slot("V", "y"), B.Slot("L", "z")],
             bar_tensor, bilinears=[(0, 2, [])], colour=[("x", "y", "z")], name="gg_bar"),
        term([B.Slot("L", "x"), B.Slot("V", "y", True, "m"), B.Slot("L", "z")],
             (C * chirality / 2).tolist(), bilinears=[(0, 2, ["m"])],
             colour=[("x", "y", "z")], name="gg_hat")], 1)
    delta = B.Vertex("Delta0", [
        term([B.Slot("L", "x"), B.Slot("L", "y"), B.Slot("L", "z")],
             delta_bar, bilinears=[(0, 2, []), ("c", 1, [])],
             colour=[("x", "y", "z")], name="Delta_bar"),
        term([B.Slot("L", "x"), B.Slot("L", "y"), B.Slot("L", "z")],
             delta_hat, bilinears=[(0, 2, ["m"]), ("c", 1, ["m"])],
             colour=[("x", "y", "z")], name="Delta_hat")], 1)
    return gg, delta


def exact_operator(left, right):
    """Original ordered Lambda_left^A Lambda_right^B, component numbers 0..3."""
    assert left in range(4) and right in range(4)
    tensor = sp.zeros(4)
    tensor[left, right] = 1
    return B.Vertex(f"Lambda{left}Lambda{right}", [
        term([B.Slot("L", "1x"), B.Slot("L", "2x")], tensor.tolist(),
             bilinears=[("c", 0, []), ("c", 1, [])],
             colour=[("d", "1x", "A"), ("d", "2x", "B")], name="ordered_LL")], 0)


def polynomial_expression(value):
    if hasattr(value, "as_expr"):
        return value.as_expr()
    return QQ_I.to_sympy(value)


def laurent_local_parts(numerator):
    """Laurent coefficients of the angular UV pole factor.

    The pole is R0/24 and its angular finite coefficient is
    5 R0/144 - R1/12, in units 1/(16pi^2). A full radial integral
    also has rank-dependent finite terms when R0 is nonzero.
    The certificate therefore verifies R0=0 separately for each
    source/angular-rank family before identifying the physical finite
    coefficient with -R1/12. This function alone is not a general
    finite-integral evaluator for a non-evanescent numerator.
    """
    n = sp.Symbol("n")
    expression = sp.expand(polynomial_expression(numerator))
    r0 = expression.subs(n, 0)
    r1 = sp.diff(expression, n).subs(n, 0)
    return sp.expand(r0 / 24), sp.expand(5*r0/144 - r1/12)


if __name__ == "__main__":
    gg, delta = exact_vertices()
    engine = ExactEngine()
    ring = ExactRing(Model, engine)
    result = ring.run(exact_operator(2, 2), [delta, gg, gg],
                      [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], order=3)
    print({"colour_tensors": len(result), "angular_ranks": sorted(engine.uv_degrees_seen),
           "arithmetic": "QQ(i)[n]"})
