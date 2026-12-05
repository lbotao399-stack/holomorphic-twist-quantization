#!/usr/bin/env python3
"""One holomorphic derivative, open A,B, pure SYM, Stage 36 conventions.
Run adjacent to run_ff.py from a checkout of the pinned ring engine.
"""
import json
import sys
from math import prod
import time
import numpy as np
import run_ff as R

L, B, MD = R.L, R.B, R.MD
ANGULAR_SCALE = prod(range(4, 16, 2))


def uv_scaled(self, tensor, hat_rank):
    """Compute angular residues without floating-point divisions.

    All input tensors have small dyadic entries. Use a common integer
    multiple of every angular denominator, then divide only in SymPy.
    """
    out = {}
    for (m, loop_monomial, ext_monomial), value in tensor.t.items():
        rank = sum(loop_monomial) + hat_rank
        if rank + 4 != 2*m or any(j % 2 for j in loop_monomial):
            continue
        den = prod(range(4, 4+rank, 2))
        assert ANGULAR_SCALE % den == 0
        num = prod(B.dfact(j-1) for j in loop_monomial)
        term = value * (num * (ANGULAR_SCALE//den))
        out[ext_monomial] = out.get(ext_monomial, 0) + term
    return out


def enable_scaled_angular():
    B.Engine.uv = uv_scaled
    def exact_number(z):
        v = complex(z)
        return (L.sp.Rational(v.real) + L.sp.I * L.sp.Rational(v.imag))/ANGULAR_SCALE
    L.num = exact_number



def derivative(terms, direction):
    """Derivative of a full letter: sum the momenta of every slot."""
    row = np.array([1j * s[0, direction] for s in MD.SIG])
    return [
        B.Term(t.slots, np.multiply.outer(t.tensor, row),
               [*t.mom_slots, j], t.hat_mom, t.bilinears, t.colour,
               name=t.name, order=t.order)
        for t in terms for j in range(len(t.slots))
    ]


def connection(letter, out_color, direction):
    """Colour-explicit g[V_+, letter], with the extra field at source."""
    inner = "_derivative_inner"
    vec = B.Term([B.Slot("V", "connection_vector")],
                 MD.g * np.array([s[0, direction] for s in MD.SIG]),
                 name="connection")
    prod = MD.product([vec], letter(inner), "connection")
    return [
        B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears,
               [*t.colour, (out_color, "1connection_vector", inner)],
               name=t.name, order=t.order + 1) for t in prod.terms
    ]


def sources(site, kind, direction):
    def factor(letter, index):
        if site != index:
            return letter(index)
        return (derivative(letter(index), direction) if kind == "partial"
                else connection(letter, index, direction))

    marked_a = MD.product(factor(MD.E_f, "A"), factor(MD.f_part, "B"), "Ea")
    marked_b = MD.product(factor(MD.f_part, "A"), factor(MD.E_f, "B"), "Eb")
    base = MD.product(factor(MD.f_part, "A"), factor(MD.f_part, "B"), "O")
    return B.Vertex("E", [*marked_a.terms, *marked_b.terms], 0), base


def crunch(mode, site, kind, direction, order):
    if site == "0":
        ops = R.RS.operators()["ff"]
        ev, bare = ops["E"], ops["O"]
    else:
        ev, bare = sources(site, kind, direction)
    ext = [("L", 0, "C")] + [("V", j, "DE"[j-1]) for j in range(1, order)]
    emax = 4 - order + (site != "0")
    start = time.time()
    if mode.startswith("connection-"):
        # Keep literal [V, .] terms separate by whether V lies on the loop.
        class ConnectionRing(L.P.PDRing):
            def evaluate(self, terms, legs, lines, assign, externals, results):
                slot, = [j for j, s in enumerate(terms[0].slots)
                         if s.col.endswith("connection_vector")]
                if (((0, slot) in assign) == (mode == "connection-exterior")):
                    super().evaluate(terms, legs, lines, assign, externals, results)
        L.P.PDRing = ConnectionRing
        data = L.run_family(ev, L.sequences(R.ORD, order), ext, order, emax)
    elif mode == "ordinary":
        data = L.run_family(ev, L.sequences(R.ORD, order), ext, order, emax)
    elif mode == "bulk":
        data = L.run_family(bare, L.sequences(R.ORD, order-1, extra=R.D0),
                            ext, order, emax)
    else:
        raise ValueError(mode)
    name = f"desc-{order}-{mode}-{site}-{kind}-{direction}.json"
    dest = L.OUT / name
    dest.write_text(json.dumps(data, indent=0) + "\n")
    print(name, len(data), sum(map(len, data.values())), round(time.time()-start, 2))


if __name__ == "__main__":
    mode, site, kind, direction, order = sys.argv[1:]
    enable_scaled_angular()
    crunch(mode, site, kind, int(direction), int(order))
