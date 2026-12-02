#!/usr/bin/env python3
"""Stage 34 / gauge_family: the one-loop engine of stage31/oneloop extended to the covariant gauge family sigma.

Coordinates: the engines' Psi_1-shifted coordinates (sigma-independent).  In them (see sigma_free.py)
  * the vertices of S_int(xi_0) are those of stage23/manuscript_cubic (sigma-independent);
  * the untwisted free differential M_0 (DATA key "M0") is sigma-independent and [M_0, G_sigma] = q^2;
  * d_susy (DATA key "Dl" = M - M_0) is a two-point vertex of the interaction (article ch05, Feynman rules of the
    sigma family), because [d_susy, G_sigma] = (sigma - 1) X;  at sigma = 1 it commutes with G_1 = G0 and every
    graph with a d_susy vertex on a loop line cancels, which is why the stage31 engine (free differential M = M_0 +
    Dl, gauge G0) is the sigma = 1 member of this family;
  * the gauge-fixing operator G_sigma (DATA key "Gs"), with dG = G_sigma - G0 (key "dG").
sigma is the engine ring's spare variable BASE[15] (printed as 'unused' by the engines; renamed 'sigma' in outputs).

Graph weights.  Every one-loop graph through O (cut or unmarked), and every bulk one-loop graph, is evaluated by
`chain`, which contracts a cyclic list of vertices with the engine operations (MK.cross_propagator / MC.physical_heat
for the edges that join a new vertex, MC.physical_propagator / -Laplacian for the closing edge).  With V interaction
vertices (cubic, quartic or the two-point d_susy vertex) and V+1 lines (V lines in the bulk), the factors
(-1/hbar)^V of exp(-S/hbar) and (article d_P) = -(engine propagator) give a V-independent overall sign:
  contribution to s_1 O and to O^(1)            = -chain        (stage31: s_1 = -(engine triangle); O^(1) = +T-Q-B1)
  contribution to the bulk G (graphs of -S_1[L]) = +w chain      (stage31 step0: + w d_P d_P (I1 I2))
  contribution to the bulk defect (cut bubbles) = -w chain      (stage31 step0: + w d_P {I1,I2}_Kcheck)
  contribution to the graphs of (s_0 O)_eps[L]  = -w chain      (stage31 step13_s0ct: - w d_P d_P (P I))
with w = 1/2 for bubble configurations symmetric under the affine involution of the loop momentum (stage31).
`check_chain_vs_triangle` verifies chain = MK.triangle on the standard-gauge triangle.
"""
from pathlib import Path
import itertools, json, sys, time

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
sys.path.insert(0, str(HERE))
import ol_engine as E                      # noqa: E402
import sigma_free as SF                    # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
DATA = E.DATA
SIG = E.BASE[15]
assert str(SIG) == "unused" and SIG == SF.SIGMA
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
NP, NF = E.NP, E.NF

def _prune(Mx, names):
    """drop the entries of a gauge-fixing matrix that pair a slot with cprime^dd, Bprime^dd or Bprime: these occur in no
    vertex of S_int(xi_0) (Psi_1 coordinates) and in no letter, so the pruned propagator gives identical graphs"""
    dead_cols = {"cprime^+", "Bprime^+", "Bprime"}
    dead_rows = {"cprime", "Bprime", "Bprime^+"}     # row i pairs with conj(z_i): cprime^+, Bprime^+, Bprime
    out = Mx.copy()
    for i in range(Mx.shape[0]):
        for j in range(Mx.shape[1]):
            if names[i] in dead_rows or names[j] in dead_cols:
                out[i, j] = 0
    return out


for _kind in DATA:
    _d = SF.data(_kind, check=False)
    assert all(sp.expand(x) == 0 for x in (_d["M"] - DATA[_kind]["M"]))
    _nm = _d["names"]
    DATA[_kind]["Gs"] = _prune(_d["Gs"], _nm)
    DATA[_kind]["G0p"] = _prune(DATA[_kind]["G0"], _nm)
    DATA[_kind]["dG"] = _prune((_d["Gs"] - DATA[_kind]["G0"]).applyfunc(sp.expand), _nm)
    # dG = (sigma - 1) E exactly, with E independent of sigma (checked): graphs are expanded in E-lines
    DATA[_kind]["E"] = (DATA[_kind]["dG"] / (SIG - 1)).applyfunc(sp.cancel)
    assert all(SIG not in x.free_symbols and not sp.denom(x).free_symbols for x in DATA[_kind]["E"])
    DATA[_kind]["M0"] = _d["M0"]
    DATA[_kind]["Dl"] = _d["Delta"]


def rename(s):
    return str(s).replace("unused", "sigma")


# ----------------------------------------------------------------------------------------------------------------
# the two-point d_susy vertex as an engine functional
# ----------------------------------------------------------------------------------------------------------------
def free_functional(md, modes, twisted):
    """the gauge-fixed (Psi_1) free action of manuscript_cubic.build, xi = (0,1) or xi = 0, restricted to `modes`"""
    saved = MC.XI, MC.XI_LOWER
    if not twisted:
        MC.XI = sp.Matrix([0, 0])
        MC.XI_LOWER = MC.free.source.EPS_DOWN * MC.XI
    md.active = list(dict.fromkeys(list(modes) + [md.negof[m] for m in modes]))
    try:
        out = MC.build(md)["free"]
    finally:
        MC.XI, MC.XI_LOWER = saved
        md.active = list(md.modes)
    wanted = sorted(md.idx[m] for m in modes)
    return {mono: c for mono, c in out.items() if sorted(g // NP for g in mono) == wanted}


def dsusy_vertex(md, m1, m2):
    """S_Delta = S_free(xi=(0,1)) - S_free(xi=0) on the two modes (m1, m2) (opposite momenta)"""
    S = md.S
    return S.clean(S.sub(free_functional(md, [m1, m2], True), free_functional(md, [m1, m2], False)))


# ----------------------------------------------------------------------------------------------------------------
# propagators and the generic one-loop chain
# ----------------------------------------------------------------------------------------------------------------
_DG_CACHE = {}


def DG(md, e, key):
    k = (id(md), e, key)
    if k not in _DG_CACHE:
        _DG_CACHE[k] = md.S.derivation(md.lifted(DATA, key, [e, md.negof[e]])[0], 1)
    return _DG_CACHE[k]


_ES_CACHE = {}


def ES(md, e):
    k = (id(md), e)
    if k not in _ES_CACHE:
        _ES_CACHE[k] = E.edge_space(md, [e, md.negof[e]])
    return _ES_CACHE[k]


def chain(md, verts, edges, keys, cut_at=None, cache=None):
    """cyclic one-loop contraction  V0 -e1- V1 -e2- ... -en- Vn -e_{n+1}- V0  (engine signs).
    Edge e_i joins the leg e_i of V_{i-1} to the leg -e_i of V_i; the last edge joins the leg e_{n+1} of V_n to
    the leg -e_{n+1} of V0.  keys[i]: DATA key of the propagator on edge i; cut_at: index of the cut edge or None.
    cache: optional dict memoizing the open chains V0..Vi (keyed by vertex identities, edges, keys and cut position)."""
    S = md.S
    P = verts[0]
    n = len(verts) - 1
    for i in range(1, n + 1):
        e = edges[i - 1]
        ck = None
        if cache is not None:
            ck = (tuple(id(v) for v in verts[:i + 1]), tuple(edges[:i]),
                  tuple("CUT" if cut_at == j else keys[j] for j in range(i)))
            if ck in cache:
                P = cache[ck]
                if not P:
                    return {}
                continue
        if cut_at == i - 1:
            P = MC.physical_heat(md, ES(md, e), P, verts[i])
        else:
            P = MK.cross_propagator(md, ES(md, e), DG(md, e, keys[i - 1]), P, verts[i])
        if cache is not None:
            cache[ck] = P
        if not P:
            return {}
    e = edges[n]
    if cut_at == n:
        return S.scale(-1, ES(md, e).laplacian(1)(P))
    return MC.physical_propagator(md, ES(md, e), DG(md, e, keys[n]), P)


def bubble_chain(md, A, B, e1, e2, keys, cut_at=None):
    """two-vertex loop A -e1- B -e2- A, computed as in stage31 (propagate(cut(...))): returns engine-sign polynomial"""
    return chain(md, [A, B], [e1, e2], keys, cut_at)


# ----------------------------------------------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------------------------------------------
def acc_sym(dst, src):
    for m, v in src.items():
        dst[m] = sp.expand(dst.get(m, 0) + v)


def clean_sym(d):
    out = {}
    for m, v in d.items():
        v = sp.expand(v)
        if v != 0:
            out[m] = v
    return out


def show_sym(md, d):
    return [{"fields": md.describe(m), "coefficient": rename(v)} for m, v in d.items() if v != 0]


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": rename(c.sym() if hasattr(c, "sym") else c)}
            for m, c in poly.items() if c]


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, default=str) + "\n")


def shifts_of(md, edges):
    """Integrator shifts s_e (k_e = q - s_e) for the given ordered edges; first must have s = 0"""
    out = []
    for e in edges:
        a, b, c = md.coef[e]
        assert a == 1, (e, md.coef[e])
        out.append([-(b * E.BSYM[i] + c * E.CSYM[i]) for i in range(4)])
    assert all(x == 0 for x in out[0])
    return out


# ----------------------------------------------------------------------------------------------------------------
# validation
# ----------------------------------------------------------------------------------------------------------------
def check_chain_vs_triangle(X="g", Y="be", sectors=("pure_gauge", "gauge_matter")):
    """chain() on the standard-gauge triangle equals MK.triangle (all cut placements) for a colour sample"""
    md = QP.PairModes()
    S = md.S
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DGs = {e: S.derivation(md.lifted(DATA, "G0", [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)}
    O = md.operator_pair(X, "", Y, "")
    if S.parity(O) == 1:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    ok = True
    n = 0
    for a, b, c, d in [(0, 1, 1, 0), (0, 0, 1, 1), (1, 0, 0, 1), (0, 1, 0, 0)]:
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k3": (a, b), "-k3": (b, a),
                          "k2": (c, d), "-k2": (d, c), "p1": (0, 1), "-p1": (1, 0), "p2": (1, 0), "-p2": (0, 1)})
        I1, I2 = E.vertex(md, ["-k1", "k2", "p1"], sectors), E.vertex(md, ["-k2", "k3", "p2"], sectors)
        ref = MK.triangle(md, edges, DGs, O, I1, I2)
        for m in (1, 2, 3):
            mine = chain(md, [O, I1, I2], ["k1", "k2", "k3"], ["G0"] * 3, cut_at=m - 1)
            diff = S.clean(S.sub(mine, ref[m]))
            ok &= not diff
            n += len(ref[m])
        _DG_CACHE.clear(); _ES_CACHE.clear()
    return {"chain == MK.triangle (3 cut placements, 4 colour configs)": ok, "terms compared": n}


def check_dsusy_vertex():
    """{S_Delta, z}_phys over the edge (p1,-p1) equals the matrix derivation Dl on every generator z at p1"""
    md = E.GenModes({"p1": (0, 1, 0)})
    S = md.S
    md.set_colour("p1", (0, 1))
    SD = dsusy_vertex(md, "p1", "-p1")
    edge = E.edge_space(md, ["p1", "-p1"])
    Dl = S.derivation(md.lifted(DATA, "Dl", ["p1"])[0], 1)
    M = S.derivation(md.lifted(DATA, "M", ["p1"])[0], 1)
    Sfree = free_functional(md, ["p1", "-p1"], True)
    ok_D, ok_M, n = True, True, 0
    for f in range(NP):
        z = {(md.idx["p1"] * NP + f,): Exact.const(1)}
        a = MC.physical_heat(md, edge, SD, z)
        b = Dl(z)
        ok_D &= not S.clean(S.sub(a, b))
        a2 = MC.physical_heat(md, edge, Sfree, z)
        ok_M &= not S.clean(S.sub(a2, M(z)))
        n += 1
    return {"{S_Delta, z}_phys = Dl z for all 40 generators": ok_D, "{S_free, z}_phys = M z (control)": ok_M,
            "S_Delta terms": len(SD)}


if __name__ == "__main__":
    t0 = time.time()
    r = {}
    r.update(check_dsusy_vertex())
    r.update(check_chain_vs_triangle())
    r["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(r, indent=1))
    dump(OUT / "engine_checks.json", r)
