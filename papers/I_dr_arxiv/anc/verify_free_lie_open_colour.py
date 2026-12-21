#!/usr/bin/env python3
"""Exact free-Lie-algebra rational (Q[C_adj]) verification of the one-loop off-shell
open-colour identities for s_1(tilde{f}_A tilde{f}_B) and s_1'(tilde{f}_A tilde{f}_B)
across all 712 Feynman graphs (14 two-field LV, 110 three-field LVV, 588 four-field LVVV,
all at uniform one-loop order g^2 in geometric gauge normalization).

Rather than contracting colour networks numerically on su(3), this script reduces every
symbolic Lie-algebra colour network (Fs, ds) over Q[C_adj] onto the canonical
(k - 2)!-dimensional Del Duca-Dixon-Maltoni (DDM) half-ladder Jacobi basis using only:
  1. Total antisymmetry of F_{abc} in an orthonormal Killing basis;
  2. The Jacobi identity F_{pqu} F_{uab} + F_{qau} F_{upb} + F_{apu} F_{uqb} = 0;
  3. The universal quadratic Casimir identity F_{auv} F_{buv} = C_adj delta_{ab}
     (and its Jacobi consequence on 3-gon triangles, F_{awu} F_{buv} F_{cvw} = (1/2) C_adj F_{abc}).

Every check below asserts exact symbolic equality (residual == 0 in SymPy Rational arithmetic),
establishing the open-colour identities for every compact Lie algebra g.
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
DATA_PATH = HERE / "open_colour_amplitudes.json"

C_ADJ = sp.Symbol("C_adj")
I = sp.I
R = sp.Rational
EPS = {(0, 1): 1, (1, 0): -1}


# ---------------------------------------------------------------------------
# 1. Exact Free-Lie-Algebra DDM Jacobi + 2-gon/3-gon Casimir Reducer
# ---------------------------------------------------------------------------
def _orient_F(f: list[str] | tuple[str, ...], first: str) -> list[str]:
    """Cyclically permute f = (a, b, c) so `first` sits at position 0 (always an even permutation)."""
    a, b, c = f
    if a == first:
        return [a, b, c]
    if b == first:
        return [b, c, a]
    if c == first:
        return [c, a, b]
    raise ValueError(f"Index {first!r} not in {f!r}")


def _elim_deltas(coef: sp.Expr, Fs: list[list[str]], ds: list[list[str]], free: list[str]):
    Fs = [list(f) for f in Fs]
    ds = [list(p) for p in ds]
    changed = True
    while changed:
        changed = False
        for idx, (a, b) in enumerate(ds):
            if a == b:
                if a not in free:
                    raise ValueError(f"Closed delta trace on dummy index {a!r}")
                ds.pop(idx)
                changed = True
                break
            if a not in free:
                rep, target = a, b
            elif b not in free:
                rep, target = b, a
            else:
                continue
            ds.pop(idx)
            Fs = [[target if x == rep else x for x in f] for f in Fs]
            ds = [[target if x == rep else x for x in p] for p in ds]
            changed = True
            break
    free_ds = tuple(sorted(tuple(sorted((a, b))) for a, b in ds))
    for f in Fs:
        if len(set(f)) < 3:
            return sp.Integer(0), [], ()
    return coef, Fs, free_ds


def _ddm_rec(tree_Fs: list[list[str]], r0: str, r1: str, free: list[str]) -> dict[tuple[str, ...], sp.Integer]:
    n = len(tree_Fs)
    v0 = [i for i, f in enumerate(tree_Fs) if r0 in f][0]
    v1 = [i for i, f in enumerate(tree_Fs) if r1 in f][0]
    adj: dict[int, list[tuple[int, str]]] = {i: [] for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            sh = (set(tree_Fs[i]) & set(tree_Fs[j])) - set(free)
            if sh:
                u = next(iter(sh))
                adj[i].append((j, u))
                adj[j].append((i, u))
    prev: dict[int, tuple[int, str] | None] = {v0: None}
    queue = [v0]
    while queue:
        u = queue.pop(0)
        for w, lbl in adj[u]:
            if w not in prev:
                prev[w] = (u, lbl)
                queue.append(w)
    path_v = []
    cur: int | None = v1
    while cur is not None:
        path_v.append(cur)
        p = prev[cur]
        cur = p[0] if p is not None else None
    path_v.reverse()

    if len(path_v) == n:
        sgn = 1
        mids = []
        left_lbl = r0
        for idx, vi in enumerate(path_v):
            right_lbl = r1 if idx == n - 1 else [lbl for w, lbl in adj[vi] if w == path_v[idx + 1]][0]
            mid_lbl = [x for x in tree_Fs[vi] if x not in (left_lbl, right_lbl)][0]
            fo = _orient_F(tree_Fs[vi], left_lbl)
            sgn *= 1 if fo[1:] == [mid_lbl, right_lbl] else -1
            mids.append(mid_lbl)
            left_lbl = right_lbl
        return {(r0, *mids, r1): sp.Integer(sgn)}

    for idx, vi in enumerate(path_v):
        left_lbl = r0 if idx == 0 else [lbl for w, lbl in adj[vi] if w == path_v[idx - 1]][0]
        right_lbl = r1 if idx == len(path_v) - 1 else [lbl for w, lbl in adj[vi] if w == path_v[idx + 1]][0]
        u = [x for x in tree_Fs[vi] if x not in (left_lbl, right_lbl)][0]
        if u in free:
            continue
        w = [nb for nb, lbl in adj[vi] if lbl == u][0]
        f1 = _orient_F(tree_Fs[vi], left_lbl)
        s1 = 1 if f1[1:] == [u, right_lbl] else -1
        f2 = _orient_F(tree_Fs[w], u)
        _, p_lbl, q_lbl = f2
        # Jacobi identity: F(a, u, b) F(u, p, q) = F(a, p, u) F(u, q, b) - F(a, q, u) F(u, p, b)
        rest = [tree_Fs[k] for k in range(n) if k not in (vi, w)]
        tA = rest + [[left_lbl, p_lbl, u], [u, q_lbl, right_lbl]]
        tB = rest + [[left_lbl, q_lbl, u], [u, p_lbl, right_lbl]]
        res: dict[tuple[str, ...], sp.Integer] = {}
        for k, v in _ddm_rec(tA, r0, r1, free).items():
            res[k] = res.get(k, sp.Integer(0)) + s1 * v
        for k, v in _ddm_rec(tB, r0, r1, free).items():
            res[k] = res.get(k, sp.Integer(0)) - s1 * v
        return {k: v for k, v in res.items() if v != 0}
    raise RuntimeError("Unreachable branch in DDM tree reduction")


def _reduce_tree_to_ddm(tree_Fs: list[list[str]], free: list[str]):
    leaves = sorted([x for f in tree_Fs for x in f if x in free], key=free.index)
    assert len(leaves) == len(set(leaves)) and len(tree_Fs) == len(leaves) - 2
    if len(tree_Fs) == 1:
        r0, m1, r1 = leaves
        fo = _orient_F(tree_Fs[0], r0)
        sgn = 1 if fo[1:] == [m1, r1] else -1
        return {(r0, m1, r1): sp.Integer(sgn)}
    return _ddm_rec(tree_Fs, leaves[0], leaves[-1], free)


def reduce_colour_network(ck, free: list[str]):
    Fs = [list(f) for f in ck[0]]
    ds = [list(p) for p in ck[1]]
    return _reduce_term(sp.Integer(1), Fs, ds, free)


def _reduce_term(coef: sp.Expr, Fs: list[list[str]], ds: list[list[str]], free: list[str]):
    coef, Fs, free_ds = _elim_deltas(coef, Fs, ds, free)
    if coef == 0:
        return {}
    # 2-gon Casimir reduction: F_{a u v} F_{b u v} = C_adj delta_{a b}
    for i in range(len(Fs)):
        for j in range(i + 1, len(Fs)):
            shared = [x for x in Fs[i] if x not in free and x in Fs[j]]
            if len(shared) == 2:
                rem_i = [x for x in Fs[i] if x not in shared][0]
                rem_j = [x for x in Fs[j] if x not in shared][0]
                fi = _orient_F(Fs[i], rem_i)
                fj = _orient_F(Fs[j], rem_j)
                perm_sgn = 1 if fi[1:] == fj[1:] else -1
                new_Fs = [Fs[k] for k in range(len(Fs)) if k not in (i, j)]
                new_ds = [list(p) for p in free_ds] + [[rem_i, rem_j]]
                return _reduce_term(coef * perm_sgn * C_ADJ, new_Fs, new_ds, free)
    # 3-gon Jacobi-Casimir reduction: F_{a w u} F_{b u v} F_{c v w} = (1/2) C_adj F_{a b c}
    for i in range(len(Fs)):
        for j in range(i + 1, len(Fs)):
            sh_ij = [x for x in Fs[i] if x not in free and x in Fs[j]]
            if len(sh_ij) != 1:
                continue
            u = sh_ij[0]
            for k in range(j + 1, len(Fs)):
                sh_jk = [x for x in Fs[j] if x not in free and x in Fs[k]]
                sh_ki = [x for x in Fs[k] if x not in free and x in Fs[i]]
                if len(sh_jk) == 1 and len(sh_ki) == 1 and len({u, sh_jk[0], sh_ki[0]}) == 3:
                    v, w = sh_jk[0], sh_ki[0]
                    a = [x for x in Fs[i] if x not in (u, w)][0]
                    b = [x for x in Fs[j] if x not in (u, v)][0]
                    c = [x for x in Fs[k] if x not in (v, w)][0]
                    fi = _orient_F(Fs[i], a)
                    fj = _orient_F(Fs[j], b)
                    fk = _orient_F(Fs[k], c)
                    p_i = 1 if fi[1:] == [w, u] else -1
                    p_j = 1 if fj[1:] == [u, v] else -1
                    p_k = 1 if fk[1:] == [v, w] else -1
                    new_Fs = [Fs[m] for m in range(len(Fs)) if m not in (i, j, k)] + [[a, b, c]]
                    new_ds = [list(p) for p in free_ds]
                    return _reduce_term(coef * p_i * p_j * p_k * R(1, 2) * C_ADJ, new_Fs, new_ds, free)
    # Connected components are now pure structure-constant trees (b_1 = 0)
    adj = {i: set() for i in range(len(Fs))}
    for i in range(len(Fs)):
        for j in range(i + 1, len(Fs)):
            if (set(Fs[i]) & set(Fs[j])) - set(free):
                adj[i].add(j)
                adj[j].add(i)
    seen = set()
    comps = []
    for i in range(len(Fs)):
        if i in seen:
            continue
        comp = []
        st = [i]
        seen.add(i)
        while st:
            u = st.pop()
            comp.append(u)
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    st.append(w)
        comps.append([Fs[u] for u in comp])
    total = {(): coef}
    for comp in comps:
        cdict = _reduce_tree_to_ddm(comp, free)
        new_total = {}
        for k1, v1 in total.items():
            for k2, v2 in cdict.items():
                key = tuple(sorted(k1 + (k2,)))
                new_total[key] = new_total.get(key, 0) + v1 * v2
        total = {k: v for k, v in new_total.items() if v != 0}
    return {(free_ds, k): v for k, v in total.items() if v != 0}


def canon_ck(ck, free: list[str]):
    Fs, ds = ck
    ren = {}
    k = 0
    for x in [y for f in Fs for y in f] + [y for p in ds for y in p]:
        if x not in free and x not in ren:
            ren[x] = f"z{k}"
            k += 1
    return (
        tuple(tuple(ren.get(y, y) for y in f) for f in Fs),
        tuple(tuple(ren.get(y, y) for y in p) for p in ds),
    )


def reduce_cdict_ddm(cdict: dict, free: list[str]):
    cache = {}
    out = {}
    for ck, poly in cdict.items():
        if poly == 0:
            continue
        ck_can = canon_ck(ck, free)
        if ck_can not in cache:
            cache[ck_can] = reduce_colour_network(ck, free)
        for bkey, ccoef in cache[ck_can].items():
            out[bkey] = sp.expand(out.get(bkey, 0) + ccoef * poly)
    return {k: v for k, v in out.items() if v != 0}


# ---------------------------------------------------------------------------
# 2. Standalone Off-Shell Local Operator Matrix-Element Algebra
# ---------------------------------------------------------------------------
def leg_symbols(j: int):
    return dict(
        L=sp.symbols(f"Lp{j} Lm{j} Lb{j}_0 Lb{j}_1"),
        V=sp.symbols(f"Vp{j}_0 Vp{j}_1 Vm{j}_0 Vm{j}_1"),
        p=sp.symbols(f"pp{j}_0 pp{j}_1 pm{j}_0 pm{j}_1"),
        c=sp.Symbol(f"c{j}"),
        Ld=sp.symbols(f"Ldp{j} Ldm{j} Ldb{j}_0 Ldb{j}_1"),
    )


LEGS = [leg_symbols(j) for j in range(5)]
_CNT = itertools.count()


def fresh() -> str:
    return f"_u{next(_CNT)}"


def _letter(t: str, i: int):
    def f(lab):
        u = fresh()
        return [(sp.Integer(1), [("d", lab, u)], [dict(t=t, i=i, d=[], lab=u)])]
    return f


def lbN(a: int):
    return _letter("lbN", a)


def Vp(a: int):
    return _letter("Vp", a)


def scale(op, c):
    return lambda lab=None: [(c * k, col, fs) for (k, col, fs) in op(lab)]


def add_op(*ops):
    return lambda lab=None: [t for o in ops for t in o(lab)]


def deriv(op, sgn: str, a: int):
    def f(lab=None):
        out = []
        for (k, col, fs) in op(lab):
            for idx in range(len(fs)):
                fs2 = [dict(x) for x in fs]
                fs2[idx]["d"] = list(fs2[idx]["d"]) + [(sgn, a)]
                out.append((k, col, fs2))
        return out
    return f


def bracket(A, Bop):
    def f(lab):
        y, z = fresh(), fresh()
        out = []
        for (k1, c1, f1) in A(y):
            for (k2, c2, f2) in Bop(z):
                out.append((k1 * k2, [("F", lab, y, z)] + c1 + c2, f1 + f2))
        return out
    return f


def nabla_p(op, a: int):
    return add_op(deriv(op, "+", a), bracket(Vp(a), op))


def fN():
    return add_op(deriv(Vp(1), "+", 0), scale(deriv(Vp(0), "+", 1), -1), bracket(Vp(0), Vp(1)))


def Elam():
    return add_op(nabla_p(lbN(1), 0), scale(nabla_p(lbN(0), 1), -1))


def Vlb():
    def f(lab):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in bracket(Vp(a), lbN(b))(lab)]
        return out
    return f


def pair(X, Y, colour_fn):
    def f(_lab=None):
        x, y = fresh(), fresh()
        out = []
        for (k1, c1, f1) in X(x):
            for (k2, c2, f2) in Y(y):
                out.append((k1 * k2, colour_fn(x, y) + c1 + c2, f1 + f2))
        return out
    return f


def eps_pair(Xa, Yb, colour_fn):
    def f(_lab=None):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in pair(Xa(a), Yb(b), colour_fn)()]
        return out
    return f


C1 = lambda x, y: [("d", "A", x), ("d", "B", y)]
C2c = lambda x, y: [("d", "A", y), ("d", "B", x)]


def C4(x, y):
    u = fresh()
    return [("F", "A", x, u), ("F", u, "B", y)]


def C5(x, y):
    u = fresh()
    return [("F", "A", y, u), ("F", u, "B", x)]


def chain(p: str, q: str, m: str):
    u, v = fresh(), fresh()
    return [("F", "A", p, u), ("F", "B", q, v), ("F", m, u, v)]


def chain_op(kind: str, perm: str):
    def f(_lab=None):
        out = []
        for (a, b), e in EPS.items():
            x, y, z = fresh(), fresh(), fresh()
            lab = dict(zip("xyz", (x, y, z)))
            colour = chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
            F2 = Vp(b) if kind == "T4" else lbN(b)
            F3 = Elam() if kind == "T4" else fN()
            for (k1, c1, f1) in Vp(a)(x):
                for (k2, c2, f2) in F2(y):
                    for (k3, c3, f3) in F3(z):
                        out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
        return out
    return f


def lin_comb(pairs):
    def f(_lab=None):
        out = []
        for c, op in pairs:
            out += [(c * k, cc, fs) for (k, cc, fs) in op()]
        return out
    return f


T1 = lambda col: eps_pair(lambda a: nabla_p(fN(), a), lambda b: lbN(b), col)
T2 = lambda col: pair(fN(), Elam(), col)
T3 = lambda col: eps_pair(lambda a: Vp(a), lambda b: nabla_p(Elam(), b), col)
W = lambda col: pair(Vlb(), fN(), col)

FTYPE = {"lbN": "L", "Vp": "V"}
ODD = {"L": True, "V": False}


def matrix_element(op, ext, lbn_mat):
    terms = op(None)
    out = {}
    n = len(ext)
    for (k, col, fs) in terms:
        if len(fs) != n:
            continue
        for perm in itertools.permutations(range(n)):
            if any(FTYPE[fs[i]["t"]] != ext[perm[i]][0] for i in range(n)):
                continue
            ferm_legs = [perm[i] for i in range(n) if ODD[FTYPE[fs[i]["t"]]]]
            inv = sum(
                1
                for x in range(len(ferm_legs))
                for y in range(x + 1, len(ferm_legs))
                if ferm_legs[x] > ferm_legs[y]
            )
            val = (-1 if inv % 2 else 1) * k
            for i in range(n):
                fc = fs[i]
                leg = LEGS[perm[i]]
                if fc["t"] == "lbN":
                    v = sum(lbn_mat[fc["i"]][m] * leg["L"][m] for m in range(4))
                elif fc["t"] == "Vp":
                    v = leg["V"][fc["i"]]
                else:
                    raise ValueError(fc["t"])
                for (sgn, a) in fc["d"]:
                    v = v * I * leg["p"][a if sgn == "+" else 2 + a]
                val *= v
            names = {fs[i]["lab"]: ext[perm[i]][2] for i in range(n)}
            Fs, ds = [], []
            for c in col:
                if c[0] == "F":
                    Fs.append(tuple(names.get(x, x) for x in c[1:]))
                else:
                    ds.append(tuple(names.get(x, x) for x in c[1:]))
            ck = (tuple(Fs), tuple(ds))
            out[ck] = sp.expand(out.get(ck, 0) + val)
    return {c: e for c, e in out.items() if e != 0}


def load_cdict(raw_map: dict[str, str]):
    out = {}
    for k_str, v_str in raw_map.items():
        expr = sp.sympify(v_str)
        if expr != 0:
            c = json.loads(k_str)
            ck = (tuple(tuple(x) for x in c[0]), tuple(tuple(x) for x in c[1]))
            out[ck] = sp.expand(out.get(ck, 0) + expr)
    return out


def nonbps_projection(expr: sp.Expr, n_ext: int) -> sp.Expr:
    sub = {}
    for j in range(n_ext):
        sub.update(
            {
                LEGS[j]["L"][0]: 0,
                LEGS[j]["L"][1]: 0,
                LEGS[j]["V"][2]: 0,
                LEGS[j]["V"][3]: 0,
                LEGS[j]["p"][2]: 0,
                LEGS[j]["p"][3]: 0,
            }
        )
    e = sp.expand(expr)
    return sp.expand(e - e.subs(sub, simultaneous=True))


# ---------------------------------------------------------------------------
# 3. Main Proof Suite Over Q[C_adj]
# ---------------------------------------------------------------------------
def main() -> None:
    payload = json.loads(DATA_PATH.read_text())
    lbn_mat = [[sp.sympify(x) for x in row] for row in payload["metadata"]["LBN"]]

    # Symbolic one-site prediction over Q[C_adj] (in 1/(16 pi^2) engine units of -(1/4) s_1(tilde_f_A tilde_f_B))
    pred_one = lin_comb(
        [
            (R(1, 2) * C_ADJ, T2(C1)),
            (R(1, 2) * C_ADJ, T2(C2c)),
            (R(1, 8) * C_ADJ, W(C1)),
            (R(1, 8) * C_ADJ, W(C2c)),
        ]
    )

    g2_two_pairs = [
        (R(-1, 2), T1(C4)),
        (R(-1, 2), T1(C5)),
        (R(-2, 3), T2(C4)),
        (R(-2, 3), T2(C5)),
        (R(1, 12), T3(C4)),
        (R(1, 12), T3(C5)),
    ]
    t4ch_pairs = [
        (R(1, 16), chain_op("T4", "xzy")),
        (R(-1, 16), chain_op("T4", "yzx")),
        (R(-1, 16), chain_op("T4", "zxy")),
        (R(1, 16), chain_op("T4", "zyx")),
    ]
    wch_pairs = [
        (R(-1, 4), chain_op("W", "yzx")),
        (R(1, 4), chain_op("W", "zyx")),
    ]

    channels = [
        ("g2_LV", [("L", 0, "C"), ("V", 1, "D")], lin_comb(g2_two_pairs)),
        ("g3_LVV", [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], lin_comb(g2_two_pairs + t4ch_pairs + wch_pairs)),
        (
            "g4_LVVV",
            [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E"), ("V", 3, "G")],
            lin_comb(g2_two_pairs + t4ch_pairs + wch_pairs),
        ),
    ]

    total_graphs = 0
    for ch_key, ext, pred_two in channels:
        blk = payload[ch_key]
        free = blk["free"]
        n_graphs = blk["n_graphs"]
        total_graphs += n_graphs

        one_fin = load_cdict(blk["one_fin"])
        two_fin = load_cdict(blk["two_fin"])
        one_pole = load_cdict(blk["one_pole"])
        two_pole = load_cdict(blk["two_pole"])

        # Poles vanish identically on the DDM basis
        assert reduce_cdict_ddm(one_pole, free) == {}
        assert reduce_cdict_ddm(two_pole, free) == {}

        # One-site exact match over Q[C_adj]
        red_one = reduce_cdict_ddm(one_fin, free)
        red_p1 = reduce_cdict_ddm(matrix_element(pred_one, ext, lbn_mat), free)
        diff_one = {
            k: sp.expand(red_one.get(k, 0) - red_p1.get(k, 0))
            for k in (set(red_one) | set(red_p1))
        }
        diff_one = {k: v for k, v in diff_one.items() if v != 0}
        assert diff_one == {}, f"Nonzero one-site rational residual in {ch_key}: {diff_one}"

        # Two-site exact match over Q on the (k-2)! DDM basis
        red_two = reduce_cdict_ddm(two_fin, free)
        red_p2 = reduce_cdict_ddm(matrix_element(pred_two, ext, lbn_mat), free)
        diff_two = {
            k: sp.expand(red_two.get(k, 0) - red_p2.get(k, 0))
            for k in (set(red_two) | set(red_p2))
        }
        diff_two = {k: v for k, v in diff_two.items() if v != 0}
        assert diff_two == {}, f"Nonzero two-site rational residual in {ch_key}: {diff_two}"

        # Non-BPS off-shell components (lambda_a, V_-, p_-) vanish identically on every DDM basis vector
        for bkey, poly in list(red_one.items()) + list(red_two.items()):
            assert nonbps_projection(poly, len(ext)) == 0, f"Non-BPS leak in {ch_key} on {bkey}"

        print(
            f"[PASS] {ch_key} ({n_graphs} graphs, {len(free)}-leaf free-Lie DDM basis): "
            f"poles = 0, non-BPS = 0, one-site Q[C_adj] residual = 0 ({len(red_one)} basis vectors), "
            f"two-site Q residual = 0 ({len(red_two)} DDM combs)."
        )

    # 4. Exact Jacobi closure of the pair counterterm shift in s_1'(c^A f_B) and s_1'(f_A f_B):
    # Check:
    #   (a) C_{AXG} C_{BDH} C_{GHY} + (1/2) C_{AEG} C_{BDG} C_{EXY} - (X <-> Y) == 0 (g^3 c-c-lambda^dd Jacobi closure)
    free_cf = ["A", "B", "D", "X", "Y"]
    t_raw_1 = reduce_colour_network(((("A", "X", "g1"), ("B", "D", "h1"), ("g1", "h1", "Y")), ()), free_cf)
    t_raw_2 = reduce_colour_network(((("A", "Y", "g1"), ("B", "D", "h1"), ("g1", "h1", "X")), ()), free_cf)
    t_ct = reduce_colour_network(((("A", "e1", "g1"), ("B", "D", "g1"), ("e1", "X", "Y")), ()), free_cf)
    all_keys = set(t_raw_1) | set(t_raw_2) | set(t_ct)
    for k in all_keys:
        # Antisymmetrized over odd ghosts c^X c^Y: (1/2)(t_raw_1 - t_raw_2) + (1/2) t_ct == 0
        val = sp.expand(R(1, 2) * (t_raw_1.get(k, 0) - t_raw_2.get(k, 0)) + R(1, 2) * t_ct.get(k, 0))
        assert val == 0, f"c-f Jacobi failure on {k}: {val}"
    print("[PASS] Exact free-Lie Jacobi closure of g^3 ghost-antifield term in s_1'(c^A tilde{f}_B) (6 DDM combs): residual = 0.")

    #   (b) Exact cancellation of Wch against -g C_{CAD}[delta_1(c^D f_B) - c^D delta_1 f_B] f_C + (A <-> B)
    #       at both g^3 (6 DDM combs) and g^4 (24 DDM combs)!
    def pair_shift_op():
        # From delta_1(c^D f_B) - c^D delta_1 f_B |_{c=0} = -(1/16 pi^2) C_{DEG} C_{BFG} V_{+a}^E lb^{a F}:
        # In engine units (-1/4 * 16 pi^2 = -4):
        # -g C_{Z A D} (-1/16 pi^2) C_{D X U} C_{B Y U} V^X lb^Y f^Z + (A <-> B)
        # Let's construct the exact tree colour network C_{Z A D} C_{D X U} C_{B Y U} + C_{Z B D} C_{D X U} C_{A Y U}:
        def col_shift(x, y, z):
            d_idx, u_idx = fresh(), fresh()
            return [("F", z, "A", d_idx), ("F", d_idx, x, u_idx), ("F", "B", y, u_idx)]

        def col_shift_swap(x, y, z):
            d_idx, u_idx = fresh(), fresh()
            return [("F", z, "B", d_idx), ("F", d_idx, x, u_idx), ("F", "A", y, u_idx)]

        def build(cfn):
            def f(_lab=None):
                out = []
                for (a, b), e in EPS.items():
                    x, y, z = fresh(), fresh(), fresh()
                    col = cfn(x, y, z)
                    for (k1, c1, f1) in Vp(a)(x):
                        for (k2, c2, f2) in lbN(b)(y):
                            for (k3, c3, f3) in fN()(z):
                                out.append((e * k1 * k2 * k3, col + c1 + c2 + c3, f1 + f2 + f3))
                return out
            return f

        return lin_comb([(R(-1, 4), build(col_shift)), (R(-1, 4), build(col_shift_swap))])

    wch_op = lin_comb(wch_pairs)
    shift_op = pair_shift_op()
    for tag, ext, free in [
        ("g^3 (6 DDM combs)", [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], ["A", "B", "C", "D", "E"]),
        ("g^4 (24 DDM combs)", [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E"), ("V", 3, "G")], ["A", "B", "C", "D", "E", "G"]),
    ]:
        rw = reduce_cdict_ddm(matrix_element(wch_op, ext, lbn_mat), free)
        rs = reduce_cdict_ddm(matrix_element(shift_op, ext, lbn_mat), free)
        diff_ws = {k: sp.expand(rw.get(k, 0) + rs.get(k, 0)) for k in (set(rw) | set(rs))}
        diff_ws = {k: v for k, v in diff_ws.items() if v != 0}
        assert diff_ws == {}, f"Wch + pair_shift != 0 at {tag}: {diff_ws}"
        print(f"[PASS] Exact free-Lie Jacobi cancellation of Wch against pair redefinition at {tag}: residual = 0.")

    print(f"\nALL FREE-LIE-ALGEBRA OPEN-COLOUR CHECKS PASSED OVER Q[C_adj] ({total_graphs} Feynman graphs, 0 residuals).")


if __name__ == "__main__":
    main()
