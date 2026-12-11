#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: is the open-colour g^3 remainder of s_1 on (d f)f, f(d f) removable by a redefinition
delta_1 in the sense of Paper I Definition s07:def:pair, in ALL channels at Phi^dd = 0, jointly at g^2 and g^3?

s_1'O = s_1 O + s_0 delta_1 O - delta_1(s_0 O)  (s07:eq:d1words).  With s_1'(letters) = 0 (Theorem thm:puresym-s1;
derivative letters: delta_1 commutes with d, and the c d f pair term cancels inside delta_1(s_0 d f)), for the word
O = X_A Y_B the two-site part is
   s_1'O|_2s = D + (s_0 - rot) Y - Pairs,
   D = two-site part of s_1 O (engine data), Y = pair term delta_1(X_A Y_B) (free, any local of degree 0),
   Pairs = pair terms of delta_1 on the c-words of s_0 O:
     word A = (d_b f_A) f_B:  F_Auw[(d_b P(u;B) - Z(u;B)) f^w + P(u;B) d_b f^w] + F_Buw Z(u;A) f^w
     word B = f_A (d_b f_B):  F_Auw Z(u;B) f^w + F_Buw[(d_b P(u;A) - Z(u;A)) f^w + P(u;A) d_b f^w]
     m = n = 0:               F_Auw P(u;B) f^w + F_Buw P(u;A) f^w
   with P(u;X) = pair term of (c^u, f_X) at Phi^dd = 0 (paper: prop. to C^u_EG C_XDG V^E lambdabar^D; scalar fitted at
   m = n = 0, the control) and Z(u;X) = pair term of (c^u, d_b f_X) (free: lambdabar V d and c V d d types).
Target: s_1'O|_2s = lift (s08:eq:lift, which maps d c -> -2 nabla lambdabar: no ghost part at Phi^dd = 0) + E-terms.
Channels at Phi^dd = 0: lambdabar-channel (g^2: (lb,V); g^3: (lb,V,V)) and ghost channel (g^3: (c,V,V)); the g^2 ghost
channel forces Y_2 to be linear-gauge invariant (checked here), so Y = Y_cov(T) + Y_3' with Y_3' three V's (free).
s_0 at Phi^dd = 0: s_0 V_+ = -nabla_+ c - 2 lambdabar_N, s_0 lambda^dd- = -i E + rot; Y_3' enters only linearly
(V_0 -> -2 lbar_0 in the lb-channel, V_0 -> -i p_0 c_0 in the c-channel).
Usage: python3 ghost38.py <0|A|B> <b>  -> out/ghost_<pat><b>.json, out/system_<pat><b>.npz"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import lib38 as T, basis38 as BS, ana38 as A, chk_qexact as QX, chk_joint as CJ   # noqa: E402

L, O = T.L, T.O
LG = L.LEGS
I = sp.I
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
fresh = O.fresh
SIGMA = -1                      # s_0 V_+ = SIGMA * d_+ c + ...  (paper: -nabla c); solvability does not depend on it

EXT2, EXT3 = T.EXT2, T.EXT3
EXT2V = [("V", 0, "C"), ("V", 1, "D")]
EXT2c = [("c", 0, "C"), ("V", 1, "D")]
EXT3V = [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
EXT3c = [("c", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
FREE2, FREE3 = ["A", "B", "C", "D"], ["A", "B", "C", "D", "E"]
S2, S3 = CJ.S2, QX.SAMPLE
SY2, SY3 = CJ.SY2, QX.SYMS
SY2c = L.syms_for(EXT2c)
SY3c = L.syms_for(EXT3c)

LBN0 = [sum(O.LBN[a][k] * LG[0]["L"][k] for k in range(4)) for a in range(2)]
SUB_LB = {LG[0]["V"][a]: -2 * LBN0[a] for a in range(2)}
SUB_C = {LG[0]["V"][a]: SIGMA * I * LG[0]["p"][a] * LG[0]["c"] for a in range(2)}


def subst(cd, sub):
    out = {}
    for k, e in cd.items():
        e2 = sp.expand(sp.sympify(e).subs(sub, simultaneous=True))
        if e2 != 0:
            out[k] = e2
    return out


def dmono(op, dirs):
    for a in dirs:
        op = O.d(op, "+", a)
    return op


# ------------------------------------------------------------------------------------------------ colour tensors
def col4(name, u, X, e, d):
    """4-index invariants over (u, X | e, d): u, X external (ghost, f-letter), e, d the two output letters"""
    if name == "dd_uX_ed":
        return [("d", u, X), ("d", e, d)]
    if name == "dd_ue_Xd":
        return [("d", u, e), ("d", X, d)]
    if name == "dd_ud_Xe":
        return [("d", u, d), ("d", X, e)]
    g = fresh()
    if name == "FF_ue_Xd":                       # the paper's pair-term colour C^u_EG C_XDG (e on V, d on lbar)
        return [("F", u, e, g), ("F", X, d, g)]
    if name == "FF_ud_Xe":
        return [("F", u, d, g), ("F", X, e, g)]
    raise ValueError(name)


COL4 = ["dd_uX_ed", "dd_ue_Xd", "dd_ud_Xe", "FF_ue_Xd", "FF_ud_Xe"]


# ------------------------------------------------------------------------------------------------ pair-term objects
def two_letter(first, second, lorentz, colname):
    """pair-term polynomial with open labels (u, X):  sum over the eps-contraction `lorentz` of first x second.
    first/second: callables (a, dirs) -> op;  lorentz: list of (coef, (a1, dirs1), (a2, dirs2))"""
    def fn(u, X):
        out = []
        for coef, (a1, d1), (a2, d2) in lorentz:
            e, d = fresh(), fresh()
            for (k1, c1, f1) in first(a1, d1)(e):
                for (k2, c2, f2) in second(a2, d2)(d):
                    out.append((coef * k1 * k2, col4(colname, u, X, e, d) + c1 + c2, f1 + f2))
        return out
    return fn


def Vletter(a, dirs):
    return dmono(O.Vp(a), dirs)


def Lletter(a, dirs):
    return dmono(O.lbN(a), dirs)


def Cletter(a, dirs):            # ghost: a unused
    return dmono(O.ghost(), dirs)


EPS = O.EPS


def P_lorentz():
    """V_{+a} lbar^a  =  sum eps^{ac} V_a lbar_c"""
    return [(e, (a, ()), (c, ())) for (a, c), e in EPS.items()]


def Zlb_lorentz(b):
    """lbar V d with free index b: slots (d, V, lbar); the derivative on V or on lbar; b on one slot, eps on the others"""
    out = {}
    for tgt in ("V", "L"):
        for free_slot in ("d", "V", "L"):
            rest = [s for s in ("d", "V", "L") if s != free_slot]
            terms = []
            for (x, y), e in EPS.items():
                idx = {free_slot: b, rest[0]: x, rest[1]: y}
                dV = (idx["d"],) if tgt == "V" else ()
                dL = (idx["d"],) if tgt == "L" else ()
                terms.append((e, (idx["V"], dV), (idx["L"], dL)))
            out[f"Z_lb[d on {tgt}, b on {free_slot}]"] = terms
    return out


def Zc_lorentz(b):
    """c V d d with free index b: slots (d1, d2, V); d1, d2 on c or V; b on one slot, eps on the other two"""
    out = {}
    for t1, t2 in itertools.combinations_with_replacement(("c", "V"), 2):
        for free_slot in ("d1", "d2", "V"):
            rest = [s for s in ("d1", "d2", "V") if s != free_slot]
            terms = []
            for (x, y), e in EPS.items():
                idx = {free_slot: b, rest[0]: x, rest[1]: y}
                dc = tuple(idx[s] for s, t in (("d1", t1), ("d2", t2)) if t == "c")
                dV = tuple(idx[s] for s, t in (("d1", t1), ("d2", t2)) if t == "V")
                terms.append((e, (0, dc), (idx["V"], dV)))
            out[f"Z_c[d d on {t1}{t2}, b on {free_slot}]"] = terms
    return out


def rot_times(open_name, pair_fn, other_name, other_op):
    """F_{open u w} pair_fn(u; other_name) * other_op^w"""
    def f(_lab=None):
        u, w = fresh(), fresh()
        out = []
        for (k1, c1, f1) in pair_fn(u, other_name):
            for (k2, c2, f2) in other_op(w):
                out.append((k1 * k2, [("F", open_name, u, w)] + c1 + c2, f1 + f2))
        return out
    return f


def d_pair(pair_fn, b):
    """total d_{+b} of a pair-term polynomial (Leibniz on its output letters)"""
    def fn(u, X):
        out = []
        for (k, col, fs) in pair_fn(u, X):
            for i in range(len(fs)):
                fs2 = [dict(x) for x in fs]
                fs2[i]["d"] = list(fs2[i]["d"]) + [("+", b)]
                out.append((k, col, fs2))
        return out
    return fn


def pairs_P(pat, b):
    """the fixed part of Pairs (P only), unit scalar"""
    P = two_letter(Vletter, Lletter, P_lorentz(), "FF_ue_Xd")
    f = O.fN()
    if pat == "0":
        return O.add(rot_times("A", P, "B", f), rot_times("B", P, "A", f))
    df = O.d(f, "+", b)
    if pat == "A":
        return O.add(rot_times("A", d_pair(P, b), "B", f), rot_times("A", P, "B", df))
    return O.add(rot_times("B", d_pair(P, b), "A", f), rot_times("B", P, "A", df))


def pairs_Z(pat, Zfn):
    f = O.fN()
    if pat == "A":
        return O.add(O.scale(rot_times("A", Zfn, "B", f), -1), rot_times("B", Zfn, "A", f))
    return O.add(rot_times("A", Zfn, "B", f), O.scale(rot_times("B", Zfn, "A", f), -1))


# ------------------------------------------------------------------------------------------------ Y generators
def factor_types(smax):
    out = []
    for s in range(smax + 1):
        for Iset in itertools.combinations_with_replacement((0, 1), s):
            for a in (0, 1):
                out.append((Iset, a))
    return out


def Y3_generators(nmom):
    """three V's with nmom derivatives, all 16 colour tensors; factor types sorted (me symmetrizes)"""
    ft = factor_types(nmom)
    out = []
    for tri in itertools.combinations_with_replacement(range(len(ft)), 3):
        if sum(len(ft[i][0]) for i in tri) != nmom:
            continue
        ops = [dmono(O.Vp(ft[i][1]), ft[i][0]) for i in tri]
        for cn, cf in [(f"ch{p}", BS.chain_col(p)) for p in BS.PERMS] + BS.deltaC_cols():
            out.append((f"Y3 {[ft[i] for i in tri]} [{cn}]", O.triple(ops[0], ops[1], ops[2], cf)))
    return out


def Y2_generators(nmom):
    ft = factor_types(nmom)
    out = []
    for i, j in itertools.product(range(len(ft)), repeat=2):
        if len(ft[i][0]) + len(ft[j][0]) != nmom:
            continue
        for cn, col in O.COL2():
            out.append((f"Y2 {ft[i]} {ft[j]} [{cn}]", O.pair(dmono(O.Vp(ft[i][1]), ft[i][0]),
                                                             dmono(O.Vp(ft[j][1]), ft[j][0]), col)))
    return out


def ff_generators(nmom):
    out = []
    for k in range(nmom + 1):
        for Iset in itertools.combinations_with_replacement((0, 1), k):
            for J in itertools.combinations_with_replacement((0, 1), nmom - k):
                for cn, col in O.COL2():
                    out.append((f"ff d{Iset}f d{J}f [{cn}]", O.pair(dmono(O.fN(), Iset), dmono(O.fN(), J), col)))
    return out


def rank(M, tol=1e-9):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * s[0]).sum()) if s.size and s[0] > 0 else 0


# ------------------------------------------------------------------------------------------------ main
def build(pat, b, extra_fn=None):
    t0 = time.time()
    m = 0 if pat == "0" else 1
    g2, g3 = A.files(pat, b) if pat != "0" else A.files("0", 0)
    tot2, one2, D2 = A.load_total(g2)
    tot3, one3, D3 = A.load_total(g3)
    LIFT = BS.lift0() if pat == "0" else BS.lift(pat, b)
    y2 = L.add_cdict(D2, A.me(LIFT, EXT2), -1)
    y3 = L.add_cdict(D3, A.me(LIFT, EXT3), -1)
    info = {}
    # --- g^2 ghost channel: kernel of the c-substitution on general Y_2 = linear-gauge-invariant ff types
    Y2 = Y2_generators(2 + m)
    FF = ff_generators(m)
    Y2v = [A.me(op, EXT2V) for _, op in Y2]
    FFv = [A.me(op, EXT2V) for _, op in FF]
    RY = QX.compress(Y2v + FFv, FREE2, S2, L.syms_for(EXT2V), chunk_rows=6000)
    RC = QX.compress([subst(c, SUB_C) for c in Y2v] + [subst(c, SUB_C) for c in FFv], FREE2, S2, SY2c, chunk_rows=6000)
    nY = len(Y2v)
    rY, rC, rFF = rank(RY[:, :nY]), rank(RC[:, :nY]), rank(RY[:, nY:])
    info["g2_ghost_channel"] = dict(n_Y2=nY, rank_Y2=rY, rank_csub_Y2=rC, kernel_dim=rY - rC, rank_ff=rFF,
                                    ff_in_kernel=float(np.linalg.norm(RC[:, nY:])),
                                    kernel_equals_ff=bool(rY - rC == rFF))
    print("g2 ghost channel:", info["g2_ghost_channel"], round(time.time() - t0, 1), flush=True)
    # --- columns
    cols = []                     # (name, group, {block: cdict})
    for n, op in CJ.X1_generators(1 + m):
        cols.append((n, "X1", {"g2": A.me(op, EXT2), "g3": A.me(op, EXT3)}))
    for i, cd in enumerate(QX.E_space(1 + m)):
        cols.append((f"X2 #{i}", "X2", {"g3": cd}))
    if m:
        for n, op in BS.cov_exact(b):
            cols.append((n, "covexact", {"g3": A.me(op, EXT3)}))
    for n, op in Y3_generators(1 + m):
        cd = A.me(op, EXT3V)
        cols.append((n, "Y3", {"g3": subst(cd, SUB_LB), "g3c": subst(cd, SUB_C)}))
    cols.append(("Pairs_P (unit)", "P", {"g3": A.me(pairs_P(pat, b), EXT3), "g3c": A.me(pairs_P(pat, b), EXT3c)}))
    if m:
        for ln, lor in Zlb_lorentz(b).items():
            for cn in COL4:
                Z = two_letter(Vletter, Lletter, lor, cn)
                op = pairs_Z(pat, Z)
                cols.append((f"{ln} [{cn}]", "Zlb", {"g3": A.me(op, EXT3), "g3c": A.me(op, EXT3c)}))
        for ln, lor in Zc_lorentz(b).items():
            for cn in COL4:
                Z = two_letter(Cletter, Vletter, lor, cn)
                op = pairs_Z(pat, Z)
                cols.append((f"{ln} [{cn}]", "Zc", {"g3": A.me(op, EXT3), "g3c": A.me(op, EXT3c)}))
        # natural choice: Z = alpha (d_b V) lbar + beta V (d_b lbar), paper colour
        for tag, tgt in (("V", 0), ("L", 1)):
            lor = [(e, (a, (b,) if tgt == 0 else ()), (c, (b,) if tgt == 1 else ())) for (a, c), e in EPS.items()]
            Z = two_letter(Vletter, Lletter, lor, "FF_ue_Xd")
            op = pairs_Z(pat, Z)
            cols.append((f"Znat d_b on {tag}", "Znat", {"g3": A.me(op, EXT3), "g3c": A.me(op, EXT3c)}))
    if extra_fn is not None:
        cols += extra_fn(pat, b)
    print("columns:", len(cols), {g: sum(1 for c in cols if c[1] == g) for g in dict.fromkeys(c[1] for c in cols)},
          round(time.time() - t0, 1), flush=True)
    blocks = {}
    for blk, free, samp, syms, yv in (("g2", FREE2, S2, SY2, y2), ("g3", FREE3, S3, SY3, y3), ("g3c", FREE3, S3, SY3c, {})):
        R = QX.compress([yv] + [c[2].get(blk, {}) for c in cols], free, samp, syms, chunk_rows=6000)
        blocks[blk] = R
        print("block", blk, R.shape, round(time.time() - t0, 1), flush=True)
    names = [c[0] for c in cols]
    groups = [c[1] for c in cols]
    # extra diagnostics: norms of every column per block (ghost content of each group)
    info["group_ghost_norm"] = {g: float(np.linalg.norm(blocks["g3c"][:, [1 + i for i, x in enumerate(groups) if x == g]]))
                                for g in dict.fromkeys(groups)}
    return blocks, names, groups, info


def solve(blocks, groups, use, fixed=None, blocks_used=("g2", "g3", "g3c")):
    """least squares of y on the columns whose group is in `use`; fixed = {col index: value} subtracted from y"""
    idx = [i for i, g in enumerate(groups) if g in use]
    G, y = [], []
    for blk in blocks_used:
        R = blocks[blk]
        yy = R[:, 0].copy()
        if fixed:
            for j, v in fixed.items():
                yy = yy - v * R[:, 1 + j]
        G.append(R[:, [1 + i for i in idx]])
        y.append(yy)
    nrow = [g.shape[0] for g in G]
    Gm, ym = np.vstack(G), np.concatenate(y)
    x, *_ = np.linalg.lstsq(Gm, ym, rcond=None)
    res = ym - Gm @ x
    out, s = {}, 0
    for blk, n in zip(blocks_used, nrow):
        out["resid_" + blk] = float(np.linalg.norm(res[s:s + n]))
        out["target_" + blk] = float(np.linalg.norm(ym[s:s + n]))
        s += n
    out["resid_total"] = float(np.linalg.norm(res))
    out["coef_small_groups"] = {GROUPS_ALL[j] + ": " + NAMES_ALL[j]: [round(float(v.real), 8), round(float(v.imag), 8)]
                                for j, v in zip(idx, x) if GROUPS_ALL[j] in ("P", "Znat")}
    rG = rank(Gm)
    rGy = rank(np.hstack([Gm, ym[:, None]]))
    out.update(rank_image=rG, rank_with_target=rGy, n_columns=len(idx), nullity=len(idx) - rG)
    return out, idx, x


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    blocks, names, groups, info = build(pat, b)
    NAMES_ALL, GROUPS_ALL = names, groups
    np.savez_compressed(OUT / f"system_{pat}{b}.npz", g2=blocks["g2"], g3=blocks["g3"], g3c=blocks["g3c"],
                        names=np.array(names), groups=np.array(groups))
    res = dict(pattern=pat, b=b, info=info, fits={})
    E = ["X1", "X2"] + (["covexact"] if pat != "0" else [])
    if pat == "0":
        r, idx, x = solve(blocks, groups, E + ["Y3", "P"])
        kP = x[[i for i, j in enumerate(idx) if groups[j] == "P"][0]]
        r["coef_Pairs_P"] = [float(kP.real), float(kP.imag)]
        res["fits"]["control: E + Y3 + P free"] = r
        res["fits"]["control: E + Y3, no P"] = solve(blocks, groups, E + ["Y3"])[0]
        res["fits"]["control: E + P, no Y3"] = solve(blocks, groups, E + ["P"])[0]
        res["kappa_P"] = r["coef_Pairs_P"]
    else:
        kP = json.load(open(OUT / "ghost_00.json"))["kappa_P"]
        jP = groups.index("P")
        fixed = {jP: complex(kP[0], kP[1])}
        variants = {
            "V0 no Z (P fixed)": E + ["Y3"],
            "V1 natural Z (P fixed)": E + ["Y3", "Znat"],
            "V2 general lbar-type Z (P fixed)": E + ["Y3", "Zlb"],
            "V3 general Z, lbar- and c-type (P fixed)": E + ["Y3", "Zlb", "Zc"],
            "V3' as V3, P coefficient free": E + ["Y3", "Zlb", "Zc", "P"],
            "V4 V3 without Y3": E + ["Zlb", "Zc"],
        }
        for vn, use in variants.items():
            r, idx, x = solve(blocks, groups, use, None if "free" in vn else fixed)
            res["fits"][vn] = r
            print(vn, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(OUT / f"ghost_{pat}{b}.json", "w"), indent=1)
    print(json.dumps(res, indent=1)[:4000])
