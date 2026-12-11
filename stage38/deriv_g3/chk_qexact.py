#!/usr/bin/env python3
"""Stage 38 / deriv_g3: is a lambdabar V V polynomial s_0-exact at c = Phi^dd = 0 (allowing NON-covariant primitives)?

At c = Phi^dd = 0 and saturated J_L (only V_+, p_+, lambdabar), the image of s_0 in the channel (lambdabar, V, V) is
   Q(Y) + X E_lin,   Y trilinear in V_+ (any colour, any p_+ dependence),  X arbitrary,
because Q V_{+a} = -2 lbar_a is the only action of s_0 at c = 0 on J_L-saturated primitives (lambda_+, D, other
antifields cannot reach J_L = dim/2), and s_0 lambda^dd_- = -i E.  With legs 0 (lambdabar, colour C), 1 (V, D), 2 (V, E):
   P in Q(Y)  <=>  P|_{lbar_0 -> V_0} is symmetric under leg 0 <-> leg 1 (momenta, components and colour C <-> D)
(symmetry 1 <-> 2 is automatic).  Hence the test:  A(P) := P_V - swap01(P_V)  in  span{ A((X E_lin)_V) }.
This is a NECESSARY condition for P to be cohomologically trivial (the ghost terms of a non-covariant primitive are
not checked here).  Usage: python3 chk_qexact.py <A|B> <b>  -> out/qexact_<pat><b>.json"""
import itertools, json, sys, time
import numpy as np
import sympy as sp
import lib38 as T, basis38 as BS, ana38 as A, ana38_sub as SUB

L, O = T.L, T.O
LG = L.LEGS
FREE = ["A", "B", "C", "D", "E"]


def sample_closed(n=150, seed=38):
    rng = np.random.default_rng(seed)
    s = set()
    while len(s) < n:
        t = tuple(int(x) for x in rng.integers(0, 8, size=5))
        s.add(t)
        s.add((t[0], t[1], t[3], t[2], t[4]))
    return sorted(s)


SAMPLE = sample_closed()
SYMS = L.syms_for(T.EXT3) + list(L.LEGS[0]["V"])
TO_V = {LG[0]["L"][2]: LG[0]["V"][0], LG[0]["L"][3]: LG[0]["V"][1], LG[0]["L"][0]: 0, LG[0]["L"][1]: 0}
SW = {}
for kind in ("V", "p"):
    for k in range(4):
        SW[LG[0][kind][k]] = LG[1][kind][k]
        SW[LG[1][kind][k]] = LG[0][kind][k]


def swapname(x):
    return {"C": "D", "D": "C"}.get(x, x)


def to_V(cd):
    return {k: sp.expand(sp.sympify(e).subs(TO_V, simultaneous=True)) for k, e in cd.items()}


def swap01(cd):
    out = {}
    for (Fs, ds), e in cd.items():
        ck = (tuple(tuple(swapname(x) for x in f) for f in Fs), tuple(tuple(swapname(x) for x in p) for p in ds))
        out[ck] = sp.expand(out.get(ck, 0) + sp.sympify(e).subs(SW, simultaneous=True))
    return out


def antisym(cd):
    v = to_V(cd)
    return L.add_cdict(v, swap01(v), -1)


def colour_basis():
    """16 structure-constant tensors over (A, B, C, D, E): 6 chains [p|m|q] and 10 delta.F"""
    out = []
    for p, q, m in itertools.permutations("CDE"):
        out.append(((("A", p, "u"), ("B", q, "v"), (m, "u", "v")), ()))
    names = ["A", "B", "C", "D", "E"]
    for i, j in itertools.combinations(range(5), 2):
        rest = tuple(n for k, n in enumerate(names) if k not in (i, j))
        out.append(((rest,), ((names[i], names[j]),)))
    return out


def E_space(nmom):
    """X E_lin, X = V_{1,a} V_{2,c} * (momentum monomial of degree nmom - 1) * colour tensor"""
    Elin = list(O.me(O.Elam(), [("L", 0, "C")]).values())[0]
    pv = [LG[j]["p"][k] for j in range(3) for k in range(2)]
    moms = [sp.Integer(1)] if nmom == 1 else [sp.Mul(*c) for c in itertools.combinations_with_replacement(pv, nmom - 1)]
    out = []
    for a in range(2):
        for c in range(2):
            for mm in moms:
                X = LG[1]["V"][a] * LG[2]["V"][c] * mm * Elin
                for ck in colour_basis():
                    out.append({ck: sp.expand(X)})
    return out


def compress(cds, free, sample, syms, chunk_rows=20000):
    """columns of the (monomial x sample) matrix of cds -> R with M^H M = R^H R (TSQR over monomial blocks), so every
    least-squares residual and every column Gram-Schmidt on M is reproduced exactly on R without holding M in memory"""
    mi = {}
    vs = [L.vectorize(cd, free, sample, syms, mi) for cd in cds]
    ns, ncol = len(sample), len(vs)
    bym = {}
    for k, v in enumerate(vs):
        for m, x in v.items():
            bym.setdefault(mi[m], []).append((k, x))
    del vs
    R = np.zeros((0, ncol), dtype=complex)
    ms = sorted(bym)
    step = max(1, chunk_rows // ns)
    for i in range(0, len(ms), step):
        blk = ms[i:i + step]
        B = np.zeros((len(blk) * ns, ncol), dtype=complex)
        for r, m in enumerate(blk):
            for k, x in bym[m]:
                B[r * ns:(r + 1) * ns, k] += x
        R = np.linalg.qr(np.vstack([R, B]), mode="r")
    return R


def in_span(target, gens):
    mi = {}
    tv = L.vectorize(target, FREE, SAMPLE, SYMS, mi)
    gv = [L.vectorize(g, FREE, SAMPLE, SYMS, mi) for g in gens]
    ns, nm = len(SAMPLE), len(mi)

    def dense(vs):
        M = np.zeros((nm * ns, len(vs)), dtype=complex)
        for k, v in enumerate(vs):
            for m, x in v.items():
                M[mi[m] * ns:(mi[m] + 1) * ns, k] = x
        return M
    M = dense(gv)
    y = dense([tv])[:, 0]
    if np.linalg.norm(y) == 0:
        return 0.0, 0.0
    r, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(np.linalg.norm(y - M @ r)), float(np.linalg.norm(y))


def test(name, P, Egen, res):
    t0 = time.time()
    rn, ny = in_span(antisym(P), Egen)
    res[name] = dict(resid=rn, norm_A=ny, exact_at_c0=bool(rn < 1e-8 * max(ny, 1e-30)) if ny > 0 else True)
    print(f"{name:40s} |A(P)| = {ny:.4e}  resid = {rn:.3e}  ({time.time() - t0:.1f}s)", flush=True)


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    res = {}
    if pat == "0":
        g2, g3 = A.files("0", 0)
        tot3, one3, two3 = A.load_total(g3)
        Eg = [antisym(e) for e in E_space(1)]
        test("m=n=0: Wch = -1/4 Wch[yzx] + 1/4 Wch[zyx]", L.add_cdict(A.me(BS.wch0("yzx"), T.EXT3), A.me(BS.wch0("zyx"), T.EXT3), -1), Eg, res)
        for p in BS.PERMS:
            test(f"m=n=0: Wch[{p}] alone", A.me(BS.wch0(p), T.EXT3), Eg, res)
        test("m=n=0: two-site g3 total", two3, Eg, res)
        test("m=n=0: one-site g3 total", one3, Eg, res)
        test("m=n=0: lift0 at g3 (connection terms)", A.me(BS.lift0(), T.EXT3), Eg, res)
    else:
        Ron, syms3, lift3, Ecomp, two3 = SUB.remainder(pat, b)
        g2, g3 = A.files(pat, b)
        tot3, one3, two3 = A.load_total(g3)
        R = L.add_cdict(L.add_cdict(two3, lift3, -1), Ecomp, -1)
        Eg = [antisym(e) for e in E_space(2)]
        print("E generators:", len(Eg), flush=True)
        test("R = two-site - lift - E-completion", R, Eg, res)
        test("two-site g3 total", two3, Eg, res)
        test("lift at g3", lift3, Eg, res)
        test("one-site g3 total", one3, Eg, res)
        for n, op in BS.three_letter(b)[:6] + BS.three_letter(b)[-3:]:
            test("(e) " + n, A.me(op, T.EXT3), Eg, res)
        lor = BS.wch_lorentz(b)
        for k in (0, 3, 6, 7):
            for p in ("yzx", "zyx", "xyz"):
                test(f"(d) Wch'[{p}] {lor[k][0]}", A.me(BS.tri_sum(lor[k][1], BS.chain_col(p)), T.EXT3), Eg, res)
    json.dump(res, open(T.OUT / f"qexact_{pat}{b}.json", "w"), indent=1)
