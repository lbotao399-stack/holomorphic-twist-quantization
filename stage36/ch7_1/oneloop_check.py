#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- exact check of the one-loop transport relation  d_t s_{1,t} = [s_0, u_{1,t}]  on a BPS pair
x = X Y (2 -> 2 part, two-site outputs, t symbolic, numeric colour in two models, symmetrised = equality of local
operators at coincident points):

  d_t Theta_t  =  Q u^{22} x  -  u^{22}(Q x)  +  s_0^{(1)}(u^{21} x)  -  u^{21}(s_0^{(1)} x).

Normalisations (all calibrated, oneloop_u1.py / calib_bubble.py): s_1 triangle = -W(K,P,P), s_1 bubble = +W(K,P);
family kernels P~ = P - dt N', K~ = K - dt R (C135 sign of N' from check k2, c = -1).  Hence
  u^{22} = +W(K, N', P) + W(R, P, P)   (triangles),     u^{21} = -W(K, N') - W(R, P)   (bubbles).
Usage: python3 oneloop_check.py <fam> <X> <Y>   -> out/u1check_<fam>_<X>_<Y>.json
"""
import sys, json, time, itertools
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from oneloop_bubbles import *          # noqa
import oneloop_run as RUN

FREE = ("x", "y", "o1", "o2")


def label_kind(tens, l, xk, yk):
    for name, ls in tens:
        for pos, ll in enumerate(ls):
            if ll != l:
                continue
            if name == "C" or (name == "t" and pos == 0):
                return "adj"
            if name in ("t", "W", "Wb"):
                return "R"
    if l == "x":
        return xk
    if l == "y":
        return yk
    return None


def eval_tensors(CD, tens, assign, xk, yk):
    dummies = sorted({l for _, ls in tens for l in ls if l not in FREE and l not in assign})
    kinds = [label_kind(tens, d, xk, yk) for d in dummies]
    tot = ZERO
    for vals in itertools.product(*[range(CD.dim(k)) for k in kinds]):
        a = dict(assign)
        a.update(zip(dummies, vals))
        v = ONE
        for name, ls in tens:
            if name == "d":
                v = v * (ONE if a[ls[0]] == a[ls[1]] else ZERO)
            else:
                v = v * CD.tensor(name, [a[l] for l in ls])
            if v.iszero():
                break
        tot = tot + v
    return tot


def numeric_entries(entries, CD, xk, yk):
    """entries: list of (tens, z1, z2, triple) -> dict (z1, z2, ix, iy, i1, i2) -> triple"""
    out = {}
    for tens, z1, z2, trip in entries:
        for ix in range(CD.dim(xk)):
            for iy in range(CD.dim(yk)):
                for i1 in range(CD.dim(LETTER_KIND[z1])):
                    for i2 in range(CD.dim(LETTER_KIND[z2])):
                        v = eval_tensors(CD, tens, {"x": ix, "y": iy, "o1": i1, "o2": i2}, xk, yk)
                        if v.iszero():
                            continue
                        key = (z1, z2, ix, iy, i1, i2)
                        add = [p.scale(v) for p in trip]
                        out[key] = [a + b for a, b in zip(out[key], add)] if key in out else add
    return out


def ts_entries(A):
    """two-site object -> entries (colour keys are tuples ('C', l1, l2, l3) etc.)"""
    return [([(f[0], list(f[1:])) for f in ck], z1, z2, trip) for (ck, z1, z2), trip in A.items()]


def nsym(N):
    out = {k: [p.copy() for p in v] for k, v in N.items()}
    for (z1, z2, ix, iy, i1, i2), trip in N.items():
        s = -1 if par(z1) * par(z2) % 2 else 1
        k = (z2, z1, ix, iy, i2, i1)
        add = [swap_poly(p).scale(s) for p in trip]
        out[k] = [a + b for a, b in zip(out[k], add)] if k in out else add
    return out


def nadd(A, B, c=1):
    out = {k: [p.copy() for p in v] for k, v in A.items()}
    for k, v in B.items():
        add = [p.scale(c) for p in v]
        out[k] = [a + b for a, b in zip(out[k], add)] if k in out else add
    return {k: v for k, v in out.items() if not all(p.iszero() for p in v)}


def order_outputs(outs, sign):
    """outs: list of (letter, label, momkey) of the two outputs; return ((L1, lab1), (L2, lab2), sign) with the
    letter at 'p1' (or 'p') first"""
    if outs[0][2] in ("p1", "p"):
        return outs[0], outs[1], sign
    s = -1 if par(outs[0][0]) * par(outs[1][0]) % 2 else 1
    return outs[1], outs[0], sign * s


KIND_U21 = {("K", "Pp"): "K_A,Pp_B", ("Pp", "K"): "K_B,Pp_A", ("dG", "P"): "R_A", ("P", "dG"): "R_B"}


def u21_terms(E, Oseq, iu0, iu1, mom, pvec):
    """integrated u^{21} on the pair (iu0, iu1) of Oseq: list of (tens, outs, triple)"""
    res = []
    for kinds, kind in KIND_U21.items():
        for num, tens, outs, tname in bubble_graphs(E, Oseq, iu0, iu1, mom, kinds):
            trip = integrate_bubble(num, kind, pvec)
            trip = [p.scale(-1) for p in trip]               # u^{21} = -W(K,N') - W(R,P)
            if all(p.iszero() for p in trip):
                continue
            res.append((tens, outs, trip))
    return res


def term_ii(E, X, Y):
    """s_0^{(1)}(u^{21} x): bubble output Z at p = p1 + p2, then s_0^{(1)} Z -> (L1 at p1, L2 at p2)"""
    Pt = vadd(P1VEC, P2VEC)
    Xlc, Ylc = bps_letter(X, vneg(QVEC))[0], bps_letter(Y, vadd(QVEC, Pt))[0]
    entries = []
    for (x, cx), (y, cy) in itertools.product(Xlc.items(), Ylc.items()):
        Oseq = [(x, cx, "x"), (y, cy, "y")]
        for tens, outs, trip in u21_terms(E, Oseq, 0, 1, {"kB": vadd(QVEC, Pt), "p": Pt}, Pt):
            Z = outs[0][0]
            for c, t2, (L1, L2) in s0_bilinear(E, Z, Pt, P1VEC, P2VEC):
                t2n = (t2[0], ["zb" if l == "zs" else ("o1" if l == "a1" else "o2") for l in t2[1]])
                entries.append((tens + [t2n], L1, L2, [p * c for p in trip]))
    return entries


def term_iv(E, X, Y):
    """u^{21}(s_0^{(1)} x), x = X Y:  s_0^{(1)}(X) Y + (-1)^{|X|} X s_0^{(1)}(Y); bubble on two of the three letters,
    output at p1 (site 1), spectator at p2 (site 2)"""
    entries = []
    q = QVEC
    for which in ("X", "Y"):
        src, other = (X, Y) if which == "X" else (Y, X)
        sgn0 = 1 if which == "X" else (-1 if BPS_PARITY[X] else 1)
        lab_src, lab_oth = ("x", "y") if which == "X" else ("y", "x")
        # positions in the 3-letter word: which == X: [L1, L2, Y];  which == Y: [X, L1, L2]
        for pair in itertools.combinations(range(3), 2):
            spect = 3 - pair[0] - pair[1]
            mom = {pair[0]: vneg(q), pair[1]: vadd(q, P1VEC), spect: P2VEC}
            pos_d = (0, 1) if which == "X" else (1, 2)
            pos_o = 2 if which == "X" else 0
            k_src = vadd(mom[pos_d[0]], mom[pos_d[1]])
            Slc = bps_letter(src, k_src)[0]
            Olc = bps_letter(other, mom[pos_o])[0]
            for (s, cs), (o, co) in itertools.product(Slc.items(), Olc.items()):
                for c, t2, (L1, L2) in s0_bilinear(E, s, k_src, mom[pos_d[0]], mom[pos_d[1]]):
                    labs = {pos_d[0]: "d1", pos_d[1]: "d2", pos_o: lab_oth}
                    t2n = (t2[0], [lab_src if l == "zs" else ("d1" if l == "a1" else "d2") for l in t2[1]])
                    letters = {pos_d[0]: L1, pos_d[1]: L2, pos_o: o}
                    coefs = {pos_d[0]: c * cs * co, pos_d[1]: Poly.const(ONE), pos_o: Poly.const(ONE)}
                    Oseq = [(letters[i], coefs[i], labs[i]) for i in range(3)]
                    mm = {"kB": vadd(q, P1VEC), "p": P1VEC, spect: "p2"}
                    for tens, outs, trip in u21_terms(E, Oseq, pair[0], pair[1], mm, P1VEC):
                        (La, la, _), (Lb, lb, _), sg = order_outputs(outs, 1)
                        allt = tens + [t2n]
                        # output labels: site 1 = bubble output 'zb' -> o1, site 2 = spectator label -> o2
                        ren = {"zb": "o1"}
                        if lb in ("x", "y"):
                            allt = allt + [("d", [lb, "o2"])]
                        else:
                            ren[lb] = "o2"
                        allt = [(n, [ren.get(l, l) for l in ls]) for n, ls in allt]
                        entries.append((allt, La, Lb, [p.scale(sgn0 * sg) for p in trip]))
    return entries


def run(fam, X, Y):
    t0 = time.time()
    res, (Theta, uPp, uR, uQx_Pp, uQx_R) = RUN.run(fam, X, Y)
    E = MarkedEngine(fam)
    dT = s_derivative(Theta)
    u22 = ts_add(uPp, uR)
    uq = ts_add(uQx_Pp, uQx_R)
    ii = term_ii(E, X, Y)
    iv = term_iv(E, X, Y)
    xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
    out = {"fam": fam, "pair": [X, Y], "n_ii": len(ii), "n_iv": len(iv)}
    for cdn in ("su2_2+2+1", "su2_3+3+3"):
        CD = ColourData(cdn)
        N_dT = nsym(numeric_entries(ts_entries(dT), CD, xk, yk))
        N_i = nsym(numeric_entries(ts_entries(Q2site(u22)), CD, xk, yk))
        N_iii = nsym(numeric_entries(ts_entries(uq), CD, xk, yk))
        N_ii = nsym(numeric_entries(ii, CD, xk, yk))
        N_iv = nsym(numeric_entries(iv, CD, xk, yk))
        rhs = nadd(nadd(nadd(N_i, N_iii, -1), N_ii), N_iv, -1)
        diff = nadd(N_dT, rhs, -1)
        out[cdn] = {"relation holds": not diff, "n mismatched components": len(diff),
                    "u^{21} nonzero": bool(N_ii) or bool(N_iv),
                    "triangles alone (Q u^22 - u^22 Q x)": not nadd(N_dT, nadd(N_i, N_iii, -1), -1)}
        if diff:
            out[cdn]["sample"] = {str(k): [str(p) for p in v] for k, v in list(diff.items())[:3]}
    out["seconds"] = round(time.time() - t0, 1)
    INT.save()
    return out


if __name__ == "__main__":
    fam, X, Y = sys.argv[1], sys.argv[2], sys.argv[3]
    r = run(fam, X, Y)
    (OUT / f"u1check_{fam}_{X}_{Y}.json").write_text(json.dumps(r, indent=1, default=str))
    print(json.dumps(r, indent=1, default=str))
