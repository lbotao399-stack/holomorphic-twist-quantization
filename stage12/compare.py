"""Stage 12: the table of Theorem 23 against the direct physical computation.

1. The classical supercharge on the letters, from the solved physical interaction:
   Q_0(letter) = rho rho {I, sigma(letter)}.  This fixes the normalisations (Q_0 c = c^2 for the ghost
   of the article) and the value of lambda in  Q_0 psi_1 = [c, psi_1] - lambda phib^2.
2. The coefficients n of entries_class.json (physical side) are converted to the on-shell letters
   c, phib, psi_1, f of the article and compared, entry by entry, with the table of Theorem 23
   (derived in stage 10 through the transfer) and with stage10/tables.json at lambda = 1.
3. The same classes with the chiral superpotential W switched on: unchanged.
"""
import os, re, json, itertools
from fractions import Fraction as Fr
from entries import *

# minimal-basis letter = KAPPA * (on-shell letter of the article):  c_h = -c,  b_h = f,  g_h = phib,  be_h = psi_1 / 2
KAPPA = {"c": Fr(-1), "b": Fr(1), "g": Fr(1), "be": Fr(1, 2)}
PHYS = {"c": "c", "b": "f", "g": "phib", "be": "psi1"}
PAR = {L: v[3] for L, v in LETTERS.items()}
I_ = 1j


def num(s):
    """repr of a Gaussian rational -> complex with exact rational parts (re, im)"""
    m = re.fullmatch(r"\((-?[\d/]+)\+(-?[\d/]+)i\)", s)
    return (Fr(m.group(1)), Fr(m.group(2))) if m else (Fr(s), Fr(0))


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def show(z):
    re_, im = z
    if im == 0:
        return f"{re_:+}"
    if re_ == 0:
        return f"{im:+}i"
    return f"({re_}{im:+}i)"


def const(cf):
    cf = cf if isinstance(cf, Poly) else Poly.const(cf)
    assert set(cf.t) <= {(0,) * 12}, "momentum dependence in a classical bracket on letters"
    z = cf.t.get((0,) * 12, gq(0))
    return (z.re, z.im)


def main():
    log = {}
    su = get_setup(True)
    x = su.extra_vertices()
    # ---- 1. classical supercharge on letters, in the on-shell letters of the article
    Q0 = {}
    for L in LETTERS:
        img = bracket(x["Sp0"], x["I3"], su.letter(L, "-p0"))
        terms = {}
        for mono, cf in img.items():
            w = [t.split("(")[0] for t in su.word(mono).split()]
            z = mul(const(cf), (KAPPA[w[0]] * KAPPA[w[1]] / KAPPA[L], Fr(0)))
            terms[f"{PHYS[w[0]]} {PHYS[w[1]]}"] = z
        Q0[PHYS[L]] = terms
    log["Q_0 on the on-shell letters"] = {k: {m_: show(z) for m_, z in sorted(v.items())} for k, v in Q0.items()}
    lam = -Q0["psi1"].get("phib phib", (Fr(0), Fr(0)))[0]
    log["lambda (from Q_0 psi_1 = [c, psi_1] - lambda phib^2)"] = str(lam)
    want_Q0 = {"c": {"c c": (Fr(1), Fr(0))},
               "phib": {"c phib": (Fr(1), Fr(0)), "phib c": (Fr(-1), Fr(0))},
               "psi1": {"c psi1": (Fr(1), Fr(0)), "psi1 c": (Fr(1), Fr(0)), "phib phib": (-lam, Fr(0))}}
    log["Q_0 c = c^2, Q_0 phib = [c, phib], Q_0 psi_1 = [c, psi_1] - lambda phib^2"] = all(Q0[k] == v for k, v in want_Q0.items())
    log["Q_0 f"] = {m_: show(z) for m_, z in sorted(Q0["f"].items())}

    # ---- 2. the table
    L_ = lambda v: (v * lam, Fr(0))
    one, mone, i_, mi = (Fr(1), Fr(0)), (Fr(-1), Fr(0)), (Fr(0), Fr(1)), (Fr(0), Fr(-1))
    theorem = {"phib psi1": {"c c": mone}, "psi1 phib": {"c c": mone},
               "c f": {"c c": mi}, "f c": {"c c": mi},
               "phib f": {"c phib": mi, "phib c": i_}, "f phib": {"c phib": mi, "phib c": i_},
               "f f": {"c f": mi, "f c": i_, "phib psi1": mone, "psi1 phib": one},
               "f psi1": {"c psi1": mi, "psi1 c": mi, "phib phib": (Fr(0), lam)},
               "psi1 f": {"c psi1": mi, "psi1 c": mi, "phib phib": (Fr(0), lam)},
               "psi1 psi1": {"c phib": L_(-1), "phib c": L_(1)}}

    def table(entries, side):
        out = {}
        for r in entries:
            X, Y = r["pair"].split(",")
            rules = {}
            for word, n in r[side].items():
                assert isinstance(n, str), f"entry {r['pair']} is not of the form n eps(v_B, v_C)"
                w = [t.split("(")[0] for t in word.split()]
                sgn = -1 if (PAR[X] and PAR[Y]) else 1
                z = mul(num(n), (sgn * KAPPA[w[0]] * KAPPA[w[1]] / (KAPPA[X] * KAPPA[Y]), Fr(0)))
                rules[f"{PHYS[w[0]]} {PHYS[w[1]]}"] = z
            out[f"{PHYS[X]} {PHYS[Y]}"] = rules
        return out
    data = json.load(open(os.path.join(OUT, "entries_class.json")))["entries"]
    tp, th = table(data, "phys"), table(data, "hol")
    pairs = [f"{PHYS[a]} {PHYS[b]}" for a, b in itertools.product(LETTERS, repeat=2)]
    rows, all_ok = {}, True
    for p in pairs:
        want = theorem.get(p, {})
        ok_p, ok_h = tp[p] == want, th[p] == want
        all_ok = all_ok and ok_p and ok_h
        rows[p] = {"direct, physical theory": "  ".join(f"{show(z)} {m_}" for m_, z in sorted(tp[p].items())) or "0",
                   "Theorem 23 (through the transfer)": "  ".join(f"{show(z)} {m_}" for m_, z in sorted(want.items())) or "0",
                   "physical = theorem": ok_p, "holomorphic side of this engine = theorem": ok_h}
    log["entries (rule  X Y -> sum coefficient E1 E2, prefactor N/16pi^2, segment integral)"] = rows
    log["all sixteen entries: direct physical computation = Theorem 23"] = all_ok
    # the stage-10 table file (lambda = 1 there)
    t10 = json.load(open(os.path.join(OUT, "..", "stage10", "tables.json")))["physical"]
    def parse10(s):
        cf, a, b = s.split()
        z = (Fr(0), Fr(int(cf[:-1]))) if cf.endswith("i") else (Fr(int(cf)), Fr(0))
        return f"{a} {b}", z
    same10 = True
    for p, lst in t10.items():
        got = dict(parse10(s) for s in lst)
        want = {m_: (z if "phib phib" not in m_ and p != "psi1 psi1" else mul(z, (1 / lam, Fr(0)))) for m_, z in theorem[p].items()}
        same10 = same10 and got == want
    log["the table file of stage 10 (lambda = 1) is the same table"] = same10

    # ---- 3. chiral superpotential switched on
    suW = Setup(True, g_chiral=Fr(3, 5))
    eps_v = PV[1][0] * PV[2][1] - PV[1][1] * PV[2][0]
    unchanged = True
    for r in data:
        X, Y = r["pair"].split(",")
        res, _, _ = suW.local(X, Y, "phys", True)
        got = {}
        for mono, (rat, ell) in res.items():
            n = rat.t.get((0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0), gq(0)) * gq(2)
            assert not (rat - eps_v * (n * gq(Fr(1, 2)))) and not ell
            got[suW.word(mono)] = repr(n)
        unchanged = unchanged and got == r["phys"]
    log["with the chiral superpotential W switched on (coupling 3/5) every class is unchanged"] = unchanged

    for k, v in log.items():
        if isinstance(v, dict):
            print(k)
            for kk, vv in v.items():
                print("    ", kk, ":", vv)
        else:
            print(k, ":", v)
    json.dump(log, open(os.path.join(OUT, "compare.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
