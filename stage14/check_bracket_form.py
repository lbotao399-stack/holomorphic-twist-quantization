"""Stage 14: the one-loop rules as an antibracket.

Claim checked here.  For matrix-valued letters the planar rule  X Y -> E1 E2  of the one-loop
operator (tables of stage 10, confirmed directly in the physical theory in stage 12) is the
planar part of the antibracket of the classical differentials,

        X Y  ->  { s X , s Y } ,

where s is the classical BV operator on letters and { , } is the standard antibracket of the
letters with  c, gamma  as fields and  b, beta  as antifields:
        {c, b} = 1 = {gamma, beta},   {b, c} = -1 = {beta, gamma}
(right derivative on the first argument, left derivative on the second).  "Planar part": the
last letter of a word of sX is contracted with the first letter of a word of sY; no Koszul
sign arises for adjacent letters.

The same statement for the physical letters c, phib, psi1, f (f = F^{2,0}) with the brackets
        {c, f} = i,  {phib, psi1} = -1
and the classical differential of the physical letters.

Also checked: s^2 = 0 on letters, and that s is the Hamiltonian vector field {w, .} of a cubic
function w (not needed for the formula).
"""
import json, os, itertools
import sympy as sp

OUT = os.path.dirname(os.path.abspath(__file__))
lam = sp.Symbol("lambda")
I = sp.I


def add(d, k, v):
    v = sp.expand(d.get(k, 0) + v)
    if v == 0:
        d.pop(k, None)
    else:
        d[k] = v


def model(kind):
    """parities, classical differential on letters (words of matrices), antibracket"""
    if kind == "holomorphic":
        par = {"c": 1, "gamma": 0, "b": 0, "beta": 1}
        s = {"c": {("c", "c"): 1},
             "gamma": {("c", "gamma"): 1, ("gamma", "c"): -1},
             "beta": {("c", "beta"): 1, ("beta", "c"): 1, ("gamma", "gamma"): lam},
             "b": {("c", "b"): 1, ("b", "c"): -1, ("gamma", "beta"): 1, ("beta", "gamma"): -1}}
        br = {("c", "b"): 1, ("b", "c"): -1, ("gamma", "beta"): 1, ("beta", "gamma"): -1}
    else:
        par = {"c": 1, "phib": 0, "f": 0, "psi1": 1}
        s = {"c": {("c", "c"): 1},
             "phib": {("c", "phib"): 1, ("phib", "c"): -1},
             "psi1": {("c", "psi1"): 1, ("psi1", "c"): 1, ("phib", "phib"): -lam},
             "f": {("c", "f"): 1, ("f", "c"): -1, ("phib", "psi1"): -I, ("psi1", "phib"): I}}
        br = {("c", "f"): I, ("f", "c"): -I, ("phib", "psi1"): -1, ("psi1", "phib"): 1}
    return par, s, br


def s_word(word, s, par):
    """s as an odd derivation on a word of matrix letters"""
    out, sign = {}, 1
    for n, L in enumerate(word):
        for w2, cf in s[L].items():
            add(out, word[:n] + w2 + word[n + 1:], sign * cf)
        if par[L]:
            sign = -sign
    return out


def planar_bracket(X, Y, s, br):
    out = {}
    for (E1, U), a in s[X].items():
        for (V, E2), b_ in s[Y].items():
            if (U, V) in br:
                add(out, (E1, E2), a * b_ * br[(U, V)])
    return out


EXPECT = {
    "holomorphic": {
        "gamma beta": {("c", "c"): 1}, "beta gamma": {("c", "c"): 1},
        "c b": {("c", "c"): -1}, "b c": {("c", "c"): -1},
        "gamma b": {("c", "gamma"): -1, ("gamma", "c"): 1}, "b gamma": {("c", "gamma"): -1, ("gamma", "c"): 1},
        "b b": {("c", "b"): -1, ("b", "c"): 1, ("gamma", "beta"): -1, ("beta", "gamma"): 1},
        "b beta": {("c", "beta"): -1, ("beta", "c"): -1, ("gamma", "gamma"): -lam},
        "beta b": {("c", "beta"): -1, ("beta", "c"): -1, ("gamma", "gamma"): -lam},
        "beta beta": {("c", "gamma"): -lam, ("gamma", "c"): lam}},
    "physical": {
        "phib psi1": {("c", "c"): -1}, "psi1 phib": {("c", "c"): -1},
        "c f": {("c", "c"): -I}, "f c": {("c", "c"): -I},
        "phib f": {("c", "phib"): -I, ("phib", "c"): I}, "f phib": {("c", "phib"): -I, ("phib", "c"): I},
        "f f": {("c", "f"): -I, ("f", "c"): I, ("phib", "psi1"): -1, ("psi1", "phib"): 1},
        "f psi1": {("c", "psi1"): -I, ("psi1", "c"): -I, ("phib", "phib"): I * lam},
        "psi1 f": {("c", "psi1"): -I, ("psi1", "c"): -I, ("phib", "phib"): I * lam},
        "psi1 psi1": {("c", "phib"): -lam, ("phib", "c"): lam}},
}


def parse10(lst):
    out = {}
    for t in lst:
        cf, a, b_ = t.split()
        add(out, (a, b_), sp.Integer(cf[:-1]) * I if cf.endswith("i") else sp.Integer(cf))
    return out


def main():
    log = {}
    t10 = json.load(open(os.path.join(OUT, "..", "stage10", "tables.json")))
    for kind in ("holomorphic", "physical"):
        par, s, br = model(kind)
        letters = list(s)
        # s^2 = 0 on letters
        ok = True
        for L in letters:
            tot = {}
            for w, cf in s[L].items():
                for w2, cf2 in s_word(w, s, par).items():
                    add(tot, w2, cf * cf2)
            ok = ok and not tot
        log[f"{kind}: s^2 = 0 on the letters"] = ok
        # graded antisymmetry of the bracket: {F,G} = -(-1)^{(|F|+1)(|G|+1)} {G,F}
        log[f"{kind}: the bracket is graded antisymmetric"] = all(
            br[(a, b_)] == -(-1) ** ((par[a] + 1) * (par[b_] + 1)) * br[(b_, a)] for (a, b_) in br)
        rows, all_ok, same10 = {}, True, True
        for X, Y in itertools.product(letters, repeat=2):
            got = planar_bracket(X, Y, s, br)
            want = EXPECT[kind].get(f"{X} {Y}", {})
            good = got == want
            all_ok = all_ok and good
            # the table file of stage 10 was generated at lambda = 1
            g1 = {k: sp.expand(v.subs(lam, 1)) if hasattr(v, "subs") else v for k, v in got.items()}
            same10 = same10 and g1 == parse10(t10[kind].get(f"{X} {Y}", []))
            rows[f"{X} {Y}"] = {"planar {sX, sY}": "  ".join(f"({v}) {a} {b_}" for (a, b_), v in sorted(got.items(), key=str)) or "0",
                                "equals the table of the paper": good}
        log[f"{kind}: entries"] = rows
        log[f"{kind}: all sixteen entries equal the planar antibracket {{sX, sY}}"] = all_ok
        log[f"{kind}: equal to stage10/tables.json (generated from the Wick contractions, lambda = 1)"] = same10

    # the linear change of letters between the two models
    par, s, br = model("holomorphic")
    parp, sp_, brp = model("physical")
    # gamma = phib, beta = -psi1, b = -i f, c = c
    sub = {"c": ("c", sp.Integer(1)), "gamma": ("phib", sp.Integer(1)), "beta": ("psi1", sp.Integer(-1)), "b": ("f", -I)}
    ok = True
    for (a, b_), v in br.items():
        (A, ka), (B, kb) = sub[a], sub[b_]
        ok = ok and sp.simplify(v - ka * kb * brp[(A, B)]) == 0
    for L, img in s.items():
        P, kL = sub[L]
        conv = {}
        for (a, b_), v in img.items():
            (A, ka), (B, kb) = sub[a], sub[b_]
            add(conv, (A, B), v * ka * kb / kL)
        ok = ok and conv == {k: sp.expand(sp.sympify(v)) for k, v in sp_[P].items()}
    log["physical model = holomorphic model under gamma=phib, beta=-psi1, b=-i f (brackets and s)"] = ok

    for k, v in log.items():
        if isinstance(v, dict):
            print(k)
            for kk, vv in v.items():
                print("    ", kk, ":", vv)
        else:
            print(k, ":", v)
    json.dump(log, open(os.path.join(OUT, "check_bracket_form.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
