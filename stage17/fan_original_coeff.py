"""Stage 17: the numerators of the fan graph of the original theory against the chain of brackets B_n.

Uses fan_original.py (original theory, 40 coordinates per mode, split gauge; by fan_original_n*.json the
numerators equal those with the propagator restricted to the cohomology components).  For n = 1 and n = 2:
  (i)   W_c = C * N_c with the same C for every position c of the heat kernel, N_c the products of
        eps(holomorphic momenta) of stage 16, at general (off-cone) momenta;
  (ii)  C does not depend on the momenta (two configurations);
  (iii) C = g_n * B_n after a rescaling of the four letters, the rescaling fixed by the tree action and BV pairing.
"""
import sys, os, json, time, itertools
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))
import sympy as sp

vh = lambda m: (GQ(-m[2], -m[3]), GQ(-m[0], m[1]))                      # v_1 = -(q3 + i q4), v_2 = -(q1 - i q2)
eps_v = lambda k, l: vh(k)[0] * vh(l)[1] - vh(k)[1] * vh(l)[0]
MOM2 = [(Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)), (Fr(2, 5), Fr(-1, 6), Fr(1, 4), Fr(3, 8)), (Fr(-1, 2), Fr(2, 7), Fr(1, 9), Fr(-2, 3)),
        (Fr(4, 9), Fr(1, 5), Fr(-3, 8), Fr(2, 11))]
S_ = {"c": {("c", "c"): 1}, "g": {("c", "g"): 1, ("g", "c"): -1},
      "be": {("c", "be"): 1, ("be", "c"): 1, ("g", "g"): sp.Symbol("lam")},
      "b": {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}}
BR = {("c", "b"): 1, ("b", "c"): -1, ("g", "be"): 1, ("be", "g"): -1}


def chain(letters):
    cur = dict(S_[letters[0]])
    for L in letters[1:]:
        nxt = {}
        for (E, U), a in cur.items():
            for (V, W), b_ in S_[L].items():
                if (U, V) in BR:
                    nxt[(E, W)] = nxt.get((E, W), 0) + a * b_ * BR[(U, V)]
        cur = nxt
    return {k: sp.expand(v) for k, v in cur.items() if sp.expand(v) != 0}


def numerator(fan, marked):
    n, kind, m = fan.n, marked[0], marked[1]
    r = lambda j: neg4(fan.p1) if j == 0 else fan.c[j - 1]
    val = gq(1)
    skip = {m} if kind == "e" else {m - 1, m}
    for j in range(n + 1):
        if j not in skip:
            val = val * eps_v(fan.a[j], r(j))
    if kind == "r":
        val = val * eps_v(fan.a[m - 1], fan.a[m])
    return val


# two loops: a selection of the words with B_2 != 0 and some with B_2 = 0 (the complete list of 64 words is
# covered, for the equality with the split gauge, by fan_original.py)
WORDS = {2: [tuple(w.split()) for w in ["c b b", "b c b", "g be b", "be g b", "be be be", "g b b", "b b g", "be be b", "b be be",
                                        "c c b", "g g b", "c b g", "be g g"]]}


def coefficients(n, mom, cp, ds):
    fan = FanOriginal(n, mom[:n + 1], mom[n + 1], cp, ds)
    out, same = {}, True
    for word in (WORDS.get(n) or list(itertools.product(LETTERS_, repeat=n + 1))):
        O = fan.operator(word)
        co = {}
        for marked in fan.edges:
            W = fan.amplitude(O, marked, "GH")
            Nc = numerator(fan, marked)
            co[marked] = {tuple(t.split("(")[0] for t in fan.word_of(m_).split()[1:]): cf / Nc for m_, cf in W.items()}
        ref = co[fan.edges[0]]
        same = same and all(co[e] == ref for e in fan.edges)
        if ref:
            out[word] = ref
    return out, same


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    tosym = lambda z: sp.Rational(z.re.numerator, z.re.denominator) + sp.I * sp.Rational(z.im.numerator, z.im.denominator)
    # (iii) Tree prediction, without using the fan outputs:  C = g1 * prod x_in / (x_E x_E') * B_1, with lam free
    lam = sp.Symbol("lam")
    xs = {L: sp.Symbol("x_" + L) for L in LETTERS_}
    g1, g2 = sp.symbols("g1 g2")
    from tree_pairs import comparison
    direct, predicted_ratio = comparison(S_, BR, xs, g1, lam)
    sol = [direct]
    data = {}
    for n in (1, 2):
        A, sameA = coefficients(n, MOM, cp, ds)
        B, sameB = coefficients(n, MOM2, cp, ds)
        data[n] = A
        log[f"n = {n}: W_c / N_c is the same for all {2 * n + 1} positions (two momentum configurations, off the cone)"] = sameA and sameB
        log[f"n = {n}: the coefficients do not depend on the momenta"] = A == B
        log[f"n = {n}: number of input words with a non-zero result"] = len(A)
        print(f"n = {n} done [{time.time() - t0:.0f}s]", flush=True)
    for word, ref in data[1].items():
        want = chain(word)
        assert set(ref) == set(want)
        for out, cf in ref.items():
            pred = g1 * sp.Mul(*[xs[L] for L in word]) / (xs[out[0]] * xs[out[1]]) * want.get(out, 0)
            assert sp.cancel(pred.subs(sol[0]) - tosym(cf)) == 0
    log["n = 1: support equals that of B_1"] = set(data[1]) == {w for w in itertools.product(LETTERS_, repeat=2) if chain(w)}
    log["n = 1: solutions for (g1, lam, x_c, x_be) with x_g = x_b = 1"] = [{str(k): str(v) for k, v in s.items()} for s in sol]
    ok2 = []
    for s in sol:
        bad = 0
        ratios = set()
        for word, ref in data[2].items():
            want = chain(word)
            if set(ref) != set(want):
                bad += 1; continue
            for out, cf in ref.items():
                pred = sp.Mul(*[xs[L] for L in word]) / (xs[out[0]] * xs[out[1]]) * want[out]
                ratios.add(sp.nsimplify(sp.simplify(tosym(cf) / pred.subs(s))))
        assert not bad and ratios == {predicted_ratio}
        ok2.append({"words with a different support": bad, "ratio C / (rescaled B_2), all entries": [str(r) for r in ratios]})
    log["n = 2: words computed"] = [" ".join(w) for w in WORDS[2]]
    log["n = 2: support equals that of B_2 on these words"] = set(data[2]) == {w for w in WORDS[2] if chain(w)}
    log["n = 2: comparison with B_2 using the rescaling fixed at n = 1"] = ok2
    log["n = 2: C = g_2 * (rescaled B_2) with one constant g_2"] = any(o["words with a different support"] == 0 and len(o["ratio C / (rescaled B_2), all entries"]) == 1 for o in ok2)
    log["n = 1 coefficients"] = {" ".join(w): {" ".join(o): repr(c) for o, c in ref.items()} for w, ref in data[1].items()}
    log["n = 2 coefficients"] = {" ".join(w): {" ".join(o): repr(c) for o, c in ref.items()} for w, ref in data[2].items()}
    for k, v in log.items():
        if "coefficients" not in k or "depend" in k:
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "fan_original_coeff.json"), "w"), indent=1, default=str)
