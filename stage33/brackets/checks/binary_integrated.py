#!/usr/bin/env python3
"""Stage 33 / brackets, check B: the binary identity with one integrated counterterm entry.

Identity tested (brackets.tex, Corollary cor:br-integrated with J = the integrated superpotential deformation
int Wbar_1, and Theorem thm:br-scheme for a finite coupling counterterm hbar Wbar_1):

    [s-hat, delta_J s-hat] = delta_{s-hat J} s-hat = 0      for gauge-invariant Wbar_1 (s-hat J = 0),

where delta_J s-hat = d/dw s-hat(Wbar + w Wbar_1) |_{w=0} = {J, -}_{S_int} is the dressed binary bracket with the
integrated entry J.  Order by order (all Q_n odd):

    R_1 := Q_0 dQ_1 + dQ_1 Q_0 + Q_1 dQ_0 + dQ_0 Q_1 = 0                  (order hbar)
    R_2 := Q_0 dQ_2 + dQ_2 Q_0 + Q_1 dQ_1 + dQ_1 Q_1 + Q_2 dQ_0 + dQ_0 Q_2 = 0   (order hbar^2)

R_1 = 0 is also the two-loop closure Q_0 Q_2' + Q_2' Q_0 + Q_1' Q_1' = 0 in the scheme with the finite coupling counterterm
Wbar(hbar) = Wbar + hbar Wbar_1 (eq:q2-other-schemes), given the closure at Wbar.  The closure check of stage31 was done at one
coupling per theory and does not imply these derivative identities.

Engine: stage31/q2general (twist-adapted scheme; Q_0, Q_1 = chain B_1 on R_1, Q_2 = fan B_2 on R_2), common factors
(32 pi^2)^{-n} dropped (each identity is homogeneous in them).  dQ_n is the exact w-derivative at w = 0, computed with the
five-point stencil, exact for polynomials of degree <= 4 (Q_n is a polynomial of degree <= n+1 <= 3 in w).
Control: a non-invariant Wbar_1 (then s-hat J != 0 and R_1 != 0 is expected).
Writes out/binary_integrated.json.  One process; peak memory measured with /usr/bin/time -l.
"""
import itertools, json, os, sys, time
import numpy as np
np.seterr(all="ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..", "stage31", "q2general")))
import theories as TH      # noqa: E402
import chain as CH         # noqa: E402
import closure as CL       # noqa: E402

STENCIL = [(-2, 1 / 12), (-1, -8 / 12), (1, 8 / 12), (2, -1 / 12)]   # p'(0) = sum c p(k h) / h


class Family:
    """Q_0, Q_1, Q_2 at Wbar + w Wbar_1 for the stencil points; derivatives at w = 0"""

    def __init__(self, th, W1, g=0.8, h=0.5):
        self.h = h
        self.S = {}
        for k in [0] + [k for k, _ in STENCIL]:
            thk = dict(th)
            thk["W"] = th["W"] + k * h * W1
            self.S[k] = CH.build_S(thk, g)
        self.M = CH.M_EXACT
        self.cache = {k: {} for k in self.S}

    def Q(self, n, P, k=0, sink=None):
        if n == 0:
            return CL.q0(P, self.S[k], sink=sink)
        if sum(a.nbytes for B in self.cache[k].values() for a in B.values()) > 1e8:
            self.cache[k].clear()
        return CL.qn(P, n, self.S[k], self.M, self.cache[k], sink=sink)

    def dQ(self, n, P):
        out = {}
        for k, c in STENCIL:
            for key, a in self.Q(n, P, k).items():
                CL.add(out, key, (c / self.h) * a)
        return out


def residual_R1(F, O):
    Q0O, Q1O = F.Q(0, O), F.Q(1, O)
    dQ0O, dQ1O = F.dQ(0, O), F.dQ(1, O)
    return CL.stream(lambda acc: F.Q(0, dQ1O, sink=acc),
                     lambda acc: [CL.add_sorted(acc, k, a) for k, a in F.dQ(1, Q0O).items()],
                     lambda acc: F.Q(1, dQ0O, sink=acc),
                     lambda acc: [CL.add_sorted(acc, k, a) for k, a in F.dQ(0, Q1O).items()])


def residual_R2(F, O, drop_middle=False):
    """drop_middle=True omits Q_1 dQ_1 + dQ_1 Q_1 (negative control: every term of R_2 is needed)"""
    Q0O, Q1O, Q2O = F.Q(0, O), F.Q(1, O), F.Q(2, O)
    dQ0O, dQ1O, dQ2O = F.dQ(0, O), F.dQ(1, O), F.dQ(2, O)
    terms = [lambda acc: F.Q(0, dQ2O, sink=acc),
             lambda acc: [CL.add_sorted(acc, k, a) for k, a in F.dQ(2, Q0O).items()],
             lambda acc: F.Q(2, dQ0O, sink=acc),
             lambda acc: [CL.add_sorted(acc, k, a) for k, a in F.dQ(0, Q2O).items()]]
    if not drop_middle:
        terms += [lambda acc: F.Q(1, dQ1O, sink=acc),
                  lambda acc: [CL.add_sorted(acc, k, a) for k, a in F.dQ(1, Q1O).items()]]
    return CL.stream(*terms)


def random_invariant(th, rng):
    basis = TH.invariant_cubics(th["t"])
    return sum((rng.normal() + 1j * rng.normal()) * B for B in basis)


def random_symmetric(d, rng):
    W = rng.normal(size=(d, d, d)) + 1j * rng.normal(size=(d, d, d))
    return sum(np.transpose(W, p) for p in itertools.permutations(range(3))) / 6


def run(name, words2, words3, maxd2, maxd3, seed, control=False, r2_words=None, drop_middle=False):
    rng = np.random.default_rng(seed)
    th = TH.make_theory(name, seed=seed)
    W1 = random_symmetric(th["t"].shape[1], rng) if control else random_invariant(th, rng)
    inv_err = TH.wbar_residual(th["t"], W1)
    F = Family(th, W1)
    res = {"theory": name, "Wbar1_gauge_invariance_residual": inv_err, "control_noninvariant": control,
           "R1_max_rel": 0.0, "R1_scale_max": 0.0, "R1_words": 0, "R2_max_rel": 0.0, "R2_scale_max": 0.0, "R2_words": 0}
    for types, maxd in [(w, m) for w in words2 for m in maxd2] + [(w, m) for w in words3 for m in maxd3]:
        O = CL.random_word(rng, th, types, maxd)
        r, sc = residual_R1(F, O)
        res["R1_max_rel"] = max(res["R1_max_rel"], r / sc if sc > 1e-10 else r)
        res["R1_scale_max"] = max(res["R1_scale_max"], sc)
        res["R1_words"] += 1
    for types, maxd in (r2_words or []):
        O = CL.random_word(rng, th, types, maxd)
        r, sc = residual_R2(F, O, drop_middle)
        res["R2_max_rel"] = max(res["R2_max_rel"], r / sc if sc > 1e-10 else r)
        res["R2_scale_max"] = max(res["R2_scale_max"], sc)
        res["R2_words"] += 1
    return res


def main():
    t0 = time.time()
    path = os.path.join(HERE, "out", "binary_integrated.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    TW = CH.TW
    pairs = list(itertools.product(TW, repeat=2))
    triples = list(itertools.product(TW, repeat=3))
    rng = np.random.default_rng(4)
    quads = list(itertools.product(TW, repeat=4))
    quad_sample = [quads[i] for i in rng.choice(len(quads), 30, replace=False)]
    r2_sample = [(t, 1) for t in triples] + [(t, 0) for t in triples] + [(q, 0) for q in quad_sample]
    out = {"identity": "[s-hat, delta_J s-hat] = 0 for J = int Wbar_1 (gauge invariant), orders hbar and hbar^2",
           "convention": CH.CONVENTION}
    jobs = [("su2_2+2+3", dict(seed=31, r2_words=r2_sample)),
            ("su2+u1_2(+1)+2(-1)+1(0)", dict(seed=32, r2_words=[(t, 0) for t in triples])),
            ("u1_q(1,-1,0)", dict(seed=33, r2_words=[(t, 0) for t in triples]))]
    for nm, kw in jobs:
        out[nm] = run(nm, pairs, triples + quad_sample, (0, 1), (0, 1), **kw)
        print(nm, {k: v for k, v in out[nm].items() if k != "theory"}, f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(path, "w"), indent=1, default=str)
    out["control_noninvariant_su2_2+2+3"] = run("su2_2+2+3", pairs, triples[:16], (0,), (0,), seed=34, control=True)
    print("control", out["control_noninvariant_su2_2+2+3"], flush=True)
    out["control_R2_without_Q1dQ1_terms_su2_2+2+3"] = run("su2_2+2+3", [], [], (0,), (0,), seed=31,
                                                          r2_words=[(t, 0) for t in triples], drop_middle=True)
    print("control R2 incomplete", out["control_R2_without_Q1dQ1_terms_su2_2+2+3"], flush=True)
    out["seconds"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
