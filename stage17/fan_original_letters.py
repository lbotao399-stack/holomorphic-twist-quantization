"""Stage 17: the fan graph of the original theory with the gaugino FIELD and the holomorphic GAUGE FIELD as
operator letters, at numerical (off-cone) momenta, pointwise in the loop momenta.

Letters: c, b, g, be (closed representatives) and the coordinates lb1, lb2 (lambda-bar_{dot a}),
A1 = -(V_3 + i V_4), A2 = -(V_1 - i V_2) (the connection of D_1, D_2).
For each word and each position c of the heat kernel:
    W_c[G_split] (every field of the original theory on every line) = W_c[GH] (cohomology components only),
and W_c = 0 whenever the word contains a gauge-field letter.
Because the identity holds at general loop momenta, it holds with any polynomial in the momenta of the
letters inserted, i.e. with any number of derivatives on the letters.
Usage: python3 fan_original_letters.py <n> [part K]      (words with index = part mod K)
"""
import sys, os, json, time, itertools
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

EXTRA = {"lb1": ("vector", {6: gq(1)}), "lb2": ("vector", {7: gq(1)}),
         "A1": ("vector", {2: gq(-1), 3: II * gq(-1)}), "A2": ("vector", {0: gq(-1), 1: II})}
ALL = list(LETTERS_) + list(EXTRA)


class FanLetters(FanOriginal):
    def letter(self, L, m):
        if L in EXTRA:
            model, comb = EXTRA[L]
            base, idxs = self.md.idx[m] * NP, MODEL_IDX[model]
            return {(base + idxs[i],): cf for i, cf in comb.items()}
        return super().letter(L, m)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    part, K = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
    words = [w for w in itertools.product(ALL, repeat=n + 1) if set(w) & set(EXTRA)]
    if n >= 2:
        words = [w for w in words if sum(1 for L in w if L in EXTRA) == 1]
    words = [w for i, w in enumerate(words) if i % K == part]
    t0 = time.time()
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    fan = FanLetters(n, MOM[:n + 1], MOM[n + 1], cp, ds)
    rows, all_same, zeroA, nzg = {}, True, True, 0
    for word in words:
        O = fan.operator(word)
        same, nz = True, False
        for marked in fan.edges:
            Ws = fan.amplitude(O, marked, "Gsplit")
            Wh = fan.amplitude(O, marked, "GH")
            same = same and set(Ws) == set(Wh) and all(Ws[m] == Wh[m] for m in Ws)
            nz = nz or bool(Ws) or bool(Wh)
        hasA = bool(set(word) & {"A1", "A2"})
        all_same, zeroA = all_same and same, zeroA and (not hasA or not nz)
        nzg += 1 if (nz and not hasA) else 0
        rows[" ".join(word)] = {"split = cohomology-only for all positions": same, "non-zero": nz}
        print(" ".join(word), "| split = cohomology-only:", same, "| non-zero:", nz, f"[{time.time() - t0:.0f}s]", flush=True)
    log = {f"n = {n}, part {part}/{K}: number of words": len(words),
           f"n = {n}: W_c[G_split] = W_c[GH] for every word and position": all_same,
           f"n = {n}: every word with a gauge-field letter gives zero for every position": zeroA,
           f"n = {n}: words with a gaugino field and a non-zero numerator": nzg, "words": rows}
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, f"fan_original_letters_n{n}_part{part}.json"), "w"), indent=1, default=str)
