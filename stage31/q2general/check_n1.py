#!/usr/bin/env python3
"""Stage 31 / q2general, Step 1: fix the one-loop pairing M by eq:all-16-general, as tensors.

For every test theory (theories.TEST_THEORIES; random gauge-invariant cubic Wbar) and every ordered pair (X, Y) of
physical letters, the n = 1 chain B_1 = S_X M S_Y (chain.py), read in physical letters, must equal the article's kernel
eq:all-16-general entry by entry: same outputs (E at x_1, E' at x_2), same tensors.  B_1 is linear in the four pairing
constants m_UV; they are solved by least squares over everything and the residual is reported.
Then the exact rational values are inserted and the comparison is repeated per pair (max abs deviation).
Writes check_n1.json
"""
import itertools, json
import numpy as np
import theories as TH
import chain as CH

KEYS = [("c", "b"), ("b", "c"), ("g", "be"), ("be", "g")]


def unit_M(k):
    return {kk: (1.0 if kk == k else 0.0) for kk in KEYS}


def projection(th, seed):
    """Draw in the sorted-triple coordinates used by theories.invariant_cubics.

    The right singular vectors of a repeated singular value are not unique.
    The projector on their span is. Check the projector after a unitary change.
    """
    B = th["basis"]
    if not B:
        return th["W"]
    indices = tuple(zip(*itertools.combinations_with_replacement(range(B[0].shape[0]), 3)))
    rng = np.random.default_rng(seed)
    x = rng.standard_normal(len(indices[0])) + 1j*rng.standard_normal(len(indices[0]))

    def project(basis):
        rows = np.stack([w[indices] for w in basis])
        assert np.max(np.abs(np.einsum("ij,kj->ik",rows.conj(),rows)-np.eye(len(B)))) < 1e-11
        return np.einsum("i,ijkl->jkl",np.einsum("ij,j->i",rows.conj(),x),basis)

    W = project(B)
    rot = list(reversed(B))
    rot[0] = 1j*rot[0]
    if len(B) > 1:
        u,v = rot[:2]
        rot[:2] = [(u+v)/np.sqrt(2), (u-v)/np.sqrt(2)]
    assert np.max(np.abs(project(rot)-W)) < 1e-11
    assert TH.wbar_residual(th["t"],W) < 1e-11
    return W


def directions(th, g):
    # Entries are affine in W. Test the intercept and every invariant
    # direction, and retain the original SVD-seeded trial as a control.
    count = 0
    for W in [np.zeros_like(th["W"]), *th["basis"], th["W"]]:
        assert TH.wbar_residual(th["t"],W) < 1e-11
        T = dict(th, W=W)
        S, ref = CH.build_S(T,g), CH.all16_general(T,g)
        for word in itertools.product(CH.PH,repeat=2):
            got = CH.chain_physical(word,S,CH.M_EXACT)
            for o in set(got) | set(ref[word]):
                assert np.max(np.abs(got.get(o,0)-ref[word].get(o,0))) < 1e-11, (word,o)
            count += 1
    return count


def main():
    g = 0.83
    rows, rhs = [], []
    thy = {nm: TH.make_theory(nm, seed=11, keep_basis=True) for nm in TH.TEST_THEORIES}
    checked = sum(directions(th,g) for th in thy.values())
    print("intercept, invariant basis and legacy pairs:", checked)
    for th in thy.values():
        th["W"] = projection(th,11)
    for nm, th in thy.items():
        S = CH.build_S(th, g)
        ref = CH.all16_general(th, g)
        for X, Y in itertools.product(CH.PH, repeat=2):
            parts = [CH.chain_physical((X, Y), S, unit_M(k)) for k in KEYS]
            outs = set(ref[(X, Y)]) | set().union(*[set(p) for p in parts])
            for o in sorted(outs):
                R = ref[(X, Y)].get(o)
                cols = [p.get(o) for p in parts]
                shape = (R if R is not None else next(c for c in cols if c is not None)).shape
                R = np.zeros(shape) if R is None else R
                cols = [np.zeros(shape) if c is None else c for c in cols]
                rows.append(np.stack([c.reshape(-1) for c in cols], axis=1))
                rhs.append(R.reshape(-1))
    A, b = np.concatenate(rows), np.concatenate(rhs)
    assert np.isfinite(A).all() and np.isfinite(b).all()
    m, res, rk, sv = np.linalg.lstsq(A, b, rcond=None)
    assert rk == len(KEYS) and np.isfinite(m).all()
    print("least-squares pairing constants:", dict(zip(KEYS, np.round(m, 12))), "rank", rk)
    residual = np.einsum('ij,j->i', A, m, optimize=False) - b
    assert np.isfinite(residual).all() and np.abs(residual).max() < 1e-10
    print("max residual:", np.abs(residual).max(), " scale:", np.abs(b).max())
    exact = CH.M_EXACT
    print("deviation from exact guess:", {k: abs(m[i] - exact[k]) for i, k in enumerate(KEYS)})
    report = {"pairing (least squares)": {f"{k[0]}{k[1]}": [m[i].real, m[i].imag] for i, k in enumerate(KEYS)},
              "pairing (exact)": {f"{k[0]}{k[1]}": v for k, v in exact.items()}, "per theory": {}}
    worst = 0.0
    for nm, th in thy.items():
        S = CH.build_S(th, g)
        ref = CH.all16_general(th, g)
        per = {}
        for X, Y in itertools.product(CH.PH, repeat=2):
            got = CH.chain_physical((X, Y), S, exact)
            outs = set(ref[(X, Y)]) | {o for o, v in got.items() if np.abs(v).max() > 1e-13}
            dev = 0.0
            for o in outs:
                R = ref[(X, Y)].get(o, 0)
                G = got.get(o, 0)
                delta = np.abs(np.asarray(G) - np.asarray(R))
                assert np.isfinite(delta).all()
                dev = max(dev, float(delta.max()))
            per[f"{X} {Y}"] = dict(max_dev=dev, outputs=sorted(f"{a} {b}" for a, b in outs),
                                   max_entry=float(max([np.abs(v).max() for v in ref[(X, Y)].values()] + [0])))
            worst = max(worst, dev)
        report["per theory"][nm] = dict(per_pair=per, dims=[th["C"].shape[0], th["t"].shape[1]],
                                        n_inv_cubics=th["n_inv_cubics"])
    report["worst deviation (all theories, all 16 pairs, all outputs)"] = worst
    assert worst < 1e-11
    report["convention"] = CH.CONVENTION
    report["sample"] = "seed 11 projected from sorted triples"
    report["intercept, invariant basis and legacy pairs"] = checked
    print("convention", CH.CONVENTION, "- worst deviation with exact M:", worst)
    # the C111 kernel as printed in the article versus the involution rule applied to the preC111 kernel
    inv = 0.0
    for nm, th in thy.items():
        new_k = CH.all16_general_C111(th, g)
        old_k = CH.involution(CH.all16_general_preC111(th, g))
        for key in set(new_k) | set(old_k):
            for o in set(new_k.get(key, {})) | set(old_k.get(key, {})):
                a = new_k.get(key, {}).get(o, 0)
                b = old_k.get(key, {}).get(o, 0)
                inv = max(inv, float(np.abs(np.asarray(a) - np.asarray(b)).max()))
    report["printed C111 kernel vs involution of the preC111 kernel (max abs dev)"] = inv
    assert inv == 0
    print("printed C111 eq:all-16-general vs involution(preC111):", inv)
    json.dump(report, open("check_n1" + CH.SUFFIX + ".json", "w"), indent=1)


if __name__ == "__main__":
    main()
