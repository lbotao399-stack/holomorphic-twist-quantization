"""Reinsert the connection and the pair term determined by the ordered product rule."""

import json
from two_site import A, G, BS, O, I, R, HERE, element, combine, trees


def check(b):
    vf = json.loads((HERE / f"vf{b}.json").read_bytes())
    for k in ("L", "c", "cV"):
        assert vf[k] == {"E": {}, "D0": {}}
    assert not vf["LV"]["D0"] and len(vf["LV"]["E"]) == 7
    _, one, two = A.load_total(vf["LV"]["E"])
    assert len(one) == 1 and len(two) == 2
    bare = combine((I / 2, trees.reduce_colours(two)))
    V, spinor, d, f = O.Vp, BS.lb, O.d, BS.f

    def dd(a):
        return d(V(a), "+", b)

    def dl(a):
        return d(spinor(a), "+", b)

    # Same P and Z as in the curvature test, now with exposed indices A and B.
    P = G.two_letter(G.Vletter, G.Lletter, G.P_lorentz(), "FF_ue_Xd")
    deriv_P = element(lambda _: G.d_pair(P, b)("A", "B"), 2)
    alpha = element(BS.epair(dd, spinor, BS.c4), 2)
    beta = element(BS.epair(V, dl, BS.c4), 2)
    curl = element(O.pair(f(), spinor(b), BS.c4), 2)
    assert deriv_P == combine((1, alpha), (1, beta))
    z = combine((R(1, 12), alpha), (R(1, 6), beta), (R(1, 2), curl))
    dc = combine((R(1, 4), deriv_P), (-1, z))

    # Fields of the *same* colour in the two tensors retain their order.
    c5 = element(O.pair(f(), spinor(b), BS.c5), 2)
    equation = element(O.pair(V(b), BS.E(), BS.c4), 2)
    counts = [0] * 4
    for name, row in vf["LV"]["E"].items():
        _, spectator, active = A.load_total({name: row})
        if spectator:
            assert not active and "Ef_nl,gg_hat" in name
            (key,) = spectator
            assert key == ((("B", "x0", "x1"), ("C", "x0", "x1")), (("A", "D"),))
            from two_site import lb, p, V as fields

            target = fields[1][b] * (p[0][0] * lb[1] - p[0][1] * lb[0])
            assert (spectator[key] - target).expand() == 0
            counts[0] += 1
            continue
        if "gg_bar,gg_bar" in name:
            want = combine((-R(1, 4), c5))
            counts[1] += 1
        elif "3g_bbb" in name:
            want = combine(
                (-R(1, 24), alpha),
                (-R(1, 24), beta),
                (-R(5, 24), curl),
                (-R(1, 24), equation),
            )
            counts[2] += 1
        else:
            assert "3g_bhb" in name and "gg_hat" in name
            want = combine((-R(1, 24), alpha), (-R(1, 24), curl), (-R(1, 12), equation))
            counts[3] += 1
        assert want == combine((I / 2, trees.reduce_colours(active)))
    assert counts == [1, 2, 2, 2]
    residual = combine((1, bare), (1, dc))
    expected = combine((-1, curl), (-R(1, 2), c5), (-R(1, 4), equation))
    assert residual == expected, combine((1, residual), (-1, expected))

    # The coefficient of lambda-bar in s0 V is -2. Include the E term off shell.
    pair_lb = combine((R(1, 2), curl), (R(1, 4), c5), (R(1, 8), equation))
    assert not combine((1, bare), (1, dc), (2, pair_lb))
    assert bare and dc and pair_lb
    print(b, "7 graphs, V f pair cancelled at g^2, including the E term.")


if __name__ == "__main__":
    check(0)
    check(1)
