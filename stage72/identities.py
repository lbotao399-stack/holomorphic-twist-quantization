"""All Lorentz and colour reductions of the zero-rank directions."""

from two_site import BS, G, O, element, combine, divide_e, evaluate


def check(b):
    cov = dict(BS.cov_exact(b))
    left = element(cov["Qex[F_Axu F_uBy] [lb_b, f] f"], 3)
    right = element(cov["Qex[F_Axu F_uBy] f [lb_b, f]"], 3)

    def tri(perm):
        return element(O.triple(BS.lb(b), BS.f(), BS.f(), BS.chain_col(perm)), 3)

    s1, s2, s3 = [tri(perm) for perm in ("xyz", "yxz", "yzx")]
    assert left == combine((1, s3), (-1, s1))
    assert right == combine((1, s2), (-1, s3))
    terms = G.Zlb_lorentz(b)["Z_lb[d on V, b on L]"]
    z = G.two_letter(G.Vletter, G.Lletter, terms, "FF_ud_Xe")
    for word, factor in (("A", -2), ("B", 2)):
        assert element(G.pairs_Z(word, z), 3) == combine((factor, s3))

    for perm in BS.PERMS:
        t = {
            j: element(BS.tri_sum(fn, BS.chain_col(perm)), 3)
            for j, (_, fn) in enumerate(BS.wch_lorentz(b), start=1)
        }
        assert t[2] == combine((1, t[1]), (1, t[3]))
        assert t[4] == combine((1, t[6]), (1, t[5]))
        assert t[9] == combine((1, t[7]), (1, t[8]))
        assert t[3] == (s1, s2, s3)[perm.index("y")]
        divide_e(t[5], 1)
        assert not evaluate(t[3], b) and not evaluate(t[5], b)
    print(
        b,
        "Jacobi, both pair signs, 18 Schouten identities, all six L3 and L5 columns verified.",
    )


if __name__ == "__main__":
    check(0)
    check(1)
