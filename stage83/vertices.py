"""Compare all projected vertex entries directly to Stage 23."""

from collections import defaultdict

import sympy as s
import matter
import manuscript_cubic as src


def check():
    md = src.Modes()
    md.active = ["-k1", "k2", "p1"]
    action = src.vertices(md, md.active)["gauge_matter"]
    assert [md.idx[m] for m in md.active] == [3, 1, 2]
    vector, matter_slots = [idx for _, idx in src.BLOCKS]
    # Colour component tr(E12 [E20,E01])=+1 for gamma and
    # tr(E01 [E20,E12])=-1 for an outgoing Psi.
    q, p = src.BASE[:4], src.BASE[4:8]
    chiral = matter.tables()["chiral"][0][0]
    projected = chiral["Pi"].T
    assert projected[:, 4] == s.eye(16)[:, 4]
    psi = projected[:, 1]
    assert psi[1] == s.Rational(1, 3) and psi[15] == -s.I * s.sqrt(2) / 3
    assert len(psi.todok()) == 2
    for tag, col, proj, template in [
        ("gamma", 1, projected[:, 4], matter.gamma_vertex(p, q)),
        ("Psi", -1, psi, matter.psi_vertex()),
    ]:
        got = defaultdict(int)
        for (i, j, r), n in action.items():
            i, j, r = (x % 40 for x in (i, j, r))
            if i not in vector or r not in matter_slots or j not in matter_slots:
                continue
            # Sorted slots vector, output, matter -> matter, vector, output
            c = col * proj[matter_slots.index(j)] * (-1) ** src.PARITY[r]
            if c:
                got[matter_slots.index(r), vector.index(i)] += c * n.sym().subs(
                    src.BASE[8], 1
                )
        expected = {(m, v): z for m, v, z in template if z}
        assert all(
            s.expand(got.get(k, 0) - expected.get(k, 0)) == 0
            for k in set(expected) | set(got)
        )
        print(
            tag,
            len(expected),
            "nonzero polarized gauge vertices, full action residual zero",
        )

    # Reflection of the time component q0 and V0 relative to Paper III.
    ones = s.eye(2)
    sig = [s.I * ones, *src.SIG[1:]]
    barsig = [s.I * ones, *src.SIGB[1:]]
    assert all(sig[i] == src.SIG[i] * (-1 if i == 0 else 1) for i in range(4))
    assert all(barsig[i] == src.SIGB[i] * (-1 if i == 0 else 1) for i in range(4))
    for a in range(2):
        for b in range(2):
            for i in range(2):
                for j in range(2):
                    assert (
                        sum(mat[a, i] * mat[b, j] for mat in sig)
                        == -2 * src.EPS[a, b] * src.EPS[i, j]
                    )
    print(
        "both sigma tables and all soldering products agree after time component conversion"
    )


if __name__ == "__main__":
    check()
