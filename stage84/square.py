"""Two-parameter heat homotopy in both full component blocks."""

import sympy as s
from gauge import exact, q2, rev, r, square, t, zero


def check():
    for name in ("chiral", "vector"):
        data, M, K, gauge, B0, B1 = square(name)
        E, J = gauge.diff(t), gauge.diff(r)
        signs = s.diag(*[(-1) ** j for j in data["par"]])
        n = M.cols

        def sym(a):
            b = rev(a).T
            half = (b + signs * b + b * signs - signs * b * signs) / 2
            return exact((a + half) / 2)

        def pairing(a):
            v = exact(a.T * K)
            zero(v - sym(v))
            return v

        def comm(a, par):
            return exact(-((-1) ** par) * (M.T * a + signs * a * rev(M)))

        zero(M * gauge + gauge * M - q2 * s.eye(n))
        zero(gauge * J + J * gauge)
        zero(gauge * E + E * gauge)
        # dr dt orientation. The two increments E=d_t G and J=d_r G
        # are odd, so (dG)^2 has component E*J-J*E.
        cross = exact((E * J - J * E) / 2)
        heat = [K, pairing(E), pairing(J), pairing(cross)]
        wick = [
            -pairing(gauge),
            pairing(gauge * E),
            pairing(gauge * J),
            -pairing(gauge * cross),
        ]
        for i, degree in enumerate((0, 1, 1, 2)):
            zero(comm(heat[i], 1 - degree % 2))
            zero((-1) ** degree * comm(wick[i], degree % 2) - q2 * heat[i])
        zero(heat[1].diff(r) - heat[2].diff(t))
        zero(wick[0].diff(t) + heat[1])
        zero(wick[0].diff(r) + heat[2])
        zero(wick[1].diff(r) - wick[2].diff(t) + 2 * heat[3])
        zero(wick[1].subs(r, 0) - B0)
        zero(wick[2].subs(t, 1) - B1)
        # Rotation insertion with two incident propagators. Each line
        # matrix before applying K has a left factor G.
        for block in [gauge, gauge * E, gauge * J, gauge * cross]:
            zero(block * gauge)
        sizes = [len(x.todok()) for x in (heat[3], wick[3])]
        assert sizes == ([32, 4] if name == "vector" else [0, 0])

        print(name, "degree-two heat and propagator entries:", *sizes)
        print("  heat closure / both time powers / both physical edges: zero")


if __name__ == "__main__":
    check()
