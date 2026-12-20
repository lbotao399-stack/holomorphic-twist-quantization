"""Direct mixed-basis test using exact coordinates on sl(3), no fit."""

from itertools import product
import sympy as sp

imag = sp.I
Z = sp.zeros
E = sp.eye


def generators():
    gs = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a = Z(3)
        a[i, j] = 1
        gs.extend([a + a.T, imag * (a.T - a)])
    gs.extend([sp.diag(1, -1, 0), sp.diag(1, 1, -2)])
    return gs


G = generators()
metric = sp.diag(*[sp.trace(x * x) for x in G])
adj = [
    sp.Matrix(8, 8, lambda i, j: sp.trace(G[i] * (x * G[j] - G[j] * x)) / metric[i, i])
    for x in G
]
assert metric == sp.diag(*([2] * 7 + [6]))
assert all(metric * r + r.T * metric == Z(8) for r in adj)
assert all(
    sp.trace(r * s) == 6 * metric[i, j]
    for i, r in enumerate(adj)
    for j, s in enumerate(adj)
)


def mix(h, indices):
    n = h.rows
    u = E(n)
    # Two rational unit vectors make a complex phase rotation.
    for i, j, k in indices:
        v = Z(n, 1)
        v[i] = v[j] = sp.S.Half
        v[k] = 1
        P = v * v.T * h / 2
        assert P * P == P
        u = (E(n) + (imag - 1) * P) * u
    assert (u.H * h * u - h).expand() == Z(n)
    return u


def run(blocks, indices, phase=False):
    h = sp.diag(metric, E(3 * blocks))
    n = h.rows
    u = mix(h, indices)
    if phase:
        u[0, :] = imag * u[0, :]
    ui = h.inv() * u.H * h
    assert (u * ui - E(n)).expand() == Z(n)
    rho = [sp.diag(adj[j], *([g, -g.T][:blocks])) for j, g in enumerate(G)]
    for i, j in product(range(8), repeat=2):
        assert rho[i] * rho[j] - rho[j] * rho[i] == sum(
            (adj[i][k, j] * rho[k] for k in range(8)), Z(n)
        )
    # The embedding and every map below are written in the original frame.
    # Pull the reference transpose back along the same U used on the fields.
    trans = [(ui * h.inv() * (u * r * ui).T * h * u).expand() for r in rho]
    eta = [E(n)[:, j] / metric[j, j] for j in range(8)]

    def both(q):
        path = Z(n, 1)
        trace = Z(n, 1)
        for j, r in enumerate(rho):
            m = r * q
            path += m * eta[j]
            trace += sp.trace(m) * eta[j]
        return path.expand(), trace.expand()

    y = [both(r)[0] for r in rho]
    assert all(y[j] == -6 * E(n)[:, j] for j in range(8))
    failures = 0
    witness = None
    ordinary = Z(n, 1)
    anomaly = False
    for d, e in product(range(8), repeat=2):
        rd, re = rho[d], rho[e]
        z = re * y[d]
        assert z == -rd * y[e]
        ed, trace = both(re * rd)
        de, t = both(rd * re)
        for j in range(8):
            if t[j] + trace[j]:
                anomaly = True
        assert ed == -de == z / 2
        # Directly assemble the seven tensor orders of the finite ring.
        xt, tt = both(trans[e] * rd)
        be_d = ed - z
        bd_e = de - rd * y[e]
        theta = -z / 2
        rings = (
            be_d
            + xt
            + 5 * theta / 2
            - bd_e / 2
            - z / 2
            - (rd * y[e] - be_d) / 2
            + (z - bd_e) / 2
        ).expand()
        bulk = tt + trace
        source = tt + trace + xt + ed
        # Independent placement sum for the actual s_0 O vertex.
        q = (trans[e] + re) * rd
        direct = Z(n, 1)
        for j, r in enumerate(rho):
            for k in range(n):
                direct += (
                    q[:, k].dot(r.row(k).T) * eta[j] + r[:, k] * (q.row(k) * eta[j])[0]
                )
        assert direct.expand() == source.expand()
        expected = -2 * z - z / 2
        old = (rings + bulk - expected).expand()
        if old != ordinary:
            failures += 1
        assert (rings + bulk - source - expected).expand() == ordinary
        if d == e:
            for k in range(8, n):
                if old[k] and witness is None:
                    witness = (d + 1, e + 1, k + 1, old[k])
    assert anomaly == (blocks == 1)
    if not blocks:
        assert not failures
    if indices and blocks:
        assert witness
    coordinates = [tuple(j + 1 for j in triple) for triple in indices]
    print(
        "dimension",
        n,
        "rotations",
        coordinates,
        "phase",
        phase,
        "cubic anomaly",
        anomaly,
        "before",
        failures,
        "after 0 of 64",
    )
    if witness:
        print("equal gauge inputs, external row and residual", witness)
    return failures, witness


if __name__ == "__main__":
    run(0, [], phase=True)
    for k, indices in (
        (0, []),
        (1, []),
        (2, []),
        (1, [(0, 2, 8)]),
        (2, [(0, 2, 8), (1, 4, 12)]),
    ):
        failures, witness = run(k, indices)
        if k == 2 and indices:
            assert (failures, witness) == (60, (1, 1, 12, -imag))
