"""Order g^3 restoration in the open colour network algebra."""

from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import sys
import sympy as sp
from interactions import graphs
from cycle import coeffs
from colour57 import open_words, invariant, add
from ward import GAMMA, LEFT, counterterms, network


def tensor_rows(raw, power, legs):
    out = defaultdict(dict)
    for (tag, c, axes, mom), z in coeffs(raw, power).items():
        if legs == 2:
            assert len(mom) == 2 and axes[0] == 0
            ext, mu = mom
            j = axes[1]
        else:
            assert not mom and axes[0] == 0
            ext = None
            j, mu = axes[1:]
        out[tag, c, ext][j, mu] = z
    reduced = {}
    for key, d in out.items():
        w = d[3, 0]
        assert all(
            d.get((j, mu), 0) == w * GAMMA[mu][LEFT, j]
            for j, mu in product(range(4), repeat=2)
        )
        reduced[key] = w / sp.I if legs == 2 else w
    return reduced


def combine(data, leg):
    bypower = defaultdict(lambda: defaultdict(int))
    for ((root, labels, h, spectator), c, ext), z in data.items():
        if ext == leg:
            bypower[h][c] += z
    assert all(not any(d.values()) for h, d in bypower.items() if h)
    return {k: v for k, v in bypower[0].items() if v}


def pack(data):
    records = []
    for ((root, names, h, s), net, ext), w in sorted(data.items(), key=str):
        records.append(
            dict(
                root=root,
                vertices=names,
                hat_gluon_power=h,
                external_scalar_at_source=s,
                network=net[0],
                deltas=net[1],
                derivative_leg=ext,
                coefficient=str(w),
            )
        )
    return records


def emit(tag, row):
    print(
        tag,
        dict(sorted((k, str(v)) for k, v in row.items())),
        "relative",
        invariant(row),
    )


def main(dest=None):
    controls = counterterms()
    result = {}
    for legs in (2, 3):
        stats = Counter()
        fs = ("SbP", "L") if legs == 2 else ("SbP", "L", "V")
        raw = graphs(legs, fs, "OE", stats, linear=legs == 2)
        print("order", legs, dict(sorted(stats.items())))
        poles = tensor_rows(raw, 0, legs)
        fin = tensor_rows(raw, 1, legs)
        result[str(legs)] = dict(pole=pack(poles), finite=pack(fin))
        for leg in [0, 1] if legs == 2 else [None]:
            assert open_words(combine(poles, leg)) == {}
        if legs == 2:
            d0, d1 = [open_words(combine(fin, j)) for j in (0, 1)]
            emit("phibar derivative", d0)
            emit("lambdabar derivative", d1)
            assert d0 == {"BD": 2, "DB": -1}
            assert d1 == {"BD": sp.S.Half, "DB": -sp.S.Half, "C_BD": -1}
            continue
        # Raw channels with one external ghost, all momenta kept independently.
        gc = Counter()
        ghost = graphs(3, ("SbP", "c", "V"), "OE", gc, linear=True)
        assert not coeffs(ghost, 0) and not coeffs(ghost, 1)
        print("ghost", dict(sorted(gc.items())), "pole and finite zero")
        rings = combine(fin, None)
        print("finite sequences", len(set(tag for tag, c, ext in fin)))
        # Independently re-enumerate every unvaried action triangle at the J source.
        js = Counter()
        current = graphs(3, fs, "J", js)
        pieces = combine(tensor_rows(current, 1, 3), None)
        transposed = network("B", "D", "E", trace=False, transpose=True)
        traced = network("B", "D", "E", trace=True, transpose=True)
        assert pieces == {transposed: -1, traced: -1}
        assert rings[transposed] == 1 and not rings.get(traced, 0)
        assert controls["bulk"][traced] == 1 and not controls["bulk"].get(transposed, 0)
        assert controls["source"][traced] == controls["source"][transposed] == 1
        print("transposes (open, trace): rings (1,0) bulk (0,1) varied source (-1,-1)")
        restored = add((1, rings), (1, controls["bulk"]), (-1, controls["source"]))
        words = open_words(restored)
        emit("three fields", words)
        for key in ("bulk", "source"):
            result[key] = [
                dict(network=k[0], deltas=k[1], coefficient=str(v))
                for k, v in sorted(controls[key].items())
            ]
        assert invariant(words) == -invariant(d0) + invariant(d1)
        assert invariant(words) / (-invariant(d0)) == sp.Rational(5, 4)
        print(
            "completion",
            -invariant(d0),
            invariant(d1),
            invariant(words),
            "ratio",
            sp.Rational(5, 4),
        )
    artifact = json.dumps(result, sort_keys=True, indent=1) + "\n"
    if dest:
        Path(dest).write_text(artifact)
    else:
        assert Path(__file__).with_name("graphs.json").read_text() == artifact


if __name__ == "__main__":
    main(*sys.argv[1:])
