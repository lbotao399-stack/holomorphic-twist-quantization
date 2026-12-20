from chiral import calculate, V, ALL_CHANNELS
from compare import INPUTS, one_site
from itertools import product
from endpoints import differences, densities, evaluate
import sympy as sp
from collections import Counter, defaultdict
from compare_schemes import collapse, crosscheck
from pathlib import Path
import json
import sys


def simple(ds):
    return {k: sp.expand(v) for k, v in ds.items() if sp.expand(v)}


def color(pre):
    ans = defaultdict(lambda: defaultdict(int))
    for code, row in pre.items():
        for (ck, sig), e in row.items():
            if not e:
                continue
            for factor, fs in V.GC.from_engine_key(ck):
                t = V.GC.canon(fs)
                if t is None:
                    continue
                for net, mul in V.GC.reduce(*t).items():
                    ans[code][net, sig] += factor * mul * e
    return {c: simple(d) for c, d in ans.items() if simple(d)}


def contributions(x, y, acc):
    out = {}
    for label, h, variation in sorted({k[1] for k in acc if k[5] == 1}):
        assert not variation and h in (0, 1)
        pre = evaluate(acc, parts=[(label, h, variation)])
        for code, d in sorted(pre.items()):
            if not any(d.values()):
                continue
            for (_, sig), p in d.items():
                assert not p or not V.DP.exponent(sig).has(V.DP.s_)
            dr = simple(
                V.NC.dr_densities(
                    "gen", x, y, [code], prefactors=lambda c: (V.CR.parse_channel(c), d)
                )
            )
            if dr:
                out[h, label, code] = dr
    return out


def pack(d, hk):
    out = []
    for k in sorted(set(hk).union(*d.values()), key=str):
        (factors, deltas), letters, cell = k
        entry = {
            "network": factors,
            "deltas": deltas,
            "cell": cell,
            "output": [
                str(s)
                for s, n in zip(V.NT.LETTERS, letters, strict=True)
                for _ in range(n)
            ],
            "HK": str(hk.get(k, 0)),
        }
        for h in (0, 1):
            entry[str(h)] = {
                lab + " " + code: str(pol[k])
                for (j, lab, code), pol in d.items()
                if j == h and k in pol
            }
        out.append(entry)
    return out


def run(x, y, totals):
    acc, stats = calculate(x, y)
    assert not stats["extra mixing poles"]
    assert all(not k[1][2] and k[1][1] in (0, 1) for k in acc)
    hkc = sorted(
        {".".join("L" if f == "c" else f for f in s.split(".")) for s in ALL_CHANNELS}
    )
    hk = simple(V.NC.hk_densities(x, y, hkc, ["P"]))
    d = contributions(x, y, acc)
    rows = pack(d, hk)
    corners = []
    for h in (0, 1):
        a = {k: v for k, v in acc.items() if k[1][1] == h}
        pole = evaluate(a, npow=0)
        stats["poles before relations"] += sum(
            f != 0 for r in pole.values() for f in r.values()
        )
        assert not color(pole)
        t = color(evaluate(a))
        stats["spectators"] += one_site(t, t)["one_site_graph_terms"]
        total = collapse(z for (j, label, code), z in d.items() if h == j)
        assert total == simple(densities(x, y, ALL_CHANNELS, a))
        corners.append(crosscheck(total, hk if h == 0 else {}))
        if h:
            assert bool(total) == ({x, y} == {"f", "Psi:P"})
            if total:
                db = collapse(
                    z
                    for (j, label, code), z in d.items()
                    if j == 1 and label.startswith("DB")
                )
                assert differences(db, {})[1]
    stats["pairs"] = 1
    stats["cases"] = len(ALL_CHANNELS)
    stats["nonzero inputs"] = int(bool(hk))
    (
        stats["constant difference exponentials"],
        stats["linear difference exponentials"],
    ) = corners
    stats["cells"] = len(rows)
    for k, n in stats.items():
        if k.endswith("_max"):
            totals[k] = max(totals[k], n)
        else:
            totals[k] += n
    print(
        x,
        y,
        "wick",
        stats["wick"],
        "HK",
        len(hk),
        "sources",
        len(rows),
        "corners",
        *corners,
        flush=True,
    )
    return rows


def main(dest=None):
    totals = Counter()
    data = {x + " " + y: run(x, y, totals) for x, y in product(INPUTS, repeat=2)}
    print(dict(sorted(totals.items())))
    artifact = json.dumps(data, indent=1, sort_keys=True) + "\n"
    if dest:
        Path(dest).write_text(artifact)
    else:
        assert Path(__file__).with_name("cells.json").read_text() == artifact


if __name__ == "__main__":
    main(*sys.argv[1:])
