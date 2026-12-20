"""Compare full physical variations for two different d-dimensional actions."""

from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import sys
import sympy as sp
from majorana import calculate
from colour import normal, reduce
from compare import ALL_CHANNELS, INPUTS, NC, NT, CR, DP, sweep, evaluate, one_site
from endpoints import differences, zero_jet


def raw(ck):
    entries, ds = ck
    assert all(v[0] in ("Y", "Yb", "r") or len(v) == 3 for v in entries)
    return tuple((v if v[0] in ("Y", "Yb", "r") else ("F",) + v) for v in entries), ds


def straighten(pre):
    out = defaultdict(lambda: defaultdict(int))
    for code, row in pre.items():
        for (ck, sig), expr in row.items():
            if expr:
                for t, k in normal(raw(ck)).items():
                    out[code][t, sig] += expr * k
    return {
        k: {a: sp.expand(v) for a, v in d.items() if sp.expand(v)}
        for k, d in out.items()
    }


def collapse(groups):
    d = defaultdict(int)
    for values in groups:
        for k, v in values.items():
            d[k] += v
    return {k: sp.expand(p) for k, p in d.items() if sp.expand(p)}


def channels(x, y, acc):
    """Keep the external species and the Ward source separate."""
    out = {}
    for part in sorted({k[1] for k in acc if k[5] == 1}):
        pre = evaluate(acc, parts=[part])
        for code in sorted(pre):
            if not any(pre[code].values()):
                continue
            for (_, sig), P in pre[code].items():
                if P:
                    assert not DP.exponent(sig).has(DP.s_)
            d = NC.dr_densities(
                "gen", x, y, [code], prefactors=lambda c: (CR.parse_channel(c), pre[c])
            )
            values = reduce(d)
            if values:
                out[part + " " + code] = values
    return out


def crosscheck(d, hk):
    n, bad = differences(d, hk)
    assert not bad, bad
    assert zero_jet(d) == zero_jet(hk)
    if n:
        dr = NC.canonical(d)
        ref = NC.canonical(hk)
        for k in dr.keys() | ref.keys():
            for reg in dr[k].keys() | ref[k].keys():
                assert sp.cancel(dr[k][reg] - ref[k][reg]) == 0, (k, reg)
    return n


def run(x, y, majorana):
    if majorana:
        acc, stats = calculate(x, y)
    else:
        stats = Counter()
        acc = sweep(x, y, ALL_CHANNELS, stats)
    assert not stats["extra mixing poles"]
    pole = evaluate(acc, npow=0)
    stats["uncancelled before orthogonal relations"] = sum(
        f != 0 for d in pole.values() for f in d.values()
    )
    if not majorana:
        assert not stats["uncancelled before orthogonal relations"]
    rp = straighten(pole)
    assert not any(rp.values()), rp
    obs = straighten(evaluate(acc))
    stats["spectators"] = one_site(obs, obs)["one_site_graph_terms"]
    parts = channels(x, y, acc)
    return parts, collapse(parts.values()), stats


def row(k, maj, ster, hk):
    (factors, deltas), letters, cell = k
    return dict(
        network=factors,
        deltas=deltas,
        output=[
            str(letter)
            for letter, n in zip(NT.LETTERS, letters, strict=True)
            for _ in range(n)
        ],
        cell=cell,
        Majorana={p: str(d[k]) for p, d in maj.items() if k in d},
        sterile={p: str(d[k]) for p, d in ster.items() if k in d},
        HK=str(hk.get(k, 0)),
    )


def main(dest=None):
    records = {}
    totals = {k: Counter() for k in ("Majorana", "sterile")}
    counts = Counter()
    physical = sorted(
        {".".join("L" if f == "c" else f for f in s.split(".")) for s in ALL_CHANNELS}
    )
    for x, y in product(INPUTS, repeat=2):
        name = x + " " + y
        major, m, sm = run(x, y, True)
        sterile, s, ss = run(x, y, False)
        hk = reduce(NC.hk_densities(x, y, physical, ["P"]))
        nms, nmh, nsh = crosscheck(m, s), crosscheck(m, hk), crosscheck(s, hk)
        if {x, y} == {"phib:P", "Psi:P"}:
            assert set(major) == {"DS L.L"} and set(sterile) == {"DB L.c", "DB c.L"}
            assert zero_jet(m) and differences({}, hk)[1]
        if {x, y} == {"c", "f"}:
            for d in (major, sterile):
                assert {part.split()[0] for part in d} == {"E", "E_mix"}
                for p in ("E", "E_mix"):
                    ptotal = collapse(v for key, v in d.items() if key.split()[0] == p)
                    assert zero_jet(ptotal) == {
                        k: sp.expand(u / 2) for k, u in zero_jet(hk).items()
                    }
                    assert differences(ptotal, hk)[1]
        keys = set(hk).union(*major.values(), *sterile.values())
        records[name] = [row(k, major, sterile, hk) for k in sorted(keys, key=str)]
        counts.update(
            dict(
                pairs=1,
                channel_cases=len(ALL_CHANNELS),
                nonzero=int(bool(hk)),
                retained=len(keys),
                majorana=len(m),
                sterile=len(s),
                hk=len(hk),
                different_before_integration=int(m != s),
                MS=nms,
                MH=nmh,
                SH=nsh,
            )
        )
        for tag, stats in [("Majorana", sm), ("sterile", ss)]:
            for k, v in stats.items():
                if k.endswith("_max"):
                    totals[tag][k] = max(v, totals[tag][k])
                else:
                    totals[tag][k] += v
        print(
            name,
            "contractions",
            sm["wick"],
            ss["wick"],
            "pole before",
            sm["uncancelled before orthogonal relations"],
            "cells",
            len(m),
            len(s),
            len(hk),
            "corners",
            nms,
            nmh,
            nsh,
            flush=True,
        )
    for tag, t in totals.items():
        print(tag, dict(sorted(t.items())))
    print(dict(sorted(counts.items())))
    data = json.dumps(records, indent=1, sort_keys=True) + "\n"
    if dest:
        Path(dest).write_text(data)
    else:
        assert Path(__file__).with_name("schemes.json").read_text() == data


if __name__ == "__main__":
    main(*sys.argv[1:])
