"""Compare fresh Stages 26-41 results with the archived coefficients."""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import pickle

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TIMING = {"seconds", "time", "sec", "_elapsed_s", "seconds_per_variant"}
INPUT = Path("stage34/gauge_family/table_overrides.json")
VARIANTS = Path("stage60/variants.json")
EXTENSIONS = Path(__file__).with_name("extensions.json")


def files():
    for n in range(26, 42):
        for path in sorted((ROOT / ("stage" + str(n))).rglob("*")):
            if path.is_file() and path.suffix in {
                ".json",
                ".jsonl",
                ".npy",
                ".npz",
                ".pkl",
            }:
                rel = path.relative_to(ROOT)
                if rel != INPUT:
                    yield rel
    yield VARIANTS


def read(p):
    if p.suffix == ".jsonl":
        return [json.loads(line) for line in p.read_text().splitlines()]
    return json.loads(p.read_bytes())


def remove_timings(tree):
    if isinstance(tree, list):
        return [remove_timings(t) for t in tree]
    if not isinstance(tree, dict):
        return tree
    return {k: remove_timings(v) for k, v in tree.items() if k not in TIMING}


def render(tree):
    # The coefficient and the ordered tensor word form ONE record.
    for rec in tree.values():
        for terms in rec.values():
            for colour in terms:
                colour["terms"].sort()
            terms.sort(key=lambda c: c["colour"])


def totals(x):
    """Four exact statements for each raw Yukawa contribution."""
    t = x["totals"]
    rows = [r for k, v in x.items() if k != "totals" for r in v.values()]
    assert set(t) == {
        "configs with y in raw",
        "Q_lin Delta_y = 0",
        "class Delta_y = 0",
        "Q_lin U_y = Delta_y",
    }
    assert all(v == len(rows) for v in t.values())
    for row in rows:
        assert all(row[k] is True for k in t if k != "configs with y in raw")
    return len(rows)


def restricted(x, y, extensions):
    """Require all old keys, extract any new ones with their complete values."""
    for key in sorted(y.keys() - x.keys()):
        extensions[key] = y.pop(key)


def normalize(rel, x, y, extra):
    name = rel.name
    # Three notes record historical wall time and the colour assignment.
    if name in ("k2_test.json", "ch65_polygons.json", "ch65_pac_cycles.json"):
        part = (
            x["(B) explicit polygon contractions"]
            if name == "ch65_pac_cycles.json"
            else x
        )
        note = part.pop("note")
        assert note.startswith(
            "check (k2)" if name == "k2_test.json" else "m = 4 with external colours"
        )
    if rel == Path("stage36/ch7_1/out/summary.json"):
        assert (
            x["k2_test.json"].pop("note")
            == read(ROOT / rel.parent / "k2_test.json")["note"]
        )
    if name == "primitives_rendered.json":
        render(x)
        render(y)
    if name == "closure_preC111.json" and "convention" not in x:
        assert y.pop("convention") == "preC111"
    if name.startswith("s0ct_b_b_") and "stage31" in rel.parts:
        for key in (
            "cut graphs of P = s_0 O on two legs (s_1 P)^(2), finite",
            "cut graphs of P, 1/eps",
        ):
            assert key not in x and y.pop(key) == "not computed"
    if name == "majcompare_A.json":
        for k in x:
            if not isinstance(x[k], dict):
                continue
            for tag in (
                "HK_networks_flagged_noncov",
                "noncov_networks_in_some_DR_part",
            ):
                if tag not in x[k] and tag in y[k]:
                    assert y[k].pop(tag) == []
    if name.startswith("opsig_"):
        if "colour_split" not in x and "colour_split" in y:
            assert y.pop("colour_split") == {"k2block": None, "qsectors": None}
        if name in ("opsig_g_be_gauge.json", "opsig_g_g_matter.json"):
            # The old output stored zero E-line rows. variants.py recomputes both cuts.
            for i in (2, 3):
                k = "I|T|[2]|" + str(i)
                if k not in y["per_variant"]:
                    old = x["per_variant"].pop(k)
                    family = "be" if name == "opsig_g_be_gauge.json" else "g"
                    checks = read(ROOT / VARIANTS)[family]
                    assert checks[str(i) + " E=1"] == dict(
                        raw=0, outputs=dict(fin=[], div=[])
                    )
                    assert checks[str(i) + " E=0"] == dict(
                        raw=x["numerator_terms"].pop(k), outputs=old
                    )
                    assert old == dict(fin=[], div=[])
    if name == "mcompare.json":
        restricted(x, y, extra)
        assert set(extra) == {"f f (gauge outputs, matter loops)"}
        assert extra == read(ROOT / "stage60/curvature.json")
        row = next(iter(extra.values()))
        assert (
            row["equal_all_orders"]
            and row["G_DR"] == row["G_HK"]
            and not row["residual"]
        )
    if name == "wdep.json":
        assert (totals(x), totals(y)) == (187, 272)
        extra["expanded totals"] = y.pop("totals")
        x.pop("totals")
        restricted(x, y, extra)
    if name == "ao_table.json":
        restricted(x, y, extra)
        assert set(extra) == {"b,lb1", "lb1,b", "lb1,be", "lb1,c", "lb1,g", "lb1,lb2"}
    if name == "integral_cache.json":
        restricted(x, y, extra)
        assert all(k.startswith("log:") for k in extra)
    if name.startswith("kern_") and "complex_rep" in rel.parts:
        for key, conf in x["configs"].items():
            for output, row in conf["outputs"].items():
                new = {}
                restricted(row, y["configs"][key]["outputs"][output], new)
                if new:
                    assert set(new) <= {
                        "unmarked log(L/eps) Q G0",
                        "unmarked log(L/eps) T G0",
                    }
                    extra[key + "/" + output] = new


def compare(x, y, at=()):
    assert type(x) is type(y), (at, type(x), type(y))
    if isinstance(x, dict):
        assert x.keys() == y.keys(), (at, list(x.keys() ^ y.keys())[:5])
        return max((compare(x[k], y[k], at + (k,)) for k in x), default=0)
    if isinstance(x, list):
        assert len(x) == len(y), (at, len(x), len(y))
        return max(
            (compare(a, b, at + (i,)) for i, (a, b) in enumerate(zip(x, y))), default=0
        )
    if isinstance(x, float):
        assert isfinite(x) and isfinite(y) and abs(x - y) <= 2**-39, (at, x, y)
        return abs(x - y)
    assert x == y, (at, str(x)[:96], str(y)[:96])
    return 0


class Coefficients(pickle.Unpickler):
    # Restrict the two local, trusted Stage 26 coefficient streams.
    def find_class(self, module, name):
        return {
            ("fractions", "Fraction"): Fraction,
            (
                "numpy._core.multiarray",
                "_reconstruct",
            ): np._core.multiarray._reconstruct,
            ("numpy", "ndarray"): np.ndarray,
            ("numpy", "dtype"): np.dtype,
        }[module, name]


def flat(data, index=()):
    if isinstance(data, dict):
        for k, v in data.items():
            yield from flat(v, index + (k,))
    else:
        yield index, data


def maximum(a):
    assert np.isfinite(a).all()
    return np.max(np.abs(a), initial=0).item()


def two_loop(p, q):
    with p.open("rb") as f, q.open("rb") as g:
        a, b = Coefficients(f).load(), Coefficients(g).load()
    x, y = (dict(flat(t.pop("results"))) for t in (a, b))
    assert a == b and a["contractions"] == 26544
    assert len(x) == 1443 and x.keys() == y.keys()
    for k in x:
        assert x[k].dtype == y[k].dtype and x[k].shape == y[k].shape
    e = max(maximum(x[k] - y[k]) for k in x)
    assert e <= 2**-44, e
    return e


def gram(a):
    # Accelerate can set floating-point flags even on finite BLAS products.
    assert np.isfinite(a).all() and maximum(a) < 2**16
    with np.errstate(all="ignore"):
        result = a.conj().T @ a
    assert np.all(np.isfinite(result))
    return result


def system(p, q):
    with np.load(p, allow_pickle=False) as x, np.load(q, allow_pickle=False) as y:
        assert x.keys() == y.keys()
        e = 0
        for k in x:
            a, b = x[k], y[k]
            assert a.shape == b.shape and a.dtype == b.dtype
            if k in {"g2", "g3", "g3c"}:
                e = max(e, maximum(gram(a) - gram(b)))
            else:
                assert np.array_equal(a, b), k
    assert e <= 2**-35, e
    return e


def audit(roots):
    missing = []
    stats = Counter()
    differences = Counter()
    extensions = {}
    for rel in files():
        p = ROOT / rel
        q = next((r / rel for r in roots if (r / rel).is_file()), None)
        if not q:
            missing.append(str(rel))
            continue
        assert not p.samefile(q), q
        if rel.suffix in {".json", ".jsonl"}:
            x, y = remove_timings(read(p)), remove_timings(read(q))
            extra = {}
            normalize(rel, x, y, extra)
            if extra:
                buf = json.dumps(extra, sort_keys=True, separators=(",", ":")).encode()
                extensions[str(rel)] = {
                    "keys": len(extra),
                    "sha256": hashlib.sha256(buf).hexdigest(),
                }
            label = "JSON"
            error = compare(x, y, (str(rel),))
        elif rel.suffix == ".npz":
            label, error = "Gram", system(p, q)
        elif rel.suffix == ".pkl" and "stage26" in rel.parts:
            label, error = "two-loop", two_loop(p, q)
        else:
            assert p.read_bytes() == q.read_bytes(), rel
            label, error = "binary", 0
        differences[label] = max(differences[label], error)
        stats[label] += 1
    print("compared", sum(stats.values()), "files")
    for key in sorted(stats):
        print(key, stats[key], "maximum absolute difference", differences[key])
    if missing:
        raise ValueError(("missing", len(missing), missing[:6]))
    assert stats == Counter({"JSON": 773, "two-loop": 2, "Gram": 5, "binary": 6}), stats
    assert extensions == read(EXTENSIONS), extensions
    print("extensions", len(extensions), "files, all digests match")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots", nargs="+", type=Path)
    audit(parser.parse_args().roots)
