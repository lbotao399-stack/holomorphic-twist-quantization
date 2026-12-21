"""Check the prior generic signs, the assembled table and the completed plane pilot."""

from audit import ROOT, read, remove_timings
import sympy as sp

out = ROOT / "stage36/ch7_1/out"


def main():
    prior = {(c, m): v for c, m, v in read(ROOT / "stage60/prior36.json")}
    assert set(prior) == {("L" + i, "L" + j) for i in "012" for j in "34"}
    generic = read(out / "scan_test2_d0_seg1_generic.jsonl")
    assert len(generic) == 25 and sum(bool(x["class"]) for x in generic) == 8
    signed = {}
    for x in generic:
        if not x["class"]:
            continue
        key = x["cut"], x["marked"]
        assert key not in signed and set(x["class"]) == {"b b"}
        signed[key] = x["class"]["b b"]
        if x["kind"] == "Pp":
            assert sp.expand(sp.sympify(signed[key]) + sp.sympify(prior[key])) == 0
        else:
            assert x["kind"] == "R" and key[1] is None
    assert set(signed) == set(prior) | {("L3", None), ("L4", None)}
    assert (
        signed["L3", None]
        == signed["L4", None]
        == ("g**3*(-77790455628671/32449224307500 - 244135188163*I/2949929482500)")
    )
    summary = read(out / "summary.json")
    rows = [v for k, v in summary.items() if "generic 4D" in k]
    assert len(rows) == 1 and rows[0]["zero"] == 17
    assert signed == {
        (x["cut"], x["marked"]): x["value at the sample point"]["b b"]
        for x in rows[0]["nonzero"]
    }
    plane = remove_timings(read(out / "scan_test_d0_seg1_plane.jsonl"))
    full = remove_timings(read(out / "scan_Sseg1_d0_seg1_plane.jsonl"))
    assert len(plane) == 5 and plane == [x for x in full if x["word"] == "b b b"]
    assert {x["cut"] for x in plane} == set("L" + i for i in "01234")
    print("generic sample, signs reversed / unchanged nonzero / zero", 6, 2, 17)
    print("all five plane cuts match the full scan")


if __name__ == "__main__":
    main()
