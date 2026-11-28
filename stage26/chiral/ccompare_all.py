#!/usr/bin/env python3
"""All chiral families of a model against the article's general-representation kernel, every derivative pattern of
total order <= N; two random colour projections.  Usage: python3 ccompare_all.py MODEL N  -> ccompare_<MODEL>.json"""
import json, sys
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import ccompare as CC, rep as RP

def families(model):
    sps = list(RP.model(model)["reps"])
    fam = []
    for P in sps:
        fam += [("f", f"phib:{P}", [f"Sb{P}.L"]), (f"phib:{P}", "f", [f"Sb{P}.L"]),
                ("f", f"Psi:{P}", [f"L{P}.L"]), (f"Psi:{P}", "f", [f"L{P}.L"]),
                (f"phib:{P}", f"Psi:{P}", ["L.L"]), (f"Psi:{P}", f"phib:{P}", ["L.L"])]
    fam.append(("f", "f", ["L.V"] + [f"Sb{P}.L{P}" for P in sps]))
    return fam

if __name__ == "__main__":
    model, N = sys.argv[1], int(sys.argv[2])
    rep = {}
    for X, Y, chans in families(model):
        r = CC.compare(model, X, Y, chans, N)
        rel = max(a / b if b else (0.0 if a < 1e-12 else float("inf")) for a, b in r)
        rep[f"{X} {Y}"] = dict(channels=chans, max_abs_diff=[a for a, _ in r], max_abs_DR=[b for _, b in r], rel=rel,
                               equal=rel < 1e-9)
        print(f"{model} {X:9s} {Y:9s} N<={N}: max|DR-HK| / max|DR| = {rel:.2e}  ({'EQUAL' if rel < 1e-9 else 'DIFFER'})", flush=True)
    json.dump(rep, open(f"ccompare_{model}.json", "w"), indent=1)
