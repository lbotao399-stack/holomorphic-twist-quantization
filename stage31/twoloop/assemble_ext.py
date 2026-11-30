#!/usr/bin/env python3
"""Stage 31, two loops: merge the extension results (derivatives, superpotential, colour, proofs) into results.json.
Run after assemble.py, fan_measure.py, assemble_ybar.py, deriv_check.py, np_check.py."""
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"


def load(p):
    p = Path(p)
    return json.load(open(p)) if p.exists() else None


def main():
    res = json.load(open(HERE / "results.json"))
    fm = load(OUT / "fan_measure.json")
    ext = {}
    ext["fan integrand identity U^-2 N_c = t_c t_k0 t_k1 t_k2 / U^4 (exact, all cuts)"] = fm and fm["identity U^-2 N_c = t_c t_k0 t_k1 t_k2 / U^4 (all cuts)"]
    ext["per-cut integrals (exact, Mathematica exact/fan_exact.wl)"] = {
        "k0 = k2": "(27 log3 - 41 log2 - 1)/72", "k1": "(-1 + 6 log(81/64))/72", "r1 = r2": "(3 + 59 log2 - 39 log3)/72",
        "sum": "1/24 = vol R_2"}
    if fm:
        ext["R_2 moments: heat-kernel sum over cuts vs exact flat (degree <= 2)"] = {
            k: {"flat": v["flat (exact)"], "HK": v["HK sum over cuts"][-1], "diff": v["HK - flat (finest grid)"]} for k, v in fm["moments"].items()}
        ext["max |HK - flat|"] = fm.get("max |HK - flat|")
    dc = load(OUT / "deriv_check.json")
    if dc:
        ext["derivatives: W_d = W_0 * prod(i k_+) at the holomorphic point (fan, bubbles, 3 words, 4 patterns)"] = dc.get("all holomorphic-point checks")
        ext["derivatives: off-plane degree 4+d (fan, G0)"] = dc.get("all off-plane degree checks")
    yb = load(HERE / "results_ybar.json")
    if yb:
        ext["superpotential words (results_ybar.json)"] = {w: {"G0 total 24 [Q_2]": e["G0 total 24 [Q_2] (fan; bubbles and quartic integrate to 0)"],
                                                              "Stage 24": e["Stage 24 C_s"], "equal": e["equal to Stage 24"],
                                                              "bubbles W = C B_c": e["bubbles: W_c = C B_c (same C as the fan)"],
                                                              "quartic zero": e["quartic diagrams zero (all cuts, both gauges)"]}
                                                          for w, e in yb["words"].items()}
    npc = load(OUT / "np_check.json")
    if npc:
        ext["non-planar colour flows, first shortcut rule (np_check.json)"] = {"all ok": npc["all ok"], "configurations": npc["configurations"],
                                                                               "note": "the shortcut mislabels W-bar vertices and ignores degenerate vertices; see np_analyze"}
    npa = load(OUT / "np_analyze.json")
    if npa:
        ext["non-planar colour flows, complete rule (np_analyze.json)"] = npa["summary"]
    res["extension"] = ext
    json.dump(res, open(HERE / "results.json", "w"), indent=1)
    print(json.dumps(ext, indent=1)[:3000])


if __name__ == "__main__":
    main()
