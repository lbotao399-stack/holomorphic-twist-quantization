"""Three-gluon glueball poles per bulk-vertex family, as multiples of O|_{V^3} (units alpha/eps)."""
import os, sys
_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
os.chdir(os.path.join(_ROOT, "stage36", "ch3_2_3_5")); sys.path.insert(0, os.getcwd())
import json, re, warnings
warnings.filterwarnings("ignore")
import numpy as np, sympy as sp
import lib36 as L, ops36 as O, ana_glue as G
d = json.load(open(L.OUT / "ct_offshell.json"))
C2 = L.C2_ENG()
ext = [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]; free = ["C", "D", "E"]; syms = L.syms_for(ext)
tree = O.me(O.scale(O.contract(O.fN(), O.fN()), -0.25), ext)
groups = {}
for lab, ent in d["g3_VVV"].items():
    topo, lets, verts = [s.strip() for s in lab.split("::")[:2]] + [lab.split("::")[1].split(",", 1)[1].strip() if "," in lab.split("::")[1] else ""]
    key = f"{topo:10s} {lets.split(',')[0]:16s} {'bhb' if 'bhb' in lab else 'bbb'}"
    for ck, e in L.to_cdict(ent, "pole").items():
        groups[key] = L.add_cdict(groups.get(key, {}), G.kappa({ck: e}))
tot = {}; bytopo = {}
for k in sorted(groups):
    r, mx, nr, ny = L.fit({c: L.bps_part(v, ext) for c, v in groups[k].items()}, [tree], free, syms)
    print(f"{k}  -> {L.qround(r[0]/C2)} x O|V3   (resid {mx:.1e}, |pole| {ny:.2e})")
    tot = L.add_cdict(tot, groups[k]); t = k.split()[0]; bytopo[t] = L.add_cdict(bytopo.get(t, {}), groups[k])
for t, cd in bytopo.items():
    r, mx, *_ = L.fit({c: L.bps_part(v, ext) for c, v in cd.items()}, [tree], free, syms)
    print(f"topology {t:8s} total {L.qround(r[0]/C2)}   (resid {mx:.1e})")
r, mx, *_ = L.fit({c: L.bps_part(v, ext) for c, v in tot.items()}, [tree], free, syms)
print("all graphs:", L.qround(r[0]/C2), "resid", mx)
