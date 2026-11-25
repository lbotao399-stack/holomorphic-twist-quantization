"""Stage 18: classification of the 40 coordinates of a mode in the split gauge.
  cohomology part  : Pi y != 0                                  (propagates with the holomorphic propagator)
  acyclic part     : (1 - Pi) y != 0
     contact type  : the acyclic part propagates through the contact term q^2 h'
     dead          : the acyclic part has no propagator at all
Check used in the counterterm argument: the conjugate (BV partner) of a coordinate with a dead acyclic part is of
contact type, i.e. the heat kernel never joins two dead legs.
"""
import sys, os, json
HERE18 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE18, "..", "stage17"))
from fan_original import *
from setup3 import wv
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))
CT = set(json.load(open(os.path.join(OUTDIR, "contact_types.json")))["contact types"])
rows, ok = {}, True
for name, idxs in BLOCKS:
    d = split_data(name)
    n2 = len(idxs); half = n2 // 2
    for q in MOM[:2]:
        Pi = (d["iotap"] * d["pip"]).subs(wv(q), simultaneous=True)
        Pi = sp.simplify(Pi)
        for j in range(n2):
            e = sp.zeros(n2, 1); e[j] = 1
            pe = sp.simplify(Pi * e)
            coh = pe != sp.zeros(n2, 1)
            acy = sp.simplify(e - pe) != sp.zeros(n2, 1)
            nm = ALLNAMES[idxs[j]]
            kind = ("cohomology " if coh else "") + ("contact" if (acy and nm in CT) else ("dead" if acy else ""))
            rows.setdefault(nm, set()).add(kind.strip())
conj = lambda nm: nm[:-2] if nm.endswith("^+") else nm + "^+"
dead = sorted(nm for nm, ks in rows.items() if any("dead" in k for k in ks))
bad = [nm for nm in dead if conj(nm) not in CT]
log = {"kinds (both momenta)": {nm: sorted(ks) for nm, ks in rows.items()},
       "coordinates with a dead acyclic part": dead,
       "their conjugates": {nm: conj(nm) for nm in dead},
       "the conjugate of every dead coordinate is of contact type": not bad, "exceptions": bad}
for k, v in log.items():
    print(k, ":", v)
json.dump(log, open(os.path.join(OUTDIR, "dead_legs.json"), "w"), indent=1)
