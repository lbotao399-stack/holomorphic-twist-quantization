"""Stage 6: the dictionary from physical coordinates to holomorphic letters.

For each linear coordinate z of the twisted free complex, pi'(z) is its image
in the minimal part: the holomorphic operator it is cohomologous to.
Derivative symbols: w = antiholomorphic momenta, v = holomorphic momenta.
"""
import sys, os, json
OUT = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2", "stage3"):
    sys.path.insert(0, os.path.join(OUT, "..", sub))
import sympy as sp
from setup3 import split_data, WV, w1, w2, v1, v2

LAB = {"vector": ["B22", "A02", "B21_1", "B21_2", "A01_1", "A01_2", "B20", "c"],
       "chiral": ["g02", "g01_1", "g01_2", "b22", "g00", "b21_1", "b21_2", "b20"]}
log = {}
for name in ("vector", "chiral"):
    d = split_data(name)
    pip, names, n = d["pip"], d["names"], d["n"]
    table = {}
    for I_ in range(n):
        terms = [f"({sp.factor(pip[a, I_])})*{LAB[name][a]}" for a in range(pip.shape[0]) if pip[a, I_] != 0]
        table[names[I_]] = " + ".join(terms) if terms else "0"
    log[name] = table
    print(f"\n== {name}: image of each coordinate in the minimal part")
    for k, v in table.items():
        print(f"   {k:8s} -> {v}")
    # linear local operators: cokernel of the Koszul differential = polynomials in v on the top generators
    DH = d["DH"]
    top = [a for a in range(DH.shape[0]) if all(DH[b, a] == 0 for b in range(DH.shape[0]))]
    log[name + " closed generators"] = [LAB[name][a] for a in top]
    print("   generators annihilated by the differential:", [LAB[name][a] for a in top])
json.dump(log, open(os.path.join(OUT, "check_letters.json"), "w"), indent=1)
