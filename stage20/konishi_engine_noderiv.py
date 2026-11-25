"""Stage 20: the four graphs of the original theory for Q_1 tr(psi_+ phib) (no derivative: the twisted Konishi anomaly),
split gauge, engine of stage 12, resolved by vertex structure and marked edge as in diagrams_psi_DDphib.py.
Prediction (konishi_amplitudes.py): A1 = A2 = 1/6, B = C = 1/3 of the total (areas of the centroid triangles)."""
import sys, os, json, time, itertools
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE20)
from diagrams_psi_DDphib import *
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    t0 = time.time()
    su = get_setup(True)
    add_gauge(su, "Gsplit")
    prep = lambda D: {k: v for k, v in ((k, {m_: c for m_, c in su.Rext(v).items() if c}) for k, v in D.items()) if v}
    V1, V2 = prep(structure_vertices(su, ["-k1", "k2", "p1"])), prep(structure_vertices(su, ["-k2", "k3", "p2"]))
    O = su.operator("be", "g", (), ())
    ho, _, _ = su.local("be", "g", "hol", True, (), ())
    rows, total = [], {}
    for (n1, I1), (n2, I2) in itertools.product(V1.items(), V2.items()):
        for c_, res in triangle_parts(su, O, I1, I2, "Gsplit").items():
            for mono, (rat, ell) in res.items():
                if rat or ell:
                    rows.append({"marked edge": f"e{c_}", "I1": n1, "I2": n2, "output": su.word(mono), "class": repr(rat), "log(3/2)": repr(ell)})
                    r0, l0 = total.get(mono, (Poly(), Poly()))
                    total[mono] = (r0 + rat, l0 + ell)
    tot = {su.word(m_): repr(v[0]) for m_, v in total.items() if v[0] or v[1]}
    hol = {su.word(m_): repr(v[0]) for m_, v in ho.items()}
    T = sp.sympify(list(tot.values())[0])
    for r in rows:
        r["fraction of the total"] = str(sp.simplify(sp.sympify(r["class"]) / T))
    log = {"total = holomorphic class": tot == hol, "total": tot, "graphs": rows, "seconds": round(time.time() - t0, 1)}
    print(json.dumps(log, indent=1), flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "konishi_engine_noderiv.json"), "w"), indent=1)
