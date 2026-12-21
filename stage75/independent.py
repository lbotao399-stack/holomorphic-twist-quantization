"""Dense Wick computation using the old polynomial product on the full vertex."""

from pathlib import Path
import json
import sys
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage36/ch7_1"))
import scan_marked as sm  # noqa: E402


def run():
    for idx, word, positions in [
        (3, "b c g", [(c, m) for c in range(4) for m in range(4)]),
        (3, "c b g", [(0, 0), (0, 3), (2, 2), (3, 0), (3, 3)]),
        (4, "be c b", [(2, 1), (2, 0)]),
        (1, "c c b", [(0, 1), (3, 1), (4, 4)]),
        (2, "g be b", [(2, 0), (3, 3), (2, 3)]),
        (0, "b b be", [(0, 3), (4, 4)]),
        (0, "g g g", [(2, 3), (3, 3)]),
    ]:
        ml = sm.ML
        kg, kd, kp = ml.install(1, sp.Rational(3, 11), "ind_")
        G, gr = sm.build(idx, "planeD")
        md = gr.md
        op, odd = gr.operator(tuple(word.split()))

        def line(lab):
            e = gr.E[lab]
            d, r, p = (
                ml.derivation(md, x, lab, par)
                for x, par in zip((kg, kd, kp), (1, 1, 0))
            )
            return (
                ml.op_P(md, e, d),
                ml.op_cut(md, e),
                ml.op_Pprime(md, e, p),
                ml.op_P(md, e, r),
            )

        kernels = {lab: line(lab) for lab in gr.labels}
        seq = sm.application_order(gr)
        for c, m in positions:
            cut = "L" + str(c)
            mark = "L" + str(m)
            ops = {lab: coeff[0] for lab, coeff in kernels.items()}
            ops[cut] = kernels[cut][1]
            ops[mark] = kernels[mark][3 if c == m else 2]
            F = sm.amplitude(
                gr, op, ops, -1 if seq.index(mark) <= seq.index(cut) else 1
            )
            vals = {
                " ".join(pair): str(sp.factor(v))
                for pair, v in sorted(gr.cls(F).items())
            }
            lab = cut + "/" + ("R" if c == m else mark)
            print(
                json.dumps(
                    dict(diagram=idx, word=word, odd=odd, label=lab, outputs=vals)
                ),
                flush=True,
            )


if __name__ == "__main__":
    run()
