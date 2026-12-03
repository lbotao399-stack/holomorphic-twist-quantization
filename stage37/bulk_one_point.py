"""The cubic bulk tadpole on both gauge segments, at its forced external momentum zero."""
import json
import sympy as sp
from marked_bulk import HERE, Wick, cp, make_graph, sm


def calculate():
    rows=[]
    for segment in (1,2):
        keys=sm.ML.install(segment,sm.T,"one_point_")
        md,_,vertices,kernels=make_graph([("p1",)],{"p1":(0,)*4},keys)
        wick=Wick(md,{"k0":kernels[0]},cp.Exact,cp.NP)
        for line in ("P","K","Pp","R"):
            terms=wick.evaluate(vertices[0],[([((),sp.S.One)],["k0"])],{"k0":line})
            coefficients=[]
            for mon,raw in terms.items():
                value=-raw if line=="R" else raw
                reflected=value.xreplace({q:-q for q in cp.QSYM})
                assert sp.expand(value+reflected)==0
                coefficients.append([md.describe(mon),str(value),"0"])
            rows.append(dict(segment=segment,line=line,coefficients=coefficients))
    (HERE/"bulk_one_point.json").write_text(json.dumps(rows,indent=2)+"\n")
    print("Cubic tadpoles:",[(r["segment"],r["line"],len(r["coefficients"])) for r in rows])


if __name__=="__main__":
    calculate()
