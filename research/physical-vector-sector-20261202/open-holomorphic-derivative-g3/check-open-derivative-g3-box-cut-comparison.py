#!/usr/bin/env python3
"""Compare regenerated cut tables to independent previous master integrals."""
import argparse
import json
from pathlib import Path
import sympy as S

def main():
    p=argparse.ArgumentParser()
    p.add_argument("original",type=Path)
    p.add_argument("exchanged",type=Path)
    p.add_argument("incoming",type=Path)
    p.add_argument("outgoing",type=Path)
    args=p.parse_args()
    left,right,inc,out=[json.loads(f.read_text()) for f in (args.original,args.exchanged,args.incoming,args.outgoing)]
    assert left["masters"]==right["masters"]
    for side in (left,right):
        assert side["counts"]["gauge-plus"]==side["counts"]["gauge-minus"]==0
        assert side["counts"]["source-minus"]==0
    assert all(left["independent_scalar_reductions"][x] for x in
               ("vector","gluino-pair","bulk-plus","bulk-minus","vector-antifield","antighost"))
    r=inc["family"]
    ext=lambda t,c:S.expand(S.sympify(t["barred_finite"])).coeff(c)
    known={"box_6_6_10_14_6_26":S.Rational(-500659,625)+S.I*S.Rational(2171267,2500),
           "box_6_6_14_20_6_26":-S.Rational(439562,625)+S.I*S.Rational(80263,1250)}
    assert left["masters"].keys()==known.keys()
    for k,q in left["masters"].items():
        z=S.Symbol(k)
        table={a:S.sympify(v) for a,v in q["rows"].items()}
        assert table["vector"]==ext(r["plain"],z)
        assert table["bulk-minus"]==ext(r["antifield"],z)
        assert not ext(r["connection"],z) and not any(ext(row,z) for row in out["family"].values())
        assert S.expand(table["vector"]+table["bulk-minus"])==known[k]
        assert S.expand(sum(table.values()))==S.sympify(q["total"])==0
        print(k,"original subset",known[k],"full cut",q["total"])
    print("Maximal-cut and scalar-master reductions agree independently; exchange and previous overlapping amplitudes checked.")
if __name__=="__main__":
    main()
