#!/usr/bin/env python3
"""Compare explicit hatted, unmarked source terms on two longitudinal controls."""
import argparse
import importlib.util
from pathlib import Path

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("incoming",d/"check-open-derivative-incoming-vector.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
A,O,S=m.A,m.O,m.S

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("out",type=Path)
    parser.add_argument("--one-method",action="store_true")
    args=parser.parse_args()
    out=args.out
    def read(path):
        t=m.read(out/path.format(method="taylor"))
        if not args.one_method:
            assert t==m.read(out/path.format(method="simplex")),path
        return t

    tables = {
        "plain":read("open-relative-vvv/hat-{method}-partial.json"),
        "connection":read("open-relative-vvv/hat-{method}-connection.json"),
        "antifield":read("open-relative-incoming-antifield-hat/{method}.json"),
        "rigid":read("open-relative-outgoing-hat/{method}-rigid.json"),
        "gauge":read("open-relative-outgoing-hat/{method}-gauge.json"),
    }
    assert not read("open-relative-incoming-antifield-hat/lower-{method}.json")
    data={}
    for k,t in tables.items():
        rows=O.unpack_table(t); trace=O.trace(rows)
        print(k, len(t),sum(map(len,t.values())),len(rows),len(trace))
        assert O.trace(O.crossed(rows,{"A":"B","B":"A"},{})) == {k:-v for k,v in trace.items()}
        data[k]=rows
    v = [A.LEGS[i]["V"] for i in range(3)]
    p = [A.LEGS[i]["p"] for i in range(3)]
    l = A.LEGS[0]["L"]
    var = dict(zip(v[0],(l[2],l[3],0,0)))
    long=dict(zip((*v[1],*v[2]),(*p[1],*p[2]))) | dict.fromkeys(p[0],0)
    v_swap=dict(zip((*v[1],*p[1],*v[2],*p[2]),(*v[2],*p[2],*v[1],*p[1])))
    for k in ("antifield","rigid","gauge"):
        assert O.trace(O.crossed(data[k],{"D":"E","E":"D"},v_swap)) == O.trace(data[k])
    rel = dict(zip((*v[1],*v[2]),(*p[1],*p[2])))
    zero_gluino = dict.fromkeys(p[0],0)
    a,b=p[1][:2]
    c,e=p[2][:2]
    det=a*e-b*c
    q1,q2=p[0][:2]
    lhs=q2*l[2]-q1*l[3]
    cases=[
        ((1,2,3,3,3),12, det*(l[2]*(a*b-c*e-3*det)+l[3]*(c*c-a*a))/60,
         (a-c)*lhs*det/6, S.S.Zero, -S.Rational(1,20)),
        ((1,2,1,1,3),48, -det*(l[2]*(a*b-b*c+6*c*e)-l[3]*(a*a-a*c+6*c*c))/240,
         -(3*q1-5*a-4*c)*lhs*det/12, (3*q1-4*a-4*c)*lhs*det/24, S.S.Zero)
    ]
    for colors,denominator,plain,antifield,gauge,coefficient in cases:
        res={}
        for k,rows in data.items():
            value=O.su2(rows,colors)
            if k in ("plain","connection"):
                value=-2*value.xreplace(var)
            elif k=="antifield":
                value=value.xreplace({A.LEGS[0]["D"]:A.equation()})
            res[k]=S.expand(value.xreplace(rel))
        target = l[2]*det**2/denominator
        assert S.expand(res["rigid"]-target)==0
        assert S.expand(res["connection"].xreplace(zero_gluino)-target)==0
        assert S.expand(res["gauge"]-gauge)==0
        assert S.expand(res["antifield"]-antifield)==0
        residual=S.expand(sum(res[k] for k in ("plain","connection","antifield"))
                          -res["rigid"]-res["gauge"]).xreplace(zero_gluino)
        assert S.expand(residual-plain)==0
        assert residual.coeff(l[2]*a*a*e*e) == coefficient
        print(colors, "connection and rigid cancel at q=0; coefficient in the residual:",coefficient)

if __name__ == "__main__":
    main()
