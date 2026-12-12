#!/usr/bin/env python3
"""Check and assemble the differentiated open-color marked amplitude."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
import sympy as S
import replay_ff_derivative as R

def change(colors,translation):
    return tuple(tuple(tuple(translation.get(x,x) for x in xs) for xs in part)
                 for part in colors)

def rename(data, colors, symbols):
    out=defaultdict(lambda:S.S.Zero)
    for c,p in data.items():
        out[change(c,colors)]+=p.xreplace(symbols)
    return R.normal(out)

def trace(data):
    out=defaultdict(lambda:S.S.Zero)
    R.add_color(out,data)
    return R.normal(out)

def add(*data):
    out=defaultdict(lambda:S.S.Zero)
    for a,coeff in data:
        for c,v in a.items():
            out[c]+=coeff*v
    return R.normal(out)

def check_color_slots(data):
    for row in data.values():
        for raw in row:
            counts=Counter(x for part in json.loads(raw) for tensor in part for x in tensor)
            assert all(counts[x]==1 for x in "ABCDE"), raw
            assert all(m==2 for x,m in counts.items() if x not in "ABCDE"), raw

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("taylor",type=Path)
    ap.add_argument("simplex",type=Path)
    ap.add_argument("connection",nargs="*",type=Path)
    ap.add_argument("--connection-only",action="store_true")
    ap.add_argument("--exhibit",action="store_true")
    ap.add_argument("--export",type=Path)
    ap.add_argument("--undifferentiated",type=Path)
    ap.add_argument("--connection-taylor",type=Path)
    args=ap.parse_args()
    reads=lambda p: json.loads(p.read_text())
    a,b=reads(args.taylor),reads(args.simplex)
    assert a==b, "Taylor and shifted simplex disagree"
    check_color_slots(a)
    if args.connection_only:
        if args.connection:
            known=[reads(p) for p in args.connection]
            for data in known:
                check_color_slots(data)
            keys=set(a).union(*(set(data) for data in known))
            for k in keys:
                assert not trace(add((R.polys({k:a.get(k,{})}),1),*[
                    (R.polys({k:data.get(k,{})}),-1) for data in known])), k
        print("connection graphs / color-polarization polynomials:",len(a),sum(map(len,a.values())))
        return
    assert args.connection, "supply connection tables or request --connection-only"
    partial=R.polys(a)
    connection_files=[reads(p) for p in args.connection]
    for data in connection_files:
        check_color_slots(data)
    connection=add(*[(R.polys(data),1) for data in connection_files])
    if args.connection_taylor:
        conn_t=reads(args.connection_taylor)
        check_color_slots(conn_t)
        keys=set(conn_t).union(*(set(data) for data in connection_files))
        for k in keys:
            assert not trace(add((R.polys({k:conn_t.get(k,{})}),1),*[
                (R.polys({k:data.get(k,{})}),-1) for data in connection_files])), k
        print("connection graph/color records:",len(conn_t),sum(map(len,conn_t.values())))
    site_a=add((partial,1),(connection,1))
    rel=add((site_a,1),(rename(site_a,{"A":"B","B":"A"},{}),-1))
    if args.undifferentiated:
        undiff_file=reads(args.undifferentiated)
        undiff=R.polys(undiff_file.get("g3_LVV",undiff_file))
        # The insertion receives minus the sum of the exterior momenta in
        # the input-transform convention, so the outward slot sum is +i P.
        multiplier=S.I*sum(R.LEGS[j]["p"][0] for j in range(3))
        target=trace({k:multiplier*v for k,v in undiff.items()})
        derivsum=trace(add((partial,1),(rename(partial,{"A":"B","B":"A"},{}),1)))
        assert derivsum==target
        print("total-derivative identity checked at arbitrary independent transfer")
    rel_trace=trace(rel)
    assert rel_trace
    vectors=dict(zip((*R.LEGS[1]["V"],*R.LEGS[1]["p"],*R.LEGS[2]["V"],*R.LEGS[2]["p"]),
                     (*R.LEGS[2]["V"],*R.LEGS[2]["p"],*R.LEGS[1]["V"],*R.LEGS[1]["p"])))
    assert rel_trace==trace(rename(rel,{"D":"E","E":"D"},vectors))
    assert rel_trace==R.normal({k:-v for k,v in trace(rename(rel,{"A":"B","B":"A"},{})).items()})
    p0,p1,p2=[R.LEGS[j]["p"] for j in range(3)]
    L0,V1,V2=[R.LEGS[j][f] for j,f in enumerate(["L","V","V"])]
    variables=(*L0,*V1,*V2,*p0,*p1,*p2)
    for val in rel_trace.values():
        assert all(sum(mon[st:st+s])==r
                   for mon in S.Poly(val,*variables).monoms()
                   for st,s,r in ((0,4,1),(4,4,1),(8,4,1),(12,12,2)))
    print("raw graph/color records:",len(a),sum(map(len,a.values())))
    print("relative color contractions and reduced trace words:",len(rel),len(rel_trace))
    # Independent Cartan + noncommuting checks against the old specialized
    # projector, but not imposed on any term in generating the amplitudes.
    def eps(vals):
        if len(set(vals))!=3:return 0
        return (-1)**sum(vals[i]>vals[j] for i,j in ((0,1),(0,2),(1,2)))
    def su2(assignment, tensor=rel):
        out=0
        for (fs,ds),v in tensor.items():
            internal=sorted({x for group in (fs,ds) for row in group for x in row if x not in assignment})
            for choices in product((1,2,3),repeat=len(internal)):
                d=assignment|dict(zip(internal,choices))
                if all(d[i]==d[j] for i,j in ds):
                    out+=S.prod(eps([d[x] for x in row]) for row in fs)*v
        return S.expand(out)
    s0,s1=S.symbols("a b")
    fixed=dict.fromkeys(variables,0)
    fixed.update({L0[2]:1,V1[0]:1,V2[0]:1,p1[1]:s0,p2[1]:s1})
    for conf,ref in [((1,2,3,3,3),8*s0*s1),
                     ((1,2,1,1,3),-s0**2/3+17*s0*s1/6+s1**2/6)]:
        val=su2(dict(zip("ABCDE",conf)))
        assert S.expand(val.xreplace(fixed)-ref)==0
        if args.exhibit and conf==(1,2,1,1,3):
            print("noncommuting SU(2), polynomial monomials:",len(S.Poly(val,*variables).monoms()))
            gaugino=[(c,m) for m,c in S.Poly(val,*variables).terms() if any(m[12:16])]
            print("with a gluino momentum:",len(gaugino))
            if gaugino:
                c,m=gaugino[0]
                print("first:",c*S.prod(v**k for v,k in zip(variables,m)))
    # Additional component missed by the older zero-gluino-momentum projection.
    monomial=L0[2]*V1[0]*V2[0]*p0[1]**2
    conf=dict(zip("ABCDE",(1,2,1,1,3)))
    def by_family(tables):
        families=defaultdict(dict)
        for table in tables:
            for label,row in table.items():
                family="+".join(sorted(label.split(" :: ",1)[0].split("|")))
                for ck,entry in row.items():
                    term=S.expand(S.sympify(entry["fin"])).coeff(monomial)
                    if term:
                        color=tuple(tuple(tuple(x) for x in part) for part in json.loads(ck))
                        f=families[family]
                        f[color]=f.get(color,0)+term
        swapped=conf|{"A":conf["B"],"B":conf["A"]}
        found={name:su2(conf,terms)-su2(swapped,terms) for name,terms in families.items()}
        return {k:v for k,v in found.items() if v}
    assert by_family([a])=={"3g+3g+gg":S.Rational(1,16),"3g+gg+gg":S.Rational(1,6)}
    assert by_family(connection_files)=={"3g+gg":-S.Rational(1,4)}
    assert su2(conf).coeff(monomial)==-S.Rational(1,48)
    print("gluino derivative: box contributions 1/6 and 1/16, connection triangle -1/4")
    print("exact crossing, antisymmetry, degree and old projections passed")
    if args.export:
        rows=[[c,str(v)] for c,v in sorted(rel.items())]
        args.export.write_text(json.dumps(rows,indent=0)+"\n")

if __name__=="__main__":
    main()
