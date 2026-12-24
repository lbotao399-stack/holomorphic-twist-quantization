"""Join the computed quadratic and cubic local vertices to four-field Wick cuts."""
from collections import defaultdict
from functools import lru_cache
import argparse,gzip,json,sys
from pathlib import Path
import sympy as s
from marked_bulk import cp,modes,sm
from bulk_family import names_to_mono,clean,ext_apply
from bulk_four import channels
HERE=Path(__file__).resolve().parent
legs=("p1","p2","p3","p4")
points=dict.fromkeys(legs,(0,0,0,0))
colours={p:(j,(j+1)%4) for j,p in enumerate(legs)}


@lru_cache(None)
def value(txt):
    return s.expand(s.sympify(txt).xreplace({k:0 for k in cp.ring.BASE[4:12]})
                    .xreplace({s.Symbol("log2"):s.log(2),s.Symbol("log3_2"):s.log(s.Rational(3,2))}))


def graft(poly,n):
    total=defaultdict(int)
    for i in range(4):
        around=legs[i:]+legs[:i];at=around[:n-1];other=around[n-1:]
        endpoints=(colours[at[-1]][1],colours[at[0]][0])
        md=modes({},points|{"h":points["p1"]},colours|{"h":endpoints})
        vertex=(md.vertex if n==3 else md.quartic)((*at,"h"))
        edge=md.edge("h");replacement={f"p{j+1}":v for j,v in enumerate((*other,"-h"))}
        for fields,txt in poly:
            scalar=value(txt)
            if not scalar:continue
            renamed=[f.split("(")[0]+"("+replacement[f.split("(")[1][:-1]]+")" for f in fields]
            mon,sign=names_to_mono(md,renamed)
            ans=cp.MC.physical_heat(md,edge,vertex,{mon:cp.Exact.const(1)})
            for k,v in ans.items():total[k]+=sign*scalar*v.sym()
    return clean(total)


def difference(a,*rhs):
    return clean({k:a.get(k,0)-sum(r.get(k,0) for r in rhs) for k in set(a).union(*rhs)})


def run(work):
    sys.path.insert(0,str(HERE.parent/"stage31/oneloop"))
    import ol_engine as ol
    with gzip.open(HERE/"data/local_action.jsonl.gz","rt") as inp:
        lower={(v["segment"],v["legs"]):v for v in map(json.loads,inp)}
    parents=[];results=[]
    for seg in (1,2):
        md=modes({},points,colours);D=defaultdict(int);B=defaultdict(int)
        for j,groups in enumerate(channels()):
            row=json.load(gzip.open(work/f"quartic_{seg}_{j}.json.gz","rt"))
            parents.append(row)
            for key,terms in row["values"].items():
                target=D if key.endswith("/None") else B
                for fields,finite,_,_ in terms:
                    m,sg=names_to_mono(md,fields);target[m]+=sg*value(finite)
        D=clean(D);B=clean(B)
        q,t=lower[seg,2],lower[seg,3]
        edgeF=[graft(q["F"],4),graft(t["finite_action_F_joined"],3)]
        edgeJ=[graft(q["J"],4),graft(t["J"],3)]
        M=ol.free_derivation(md,legs)
        rotations=[ol.homotopy_K(md,legs[j:]+legs[:j]) for j in range(4)]
        def K(pol):
            return md.S.scale(cp.Exact.const(s.Rational(1,4)),md.S.add(*(f(pol) for f in rotations)))
        def diff(pol):return ext_apply(M,pol)
        def prime(pol):return clean({k:s.diff(v,sm.T) for k,v in pol.items()})
        corrected=difference(D,*edgeF)
        result={"segment":seg,"ordinary":D,"marked":B,"ordinary_graft_quartic":edgeF[0],
                "ordinary_graft_cubic":edgeF[1],"marked_graft_quartic":edgeJ[0],"marked_graft_cubic":edgeJ[1]}
        ordinary_closure=diff(corrected)
        result["ordinary_closure"]=ordinary_closure
        print(seg,"ordinary raw / both grafts / closure",len(D),*(len(g) for g in edgeF),len(ordinary_closure),flush=True)
        F=ext_apply(K,corrected); ordinary_class=difference(corrected,diff(F))
        corrected_mark=difference(B,prime(F),*edgeJ)
        J=ext_apply(K,corrected_mark);marked_class=difference(corrected_mark,diff(J))
        result.update(ordinary_remainder=ordinary_class,marked_closure=diff(corrected_mark))
        assert not ordinary_closure and not ordinary_class, (seg, "ordinary quartic identity")
        assert not result["marked_closure"], (seg, "marked quartic identity")
        finite = {k:s.integrate(v,(sm.T,0,sm.T)) for k,v in marked_class.items()}
        assert not diff(finite)
        F = clean({k:F.get(k,0)+finite.get(k,0) for k in set(F)|set(finite)})
        assert not difference(D,diff(F),*edgeF)
        assert not difference(B,diff(J),prime(F),*edgeJ)
        assert not J, (seg, "nonzero quartic marked primitive at zero momentum")
        result.update(F=F,J=J,finite_action_variation_integrated=finite)
        def rows(v):return [[md.describe(k),str(x)] for k,x in sorted(v.items())]
        print(seg,"ordinary remainder / marked closure",len(ordinary_class),len(result["marked_closure"]),
              "quadratic and cubic insertions included",flush=True)
        results.append({k:(rows(v) if isinstance(v,dict) else v) for k,v in result.items()})
    for name,records in (("four_field_cuts",parents),("four_field_local",results)):
        with gzip.GzipFile(str(HERE/"data"/(name+".jsonl.gz")),"wb",mtime=0) as fp:
            for r in records:fp.write((json.dumps(r,separators=(",",":"))+"\n").encode())


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("work",type=Path);run(p.parse_args().work)
