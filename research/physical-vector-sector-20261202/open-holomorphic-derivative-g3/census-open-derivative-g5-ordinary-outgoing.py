#!/usr/bin/env python3
"""Physical outgoing rigid and gauge vertex census for the relative insertion."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()

R=load("replay-open-derivative-g4-ordinary-outgoing-rigid")
G=load("replay-open-derivative-g4-ordinary-outgoing-gauge")

def settings(g,flip):
    if g<=4:
        return R.settings(g,flip)
    mom,pol,colors=R.V.R.settings(g)
    p=(0,2,1,3,4) if flip else tuple(range(g))
    return np.array(mom)[list(p)],np.array(pol)[list(p)],tuple(colors[:2])+tuple(colors[j+2] for j in p)

def vertices_and_source(family):
    md=R.G.P.MD
    re=R.G.P.R
    vs={"gg":md.gaugino_gluon(),"gh":md.ghost_gluon(),"3g":re.R.g3,"4g":re.R.g4}
    if family=="rigid":return vs,R.G.P.rigid_full()
    assert family=="gauge"
    vs["mix"]=md.mixing()
    return vs,R.G.P.gauge_full()

def jobs(g,family):
    vs,src=vertices_and_source(family)
    for seq in R.G.G.L.sequences(tuple(v for k,v in vs.items() if k!="mix"),g-1,extra=vs.get("mix")):
        order=g-sum(v.order for v in seq)
        if len(seq)<(2 if family=="gauge" else 1) or order<1:continue
        n=g+2-sum(len(v.terms[0].slots)-2 for v in seq)
        if any(t.order==order and len(t.slots)==n for t in src.terms):
            yield tuple(next(k for k,v in vs.items() if v is x) for x in seq),order,n

def species_paths(vs,src,word,p,n,g,allow_duplicate):
    seq=(tuple(t for t in src.terms if t.order==p and len(t.slots)==n),*(vs[z].terms for z in word))
    def pairs(terms):
        out=set()
        for t in terms:
            ss=tuple(s.f for s in t.slots)
            for a,b in permutations(range(len(ss)),2):
                exterior=tuple(sorted(ss[i] for i in range(len(ss)) if i not in (a,b)))
                if set(exterior)<={"V","L"} and exterior.count("L")<2:
                    out.add((ss[a],ss[b],exterior.count("L"),len(exterior)))
        return out
    def line(a,b):
        # This deliberately allows all hat assignments: it is a necessary
        # species filter, not a numerator or evanescence assertion.
        return (a==b and a in ("V","L")) or {a,b}=={"c","cb"}
    out=set()
    for left,right,l,m in pairs(seq[0]):
        live={(right,l,m,(m,))}
        for term in seq[1:]:
            live={(b,i+u,j+v,run+(v,)) for a,b,u,v in pairs(term)
                  for r,i,j,run in live if i+u<=1 and j+v<=g and line(r,a)}
        for right,l,m,run in live:
            if l==1 and m==g and line(right,left):
                zeros=tuple(i for i,x in enumerate(run) if not x)
                # A zero at the insertion does not repeat a stored loop
                # route; a zero at a later vertex does.
                reps=tuple(i for i in zeros if i)
                assert len(reps)<=allow_duplicate,(word,p,n,run)
                out.add(run)
    return sorted(out)

def main():
    ap=ArgumentParser()
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    mom,_,_=settings(5,False)
    mm=tuple(map(tuple,mom.tolist()))
    assert len({(0,0,0,0)}|{tuple(sum(mm[j][k] for j in range(5) if i>>j&1) for k in range(4))
                                 for i in range(1,32)})==32
    cert={}
    for f,old in (("rigid",R),("gauge",G)):
        for g in (3,4):
            assert list(jobs(g,f))==[q[2:] for q in old.jobs(g,False)]
        vs,src=vertices_and_source(f)
        assert all(t.order>=1 for t in src.terms)
        assert all(t.order==len(t.slots)-2 for t in src.terms),(f,Counter((t.order,len(t.slots)) for t in src.terms))
        rows=[]
        for word,p,n in jobs(5,f):
            paths=species_paths(vs,src,word,p,n,5,int(f=="gauge"))
            rows.append([word,p,n,paths])
        assert rows and any(q[3] for q in rows)
        assert all(r[0]>0 for q in rows for r in q[3]),f
        n_live=Counter((len(q[0])+1,len(q[0])+1-sum(x==0 for x in r[1:]))
                       for q in rows for r in q[3])
        cert[f]={"order_three_and_four_ordered_census_checks":[len(list(jobs(g,f))) for g in (3,4)],
                 "candidate_words_by_original_count":dict(sorted(Counter(len(r[0])+1 for r in rows).items())),
                 "species_allowed_words_by_original_count":dict(sorted(Counter(len(r[0])+1 for r in rows if r[3]).items())),
                 "species_allowed_profiles_by_original_and_distinct_count":[[n,m,c] for (n,m),c in sorted(n_live.items())],
                 "rows":rows}
    d={"scope":"Outgoing curvature representative, before color, Lorentz, and Wick weights.",
       "external_momenta":mom.tolist(),"subsets_nonexceptional":31,"census":cert}
    a.out.write_text(json.dumps(d,indent=2)+"\n")
    print(sha256(a.out.read_bytes()).hexdigest())
    for f,r in cert.items():print(f,{k:v for k,v in r.items() if k!="rows"})

if __name__=="__main__":main()
