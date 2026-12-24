"""Add the two-source and spectator cuts on each cyclic boundary."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
import gzip,json
import sympy as s
from polygon_degrees import HERE,cp,mc,modes,qp


def check_free_legs():
    p=cp.holo(*cp.ring.BASE[4:6]);q=cp.holo(*cp.ring.BASE[6:8])
    md=modes(("p1","p2"),{"p1":p,"p2":q},
             {"k1":(1,3),"k2":(2,3),"p1":(1,2),"p2":(2,3)})
    proj=qp.projector(md)
    checks=[]
    for lab in ("p1","p2"):
        for X in qp.LETTER_REP:
            mon=proj(md.letter(X,lab,""))
            mono=(md.idx[lab]*mc.NP+qp.LETTER_REP[X],)
            kept={k:v.sym() for k,v in mon.items() if k[0]%mc.NP in qp.LETTER_REP.values()}
            assert set(kept)=={mono} and not kept[mono].free_symbols
            checks.append(str(kept[mono]))
        for row in cp.SPLUS:
            mon=proj({(md.idx[lab]*mc.NP+i,):qp.Exact.const(v) for i,v in enumerate(row) if v})
            assert not any(k[0]%mc.NP in qp.LETTER_REP.values() and v for k,v in mon.items())
    return checks


def main():
    checks=check_free_legs()
    rows=list(map(json.loads,gzip.open(HERE/"data/standard_spectators.jsonl.gz","rt")))
    degs=list(map(json.loads,gzip.open(HERE/"data/polygon_momentum_degrees.jsonl.gz","rt")))
    counts=Counter(d for row in degs for d in row[-1])
    assert counts=={None:3280,0:1050}
    sums=defaultdict(lambda:defaultdict(int));reverse={}
    for r in rows:
        pair=" ".join(r["input"]);bd="".join(x[-1] for x in r["boundary"])
        reverse[(pair,bd,r["spectator_side"],len(r["spectator"]),tuple(map(len,r["groups"])))]=r["cut"]
        for mon in r["cut"].values():
            for k,(_,v) in mon.items():
                if v!="0":
                    a,b,mu,nu=k.split();sums[pair,bd][k]+=expr(v)/3**((a=="be")+(b=="be"))
    for (pair,bd,side,n,size),cut in reverse.items():
        other=reverse[pair,bd.translate(str.maketrans("34","43")),side,n,size]
        for e,mon in cut.items():
            assert {" ".join([a,b,v,u]):vals for k,vals in mon.items() for a,b,u,v in [k.split()]}==other[e]
    two=json.loads((HERE/"standard_totals.json").read_text())["totals"]
    totals={};spectators={}
    for pair,d in two.items():
        totals[pair]={};spectators[pair]={}
        for bd,values in d.items():
            x=sums[pair,bd];spectators[pair][bd]={k:str(s.factor(v)) for k,v in x.items() if v.expand()}
            terms={k:s.factor(expr(values.get(k,"0"))+x.get(k,0)) for k in set(values)|set(x)}
            totals[pair][bd]={k:str(v) for k,v in sorted(terms.items()) if v}
    report=dict(degree_bounds={"empty_chain":counts[None],"zero":counts[0]},
        projected_spectator_coefficients=checks,spectator_graphs=len(rows),
        spectator_cuts=sum(len(r["edges"]) for r in rows),spectator_exchange_pairs=len(reverse)//2,
        nonzero_spectator_field_coefficients=sum(v!="0" for r in rows for mon in r["cut"].values() for _,v in mon.values()),
        spectator_totals=spectators,combined_totals=totals)
    (HERE/"polygon_checks.json").write_text(json.dumps(report,indent=1)+"\n")
    print({k:v for k,v in report.items() if "totals" not in k})
    print("bb 1234",totals["b b"]["1234"])


@lru_cache(None)
def expr(v):return s.sympify(v)

if __name__=="__main__":main()
