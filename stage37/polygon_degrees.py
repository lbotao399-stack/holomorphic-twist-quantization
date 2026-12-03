"""Count the maximum momentum degree along every projected polygon Wick chain."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
import gzip
import json
from standard_polygons import HERE, old

cp, qp, mc = old.CP, old.QP, old.MC
q,b,c = (cp.ring.BASE[n:n+4] for n in (0,4,8))
zero = (0,)*4


def modes(legs, vectors, colours):
    md = cp.LoopModes({k:zero for k in ("k1","k2")}, {p:zero for p in legs}, colours)
    for k,v in vectors.items():
        md.momS[k] = v
        md.momS["-"+k] = tuple(-x for x in v)
        md.mom[k] = tuple(cp.ring.from_sym(x) for x in v)
        md.mom["-"+k] = tuple(-x for x in md.mom[k])
    return md


def maxdegree(value):
    return max(sum(k[:12]) for part in (value.a,value.b) for k in part.t)


@lru_cache(None)
def vertex(group):
    # p1 and p2 go through the external projector, p3 and p4 are raw gluons.
    legs = tuple(dict.fromkeys((*group,"p1","p2")))
    colours = {p:(10+i,11+i) for i,p in enumerate(group)}
    colours.update({p:(0,0) for p in legs if p not in group})
    colours.update(k1=(10,3),k2=(10+len(group),3))
    vectors = {"k1":q, "k2":tuple(i-j for i,j in zip(q,c)), group[0]:c}
    if len(group)==2:
        # The four-field action has no derivatives. Both independent momenta
        # enter only through the two exterior projectors.
        vectors.update({group[0]:b,group[1]:c,"k2":tuple(x-y-z for x,y,z in zip(q,b,c))})
    md=modes(legs,vectors,colours)
    fields=("-k1","k2",*group)
    base=old.vertex_of(md,fields) if len(group)==1 else old.quartic_of(md,fields)
    if len(group)==2: assert all(maxdegree(v)==0 for v in base.values())
    if "p1" in group or "p2" in group: base=qp.projector(md)(base)
    out=defaultdict(dict)
    for m,v in base.items():
        f={md.modes[i//mc.NP]:i%mc.NP for i in m}
        ext=tuple(f[p] for p in group)
        if any(k not in qp.LETTER_REP.values() if p in ("p1","p2") else k>=4 for p,k in zip(group,ext)):
            continue
        out[f["-k1"]][(f["k2"],ext)] = maxdegree(v)
    return out


def propagators():
    md=modes((),{"k1":q},{"k1":(0,3),"k2":(1,3)})
    e=md.edge("k1")
    d=md.S.derivation(md.lifted(qp.DATA,"G0",["k1","-k1"])[0],1)
    terms = {"P":defaultdict(dict),"K":defaultdict(dict)}
    for i,j in product(range(mc.NP),repeat=2):
        m=(md.idx["k1"]*mc.NP+i,md.idx["-k1"]*mc.NP+j)
        h={m:old.Exact.const(1)}
        for kind,v in (("P",mc.physical_propagator(md,e,d,h)),("K",e.laplacian(1)(h))):
            if v: terms[kind][i][j]=maxdegree(v[()])
    return terms


@lru_cache(None)
def ends(letter,quadratic):
    if quadratic:
        return {mu:0 for mu in range(4) if any(row[mu] for row in old.SPLUS)}
    md=modes((),{"k1":q},{"k1":(0,3),"k2":(1,3)})
    return {m[0]%mc.NP:maxdegree(v) for m,v in md.letter(letter,"k1","").items()}


def degree(row,cut,prop):
    # The bound is taken over each ordered field chain, before cancellations.
    # Replacing the two momenta of a source by independent vectors preserves
    # an upper bound even when the two factors lie on the same matrix trace.
    groups=row["groups"];left,right=row["input"]
    pool=ends(left,bool(row["left_curvature"]))
    for index,group in enumerate(groups):
        new={};factor=vertex(tuple(group));edge=prop["K" if index==cut else "P"]
        for k,a in pool.items():
            for i,b in edge.get(k,{}).items():
                for (j,_),c in factor.get(i,{}).items():
                    new[j]=max(new.get(j,-100),a+b+c)
        pool=new
    last=ends(right,bool(row["right_curvature"]));edge=prop["K" if len(groups)==cut else "P"]
    return max((a+b+last[j] for k,a in pool.items() for j,b in edge.get(k,{}).items() if j in last),default=None)


def main():
    prop=propagators();records=[];counts=Counter()
    for row in map(json.loads,gzip.open(HERE/"data/standard_polygons.jsonl.gz","rt")):
        es=row["edges"];bounds=[degree(row,j,prop) for j in range(len(es))]
        vals=[d-2*(len(es)-3) if d is not None else None for d in bounds]
        counts.update(vals)
        for lab,d in zip(es,vals):
            if any(v!="0" for _,v in row["cut"][lab].values()):
                assert d is not None and d>=0, (row["input"],lab,d)
        records.append([row["input"],row["boundary"],row["groups"],row["left_curvature"],row["right_curvature"],vals])
    with gzip.GzipFile(str(HERE/"data/polygon_momentum_degrees.jsonl.gz"),"wb",mtime=0) as fp:
        for r in records:fp.write((json.dumps(r,separators=(",",":"))+"\n").encode())
    print(counts)


if __name__ == "__main__":
    main()
