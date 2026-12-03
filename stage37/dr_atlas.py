"""Canonical field-decorated BMHV diagrams and a map from every Wick row.

Only equally named interaction vertices and unlabelled internal parallel
lines may be permuted. The distinguished source and external leg order are fixed.
The full slot-level incidence, including signs via the engine, stays in the archive.
"""
import argparse
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations,product
import gzip,json
from pathlib import Path
import dr_ghost as dr

HERE=Path(__file__).resolve().parent

@lru_cache(None)
def sortings(names):
    groups=defaultdict(list)
    for i,n in enumerate(names[1:],1):
        groups[n].append(i)
    return [tuple([0]+list(sum(p,()))) for p in product(*(permutations(groups[n]) for n in sorted(groups)))]

def canonical(row,term_lut):
    names=tuple(row['vertices']);terms=[term_lut[n] for n in names]
    edges=[]
    for (i,si),(j,sj) in row['edges']:
        a,b=terms[i].slots[si],terms[j].slots[sj]
        f=a.f
        if {f,b.f}=={'c','cb'}:
            if f=='cb':
                i,j=j,i
            edges.append((i,j,'c'))
        else:
            assert f==b.f and a.hat==b.hat
            edges.append((i,j,f+('h' if a.hat else '')))
    external=tuple(sorted((k,i,terms[i].slots[s].f) for (i,s),k in row['external']))
    best=None
    for order in sortings(names):
        ix={n:i for i,n in enumerate(order)}
        pairs=tuple(sorted((ix[i],ix[j],f) if f=='c' or ix[i]<=ix[j] else (ix[j],ix[i],f) for i,j,f in edges))
        ex=tuple((k,ix[i],f) for k,i,f in external)
        value=(tuple(names[i] for i in order),pairs,ex)
        if best is None or value<best:
            best=value;mapping=ix
    return best,mapping

@lru_cache(maxsize=8192)
def forest_edges(names,endpoints,attachments):
    # Dummy local slot numbers preserve the line order, incidence and source.
    from types import SimpleNamespace
    import eng2
    slots=Counter()
    def half(v):
        i=slots[v];slots[v]+=1;return (v,i)
    es=[(half(a),half(b)) for a,b in endpoints]
    ext={half(v):k for k,v in attachments}
    ts=[SimpleNamespace(name=n,slots=[None]*slots[i],mom_slots=[0] if n.startswith("mix_") else [],hat_mom=[])
        for i,n in enumerate(names)]
    mom,L=eng2.route(ts,es,ext,2)
    _,cls,kind=eng2.theta_basis(es,mom,2,L,ts)
    inner=[(name,subset) for name,_,subset in eng2.scheme_maps(kind) if subset is not None]
    if kind=="theta":
        inner.append(("ct_ac_scaleless",{0,2}))
    return [(name,tuple(j for j in range(len(es)) if cls[j] in subset)) for name,subset in inner]

def quotient(key,inside,ids):
    names,edges,ext=key
    vertices={k for j in ids for k in edges[j][:2]}
    special=0 in vertices or any(names[k].startswith("D0_") for k in vertices)
    old_to_new={v:0 for v in vertices}
    keep=[v for v in range(len(names)) if v not in vertices]
    order=sorted(keep,key=lambda i:(names[i],i))
    old_to_new.update({v:j for j,v in enumerate(order,1)})
    label="counterterm_finite" if special else "counterterm_pole"
    if inside=="ct_ac_scaleless":
        label+="_scaleless"
    labels=tuple([label]+[names[v] for v in order])
    links=[]
    for j,(a,b,f) in enumerate(edges):
        if j in ids:continue
        a,b=old_to_new[a],old_to_new[b]
        links.append((a,b,f) if f=="c" or a<=b else (b,a,f))
    return (labels,tuple(sorted(links)),tuple((k,old_to_new[v],f) for k,v,f in ext))

def catalogue(spec):
    counts=Counter(); maps=[];forests=defaultdict(set);qset=set(); row_forests=[]
    for (word,path) in spec:
        lookup={t.name:t for v in (*dr.operators(word),*dr.vertices()) for t in v.terms}
        with gzip.open(path,'rt') as fd:
            for line in fd:
                row=json.loads(line);key,ix=canonical(row,lookup)
                counts[(word,key)]+=1;maps.append((word,key))
                endpoints=tuple((a[0],b[0]) for a,b in row['edges'])
                at=tuple(sorted((k,v) for (v,_),k in row['external']))
                # Match the raw lines to sorted canonical edges, preserving parallel lines.
                old_to_edge={};used=set()
                for j,((a,si),(b,sj)) in enumerate(row['edges']):
                    av=lookup[row['vertices'][a]].slots[si];bv=lookup[row['vertices'][b]].slots[sj]
                    u,v=ix[a],ix[b]
                    if {av.f,bv.f}=={'c','cb'}:
                        if av.f=='cb':u,v=v,u
                        f='c'
                    else:
                        u,v=sorted((u,v));f=av.f+('h' if av.hat else '')
                    ind=next(k for k,e in enumerate(key[1]) if e==(u,v,f) and k not in used)
                    used.add(ind);old_to_edge[j]=ind
                fq=[]
                for name,raw_ids in forest_edges(tuple(row['vertices']),endpoints,at):
                    ids=tuple(sorted(old_to_edge[j] for j in raw_ids))
                    q=quotient(key,name,ids);qset.add(q)
                    forests[word,key].add(q);fq.append((name,raw_ids,q))
                row_forests.append(fq)
    keys=sorted(counts);idx={k:i for i,k in enumerate(keys)};qs=sorted(qset);qi={k:i for i,k in enumerate(qs)}
    diagrams=[dict(word=w,vertices=k[0],edges=k[1],external=k[2],multiplicity=counts[(w,k)],
        forests=sorted(qi[q] for q in forests[(w,k)])) for w,k in keys]
    return (diagrams,[idx[k] for k in maps],
        [dict(vertices=n,edges=e,external=ext) for n,e,ext in qs],
        [[[name,ids,qi[q]] for name,ids,q in fs] for fs in row_forests])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+',help='word=archive prefix')
    a=p.parse_args()
    spec=[(w,HERE/(n+'_wick.jsonl.gz')) for w,n in (v.split('=') for v in a.names)]
    rows,ids,forests,where=catalogue(spec)
    print('rows',len(ids),'decorated diagrams',len(rows),Counter(r['word'] for r in rows),flush=True)
    with gzip.open(HERE/'dr_catalogue.json.gz','wt') as out:
        json.dump(dict(sources=a.names,diagrams=rows,wick_to_diagram=ids,forests=forests,wick_forests=where),out,separators=(',',':'))
