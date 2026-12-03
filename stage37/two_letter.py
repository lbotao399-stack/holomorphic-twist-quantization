"""Planar two-loop two-site Wick graphs with two projected outputs.

Generate every bridgeless tadpole-free internal multigraph of valences
(4,0), (2,1), (0,2) in cubic/quartic vertices. Source sites, the spectator
and the two outputs are ordered. Isomorphic coloured ribbon embeddings are
identified before evaluating the kernels.
"""
from collections import Counter
from itertools import combinations,permutations,product
from pathlib import Path
import argparse
import json
import sys

import sympy as s

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage31/twoloop"))
import topologies as TP

def diagrams(arity=2, tadpoles=False, spectator=None):
    if spectator not in (None, "left", "right"):
        raise ValueError("unknown spectator position")
    attachments = 2 if spectator is None else 1
    for n4 in range((4+attachments-arity)//2+1):
        n3=4+attachments-arity-2*n4
        vertices=[f"a{i}" for i in range(n3)]+[f"w{i}" for i in range(n4)]
        val={v:3 if v.startswith("a") else 4 for v in vertices}
        pairs=list(combinations(vertices,2))
        if tadpoles:pairs += [(v,v) for v in vertices if val[v]==4]
        seen=set()
        for positions in product(vertices,repeat=arity+attachments):
            spokes = positions[:arity]
            if spectator == "left":
                e1,e2 = "O",positions[-1]
            elif spectator == "right":
                e1,e2 = positions[-1],"O"
            else:
                e1,e2 = positions[-2:]
            deg={v:val[v]-spokes.count(v)-(v==e1)-(v==e2) for v in vertices}
            def fill(i,edges):
                if i==len(pairs):
                    if not any(deg.values()):
                        yield list(edges)
                    return
                u,v=pairs[i]
                for n in range(1+(deg[u]//2 if u==v else min(deg[u],deg[v]))):
                    deg[u]-=n;deg[v]-=n
                    yield from fill(i+1,edges+[(u,v)]*n)
                    deg[u]+=n;deg[v]+=n
            for edges in fill(0,[]):
                if TP.has_bridge(["O"]+vertices,edges+[("O",v) for v in spokes]):
                    continue
                renamings=(dict(zip(vertices,p+q)) for p,q in product(permutations(vertices[:n3]),permutations(vertices[n3:])))
                key=min((tuple(rn[v] for v in spokes),rn.get(e1,e1),rn.get(e2,e2),tuple(sorted(tuple(sorted((rn[u],rn[v]))) for u,v in edges))) for rn in renamings)
                if key in seen:
                    continue
                seen.add(key)
                counter=Counter()
                def dart(v):
                    d=(v,counter[v]);counter[v]+=1
                    return d
                matching=[(("O",f"X{i}"),dart(v)) for i,v in enumerate(spokes)]+[(dart(u),dart(v)) for u,v in edges]
                G=dict(n3=n3,n4=n4,inter=vertices,val=val,matching=matching,ext={"E":e1,"E'":e2},key=key)
                # Double-line assignments with fixed outer colours differ only by
                # permutations of the inner faces, parallel edges and equal vertices.
                if spectator:
                    source = [("O",f"X{i}") for i in range(arity)]
                    if spectator == "left":
                        source.insert(0, ("O","E"))
                    else:
                        source.append(("O","E'"))
                    G["source_order"] = source + [("O","Z")]
                ribbon=set()
                for emb in TP.embeddings(G):
                    def signature(swap):
                        def color(d):
                            return tuple((7-j if swap and j in (3,4) else j) for j in emb["colour"][d])
                        sig=[]
                        for v,ds in emb["orders"].items():
                            cyclic=[(str(d[1]) if v=="O" or d[1] in ("E","E'") else "",color(d)) for d in ds]
                            sig.append((v[0],min(tuple(cyclic[i:]+cyclic[:i]) for i in range(len(ds)))))
                        return tuple(sorted(sig))
                    sig=min(signature(False),signature(True))
                    if sig not in ribbon:
                        ribbon.add(sig)
                        yield G,emb

def manifest(G,emb):
    return dict(vertices=G["val"],edges=G["matching"],external=G["ext"],
                orders=emb["orders"],colours={str(k):v for k,v in emb["colour"].items()})

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--scan",nargs="*",type=int)
    p.add_argument("--word",default="bb",choices=["bb","cb","cc","gg"])
    p.add_argument("--segment",default=1,type=int)
    p.add_argument("--dest",type=Path,default=HERE)
    a=p.parse_args()
    gs=list(diagrams())
    (HERE/"two_letter_topologies.json").write_text(json.dumps([manifest(G,e) for G,e in gs],separators=(",",":"))+"\n")
    print("ribbon graphs",len(gs),Counter((G["n3"],G["n4"]) for G,_ in gs),flush=True)
    if a.scan is None:
        return
    import marked_fan as mf
    sm,ml,gr=mf.SM,mf.ML,mf.GR
    from fractions import Fraction
    # Independent rational loop and external coordinates. This is a numerator check.
    p1,p2,loops=sm.point_data("planeD")
    loops=[tuple(s.sympify(v).subs(sm.DELTA,s.Rational(2,5)) for v in line) for line in loops]
    par=s.Rational(3,11)
    keys=ml.install(a.segment,par,"twosite_scan_")
    a.dest.mkdir(parents=True,exist_ok=True)
    for i in a.scan or range(len(gs)):
        G,emb=gs[i]
        path=a.dest/f"twoletter_{a.word}_{a.segment}_{i}.json"
        if path.exists():
            continue
        # Two chords complementary to a spanning tree fix a unique routing.
        vertices=["O"]+G["inter"]
        edges=[(u[0],v[0]) for u,v in G["matching"]]
        pair=next(c for c in combinations(range(len(edges)),2) if TP.connected(vertices,[e for j,e in enumerate(edges) if j not in c]))
        graph=gr.Graph(G,emb,dict(zip(pair,loops)),p1,p2,keys=())
        md=graph.md
        op,_=graph.operator(tuple(a.word),dots=("",""))
        kernels={}
        for lab in graph.labels:
            E=graph.E[lab]
            d,r,m=[ml.derivation(md,k,lab,parity) for k,parity in zip(keys,(1,1,0))]
            kernels[lab]={"P":ml.op_P(md,E,d),"R":ml.op_P(md,E,r),"Pp":ml.op_Pprime(md,E,m),"K":ml.op_cut(md,E)}
        seq=sm.application_order(graph)
        vals={}
        for c,m in product(graph.labels,repeat=2):
            ops={e:kernels[e]["P"] for e in seq}
            if c==m:
                ops[c]=kernels[c]["R"]; sign=-1
            else:
                ops[c]=kernels[c]["K"];ops[m]=kernels[m]["Pp"]
                sign=(-1)**(seq.index(m)<seq.index(c))
            vals[c+"/"+("R" if c==m else m)]=str(sign*graph.sign*mf.sparse_sum(graph,op,ops))
        path.write_text(json.dumps(dict(graph=i,word=a.word,output="bb",segment=a.segment,t="3/11",loop_chords=pair,values=vals))+"\n")
        print(i,sum(v!="0" for v in vals.values()),flush=True)

if __name__=="__main__":
    main()
