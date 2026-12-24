#!/usr/bin/env python3
"""Full barred numerator shards for the incoming and outgoing Ward partners."""
import argparse
import json
from pathlib import Path
import numpy as np
from replay_outgoing_charged import rigid_full, gauge_full, MD, R
from importlib.machinery import SourceFileLoader
G=SourceFileLoader("barred_numerator",str(Path(__file__).with_name(
    "replay-open-derivative-barred-numerator-probe.py"))).load_module()
F=G.local("replay-open-derivative-antifield-incoming")

def work():
    for part in ("plain","connection"):
        ext, rows=G.configs(part)
        for src,seq in rows:
            yield part,ext,src,seq,("partial" if part=="plain" else part)
    gs=tuple(map(G.A.barred,(G.A.R.R.g3,G.A.R.R.g4)))
    for place in ("source","bulk"):
        typ=F.relative_sources(place=="source")
        extra=F.rigid_vertex() if place=="bulk" else None
        for seq in G.L.sequences(gs,2,extra=extra):
            for name,src in typ.items():
                yield f"anti-{place}-{name}",F.ext,src,seq,"antifield"
    for part in ("rigid","gauge"):
        extra=MD.mixing() if part=="gauge" else None
        src=rigid_full() if part=="rigid" else gauge_full()
        ext=[(f,j,c) for j,(f,c) in enumerate(zip(("L","V","V"),"CDE"))]
        for seq in G.L.sequences(R.R.ORD,2,extra=extra):
            yield part,ext,src,seq,part

def main():
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--sample",type=int,choices=(0,1),required=True)
    p.add_argument("--family",nargs="+")
    p.add_argument("--length",type=int,nargs="+",default=[3,4])
    args=p.parse_args()
    mom=np.array(G.SAMPLES[args.sample])
    args.out.mkdir(parents=True,exist_ok=True)
    for part,ext,src,seq,mode in work():
        if len(seq)+1 not in args.length or (args.family and part not in args.family):
            continue
        if sum(v.order for v in seq)> (2 if part in ("rigid","gauge") else 3):
            continue
        key="-".join([part,str(args.sample),*(v.name for v in seq)])
        dest=args.out/(key+".json")
        if dest.exists():
            continue
        ring=G.Ring(ext,mom,mode)
        ring.run(src,seq,ext,order=3)
        data=[]
        for routing,graphs in sorted(ring.data.items()):
            for (names,placement),tensor in sorted(graphs.items()):
                terms=[[list(k),str(G.L.num(v))] for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                if terms:
                    data.append([routing,names,placement,terms])
        temp=dest.with_suffix(".tmp")
        temp.write_text(json.dumps(data,indent=0)+"\n")
        temp.replace(dest)
        print(key,len(data),sum(len(r[3]) for r in data),flush=True)

if __name__=="__main__":
    main()
