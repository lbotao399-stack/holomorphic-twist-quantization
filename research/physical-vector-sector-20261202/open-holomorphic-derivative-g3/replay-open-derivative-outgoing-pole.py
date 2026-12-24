#!/usr/bin/env python3
"""Physical BMHV ordinary UV pole of the open first-derivative outgoing partner."""
import argparse
import importlib.util
import json
from pathlib import Path
from replay_outgoing_charged import rigid_full, gauge_full, MD, R, L, B

base=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("relative_jets",base/"reintegrate-relative-general-jets.py")
P=importlib.util.module_from_spec(spec)
spec.loader.exec_module(P)

def pole_only(store):
    return {lab:{ck:{e:{0:h[0]} for e,h in es.items() if 0 in h}
                 for ck,es in entries.items()} for lab,entries in store.items()}

# A physical ordinary pole has no hatted numerator contraction. Avoid doing
# UV work on such terms, but leave Wick attachments and external transfer intact.
class PoleMixin:
    def uv(self,tensor,hat_rank):
        if hat_rank:
            return {}
        return super().uv(tensor,hat_rank)

class ShiftedPole(PoleMixin,P.Shifted):
    pass

class TaylorPole(PoleMixin,B.Engine):
    def uv(self,tensor,hat_rank):
        return {} if hat_rank else R.uv_scaled(self,tensor,hat_rank)

def run(mode,method,dest,checkpoint,selected=(),hat_local=False):
    src=gauge_full() if mode=="gauge" else rigid_full()
    extra=MD.mixing() if mode=="gauge" else None
    if method=="taylor":
        R.enable_scaled_angular()
    ext=P.EXT
    data={}
    seen=set()
    for seq in L.sequences(R.R.ORD,2,extra=extra):
        if sum(v.order for v in seq)>2:
            continue
        key="|".join(v.name for v in seq)
        if selected and key not in selected:
            continue
        assert key not in seen
        seen.add(key)
        tag = "hat-" if hat_local else ""
        saved=checkpoint/f"{tag}{mode}-{method}-{key.replace('|','_') or 'empty'}.json" if checkpoint else None
        if saved and saved.exists():
            lines=json.loads(saved.read_text())
        else:
            if method=="taylor":
                ring=L.P.PDRing(MD.Model,(B.Engine if hat_local else TaylorPole)(3,2))
            else:
                ring=P.Ring(MD.Model,(P.Shifted if hat_local else ShiftedPole)(3,2))
            ring.run(src,seq,ext,order=3)
            item = "fin" if hat_local else "pole"
            raw = L.store_to_polys(ring.store if hat_local else pole_only(ring.store),ext)
            lines = {graph:{c:entry[item] for c,entry in row.items() if entry[item]!="0"}
                     for graph,row in raw.items()}
            lines = {graph:row for graph,row in lines.items() if row}
            if saved:
                saved.with_suffix(".tmp").write_text(json.dumps(lines,indent=0)+"\n")
                saved.with_suffix(".tmp").replace(saved)
        if lines:
            print(key,len(lines),sum(map(len,lines.values())),flush=True)
        data.update({key+" :: "+graph:row for graph,row in lines.items()})
    dest.with_suffix(".tmp").write_text(json.dumps(data,indent=0)+"\n")
    dest.with_suffix(".tmp").replace(dest)
    print("enumerated",len(seen),"sequences;",len(data),"graphs;",sum(map(len,data.values())), "poles",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=("rigid","gauge"))
    p.add_argument("method",choices=("taylor","simplex"))
    p.add_argument("dest",type=Path)
    p.add_argument("--checkpoint",type=Path)
    p.add_argument("--sequence",action="append",help="Only the given ordered sequence; repeatable")
    p.add_argument("--hat-local", action="store_true", help="Extract the local finite term proportional to the explicit hatted trace")
    a=p.parse_args()
    if a.checkpoint:
        a.checkpoint.mkdir(parents=True,exist_ok=True)
    run(a.mode,a.method,a.dest,a.checkpoint,a.sequence,a.hat_local)
