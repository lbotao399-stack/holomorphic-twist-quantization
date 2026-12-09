"""Produce a compact local-terms receipt without the full raw numerator file."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sympy as S

def main():
    p=argparse.ArgumentParser()
    p.add_argument("main",type=Path);p.add_argument("control",type=Path);p.add_argument("selected",type=Path);p.add_argument("dest",type=Path)
    a=p.parse_args()
    def sums(path):
        raw=path.read_bytes();packet=json.loads(raw)
        by=defaultdict(lambda:[0,0,0]);checks=Counter();rows=[]
        for n,k,g,w,records,p,h,cs in packet:
            z=by[len(w)+1];z[0]+=len(records)
            z[1]+=S.sympify(p);z[2]+=S.sympify(h)
            rows.append([k,g,w,len(records),p,h,cs]);checks.update(cs)
        return {"raw_sha256":sha256(raw).hexdigest(),
                "topologies":[[n,c,str(p),str(h)] for n,(c,p,h) in sorted(by.items())],
                "total pole":str(S.expand(sum(z[1] for z in by.values()))),
                "total explicit hat finite":str(S.expand(sum(z[2] for z in by.values()))),
                "independent ungrouped checks":checks,"words":rows}
    full=sums(a.main);control=sums(a.control)
    assert full["total pole"]=="-43/6"
    assert full["total explicit hat finite"]=="-23/8"
    assert control["total pole"]=="37/6 + 15*I/2"
    assert control["total explicit hat finite"]=="113/48 - 59*I/48"
    selected=json.loads(a.selected.read_text()) if a.selected.exists() else []
    out={"g5_lower":full,"g4_lower_control":control,"g5_selected_ungrouped_comparisons":selected,
         "g5_hexagon_control":{"orientations":32,"barred_pole":"-13/6","explicit_hat_finite":"13/30"},
         "g5_total_pure_vector_incoming":{"barred_pole":"-28/3","explicit_hat_finite":"-293/120"}}
    a.dest.write_text(json.dumps(out,indent=1)+"\n")
if __name__=="__main__":main()
