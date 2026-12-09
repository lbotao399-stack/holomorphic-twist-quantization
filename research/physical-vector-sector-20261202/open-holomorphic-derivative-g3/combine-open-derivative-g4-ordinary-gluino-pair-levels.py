#!/usr/bin/env python3
"""Add the lower two-gluino partners to the previously verified partial sum."""
import argparse,json
from importlib.machinery import SourceFileLoader
from pathlib import Path
H=Path(__file__).resolve().parent
V=SourceFileLoader("vector_levels",str(H/"combine-open-derivative-g4-ordinary-vector-levels.py")).load_module()

def main():
    a=argparse.ArgumentParser()
    a.add_argument("prior",type=Path)
    a.add_argument("pair_lower",type=Path)
    a.add_argument("dest",type=Path)
    args=a.parse_args()
    prior,now=(json.loads(p.read_text()) for p in (args.prior,args.pair_lower))
    vals={key:row["total"] for key,row in now["channels"].items()}
    assert set(vals)=={"slot-1","slot-2","slot-3"}
    ll=V.add(V.numbers(row) for row in vals.values())
    joined=V.add([V.numbers(prior["combined_incoming_partial"]),V.numbers(ll)])
    out={"two_gluino_lower_total":ll,"combined_incoming_partial":joined}
    args.dest.write_text(json.dumps(out,indent=2)+"\n")
    for k,r in out.items():print(k,{k:v for k,v in r.items() if k!="barred_finite"})

if __name__=="__main__":main()
