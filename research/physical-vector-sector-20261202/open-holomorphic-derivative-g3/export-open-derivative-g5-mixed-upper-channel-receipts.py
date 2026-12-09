#!/usr/bin/env python3
"""Split exact mixed channel Laurent data into portable JSON scalar tables."""
import argparse
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
H=Path(__file__).resolve().parent
C=SourceFileLoader("vector_receipt",str(H/"combine-open-derivative-g5-ordinary-vector.py")).load_module()

def main():
    a=argparse.ArgumentParser()
    a.add_argument("mixed",type=Path);a.add_argument("audit",type=Path);a.add_argument("output_prefix")
    p=a.parse_args()
    x,sh=C.load(p.mixed);v,_=C.load(p.audit)
    assert v["finished"] and v["grouped_pinches_sha256"]==x["input_sha256"]
    for name,data in sorted(x["channels"].items()):
        f=S.sympify(data["barred_finite"])
        assert f.coeff(C.MU)==S.sympify(data["pole"])==0
        rat,logs,bins=C.split(f)
        def strings(m):return {k:str(z) for k,z in sorted(m.items())}
        out={"channel":name,"grouped_result_sha256":sh,"grouped_pinches_sha256":x["input_sha256"],
             "journal_sha256":v["journal_sha256"],"count":data["reduced_groups"],"signed_pole":"0",
             "signed_explicit_hat_finite":"0","signed_rational_with_explicit_hat":str(rat),
             "bubble_log_coefficients":strings(logs),"box_coefficients":strings(bins["box"]),
             "triangle_coefficients":strings(bins["triangle"]),"scalar_master_representatives":data["masters"]}
        Path(f"{p.output_prefix}-{name}.json").write_text(json.dumps(out,separators=(",",":"))+"\n")
        print(name,"boxes",len(bins["box"]),"triangles",len(bins["triangle"]),"bubble logs",len(logs),flush=True)
if __name__=="__main__":main()
