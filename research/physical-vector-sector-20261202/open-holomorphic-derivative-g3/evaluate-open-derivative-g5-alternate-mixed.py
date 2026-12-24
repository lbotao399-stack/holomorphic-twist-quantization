#!/usr/bin/env python3
"""Evaluate the exact alternate-color mixed master data, checking independent pole data."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
import json
from math import fsum
from multiprocessing import Pool
from pathlib import Path
import sympy as S

H=Path(__file__).resolve().parent
M=SourceFileLoader("master_quadrature",str(H/"check-open-derivative-g5-ordinary-vector-pentagon-parameter.py")).load_module()
C=SourceFileLoader("master_convention",str(H/"combine-open-derivative-g5-ordinary-vector.py")).load_module()

def numeric(x):
    label,route,n=x
    return label,M.scalar(tuple(map(tuple,route)),n)

def main():
    p=ArgumentParser(description=__doc__)
    for n in ("masters","uv","output"):
        p.add_argument(n,type=Path)
    p.add_argument("--orders",nargs="+",type=int,default=(23,29,35))
    p.add_argument("--direct",nargs=2,type=Path)
    p.add_argument("--workers",type=int,default=6)
    a=p.parse_args()
    source=a.masters.read_bytes()
    d=json.loads(source)
    uv=a.uv.read_bytes()
    u=json.loads(uv)
    assert d["input_sha256"]==u["grouped_input_sha256"]
    reps={}
    f={}
    degree={}
    for ch,t in d["channels"].items():
        assert t["pole"]==u["total_by_channel"][ch]=="0"
        x=S.expand(S.sympify(t["barred_finite"]))
        assert x.coeff(C.MU)==0
        assert all(C.scalar_label(r)==k for k,r in t["masters"].items())
        assert {k.name for k in x.free_symbols}==set(t["masters"])
        if ch=="antighost":
            assert not any(k.startswith('box') and len(r)!=4 for k,r in t["masters"].items())
        reps.update(t["masters"])
        f[ch]=x
        degree[ch]={"group_count":t["reduced_groups"],
                    "master_count":len(t["masters"])}
    assert set(f)=={"antighost","vector-antifield"}
    f["sum"]=S.expand(sum(f.values()))
    weights={ch:{q.name:complex(x.coeff(q)) for q in x.free_symbols} for ch,x in f.items()}
    base={ch:complex(x.subs({q:0 for q in x.free_symbols})) for ch,x in f.items()}
    values={}
    for n in a.orders:
        with Pool(a.workers) as pool:
            vals=dict(pool.map(numeric,[(k,r,n) for k,r in sorted(reps.items())]))
        for ch,cf in weights.items():
            z=[base[ch],*(v*vals[k] for k,v in sorted(cf.items()))]
            c=complex(fsum(x.real for x in z),fsum(x.imag for x in z))
            values.setdefault(ch,[]).append({"order":n,"literal":str(-c/4),"signed":str(c)})
        print(n,{ch:x[-1]["literal"] for ch,x in values.items()},flush=True)
    for ch,x in values.items():
        if len(x)>1:
            assert abs(complex(x[-1]["literal"])-complex(x[-2]["literal"]))<1e-7,(ch,x[-2:])
    out={"scope":"Fixed alternate-color mixed incoming placements before full Ward assembly.",
         "exact_masters_sha256":sha256(source).hexdigest(),
         "independent_uv_sha256":sha256(uv).hexdigest(),"cut_census":degree,
         "integration_convergence":values}
    if a.direct:
        cross={}
        for file in a.direct:
            b=file.read_bytes(); q=json.loads(b); ch=q["channel"]
            v=q["mesh_values"]
            y=complex(v[-1]["literal"])
            x=complex(values[ch][-1]["literal"])
            assert abs(x-y)<2e-6,(ch,x,y,abs(x-y))
            cross[ch]={"direct_sha256":sha256(b).hexdigest(),"direct_order":v[-1]["order"],
                       "direct":str(y),"absolute_difference":abs(x-y)}
        assert len(cross)==2
        out["doubled_simplex_comparison"]=cross
    a.output.write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":
    main()
