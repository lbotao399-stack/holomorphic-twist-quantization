#!/usr/bin/env python3
"""Compare reduced lower amplitudes to independent doubled-simplex integrations."""
from hashlib import sha256
from math import fsum
from pathlib import Path
import argparse,json

def read(p):
    b=p.read_bytes()
    return json.loads(b),sha256(b).hexdigest()

def value(d,k):
    return complex(d[k][-1]["literal_finite_mu2_1"])

def main():
    a=argparse.ArgumentParser()
    for n in ("combined","upper","pure_vector","direct_antighost","direct_vector_antifield","dest"):
        a.add_argument(n,type=Path)
    a.add_argument("--tolerance",type=float,default=1e-6)
    p=a.parse_args()
    c,cs=read(p.combined);u,us=read(p.upper);v,vs=read(p.pure_vector)
    sources={"combined_sha256":cs,"upper_sha256":us,"pure_vector_sha256":vs}
    records={}
    for k in ("antighost","vector_antifield"):
        d,ds=read(getattr(p,"direct_"+k))
        sources[k+"_direct_sha256"]=ds
        x=complex(d["mesh_values"][-1]["literal"])
        y=value(c,k.replace("_","-")+"_lower")
        d0=abs(x-y)
        assert d0<p.tolerance,(k,x,y,d0)
        u0=complex(u[k][-1]["literal_mu2_1"])
        w=value(c,k.replace("_","-")+"_complete")
        assert abs(u0+y-w)<1e-8
        records[k]={"direct_doubled_simplex":str(x),"dimensional_reduction":str(y),"delta":d0,
                    "direct_mesh_order":d["mesh_values"][-1]["order"],
                    "canonical_direct_count":sum(d["factor_counts"].values()),
                    "complete_mixed_with_upper":str(w)}
    a0=value(c,"both_mixed_complete")
    assert abs(sum(complex(v["complete_mixed_with_upper"]) for v in records.values())-a0)<1e-8
    # Accept the same numeric receipt as originally published, not an inferred pole.
    if isinstance(v,list):v0=complex(v[-1]["literal_mu2_1"])
    else:
        data=v.get("convergence",v.get("quadrature"))
        if data is None:raise ValueError(list(v))
        last=data[-1]
        v0=complex(last["literal_mu2_1"])
    overall=value(c,"with_pure_vector")
    assert abs(overall-(a0+v0))<1e-8,(overall,a0+v0)
    out={"sources":sources,"lower_topology_cross_checks":records,
         "both_mixed_complete":str(a0),"pure_vector":str(v0),"three_linear_replacements":str(overall)}
    p.dest.write_text(json.dumps(out,indent=1)+"\n")
    print(out,flush=True)

if __name__=="__main__":main()
