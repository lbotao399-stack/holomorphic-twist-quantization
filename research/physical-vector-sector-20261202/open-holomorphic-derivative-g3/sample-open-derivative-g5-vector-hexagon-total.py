"""Numerical readout of an exact integrated ordinary vector master representation at mu^2=1."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import argparse,json,math
import sympy as S
P=SourceFileLoader("params",str(Path(__file__).resolve().parent/"check-open-derivative-g5-ordinary-vector-pentagon-parameter.py")).load_module()
def work(args):
    r,n=args
    return P.scalar(r,n).real
def main():
    p=argparse.ArgumentParser();p.add_argument("data",type=Path);p.add_argument("dest",type=Path)
    p.add_argument("--orders",type=int,nargs="+",default=[12,17,23,29]);p.add_argument("--workers",type=int,default=3)
    a=p.parse_args()
    d=json.loads(a.data.read_bytes())
    c=d["box_coefficients"]|d["triangle_coefficients"]
    qs=[(tuple(map(tuple,r)),complex(S.sympify(c[k]))) for k,r in d["scalar_master_representatives"].items()]
    b=complex(S.sympify(d["signed_rational_with_explicit_hat"])+sum(S.log(int(k))*S.sympify(v) for k,v in d["bubble_log_coefficients"].items()))
    ans=[]
    with Pool(a.workers) as ex:
        for n in a.orders:
            vals=ex.map(work,[(r,n) for r,_ in qs])
            t=[v*s for v,(_,s) in zip(vals,qs)]
            x=complex(math.fsum([b.real]+[u.real for u in t]),math.fsum([b.imag]+[u.imag for u in t]))
            ans.append({"order":n,"signed_mu2_1":str(x),"literal_mu2_1":str(-x/4),
                        "shift_from_previous_order":None if len(ans)==0 else abs(x-complex(ans[-1]["signed_mu2_1"]))})
            a.dest.write_text(json.dumps(ans,indent=1)+"\n")
            print(ans[-1],flush=True)
if __name__=="__main__":main()
