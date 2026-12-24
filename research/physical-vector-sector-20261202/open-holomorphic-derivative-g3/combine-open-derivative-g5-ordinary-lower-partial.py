#!/usr/bin/env python3
"""Combine independently evaluated lower outgoing and bulk Ward packets exactly."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
F=load("combine-open-derivative-g5-gluino-pair-and-previous-linear")
T=load("check-open-derivative-g5-transfer-master-labels")
Q=load("summarize-open-derivative-g5-nonlinear-triples")

def main():
    a=ArgumentParser()
    for n in ("incoming","pair02","rigid_outgoing","gauge_outgoing","bulk","result","support"):
        a.add_argument(n,type=Path)
    a.add_argument('--bulk-middle',type=Path)
    p=a.parse_args()
    names=("incoming","pair02","rigid_outgoing","gauge_outgoing","bulk")
    body={n:getattr(p,n).read_bytes() for n in names}
    x,y,r,g,b=(json.loads(body[n]) for n in names)
    assert "quadratic_rigid_action_pair04" in x["included"]
    assert {(i["pair"],i["family"]) for i in y["packets"]}=={("02","bulk-minus"),("02","bulk-plus")}
    y=y["total"]
    assert r["family"]=="rigid" and {z[0] for z in r["candidate_live_words"]}=={2,3}
    assert g["family"]=="gauge" and {z[0] for z in g["candidate_live_words"]}=={3,4}
    assert len(b["packets"])==7 and {z["valence"] for z in b["packets"]}=={2,3}
    def lh(x):
        if "literal_pole" in x:return (x["literal_pole"],x["literal_explicit_hat_finite"])
        return x["pole"],x["explicit_hat_finite"]
    sign=(1,1,-1,-1,1)
    packets=(x,y,r,g,b)
    scope="Partial incoming minus lower outgoing plus lower ordinary bulk only"
    tail=["quadratic_rigid_action_pair02","minus_low_rigid_outgoing","minus_low_gauge_outgoing","plus_low_ordinary_bulk"]
    if p.bulk_middle:
        body["bulk_middle"]=p.bulk_middle.read_bytes()
        z=json.loads(body["bulk_middle"])
        assert z["route_count"]==160
        names=(*names,"bulk_middle")
        sign=(*sign,1)
        packets=(*packets,z)
        scope="Partial incoming minus lower outgoing plus ordinary bulk through valence four"
        tail.append("plus_middle_ordinary_bulk")
    logs={}
    p0=h0=t=S.S.Zero
    reps={}
    labels=T.census(T.PRIMARY)["scalar_labels"]
    groups={k:{i:set(labels[n][i]) for i in ("true_only","proper_only")} for k,n in (("box",4),("triangle",3))}
    for i,(n,v,s) in enumerate(zip(names,packets,sign)):
        pp,hh=map(S.sympify,lh(v))
        p0+=s*pp;h0+=s*hh
        expr,rs=F.decode(v["signed_exact_mu2_1_including_hat"])
        w=S.expand(t+s*expr)
        reps.update(rs)
        rec={}
        for k in groups:
            old,new,delta=({z.name for z in e.free_symbols if z.name.startswith(k+"_")} for e in (t,w,expr))
            rec[k]={ch:{"present":len(new&ids),"packet":len(delta&ids),
                        "canceled":sorted(old&ids-new),"introduced":sorted(new&ids-old)}
                    for ch,ids in {"all":old|new|delta,**groups[k]}.items()}
        logs[n]=rec
        if n in ("rigid_outgoing","gauge_outgoing","bulk","bulk_middle"):
            assert not any(rec[k]["true_only"]["packet"] for k in groups)
        t=w
    numeric=[(k,str(Q.evaluate(t,reps,k))) for k in (21,26,31)]
    assert abs(complex(numeric[-1][1])-complex(numeric[-2][1]))<1e-7
    common=dict(literal_pole=str(S.expand(p0)),literal_explicit_hat_finite=str(S.expand(h0)),
                literal_total_mu2_1=numeric,scope=scope,
                source_sha256={n:sha256(body[n]).hexdigest() for n in names},
                included=[*x["included"],*tail])
    p.result.write_text(json.dumps({**common,"signed_exact_mu2_1_including_hat":F.export(t,reps)},separators=(',',':'))+"\n")
    p.support.write_text(json.dumps({**common,"stepwise_master_support":logs},indent=1)+"\n")
    print(common,flush=True)
    print("true transfer", [(n, {k: row[k]["true_only"]["present"] for k in groups}) for n,row in logs.items()],flush=True)

if __name__=="__main__":main()
