#!/usr/bin/env python3
"""Check the grouped upper-mixed Laurent journal against the frozen UV certificate."""
import argparse
from collections import Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S
H=Path(__file__).resolve().parent
C=SourceFileLoader("vector_receipt",str(H/"combine-open-derivative-g5-ordinary-vector.py")).load_module()

def decode(route):
    return tuple(tuple(r) for r in route)

def read_complete_lines(path):
    b=path.read_bytes()
    if b and not b.endswith(b"\n"):
        b=b[:b.rfind(b"\n")+1]
    return b.splitlines()

def verify(pinch,uv,journal):
    data=pinch.read_bytes()
    h=sha256(data).hexdigest()
    cert=json.loads(uv.read_bytes())
    assert cert["grouped_input_sha256"]==h
    assert all(S.sympify(v)==0 for v in cert["total_by_channel"].values())
    expected={}
    for ch,r,p in cert["poles"]:
        key=ch,decode(r)
        assert key not in expected
        expected[key]=S.sympify(p)
    tasks={}
    for ch,r,_,_ in json.loads(data)["groups"]:
        tasks.setdefault(decode(r),set()).add(ch)
    assert {(ch,r) for r,chs in tasks.items() for ch in chs}==set(expected)
    obs={}
    reps={}
    logs=Counter()
    checked=read_complete_lines(journal)
    for row in checked:
        h1,r,x=json.loads(row)
        r=decode(r)
        assert h1==h and r not in obs and r in tasks
        assert tasks[r]=={v[0] for v in x} and len(x)==len(tasks[r])
        for ch,p,f,m in x:
            p=S.sympify(p)
            assert p==expected[ch,r],(ch,r,p,expected[ch,r])
            e=S.expand(S.sympify(f))
            assert e.coeff(C.MU)==p
            live={v.name for v in e.free_symbols if v!=C.MU}
            assert live==set(m)
            for key,q in m.items():
                ref=decode(q)
                if ref not in reps:
                    reps[ref]=C.scalar_label(ref)
                assert reps[ref]==key
            logs[ch]+=1
        obs[r]=x
    return {"grouped_pinches_sha256":h,"journal_sha256":sha256(b"\n".join(checked)+b"\n").hexdigest(),
            "finished":len(obs)==len(tasks),"checked_geometries":len(obs),"total_geometries":len(tasks),
            "checked_channel_coefficients":dict(logs),"total_channel_coefficients":len(expected),
            "distinct_master_representatives_checked":len(reps)}

def main():
    a=argparse.ArgumentParser()
    for n in ("pinch","uv","journal","dest"):a.add_argument(n,type=Path)
    b=a.parse_args()
    out=verify(b.pinch,b.uv,b.journal)
    b.dest.write_text(json.dumps(out,indent=1)+"\n")
    print(out,flush=True)
if __name__=="__main__":main()
