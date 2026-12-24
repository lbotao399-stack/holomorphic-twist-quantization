#!/usr/bin/env python3
"""Compute independent ordinary mixed g^4 Ward amplitudes on faithful trace probes."""
import argparse
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import hashlib
from shutil import copyfile

import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()

UPPER=load("check-bb-g4-ordinary-mixed-ghost-antifield-upper")
LOWER=load("check-bb-g4-ordinary-mixed-ghost-antifield-lower")
ASSEMBLE=load("assemble-bb-g4-ordinary-mixed-ghost-antifield-upper")
BULK=load("check-bb-g4-ordinary-mixed-ghost-antifield-bulk")
C=UPPER.G.C
PROBES=C.PROBES[4]
BASE=H/"out/g4-mixed-trace-probes"

def color_dir(i):
    return BASE/("".join(map(str,PROBES[i])))

def configure(i, target=None):
    base=color_dir(i) if target is None else target
    base.mkdir(parents=True,exist_ok=True)
    for mod in (UPPER,LOWER.A,ASSEMBLE.B,BULK.U):
        mod.PROBE=i
        mod.COL=PROBES[i]
        mod.BASE=base
    BULK.BASE=base

def run(i,stage,target=None):
    configure(i,target)
    if stage in ("wick","both"):
        for name in UPPER.MODES:UPPER.wick(name)
    if stage in ("reduce","both"):
        for name in UPPER.MODES:UPPER.integrate(name)
        ASSEMBLE.run()
        LOWER.main()
        for x in BULK.tree_setups(UPPER.P,UPPER.V,UPPER.COL):
            BULK.wick(x)
            BULK.integrate(x[0])
        BULK.assemble([s[0] for s in BULK.tree_setups(UPPER.P,UPPER.V,UPPER.COL)],False)

class TaggedLogs:
    def __init__(self, masks):
        self.masks=masks

    def __getattr__(self, key):
        return getattr(S,key)

    def log(self, x):
        assert x in self.masks,x
        return S.Symbol(f"log_subset_{self.masks[x]}")


def subset_masks():
    # Each positive squared subset momentum occurs only once at this
    # probe, making labels independent prior to numerical specialization.
    p=S.Matrix(UPPER.P)
    scalars={}
    for m in range(1,16):
        v=sum((p.row(j) for j in range(4) if m&(1<<j)),S.zeros(1,4))
        q=v.dot(v)
        assert q not in scalars and q>0
        scalars[q]=m
    return scalars


def use_tags():
    scalars=subset_masks()
    for f in (UPPER.F,LOWER.F,ASSEMBLE.F,BULK.F):
        for name in ("scalar","down","finish","reduce"):
            fn=getattr(f,name,None)
            if hasattr(fn,"cache_clear"):fn.cache_clear()
        f.S=TaggedLogs(scalars)


def source_dir(i):
    return H/"out/g4-mixed-ordinary-upper" if i==1 else color_dir(i)


def tagged_dir(i):
    parent=source_dir(i)
    return parent.parent/(parent.name+"-tagged")


def prepare_tagged(i):
    source=source_dir(i)
    target=tagged_dir(i)
    target.mkdir(parents=True,exist_ok=True)
    for name in UPPER.MODES:
        src=source/f"{name}.wick.json"
        dst=target/src.name
        if dst.exists():
            assert src.read_bytes()==dst.read_bytes()
        else:copyfile(src,dst)
    use_tags()
    return target

def verify_retagging(i):
    ordinary=source_dir(i)
    tagged=tagged_dir(i)
    subs={S.Symbol(f"log_subset_{m}"):S.log(q) for q,m in subset_masks().items()}
    compare=[("complete-upper.json","upper_pole_barred_finite_hat"),
             ("complete-lower.json","source_subtotal_pole_barred_finite_hat"),
             ("complete-bulk.json","bulk_total")]
    rec={}
    for file,key in compare:
        tag=json.loads((tagged/file).read_text())[key]
        plain=json.loads((ordinary/file).read_text())[key]
        vals=list(map(S.sympify,tag))
        assert all(S.expand(v.xreplace(subs)-S.sympify(z))==0 for v,z in zip(vals,plain))
        counts={prefix:sum(z.name.startswith(prefix) for z in vals[1].free_symbols)
                for prefix in ("box_","triangle_","log_subset_")}
        rec[key]={"tagged_nonlocal_counts":counts,"pole_barred_finite_hat":tag}
    pole,barred,hat=(S.expand(S.sympify(x)+S.sympify(y)) for x,y in
                     zip(rec["source_subtotal_pole_barred_finite_hat"]["pole_barred_finite_hat"],
                         rec["bulk_total"]["pole_barred_finite_hat"]))
    assert pole==S.expand(barred+hat)==0
    rec={"colors":PROBES[i],"momenta":UPPER.P,"vector_polarizations":UPPER.V,
         "logs_by_subset":[[m,int(q)] for q,m in subset_masks().items()],
         "exact_diagram_sums":rec}
    (tagged/"retagged-check.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("Exact individual subset-log comparison",PROBES[i],flush=True)


def trace_report(tagged=False):
    # Derive the matrices by actual independent adjoint color contractions.
    trace=S.Matrix([[C.trace(colors,w) for w in C.WORDS[4]] for colors in PROBES])
    assert abs(trace.det())==2
    assert trace==S.Matrix([[1,1,0],[0,1,1],[1,0,1]])
    residues=[]
    receipts=[]
    for j,colors in enumerate(PROBES):
        directory=tagged_dir(j) if tagged else source_dir(j)
        lower=json.loads((directory/"complete-lower.json").read_text())
        assert tuple(lower["colors"])==colors
        assert tuple(map(tuple,lower["momenta"]))==UPPER.P
        assert tuple(map(tuple,lower["vector_polarizations"]))==UPPER.V
        p=directory/"complete-bulk.json"
        b=p.read_bytes()
        out=json.loads(b)
        pole,barred,hat=map(S.sympify,out["ordinary_source_plus_bulk"])
        assert pole==S.expand(barred+hat)==0
        residues.append((pole,barred,hat))
        receipts.append({"colors":colors,"sha256":hashlib.sha256(b).hexdigest(),
                         "ordinary_pole_barred_finite_hat":list(map(str,(pole,barred,hat)))})
    x=trace.inv()*S.Matrix(residues)
    assert all(S.expand(x[i,1]+x[i,2])==x[i,0]==0 for i in range(3))
    result={"independent_log_subset_labels":tagged,"momenta":UPPER.P,"vector_polarizations":UPPER.V,
            "trace_words":["CDEG","CDGE","CEDG"],"trace_matrix":[list(map(int,r)) for r in trace.tolist()],
            "ordinary_pole_barred_finite_hat_by_trace":[list(map(str,r)) for r in x.tolist()],
            "receipts":receipts}
    (BASE/("traces-tagged.json" if tagged else "traces.json")).write_text(json.dumps(result,indent=2)+"\n")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--probe",type=int,choices=(0,1,2))
    p.add_argument("--tagged",action="store_true")
    p.add_argument("--stage",choices=("wick","reduce","both","trace","check-tags"),default="both")
    a=p.parse_args()
    if a.stage=="trace":trace_report(a.tagged)
    elif a.stage=="check-tags":
        assert a.probe is not None
        verify_retagging(a.probe)
    else:
        assert a.probe is not None
        assert not a.tagged or a.stage=="reduce"
        run(a.probe,a.stage,prepare_tagged(a.probe) if a.tagged else None)

if __name__=="__main__":main()
