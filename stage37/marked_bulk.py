"""Two- and three-point marked bulk Wick amplitudes, one oriented colour face.

The cyclic orientation is fixed by the ordered external matrix units. The
proper-time integrals retain the marked-edge time and the contact face.
Output coefficients precede the family counterterms and primitive choice.
"""
from functools import lru_cache
from pathlib import Path
import argparse
import json
import sys
import sympy as s

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage36/ch7_1"))
import scan_marked as sm
sys.path.insert(0,str(HERE.parent/"stage35/ch06_explicit"))
import covd_pairs as cp
import oneloop_int as oi
from wick import Wick

@lru_cache(None)
def integrate(alpha,routing,cut,mark,pole):
    E=len(routing)
    expr,tau=oi.integrand(alpha,routing,2-E-pole)
    if expr==0:
        return 0
    terms=s.Poly(expr,*tau,oi.U).terms()
    val=0
    for powers,cf in terms:
        ex=list(powers[:-1]);m=powers[-1]
        if mark!=cut:
            ex[mark]+=1
        free=tuple(p for j,p in enumerate(ex) if j!=cut)
        if not free:
            val+=cf
            continue
        v,l=oi.F_param(1,free,m)
        if mark!=cut and ex[cut]==0:
            v0,l0=oi.F_param(0,free,m)
            assert l==l0
            v=v-v0-l*oi.LOG[E-1]
        else:
            assert not l
        val+=cf*v
    return s.expand(val)

def modes(loops,points,colours):
    if not any(s.sympify(v).free_symbols for p in points.values() for v in p):
        return cp.LoopModes(loops,points,colours)
    zero=(0,)*4
    md=cp.LoopModes(dict.fromkeys(loops,zero),dict.fromkeys(points,zero),colours)
    vectors={lab:tuple(q-x for q,x in zip(cp.QSYM,shift)) for lab,shift in loops.items()}
    for lab,vec in (vectors|points).items():
        md.momS[lab]=vec
        md.momS['-'+lab]=tuple(-v for v in vec)
        md.mom[lab]=tuple(cp.ring.from_sym(v) for v in vec)
        md.mom['-'+lab]=tuple(-v for v in md.mom[lab])
    return md

def make_graph(groups,points,keys):
    e=len(groups);bnd=[p for group in groups for p in group]
    idx={p:i for i,p in enumerate(bnd)}
    # One inner colour face with a distinct index, in the cyclic planar trace.
    colours={p:(i,(i+1)%len(bnd)) for i,p in enumerate(bnd)}
    loops={};shift=(0,0,0,0)
    for j,group in enumerate(groups):
        k=f"k{j}"
        loops[k]=shift;colours[k]=(idx[group[0]],len(bnd))
        shift=tuple(a+sum(points[p][mu] for p in group) for mu,a in enumerate(shift))
    assert shift==(0,0,0,0)
    md=modes(loops,points,colours)
    verts=[]
    for j,group in enumerate(groups):
        fields=[f"-k{j}",f"k{(j+1)%e}",*group]
        V=md.vertex(fields) if len(group)==1 else md.quartic(fields)
        if e==1:
            # LoopModes.quartic lists both signs of each requested mode; at a
            # tadpole the two requested loop half-edges are already negatives.
            V=md.S.scale(cp.Exact.const(s.Rational(1,4)),V)
        verts.append(V)
    kernels={}
    for j in range(e):
        k=f"k{j}"; edge=md.edge(k)
        d,r,p=[sm.ML.derivation(md,key,k,par) for key,par in zip(keys,(1,1,0))]
        kernels[j]={"P":sm.ML.op_P(md,edge,d),"R":sm.ML.op_P(md,edge,r),
                    "Pp":sm.ML.op_Pprime(md,edge,p),"K":sm.ML.op_cut(md,edge)}
    return md,tuple(loops.values()),verts,kernels

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--segment",type=int,default=1)
    p.add_argument("--three",action="store_true")
    p.add_argument("--symbolic",action="store_true")
    args=p.parse_args();args.dest.mkdir(parents=True,exist_ok=True)
    keys=sm.ML.install(args.segment,sm.T,"bulk_")
    pts={"p1":(1,0,0,0),"p2":(-1,0,0,0)}
    channels=[(("p1",),("p2",)),(("p1","p2"),)]
    if args.three:
        pts={"p1":(1,0,0,0),"p2":(0,1,0,0),"p3":(-1,-1,0,0)}
        channels=[(("p1",),("p2",),("p3",)),(("p1","p2"),("p3",)),
                  (("p2","p3"),("p1",)),(("p3","p1"),("p2",))]
    if args.symbolic:
        b=tuple(cp.ring.BASE[4:8])
        c=tuple(cp.ring.BASE[8:12])
        pts={"p1":b,"p2":tuple(-v for v in b)} if not args.three else {"p1":b,"p2":c,"p3":tuple(-x-y for x,y in zip(b,c))}
    for n,groups in enumerate(channels):
        path=args.dest/f"bulk_{len(pts)}_{args.segment}_{n}.json"
        if path.exists():
            continue
        md,routing,verts,kernels=make_graph(groups,pts,keys)
        e=len(verts);S=md.S
        seq=list(range(1,e))+[0]
        all_kernels={f"k{j}":k for j,k in kernels.items()}
        wick=Wick(md,all_kernels,cp.Exact,cp.NP)
        steps=[([(m,x.sym()) for m,x in verts[j].items()],[f"k{j}"]) for j in range(1,e)]
        steps.append(([((),s.S.One)],["k0"]))
        records={}
        for c in range(e):
            for m in range(e):
                labels=["P"]*e
                if c==m:
                    labels[c]="R";sgn=-1
                else:
                    labels[c]="K";labels[m]="Pp";sgn=(-1)**(seq.index(m)<seq.index(c))
                F=wick.evaluate(verts[0],steps,{f"k{j}":v for j,v in enumerate(labels)})
                out=[]
                for mon,raw in F.items():
                    # The std-gauge extractor omits the path variable. Keep it here.
                    poly=s.Poly(raw,*cp.QSYM)
                    vals=[s.expand(sgn*sum(v*integrate(q,routing,c,m,k) for q,v in poly.terms())) for k in (0,1,2)]
                    if any(vals):
                        out.append([md.describe(mon),str(sgn*raw),*map(str,vals)])
                records[f"{c}/{m}"]=out
                print(path.name,c,m,len(out),flush=True)
        path.write_text(json.dumps(dict(groups=groups,momenta=pts,
             columns=["fields","numerator","finite","pole1","pole2"],marked=records),separators=(",",":"),default=str)+"\n")

if __name__=="__main__":
    main()
