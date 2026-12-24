"""All scalar colours and all four gaugino/gluon spin components of each ring."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import gzip
import json
import numpy as np
import sympy as s
import mixed_exact as mixed

HERE = Path(__file__).resolve().parent
free = ("@scalar","@gaugino","@gluon")


def connected_ports(factors,deltas,transport):
    by_name = {}
    def name(k):
        while k in by_name: k=by_name[k]
        return k
    for a,b in deltas:
        if name(a)!=name(b):by_name[name(a)]=name(b)
    factors=[(f,[name(k) for k in slots]) for f,slots in factors]
    matter=defaultdict(list)
    for i,(f,slots) in enumerate(factors):
        for j,variance in {"rho":((1,1),(2,-1)), "eta":((0,1),), "test":((0,-1),)}.get(f,()):
            matter[slots[j]].append((i,j,variance))
    for k,ends in matter.items():
        assert len(ends)==2,(k,ends)
        (a,i,u),(b,j,v)=ends
        if transport and u==v:
            left,right=k+".1",k+".2"
            factors[a][1][i]=left;factors[b][1][j]=right
            factors.append(("lower" if u==1 else "upper",[left,right]))
    return tuple((f,tuple(k)) for f,k in factors)


def networks():
    ring=json.loads((HERE/"mixed_ring_input.json").read_text())
    spectator=json.loads((HERE/"mixed_spectator_input.json").read_text())
    zero=s.Integer(0); lb=s.symbols("lbB1 lbB2");gg=s.symbols("VE1 VE2")
    def parsed(fs,replace):
        return [(("rho" if f[0]=="r" else "F"),
                 [replace.get(k,k) for k in (f[2:] if f[0]=="r" else f)]) for f in fs]
    def probes(C):
        return [("test",(C,free[0])),("eye",("D",free[1])),("eye",("E",free[2]))]
    for order,rows in ring.items():
        for name,terms in rows.items():
            for fs,ds,poly in terms:
                expr=s.expand(s.sympify(poly))
                if order=="3":
                    values=tuple(expr.coeff(l).coeff(g) for l,g in product(lb,gg))
                    yield "ring:"+name,parsed(fs,{})+[("eta",("A","B"))]+probes("C"),ds,values
                else:
                    for variable in ("b","c"):
                        values=tuple((s.I if variable=="b" else -s.I)*expr.coeff(l).coeff(s.Symbol(variable+str(i))) for l,i in product(lb,(1,2)))
                        if all(v==zero for v in values):continue
                        if variable=="b":
                            src=parsed(fs,{})+[("rho",("E","Cout","C")),("eta",("A","B"))]+probes("Cout")
                            deltas=ds
                        else:
                            src=parsed(fs,{"D":"X"})+[("F",("X","E","D")),("eta",("A","B"))]+probes("C")
                            deltas=[["X" if k=="D" else k for k in pair] for pair in ds]
                        yield "completion:"+name,src,deltas,values
    for name,rows in spectator.items():
        for fs,ds,spin in rows:
            # The amputated gaugino colour contracts with the adjoint slot of eta.
            src=parsed(fs,{"C":"B"})+[("eta",("Cout","B"))]+probes("Cout")
            deltas=[["B" if k=="C" else k for k in pair] for pair in ds]
            for title in ([name,"complex-"+name] if name.startswith("G3:") else [name]):
                yield title,src,deltas,tuple(s.sympify(v) for row in spin for v in row)


def sources(anti,W):
    n=W.rows if isinstance(W,s.MatrixBase) else len(W)
    exact=isinstance(W,s.MatrixBase)
    rho=[s.diag(a,t,-t.T) if anti else s.diag(a,t) for a,t in zip(mixed.adj,mixed.gens)]
    if exact:
        R=[(W*a*W.H).applyfunc(s.expand) for a in rho]
        P=W[:,8:]*W[:,8:].H
        U=(W*W.T).applyfunc(s.expand)
        return dict(F={k:v for k,v in mixed.F.items() if v},
            rho={(j,*k):v for j,M in enumerate(R) for k,v in M.todok().items()},
            restricted={(j,*k):v for j,M in enumerate(R) for k,v in (P*M*P).applyfunc(s.expand).todok().items()},
            eta=W[:,:8].todok(),test=s.eye(n).todok(),eye=s.eye(8).todok(),upper=U.todok(),lower=U.conjugate().todok())
    R=np.array([W@np.array(a,complex)@W.conj().T for a in rho]);P=W[:,8:]@W[:,8:].conj().T
    F=np.zeros((8,8,8),complex)
    for k,v in mixed.F.items():F[k]=complex(v)
    return dict(F=F,rho=R,restricted=P@R@P,eta=W[:,:8],test=np.eye(n),eye=np.eye(8),upper=W@W.T,lower=(W@W.T).conj())


@lru_cache(40000)
def mult(x,y):
    return s.expand(x*y)


def sparse_contract(plan,src):
    blocks=[]
    for f,edges in plan:
        labs=tuple(dict.fromkeys(edges));idx=tuple(edges.index(k) for k in labs)
        rows={tuple(a[j] for j in idx):v for a,v in src[f].items()
              if all(a[i]==a[edges.index(k)] for i,k in enumerate(edges))}
        blocks.append((labs,rows))
    while len(blocks)>1:
        choices=[]
        for i,(a,u) in enumerate(blocks):
            for j,(b,v) in enumerate(blocks[:i]):
                shared=set(a)&set(b)
                if shared:choices.append((len(u)*len(v)/(8**len(shared)),i,j))
        if choices:_,i,j=min(choices)
        else:i,j=1,0
        a,u=blocks.pop(i);b,v=blocks.pop(j)
        rest=set(free).union(*(set(k) for k,_ in blocks))
        boundary=tuple(k for k in dict.fromkeys(a+b) if k in rest)
        shared=[k for k in a if k in b];ai=tuple(a.index(k) for k in shared);bi=tuple(b.index(k) for k in shared)
        take=tuple((a+b).index(k) for k in boundary);index=defaultdict(list)
        for t,w in v.items():index[tuple(t[h] for h in bi)].append((t,w))
        joined=defaultdict(int)
        for t,w in u.items():
            for q,z in index.get(tuple(t[h] for h in ai),()):
                tup=t+q; key=tuple(tup[h] for h in take)
                joined[key]+=mult(w,z)
        blocks.append((boundary,{k:v for k,v in joined.items() if v}))
    labs,ans=blocks[0];order=tuple(labs.index(k) for k in free)
    return {tuple(k[j] for j in order):v for k,v in ans.items()}


def calculate(anti,W,transport,exact):
    src=sources(anti,W);out={}
    @lru_cache(None)
    def network(plan):
        if exact:return sparse_contract(plan,src)
        names={k:i for i,k in enumerate(dict.fromkeys(k for _,p in plan for k in p))}
        args=[]
        for f,ls in plan:args.extend((src[f],[names[k] for k in ls]))
        return np.einsum(*args,[names[k] for k in free],optimize=True)
    for title,f,d,spin in networks():
        plan=connected_ports(f,d,transport)
        if title.startswith("complex-"):plan=tuple(("restricted" if k=="rho" else k,v) for k,v in plan)
        val=network(plan)
        if exact:
            t=out.setdefault(title,defaultdict(int))
            for i,a in enumerate(spin):
                if a:
                    for k,b in val.items():t[(i,*k)]+=mult(a,b)
        else:
            t=out.setdefault(title,np.zeros((4,len(W),8,8),complex))
            t+=np.array(spin,complex)[:,None,None,None]*val
    # Retain oriented diagrams whose projected spin polynomial is zero.
    for k in json.loads((HERE/"mixed_spectator_input.json").read_text()):
        for n in ([k,"complex-"+k] if k.startswith("G3:") else [k]):
            out.setdefault(n,{} if exact else np.zeros((4,len(W),8,8),complex))
    return out


def test():
    exact_report={}; numeric={}
    for anti,n,seed in ((False,11,13),(True,14,17)):
        W=s.eye(n);W[0,0]=W[8,8]=s.Rational(3,5);W[0,8]=W[8,0]=4*s.I/5
        origin=calculate(anti,s.eye(n),False,True)
        rotated=calculate(anti,W,True,True)
        fixed=calculate(anti,W,False,True)
        for title,base in origin.items():
            ref=defaultdict(int)
            for (h,i,j,k),v in base.items():
                for m in range(n):
                    if W[m,i]:ref[h,m,j,k]+=mult(W[m,i],v)
            diff=set(ref)|set(rotated[title])
            assert all(s.expand(ref.get(k,0)-rotated[title].get(k,0))==0 for k in diff),(anti,title)
        def sum_terms(result):
            total=defaultdict(int)
            for label,rows in result.items():
                if label.startswith("G3:"):continue
                sign=-1 if label.startswith("completion:") else 1
                for k,v in rows.items():total[k]+=sign*v
            return {k:s.expand(v) for k,v in total.items() if v}
        def eliminate_eom(total,eta):
            rem=dict(total);coeff=[]
            for h in range(4):
                basis={(i,j,k):sum(eta[i,m]*mixed.F[m,k,j] for m in range(8))
                       for i,j,k in product(range(n),range(8),range(8))}
                first=next(p for p,v in basis.items() if v)
                f=s.simplify(total.get((h,*first),0)/basis[first]);coeff.append(str(f))
                for p,v in basis.items():
                    val=s.expand(rem.get((h,*p),0)-f*v)
                    if val:rem[h,*p]=val
                    else:rem.pop((h,*p),None)
            return coeff,rem
        co,rest=eliminate_eom(sum_terms(rotated),W[:,:8])
        assert bool(rest) != anti
        assert s.expand(sum_terms(fixed).get((2,9,6,6),0)+516*s.sqrt(2)/625)==0
        exact_report[str(n)]=dict(colour_spin_components_per_diagram=4*n*64,
            graph_tensors=len(origin),all_graph_differences=0,eom_coefficients=co,
            components_after_invariant_eom=len(rest),fixed_pairing_witness="-516*sqrt(2)/625")
        with gzip.GzipFile(str(HERE/"data"/f"mixed_colour_{n}.jsonl.gz"),"wb",mtime=0) as out:
            for choice,res in (("block",origin),("fixed",fixed),("transported",rotated)):
                for name,row in res.items():
                    entries=[[*k,str(v)] for k,v in sorted(row.items()) if v]
                    out.write((json.dumps([choice,name,entries],separators=(",",":"))+"\n").encode())
        rng=np.random.default_rng(seed);Q,_=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
        orig=calculate(anti,np.eye(n,dtype=complex),False,False);mix=calculate(anti,Q,True,False)
        err=max(float(np.abs(mix[k]-np.einsum("ij,hjkl->hikl",Q,t)).max()) for k,t in orig.items())
        assert err<2e-12
        # Re-evaluate the published fit in the original fixed-reference regulator.
        fixed_qr=calculate(anti,Q,False,False)
        observed=sum((-1 if label.startswith("completion:") else 1)*t[2]
                     for label,t in fixed_qr.items() if label.startswith(("ring:","completion:","CT:")))
        F=sources(anti,Q)["F"];eta=Q[:,:8]
        fit1=np.einsum("ij,xed->idejx",np.eye(n),F).reshape(n*64,n*8)
        fit2=np.einsum("ib,bex,dj->idejx",eta,F,np.eye(8)).reshape(n*64,64)
        design=np.hstack((fit1,fit2))
        target=observed.reshape(-1)
        sol=np.linalg.lstsq(design,target,rcond=1e-10)[0]
        diff=target-np.einsum("ij,j->i",design,sol)
        residual=float(max(abs(diff.real).max(),abs(diff.imag).max()))
        assert round(residual,2)==(.49 if anti else .56),residual
        numeric[str(n)]={"QR_seed":seed,"max_component_error":err,"fixed_pairing_fit_residual":residual}
        print(n,exact_report[str(n)],numeric[str(n)],flush=True)
    (HERE/"mixed_tensor_checks.json").write_text(json.dumps(dict(exact=exact_report,original_rotations=numeric),indent=2)+"\n")


if __name__=="__main__":test()
