#!/usr/bin/env python3
"""Independent action tree and uniform physical MS-bar brackets at g^4."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse, json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def mod(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=mod("replay-open-derivative-g4-ordinary-bulk-lower")
X=L.A
M=X.A.M
dy=X.J.dyadic
f=X.J.f

def euler_map(p,lam):
    sig=np.array([M.C4@a for a in M.GAM])
    return 1j*np.einsum("m,mab->ab",p,sig)@lam

def direct_cubic(spin,lam,w,cols):
    # Ordered Majorana slots on the tree are exterior joined spinor, vector,
    # surviving gluino. Their two fermionic Wick placements have opposite
    # signs and opposite color signs.
    t=M.gaugino_gluon().terms[0]
    field=(spin,w,lam)
    colors=(cols[0],cols[2],cols[1])
    raw=0j
    for route in ((0,1,2),(2,1,0)):
        e=f(*(colors[j] for j in route))
        sg=1 if route[0]==0 else -1
        raw+=e*sg*np.einsum("abc,a,b,c->",t.tensor,*(field[j] for j in route))
    direct=f(*colors)*(np.einsum("abc,a,b,c->",t.tensor+t.tensor.transpose((2,1,0)),spin,w,lam))
    assert raw==direct
    return dy(raw)

def plus(a):
    return S.expand(sum(a,S.S.Zero))

def rescale(a,slots):
    k=S.Symbol("a")
    Z={"g":1-3*k/2,"V":1+k/2,"Vd":1-k/2,"lambda":1-k/2}
    # One unit of a is C_adj times the common loop pole. C_adj(SU(2))=2.
    return S.expand(a*S.prod(Z[t] for t in slots)).coeff(k)*2

def tree_rows(g):
    rows={}
    for n in range(2,g):
        for _,which,spectator,args in L.jobs(g,n):
            mom,pol,ext,c,weight=args
            if n==2:
                if which=="Euler":
                    # Same conjugate spinor projector and kinetic vertex
                    # as the physical Majorana Euler term.
                    val=weight*dy(pol[0]@euler_map(mom[1],pol[1]))
                    ct=rescale(val,("lambda","lambda"))
                else:
                    # The bulk joining rule has an opposite rigid sign;
                    # undo it here to evaluate the direct action bracket.
                    val=-weight*dy(pol[0]@(M.QV_bar_spinor()@pol[1]))
                    ct=rescale(val,("Vd","lambda"))
            elif n==3:
                if which=="Euler":
                    val=weight*direct_cubic(*pol,c[2:])
                    ct=rescale(val,("g","V","lambda","lambda"))
                else:
                    # The classical action has only the bilinear rigid
                    # V-antifield vertex. No 1PI local cubic counterpart.
                    val=ct=S.S.Zero
            else:raise AssertionError(n)
            key=(spectator,which,*c[2:])
            assert key not in rows
            rows[key]=(S.expand(val),S.expand(ct))
    return rows

def main():
    a=argparse.ArgumentParser()
    a.add_argument("dest",type=Path)
    b=a.parse_args()
    def read(p):return json.loads((H/p).read_text())
    cubic=tree_rows(3)
    assert {k[:2]:v for k,v in cubic.items()}=={
             ("12","Euler"):(7+3*S.I,-14-6*S.I),
             ("12","rigid"):(-S.Rational(29,2)-S.I/2,29+S.I)},cubic
    # The earlier cubic reference for the nonzero three-field Euler tree.
    p,q,r=(np.array(x) for x in X.A.N.G.MOM)
    lam,v,w=(np.array(x) for x in X.A.N.G.POL)
    spin=np.eye(4)[1]; col=X.A.N.G.COLOR
    wt=X.A.tree(True,(p+r,q),(1,v),(col[1],col[3]),("D","V"),0,col[:2])["partial"]
    assert S.expand(wt*direct_cubic(spin,lam,w,(col[1],col[2],col[4])))==(11-3*S.I)/2,(wt,col,direct_cubic(spin,lam,w,(col[1],col[2],col[4])))

    action=tree_rows(4)
    bulk=read("open-derivative-g4-ordinary-bulk.json")
    input_rows=read("open-derivative-g4-nonlinear-incoming.json")
    outgoing={k:S.sympify(read(f"open-derivative-g4-ordinary-outgoing-{k}.json")[f"outgoing_{k}"]["pole"])
              for k in ("rigid","gauge")}
    pin=S.sympify(input_rows["combined_incoming"]["pole"])
    pout=plus(outgoing.values())
    pact=plus(row[1] for row in action.values())
    # Compare after constructing the action terms; native four-field
    # channels cannot contribute a physical dimension-four CT vertex.
    independent_bulk_poles={(r["spectator"],r["which"],*r["colors"]):S.sympify(r["total"][0])
                            for r in bulk["channels"]}
    assert all(independent_bulk_poles[k]==-v[1] for k,v in action.items())
    assert all(z==0 for k,z in independent_bulk_poles.items() if k not in action)
    assert pact==-plus(S.sympify(bulk[k]["pole"]) for k in ("endpoint_bulk","lower_bulk"))
    assert all(k[1]!="rigid" or len(k)!=5 or v==(0,0) for k,v in action.items())
    table={"minus_incoming_pole":-pin,"action_pole":pact,"plus_outgoing_pole":pout}
    bracket=plus(table.values())
    assert bracket==0
    # Strictly barred local lifts have no hatted indices or d-dimensional
    # trace after a single tree antibracket with fixed physical leg tensors.
    eps,c=S.symbols("epsilon MS_bar_constant")
    alpha,beta,gamma=S.symbols("alpha_input alpha_action alpha_outgoing")
    local=S.cancel((-pin*(1-2*eps*alpha)+pact*(1-2*eps*beta)+pout*(1-2*eps*gamma))*(1/eps+c))
    delta=S.limit(local,eps,0).expand()
    assert plus([delta,-2*alpha*pin,2*beta*pact,2*gamma*pout])==0
    assert delta.subs({alpha:gamma,beta:gamma}).expand()==0
    # Particular finite restoring action has exactly the same polarized
    # support as the source. This is the direct action bracket, not the
    # bulk reducible breaking insertion.
    axes={"V":"vector","D":"Majorana_antifield"}
    source={axes[x.f] for anti in (False,True) for v in X.A.N.G.P.F.relative_sources(anti).values()
            for t in v.terms for x in t.slots}
    restore={"vector","Majorana_antifield"}
    canonical={"vector":"vector_antifield","Majorana_antifield":"Majorana"}
    assert source==restore and not {canonical[n] for n in source}&restore
    s1=S.sympify(bulk["literal_before_counterterms"])
    assert s1==S.sympify(bulk["independently_matched_marked"])
    out=dict(action_tree_rows={"-".join(map(str,k)):[str(a),str(ct)] for k,(a,ct) in action.items()},
             action_incoming_outgoing_ct={k:str(v) for k,v in table.items()},
             outgoing_poles={k:str(v) for k,v in outgoing.items()},
             strict_barred_ct_bracket=str(bracket),finite_restoring_direct_bracket="0",
             independent_scalar_lift_shift=str(delta),projected_literal_s1=str(s1))
    b.dest.write_text(json.dumps(out,indent=2)+"\n")
    print(out)
if __name__=="__main__":main()
