"""Component inputs for the all-length split-graph proof. No momentum samples.

Run with CPython and SymPy from any directory in the repository.
Uses the literal Stage 23 action and the Stage 22 reconstruction of its free part.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "stage23"))
import manuscript_cubic as mc

N, NF, names = mc.NP, mc.NF, mc.NAMES
chi = [int(i in (12,14))-int(i in (32,34)) for i in range(N)]
assert [names[i] for i,x in enumerate(chi) if x] == [
    "phi","psi_-","phi^ddagger","psi_-^ddagger"]
dual = lambda i: (i+NF)%N
modes = ("-k1","k2","p1")
md = mc.Modes()
S = md.S
data = {kind:mc.free.data(kind) for kind,_ in mc.BLOCKS}
q2 = sum(q*q for q in mc.free.Q)
for d in data.values():
    d['GS'] = (d['GH'] + q2*d['h']).applyfunc(sp.expand)
    d['ac'] = sp.eye(d['Pi'].rows) - d['Pi']
    assert all(d['checks'].values())
    assert mc.free.source.zero(d['M']*d['GS']+d['GS']*d['M']-q2*sp.eye(d['Pi'].rows))
    assert mc.free.source.zero(d['GS']*d['GS'])


def columns(key):
    return {(idx[j],idx[i]) for kind,idx in mc.BLOCKS
            for (i,j),v in data[kind][key].todok().items() if v}


def support(key):
    edges = {(j,dual(i)) for j,i in columns(key)}
    assert edges == {(j,i) for i,j in edges}
    return edges


def count(vals):
    return dict(sorted(Counter(vals).items()))


def check_free():
    # Heat pairs a field with its own antifield. Do not project the mark before chi.
    assert all(chi[i]+chi[dual(i)]==0 for i in range(N))
    for key in ('h','GH','GS','G0'):
        deg = count(chi[i]+chi[j] for i,j in support(key))
        print(key,"ordered endpoint charges",deg)
        assert (set(deg)=={0}) == (key!='G0')
    for key in ('Pi','PiA','PiB'):
        assert all(chi[j]<=0 for j,i in columns(key))
    assert not any(i in (12,14,34,15,35) for i,j in columns('Pi'))
    for key in ('M','h','Pi'):
        print(key,"change of chi",count(chi[i]-chi[j] for j,i in columns(key)))
        assert all(chi[i]>=chi[j] for j,i in columns(key))
    # At associated degree zero the two charged pairs are a direct summand.
    d=data['chiral']
    idx=mc.BLOCKS[1][1]
    for key in ('M','h'):
        a=d[key].applyfunc(sp.expand)
        for j,i in sorted(columns(key)):
            if chi[i]==chi[j] and chi[i]:
                print("graded",key, names[j],"->",a[idx.index(i),idx.index(j)],names[i])
    assert {(j,i) for j,i in columns('M') if chi[j]==chi[i]!=0}=={(12,14),(34,32)}
    assert {(j,i) for j,i in columns('h') if chi[j]==chi[i]!=0}=={(14,12),(32,34)}
    for kind,col in (('vector',7),('vector',6),('chiral',4),('chiral',7)):
        idx=dict(mc.BLOCKS)[kind]
        d=data[kind]
        letter=d['iota'][:,col]
        assert mc.free.source.zero(d['ac']*letter)
        legs=[idx[i] for i,x in enumerate(letter) if x!=0]
        assert all(chi[i]==0 and i not in CONTACT for i in legs)
        print(kind,col,"letter",*(names[i] for i in legs))
    print("h endpoints, including gauge fixing:",[(names[i],names[j]) for i,j in sorted(support('h')) if i<=j])


def project(poly, key, slots):
    cols,zeros=md.lifted(data,key,list(slots))
    a={j:{j:mc.Exact.const(1)} for j in range(S.n)}
    a.update(cols)
    a.update({j:{} for j in zeros})
    return S.clean(S.automorphism(a)(poly))


def check_vertices(v):
    for sector,poly in v.items():
        q=count(sum(chi[i%N] for i in mon) for mon in poly)
        h=count(sum(i%N in CONTACT for i in mon) for mon in poly)
        print(sector,len(poly),"monomials, chi",q,"contact",h)
        assert min(q)>=0 and max(h)<=1
        if sector=='W':
            assert set(q)=={2}
        assert not S.clean(S.derivation(md.lifted(data,"M",modes)[0],1)(poly))
        hol=project(poly,'Pi',modes)
        assert bool(hol)==(sector!='W')
        for slot in modes:
            others=[m for m in modes if m!=slot]
            leaf=project(project(poly,'Pi',others),'ac',[slot])
            found={tuple(sorted(names[i%N] for i in mon)) for mon in leaf}
            assert found==({('bar_F','bar_phi','bar_phi'),('bar_phi','bar_phi','psi_+^ddagger')}
                           if sector=='Wbar' else set())
            hit=project(poly,'PiB',[slot])
            # B2 is needed only after W has dropped out by its charge.
            if sector=="W":
                assert hit and not project(hit,"Pi",others)
            else:
                assert hit==project(hit,"Pi",others)
            if sector=='Wbar':
                assert not hit
        for pair in combinations(modes,2):
            assert not project(hol,'PiB',pair)
        if sector!='Wbar' and sector!='W':
            assert not project(hol,'PiA',modes)
        print("  projected",len(hol),"one acyclic slot",sorted(found))
    endpoints={j for i,j in support('h') if i in (19,33)}
    assert endpoints=={15}
    assert not any(i==35 for i,j in support('h') | support('GH'))
    assert {j for i,j in support('ac') if i==35}=={15}
    assert not any(i in (19,33) and j in (19,33) for i,j in support('ac')|support('h'))
    # The F and F* incidences after exclusion of W are bijective.
    assert {tuple(sorted(i%N for i in m)) for k,p in v.items() if k!='W' for m in p
            if any(i%N in (15,35) for i in m)}=={(9,15,35)}
    print("Wbar contact -> F -> c F F^ddagger -> unique F^ddagger partner F")
    # W of higher degree appends neutral bar_phi or positive phi slots to the templates.
    for k in range(2,33):
        for mon in ((15,)+(12,)*(k-1),(13,14)+(12,)*(k-2)):
            assert sum(chi[i] for i in mon)==k-1 and sum(i in CONTACT for i in mon)==1
        for mon in ((19,)+(16,)*(k-1),(17,18)+(16,)*(k-2)):
            assert sum(chi[i] for i in mon)==0 and sum(i in CONTACT for i in mon)<=1


def check_connections(vertices):
    vp=sp.Matrix(2,4,lambda j,i: mc.SIG[i][0,j])
    assert vp.rank()==2 and vp*vp.T==sp.zeros(2)
    edge=mc.edge_space(md,1)
    row=lambda j:{(md.idx['k1']*N+i,):mc.Exact.const(vp[j,i])
                  for i in range(4) if vp[j,i]}
    for j in (0,1):
        assert not project(row(j),'Pi',['k1'])
        for sector,poly in vertices.items():
            hit=S.clean(edge.laplacian(1)(S.mul(row(j),poly)))
            assert bool(hit)==(sector=='pure_gauge')
            assert not project(hit,'Pi',('k2','p1'))
            assert all(sorted('V' if i%N<4 else names[i%N] for i in mon)==['V','c'] for mon in hit)
    for key in ('h','GH','GS','G0'):
        deriv=S.derivation(md.lifted(data,key,['k1','-k1'])[0],1)
        n=0
        for j,i in product(range(2),range(N)):
            pair=S.mul(row(j),{(md.idx['-k1']*N+i,):mc.Exact.const(1)})
            n+=bool(S.clean(mc.physical_propagator(md,edge,deriv,pair)))
        print(key,"V+ nonzero of 80",n)
        assert n==(8 if key=='G0' else 0)
    assert not any(i in CONTACT for i in (0,1,2,3,12,16))
    print("quartics: metric null plane of rank two, no contact slots")



def check_bubbles(left):
    right=mc.vertices(md,[md.negof[m] for m in modes])
    idx={md.idx['p1'],md.idx['-p1']}
    edges={j:mc.edge_space(md,j) for j in (1,2)}
    for mark,other in ((1,2),(2,1)):
        for key in ('h','GH','G0'):
            deriv=S.derivation(md.lifted(data,key,[f"k{other}",f"-k{other}"])[0],1)
            tests=nonzero=0
            for x,y in product(('pure_gauge','gauge_matter','Wbar'),repeat=2):
                # Distinguish the full representation tensor by the types on the
                # two lines and keep the external indices open in both orders.
                def group(v):
                    out={}
                    for m,c in v.items():
                        types=tuple(next(int(i%NF>=12) for i in m if i//N in (md.idx[f"k{j}"],md.idx[f"-k{j}"]))
                                    for j in (mark,other))
                        out.setdefault(types,{})[m]=c
                    return out
                a,b=group(left[x]),group(right[y])
                for t in sorted(a.keys() & b.keys()):
                    heat=mc.physical_heat(md,edges[mark],a[t],b[t])
                    result=mc.physical_propagator(md,edges[other],deriv,heat)
                    out={m:c for m,c in result.items() if c and all(i//N in idx for i in m)}
                    tests+=1
                    nonzero+=len(out)
                    if key!='G0':
                        assert not out,(x,y,t,out)
            assert bool(nonzero)==(key=='G0')
            print("mark",mark,key,"sector/line tests",tests,"nonzero monomials",nonzero)


CONTACT={i for i,j in support('h')}

if __name__=='__main__':
    check_free()
    v=mc.vertices(md,modes)
    check_vertices(v)
    check_connections(v)
    check_bubbles(v)
