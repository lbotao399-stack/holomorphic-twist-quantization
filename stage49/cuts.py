"""Three-dimensional de Rham cuts. Integer momenta and exact exterior products."""
from itertools import combinations
from random import Random
from sympy import Matrix

def graphs(degrees):
    # All labelled simple realizations of the fixed degree sequence.
    d=list(degrees)
    edges=[]
    def step(i):
        if i==len(d):
            yield tuple(edges)
            return
        if d[i]<0:return
        targets=[j for j in range(i+1,len(d)) if d[j]]
        for choice in combinations(targets,d[i]):
            for j in choice:
                edges.append((i,j))
                d[j]-=1
            yield from step(i+1)
            for j in choice:
                edges.pop()
                d[j]+=1
    yield from step(0)

def tree_data(n,edges):
    adj=[[] for _ in range(n)]
    pos={}
    for e,(i,j) in enumerate(edges):
        adj[i].append(j)
        adj[j].append(i)
        pos[i,j]=(e,1)
        pos[j,i]=(e,-1)
    order=[0]
    parent={0:0}
    for i in order:
        for j in adj[i]:
            if j not in parent:
                parent[j]=i
                order.append(j)
    if len(parent)!=n:return
    routing=[[0]*len(edges) for _ in edges]
    chords=0
    def path(i):
        while i:
            e,sgn=pos[i,parent[i]]
            yield e,sgn
            i=parent[i]
    for e,(i,j) in enumerate(edges):
        if i==parent[j] or j==parent[i]:continue
        routing[e][chords]=1
        for k,v in path(j):routing[k][chords]+=v
        for k,v in path(i):routing[k][chords]-=v
        chords+=1
    if any(not any(r) for r in routing):return # bridge
    return [row[:chords] for row in routing]

def rows(n,edges,cut,P):
    for e,(a,b) in enumerate(edges):
        dd=[]
        for i in range(3):
            row=[0]*(3*(n-1))
            if a:row[3*(a-1)+i]=-1
            if b:row[3*(b-1)+i]=1
            dd.append(row)
        if e==cut:
            yield from dd
        else:
            p=P[e]
            k=next(i for i in range(3) if p[i])
            # Overall factor 1/p[k] irrelevant to rank.
            for l in ((k+1)%3,(k+2)%3):
                yield [p[k]*x-p[l]*y for x,y in zip(dd[l],dd[k])]

def test(n,edges,routing,all_det):
    # Momenta are Kirchhoff sums with zero external injection at leading Taylor order.
    P=[tuple(sum(e*(j+2)**a for j,e in enumerate(r)) for a in (1,2,3)) for r in routing]
    assert all(any(p) for p in P)
    for i in range(n):
        for a in range(3):
            assert sum(((i==x)-(i==y))*p[a] for (x,y),p in zip(edges,P))==0
    incidences=[[] for _ in range(n)]
    for e,(i,j) in enumerate(edges):
        incidences[i].append(e)
        incidences[j].append(e)
    controls=0
    rng=Random(12453)
    for cut in range(len(edges)):
        j=next(i for i in range(1,n) if len(incidences[i])==2 and cut not in incidences[i])
        a,b=incidences[j]
        assert P[a]==P[b] or P[a]==tuple(-x for x in P[b])
        # At all orders a vector supported at vertex j kills every row.
        if all_det:
            T=Matrix(list(rows(n,edges,cut,P)))
            assert T.shape==(3*(n-1),3*(n-1))
            v=Matrix([0]*(3*j-3)+list(P[a])+[0]*(3*(n-1-j)))
            assert T*v==Matrix.zeros(3*(n-1),1)
            assert not T.det(method="domain-ge")
            # Independent momenta need not be a zero-external-momentum routing.
            R=[tuple(rng.randint(1,50) for _ in range(3)) for e in edges]
            if Matrix(list(rows(n,edges,cut,R))).det(method="domain-ge"):controls+=1
    return controls

def main():
    for loops in range(1,4):
        n=2*loops+2
        count=controls=dets=0
        for h in range(2,2*loops+1):
            degrees=[h]+[2]*(h+1)+[3]*(2*loops-h)
            assert len(degrees)==n and sum(degrees)==2*(3*loops+1)
            for edges in graphs(degrees):
                routing=tree_data(n,edges)
                if routing is None:continue
                all_det=(loops<=2 or count%503==0)
                controls+=test(n,edges,routing,all_det)
                count+=1
                dets+=len(edges)*int(all_det)
        print("loops",loops,"labelled per ordered degree sectors",count,
              "cuts",count*(3*loops+1),"full determinants",dets,
              "nonzero off-routing controls",controls)
        assert controls>0
    passed=0
    for n in range(1,301):
        for h in range(2,2*n+1):
            nonroot=2*n+1
            nonroot_ends=2*(3*n+1)-h
            twos=3*nonroot-nonroot_ends
            assert twos==h+1 and twos>2
            passed+=1
    print("degree counts through 300 loops",passed)
if __name__=="__main__":main()
