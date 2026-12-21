"""Check proper connected subgraphs and outer zeroes without dividing by a minor."""
from itertools import combinations, product
from functools import lru_cache
from collections import Counter
from random import Random
from sympy import Matrix, zeros, expand
from trees import Wick, forest, b,c, leaves
from vertices import det


def graph(f):
    # Vertices 0,...,len(f)-1 on the path. Every other vertex
    # belongs to an attached tree. Vertex -1 is the operator.
    edges=[(j,j+1) for j in range(len(f)-1)]
    size=len(f)
    def branch(t,port):
        nonlocal size
        if isinstance(t,int):
            edges.append((-1,port))
            return
        v=size
        size+=1
        edges.append((port,v))
        branch(t[0],v)
        branch(t[1],v)
    for j,t in enumerate(f):
        branch(t,j)
    assert len(edges)==2*size-1
    return edges,size


def subgraphs(f):
    # A connected subtree is determined by its vertices. Choose the
    # incident root lines independently. Keep exactly bridgeless sets.
    edges,size=graph(f)
    spokes=[v for u,v in edges if u==-1]
    adj=[0]*size
    for i,j in edges:
        if i>=0:
            adj[i]|=1<<j
            adj[j]|=1<<i
    for S in range(1,1<<size):
        sites=[i for i in range(size) if S>>i&1]
        valence=[(adj[i]&S).bit_count() for i in sites]
        if sum(valence)!=2*len(sites)-2:
            continue
        opts=[v for v in spokes if S>>v&1]
        if len(opts)<2:
            continue
        for picks in product((0,1),repeat=len(opts)):
            used=[v for v,k in zip(opts,picks) if k]
            if len(used)<2:
                continue
            # A tree plus the root is bridgeless iff each tree leaf
            # attaches to the root (twice for an isolated vertex).
            if any(deg+used.count(i)<2 for i,deg in zip(sites,valence)):
                continue
            k=len(used)
            lines=k+len(sites)-1
            loops=lines-len(sites)
            ports=sum(3-deg-used.count(i) for i,deg in zip(sites,valence))
            assert loops==k-1 and lines-2*loops==ports-1 and ports>=1
            if ports==1:
                assert any(used.count(i)==2 for i in sites)
            if len(f)==size and ports==2:
                assert used==list(range(sites[0],sites[-1]+1))==sites
            for j in set(spokes):
                if spokes.count(j)==2 and j in sites:
                    assert used.count(j)>0
            yield ports,loops,lines


def check_classes():
    for n in range(1,7):
        counts=Counter()
        for f in forest(tuple(range(n+1))):
            if len(f)==1:
                continue
            graph_counts=Counter(ports for ports,_,_ in subgraphs(f))
            if len(f)==n+1:
                assert graph_counts[2]==n*(n+1)//2 and not graph_counts[1]
            counts.update(graph_counts)
        print(n,'loops, connected bridgeless components by port number',dict(sorted(counts.items())),flush=True)


def check_interval(n,a,z,directions,rng):
    # Inner Gaussian variance. The two outside paths have one external
    # momentum each, but the inner plus rails are completely arbitrary.
    rails=[b]
    for j in range(1,n+1):
        if j<=a:
            p=(a+1-j)*b
        elif j>z:
            p=-(j-z)*c
        else:
            p=Matrix([rng.randint(1,13),-rng.randint(1,13),7,-3,0,0])
        if j in directions:
            p[4]=1
        rails.append(p)
    rails.append(-c)
    qs=[x-y for x,y in zip(rails,rails[1:])]
    assert not any(q[4] for i,q in enumerate(qs) if i<a or i>z)
    if a:
        assert det(rails[0],qs[0])==0
    else:
        assert det(rails[-2],qs[-1])==0
    w=Wick(b,c,qs)
    f=tuple(range(n+1))
    tests=0
    for pos in range(a,z+1):
        v,dual=w.path(f,pos,None)
        assert not any(v) and not dual,(n,a,z,directions,pos,v,dual)
        tests+=2
        if pos==n:
            for change in range(-1,n):
                assert not w.path(f,pos,change)
                tests+=1
    return tests


def check_inner():
    rng=Random(6220)
    for n in range(2,6):
        controls=tests=0
        for a,z in combinations(range(n+1),2):
            if a==0 and z==n:
                continue
            for k in (1,2):
                for dirs in combinations(range(a+1,z+1),k):
                    tests+=check_interval(n,a,z,dirs,rng)
                    controls+=1
        print(n,'loops, proper intervals',n*(n+1)//2-1,
              'variance probes',controls,'individual Wick rows',tests,flush=True)


if __name__=='__main__':
    check_classes()
    check_inner()
