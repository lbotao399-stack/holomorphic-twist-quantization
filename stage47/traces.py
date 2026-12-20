"""Trace contractions at arbitrary ranks from the two-loop formula, preserving odd cyclic signs."""
from itertools import permutations,product
from collections import Counter
from fractions import Fraction

def sign(perm):
    return (-1)**sum(x>y for i,y in enumerate(perm) for x in perm[:i])
def canonical(links):
    # link slots 0,1 odd. Enumerate starts and component orders of all oriented traces.
    assert sorted(a for a,b,c in links)==sorted(b for a,b,c in links)
    candidates={}
    for perm in permutations(range(4)):
        words=[]
        for i in perm:
            p,q,s=links[i]
            if words and words[-1][1]!=words[-1][0]:
                if p!=words[-1][1]: break
                words[-1][1]=q
                words[-1][2]+=s
            else: words.append([p,q,s])
        else:
            assert all(a==b for a,b,s in words)
            key=tuple(s for a,b,s in words)
            if perm.index(0)>perm.index(1): sgn=-1
            else: sgn=1
            if key in candidates and candidates[key]!=sgn: return (),0
            candidates[key]=sgn
    t=min(candidates)
    return t,candidates[t]

def calculate():
    total=Counter()
    # Root indices 0..3 start on right, potential indices 4..7 on left.
    spaces='RLRLLRLR'
    for slots,sgn in [((0,1,2,3),1),((0,3,2,1),-1)]:
        for perm in permutations(range(3)):
            for sides in product(range(2),repeat=2):
                w=-Fraction(sgn*sign(perm),6)*(-1)**sum(sides)
                u=list(range(8))
                def join(a,b):
                    assert spaces[a]==spaces[b]
                    src,dest=u[b],u[a]
                    for k in range(len(u)):
                        if u[k]==src: u[k]=dest
                links=[]
                for j,l in enumerate(perm):
                    z=slots[l]
                    a,b=4+z,4+(z+1)%4
                    if j==1: join(a,l+1); join(b,l)
                    elif sides[j//2]:
                        join(a,l+1); links.append((l,b,spaces[l]))
                    else:
                        join(b,l); links.append((a,l+1,spaces[a]))
                z=slots[3]
                links.extend([(3,0,'A'),(4+z,4+(z+1)%4,'B')])
                links=[(u[i],u[j],s) for i,j,s in links]
                left=set(u)-{i for i,j,s in links}
                n=sum(spaces[i]=='L' for i in left)
                m=len(left)-n
                words,f=canonical(links)
                if f: total[words,n,m]+=w*f
    return {k:w for k,w in total.items() if w}

if __name__=='__main__':
    for x,k in sorted(calculate().items()):print(x,k)

def trace(t,word):
    from jets import X,P
    out=P()
    shape=[t.t.ranks[int(i in 'BR')] for i in word]
    for coords in product(*(range(n) for n in shape)):
        v=1
        for s,i,j in zip(word,coords,coords[1:]+coords[:1]):
            if s in 'LR':
                v*=X('c',t.t.gauge.index((int(s=='R'),i,j))).D(2)
            else:
                v*=X('p',t.t.matter.index((0 if s=='A' else 3,i,j)))
        out+=v
    return out

def polys(t):
    from jets import P,X
    out={}
    cache={}
    for (words,n,m),k in sorted(calculate().items()):
        v=k*X('W')
        for w in words:
            if w not in cache: cache[w]=trace(t,w)
            v*=cache[w]
        out[n,m]=out.get((n,m),P())+v
    return out
