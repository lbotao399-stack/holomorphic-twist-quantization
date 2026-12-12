"""Formal Euclidean hat-Clifford replay for the bosonic antifield channels."""
from collections import defaultdict
from itertools import product
from fractions import Fraction as Q

def gamma_word(*vectors):
    q={0:Q(1)}
    for a in vectors:
        y=defaultdict(Q)
        for blade,v in q.items():
            for i,x in enumerate(a):
                sign=(-1)**((blade>>(i+1)).bit_count())
                y[blade ^ (1<<i)]+=sign*v*x
        q={k:v for k,v in y.items() if v}
    return q
def linadd(words):
    w=defaultdict(Q)
    for factor, w0 in words:
        for blade,value in w0.items():
            w[blade]+=factor*value
    return {k:v for k,v in w.items() if v}

tests=0
for h in range(1,8):
    axes=[tuple(int(i==j) for i in range(h)) for j in range(h)]
    for k in [tuple(i+1 for i in range(h)),tuple((-1)**i for i in range(h))]:
        k2=sum(i*i for i in k)
        hat=gamma_word(k)
        assert linadd((1,gamma_word(v,k,v)) for v in axes)==linadd([(2-h,hat)])
        assert linadd((k[i]*k[j],gamma_word(v,k,w)) for i,v in enumerate(axes) for j,w in enumerate(axes))==linadd([(k2,hat)])
        for r in range(5):
            # W: r slashes after the mixing collapse; D dagger: r+1.
            for terminal in ['W','Dbar','Dhat']:
                slashes=r+int(terminal!='W')
                for hats in product([False,True], repeat=slashes):
                    nh=sum(hats)
                    bars=r+slashes-nh+int(terminal=='Dbar')
                    if bars%2: continue
                    for v in axes+[k]:
                        if terminal=='Dhat':
                            assert nh%2==1
                            # Linear mark with k and an independent terminal index.
                            linear=gamma_word(k,*([k]*nh),v)
                            assert all(blade.bit_count()==1 for blade in linear)
                            # Connection mark with two hat vector endpoints:
                            metric=linadd((1,gamma_word(w,*([k]*nh),w)) for w in axes)
                            direction=gamma_word(k,*([k]*nh),k)
                            assert all(blade.bit_count()==1 for blade in list(metric)+list(direction))
                        else:
                            assert nh%2==0
                            assert all(blade.bit_count()==1 for blade in gamma_word(v,*([k]*nh)))
                        tests+=1
# Odd degree alone was not used: a three-index hat tensor can be nonzero.
assert gamma_word((1,0,0),(0,1,0),(0,0,1))=={7:Q(1)}
print(f'{tests} exact word checks, two transport contractions, and rank-three control passed.')
