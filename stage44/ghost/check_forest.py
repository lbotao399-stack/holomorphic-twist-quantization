"""Direct exact integrations. Compare only after summing cut/forest channels."""
from itertools import product, combinations_with_replacement
from fractions import Fraction as Fr
from collections import Counter
from pathlib import Path
import sys

from calculate import assemble,reduce,combined,add,orderings
from contractions import test_mixing
from graphs import ROOT
sys.path.insert(0,str(ROOT/'stage42'/'eft'))
from period import fan_moment

FIN=(0,0,0)

def jets(n):
    # All dotted slots up to degree three on one factor, then all one-per-site jets.
    return tuple(d for m in range(4) for d in combinations_with_replacement((0,1),m))+tuple(
          tuple(2*i+d for i,d in enumerate(word)) for word in product((0,1),repeat=n+1))

def target(word,data):
    n=len(word)-1
    out=Counter()
    for key,inp in orderings(word).items():
        for j in data:
            jet=tuple(sorted(2*inp.index('ABE'[d//2])+d%2 for d in j))
            powers=tuple((jet.count(2*i),jet.count(2*i+1)) for i in range(n+1))
            out[key,'CD',jet,FIN]=(-1)**n*fan_moment(powers)
            if 'c' not in word:
                out[key,'DC',jet,FIN]=-fan_moment(tuple((v,u) for u,v in powers))
    return out

def check(word,channels,data):
    allrows=Counter()
    for ch in channels:
        stats,counts,raw=assemble(word,ch,0,data)
        rows=reduce(word,ch,raw)
        by_colour=combined(raw,(0,3,4))
        assert all(k==FIN for ck,jet,k in by_colour),[(i,j) for i,j in by_colour.items() if i[-1]!=FIN][:6]
        print(word,ch,"Wick contractions",sum(x for (p,t),x in stats.items() if t=='all'),
              "nonzero open rows",len(by_colour),"residual Laurent/log terms",0,flush=True)
        for k,v in sorted(rows.items()):
            if not k[-2] and (word!='cff' or k[0]!='ffc'):
                print(' ',k[0],k[3],k[1],k[2],k[-1],v)
        if word=='cff' and ch=='LL':
            # The two cut origins and the lower poles are separately nonzero.
            for i,ratio in [('cff',1),('fcf',-2),('ffc',1)]:
                assert rows[i,'D','G','CD',(),(-1,0,0)]==Fr(ratio,384)
                assert rows[i,'D','pole','CD',(),(0,0,1)]==Fr(ratio,192)
        for k,v in combined(rows,(0,3,4,5)).items():
            add(allrows,k,v)
    expect=target(word,data)
    assert allrows==expect,[(i,allrows[i],expect[i]) for i in set(allrows)|set(expect) if allrows[i]!=expect[i]][:6]
    for k,vals in orderings(word).items():
        print(k,'first-site test jets in input order',end=' ')
        print(' '.join(str(allrows[k,'CD',tuple(2*vals.index('A')+x for x in ds),FIN])
                        for ds in data[:10]))
        if len(data)<=10:
            continue
        print(k,'one derivative per factor in graph order',end=' ')
        print(' '.join(str(allrows[k,'CD',tuple(sorted(2*vals.index('ABE'[x//2])+x%2 for x in ds)),FIN])
                        for ds in data[10:]))
    print("all",len(expect),"entries equal to the independent ordered-simplex moments",flush=True)
    return len(expect)

def main():
    test_mixing()
    n=check('cf',('Lc','LL'),jets(1))
    n+=check('ff',('cA','LA'),((),))
    n+=check('cff',('Lc','LL'),jets(2))
    n+=check('fff',('LV',),jets(2))
    n+=check('fff',('cA','LA'),jets(2))
    stats,counts,raw=assemble('fff','LV',1,((),))
    assert not combined(raw,(0,3,4))
    print("longitudinal V in all open colours: zero")
    print("total nonzero tests",n)

if __name__=='__main__':
    main()
