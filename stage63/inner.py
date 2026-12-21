"""Proper intervals with the operator and action cuts still separate."""
from random import Random
from itertools import combinations
from chains import ThreeArms,Matrix,b,c
from vertices import det


def run(n):
    rng=Random(63191+n)
    rows=nontrivial=0
    for a,z in combinations(range(n+1),2):
        if (a,z)==(0,n):
            continue
        for k in (1,2):
            for dirs in combinations(range(a+1,z+1),k):
                rails=[b]
                for i in range(1,n+1):
                    if i<=a:
                        p=(a-i+1)*b
                    elif i>z:
                        p=-(i-z)*c
                    else:
                        p=Matrix([rng.randint(1,17),rng.randint(-17,-1),4,-2,0,0])
                    if i in dirs:
                        p[4]=1
                    rails.append(p)
                rails.append(-c)
                qs=[x-y for x,y in zip(rails,rails[1:])]
                w=ThreeArms(b,c,qs)
                for pos in range(n+1):
                    for kind in ('c',0,1):
                        e,g,d=w.evaluate(tuple(range(n+1)),pos,kind,True)
                        assert e+g+d==0,(a,z,dirs,pos,kind,e,g,d)
                        if not a<=pos<=z:
                            assert d==0
                        nontrivial+=int(d!=0)
                        rows+=1
    assert not nontrivial
    return rows


def parallel():
    rng=Random(6311)
    tests=cancelled=0
    for n in range(2,6):
        for j in range(n):
            f=tuple(range(j))+((j,j+1),)+tuple(range(j+2,n+1))
            qs=[Matrix([rng.randrange(-9,10) for _ in range(6)]) for _ in range(n+1)]
            # Only the plus means of the two root spokes are parallel.
            # Do not set other components or exterior hats to zero.
            qs[j+1][:2,0]=3*qs[j][:2,0]
            h=0 if j else n
            qs[h]+=b+c-sum(qs,0*b)
            assert det(qs[j],qs[j+1])==0
            w=ThreeArms(b,c,qs)
            for pos in (j,j+1):
                for kind in ('c',0,1):
                    e,g,d=w.evaluate(f,pos,kind,True)
                    assert e+g+d==0
                    tests+=1
                    cancelled+=int(d!=0)
    assert cancelled>0
    return tests,cancelled


if __name__=='__main__':
    for n in range(2,6):
        print(n,'loops, proper interval variance rows',run(n),'all D zero separately',flush=True)
    print('merged pairs, total / nonzero D cancelled by E',*parallel())
