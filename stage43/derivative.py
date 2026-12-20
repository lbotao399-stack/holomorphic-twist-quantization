"""Potential P(gamma,partial c) on holomorphic superfields.

Pass the ordered factors including their two unscaled jets as the dictionary key.
The density coefficient multiplies that actual ordered monomial. C and rho
are those of stage42/eft/charge.py. The source basis and loop factor are unchanged.
"""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"stage42"/"eft"))
from charge import Charge, M, ODD, add, paths
from period import bump, kernel, zero


def odd(x):
    return int(x[0] in ODD)


def plus(j,k):
    return (j[0]+k[0],j[1]+k[1])


@lru_cache(maxsize=8192)
def jet_kernel(center,arms,free,central_legs,integral=kernel):
    """Differentiate a rail by its tip momentum minus all its spoke momenta."""
    terms={(arms,zero(len(arms))):1}
    for i,powers in enumerate(central_legs):
        for spin,n in enumerate(powers):
            for _ in range(n):
                nxt=defaultdict(int)
                for (arm_jets,tip_jets),v in terms.items():
                    nxt[arm_jets,bump(tip_jets,i,spin)]+=v
                    for k in range(len(arms[i])):
                        jets=arm_jets[:i]+(bump(arm_jets[i],k,spin),)+arm_jets[i+1:]
                        nxt[jets,tip_jets]-=v
                terms=nxt
    out=defaultdict(int)
    for (jet_input,extra),v in terms.items():
        for values,p in integral(center,jet_input,len(free)):
            out[tuple(map(plus,values,free+extra))]+=v*p
    return tuple((w,p) for w,p in sorted(out.items()) if p)


class JetCharge(Charge):
    def __init__(self,C,rho,density):
        super().__init__(C,rho,{})
        for fields in density:
            if any(x[0] not in ('gamma','c') for x in fields):
                raise ValueError("The potential must contain only gamma or c jets")
            if sum(map(odd,fields))%2:
                raise ValueError("Expected an even density")
        self.potentials=density
        self.open_arm=lru_cache(maxsize=8192)(self._open_arm)

    def _open_arm(self,field,xs):
        k,i=field
        match,sign=M[k]
        return tuple((r,sign*v) for l,r,v in self.chain(xs) if l==(match,i))

    def _potential(self,word,order,tail,sign,total,restrict_arms):
        root=word[order[0]]
        if any(word[i][0] not in ('b','beta') for i in order):
            return
        match=M[root[0]][0]
        # Euler derivative on the left: Q b = +delta^L_c P, Q beta = -delta_gamma P.
        orientation=1 if root[0]=='b' else -1
        for fields,coeff in self.potentials.items():
            if len(fields)<3 and len(order)>1:
                continue
            centers=[j for j,x in enumerate(fields) if x[:2]==(match,root[1])]
            for j in centers:
                x=fields[j]
                front=orientation*(-1)**(odd(x)*sum(map(odd,fields[:j]))+sum(x[2:]))
                center=plus(x[2:],root[2:])
                unused=fields[:j]+fields[j+1:]
                for arms in paths(order[1:],len(unused)):
                    if restrict_arms is not None and len(arms)!=restrict_arms:
                        continue
                    powers=tuple(tuple(word[k][2:] for k in a) for a in arms)
                    types=tuple(tuple(word[k][:2] for k in a) for a in arms)
                    for free,tips,internal,w in self.assign(types,unused,(),(),sign*front*coeff):
                        letters=tuple(x[:2] for x in free)+tips
                        jet_free=tuple(x[2:] for x in free)
                        for jets,p in jet_kernel(center,powers,jet_free,internal,self.kernel):
                            add(total,tuple(x+y for x,y in zip(letters,jets))+tail,w*p)

    def assign(self,types,unused,tips,internal,weight):
        if not types:
            yield unused,tips,internal,weight
            return
        for i,x in enumerate(unused):
            # Right derivative on the current output, including earlier tips.
            after=sum(map(odd,unused[i+1:]+tips))
            sg=(-1)**(odd(x)*after)
            for r,v in self.open_arm(x[:2],types[0]):
                yield from self.assign(types[1:],unused[:i]+unused[i+1:],
                                       tips+(r,),internal+(x[2:],),weight*v*sg)
