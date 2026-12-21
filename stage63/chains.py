"""All placements in open trees. Keep E, the Fierz defect and ghost routes distinct."""
from functools import lru_cache
from random import Random
from itertools import product,permutations
from math import prod
from joint import (I,Matrix,zeros,prop,mix,fermion,conversion,operator,defect,literal,
                   L,source,outgoing,parameters,sp)
from trees import Wick, forest, leaves, kernel, b, c, canonical
from vertices import three_fast, insert


class ThreeArms(Wick):
    def __init__(self,b,c,qs):
        super().__init__(b,c,qs)
        self.arm=lru_cache(None)(self._arm)
        self.middle=lru_cache(None)(self._middle)

    def _arm(self,right,path,allow_ghost):
        r=self.c if right else self.b
        spin=I*L(r)/2
        ghost=int(allow_ghost)
        vector=zeros(6,1)
        for t in path:
            q=self.momentum(t)
            v=self.branch(t,None)
            e=sum((self.branch(t,i) for i in leaves(t)),zeros(1,16))
            vector=three_fast(r,q,vector,v)+conversion(spin,e)
            z=spin*fermion(v)
            ghost=ghost*insert(v,r,q)-(z*mix.T)[0]
            spin=z*prop(q-r)
            r-=q
        return r,spin,ghost,vector

    def _middle(self,t,pos,kind):
        if isinstance(t,int):
            assert t==pos
            return source(kind,self.momentum(t))
        l,r=t
        if pos in leaves(l):
            leg,other,sign=l,r,1
        else:
            leg,other,sign=r,l,-1
        w,x=self.middle(leg,pos,kind)
        w,x=outgoing(self.momentum(leg),self.momentum(other),w,x,self.branch(other,None))
        return sign*w,sign*x

    def evaluate(self,f,pos,kind,full=False):
        i,= [j for j,t in enumerate(f) if pos in leaves(t)]
        left=f[:i]
        right=f[i+1:][::-1]
        q=self.momentum(f[i])
        w,x=self.middle(f[i],pos,kind)
        r,a,ga,v=self.arm(False,left,True)
        s,z,gz,u=self.arm(True,right,True)
        assert r+s==q
        # Lc is the external (unmixed) ghost contribution. It may
        # emerge on either side. The physical spinor has w=0.
        _,_,ha,_=self.arm(False,left,False)
        _,_,hz,_=self.arm(True,right,False)
        gl=I*(q.T*metric*v)[0]*w
        gr=I*(q.T*metric*u)[0]*w
        ll=(x*fermion(v)*z.T)[0]+(x*fermion(u)*a.T)[0]
        edir=-gl*(gz-hz)-gr*(ga-ha)
        emix=-gl*hz-gr*ha-ll
        d=sum(sum(rows) for rows in literal(a,x,z)) if full else sum(defect(a,x,z))
        return tuple((-1)**len(right)*value for value in (edir,emix,d))

    def check_position(self,f,pos,kind,full=False):
        parts=self.evaluate(f,pos,kind,full)
        if kind!='c':
            assert parts[0]==0
        rails=[self.b]
        for t in f:
            rails.append(rails[-1]-self.momentum(t))
        val=kernel(rails)*prod(self.reduced(t) for t in f)
        expect=val*(1 if kind=='c' else I*self.qs[pos][kind]/2)
        dif=sp.expand(sum(parts)-expect)
        assert not dif,(f,pos,kind,dif)
        return tuple(sp.expand(x) for x in parts)


from vertices import metric


def symbolic():
    for n in range(1,4):
        qs=[parameters(s) for s in 'pqr'[:n]]
        qs.append(b+c-sum(qs,zeros(6,1)))
        w=ThreeArms(b,c,qs)
        count=0
        sizes=[]
        for pos in range(n+1):
            for k in ('c',0,1):
                parts=w.check_position(tuple(range(n+1)),pos,k,True)
                sizes.append([len(u.as_ordered_terms()) if u else 0 for u in parts])
                count+=1
        print(n,'loops, symbolic placements',count,'max Lc E / LL E / LL D terms',
              *(max(col) for col in zip(*sizes)),flush=True)


def distinct():
    rng=Random(6319)
    for n in range(1,6):
        p,z=2*b-3*c,4*b+5*c
        qs=[Matrix([rng.randrange(-7,8) for _ in range(6)]) for _ in range(n)]
        qs.append(p+z-sum(qs,zeros(6,1)))
        w=ThreeArms(p,z,qs)
        counts=[0]*5
        orders=permutations(range(n+1)) if n<=3 else (tuple(range(n+1)),)
        for order in orders:
            for f in forest(order):
                if n<=3 and not all(map(canonical,f)):
                    continue
                counts[0]+=1
                for t in f:
                    for pos in leaves(t):
                        for k in ('c',0,1):
                            parts=w.check_position(f,pos,k,True)
                            counts[1]+=1
                            counts[2]+=int(len(leaves(t))!=1)
                            counts[3]+=int(parts[2]!=0)
                            counts[4]+=int(sum(parts)!=0)
        print(n,'loops, trees / placements / on merged input / D nonzero / total nonzero',
              *counts,flush=True)


if __name__=='__main__':
    symbolic()
    distinct()
