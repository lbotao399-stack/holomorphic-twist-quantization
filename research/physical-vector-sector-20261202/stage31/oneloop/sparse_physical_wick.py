"""Exact sparse contraction of one labeled physical edge."""
from functools import lru_cache


class SparseWick:
    def __init__(self, md, engine, edges, derivations):
        self.md,self.S,self.E,self.edge,self.dg=md,md.S,engine,edges,derivations

    @lru_cache(None)
    def constant(self,j,x,y,mode,closure):
        S,E=self.S,self.E
        one=E.Exact.const(1)
        if closure:
            X=S.mul({(x,):one},{(y,):one})
            out=(S.scale(-1,self.edge[j].laplacian(1)(X)) if mode
                 else E.MC.physical_propagator(self.md,self.edge[j],self.dg[j],X))
        else:
            F,G={(x,):one},{(y,):one}
            out=(E.MC.physical_heat(self.md,self.edge[j],F,G) if mode
                 else E.MK.cross_propagator(self.md,self.edge[j],self.dg[j],F,G))
        assert not set(out)-{()}
        return out.get((),0)

    def group(self,j,polynomial,right,mark):
        S=self.S
        out={}
        # Each endpoint enters exactly once on either side before joining.
        idx={self.md.idx[f'k{j}'],self.md.idx[f'-k{j}']}
        for word,c in polynomial.items():
            slots=[i for i,x in enumerate(word) if x//self.E.MC.NP in idx]
            assert len(slots)==1
            i=slots[0]
            x=word[i]
            residual=word[:i]+word[i+1:]
            moving=word[i+1:] if right else word[:i]
            exponent=S.par[x]*sum(S.par[a] for a in moving)
            if mark and right:
                exponent+=sum(S.par[a] for a in residual)
            d=out.setdefault(x,{})
            assert residual not in d
            d[residual]=c*(-1 if exponent%2 else 1)
        return out

    def cross(self,j,F,G,mark=False):
        S=self.S
        left=self.group(j,F,True,mark)
        right=self.group(j,G,False,mark)
        out={}
        for x,F1 in left.items():
            for y,G1 in right.items():
                k=self.constant(j,x,y,mark,False)
                if k:
                    out=S.add(out,S.mul(F1,S.scale(k,G1)))
        return out

    def close(self,j,F,mark=False):
        S=self.S
        out={}
        idx={self.md.idx[f'k{j}'],self.md.idx[f'-k{j}']}
        for word,c in F.items():
            slots=[i for i,x in enumerate(word) if x//self.E.MC.NP in idx]
            assert len(slots)==2
            i,l=slots
            x,y=word[i],word[l]
            k=self.constant(j,x,y,mark,True)
            if not k:
                continue
            residual=word[:i]+word[i+1:l]+word[l+1:]
            exponent=S.par[x]*sum(S.par[a] for a in word[i+1:l]+word[l+1:])
            exponent+=S.par[y]*sum(S.par[a] for a in word[l+1:])
            if mark:
                exponent+=sum(S.par[a] for a in residual)
            v=c*k*(-1 if exponent%2 else 1)
            out[residual]=out.get(residual,0)+v
        return S.clean(out)

    def cross_close(self,j,l,F,G,mark_cross=False,mark_close=False):
        """Join the final vertex and close the other edge before multiplying."""
        S=self.S
        idx={self.md.idx[f'k{l}'],self.md.idx[f'-k{l}']}
        NP=self.E.MC.NP

        def two_slots(poly,right):
            ans={}
            for x,rows in self.group(j,poly,right,mark_cross).items():
                for m,a in rows.items():
                    es=[u for u in m if u//NP in idx]
                    assert len(es)==1
                    ans.setdefault((x,es[0]),[]).append((m,a))
            return ans

        out={}
        L,R=two_slots(F,True),two_slots(G,False)
        for (x,u),A in L.items():
            for (y,v),B in R.items():
                kc=self.constant(l,min(u,v),max(u,v),mark_close,True)
                if not kc:
                    continue
                kj=self.constant(j,x,y,mark_cross,False)
                if not kj:
                    continue
                k=kj*kc
                for a,ca in A:
                    for b,cb in B:
                        t=S.mmul(a,b)
                        if t is None:
                            continue
                        s,word=t
                        i,h=word.index(min(u,v)),word.index(max(u,v))
                        assert i<h
                        residual=word[:i]+word[i+1:h]+word[h+1:]
                        after=sum(S.par[w] for w in word[h+1:])
                        exp=S.par[word[i]]*sum(S.par[w] for w in word[i+1:h])
                        exp+=(S.par[word[i]]+S.par[word[h]])*after
                        if mark_close:
                            exp+=sum(S.par[w] for w in residual)
                        z=ca*cb*k*(s*(-1 if exp%2 else 1))
                        out[residual]=out[residual]+z if residual in out else z
        return S.clean(out)
