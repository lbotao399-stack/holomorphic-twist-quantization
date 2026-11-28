#!/usr/bin/env python3
"""Original-field source-coalgebra checks, including nonzero BV contacts.

The source homotopy is the symmetric tensor extension of the local-operator
homotopy. It is not assumed to be a derivation or a product map. The binary
source operation is derived from the literal original BV contraction.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json

from all_source_homotopy import OriginalLocalHomotopy, Exact, MC, interpolation


class SourceCoalgebra:
    def __init__(self,model):
        self.model=model;self.S=model.S
        self.atomQ=lru_cache(None)(lambda m:model.Q({m:Exact.const(1)}))
        self.atomH=lru_cache(None)(lambda m:model.H({m:Exact.const(1)}))
        self.atomR=lru_cache(None)(lambda m:model.retained_polynomial({m:Exact.const(1)}))
        self.atomDelta=lru_cache(None)(lambda m:model.Delta({m:Exact.const(1)}))
        self.atomB=lru_cache(None)(self._atom_binary)

    def parity(self,m):return sum(self.S.par[g] for g in m)%2

    def canonical(self,word):
        sign=1;out=[]
        for m in word:
            j=0
            while j<len(out) and out[j]<=m:j+=1
            if self.parity(m):
                if m in out:return None
                sign*=(-1)**sum(self.parity(t) for t in out[j:])
            out.insert(j,m)
        return sign,tuple(out)

    @staticmethod
    def add(*polynomials):
        output={}
        for p in polynomials:
            for word,c in p.items():output[word]=output.get(word,Exact.const(0))+c
        return {w:c for w,c in output.items() if c}

    @staticmethod
    def scale(c,p):
        c=Exact.const(c)
        return {w:c*a for w,a in p.items() if c*a}

    def sub(self,a,b):return self.add(a,self.scale(-1,b))

    def tensor(self,*polynomials):
        result={():Exact.const(1)}
        for p in polynomials:
            out={}
            for word,c in result.items():
                for mono,a in p.items():
                    can=self.canonical(word+(mono,))
                    if can is not None:
                        sign,newword=can
                        out[newword]=out.get(newword,Exact.const(0))+c*a*sign
            result={w:c for w,c in out.items() if c}
        return result

    def unary(self,operation,p,odd):
        out={}
        for word,c in p.items():
            for j,mono in enumerate(word):
                sign=(-1)**sum(self.parity(t) for t in word[:j]) if odd else 1
                for newmono,a in operation(mono).items():
                    can=self.canonical(word[:j]+(newmono,)+word[j+1:])
                    if can is None:continue
                    reorder,newword=can
                    out[newword]=out.get(newword,Exact.const(0))+c*a*sign*reorder
        return {w:c for w,c in out.items() if c}

    def Q(self,p):return self.unary(self.atomQ,p,True)
    def h_sum(self,p):return self.unary(self.atomH,p,True)
    def Delta(self,p):return self.unary(self.atomDelta,p,True)

    def N(self,p):
        return self.sub({w:len(w)*c for w,c in p.items()},self.unary(self.atomR,p,False))

    def H(self,p):
        groups={}
        for word,c in p.items():groups.setdefault(len(word),{})[word]=c
        out={}
        for r,part in groups.items():
            value=self.h_sum(part)
            for coefficient in interpolation(r):
                out=self.add(out,self.scale(coefficient,value))
                value=self.N(value)
        return out

    def R(self,p):
        out={}
        for word,c in p.items():
            out=self.add(out,self.scale(c,self.tensor(*(self.atomR(m) for m in word))))
        return out

    def _atom_binary(self,first,second):
        a={first:Exact.const(1)};b={second:Exact.const(1)}
        # The graded-symmetric degree-one Taylor operation of the Ward
        # vector field: (-1)^|a|{a,b}, including its original Wick sign.
        return self.S.sub(self.S.sub(self.model.Delta(self.S.mul(a,b)),
                                    self.S.mul(self.model.Delta(a),b)),
                          self.S.scale((-1)**self.parity(first),self.S.mul(a,self.model.Delta(b))))

    def B(self,p):
        out={}
        for word,c in p.items():
            for i in range(len(word)):
                for j in range(i+1,len(word)):
                    selected=[i,j]+[k for k in range(len(word)) if k not in (i,j)]
                    exponent=sum(self.parity(word[selected[a]])*self.parity(word[selected[b]])
                                 for a in range(len(word)) for b in range(a+1,len(word)) if selected[a]>selected[b])
                    rest=tuple(word[k] for k in selected[2:])
                    for mono,value in self.atomB(word[i],word[j]).items():
                        can=self.canonical((mono,)+rest)
                        if can is None:continue
                        sign,newword=can
                        out[newword]=out.get(newword,Exact.const(0))+c*value*((-1)**exponent)*sign
        return {w:c for w,c in out.items() if c}

    def D0(self,p):return self.add(self.Q(p),self.B(p))

    def inverse(self,operation,p):
        out={};term=p
        for _ in range(max(map(len,p),default=0)+2):
            out=self.add(out,term)
            term=self.scale(-1,operation(term))
            if not term:return out
        raise AssertionError('source-arity inverse failed to terminate')

    def HB(self,p):return self.H(self.inverse(lambda x:self.B(self.H(x)),p))

    def RB(self,p):
        right=self.inverse(lambda x:self.B(self.H(x)),p)
        return self.inverse(lambda x:self.H(self.B(x)),self.R(right))

    def power(self,operation,p,n):
        for _ in range(n):p=operation(p)
        return p

    def Hquantum(self,p,n):
        return self.scale((-1)**n,self.power(lambda x:self.HB(self.Delta(x)),self.HB(p),n))

    def Rquantum(self,p,n):
        out={}
        for a in range(n+1):
            value=self.power(lambda x:self.Delta(self.HB(x)),p,n-a)
            value=self.RB(value)
            value=self.power(lambda x:self.HB(self.Delta(x)),value,a)
            out=self.add(out,value)
        return self.scale((-1)**n,out)

    def F(self,p,n):
        result=self.scale(-1,self.Rquantum(p,n))
        return self.add(result,p) if n==0 else result

    def K(self,p,n):
        return self.add(*(self.F(self.H(self.F(p,n-a)),a) for a in range(n+1)))

    def E(self,p,n):
        result=self.sub(self.add(self.D0(self.K(p,n)),self.K(self.D0(p),n)),self.F(p,n))
        if n:result=self.add(result,self.Delta(self.K(p,n-1)),self.K(self.Delta(p),n-1))
        return result

    def E_inverse(self,p,n):
        # All E_0 contributions strictly lower source arity. E_j for j>0
        # consumes loop degree, so the joint Neumann series is finite.
        terms=[p]+[{} for _ in range(n)];sums=[{} for _ in range(n+1)]
        for _ in range(n+max(map(len,p),default=0)+2):
            sums=[self.add(a,b) for a,b in zip(sums,terms)]
            new=[]
            for j in range(n+1):
                new.append(self.scale(-1,self.add(*(self.E(terms[j-k],k) for k in range(j+1)))))
            terms=new
            if not any(terms):return sums[n]
        raise AssertionError('joint source-arity/loop Neumann inverse did not terminate')

    def tilde_H(self,p,n):
        return self.add(*(self.K(self.E_inverse(p,n-a),a) for a in range(n+1)))

    def normalized_H(self,p,n):
        result={}
        for a in range(n+1):
            for b in (0,1):
                c=n-a-b
                if c<0:continue
                right=self.tilde_H(p,c)
                middle=self.D0(right) if b==0 else self.Delta(right)
                result=self.add(result,self.tilde_H(middle,a))
        return result

    def records(self,p):
        return [{'source_blocks':[self.model.md.describe(m) for m in word],'coefficient':str(c)}
                for word,c in sorted(p.items())]


def main():
    model=OriginalLocalHomotopy();C=SourceCoalgebra(model);m=model.monomial
    examples=[
        ('negative_charge_pair',[m([('k1',14)]),m([('-k1',32),('-k1',34)])]),
        ('auxiliary_multiplicity',[m([('k1',15),('k1',15)]),m([('-k1',35),('-k1',19)])]),
        ('three_original_sources',[m([('k1',14),('k1',15)]),
                                   m([('-k1',32),('-k1',34),('-k1',19)]),
                                   m([('p1',10),('-p1',31)])]),
        ('vector_and_negative_matter',[m([('k1',4),('p1',12)]),
                                        m([('-k1',28),('-p1',32)]),
                                        m([('p1',11)])]),
        ('internal_BV_pair_negative_source',[m([('k1',15),('-k1',35),('p1',34)]),
                                              m([('-p1',16)])]),
    ]
    checks={};results=[]
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    nonzero_contact=False;nonzero_h_correction=False;nonzero_quantum_remainder=False
    for name,blocks in examples:
        p=C.tensor(*blocks)
        check(name+'_input_nonzero',bool(p))
        check(name+'_free_source_homotopy',not C.sub(C.add(C.Q(C.H(p)),C.H(C.Q(p))),C.sub(p,C.R(p))))
        check(name+'_source_h_square',not C.H(C.H(p)))
        check(name+'_full_source_differential_square',not C.D0(C.D0(p)))
        check(name+'_quantum_unary_anticommutes',not C.add(C.D0(C.Delta(p)),C.Delta(C.D0(p))))
        check(name+'_source_contacts_homotopy',not C.sub(C.add(C.D0(C.HB(p)),C.HB(C.D0(p))),C.sub(p,C.RB(p))))
        nonzero_contact |= bool(C.B(p))
        nonzero_h_correction |= bool(C.sub(C.HB(p),C.H(p)))
        coefficients=[];previous_primitive={}
        for n in range(3):
            Hn=C.Hquantum(p,n)
            left=C.add(C.D0(Hn),C.Hquantum(C.D0(p),n))
            if n:left=C.add(left,C.Delta(C.Hquantum(p,n-1)),C.Hquantum(C.Delta(p),n-1))
            right=C.scale(-1,C.Rquantum(p,n))
            if n==0:right=C.add(right,p)
            check(name+f'_quantum_source_homotopy_hbar{n}',not C.sub(left,right))
            primitive=C.Hquantum(C.D0(p),n)
            if n:primitive=C.add(primitive,C.Hquantum(C.Delta(p),n-1))
            remainder=C.add(C.D0(primitive),C.Delta(previous_primitive))
            retained=C.Rquantum(C.D0(p),n)
            if n:retained=C.add(retained,C.Rquantum(C.Delta(p),n-1))
            actual=C.D0(p) if n==0 else C.Delta(p) if n==1 else {}
            check(name+f'_full_remainder_hbar{n}',not C.sub(actual,C.add(retained,remainder)))
            if n:nonzero_quantum_remainder |= bool(remainder)
            coefficients.append({'hbar_order':n,'homotopy':C.records(Hn),
                                 'explicit_remainder_primitive':C.records(primitive),
                                 'contractible_remainder':C.records(remainder),
                                 'retained_action':C.records(retained),
                                 'full_original_action':C.records(actual)})
            previous_primitive=primitive
        results.append({'name':name,'input':C.records(p),'binary_contact':C.records(C.B(p)),
                        'source_contact_homotopy_correction':C.records(C.sub(C.HB(p),C.H(p))),
                        'coefficients':coefficients})
        print(name,'complete source/contact/quantum identities passed',flush=True)
    check('binary_source_contacts_really_nonzero',nonzero_contact)
    check('contact_correction_to_source_homotopy_really_nonzero',nonzero_h_correction)
    check('positive_loop_contractible_remainder_really_nonzero',nonzero_quantum_remainder)
    direct_normalized=[]
    for name,blocks in (examples[1],examples[-1]):
        p=C.tensor(*blocks);rows=[]
        error0=C.E(p,0)
        check(name+'_direct_error_has_positive_source_loss',all(len(word)<len(blocks) for word in error0))
        for n in (0,1):
            hvalue=C.normalized_H(p,n)
            left=C.add(C.D0(hvalue),C.normalized_H(C.D0(p),n))
            if n:left=C.add(left,C.Delta(C.normalized_H(p,n-1)),C.normalized_H(C.Delta(p),n-1))
            check(name+f'_direct_FKE_normalized_identity_hbar{n}',not C.sub(left,C.F(p,n)))
            square=C.add(*(C.normalized_H(C.normalized_H(p,n-a),a) for a in range(n+1)))
            check(name+f'_direct_FKE_normalized_square_hbar{n}',not square)
            rows.append({'hbar_order':n,'normalized_homotopy':C.records(hvalue),
                         'F_coefficient':C.records(C.F(p,n)),
                         'unnormalized_homotopy':C.records(C.tilde_H(p,n))})
        direct_normalized.append({'source':name,'coefficients':rows})
        print(name,'direct F/K/E inverse and H D H normalization passed',flush=True)
    wrong_input=C.tensor(m([('k1',15)]),m([('-k1',15)]))
    wrong=C.sub(C.add(C.Q(C.h_sum(wrong_input)),C.h_sum(C.Q(wrong_input))),C.sub(wrong_input,C.R(wrong_input)))
    check('negative_control_naive_source_derivation_fails',bool(wrong))
    report={'title':'Original-source coalgebra coherence with every contact term retained',
            'source_homotopy':'Symmetric tensor trick on the explicit original local-operator contraction; finite interpolation in the number of contractible source blocks',
            'source_binary_operation':'Delta(A B) - Delta(A) B - (-1)^|A| A Delta(B)',
            'source_differential':'Q_linear + binary_source_contact + hbar Delta',
            'all_original_fields_retained':True,'negative_charge_sources_retained':True,
            'no_source_multiplicativity_assumption':True,
            'source_arity_inverse':'Finite because every binary-contact insertion lowers source arity by one',
            'examples':results,'wrong_naive_source_derivation_residual':C.records(wrong),
            'direct_F_K_E_inverse_and_normalization':direct_normalized,
            'scope':'Literal free original BV source coalgebra, including its nonlinear Ward contact operation and quantum unary contraction. The all-order interacting renormalized proof is separate.',
            'checks':checks,'check_count':len(checks),'all_pass':all(checks.values())}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'check_count':len(checks),'all_pass':all(checks.values()),
                      'nonzero_binary_contact':nonzero_contact,'nonzero_source_homotopy_correction':nonzero_h_correction,
                      'nonzero_positive_loop_remainder':nonzero_quantum_remainder},indent=2))


if __name__=='__main__':main()
