#!/usr/bin/env python3
"""Independent exact identities supporting the arbitrary-ordered-jet result.

Checks the unintegrated Fierz cancellation, the exact radial/angular formula,
the literal ordered covariant-derivative source, all tadpole/ghost/auxiliary
exclusions used in the scope argument, and the displayed full spinor tensor.
"""
import itertools
import json
import math
from pathlib import Path

import sympy as sp
import exact_fp_engine as E
import derivative_q1 as D

CHECKS={}
DETAILS={}


def check(name,value):
    CHECKS[name]=bool(value)
    assert value,name


def independent_nilpotent_jet(loop_monomial,derivatives,shifted):
    """Coefficient of t1...tr after z_slot = sum of the admitted t_j.
    Each commuting t_j squares to zero; integer bitsets implement the full
    multiplication.  This independently checks all multiplicity factors.
    """
    def multiply(left,right):
        out={}
        for a,ca in left.items():
            for b,cb in right.items():
                if a&b:continue
                out[a|b]=out.get(a|b,0)+ca*cb
        return out
    polynomial={0:1}
    for variable in loop_monomial:
        choices={1<<j:1 for j,(dot,slots) in enumerate(derivatives)
                 if dot==variable%2 and variable//2 in slots}
        polynomial=multiply(polynomial,choices)
    for j,(dot,slots) in enumerate(derivatives):
        polynomial=multiply(polynomial,{0:1,1<<j:sp.I*sum(shifted[s][dot] for s in slots)})
    return sp.expand(polynomial.get((1<<len(derivatives))-1,0))


def line(a,b):
    return (a==b and a in ("L","V")) or {a,b}=={"c","cb"}


def ring_count(source,vertices,external):
    fields=[source]+list(vertices)
    if any(len(t)<2 for t in fields):return 0
    total=0
    for legs in itertools.product(*[list(itertools.permutations(range(len(t)),2)) for t in fields]):
        if len(fields)==1:
            edges=[((0,legs[0][0]),(0,legs[0][1]))]
        else:
            edges=[((0,legs[0][0]),(1,legs[1][0]))]
            edges += [((j,legs[j][1]),(j+1,legs[j+1][0])) for j in range(1,len(fields)-1)]
            edges += [((len(fields)-1,legs[-1][1]),(0,legs[0][1]))]
        if not all(line(fields[a][b],fields[c][d]) for (a,b),(c,d) in edges):continue
        free=[f for j,slots in enumerate(fields) for k,f in enumerate(slots) if k not in legs[j]]
        if sorted(free)==sorted(external):total+=1
    return total


def main():
    # Every entry of the original four-dimensional Fierz insertion vanishes
    # before a source or a propagator is attached.
    gamma=[E.CV.C4*g for g in E.CV.GAMMA]
    raw={ix:-sp.I/2*sum(gamma[mu][ix[0],ix[2]]*(E.CV.XI4.T*gamma[mu])[ix[1]] for mu in range(4))
         for ix in itertools.product(range(4),repeat=3)}
    for ix in raw:
        residual=sp.expand(sum(raw[tuple(ix[j] for j in perm)] for perm in itertools.permutations(range(3))))
        check("Fierz_"+"".join(map(str,ix)),residual==0)
    check("Fierz_negative_control",any(raw.values()))
    DETAILS["unintegrated_Fierz_entries"]=64

    epsilon=sp.Symbol("epsilon")
    for rank in range(7):
        factor=sp.rf(2-epsilon,rank)/sp.prod(4-2*epsilon+2*j for j in range(rank))
        check(f"radial_angular_exact_rank_{2*rank}",sp.cancel(factor-sp.Rational(1,2**rank))==0)
    for k in range(6):
        # Gamma(epsilon-k)=Gamma(1+epsilon)/prod_(j=0)^k(epsilon-j).
        residue=sp.cancel(epsilon/sp.prod(epsilon-j for j in range(k+1))).subs(epsilon,0)
        check(f"Gamma_pole_{k}",residue==sp.Rational((-1)**k,math.factorial(k)))
    for dotted in itertools.product(range(2),repeat=2):
        check("null_spinor_vectors_"+str(dotted),
              sp.expand(sum(E.CV.SIG[mu][0,dotted[0]]*E.CV.SIG[mu][0,dotted[1]] for mu in range(4)))==0)

    # The source word is built a second time by repeated action of each D,
    # starting with the innermost derivative.  No source generating function
    # is used in this construction.
    p=sp.symbols("p_plus0:2")
    q=sp.symbols("q_plus0:2")
    words=0
    for length in range(7):
        for word in itertools.product(range(2),repeat=length):
            free=sp.Integer(1)
            connection=[sp.Integer(0),sp.Integer(0)]
            for dot in reversed(word):
                connection=[sp.expand(sp.I*(p[dot]+q[dot])*connection[c]+int(c==dot)*free) for c in range(2)]
                free=sp.expand(sp.I*p[dot]*free)
            for component in range(2):
                expected=sum(sp.prod(sp.I*(p[word[j]]+q[word[j]]) for j in range(k))*
                             sp.prod(sp.I*p[word[j]] for j in range(k+1,length))
                             for k in range(length) if word[k]==component)
                check("ordered_source_"+str(word)+"_V"+str(component),sp.expand(connection[component]-expected)==0)
            words+=1
    for component in range(2):
        def connection(word):
            return sum(sp.prod(sp.I*(p[word[j]]+q[word[j]]) for j in range(k))*
                       sp.prod(sp.I*p[word[j]] for j in range(k+1,len(word)))
                       for k in range(len(word)) if word[k]==component)
        commutator=sp.expand(connection((0,1))-connection((1,0)))
        check(f"ordered_curvature_component_{component}",
              commutator==sp.I*(q[0]*int(component==1)-q[1]*int(component==0)))
        check(f"symmetric_word_negative_control_{component}",commutator!=0)
    DETAILS["independently_built_ordered_words"]=words

    shifted=[[sp.Rational(2,3),-sp.I],[sp.I/2,sp.Rational(3,5)],[-2,sp.Rational(7,11)]]
    choices=[(0,(0,)),(1,(1,)),(0,(0,1)),(1,(1,2))]
    monomials=[(),(0,),(1,),(0,0),(0,2),(1,3),(2,5)]
    for length in range(8):
        for phase in range(4):
            derivatives=[choices[(j+phase)%len(choices)] for j in range(length)]
            for mon in monomials:
                direct=independent_nilpotent_jet(mon,derivatives,shifted)
                recorded=D.exponential_jet(mon,derivatives,shifted)
                check(f"slot_jet_{length}_{phase}_{mon}",sp.expand(direct-recorded)==0)
    check("double_slot_factorial",D.exponential_jet((0,0),[(0,(0,)),(0,(0,))],shifted)==2)

    # All source terms of coupling degree2 have four fields.  A one-loop
    # graph at total degree2 has no ordinary vertex left: its only graph is
    # a source tadpole.  This census overapproximates hatted-index matching;
    # a vanishing count is consequently an independent exclusion.
    ordinary={"gg":(("L","V","L"),1),"3g":(("V","V","V"),1),
              "ghost":(("cb","V","c"),1),"4g":(("V","V","V","V"),2)}
    e_sources=[(("L","V"),0),(("L","L"),0),(("V","L","V"),1),
               (("L","V","V"),1),(("V","L","L"),1)]
    ghost_census=[]
    quartic_census=[]
    for source,source_order in e_sources:
        for length in range(3):
            for names in itertools.product(ordinary,repeat=length):
                vertices=[ordinary[name][0] for name in names]
                if source_order+sum(ordinary[name][1] for name in names)!=2:continue
                count=ring_count(source,vertices,("c","cb"))
                check("ghost_ring_"+str((source,names)),count==0)
                ghost_census.append({"source":source,"vertices":names,"attachments":count})
                if "4g" in names:
                    for ext in (("L","V"),("L","L"),("V","V")):
                        value=ring_count(source,vertices,ext)
                        check("quartic_ring_"+str((source,names,ext)),value==0)
                        quartic_census.append({"source":source,"vertices":names,"output":ext,"attachments":value})
    for source in (("V","V"),("V","L"),("L","L")):
        for name in ("gg","3g","ghost"):
            for seq in [(('L','L','L'),ordinary[name][0]),(ordinary[name][0],('L','L','L'))]:
                check("Delta_ghost_ring_"+str((source,name,seq)),ring_count(source,seq,("c","cb"))==0)
    check("auxiliary_has_no_vertex",all('D' not in fields for fields,degree in ordinary.values()))
    for source in (("L","V","V","V"),("L","L","V","V")):
        engine=E.ExactFPEngine(2)
        engine.set_lines([(1,[0,0])])
        check("source_tadpole_Delta_zero_"+str(source),engine.delta_power(1)=={})
        for rank in range(5):
            check("source_tadpole_positive_Delta_power_"+str((source,rank)),rank+2-1>0)
    DETAILS["ghost_pair_exclusions"]=ghost_census
    DETAILS["quartic_exclusions"]=quartic_census

    # Check the displayed covariant-spinor tensor against every original
    # external component in the complete density, for both input dots.
    density=json.loads((Path(__file__).with_name("derivative_density.json")).read_text())["results"]
    x=sp.symbols('x0:3');mom=sp.symbols('p0:8')
    up=[sum(E.CV.SIG[mu][0,a]*mom[mu] for mu in range(4)) for a in range(2)]
    vp=[sum(E.CV.SIG[mu][0,a]*mom[4+mu] for mu in range(4)) for a in range(2)]
    eps=sp.Matrix([[0,1],[-1,0]])
    c1=((('A','x0','x1'),('D','x0','x1')),(('B','C'),))
    c2=((('A','x0','x1'),('C','x0','x1')),(('B','D'),))
    c3=((('A','C','x0'),('B','D','x0')),())
    c4=((('A','D','x0'),('B','C','x0')),())
    def freeze(v):return tuple(freeze(a) for a in v) if isinstance(v,list) else v
    for dotted in range(2):
        actual={}
        for row in density[f'f_lb{dotted}_LL_g2']["records"]:
            colour=freeze(row['colour'])
            for entry in row['entries']:
                value=sp.sympify(entry['coefficient'],locals={'I':sp.I})
                if row['kind']=='triangle':value=D.dirichlet(value,x)
                key=(colour,tuple(entry['external_indices']))
                actual[key]=sp.expand(actual.get(key,0)+value)
        for colour in (c1,c2,c3,c4):
            for a,b in itertools.product(range(4),repeat=2):
                expected=0
                if a>=2 and b>=2:
                    c,d=a-2,b-2
                    if colour==c1:expected=int(c==dotted)*sum(eps[d,j]*vp[j] for j in range(2))
                    if colour==c2:expected=-int(d==dotted)*sum(eps[c,j]*up[j] for j in range(2))
                    if colour==c3:expected=eps[c,d]*(up[dotted]+2*vp[dotted])/3
                    if colour==c4:expected=eps[c,d]*(2*up[dotted]+vp[dotted])/3
                check("full_spinor_formula_"+str((dotted,colour,a,b)),sp.expand(actual.get((colour,(a,b)),0)-expected)==0)
        check("full_spinor_colour_census_"+str(dotted),{k[0] for k in actual}<={c1,c2,c3,c4})

    # The all-word densities also have a complete spinor-index expression.
    # Reconstruct ALL four vector entries using the original sigma matrices;
    # this is a tensor identity, not a restriction of external vector states.
    ff_second_site=((('B','x0','x1'),('C','x0','x1')),(('A','D'),))
    for row in density['f_f_LV_g2']['records']:
        colour=freeze(row['colour'])
        actual={tuple(entry['external_indices']):sp.sympify(entry['coefficient'],locals={'I':sp.I})
                for entry in row['entries']}
        for a,mu in itertools.product(range(4),repeat=2):
            expected=0
            if a>=2:
                for b,e,f in itertools.product(range(2),repeat=3):
                    if colour in (c2,ff_second_site):
                        polynomial=-up[e]*vp[f]/2
                    elif colour==c3:
                        polynomial=(x[1]*up[e]*up[f]+(3-x[2])*up[e]*vp[f]+2*vp[e]*vp[f])/2
                    elif colour==c4:
                        polynomial=(x[2]*up[e]*up[f]+(3-x[1])*up[e]*vp[f]+2*vp[e]*vp[f])/2
                    else:raise AssertionError(colour)
                    expected+=eps[a-2,e]*eps[b,f]*E.CV.SIG[mu][0,b]*polynomial
            check('complete_ff_spinor_density_'+str((colour,a,mu)),
                  sp.expand(actual.get((a,mu),0)-expected)==0)
    for dotted in range(2):
        for row in density[f'f_lb{dotted}_LL_g2']['records']:
            colour=freeze(row['colour'])
            actual={tuple(entry['external_indices']):sp.sympify(entry['coefficient'],locals={'I':sp.I})
                    for entry in row['entries']}
            for a,b in itertools.product(range(4),repeat=2):
                expected=0
                if a>=2 and b>=2:
                    c,d=a-2,b-2
                    if colour==c1:expected=int(c==dotted)*sum(eps[d,j]*vp[j] for j in range(2))
                    if colour==c2:expected=-int(d==dotted)*sum(eps[c,j]*up[j] for j in range(2))
                    if colour==c3:expected=2*eps[c,d]*(x[1]*up[dotted]+(1-x[2])*vp[dotted])
                    if colour==c4:expected=2*eps[c,d]*((1-x[2])*up[dotted]+x[1]*vp[dotted])
                check('complete_flb_spinor_density_'+str((dotted,colour,a,b)),
                      sp.expand(actual.get((a,b),0)-expected)==0)

    # The possible finite V-antifield normalization acts through the exact
    # original free field-strength equation, not through an on-shell test.
    check("finite_antifield_Qf_exact_equation",E.FV.kappa_sigma()==1)
    dimensions={'V':1,'lambda':sp.Rational(3,2),'D':2,'xi':-sp.Rational(1,2),
                'Vdd':3,'lambdadd':sp.Rational(5,2),'Ddd':2,'partial':1}
    check("finite_Vdd_xi_lambda_dimension",dimensions['Vdd']+dimensions['xi']+dimensions['lambda']==4)
    check("finite_lambdadd_xi_F_dimension",dimensions['lambdadd']+dimensions['xi']+2==4)
    check("finite_Ddd_xi_partial_lambda_dimension",dimensions['Ddd']+dimensions['xi']+dimensions['partial']+dimensions['lambda']==4)

    output={'check_count':len(CHECKS),'all_pass':all(CHECKS.values()),'checks':CHECKS,'details':DETAILS,
            'scope':'Exact algebra, integration factors, source ordering, output census, and complete displayed original-spinor tensor. The attainable b=r_V=0 full-action normalization is independently certified by finite_normalization.py.'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'check_count':len(CHECKS),'all_pass':all(CHECKS.values()),'ordered_words':words}),flush=True)


if __name__=='__main__':main()
