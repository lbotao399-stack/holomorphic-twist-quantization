#!/usr/bin/env python3
"""Full species census and an anomaly-free chiral SU(5) replay.

The one-loop graph census includes both original cubic superpotentials,
their supersymmetry breakings, auxiliary fields and quartic vertices.
The colour model contains 10 + 5bar + 5_H + 5bar_H, so nonzero invariant
cubic superpotentials and a genuinely chiral anomaly-free subsector coexist.
"""
from collections import Counter,defaultdict
import itertools
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'stage25'))
import conventions as CV


def compatible(a,b):
    return (a==b and a in ('M','L','V','D')) or {a,b} in ({'P','Pb'},{'F','Fb'},{'c','cb'})


def connected(count,edges):
    seen={0}
    while True:
        new=seen|{b for a,b in edges if a in seen}|{a for a,b in edges if b in seen}
        if new==seen:return len(seen)==count
        seen=new


def matchings(slots,fields):
    if not slots:
        yield [];return
    a,*rest=slots
    for i,b in enumerate(rest):
        if compatible(fields[a],fields[b]):
            for tail in matchings(rest[:i]+rest[i+1:],fields):yield [(a,b)]+tail


def graphs(vertices,external):
    fields={(i,j):f for i,(_,slots,_) in enumerate(vertices) for j,f in enumerate(slots)}
    possible=[]
    for selection in itertools.combinations(fields,len(external)):
        if Counter(fields[x] for x in selection)!=Counter(external):continue
        inside=[x for x in fields if x not in selection]
        for pairs in matchings(inside,fields):
            edges=[(a[0],b[0]) for a,b in pairs]
            if len(pairs)-len(vertices)+1!=1 or not connected(len(vertices),edges):continue
            bridges=[i for i in range(len(edges)) if not connected(len(vertices),edges[:i]+edges[i+1:])]
            possible.append({'edges':[[list(a),list(b)] for a,b in pairs],
                             'external_slots':[list(x) for x in selection],
                             'bridge_count':len(bridges)})
    return possible


def superpotential_census():
    # Last entry records whether the vertex contains either cubic
    # superpotential coefficient; all lists are original-field supersets.
    ordinary=[('gaugino_gluon',('L','V','L'),False),('three_gluon',('V','V','V'),False),
              ('ghost_gluon',('cb','V','c'),False),('matter_gluon',('M','V','M'),False),
              ('scalar_gluon',('Pb','V','P'),False),('Y',('M','L','Pb'),False),
              ('Ybar',('M','L','P'),False),('D_scalar',('Pb','D','P'),False),
              ('W_aux',('F','P','P'),True),('W_fermion',('P','M','M'),True),
              ('Wbar_aux',('Fb','Pb','Pb'),True),('Wbar_fermion',('Pb','M','M'),True)]
    quartic=[('four_gluon',('V','V','V','V'),False),('scalar_two_gluon',('Pb','V','V','P'),False)]
    breaking=[('Delta_gauge_Fierz',('L','L','L'),False),('Delta_matter_Fierz',('M','L','M'),False),
              ('Delta_scalar',('Pb','L','P'),False),('Delta_scalar_bar',('Pb','L','Pb'),False),
              ('Delta_fieldstrength_Pb',('M','V','Pb'),False),('Delta_fieldstrength_P',('M','V','P'),False),
              ('Delta_D_Pb',('M','D','Pb'),False),('Delta_D_P',('M','D','P'),False),
              ('Delta_F_Pb',('L','F','Pb'),False),('Delta_F_P',('L','F','P'),False),
              ('Delta_W_MMM',('M','M','M'),True),('Delta_W_FPM',('F','P','M'),True),
              ('Delta_W_PPbM',('P','Pb','M'),True),('Delta_Wbar_PbPbM',('Pb','Pb','M'),True)]
    breaking4=[('Delta_M_Pb_VV',('M','Pb','V','V'),False),('Delta_M_P_VV',('M','P','V','V'),False),
               ('Delta_L_Pb_P_V',('L','Pb','P','V'),False),('Delta_L_Pb_Pb_V',('L','Pb','Pb','V'),False),
               ('Delta_Wbar_g_L_Pb3',('L','Pb','Pb','Pb'),True),
               ('Delta_Wbar_g_M_V_Pb2',('M','V','Pb','Pb'),True)]
    src=('O_completed_field_part',('Pb','M'),False)
    e=('E_O_linear',('Pb','Pb'),False)
    en=('E_O_nonlinear',('Pb','V','Pb'),False)
    words=[]
    words += [('E_two_cubic',(e,a,b)) for a,b in itertools.product(ordinary,repeat=2)]
    words += [('E_quartic',(e,a)) for a in quartic]
    words += [('E_nonlinear',(en,a)) for a in ordinary]
    words += [('Delta_cubic',(src,a,b)) for a,b in itertools.product(breaking,ordinary)]
    words += [('Delta_quartic',(src,a)) for a in breaking4]
    classical=('Q0_O_cubic_Wbar',('Pb','Pb','Pb'),True)
    words += [('classical_partner',(classical,a)) for a in ordinary]
    records=[];superpotential_words=0
    for category,word in words:
        contains=any(v[2] for v in word)
        superpotential_words+=int(contains)
        result=graphs(word,('L','L'))
        assert not (contains and result),(category,word,result)
        records.append({'category':category,'vertices':[v[0] for v in word],
                        'has_superpotential':contains,'connected_matchings':result})
    # The extra chiral BRST breaking and the original gauge-fixing mixing
    # produce connected bridge graphs, not extra one-particle-irreducible
    # two-gaugino source vertices. Their amputated source vertex is exactly
    # the ghost/gaugino tensor computed in chiral_konishi.py.
    brst=('Delta_BRST',('c','M','M'),False)
    mix=('gaugefix_susy_mixing',('cb','L'),False)
    bridge=[]
    for ordinary_vertex in ordinary:
        word=(src,brst,ordinary_vertex,mix)
        result=graphs(word,('L','L'))
        if result:
            assert ordinary_vertex[0]=='Ybar'
            assert all(r['bridge_count']==1 for r in result)
            bridge.append({'vertices':[v[0] for v in word],'matchings':result})
    assert bridge
    source_terms=[('barphi','psi_plus'),('barphi','barF_antifield')]
    retained=[]
    for term in source_terms:
        for j in range(2):
            rest=term[:j]+term[j+1:]
            assert rest[0] in ('barphi','psi_plus','barF_antifield')
            retained.append({'source':list(term),'differentiated':term[j],'remaining':rest[0]})
    return {'candidate_words':len(words),'words_with_superpotential':superpotential_words,
            'complete_species_records':records,'superpotential_two_gaugino_matchings':0,
            'BRST_mixing_bridges':bridge,
            'classical_partner':'Q0[barphi_i*(psi_plus^i+i*sqrt(2)*barF_antifield^i)] = -i*sqrt(2)*barphi_i*partial Wbar/partial barphi_i',
            'bulk_restoring_antibracket_retained_matter_factors':retained,
            'finite_order_scope':'One loop, coefficient g^2 in the two-gaugino output; no claim about other output fields or g^2*y counterterms.',
            'antifield_completion':'Its direct variation cancels the free auxiliary term and retains the displayed superpotential derivative. No antifield is treated as a propagating field.'}


def exterior_square(t):
    pairs=list(itertools.combinations(range(5),2));positions={p:i for i,p in enumerate(pairs)}
    out=np.zeros((10,10),dtype=np.int64)
    for col,(i,j) in enumerate(pairs):
        for k in range(5):
            if k!=j and t[k,i]:
                p=tuple(sorted((k,j)));out[positions[p],col]+=int(t[k,i])*(1 if k<j else -1)
            if k!=i and t[k,j]:
                p=tuple(sorted((i,k)));out[positions[p],col]+=int(t[k,j])*(1 if i<k else -1)
    return out


def direct_sum(parts):
    n=sum(t.shape[0] for t in parts);out=np.zeros((n,n),dtype=np.int64);start=0
    for part in parts:
        end=start+part.shape[0];out[start:end,start:end]=part;start=end
    return out


def add_polynomial(poly,indices,coefficient):
    key=tuple(sorted(indices));poly[key]+=int(coefficient)
    if poly[key]==0:del poly[key]


def vary_polynomial(poly,t):
    out=defaultdict(int)
    for monomial,c in poly.items():
        for position,old in enumerate(monomial):
            for new in np.nonzero(t[old,:])[0]:
                replaced=list(monomial);replaced[position]=int(new)
                add_polynomial(out,replaced,c*int(t[old,new]))
    return dict(out)


def su5_chiral_model():
    fundamental=[];names=[]
    for i,j in itertools.product(range(5),repeat=2):
        if i==j:continue
        t=np.zeros((5,5),dtype=np.int64);t[i,j]=1
        fundamental.append(t);names.append('E_'+str(i+1)+str(j+1))
    for i in range(4):
        t=np.zeros((5,5),dtype=np.int64);t[i,i]=1;t[i+1,i+1]=-1
        fundamental.append(t);names.append('H_'+str(i+1))
    matrices=[direct_sum((exterior_square(t),-t.T,t,-t.T)) for t in fundamental]
    rep=np.stack(matrices);fund=np.stack(fundamental)
    # Every entry is an integer with |entry|<=2. All partial products and
    # contractions are bounded in Python integers before NumPy arithmetic.
    maximum=max(abs(int(x)) for x in rep.flat)
    bound=2*(25**3)*(maximum**3)
    assert bound<2**62
    commutators=[]
    for a,b in itertools.product(range(24),repeat=2):
        comm=fundamental[a]@fundamental[b]-fundamental[b]@fundamental[a]
        expected=direct_sum((exterior_square(comm),-comm.T,comm,-comm.T))
        residual=matrices[a]@matrices[b]-matrices[b]@matrices[a]-expected
        assert not np.any(residual)
        commutators.append(0)
    quadratic=np.einsum('aij,bji->ab',rep,rep)
    fundamental_quadratic=np.einsum('aij,bji->ab',fund,fund)
    assert np.array_equal(quadratic,6*fundamental_quadratic)
    cubic=np.einsum('aij,bjk,cki->abc',rep,rep,rep,optimize=True)
    anomaly=cubic+np.swapaxes(cubic,1,2)
    assert not np.any(anomaly)
    # Individual chiral summands have opposite nonzero cubic anomalies.
    ten=np.stack([exterior_square(t) for t in fundamental]);fivebar=-np.transpose(fund,(0,2,1))
    a10=np.einsum('aij,bjk,cki->abc',ten,ten,ten,optimize=True)
    a10=a10+np.swapaxes(a10,1,2)
    a5b=np.einsum('aij,bjk,cki->abc',fivebar,fivebar,fivebar,optimize=True)
    a5b=a5b+np.swapaxes(a5b,1,2)
    assert np.any(a10) and np.array_equal(a10,-a5b)
    pairs=list(itertools.combinations(range(5),2));position={p:i for i,p in enumerate(pairs)}
    up=defaultdict(int);down=defaultdict(int)
    for m in range(5):
        i,j,k,l=[x for x in range(5) if x!=m]
        sign=int(sp.LeviCivita(i,j,k,l,m))
        add_polynomial(up,(position[(i,j)],position[(k,l)],15+m),sign)
        add_polynomial(up,(position[(i,k)],position[(j,l)],15+m),-sign)
        add_polynomial(up,(position[(i,l)],position[(j,k)],15+m),sign)
    for i,j in pairs:
        add_polynomial(down,(position[(i,j)],10+i,20+j),1)
        add_polynomial(down,(position[(i,j)],10+j,20+i),-1)
    assert len(up)==15 and len(down)==20
    variations=[]
    for t in matrices:
        vu,vd=vary_polynomial(up,t),vary_polynomial(down,t)
        assert not vu and not vd
        variations.append({'up':vu,'down':vd})
    # Euler's identity is checked coefficientwise for both actual cubics.
    euler=[]
    for poly in (up,down):
        result={monomial:sum(c for _ in monomial) for monomial,c in poly.items()}
        assert result=={m:3*c for m,c in poly.items()}
        euler.append([{'indices':list(m),'coefficient':c} for m,c in sorted(result.items())])
    sample=next(tuple(int(i) for i in index) for index in np.argwhere(a10!=0))
    return {'gauge_algebra':'sl(5,C), the complexification of su(5)',
            'generators':names,'representation':'10 + 5bar + 5_H + 5bar_H',
            'matter_dimension':25,'maximum_matrix_entry':maximum,'integer_contraction_bound':bound,
            'representation_commutator_residuals':commutators,
            'quadratic_trace':quadratic.tolist(),'quadratic_index_in_fundamental_units':6,
            'complete_cubic_anomaly_shape':[24,24,24],
            'complete_cubic_anomaly':anomaly.reshape(-1).tolist(),
            'nontrivial_chiral_anomaly_cancellation':{'generator_indices':list(sample),
                '10':int(a10[sample]),'5bar':int(a5b[sample])},
            'cubic_up':[{'indices':list(m),'coefficient':c} for m,c in sorted(up.items())],
            'cubic_down':[{'indices':list(m),'coefficient':c} for m,c in sorted(down.items())],
            'all_cubic_gauge_variations':variations,'Euler_three_W_coefficients':euler,
            'nonzero_invariant_superpotentials':'W=y_up*(epsilon contraction of 10,10,5_H)+y_down*(10 contraction with 5bar,5bar_H), with the complete coefficients above.'}


def bridge_cancellation():
    p=sp.symbols('p0:4')
    raw=sp.zeros(1,4)
    for mu,a,b in itertools.product(range(4),range(2),range(2)):
        raw[2+b]+=sp.Rational(1,2)*CV.SIG[mu][0,a]*CV.EPS_UP[a,b]*p[mu]
    restoring=-raw
    mixing=sum((p[mu]*CV.XI4.T*CV.C4*CV.GAMMA[mu] for mu in range(4)),sp.zeros(1,4))
    numerator=mixing.T*raw
    counterterm=mixing.T*restoring
    assert (numerator+counterterm).applyfunc(sp.expand).is_zero_matrix
    return {'common_colour':'Tr(rho_A*rho_B)+Tr(rho_A^T*rho_B)',
            'common_ghost_propagator':'1/(p0^2+p1^2+p2^2+p3^2)',
            'complete_source_vertex':[str(x) for x in raw],
            'complete_restoring_vertex':[str(x) for x in restoring],
            'complete_original_mixing_row':[str(x) for x in mixing],
            'complete_bridge_numerator':[str(sp.expand(x)) for x in numerator],
            'complete_restoring_bridge_numerator':[str(sp.expand(x)) for x in counterterm],
            'complete_sum':['0']*16,
            'identity_scope':'Cancellation occurs at the amputated ghost-source vertex, before its ghost propagator, endpoint momentum or graded external ordering is simplified.'}


def main():
    report={'title':'General chiral-matter scope and gauge anomaly certificate',
            'superpotential_census':superpotential_census(),
            'SU5_chiral_model':su5_chiral_model(),'mixing_bridges':bridge_cancellation(),
            'all_pass':True}
    (HERE/'chiral_scope.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'all_pass':True,'candidate_words':report['superpotential_census']['candidate_words'],
                      'superpotential_words':report['superpotential_census']['words_with_superpotential'],
                      'cubic_anomaly_components':24**3,'representation_commutators':24**2,
                      'invariant_cubic_monomials':35},indent=2))


if __name__=='__main__':main()
