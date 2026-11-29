#!/usr/bin/env python3
"""Assemble every evaluated class of the stated two-loop ordinary source.

The exact original census is regenerated and matched by its full flavour
tensor to independently checked calculation packets. This is not a new
physical-charge identification.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage30'))
import chiral_two_loop_source as SOURCE
import chiral_two_loop_fermion_edges as FERMION
import chiral_primitive_sources as PRIMITIVE
import chiral_same_scalar_edge as SAME
import chiral_triangle_zero_sources as ZERO
import chiral_bulk_vertex_sources as BULK
import chiral_source_triangle_sources as TRIANGLE

h,L=sp.symbols('h L')


def expression(value):
    return sp.sympify(value,locals={'h':h,'L':L,'hat_p_squared_over_p_squared':h,
                                    'log_p_squared_over_mu_squared':L,'zeta':sp.zeta})


def read(name):
    return json.loads((HERE/name).read_text())


def certificate():
    scalar=SOURCE.integrated_scalar_edge()
    fermion=FERMION.integrated_kernel()
    primitives=read('chiral_primitive_integrals.json')['ordinary_primitive_kernels']
    same=read('chiral_same_scalar_edge.json')['exact_integrated_kernel']
    bulk=read('chiral_bulk_vertex_integrals.json')['classes']
    triangles=read('chiral_source_triangle_sources.json')['integrated_kernels']
    lookup={}
    def add(flavour,finite,counterterm,output,packet):
        assert flavour not in lookup
        lookup[flavour]=(expression(finite),sp.Rational(counterterm),output,packet)
    add(SOURCE.selected_flavour(),scalar['Laurent_coefficients']['including_original_scalar_restoration']['0'],
        '1/9','psi_plus','../stage30/chiral_two_loop_source.md')
    for flavour in FERMION.target_flavours().values():
        add(flavour,fermion['Laurent_coefficients']['prepared']['0'],'1/12','psi_plus',
            '../stage30/chiral_two_loop_fermion_edges.md')
    for name,flavour in PRIMITIVE.target_flavours().items():
        add(flavour,primitives[name]['finite_full_hat_coefficient'],0,
            'mixed_hat_bar' if name=='open_source' else 'psi_plus','chiral_primitive_sources.md')
    add(SAME.target_flavour(),same['full_finite_kernel_coefficient'],0,'mixed_hat_bar','chiral_same_scalar_edge.md')
    for flavour in ZERO.targets().values():add(flavour,0,0,'zero','chiral_triangle_zero_sources.md')
    for name,flavour in BULK.target_flavours().items():
        key='classes_2_and_14' if name in ('2','14') else 'class_'+name
        add(flavour,bulk[key]['finite_full_hat_coefficient'],0,
            'mixed_hat_bar' if name=='3' else 'psi_plus','chiral_bulk_vertex_sources.md')
    for name,flavour in TRIANGLE.target_flavours().items():
        add(flavour,triangles[name]['Laurent_coefficients']['prepared']['0'],
            '1/4' if name=='mixed_source_triangle' else 0,
            'psi_plus' if name=='mixed_source_triangle' else 'mixed_hat_bar','chiral_source_triangle_sources.md')
    pools=(('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',),
           ('holomorphic_Yukawa','holomorphic_Yukawa','holomorphic_auxiliary','antiholomorphic_auxiliary'))
    rows=[]
    for pool_index,pool in enumerate(pools):
        original=SOURCE.enumerate_pool(('ordinary_source',)+pool,
            (('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in pool),('P','M'))
        assert len(original['topology_and_open_flavour_classes'])==(16 if pool_index==0 else 2)
        for class_index,graph in enumerate(original['topology_and_open_flavour_classes']):
            flavour=SOURCE.canonical_factors(graph['open_flavour_tensor'])
            assert flavour in lookup,(pool_index,class_index,flavour)
            finite,ct,output,packet=lookup[flavour]
            if graph['contains_original_scaleless_auxiliary_scalar_subloop']:
                assert flavour==SOURCE.selected_flavour() and pool_index==1
                finite,ct,output=sp.Integer(0),sp.Integer(0),'zero'
            rows.append({'pool':'four_Yukawa' if pool_index==0 else 'auxiliary',
                         'class_index':class_index,'labelled_original_contractions':graph['labelled_matchings'],
                         'open_flavour_tensor':flavour,'full_output_tensor':output,
                         'complete_finite_coefficient':str(sp.expand(finite)),
                         'overall_strict_source_counterterm_residue':str(ct),
                         'local_coefficient_without_external_hatted_tensor':str(finite.subs(h,0) if output=='psi_plus' else 0),
                         'exact_calculation':packet,'canonical_original_graph':graph['canonical_original_graph'],
                         'proper_ultraviolet_candidates':graph['proper_ultraviolet_candidates']})
    assert len(rows)==18 and sum(row['labelled_original_contractions'] for row in rows)==1504
    assert len(lookup)==17
    scalar_sum=sp.expand(sum(expression(row['complete_finite_coefficient']) for row in rows if row['full_output_tensor']=='psi_plus'))
    mixed_sum=sp.expand(sum(expression(row['complete_finite_coefficient']) for row in rows if row['full_output_tensor']=='mixed_hat_bar'))
    ct_sum=sum(sp.Rational(row['overall_strict_source_counterterm_residue']) for row in rows)
    assert sp.expand(scalar_sum-(sp.Rational(137,216)+(53*h-13*h*h)*L/36
                                -(sp.Rational(29,8)+2*sp.zeta(3))*h+77*h*h/72))==0
    assert sp.expand(mixed_sum-(sp.zeta(3)/2-sp.Rational(5,9)+7*h/24+(1-h)*L/36))==0
    assert ct_sum==sp.Rational(25,36)
    assert all(not expression(row['local_coefficient_without_external_hatted_tensor']).has(L) for row in rows)
    return {'schema':'stage31-complete-stated-chiral-ordinary-census-v1','all_checks_passed':True,
            'scope':'All18 ordinary source topology/flavour classes at g=0, zero masses, degree y^3 bar_y, scalar(0),fermion(p), p^2>0. Exact source input barphi_i(psi_plus^j+i sqrt(2)barF-antifield^j).',
            'common_factor':'phi^k(0)/(16 pi^2)^2 times each displayed summed original flavour tensor',
            'output_tensor_definitions':{'psi_plus':'psi_plus^ell(p)',
                'mixed_hat_bar':'s_plus slashhat(p) slashbar(p) Psi^ell(p)/p^2','zero':'complete open amplitude0'},
            'program_variables':{'h':'hat(p)^2/p^2','L':'log(p^2/mu^2)'},
            'classes':rows,'topology_classes':18,'original_contractions':1504,'distinct_flavour_tensors':17,
            'one_chiral_multiplet_specialization':{'common_coupling':'bar_y*y^3',
                'psi_plus_coefficient':str(scalar_sum),'mixed_hat_bar_coefficient':str(mixed_sum),
                'overall_strict_source_counterterm_residue':str(ct_sum),
                'local_coefficient_without_external_hatted_tensor':str(scalar_sum.subs(h,0))},
            'not_inferred':'This complete ordinary census is not the complete two-loop source Ward transformation, a general two-momentum form factor, or the physical Q2/Q3. The actual partner, lower-source, bulk-bracket and current/contact terms retain their independent scope.'}


def latex(value):
    continued=expression(value).subs({
        h:sp.Symbol(r'\hat p^2')/sp.Symbol('p^2'),
        L:sp.log(sp.Symbol('p^2')/sp.Symbol(r'\mu^2'))},simultaneous=True)
    return sp.latex(continued)


def flavour_latex(factors):
    def index(x):
        if x.startswith('internal'):return ('a','b','c','d')[int(x[8:])]
        return r'\ell ' if x=='ell' else x
    return r'\sum_{a,b,c,d}'+''.join(
        (r'\bar y^{'+''.join(index(x) for x in f[1:])+'}' if f[0]=='bar_y' else
         'y_{'+''.join(index(x) for x in f[1:])+'}') for f in factors)


def markdown(data):
    lines=['# Complete stated two-loop chiral ordinary-source census','',
        'All **18 topology/flavour classes and 1,504 original contractions** are now evaluated. '
        'The source is \\(\\bar\\phi_i(\\psi_+^j+i\\sqrt2\\bar F^{\\ddagger j})\\), '
        'the gauge coupling and masses are zero, and the coupling degree is \\(y^3\\bar y\\). '
        'The scalar output momentum is exactly zero; the fermion output has full continued '
        'momentum \\(p\\), with \\(p^2>0\\).','',
        'Every row below includes its actual proper subtraction, overall strict source pole, '
        'and the already fixed finite bulk restoration. Independent finite source changes are zero. '
        'All full hatted spinor tensors remain. The referenced calculation files supply the '
        'exact meromorphic Gamma kernels, original contractions and infrared bounds.','',
        '## Complete finite coefficients','',
        'Every expression below is multiplied by \\(\\phi^k(0)/(16\\pi^2)^2\\). '
        'The source row \\(s_+\\) selects the original plus fermion from \\(\\Psi\\); '
        'its output column remains open. Here \\(\\zeta(3)=\\sum_{n=1}^{\\infty}n^{-3}\\).','']
    for row in data['classes']:
        label=('Four-Yukawa' if row['pool']=='four_Yukawa' else 'Auxiliary')+' class '+str(row['class_index'])
        lines += ['### '+label+' — '+str(row['labelled_original_contractions'])+' original contractions','',
                  '\\[',flavour_latex(row['open_flavour_tensor']), '\\]','']
        if row['full_output_tensor']=='zero':
            lines += ['The complete continued ordinary amplitude and its actual counterterms are zero.','']
        else:
            output=(r'\psi_+^\ell(p)' if row['full_output_tensor']=='psi_plus' else
                    r'\frac{s_+\hat{\slashed p}\bar{\slashed p}\Psi^\ell(p)}{p^2}')
            lines += ['\\[',r'\left['+latex(row['complete_finite_coefficient'])+r'\right]'+output,'\\]','']
            ct=sp.Rational(row['overall_strict_source_counterterm_residue'])
            lines += [('The overall strict source counterterm has coefficient \\('+sp.latex(ct/sp.Symbol(r'\epsilon'))+
                       '\\)'+' multiplying the same scalar-output source and flavour tensor.'
                       if ct else 'The properly subtracted overall source pole is zero.'),'']
        lines += ['[Exact calculation]('+row['exact_calculation']+').','']
    one=data['one_chiral_multiplet_specialization']
    lines += ['## One chiral multiplet: exact sum of all eighteen classes','',
              'With one chiral multiplet, all flavour products become \\(\\bar y y^3\\). '
              'The sum, still with its complete output spinor structure, is','',
              '\\[',r'\frac{\bar y y^3\phi(0)}{(16\pi^2)^2}\left\{',
              r'\left['+latex(one['psi_plus_coefficient'])+r'\right]\psi_+(p)',
              r'+\left['+latex(one['mixed_hat_bar_coefficient'])+r'\right]'
              r'\frac{s_+\hat{\slashed p}\bar{\slashed p}\Psi(p)}{p^2}',r'\right\}.','\\]','',
              'The exact summed overall strict source counterterm is','',
              '\\[',r'\frac{25\bar y y^3}{36\epsilon(16\pi^2)^2}\phi\psi_+.','\\]','',
              'The local coefficient without an external hatted tensor is \\(137/216\\). '
              'The full continued sum above remains the insertion used for further sewing.','',
              '## Coverage and scope','',
              'The sixteen four-Yukawa classes contribute 1,440 original contractions; the two '
              'auxiliary classes contribute 64. The auxiliary tadpole shares a flavour tensor '
              'with the mixed scalar self-energy but is a distinct topology. There are seventeen '
              'distinct flavour tensors and eighteen distinct graph classes. No class is counted twice.','',
              'This establishes the complete stated **ordinary insertion**. The full source Ward '
              'operation additionally requires its actual classical partner, composed lower-source '
              'operations and bulk brackets. The physical charge further requires current/contact '
              'normalization. General scalar momentum, derivatives, masses and gauge interactions '
              'are not assigned these kinematic coefficients.','',
              '```bash','python stage31/chiral_ordinary_complete.py --check','```','']
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true');args=parser.parse_args()
    result=certificate()
    outputs={Path(__file__).with_suffix('.json'):json.dumps(result,indent=2,sort_keys=True)+'\n',
             Path(__file__).with_suffix('.md'):markdown(result)}
    for path,text in outputs.items():
        if args.check:assert path.read_text()==text,'Complete ordinary table changed: '+path.name
        else:path.write_text(text)
    print(json.dumps({'all_checks_passed':True,'topology_classes':18,'original_contractions':1504,
                      'one_chiral_multiplet':result['one_chiral_multiplet_specialization']}),flush=True)


if __name__=='__main__':main()
