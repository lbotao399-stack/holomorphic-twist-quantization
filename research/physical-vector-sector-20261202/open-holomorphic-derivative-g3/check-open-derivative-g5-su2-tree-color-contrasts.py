#!/usr/bin/env python3
"""Check an exact tree-null coordinate and two nontrivial marked color contrasts."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('marked_compress',str(H/'compress-open-derivative-g5-marked-su2.py')).load_module()

def main():
    p=ArgumentParser()
    for n in ('basis','marked','compressed','incoming','outgoing','bulk','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    read=lambda x:json.loads(x.read_text())
    b=read(a.basis)['7']
    m,c,t,g,l=[read(f) for f in (a.marked,a.compressed,a.incoming,a.outgoing,a.bulk)]
    points=c['physical_rank7_probes']
    null=[2,3,1,1,1,1,1]
    i=points.index(null)
    assert g['probes']==l['probes']==points
    assert t['tree_color_vector_signed_curvature_source'][i]=='0'
    assert g['fixed_probe_checks']==166 and len(g['rows'])==83 and all(x[i]==y[i]=='0' for _,x,y in g['rows'])
    assert l['signed_curvature_source_packets'][i]==[] and l['literal_pole_and_explicit_hat'][i]==['0','0']
    assert m['complete'] and m['words']==157 and m['probes']==b['probes']
    row=S.Matrix([[F.column(term,null) for term in b['basis']]])*S.Matrix(b['inverse'])
    marks=[S.expand((row*S.Matrix([S.sympify(x) for x in v]))[0]) for _,v,_ in m['rows']]
    assert S.expand(-sum(marks)/4)==S.sympify(c['literal_probe_values'][i])==0
    j=points.index([1,2,1,2,3,1,2])
    A0=S.sympify(c['literal_probe_values'][j])
    T0=S.sympify(t['tree_color_vector_signed_curvature_source'][j])
    out=[]
    for q in ([2,3,1,1,1,2,2],[2,3,1,1,2,1,2]):
        k=points.index(q)
        T=S.sympify(t['tree_color_vector_signed_curvature_source'][k])
        A=S.sympify(c['literal_probe_values'][k])
        contrast=S.expand(A-T*A0/T0)
        assert contrast!=0
        out.append([q,str(T),str(A),str(contrast)])
    a.output.write_text(json.dumps({
        'scope':'Fixed kinematics and physical polarizations; independent marked primitive, not all ordinary Ward partners. Incoming pure-vector, ordinary outgoing and sewn bulk checks refer only to their UV pole and explicit evanescent finite terms.',
        'tree_null_color':null,'zero_censused_pure_vector_word_residues':28,
        'zero_censused_outgoing_word_residues':83,'zero_sewn_bulk_packets':True,
        'zero_marked_word_coefficients':sum(v==0 for v in marks),
        'nonzero_marked_word_coefficients':sum(v!=0 for v in marks),
        'zero_total_marked_value':True,
        'historical_signed_tree_then_literal_marked':[str(T0),str(A0)],
        'contrasts_color_signed_tree_literal_marked_then_literal_marked_minus_tree_scaled_historical':out,
    },indent=1)+'\n')
    print(a.output.read_text(),flush=True)
if __name__=='__main__':main()
