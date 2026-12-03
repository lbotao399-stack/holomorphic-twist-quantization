"""Source-ordered planar amplitudes at b=(1,0), c=(0,1), including both odd external attachments."""
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict
import json
import sympy as s
HERE=Path(__file__).resolve().parent

def main():
    data=json.load((HERE/'dr_exact_results.json').open())
    assert len(data['counts'])==10
    table=defaultdict(lambda: defaultdict(lambda:[Q(0),Q(0)]))
    for w,rows in data['totals'].items():
        for seq,ordering,j,k,o,ze,lg,re,im in rows:
            q=table[w.split(':')[0]][seq,ordering,j,k,o,ze,lg];q[0]+=Q(re);q[1]+=Q(im)
    for word,rows in table.items():
        assert not any((o or z or m) and any(v) for (seq,ord_,j,k,o,z,m),v in rows.items()),word
    result={};mom=json.load((HERE.parent/'stage31/twoloop/out/fan_measure.json').open())['moments']
    hk=json.load((HERE.parent/'stage24/s2_results.json').open())['Q_2 (momentum form)']
    symbols=s.symbols('g bp1 bp2 cp1 cp2'); subs=dict(zip(symbols,(1,1,0,0,1)))
    first={}
    for symbol in ('a','b'):
        one,two=(Q(mom[f'{symbol}{j}^1']['flat (exact)']) for j in (1,2))
        first[symbol]=(Q(1,24)-one-two,one,two)
    for seq in ('ABE','EAB','BEA'):
        out={};fan=Q(s.sympify(hk[' '.join('c' if v=='A' else 'b' for v in seq)]['c c']).subs(subs))
        for order in ('CD','DC'):
            odd=1 if order=='CD' else -1
            site=seq.index('A')
            moment=first['a' if order=='CD' else 'b'][site]
            def val(w,j,k):return table[w].get((seq,order,j,k,0,0,0),[Q(0),Q(0)])
            c=val('cff',2,2);d=val('dff',3,2);v=val('vff',3,2);l=val('lff',3,2)
            assert c==[odd*fan,0],(seq,order,c)
            assert [d[i]+v[i] for i in range(2)]==[0,odd*moment],(seq,order,d,v,moment)
            assert l==[0,odd*moment/2],(seq,order,l)
            out[order]=dict(ghost=[*map(str,c)],partial_ghost=[*map(str,d)],connection_ghost=[*map(str,v)],
                        gaugino=[*map(str,l)],signed_fan=str(odd*fan),signed_first_moment=str(odd*moment))
        result[seq]=out
    report=dict(plane=[[1,0],[0,1]],external_gaugino_ghost_projection='i p_{+a}/2 in the Stage 25 coordinate convention',
                manuscript_ghost_sign='stage25/conventions.py has +nabla c in sV; eq:bmhv-nonab-equiv has -nabla c',
                results=result,nonconstant_Laurent_terms_after_channel_sum=[])
    (HERE/'dr_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    print(result)
if __name__=='__main__':main()
