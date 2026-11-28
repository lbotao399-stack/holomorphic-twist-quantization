#!/usr/bin/env python3
"""Direct exact general-representation source recovery in BMHV DR."""
from collections import defaultdict
import itertools
import json
from pathlib import Path

import numpy as np
import sympy as sp

import chiral_backend as C

E,B=C.E,C.B
HERE=Path(__file__).resolve().parent


def accumulate(total,result,weight=-1):
    for colour,momenta in result.items():
        for external,powers in momenta.items():
            target=total.setdefault(colour,{}).setdefault(external,{})
            for power,tensor in powers.items():target[power]=target.get(power,0)+weight*tensor


def serialize(total,shape):
    output=[]
    for colour,momenta in sorted(total.items()):
        for external,powers in sorted(momenta.items()):
            values=[]
            for index in np.ndindex(shape):
                numerator=sum((tensor[index]*E.N**power for power,tensor in powers.items()),E.N_RING.zero)
                expression=sp.expand(E.polynomial_expression(numerator))
                pole,finite=E.laurent_local_parts(numerator)
                values.append({'index':list(index),'numerator':str(expression),'pole':str(pole),'finite':str(finite)})
            output.append({'colour':colour,'external_momentum_powers':list(external),'shape':list(shape),'entries':values})
    return output


def calculate(kind,component=0,rank_filter=None):
    assert kind in ('susy','gauge')
    insertion=C.source(component)
    defect=C.supersymmetry_defect() if kind=='susy' else C.gauge_defect()
    yukawa=C.yukawa_bar()
    external=[('L',0,'A'),('L',1,'B')] if kind=='susy' else [('c',0,'A'),('L',1,'B')]
    shape=(4,4) if kind=='susy' else (4,)
    total={};sequences=[]
    for colour in ('trace','transpose_trace'):
        ring=C.DirectedMatterRing(colour,emax=int(kind=='gauge'),rank_filter=rank_filter)
        for sequence in ((defect,yukawa),(yukawa,defect)):
            local={}
            accumulate(local,ring.run(insertion,list(sequence),external,order=2))
            serialized=serialize(local,shape)
            assert all(entry['pole']=='0' for row in serialized for entry in row['entries']),serialized
            # Keep every intermediate coefficient, including zero entries.
            for col,momenta in local.items():
                for momentum,powers in momenta.items():
                    target=total.setdefault(col,{}).setdefault(momentum,{})
                    for power,tensor in powers.items():target[power]=target.get(power,0)+tensor
            sequences.append({'colour':colour,'vertices':[v.name for v in sequence],
                              'angular_half_ranks':sorted(ring.E.uv_degrees_seen),'complete_output':serialized})
    answer=serialize(total,shape)
    assert all(entry['pole']=='0' for row in answer for entry in row['entries'])
    return {'kind':kind,'original_source_component':component,'angular_half_rank_filter':rank_filter,
            'units':'sqrt(2)*g^2/(16*pi^2)',
            'source_first_Ward_sign':-1,'sequences':sequences,'complete_output':answer}


def main():
    results=[]
    for kind,component in itertools.product(('susy','gauge'),(0,1)):
        row=calculate(kind,component);results.append(row)
        nonzero=[{'colour':r['colour'],'momentum':r['external_momentum_powers'],'entry':v}
                 for r in row['complete_output'] for v in r['entries'] if v['finite']!='0']
        print(json.dumps({'kind':kind,'component':component,'nonzero':nonzero}),flush=True)
    ranks=[calculate('gauge',component,rank) for component,rank in itertools.product((0,1),(1,2))]
    for row in ranks:
        if row['angular_half_rank_filter']==2:
            assert all(e['finite']=='0' for r in row['complete_output'] for e in r['entries'])
    report={'title':'Original general-representation Konishi SUSY and BRST triangles',
            'arithmetic':'Exact QQ(i)[n], checked integer tensor contractions; no floating reconstruction',
            'results':results,'separate_angular_rank_checks':ranks,
            'evanescent_source':C.source_defect_checks(),'all_poles_zero':True}
    (HERE/'chiral_konishi.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
