#!/usr/bin/env python3
"""Check the ordinary UV-log side-slot predecessors of a physical bb packet."""
from pathlib import Path
import json
import sympy as sp
from assemble_box_input_vector_log import box_numerator, read
from covariant_bb_g3_quadratic_source_box import BoxModes, E, rowsym, compare

BOX_ORDERS=((0,1,2),(0,2,1),(1,0,2))
ZERO_WEIGHT=('lambda_+','lambda_-','Bprime^ddagger')
INADMISSIBLE=tuple(f'V{i}^ddagger' for i in range(4))
TARGET=('V1','bar_lambda_dot-','V0')


def run():
    md=BoxModes()
    columns,_=md.lifted(E.DATA,'M',['p1','p3'])
    records={}
    for slot in (0,2):
        mode=f'p{slot+1}'
        target=md.gen(TARGET[slot],mode)
        actual={md.describe((v,))[0][:-4]:col[target].sym()
                for v,col in columns.items() if target in col}
        assert set(actual)==set(ZERO_WEIGHT+INADMISSIBLE)
        records[mode]={'free_preimages':actual,'box_logs':{}}
        for X in actual:
            x=list(TARGET)
            x[slot]=X
            for order in BOX_ORDERS:
                n='_'.join(x[j] for j in order)
                stem='physical_box_partial_ordinary_'+n+'_zero_ext'
                if X in INADMISSIBLE:
                    # One vector antifield, one barred gluino, one vector,
                    # one rigid ghost. The local derivative order is -1.
                    doubled_dimension=6+3+2-1
                    assert doubled_dimension>8
                    continue
                assert X in ZERO_WEIGHT
                # Ordinary source has engineering dimension four. The
                # fields lambda/barlambda/V, or rigid ghost and
                # Bprime^ddagger/barlambda/V, saturate it already.
                assert (3+3+2 if X.startswith('lambda') else 4+3+2-1)==8
                rows=read(stem)
                results=box_numerator(rows)
                direct=read('physical_box_sparse_log_'+n+'_zero_ext')
                compare(rowsym(results),rowsym(direct))
                assert not results
                records[mode]['box_logs'][stem]=rows
    non_box={}
    for stem in ('covariant_bb_g3_cubic_source_triangle',
                 'covariant_bb_g3_quadratic_source_triangle',
                 'covariant_bb_g3_quartic_source',
                 'covariant_bb_g3_cubic_source_quartic_bulk'):
        record=read(stem)
        record=record.get('forward',record)
        groups=[record] if 'ordinary_log' in record else list(next(v for k,v in record.items() if k.startswith('per_')).values())
        logs=[row for group in groups for row in group['ordinary_log']]
        assert not any('bar_lambda_dot-' in ' '.join(row['fields']) for row in logs)
        non_box[stem]=len(logs)
    assert sum(len(r['box_logs']) for r in records.values())==18
    E.dump(E.OUT/'physical_bb_g3_side_input_evidence.json',
           {'side_slot_census':records,'nonbox_rows_checked':non_box,
            'dimension_exclusions_per_side':4,'ordinary_side_input_variation':0})
    print('18 exact box UV projections; non-box UV rows:', sum(non_box.values()))

if __name__=='__main__':
    run()
