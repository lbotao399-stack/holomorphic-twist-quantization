#!/usr/bin/env python3
"""Verify all five scoped full-transfer box coefficients using ten raw words."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser()
    for k in ('eight','full','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    earlier=json.loads(a.eight.read_text())
    final=json.loads(a.full.read_text())
    assert len(earlier['words'])==8 and earlier['minus_status']=='incomplete'
    assert len(final['words'])==10 and final['minus_status']=='complete'
    def pairs(s):return {tuple(x) for x in s['words']}
    remaining=pairs(final)-pairs(earlier)
    c='rigid-minus/partial'
    assert remaining=={(c,'crccc'),(c,'rcccc')}
    assert set(earlier['control_labels'])==set(final['control_labels'])
    assert {str(row) for row in earlier['cut_rows']}<={str(row) for row in final['cut_rows']}
    out={}
    for key in final['control_labels']:
        total=lambda predicate: S.expand(sum(S.sympify(row[-1]) for row in final['cut_rows']
                                             if row[2]==key and predicate(row[:2])))
        old_minus=total(lambda x:x[0]==c and tuple(x) not in remaining)
        new_minus=total(lambda x:tuple(x) in remaining)
        old_r=S.sympify(earlier['residual_with_present_words'][key])
        end_r=S.sympify(final['residual_with_present_words'][key])
        assert old_minus==-old_r,(key,old_minus,old_r)
        assert S.expand(old_r+new_minus)==end_r==0,(key,old_r,new_minus,end_r)
        out[key]={'signed_residual_before_last_two_words':str(old_r),
                  'signed_last_two_words':str(new_minus), 'signed_residual':'0'}
    a.out.write_text(json.dumps({'input_receipts_sha256':{str(x.name):sha256(x.read_bytes()).hexdigest() for x in (a.eight,a.full)},
        'scope':'Five scoped nonlocal coefficients at one fixed exterior projection, not the full renormalized differential.',
        'masters':out},indent=2)+'\n')
    print(len(out),'exact scoped box cancellations',flush=True)
if __name__=='__main__':main()
