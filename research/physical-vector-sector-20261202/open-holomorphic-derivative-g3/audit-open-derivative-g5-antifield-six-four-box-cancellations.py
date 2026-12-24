#!/usr/bin/env python3
"""Combine three inner-placement cancellations and the independent end placement."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser()
    for k in ('nine','inner_check','end_check','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    d=json.loads(a.nine.read_text())
    v=json.loads(a.inner_check.read_text())
    z=json.loads(a.end_check.read_text())
    assert len(d['words'])==9 and d['minus_status']=='incomplete'
    assert v['all_equal']
    remaining=d['residual_with_present_words'].copy()
    inner={r[2] for r in v['exact_reduction_rows']}
    assert len(inner)==3 and all(S.sympify(remaining[k])==0 for k in inner)
    assert z['master'] not in inner
    k=z['master']
    assert S.sympify(remaining[k])==S.sympify(z['prior_residual'])
    assert S.expand(S.sympify(remaining[k])+S.sympify(z['signed_final_word']))==0
    remaining[k]='0'
    assert sum(S.sympify(x)==0 for x in remaining.values())==4
    out={'source_sha256':{p.name:sha256(p.read_bytes()).hexdigest() for p in (a.nine,a.inner_check,a.end_check)},
         'zero_after_inner_word_pair':sorted(inner),'zero_after_selected_end_check':k,
         'residual_signed_curvature_coefficients':remaining,
         'scope':'Fixed open-color projection. Four checked box coefficients, not a local finite result.'}
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print(sorted(k for k,x in remaining.items() if S.sympify(x)==0),flush=True)
if __name__=='__main__':main()
