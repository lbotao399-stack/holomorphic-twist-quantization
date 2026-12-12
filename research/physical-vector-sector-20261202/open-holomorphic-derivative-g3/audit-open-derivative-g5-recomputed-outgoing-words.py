#!/usr/bin/env python3
"""Compare all finished corrected outgoing words to their legacy projections."""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

def ids(r):
    return tuple(r[0]),r[1],r[2]

def old(path):
    rows=json.loads(path.read_text())['rows']
    return {ids(r):r for r in rows}

def subtotal(r):
    def s(i):
        return S.expand(sum(S.sympify(t[i]) for t in r[6])) * -S.Rational(1,4)
    return s(2),s(3)

def main():
    p=ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    d=a.directory
    report={}
    for fam in ('rigid','gauge'):
        legacy=old(d/f'g5-outgoing-{fam}-low.json') | old(d/f'g5-outgoing-{fam}-high.json')
        # Copy EOF on concurrent writes. A later run may verify any incomplete last line.
        journal=(d/f'g5-color-fixed-{fam}.jsonl').read_bytes().splitlines()
        got={}
        for i,line in enumerate(journal):
            try:s,row=json.loads(line)
            except json.JSONDecodeError:
                assert i==len(journal)-1
                break
            k=ids(row)
            assert k in legacy and k not in got
            got[k]=row
        tally=[0,0,0]
        obj=[]
        for k,row in sorted(got.items()):
            prev=legacy[k]
            l,n=subtotal(prev),subtotal(row)
            if n[0]!=l[0]:tally[0]+=1
            if n[1]!=l[1]:tally[1]+=1
            if prev[6]!=row[6]:tally[2]+=1
            obj.append({"word":k,"legacy":[str(z) for z in l],"fixed":[str(z) for z in n],
                        "same_routed_numerators":prev[6]==row[6]})
        report[fam]={"checked_words":len(got),"full_word_count":len(legacy),
            "changed_pole":tally[0],"changed_explicit_hat_finite":tally[1],
            "changed_routed_numerators":tally[2],"checked_word_residues":obj}
    a.out.write_text(json.dumps(report,indent=1)+'\n')
    print({f:{k:v for k,v in r.items() if k!='checked_word_residues'} for f,r in report.items()},flush=True)

if __name__=="__main__":
    main()
