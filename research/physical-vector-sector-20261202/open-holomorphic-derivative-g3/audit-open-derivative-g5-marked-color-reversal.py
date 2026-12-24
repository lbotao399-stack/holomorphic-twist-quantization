#!/usr/bin/env python3
"""Check raw cycle-reversal symmetry across all completed color coordinates."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json

def reverse(k):
    typ,g,*vertices=k.split("/")
    return "/".join((typ,g,*vertices[::-1]))

def main():
    p=ArgumentParser()
    for n in ("journal","census","out"):p.add_argument(n,type=Path)
    a=p.parse_args()
    b=a.journal.read_bytes()
    by={}
    sig=None
    for s,r in map(json.loads,b.splitlines()):
        if sig is None:sig=s
        assert s==sig and r[0] not in by
        by[r[0]]=r
    C=json.loads(a.census.read_text())["families"]
    assert by.keys()<=C.keys()
    pairs=[]
    for k in sorted(by):
        j=reverse(k)
        if k<j and j in by and C[k]:
            assert C[k]==C[j] and by[k][1:]==by[j][1:],(k,j)
            pairs.append((k,j))
    result={"journal_sha256":sha256(b).hexdigest(),"completed_word_count":len(by),
            "directly_checked_live_reversed_pairs":len(pairs),
            "exact_color_coordinate_matches":36*len(pairs),
            "exact_leading_assignment_count_matches":36*len(pairs),"pairs":pairs}
    a.out.write_text(json.dumps(result,indent=1)+"\n")
    print({k:v for k,v in result.items() if k!="pairs"},flush=True)
if __name__=="__main__":main()
