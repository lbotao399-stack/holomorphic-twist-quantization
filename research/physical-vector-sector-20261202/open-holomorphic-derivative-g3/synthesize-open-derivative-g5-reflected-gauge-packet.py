#!/usr/bin/env python3
"""Provisional reconstruction of the one unfinished word by exact reflection."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

H=Path(__file__).resolve().parent
M=SourceFileLoader('fragment',str(H/'compare-open-derivative-g5-last-gauge-reflected-fragments.py')).load_module()

def key(row):return tuple(row[0]),row[1],row[2]

def main():
    p=ArgumentParser()
    for k in ('journal','census','out'):p.add_argument(k,type=Path)
    p.add_argument('--direct',type=Path)
    a=p.parse_args()
    point=json.loads(a.census.read_text())['external_momenta']
    source=a.journal.read_bytes()
    data={key(r):r for _,r in map(json.loads,source.splitlines())}
    assert 49<=len(data)<=50
    w=('mix','gg','3g','3g','3g')
    direct=data[w[::-1],1,3]
    rows=sorted(M.reflect(r,point) for r in direct[6])
    slot=(w,1,3)
    if slot in data:
        assert data[slot][6]==rows
    else:
        data[slot]=[w,1,3,*direct[3:6],rows]
    values=[data[k] for k in sorted(data)]
    output={"order":5,"family":"gauge","flip":False,"rows":values,
            "source_sha256":sha256(source).hexdigest(),"independently_replayed_words":len(source.splitlines())}
    if a.direct:
        if a.direct.exists():
            full={key(r):r[6] for r in json.loads(a.direct.read_text())['rows']}
            assert full=={k:r[6] for k,r in data.items()}
            output['all_direct_raw_coefficients_match']=True
        else:
            raise FileNotFoundError(a.direct)
    a.out.write_text(json.dumps(output,separators=(',',':'))+'\n')
    print(len(source.splitlines()),len(rows),output.get('all_direct_raw_coefficients_match'),flush=True)
if __name__=="__main__":main()
