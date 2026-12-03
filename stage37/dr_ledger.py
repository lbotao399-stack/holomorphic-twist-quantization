"""Join every exact Laurent coefficient to its parent diagram and contracted one-loop forest."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import zip_longest
from pathlib import Path
import argparse,gzip,json
from dr_exact_sum import HERE
from dr_batch import channels

def lines(paths):
    for p in paths:
        with gzip.open(p,'rt') as fp:
            yield from map(json.loads,fp)

def main(work):
    cat=json.load(gzip.open(HERE/'dr_catalogue.json.gz','rt'));offset=0
    counts=defaultdict(int)
    output=HERE/'data/dr_parent_coefficients.jsonl.gz'
    with gzip.GzipFile(filename=str(output)+'.tmp',mode='wb',mtime=0) as out:
        for spec in cat['sources']:
            word,prefix=spec.split('=');folder=work/('exact-'+channels[word])
            candidates=sorted(folder.glob('*.jsonl.gz'));assert candidates,word
            expected=lines([HERE/(prefix+'_wick.jsonl.gz')])
            for raw,exact in zip_longest(expected,lines(candidates)):
                assert raw is not None and exact is not None,(word,offset)
                assert all(raw[k]==exact[k] for k in ('vertices','edges','external','part')),(word,offset)
                dad=cat['wick_to_diagram'][offset]
                child={name:j+1 for name,ids,j in cat['wick_forests'][offset]}
                assert cat['diagrams'][dad]['word']==word
                entries=[]
                for forest,deg,order,mono,re,im,colour in exact['projected']:
                    assert forest=='G' or forest in child,(forest,child)
                    entries.append([child.get(forest),forest,deg,order,mono,re,im,colour])
                out.write((json.dumps([offset+1,dad+1,word,raw['part'],entries],separators=(',',':'))+'\n').encode())
                counts[word]+=1;offset+=1
    assert offset==len(cat['wick_to_diagram'])==48552
    Path(str(output)+'.tmp').replace(output)
    print('parent-checked Wick rows',offset,dict(counts),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);a=p.parse_args();main(a.work)
