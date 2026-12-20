"""Validate the 28 unchanged rubric weights, scores, subtotals, header and table."""
from decimal import Decimal
from pathlib import Path
import re

root=Path(__file__).resolve().parents[1]
src=(root/'SCORE.md').read_text()
weights={'A':[4,3,3,2], 'B':[6,5,4,5], 'C':[5,3,3,4],
         'D':[4,4,4,3], 'E':[3,3,2,2], 'F':[4,3,3], 'G':[5,4,4], 'H':[3,2]}
rows=re.findall(r'^\| ([A-H]\d) .*? \| (\d+) \| ([\d.]+) \| (.*?) \|',src,re.M)
assert len(rows)==sum(map(len,weights.values()))==28
scores={name:Decimal(score) for name,w,score,proof in rows}
assert list(scores)==[key+str(i+1) for key in weights for i in range(len(weights[key]))]
for name,w,score,proof in rows:
    assert int(w)==weights[name[0]][int(name[1])-1],name
    assert 0<=scores[name]<=int(w)
    if scores[name]>0:
        assert proof.strip() not in ('','—')
for key,ws in weights.items():
    subtotal=sum(s for name,s in scores.items() if name.startswith(key))
    title=re.search(r'^## '+key+r'\. .*? — ([\d.]+) / (\d+)',src,re.M)
    row=re.search(r'^\| '+key+r' .*? \| (\d+) \| ([\d.]+) \|',src,re.M)
    assert Decimal(title[1])==subtotal==Decimal(row[2]),key
    assert int(title[2])==sum(ws)==int(row[1]),key
    print(key,subtotal,'/',sum(ws))
total=sum(scores.values())
assert total==Decimal(re.search(r'Current score: ([\d.]+) / 100',src)[1])
assert total==Decimal(re.search(r'\*\*total\*\* \| \*\*100\*\* \| \*\*([\d.]+)\*\*',src)[1])
print(len(rows),"items",total,"/",sum(map(sum,weights.values())))
