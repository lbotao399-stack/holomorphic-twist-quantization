"""raw engine data of (K_b, xi): is Ob2(K_b, xi)|_2 zero identically?  per sector and channel, all canonical components"""
import json, os
from fractions import Fraction
OUT = os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2')
d = json.load(open(os.path.join(OUT, 'KX.json')))
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']
summ = {}
for key, recs in d.items():
    mx = {nm: Fraction(0) for nm in LOGN}
    for r in recs:
        for comp, v in r['val'].items():
            for i, (a, b) in enumerate(v):
                mx[LOGN[i]] = max(mx[LOGN[i]], abs(Fraction(a)) + abs(Fraction(b)))
    summ[key] = {'configs': len(recs), 'max |entry| per channel': {k: str(x) for k, x in mx.items()}}
tot = max((Fraction(x) for s in summ.values() for x in s['max |entry| per channel'].values()), default=Fraction(0))
out = {'sectors': summ, 'max |Ob2(K,xi)| over all configurations, components, channels': str(tot)}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 'S3_KX_raw.json'), 'w'), indent=1)
