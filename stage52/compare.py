"""Fresh BMHV Wick contractions, followed by the unmodified cell comparison."""
from collections import defaultdict, Counter
from itertools import product
import json
import sys
import sympy as sp
from vertices import NC, NT, DP, GC, CR, ROOT
from loop import sweep
from pole import evaluate


def one_site(channels,pre):
    acc = defaultdict(int)
    for code in channels:
        ext = CR.parse_channel(code)
        for (ck,sig), P in pre[code].items():
            if P == 0 or not any(set(p) & {'A','B'} for p in ck[1]):
                continue
            e = GC._onshell(P,ext)
            if e.has(DP.s_):
                e = DP.s_integral(e)
            labels = tuple(NC.corner_of(L) for L in DP.nodes(sig))
            acc[ck,labels,sig[0]] += e
    bad = [(k,sp.expand(e)) for k,e in acc.items() if sp.expand(e)!=0]
    assert not bad, bad
    return dict(one_site_graph_terms=len(acc),nonzero_after_sum=len(bad),examples=bad)


INPUTS = ('c','f','phib:P','Psi:P','lb0','lb1')
OUTPUTS = ('c','V','L','SbP','LP')
ALL_CHANNELS = ['.'.join(pair) for pair in product(OUTPUTS,repeat=2)]


def family(name,info=False,full=False):
    x,y = name.split()
    channels = ALL_CHANNELS if full else NT.with_ghost_channels(NT.fams('P')[name][2])
    stats = Counter()
    stats['channels'] = len(channels)
    stats['six-part cases'] = 6*len(channels)
    acc = sweep(x,y,channels,stats)
    assert stats['extra mixing poles']==0
    pre = evaluate(acc)
    pole = evaluate(acc,npow=0)
    stats['pole terms'] = sum(e!=0 for row in pole.values() for e in row.values())
    stats['finite terms'] = sum(e!=0 for row in pre.values() for e in row.values())
    if info:
        for code,table in pre.items():
            for key,poly in table.items():
                if poly!=0:
                    print('finite',code,key,poly)
        for code,table in pole.items():
            for key,poly in table.items():
                if poly!=0:
                    print('pole',code,key,poly)
    entries = NC.compare('gen', x,y,channels,['P'],prefactors=lambda code:(CR.parse_channel(code),pre[code]))
    assert not stats['pole terms'], (name,pole)
    stats['cells'] = len(entries)
    stats['nonzero HK cells'] = sum(not v['HK_zero'] for v in entries.values())
    stats['ibp'] = sum(not v['pointwise_equal'] for v in entries.values())
    bad = {k:v for k,v in entries.items() if not v['equal']}
    assert not bad, (name,bad)
    local = one_site(channels,pre)
    stats['spectators'] = local['one_site_graph_terms']
    return dict(all_equal=True,channels=channels,entries=entries), local, stats


def main(names):
    full = '--all' in names
    names = [name for name in names if name!='--all']
    names = names or ([' '.join(p) for p in product(INPUTS,repeat=2)] if full else list(NT.fams('P')))
    records,local,counts = {},{},{}
    for name in names:
        records[name],local[name],counts[name] = family(name,full=full)
        print(name,dict(sorted(counts[name].items())),flush=True)
    # Read references only after computing everything from primitive vertices.
    for observed, rel in () if full else ((records,'stage26/chiral/ncell_gen.json'),(local,'stage27/onesite_gen.json')):
        other = json.loads((ROOT/rel).read_text())
        for name in names:
            assert observed[name]==other[name], (name,observed[name],other[name])
        print('equal',rel,len(observed))
    for key in sorted(set().union(*(set(c) for c in counts.values()))):
        values = [c[key] for c in counts.values()]
        print('max' if key.endswith('_max') else 'total',key,
              (max if key.endswith('_max') else sum)(values))


if __name__=='__main__':
    main(sys.argv[1:])
