"""compact summary of results.json / gates.json"""
import json, os
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
g = json.load(open(os.path.join(HERE, 'gates.json')))
print('gates: %d/%d pass' % (sum(1 for x in g if x['pass']), len(g)))
for x in g:
    if not x['pass']:
        print('  FAIL', x.get('task'), x['id'], str(x['value'])[:200])
r = json.load(open(os.path.join(HERE, 'results.json')))['results']
if 'TK1' in r:
    for tag, d in r['TK1'].items():
        if tag.startswith('_'):
            continue
        print(tag)
        for k in ('difference K - 20prime of X/Y (theta-independent)', 'predicted (D_1(K) - D_1(20prime))/D_0 = -2 gamma_K/D_0',
                  '20prime identity => theta^xi_perp + theta^eta_perp - theta^Delta_perp ='):
            print('   ', k, ':', d.get(k))
        for tn in ('K (T = 1)', "20' (T = diag(1,-1,0,0,0,0))"):
            if tn in d:
                print('   ', tn, {kk: d[tn][kk] for kk in d[tn] if not kk.startswith('Q_1(O_T)')})
