"""Lane W2, task A1 analysis (translation-invariant pairs)."""
import sys, json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2_pairs as WP
import w2_run_eng1 as R1
XI = R1.XI
JOBS = {'pm_A': ('oddodd', XI['P1'], XI['M1'], None), 'pm_B': ('oddodd', XI['P2'], XI['M2'], None),
        'pp_A': ('oddodd', XI['P1'], XI['P2'], None), 'mm_A': ('oddodd', XI['M1'], XI['M2'], None),
        'xPp_A': ('oddP', XI['P1'], None, R1.B4), 'xPm_A': ('oddP', XI['M1'], None, R1.B4)}
for tag in (sys.argv[1].split(',') if len(sys.argv) > 1 else list(JOBS)):
    kind, x1, x2, b = JOBS[tag]
    t0 = time.time()
    r = WP.analyse(tag, kind, x1, x2, b=b)
    r['conditions (pretty)'] = [WP.pretty(c) for c in r['conditions']]
    json.dump(r, open(os.path.join(WP.OUTW, 'A1_%s.json' % tag), 'w'), indent=1)
    print('RESULT', tag, json.dumps({k: v for k, v in r.items() if k != 'conditions'}, indent=1), flush=True)
