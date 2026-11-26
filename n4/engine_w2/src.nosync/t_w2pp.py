import json, numpy as np
import hk2 as H
H.activate('new')
import w2_pairs as WP, w2_run_eng1 as R1
XI = R1.XI
for nm, secs in (('A sectors', ['AV|AsW', 'AW|AsV', 'AV|AsV', 'AW|AsW', 'c|cs', 'cb|cbs', 'cb|AV', 'cb|AW', 'cbs|AsV', 'cbs|AsW']),
                 ('lam sectors', ['lamP|lamsP', 'lamP|lamsM', 'lamM|lamsP', 'lamM|lamsM'])):
    r = WP.analyse('pp_A', 'oddodd', XI['P1'], XI['P2'], sectors=secs, log=lambda s: None)
    print(nm, 'rank aux', r['rank aux'], 'rank', r['rank'], r['consistent per log component'])
    for c in r['conditions']:
        print('   ', WP.pretty(c))
