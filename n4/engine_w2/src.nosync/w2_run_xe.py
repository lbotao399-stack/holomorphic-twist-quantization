import sys, json, os
import hk2 as H
H.activate('new')
import w2_xieta as XE, w2_run_eng1 as R1, w2_run_eng2 as R2_
tag = sys.argv[1]
import w2_run_eng3 as R3
xi, eta = {'xe_PP': (R1.XI['P1'], R2_.ETA['P1']), 'xe_PM': (R1.XI['P1'], R2_.ETA['M1']), 'xe_PP2': (R1.XI['P2'], R3.ETA2)}[tag]
r = XE.run(tag, xi, eta, nfit=10)
json.dump(r, open(os.path.join(XE.OUTW, 'A1_%s.json' % tag), 'w'), indent=1, default=str)
print(json.dumps(r, indent=1, default=str))
