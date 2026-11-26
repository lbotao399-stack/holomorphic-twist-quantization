import json, os
import hk2 as H
H.activate('new')
import w2_xieta as XE, w2_run_eng1 as R1, w2_run_eng2 as R2_
r = XE.run('xe_PM', R1.XI['P1'], R2_.ETA['M1'], nfit=10, zero_ob=('cb|AW',), log=lambda s: None)
out = {k: r[k] for k in ('consistent', 'rank aux', 'rank', 'conditions')}
json.dump(out, open(os.path.join(XE.OUTW, 'A1_xe_PM_NEG_noCbA.json'), 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
