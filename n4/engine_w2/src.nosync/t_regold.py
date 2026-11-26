import sys, time, json
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import hk2 as H
mode = sys.argv[1]
H.activate(mode)
import sa_tasks as T0_, sa_tasks2 as T2_
class _T: pass
T = _T()
for _m in (T0_, T2_):
    for _k in dir(_m):
        if _k.startswith("task_"): setattr(T, _k, getattr(_m, _k))
for nm in sys.argv[2:]:
    t0 = time.time()
    r, g = getattr(T, 'task_' + nm)()
    print(nm, mode, 'time %.1f' % (time.time() - t0))
    for x in g:
        print('  ', x['id'], x['pass'], x['value'])
    print(json.dumps(H.SA.E.C.Q2 and {k: (v if isinstance(v, (str, dict, list)) else str(v)) for k, v in r.items() if k != 'G-sign'}, default=str)[:3000])
