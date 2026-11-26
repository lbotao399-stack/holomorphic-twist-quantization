import sys, time, json
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import hk2 as H
mode = sys.argv[1]
H.activate(mode)
import importlib
for nm in sys.argv[2:]:
    t0 = time.time()
    modn = {"TA": "hk2_tasks", "TO": "hk2_ops", "TB": "hk2_tasks2"}[nm[:2]]
    T = importlib.import_module(modn)
    r, g = getattr(T, "task_" + nm)()
    print('=== %s %s %.1fs' % (nm, mode, time.time() - t0))
    for x in g:
        print('  GATE', x['id'], 'PASS' if x['pass'] else 'FAIL', json.dumps(x['value'], default=str)[:400])
    print(json.dumps(r, default=str, indent=0)[:6000])
