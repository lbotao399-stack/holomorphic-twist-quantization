#!/usr/bin/env python3
"""HK2 engine A (route A), strict Costello route R10 on the square-zero gauge fixing of ~/N4_BV_HK2/gf.
Usage: python3 run_all.py [--only ID1,ID2] [--force] [--list]
Resumable: every task result is cached in out.nosync/task_<id>.json and skipped when present (unless --force or listed in
--only).  Writes results.json and gates.json (exact strings), appends to PROGRESS.txt.  Single process, pure Python;
a watchdog thread aborts above 1.4 GB RSS."""
import os, sys, json, time, threading, resource, subprocess, datetime, traceback
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, 'src.nosync'); OUT = os.path.join(HERE, 'out.nosync')
sys.path.insert(0, SRC)
os.makedirs(OUT, exist_ok=True)
LIMIT = 1.4e9
T0 = time.time()


def log(msg):
    line = '%s %s' % (datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S'), msg)
    print(line, flush=True)
    with open(os.path.join(HERE, 'PROGRESS.txt'), 'a') as f:
        f.write(line + '\n')


def rss():
    try:
        return int(subprocess.check_output(['ps', '-o', 'rss=', '-p', str(os.getpid())]).strip()) * 1024
    except Exception:
        return 0


def watchdog():
    while True:
        r = rss()
        if r > LIMIT:
            log('WATCHDOG: RSS %.2f GB > 1.4 GB, aborting' % (r / 1e9))
            os._exit(3)
        time.sleep(5)


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (bool, int, float, str)) or x is None:
        return x
    return str(x)


# (task id, module, function, mode)
TASKS = [
    ('TA0', 'hk2_tasks', 'task_TA0', 'new'),          # gates: arity-zero regression (pullback)
    ('TA0old', 'hk2_tasks', 'task_TA0', 'old'),       # the same in the former gauge fixing (shared sectors identical)
    ('TA1', 'hk2_tasks', 'task_TA1', 'new'),          # gates: s_x Psi, (P*)^2 = 0, composite lines
    ('TA2', 'hk2_tasks', 'task_TA2', 'new'),          # arity one Delta, P_b, M, R two legs; F_1^(1)(Delta)
    ('TA3', 'hk2_tasks', 'task_TA3', 'new'),          # arity two (Delta, P_b): theta
    ('TA4', 'hk2_tasks2', 'task_TA4', 'new'),         # K_b arity one, log T
    ('TA5', 'hk2_tasks2', 'task_TA5', 'new'),         # arity two odd pairs and (Delta, xi), (K_b, P_b')
    ('TO1', 'hk2_ops', 'task_TO1', 'new'),            # operator side F0: D_1, P_1, M_1, R_1, K_1
    ('TO2', 'hk2_ops', 'task_TO2', 'new'),            # families: su(2), su(1|1), twist two, fermion sl(2), gluon
    ('TT1', 'hk2_twist', 'task_TT1', 'new'),          # twisted class: BK comparison rerun (Konishi entry)
    ('TK1', 'hk2_konishi', 'task_TK1', 'new'),        # Konishi block: Q_1, S_1, joining identity
    # lane W2 (2026-11-06): collected from out.nosync/w2 (producers: w2_run_eng1-5, w2_run_A1, w2_run_xe, w2_KP, w2_K, w2_ar1, w2_ops)
    ('TW1', 'w2_tasks', 'task_TW1', 'new'),           # classical arity two in frame Psi, density calculus, sector parts
    ('TW2', 'w2_tasks', 'task_TW2', 'new'),           # A1 translation-invariant pairs, A2 F1(K_b), arity one along xi, eta
    ('TW3', 'w2_tasks', 'task_TW3', 'new'),           # A1 (xi,eta) both chiralities, (K_b,P_b')
    ('TW4', 'w2_tasks', 'task_TW4', 'new'),           # O1: K_1 on F0, su(2) Q_1 two-site density
    # lane W2 session 2 (2026-11-06): collectors (producers: w2_KP2, w2_GK, w2_GK2, w2_KPclass, w2_run_eng5e, w2_profile_run, w2_konishi3, w2_su11QS)
    ('TW5', 'w2_tasks2', 'task_TW5', 'new'),          # (a) (K_b,P_b') corrected, controls, b = b' = e_0
    ('TW6', 'w2_tasks2', 'task_TW6', 'new'),          # (a) closed / exact directions of F_1^(1)(K_b)
    ('TW7', 'w2_tasks2', 'task_TW7', 'new'),          # (e) profiles varpi_k
    ('TW8', 'w2_tasks2', 'task_TW8', 'new'),          # (d) Konishi weight 3
    ('TW9', 'w2_tasks2', 'task_TW9', 'new'),          # (c) su(1|1) Q_1, S_1, {Q,S}
    # lane W2 session 3 (2026-11-06): collectors (producers: t_w2br2, w2s3_ee_cme, w2s3_tree, w2s3_k3, w2s3_PE, w2_KPops)
    ('TW10', 'w2_tasks3', 'task_TW10', 'new'),        # (b) exact two-injection bracket: gates
    ('TW11', 'w2_tasks3', 'task_TW11', 'new'),        # (b) (eta,eta') classical master equation
    ('TW12', 'w2_tasks3', 'task_TW12', 'new'),        # (b) tree structure constants (Delta,eta), (eta,P), (K,xi)
    ('TW13', 'w2_tasks3', 'task_TW13', 'new'),        # (a) Konishi weight 3: class
    ('TW14', 'w2_tasks3', 'task_TW14', 'new'),        # (b) (eta,P_b) arity two
    ('TW15', 'w2_tasks3', 'task_TW15', 'new'),        # provenance: [K,P] on F0 descendants (computed target)
    ('TW16', 'w2_tasks4', 'task_TW16', 'new'),        # session 4 tools: gates
    ('TW17', 'w2_tasks4', 'task_TW17', 'new'),        # (a) (K_b, xi) arity two
    ('TW18', 'w2_tasks4', 'task_TW18', 'new'),        # (c) (Delta, eta) arity two
    ('TW19', 'w2_tasks4', 'task_TW19', 'new'),        # (c) (eta+, eta-) arity two
    ('TW20', 'w2_tasks4', 'task_TW20', 'new'),        # (b) (K_e0, eta_w) arity two, position degree three
    ('TW21', 'w2_tasks4', 'task_TW21', 'new'),        # (d) su(1|1) (psi,psi) outputs and chain relations
    ('TW22', 'w2_tasks4', 'task_TW22', 'new'),        # (d) K_1 on twist two, [K,P] = D
    # lane W2 session 5 (2026-11-07): collectors (producers: w2s5_su11, ...)
    ('TW23', 'w2_tasks5', 'task_TW23', 'new'),        # (a) su(1|1) {Q,S} at order hbar: sigma, arity-two and arity-zero pieces
    ('TW24', 'w2_tasks5', 'task_TW24', 'new'),        # (c) twisted class: zero jet and first displacement jet vs BK (3.9)
    ('TW25', 'w2_tasks5', 'task_TW25', 'new'),        # (b) twist two: Q_1, S_1 kernels, {Q,S} = sigma c_D D_1 on V_N
    ('TW26', 'w2_tasks5', 'task_TW26', 'new'),        # (d) (eta+, eta+') arity two
]


def main():
    args = sys.argv[1:]
    if '--list' in args:
        for t in TASKS:
            print(t)
        return
    only = None; force = '--force' in args
    if '--only' in args:
        only = args[args.index('--only') + 1].split(',')
    threading.Thread(target=watchdog, daemon=True).start()
    import importlib
    import hk2 as H
    results, gates = {}, []
    for tid, modn, fn, mode in TASKS:
        cache = os.path.join(OUT, 'task_%s.json' % tid)
        rerun = force or (only is not None and tid in only)
        if os.path.exists(cache) and not rerun:
            d = json.load(open(cache)); results[tid] = d['results']; gates += d['gates']
            continue
        if only is not None and tid not in only:
            continue
        t = time.time(); log('task %s (%s mode): start' % (tid, mode))
        try:
            H.activate(mode)
            mod = importlib.import_module(modn)
            r, g = getattr(mod, fn)()
        except Exception as e:
            traceback.print_exc()
            log('task %s: FAILED %r' % (tid, e)); continue
        for x in g:
            x['task'] = tid
        r, g = jsonable(r), jsonable(g)
        r['_meta'] = {'mode': mode, 'seconds': round(time.time() - t, 1), 'provenance': H.provenance()}
        json.dump({'results': r, 'gates': g}, open(cache, 'w'), indent=1)
        results[tid] = r; gates += g
        log('task %s: done in %.1f s, RSS %.0f MB, gates %s' % (tid, time.time() - t, rss() / 1e6,
                                                                 ['%s:%s' % (x['id'], 'pass' if x['pass'] else 'FAIL') for x in g]))
        write(results, gates)
    write(results, gates)
    mx = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    log('run_all: wall %.1f s, max RSS %.0f MB, gates %d/%d pass' % (time.time() - T0, mx / 1e6 if mx > 1e7 else mx / 1e3,
                                                                     sum(1 for x in gates if x['pass']), len(gates)))


def write(results, gates):
    meta = {'engine': 'HK2 engine A (route A): strict-route engine A extended to frame Psi (cbar, cbar^*)', 'unit': 'u',
            'date': datetime.date.today().isoformat(), 'gauge fixing': '~/N4_BV_HK2/gf (frame Psi)'}
    json.dump({'meta': meta, 'results': results}, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    json.dump(gates, open(os.path.join(HERE, 'gates.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
