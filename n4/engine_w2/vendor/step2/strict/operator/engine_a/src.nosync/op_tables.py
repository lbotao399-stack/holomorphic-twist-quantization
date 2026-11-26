"""Engine A (route A), operator side, tasks OP1 and OP3: tables of the two-body kernels Upsilon_x on the 45 slot pairs
with defect cycles (family F8), every leg set of the census (superficial degree D >= 0), n letter derivatives, at
seeded Gaussian-integer data; per row: [eps^0] of the defect cycles (all placements), the placement split (line /
at the special edge; quadratic S2 / cubic T5 block), the poles eps^-m for D >= 2, and for the even generators the
composite pair kernel C_x (line placements) and the logarithmic pair kernel lc (two-letter, plain cycles) for the
pair-form gate G-D1pair (Conjecture conj:op-pair):
     Upsilon^0_Delta = 4 lc + C^0_Delta,   Upsilon_{P_b} = C_{P_b},   Upsilon^0_{M_om} = C^0_{M_om},   Upsilon_R = 0.
Rows with D >= 2 carry finite special vertices F_x (Def def:op-defect (iii)); see op_fsv.py for what is included.
Resumable: one JSON file per (generator, n, pair) in out.nosync/tables/."""
import os, json, time, itertools
from fractions import Fraction
import numpy as np
import op_common as C, op_kern as K

TAB = os.path.join(C.HERE, 'out.nosync', 'tables')
os.makedirs(TAB, exist_ok=True)

# generic generator data (fixed; recorded in results)
B_DIR = np.array([1, -2, 1, 3])
OMEGA = np.array([[0, 1, -2, 1], [-1, 0, 1, 2], [2, -1, 0, -1], [-1, -2, 1, 0]], dtype=float)
RMAT = np.array([[0, 1, -1, 2, 0, 1], [-1, 0, 2, 0, 1, -1], [1, -2, 0, 1, -1, 0],
                 [-2, 0, -1, 0, 2, 1], [0, -1, 1, -2, 0, 1], [-1, 1, 0, -1, -1, 0]], dtype=float)
XI_COEF = [1, 2, -1, 1, 0, 1, -2, 1]
ETA_COEF = [2, -1, 1, 0, 1, 1, -1, 2]


def chir_vec(name, coef):
    B = C.S1.chir_basis(name)
    return sum(int(c) * v for c, v in zip(coef, B)).astype(complex)


XI_P = chir_vec('lamP', XI_COEF)       # xi in S_+ (x) W   (Q^i_alpha)
XI_M = chir_vec('lamM', XI_COEF)       # xibar in S_- (x) W^*  (Qbar_{alphadot i})
ETA_P = chir_vec('lamsP', ETA_COEF)    # eta in S_+ (x) W^*  (S^alpha_i)
ETA_M = chir_vec('lamsM', ETA_COEF)    # etabar in S_- (x) W  (Sbar^{alphadot i})

GENS = {
    'P': (('P', B_DIR), 'even_P', Fraction(1)),
    'D0': (('D0',), 'even_0', Fraction(0)),
    'M0': (('M0', OMEGA), 'even_0', Fraction(0)),
    'R': (('R', RMAT), 'even_0', Fraction(0)),
    'xi': (('xi', XI_P), 'xi', Fraction(1, 2)),
    'xibar': (('xi', XI_M), 'xibar', Fraction(1, 2)),
    'eta0': (('eta0', ETA_P), 'eta_intrinsic', Fraction(-1, 2)),
    'etabar0': (('eta0', ETA_M), 'etabar_intrinsic', Fraction(-1, 2)),
    'K0': (('K0', B_DIR), 'K_intrinsic', Fraction(-1)),
}
EVEN = ('P', 'D0', 'M0', 'R')

PAIRS45 = None


def census():
    global PAIRS45
    cen = C.load_census()
    PAIRS45 = list(cen['xi']['pairs'].keys())
    return cen


def seed_of(gname, pair, n):
    return (abs(hash((gname, pair, n))) % (2 ** 31)) if False else (
        sum(ord(ch) * (i + 1) for i, ch in enumerate(gname + '|' + pair)) * 7 + 1009 * n + 17)


def row_data(gname, pair, n, ls, R):
    ta, tb = pair.split('|')
    types = [] if ls == '(none)' else ls.split()
    za, zb = R.vec(ta), R.vec(tb)
    fa, fb = C.letter_derivs(n)
    legs0 = [(t, R.vec(t), R.mom()) for t in types]
    return (ta, za, fa), (tb, zb, fb), legs0, types


def eval_row(gname, Xa, Xb, legs, D, with_conj):
    gk = GENS[gname][0]
    mmax = int(D // 2) if D >= 2 else 0
    what = ('fin',) + tuple(('pole', m) for m in range(1, mmax + 1))
    dmax = int(D) + 1 if D >= 0 else 1
    tot, parts = K.ups(gk, Xa, Xb, legs, what=what, split=True, dmax=dmax)
    row = {'eps0': C.vstr(tot['fin']), 'poles': {str(m): C.vstr(tot[('pole', m)]) for m in range(1, mmax + 1)}}
    pl = {}
    for (w_, st, adj), v in parts.items():
        if w_ != 'fin':
            continue
        kk = '%s:%s' % ('cubicT5' if st == 'S3' else 'quad', adj)
        pl[kk] = C.vadd(pl.get(kk, C.vzero()), v)
    row['placements_eps0'] = {k_: C.vstr(v) for k_, v in pl.items()}
    comp = C.vzero()
    for (w_, st, adj), v in parts.items():
        if w_ == 'fin' and adj == 'line':
            comp = C.vadd(comp, v)
    row['line_part_eps0'] = C.vstr(comp)
    vals = {'ups': tot['fin'], 'comp': comp}
    if mmax >= 1:
        # poles of the placements other than the line, and of the line placements
        for m in range(1, mmax + 1):
            nl = C.vzero(); ln = C.vzero()
            for (w_, st, adj), v in parts.items():
                if w_ == ('pole', m):
                    if adj == 'line':
                        ln = C.vadd(ln, v)
                    else:
                        nl = C.vadd(nl, v)
            row.setdefault('poles_split', {})[str(m)] = {'line': C.vstr(ln), 'other': C.vstr(nl)}
            if with_conj:
                ctm = K.ct(Xa, Xb, legs, m)
                row.setdefault('ct', {})[str(m)] = C.vstr(ctm)
                # Ward identity of the flow (Thm thm:op-ward): the placements at the special edge reproduce the regulator
                # variation: Delta: -4 eps d/d eps of eps^-m ct_m -> 4 m ct_m eps^-m with sign (v. - 4 eps d_eps):
                # observed form [eps^-m](other placements) = -4 m ct_m; P_b, M, R: 0
                target = C.vscale(ctm, (Fraction(-4 * m), Fraction(0))) if gname == 'D0' else C.vzero()
                row.setdefault('pole_variation_check', {})[str(m)] = C.viszero(C.vsub(nl, target))
        if with_conj and len(legs) == 1 and gname in ('D0', 'P', 'R'):
            # finite special vertex {S^(1)(x), ct_m(X_a X_b)}_{H^m} on a single output (Def def:op-defect (iii)); the
            # part {I, ct1_{x,m}} needs >= 2 outputs.  Closed forms (single output Y of weight w_Y, momentum q):
            #   Delta (intrinsic, x_O = 0): {S(Delta), ct_m}_{H^m} = 2 (w_Y + D) |q|^{2m} ct_m   (Euler: ct_m of degree D-2m)
            #   P_b: i (b.q) |q|^{2m} ct_m;   R: |q|^{2m} ct_m(Y -> R.Y)
            q = np.asarray(legs[0][2]); qq = int(np.dot(q, q))
            Fv = C.vzero()
            for m in range(1, mmax + 1):
                ctm = K.ct(Xa, Xb, legs, m)
                if gname == 'D0':
                    fac = (Fraction(2) * (C.WEYL[legs[0][0]] + D), Fraction(0))
                    br = C.vscale(ctm, fac)
                elif gname == 'P':
                    br = C.vscale(ctm, C.g(1j * complex(np.dot(B_DIR, q))))
                else:
                    br = C.vzero()
                br = C.vscale(br, (Fraction(qq ** m), Fraction(0)))
                import math
                cm = Fraction(-((-1) ** m), math.factorial(m))
                Fv = C.vadd(Fv, C.vscale(br, (cm, Fraction(0))))
            row['F_x_single_output'] = C.vstr(Fv)
            vals['F'] = Fv
    if with_conj:
        if gname == 'D0':
            l = K.lc(Xa, Xb, legs)
            row['lc'] = C.vstr(l)
            target = C.vadd(comp, C.vscale(l, (Fraction(4), Fraction(0))))
            vals['lc'] = l
        elif gname in ('P', 'M0'):
            target = comp
        else:                                    # R: no composite line
            target = C.vzero()
        diff = C.vsub(tot['fin'], target)
        row['conj_target'] = C.vstr(target)
        row['conj_diff'] = C.vstr(diff)
        row['conj_holds'] = C.viszero(diff)
        vals['diff'] = diff
        if 'F' in vals:
            row['conj_holds_with_F'] = C.viszero(C.vadd(diff, vals['F']))
    return row, vals


def run_chunk(gname, n, pair, cen, orderings=1, log=print):
    fn = os.path.join(TAB, '%s_n%d_%s.json' % (gname, n, pair.replace('|', '-')))
    if os.path.exists(fn):
        try:
            return json.load(open(fn))
        except Exception:
            pass
    gk, ckey, delta = GENS[gname]
    ent = cen[ckey]['pairs'][pair]['by_letter_derivatives'].get(str(n))
    rows = []
    t0 = time.time()
    if ent is not None:
        W = Fraction(ent['W'])
        R = C.Rng(seed_of(gname, pair, n))
        for ls, info in ent['defect_leg_sets'].items():
            Xa, Xb, legs0, types = row_data(gname, pair, n, ls, R)
            wout = Fraction(info['w_out'])
            D = W + delta - wout
            perms = [tuple(range(len(types)))]
            if orderings > 1 and len(types) >= 2:
                perms.append(tuple(reversed(range(len(types)))))
            for pm in perms:
                legs = [legs0[i] for i in pm]
                C.QC.STATS['nonzero'] = 0
                row, vals = eval_row(gname, Xa, Xb, legs, D, with_conj=(gname in EVEN))
                row.update({'generator': gname, 'pair': [Xa[0], Xb[0]], 'n': n, 'W': str(W), 'leg_set': ls,
                            'ordering': [types[i] for i in pm], 'D': str(D), 'w_out': str(wout),
                            'census_chains': info['chains'], 'census_kImin': info['k_I_min'],
                            'nonzero_configs': C.QC.STATS['nonzero'],
                            'finite_special_vertex': ('0 (D < 2)' if D < 2 else 'not included (see op_fsv)'),
                            'data': {'zeta_a': C.cstr(Xa[1]), 'zeta_b': C.cstr(Xb[1]),
                                     'deriv_a': str(Xa[2]), 'deriv_b': str(Xb[2]),
                                     'legs': [[l[0], C.cstr(l[1]), [int(x) for x in l[2]]] for l in legs]}})
                rows.append(row)
    out = {'generator': gname, 'n': n, 'pair': pair, 'rows': rows, 'seconds': round(time.time() - t0, 2)}
    json.dump(out, open(fn, 'w'), indent=0)
    return out


def summarize(gname, chunks):
    nrows = sum(len(c['rows']) for c in chunks)
    nz = sum(1 for c in chunks for r in c['rows'] if r['eps0'] != '0')
    s = {'rows': nrows, 'nonzero_eps0_rows': nz}
    if gname in EVEN:
        lowD = [r for c in chunks for r in c['rows'] if Fraction(r['D']) < 2]
        hiD = [r for c in chunks for r in c['rows'] if Fraction(r['D']) >= 2]
        s['conj_rows_D<2'] = len(lowD)
        s['conj_holds_D<2'] = sum(1 for r in lowD if r['conj_holds'])
        s['conj_rows_D>=2'] = len(hiD)
        s['conj_holds_D>=2_without_F'] = sum(1 for r in hiD if r['conj_holds'])
        s['failing_D<2'] = [{'pair': r['pair'], 'n': r['n'], 'leg_set': r['leg_set'], 'ordering': r['ordering'],
                             'diff': r['conj_diff']} for r in lowD if not r['conj_holds']][:40]
    return s


def graded_symmetry(gname, cen, pairs, n=0, seed=303, log=print):
    """Remark rem:op-pair (1): Upsilon_x(X_b, X_a) on the reversed outputs = +- Upsilon_x(X_a, X_b); returns per row the
    ratio (Gaussian rational or None)"""
    gk, ckey, delta = GENS[gname]
    rows = []
    R = C.Rng(seed)
    for pair in pairs:
        ent = cen[ckey]['pairs'][pair]['by_letter_derivatives'].get(str(n))
        if ent is None:
            continue
        for ls, info in ent['defect_leg_sets'].items():
            types = [] if ls == '(none)' else ls.split()
            if len(types) < 2:
                continue
            Xa, Xb, legs, _ = row_data(gname, pair, n, ls, R)
            v1 = K.ups(gk, Xa, Xb, legs)['fin']
            if C.viszero(v1):
                continue
            v2 = K.ups(gk, Xb, Xa, legs[::-1])['fin']
            r = C.vratio(v2, v1)
            nodd = sum(C.PAR[t] for t in types)
            rows.append({'pair': pair, 'leg_set': ls, 'ratio': None if r is None else C.gstr(r),
                         'odd_outputs': nodd})
    return rows
