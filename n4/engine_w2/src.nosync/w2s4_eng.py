"""Lane W2 session 4: two-injection engine drivers with exact central differences, both orders in eps in one pass.

Value of a defect cycle with translation-invariant blocks and injected momenta: at eps^0 (and eps^-1) a homogeneous polynomial in
all momenta (legs and injections) of degree n_d = derivative count of the local output.  For the two-leg sectors of the pairs
(Delta, eta), (eta, eta'), (K_b, eta) and the block weights used here n_d <= 2, so the r2-derivative at 0 along an integer
direction e is exactly (V(e) - V(-e))/2 (and the t^1 part, of degree <= 1, likewise).  Gate (t_w2s4_eng.py): identical to the
five-point Lagrange drivers of w2_run_eng6 (two_letter, s2_part) on test configurations, every canonical component, both orders.
Canonical density of a pair of position-degree-one blocks (vertex 1: x^mu, injection r1 = t e_mu exact; vertex 2: x^nu, injection
r2 = j e_nu, j in {-1, 0, 1}; last leg eliminated):
    alpha += -d_{r1 mu} d_{r2 nu} V,  beta^nu += -d_{r1 mu} V,  beta^mu += -d_{r2 nu} V,  gamma^{mu nu} += -V      (w2cyc rule)
    x^mu (1) only: alpha += -i d_{r1 mu} V, beta^mu += -i V;   x^nu (2) only: the same.
Parallel runs: run_part draws the polarisations in the global order of w2eng.run_configs (same seed, same sectors) and computes
the configurations with global index = part mod nparts into <tag>_p<part>of<nparts>.json (resumable); merge() joins them."""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2eng as WE
import w2cyc as CY
import w2_run_eng6 as E6
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
MI = (Fraction(0), Fraction(-1))
M1 = (Fraction(-1), Fraction(0))
HALF = (Fraction(1, 2), Fraction(0))
MHALF = (Fraction(-1, 2), Fraction(0))
WHAT = ('fin', ('pole', 1))
WN = {'fin': '0', ('pole', 1): '1'}


def red(res, w, tt):
    return SO.reduce_colour(res, 2, w, tt).get('(Y0,Y1)', SA.vzero())


def zero():
    return {w: E6.zero_dens() for w in WHAT}


def two_letter_c(L, g1, g2, what=WHAT):
    """canonical density of the cycles with one block of g1 and one block of g2 (g = {'0': Gen, mu: Gen})"""
    acc = {w: E6.zero_dens() for w in what}
    names = ['x1', 'x2']
    r = CY.cycle_sum2(L, [g1['0'], g2['0']], slotnames=names, what=what)
    for w in what:
        E6.add(acc[w], 'a', red(r, w, 0))
    for mu in range(4):
        if mu in g1:
            r = CY.cycle_sum2(CY.legs_shift(L, r1=I4[mu]), [g1[mu], g2['0']], slotnames=names, inj={0: (None, I4[mu])}, what=what)
            for w in what:
                E6.add(acc[w], 'a', red(r, w, 1), MI); E6.add(acc[w], 'b', red(r, w, 0), MI, mu)
        if mu in g2:
            r = CY.cycle_sum2(CY.legs_shift(L, r1=I4[mu]), [g1['0'], g2[mu]], slotnames=names, inj={1: (None, I4[mu])}, what=what)
            for w in what:
                E6.add(acc[w], 'a', red(r, w, 1), MI); E6.add(acc[w], 'b', red(r, w, 0), MI, mu)
    for mu in range(4):
        if mu not in g1:
            continue
        for nu in range(4):
            if nu not in g2:
                continue
            gk = (min(mu, nu), max(mu, nu))
            vals = {}
            for j in (-1, 0, 1):
                r0 = (j * I4[nu]).astype(complex)
                r = CY.cycle_sum2(CY.legs_shift(L, r0=r0, r1=I4[mu]), [g1[mu], g2[nu]], slotnames=names,
                                  inj={0: (None, I4[mu]), 1: (r0, None)}, what=what)
                vals[j] = {w: (red(r, w, 0), red(r, w, 1)) for w in what}
            for w in what:
                v0, v1 = vals[0][w]
                E6.add(acc[w], 'g', v0, M1, gk)                                   # gamma^{mu nu} += -V(0)
                E6.add(acc[w], 'b', v1, M1, nu)                                   # beta^nu += -d_{r1 mu} V(0)
                dr2 = SA.vadd(SA.vscale(vals[1][w][0], HALF), SA.vscale(vals[-1][w][0], MHALF))
                E6.add(acc[w], 'b', dr2, M1, mu)                                  # beta^mu += -d_{r2 nu} V(0)
                d12 = SA.vadd(SA.vscale(vals[1][w][1], HALF), SA.vscale(vals[-1][w][1], MHALF))
                E6.add(acc[w], 'a', d12, M1)                                      # alpha += -d_{r2 nu} d_{r1 mu} V
    return acc


def s2_part_c(L, eta1, eta2, what=WHAT):
    """cycles with one S^(2)_Psi(eps1(x), eps2(x)) block, eps_i(x) = rho(x) eta_i (position degree two)"""
    acc = {w: E6.zero_dens() for w in what}
    for r_ in range(4):
        for s_ in range(r_, 4):
            G = E6.s2_gen(eta1, eta2, r_, s_)
            vals = {}
            for j in (-1, 0, 1):
                r0 = (j * I4[s_]).astype(complex)
                res = CY.cycle_sum2(CY.legs_shift(L, r0=r0, r1=I4[r_]), [], s2=G, s2inj=(r0, I4[r_]), what=what)
                vals[j] = {w: (red(res, w, 0), red(res, w, 1)) for w in what}
            for w in what:
                Gr0, Gr1 = vals[0][w]
                drs = SA.vadd(SA.vscale(vals[1][w][1], HALF), SA.vscale(vals[-1][w][1], MHALF))   # d_{r_s} d_{r_r} V
                E6.add(acc[w], 'a', drs, M1)
                if r_ == s_:
                    E6.add(acc[w], 'b', Gr1, (Fraction(-2), Fraction(0)), r_)
                else:
                    Gs1 = SA.vadd(SA.vscale(vals[1][w][0], HALF), SA.vscale(vals[-1][w][0], MHALF))  # d_{r_s} V(0)
                    E6.add(acc[w], 'b', Gr1, M1, s_); E6.add(acc[w], 'b', Gs1, M1, r_)
                E6.add(acc[w], 'g', Gr0, M1, (r_, s_))
    return acc


def to_out(acc_list, signs, what=WHAT):
    """sum_k sign_k acc_k -> {'0', '0b0..3', '0g..', '1', ...}"""
    out = {}
    for w in what:
        wn = WN[w]
        a = SA.vzero(); b = [SA.vzero() for _ in range(4)]; g = {}
        for acc, sg in zip(acc_list, signs):
            A = acc[w]
            a = SA.vadd(a, SA.vscale(A['a'], (Fraction(sg), Fraction(0))))
            for mu in range(4):
                b[mu] = SA.vadd(b[mu], SA.vscale(A['b'][mu], (Fraction(sg), Fraction(0))))
            for k, v in A['g'].items():
                g[k] = SA.vadd(g.get(k, SA.vzero()), SA.vscale(v, (Fraction(sg), Fraction(0))))
        out[wn] = a
        for mu in range(4):
            out[wn + 'b%d' % mu] = b[mu]
        for (r_, s_), v in sorted(g.items()):
            out[wn + 'g%d%d' % (r_, s_)] = v
    return out


def gens_delta():
    return SO.gens_of({'kind': 'Delta'})


def pair_DE(L, eta, what=WHAT):
    """Ob2(Delta, eta) = (-1)^{|Delta|} [theta.. c^eta c^Delta] = raw  (x = Delta even, y = eta odd)"""
    A = two_letter_c(L, gens_delta(), E6.gens_eta(eta, 'b'), what)
    return to_out([A], [1], what)


def pair_EE(L, eta1, eta2, what=WHAT):
    """Ob2(eta1, eta2) = -(two-letter cycles) + (cycles with one S^(2)_Psi block)"""
    A = two_letter_c(L, E6.gens_eta(eta1, 'a'), E6.gens_eta(eta2, 'b'), what)
    B = s2_part_c(L, eta1, eta2, what)
    return to_out([A, B], [-1, 1], what)


def config_list(sectors, moms, npol, seed):
    """the configurations of w2eng.run_configs in its global order: (key, mi, k, p, u1, u2)"""
    R = WE.Rng(seed)
    out = []
    for (t1, t2) in sectors:
        n = npol.get((t1, t2), npol.get('default', 4)) if isinstance(npol, dict) else npol
        for mi in range(len(moms)):
            for k in range(n):
                u1, u2 = R.pol(t1), R.pol(t2)
                out.append(('%s|%s' % (t1, t2), mi, k, np.asarray(moms[mi]), u1, u2))
    return out


def config_list2(sectors, moms, npol, seed):
    """extendable configuration list: per-sector random streams (seed, sector index), polarisation pairs drawn for k = 0, 1, ...
    in the order (k, mi), so a larger npol only appends configurations"""
    out = []
    for si, (t1, t2) in enumerate(sectors):
        n = npol.get((t1, t2), npol.get('default', 4)) if isinstance(npol, dict) else npol
        R = WE.Rng(1000 * seed + si)
        for k in range(n):
            for mi in range(len(moms)):
                u1, u2 = R.pol(t1), R.pol(t2)
                out.append(('%s|%s' % (t1, t2), mi, k, np.asarray(moms[mi]), u1, u2))
    return out


def part_of(key, mi, k, nparts):
    """stable assignment of a configuration to a part (independent of npol)"""
    return (sum(map(ord, key)) + mi + 7 * k) % nparts


def run_part(tag, sectors, moms, npol, fn, seed, part=0, nparts=1, log=print):
    OUT = WE.OUT
    path = os.path.join(OUT, '%s_p%dof%d.json' % (tag, part, nparts))
    data = json.load(open(path)) if os.path.exists(path) else {}
    cfgs = sorted(config_list2(sectors, moms, npol, seed), key=lambda c: c[2])      # k-major: every sector early
    t0 = time.time(); n_new = 0
    for gi, (key, mi, k, p, u1, u2) in enumerate(cfgs):
        if part_of(key, mi, k, nparts) != part:
            continue
        recs = data.setdefault(key, [])
        old = [r for r in recs if r['mi'] == mi and r['k'] == k]
        if old:
            assert np.allclose(np.array([complex(a, b) for a, b in old[0]['u1']]), u1), 'polarisation mismatch'
            continue
        t1, t2 = key.split('|')
        L = [WE.leg(t1, u1, p), WE.leg(t2, u2, -p)]
        t1s = time.time()
        v = fn(L)
        recs.append({'mi': mi, 'k': k, 'p': [int(x) for x in p], 'u1': [[z.real, z.imag] for z in u1],
                     'u2': [[z.real, z.imag] for z in u2], 'val': {kk: WE.v5(vv) for kk, vv in v.items()}})
        tmp = path + '.tmp'
        json.dump(data, open(tmp, 'w')); os.replace(tmp, path)
        n_new += 1
        log('  %s part %d/%d: config %d (%s, mi %d, k %d) %.1f s, total %.0f s' % (tag, part, nparts, gi, key, mi, k,
                                                                                time.time() - t1s, time.time() - t0), flush=True)
    return data


def merge(tag, nparts):
    OUT = WE.OUT
    data = {}
    for part in range(nparts):
        path = os.path.join(OUT, '%s_p%dof%d.json' % (tag, part, nparts))
        if not os.path.exists(path):
            continue
        for key, recs in json.load(open(path)).items():
            data.setdefault(key, []).extend(recs)
    for key in data:
        seen = {}
        for r in data[key]:
            seen[(r['mi'], r['k'])] = r
        data[key] = [seen[k] for k in sorted(seen, key=lambda t: (t[1], t[0]))]
    return data
