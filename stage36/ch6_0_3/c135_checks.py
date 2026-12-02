#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- operator-level checks of the Chapter 5 transcription (exact, all letters).

  A. eq:clifford-plus.
  B. Q_BV + dsusy derived from the quadratic action (s x = {S_2, x}) equals the printed eq:QBV-full + eq:dsusy-full.
  C. Q_std = QGF_cov(1): (Q_std)^2 = 0, [Q_BV + dsusy, Q_std] = k^2, [dsusy, Q_std] = 0; same for QGF_cov(sigma).
  D. symplectic SDR (Theorem split): pi iota = 1, [Q, P_ac0] = 1 - iota pi, P_ac0^2 = 0, P_ac0 iota = 0, pi P_ac0 = 0.
  E. gauges of lem:gauges: Q_mid, Q_split nilpotent, [Q, .] = k^2, [Q_std, Q_mid] = [Q_mid, Q_split] = 0; printed
     rows of eq:Qmid-chiral and eq:Qmid-vector reproduced.
  F. propagators: printed Chapter 5 table (sigma = 1 and general sigma), graded symmetry, and the BV identity
     <(Q a) b> + (-1)^{|a|} <a (Q b)> = c {a, b} k^2 with one uniform c, for Q_std, Q_mid, Q_split and both affine
     families (t, t' symbolic).
Writes out/checks_operators.json.
"""
import json, sys, time
from pathlib import Path
from fractions import Fraction as Fr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_core import *            # noqa
from c135_action import *          # noqa

OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
K = [Poly.var(i) for i in range(4)]
ALL = sorted(LETTERS)
RES = {}


def lc_eq(A, B):
    return lc_add(A, B, -1) == {}


def show(A):
    return {k: {str(e): str(c) for e, c in v.items()} for k, v in A.items()}


def record(name, ok, detail=None):
    RES[name] = {"ok": bool(ok), "detail": detail}
    print(("PASS " if ok else "FAIL ") + name, ("" if ok else detail), flush=True)


def ident(x, k):
    return lc_term(x, ONE)


def check_all():
    t0 = time.time()
    record("A clifford", check_clifford())

    # B: derived vs printed free differentials
    Qd = derive_Q(quadratic_terms())
    Qp = op_sum(QBV_printed(), dsusy_printed())
    bad = {}
    for x in ALL:
        a, b = Qd(x, K), Qp(x, K)
        if not lc_eq(a, b):
            bad[x] = {"derived": show(a), "printed": show(b)}
    record("B Q_BV+dsusy derived from action == printed eq:QBV-full+dsusy-full", not bad, bad)
    # also split: Q_BV alone (xi-free terms) vs printed QBV
    Qd0 = derive_Q([T for T in quadratic_terms() if not T.name.startswith("susy")])
    bad0 = {x: {"derived": show(Qd0(x, K)), "printed": show(QBV_printed()(x, K))}
            for x in ALL if not lc_eq(Qd0(x, K), QBV_printed()(x, K))}
    record("B' Q_BV alone == printed eq:QBV-full", not bad0, bad0)
    Q = Qd

    # C: Q_std and the sigma family
    for sig in (Fr(1), Fr(0), Fr(1, 3)):
        G = QGF_cov(sig)
        bad_sq, bad_comm, bad_susy = {}, {}, {}
        comm = op_commutator(QBV_printed(), G, 1, 1)
        scomm = op_commutator(dsusy_printed(), G, 1, 1)
        sm1 = Q2(sig - 1)
        for x in ALL:
            sq = apply_op(G, G(x, K), K)
            if sq:
                bad_sq[x] = show(sq)
            c = comm(x, K)
            if not lc_eq(c, {x: ksq(K)}):
                bad_comm[x] = show(c)
            sc = scomm(x, K)
            # printed eq:dsusy-QGF-sigma
            want = {}
            if len(x) == 2 and x[0] == "V":
                want = {"lam+d": dmu(K, int(x[1])).scale(I_ * sm1)}
            elif x == "lam+":
                for mu in range(4):
                    want = lc_add(want, {f"V{mu}d": dmu(K, mu).scale(I_ * sm1)})
            elif x == "c":
                for cd in range(2):
                    want = lc_add(want, lc_mul_poly(up_dot("lb", cd), dbis(K, 1, cd).scale(sm1)))
            elif x in ("lb+d", "lb-d"):
                want = {"cd": dbis_up(K, 1, SPIN.index(x[2])).scale(sm1)}
            if not lc_eq(sc, want):
                bad_susy[x] = {"engine": show(sc), "printed": show(want)}
        record(f"C QGF_cov({sig})^2 = 0", not bad_sq, bad_sq)
        record(f"C [Q_BV, QGF_cov({sig})] = k^2", not bad_comm, bad_comm)
        record(f"C [dsusy, QGF_cov({sig})] = printed eq:dsusy-QGF-sigma", not bad_susy, bad_susy)

    # D: SDR
    P0, IO, PI = Pac0_op(), iota_op(), pi_op()
    IP = op_compose(IO, PI)
    bad = {}
    for h in HOL:
        r = apply_op(PI, IO(h, K), K)
        if not lc_eq(r, {h: Poly.const(1)}):
            bad[h] = show(r)
    record("D pi iota = 1_hol", not bad, bad)
    comm = op_commutator(Q, P0, 1, 1)
    bad, bad2, bad3, bad4 = {}, {}, {}, {}
    for x in ALL:
        lhs = comm(x, K)
        rhs = lc_add({x: Poly.const(1)}, IP(x, K), -1)
        if not lc_eq(lhs, rhs):
            bad[x] = {"[Q,P0]": show(lhs), "1-iota pi": show(rhs)}
        if apply_op(P0, P0(x, K), K):
            bad2[x] = 1
        if apply_op(PI, P0(x, K), K):
            bad4[x] = show(apply_op(PI, P0(x, K), K))
    for h in HOL:
        if apply_op(P0, IO(h, K), K):
            bad3[h] = show(apply_op(P0, IO(h, K), K))
    record("D [Q_BV+dsusy, P_ac0] = 1 - iota pi (all letters)", not bad, bad)
    record("D P_ac0^2 = 0", not bad2, bad2)
    record("D P_ac0 iota = 0", not bad3, bad3)
    record("D pi P_ac0 = 0", not bad4, bad4)
    # iota, pi chain maps for Q_BV+dsusy:  Q iota = iota dbar, i.e. iota pi Q iota pi = Q iota pi
    bad = {}
    for x in ALL:
        a = apply_op(IP, apply_op(Q, IP(x, K), K), K)
        b = apply_op(Q, IP(x, K), K)
        if not lc_eq(a, b):
            bad[x] = 1
    record("D iota pi commutes with Q_BV+dsusy", not bad, sorted(bad))

    # E: gauges
    ops = gauge_family_ops(1)
    for name in ("Qmid", "Qsplit"):
        G = ops[name]
        bsq, bcm = {}, {}
        comm = op_commutator(Q, G, 1, 1)
        for x in ALL:
            if apply_op(G, G(x, K), K):
                bsq[x] = 1
            if not lc_eq(comm(x, K), {x: ksq(K)}):
                bcm[x] = show(comm(x, K))
        record(f"E {name}^2 = 0", not bsq, sorted(bsq))
        record(f"E [Q_BV+dsusy, {name}] = k^2", not bcm, bcm)
    for (a, b) in (("Qstd", "Qmid"), ("Qmid", "Qsplit")):
        comm = op_commutator(ops[a], ops[b], 1, 1)
        bad = {x: show(comm(x, K)) for x in ALL if comm(x, K)}
        record(f"E [{a}, {b}] = 0", not bad, bad)
    # printed rows of eq:Qmid-chiral
    Qm = ops["Qmid"]
    rows = {
        "phib": {"psib+": None},
    }
    printed = []
    # Q_mid phibar = 1/sqrt2 d_{+a} psibar^a
    t1 = {}
    for ad in range(2):
        t1 = lc_add(t1, lc_mul_poly(up_dot("psib", ad), dbis(K, 0, ad).scale(Q2(0, 0, Fr(1, 2)))))
    printed.append(("Qmid phibar", Qm("phib", K), t1))
    # Q_mid psibar_a = 1/3 d_{+a} (sqrt2 Fbar + i psi^{dd +})
    for ad in range(2):
        t2 = {"Fb": dbis(K, 0, ad).scale(Q2(0, 0, Fr(1, 3))), "psi+d": dbis(K, 0, ad).scale(Q2(0, Fr(1, 3)))}
        printed.append((f"Qmid psibar_{SPIN[ad]}", Qm(f"psib{SPIN[ad]}", K), t2))
    printed.append(("Qmid Fbar", Qm("Fb", K), {"Fd": ksq(K).scale(Q2(Fr(1, 3)))}))
    t3 = {}
    for ad in range(2):
        t3 = lc_add(t3, {f"psib{SPIN[ad]}d": dbis(K, 0, ad).scale(Q2(0, Fr(1, 3)))})
    printed.append(("Qmid psi_+", Qm("psi+", K), t3))
    printed.append(("Qmid psi_-", Qm("psi-", K), {"phi": ksq(K).scale(Q2(0, 0, 0, Fr(1, 2)))}))
    printed.append(("Qmid F", Qm("F", K), {"Fbd": ksq(K).scale(Q2(Fr(1, 3))), "psi+": ksq(K).scale(Q2(0, 0, 0, Fr(-1, 3)))}))
    printed.append(("Qmid phi^dd", Qm("phid", K), {"psi-d": ksq(K).scale(Q2(0, 0, 0, Fr(1, 2)))}))
    printed.append(("Qmid psi^{dd+}", Qm("psi+d", K), {"Fd": ksq(K).scale(Q2(0, 0, 0, Fr(1, 3)))}))
    for ad in range(2):
        printed.append((f"Qmid psibar^dd{SPIN[ad]}", Qm(f"psib{SPIN[ad]}d", K),
                        {"phibd": dbis_up(K, 0, ad).scale(Q2(0, 0, Fr(-1, 2)))}))
    t4 = {}
    for ad in range(2):
        t4 = lc_add(t4, {f"psib{SPIN[ad]}d": dbis(K, 0, ad).scale(Q2(0, 0, Fr(-1, 3)))})
    printed.append(("Qmid Fbar^dd", Qm("Fbd", K), t4))
    for nm in ("phi", "psi-d", "Fd", "phibd"):
        printed.append((f"Qmid {nm} = 0", Qm(nm, K), {}))
    # vector rows of eq:Qmid-vector (selected)
    tc = {}
    for ad in range(2):
        tc = lc_add(tc, lc_mul_poly(Vbis_up(1, ad), dbis(K, 0, ad).scale(-1)))
    printed.append(("Qmid c", Qm("c", K), tc))
    printed.append(("Qmid c'", Qm("cp", K), lc_scale({f"lb{SPIN[0]}d": dbis(K, 0, 0), f"lb{SPIN[1]}d": dbis(K, 0, 1)}, HALF)))
    printed.append(("Qmid D^dd", Qm("Dd", K), lc_scale({f"lb{SPIN[0]}d": dbis(K, 0, 0), f"lb{SPIN[1]}d": dbis(K, 0, 1)}, Q2(0, Fr(-1, 2)))))
    printed.append(("Qmid lambda_+", Qm("lam+", K), lc_scale({f"lb{SPIN[0]}d": dbis(K, 0, 0), f"lb{SPIN[1]}d": dbis(K, 0, 1)}, I_)))
    for nm in ("lam-", "lb+d", "lb-d", "cd", "Bpd"):
        printed.append((f"Qmid {nm} = 0", Qm(nm, K), {}))
    tcpd = {"Bpd": ksq(K).scale(-1)}
    printed.append(("Qmid c'^dd", Qm("cpd", K), tcpd))
    bad = {}
    for nm, got, want in printed:
        if not lc_eq(got, want):
            bad[nm] = {"engine": show(got), "printed": show(want)}
    record("E printed rows of eq:Qmid-chiral / eq:Qmid-vector (21 rows)", not bad, bad)

    # F: propagators
    Gs = QGF_cov(1)
    D_ = lambda c: Poly.const(c)
    kk = lambda i, c=1: K[i].scale(c)
    table = []
    # <V_mu V_nu> = delta ; <V_mu D> = -sigma k_mu ; <V B'> = -i k_mu ; <D D> = -k^2 ; <c c'> = +1 ; <c V^{mu dd}> = +i k^mu
    for mu in range(4):
        for nu in range(4):
            table.append((f"V{mu}", f"V{nu}", D_(1) if mu == nu else Poly()))
        table.append((f"V{mu}", "D", kk(mu, -1)))
        table.append((f"V{mu}", "Bp", kk(mu, -I_)))
        table.append(("c", f"V{mu}d", kk(mu, I_)))
        table.append((f"V{mu}", "cpd", Poly()))
    table += [("D", "D", ksq(K).scale(-1)), ("c", "cp", D_(1)), ("cp", "c", D_(-1)), ("c", "Dd", D_(-I_)),
              ("c", "Bpd", Poly()), ("Bp", "cpd", ksq(K)), ("phi", "phib", D_(1)), ("F", "Fb", ksq(K).scale(-1))]
    for a in range(2):
        for bd in range(2):
            table.append((f"lam{SPIN[a]}", f"lb{SPIN[bd]}", dbis(K, a, bd).scale(-I_)))
            table.append((f"psi{SPIN[a]}", f"psib{SPIN[bd]}", dbis(K, a, bd).scale(-I_)))
    bad = {}
    for u, v, want in table:
        got = prop_numerator(Gs, u, v, K)
        if not (got - want).iszero():
            bad[f"<{u} {v}>"] = {"engine": {str(e): str(c) for e, c in got.items()},
                                 "printed": {str(e): str(c) for e, c in want.items()}}
    record("F propagator rule reproduces the printed sigma=1 table (49 entries)", not bad, bad)
    # sigma-dependent entries
    bad = {}
    for sig in (Fr(0), Fr(1, 2)):
        G = QGF_cov(sig)
        hs = Fr(1, 2) * (1 - sig * sig)
        for mu in range(4):
            for (u, v, want) in ((f"V{mu}", "D", kk(mu, -Q2(sig))), (f"V{mu}", "cpd", kk(mu, Q2(0, -hs)))):
                got = prop_numerator(G, u, v, K)
                if not (got - want).iszero():
                    bad[f"sigma={sig} <{u} {v}>"] = 1
        for (u, v, want) in (("c", "Dd", D_(Q2(0, -sig))), ("c", "Bpd", D_(Q2(-hs)))):
            got = prop_numerator(G, u, v, K)
            if not (got - want).iszero():
                bad[f"sigma={sig} <{u} {v}>"] = 1
    record("F sigma-dependent printed entries (sigma = 0, 1/2)", not bad, bad)

    # graded symmetry and the BV identity for every gauge
    fam_t = family_op("t", ops)
    fam_tp = family_op("tp", ops)
    gauges = {"Qstd": ops["Qstd"], "Qmid": ops["Qmid"], "Qsplit": ops["Qsplit"], "QGF_t0(t)": fam_t,
              "QGF_1tp(t')": fam_tp, "QGF_cov(0)": QGF_cov(0)}
    mK = [x.scale(-1) for x in K]
    for gname, G in gauges.items():
        Nmat = {}
        for u in ALL:
            img = G(u, mK)
            for cv, c in img.items():
                v = conj(cv)
                Nmat[(u, v)] = prop_numerator(G, u, v, K)
        badsym = {}
        for (u, v), N in Nmat.items():
            # <v(-k) u(k)> = (-1)^{|u||v|} <u(k) v(-k)>
            Nr = prop_numerator(G, v, u, K)
            sgn = -1 if (par(u) * par(v)) % 2 else 1
            Nflip = Poly()
            for e, c in N.items():
                deg = sum(e[:4])
                Nflip[e] = c * (sgn * (-1) ** deg)
            if not (Nr - Nflip).iszero():
                badsym[f"{u},{v}"] = 1
        record(f"F graded symmetry of P[{gname}]", not badsym, sorted(badsym)[:20])
        # BV identity: N(Qa, b) + (-1)^|a| N(a, Qb) = c omega(a,b) k^2   (a at -k, b at +k)
        cvals = set()
        badbv = {}

        def Nlc(A, b):           # <A(-k) b(k)> for an LC A at momentum -k
            tot = Poly()
            for L, c in A.items():
                tot = tot + c * prop_numerator(G, L, b, K)
            return tot

        def Nlc2(a, B):          # <a(-k) B(k)>
            tot = Poly()
            for L, c in B.items():
                tot = tot + c * prop_numerator(G, a, L, K)
            return tot
        for a in ALL:
            Qa = Q(a, mK)
            for b in ALL:
                Qb = Q(b, K)
                lhs = Nlc(Qa, b) + Nlc2(a, Qb).scale(-1 if par(a) else 1)
                w = omega(a, b)
                if w.iszero():
                    if not lhs.iszero():
                        badbv[f"{a},{b}"] = {str(e): str(c) for e, c in lhs.items()}
                else:
                    # lhs / (w k^2) must be a constant
                    ratio = None
                    k2 = ksq(K).scale(w)
                    # compare lhs with c * k2 for c from the leading coefficient
                    e0 = next(iter(k2))
                    c = lhs.get(e0, ZERO) / k2[e0]
                    if not (lhs - k2.scale(c)).iszero():
                        badbv[f"{a},{b}"] = {str(e): str(cc) for e, cc in lhs.items()}
                    else:
                        cvals.add(str(c * (-1 if par(a) else 1)))
        ok = (not badbv) and cvals == {"1"}
        if gname == "QGF_cov(0)":
            ok = not ok      # expected to fail: [dsusy, Q_LF] != 0, the free differential of S(xi_0) is Q_BV + dsusy
        record(f"F <Q(ab)> = (-1)^|a| {{a,b}} (K_eps - K_L), i.e. [Q_BV+dsusy, d_P] = Delta_L - Delta_eps with "
               f"Delta(ab) = (-1)^|a| {{a,b}}, for P[{gname}]" + (" (expected FAIL at sigma=0)" if gname == "QGF_cov(0)" else ""), ok,
               {"bad": dict(list(badbv.items())[:10]), "c_values": sorted(cvals)})
    RES["_elapsed_s"] = round(time.time() - t0, 1)
    (OUT / "checks_operators.json").write_text(json.dumps(RES, indent=1, default=str))
    nfail = sum(1 for k, v in RES.items() if isinstance(v, dict) and not v["ok"])
    print(f"{len(RES) - 1} checks, {nfail} failed, {RES['_elapsed_s']} s")


if __name__ == "__main__":
    check_all()
