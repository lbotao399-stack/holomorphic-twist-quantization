#!/usr/bin/env python3
r"""Exhaustive graph enumerator for colour-open Konishi operator
O_{Kon,I}^J(x', x'') = \bar{\phi}_I(x') (\psi_+^J(x'') - i\sqrt{2} \bar{F}^{\ddagger J}(x''))
in general (g, R, W, \bar{W}) across \Qstd (t=0), \Qmid (t=1,t'=0), \Qsplit (t=t'=1).
"""

FIELDS = [
    "V+", "V-", "lam+", "lam-", "lambar", "D", "c", "cp", "Bp",
    "phi", "psi+", "psi-", "F", "barphi", "barpsi", "barF",
    "V+d", "V-d", "lam+d", "lam-d", "lambard", "Dd", "cd", "cpd", "Bpd",
    "phid", "psi+d", "psi-d", "Fd", "barphid", "barpsid", "barFd",
]

BASE_PAIR = {
    "V+": "V+d", "V-": "V-d", "lam+": "lam+d", "lam-": "lam-d", "lambar": "lambard",
    "D": "Dd", "c": "cd", "cp": "cpd", "Bp": "Bpd",
    "phi": "phid", "psi+": "psi+d", "psi-": "psi-d", "F": "Fd",
    "barphi": "barphid", "barpsi": "barpsid", "barF": "barFd",
}
CUT_PAIRS = set()
for k, v in BASE_PAIR.items():
    CUT_PAIRS.add((k, v))
    CUT_PAIRS.add((v, k))

PROP_PAIRS_ANY_T = [
    ("phi", "barphi"), ("psi-", "barpsi"), ("psi+", "barpsi"),
    ("barFd", "barpsi"), ("barphi", "barpsid"),
    ("F", "barF"), ("F", "psi+d"), ("psi-", "phid"),
    ("V+", "V-"), ("lam-", "lambar"), ("lam+", "lambar"),
    ("c", "cp"), ("c", "Dd"),
    ("lambar", "cp"), ("lambar", "Dd"),
    ("c", "V-d"), ("c", "V+d"),
    ("V-", "lam-d"), ("lambar", "V-d"),
    ("V+", "D"), ("V-", "D"),
    ("V+", "Bp"), ("V-", "Bp"),
    ("V+", "lam+d"), ("lambar", "V+d"),
    ("D", "D"), ("D", "lam+d"), ("Bp", "cpd"), ("lam+d", "lam+d"),
    ("D", "Bp"), ("Bp", "lam+d"),
]
PROPS = set()
for a, b in PROP_PAIRS_ANY_T:
    PROPS.add((a, b))
    PROPS.add((b, a))

VERTICES = [
    ("V3_++-", ["V+", "V+", "V-"]),
    ("V3_+--", ["V+", "V-", "V-"]),
    ("V4", ["V+", "V+", "V-", "V-"]),
    ("lambar_V+_lam-", ["lambar", "V+", "lam-"]),
    ("lambar_V-_lam+", ["lambar", "V-", "lam+"]),
    ("BV_VcVd_+", ["V+", "c", "V+d"]),
    ("BV_VcVd_-", ["V-", "c", "V-d"]),
    ("BV_VV_lam+d", ["V+", "V-", "lam+d"]),
    ("BV_VV_lam-d", ["V-", "V-", "lam-d"]),
    ("BV_c_lam+_lam+d", ["c", "lam+", "lam+d"]),
    ("BV_c_lam-_lam-d", ["c", "lam-", "lam-d"]),
    ("BV_c_lambar_lambard", ["c", "lambar", "lambard"]),
    ("BV_V-_lambar_Dd", ["V-", "lambar", "Dd"]),
    ("BV_c_D_Dd", ["c", "D", "Dd"]),
    ("BV_cc_cd", ["c", "c", "cd"]),
    ("mat_barphi_V+_phi", ["barphi", "V+", "phi"]),
    ("mat_barphi_V-_phi", ["barphi", "V-", "phi"]),
    ("mat_barphi_VV_phi", ["barphi", "V+", "V-", "phi"]),
    ("mat_barpsi_V+_psi-", ["barpsi", "V+", "psi-"]),
    ("mat_barpsi_V-_psi+", ["barpsi", "V-", "psi+"]),
    ("Yuk_barphi_lam+_psi-", ["barphi", "lam+", "psi-"]),
    ("Yuk_barphi_lam-_psi+", ["barphi", "lam-", "psi+"]),
    ("Yuk_barpsi_lambar_phi", ["barpsi", "lambar", "phi"]),
    ("mat_D_barphi_phi", ["D", "barphi", "phi"]),
    ("W_F_phi2", ["F", "phi", "phi"]),
    ("W_phi_psi+_psi-", ["phi", "psi+", "psi-"]),
    ("Wbar_barF_barphi2", ["barF", "barphi", "barphi"]),
    ("Wbar_barphi_barpsi2", ["barphi", "barpsi", "barpsi"]),
    ("BV_c_phi_phid", ["c", "phi", "phid"]),
    ("BV_c_psi+_psi+d", ["c", "psi+", "psi+d"]),
    ("BV_c_psi-_psi-d", ["c", "psi-", "psi-d"]),
    ("BV_c_F_Fd", ["c", "F", "Fd"]),
    ("BV_c_barphi_barphid", ["c", "barphi", "barphid"]),
    ("BV_c_barpsi_barpsid", ["c", "barpsi", "barpsid"]),
    ("BV_c_barF_barFd", ["c", "barF", "barFd"]),
    ("BV_susy_V-_barphi_barpsid", ["V-", "barphi", "barpsid"]),
    ("BV_susy_V-_barpsi_barFd", ["V-", "barpsi", "barFd"]),
    ("BV_susy_lam-_barphi_barFd", ["lam-", "barphi", "barFd"]),
]

OP_TERMS = [("O_psi+", ["barphi", "psi+"]), ("O_barFd", ["barphi", "barFd"])]


def can_link(a: str, b: str, is_cut: bool) -> bool:
    return (a, b) in (CUT_PAIRS if is_cut else PROPS)


def main() -> None:
    bubbles = []
    for oname, olegs in OP_TERMS:
        for vname, vlegs in VERTICES:
            for cut_edge in (1, 2):
                found = set()
                for j0 in range(len(vlegs)):
                    for j1 in range(len(vlegs)):
                        if j0 == j1:
                            continue
                        if can_link(olegs[0], vlegs[j0], cut_edge == 1) and can_link(olegs[1], vlegs[j1], cut_edge == 2):
                            ext = tuple(sorted(vlegs[k] for k in range(len(vlegs)) if k not in (j0, j1)))
                            found.add((olegs[0], vlegs[j0], olegs[1], vlegs[j1], ext))
                for item in sorted(found):
                    bubbles.append((oname, vname, cut_edge, item))
    assert len(bubbles) == 0, f"Unexpected bubbles: {bubbles}"

    triangles = []
    for oname, olegs in OP_TERMS:
        for v1name, v1legs in VERTICES:
            for v2name, v2legs in VERTICES:
                for cut_edge in (1, 2, 3):
                    found = set()
                    for a1 in range(len(v1legs)):
                        if not can_link(olegs[0], v1legs[a1], cut_edge == 1):
                            continue
                        for b1 in range(len(v1legs)):
                            if b1 == a1:
                                continue
                            for b2 in range(len(v2legs)):
                                if not can_link(v2legs[b2], olegs[1], cut_edge == 3):
                                    continue
                                for a2 in range(len(v2legs)):
                                    if a2 == b2:
                                        continue
                                    if can_link(v1legs[b1], v2legs[a2], cut_edge == 2):
                                        ext1 = tuple(sorted(v1legs[k] for k in range(len(v1legs)) if k not in (a1, b1)))
                                        ext2 = tuple(sorted(v2legs[k] for k in range(len(v2legs)) if k not in (a2, b2)))
                                        found.add((v1legs[a1], v1legs[b1], v2legs[a2], v2legs[b2], ext1, ext2))
                    for it in sorted(found):
                        triangles.append((cut_edge, oname, v1name, v2name, it))
    assert len(triangles) == 15, f"Expected 15 triangles, got {len(triangles)}"
    print(f"[PASS] 0 two-vertex bubbles and exact 15 cut triangle contractions enumerated across all (t, t', t'').")


if __name__ == "__main__":
    main()
