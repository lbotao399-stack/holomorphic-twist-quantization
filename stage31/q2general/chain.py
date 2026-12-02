#!/usr/bin/env python3
"""Stage 31 / q2general: the fan chain B_n = S_{X_0} M S_{X_1} M ... M S_{X_n} with general tensors (numeric engine).

Twisted zero-form letters (published (2.3)-(2.5)):  c^A (odd), b_A (even), gamma_I (even), beta^I (odd).
  Q_0 c^A     = -(g/2) C^A_{BC} c^B c^C
  Q_0 gamma_I = -i g c^A (t_A)^J_I gamma_J
  Q_0 beta^I  =  i g c^A (t_A)^I_J beta^J - dWbar/dgamma_I          (Wbar = Wbar^{IJK} g_I g_J g_K / 6 + mass + linear)
  Q_0 b_A     = -g C^B_{AC} c^C b_B - i g (t_A)^J_I gamma_J beta^I
S_X is the graded second derivative of the bilinear part of Q_0 X:
  (S_X)_{E U} := d_L/dE d_R/dU (Q_0 X),   so  Q_0 X|_bilinear = 1/2 sum_{E,U} (S_X)_{EU} E U,  (S_X)_{UE} = (-1)^{|E||U|}(S_X)_{EU}.
Mass and linear terms of Wbar give Q_0 beta a part of letter degree 1 and 0: no bilinear part, no S entry (they are
2- and 1-valent vertices, excluded from every fan by form degree; see README section 3c).
M_{UV} pairs conjugate letters, M_{(c,A)(b,B)} = m_cb delta^A_B etc.; the four constants are fixed in check_n1.py by
eq:all-16-general.  Arrays: S[X][(E,U)] has axes (x, e, u); chain(...)[(E,E')] has axes (x_0, ..., x_n, e, e').

Physical letters (article dictionary, prop:bps-letter-dict, cor:physn):
  phibar_I = gamma_I,  psihat^I = i sqrt2 beta^I,  c = c,  and
    convention "C111" (current article):   fhat_A := kappa_AB fhat^B = -4 b_A,  d_{+a} c = -2 lambdabar_a;
    convention "preC111" (earlier article): fhat_A = 4 b_A,  d_{+a} c = 2 lambdabar_a.

Sign convention switch (comment C111 of the author: s_BRST V_mu^A = -(nabla_mu c)^A, delta_gauge phi = +i g c^A t_A phi).
C111 is the involution (c, c^dagger, c', c'^dagger, B', B'^dagger) -> -(...) and (c_hol, b) -> -(c_hol, b) applied to the
earlier ("preC111") article.  In twisted letters the C111 article differential is the published (2.5) as printed; the
physical letters fhat, phibar, psihat are unchanged and c flips, so every physical tensor entry (S_X, M, B_n, the one-loop
kernel) with an odd total number of c letters among its inputs and outputs flips sign.  Select with the environment
variable Q2_SIGNS in {C111 (default), preC111}; output files of the preC111 convention carry the suffix _preC111.

Convention "C135" (comment C135 of the author, 2026-12-02: nabla_mu = d_mu - i g V_mu, s_BRST V = -(nabla c),
delta_gauge phi = -i g c t phi, s c = +(g/2) C c c) is C111 with g -> -g in every formula: the dictionary (fhat_A = -4 b_A,
d_{+a} c = -2 lambdabar_a) and the pairing M are those of C111, every tensor entry odd in g flips, entries even in g
(g^2, g^2 Wbar, Wbar) are unchanged.  Q2_SIGNS=C135 writes output files with the suffix _C135.
"""
import itertools
import os
import numpy as np

CONVENTION = os.environ.get("Q2_SIGNS", "C111")
if CONVENTION not in ("C111", "preC111", "C135"):
    raise ValueError("Q2_SIGNS must be C111, preC111 or C135")
SUFFIX = {"C111": "", "preC111": "_preC111", "C135": "_C135"}[CONVENTION]

TW = ["c", "b", "g", "be"]                       # twisted letters: c, b, gamma, beta
PH = ["c", "f", "phib", "psi"]                    # physical letters: c, fhat_A, phibar_I, psihat^I
PH2TW = dict(zip(PH, TW))
TW2PH = dict(zip(TW, PH))
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}
PAR_PH = {p: PAR[PH2TW[p]] for p in PH}
SCALE = {"c": 1.0, "b": (4.0 if CONVENTION == "preC111" else -4.0), "g": 1.0,
         "be": 1j * np.sqrt(2)}                         # X_phys = SCALE[X_tw] * X_tw
CONJ = {"c": "b", "b": "c", "g": "be", "be": "g"}


def dims(th):
    dg, dR = th["C"].shape[0], th["t"].shape[1]
    return {"c": dg, "b": dg, "g": dR, "be": dR}


def build_S(th, g=1.0, wbar_scale=1.0, convention="article"):
    """convention 'article': the article's physical s_4 read in twisted letters, in the convention CONVENTION.
      C111:    s c^A = -(g/2) C^A_{BC} c^B c^C,  s phibar_I = -i g c^A phibar_J (t_A)^J_I,
               s psihat^I = +i g c^A (t_A)^I_J psihat^J - i sqrt2 d^I Wbar,
               s fhat_A = -g C^E_{AB} c^B fhat_E + 2 sqrt2 g phibar_J (t_A)^J_I psihat^I;
               with fhat_A = -4 b_A this is the published (2.5) as printed.
      preC111: s c^A = +(g/2) C c c, s phibar_I = +i g c phibar t, s psihat^I = -i g c t psihat - i sqrt2 d Wbar,
               s fhat_A = +g C^E_{AB} c^B fhat_E + 2 sqrt2 g phibar t psihat; with fhat_A = 4 b_A this is the
               published (2.5) with g -> -g (Wbar unchanged).
    convention 'published': (2.5) as printed; 'C111' / 'preC111' select a convention explicitly."""
    if convention == "article":
        convention = CONVENTION
    if convention in ("preC111", "C135"):
        g = -g          # preC111: (2.5) with g -> -g and fhat = 4 b;  C135: C111 with g -> -g, fhat = -4 b
    elif convention not in ("C111", "published"):
        raise ValueError(convention)
    C, t, W = th["C"], th["t"], th["W"] * wbar_scale
    tt = np.einsum("aji->aij", t)               # tt[A, I, J] = (t_A)^J_I
    S = {X: {} for X in TW}
    # Q_0 c^A = -(g/2) C^A_{DE} c^D c^E  ->  S_{(c,D)(c,E)} = -g C^A_{DE}
    S["c"][("c", "c")] = -g * C
    # Q_0 gamma_I = -i g c^A (t_A)^J_I gamma_J:  monomial c^A gamma_J, coefficient -i g (t_A)^J_I
    S["g"][("c", "g")] = -1j * g * np.einsum("aij->iaj", tt)                   # [I, A, J]
    S["g"][("g", "c")] = -1j * g * np.einsum("aij->ija", tt)                   # (-1)^{|c||g|} = +1
    # Q_0 beta^I = i g c^A (t_A)^I_J beta^J - 1/2 Wbar^{IJK} gamma_J gamma_K - ...
    S["be"][("c", "be")] = 1j * g * np.einsum("aij->iaj", t)                   # [I, A, J], (t_A)^I_J
    S["be"][("be", "c")] = -1j * g * np.einsum("aij->ija", t)                  # (-1)^{|c||be|} = -1
    S["be"][("g", "g")] = -W                                                    # [I, J, K]
    # Q_0 b_A = -g C^B_{AC} c^C b_B - i g (t_A)^J_I gamma_J beta^I
    S["b"][("c", "b")] = -g * np.einsum("bac->acb", C)                         # [A, C, B] = -g C^B_{AC}
    S["b"][("b", "c")] = -g * np.einsum("bac->abc", C)                         # [A, B, C]
    S["b"][("g", "be")] = -1j * g * np.einsum("aji->aji", t)                   # [A, J, I] = (t_A)^J_I
    S["b"][("be", "g")] = -1j * g * np.einsum("aji->aij", t)                   # [A, I, J]
    return S


def build_M(m):
    """m: dict with keys ('c','b'), ('b','c'), ('g','be'), ('be','g') -> number"""
    return dict(m)


def chain(word, S, M):
    """word: tuple of twisted letters (X_0, ..., X_n). Returns dict (E, E') -> array (x_0..x_n, e, e')."""
    cur = {k: v.copy() for k, v in S[word[0]].items()}
    for X in word[1:]:
        nxt = {}
        for (E, U), A in cur.items():
            V = CONJ[U]
            mUV = M.get((U, V), 0)
            if mUV == 0:
                continue
            for (V2, U2), B in S[X].items():
                if V2 != V:
                    continue
                # A: (..., e, u), B: (x, v=u, u2) -> (..., x, e, u2)
                R = mUV * np.einsum("...eu,xuw->...xew", A, B)
                key = (E, U2)
                nxt[key] = nxt.get(key, 0) + R
        cur = nxt
    return cur


def to_physical(word_tw, Bdict):
    """B^phys(X_0..X_n)_{E E'} = prod SCALE[X_r] * B^tw / (SCALE[E] SCALE[E'])"""
    pre = np.prod([SCALE[x] for x in word_tw])
    return {(TW2PH[E], TW2PH[Ep]): pre * A / (SCALE[E] * SCALE[Ep]) for (E, Ep), A in Bdict.items()}


def chain_physical(word_ph, S, M):
    w = tuple(PH2TW[x] for x in word_ph)
    return to_physical(w, chain(w, S, M))


# --------------------------------------------------------------------------- eq:all-16-general (article ch03)
def all16_general(th, g=1.0):
    """eq:all-16-general in the convention CONVENTION (dispatcher)."""
    if CONVENTION == "C135":
        return all16_general_C111(th, -g)
    return all16_general_C111(th, g) if CONVENTION == "C111" else all16_general_preC111(th, g)


def n_c(*letters):
    return sum(1 for X in letters if X == "c")


def involution(K):
    """the C111 involution on a physical-letter kernel (X, Y) -> (E, E') -> array: flip every entry with an odd total
    number of c letters among inputs and outputs."""
    return {(X, Y): {(E, Ep): ((-1) ** n_c(X, Y, E, Ep)) * A for (E, Ep), A in d.items()} for (X, Y), d in K.items()}


def all16_general_C111(th, g=1.0):
    """eq:all-16-general as printed in the C111 article (source_new/sec3_dr_oneloop.tex, Theorem thm:bmhv-general),
    transcribed directly (not derived from the preC111 version): coefficient of
    (d_{+a} E|_{x_1})(d_+^a E'|_{x_2}) in 32 pi^2 s_1[X(x') Y(x'')]; physical letters, fhat lower index."""
    C, t, W = th["C"], th["t"], th["W"]
    s2 = np.sqrt(2)
    i = 1j
    K = {}
    # (phib_I, psi^J) -> i sqrt2 g^2 (t_C)^K_I (t_E)^J_K  c^C c^E
    K[("phib", "psi")] = {("c", "c"): i * s2 * g**2 * np.einsum("cki,ejk->ijce", t, t)}
    # (psi^I, phib_J) -> i sqrt2 g^2 (t_C)^I_K (t_E)^K_J  c^C c^E
    K[("psi", "phib")] = {("c", "c"): i * s2 * g**2 * np.einsum("cik,ekj->ijce", t, t)}
    # (c^A, fhat_B) -> -4 g^2 C^A_{FC} C^F_{BE} c^C c^E
    K[("c", "f")] = {("c", "c"): -4 * g**2 * np.einsum("afc,fbe->abce", C, C)}
    # (fhat_A, c^B) -> -4 g^2 C^F_{AC} C^B_{FE} c^C c^E
    K[("f", "c")] = {("c", "c"): -4 * g**2 * np.einsum("fac,bfe->abce", C, C)}
    # (phib_I, fhat_B) -> -4 g^2 (t_E)^L_I (t_B)^K_L c^E phib_K + 4 i g^2 (t_F)^K_I C^F_{BE} phib_K c^E
    K[("phib", "f")] = {("c", "phib"): -4 * g**2 * np.einsum("eli,bkl->ibek", t, t),
                        ("phib", "c"): 4 * i * g**2 * np.einsum("fki,fbe->ibke", t, C)}
    # (fhat_A, phib_J) -> -4 i g^2 C^F_{AE} (t_F)^K_J c^E phib_K + 4 g^2 (t_A)^K_L (t_E)^L_J phib_K c^E
    K[("f", "phib")] = {("c", "phib"): -4 * i * g**2 * np.einsum("fae,fkj->ajek", C, t),
                        ("phib", "c"): 4 * g**2 * np.einsum("akl,elj->ajke", t, t)}
    # (psi^I, fhat_B) -> -4 g^2 (t_E)^I_L (t_B)^L_K c^E psi^K + 4 i g^2 (t_F)^I_K C^F_{BE} psi^K c^E
    #                    - 4 sqrt2 g Wbar^{IKM} (t_B)^L_M phib_K phib_L
    K[("psi", "f")] = {("c", "psi"): -4 * g**2 * np.einsum("eil,blk->ibek", t, t),
                       ("psi", "c"): 4 * i * g**2 * np.einsum("fik,fbe->ibke", t, C),
                       ("phib", "phib"): -4 * s2 * g * np.einsum("ikm,blm->ibkl", W, t)}
    # (fhat_A, psi^J) -> 4 i g^2 C^F_{AE} (t_F)^J_K c^E psi^K - 4 g^2 (t_A)^L_K (t_E)^J_L psi^K c^E
    #                    + 4 sqrt2 g (t_A)^K_M Wbar^{MJL} phib_K phib_L
    K[("f", "psi")] = {("c", "psi"): 4 * i * g**2 * np.einsum("fae,fjk->ajek", C, t),
                       ("psi", "c"): -4 * g**2 * np.einsum("alk,ejl->ajke", t, t),
                       ("phib", "phib"): 4 * s2 * g * np.einsum("akm,mjl->ajkl", t, W)}
    # (psi^I, psi^J) -> 2 i g (t_E)^I_M Wbar^{MJK} c^E phib_K + 2 i g Wbar^{IKM} (t_E)^J_M phib_K c^E
    K[("psi", "psi")] = {("c", "phib"): 2 * i * g * np.einsum("eim,mjk->ijek", t, W),
                         ("phib", "c"): 2 * i * g * np.einsum("ikm,ejm->ijke", W, t)}
    # (fhat_A, fhat_B) -> 4 g^2 C^E_{AF} C^F_{BG} fhat_E c^G - 4 g^2 C^F_{AE} C^G_{BF} c^E fhat_G
    #                     - 8 sqrt2 i g^2 (t_A)^M_K (t_B)^L_M psi^K phib_L + 8 sqrt2 i g^2 (t_A)^K_M (t_B)^M_L phib_K psi^L
    K[("f", "f")] = {("f", "c"): 4 * g**2 * np.einsum("eaf,fbg->abeg", C, C),
                     ("c", "f"): -4 * g**2 * np.einsum("fae,gbf->abeg", C, C),
                     ("psi", "phib"): -8 * s2 * i * g**2 * np.einsum("amk,blm->abkl", t, t),
                     ("phib", "psi"): 8 * s2 * i * g**2 * np.einsum("akm,bml->abkl", t, t)}
    for X, Y in [("c", "c"), ("c", "phib"), ("phib", "c"), ("c", "psi"), ("psi", "c"), ("phib", "phib")]:
        K[(X, Y)] = {}
    return K


def all16_general_preC111(th, g=1.0):
    """The preC111 article's one-loop kernel: dict (X, Y) -> dict (E, E') -> array (x, y, e, e') of the coefficient of
    (d_{+a} E)(x_1) (d_+^a E')(x_2) inside (1/32 pi^2) int_triangle; physical letters, fhat lower index."""
    C, t, W = th["C"], th["t"], th["W"]
    s2 = np.sqrt(2)
    i = 1j
    K = {}
    # s1[phib_I psi^J] = i sqrt2 g^2 (t_C)^K_I (t_E)^J_K  c^C c^E
    K[("phib", "psi")] = {("c", "c"): i * s2 * g**2 * np.einsum("cki,ejk->ijce", t, t)}
    # s1[psi^I phib_J] = i sqrt2 g^2 (t_C)^I_K (t_E)^K_J  c^C c^E
    K[("psi", "phib")] = {("c", "c"): i * s2 * g**2 * np.einsum("cik,ekj->ijce", t, t)}
    # s1[c^A fhat_B] = 4 g^2 C^A_{FC} C^F_{BE} c^C c^E
    K[("c", "f")] = {("c", "c"): 4 * g**2 * np.einsum("afc,fbe->abce", C, C)}
    # s1[fhat_A c^B] = 4 g^2 C^F_{AC} C^B_{FE} c^C c^E
    K[("f", "c")] = {("c", "c"): 4 * g**2 * np.einsum("fac,bfe->abce", C, C)}
    # s1[phib_I fhat_B] = 4 g^2 (t_E)^L_I (t_B)^K_L c^E phib_K - 4 i g^2 (t_F)^K_I C^F_{BE} phib_K c^E
    K[("phib", "f")] = {("c", "phib"): 4 * g**2 * np.einsum("eli,bkl->ibek", t, t),
                        ("phib", "c"): -4 * i * g**2 * np.einsum("fki,fbe->ibke", t, C)}
    # s1[fhat_A phib_J] = 4 i g^2 C^F_{AE} (t_F)^K_J c^E phib_K - 4 g^2 (t_A)^K_L (t_E)^L_J phib_K c^E
    K[("f", "phib")] = {("c", "phib"): 4 * i * g**2 * np.einsum("fae,fkj->ajek", C, t),
                        ("phib", "c"): -4 * g**2 * np.einsum("akl,elj->ajke", t, t)}
    # s1[psi^I fhat_B] = 4 g^2 (t_E)^I_L (t_B)^L_K c^E psi^K - 4 i g^2 (t_F)^I_K C^F_{BE} psi^K c^E
    #                    - 4 sqrt2 g Wbar^{IKM} (t_B)^L_M phib_K phib_L
    K[("psi", "f")] = {("c", "psi"): 4 * g**2 * np.einsum("eil,blk->ibek", t, t),
                       ("psi", "c"): -4 * i * g**2 * np.einsum("fik,fbe->ibke", t, C),
                       ("phib", "phib"): -4 * s2 * g * np.einsum("ikm,blm->ibkl", W, t)}
    # s1[fhat_A psi^J] = -4 i g^2 C^F_{AE} (t_F)^J_K c^E psi^K + 4 g^2 (t_A)^L_K (t_E)^J_L psi^K c^E
    #                    + 4 sqrt2 g (t_A)^K_M Wbar^{MJL} phib_K phib_L
    K[("f", "psi")] = {("c", "psi"): -4 * i * g**2 * np.einsum("fae,fjk->ajek", C, t),
                       ("psi", "c"): 4 * g**2 * np.einsum("alk,ejl->ajke", t, t),
                       ("phib", "phib"): 4 * s2 * g * np.einsum("akm,mjl->ajkl", t, W)}
    # s1[psi^I psi^J] = -2 i g (t_E)^I_M Wbar^{MJK} c^E phib_K - 2 i g Wbar^{IKM} (t_E)^J_M phib_K c^E
    K[("psi", "psi")] = {("c", "phib"): -2 * i * g * np.einsum("eim,mjk->ijek", t, W),
                         ("phib", "c"): -2 * i * g * np.einsum("ikm,ejm->ijke", W, t)}
    # s1[fhat_A fhat_B] = -4 g^2 C^E_{AF} C^F_{BG} fhat_E c^G + 4 g^2 C^F_{AE} C^G_{BF} c^E fhat_G
    #                     - 8 sqrt2 i g^2 (t_A)^M_K (t_B)^L_M psi^K phib_L + 8 sqrt2 i g^2 (t_A)^K_M (t_B)^M_L phib_K psi^L
    K[("f", "f")] = {("f", "c"): -4 * g**2 * np.einsum("eaf,fbg->abeg", C, C),
                     ("c", "f"): 4 * g**2 * np.einsum("fae,gbf->abeg", C, C),
                     ("psi", "phib"): -8 * s2 * i * g**2 * np.einsum("amk,blm->abkl", t, t),
                     ("phib", "psi"): 8 * s2 * i * g**2 * np.einsum("akm,bml->abkl", t, t)}
    for X, Y in [("c", "c"), ("c", "phib"), ("phib", "c"), ("c", "psi"), ("psi", "c"), ("phib", "phib")]:
        K[(X, Y)] = {}
    return K


# The one-loop pairing fixed by eq:all-16-general (check_n1.py), in twisted letters, the same in both conventions
# (c and b flip together):
#   M_{c b} = -1, M_{b c} = +1, M_{gamma beta} = -1, M_{beta gamma} = +1   (times delta of the indices)
# in physical letters M^phys_{UV} = SCALE_U SCALE_V M_{UV}:
#   C111:    M_{c fhat} = +4, M_{fhat c} = -4, M_{phibar psihat} = -i sqrt2, M_{psihat phibar} = +i sqrt2;
#   preC111: M_{c fhat} = -4, M_{fhat c} = +4, M_{phibar psihat} = -i sqrt2, M_{psihat phibar} = +i sqrt2.
M_EXACT = {("c", "b"): -1.0, ("b", "c"): 1.0, ("g", "be"): -1.0, ("be", "g"): 1.0}
