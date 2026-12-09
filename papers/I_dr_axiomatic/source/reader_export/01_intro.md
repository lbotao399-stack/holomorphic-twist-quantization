# 1 Introduction

A nilpotent supercharge's kernel modulo image defines the chiral and semi-chiral sectors [13,11].

In $\mathcal{N}=4$ SYM this cohomology counts $\frac{1}{16}$-BPS states relevant to black-hole microstates [14,15].

The classical transformation is the tree term.

With loop parameter $\hbar$, the supercharge is

$$
Q_\hbar = Q_0 + \hbar Q_1 + \hbar^2 Q_2 + \cdots, \tag{1.1}
$$

Loop corrections can lift classical classes, including Konishi [18,19].

The combined BRST–supersymmetry differential $s_0$ acts on local operators. Its Ward corrections $s_1, s_2, \dots$ induce $Q_1, Q_2, \dots$ on invariants modulo field equations.

The twist computes $Q_1, Q_2, \dots$ by configuration-space integrals [10, 17, 12, 21].

In BMHV ordinary Feynman graphs give the same corrections [7,5,6].

Paper II [31] computes two loops by heat kernels. Paper III [32] identifies physical and holomorphic cohomology at every order.

On Euclidean $\mathbb{R}^4$ we use $\mathrm{e}^{-S/\hbar}$ and $S = -\mathrm{i} S_{\mathrm{Lor}}$ (Appendix A).

## 1.1 Obstacles in the physical theory

(1) Gauge fixing breaks supersymmetry.

In Feynman gauge for $V_\mu$, $\delta_{\mathrm{susy}}\Psi_{\mathrm F} \neq 0$ gives the tree Ward insertion.

(2) The regulator breaks supersymmetry.

At $d = 4 - 2\varepsilon$ four-dimensional Fierz and $\gamma_5$ identities leave evanescent numerators. Multiplying $1/\varepsilon$ poles gives finite terms at $d = 4$.

(3) Composite operators need their own counterterms.

Insertions mix with gauge-variant and equation-of-motion operators.

(4) Physical operators carry covariant derivatives.

On $\mathbb{R}^4 \cong \mathbb{C}^2$ the two holomorphic directions $\dot{a} \in \{\dot{+}, \dot{-}\}$ carry $\nabla_{+\dot{a}} := \partial_{+\dot{a}} - \mathrm{i} g[V_{+\dot{a}}, -]$, with connection $V_{+\dot{a}}$.

(5) Chiral matter has no $d$-dimensional gauge symmetry.

The evanescent gauge coupling breaks chiral BRST for complex matter.

(6) Counterterms are not unique.

The Ward identities constrain the finite counterterms.

## 1.2 Results

Take compact gauge algebra with Hermitian generators $t_A$, unitary finite-dimensional matter satisfying $\operatorname{tr}(t_A\{t_B, t_C\}) = 0$, and renormalizable $W$,$\overline{W} := W^\dagger$.

Individual evaluations accompany the tables. github.com/lbotao399-stack/holomorphic-twist-quantization

> **Overview of the principal results**

• Ward identities and the quantum master equation (Section 2).

The BV master equation fixes separated variations. Scale, chiral $R$ and supersymmetry identities give three evanescent breakings.

• Restored supersymmetry at one loop (Section 3).

In pure $\mathcal{N}=1$ SYM the antifield defect fixes restoration up to a coupling shift and canonical field redefinitions.

• Composite operators (Section 4).

Uniform minimal subtraction cancels singular one-loop glueball insertions. The page differentials are scheme-independent.

Pure super Yang–Mills theory (Chapter 5 and Chapter 5A).

The one-loop action vanishes on the elementary non-BPS fields.

Simplex moments fix every allocation of holomorphic derivatives and ordered connections.

• General $\mathcal{N}=1$ gauge theories (Section 6).

Single-Majorana chiral-$\gamma_5$ vertices and the BRST defect cancel noncovariant contractions. The chiral superpotential, mass and linear terms vanish.

• One-loop superconformal transformations in $\mathcal{N}=4$ SYM (Section 7).

For $\mathfrak{psl}(4|4)$ the scaling coefficients are $0$ on $\mathbf{20}'$ and $2\gamma_{\mathcal{K}}$ on Konishi, with $\gamma_{\mathcal{K}} = \frac{3g^2N}{4\pi^2}$. The Konishi lift is $\frac{\gamma_{\mathcal{K}}}{2}$. Both bilinears obey $\{Q,S\} = D + M + R$,$\{Q,\bar{Q}\} = P$ at one loop.

• Every loop order from ordinary cuts (Section 8).

Each contribution to $\hat{s}\mathcal{O}$ has one ordinary $d$-dimensional antibracket cut.

At $n$ loops subtract lower counterterm insertions from core collision values.

Subdivergences renormalize action, operator and lower variations.

• Two-loop test on the cubic glueball (Appendix B).

At $g^3$ both three-letter colour orders reproduce the holomorphic prediction.

![Figure 1.1. Solid arrows give dependencies, the dashed arrow the common one-loop kernel.](/Users/libotao/Documents/Codex/Reader Files/twist-paper-i-dr-reader/notion-reader/figures/p1-fig-overview.png)

## 1.3 How to read this paper

§§2–4 give the Ward identity and restoring and composite counterterms. §§5–6 compute letter pairs, §7 treats $\mathcal{N}=4$, and Appendix B checks two loops.

Examples treat the glueball, differentiated letters with an external gluon, and Konishi.

Section 8 gives the cut recursion, Appendix A the conventions.
