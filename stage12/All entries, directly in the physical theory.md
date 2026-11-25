# Every entry of $Q_1$, computed directly in the physical theory

Stage 10 derived the table of $Q_1^{\rm phys}$ through the transfer; Stage 11 checked the Konishi entry in a background vector multiplet. This stage computes every entry in the full physical theory, with a dynamical gauge multiplet.

## Result

For all sixteen ordered pairs of letters, and for the letters carrying up to two holomorphic derivatives, the one-loop supercharge computed in the physical theory has the class stated in Theorem 23. Nothing was adjusted.

| pair | direct, physical theory | Theorem 23 (through the transfer) |
|---|---|---|
| $\bar\phi\,\psi_1$, $\psi_1\,\bar\phi$ | $-cc$ | $-cc$ |
| $c\,f$, $f\,c$ | $-i\,cc$ | $-i\,cc$ |
| $\bar\phi\,f$, $f\,\bar\phi$ | $-i\,c\bar\phi+i\,\bar\phi c$ | $-i\,c\bar\phi+i\,\bar\phi c$ |
| $f\,f$ | $-i\,cf+i\,fc-\bar\phi\psi_1+\psi_1\bar\phi$ | the same |
| $f\,\psi_1$, $\psi_1\,f$ | $-i(c\psi_1+\psi_1c)+i\lambda\,\bar\phi\bar\phi$ | the same |
| $\psi_1\,\psi_1$ | $\lambda(-c\bar\phi+\bar\phi c)$ | the same |
| $cc$, $c\bar\phi$, $\bar\phi c$, $\bar\phi\bar\phi$, $c\psi_1$, $\psi_1c$ | $0$ | $0$ |

Rule: $\operatorname{tr}(\cdots XY\cdots)\mapsto\frac{N}{16\pi^2}\int_{s\le t}\epsilon^{ij}\operatorname{tr}(\cdots\partial_iE_1(z_s)\,\partial_jE_2(z_t)\cdots)$, ghost normalized by $Q_0c=c^2$, $\lambda$ defined by $Q_0\psi_1=[c,\psi_1]-\lambda\bar\phi^2$. In the engine's normalization of $\bar W$ one finds $\lambda=-1$; the comparison uses the value read from the classical differential.

## The physical theory used

$\mathcal N=1$ super Yang–Mills with one adjoint chiral multiplet and cubic superpotentials $W$, $\bar W$, matrix-valued fields, twisted at $\xi_0$, in the gauge $\Psi=\operatorname{tr}c'(\partial\!\cdot\!V+iD)$. Forty coordinates per momentum mode: $V_\mu,\lambda,\bar\lambda,D,c,c',B$, $\phi,\psi,F,\bar\phi,\bar\psi,\bar F$ and their antifields. All 28 cubic coefficients are solved from the master equation. A colour-ordered cubic vertex in the gauge-fixed frame has 468 terms; 219 of them carry an antifield. Loop and external momenta are symbolic.

## What is computed

For a pair of letters $X,Y$ the operator is $O=\sigma(Y)\,R\,\sigma(X)$: the closed linear representatives, antifields included ($\sigma(b)=\lambda_2^++f(V)$, $\sigma(\beta)=\tfrac12(\psi_1+\bar F^+)$), and a spectator $R$ that fixes the colour ordering.

**The defect.** The one-loop supercharge on the bare operator is the sum over the position of the marked edge of the triangles through $O$ and two cubic vertices: marked edge $e^{-\varepsilon k^2}-1$, the other two edges the propagator of the gauge $q^2H_0^{-1}$ with $\int_\varepsilon^L$. Every field runs in the loop.

**What else could contribute, and does not.**

- Bubbles with a quartic vertex: the marked edge needs an antifield leg, and the quartic vertices ($[V,V]^2$, seagull) have none.
- The single-leg defect (operator and one cubic vertex): its numerators vanish identically, for every pair.
- Power divergences $1/\varepsilon$: absent, in every component.
- Logarithms of $\varepsilon/L$: absent. The parameter integrals are $\int_1^\infty\!\!\int_1^\infty t^is^j[(1+t+s)^{-m}-(t+s)^{-m}]$ and $\int_1^\infty\!\!\int_1^\infty t^is^j(1+t+s)^{-m}$, which converge; closed forms in `integrals.py`.

**The classical dressing of the letters.** The transferred operator is $\sigma_{\rm cl}(Y)R\,\sigma_{\rm cl}(X)$ with $\sigma_{\rm cl}=\sigma-H_2Q_0^{(2)}\sigma+\dots$, and $\rho_{\rm cl}=\rho-\rho\rho\,Q_0^{(2)}h'+\dots$. At two external legs the extra one-loop terms are: the bubble of $\sigma^{(2)}(X)$ with $\sigma(Y)$, the same with $X\leftrightarrow Y$, and $\rho^{(2)}$ of the single-leg defect. All three vanish identically (their numerators are zero), on and off the cone.

## Three checks on each result

1. **Ward identity.** With all external legs and general momenta, $Q^{\rm lin}(\text{result})=0$ exactly, for the rational part and for the part multiplying $\log\tfrac32$ separately.
2. **Class.** Apply $\rho$ to the external legs and put the external momenta on the cone $w=0$. The result is $n\cdot\tfrac12\epsilon^{ij}v^B_iv^C_j$ on pairs of letters with constant $n$, equal to the holomorphic computation in the same engine (vertices projected to $\mathcal E_{\rm hol}$, gauge $\bar\partial^*$) and to Theorem 22. The part multiplying $\log\tfrac32$ has no class.
3. **Derivatives.** With $\partial_k$ on $X$, on $Y$, or two derivatives in any position (twelve patterns), physical $=$ holomorphic as polynomials, and both equal $n\,\epsilon^{ij}v^B_iv^C_j\int_{s\le t}\prod[(1-s)v^B+(1-t)v^C]\prod[sv^B+tv^C]$, the segment integral of Theorem 22.

The chiral superpotential $W$ switched on changes no class.

## How the physical side looks

| pair | components | with antifield leg | carrying $\log\frac32$ | terms | counterterm (components) |
|---|---|---|---|---|---|
| $c,b$ and $b,c$ | 7 | 0 | 7 | 16 | 8 + 12 |
| $g,b$ and $b,g$ | 6 | 0 | 6 | 24 | 8 + 8 |
| $g,\beta$ and $\beta,g$ | 4 | 0 | 4 | 8 | 8 + 8 |
| $b,\beta$ and $\beta,b$ | 13 | 6 | 10 | 72 | 16 + 16 |
| $\beta,\beta$ | 6 | 0 | 4 | 32 | 8 + 8 |
| $b,b$ | 34 | 8 | 30 | 496 | 24 + 24 |

Letters in the minimal basis: $c$, $b$ (class of $\lambda_2^+$, i.e. $f$), $g=\bar\phi$, $\beta$ (class of $\psi_1$). External legs that occur: $c,\bar\lambda,\bar\phi,\psi_1,V_\mu$ and the antifields $\lambda_2^+,\bar F^+$. The answer in the table of the Result has one to four terms; the raw answer has up to 34 components and depends on the regulator through $\log\tfrac32$ in most of them.

**Counterterms.** The raw result and the table differ by an exact term, and the primitive is explicit:

$$
\text{raw}=\sigma\sigma\,\rho\rho(\text{raw})+Q^{\rm lin}\big(H_2\,\text{raw}\big),\qquad H_2=\tfrac12\big(h'_1+h'_2+\Pi_1h'_2+h'_1\Pi_2\big),
$$

checked exactly for every pair. $H_2(\text{raw})$ is a finite counterterm of the composite operator; the last column counts its components (rational part + $\log\tfrac32$ part).

## Why one table exists although the physical side depends on choices

Renormalized operators are defined up to a finite linear map $Z$ (operator mixing, including regulator-dependent constants), and the action up to finite counterterms. They change $Q_1$ by $[Q_0,Z]$. Three facts make the table well defined.

- The divergent counterterms of the action and of the operators do not enter the class: the defect of the bare operator is already finite, so their contributions cancel among themselves up to exact terms.
- A change $[Q^{\rm lin},Z]$ is exact on closed operators.
- A change $[Q_0^{(2)},Z^{(2\to1)}]$ would alter the bilinear symbol, but no operator maps a pair of letters to a single field with the same weight, degree and $SU(2)'\times U(1)'$ quantum numbers; and the single-leg defect is zero.

So the bilinear symbol of $Q_1$ on letters, modulo exact terms, is independent of the scheme, and it is what both computations give.

## Checks

| File | What |
|---|---|
| `phys.py` | the engine: theory, couplings from the master equation, symbolic modes, contractions |
| `integrals.py` | closed forms of the parameter integrals (confirmed numerically); local parts for any numerator |
| `entries.py class` | sixteen pairs, both sides, classes; the dressing terms |
| `entries.py raw` | sixteen pairs, physical side, all legs, general momenta: Ward identity, class, counterterm, power divergences |
| `entries.py deriv` | twelve derivative patterns for each pair, both sides, against the segment integral |
| `compare.py` | classical $Q_0$ on letters; conversion to the letters of the article; comparison with Theorem 23; $W$ switched on |

Runtime: under two minutes in total.

## Proof boundary

Established, as exact computations: the bilinear part of the one-loop supercharge of the physical theory on every pair of letters with up to two derivatives; its Ward identity; its class; the explicit counterterm; the vanishing of the dressing terms, of the single-leg defect and of power divergences.

Not established here:

- gauge algebras other than matrix algebras, and matter other than one adjoint multiplet. The kinematic coefficients do not depend on the algebra; the colour factors are those of Theorem 22;
- the non-planar part. It is the same triangle with another colour factor;
- letters with three or more derivatives;
- terms of $Q_1O$ with three or more external legs, which complete the bilinear terms covariantly;
- $Q_2$.
