# The bridge from the twisted theory to the original theory, for every $Q_n$, in the split gauge

Original theory: $\mathcal N=1$ super Yang–Mills with an adjoint chiral multiplet and cubic superpotentials, twisted at $\xi_0$, the 40-coordinate BV theory of Stage 12 (468-term cubic vertex, couplings solved from the master equation). Gauge-fixing operator $G_{\rm split}=\iota\,\bar\partial^*p+q^2h'$, with $[Q,G_{\rm split}]=q^2$, the same scalar heat kernel and the same cutoff as the standard gauge. Here $(\iota,p,h')$ is the splitting of Stage 1 and $\Pi=\iota p$.

## 1. Statement

**Theorem B (bare vertices).** Let $O$ be any polynomial in the letters $\bar\phi,\ \bar\lambda_{\dot a},\ \psi=\psi_1+\bar F^+,\ F=f_{12}+\lambda_2^+$ and their covariant derivatives $D_a=\partial_a+[A_a,\cdot\,]$, to all orders in the gauge field. Consider every graph of $Q_n O$ for any $n\ge0$, with:

- the cubic and quartic vertices of the original theory;
- propagators $P_{\rm split}(\varepsilon,L)$ on all lines but one, and the heat kernel on the remaining line;
- external legs projected to cohomology fields.

Each such graph equals the corresponding graph of the holomorphic theory with the operator $\iota_\infty^*O$, pointwise in the loop momenta. Here $\iota_\infty^*O$ is $O$ with $D_a\to\partial_a$, $\bar\lambda_{\dot1}\to-\tfrac i2\partial_2c$, $\bar\lambda_{\dot2}\to\tfrac i2\partial_1c$, $\bar\phi\to\gamma$, $\psi\to-\beta$, $F\to ib$. Hence
$$Q_n^{\rm phys}(O)\big|_{\rm cohomology}=Q_n^{\rm hol}\big(\iota_\infty^*O\big)\qquad\text{for every }n,$$
and $Q_n^{\rm hol}$ is the fan kernel of Li–Liu–Chang (arXiv:2611.24160, Theorem 5.1), i.e. $\kappa^n\sum B_n\int_{R_n}d^n\alpha\,d^n\beta\,(\epsilon^{ij}\partial_i\otimes\partial_j)^n$. With the covariantization of Stage 16 this is $Q_n$ of the original theory on gauge-covariant operators, with any number of covariant derivatives, all orders in $g$. The tables are [stage16/physical_tables.md](../stage16/physical_tables.md).

**What "bare" leaves out.** Counterterm vertices of the original theory are not covered (§5).

## 2. Finite facts used (machine-checked unless stated)

| | fact | where |
|---|---|---|
| (T) | Every term of the cubic vertex has **at most one** leg of contact type. Contact types are the 15 coordinates on which a contact line can end: $B,D,F,\bar F,V_\mu^+,c'^+,\lambda_1^+,\bar\lambda_{\dot1},\bar\lambda_{\dot2},\phi^+,\psi_1^+,\psi_2$. Of 477 terms, 225 have none, 252 have one, 0 have two or three. | `contact_types.py`, `pairing_checks.py` |
| (S) | $p\,h'=0$, $h'\iota=0$, $h'^2=0$ | `contact_cases.py` |
| (P) | the splitting is symplectic: $\omega(\iota a,\ker p)=0$, so the heat kernel splits as $K=K_{\rm coh}+K_{\rm ac}$ | `symplectic_check.py` (component pairing $J_{a,a+n}=1=-J_{a+n,a}$) |
| (3) | $I(\Pi a,\Pi b,(1-\Pi)c)=0$, except the superpotential terms $\bar\phi\bar\phi\bar F$, $\bar\phi\bar\phi\psi_1^+$ | `stage17/connection.py` |
| (A) | $A_a$ has no propagator ($G_{\rm split}A_a=0$, $\Pi A_a=0$); its antifield occurs only in $A_a^+[A_a,c]$ | `stage17/connection.py` |
| (Q) | every quartic vertex ($[V,V]^2$, seagull) contains a holomorphic $A_a$, since $\delta^{\mu\nu}$ pairs a holomorphic with an antiholomorphic index | by inspection of the action; the engine has no quartic vertex |
| (W) | the contact pairs are $\{\bar F,F\}$ and $\{\psi_1^+,F\}$ for the superpotential legs, so a superpotential vertex never meets another one, nor a letter of $O$, through a contact line | `contact_types.py` |

## 3. Proof

Split each propagator into its holomorphic part $\iota\bar\partial^*p$, which sees projected legs, and its contact part $q^2h'$. Split the heat kernel into $K_{\rm coh}+K_{\rm ac}$ by (P). Every leg of a vertex then sits on one of:

- a projected line or an external leg;
- a contact line;
- the single heat-kernel line.

1. **Gauge field.** By (A), a leg $A_a$ is zero on a projected line, has no contact line, and on the heat-kernel line produces another $A_a$, which is again zero. So vertex terms with $A_a$, all quartic vertices (Q), and the $A_a$-parts of $D_a$ and of $f_{12}$ in $O$ drop out.
2. **Contact lines.** By (T), (S) and (3), a vertex with a contact leg is zero unless it is a superpotential vertex or touches the heat-kernel line. Only two vertices touch that line. So every surviving contact line is one of:
   - (i) joining the two ends of the heat-kernel line (a bubble): zero, `stage17/acyclic_loops.py`;
   - (ii) from a letter $\bar\lambda$ of $O$ to an end of the heat-kernel line: $h'\bar\lambda_{\dot1}=\tfrac12(V_1-iV_2)=-\tfrac12A_2$, so it lands on $A_2^+[A_2,c]$, which is zero by step 1;
   - (iii) from a superpotential vertex to an end of the heat-kernel line. The contact partner of $\bar F$ and $\psi_1^+$ is $F$, which occurs only in $F^+[F,c]$ (and $F\phi\phi$ for a chiral superpotential). The local piece is not zero: with the $\bar\phi$ legs and $c$ projected it is $\bar\phi\bar\phi\,F^+c$, with $F^+$ on the heat-kernel line (`contact_cases.py`). That line pairs $F^+$ with $F$ at its other end, and every vertex containing $F$ has a second leg, $F^+$ or $\phi$, which is acyclic and does not propagate ($\Pi F^+=\Pi\phi=0$, not of contact type). With the single heat-kernel line used up, that leg has nowhere to go, so the graph vanishes.

   *Correction (2026-11-22):* the first version of this note said the local piece itself vanishes. That check was vacuous: a colour-ordering mistake left the superpotential vertex empty. With the colours fixed the piece is non-zero, and the argument above replaces the claim.

   Superpotential–superpotential and superpotential–operator contact lines are excluded by (W).
3. **The acyclic part $K_{\rm ac}$ of the heat kernel.**
   - If an end of $K_{\rm ac}$ is a vertex whose other two legs are projected, it is zero by (3). The only exception is a superpotential vertex, but its partner at the other end, $\bar F^+$ or $\psi_1$, occurs in no superpotential term.
   - If such a vertex carries a contact leg, it falls under step 2.
   - For letters of $O$: $\phi$-type letters are $\iota$ of cohomology, and so is $\psi_1+\bar F^+$ (`iotap`). The acyclic part of $\bar\lambda$ ends on a vertex with projected legs, which is zero by (3); no vertex term contains both $\bar\lambda^+$ and $V^+$.
4. **What is left.** Holomorphic lines, $K_{\rm coh}$, the restricted vertex $I(\Pi,\Pi,\Pi)$ and the projected operator $p(O)=\iota^*O$. Since no tree of contact lines survives either, $\iota^*O=\iota_\infty^*O$ and $\iota^*I=\iota_\infty^*I$. The latter is the holomorphic action by the classical transfer theorem of the paper; `stage17/fan_original_coeff.py` matches it to $B_1$, $B_2$ after one rescaling of the letters fixed at one loop. $\square$

## 4. Checks at graph level (original theory, every field on every line)

| graph | words | result |
|---|---|---|
| fan, $n=1$ | 16 closed letters + 48 with $\bar\lambda$ or $A_a$ | equal to the holomorphic numerator; zero with $A_a$ |
| fan, $n=2$ | 64 closed letters + 192 with one $\bar\lambda$ or $A_a$ | equal; zero with $A_a$; same 20 non-zero words as $B_2$; coefficient $=B_2$ on 13 words |
| kite, $n=2$ | 16 | zero |
| contact loops | 2 and 3 vertices, with and without the heat kernel | zero |
| fan, $n=3$ | 3 words (`c b b b`, `b b b b`, `g be b b`), 7 positions each | equal to the holomorphic numerator; all three non-zero (`stage17/fan_original_n3.log`) |

These checks are consequences of Theorem B; they were computed before it and agree with it.

## 5. Counterterms (settled in `Counterterms in the split gauge.md` §4c: in the split gauge there are none, and no finite corrections; the text below is the earlier partial analysis)

Theorem B is a statement about graphs with bare vertices. The original theory needs counterterms $I^{\rm CT}(\varepsilon)$ for the action and $O^{\rm CT}(\varepsilon)$ for composite operators, and they enter the graphs of $Q_n$ (Proposition 10.1 of the paper).

- **What follows from §3.** Without a heat-kernel line, a graph with all external legs on cohomology fields contains no contact line at all, so it is a graph of the holomorphic theory, which is finite. So the singular parts, and with them minimal counterterms, vanish when all their legs are cohomology fields, at the first loop order at which they appear.
- **What is missing.** A counterterm vertex need not satisfy (T). It can carry several contact legs or an acyclic leg on the heat-kernel line, and then the case analysis of §3 does not apply to it. Showing that counterterm insertions do not contribute to $Q_n$ in the split gauge, or computing what they contribute, is the remaining step. That is exactly the finite operator mixing $dZ_I$ of Theorem thm:intertwine: in the split gauge it is the sum of the graphs with counterterm insertions.
- **Other gauges.** In the standard gauge, $Q_n$ differs by a conjugation (change of gauge, Theorem thm:path); classes agree. The one-loop standard-gauge graphs of Stages 12 and 17 agree on classes.

## Files

`contact_types.py`, `pairing_checks.py`, `contact_cases.py`, `symplectic_check.py` (this folder); `stage17/connection.py`, `stage17/acyclic_loops.py`, `stage17/fan_original*.py`, `stage17/kite_original.py`.

## 6. N=4 matter content (2026-11-22)

The finite facts (T), (S)-type side conditions per flavour, (3) and (A) were rechecked in the N=4 content (three adjoint chiral multiplets, $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$, $\bar W$ its conjugate) with the engine of `stage21/` (`facts3.json`): no term has two contact-type legs, the contact pairs are flavour-diagonal, and $I(\Pi,\Pi,1-\Pi)\neq0$ only for $\bar W$ terms. Graph check: $Q_1$ on all 64 ordered letter pairs, split gauge of the original theory against the holomorphic theory, equal with $W$ on, off, and with all charged terms deleted (`stage21/graphs3*.json`).
