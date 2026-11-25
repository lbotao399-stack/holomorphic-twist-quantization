# Graphs of the original theory: the gauge field of $D_a$, the split gauge, and the fan at two loops

Everything here is computed with the vertices of the original theory, not of the twisted one: $\mathcal N=1$ super Yang–Mills with an adjoint chiral multiplet and cubic superpotentials, twisted at $\xi_0$, 12 + 8 fields and their antifields (40 coordinates per momentum mode), the full gauge-fixed cubic interaction (468 terms per colour-ordered vertex), as in Stage 12. Scripts in this folder; logs beside them.

## 0. What was evaluated

| | gauge | loops | operator letters | result |
|---|---|---|---|---|
| triangles, gaugino field as letter | standard | 1 | $\bar\lambda_{\dot a}$ with the four closed letters, 20 ordered pairs, 15 derivative patterns (order $\le2$) | class $=$ holomorphic triangle, no $\log\frac32$ |
| two letters $\to$ one letter | standard | 1 | all 64 ordered pairs of $\{c,b,\bar\phi,\beta,\bar\lambda_{\dot1},\bar\lambda_{\dot2},A_1,A_2\}$, 15 patterns | numerators vanish identically |
| triangles, gauge field as letter | standard | 1 | $A_a$ with each letter | not zero, regulator dependent (table in §2); they belong to the terms with three external legs |
| triangles and two $\to$ one | split | 1 | all 64 ordered pairs, 5 patterns | triangle $=$ holomorphic triangle; zero for every position of the heat kernel when a letter is $A_a$; no $\log\frac32$; two $\to$ one: zero |
| fan, numerators at general momenta | split | 1 | all 16 words of closed letters; 48 words with $\bar\lambda$ or $A$ | every-field numerator $=$ cohomology-only numerator, every position; zero with $A_a$ |
| closed loops of contact lines | split | — | two and three vertices, cohomology legs | vanish identically |
| fan, numerators at general momenta | split | 2 | closed letters; one gaugino or gauge-field letter | every-field numerator $=$ cohomology-only numerator; zero with $A_a$ (counts in §5) |
| the other two-loop graph (kite) | split | 2 | closed letters | zero (counts in §5) |

$A_1=-(V_3+iV_4)$, $A_2=-(V_1-iV_2)$ are the components of the gauge field that enter $D_1,D_2$; "closed letters" are the representatives $\sigma(c),\sigma(b),\sigma(\gamma),\sigma(\beta)$ of Stage 12.

## 1. Two gauge-fixing operators for the same theory

Both satisfy $[Q,G]=q^2$, with the same scalar heat kernel and the same cutoff:

- standard: $G_0=q^2H_0^{-1}$ (gauge fermion $\operatorname{tr}c'(\partial\!\cdot\!V+iD)$), the gauge of Stages 11–12;
- split: $G_{\rm split}=\iota\,\bar\partial^*p+q^2h'$, with $(\iota,p,h')$ the splitting of Stage 1, $h'$ a constant matrix.

In the split gauge every field of the original theory still propagates. The cohomology components propagate with the holomorphic propagator; the acyclic components with $q^2h'\int_\varepsilon^Le^{-tq^2}dt=h'(e^{-\varepsilon q^2}-e^{-Lq^2})$, a contact term.

## 2. Standard gauge, one loop (`standard_gauge.py`)

**(T) The gaugino field as an operator letter.** Stage 12 used the closed representatives; a gauge-covariant operator contains the field $\bar\lambda_{\dot a}$ itself. For the 20 ordered pairs of $\{c,b,\bar\phi,\beta,\bar\lambda_{\dot1},\bar\lambda_{\dot2}\}$ that contain a gaugino, and the 15 patterns of holomorphic derivatives of total order $\le2$ on the two letters: the class of the physical triangle equals the holomorphic triangle with $\bar\lambda_{\dot1}\to\frac i2v_2\,c$, $\bar\lambda_{\dot2}\to-\frac i2v_1\,c$ ($v$ the holomorphic momentum of the letter), with no $\log\frac32$.

**(B) Two letters to one letter.** The graph with the operator and one cubic vertex, for all 64 ordered pairs of the eight letters (the gauge field included) and the same 15 patterns: the numerators vanish identically, for both positions of the marked edge.

**Consequence: $Q_1$ on gauge-covariant words, to leading order in the fields.** Write a word in $\bar\phi,\bar\lambda,\psi,F$ and $D_a$ as $O=O^{(k)}+O^{(k+1)}+\dots$ by the number of fields; $O^{(k)}$ has $D\to\partial$, $O^{(k+1)}$ has one $[A_a,\cdot]$ (or the commutator term of $F$). The part of $Q_1O$ with $k$ fields is the sum of the triangles on adjacent pairs of $O^{(k)}$ and of the two-to-one graphs on adjacent pairs of $O^{(k+1)}$; the part with $k-1$ fields is the sum of the two-to-one graphs on $O^{(k)}$. By (B) the two-to-one graphs are zero, with or without $A_a$. By (T) and Stage 12 the triangles give the formula. So to this order the gauge field of the covariant derivative contributes nothing, by direct evaluation in the standard gauge.

**(A) What is not zero: triangles with a gauge-field letter.** Class of the two-letter output ($b_i,c_i$ holomorphic momenta of the two external legs; second entry the coefficient of $\log\frac32$):

| pair | output |
|---|---|
| $A_1\,b$ | $c\,b$: $(\frac i2b_0,\,-ib_0)$; $b\,c$: $(\frac i2c_0,\,-ic_0)$; $\beta\,\gamma$: $(-c_0,\,2c_0)$; $\gamma\,\beta$: $(\frac{c_0-b_0}3,\,2b_0-2c_0)$ |
| $A_1\,\bar\phi$ | $\bar\phi\,c$: $(0,\,-2ic_0)$ |
| $A_1\,\beta$ | $c\,\beta$: $(\frac i2b_0,-ib_0)$; $\beta\,c$: $(-\frac i2c_0,ic_0)$; $\bar\phi\bar\phi$: $(\frac{i(c_0-b_0)}{12},\frac{i(b_0-c_0)}2)$ |
| $A_1\,\bar\lambda_{\dot1}$ | $c\,c$: $(\frac{b_0c_1-b_1c_0}4,\,\frac{b_0c_1-b_1c_0}2)$ |
| $A_1\,A_2$ | $\beta\,\gamma$: $(0,-8)$; $\gamma\,\beta$: $(0,8)$ |
| $A_1\,c$, $A_1\,A_1$, $A_1\,\bar\lambda_{\dot2}$ | $0$ |

(the rest by $1\leftrightarrow2$ and by exchanging the two letters; full list in `standard_gauge.json`). These graphs have the operator $[A_a,X]\,Y$ and produce terms of $Q_1O$ with three fields. They depend on the regulator, as they must: $A_aX$ is not closed. In the standard gauge they combine with the box graphs on $O^{(k)}$, which were **not** computed. This is where the standard gauge becomes hard, and where the split gauge is used instead.

## 3. Split gauge: why the gauge field of $D_a$ drops out (`connection.py`)

Checked on the 40-coordinate vertex:

1. $G_{\rm split}(A_a)=0$, and no coordinate $y$ has a component of $G_{\rm split}(y)$ along the antifield of $A_a$: the holomorphic gauge field has no propagator to anything. (In the standard gauge it propagates to $V_\mu$, $D$, $B$.)
2. The antifield of $A_a$ occurs in the interaction only in $A_a^+[A_a,c]$: $\{A_a,I\}$ lies in the ideal generated by $A_1,A_2$. The quartic vertices of the theory carry no antifield, and each contains a holomorphic gauge field ($[V,V]^2$ has two, the seagull one).
3. The cubic vertex maps cohomology fields to cohomology fields: $I(\Pi a,\Pi b,(1-\Pi)c)=0$. The only exception appears with the antichiral superpotential: $\bar\phi\bar\phi\to\bar F$ (and $\psi_1^+$), the elimination of the auxiliary field.

**Proposition (all loops, any number of external legs).** In the split gauge a graph in which a letter $A_a$ of the operator is attached to a line is zero, unless the line is the heat kernel; then it ends on $A_a^+[A_a,c]$ and the graph has an uncontracted $A_a$ on an external leg. The same holds for every graph with a quartic vertex. Hence $s_n$ preserves the ideal $\mathfrak J$ generated by $A_a$, and on cohomology external legs
$$\iota^*\,s_n\big(\dots D_aX\dots\big)=\iota^*\,s_n\big(\dots\partial_aX\dots\big)\qquad\text{for every }n .$$

*Proof.* A propagator ending on $A_a$ vanishes by 1. The heat kernel pairs $A_a$ with $A_a^+$, which by 2 sits in $A_a^+[A_a,c]$; the new leg $A_a$ cannot be on a propagator, and there is only one heat kernel. $\square$

This is the graph-level form of $\iota_\infty^*\mathcal V_a=0$ (Proposition 10.3 of the paper).

## 4. Split gauge, one loop (`split_gauge.py`)

All 64 ordered pairs of the eight letters, 5 derivative patterns (order $\le1$), full physical vertices, every field in the loop:

- the triangle equals the holomorphic triangle, as polynomials in the external holomorphic momenta, with no $\log\frac32$;
- with a letter $A_a$ the numerator is zero for each of the three positions of the heat kernel separately;
- the two-to-one graphs are zero.

So the regulator-dependent terms of §2(A) are an artefact of the standard gauge; in the split gauge the one-loop supercharge of the original theory on these operators is the holomorphic formula with nothing to subtract.

## 5. Split gauge, the fan at one and two loops, pointwise in the loop momenta

`fan_original.py`, `fan_original_letters.py`, `fan_original_coeff.py`, `kite_original.py`. Momenta are numerical and general (off the cone); the contraction is exact. For a word and a position $c$ of the heat kernel, $W_c[G]$ is the numerator with the gauge-fixing operator $G$ on all the other lines.

**One loop** (complete).

- All 16 words of closed letters, 3 positions: $W_c[G_{\rm split}]=W_c[\iota\bar\partial^*p]$; 10 words are non-zero (`fan_original_n1.log`).
- $W_c=C\cdot N_c$ with the same $C$ for the three positions, independent of the momenta (two configurations), and $C$ is the bracket $B_1$ after a rescaling of the letters ($x_c=i\,g_1$, $x_\beta=g_1/2$, $\lambda=i/g_1^2$, one free normalization $g_1$).
- 48 words with a gaugino field or a gauge field: equality for every word and position; every word with $A_a$ gives zero for every position; 4 words with a gaugino field are non-zero (`fan_original_letters_n1.log`).

**Two loops.** <!--TWO_LOOPS_BEGIN-->
- Fan, closed letters (complete): 64 of 64 words contracted, 5 positions each; $W_c[G_{\rm split}]=W_c[\iota\bar\partial^*p]$ for 64 of them, 20 non-zero (`c b b`, `b c b`, `b b c`, `b b b`, `b b g`, `b b be`, `b g b`, `b g be`, `b be b`, `b be g`, `b be be`, `g b b`, `g b be`, `g be b`, `be b b`, `be b g`, `be b be`, `be g b`, `be be b`, `be be be`).
- Fan, one letter a gaugino field or a gauge field, the others closed letters (complete): 192 of 192 words; equality for 192; of the 96 words with $A_a$, 0 are non-zero; of the 96 words with a gaugino field, 6 are non-zero.
- Kite (two letters to one letter), closed letters (complete): 16 of 16 words, 5 positions, with every field on every line and with the cohomology components only: zero in 16 of them.
- Comparison with $B_2$ (`fan_original_coeff.py`, complete): on 13 words (9 with $B_2\ne0$, 4 with $B_2=0$), at general momenta, $W_c/N_c$ is the same for the 5 positions: True; independent of the momenta: True; same support as $B_2$: True; $C=g_2\cdot B_2$ with one constant $g_2$ after the rescaling of the letters fixed at one loop: True.
<!--TWO_LOOPS_END-->

The 20 non-zero words of the two-loop fan of the original theory are exactly the 20 words with $B_2\ne0$. All four runs are complete.


**Closed loops of contact lines** (`acyclic_loops.py`). By §3(3) a contact line can only occur in a closed loop of contact lines (possibly with the heat-kernel line), each vertex of the loop keeping one cohomology leg. With two vertices and with three vertices, all lines contact or one of them the heat kernel: the numerator vanishes identically (7 configurations, 487-term vertices). So with at most three vertices no contact line contributes at all: the graphs of the original theory in the split gauge are the graphs with cohomology components only. The explicit fan computation above is a check of this.


Because the identity $W_c[G_{\rm split}]=W_c[\iota\bar\partial^*p]$ holds at general loop momenta, it holds with any polynomial in the momenta of the letters inserted: any number of derivatives on the letters. The integrand of the fan of the original theory in the split gauge is then the integrand of the holomorphic fan, whose Schwinger-parameter integral is the flat measure on $R_n$ (Stage 16).

## 6. What this gives for the original theory

In the split gauge, on cohomology external legs:

- $Q_1$ with derivatives: the triangle is the only graph (the two-to-one graph is zero; a box with three cubic vertices has four lines, one too few for a non-zero holomorphic integrand; graphs with $A_a$ or a quartic vertex lie in $\mathfrak J$). It equals the holomorphic triangle for every pair of letters, the gaugino field and the gauge field included, pointwise in the loop momentum, hence with any number of derivatives; covariant derivatives act as ordinary ones by §3.
- $Q_2$: by §3 and the vanishing of the loops of contact lines, the graphs with three vertices are those with cohomology components only: the fan and the kite. The fan, contracted with every field on every line, has the numerator of the cohomology-only fan for every position of the heat kernel (counts in §5); its integral is $\kappa^2\int_{R_2}$ (Stage 16). The kite vanishes (Stage 16 for the holomorphic vertices; §5 for the 40-coordinate vertices).
- $Q_n$: the same reduction; the fan of the original theory was contracted for $n\le2$ only.

The output as an operator of the original theory is the covariant representative of Stage 16 (`stage16/physical_tables.md`), modulo $\mathfrak J$ and exact terms.

## 7. Proof boundary

- **Standard gauge.** One loop and two external legs only: closed letters with derivative order $\le3$ (Stages 12, 16), gaugino-field letters with order $\le2$, the two-to-one graphs with every letter. Not computed in the standard gauge: the box graphs (three external legs) that must combine with the triangles of §2(A); anything at two loops.
- **Split gauge.** It is a gauge fixing of the original theory ($[Q,G_{\rm split}]=q^2$, same heat kernel), not the twisted theory: the vertices are the 468-term vertices and every field is on every line. Results in different gauges agree on classes of closed operators; the operators $Q_n$ themselves differ by a conjugation (operator mixing). The split gauge is the one in which nothing has to be subtracted.
- **External legs.** All split-gauge statements are for external legs on cohomology fields, i.e. they give $\iota^*(Q_nO)$. The covariant form of the output (with $D_a$ and $\bar\lambda$) is then fixed up to classically exact terms and the ideal $\mathfrak J$; that step is classical algebra, not a graph computation.
- **What is proved and what is computed.** The Proposition of §3 is a proof for all loops, given facts 1 and 2, which are checked on the cubic vertex by machine and read off the action for the quartic vertices (the engine has no quartic vertices). The absence of contact lines is computed for loops of two and three vertices, not proved for longer loops; so beyond two loops the reduction of the original theory's fan to the holomorphic fan rests on the transfer theorem of the paper, not on a contraction done here.
- **Two loops.** The fan was contracted with every field on every line for all 64 words of closed letters and 192 words with one gaugino or gauge-field letter; the coefficient was compared with $B_2$ on 13 of the 64 words, the support on all 64. The Schwinger-parameter integral is the one of Stage 16 and was not redone. Graphs with a tadpole (a contact line from a vertex to itself) were not evaluated.
- **Colour.** Planar, matrix-valued letters, one adjoint chiral multiplet, as in Stage 12.

