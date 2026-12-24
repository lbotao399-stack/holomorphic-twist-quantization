# Arbitrary colors on the null momentum projection

This gives the complete **color tensor of the selected marked-loop
projection**, not the general momentum tensor. Use the two open source
slots and the normalization
$$-\tfrac14\left((\nabla_{+\dot1}\widehat f)_A\widehat f_B
           -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\right).$$
The exterior fields are $\bar\lambda^C_{\dot1}(q=0)$ and
$V^D_{+\dot1}(p_1),V^E_{+\dot1}(p_2)$. Write
$a=(p_1)_{+\dot2}$, $b=(p_2)_{+\dot2}$, with all other momentum
components zero in the local residue. **No commuting-color assumption
is imposed.** The null momenta refer only to the Taylor coefficient
of the evanescent insertion, not a raw massless finite integral.

Let $A,B,C,D,E$ also denote the associated Lie algebra elements
and let $\langle\ ,\ \rangle$ be the invariant symmetric pairing.
In units $g^3/(4\pi)^2$, stripping the exterior fields and chiral
ghost, the coefficient is the sum of these three rows:

| Color tensor | Momentum polynomial |
| --- | --- |
| $-\langle [E,[C,[D,A]]]+[D,[C,[E,A]]],B\rangle$ | $\tfrac53 ab-\tfrac16(a^2+b^2)$ |
| $-\langle [E,[D,[C,A]]]+[C,[D,[E,A]]],B\rangle$ | $\tfrac76 ab-\tfrac16 a^2+\tfrac13 b^2$ |
| $-\langle [D,[E,[C,A]]]+[C,[E,[D,A]]],B\rangle$ | $\tfrac76 ab+\tfrac13 a^2-\tfrac16 b^2$ |

As in [the paired Ward calculation](paired-regulated-outgoing.md), use the
manuscript's direct projected operator lifts, the uniform projected pole
identity and bulk-bridge cancellation to interpret this as the corresponding
component of the one-loop differential. No independent source-partner
renormalization is inferred. For $b_A=-\widehat f_A/4$, the literal operator
$(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B$ is minus one quarter of
the source above, and its coefficient is scaled by the same factor.

## Derivation from the exact ring exports

For distinct *labels* $X,Y,Z$ permuting $C,D,E$, write
$$T(X,Y,Z)=C_{AXI}C_{BZJ}C_{YIJ}
         =-\langle[Z,[Y,[X,A]]],B\rangle.$$
The repeated indices are contracted with the invariant pairing; the
arguments themselves can of course have coincident color values.
Invariance makes each adjoint action skew. Transposition reverses the
three factors and introduces a minus sign, so the source-label swap
takes $T(X,Y,Z)$ to $-T(Z,Y,X)$. Let $S_C,S_D,S_E$ be the three
color rows above, with the subscript indicating the middle bracket.

With the derivative at $A$, the exact ordinary derivative export gives
$(a+b)^2/6$ on each of the six $T$ permutations. Thus the relative
operator gets $(a+b)^2(S_C+S_D+S_E)/3$ from these graphs.
The full connection export, including exterior and interior source
attachments, gives at site $A$:
- $-\big(T(E,D,C)+T(E,C,D)\big)/2$ for $a^2$;
- $-\big(T(D,E,C)+T(D,C,E)\big)/2$ for $b^2$;
- $\big(T(D,C,E)+T(E,C,D)+T(D,E,C)+T(E,D,C)\big)/2$ for $ab$.

Subtracting the swapped source labels gives respectively
$-(S_C+S_D)/2$, $-(S_C+S_E)/2$, and
$S_C+(S_D+S_E)/2$. The mixed term is entirely the interior source
connection: an exterior connection vector is undifferentiated, and its
momentum cannot enter any of the cycle propagators or other source slots
at a local insertion. Its marked-$A$ contribution vanishes for each vector
assignment since $1/2-5/12-1/12=0$ on the same tensor. Adding the
ordinary derivative gives the displayed table. All statements use the
corrected propagator Taylor powers in the pinned exports.

As a check, if all exterior colors commute, the three bracket orderings
agree, so the squared terms vanish. For $SU(2)$ with $C_{123}=1$ and
$(A,B,C,D,E)=(1,2,3,3,3)$, the polynomial is $8ab$. In the
noncommuting test $(1,2,1,1,3)$ it is
$$-\frac{a^2}{3}+\frac{17ab}{6}+\frac{b^2}{6},$$
of which $3ab/2$ comes from the interior source connection. For the
literal relative $b$ operator, the noncommuting test instead reads
$a^2/12-17ab/24-b^2/24$. The replay verifies the unreduced contractions
against the bracket form for all $3^5$ assignments, for every momentum
monomial, including exact zeros. The coefficient-by-coefficient
permutation check before evaluating color establishes the result
without assuming any special rank or Lie-algebra representation.

Run **python replay_relative_color_polynomial.py** next to this note.

A direct finite off-shell replay of the mixed term uses the shape $(1,2,4)$
and noncommuting colors $(1,2,1,1,3)$. The ordinary parts are $+2/3$ at site
$A$ and $-2/3$ at site $B$; the connection parts are $+1$ and $-1/2$,
respectively. They give $17/6$ in the relative source before conversion
to the literal $b$ normalization. No ordinary finite terms or shape
logarithms survive in this marked difference. Use
**python replay_outgoing_finite_collinear.py marked-A-partial-noncommuting 1 2 4**,
with each combination of source site and source part to reproduce it.
