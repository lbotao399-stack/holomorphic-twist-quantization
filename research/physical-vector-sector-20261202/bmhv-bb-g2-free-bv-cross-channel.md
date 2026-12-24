# Free BV regression across three contracted bb amplitudes

Keep the fixed Majorana BMHV representative. The following is
a polynomial check across independently evaluated loop diagrams,
not a change to the definition of $bb$ or a new loop calculation.
All exterior colors are diagonal in the same real $SU(2)$ basis.
Do not set the source transfer to zero or integrate by parts at
the local insertion.

Use $a(k)=k_0+ik_3$, $b(k)=k_1-ik_2$, with the same maps on
vector polarization $V_a,V_b$. In this note $b(k)$ is a momentum
component and not the composite letter. Set
\[
 E(k)=b(k)\bar\lambda_{\dot1}+i a(k)\bar\lambda_{\dot2},\qquad
 F(k,V)=b(k)V_a-a(k)V_b.
\]
The free Euler variation of the physical minus gluino antifield
is $-E(k)$, as follows from the pinned $i(C\gamma^\mu)k_\mu$
matrix and the minus between the physical and internal antifield
coordinates. The independently evaluated [fields amplitude](bmhv-bb-g2-fields-generic.md),
with gluino momentum $p$ and vector momentum $q$, is
\[
 \frac{i}{12}\{E(p)F(p,V)+2E(p)F(q,V)+6E(q)F(q,V)\}.
\]
This formula strips $t g^2/(4\pi)^2$, where $t$ is the commuting
rigid ghost. It agrees coefficientwise in all eight components.

Under the free gauge replacement $V\to i q$, the two terms in
$F(q,V)$ vanish. The first becomes
\[
 -\frac{E(p)}{12}\{a(q)b(p)-b(q)a(p)\}.
\]
The independent [ghost/minus-antifield amplitude](bmhv-bb-g2-mixed-ghost-antifield.md)
with ordered ghost at $q$ and antifield at $p$ has the determinant
in braces divided by $12$. Its Euler variation has a minus sign
from moving the odd differential through the first, odd ghost
slot before acting as $-E(p)$. The two contributions therefore
cancel at unrestricted external $p,q$. Each contribution is
nonzero on a generic configuration.

## The third component of the same pointwise source change

Define $\partial_a=\partial_0+i\partial_3$ and
$\partial_b=\partial_1-i\partial_2$ and use the invariant color pairing.
At free order in the classical differential, the local expression
\[
 \frac{t}{12}\left(
 \langle V_b,\partial_a\lambda^{\ddagger-}\rangle
 -\langle V_a,\partial_b\lambda^{\ddagger-}\rangle\right)
\]
gives the correlated field and gauge-ghost terms above via its
Euler and gauge variations. It also produces a third nonzero
projection, with **two** rigid ghosts. The pinned matrices give
the rigid parts
$s_0V_a=-2it\bar\lambda_{\dot1}$ and
$s_0V_b=-2t\bar\lambda_{\dot2}$.
The relevant free auxiliary and vector antifield variations
cannot produce a second contribution from varying the minus
antifield: their rigid vertices have a dotted, not undotted,
gluino slot, as does the gauge-fixing mixing. Thus, for exterior
gluino momentum $p$ and minus antifield momentum $q$, the
projected rigid variation of the expression is $-E(q)/6$ after
removing $t^2$. In the fixed representative the [two-rigid amplitude](bmhv-bb-g2-minus-antifield-ward.md)
is $-E(p)/3+5E(q)/6$.

Consequently, **if** the free variation of the above expression
were subtracted as a finite source change with multiplier
$g^2/(4\pi)^2$, the reported ghost/minus-antifield row would
become zero, the transverse fields amplitude would become
$i\{E(p)+3E(q)\}F(q,V)/6$, and the two-rigid
gluino/minus-antifield row would become $-E(p)/3+E(q)$.
Dropping only the ghost term or subtracting only the longitudinal
field term would not implement this same source change. No such
change is made to the fixed BMHV calculation; higher-coupling
completions of the source change are not claimed here.

Run directly in this directory with SymPy:

    python check-bb-g2-free-bv-cross-channel.py
