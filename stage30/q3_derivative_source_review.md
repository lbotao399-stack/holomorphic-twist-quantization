# Independent review of the derivative source coefficients

The momentum routing, all-word proof, evaluated subset coefficient,
and relative auxiliary sign in
[chiral_derivative_yukawa.md](chiral_derivative_yukawa.md) pass an
independent review.  The all-word mass-linear extension in
`chiral_derivative_mixed_mass.py` also passes.  The qualification is
that the pure-\(y^2\) formula is the **mass-degree-zero** two-field
coefficient.  The displayed massless triangle does not establish the
absence of further mass insertions at arbitrary derivative degree.

## 1. Original routing and proof at every derivative length

For denominators \(k^2,(k+p)^2,(k+p+q)^2\), the Feynman shift is

\[
k=\ell-(x_1+x_2)p-x_2q.
\]

The momenta on the original source factors are therefore exactly

\[
\begin{aligned}
k+p+q&=\ell+x_0p+(x_0+x_1)q,\\
-k&=-\ell+(x_1+x_2)p+x_2q.
\end{aligned}
\]

Their constant parts agree with the submitted formula, including the
opposite signs of their loop momenta.

An independent way to prove that every loop-dependent derivative term
vanishes is to use the barred Gaussian generating function.  In the
original Euclidean convention the two vectors
\(\sigma^\mu_{+\dot a}\) are
\((-i,0,0,1)\) and \((0,1,-i,0)\).  Every linear combination
has square zero.  The barred Gaussian generating function is therefore
independent of all derivative-loop sources.  When the remaining
numerator has only hatted indices, every nonconstant coefficient of
that generating function vanishes.  This proves the replacement by
the two constant momenta above for every finite derivative word, with
the entire open hatted numerator retained.

The fresh original species census has eight labelled triangles with
two holomorphic Yukawa vertices and outputs \(\phi,\psi\).
The other three choices of two holomorphic cubic vertices, including
the auxiliary vertices, give no cycle with two external fields.
Derivative placement changes none of these endpoint counts.

## 2. A separate evaluation of every subset coefficient

Let \(a\) and \(b\) count the selected derivative positions from
the first and second source words.  Put
\(u=x_0\), \(v=x_0+x_1\), so \(0\leq u\leq v\leq1\).
The actual subset coefficient is

\[
\begin{aligned}
&\int_0^1dv\,v^{r-a}(1-v)^{s-b}
  \int_0^vdu\,u^a(1-u)^b\\
&\quad=
\sum_{j=0}^{b}(-1)^j\binom bj
\frac{(r+j+1)!(s-b)!}
     {(a+j+1)(r+s-b+j+2)!}.
\end{aligned}
\tag{1}
\]

This single-sum evaluation is independent of the submitted double
binomial expansion over simplex monomials.  The two formulas agree
in all 715 cases through total derivative degree nine.  A separate
four-position polynomial calculation keeps all derivative positions
distinct and verifies its sixteen coefficients without grouping them
by the number acting on each output.  Thus no additional subset
binomial factor is missing.

The original transformation gives, for each pair of distinct derivative
words,

\[
Q_0\bigl[(\partial\cdots\phi^C)
         (\partial\cdots\psi_+^D)\bigr]
=i\sqrt2\bigl[
(\partial\cdots\phi^C)(\partial\cdots F^D)
-(\partial\cdots\psi_-^C)(\partial\cdots\psi_+^D)
\bigr].
\tag{2}
\]

The independent graded differential verifies both the sign in (2)
and its vanishing second variation.  The auxiliary term is essential.
At the independent \(y^2\), mass-degree-zero coefficient, the
classical source partner contains no holomorphic-superpotential term;
the relevant auxiliary/antifield bulk bracket is absent.  No same
coefficient source-partner insertion is omitted.

## 3. Mass insertion at every derivative word

For the original numerator
\(-\bar m k^2+(m+\bar m)\hat k^2\), take the scalar denominator
\((k-P)^2\) with Feynman weight \(x\), and the squared fermion
denominator with weight \(1-x\).  The shift is \(k=\ell+xP\).
The source derivative weights are exactly
\((1-x)^r x^s\); the denominator measure supplies \(2(1-x)\).

The \(-\bar m\) weighted scalar bubble cancels the complete
classical mass-partner bubble.  The two original scalar contractions
are exchanged by \(k\mapsto P-k\), so this cancellation holds
before the Laurent expansion for every word.

The remaining hatted numerator has the exact parameter integrand

\[
(1-x)^{r+1}x^s
\left[
-\epsilon\Gamma(\epsilon)
 [x(1-x)P^2]^{-\epsilon}
+x^2\hat P^2\Gamma(1+\epsilon)
 [x(1-x)P^2]^{-1-\epsilon}
\right].
\tag{3}
\]

The two beta integrals give the finite coefficients

\[
\frac{-(r+1)!s!+r!(s+1)!\hat P^2/P^2}{(r+s+2)!},
\tag{4}
\]

in units of
\(i\sqrt2 y_{Dmn}(m_{mn}+\bar m^{mn})/(16\pi^2)\), times the
displayed full derivative momentum product and \(F^D\).
The nonlocal hatted summand is retained independently of the local
polynomial summand.  The exact common radial factor before the limit
is \(\Gamma(1+\epsilon)/\Gamma(r+s+3-2\epsilon)\), multiplying

\[
-\Gamma(s+1-\epsilon)\Gamma(r+2-\epsilon)
+\frac{\hat P^2}{P^2}
 \Gamma(s+2-\epsilon)\Gamma(r+1-\epsilon).
\]

These are the submitted mass coefficients, and they reproduce the
undifferentiated result in `q3_massive_source.md` at \(r=s=0\).

## 4. Mixed-coupling order of operations and scope

The mixed-coupling extension must first combine both ordinary source
variations.  Their barred gamma words cancel to \(-\bar k^2\)
before integration.  The six classical scalar-partner pairings split
into two with the first source antiscalar external and four with an
antiscalar inside the differentiated pair external.  They cancel,
respectively, the external-momentum weighted bulk bubble and the
loop-momentum weighted source bubble.  This leaves only the common
\(\hat k^2\) numerator, to which the Gaussian argument in Section 1
applies.

That order matters: each mixed ordinary triangle separately contains
barred gamma numerators.  Its derivative-loop factors can contract
with those numerators.  Multiplication by only the two affine source
momenta is justified for the combined Ward remainder, not for each
individual mixed ordinary kernel.

The derivative coefficients reviewed here do not by themselves close
all mass degrees, higher-field outputs, positive gauge-coupling terms,
or current normalization.

## 5. Independent reproduction

```bash
python stage30/q3_derivative_source_review.py --check
```

The independent script does not call the author's `run` or check
function.  It performs the alternative integrations above, the
ungrouped derivative-position calculation, a fresh species census,
and an actual graded differential on the retained auxiliary and
fermion factors.  All 834 checks pass; the JSON is reproduced exactly.
