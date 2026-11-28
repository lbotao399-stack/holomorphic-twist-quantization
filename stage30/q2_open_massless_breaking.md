# Direct massless breaking and the finite ordinary source Ward difference

The source and outputs are the original
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\),
\(\lambda_-^{D,v}(p)\), and
\(\bar\lambda^C_{\dot c,u}(r)\). The evaluated tensor is

\[
\begin{aligned}
&\sum_{x,y}\Big[
\epsilon_{\dot a\dot b}\delta_{\dot e\dot c}
(F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}\\
&\quad-\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
(F_{ADx}F_{Eyx}+F_{Ayx}F_{EDx})F_{BCy}\\
&\quad+\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
(F_{BDx}F_{Eyx}+F_{Byx}F_{EDx})F_{ACy}\Big]\\
&\quad\times\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v .
\end{aligned}
\tag{1}
\]

Both hatted output spinor indices remain open. All eight source
dotted assignments and all sixteen original barred output entries
are calculated. The evaluated momenta satisfy

\[
\hat p=\hat r=0,\qquad
p^2=r^2=(p+r)^2=s>0,\qquad p\cdot r=-s/2.
\tag{2}
\]

## 1. Completed finite comparison

The directly calculated, properly prepared action-breaking scalar
multiplying (1) is

\[
\boxed{
\frac{ig^3s}{(16\pi^2)^2}
\left[
-\frac1{24\epsilon^2}+\frac{11}{288\epsilon}
+\frac{497}{1728}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac{31}{144}\log\frac{s}{\mu^2}
+\frac1{24}\log^2\frac{s}{\mu^2}
\right]+O(\epsilon).}
\tag{3}
\]

The dilogarithm is the analytic continuation of
\(\operatorname{Li}_2(z)=\sum_{n\ge1}z^n/n^2\).
Equation (3) is exactly the original \(-i\) vector variation of
the independently calculated ordinary source coefficient in
[q2_open_physical_finite.md, equation (2)](q2_open_physical_finite.md).

The equality holds at every \(\epsilon\) by the explicit integral
identity and the separate proper-forest calculation below. The
Ward difference between these two calculated blocks therefore
vanishes, including its finite term, in (1)–(2). The overall local
source counterterm cancels the displayed poles with its original
sign. No finite coefficient is assigned to force this equality.

This is a statement about the specified tensor and kinematics.
Other source, antifield and bulk-restoring blocks, other open
Clifford tensors, nonzero external hatted momenta, derivative
sources, matter interactions and physical-current normalization
are not determined by (3). It is not the full \(Q_2\).

## 2. Original graphs and full denominators

The new calculation uses the original graph keys, action tensors,
Majorana permutations and weights. No original multiplicity is
changed. The 102 graphs have 1,632 complete propagator numerator
branches, of which 168 can contribute to (1) at barred momenta.

| Original theta path lengths | Graphs | Result before parameter integration |
|---|---:|---|
| \(1,2,2\) | 60 | The explicit polynomial in (10) |
| \(1,1,3\) | 42 | Zero in (1), after the full Gaussian tensor calculation |

For the first topology, changes of the two integration variables
give the original five denominators

\[
(k+\ell)^2,\quad(k+p)^2,\quad k^2,\quad
(\ell+r)^2,\quad\ell^2.
\tag{4}
\]

Their Schwinger parameters are \(x_0,x_1,x_2,x_3,x_4\).
The first polynomial is

\[
(x_0+x_1+x_2)(x_0+x_3+x_4)-x_0^2.
\tag{5}
\]

The second polynomial uses full continued scalar products:

\[
\begin{aligned}
&\big[(x_0+x_1+x_2)(x_0+x_3+x_4)-x_0^2\big]
(x_1p^2+x_3r^2)\\
&\quad-(x_0+x_3+x_4)x_1^2p^2
-(x_0+x_1+x_2)x_3^2r^2
+2x_0x_1x_3\,p\cdot r.
\end{aligned}
\tag{6}
\]

For the second topology the denominators are

\[
k^2,\quad(k+\ell)^2,\quad
(\ell+p+r)^2,\quad(\ell+r)^2,\quad\ell^2,
\tag{7}
\]

or the same expression with the middle external momentum \(r\)
replaced by \(p\), according to the original attachment. Its first
polynomial is
\((x_0+x_1)(x_1+x_2+x_3+x_4)-x_1^2\).
Its second polynomial is that expression multiplied by
\(x_2(p+r)^2+x_3r^2\), minus
\((x_0+x_1)[x_2(p+r)+x_3r]^2\).
No external-momentum expansion is used.

## 3. Complete continued numerator representation

The four original fermion propagators supply four momentum
factors. Their ordered gamma matrices, charge-conjugation
matrices, constant endpoints and open output endpoints are
retained.

For this Gaussian formula only, let \(A,B,C\) be the coefficients
of \(k^2,2k\cdot\ell,\ell^2\) in the Schwinger quadratic and
\(J,K\) its two linear vectors. They are read directly from (4)
or (7). The full means and covariances are

\[
\begin{aligned}
\langle k_M\rangle&=-\frac{CJ_M-BK_M}{AC-B^2},&
\langle\ell_M\rangle&=-\frac{AK_M-BJ_M}{AC-B^2},\\
\langle k_Mk_N\rangle_{\rm connected}
&=\frac{Cg_{MN}}{2(AC-B^2)},&
\langle k_M\ell_N\rangle_{\rm connected}
&=-\frac{Bg_{MN}}{2(AC-B^2)},\\
\langle\ell_M\ell_N\rangle_{\rm connected}
&=\frac{Ag_{MN}}{2(AC-B^2)}.
\end{aligned}
\tag{8}
\]

Each covariance additionally carries one inverse common
Schwinger scale. The scale integral gives
\(\Gamma(1+2\epsilon-j)\) for \(j\) covariances.

There are exactly ten Gaussian terms: the product of four means,
the six single-covariance choices with two remaining means, and
the three double-covariance pairings. The original matrix ordering
is unchanged. Both barred and hatted mean vectors in (8) remain
in this representation.

The "001" ledger stores all 1,632 complete continued numerator
branches, their full \(k,\ell,p,r\) coefficients, all open paths
and original metric connections. For the other seven dotted
assignments, the complete continued branches are recomputed and
their deterministic hashes are stored together with the evaluated
open coefficient polynomials.

The relation evaluated below uses (2). This representation is for
the selected 102 graphs; it does not assert completeness of every
tensor in the unrestricted external-hat amplitude.

## 4. Direct sum of the original Gaussian numerators

At barred external momenta, (1) requires at least two hatted
propagator momenta. Only the one-covariance and two-covariance
terms contribute. The common integral factor is

\[
\begin{aligned}
&\frac{e^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}
\Gamma(2\epsilon)}{(16\pi^2)^2}
\int_{x_i\ge0}\prod_{i=0}^4dx_i\,
\delta\!\left(1-\sum_{i=0}^4x_i\right)\\
&\hspace{28mm}\times
[\text{(5)}]^{-5+3\epsilon}[\text{(6)}]^{-2\epsilon}.
\end{aligned}
\tag{9}
\]

The complete numerator from the original graphs, before the
common \(g^3\) and tensor (1), is

\[
\begin{aligned}
\frac{i}{2}\Bigg\{&
x_1[\text{(5)}]^2p^2
-(x_1+x_2)
\big[(x_0+x_3+x_4)x_1p-x_0x_3r\big]^2\\
&+\frac{\text{(6)}}{2\epsilon-1}
\big[(\epsilon-1)(x_1+x_2)(x_0+x_3+x_4)
+2x_0(x_3+x_4)\big]\Bigg\}.
\end{aligned}
\tag{10}
\]

The denominator \(2\epsilon-1\) is the exact gamma recurrence
\(\Gamma(-1+2\epsilon)=\Gamma(2\epsilon)/(2\epsilon-1)\).
The explicit positive-\(\epsilon\) term comes from an actual
closed hatted metric cycle. Both are retained before expansion.

Equation (10) is checked as a polynomial identity for all eight
source dotted assignments and every output entry and colour.
No finite coefficient or desired Ward result is used in its sum.

## 5. Exact evaluation of the bare massless integral

Use the homogeneous projective scale in which (5), divided by
\(x_0+x_1+x_2\), is one. The exact change is

\[
x_0=\frac z{1-b},\quad
x_1=\frac{zt}b,\quad x_2=\frac{z(1-t)}b,\quad
x_3=y,\quad x_4=1-y-z,
\tag{11}
\]

where \(0<b,t<1\), \(y,z>0\), \(y+z<1\). Then

\[
\text{(5)}=\frac z{b(1-b)},\qquad
\frac{\text{(6)}}{\text{(5)}}=
y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
+\frac{zt(1-t)}b p^2.
\tag{12}
\]

Splitting the three inner parameters into their sum and two
fractions gives the measure
\([z/(b(1-b))]^2\,db\,dt\,dy\,dz/b\).

After removing the common
\(ie^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}
\Gamma(2\epsilon)/(16\pi^2)^2\), the direct graph density is

\[
\begin{aligned}
&z^\epsilon[b(1-b)]^{-\epsilon}
[\text{right side of (12)}]^{-2\epsilon}\frac{1-b}{2}\\
&\quad\times\left\{
\frac{t-t^2(1-b+bz)^2}{b}p^2
+2t(1-b+bz)y\,p\cdot r-b y^2r^2\right.\\
&\hspace{22mm}\left.
+\frac{\text{right side of (12)}}{z(2\epsilon-1)}
[(\epsilon-1)+(3-\epsilon)b(1-z)]
\right\}.
\end{aligned}
\tag{13}
\]

Subtract the independently evaluated density for \(-i\) times
the bare ordinary source,

\[
\begin{aligned}
&z^\epsilon[b(1-b)]^{-\epsilon}
[\text{right side of (12)}]^{-2\epsilon}t(1-b)\\
&\qquad\times
\left\{\left[\frac{1-t}{b}+t(1-z)\right]p^2
+y\,p\cdot r\right\}.
\end{aligned}
\tag{14}
\]

The difference is exactly

\[
\begin{aligned}
\frac1{2(1-2\epsilon)}
(\partial_b,\partial_y,\partial_z)\cdot
\Bigg\{&
b^{-\epsilon}(1-b)^{1-\epsilon}z^\epsilon
[\text{right side of (12)}]^{1-2\epsilon}\\
&\times
\left(\frac{b(1-b)}z,\ by,\ -b(1-z)\right)
\Bigg\}.
\end{aligned}
\tag{15}
\]

This derivative identity is checked for arbitrary
\(p^2,r^2,p\cdot r\). It is derived from the original breaking
integrands.

At (2), the denominator is the positive sum

\[
s\,y(1-y-z)+s\,z(1-y-z)t^2
+s\,yz(1-t+t^2)+\frac{szt(1-t)}b,
\qquad
1-t+t^2=\frac34+\left(t-\frac12\right)^2.
\tag{16}
\]

For \(1/2<\operatorname{Re}\epsilon<1\), all boundary integrals
in (15) vanish. The normal component on \(y+z=1\) is exactly
zero. The other integrated fluxes have the vanishing factors

\[
b^{\operatorname{Re}\epsilon},\qquad
(1-b)^{2-\operatorname{Re}\epsilon},\qquad
z^{\operatorname{Re}\epsilon},\qquad
y^{2-2\operatorname{Re}\epsilon}.
\tag{17}
\]

The independent
[q2_massless_boundary_review.md](q2_massless_boundary_review.md)
proves the integrated beta-function bounds, including joint
corners and absolute derivative integrability. Thus (15)
integrates to zero in a nonempty convergence strip, and the
identity continues meromorphically in \(\epsilon\).

The directly evaluated bare breaking scalar is consequently

\[
\begin{aligned}
\frac{ig^3s}{(16\pi^2)^2}\Bigg[
&\frac1{24\epsilon^2}
+\frac{17/96-\log(s/\mu^2)/12}{\epsilon}
+\frac{35}{64}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}\\
&-\frac{17}{48}\log\frac{s}{\mu^2}
+\frac1{12}\log^2\frac{s}{\mu^2}
-\frac{\zeta(2)}{24}
\Bigg]+O(\epsilon).
\end{aligned}
\tag{18}
\]

Its evaluated integral input is the exact massless source
calculation. Its equality to that input has now been established
from the original breaking graph sum and (15).

## 6. Independent massless proper-forest cographs

Only the inner subgraph is expanded to extract its ultraviolet
pole. The outer denominators keep their full massless momentum.
The original vertices have no momentum derivatives. An inner
cycle with \(f\) fermion lines and \(n\) total lines has degree
at most \(4+f-2n\le2\). Inner denominator terms through second
order therefore give the complete pole.

For \(2r\) inner momentum factors and denominator power \(r+2\),
the radial residue is exactly

\[
\operatorname*{Res}_{\epsilon=0}
\frac{\Gamma(\epsilon)}{2^r\Gamma(r+2)}
=\frac1{2^r(r+1)!}.
\tag{19}
\]

The inner Clifford segments remain open. Only an actual closed
inner metric cycle supplies an inner \(-2\epsilon\) factor,
which has no strict-MS pole. Outer metric cycles and output
spinor rows remain until cograph integration.

| Original cograph | Cycles per dotted assignment | Evaluation |
|---|---:|---|
| Two propagators | 120 | Exact massless bubble |
| Three propagators | 42 | Zero coefficient of (1) after allowed outer hatted metric sewing, with all outer barred momenta symbolic |
| One propagator | 144 | Polynomial massless tadpole, zero after an integration-variable shift |

The total is 306 cycles. Forty-two one-propagator cographs are
retained in the original two-forest routing, and 102 are its
omitted third cycles. The certificate verifies every omitted
cycle from its actual edge set. The three-propagator result
does not assert that its whole unrestricted inner tensor is zero.

For a two-propagator cograph, the exact shift gives
\(\ell^2+x(1-x)p^2\), or the analogous expression with \(r^2\).
In units
\(\Gamma(\epsilon)\Gamma(2-\epsilon)^2/\Gamma(4-2\epsilon)\),
the three needed mean-momentum beta ratios are

\[
\begin{aligned}
\frac{\Gamma(1-\epsilon)^2\Gamma(4-2\epsilon)}
{\Gamma(2-2\epsilon)\Gamma(2-\epsilon)^2}
&=\frac{2(3-2\epsilon)}{1-\epsilon},\\
\frac{\Gamma(2-\epsilon)\Gamma(1-\epsilon)\Gamma(4-2\epsilon)}
{\Gamma(3-2\epsilon)\Gamma(2-\epsilon)^2}
&=\frac{3-2\epsilon}{1-\epsilon},\\
\frac{\Gamma(3-\epsilon)\Gamma(1-\epsilon)}
{\Gamma(2-\epsilon)^2}
&=\frac{2-\epsilon}{1-\epsilon}.
\end{aligned}
\tag{20}
\]

The covariance term gives
\(\Gamma(\epsilon-1)p^2/[2\Gamma(\epsilon)]
=p^2/[2(\epsilon-1)]\).

Summing all original inner residues and full outer bubbles,
with their literal source, colour and Majorana signs, gives

\[
\boxed{
-\frac{ig^3p^2}{(16\pi^2)^2}
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)^2}
{2\epsilon\Gamma(4-2\epsilon)}.}
\tag{21}
\]

This scalar multiplies (1). All \(r^2\), mixed and unwanted output
entries cancel in the complete sum. Equation (21) holds for
every \(\epsilon\), source dotted assignment and external
adjoint colour. Its finite term is calculated from the actual
massless cographs.

At (2), (21) is

\[
\begin{aligned}
-\frac{ig^3s}{(16\pi^2)^2}\Bigg[
&\frac1{12\epsilon^2}
+\frac{5/36-\log(s/\mu^2)/12}{\epsilon}
+\frac7{27}-\frac5{36}\log\frac{s}{\mu^2}\\
&+\frac1{24}\log^2\frac{s}{\mu^2}
-\frac{\zeta(2)}{24}
\Bigg]+O(\epsilon).
\end{aligned}
\tag{22}
\]

Equations (18) and (22) give (3). Their nonlocal simple-pole
logarithms and finite \(\zeta(2)\) terms cancel exactly.

## 7. Reproduction and limits

The executables are
[q2_open_massless_breaking.py](q2_open_massless_breaking.py),
[q2_open_massless_breaking_forests.py](q2_open_massless_breaking_forests.py)
and [q2_open_massless_breaking_checks.py](q2_open_massless_breaking_checks.py).
The two sets of eight deterministic gzip ledgers retain all dotted
assignments. A complete representative replay and all-eight
identities are checked with:

    python stage30/q2_open_massless_breaking.py --dots 001 --check
    python stage30/q2_open_massless_breaking_forests.py --dots 001 --check
    python stage30/q2_open_massless_breaking_checks.py --check

Replacing "001" with any other assignment replays its complete
original calculation. Development files ending in "_limited"
are excluded from the deliverable.

The completed result is the finite ordinary source/action-breaking
comparison in (1)–(2), including all proper forests. No final
constant-spinor contraction, on-shell condition, auxiliary
elimination or equation of motion is used. Physical-current
normalization and the other source, theory, momentum and tensor
sectors listed after (3) remain necessary for a complete recovered
\(Q_2\).

