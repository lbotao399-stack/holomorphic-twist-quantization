# A nonzero properly prepared ordinary two-loop open source pole

The source is the original ordered
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\).
The outputs are
\(\widehat V_M^D(p)\) and \(\bar\lambda^C_{\dot c,u}(r)\).
Both external momenta are arbitrary independent barred momenta.
The original hatted vector index \(M\) and the output hatted spinor
index \(u\) remain open.

The coefficient of \(p\!\cdot r\) in the ordinary two-loop source
pole is nonzero. Its proper source counterterms have exactly zero
\(p\!\cdot r\) coefficient, so the result below is already prepared
with respect to proper ultraviolet subgraphs.
It is an ordinary source counterterm calculation, not an
identification of \(Q_2\).
The coefficient of \(p^2\), the finite outer amplitude, the open
classical partner and physical current matching remain separate.

## 1. Complete original source graphs

The full original coupling-degree-three, two-loop source census has
1,152 one-particle-irreducible attachments:

| Actual original graph class | Attachments | Consequence for \(p\!\cdot r\) |
|---|---:|---|
| The external gaugino is an untouched source factor | 576 | Every internal momentum is independent of \(r\) |
| The source-source fermion path has one gaugino-vector vertex | 288 | It is the complete zero ordinary two-gaugino/one-vector bubble |
| The source-source path has two such vertices and carries the external vector | 288 | The nonzero finite ordinary triangle is sewn to the third source gaugino |

All three-vector, four-vector and ghost vertices are included before
these classes are established. The last class contains exactly three
original gaugino-vector vertices. Its source-source fermion path,
its third-source-to-output fermion path, and the internal vector
propagator are recorded in the complete ledger.

The 576 spectator graphs may contain other nonzero coefficients;
they are not declared zero. Their \(p\!\cdot r\) coefficient is
zero because \(r\) enters only the untouched external source field.
The complete one-vector bubble in the second class is zero for
arbitrary barred and hatted subgraph momenta, before taking a
Laurent coefficient.

## 2. Original Majorana and colour signs

For active source slots \(A,B\) and untouched third source slot
\(E\), the three literal action colour tensors in one orientation are

\[
F_{ADx}F_{xyB}F_{EyC}.
\tag{1}
\]

The corresponding retained colour tensor is

\[
F_{ADx}F_{Byx}F_{ECy}.
\tag{2}
\]

The second and third factors in (1) each change sign in passing
to (2), so their product has positive sign.
The four original fermion propagator phases give
\((-i)^4=1\); the original vector propagator is
\(+\widehat g_{MN}/q^2\) and gives \(+1\).
This is the literal sign in `stage25/bmhv.py` and in the frozen
exact two-loop engine. The former minus sign in this paragraph
was incorrect; the correction is recorded in
[q2_vector_propagator_correction.md](q2_vector_propagator_correction.md).
The action coefficient is
\((1/2)^3/3!=1/48\).
The actual Wick permutation and path-momentum reversal signs are
calculated for every attachment.

There are 48 attachments for each ordered inner colour chain and
each active source pair. Their complete sums, before the final
Clifford reordering, are:

| Active pair, remaining source factor | First inner colour chain | Second inner colour chain | Sum per chain |
|---|---|---|---:|
| \(A,B;\ E\) | \(F_{ADx}F_{Byx}F_{ECy}\) | \(F_{Ayx}F_{BDx}F_{ECy}\) | \(+1\) |
| \(A,E;\ B\) | \(F_{ADx}F_{Eyx}F_{BCy}\) | \(F_{Ayx}F_{EDx}F_{BCy}\) | \(-1\) |
| \(B,E;\ A\) | \(F_{BDx}F_{Eyx}F_{ACy}\) | \(F_{Byx}F_{EDx}F_{ACy}\) | \(+1\) |

The common \(g^3\) is omitted from the last column.
The middle row retains the actual graded interchange of the
original source fermions. No colour identity, colour trace or
equation of motion is used.

## 3. The full inner source amplitude is retained

Use the exact all-\(\epsilon\) ordinary triangle in
[q2_pair_triangle_finite.md](q2_pair_triangle_finite.md).
For its first momentum barred, its scalar/spinor kernel before
the original \(-ig^2\) colour coefficient is

\[
\begin{aligned}
&-\frac{2\epsilon_{\dot a\dot b}}{16\pi^2}
e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon\Gamma(1+\epsilon)
(s_0^T\widehat C\Gamma^{[MNR]}s_0)\hat q_R\\
&\quad\times
\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
\frac{x_0[(1-x_0)p^2+x_2p\!\cdot q]}
{\left[x_0(1-x_0)p^2+x_2(1-x_2)q^2
                   +2x_0x_2p\!\cdot q\right]^{1+\epsilon}}
\,dx_0\,dx_2 .
\end{aligned}
\tag{3}
\]

The internal vector has momentum \(q\) at this triangle and
\(-q\) at the remaining original gaugino-vector vertex.
Momentum conservation gives the spectator fermion propagator
momentum \(r-q\). Its hatted numerator is \(-\hat{\slashed q}\).
The remaining scalar denominators are \(q^2(q-r)^2\).

Only the hatted part of that propagator contributes to this
coefficient. Its barred part would leave one hatted loop vector
unpaired in the remaining rotational integral.
The original remaining spinor matrix therefore contains
\(\Gamma^T\Gamma_N\), with the external \(\dot c,u\) index open.
The four-dimensional factor is
\(\delta_{\dot e\dot c}\).

## 4. Exact ultraviolet coefficient of \(p\!\cdot r\)

For this mixed quadratic coefficient, only the numerator
\(x_0x_2p\!\cdot q\) in (3) and the linear term in the second
outer denominator contribute:

\[
\frac{1}{(q-r)^2}
=\frac1{q^2}+\frac{2q\!\cdot r}{(q^2)^2}
+\text{terms with two or more factors of }r.
\tag{4}
\]

The inner coefficient \(-2\), the spectator hatted numerator
\(-\hat q_T\), and the second term in (4) give \(+4\).
No external momentum is put on shell.

To separate the infrared endpoint of this ultraviolet Taylor
coefficient, introduce the positive auxiliary mass \(m\) in the
remaining radial integral. Its exact full-dimensional tensor factor is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}q}{(2\pi)^{4-2\epsilon}}
\frac{\hat q_R\hat q_T\bar q_\mu\bar q_\nu}
     {(q^2+m^2)^{4+\epsilon}}\\
&\qquad=
\frac{e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon}
     {16\pi^2}
\frac{\Gamma(2\epsilon)}{4\Gamma(4+\epsilon)}
(m^2)^{-2\epsilon}\,
\hat g_{RT}\bar g_{\mu\nu}.
\end{aligned}
\tag{5}
\]

The barred-hatted cross metrics are zero.
The factor \(1/4\) in (5) is exact:

\[
\frac{\Gamma(4-\epsilon)}
{\Gamma(2-\epsilon)(4-2\epsilon)(6-2\epsilon)}
=\frac14 .
\tag{6}
\]

The two loop dimensions have not been replaced by four in this
calculation. In particular, the complete inner exponent produces
\(\Gamma(2\epsilon)\), not \(\Gamma(\epsilon)\).

The parameter factor is convergent at \(\epsilon=0\):

\[
\begin{aligned}
&\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
x_0x_2\,[x_2(1-x_2)]^{-1-\epsilon}\,dx_0\,dx_2\\
&\qquad=\frac12
\frac{\Gamma(1-\epsilon)\Gamma(2-\epsilon)}
     {\Gamma(3-2\epsilon)} .
\end{aligned}
\tag{7}
\]

Combining (3)–(7), the mixed ultraviolet scalar, before its
original Wick/colour factor and final Clifford reordering, is

\[
\begin{aligned}
&\frac{p\!\cdot r}{(16\pi^2)^2}
e^{2\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{m^2}\right)^{2\epsilon}\\
&\quad\times
\frac{
\Gamma(2\epsilon)\Gamma(1-\epsilon)\Gamma(2-\epsilon)
}{
2(1+\epsilon)(2+\epsilon)(3+\epsilon)\Gamma(3-2\epsilon)
}
\\
&\qquad=
\frac{p\!\cdot r}{48(16\pi^2)^2\epsilon}
+\text{terms finite in }\epsilon .
\end{aligned}
\tag{8}
\]

Equation (8) is an infrared-rearranged ultraviolet Taylor
coefficient. Its finite term is not assigned to the physical
finite source amplitude.
The pole is independent of the auxiliary mass.

## 5. The overlapping proper source pole is retained before expansion

Every proper one-loop cycle of the 288 surviving graphs is
enumerated. Each graph has:

1. The ordinary pair-to-two-vector triangle, with superficial
   degree one and the exact zero pole proved in the preceding packet.
2. The overlapping ordinary pair-to-two-gaugino triangle, with
   superficial degree zero.
3. A cycle with superficial degree \(-1\), which is ultraviolet
   convergent.

The second item uses the complete open pole calculated in
[Stage 29](../stage29/source_pole.md). For example, the active
\(B,E\) pair has source counterterm

\[
\begin{aligned}
&\delta
[\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}]^{(1)}
 \big|_{\Lambda^X_u,\Lambda^Y_v}\\
&=-\frac{g^2}{64\pi^2\epsilon}\sum_z
F_{BXz}F_{EYz}
\left\{
\sum_{M,N}
[\gamma_N\gamma_M]_{\bar\lambda_{\dot b},u}
[\gamma_N\gamma_M]_{\bar\lambda_{\dot e},v}
-(d-4)
[1]_{\bar\lambda_{\dot b},u}
[1]_{\bar\lambda_{\dot e},v}
\right\}\\
&\quad+\frac{g^2}{64\pi^2\epsilon}\sum_z
F_{BYz}F_{EXz}
\left\{
\sum_{M,N}
[\gamma_N\gamma_M]_{\bar\lambda_{\dot b},v}
[\gamma_N\gamma_M]_{\bar\lambda_{\dot e},u}
-(d-4)
[1]_{\bar\lambda_{\dot b},v}
[1]_{\bar\lambda_{\dot e},u}
\right\}.
\end{aligned}
\tag{9}
\]

The first source index in each bracket includes its original
constant hatted spinor; the output index is open.
The explicit subtraction in (9) removes the closed internal
hatted scalar already identified in Stage 29, while retaining
the independent open rank-one and rank-two tensors.
Equation (9) is not replaced by its fixed-output-spinor value.

This local pole has no momentum dependence. Its remaining graph
has the third original source gaugino and one original
gaugino-vector vertex. All six remaining attachments are retained.
The external gaugino is a source-vertex spectator in all six.
Thus their complete scalar bubble and open Clifford tensor depend
on \(p\) and \(\epsilon\), but not on \(r\).

Consequently the complete counterterm (9), including every
Laurent coefficient and every open spinor tensor, has exactly
zero \(p\!\cdot r\) coefficient in this remaining graph.
This is the calculation of the proper forest in the channel of
interest. It does not declare the forest zero in its \(p^2\)
coefficient.

The one-loop ordinary bulk counterterm remainders at total
coupling degree three have the same spectator property.
Their complete census has 24 gaugino-kinetic insertions and six
gaugino-vector counterterm insertions. Vector, ghost and auxiliary
quadratic counterterms and the remaining cubic species have no
one-particle-irreducible graph in this output block.
Their external gaugino remains at the source in all thirty
nonempty attachments. Hence they also have no \(p\!\cdot r\)
coefficient, for arbitrary scalar Laurent coefficients.
An action antifield has no propagator and cannot occur in this
ordinary field-output block.

## 6. Complete prepared open pole

The actual Clifford order after (5) is

\[
\sum_{N,T}
(s_0^T\widehat C\Gamma^{[MNT]}s_0)
(s_0^T\widehat C\Gamma^T\Gamma_N)_u
=-\sum_{n,r}
(s_0^T\widehat C\Gamma^{[Mnr]}s_0)
(s_0^T\widehat C\Gamma_{[nr]})_u .
\tag{10}
\]

The scalar part of \(\Gamma^T\Gamma_N\) contracts two indices
of the antisymmetric rank-three tensor and is zero.
Combining (8), (10) and the complete original signs gives

\[
\boxed{
\begin{aligned}
&\left.
R'\Gamma^{(2)}
\left[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e};
\widehat V_M^D(p),\bar\lambda^C_{\dot c,u}(r)
\right]\right|_{(p\cdot r)/\epsilon}\\
&=-\frac{g^3(p\!\cdot r)}
{48(16\pi^2)^2\epsilon}
\sum_{x,y}
\Big[
\epsilon_{\dot a\dot b}\delta_{\dot e\dot c}
(F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}\\
&\qquad
-\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
(F_{ADx}F_{Eyx}+F_{Ayx}F_{EDx})F_{BCy}\\
&\qquad
+\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
(F_{BDx}F_{Eyx}+F_{Byx}F_{EDx})F_{ACy}
\Big]\\
&\quad\times
\sum_{n,r'}
(s_0^T\widehat C\Gamma^{[Mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u .
\end{aligned}}
\tag{11}
\]

Here \(R'\) is the original subtraction of proper ultraviolet
subgraphs, before the overall pole is removed.
The corresponding ordinary overall source counterterm is the
negative of (11).
The momentum named \(r\) and the summed hatted index \(r'\)
are distinct.
Every original source dotted index and colour remains in (11).
The complete colour/dotted tensor is nonzero; the certificate
evaluates its entire \(\mathfrak{su}(2)\) colour and dotted-index
array as an independent check.

The remaining open row in (11) must not be contracted with
the fixed source spinor.
That contraction would give a rank-two transpose zero and
would erase this ordinary source counterterm.
Varying the hatted vector in (11) generates precisely the
rank-three, open-rank-two, open-rank-one tensor identified in
the finite-triangle packet.

## 7. Verification and scope

[q2_outer_source_pole.py](q2_outer_source_pole.py) has 4,676
exact checks. It records all 1,152 original source graphs and
their relevant proper boundaries, all 288 literal Majorana
attachments, the exact full-dimensional radial and parameter
integrals, all six overlapping-source remaining graphs, and all
thirty ordinary bulk-counterterm remainders.
The complete deterministic graph ledger is
[q2_outer_source_pole_graphs.json.gz](q2_outer_source_pole_graphs.json.gz).

The reproduction command is
\(\texttt{python stage30/q2_outer_source_pole.py --check}\).
The check compares the complete decompressed original graph
ledger, not a graph count alone.

Equation (11) is a nonzero, properly prepared, ordinary open
source pole. The open classical partner, the complete
source-recovery difference and the physical current
normalization must still be calculated before identifying a
coefficient of \(Q_2\).
