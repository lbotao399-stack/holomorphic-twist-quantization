# Independent scope review of Stage 31

This is an internal analytic and implementation-scope review. It checks
what the calculation packets establish and which inputs of the original
Ward recovery still remain. It does not add a physical charge
coefficient or award a new assessment score.

## Accepted scope of the calculations

| Packet | Calculated result | Boundary retained |
|---|---|---|
| Nonabelian matter gauge Ward identity | Complete specified one-loop, order-\(g^3\), antifield-free \(c\Psi\Psi\) local breaking and its cancellation by the previously calculated kinetic, vertex, and gauge-generator counterterms | \(W=0\), the stated original gauge and massless convention, nonexceptional barred external momenta. Unexpanded continued kernels are retained; finite form factors with general external hatted momenta and other Ward channels are separate |
| Three-loop derivative self-energy family | All twelve assignments of two original gauge/matter self-energies to the two source gaugino lines, exact Gamma kernels for every ordinary derivative word, and complete scalar Laurent tables through derivative degree two | Zero total source momentum, zero matter masses and superpotential couplings, the specified order-\(g^6\) family. Overall regular open-basis subtraction, finite restoring insertions, other topologies, and physical-current matching remain separate |
| Complete chiral two-loop ordinary source | All eighteen topology/flavour classes, 1,504 original contractions and seventeen distinct flavour tensors, including every actual proper subtraction, overall strict pole, fixed finite bulk insertion and full continued output row | Gauge coupling and masses zero, coupling degree \(y^3\bar y\), scalar-output momentum zero and full continued fermion momentum \(p^2>0\). General two-output momentum, other source/output sectors and current matching remain separate |
| Actual cubic-antiscalar partner | All 288 original two-Majorana contractions, combined into three canonical flavour classes with complete open charge matrices | The same massless coupling sector and ordered momenta \(0,p\). The partner's zero \(\phi F\) channel is a separate complete species-census result |
| Local scalar–auxiliary source Ward coefficient | All eleven nonzero \(\phi F\) flavour coefficients; one-multiplet coefficient \(137\,i\sqrt2\,\bar y y^3/[216(16\pi^2)^2]\) | The stated source and local tensor sector. The calculated two-fermion ordinary/partner/lower contribution retains a possible finite two-loop antifield term and is not promoted to a complete two-fermion Ward operation |
| Exchanged primitive source routing | Both scalar/fermion momentum assignments of the first primitive, their exact unequal hatted coefficients, and the corrected selected finite source/partner comparison | This exchanged routing has not been calculated for every other ordinary class |
| Closed-fermion-triangle ordinary source zeros | Two original ordinary flavour classes, 192 labelled contractions, and their actual proper triangle counterterms | The bare source zeros are established with scalar-output momentum zero; the proper triangle is evaluated at general subgraph momenta before subtraction. Actual partners and composed lower-source operations are separate |

The derivative result concerns the ordinary-derivative terms in the
expansion of an ordered covariant source. A covariant derivative can
also supply a gauge connection at the source. Those original
connection-source graphs have not been supplied by multiplying the
ordinary answer by a covariant derivative.

## Open tensors and subtractions

The nonabelian cancellation retains both original Majorana output
indices. Its finite barred local calculation is not substituted for
its unintegrated continued kernels in a higher-loop graph.

The three-loop family keeps barred and hatted momenta distinct, and
retains the two original output columns. Its explicit finite scalar
contribution from a closed hatted metric is one coefficient of the
regular open Clifford expansion. It does not replace the remaining
open hatted tensors or the complete finite amplitude.

Derivative source subgraphs are retained. They acquire additional
divergent candidates at derivative degree two, and an original
nonzero local pole is exhibited in the independent forest review.
Their contributions vanish because their actual cographs are
polynomial massless tadpoles. This is not an assertion that their
counterterms vanish. Physical masses would change those cographs and
are not included in that conclusion.

In the chiral calculation the ordinary source output, its classical
variation, and the actual classical-partner insertion are distinct
terms. In particular the open source-row/rigid-ghost-row tensor is
not equated to the partner's complete Majorana two-fermion matrix.
The ordinary finite constants alone do not supply a Ward-recovered
charge coefficient. The complete local \(\phi F\) result combines the
eighteen-class ordinary table with a fresh all-flavour species census
of the actual partner and lower sources. Both have zero irreducible
\(\phi F\) output. The direct bulk bracket retains the original
antiscalar spectator, while a possible finite antifield term acting
on that spectator can produce two fermions but cannot produce
\(\phi F\). Thus the eleven displayed scalar–auxiliary coefficients
are complete in the stated sector without assuming a particular
unknown two-loop antifield restoration.

The complete actual partner has three nonzero two-fermion flavour
classes, with 288 original contractions. The only nonzero composed
local lower source has sixteen irreducible two-fermion contractions.
Its exact mixed barred/hatted tensor retains an external hatted
momentum, so it has no local coefficient without such a momentum.
For one multiplet the calculated ordinary/partner/lower density is
\[
\frac{i\sqrt2\,\bar y y^3}{(16\pi^2)^2}
\left[
\frac{137}{216}(\psi_+\psi_-+\phi F)
-\frac38\Psi^\alpha
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}\Psi^\beta
\right].
\]
Its \(\phi F\) term is complete. The two-fermion term still requires
\((\Gamma^{(2)}_{\mathrm{finite,antifield}},\bar\phi_i)\psi_+^j\).
Original one-ended antifield vertices exclude ordinary loop corrections
but do not determine every finite restoring vertex.

In particular, a finite canonical generator proportional to
\(\int\bar\phi^\ddagger\phi\) induces a
\(\bar\phi^\ddagger Q_0\phi\) term and its canonical completion.
It changes the two-fermion action on the fixed source while leaving
the protected \(\phi F\) block unchanged. Zero independent
homogeneous finite changes excludes an arbitrary additional mixing;
it does not calculate the particular required two-loop restoring
solution. A complete two-fermion source-Ward claim is therefore
withheld until that sector is fixed.

A full finite two-fermion Ward vertex at momenta \(0,p\) also
requires the ordinary source kernel with the scalar and fermion
momentum assignments exchanged. The review identified this missing
input, and the exchanged kernel was subsequently calculated from its
original 96 contractions and independently integrated. The exchanged
coefficient minus the preceding coefficient is exactly
\[
\frac{19-12\zeta(3)}{120}\frac{\hat p^2}{p^2}
\left(3-\frac{\hat p^2}{p^2}\right).
\]
Thus flavour symmetry does not imply equality of the finite momentum
kernels. The corrected two-fermion expression uses the two distinct
coefficients and satisfies antisymmetry under joint exchange of output
indices and momenta. Its momentum-independent local matrix has the
common ordinary coefficient \(1/6\). No hatted output is closed to
obtain that statement.

The two closed-triangle zeros retain their proper bulk triangle before
its pole is taken. The mixed-chirality triangle vanishes by its
single-hatted-generator trace. The three-hatted trace is retained as
an antisymmetric tensor; its integrated numerator vanishes because
the Gaussian loop mean lies in the span of the two external subgraph
momenta. This gives a zero complete triangle at general subgraph
momenta, and hence a genuinely zero proper counterterm.

## Verification interpretation

The nonabelian review separately reconstructs the original action
breaking and finite counterterm signs, then proves the cancellation
using \(\rho,\rho^T\) identities for arbitrary representations. Its
recorded loop-numerator input is stated explicitly.

The derivative forest review proves the arbitrary-order graph
classification and zero-cograph statement. It independently replays
twelve Laurent coefficients of three new pure-gauge derivative
blocks. This does not claim an independent numerical replay of every
matter and mixed block in the larger primary table.

The exchanged-primitive review independently derives all sixty tensor
monomials, both exact Gamma quotients, the finite coefficient and the
correct momentum-dependent fermion exchange. Its scalar boundaries
reuse the separate independent primitive reviewer, and its literal
96-graph census is explicitly attributed to the original-source
certificate.

The source-triangle review independently derives all 120 angular
monomials and four exact Gamma quotients, evaluates the mixed proper
source counterterm, and verifies its nonzero local overall pole
\(-1/(4\epsilon)\). The fresh local-Ward review imports no source
graph engine: it re-enumerates the actual partner and all local
lower-source species, retains the one-field evanescent source, and
derives the complete mixed rank-two lower tensor before its local
coefficient is read.

The runner checks existing certificates in separate interpreters.
A missing certificate or failed child process fails the runner.
Its result certifies the declared calculations; it does not close
uncalculated physical sectors.

## Remaining requested conclusion

No combination of these packets establishes the full physical
\(Q_1,Q_2,Q_3\) for all anomaly-free renormalizable off-shell
\(\mathcal N=1\) theories. The remaining original source/partner
graphs, mixed interactions, relevant couplings, covariant
connection-source terms, complete finite restoring/contact terms,
and joint physical-current normalization must still be calculated.
The ordinary-source results and the nonabelian compatibility result
are concrete inputs to that calculation.

The next calculations, ordered by direct reuse of the evaluated
integrals, are:

1. Determine the finite two-loop antifield restoring terms, or prove
   that an explicitly fixed classical-linear-antifield normalization
   is compatible with the required two-loop bulk restoration. This
   resolves the remaining local two-fermion source-Ward ambiguity.
2. Evaluate the remaining exchanged ordinary momentum assignments and
   the complete weighted continued lower-source matrices. The actual
   three-class partner is already complete, but the global finite
   two-fermion comparison cannot use one ordinary routing in both
   antisymmetrized positions.
3. Evaluate general two-output momenta and ordered
   derivative sources, including their original connection vertices.
   The explicitly unequal exchanged primitive demonstrates why a
   finite momentum kernel cannot be inferred from flavour symmetry.
4. Complete mixed gauge/Yukawa and relevant-coupling sectors, together
   with the interacting supersymmetry and antifield identities not
   contained in the calculated one-loop gauge channel.
5. Evaluate the local physical-current insertion and its source contact
   terms in the same finite normalization. This is the remaining
   identification of the original source/BV operation with the
   normalized physical \(Q_1,Q_2,Q_3\), rather than an identification
   supplied by the ordinary amplitudes alone.
