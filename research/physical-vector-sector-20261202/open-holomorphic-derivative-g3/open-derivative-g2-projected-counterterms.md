# Projected minimal-subtraction counterterms for the open relative first derivative

This audit concerns the two-field sector with one rigid ghost,
one dotted gluino and one physical vector of the insertion
\[
(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad
b_A=-\frac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}).
\]
The two color slots are open; the insertion transfer is unrestricted.
The aim is to specify a subtraction prescription rather than assign a
regulator-independent meaning to an off-shell \(s_1\) coefficient.

## The projection and subtraction convention

Use the physical projection already audited for
[the contracted source](../bmhv-bb-counterterm-physical-projection.md)
at fixed \(d=4-2\epsilon\). It sets complementary jets to zero but
does not set any scalar \(d-4\) to zero. The first functional
derivative of the tree action in one complementary canonical
direction vanishes on physical jets. The covariant derivative
in the relative source involves only the physical vector and
the projected minus gluino antifield, so the same statement
holds for its complementary canonical derivatives. These
tangentiality checks apply with a variable source test function:
integration by parts must not discard derivatives of it.

Apply a common \(\overline{\mathrm{MS}}\) subtraction to each
projected ordinary amplitude before computing its Ward contribution.
The input, bulk, and classical outgoing insertions are independent
amplitudes and are subtracted with their own computed barred pole
numerators. Define their lifts so their projected pole numerators are
epsilon-independent, with no additional finite input, outgoing,
or coupling normalization. A strictly evanescent counterterm may
still be needed in the full \(d\)-dimensional action. In the two tree
brackets considered here any such counterterm that vanishes under
the fixed-\(d\) projection cannot induce a finite physical piece,
by the tangentiality just checked. The remaining counterterm is the
explicit projected pole. This defines a projected prescription; it
does not assert that imposing a different basis on unprojected
operators gives the same result.

The stated finite bulk restorers for this rigid ray depend on the
physical vector alone or on the gluino antifield alone. The relative
source also includes only the vector and gluino antifield, not their
canonical partners. The direct tree bracket of either restorer
with the relative source vanishes identically, including every
derivative and both adjoint indices. This does not replace the
restorers in other Ward components or in bulk insertions.

## A finite ambiguity that is not a vanishing evanescent bracket

A projected change \(R\mapsto(1+(d-4)a)R\) in a numerator of a
subtracted pole \(-R/\epsilon\) induces the finite change \(+2aR\).
For the signed Ward combination incoming plus bulk minus outgoing,
let the two source lifts change by \(a_{\rm in},a_{\rm out}\).
Their net finite shift is \(2(a_{\rm in}-a_{\rm out})\) times the
sewn incoming pole. If the lifts of the two bulk pole entries
are changed by independent \(a_{\rm rigid},a_{\rm kinetic}\),
their net finite shift is \(2(a_{\rm rigid}-a_{\rm kinetic})\)
times the sewn rigid bulk pole. Both statements follow by retaining
\(d-4=-2\epsilon\) **before** the finite limit. In particular,
an arbitrary full-dimensional convention for the two lifts is not
equivalent to the projected convention without a finite map.

For a nonzero control use the first nonexceptional projection listed
in [the ordinary assembly](open-derivative-g2-two-point-bulk-and-ward.md).
The literal source's finite number shifts by \(13/12-11i/12\) if
only \(a_{\rm in}=1\), and by \(1-2i\) if only
\(a_{\rm rigid}=1\), in units \(t g^2/(4\pi)^2\).
These are distinct finite changes, not conventions for the symbol
\(\epsilon\).

## Independent symbolic pole replay

Write \(p\) for the dotted gluino momentum (color \(C\)) and \(q\)
for the vector momentum (color \(D\)). Use the invariant metric
\(\delta\) in an orthonormal Lie-algebra basis, with adjoint Casimir
\(f_{Xij}f_{Yij}=C_{\rm adj}\delta_{XY}\). The scaled exact
full-dimensional Taylor replay enumerates the incoming two-vector,
two-gluino, vector-antifield, antighost, and gluino-antifield graphs
before putting in any classical variation. The quartic two-vector
graph, both shifted-pair graphs, the two-gluino sector, and the
plus gluino-antifield sector have zero simple pole separately.
The other two-vector and minus gluino-antifield residues are not
assumed to cancel.

Sewing the remaining source residues using the free rigid variation
and the signed Majorana Euler derivative gives the following common
**incoming and outgoing** pole numerator in signed curvature-source
units (the literal insertion is \(-1/4\) times this normalization):
\[
\begin{aligned}
 &i(p_{+\dot2}\bar\lambda_{\dot1}-p_{+\dot1}\bar\lambda_{\dot2})
   (q_{+\dot2}V_{+\dot1}-q_{+\dot1}V_{+\dot2})\\
 &\quad\times\left[
 C_{\rm adj}(\delta_{AC}\delta_{BD}-\delta_{AD}\delta_{BC})
        \left(\frac{q_{+\dot1}}4-\frac{p_{+\dot1}}3\right)
   -\frac{q_{+\dot1}}4 f_{ABx} f_{CDx} \right].
\end{aligned}
\]
The outgoing rigid and gauge pole numerators are read from their
independent graph-residue tables. The exact comparison uses
antisymmetry of \(f\), the adjoint metric, and Jacobi; it does not
identify the two color structures by choosing \(SU(2)\). It checks
the full polynomial for arbitrary barred external momentum and vector
polarization and both dotted components, not just the four finite
probes. The two bulk pole numerators are equal and opposite by
the free completion identity, which is also checked symbolically.
Thus the sum of all three projected pole counterterm insertions,
including the common \(\overline{\mathrm{MS}}\) constant, is zero
in this sector. The distinct finite loop constants of the two bulk
form factors still contribute; they are not counterterms.

Under this stated projected prescription, the previously computed
bare finite sum is consequently also the finite Ward coefficient
at each of the four independently matched ordinary probes. In
particular the literal first value is \(71/96-19i/32\) in units
\(t g^2/(4\pi)^2\). This conclusion does not compute the ordinary
finite Ward amplitude at unrestricted momentum, does not check
the other exterior field/ghost/antifield sectors, and does not
determine the higher powers of \(g\).

[Incoming pole census](out/open-relative-g2-projected-poles.json) ·
[Exact pole and counterterm comparison](out/open-relative-g2-projected-counterterms.json).

    OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g2-projected-poles.py
    OPENBLAS_NUM_THREADS=1 python check-open-derivative-g2-projected-counterterms.py
