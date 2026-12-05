# One finite output change removes the entire input-bracket-kernel projection

This note concerns the fixed one-derivative spin and local momentum projection
of the [arbitrary-color BMHV result](relative-open-color-polynomial.md).
It does **not** change the direct projected BMHV prescription. It identifies
a specific different finite outgoing convention and its effect on every
color in that projection.

Use the relative curvature source
\[
-\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B-
                 \widehat f_A(\nabla_{+\dot1}\widehat f)_B\big).
\]
The literal relative \(b\) source, with \(b_A=-\widehat f_A/4\), has
minus one quarter of each coefficient below. The exterior fields are
\(\bar\lambda^C_{\dot1}(0), V^D_{+\dot1}(p_1), V^E_{+\dot1}(p_2)\);
\(a=(p_1)_{+\dot2}\) and \(b=(p_2)_{+\dot2}\) are the two retained momentum
components. Let \(S_C,S_D,S_E\) be the three middle-bracket rows in the
original color table.

## The exchange map

Write \(C_{XYZ}=\langle[X,Y],Z\rangle\) in the invariant pairing and define
\(C_{\rm adj}\) by \(C_{Acd}C_B{}^{cd}=C_{\rm adj}\langle A,B\rangle\)
for a simple gauge algebra. Let \({\rm ad}(A)\) denote the linear map
\(X\mapsto[A,X]\). Suppressing \(tg/2\), the ordered classical output has
color \(C_{Acd}\langle B,e\rangle-C_{Bcd}\langle A,e\rangle\) on
\(\bar\lambda^c_{\dot1}f^d_{++}f^e_{++}\).
The sum of the two adjoint pair exchanges in
[the earlier matching test](finite-output-matching.md) acts on the
gluino and first curvature, then on the gluino and second curvature. The
sum is well defined on the symmetric curvature slots.

For the first exchange, the contracted color, before spectator pairing and
source antisymmetrization, is
\[
C_{Acd}C_{cCu}C_{dDu}
= \operatorname{Tr}_{\rm adj}\big({\rm ad}(A){\rm ad}(D){\rm ad}(C)\big)
= \tfrac12 C_{\rm adj} C_{ACD}.
\]
Here the left-hand contraction denotes \(C_{Acd}C_{cCu}C_{dDu}\) in an
orthonormal color basis. The trace equality follows by writing the three
matrix entries in the invariant pairing, where adjoint actions are skew.
In particular the trace is odd under reversal; it is half the trace
with \([{\rm ad}(D),{\rm ad}(C)]\). Using
\(\operatorname{Tr}_{\rm adj}({\rm ad}(X){\rm ad}(Y))
=-C_{\rm adj}\langle X,Y\rangle\) gives the last equality. Thus this part
is \(C_{\rm adj}/2\) times the symmetrized classical output.

For the second exchange, the unswapped contraction for a single placement
is \(C_{AcD} C_{cCu} C_{BEu}\) in an orthonormal basis. With the inverse
pairing understood, this equals
\(-\langle[E,[C,[D,A]]],B\rangle\). Subtracting the exchanged source slots
and adding the two placements gives \(2S_C\): the source-slot swap
reverses the three skew adjoint actions and supplies a minus sign.

Define the new finite outgoing map by multiplying the sum of both
exchanges, minus \(C_{\rm adj}/2\) times the identity, by
\(-4g^2/(4\pi)^2\). This map is gauge equivariant. The pair exchanges
and identity are invariant color maps, and they multiply covariant fields
at the same point. 
The \(tg/2\) factor and the product of the two linear curvatures
\((-ia)(-ib)=-ab\) turn the second-exchange color \(2S_C\) into
\(-abS_C\) in \(g^3/(4\pi)^2\) units after stripping the ghost.
Consequently the specified finite map adds \(+4abS_C\) to the
renormalized outgoing subtraction. It shifts the extracted polynomial
by \(-4abS_C\), not \(+4abS_C\).

## What survives in this convention

The remaining polynomial in curvature-source units is
\[
\tfrac16(a^2-7ab-2b^2)(S_C-S_D)
+\tfrac16(-2a^2-7ab+b^2)(S_C-S_E).
\]
Both differences factor through \([A,B]\), as in the
[commuting-input test](commuting-input-su3.md). Hence the entire
projection on \(\ker(\bigwedge^2\mathfrak g\to\mathfrak g)\) vanishes,
not just the individual neutral Cartan example. In particular the
two SU(3) checks change from \(-3ab\) and \(-12ab\) respectively to zero
in the literal relative \(b\) source. This does not erase their values
in the original prescription.

The pure momentum squares do not change. More generally, an algebraic
color mixing confined to \(\bar\lambda_{\dot1} f_{++} f_{++}\) can
only change \(ab\) on this specific projection, because each curvature
must supply one linear vector leg. This is not a claim of invariance
under all outgoing operator redefinitions with derivatives, antifields,
or independently introduced supersymmetry source partners.

Run **node replay_finite_output_exchange_colors.js** for the exact
color-only check. It verifies both pair exchanges and the shifted
polynomial on all 243 SU(2) and 32,768 complexified SU(3) basis assignments,
including the two existing SU(3) probes using the actual inverse trace
metric. These are algebraic checks, not new loop integrations. The
prescribed independent outgoing source matching and the general external
spin and momentum tensor remain open.
