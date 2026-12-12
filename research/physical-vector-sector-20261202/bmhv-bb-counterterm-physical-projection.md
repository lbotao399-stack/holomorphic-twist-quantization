# Physical projection of one-loop BMHV counterterm brackets

This note audits the **tree counterterm part** of the one-loop
contracted \(bb\) Ward identity separately from the primitive
integrals. Use the [pinned physical action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex),
Feynman gauge after the antighost shift, the fixed chiral
supersymmetry ghost, and \(d=4-2\epsilon\). The active local
BV variables are the fields and their antifields; this audit
uses counterterms independent of the constant translation
ghost and its antifield, as in the pinned prescription.
In particular it does not treat removing both translation
coordinates as a Poisson quotient on arbitrary functionals.

## Projection at fixed regulator

Use \(\pi\) for literal restriction to physical exterior jets:
all hatted derivatives and hatted vector slots are set to zero;
a spinor is restricted to the given normalized physical hat
spinor, an antifield to its dual. Keep \(d-4\) as a scalar,
without setting it to zero. The barred momenta and the local
source \(J(x)\) are arbitrary; \(J\) has no hatted derivative.
Retain both spinor chiralities and all physical ghost, auxiliary
and antifield components in this restriction.

In active canonical field–antifield pairs the complement
is symplectically orthogonal to the physical pairs. The
normalized constant hat spinor and its dual make the
physical spinor pair a canonical pair with no
dimension-dependent normalization. There is no term linear
in **exactly one** complementary jet in the pinned tree
action with all other jets physical:

| Action part | Why a single complementary jet gives zero |
|---|---|
| Yang–Mills, gauge fixing and Faddeev–Popov terms | Metric pairings require another hat vector/index or a hat derivative. |
| Majorana kinetic and gauge connection terms | A barred gamma leaves the hat spinor unchanged. One hat gamma between two physical hat spinors gives zero by antisymmetry of its pairing with the same commuting hat spinor. A hat derivative is zero on physical jets. |
| Vector antifield rigid variation and shifted antighost partner | The same one-gamma pairing kills one hat-vector component. A barred vector and physical rigid ghost select the physical spinor component. |
| Gaugino antifield curvature term | A barred commutator of gamma matrices acts trivially on the hat spinor. A mixed spin matrix contains just one hat gamma and its contraction with two physical hat spinors is zero. A two-hat curvature requires a hat derivative or two hat vectors. |
| Auxiliary and ghost antifield terms | Only the identity in the hat spinor factor occurs at a scalar auxiliary slot; the covariant-derivative terms have the one-gamma rule already listed. Gauge multiplication acts only on color. The translation/closure bilinear vanishes on the normalized fixed chiral ray: its barred vector bilinear vanishes by chirality and its hatted vector bilinear by the one-gamma pairing. |

Equivalently every complementary **canonical** first
derivative of the action vanishes after restriction.
Functional derivatives here include integration by parts,
which preserves the ideal of complementary jets; this
does not discard total derivatives of the density \(bb\)
against its arbitrary source. The restriction of the
action itself is the physical action, with no exposed
factor of \(d-4\): the retained contractions are all barred
and the surviving spin pairings are normalized to one.

Let \(S_d\) and \(S_4\) denote the BMHV action and its physical
restriction in a common antibracket convention. For an
arbitrary active local polynomial \(A\), the tangential
first-derivative test yields the exact identity
\[
 \pi\{S_d,A\}_d=\{S_4,\pi A\}_4.
\]
Similarly, for the prescribed physical lift of
\(O_J=\int J\,bb\), which depends on no complementary
canonical coordinate,
\[
 \pi\{B,O_J\}_d=\{\pi B,O_J\}_4.
\]
In the second equality \(B\) can be any active local
counterterm. This equality uses the specific lift of the
source, not just its value on physical jets. A simultaneous
change of the tree action and the source lift that spoils
the tangential test is not covered.

## Apply before the Laurent limit

Let \(B\) be the one-loop bulk counterterm, including its
finite part, and \(A\) the one-loop input counterterm with
one source insertion. At this loop order their tree
contribution is **linear** in these counterterms:
\[
 \pi\big(\{S_d,A\}_d+\{B,O_J\}_d\big)
 =\{S_4,\pi A\}_4+\{\pi B,O_J\}_4.
\]
This distinguishes two kinds of evanescent poles:

- If the numerator vanishes under \(\pi\) **identically**
  at fixed regulator, its whole bracket contribution
  vanishes, even when its coefficient has a pole.
- A projected numerator \((d-4)P\), where \(P\) is a
  nonzero physical polynomial, is not of that kind.
  Its \(1/\epsilon\) coefficient becomes the finite
  polynomial \(-2P\) before taking the corresponding
  physical bracket. Reducing modulo \(d-4\) first would
  lose it.

For the contracted \(bb\) pair of
[independently tested uniform projected poles](bmhv-bb-source-pole-mismatch.md),
let \(R\) be the source pole numerator with the common
scalar pole removed. The projected source bracket is
\(s_0R\) and the bulk contribution is \(-s_0(R-3bb)\).
They cancel since \(s_0(bb)=0\) pointwise. Thus the common
\(\overline{\mathrm{MS}}\) factor produces neither a pole
nor a finite term in this tree sum. The explicit unequal
\((d-4)\) multipliers in the linked pole replay give
\(-2(\alpha_{\rm source}-\alpha_{\rm bulk})
g^2C_{\rm adj}s_0R/(4\pi)^2\), a nonzero negative control
for the stronger, exact-at-fixed-regulator distinction.

The two particular finite bulk restoring functionals are
the physical Yang–Mills functional and the square of
\((\gamma_5\xi)_\alpha\lambda_A^{\ddagger\alpha}\).
Both depend only on \(V\) and \(\lambda^\ddagger\),
as does \(O_J\); neither contains their conjugates
\(V^\ddagger\) or \(\lambda\). Their direct brackets
with \(O_J\) are separately zero, even with arbitrary
nonzero transfer. This does not erase their role in the
bulk Ward cancellation when the loop is on a bridge.
The chosen projected prescription adds no finite input
counterterm. A different finite input, output, or bulk
normalization is an extra choice, not forced to vanish
by this physical projection.

This audit closes the specified tree-counterterm check.
It does not evaluate a marked loop, determine the BMHV
continuation of an arbitrary composite, or make
derivative-dressed outgoing insertions vanish.
