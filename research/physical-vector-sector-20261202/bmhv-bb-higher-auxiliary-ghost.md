# Higher rigid degree: auxiliary and gauge-ghost antifield cycles

Use the [same local channel census](bmhv-bb-local-channel-census.md)
and [pinned BMHV action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
This checks all primitive \(t^4\) cycles, and the \(t^3\)
\((D^\ddagger)^2\lambda_+\) and \(c^\ddagger\lambda_+\) rows.
For the remaining \(t^3\) candidates see the census. The statements
are at arbitrary barred external momenta, before integration.
They do not predict finite terms from a change of source prescription.

## Vertex labels and two useful paths

Use \(M,S,J,U,B_D,B_3\) from the
[two-gaugino row](bmhv-bb-dagger-lambda-plus.md):
the linear evanescent mark \(M\) carries \(t\), the unvaried
two-curvature source \(S\) is rigid-degree zero, \(J\) is
the gauge–gaugino current with one exterior gaugino, \(U\)
is the rigid \(gD^\ddagger V_M\bar\xi\gamma_5\gamma^M\lambda\)
vertex, and \(B_D,B_3\) are the quadratic \(D^\ddagger\lambda\lambda\)
and cubic gaugino defect vertices. In addition let \(P\) be
\(g C c D D^\ddagger\), \(E\) be \(g C c c c^\ddagger/2\),
and \(X\) be the ordered mixing \(+i(\partial_M c')\bar\xi
\gamma^M\lambda\), of rigid degree one. Internal \(D\) has
an algebraic covariance. It does not vanish, and two \(P\)'s
joined by a \(D\) line have to be counted.

On the fixed chiral ray the \(c^\ddagger\) closure term
\((\bar\xi\gamma^M\xi)V_M c^\ddagger\) is zero: barred by
physical chirality, hatted by the common-reference single-hat
bilinear. Thus any exterior \(c^\ddagger\) comes from \(E\).

1. If the marked fermion meets \(J\) (exterior \(\lambda_+\))
   or \(U\), the same-chirality path leaves a single hat matrix:
   with a barred terminal gamma the slash is barred;
   with a hatted terminal gamma the slash is hatted and
   squares with the mark's \(\Gamma\cdot\hat k\).
2. If the marked fermion meets \(X\), the momentum on the
   fermion and ghost edges is the same up to orientation,
   because the rigid ghost has zero momentum. The mixing
   slash cancels the adjacent gaugino propagator denominator
   by \(\not p\,\not p=p^2\), with the Majorana transpose as
   appropriate. The reference-spinor path then again contains
   only the one hat matrix of the mark.

Both arguments apply to either orientation of the edges without
assuming that the edge is purely barred, and precede any
\(\epsilon\)-expansion. Direct source \(D^\ddagger\) terms, linear
bridge terminals and nonlinear source completions are excluded
here by the same projectors and internal degree as in the linked
two-gaugino note. In particular a nonlinear connection mark with
the gaugino exterior is zero by its single-hat projector.

## Primitive graph census and amplitudes

Every terminal on a primitive one-loop cycle has two internal
ends. The cycle lists below specify the vertex content and routes;
\(M\) and \(S\) cannot occur together in the same insertion.

- **\(g^3t^4 (D^\ddagger)^3\).** The pure-rigid marked graph
  has \(M,U,U,U\), alternating between \(V\) and \(\lambda\)
  along the cycle. Path 1 applies. There is also
  \(M,U,X,P,P,X\), with the unique vector between \(M,U\),
  a \(D\) between the \(P\)'s and a ghost between each \(P\)
  and \(X\). The marked fermion meets \(X\), so path 2 applies.
  The \(S,U,B_D,U\) cycle has two barred vector legs at \(S\).
  The barred-index part of \(B_D\) is identically zero by
  the antisymmetric two-spinor contraction of the same
  commuting ghost with itself. For its hatted-index part,
  each fermion edge between \(U\) and \(B_D\) must use a
  barred slash by chirality, leaving a single hat matrix
  on each projected path. If the other two \(D^\ddagger\)'s
  instead use \(P,P\), the bulk cycle closes through two
  mixings and has no vector edge for \(S\). A cubic bulk
  Fierz insertion needs an exterior gaugino; none is present.
- **\(g^2t^4 c^\ddagger D^\ddagger\).** The \(E\) terminal
  requires two \(X\)'s. The only marked cycle is
  \(M,U,X,E,X\), with \(M,U\) joined by the sole vector.
  The marked fermion meets \(X\), so path 2 applies.
  Replacing the mark and \(U\) by \(S,B_D\) closes a cycle
  \(B_D,X,E,X\) with no vector attachment for \(S\).
- **\(g^3t^3 (D^\ddagger)^2\lambda_+\).** The pure-rigid
  marked graphs have \(M,U,U,J\) in all distinct placements
  of \(J\), and path 1 applies. With two \(P\)'s, their
  ghost ends require two \(X\)'s; the unique vector joins
  \(M,J\), and path 2 applies. The bulk graph \(S,U,B_D,J\)
  vanishes as \(S,U,B_D,U\): both vectors from \(S\) are
  barred, and the \(J\) and \(U\) exterior spinors have
  the same chirality. The cubic bulk graph \(S,U,B_3,U\)
  has its exterior gaugino at \(B_3\). An exterior
  \(\lambda_+\) in the ghost bilinear of \(B_3\) kills that
  bilinear. For an exterior \(\lambda_+\) in its current
  bilinear, each edge joins a barred \(U\) gamma to a
  \(B_3\) gamma; chirality selects the opposite type of slash
  from the \(B_3\) gamma's type, leaving one hat matrix.
  With two \(P\)'s, the cubic bulk cycle through the two
  mixings again has no vector attachment for \(S\).
- **\(g^2t^3 c^\ddagger\lambda_+\).** The only marked
  cycle is \(M,J,X,E,X\); the mark and \(J\) use the
  sole vector. Path 2 applies. The cubic bulk defect must
  carry the exterior gaugino and can close only through
  the two mixings and \(E\), without \(S\).

A lone \(P\) in any of these rows cannot connect its internal
\(D\) to a second cycle vertex: the other possible action
vertex containing \(D\) and a rigid ghost also needs an
exterior gaugino antifield, which is absent in these rows.
The bulk gaugino-antifield defect cannot contribute for the
same external-field reason. All admitted amplitudes in this
list have vanishing numerators, so neither a \(1/\epsilon\)
pole nor an evanescent finite part survives. No claim regarding
the complete renormalized \(s_1(bb)\) is made.
