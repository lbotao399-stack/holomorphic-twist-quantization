# The marked two-b insertion with an exterior auxiliary antifield

This check concerns the coefficient of \(t^2\) in the physical
BMHV \(s_1(bb)\) with exterior \(D^\ddagger,\lambda,\lambda\),
where \(\xi=t\xi_0\) is the fixed chiral rigid ghost and
\(bb=\kappa(\widehat f,\widehat f)/16\).
It is distinct from the [integrated auxiliary bulk calculation](bmhv-bb-xi2-auxiliary-antifield.md):
here the source carries its own independent transfer and
lies on the one-loop cycle, rather than being sewn to an
already integrated bulk core.

## Local packet and primitive families

The coefficient of \(t^2\) has ordinary ghost number \(-1\),
dimension five and left weight one. The exterior
\(D^\ddagger\) has dimension two, weight zero and ghost
number \(-1\). Three factors of vector or derivative type
cannot give left weight one. An auxiliary field or extra
negative-ghost slot leaves at most one dimension and hence
cannot supply weight one with the remaining letters.
The only possible local packet at this degree containing
this exterior antifield is therefore \(D^\ddagger\lambda\lambda\).

There are three primitive families in the projected
Lorenz–Feynman convention.

1. The ordinary two-curvature source, the rigid-degree-two
   master-equation defect on \(D^\ddagger\), and two ordinary
   gaugino–vector vertices.
2. The ordinary two-curvature source, the rigid-degree-one
   three-gaugino master-equation defect, the rigid auxiliary
   antifield vertex \(D^\ddagger V\lambda\), and an ordinary
   gaugino–vector vertex. Both orientations are included.
3. The marked source obtained by replacing either factor
   by its evanescent gaugino equation of motion, the rigid
   auxiliary antifield vertex \(D^\ddagger V\lambda\),
   and the allowed ordinary gaugino–vector vertices.
   This includes both the derivative and the vector–gaugino
   part of the hatted equation of motion.

In the third family a direct variation of the minus
gaugino antifield in the source against the \(D^\ddagger\)
term of the action does not generate another marked
auxiliary vertex. A barred gamma has zero minus-row
projection on the same-chiral rigid spinor. For a hatted
gamma the contracted source antifield and the rigid ghost
each carry the fixed physical hat spinor, so its one-gamma
matrix element is zero even when the hatted vector would
have been internal. This is different from the kinetic
equation of motion on a dynamical gaugino, which can carry
an internal hat component; the latter is retained.

The evaluated families exhaust the indicated primitive
packet. One-valent \(D^\ddagger\partial\lambda\) terms cannot
lie on a cycle and a \(D^\ddagger[c,D]\) vertex has no
interacting auxiliary-field line. The source's own
\(\lambda^{\ddagger-}\) terms cannot contribute because this
packet has no exterior gaugino antifield and antifields do not
propagate. At the marked operator an ordinary vertex producing
the second exterior gaugino must be of gaugino–vector type;
pure gauge vertices cannot supply that slot. To count the
coupling, for a connected one-loop cycle sum the dynamical
valences minus two at all its vertices. This sum is the
two exterior dynamical gauginos. The auxiliary insertion
contributes one more power of \(g\) than its dynamical
valence minus two, and all other vertices, including the
ordinary or marked source, contribute exactly their
dynamical valence minus two. Thus these graphs occur only at
\(g^3\), irrespective of their different cyclic lengths.

## Result

| Marking | Candidate Wick attachments | Ordinary pole | Finite \((d-4)\times\) pole |
|---|---:|---:|---:|
| Rigid-degree-two bulk defect on \(D^\ddagger\) | 32 | 0 | 0 |
| Rigid-degree-one bulk defect with rigid auxiliary vertex | 192 | 0 | 0 |
| Operator cut with rigid auxiliary vertex | 256 | 0 | 0 |

For each attachment the Taylor-first and shifted-simplex UV
residues agree before summation, with exact Gaussian-rational
recognition of each spin and color coefficient. All residues
vanish attachment by attachment in the physical calculation.
A deliberately nonphysical control replaces the chiral
two-curvature tensor by the Cartesian tensor of
\(\partial_\mu V_\nu\,\partial^\mu V^\nu\)
and uses one opposite-chirality rigid spinor; this gives
nonzero finite residues in all 32 direct-box attachments.
The test verifies that the source is sewn into the cycle
and that its hatted fermion lines and scalar exterior
antifield are actually traversed.

The result does not stand in for a computation at higher
rigid degrees or for the separate finite source-partner
subtraction. In particular, the grading argument used
here excludes other local packets only at rigid degree two.

[Replay](replay-bmhv-bb-marked-auxiliary.py) and
[receipt](bmhv-bb-marked-auxiliary-receipt.json).
