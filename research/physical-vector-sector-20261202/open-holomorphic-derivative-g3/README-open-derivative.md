# BMHV: the connection at a differentiated open source enters the loop

This calculation uses the Stage 36 Majorana BMHV ring convention: the action
appears as \(\exp(S)\), the Lie tensor is
\(C_{IJK}=\operatorname{tr}(t_I[t_J,t_K])\), and the input is
\(-(\nabla_{+\dot1}\widehat f)_A\widehat f_B/4\). This is \(-1/4\) times
the source in the accompanying two-field note. The two free colors are
\(A,B\); the three outgoing fields are
\(\bar\lambda^C(q), V^D(p_1), V^E(p_2)\). We take the coefficient of
the fixed chiral supersymmetry ghost and keep arbitrary real or complex
four-dimensional external components and nonzero insertion transfer.
All amplitude coefficients below carry the common \(g^3/(4\pi)^2\).

## Which operator was inserted

The derivative on site \(A\) acts on the whole site, including the
nonlinear curvature and the nonlinear evanescent defect. The ordinary
derivative therefore inserts the sum of momenta of all slots of that
letter. The two terms from its connection are obtained by expanding
\[
 -\frac{g}{4}\big([V_{+\dot1},s_d\widehat f_A-s_0\widehat f_A]\widehat f_B
  +[V_{+\dot1},\widehat f_A](s_d\widehat f_B-s_0\widehat f_B)\big),
\]
where the bracket uses the corresponding output adjoint index
(\([V,X]_A=C_{AIJ}V^I X^J\)). The barred supersymmetry variation of
\(V_{+\dot1}\) is the same in \(s_d\) and \(s_0\); its ordinary,
uncut contribution is not part of this evanescent insertion.

The external connection attachments exactly equal the adjoint action
on the \(A\) index of the two-field bare kernel. This identity was tested
for every external momentum and component monomial, using trace-valued
color algebra rather than a fit at one gauge group. The interior
attachments have a different Wick contraction: \(V_{+\dot1}\) itself
is a line of the loop. They are not obtained by applying the adjoint
action to the two-field amplitude. The cubic bulk defect makes no
bridgeless contribution in this three-field channel at this coupling
power. With an exterior gaugino at the defect, the two internal
fermions would each have to connect to a current, and each such current
would require an exterior fermion to connect to the all-vector source.
If the exterior gaugino is elsewhere, the three-gaugino defect cannot
be on this ring.

## An explicit nonzero component, with both colors open

Select the coefficient of
\[
 \bar\lambda^C_{\dot1}(q)\,V^D_{+\dot1}(p_1)V^E_{+\dot1}(p_2)
 (p_1)_{+\dot2}(p_2)_{+\dot2}.
\]
In the following entries, \(V^D(p_1)\) is the exterior spectator at
the source. Add the entries with \(D,p_1\) and \(E,p_2\) exchanged.
Both orientations of each ring are included.

| Evanescent mark | Bulk vertices and vector line | Color tensor | Coefficient |
| --- | --- | --- | ---: |
| \(A\) | Two gauge–gaugino currents | \(\delta_{BD}C_{AIJ}C_{CIK}C_{EJK}\) | \(1/2\) |
| \(A\) | Current and cubic gauge vertex, barred line | same | \(-5/12\) |
| \(A\) | Current and cubic gauge vertex, hatted line | same | \(-1/12\) |
| \(B\) | Two gauge–gaugino currents | \(C_{ADI}C_{BEJ}C_{CIJ}\) | \(1/2\) |
| \(B\) | Current and cubic gauge vertex, barred line | \(C_{ADI}C_{BCJ}C_{EIJ}\) | \(5/12\) |
| \(B\) | Current and cubic gauge vertex, hatted line | same | \(1/12\) |

The selected monomial cancels on the marked-\(A\) diagrams separately
for either assignment of the spectator. The marked-\(B\) diagrams
have a nonzero sum.

## Relative-site test with commuting exterior colors

In the normalization \(C_{123}=1\) for \(SU(2)\), set
\((A,B,C,D,E)=(1,2,3,3,3)\). For this coefficient, all exterior
momenta can be set to zero except the independent
\((p_1)_{+\dot2},(p_2)_{+\dot2}\). This specializes the UV residue
map, not the massless integral, before doing angular contraction; it
does not infer the UV pole from a scaleless integral. Including all
powers of the two surviving momentum components, the interior
source connection gives \(2(p_1)_{+\dot2}(p_2)_{+\dot2}\); the exterior
source connection gives \(-(p_1)_{+\dot2}^2-(p_2)_{+\dot2}^2\); and the
ordinary derivative gives \(\big((p_1)_{+\dot2}+(p_2)_{+\dot2}\big)^2\).
The sum is \(4(p_1)_{+\dot2}(p_2)_{+\dot2}\) for the derivative on \(A\).
For the ordinary derivative's mixed-momentum coefficient, the boxes
with three currents, two currents and one cubic gauge vertex, and one
current and two cubic gauge vertices contribute \(1/2,2/3,5/6\),
respectively; each mark contributes half of its family coefficient.
These are the corrected values after
[restoring the propagator denominator powers](outgoing-charged-replay.md#independent-ward-check-and-taylor-denominator-correction). The other graph classes contribute
zero to this mixed-momentum coefficient. Exchanging the source sites
gives \(-4(p_1)_{+\dot2}(p_2)_{+\dot2}\) for the derivative on \(B\).
The relative derivative therefore gives \(8(p_1)_{+\dot2}(p_2)_{+\dot2}\),
whereas the sum is exactly zero.
An independent calculation with null momentum polarizations before
the UV projection reproduces the connection result from the general
off-shell export, and evaluates the ordinary-derivative coefficient.

All output fields in this test have the same Cartan color. Inserting
the connection into the covariant **output** two-letter expression
gives zero at three fields in this configuration: its cubic term
requires a commutator of two outgoing fields. The direct finite
bulk counterterm antibracket also vanishes at this projection:
the tree functions \((\nabla_{+\dot1}\widehat f)_1\) and
\(\widehat f_2\) both vanish on Cartan-only fields, and the
antibracket on their product is a derivation. The bare-cut result is
thus a nonzero relative-site test beyond the naive covariantization.
It is not a contradiction of the paper's two-letter theorem for
gauge-invariant classes: the two input colors are still open, the
equivariant source/output Ward identity has not been imposed, and a
three-letter structure can carry these quantum numbers.

## How to replay

From the repository action/engine pin
[3dbdd6e](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a),
copy the three Python scripts next to
`stage36/ch3_2_3_5/run_ff.py`, then run:
```sh
export OPENBLAS_NUM_THREADS=1
python run_ff_derivative.py ordinary 0 partial 0 2
python run_ff_derivative.py connection-exterior A connection 0 3
python run_ff_derivative.py connection-interior A connection 0 3
python run_ff_derivative.py bulk 0 partial 0 3
python run_ff_derivative.py bulk A partial 0 3
python run_ff_derivative.py bulk B partial 0 3
python run_ff_derivative.py bulk A connection 0 3
python run_ff_derivative.py bulk B connection 0 3
python replay_ff_derivative.py --connections-only
python probe_ff_derivative.py connection partial
```
The first script attaches the derivative or connection to every source
slot placement before any momentum expansion. The UV residue is
computed by angular averaging. An angular moment of total rank \(2r\)
is divided by \(4\cdot6\cdots(2r+2)\); calculation with a common integer
multiple delays that division until the exact symbolic export. The
hatted trace is \(d-4=-2\epsilon\), and only its term linear in
\(-2\epsilon\) multiplies the UV pole to produce the finite answer.
The replay uses the \(U(N)\) fundamental completeness identity solely as
a trace basis for checking exact identities between open-color tensors.
All graph tables retain the original structure-constant products, not
numerical color samples. The specialized probe strengthens the selected
component check by using independent null momentum scales before loop
integration, and also verifies an exact \(SU(2)\) nonvanishing witness.

This is a **bare, one-loop, one-chiral-ghost, three-field** result, not
the full renormalized open-color descendant. The ordinary derivative
graphs, source and output mixing, and the ghost/antifield Ward channels
must be combined before comparing the complete relative-site result
with the paper's parallel-transport kernel. A nonzero graph with an
interior connection does not refute the two-letter cohomology formula.
