# Full original-spinor basis for the mixed two-loop channel

The source is the original completed
\(f^A f^B\bar\lambda^E_{\dot a}\). Its selected supersymmetry variation
has dimension six and selected left weight \(3/2\). Both left spins
\(3/2\) and \(5/2\) can occur: the source has spin \((2,1/2)\),
and the other supercharge component has not been assumed to annihilate
it. Two original external gauginos
leave exactly three powers of their physical momenta, \(p\) and \(v\).
All thirty-two entries indexed by the source dotted index and both
original four-component spinor indices are retained.

The exact Lorentz multiplicities are:

| Number of factors of \(p\) | Two barred gauginos, left spin \(3/2\) | Two undotted gauginos, left spin \(3/2\) | Two undotted gauginos, left spin \(5/2\) | Either mixed chirality |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 |
| 1 | 3 | 4 | 1 | 0 |
| 2 | 3 | 4 | 1 | 0 |
| 3 | 1 | 1 | 0 | 0 |
| Total | 8 | 10 | 2 | 0 |

The program derives these numbers by multiplying the complete
\(\operatorname{Spin}(4)\) characters of each symmetric momentum power
and the two external spinors, then extracting both allowed left spins
with right spin \(1/2\).
No quantum R-current Ward identity is used. In particular, Lorentz
covariance alone does **not** exclude two undotted gauginos.

The eight barred tensors are obtained by independently taking each of
the three displayed momentum factors from \(p\) or \(v\):

\[
(p_{+\dot a}\text{ or }v_{+\dot a})
\left[\epsilon^{\dot b\dot c}
(p_{+\dot b}\text{ or }v_{+\dot b})\bar\lambda^C_{\dot c}(p)\right]
\left[\epsilon^{\dot d\dot e}
(p_{+\dot d}\text{ or }v_{+\dot d})\bar\lambda^D_{\dot e}(v)\right].
\]

Their matrix on the eight original barred entries has determinant
\[
\left(\epsilon^{\dot b\dot c}p_{+\dot b}v_{+\dot c}\right)^{12}.
\]
All terms containing the original gaugino equation polynomial remain
in the basis.

For the ten left-spin-\(3/2\) undotted tensors, the program starts with three momentum
bispinors and the two original undotted gauginos. It contracts one
pair of their five undotted indices with the original epsilon, sets
the other three undotted indices to the original \(+\), contracts one
pair of momentum dotted indices with epsilon, and leaves the remaining
dotted index equal to the source index. Thirty such contractions per
momentum bidegree span the space. Exact elimination selects respectively
one, four, four and one independent contractions. Their complete
momentum polynomials, contraction positions and spinor entries are
recorded in [two_loop_mixed_basis.json](two_loop_mixed_basis.json).
Independence together with the character upper bound proves completeness.

The two additional left-spin-\(5/2\) tensors first symmetrize all five
undotted indices at highest weight, with one dotted epsilon contraction.
Lowering each of the five undotted indices once and summing gives the
selected weight \(3/2\). One independent tensor occurs at each of
momentum bidegrees \((1,2)\) and \((2,1)\). The program verifies the
left and right raising operations and weights of every full momentum
polynomial. In particular, the two extra tensors have a nonzero first
left raising operation, weight five after raising, and zero second
raising operation. They cannot be discarded by identifying a weight
with its smallest possible spin.

The coefficient-recovery fixture is
\[
p=(1,0,0,0),\qquad v=(1,0,2,0),\qquad
p^2=1,\quad v^2=5,\quad p\cdot v=1,\quad
p^2v^2-(p\cdot v)^2=4.
\]
At this fixture the four separate bidegrees have ranks
\(2,7,7,2\). A single momentum fixture cannot determine the full
twenty coefficients. This is an explicit negative control in the
certificate. A second fixture,
\[
p=(1,2,-1,3),\qquad v=(2,-1,3,2),
\]
raises the four ranks of the combined data to \(2,8,8,2\).
The full recovery routine uses both fixtures and checks all sixty-four
original entries at each bidegree. Their exact measurement inverses
are recorded in the certificate.

For the particular leading graph sum, a separate original-graph and
counterterm proof may establish that all twelve undotted coefficients
vanish **for every momentum**. Under that explicit hypothesis, the
eight barred coefficients are uniquely determined at the first
fixture, and the conditional recovery routine still verifies all
thirty-two original entries. Observing zero undotted entries at a
single fixture is insufficient and is not used as that proof.

`python stage28/two_loop_mixed_basis.py --check` replays 514 exact checks.
This certificate supplies a full tensor basis and recovery map. An
amplitude additionally requires the graph sum, complete evanescent
Clifford contractions and source/partner counterterm matching.
