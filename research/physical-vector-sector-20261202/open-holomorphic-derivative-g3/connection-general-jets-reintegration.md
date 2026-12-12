# Independent BMHV reintegration of the marked derivative connection

Fix the physical exterior projection of the Stage 36 Majorana
calculation (weight `exp(S)`, \(d=4-2\epsilon\)). This checks
the **connection part** of the differentiated site \((\nabla_{+\dot1}
\widehat f)_A\widehat f_B\), where
\(\widehat f_A=f_{++,A}+2it\lambda_A^{\ddagger-}\) and
\(\xi=t\xi_0\) is the fixed chiral ghost ray. Include the two
marked placements with the hatted gaugino equation of motion
on either letter, as well as the two ways to attach a connection
vector (inside the cycle or an exterior spectator).
Take the term linear in the rigid ghost, with one exterior
Majorana gluino and two exterior barred vectors. The exterior
polarizations and their three momenta are independent, and the
insertion transfer is unrestricted. The overall perturbative
unit is \(g^3/(4\pi)^2\) in the normalization of
[the differentiated-source calculation](README-open-derivative.md).

For each loop with \(m\) propagators, first combine denominators
and shift by the simplex mean of the barred routing shifts.
Only the logarithmic radial residue and the power residue
linear in the simplex variance enter the local degree-two
polynomial. If the total angular rank is \(2j\), their weights
are respectively \(1\) at \(j=m-2\) and \(-m\) times the
routing variance at \(j=m-1\). Take the coefficient of
\(d-4\) in BMHV and multiply by \(-2\); the coefficient
of the ordinary pole is zero. The normalized simplex
average uses weight \(m/(m+1)\) on the centroid and
\(1/[m(m+1)]\) on each vertex. This integrates the
quadratic polynomial exactly and has rationally checked
moments \(\langle x_i x_j\rangle=(1+\delta_{ij})/[m(m+1)]\).

The shifted-simplex method and a fresh Cartesian propagator
Taylor expansion give identical rationalized complex outputs
for **26 ordered graph records and 39 open-color/polarization
polynomials**. The two computations share the Wick-slot
generator and hatted Clifford engine, but not the UV integration.
Every open color occurs once in each raw tensor, with all internal
indices paired. As an additional check, each graph agrees with
the previously split exterior and interior connection amplitudes
after exact trace reduction. No special gauge group, coincident
external momentum, or Cartan assumption is used for the raw
tensors. This is not a new coefficient in the old null slice.

From the repository root, with the pinned Stage 25/35/36 engine
available, run:
```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH="stage36/ch3_2_3_5"
export OPENBLAS_NUM_THREADS=1
python "$dir/reintegrate-relative-general-jets.py" connection /tmp/conn-taylor.json --engine taylor
python "$dir/reintegrate-relative-general-jets.py" connection /tmp/conn-simplex.json
python "$dir/check-relative-general-jets.py" /tmp/conn-taylor.json /tmp/conn-simplex.json \
  "$dir/out/desc-3-connection-interior-A-connection-0.json" \
  "$dir/out/desc-3-connection-exterior-A-connection-0.json" --connection-only
```
The [graph export](out/relative-connection-A-simplex.json) keeps
the complete Wick color tensors and all physical exterior jets.
The plain derivative on the full letter is a distinct contribution.
The differentiated outgoing tree also has a nonzero rigid connection
variation, in addition to its gauge completion. This marked
connection computation alone does not establish independent
source-partner matching or the full open-color \(s_1\).
