# Ordinary BMHV g³ minus-antifield Ward tensor at two rank-three geometries

This extends the [two projected ordinary comparisons](bmhv-bb-g3-minus-antifield-ward.md)
for the color-contracted completed $bb$ in pure Majorana $SU(2)$
$\mathcal N=1$ SYM. The two rigid ghosts multiply the exterior packet
$\bar\lambda(p),\lambda^{\ddagger-}(q),V(r)$ with ordered exterior
colors $(1,2,3)$. The exterior legs are all off shell, and the insertion
transfer is $-p-q-r$. No exceptional channel or zero-momentum source
is used.

The two rank-three Cartesian momentum choices are
\[
 ((1,0,2,0),(0,1,0,1),(2,-1,1,2)),\qquad
 ((1,0,2,1),(0,1,-1,3),(2,-2,0,1)).
\]
At each geometry the seven nonempty subset squared momenta are all
nonzero and pairwise distinct. This separates their logarithms.
We retain all independent scalar triangle and box tags; the proof does not
equate scalar master integrals of different geometries.

For each gluino spin and unit vector polarization, integrate all
ordinary upper source partners, lower nonlinear sewings, and bulk
partners, including the cubic bulk diagrams with the vector as a
tree spectator. The explicit hat finite term is kept separately from
the barred integrals. The full pole and each nonlocal master and
logarithm cancel. The finite tensor agrees with the independently
marked triangle and box families. For literal $bb$, stripping
$t^2 g^3/(4\pi)^2$ with $t$ the rigid ghost, its rows are
\[
\begin{array}{c|rrrr}
&V_0&V_1&V_2&V_3\\\hline
\bar\lambda_{\dot1}&0&5i/4&5/4&0\\
\bar\lambda_{\dot2}&-5/4&0&0&-5i/4
\end{array}
\]
at both stated geometries, hence for any exterior vector polarization
and linear combination of the two dotted components at those momenta.
This is **not** an unrestricted ordinary momentum calculation.
In both geometries the separately evaluated barred and explicit hat
matrices also agree between the geometries. In literal units the
barred finite part is $-2/5$ times the displayed tensor and the
explicit hat part is $7/5$ times it. Dropping the latter would
therefore reverse the relative sign and change the magnitude.
The independently marked local tensor itself is momentum independent.

## Replay

Run from the repository root with NumPy and SymPy.
First replay the marked tensor to provide the independent comparison file,
then evaluate all Cartesian components of the ordinary diagrams:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    cd "$replay_dir/stage36/ch3_2_3_5"
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-marked-minus-antifield-tensor.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-polarization-basis.py --parallel 4

Use --geometry 0 or --geometry 1 to replay just one full tensor.

[Ordinary groups at the first geometry](out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json) ·
[Ordinary groups at the second geometry](out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry1.json)
