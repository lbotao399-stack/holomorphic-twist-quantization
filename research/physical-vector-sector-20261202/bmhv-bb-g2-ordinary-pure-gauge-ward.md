# Contracted bb: the pure gauge-ghost Ward component at order g²

Set the commuting rigid ghost to zero and keep one exterior gauge ghost
$c^1(p)$ and one exterior vector $V_\mu^1(q)$, without imposing an exterior
equation of motion. The insertion is the gauge-invariant curvature
product $\sum_A(\bar f_{++,A})^2/16$ obtained by setting the rigid ghost to
zero in the contracted product of the completed letters. The color
normalization is the real $SU(2)$ basis; the contracted two-point color
tensor is diagonal.

The primitive ordinary source terms are the two-vector, gauge ghost
and antighost, and gauge ghost and vector-antifield form factors. We
evaluate the corresponding ordinary vector, ghost, and gauge
transformation vertices, keeping four-dimensional exterior indices
and $d=4-2\epsilon$ loop integration. The classical substitutions into
the second and third form factors are $s_0c'=+\partial^\mu V_\mu$ and
$s_0V^\ddagger_\nu=-\delta_RS/\delta V_\nu=+q^2V_\nu$ in the signed
Feynman-gauge rules. The exterior ghost is to their left, so both
replacements have an additional minus sign. In the two-vector
form factor the first slot varies as $s_0V_\nu(p)=ip_\nu c(p)$.

The one-exterior-adjoint source form factor vanishes by color. The
ordinary one-loop gauge transformation of a single vector with exterior
ghost is longitudinal: the momentum is the only exterior vector and
parity does not introduce a second independent vector. This dressing
therefore annihilates the antisymmetric linear curvature tensor at the
tree source. No ghost or antifield occurs in the tree source at zero
rigid degree. There is no gluino ring in these one-loop source form
factors at $g^2$: starting with the two vector legs of the source,
closing a fermion loop requires more ordinary vertices or two loops.
The gauge variation of the barred curvature tensor is adjoint even
before removing the regulator, so the direct marked target for the
contracted source is zero. The ordinary form-factor comparison tests
this cancellation, rather than choosing the value of a finite
source redefinition.

The displayed amplitudes use the signed completed-curvature engine
normalization. The physical $bb$ is $-1/4$ times this normalization.
The common $g^2/(4\pi)^2$ is not included.

## Exact finite cancellation

For $p=(1,0,2,0)$, $q=(0,1,0,1)$ and vector polarization
$(1,1,0,1)$, the three triangle squared distances are $2,5,7$.
In the signed engine normalization, the scalar triangle coefficients
are $-1+3i/8$ (two-vector form factor), $-i/2$ (antighost) and
$1+i/8$ (vector antifield). No term was discarded by setting
$q\cdot V=0$. All three momentum-log coefficients cancel in the
barred sum. Its remaining finite term is $1/12+i/8$, canceled by
the independently integrated explicit hat term $-1/12-i/8$.
Thus the gauge Ward sum vanishes, but projecting the numerator onto
its barred components before dimensional integration would give a
spurious nonzero local result. The corresponding literal barred and
explicit hat contributions are $-1/48-i/32$ and $1/48+i/32$.
The transverse exterior control has zero antighost contribution and
still requires the vector-antifield term.

The raw barred antighost contraction is checked before sewing and
integration: replacing the vector-antifield leg by $i q_\nu$ produces
the antighost numerator route by route. This leaves the combined
ordinary partner evaluated on $-q^2 V_\nu+q_\nu(q\cdot V)$.
The two-vector form factor is computed separately. The ordinary
integrals do not use this identity to substitute a presumed answer.

## Unrestricted kinematics and replay

The symbolic replay represents $p,q$, after rescaling, by
$p=u,\ q=\beta u+\gamma v$, with arbitrary orthonormal barred
$u,v$ and $\gamma\ne0$. It performs the barred angular average
and continued-dimensional radial integration used in the
[two-field rigid-ghost replay](bmhv-bb-g2-fields-generic.md).
In each of the four independent vector polarizations it certifies
separate zero remainders for the pole, scalar triangle, scale log,
two momentum logs, and complete finite part. The explicit hat
part is not set to zero in this proof. The literal conclusion is
a vanishing gauge-ghost/vector component for the color-contracted
pure $SU(2)$ insertion at this coupling order. This is not the
statement that all ghost or antifield components of $s_1$ vanish.

From the repository root, materialize the pinned source tree
and run the gauge replay with NumPy and SymPy:

    replay_dir=$(mktemp -d)
    python research/physical-vector-sector-20261202/prepare-bmhv-g2-fields-replay.py "$replay_dir"
    OPENBLAS_NUM_THREADS=1 python "$replay_dir/stage36/ch3_2_3_5/check-bb-g2-ordinary-pure-gauge-ward.py" --general

[Machine-readable values](out/bb-g2-ordinary-pure-gauge-ward.json)
