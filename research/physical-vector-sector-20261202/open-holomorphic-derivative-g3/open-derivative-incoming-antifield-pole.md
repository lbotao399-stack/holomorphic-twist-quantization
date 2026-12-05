# Direct incoming pole with one exterior gaugino antifield

We compute the ordinary one-loop incoming pole of the first
open-color relative derivative at rigid degree one, with
one physical \(\lambda^{\ddagger-}\) and two physical \(V_\mu\)
exterior legs. Use the Stage 36 Majorana convention
(weight exp(S), \(d=4-2\epsilon\)) and
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
             -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big),
 \qquad
 \widehat f_A=f_{++,A}+2it\lambda_A^{\ddagger-},\quad \xi=t\xi_0 .
\]
The exterior antifield remains a non-propagating source
variable until the classical BV differential is applied.
In the signed Stage 36 engine the lifted curvature letter is
\(\mathfrak f=(i/2) f_{++}+t\lambda^{\ddagger-}_{\rm engine}\).
The engine minus-antifield variable has the opposite sign
to the one in the displayed \(\widehat f\), so this is the
same \((i/2)\widehat f\) letter in those variables. Its unit
coefficient is fixed by cancelling the ordinary rigid variation
of the barred curvature against the Majorana equation. Both sites and their
relative minus sign are treated explicitly.

There are two distinct origins of the external antifield:

1. Expand the local \(\mathfrak f\) product to first order in
   its antifield completion. The derivative can act on the
   entire curvature letter or on the antifield, and the
   connection contains a vector that can be on or off the
   loop. The remaining action vertices are ordinary.
2. Keep the two letters vector-valued and expand the bulk
   action at rigid degree one. The relevant primitive vertex
   is the barred Majorana curvature coupling
   \(-ig(\Sigma^{\mu\nu}\xi_0)_-\lambda^{\ddagger-,I}
       C_{IJK} V_\mu^J V_\nu^K\).
   Its linear-curvature term and the auxiliary term have
   only one dynamical leg and cannot sit on a primitive cycle.

The ordinary gauge antifield term \(g\lambda^\ddagger[c,\lambda]\)
together with the quadratic ghost–gaugino shift is not a
primitive contribution in this exterior channel: its two
cycle edges are ghost and gluino, and every other vertex,
given the remaining vector exteriors, either continues such
a segment, interchanges ghost and gluino at the shift, or
contains only vectors. There is no conversion to the
all-vector source. This argument neither discards a bridge
nor excludes the shift in a different exterior channel.

Each ordinary-pole loop therefore has vector propagators.
Hat contractions have no ordinary residue. Perform the
Cartesian Taylor calculation and independently shift the loop
momentum after combining the denominators. The retained
polynomial is linear in the exterior momenta, since the local
dimension at rigid degree one is \(11/2\) and the three
external slots have total dimension \(9/2\). No source
transfer is set to zero; in particular an ordinary derivative
on the exterior antifield is distinguished from one on either
vector. The shifted integration can only retain the
logarithmic radial term at this degree (the first power
residue would contribute two powers of exterior momentum).

## Ordinary pole and its neutral BV descendant

Both methods give 16 source-antifield records (54 color/polarization
polynomials) and 21 bulk-antifield records (90 polynomials).
The aggregate is 30 Wick color contractions, or 48 nonzero
trace words upon exact \(SU(N)\) reduction. It obeys exterior
vector exchange and source-site antisymmetry with unrestricted
physical exterior components.

For \(SU(2)\), \(C_{123}=1\) and
\((A,B,C,D,E)=(1,2,3,3,3)\), where \(C\) denotes the external
minus gaugino antifield, put
\[
F_i=(p_i)_{+\dot2}V^{(i)}_{+\dot1}-(p_i)_{+\dot1}V^{(i)}_{+\dot2}.
\]
In units \(tg^3/[(4\pi)^2\epsilon]\), the total bare incoming
pole is
\[
 (3/4+1)\lambda_{\rm engine}^{\ddagger-}
              \big(V^{(1)}_{+\dot1}F_2+V^{(2)}_{+\dot1}F_1\big).
\]
The coefficients \(3/4\) and \(1\) are the source and bulk
pieces respectively. The neutral sum has no derivative on
the antifield, though that derivative was not excluded from
the computation. The Euler-row sign in the following step
is fixed directly by \(i(C_4\bar\gamma^\mu)_{-,j} q_\mu
\lambda_j=q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\).
Applying \(s_0\) through the antifield before projecting to
fields and replacing \(V^{(1)}\) by \(p_1\) produces
\[
  +\tfrac74(p_1)_{+\dot1}
       \big(q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\big)F_2 .
\]
At this neutral color the covariant correction to that
equation vanishes because the remaining exterior fields
commute. This is one incoming part of the pole identity,
not the negative of an outgoing residue fitted from a
Ward relation. The remaining incoming field and source-partner
terms, and the finite subtraction of the open derivative,
are not included. Away from commuting color, the nonlinear
Euler variation also receives contributions from lower
exterior multiplicity.

## Reproduction
```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH=stage36/ch3_2_3_5 OPENBLAS_NUM_THREADS=1
python "$dir/replay-open-derivative-antifield-incoming.py" taylor /tmp/incoming-anti-taylor.json
python "$dir/replay-open-derivative-antifield-incoming.py" simplex /tmp/incoming-anti-simplex.json
python "$dir/check-open-derivative-antifield-incoming.py" \
  /tmp/incoming-anti-taylor.json /tmp/incoming-anti-simplex.json
```

[Per-graph export](out/open-relative-incoming-antifield-simplex.json),
identical for both methods (SHA-256
`17843308b9c2b209bf387da0aeecc72d228c620cf6cc39cb8f56bee8d7e030b7`),
and [assembled color tensor](out/open-relative-incoming-antifield-color-polynomial.json).
