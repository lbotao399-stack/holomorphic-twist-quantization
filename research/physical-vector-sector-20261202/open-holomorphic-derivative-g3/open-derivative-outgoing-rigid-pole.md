# Direct ordinary pole of the rigid outgoing connection partner

This is the ordinary \(1/\epsilon\) pole of the **unmarked
outgoing composite**, in the Majorana BMHV Stage 36 `exp(S)`
convention, \(d=4-2\epsilon\). It is distinct from the
[marked one-loop tensor](relative-general-jets.md). Fix
\(\xi=t\xi_0\) on the chiral ray and
\(\widehat f_A=f_{++,A}+2it\lambda_A^{\ddagger-}\). For the source
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
             -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big),
\]
the classical rigid connection variation is
\[
 \tfrac{tg}{2}
 \big([\bar\lambda_{\dot1},\widehat f]_A\widehat f_B
                      -\widehat f_A[\bar\lambda_{\dot1},\widehat f]_B\big).
\]
In this expression \(s_0 V_{+\dot1}|_{t^1}=-2t\bar\lambda_{\dot1}\)
and the completed curvature has no rigid variation. We select
rigid degree one and exterior \(\lambda,V,V\), so there is no
exterior antifield from the two curvature letters (each such
term brings another \(t\), and antifields do not run in the
loop). This does not discard antifield terms from the full
sourced Ward identity.

Using this vertex directly, sum the cubic source with two
ordinary cubic bulk vertices or one ordinary quartic vertex,
the one-commutator source with an ordinary cubic vertex, and
the isolated two-commutator source tadpole. The last term is
scaleless, and the ghost-only sequences have no compatible
primitive cycle in this rigid source. Both loop orientations,
both curvature placements, and all external attachments are
included. The two full integration methods (Cartesian
propagator Taylor expansion versus shifted-simplex
averaging) produce the same **17 graph records and 70
color/polarization polynomials**, with 22 summed color
contractions. Exact trace replay checks external Bose
exchange and source-site antisymmetry. No marked insertion,
twisted result, or projected Ward coefficient is used to
generate the ordinary pole.

## Unrestricted neutral Cartan check

Set \(C_{123}=1\) for \(SU(2)\) with colors
\((A,B,C,D,E)=(1,2,3,3,3)\), where \(C,D,E\) are the gluino
and vector exterior labels. Let \(q,p_1,p_2\) be independent
exterior momenta, \(V^{\(i\)}\) the vector polarization of the
\(i\)-th leg, and \(\bar\lambda\) the exterior gluino polarization.
The full neutral pole at this rigid source, in units
\(tg^3/[(4\pi)^2\epsilon]\), is
\[
\begin{split}
 -5\bar\lambda_{\dot1}\,
 &\big((p_1)_{+\dot2}V^{(1)}_{+\dot1}-(p_1)_{+\dot1}V^{(1)}_{+\dot2}\big)
 \big((p_2)_{+\dot2}V^{(2)}_{+\dot1}-(p_2)_{+\dot1}V^{(2)}_{+\dot2}\big)\\
 -\tfrac12\big(q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\big)
 &\big[
 V^{(1)}_{+\dot1}\big((p_2)_{+\dot2}V^{(2)}_{+\dot1}-(p_2)_{+\dot1}V^{(2)}_{+\dot2}\big)
 +V^{(2)}_{+\dot1}\big((p_1)_{+\dot2}V^{(1)}_{+\dot1}-(p_1)_{+\dot1}V^{(1)}_{+\dot2}\big)
 \big].
\end{split}
\]
The first term reproduces the old restricted \(-5ab\)
coefficient when \(q=0\), \(a=(p_1)_{+\dot2}\),
\(b=(p_2)_{+\dot2}\), and the exterior spinor and both
vectors are along the previous polarizations.
The second term is missed by that projection. In particular
\(V^{(1)}\mapsto p_1\) leaves the second term with
\(V^{(1)}_{+\dot1}\) replaced by \((p_1)_{+\dot1}\)
and the curvature of the first vector set to zero.
This longitudinal term is proportional to a component of
the exterior gluino equation, and is not zero off shell.
The isolated rigid primitive pole is therefore not the
complete sourced Slavnov identity, even for neutral color.

## Scope and replay

These are bare outgoing poles, with the outgoing counterterm
taking the opposite sign. The finite part of this ordinary
insertion (including angular \(d-4\) residues multiplying
\(1/\epsilon\)), the shifted ghost–gaugino companion, and
the incoming/source-antifield pole matching are separate
pieces. Nothing is inferred about a finite independent
source redefinition from this ordinary pole calculation.

```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH=stage36/ch3_2_3_5 OPENBLAS_NUM_THREADS=1
python "$dir/replay-open-derivative-outgoing-pole.py" rigid taylor /tmp/rigid-taylor.json
python "$dir/replay-open-derivative-outgoing-pole.py" rigid simplex /tmp/rigid-simplex.json
python "$dir/check-open-derivative-outgoing-pole.py" /tmp/rigid-taylor.json /tmp/rigid-simplex.json --mode rigid
```
[Graph table](out/open-relative-outgoing-rigid-simplex.json)
(SHA-256 `c83ca2e1b54993c6ae2551b7d6659d7306d5ab013634a72fa55215076c7e032a`)
and [open color tensor](out/open-relative-outgoing-rigid-color-polynomial.json).
