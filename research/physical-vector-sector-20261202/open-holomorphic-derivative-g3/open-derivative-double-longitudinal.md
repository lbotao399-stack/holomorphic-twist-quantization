# Two longitudinal-vector checks on the relative derivative

The calculation uses the source
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                  -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big)
\]
in the fixed physical-projected Majorana BMHV convention of the
[marked calculation](relative-general-jets.md).
For the literal relative \(b\) operator multiply by \(-1/4\).
Let \(q_j=q_{+\dot j}\) be the gluino momentum and
\(p_{ij}=(p_i)_{+\dot j}\) the momentum of vector \(i\).
Project each vector onto its own momentum, with independent momenta
and without setting the source transfer to zero.
Write \(\mathcal E=q_2\bar\lambda_{\dot1}-q_1\bar\lambda_{\dot2}\)
for the linear gluino equation-of-motion component, and
\(\Delta=p_{11}p_{22}-p_{12}p_{21}\).
The common rigid coefficient and \(g^3/(4\pi)^2\) are stripped below;
the ordinary poles also have a factor \(1/\epsilon\).

With \(SU(2)\) normalized by \(C_{123}=1\), input colors \((1,2)\),
and exterior colors \((3,3,3)\) in gluino/vector/vector order, the
entire marked projection is
\[
 \frac{\mathcal E}{24}
 \left[q_1(p_{11}p_{22}+p_{12}p_{21})-2q_2p_{11}p_{21}
       +(p_{11}-p_{21})\Delta\right].
\]
The ordinary rigid and shifted gauge outgoing residues each vanish
on the same double replacement. The cancellation of the
gluino-momentum-independent monomial
\(\bar\lambda_{\dot1}p_{11}^2p_{22}^2\) occurs between graph families
in the plain-derivative source, not separately within each family.

For exterior colors \((1,1,3)\), the ordinary rigid and shifted gauge
residues on the double replacement are respectively
\[
 -\tfrac12 q_1\,\mathcal E\Delta,\qquad
 \tfrac1{12}(3p_{11}+3p_{21}-2q_1)\mathcal E\Delta.
\]
Thus both still vanish at \(q=0\) on this specific projection, but
the marked tensor does not. For the monomial above, the marked
numerators give the following exact split. Vertex counts refer to
ordinary action vertices; the source and the marked insertion are
not counted.

| Plain-derivative graphs | Exterior \((3,3,3)\) | Exterior \((1,1,3)\) |
| --- | ---: | ---: |
| Two Yang–Mills cubics and one gluino–gluon vertex | \(-1/4\) | \(0\) |
| One Yang–Mills cubic and one gluino–gluon vertex | \(1/3\) | \(0\) |
| One Yang–Mills cubic and two gluino–gluon vertices | \(1/12\) | \(1/24\) |
| One Yang–Mills quartic and one gluino–gluon vertex | \(-1/6\) | \(-1/6\) |
| All other families, including the covariant-derivative connection | \(0\) | \(0\) |
| Total | \(0\) | \(-1/8\) |

The last entry is \(+1/32\) in literal relative \(b\) normalization.
On the noncommuting probe it cannot come exclusively from the
linear gluino equation-of-motion factor. This does not rule out
nonlinear antifield variations or open-index gauge contacts,
and these are not finite \(s_1\) coefficients.

The [exact checker](check-open-derivative-double-longitudinal.py)
contracts the committed marked tensor with integer structure
constants, evaluates the independent ordinary residue tables,
and checks the split by assembling the marked graph tables again.

```sh
cd research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
python check-open-derivative-double-longitudinal.py \
  out/relative-general-exterior-polynomial.json \
  out/open-relative-outgoing-rigid-simplex.json \
  out/open-relative-outgoing-gauge-simplex.json \
  out/relative-partial-A-simplex.json \
  out/relative-connection-A-simplex.json
```
