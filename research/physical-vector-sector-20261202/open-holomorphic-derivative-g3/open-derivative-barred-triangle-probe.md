# Unexpanded barred connection triangle on a nonexceptional SU(3) sample

This checks a finite triangle contributing to the physical BMHV
first relative holomorphic derivative. Use the [single-longitudinal
color witness](open-derivative-su3-single-longitudinal.md): inputs
\((T_3,T_8)\), exterior gluino/vector/vector colors
\((T_2,T_1,T_8)\), first vector longitudinal. Select the incoming
covariant-derivative connection with two ordinary cubic Yang–Mills
vertices, and rigidly vary the first vector slot, as in the
[ordinary source check](open-derivative-incoming-vector-full-pole.md).
This isolates one family before adding the other source partners or
any finite BV contacts.

The sample Cartesian Euclidean momenta, in gluino/vector/vector
order, are \(q=(1,0,2,0), p_1=(0,1,0,2), p_2=(1,-1,1,0)\).
The final gluino is \(\bar\lambda_{\dot1}\) and the second
vector has Cartesian polarization \((1,0,0,1)\).
All nonempty sums of momenta are nonzero and the three momenta
have Gram rank three. The source transfer is \(-(q+p_1+p_2)\).
Set \(\mu^2=1\) in these units, stripping the common
\(t g^3/(4\pi)^2\) and using the same source normalization as
in the ordinary calculation.

The [numerator replay](replay-open-derivative-barred-numerator-probe.py)
retains each propagator routing and every barred numerator power,
rather than using the pole's external-degree truncation.
One prior bubble provides an exact normalization check: this
unexpanded method gives \(85i/2\) for the pole and \(509i/6\)
for its rational constant after separating the logarithm, in agreement
with the independent [barred bubble integration](open-derivative-barred-bubbles-ward.md).
The triangle is then integrated with the
[complete barred radial formula](open-derivative-barred-finite-radial.md).
It has contributions with radial excess \(-1,0,1\);
the first contributes a finite inverse variance rather than a
logarithmic or power pole.

| Quantity on this triangle sample | Result |
| --- | --- |
| Ordinary \(1/\epsilon\) coefficient | \(-9i/2\) (exact; equals the graph table) |
| Finite sum, adaptive nested integration | \(-4.033319226-2.976113947i\) |
| Finite sum, smoothed Gauss–Legendre product | \(-4.033319234-2.976113963i\) |
| Separately retained convergent radial-excess \(-1\) contribution | \(-3.991205424-4.814876580i\) |

The two numerical evaluations agree on this sample within
\(2\times10^{-8}\); this is an observed comparison, not a
rigorous error bound. Changing \(\mu^2\) from 1 to 2 shifts
the computed finite value by the exact pole times \(\log 2\),
which independently tests the barred radial normalization.
The nonzero convergent term illustrates why a pole-only external
Taylor expansion cannot substitute for this finite integral.

The [triangle integrator](integrate-open-derivative-barred-triangle-probe.py)
takes [this routed numerator table](out/open-relative-numerator/connection-two-cubic-triangle.json).
The [bubble normalization check](check-open-derivative-barred-numerator-probe.py)
takes [its numerator table](out/open-relative-numerator/connection-cubic-bubble.json)
and the root output directory. The triangle result is a numerical,
nonexceptional check on one family, not a Ward cancellation or an
open-color finite \(s_1\) coefficient.
