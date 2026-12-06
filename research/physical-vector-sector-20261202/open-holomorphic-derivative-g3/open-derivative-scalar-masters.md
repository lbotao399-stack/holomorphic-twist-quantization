# Exact finite scalar-master reduction on the active open-color projection

This is an analytic check of the [corrected four-node Ward
projection](open-derivative-plus-antifield-closure.md). It includes
the ordinary barred incoming and outgoing source terms (including
the restored plus-gluino antifield), ordinary barred cubic bulk
sewing and the full two ordinary quadratic bulk terms. It does
not add the explicit hatted source or cubic bulk terms, the
marked insertion, or the finite restoring source contacts.
The rigid ghost and $g^3/(4\pi)^2$ are stripped, in the fixed source
normalization of the earlier check.

All ordinary poles and the coefficients of the simple scalar
triangle, $\log 2$, $\log 5$ and $\log\mu^2$ cancel exactly at each
of the four nodes. The rational remainders before the additional
local terms are:

| Shear node s | Finite rational coefficient |
|---:|---:|
| -1 | $-55/16-153i/32$ |
| 0 | $-83/16-153i/32$ |
| 1 | $-111/16-153i/32$ |
| 2 | $-139/16-153i/32$ |

These agree with the previous two numerical calculations after
separating the explicit local hatted terms of the cubic bulk
amplitudes. The values are not a complete local $s_1$ coefficient.

## Local equality with the separately computed marked insertion

The direct hatted replay yields zero from the restored upper
plus-gluino antifield and the two gauge-antifield alternatives on
this projection. The analogous lower additional hatted packets
also vanish on the selected colors. The previously tabulated
ordinary source hat terms sum to $(20s-5)/16-127i/32$.
The two Euler cubic bulk hat terms together contribute $12(s+1)$
after graded sewing; the projected rigid cubic bulk hat terms
vanish. Adding these to the rational table gives exactly
$$
  \frac{13+23s}{2}-\frac{35i}{4},
  \qquad s=-1,0,1,2.
$$

The **separately Wick-contracted marked local amplitude** has those
same four values in the common normalization. Thus the ordinary
finite Ward difference, including the explicit hats, reproduces
the marked local amplitude on the tested projection with no
adjustable finite coefficients. The equality does not add the
ordinary and marked evaluations to one another: it compares two
calculations of the same breaking in the convention used here.
It does not classify the still-allowed finite source contacts or close
other color, spin, momentum, or coupling sectors.

## Analytic masters and the infrared-pole bookkeeping

Let $D_i=(\ell+P_i)^2$ be full $d$-dimensional inverse propagators
and let $s_{ij}=(P_i-P_j)^2$. For the scalar triangle with the
$i$th route doubled, write $x=s_{ij}$, $y=s_{ik}$ and $z=s_{jk}$,
with distinct indices. In the pinned $\overline{\mathrm{MS}}$
measure, stripping the common loop factor, the result is
$$
 T_i=-\frac{1}{xy}
      \left[\frac{1}{\epsilon}+\log\frac{\mu^2z}{xy}\right]
      +O(\epsilon).
$$
Its pole is infrared even though all external invariants are
nonzero. Write $T$ for the unit-power triangle and $B_{21}$ for
a bubble with one doubled denominator. Integrating the divergence
of $(\ell+P_i)/(D_0D_1D_2)$ gives
$$
 \sum_{j\ne i}s_{ij}T_j=2B_{21}(s_{jk})-(d-4)T,
$$
where on the right $j,k$ are the two indices other than $i$.
The bubble gamma ratio is
$B_{21}(s)=-(1-2\epsilon)B_{11}(s)/s$ and
$B_{11}(s)=1/\epsilon+\log(\mu^2/s)+2+O(\epsilon)$.
Inverting the zero-diagonal distance matrix yields the displayed
triangle formula; $T$ is finite at these momenta. The implementation
also integrates all two-denominator terms analytically by shifted
beta moments. Their gamma factors at nonpositive integer arguments
are expanded by recurrence before taking the finite part.

There are two separate places where setting the loop integration
to four dimensions too early is incorrect:

1. The exact plane reduction angular-averages the transverse
   numerator in $d-2$ dimensions. A transverse rank-$2j$ weight
   at $d=4$ carries the relative correction
   $1+\epsilon\sum_{k=1}^j1/k$.
2. After cancelling a denominator, any remaining positive power
   of that inverse propagator in a two-denominator numerator
   is its **full $d$-dimensional norm**, not its barred norm.
   In a shifted bubble this is
   $\ell'^2+2\ell'\cdot Z+Z^2$. The rotational average of
   $(\ell'^2)^u(\ell'\cdot Z)^{2h}$ cancels the angular gamma
   ratio only partially, retaining the factor
   $(d/2+h)(d/2+h+1)\cdots(d/2+h+u-1)$ in the radial integral.
   Omitting that factor or replacing the norm with its barred
   part preserves many poles and logs but changes finite
   rational terms, including the four-node locality test.

The implementation compares the rational-master residue of every
original row to the previous Taylor/Feynman-parameter residue,
so artificial reduced-master infrared poles are not identified
with a physical uncancelled pole. Regression controls include
parallel and transverse Cartesian numerators and a duplicated
route; all reproduce direct integration. The present check
establishes cancellation of the independent logarithms at the
four explicit nodes, not on all kinematic configurations.

Replay from the Stage 36 work directory:
```sh
python reduce-open-derivative-scalar-masters.py > open-derivative-scalar-masters-validation.txt
python replay-open-derivative-plus-hat-local.py > open-derivative-plus-hat-local-validation.txt
python replay-open-derivative-gauge-antifield-hat-local.py > open-derivative-gauge-antifield-hat-local-validation.txt
python check-open-derivative-lower-additional-hats.py > open-derivative-lower-additional-hats-validation.txt
python check-open-derivative-ordinary-marked-equality.py
```
