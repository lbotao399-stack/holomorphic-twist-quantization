# Complete ordinary/marked comparison at one physical BMHV g4 probe

This is one nonexceptional rank-three projection of the four-field
part of the contracted $bb$ row. The outgoing momenta are
$e_1,e_2,e_3,(1,2,3,0)$, in surviving barred gluino/vector/vector/vector
order. The gluino is component $\dot 1$, the vector polarizations
are $(1,1,0,1),(0,1,1,-1),(1,0,1,1)$, and the exterior colors are
$(1,1,2,2)$ in the existing $SU(2)$ normalization. It is not a
general-momentum, off-shell BV statement or a complete result for
all entries of the quantum supercharge.

## Independent ordinary assembly

- The ordinary [upper source](bmhv-bb-g4-ordinary-upper-finite.md)
  and [lower source](bmhv-bb-g4-ordinary-lower-finite.md) are the
  complete barred and explicit-hat contributions at this probe.
  The lower includes both the quadratic and the cubic classical
  variations required by the coupling order.
- The independently computed [bulk endpoint numerators](bmhv-bb-g4-endpoint-bulk-boxes.md)
  are integrated together with the ordinary quartic gauge contact
  graphs. There are 22 Euler and 18 rigid route multisets per
  spectator. For the additional contact graphs the quartic vertex
  carries two exterior vectors. The Euler cyclic average is
  consequently $1/3$; in the rigid channel the exterior vector
  antifield still fixes the start. There is no explicit hat finite
  contribution in these four-field bulk form factors. The Euler
  graphs have superficial UV degree $-1$ and no repeated soft
  line. The rigid graphs have degree $-2$; the derivative in the
  mixing vertex and the adjacent gluino numerator suppress the
  sole repeated denominator quadratically at its soft route.
- Cubic bulk diagrams sewn to the cubic tree source and quadratic
  bulk diagrams sewn to the quartic tree source are computed
  separately. The nonlinear tree source is contracted directly
  in both channels, with the actual surviving spectator colors.
  As a tree calibration, the same code reproduces every prior
  linear-source projection in both channels. For these
  lower-valence loops, the independently computed local
  Taylor/angular pole and explicit hat term are included.
  Their summed signed-engine pole is $8-2i$ and their explicit
  hat term is $-12+3i$.

The three isolated bulk-only triangle targets are met by the
four-field integrations. After all bulk and source terms are
added, all 28 scalar box classes, all 21 possible scalar triangle
classes, the subtraction-scale logarithm, and all remaining
kinematic logarithms have zero coefficients. The pole also
vanishes. The ordinary finite sum is

| Contribution | Signed source-engine normalization |
|---|---:|
| Barred finite | $7/4-7i/16$ |
| Explicit evanescent finite | $-31/4+31i/16$ |
| Sum | $-6+3i/2$ |

The common rigid ghost and $g^4/(4\pi)^2$ are stripped. The
literal contracted $bb$ normalization multiplies the sum by
$-1/4$, giving $3/2-3i/8$.

## Independently marked comparison

The marked source computation is read from its previous
independent parameter-first replay. Its canonical JSON checksum
is pinned, instead of a whitespace-dependent serialization
checksum. The original reference Git blob is
`ef0d1b49eb436adc8143c488539bbcf66d309397`, with 588 diagram
records and 672 color polynomials. None of its coefficients
was used to compute any ordinary contribution above.
For the comparison, project each recorded Majorana/vector
polynomial on the displayed external data and independently
contract both source color labels with the diagonal adjoint
pairing and the remaining labels with the $SU(2)$ structure
constants. The marked sum is exactly $-6+3i/2$ before
the literal conversion, agreeing with the ordinary sum.
The marked bulk-defect file contributes no records to this
particular projection; that is not a statement about all
bulk restoring terms or about other BV components.

[Exact assembled comparison](out/bb-g4-ordinary-full-ward-probe.json) ·
[Lower-valence bulk finite data](out/bb-g4-bulk-lower-valence-finite.json)

    export OPENBLAS_NUM_THREADS=1
    for j in 1 2 3; do
      for channel in Euler rigid; do
        python check-bb-g4-ordinary-bulk-four-field-finite.py --spectator "$j" --channel "$channel"
      done
    done
    python check-bb-g4-ordinary-bulk-lower-valence.py
    python check-bb-g4-ordinary-full-ward-probe.py

The four-field calculation reuses the independently produced
cubic Wick numerator files from the endpoint check, and the
last command expects the previously generated independent
marked replay at `out/bb-g4-independent-hat.json`.

## Independent targets for a rank-four follow-up

A separate marked projection is now available on the ordered momenta
$(1,0,2,0),(0,1,0,1),(1,-1,1,0),(0,1,0,2)$, with determinant $-1$.
Use the same surviving dotted gluino component and vector
polarizations $(1,0,0,1),(0,1,1,-1),(0,0,1,1)$. Unlike the
rank-three check, the exterior Euler components are both active:
$(i,-2i)$ in the signed engine convention. The independently
marked literal $bb$ targets on the three color probes
$(1,1,2,2),(1,2,1,2),(1,2,2,1)$ are $(3/2,-3/4,-3/4)$.
These are **targets only** for a future ordinary rank-four Ward
replay, not a calculation of that replay.

    OPENBLAS_NUM_THREADS=1 python evaluate-bb-g4-marked-rank-four-target.py
