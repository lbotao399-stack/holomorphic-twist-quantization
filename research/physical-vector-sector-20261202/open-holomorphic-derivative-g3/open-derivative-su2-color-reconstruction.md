# Exact SU(2) color reconstruction for a fixed kinematic tensor

The two input colors and the output field colors all count as
external indices of the invariant tensor. The spin-one tensor powers
with ranks four through seven have singlet multiplicities 3, 6, 15,
and 36. At each rank we use products of adjoint Kronecker tensors and,
at odd rank, one adjoint Levi-Civita tensor. The dimensions follow
from repeated addition of spin one, with spin zero tensored with spin
one giving only spin one.

The [exact color receipt](su2-open-amplitude-color-tensor-basis.json)
gives, for each rank, a basis, a set of fixed color tuples, the
projection matrix, and its integer inverse. All four selected minors
are unimodular. A nonzero minor gives the lower bound on the
dimension, and the singlet multiplicity gives the matching upper
bound. Every candidate invariant tensor is recovered exactly on
every one of the `3^n` color tuples, with no floating point solve or
color identities inferred from sampled amplitudes.

This enables an exact reconstruction from 36 independent fixed
color tuples at rank seven, rather than evaluating 2187 tuples, at
each fixed choice of the external kinematic tensor. One can instead
accumulate directly into the color basis before integration. The
single order-five probe that was evaluated previously is the first
tuple, not the entire calculation.

For the order-four probe the legacy sum over the last color yields
the same functional as fixing it. For the order-five probe the
legacy sum is exactly the sum of the requested and reversed color
components, which are two independent functionals on the rank-seven
invariant space. No kinematic covariance or Ward identity is assumed
in this reconstruction. It does not compute any of the remaining
loop amplitudes and is specific to SU(2).
