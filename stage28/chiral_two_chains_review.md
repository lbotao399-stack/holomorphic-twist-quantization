# Independent review of the terminal two-chain reducer

Reviewed [recovery_two_chains.py](recovery_two_chains.py) and
[its proof](recovery_two_chains.md). A fresh independent replay passes
all 2,078 exact checks and reproduces its JSON byte for byte.

## Algebra and contraction type

The reducer first expands each complete word into antisymmetric
Clifford blades. It joins all metric edges before comparing the
remaining blades. A repeated index inside a blade is zero; the
relative ordering sign of the two blades is retained. A connected
metric component without a remaining blade index contributes one
factor of \(d-4\). The algorithm requires every terminal dummy
index to occur twice and rejects a free index.

The retained state invariant is the **product of two separate
constant-spinor bilinears**. It is not a matrix product sewn along
one spinor path. The distinction is already visible at rank two:

\[
\sum_{m,n}(s_0^T\hat C\Gamma^{[m}\Gamma^{n]}s_0)^2=0,
\]

\[
\sum_{m,n}s_0^T\hat C\Gamma^{[m}\Gamma^{n]}
                      \Gamma_{[m}\Gamma_{n]}s_0
=(d-4)-(d-4)^2.
\]

The first identity follows from the antisymmetry of the charge word
between commuting spinors. The second follows from actual Clifford
multiplication. The code represents these as different contractions.

The raw four-letter two-chain result keeps both
\(3(d-4)^2-2(d-4)\) and the independent contracted rank-four
bilinear squared. Rank three is also retained. The exact integer
matrix comparator uses signed permutations and direct state matrix
elements, independently of the formal metric-joining algorithm.
The three unit-state rank-three values are \(42,0,0\), consistent
with the independent full quartic identity in
[chiral_hat_state.md](chiral_hat_state.md).

## Continuation guard: issue found and corrected

The initial helper checked whether a state invariant had a supplied
substitution, but did not check whether that substitution introduced
another unresolved invariant. For example, supplying the rank-four
invariant as the value of the rank-three invariant originally returned
the unresolved rank-four invariant divided by \(\epsilon^2\).

The corrected helper checks the result after simultaneous substitution.
It now rejects both an unresolved rank introduced by the supplied data
and a dependency hidden behind simultaneous substitutions. A genuinely
explicit series is used exactly: the test supplying
\(\epsilon-2\epsilon^2\) and a double pole returns
\(1/\epsilon-2\). No default state value is introduced.

## Scope

The reducer is terminal. It cannot replace full open-word propagation
inside a source or bulk forest. It supplies no dimensional
continuation of the surviving state invariants and no physical loop
coefficient. Those limits are stated in both code and proof.

The leading mixed-source calculation avoids the unknown invariant
through its separate complete adjacent-slash cancellation. The
left-regular-module construction in
[chiral_regular_module.md](chiral_regular_module.md) is not adopted
as an all-loop source prescription: its valid bare-word functional
does not by itself resolve normalized rank-one source sewing.

The reviewed Python source SHA256 is
`7e1a66e989a8288d961e68edf87bc7059265170b787e204d4261ebac865ba723`.
