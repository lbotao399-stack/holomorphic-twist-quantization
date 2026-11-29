# Independent review of the mixed Lorentz basis

The physical tensor space in
[two_loop_mixed_basis.py](two_loop_mixed_basis.py) is reviewed separately
from the graph evaluator. The source variation has dimension six and
selected Lorentz weights \((3/2,1/2)\). The undotted weight can belong to
spin \(3/2\) or spin \(5/2\); annihilation by the raising generator was
not proved. Two original external gauginos leave exactly three powers
of their unrestricted physical momenta.

An independent Clebsch–Gordan decomposition, using the irreducible
decomposition of each symmetric power of the vector representation,
gives the following multiplicities in the four separate momentum
bidegrees:

| Ordered external spinors | \((0,3)\) | \((1,2)\) | \((2,1)\) | \((3,0)\) |
| --- | ---: | ---: | ---: | ---: |
| Two barred gauginos | 1 | 3 | 3 | 1 |
| Two undotted gauginos, left spin \(3/2\) | 1 | 4 | 4 | 1 |
| Two undotted gauginos, left spin \(5/2\) | 0 | 1 | 1 | 0 |
| One barred and one undotted gaugino | 0 | 0 | 0 | 0 |

The two separate undotted rows have both been independently reproduced
by Clebsch–Gordan decomposition. Together with the barred row they give
twenty covariants. The initial eighteen-column helper omitted the
spin-\(5/2\) row and was corrected before any amplitude coefficient was
certified. None of these twelve undotted-output coefficients can be set
to zero by citing the one-loop pattern or an unproved quantum R symmetry.

The spin-\(3/2\) undotted construction contracts one pair among the three momentum
and two field undotted indices, sets the three remaining highest-weight
indices to the original \(+\), contracts one pair of the momentum dotted
indices, and leaves the input dotted index free. These are the complete
epsilon contractions for this representation. The selected ten columns
have full rank, separately by bidegree, at the stated unrestricted
momenta. The corrected helper includes the two additional spin-\(5/2\)
descendant columns, each obtained by lowering all five original
undotted momentum/field indices in turn. Its complete symbolic raising
and weight identities verify their representation directly.

The fixture has

\[
 p^2=1,\qquad v^2=5,\qquad p\cdot v=1,
 \qquad p^2v^2-(p\cdot v)^2=4.
\]

It neither imposes a mass-shell equation nor identifies the two norms.
The recovery routine solves each bidegree separately and compares all
32 original entries, including both mixed-chirality blocks. An
independent matrix calculation confirms that the single-fixture ranks
are \((2,7,7,2)\) and the two-fixture ranks are \((2,8,8,2)\). A single
fixture therefore cannot determine all twenty coefficients, even when
its momenta obey no special state equation. The corrected general
recovery requires both fixtures and rejects an underdetermined solve.

For the running prepared graph sum, the separate all-momentum
[original-spinor theorem](two_loop_mixed_chirality.py) proves that all
twelve undotted coefficients vanish globally. The conditional recovery
then determines the eight barred coefficients uniquely at the first
fixture while still comparing all 32 original entries. It does not
infer a global undotted zero from a sampled zero. Locality and the
physical source matching remain obligations of the amplitude proof.

No equation-of-motion factor or colour relation is removed. The corrected
twenty-column helper and the explicitly conditional recovery are
approved for this use after the separate chirality certificate.
