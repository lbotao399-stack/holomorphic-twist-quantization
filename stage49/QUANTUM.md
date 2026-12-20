# All-loop BMHV comparison for the local supergravity twist

[Physical theory and nonlinear twist](GRAVITY.md) · [Regulated form tests](cuts.py) · [Output](cuts.log)

## 1. Continue the actual cotangent propagator

Use the Chern–Simons superfield gauge of [GRAVITY §1](GRAVITY.md#1-physical-action-and-supersymmetry-ghost) with the de Rham adjoint on a flat Euclidean patch after complexification. In components the gauge propagator is the inverse curl on the transverse subspace. Indeed the cross product with $\bar p$ squares to $\bar p\otimes\bar p-\bar p^2\,1$, and the exact direction is resolved by the exterior complex. The same exterior contraction gives the ghost and antifield components, including those of the gravitino. Keep the inverse level form on the mixed internal line.

In the Breitenlohner–Maison–'t Hooft–Veltman split $p=\bar p+\hat p$ of dimension $3-2\epsilon$ the exterior form indices are physical. For the de Rham part on forms the continued line is $-i\iota_{\bar p}/p^2$. Its anticommutator with $i\bar p\wedge$ is
$$
 \frac{\bar p^2}{p^2}=1-\frac{\hat p^2}{p^2}.
$$
The constant odd adjoint of $q$ anticommutes with the contraction by the graded tensor product rule. One may include $q$ in that differential or leave it as a background leg. Treat the constant coframe as a background leg. In a local parallel frame it is removed by an ordinary flat gauge transformation that commutes with $q$.

Here is a free extension realizing the line as a compression of a genuine inverse. At an auxiliary integer number of hatted directions take the tensor product of the physical exterior complex on $\mathfrak h$ with the hatted exterior complex. With hats first and $P$ parity on their degree, the differential and contraction are
$$
 i\hat p\wedge\otimes1+P\otimes i\bar p\wedge,\qquad
 \frac{-i\iota_{\hat p}\otimes1-P\otimes i\iota_{\bar p}}{p^2}.
$$
Their anticommutator is one. Use the graded dual on $\mathfrak h^*$ with the original level form. The interactions and sources take degree zero in the hatted factor, with its dual projection at the other end. Therefore the open numerator is exactly the compressed one. No trace of the auxiliary exterior space is taken. Normalize out its free vacuum Gaussian. After compression continue metric traces to $\hat g^\mu{}_\mu=-2\epsilon$, keeping hatted derivatives until the momenta are contracted. This also fixes the gauge prescription for the untwisted connection. It does not use an alternating tensor in nonphysical dimensions.

The uncut exterior numerator in the difference variables of an edge is, up to the common Fourier factor $-i$, the two-form $\iota_{\bar p}\mathrm{vol}_3$ on those differences. The canonical contact is the three-form $\mathrm{vol}_3$. The missing contact is its multiple $-\hat p^2/p^2$. These are precisely the three terms needed when commuting the free physical differential through the Wick exponential. Equivalently the first term in the uncompressed action principle is the continued interaction variation, and the free defect supplies the noncanonical part of the paired contact. See [Stage 43 §3](../stage43/SOURCES.md#3-what-to-insert-in-bmhv). Discarding the hatted part before the ultraviolet analysis would not prove the result.

## 2. A cut cannot produce a local correction

Use vertices that are polynomials or formal series in total superfields, with no spacetime derivatives. A derivative-free bottom insertion can be singled out. In the latter case set the exterior differentials at its vertex to zero. The statement is local, for compact tests and infrared-regularized Schwinger parameters. The argument allows arbitrary valence, which matters for nonlinear changes of variables.

For a connected collection of $e$ internal lines on $v$ vertices put $n=e-v+1$. There are at most $3(v-1)$ independent one-form differences. At fixed positive Schwinger parameters the uncut physical numerator in position space on an edge is contraction of its volume with the physical position difference divided by twice the parameter, with the heat-kernel scalar factor. The simultaneous radial vector in the physical differences kills every such two-form. If the vector is zero then all ordinary numerators vanish. Consequently a nonzero uncut product satisfies
$$
 2e\le3(v-1)-1,\qquad e\ge3n+1 .
$$
This is true also on a subset of lines before any integration. Self-lines and two parallel edges vanish by their difference forms. The uncut ultraviolet degree at zero $\epsilon$ is $3n-e\le-1$. For a direct sector bound, in a simultaneous shrinking prefix of Schwinger parameters the scalar Gaussian determinant contributes $-3n/2$ in parameter degree, the measure contributes $e$, and the ordinary numerators cost at most $e/2$. To see the last bound absorb $|x|/\sqrt t$ from each edge into its Gaussian. The spanning-tree expansion gives the determinant degree simultaneously on nested prefixes, and different components add. Thus the degree before subtracting one for the radial measure is at least $1/2$. This proves convergence near every uncut face.

With a single hatted cut the exterior bound and the momentum degree are
$$
 2e+1\le3(v-1),\qquad 3n-e+1\le0 .
$$
The hatted numerator costs one parameter power on the cut, replacing the ordinary cost $1/2$. Equivalently in Fourier variables an ordinary line has degree $-1$ and a cut degree zero. Thus the sole possible local residue from a positive-loop collection occurs at
$$
 e=3n+1,\qquad v=2n+2 .
$$
The Taylor coefficient has degree zero. In particular all external momenta of that collection, including any open hatted momenta, can be set to zero in its homogeneous ultraviolet numerator. One may use a common large-time damping before setting them to zero. This evaluates only the local coefficient, without identifying a scaleless integral with its ultraviolet pole.

The following calculation kills it for **each** cut.

1. An internal vertex of valence one has zero incident momentum at this Taylor order. Its ordinary numerator vanishes. If that line is the cut, its hatted numerator vanishes, or equivalently the remaining uncut collection saturates its entire exterior space and is zero by the radial identity. The same reasoning applies if the distinguished source is such a vertex. We can therefore assume every internal valence is at least two.
2. Choose a root, the insertion if present, and let $h\ge2$ be its incident count. The remaining $2n+1$ vertices have total valence $2e-h$. Thus
$$
 \sum_{\substack{j\ne{\rm root}\\\mathrm{vertices}}}
       (3-\deg j)=3(2n+1)-(6n+2-h)=h+1 .
$$
There are at least $h+1\ge3$ bivalent vertices away from the root. Larger valences only increase the required number. The cut meets at most two of them.
3. At an untouched bivalent vertex the two ordinary momenta are equal up to sign by conservation. If the common physical vector vanishes so does the numerator. Otherwise take the exterior test vector supported just at this vertex with that physical value. It annihilates both incident two-forms and all other forms. The cut product is supposed to fill the entire $3(v-1)$-dimensional space. A top form killed by a nonzero vector is zero.

This argument is polynomial in the loop variables before integration. It uses no angular symmetry of a divergent integral. It also works for a proper saturated subgraph, taking its own zero-momentum Taylor coefficient. The subtracted Taylor remainder gains at least one momentum degree. Uncut subgraphs already have strict degree. The only zero-loop cut of degree zero is a single line. Its $\hat p^2/p^2$ is a bounded multiplier in the integer continuation and has no ultraviolet loop pole. For an internal attachment in a larger graph keep this multiplier, counting it as a cut of degree zero. In Schwinger sectors its numerator on a line which is a bridge of a shrinking prefix is bounded by the squared external injections of that prefix, without an inverse small parameter from a loop. This follows by conservation across the bridge. It gives strict convergence on a one-edge tree. In a loop prefix its hatted Gaussian second moment is bounded by a constant divided by the edge parameter. The bound follows by orthogonal projection onto the weighted cycle space. These estimates, or Taylor forests as in [Stage 43 §1](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality), remove every possible subdivergence. In applying the uncut cancellation on an inner subset it is the **complete** form tensor that is zero by radial contraction, before contraction with its environment. In Schwinger position variables the result is an identity at fixed endpoints, so it is also zero after transforming the boundary variables.

With physical external legs the remaining hatted Gaussian pair carries a factor $-2\epsilon$. There is no pole left to multiply it. The projected defect is zero. The surviving single ordinary contact is the classical bracket, including the variation of the external source. A coincident one-vertex tadpole is zero by the difference forms in the paired kernel. In the continued local bracket prescription the corresponding isolated delta at zero is zero. The result holds for the **bulk**, for the single bottom insertion, and for derivative-free changes of variables at every order. [The exact checks](cuts.log) include full exterior determinants with nonconserving control momenta. A nonzero control tests that the corresponding zero depended on routing.

## 3. Transport of the quantum theory

The bulk local master field on these interactions is the classical one in the preceding prescription. The Chern–Simons equation is satisfied by the invariant pairing and the graded Jacobi identity. The same calculation applies to a one-parameter family with a formal exterior differential on the parameter. After extracting the constant linear transformation of [GRAVITY §3](GRAVITY.md#3-an-explicit-nonlinear-substitution), interpolate the nonlinear map by scaling its homogeneous field-order-$j$ terms by $t^{j-1}$, $0\le t\le1$. The origin here is the shifted background. Equivalently scale the base fluctuation by $t$, apply the map fixing zero, and divide the image by $t$. Its formal inverse exists and the infinitesimal generator is a vector field on the base. Its cotangent Hamiltonian is linear in momenta, contains no spacetime derivative and is paired by the original level form. One can transport the background on the dual after the substitution on full superfields. The constant Jacobian test in [ghosts.log](ghosts.log) gives no field-dependent Jacobian.

Since a pointwise change preserves the exterior kinetic term, all generators and changed interactions fit §2. The family master field on this sector is therefore again classical, also on the parameter-one-form coefficient. The exact canonical transformation of the classical action transports the local quantum solution. On the final free pairs the differential is the sum of the exterior differential and the algebraic forward arrow. The algebraic reverse anticommutes with the exterior differential. Their contraction and the transpose on duals give an explicit homotopy. Vacuum constants are divided out. This proves the comparison of the shifted physical quantization with the cotangent theory of $[H,E]=E$ at the given level.

A second test can be made on ordinary unmarked graphs. In the original cotangent action each vertex emits at most one line. Thus a connected bulk graph has at most one loop. With a loop, all vertices emit and every attached tree evaluates to a nested bracket in the base. On stabilizer inputs this lies in the stabilizer. The remaining color tensor is the supertrace of a product of adjoints on $\mathfrak h$. Each adjoint commutes with $D=[q,-]$, so that supertrace equals the trace of the same product on its cohomology. Explicitly use the invariant subspace of cycles and its boundary subspace. The quotients of noncycles and the boundaries are identified by $D$ with reversed parity, giving equal traces with opposite signs. This includes products of noncommuting adjoints. [The replay](supergravity.log) tests all 510 ordered words of lengths one through eight. A dual background leg consumes the only emitter of its vertex, hence cannot occur on a loop graph. This calculation tests the ordinary Wick expansion, distinct from the cut calculation.

At finite scale include the Wick maps on the two sides, as in [Stage 43](../stage43/SOURCES.md#2-local-master-field-from-separated-tests). The Lie-algebra comparison is for the local master field and its transported composite representatives. It does not assert equality of finite off-shell integrands on different Gaussian graphs. A fixed alternative source prescription uses the local inverse source change and its derivatives. Nothing here fixes a compact level shift or framing phase at a boundary.

## 4. Every degree of perturbative point operators

The inclusion of polynomials in the full zero-form ghost, completed in the shifted commuting variables, is a quasi-isomorphism for local jets. First conjugate the flat coframe to zero in a local frame equal to the identity at the insertion. On each free superfield the exterior differential acts on jets by contracting a form slot and appending the corresponding derivative. Reverse it by exterior multiplication times differentiation in the derivative symbol, with the sign of the forward arrow. Their anticommutator counts form and derivative degree. Divide by their positive sum, and extend to a product by the total count. The internal differential from $q$ anticommutes with this reversal. Only undifferentiated zero forms remain. The interaction raises fluctuation count, so solve on the quotient in increasing formal field order. In the quantum theory §2 shows that the literal bottom subspace is still a subcomplex with no loop correction. The quotient remains acyclic by induction in $\hbar$. For higher-derivative input representatives this last argument uses local composite subtractions with the finite degree bound of [Stage 43 §1](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality) in dimension three. No assertion that arbitrary derivative insertions have zero raw contacts is needed.

In the shifted theory use the full inverse cotangent map of [GRAVITY §3](GRAVITY.md#3-an-explicit-nonlinear-substitution) on the dual ghost entries, including the derivative of the moving frame. Then remove both contractible pairs and their duals. This gives the induced complex on four odd generators. Write $h,e,f,z$ here for the linear ghost coordinates dual respectively to $H,E,M_1,Z$ in §2 of GRAVITY. Each has degree one. The entire differential in this basis is
$$
 s h=0,\qquad s e=-h e,\qquad s f=h f,\qquad s z=4i e f,\qquad
 s_n=0\quad(n>0).
$$
The weight-zero monomials under $H$ are $1,h,z,ef,hz,hef,efz,hefz$. The nonzero weights contract by Lie algebra insertion of $H$ divided by the weight. The two arrows in weight zero are $z\mapsto4i ef$ and $hz\mapsto-4i hef$. Thus cohomology has representatives
$$
 1,\qquad h,\qquad e f z,\qquad h e f z
$$
in degrees $0,1,3,4$. The product of the two positive-degree generators in the displayed order is $h e f z$. [The differential matrices](ghosts.log) have ranks $0,3,3,0,0$. In particular local gauge degree zero contains just the unit in the reduced bulk. The statement concerns germs without a boundary or defects. It neither discards the central gauge field nor predicts the boundary symmetry algebra.
