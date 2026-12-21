# Stage 63. One ghost or one physical gaugino at arbitrary loop order

[Local Wick rules](JOINT.md) · [Curvature calculation](../stage62/README.md) · [Separate comparison with the two-loop enumerator](separate.log) · [Physical projection](../stage43/OPERATORS.md)

In the [Stage 62 prescription](../stage62/README.md), take one input at position $j$ to be $\mathfrak c$ and the other $n$ inputs to be $\widetilde f$. Use Paper I variables. In the forward planar segment with the ghost input in any position, the $(n+1)\to2$ term at loop number $n\ge1$ and order $g^{n+1}$ is
$$
 g^{n+1}\left(-\frac{N}{16\pi^2}\right)^n
 \epsilon(b,c)^n
 \int_{R_n} d^n\alpha\,d^n\beta\
 P(iq_0,\ldots,iq_n)\ \mathfrak c(b)\mathfrak c(c),
 \qquad q_i=\alpha_i b+\beta_i c .
$$
Here $P$ is the polynomial of the input plus derivatives. The pairing $\epsilon(b,c)=b_{+\dot a}c_+{}^{\dot a}$ uses the two output momenta, and $R_n$ is the product of positive unit simplices restricted by decreasing $\alpha_i/\beta_i$. For the **physical input** $\bar\lambda_{\dot a}$ in place of $\mathfrak c$, insert $-i q_{j,+\dot a}/2$ inside the same integral. This follows from the dotted input propagator in [the central contraction](JOINT.md), without replacing the incoming field by a ghost in the Wick calculation.

For open colour use the chain of [Stage 62](../stage62/README.md), raising the input ghost slot and lowering the second output slot with the invariant metric so the last output is a ghost. Keep the input indices attached to their original slots when ordering. If summing both orientations with all labelled outputs use the factor $1/2$ for the identical odd outputs. Indeed reversing the vertices gives $(-1)^{n+1}$, exchanging the momenta in the determinant gives $(-1)^n$, and exchanging the ghosts gives $-1$. A single forward planar word already includes this accounting.

The proof deals with the absolute BV symbol. Extracting the physical charge on gauge-invariant operators still uses the source and BRST transfers. A physical input can carry any extra symmetrized plus derivatives. For example at three loops the coefficient before the common prefactor for one dotted input, stripping $-i/2$, at the four positions is
$$
 \frac{4b+c}{8640},\qquad \frac{3b+2c}{8640},\qquad
 \frac{2b+3c}{8640},\qquad \frac{b+4c}{8640}.
$$
Each vector has the dotted slot of the input. In general, in the ordered exponential variables of [Paper I](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L921-L946), the ordered $u_i/(u_i+v_i)$ have means $(n+1-i)/(n+2)$ and $u_i+v_i$ has mean two. The independent total $\sum_{\rm spokes} u_i$ has mean $n+1$. Hence
$$
 \int_{R_n} q_i\,d^n\alpha\,d^n\beta
 =\frac{2((n+1-i)b+(i+1)c)}
 {(n+1)(n+2)(n!)^2(n+1)!}.
$$

Run `python3 stage63/check.py` from the root.

| Calculation | Output |
|---|---|
| [Six permutations of the Stage 25 action defect](joint.py) | [Two independent hats and general spinor current](joint.log) |
| [All three placements of the mark relative to the central vertex](chains.py) | [Symbolic through three loops, distinct tagged trees through three, fixed leaf order through five](chains.log) |
| [Proper variances and parallel-pair controls](inner.py) | [78 nonzero defect terms cancel in 84 merged-pair tests](inner.log) |
| [Stage 44 Wick enumeration before adding the cuts](separate.py) | [18 direct ghost groups, 28 mixed groups, 64 physical gaugino groups](separate.log) |
| [First moments by exponential integration](moments.py) | [230 positions through twenty loops](moments.log) |
