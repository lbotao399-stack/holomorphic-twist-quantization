# Complete outer-momentum Taylor tensors for dimensional forests

The pole of a proper one-loop subgraph depends on its **full**
external momentum. When that momentum is an outer loop momentum,
its hatted components are present even though every external
momentum of the complete graph is four-dimensional.

`forest_taylor.py` supplies the missing Taylor tensors with rational
coefficients and explicit hatted momentum nodes. It reproduces the
complete open Majorana self-energy pole. It has not yet been inserted
in every two-loop source graph.

## 1. The complete denominator

For the inner momentum \(k\), the outer momentum \(q\), and an
auxiliary mass \(m\), the denominator is

\[
\frac1{(k+q)^2+m^2}
=\frac1{k^2+m^2}
-\frac{2\bar k\cdot\bar q+2\hat k\cdot\hat q+\bar q^2+\hat q^2}
       {(k^2+m^2)^2}
+\frac{(2\bar k\cdot\bar q+2\hat k\cdot\hat q+\bar q^2+\hat q^2)^2}
       {(k^2+m^2)^3}
-\cdots .
\]

Here the displayed series is an expansion in the full momentum \(q\).
The exact Taylor terms of degrees zero through four are

\[
\begin{aligned}
&\frac1{k^2+m^2},\\[2pt]
&-\frac{2(\bar k\cdot\bar q+\hat k\cdot\hat q)}
          {(k^2+m^2)^2},\\[2pt]
&-\frac{\bar q^2+\hat q^2}{(k^2+m^2)^2}
 +\frac{4(\bar k\cdot\bar q+\hat k\cdot\hat q)^2}
           {(k^2+m^2)^3},\\[2pt]
&\frac{4(\bar k\cdot\bar q+\hat k\cdot\hat q)(\bar q^2+\hat q^2)}
          {(k^2+m^2)^3}
 -\frac{8(\bar k\cdot\bar q+\hat k\cdot\hat q)^3}
           {(k^2+m^2)^4},\\[2pt]
&\frac{(\bar q^2+\hat q^2)^2}{(k^2+m^2)^3}
 -\frac{12(\bar k\cdot\bar q+\hat k\cdot\hat q)^2
                  (\bar q^2+\hat q^2)}
           {(k^2+m^2)^4}
 +\frac{16(\bar k\cdot\bar q+\hat k\cdot\hat q)^4}
           {(k^2+m^2)^5}.
\end{aligned}
\tag{1}
\]

The executable kernel expands every term in (1). It returns all
30 distinct tensor monomials. It also handles every positive
integral denominator power and every nonnegative Taylor degree.
Its certificate checks every symbolic coefficient for denominator
powers one through four and Taylor degrees zero through six.

Each factor \(\hat k\cdot\hat q\) contributes two momentum nodes,
one carrying \((1,0)\) and the other carrying \((0,1)\) in the
inner/outer loop basis, joined by a metric edge. Each factor
\(\hat q^2\) contributes two \((0,1)\) nodes joined by a metric
edge. These are kept until the subgraph tensor is integrated and
sewn to its remaining graph. They are not replaced by a factor
\(d-4\) at construction.

The `hat_tensor` method produces these data. Its caller must add
the momentum nodes to its Gaussian pairing list and the metric
edges to its hatted contraction graph. The original denominator
line is retained as the owner of every node. Ownership does not
change an outer momentum into a physical external momentum.

## 2. Open Majorana self-energy: the corrected pole

Take the original numerator and denominators

\[
\int_k
\frac{\gamma^M(\slashed k+\slashed q)\gamma_M}
     {(k^2+m^2)((k+q)^2+m^2)}.
\tag{2}
\]

The BMHV Clifford convention is
\(\{\gamma^M,\gamma^N\}=-2\delta^{MN}\), so the full open identity is

\[
\gamma^M(\bar{\slashed q}+\hat{\slashed q})\gamma_M
=(d-2)(\bar{\slashed q}+\hat{\slashed q}).
\tag{3}
\]

Use the same integration measure as the other Stage 28 calculations:

\[
\int_k=
\left(\frac{e^{\gamma_{\mathrm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{\,4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}.
\]

The exact scalar integral is

\[
\int_k\frac1{(k^2+m^2)^2}
=
\frac{e^{\gamma_{\mathrm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{m^2}\right)^\epsilon
\Gamma(\epsilon).
\tag{4}
\]

Integration by parts, before choosing any index, gives

\[
\int_k\frac{k_Mk_N}{(k^2+m^2)^3}
=\frac{\delta_{MN}}4
  \int_k\frac1{(k^2+m^2)^2}.
\tag{5}
\]

The term linear in \(q\) in (2) is therefore exactly

\[
\begin{aligned}
&(d-2)(\bar{\slashed q}+\hat{\slashed q})
  \int_k\frac1{(k^2+m^2)^2}\\
&\qquad
-2(d-2)\gamma^M q^N
  \int_k\frac{k_Mk_N}{(k^2+m^2)^3}\\
&=
\frac{d-2}{2}(\bar{\slashed q}+\hat{\slashed q})
  \int_k\frac1{(k^2+m^2)^2}.
\end{aligned}
\tag{6}
\]

Both open slash coefficients in its pole are one:

\[
\left.(2)\right|_{1/\epsilon}
=\frac{\bar{\slashed q}+\hat{\slashed q}}
        {16\pi^2\epsilon}.
\tag{7}
\]

With the original colour, phase and Majorana orientation, the
independently derived result in
[chiral_open_selfenergy.md](chiral_open_selfenergy.md) reads

\[
\left.\Gamma_{\Lambda^C\Lambda^D}^{(1)}(q,-q)\right|_{1/\epsilon}
=-\frac{i g^2F_{Cxy}F_{Dxy}}{16\pi^2\epsilon}
  C_d(\bar{\slashed q}+\hat{\slashed q}).
\tag{8}
\]

The local counterterm has the opposite sign. Both terms in its
parenthesis are needed when it is inserted in a second loop.

If the denominator Taylor series retains
\(\bar k\cdot\bar q\) and deletes \(\hat k\cdot\hat q\),
the subtraction in the second line of (6) acts only on
\(\bar{\slashed q}\). The result has pole coefficients

\[
(\text{barred slash},\text{hatted slash})=(1,2),
\tag{9}
\]

instead of \((1,1)\).

## 3. An exact finite nested insertion

The same integration-by-parts identity gives

\[
\int_q\frac{\hat q^2}{(q^2+m^2)^3}
=\frac{d-4}{4}
  \frac{e^{\gamma_{\mathrm E}\epsilon}}{16\pi^2}
  \left(\frac{\mu^2}{m^2}\right)^\epsilon
  \Gamma(\epsilon).
\tag{10}
\]

Retain an inner pole and one extra evanescent source factor:

\[
\begin{aligned}
&\lim_{\epsilon\to0}
 \frac{d-4}{16\pi^2\epsilon}
 \int_q\frac{\hat q^2}{(q^2+m^2)^3}\\
&=
\frac1{(16\pi^2)^2}
\lim_{\epsilon\to0}
\epsilon e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{m^2}\right)^\epsilon
\Gamma(\epsilon)\\
&=\boxed{\frac1{(16\pi^2)^2}}.
\end{aligned}
\tag{11}
\]

Deleting the hatted numerator before insertion gives zero.
Equation (11) is a fully evaluated nested control. It is not
identified with the field-strength-cubic supercharge coefficient.

## 4. What the upstream diagnostic establishes

The preserved upstream `stage26/twoloop/eng2.py` calls
`E2.denom(base=(1,0), shift=(0,1,()), slot=0, massive=True)` for this
inner expansion. An actual call returns the four barred cross
terms, and no hatted cross or hatted square term. Its denominator
data use only the eight barred coordinates of the two loop momenta.
The independent diagnostic is also recorded in
[chiral_forest_audit.md](chiral_forest_audit.md).

The upstream global hatted-cycle mechanism is a separate operation.
This packet positively checks its crossed-word example
\(\Gamma^a\Gamma^b\Gamma_a\Gamma_b\): with the summed \(a\) index
inside the subgraph and \(b\) sewn outside, it gives

\[
2(d-4)_{\rm outer}
-(d-4)_{\rm inner}(d-4)_{\rm outer}.
\tag{12}
\]

Applying the inner pole operation to that split expression agrees
with the open identity
\(\Gamma^a\Gamma^b\Gamma_a=(d-6)\Gamma^b\).
The denominator defect is not evidence against this tested part
of its cycle method.

The effect of the missing denominator tensors on the published
two-point, holomorphic-momentum \(Q_2\) class is **uncomputed**.
In particular, a bulk self-energy insertion may vanish in a
specific source channel because its outer spinor tensor vanishes.
Equations (7)–(11) establish incompleteness of a general forest
operation and a possible finite consequence; they do not establish
a change to that particular claimed coefficient.

## 5. Remaining integration

The reusable kernel leaves these operations explicit:

1. Attach its hatted momentum nodes to every original graph branch.
2. Include every new hatted inner momentum in the ultraviolet-degree
   bound used to prune Taylor terms; a numerator-only bound is insufficient.
3. Take every one-loop counterterm on the complete open tensor.
4. Retain all auxiliary-mass counterterms and source/contact terms.
5. Sew those tensors to their remaining graphs and perform the
   Laurent subtraction only after the required contractions.
6. Sum all original spinor, colour and source placements.

No completed two-loop physical-source value is asserted here.

```bash
python stage28/forest_taylor.py
```

The certificate contains 104 exact checks and the complete
degree-four kernel.
