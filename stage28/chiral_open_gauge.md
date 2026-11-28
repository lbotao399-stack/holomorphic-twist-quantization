# Open gauge and ghost counterterms, including the auxiliary mass

The calculation uses the original pure \(\mathcal N=1\) SYM
action, Feynman gauge, \(e^{S/\hbar}\), and the Stage 25 colour
tensor \(F_{ABC}\). Both external Lorentz indices and the external
momentum remain \(d\)-dimensional throughout. The result supplies
bulk one-loop subtractions for a two-loop forest. It does not
compute a two-loop source coefficient or the missing source-contact
counterterms.

## 1. Original vertices and loop signs

The unsymmetrized cubic vector term in the action is

\[
-gF_{ABC}(\partial_M V_N^A)V_M^B V_N^C.
\]

Its six original field assignments give the vertex with external
vector momentum \(p\) and internal momenta \(k,-p-k\):

\[
igF_{Cxy}\bigl[
 \delta_{MA}(p-k)_B
 +\delta_{AB}(p+2k)_M
 +\delta_{BM}(-2p-k)_A\bigr].
\tag{1}
\]

Here \(M\) is the external Lorentz index and \(A,B\) in (1)
are the two internal Lorentz indices; \(C,x,y\) are colour
indices. The capital Latin letters occurring inside a Kronecker
delta in this section are Lorentz indices. The colour tensor
always has the explicitly displayed colour labels.

The second vertex has the opposite momenta. The product of its
momentum sign with the two vertex phases gives the positive
factor \(1/2\) multiplying the product of the two square brackets.
The half is the ordinary identical-vector loop factor.

For the ghost loop, the original vertex
\(-igF_{xCy}p_{\bar c,M}\), the oriented ghost propagators and
the Grassmann contraction give the numerator

\[
-k_M(k+p)_N.
\tag{2}
\]

For the Majorana loop, the original \(1/2\) in the action and
the two possible fermion assignments leave the closed-loop factor
\(-1/2\). The closed original spinor trace has
\(\operatorname{tr}\mathbf1=4\); its hatted factor has normalized
trace one. The complete numerator is therefore

\[
\begin{aligned}
-\frac12\operatorname{tr}
 \bigl(\gamma_M\slashed k\gamma_N(\slashed k+\slashed p)\bigr)
={}&-2\bigl[k_M(k+p)_N+k_N(k+p)_M\\
&\hspace{35mm}-\delta_{MN}k\cdot(k+p)\bigr].
\end{aligned}
\tag{3}
\]

This is a closed fermion trace inside the subgraph. The external
Lorentz indices, including their hatted values, are not traced.
No four-dimensional external-spinor restriction enters (3).

Contracting the nine terms in the product of (1) gives

\[
\begin{aligned}
&\delta_{MN}(5p^2+2p\cdot k+2k^2)
 +(d-6)p_Mp_N\\
&\quad +(2d-3)(p_Mk_N+k_Mp_N)
 +(4d-6)k_Mk_N.
\end{aligned}
\tag{4}
\]

All factors of \(d\) in (4) arise from an explicit summed Lorentz
index. Equation (4) is calculated from the nine contractions;
covariance is not used to infer its coefficients.

## 2. Exact open tensor integrals

Write the common scalar bubble explicitly as

\[
\int_k\frac1{k^2(k+p)^2}
=\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}
 (\bar p^2+\hat p^2)^{-\epsilon},
\qquad d=4-2\epsilon.
\tag{5}
\]

Each integral has measure \(d^dk/(2\pi)^d\) and the indicated
power of \(\mu\). The exact numerator integrals relative to (5)
are

\[
\begin{aligned}
\int_k\frac{k_M}{k^2(k+p)^2}
 &=-\frac{p_M}{2}\int_k\frac1{k^2(k+p)^2},\\
\int_k\frac{k_Mk_N}{k^2(k+p)^2}
 &=\frac{d\,p_Mp_N-p^2\delta_{MN}}{4(d-1)}
       \int_k\frac1{k^2(k+p)^2},\\
\int_k\frac{k^2}{k^2(k+p)^2}&=0.
\end{aligned}
\tag{6}
\]

The last integral is a shifted massless tadpole. It is zero in
dimensional regularization without setting \(p^2\) to zero.
The tensor coefficient in the second line follows directly by
shifting the Feynman parameter integral; the two beta-integral
ratios are

\[
\frac{\mathrm B(d/2,d/2)}
     {\mathrm B(d/2-1,d/2-1)}=\frac{d-2}{4(d-1)},
\qquad
\frac{\mathrm B(d/2+1,d/2-1)}
     {\mathrm B(d/2-1,d/2-1)}=\frac{d}{4(d-1)},
\]

with \(\mathrm B(a,b)=\Gamma(a)\Gamma(b)/\Gamma(a+b)\).

Every entry below multiplies
\(g^2F_{Cxy}F_{Dxy}\) and the scalar integral (5).

| Original loop | Coefficient of \(p^2\delta_{MN}\) | Coefficient of \(p_Mp_N\) |
| --- | --- | --- |
| Two cubic vector vertices | \((6d-5)/(4(d-1))\) | \((6-7d)/(4(d-1))\) |
| Ghost | \(1/(4(d-1))\) | \((d-2)/(4(d-1))\) |
| Majorana gaugino | \(-(d-2)/(d-1)\) | \((d-2)/(d-1)\) |
| Sum | \((d+2)/(2(d-1))\) | \(-(d+2)/(2(d-1))\) |

The quartic vector diagram is a massless one-propagator tadpole
and is zero in this calculation. Its auxiliary-mass contribution
is retained separately below.

Thus the complete uncontracted one-loop two-point function, in
external order \(V_M^C(p),V_N^D(-p)\), is

\[
\boxed{
\Gamma^{(1)}_{V_M^C V_N^D}(p,-p)
=g^2F_{Cxy}F_{Dxy}
 \frac{d+2}{2(d-1)}
 (p^2\delta_{MN}-p_Mp_N)
 \int_k\frac1{k^2(k+p)^2}.}
\tag{7}
\]

The combined coefficient is \((3-\epsilon)/(3-2\epsilon)\).
Equations (5) and (7) retain the regulator dependence of the whole
bare bubble; the finite nonlocal part is not confused with a local
restoring counterterm.

The pole and minimal-subtraction insertion are consequently

\[
\boxed{
\Gamma^{(1)}_{V_M^C V_N^D}\big|_{1/\epsilon}
=\frac{g^2}{16\pi^2\epsilon}F_{Cxy}F_{Dxy}
 (p^2\delta_{MN}-p_Mp_N),}
\tag{8}
\]

\[
\boxed{
\delta\Gamma^{(1)}_{V_M^C V_N^D}
=-\frac{g^2}{16\pi^2\epsilon}F_{Cxy}F_{Dxy}
 (p^2\delta_{MN}-p_Mp_N).}
\tag{9}
\]

The full tensor in these expressions has the four blocks

\[
\begin{array}{c|cc}
 &\nu&n\\\hline
\mu&(\bar p^2+\hat p^2)\delta_{\mu\nu}
       -\bar p_\mu\bar p_\nu&-\bar p_\mu\hat p_n\\
m&-\hat p_m\bar p_\nu&(\bar p^2+\hat p^2)\hat\delta_{mn}
       -\hat p_m\hat p_n
\end{array}.
\tag{10}
\]

All four blocks were present in (1)–(6); they are not supplied by
extrapolating a barred external calculation.

## 3. Original ghost two-point function

Use external order \(\bar c^C(p),c^D(-p)\), for which the
original tree coefficient is \(-p^2\). The two ghost–vector
vertices and their original contraction give

\[
\Gamma^{(1)}_{\bar c^C c^D}(p,-p)
=g^2F_{Cxy}F_{Dxy}
  \int_k\frac{p\cdot(p+k)}{k^2(k+p)^2}
=\frac{g^2}{2}F_{Cxy}F_{Dxy}p^2
  \int_k\frac1{k^2(k+p)^2}.
\tag{11}
\]

The vector integral in (6) supplies the half. Here
\(p^2=\bar p^2+\hat p^2\) remains unrestricted. The subtraction
in the same external order is

\[
\boxed{
\delta\Gamma^{(1)}_{\bar c^C c^D}
=-\frac{g^2}{32\pi^2\epsilon}F_{Cxy}F_{Dxy}
 (\bar p^2+\hat p^2).}
\tag{12}
\]

## 4. Auxiliary gauge mass required by infrared rearrangement

Now give every internal denominator the same positive mass squared
\(m^2\), keep the original numerators, and set the external
momentum to zero only for calculating the auxiliary mass term.
This is a specified infrared rearrangement, not the physical
massless theory. Define its tadpole by its complete integral:

\[
\int_k\frac1{k^2+m^2}
=\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
 \Gamma(\epsilon-1)(m^2)^{1-\epsilon}.
\tag{13}
\]

Integration by parts gives

\[
\int_k\frac{k^2}{(k^2+m^2)^2}
=\frac d2\int_k\frac1{k^2+m^2}.
\tag{14}
\]

At zero momentum, (2)–(4), (14), and the literal quartic action
give the following coefficients of
\(g^2F_{Cxy}F_{Dxy}\delta_{MN}\) times (13):

| Original diagram | Exact coefficient | Pole coefficient in units \(g^2F_{Cxy}F_{Dxy}m^2\delta_{MN}/(16\pi^2\epsilon)\) |
| --- | --- | --- |
| Two cubic vector vertices | \(3(d-1)/2\) | \(-9/2\) |
| Quartic vector tadpole | \(-(d-1)\) | \(3\) |
| Ghost | \(-1/2\) | \(1/2\) |
| Majorana gaugino | \(d-2\) | \(-2\) |
| Sum | \(3(d-2)/2\) | \(-3\) |

For the quartic action, the six choices of contracted internal
slots have colour/Lorentz factors \(d,d,-1,-1,0,0\). Multiplying
by its \(-1/4\) and taking the quadratic field derivative gives
\(-(d-1)\). Thus its contribution has not been removed as a
massless tadpole after the mass was introduced.

The required auxiliary mass subtraction is

\[
\boxed{
\delta\Gamma^{(1),\mathrm{mass}}_{V_M^C V_N^D}
=\frac{3g^2m^2}{16\pi^2\epsilon}
 F_{Cxy}F_{Dxy}\delta_{MN}.}
\tag{15}
\]

In a mixed-mass rearrangement, each denominator must keep its
actual mass. The exact partial fraction identity gives

\[
\int_k\frac{k^2}{(k^2+m_1^2)(k^2+m_2^2)}
 \bigg|_{1/\epsilon}
=-\frac{m_1^2+m_2^2}{16\pi^2\epsilon}.
\tag{16}
\]

Accordingly the cubic-vector, ghost and Majorana loop mass poles
have multipliers \(-9(m_1^2+m_2^2)/4\),
\((m_1^2+m_2^2)/4\), and \(-(m_1^2+m_2^2)\), respectively.
The quartic tadpole has multiplier \(3m_V^2\) for its actual
internal vector denominator. Each multiplier is in units
\(g^2F_{Cxy}F_{Dxy}\delta_{MN}/(16\pi^2\epsilon)\).
Equation (15) cannot simply be inserted into a graph whose
rearrangement assigns different masses.

The ghost two-point function has an external antighost derivative,
so it has no constant auxiliary mass term at zero external momentum.

## 5. Exact verification and limits

`chiral_open_gauge.py` contracts the nine original vector numerators
symbolically, computes the beta-integral ratios, and retains the
complete generic-\(d\) answers. It checks all original cubic-vertex
entries in dimensions five and seven, including the hatted external
momenta and vector indices. The closed Majorana trace is replayed
in explicit Clifford realizations with one and three hatted
directions, with all four Lorentz indices open.

The separate exact Stage 25 Wick replay verifies 490 physical
polynomial coefficients, including all zeros and each loop family
separately. A massive ultraviolet extractor then verifies all 64
original physical tensor entries of the four auxiliary-mass
diagrams, including the quartic vertex. These checks confirm
the signs and ordinary/Majorana normalization independently of the
generic tensor derivation; no coefficient is fitted to them.

```bash
python stage28/chiral_open_gauge.py --check
```

The supplied counterterms remain open when used inside an outer
loop. The finite bulk restoration, source/contact counterterms,
overlapping forests and the full corrected two-loop integration
are additional requirements. Their combination into the requested
\(Q_2\) is not claimed by this packet.
