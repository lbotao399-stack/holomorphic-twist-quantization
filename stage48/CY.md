# The same physical polynomial on K3 and the four-torus

[Finite cutoff and convergence](KAHLER.md) · [Fermion signs and traces](cy.py)

## 1. Scalar and fermion modes

Take the Ricci-flat metric on a K3 surface or the flat metric and periodic spinors on a complex two-torus. Fix a parallel chiral spinor and the induced trivialization of the canonical line. Use zero supergravity vectors. The chiral integrals of [CDFK (2.25)–(2.27)](https://arxiv.org/pdf/1407.2598#page=13) can now be used with ordinary constant coefficients in the parallel frame. If coefficients carry R charge they are constant sections of the corresponding trivial lines. No gauging of an anomalous R symmetry is used. The calculation is on a fixed background and makes no statement of invariance under changes of trivialization of an anomaly line.

Take $N$ neutral chiral multiplets and a polynomial $W$ with gradient $f_I=\partial W/\partial X^I$. Require its leading homogeneous gradient of degree $d$ to vanish only at the origin. For instance $W=m X^2/2+\lambda X^5/5$ has $d=4$ when $\lambda\ne0$. Use the conjugate polynomial for the opposite chirality. Now both the scalar and the opposite auxiliary have $N$ constant modes in physical variables, all from these same $N$ fields. Use $n_j$ for the dimensions at the cutoff of [KAHLER §2](KAHLER.md#2-the-finite-physical-complex). Write $2c$ for the number of harmonic degree-one fermions. Then
$$
 \begin{array}{c|ccc}
 & h^0(\mathcal O) & h^1(\mathcal O) & h^2(\mathcal O)\\ \hline
 {\rm K3}&1&0&1\\
 {\rm torus}&1&2&1
 \end{array}
 \qquad
 c=0\ \text{or}\ N,\qquad n_1=n_0+n_2-2N+2c .
$$
The spectral subcomplex, auxiliary square, decay bound and $t$ variation of [KAHLER §4](KAHLER.md#4-the-physical-integral-at-every-spectral-cutoff) apply. In the decay bound use the projection of the gradient on the $N$ constant auxiliary modes. On the K3 surface the harmonic volume form is parallel, so the projection tests the ordinary average in the chosen frame.

With $j$ anti-chiral Yukawa terms, the kinetic count is $n_1-2j$. It cannot exceed the positive part $n_1-2c$ as the derivative vanishes on the harmonic fermions. Saturating the chiral Grassmann variables takes $N-c+j$ chiral Yukawa terms. The net power is
$$
 -n_0+N-n_2+n_1-2j+N-c+j=c-j\le0.
$$
At equality the kinetic determinant takes all positive modes. The harmonic chiral bilinear pairs $\mathcal X$ and $\mathcal X_{ij}$ through the Hessian of $W$. Its Berezin integral supplies $\det(\partial f/\partial z)$ on the constant physical scalar $z$. On the torus the two harmonic anti-chiral one-form components also pair. In [CDFK (A.2)](https://arxiv.org/pdf/1407.2598#page=50), the quadratic contribution to the top of the anti-chiral polynomial is
$$
 i\frac{\partial^2\widetilde W}{\partial x_I\partial x_J}
  \left(\widetilde{\mathcal X}_{I,\bar i}\widetilde{\mathcal X}_{J,\bar j}
       -\widetilde{\mathcal X}_{I,\bar j}\widetilde{\mathcal X}_{J,\bar i}\right),
 \qquad x_I=\bar z_I
$$
where the conjugate coordinates are identified by the physical Hermitian form. At $(\bar i,\bar j)=(\bar1,\bar2)$ the terms add by Hessian symmetry. In the exterior algebra, for $N$ variables in each set and matrix $H$, the term saturating
$\exp(\vartheta_I H^{IJ}\eta_J)$ in the order of all $\vartheta$ followed by all $\eta$ is $(-1)^{N(N-1)/2}\det H$. The nonzero constant multiplier from the frame, volume and (3.25) cancels from ratios. The second determinant is precisely $\det(\partial\widetilde f/\partial x)$.

## 2. Comparison and evaluation

On the holomorphic cotangent side the positive-mode contractions vanish for the same reason as in [KAHLER §3](KAHLER.md#3-what-the-holomorphic-integral-computes). The harmonic restriction is the opposite auxiliary times $\widetilde f$, with the displayed one-form bilinear present just on the torus. On the cycle $\widetilde F=f(z)$ the holomorphic measure gives the first determinant, and integration over the harmonic odd variables gives the second on the torus. Thus both calculations give the following scalar integrands after removing insertion-independent factors, with
$P$ the product of the inserted anti-chiral scalar polynomials.
$$
\begin{array}{c|c}
 {\rm K3} &
 P(\bar z)\det(\partial f/\partial z)\,
  e^{-\mathrm{Vol}(M)\|f(z)\|^2/\hbar}\,d^{2N}z\\
 {\rm torus} &
 P(\bar z)|\det(\partial f/\partial z)|^2\,
  e^{-\mathrm{Vol}(M)\|f(z)\|^2/\hbar}\,d^{2N}z .
\end{array}
$$
For K3 use [KAHLER §5](KAHLER.md#5-evaluate-the-integral-including-ramification). For the torus multiply its polynomial by $\det(\partial\widetilde f/\partial x)$. Thus
$$
\begin{aligned}
 \frac{\langle P\rangle_{\rm K3}}
      {\langle\det(\partial\widetilde f/\partial x)\rangle_{\rm K3}}
 &=\frac1{d^N}
 \left.\sum_{\substack{\widetilde f(x)=w\\\mathrm{regular\ fibre}}}
 \frac{P(x)}{\det(\partial\widetilde f/\partial x)}
 \right|_{w=0}^{\rm holomorphic\ extension},\\
 \frac{\langle P\rangle_{\rm torus}}{\langle1\rangle_{\rm torus}}
 &=\frac1{d^N}
 \sum_{\substack{\widetilde f(x)=0\\\mathrm{roots\ with\ multiplicities}}} P(x).
\end{aligned}
$$
The latter multiplicities follow by taking small disjoint balls around the roots. The local degrees on their boundaries are invariant under a small displacement of the value. For the anti-chiral coefficients $\widetilde f(x)=m x+\lambda x^4$, $P=x^3$, the K3 ratio is $1/(4\lambda)$. The torus ratio is $-3m/(4\lambda)$. For $m=0$ the latter is zero, although the former is nonzero. A rule discarding all global one-form zero modes would miss this difference.

## 3. A test with a positive mode left in the integral

In the paired model of [KAHLER §1](KAHLER.md#1-a-statement-with-a-specified-regulator-and-observables), retain one additional scalar mode of $X$ with profile $\cos\theta$ on the first round sphere, its exact anti-chiral one-form and its chiral partners. Keep the harmonic spaces and no other positive modes. This is a finite invariant subcomplex. The projection of $X^4+X$ on the constant auxiliary is
$$
 \frac12\int_{-1}^1\big((z+u v)^4+z+u v\big)\,dv
 =z^4+2z^2u^2+u^4/5+z .
$$
Here $u$ is the scalar coefficient and the integration variable is $v=\cos\theta$. With just one anti-chiral mode there is no anti-chiral Yukawa bilinear. The kinetic matrix saturates the nonconstant chiral fermion, so the remaining bilinear supplies the $z$ derivative of this polynomial. Integrate $z$ first with $u$ fixed. In one variable the sum of $P(x)/\widetilde f'(x)$ over a regular fibre equals the coefficient of $x^{d-1}$ in the remainder of $P$ modulo $\widetilde f-w$, divided by its leading coefficient. This follows by Lagrange interpolation. It extends to all fibres by polynomial division. At $w=0$ this coefficient for $(\bar z+v\bar u)^j$ is polynomial in $\bar u$. The radial Gaussian in $u$ therefore picks its constant coefficient, the answer at $u=0$. [The replay](residue.log) tests sixty such insertions with the positive mode present.
