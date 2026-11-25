# Comparison with *Holomorphic Feynman diagrams in four dimensions and the quantum BPS ring*

Li, Liu, Chang, arXiv:2611.24160; source read from the repository `lbotao399-stack/All-loop-holomorphic-kernels` (version 20261121-111600, `main.tex`). Companion census: `lbotao399-stack/quantum-lifts-results`. Below, "LLC" is that paper and "Stage 16" is [Q_n from graphs.md](Q_n%20from%20graphs.md).

## 1. What LLC already contains, against Stage 16

| Stage 16 | LLC | relation |
|---|---|---|
| §2: for cubic vertices only fans contribute (one source ⇒ currents proportional ⇒ dimension $n<2n$; no cycle on the interaction vertices by Laman) | Proposition b-00210, Lemmas b-00213, b-00217, Corollary b-00222 | same statement, same proof |
| §1: heat kernel and propagator as one form in $\bar x/t$; Kirchhoff currents; flat measure on the operatope | Section "Positive Schwinger times and the operatope"; the circuit dictionary (Table tab-sum-dictionary); both from arXiv:2207.14321 | same |
| §3: fan kernel $=$ flat measure $d^n\alpha\,d^n\beta$ on $R_n=\{\alpha_0/\beta_0\ge\dots\ge\alpha_n/\beta_n\}$, volume $1/(n!\,n!\,(n+1)!)$ | Theorem b-00088 and Theorem thm-sum-all-kernels (i): density $\prod_{j<n}r_{2j-1}^{n-j}r_{2j}(1-r_{2j})^{j-1}\,r_{2n}^{n-1}$ on $(0,1)^{2n-2}\times\Delta^2$, output points $x_1(r,z)$, $x_{n+1}(r,z)$, mass $1/((n!)^3(n+1))$ | **the same kernel in other coordinates** (§2 below) |
| — | closed factorial formula for every Taylor coefficient (eq-sum-N4-coeff), $O(n)$ operations per term | not in Stage 16 |
| letter structure $B_n$ (chain of brackets), confirmed by Wick contraction for $n\le3$ (all words) and $n=4$ (17 words) | the chain $C_{A_1DR_1}\prod_jC_{A_jR_{j-1}R_j}C_{A_{n+1}R_nE}$ in the $\mathcal N=4$ superfield (eq-sum-N4) | same structure; Stage 16 is an independent component check |
| — | spiders (higher-degree $\bar W$), cubic product forests, star–triangle moves, the quantum product and the quantum BPS ring, multi-graviton completions, the census of lifts | not in Stage 16 |

## 2. The two kernels are equal (`compare_fan_kernel.py`)

Write $x_1(r,z)=\sum_i\alpha_i(r)z_i$ and $x_{n+1}(r,z)=\sum_i\beta_i(r)z_i$ (LLC eq-sum-N4-points; LLC vertex $i$ = Stage 16 vertex $v_{i-1}$). Exact rational arithmetic, $n=1,\dots,5$:

1. at six random points $r$, $(\alpha(r),\beta(r))\in R_n$;
2. at the same points, $|\det\partial(\alpha_1..\alpha_n,\beta_1..\beta_n)/\partial r|$ equals the LLC density;
3. the LLC mass is $1/((n!)^3(n+1))=1/2,\,1/24,\,1/864,\,1/69120,\,1/10368000$, the volume of $R_n$;
4. all moments $\int\alpha^a\beta^b$ up to total degree 6, 4, 3, 2, 2 (for $n=1..5$; 737 moments in all) agree with those of the flat measure on $R_n$, computed with the independent parametrisation of `stage15/qn.py`.

By 1 and 2 the map $r\mapsto(\alpha,\beta)$ pushes the LLC measure to the flat measure times the number of preimages. By 3 that number is one almost everywhere. So the current-division coordinates of LLC are coordinates on $R_n$, and the LLC density is the Jacobian of the barycentric coordinates of the two output points. (2 is checked at random points, not proved as a polynomial identity.)

## 3. Is the $R_n$ form better?

No. It is the same kernel written as a uniform measure.

- **What it gives.** A coordinate-free description: the two output letters sit at $\zeta=\sum\alpha_jz_j$ and $\zeta'=\sum\beta_jz_j$, with $(\alpha,\beta)$ uniform on the pairs of points of the simplex whose $2\times(n+1)$ matrix has non-negative consecutive minors. The Kirchhoff map is inverted in one step, $t_j=\tau/\nu_j$, $u_j=\tau\mu_j/(\nu_{j-1}\nu_j)$, with $U=\tau^n/\prod\nu_j$, instead of by iterated reductions. This could be one remark in LLC.
- **What it does not give.** A closed formula for the Taylor coefficients. LLC's coordinates factorize the density, which is why eq-sum-N4-coeff is a product of factorial ratios. For computation the LLC form is better, and everything beyond fans (spiders, forests, the quantum product) is only in LLC.

So the "Conjecture" of the closed formula (Stage 15, and `conj:sn` in Section 10 of *Proof of Holomorphic Twist*) is a theorem of LLC. Stage 16 re-derives it independently and checks the letters and signs by components.

## 4. Where this session's project fits

LLC states its one assumption explicitly. The abstract says "Assuming that twisting commutes with quantization for these composite operators". The appendix says the identification of the directly quantized twisted complex with the physical one "requires a quantum comparison compatible with local operator renormalization", and that the paper assumes it. That is the statement this project addresses:

- *Proof of Holomorphic Twist*, Theorem thm:intertwine: $\Phi_\hbar\hat s^{\rm phys}=\hat s^{\rm hol}\Phi_\hbar$, and $\iota_\infty^*Q_n^{\rm phys}=Q_n^{\rm hol}\iota_\infty^*$ in an adapted scheme;
- Stage 17: graphs of the original theory, with the gaugino field and the gauge field of $D_a$ as operator letters. In the split gauge the fan of the original theory has the numerator of the holomorphic fan at one and two loops, and the kite vanishes. In the standard gauge only one loop with two external legs was done.

The letter dictionaries agree. LLC has $\tfrac12\partial_{+\dot a}c\leftrightarrow\bar\lambda_{\dot a}$ and $\partial_{+\dot a}\leftrightarrow$ the symmetrized covariant derivative. This project has $\iota_\infty^*\bar\lambda_{\dot1}=-\tfrac i2\partial_2c$, $\iota_\infty^*\bar\lambda_{\dot2}=\tfrac i2\partial_1c$, and $\iota_\infty^*\mathcal V_a=0$; conventions for spinor indices and the ghost differ.

## 5. Not checked

- The overall normalizations ($(-1)^ni^{n+1}/(2(32\pi^2)^n)$ in LLC against $\kappa^n=(N/16\pi^2)^n$ here) were not compared; they depend on the superfield normalization and on $\partial/\partial x=-\tfrac12\partial$.
- The LLC Taylor coefficients were compared only through the moments listed in §2, not formula against formula.
- Spiders, forests, the quantum product and the census were not examined.
