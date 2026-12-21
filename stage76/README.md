# Stage 76. Physical charge on symmetric covariant jets

[Radial derivative](RADIAL.md) · [Finite basis change](SPLIT.md) · [Proof for the composite map](TRANSFER.md) · [Checks](check.log) · [Higher terms](full.log)

## 1. Result and prescription

Use the [ordinary BMHV source construction](../stage43/SOURCES.md#3-what-to-insert-in-bmhv), with restored symmetry, matched couplings, canonical kinetic terms and polynomial potentials about the massless free theory. There is no upper bound on their valence. Require no tadpole in the source calculation below, invariance of the potentials and cancellation of the symmetric cubic gauge anomaly. The group is compact reductive. Work on invariant words of symmetric covariant jets, with the **single** central positive ghost summand treated in [TRANSFER §4](TRANSFER.md#4-a-single-central-ghost).

For $s_n^{\rm rel}$, the matched coefficient of $\hbar^n$ on holomorphic words, use the [seven rows in ordinary BMHV](../stage69/README.md) in completed physical letter units. The tree coefficient is [the classical variation](../stage69/ordinary.py#L63-L94). Couplings refer to these coordinates throughout. Let $T_{\dot a}$ denote the derivative of an invariant physical word written in covariant jets. For $U$ the [finite triangular change](SPLIT.md#2-a-linear-equation-on-maps), the charge matrix in the composite prescription of [TRANSFER §3](TRANSFER.md#3-fixing-the-leading-map) is
$$
 \boxed{\displaystyle
 Q_n^\nabla=U s_n^{\rm rel} U^{-1},\qquad
 [T_{\dot a},Q_n^\nabla]=0,\qquad Q_0^\nabla=s_0^{\rm rel}.}
$$
The second identity uses $T_{\dot a}U=U\partial_{\dot a}$ and ordinary momentum conservation. The actual physical charge is computed on the untwisted gauge classes by [Stage 43 §2](../stage43/OPERATORS.md#2-a-contraction-that-survives-the-quantum-correction). For its representation here use
$$
 Q_\hbar \Pi_{\rm comp,\hbar}^\nabla
 =\Pi_{\rm comp,\hbar}^\nabla
    \sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}\hbar^n Q_n^\nabla .
$$
The leading term of $\Pi_{\rm comp,\hbar}^\nabla$ is the literal symmetric inclusion. Higher terms include the source flow, gauge projection and the two translation homotopies. This fixes a particular linear operator scheme. The unmodified coefficients of minimal subtraction require their own finite source change. The [first derivative calculation of Stage 73](../stage73/README.md) uses open colours and a different finite pair prescription.

For $k$ input plus derivatives, the term of interaction degree $n+1+j$ has $k+2n-2j$ derivatives. Every power in the two basis changes is finite on a fixed word. See [SPLIT §4](SPLIT.md#4-termination-and-interaction-degrees). A two-letter input can have a nonzero two-loop coefficient in these coordinates.

## 2. A one-loop test

Take pure $SU(2)$ with the orthonormal adjoint frame of [Stage 69](../stage69/compare.py#L32-L34), $C^0{}_{12}=1$ and cyclic permutations. Write $f$ for the plus curvature, $\langle\ ,\ \rangle$ for the invariant metric, and subscripts $pq$ on a letter for the respective counts of the two commuting plus derivatives. In covariant coordinates apply the symmetric replacement after evaluation. $\mathfrak c_{10},\mathfrak c_{01}$ then stand for $-2\bar\lambda_{\dot0},-2\bar\lambda_{\dot1}$. Hereafter suppress the relative superscript. Take
$$
 X=\langle f,\mathfrak c_{20}\rangle .
$$
In the tree formula $T_{\dot a}=\partial_{\dot a}+[s_0,H_{\dot a}]$ the bracket is graded. Replacing $s_0$ by the matched series $s$ makes the two operators commute with $s$, but they fail to commute with one another. Indeed, at one loop
$$
\begin{aligned}
 H_{\dot0}s_1 H_{\dot1}X
 &=\frac{g^2}{144\pi^2}
   (3\langle f,f_{20}\rangle+\langle f_{10},f_{10}\rangle),\\
 H_{\dot0}H_{\dot1}s_1 X
 &=-\frac{g^2}{144\pi^2}
   (2\langle f,f_{20}\rangle+\langle f_{10},f_{10}\rangle),\\
 [H_{\dot0},[s_1,H_{\dot1}]]X&=\frac{g^2}{144\pi^2}\langle f,f_{20}\rangle .
\end{aligned}
$$
$H_{\dot0}X=0$. By the graded Jacobi identity the remaining translation commutator is the bracket with $s_0$ of this last operator. Explicitly,
$$
 [\hbar]\,[\partial_{\dot0}+[s,H_{\dot0}],\partial_{\dot1}+[s,H_{\dot1}]]X
 =-\frac{g^3}{36\pi^2}\langle f,[f_{10},\mathfrak c_{10}]\rangle .
$$
The coefficient of $f^0 f_{10}^1\mathfrak c_{10}^2$ is $-g^3/(36\pi^2)$.

For the corrected map $U^{-1}X=X$. The following three rows give the complete calculation. In the last column remove $g\langle f,[\mathfrak c_{10},\mathfrak c_{10}]\rangle/6$.

| Word | Coefficient in $24\pi^2s_1X/g^2$ | $U-1$ on the word |
|---|---:|---:|
| $\langle\mathfrak c_{01},\mathfrak c_{30}\rangle$ | $-2$ | $-3$ |
| $\langle\mathfrak c_{10},\mathfrak c_{21}\rangle$ | $2$ | $1$ |
| $\langle\mathfrak c_{11},\mathfrak c_{20}\rangle$ | $-3$ | $3$ |

Thus
$$
 Q_1^\nabla X=s_1 X+\frac{g^3}{144\pi^2}(6+2-9)
       \langle f,[\mathfrak c_{10},\mathfrak c_{10}]\rangle.
$$
The two odd orders add. The coefficient of $f^0\mathfrak c_{10}^1\mathfrak c_{10}^2$ is $-g^3/(72\pi^2)$. Both $[T_{\dot a},s_1]X$ are nonzero and both $[T_{\dot a},Q_1^\nabla]X$ vanish.

## 3. A two-loop test

Use $X=\langle \mathfrak c_{30}, f_{02}\rangle$. The middle operator $s_2$ kills $X$. To calculate $s_2U^{-1}X$, the rows below exhaust $U^{-1}X-X$. The last column selects the ordered monomial $\mathfrak c_{03}^1\mathfrak c_{40}^1$, with $1$ a fixed component label, from the action of $s_2$ on that row.

| Word | Coefficient in $10(U^{-1}X-X)/g$ | Coefficient in $69120\pi^4s_2/g^3$ |
|---|---:|---:|
| $\langle f,[f_{01},\mathfrak c_{20}]\rangle$ | $-16$ | $-1$ |
| $\langle f,[f_{10},\mathfrak c_{11}]\rangle$ | $-2$ | $-1$ |
| $\langle f,[f_{11},\mathfrak c_{10}]\rangle$ | $3$ | $1$ |
| $\langle f,[f_{20},\mathfrak c_{01}]\rangle$ | $-1$ | $1$ |
| $\langle f_{01},[f_{10},\mathfrak c_{10}]\rangle$ | $10$ | $0$ |

The final $U-1$ lowers the derivative order and so cannot change this seven-derivative coefficient:
$$
 [\mathfrak c_{03}^1\mathfrak c_{40}^1]Q_2^\nabla X
 =\frac{g^4}{10\cdot69120\pi^4}(16+2+3-1+0)
 =\frac{g^4}{34560\pi^4}.
$$
The final expansion has $18,111,42$ nonzero monomials with respectively $2,3,4$ outputs and gauge powers $4,5,6$. All $Q_n^\nabla X$ for $n\ge3$ vanish since $U^{-1}X$ has at most three letters. This is a coefficient of the charge on specified representatives. A differential on a later cohomology page additionally requires lower lifts.

## 4. A regulator check

Take $\bar W=0$ in the model with one doublet of each charge $+1,-1$. For the gauge-invariant Konishi operator $\mathcal K=\bar\phi_I\widetilde\psi_+{}^I$ one has $s_0\mathcal K=0$ and $U^{-1}\mathcal K=\mathcal K$. The two output ghost jets both have order one. They are free generators in [the two-slot calculation](SPLIT.md#1-which-derivative-modules-are-free), annihilated by $s_0$ on invariants. Thus $U$ fixes the output as well. In the orthonormal gauge frame of [the model](../stage69/compare.py#L76-L101), $\operatorname{tr}_{\mathcal R}(t_A t_B)$ is diagonal with entries $1,1,1,4$. The ordered coefficient is
$$
 Q_1^\nabla\mathcal K
 =\frac{i\sqrt2\,g^2}{32\pi^2}
 \operatorname{tr}_{\mathcal R}(t_A t_B)
 \mathfrak c_{10}^A\mathfrak c_{01}^B.
$$
At [the evaluation of Paper I](../papers/I_dr_arxiv/sec06_nogo.tex#L117-L132), $\mathfrak c_{10}^A=-2h^A\theta_{\dot+}$ and $\mathfrak c_{01}^A=-2h^A\theta_{\dot-}$ for a constant gauge direction $h$ and two odd parameters $\theta$. Hence
$$
 \mathrm{ev}_\theta Q_1^\nabla\mathcal K
 =\frac{i\sqrt2\,g^2}{8\pi^2}
   \operatorname{tr}_{\mathcal R}(t_h t_h)\theta_{\dot+}\theta_{\dot-}.
$$
The evanescent master defect at finite regulator is essential in [this calculation](../papers/I_dr_arxiv/sec06_nogo.tex#L160-L166). The two translation equations refer to the restored operator. [The maximal-slot formula](../papers/I_dr_arxiv/sec07_allloops.tex#L524-L534) projects to two tested letters. The three-letter correction in §2 and the two-slot term at two loops in §3 both lie outside that projection.

## 5. Reproduction

```sh
python3 -B stage76/evaluate.py 1 f,0,0 c,2,0
python3 -B stage76/evaluate.py 2 c,3,0 f,0,2 | diff -u stage76/two.json -
python3 -B stage76/check.py | diff -u stage76/check.log -
python3 -B stage76/check.py --full | diff -u stage76/full.log -
```

[evaluate.py](evaluate.py) reads a loop order and two letters in the form `species,p,q` contracted with the adjoint metric. Each output row pairs a list of `[species,component,p,q]` with its coefficient. [The 171-term table](two.json) retains the loop factor.

[check.py](check.py) tests the individual table entries, inverts the map and checks both rotation generators and both translations on invariant words. Its two computations of the 18 coefficients use [ordinary colour chains](../stage69/ordinary.py) and [ordered Hessians](../stage42/eft/charge.py), sharing the moment formula. [radial.py](radial.py) takes a fixed polynomial connection, independent test field and gaugino in the adjoint. It expands noncommuting directional derivatives at ten slopes through degree eight and tests the two curvature corrections separately. The longer test includes the oppositely charged doublets with the independent quartic potential and the entire 171-term two-loop output.

For a custom invariant polynomial use `Covariant` in [split.py](split.py) with an `Ordinary` instance and orthonormal compact gauge components. An input dictionary pairs sorted jet tuples with coefficients. Use `word` to include the Koszul sign on unsorted input, `add` to sum the invariant and `Q(n,x)` to evaluate the coefficient. Applying this function to an open component drops the constant gauge rotation and does not implement the invariant construction.
