# Tree level: $Q_0^\dagger=S_0$ on the scalar twist-two family

Family (engine W2, `engine_w2/src.nosync/w2s5_tw2.py`):
- $Z=zZ\cdot A$ with $zZ=e_8+ie_9$;
- $\psi=\mathrm{PSI}\cdot\lambda$, the $\lambda_+$ weight vector;
- $\partial=n\cdot\partial$, $n$ null;
- $V_N=\operatorname{tr}\partial^kZ\,\partial^{N-k}Z$, $W_N=\operatorname{tr}\partial^cZ\,\partial^{N-c}\psi$.

The supercharge is the weight vector $\xi_w\in\Sigma$, and $\eta_w\in\Sigma^*$ is the engine's special-supercharge direction.

## 1. Engine data ([`tree_probe.py`](tree_probe.py) → `tree_probe.json`)

$$
\eta_w=\overline{\xi_w}\ \ \text{(ratio }1\text{, residual }0)\ \Rightarrow\ \eta_w=-\xi_w^\dagger\quad(\text{definitions §4: }\xi^\dagger=-\bar\xi),
$$
$$
Q_0(\xi_w)\,\partial^aZ=q\,\partial^a\psi,\quad S_0(\eta_w)\,\partial^a\psi=(s+a\,s')\,\partial^aZ,\qquad q=2,\ \ s=s'=-16 .
$$

## 2. Free radial norms ([`tree_gram.py`](tree_gram.py))

Inputs:
- engine lines $A\otimes A=2$ and $\lambda\otimes\lambda=i\rho(k)$;
- $\Theta_I$: scalar weight $1$; spinor weight $\tfrac32$ with factor $-\rho(x)/|x|$.

Two realisation identities are checked numerically: $\overline{\rho_{\Sigma^*}(e_\mu)}=\rho_\Sigma(e_\mu)$, and the Clifford relation $\rho_\Sigma(e_\mu)\rho_{\Sigma^*}(e_\nu)+(\mu\nu)=2\delta_{\mu\nu}$. Then:
$$
\langle Z,Z\rangle=|zZ|^2\frac{2}{4\pi^2}=\frac1{\pi^2},\qquad
\langle\psi,\psi\rangle=\lim_{x\to0}\overline{\mathrm{PSI}}^T\,\overline{\rho(x)}\rho(x)\,\mathrm{PSI}\,\frac{1}{2\pi^2(x,x)}=\frac{|\mathrm{PSI}|^2}{2\pi^2}=\frac{8}{\pi^2},
$$
$$
\frac{\langle\psi,\psi\rangle}{\langle Z,Z\rangle}=8 .
$$
Descendants ($\mathfrak{sl}(2)$ lowest-weight modules, collinear spins $\tfrac12$ and $1$):
$$
\langle\partial^aZ,\partial^aZ\rangle=a!^2c^a\langle Z,Z\rangle,\qquad\langle\partial^a\psi,\partial^a\psi\rangle=a!\,(a+1)!\,c^a\langle\psi,\psi\rangle .
$$

## 3. The test

By definitions §5, $X=\xi_w$, $X^\dagger=-\eta_w$:
$$
-\langle Q_0a,b\rangle=\langle a,S_0b\rangle .
$$

Letters, $a=0,\dots,7$:
$$
-\bar q\,\langle\partial^a\psi,\partial^a\psi\rangle=(s+a s')\,\langle\partial^aZ,\partial^aZ\rangle\iff-2\cdot8\,(a+1)=-16\,(a+1)\quad\checkmark
$$

Two-letter single traces, $N=0,\dots,7$, with the planar Gram (sum over the cyclic contractions), $Q_0v_k=q(w_{N-k}+w_k)$ and $S_0w_c=(s+(N-c)s')\,v_{\min(c,N-c)}$:
$$
-\overline{Q}^{\,T}\,\mathrm{Gram}_W=\mathrm{Gram}_V\,S\qquad\checkmark\ (\text{all }N).
$$
Negative control: the opposite sign fails at $N=3$.

The ratio $8$ comes from the free action and the conjugation. The numbers $q$, $s$ come from the classical transformations $S^{(1)}$. That they agree is the tree-level statement $Q_0^\dagger=S_0$ on this family, including its normalisation.

## Boundary

- The descendant norms use the standard collinear $\mathfrak{sl}(2)$ spins. The $(a+1)$ in the engine's $S_0$ ($s'=s$) is the independent statement that matches them.
- The sign of $\langle\psi,\psi\rangle$ is taken from reflection positivity of the free theory. Only its modulus, $|\mathrm{PSI}|^2/2$, was computed from the lines.
- One supercharge pair $(\xi_w,\eta_w)$ and one family. Other weight vectors and families, and the fermion, gluon and mixed families, are not done.
