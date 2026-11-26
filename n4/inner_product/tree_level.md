# Tree level on the scalar twist-two family

Family (engine W2, `engine_w2/src.nosync/w2s5_tw2.py`):
- $Z=A_8+iA_9$;
- $\psi$ the component of $\lambda$ along the weight vector `PSI`;
- $\partial=n\cdot\partial$ with $n$ null;
- $V_N=\operatorname{tr}\partial^kZ\,\partial^{N-k}Z$ and $W_N=\operatorname{tr}\partial^cZ\,\partial^{N-c}\psi$.

The supercharge is the weight vector $\xi_w\in\Sigma$; $\eta_w\in\Sigma^*$ is the engine's special-supercharge direction on the family.

## Engine data ([`tree_probe.py`](tree_probe.py) → `tree_probe.json`)

$$
\eta_w=\overline{\xi_w}\quad\text{(exactly, ratio }1\text{, residual }0),
$$
$$
Q_0(\xi_w)\,\partial^aZ=2\,\partial^a\psi,\qquad S_0(\eta_w)\,\partial^a\psi=-16\,(a+1)\,\partial^aZ,\qquad(\xi_w,\eta_w)=16 .
$$

By [`../definitions.md`](../definitions.md) §4, $\xi^\dagger=-\overline\xi$, so $\eta_w=-\xi_w^\dagger$: the engine's pair is the conjugate pair that $Q^\dagger=S$ relates.

## Comparison with adjointness

The free radial norms of the letters are those of $\mathfrak{sl}(2)$ lowest-weight modules with collinear spins $j_Z=\tfrac12$ and $j_\psi=1$:
$$
\langle\partial^aZ,\partial^bZ\rangle=\delta_{ab}\,n_Z\,c^a\,a!\,(1)_a,\qquad
\langle\partial^a\psi,\partial^b\psi\rangle=\delta_{ab}\,n_\psi\,c^a\,a!\,(2)_a,
$$
where $c=n\cdot\bar n$ is common to both. $Y_0=X_0^{\rm adj}$ (definitions §5) on the letter pair $(\partial^aZ,\partial^a\psi)$ reads
$$
-16\,(a+1)\,n_Z\,a!^2=\kappa\cdot\bar2\cdot n_\psi\,a!\,(a+1)!,
$$
where $\kappa=\pm1$ is fixed by the conventions $\xi^\dagger=-\bar\xi$ and $X\leftrightarrow-\Lambda(X)$. This splits into two parts:
1. the dependence on $a$: both sides are proportional to $(a+1)\,a!^2$. This is what the engine gives ($s'=s$), and it is the tree-level content of $S=Q^\dagger$ on the family beyond normalisation;
2. the constant: $n_\psi/n_Z=-8\kappa$.

## Open

- $n_\psi/n_Z$ and $\kappa$ from the free propagators in the engine's conventions: lines $A\otimes A=2$, $\lambda\otimes\lambda=i\rho(k)$, the inversion $\Theta_I$ with spinor factor $-\rho(x)/|x|$, and the normalisation of the `PSI` polarisation. The prediction is $n_\psi/n_Z=8$ for $\kappa=-1$.
- The same on two-letter traces, where the tree Gram is the planar sum over cyclic contractions.
