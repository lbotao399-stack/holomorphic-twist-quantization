# Linear rigid degree: the one-vector ghost–antifield dressing

This continues the [two-leg calculation](bmhv-bb-linear-ghost-first-triangle.md)
with the same source, pinned action, shifted Feynman gauge,
and \(d=4-2\epsilon\). All three exterior momenta are barred
and are incoming: \(\theta_H(p),c_F(q),V^D(l)=v^D\).
Write \(\rho=p+q+l\), \(\sigma=p+q\), and
\(f^{(1)}_{++}(r)=i L_\mu(r)V^\mu(r)\), where \(L\) is linear
and antisymmetric under the Euclidean pairing:
\(L(u)\cdot w=-L(w)\cdot u\). Drop only the common factor \(t\)
from the amplitudes in this note.

The two ordinary terminals are \(B=+g C c\lambda\theta\)
and \(F=+g C(\partial c')Vc\), in exactly the ordered action
slots of the preceding calculation. The unique cycle with a
linear source and no additional exterior vector has a fermion,
ghost, and vector path. With one extra vector it may attach
to the ordinary gauge–gaugino current \(J\) on the fermion path,
to a Faddeev–Popov current \(P\) on the ghost path, or to a
three-vector vertex \(Y\) on the vector path. The other two
cycles have the exterior vector at the source: \(U\) uses
\(H^{(1)} f^{(2)}\) and \(H\) uses \(H^{\rm conn} f^{(1)}\).
Here \(H^{(1)}\) is the derivative evanescent variation of one
curvature and \(H^{\rm conn}\) its gauge connection term.
The hat-vector leg in \(H\) must be internal. This is the full
primitive cycle list at this coupling. A bulk Fierz terminal
has three internal fermion ends when there is no exterior
gaugino, so it cannot be on a primitive one-loop cycle.

## Routing, color and signed numerator

In the three box families take the source ends to be
\(\lambda_A(k)\) and \(V^A(\rho-k)\). The following table
lists propagator momenta up to orientation, and the residual
color contraction divided by \(C_{\rm adj} C_{HFD}/2\).
The last two families are triangles with source vector
momentum \(\sigma-k\). Each sign is a relative color sign;
it is **not** the full diagram sign.

| Family | Fermion | Ghost | Vector | Relative color |
|---|---|---|---|---:|
| \(J\) | \(k,k-l\) | \(k-p-l\) | \(k-\rho\) | \(+1\) |
| \(P\) | \(k\) | \(k-p,k-p-l\) | \(k-\rho\) | \(-1\) |
| \(Y\) | \(k\) | \(k-p\) | \(k-\rho,k-\sigma\) | \(+1\) |
| \(U\) | \(k\) | \(k-p\) | \(k-\sigma\) | \(-1\) |
| \(H\) | \(k\) | \(k-p\) | \(k-\sigma\) | \(-1\) |

For a direct color replay (all repeat indices summed) the five
products are respectively
\(C_{ADB}C_{HIB}C_{IAF}\),
\(C_{HIA}C_{IDB}C_{BAF}\),
\(C_{AID}C_{HBA}C_{BIF}\),
\(C_{ADI}C_{HBA}C_{BIF}\) and
\(C_{DIA}C_{HBA}C_{BIF}\). Each is a three-adjoint trace
after antisymmetrizing the incoming structure constants; the
commutator of two adjoint matrices gives \(C_{\rm adj}/2\).

Let \(C_\Gamma\) denote the raw color product in each row.
Use one source mark for the following numerators, before
including \(2/16\). With the vertices ordered along the
marked fermion path and then the ghost path, the fermion
contraction against the \(B\) slot crosses its ordinary
ghost once. Subsequent ordered ghost pairs give no further
minus. The ordinary two-gaugino current is linearized in the
exterior vector; the two Majorana slots on the path cancel
its factor \(1/2\). The two-fermion path in \(J\) selects one
hat slash. Its even spin word paired with the mark is
\(\chi_0\hat k^2 e_+[2 k\cdot v-\bar{\not v}\bar{\not l}]\),
before contraction with \(C_d^{-1}\Theta\);
\(\chi_0e_+ C_d^{-1}\Theta=-\theta\).
For the first-order Taylor coefficient the \(l\) term is
not needed because \(L(\rho-k)\cdot(p+l-k)=-L(\rho-k)\cdot q\)
already supplies one exterior momentum. The two source
derivatives give \(2i\); including two ordered propagators
with phase \(-i\), the Faddeev derivative \(i\), and the
canceling expansion/Wick signs gives \(+2\) before the spin
word. Thus the retained numerator is
\[
 -4g^3 C_J\,\theta c\,\hat k^2(k\cdot v)(L(k)\cdot q).
\]
For \(P\) the first antighost derivative supplies
\((p-k)\cdot v\). The second supplies \(p+l-k\) contracted
with \(L(\rho-k)\), again reducing to one explicit \(q\).
There is one propagator phase \(-i\), two ordered derivative
phases \(i\), the source phase \(2i\), the same paired
expansion/Wick signs, and spin factor \(-\theta\hat k^2\).
This gives the retained numerator
\[
 -2g^3 C_P\,\theta c\,\hat k^2(k\cdot v)(L(k)\cdot q).
\]
In \(U\), linearizing the nonlinear curvature yields
\(g C_{ADI}L(v)_\mu\). The two action expansion signs
cancel each other; the fermion Wick minus cancels the
spin-projection minus. The phases \(2,-i,i\) produce \(+2\), so
\[
 N_U=+2g^3 C_U\,\theta c\,\hat k^2 L(v)\cdot(p-k).
\]
In \(H\) the source variation is
\(-2ig C\hat V_m e_+\Gamma^m\lambda\); the exterior linear
curvature gives \(iL(l)\cdot v\). The internal hatted vector
from the mark carries an antighost derivative \(-\hat k_m\),
which supplies the relative minus compared with \(U\).
The result is
\[
 N_H=-2g^3 C_H\,\theta c\,\hat k^2 L(l)\cdot v.
\]

For \(Y\), the action tensor divided by \(igC_{AID}\) is
\(\delta_{\mu\eta}(a-l)_\nu+\delta_{\mu\nu}(b-a)_\eta+
\delta_{\nu\eta}(l-b)_\mu\), where \(a=k-\rho\) and \(b=\sigma-k\)
are incoming at the cubic vertex, and \(\eta\) is the exterior
vector index. The corresponding internal antighost derivative
is \(p-k\) on vector index \(\nu\); do not bar-project this fully
contracted derivative. The two ordered derivative phases \(i\)
come from \(Y,F\). Multiplying source and propagator phases
\(2i,-i\), the spin \(-\theta\hat k^2\), and the canceling
expansion/Wick signs gives \({+}2 g^3 C_Y\theta c\,\hat k^2 N\),
where the real tensor polynomial before the complex curvature
polarization is
\[
\begin{split}
 N={}&(L(\rho-k)\cdot v)(a-l)\cdot(p-k)\\
 &+(L(\rho-k)\cdot(p-k))(b-a)\cdot v\\
 &+(v\cdot(p-k))L(\rho-k)\cdot(l-b).
\end{split}
\]

## Integration and cancellation

The evanescent graph difference above first order in exterior
momenta is UV-finite, hence vanishes at generic off-shell
momenta in the physical limit. The first UV Taylor term may use
an auxiliary positive mass. Its two moments are
\[
 \int_k\frac{\hat k^2\,\bar k_\mu\bar k_\nu}{(k^2+\Delta)^4}
 \longrightarrow -\frac{\delta_{\mu\nu}}{12(4\pi)^2},\qquad
 \int_k\frac{\hat k^2 k^2}{(k^2+\Delta)^4}
 \longrightarrow -\frac{1}{2(4\pi)^2}.
\]
The second uses the full \(k^2\). The triangle radial moment is
the one in the two-leg note. In \(U\) the normalized simplex mean
of \(p-k\) is \((p-q)/3\). For \(Y\), the normalized mean of the
shift of \(k\) is \(Q=(3p+2q+l)/4\). After shifting write
\(\alpha=\rho-Q\), \(\beta=p-Q\), and \(\gamma=\sigma-Q\).
The angular projection of the first-order jet of \(N\) is
\[
 \frac{L(6\alpha+3\beta+2l-\gamma)\cdot v}{12(4\pi)^2}
 =\frac{L(2p+q+6l)\cdot v}{12(4\pi)^2}.
\]
The [exact replay](replay-bmhv-bb-linear-ghost-g3.mjs) extracts
this jet directly from the three-vector tensor by polynomial
interpolation; it does not reuse this simplified expression.

In the common units
\[
       g^3 C_{\rm adj} C_{HFD}\,\theta_H(p)c_F(q)\big/(96(4\pi)^2),
\]
the five signed amplitudes are:
| Family | \(\mathcal A\) in common units |
|---|---|
| \(J\) | \(-2L(q)\cdot v\) |
| \(P\) | \(+L(q)\cdot v\) |
| \(Y\) | \(L(2p+q+6l)\cdot v\) |
| \(U\) | \(-2L(p-q)\cdot v\) |
| \(H\) | \(-6L(l)\cdot v\) |
| Sum | \(2L(q)\cdot v\) |

The entire \(p\)- and \(l\)-dependent coefficients cancel off
shell. No integration by parts at zero transfer or
covariantization ansatz was used. This closes \(g^3t\) for this
primitive exterior row, but not the two-vector \(g^4t\) row
or any finite source transport.
