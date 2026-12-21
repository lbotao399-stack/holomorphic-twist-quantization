# Gauge homotopy before and after renormalizing an operator

[Physical dressing and split projection](../stage81/README.md) · [One-loop matrix formulas](../stage82/README.md) · [All-jet matter calculation](../stage83/README.md)

| Comparison | Homotopy |
|---|---|
| Change the gauge of a local insertion, then evolve to $L$, or transport the effective insertion itself | [Upper heat boundary, marked action and marked insertion](SCALE.md#2-the-chain-homotopy-on-every-input) |
| Several prescribed sources, including products on coincident supports | [Entire nonlinear family](SCALE.md#3-collision-coefficients) |
| The two original intervals and a direct polynomial path | [A square-zero gauge on the square](GAUGES.md#1-a-single-path-through-the-interior), [its two-form and endpoint transport](GAUGES.md#3-the-homotopy-between-paths) |
| Constant gauge rotations and the physical gauge resolution | [Rotation insertion on the heat family](SHIFT.md), [passage through the acyclic tail](SHIFT.md#2-endpoints-and-homotopy) |

For a physical input $\mathcal O$ let $\Xi_L$ be [the external shear](../stage81/DRESS.md), $T$ local gauge transport, $T_L$ effective gauge transport, $p$ the local split projection, and $p_L^W$ the normalized effective projection. Write $\mathcal O_{\rm phys}[L]$ for its effective physical insertion and use the minimal dressing. The projection before applying the shear is normalized with the physical action including the supersymmetry Hamiltonian. With $H_L$ the concatenation of [SCALE (2)](SCALE.md#2-the-chain-homotopy-on-every-input), the full comparison to retained effective insertions is
$$
 (p T\mathcal O)[L]-p_L^W T_L\Xi_L\mathcal O_{\rm phys}[L]
 =s_{H,L}p_L^W H_L\mathcal O+p_L^W H_L s_{\rm phys}\mathcal O .
$$
The first term uses the induced retained action, including its finite shifts. $s_{H,L}$ is the corresponding effective operator differential. This equality follows by composing the strictly commuting endpoint identities with the gauge homotopy. In other finite prescriptions use the corresponding changes on all sources at the endpoints.

Run `python3 -B research.py check 84`. [gauge.py](gauge.py) and [square.py](square.py) test the full physical matrices over the polynomial ring in momentum and the two path parameters. [transport.py](transport.py) compares the two orders for scalar polynomials and differentiated insertions, and checks the integrated curvature sign in a four-slot complex with nonzero endpoint difference. [Output](check.log).
