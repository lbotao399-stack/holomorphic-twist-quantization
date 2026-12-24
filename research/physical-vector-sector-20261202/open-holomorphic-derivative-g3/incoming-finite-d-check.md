# Finite-epsilon incoming subtraction test on the Cartan polarization

This is a conditional tree-level result about an incoming counterterm, not
a calculation of the whole gauge-fixed source Ward identity. Work in the
shifted BV action of the pinned article. Keep a single chiral supersymmetry
ghost, zero translation ghost, and local elementary antifields only.

Use a Cartan generator \(H\). Take \(V_M=v_M h(p\cdot x)H\) with an arbitrary
profile, constant \(\bar\lambda_{\dot1}\) in the same Cartan, and all other
physical components, ordinary ghosts and antifields zero. Both \(p\) and \(v\)
are barred, \(p^2=p\cdot v=0\), and \(S^{MN}(p_Mv_N-v_Mp_N)\xi=0\) by the
exact spinor replay. These conditions imply the \(d\)-dimensional vector
Euler derivative vanishes: the only derivative terms are proportional to
\((p^2v_M-p_M p\cdot v)h''\), or to the derivative of the gauge-fixing
divergence \(p\cdot v\,h'\). All commutators, including the gaugino current,
are zero because both fields lie in the same Cartan. The gaugino and
auxiliary Euler derivatives vanish by constancy and by \(D=0\). The
gauge-fixing shift adds the divergence of the rigid mixing current to
the antighost Euler derivative; this is identically zero on the constant
gaugino. The remaining ordinary ghost Euler derivatives vanish when the
ghosts and antifields are set to zero. The same statements hold for
all derivatives of these Euler derivatives.

The chiral gluino and auxiliary variations vanish. The barred vector
variation is a constant Cartan gradient. The hatted vector variation
contains one \(\Gamma^m\) between the common hatted reference spinors.
Since \((\widehat C\Gamma^m)^\top=-\widehat C\Gamma^m\), the bilinear with
the same commuting reference spinor on both sides is identically zero.
The analogous hatted bilinear in the gauge- and translation-ghost
variations vanishes for the same reason; their barred bilinear vanishes
by chirality. Thus the action of the full \(d\)-dimensional differential
on the elementary jets at this background is exactly the gauge
variation with a linear Cartan parameter chosen to vanish at the
insertion. In particular it is tangent to the physical external
subspace on this background; setting hatted jets to zero without
checking their variations would not have been sufficient.

It follows that the projected tree bracket with an incoming local
map obeying the \(d\)-dimensional gauge spurion identity is zero at
finite \(\epsilon\): such a local tensor transforms only by the value
of the gauge parameter at the insertion. Antifield completion is
allowed for ordinary local elementary antifields, since their
variations and all their jets vanish here. This is an exact zero
before multiplying by its pole coefficient, so there is no
\(\epsilon/\epsilon\) contribution from this bracket.

This does not show that an isolated 1PI field-only counterterm in
Feynman gauge is such a map. That requires a separate source Ward
check including any source partners. It does not apply to terms
depending on independent source antifields, or determine the outgoing
counterterm or the complete open-color differential.
