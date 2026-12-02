#### (phib, psihat) in Q_std
lines: c(p1) c(p2): sqrt(2)*I t['o1', 'k', 'x'] t['o2', 'y', 'k'] (d c)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) |
|---|---|---|---|
| 1 | phib-phibd / phib-phi / psib-psi+ | BV_cphibphibd, Yuk_psiblbphi | 1/3 |
| 2 | phib-phi / phid-phi / psib-psi+ | BV_cphiphid, Yuk_psiblbphi | L + 1/6 |
| 2 | phib-phi / psib-psibd / psib-psi+ | Yuk_psiblbphi, BV_cpsibpsibd | 1/6 - L |
| 3 | phib-phi / psib-psi+ / psi+d-psi+ | Yuk_psiblbphi, BV_cpsipsid | 1/3 |
| | | **sum** | 1 |

#### (phib, psihat) in Q_split
lines: c(p1) c(p2): sqrt(2)*I t['o1', 'k', 'x'] t['o2', 'y', 'k'] (d c)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) |
|---|---|---|---|
| 1 | phib-phibd / phib-psibd / psib-Fbd | BV_cphibphibd, BV_cpsibpsibd | 2/9 |
| 1 | phib-phibd / phib-psibd / psib-psi+ | BV_cphibphibd, BV_cpsibpsibd | 1/9 |
| 2 | phib-psibd / psib-psibd / psib-Fbd | BV_cpsibpsibd, BV_cpsibpsibd | 2/9 |
| 2 | phib-psibd / psib-psibd / psib-psi+ | BV_cpsibpsibd, BV_cpsibpsibd | 1/9 |
| 3 | phib-psibd / psib-Fbd / Fb-Fbd | BV_cpsibpsibd, BV_cFbFbd | 2/9 |
| 3 | phib-psibd / psib-psi+ / psi+d-psi+ | BV_cpsibpsibd, BV_cpsipsid | 1/9 |
| | | **sum** | 1 |

#### (c, fhat) in Q_std
lines: c(p1) c(p2): -4 C['x', 'k', 'o1'] C['k', 'y', 'o2'] (d c)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) |
|---|---|---|---|
| 1 | c-cd / c-Dd / V-V | BV_cccd, BV_VlbDd | 1/6 |
| 1 | c-cd / c-Vd / V-V | BV_cccd, BV_VcVd | 1/6 |
| 2 | c-Dd / D-Dd / V-V | BV_cDDd, BV_VlbDd | L/2 + 1/12 |
| 2 | c-Dd / V-Vd / V-V | BV_VlbDd, BV_VcVd | 1/12 - L/2 |
| 2 | c-Vd / V-Vd / V-V | BV_VcVd, BV_VcVd | 1/6 |
| 3 | c-Dd / D-V / Vd-V | BV_cDDd, BV_VcVd | L/2 + 1/12 |
| 3 | c-Dd / D-V / lam--lam-d | BV_cDDd, lbVlam | -L/2 - 1/12 |
| 3 | c-Dd / V-V / Vd-V | BV_VlbDd, BV_VcVd | L + 1/6 |
| 3 | c-Dd / V-V / lam--lam-d | BV_VlbDd, lbVlam | -L |
| 3 | c-Vd / V-V / Vd-V | BV_VcVd, BV_VcVd | L/2 + 1/12 |
| 3 | c-Vd / V-V / lam--lam-d | BV_VcVd, lbVlam | 1/12 - L/2 |
| | | **sum** | 1 |

#### (c, fhat) in Q_split
lines: c(p1) c(p2): -4 C['x', 'k', 'o1'] C['k', 'y', 'o2'] (d c)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) |
|---|---|---|---|
| 1 | c-cd / c-Vd / V-lam-d | BV_cccd, BV_VcVd | 1/3 |
| 2 | c-Vd / V-Vd / V-lam-d | BV_VcVd, BV_VcVd | 1/3 |
| 3 | c-Vd / V-lam-d / lam--lam-d | BV_VcVd, BV_clamlamd | 1/3 |
| | | **sum** | 1 |

#### (phib, fhat) in Q_std
lines: c(p1) phib(p2): -4 t['o1', 'k', 'x'] t['y', 'o2', 'k'] (d c)|x1 (d phib)|x2; phib(p1) c(p2): 4*I t['k', 'o1', 'x'] C['k', 'y', 'o2'] (d phib)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) |
|---|---|---|---|---|
| 1 | phib-phibd / c-Dd / V-V | BV_cphibphibd, BV_VlbDd | 0 | 1/6 |
| 1 | phib-phibd / c-Vd / V-V | BV_cphibphibd, BV_VcVd | 0 | 1/6 |
| 1 | phib-phibd / phib-phi / V-V | BV_cphibphibd, phibVphi | 1/3 | 0 |
| 2 | phib-phi / D-Dd / V-V | Dphibphi, BV_VlbDd | 0 | L/2 + 1/12 |
| 2 | phib-phi / V-Vd / V-V | phibVphi, BV_VcVd | 0 | 1/4 - L/2 |
| 2 | phib-phi / phid-phi / V-V | BV_cphiphid, phibVphi | L + 1/6 | 0 |
| 2 | phib-phi / psib-psibd / V-V | Yuk_psiblbphi, BV_Vphibpsibd | 1/6 - L | 0 |
| 3 | phib-phi / D-V / Vd-V | Dphibphi, BV_VcVd | 0 | L/2 + 1/12 |
| 3 | phib-phi / D-V / lam--lam-d | Dphibphi, lbVlam | 0 | -L/2 - 1/12 |
| 3 | phib-phi / V-V / Vd-V | phibVphi, BV_VcVd | 0 | 3*L/2 + 1/4 |
| 3 | phib-phi / V-V / lam--lam-d | phibVphi, lbVlam | 0 | 1/12 - 3*L/2 |
| 3 | phib-phi / psib-psi+ / lam--lam-d | Yuk_psiblbphi, Yuk_phiblampsi | 1/3 | 0 |
| | | **sum** | 1 | 1 |

#### (phib, fhat) in Q_split
lines: c(p1) phib(p2): -4 t['o1', 'k', 'x'] t['y', 'o2', 'k'] (d c)|x1 (d phib)|x2; phib(p1) c(p2): 4*I t['k', 'o1', 'x'] C['k', 'y', 'o2'] (d phib)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) |
|---|---|---|---|---|
| 1 | phib-phibd / c-Vd / V-lam-d | BV_cphibphibd, BV_VcVd | 0 | 1/3 |
| 1 | phib-phibd / phib-psibd / V-lam-d | BV_cphibphibd, BV_Vphibpsibd | 1/3 | 0 |
| 2 | phib-psibd / V-Vd / V-lam-d | BV_Vphibpsibd, BV_VcVd | 0 | 1/3 |
| 2 | phib-psibd / psib-psibd / V-lam-d | BV_cpsibpsibd, BV_Vphibpsibd | 1/3 | 0 |
| 3 | phib-psibd / V-lam-d / lam--lam-d | BV_Vphibpsibd, BV_clamlamd | 0 | 1/3 |
| 3 | phib-psibd / psib-Fbd / lam--lam-d | BV_cpsibpsibd, BV_lamphibFbd | 2/9 | 0 |
| 3 | phib-psibd / psib-psi+ / lam--lam-d | BV_cpsibpsibd, Yuk_phiblampsi | 1/9 | 0 |
| | | **sum** | 1 | 1 |

#### (psihat, fhat) in Q_std
lines: c(p1) psihat(p2): -4 t['o1', 'x', 'k'] t['y', 'k', 'o2'] (d c)|x1 (d psihat)|x2; psihat(p1) c(p2): 4*I t['k', 'x', 'o1'] C['k', 'y', 'o2'] (d psihat)|x1 (d c)|x2; phib(p1) phib(p2): 4*sqrt(2) Wb['x', 'o1', 'k'] t['y', 'o2', 'k'] (d phib)|x1 (d phib)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) | w(line 3) |
|---|---|---|---|---|---|
| 1 | Fbd-Fb / c-Dd / V-V | BV_cFbFbd, BV_VlbDd | 0 | 1/9 | 0 |
| 1 | Fbd-Fb / c-Vd / V-V | BV_cFbFbd, BV_VcVd | 0 | 1/9 | 0 |
| 1 | Fbd-Fb / phib-phi / V-V | Wb_Fbphibphib, phibVphi | 0 | 0 | 1/3 |
| 1 | psi+-psi+d / c-Dd / V-V | BV_cpsipsid, BV_VlbDd | 0 | 1/18 | 0 |
| 1 | psi+-psi+d / c-Vd / V-V | BV_cpsipsid, BV_VcVd | 0 | 1/18 | 0 |
| 1 | psi+-psi+d / psi+-psib / V-V | BV_cpsipsid, BV_VpsibFbd | 2/9 | 0 | 0 |
| 1 | psi+-psi+d / psi+-psib / V-V | BV_cpsipsid, psibVpsi | 1/9 | 0 | 0 |
| 2 | psi+-psib / V-Vd / V-V | BV_VpsibFbd, BV_VcVd | 0 | 2/9 | 0 |
| 2 | psi+-psib / V-Vd / V-V | psibVpsi, BV_VcVd | 0 | 1/9 | 0 |
| 2 | psi+-psib / psib-psibd / V-V | Wb_phibpsibpsib, BV_Vphibpsibd | 0 | 0 | 1/3 |
| 2 | psi+-psib / psibd-psib / V-V | BV_cpsibpsibd, BV_VpsibFbd | 2/9 | 0 | 0 |
| 2 | psi+-psib / psibd-psib / V-V | BV_cpsibpsibd, psibVpsi | 1/9 | 0 | 0 |
| 3 | psi+-psib / V-V / Vd-V | BV_VpsibFbd, BV_VcVd | 0 | 2*L/3 + 1/9 | 0 |
| 3 | psi+-psib / V-V / Vd-V | psibVpsi, BV_VcVd | 0 | L/3 + 1/18 | 0 |
| 3 | psi+-psib / V-V / lam--lam-d | BV_VpsibFbd, lbVlam | 0 | 1/9 - 2*L/3 | 0 |
| 3 | psi+-psib / V-V / lam--lam-d | psibVpsi, lbVlam | 0 | 1/18 - L/3 | 0 |
| 3 | psi+-psib / phi-phib / lam--lam-d | Yuk_psiblbphi, BV_lamphibFbd | 2/9 | 0 | 0 |
| 3 | psi+-psib / phi-phib / lam--lam-d | Yuk_psiblbphi, Yuk_phiblampsi | 1/9 | 0 | 0 |
| 3 | psi+-psib / psib-psi+ / lam--lam-d | Wb_phibpsibpsib, Yuk_phiblampsi | 0 | 0 | 1/3 |
| | | **sum** | 1 | 1 | 1 |

#### (psihat, fhat) in Q_split
lines: c(p1) psihat(p2): -4 t['o1', 'x', 'k'] t['y', 'k', 'o2'] (d c)|x1 (d psihat)|x2; psihat(p1) c(p2): 4*I t['k', 'x', 'o1'] C['k', 'y', 'o2'] (d psihat)|x1 (d c)|x2; phib(p1) phib(p2): 4*sqrt(2) Wb['x', 'o1', 'k'] t['y', 'o2', 'k'] (d phib)|x1 (d phib)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) | w(line 3) |
|---|---|---|---|---|---|
| 1 | Fbd-Fb / Fbd-psib / V-lam-d | BV_cFbFbd, BV_VpsibFbd | 4/27 | 0 | 0 |
| 1 | Fbd-Fb / Fbd-psib / V-lam-d | BV_cFbFbd, psibVpsi | 2/27 | 0 | 0 |
| 1 | Fbd-Fb / c-Vd / V-lam-d | BV_cFbFbd, BV_VcVd | 0 | 2/9 | 0 |
| 1 | Fbd-Fb / phib-psibd / V-lam-d | Wb_Fbphibphib, BV_Vphibpsibd | 0 | 0 | 1/3 |
| 1 | psi+-psi+d / c-Vd / V-lam-d | BV_cpsipsid, BV_VcVd | 0 | 1/9 | 0 |
| 1 | psi+-psi+d / psi+-psib / V-lam-d | BV_cpsipsid, BV_VpsibFbd | 2/27 | 0 | 0 |
| 1 | psi+-psi+d / psi+-psib / V-lam-d | BV_cpsipsid, psibVpsi | 1/27 | 0 | 0 |
| 2 | Fbd-psib / V-Vd / V-lam-d | BV_VpsibFbd, BV_VcVd | 0 | 4/27 | 0 |
| 2 | Fbd-psib / V-Vd / V-lam-d | psibVpsi, BV_VcVd | 0 | 2/27 | 0 |
| 2 | Fbd-psib / psib-psibd / V-lam-d | Wb_phibpsibpsib, BV_Vphibpsibd | 0 | 0 | 2/9 |
| 2 | Fbd-psib / psibd-psib / V-lam-d | BV_cpsibpsibd, BV_VpsibFbd | 4/27 | 0 | 0 |
| 2 | Fbd-psib / psibd-psib / V-lam-d | BV_cpsibpsibd, psibVpsi | 2/27 | 0 | 0 |
| 2 | psi+-psib / V-Vd / V-lam-d | BV_VpsibFbd, BV_VcVd | 0 | 2/27 | 0 |
| 2 | psi+-psib / V-Vd / V-lam-d | psibVpsi, BV_VcVd | 0 | 1/27 | 0 |
| 2 | psi+-psib / psib-psibd / V-lam-d | Wb_phibpsibpsib, BV_Vphibpsibd | 0 | 0 | 1/9 |
| 2 | psi+-psib / psibd-psib / V-lam-d | BV_cpsibpsibd, BV_VpsibFbd | 2/27 | 0 | 0 |
| 2 | psi+-psib / psibd-psib / V-lam-d | BV_cpsibpsibd, psibVpsi | 1/27 | 0 | 0 |
| 3 | Fbd-psib / V-lam-d / lam--lam-d | BV_VpsibFbd, BV_clamlamd | 0 | 4/27 | 0 |
| 3 | Fbd-psib / V-lam-d / lam--lam-d | psibVpsi, BV_clamlamd | 0 | 2/27 | 0 |
| 3 | Fbd-psib / psib-Fbd / lam--lam-d | Wb_phibpsibpsib, BV_lamphibFbd | 0 | 0 | 4/27 |
| 3 | Fbd-psib / psib-psi+ / lam--lam-d | Wb_phibpsibpsib, Yuk_phiblampsi | 0 | 0 | 2/27 |
| 3 | Fbd-psib / psibd-phib / lam--lam-d | BV_cpsibpsibd, BV_lamphibFbd | 4/27 | 0 | 0 |
| 3 | Fbd-psib / psibd-phib / lam--lam-d | BV_cpsibpsibd, Yuk_phiblampsi | 2/27 | 0 | 0 |
| 3 | psi+-psib / V-lam-d / lam--lam-d | BV_VpsibFbd, BV_clamlamd | 0 | 2/27 | 0 |
| 3 | psi+-psib / V-lam-d / lam--lam-d | psibVpsi, BV_clamlamd | 0 | 1/27 | 0 |
| 3 | psi+-psib / psib-Fbd / lam--lam-d | Wb_phibpsibpsib, BV_lamphibFbd | 0 | 0 | 2/27 |
| 3 | psi+-psib / psib-psi+ / lam--lam-d | Wb_phibpsibpsib, Yuk_phiblampsi | 0 | 0 | 1/27 |
| 3 | psi+-psib / psibd-phib / lam--lam-d | BV_cpsibpsibd, BV_lamphibFbd | 2/27 | 0 | 0 |
| 3 | psi+-psib / psibd-phib / lam--lam-d | BV_cpsibpsibd, Yuk_phiblampsi | 1/27 | 0 | 0 |
| | | **sum** | 1 | 1 | 1 |

#### (psihat, psihat) in Q_std
lines: c(p1) phib(p2): -2*I t['o1', 'x', 'k'] Wb['k', 'y', 'o2'] (d c)|x1 (d phib)|x2; phib(p1) c(p2): -2*I Wb['x', 'o1', 'k'] t['o2', 'y', 'k'] (d phib)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) |
|---|---|---|---|---|
| 1 | Fbd-Fb / phib-phi / psib-psi+ | Wb_Fbphibphib, Yuk_psiblbphi | 0 | 1/3 |
| 1 | psi+-psi+d / psi+-psib / psib-psi+ | BV_cpsipsid, Wb_phibpsibpsib | 1/3 | 0 |
| 2 | psi+-psib / psib-psibd / psib-psi+ | Wb_phibpsibpsib, BV_cpsibpsibd | 0 | 1/3 |
| 2 | psi+-psib / psibd-psib / psib-psi+ | BV_cpsibpsibd, Wb_phibpsibpsib | 1/3 | 0 |
| 3 | psi+-psib / phi-phib / Fb-Fbd | Yuk_psiblbphi, Wb_Fbphibphib | 1/3 | 0 |
| 3 | psi+-psib / psib-psi+ / psi+d-psi+ | Wb_phibpsibpsib, BV_cpsipsid | 0 | 1/3 |
| | | **sum** | 1 | 1 |

#### (psihat, psihat) in Q_split
lines: c(p1) phib(p2): -2*I t['o1', 'x', 'k'] Wb['k', 'y', 'o2'] (d c)|x1 (d phib)|x2; phib(p1) c(p2): -2*I Wb['x', 'o1', 'k'] t['o2', 'y', 'k'] (d phib)|x1 (d c)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) |
|---|---|---|---|---|
| 1 | Fbd-Fb / Fbd-psib / psib-Fbd | BV_cFbFbd, Wb_phibpsibpsib | 4/27 | 0 |
| 1 | Fbd-Fb / Fbd-psib / psib-psi+ | BV_cFbFbd, Wb_phibpsibpsib | 2/27 | 0 |
| 1 | Fbd-Fb / phib-psibd / psib-Fbd | Wb_Fbphibphib, BV_cpsibpsibd | 0 | 2/9 |
| 1 | Fbd-Fb / phib-psibd / psib-psi+ | Wb_Fbphibphib, BV_cpsibpsibd | 0 | 1/9 |
| 1 | psi+-psi+d / psi+-psib / psib-Fbd | BV_cpsipsid, Wb_phibpsibpsib | 2/27 | 0 |
| 1 | psi+-psi+d / psi+-psib / psib-psi+ | BV_cpsipsid, Wb_phibpsibpsib | 1/27 | 0 |
| 2 | Fbd-psib / psib-psibd / psib-Fbd | Wb_phibpsibpsib, BV_cpsibpsibd | 0 | 4/27 |
| 2 | Fbd-psib / psib-psibd / psib-psi+ | Wb_phibpsibpsib, BV_cpsibpsibd | 0 | 2/27 |
| 2 | Fbd-psib / psibd-psib / psib-Fbd | BV_cpsibpsibd, Wb_phibpsibpsib | 4/27 | 0 |
| 2 | Fbd-psib / psibd-psib / psib-psi+ | BV_cpsibpsibd, Wb_phibpsibpsib | 2/27 | 0 |
| 2 | psi+-psib / psib-psibd / psib-Fbd | Wb_phibpsibpsib, BV_cpsibpsibd | 0 | 2/27 |
| 2 | psi+-psib / psib-psibd / psib-psi+ | Wb_phibpsibpsib, BV_cpsibpsibd | 0 | 1/27 |
| 2 | psi+-psib / psibd-psib / psib-Fbd | BV_cpsibpsibd, Wb_phibpsibpsib | 2/27 | 0 |
| 2 | psi+-psib / psibd-psib / psib-psi+ | BV_cpsibpsibd, Wb_phibpsibpsib | 1/27 | 0 |
| 3 | Fbd-psib / psib-Fbd / Fb-Fbd | Wb_phibpsibpsib, BV_cFbFbd | 0 | 4/27 |
| 3 | Fbd-psib / psib-psi+ / psi+d-psi+ | Wb_phibpsibpsib, BV_cpsipsid | 0 | 2/27 |
| 3 | Fbd-psib / psibd-phib / Fb-Fbd | BV_cpsibpsibd, Wb_Fbphibphib | 2/9 | 0 |
| 3 | psi+-psib / psib-Fbd / Fb-Fbd | Wb_phibpsibpsib, BV_cFbFbd | 0 | 2/27 |
| 3 | psi+-psib / psib-psi+ / psi+d-psi+ | Wb_phibpsibpsib, BV_cpsipsid | 0 | 1/27 |
| 3 | psi+-psib / psibd-phib / Fb-Fbd | BV_cpsibpsibd, Wb_Fbphibphib | 1/9 | 0 |
| | | **sum** | 1 | 1 |

#### (fhat, fhat) in Q_std
lines: fhat(p1) c(p2): 4 C['o1', 'x', 'k'] C['k', 'y', 'o2'] (d fhat)|x1 (d c)|x2; c(p1) fhat(p2): -4 C['k', 'x', 'o1'] C['o2', 'y', 'k'] (d c)|x1 (d fhat)|x2; psihat(p1) phib(p2): -8*sqrt(2)*I t['x', 'k', 'o1'] t['y', 'o2', 'k'] (d psihat)|x1 (d phib)|x2; phib(p1) psihat(p2): 8*sqrt(2)*I t['x', 'o1', 'k'] t['y', 'k', 'o2'] (d phib)|x1 (d psihat)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) | w(line 3) | w(line 4) |
|---|---|---|---|---|---|---|
| 1 | V-Vd / V-V / V-V | BV_VcVd, BV_VVlamd | 0 | L + 1/6 | 0 | 0 |
| 1 | lam-d-lam- / V-V / V-V | lbVlam, BV_VVlamd | 0 | 1/6 - L | 0 | 0 |
| 1 | lam-d-lam- / c-Dd / V-V | BV_clamlamd, BV_VlbDd | 1/6 | 0 | 0 | 0 |
| 1 | lam-d-lam- / c-Vd / V-V | BV_clamlamd, BV_VcVd | 1/6 | 0 | 0 | 0 |
| 1 | lam-d-lam- / phib-phi / V-V | BV_lamphibFbd, phibVphi | 0 | 0 | 2/9 | 0 |
| 1 | lam-d-lam- / phib-phi / V-V | Yuk_phiblampsi, phibVphi | 0 | 0 | 1/9 | 0 |
| 1 | lam-d-lam- / psi+-psib / V-V | Yuk_phiblampsi, BV_VpsibFbd | 0 | 0 | 0 | 2/9 |
| 1 | lam-d-lam- / psi+-psib / V-V | Yuk_phiblampsi, psibVpsi | 0 | 0 | 0 | 1/9 |
| 2 | V-V / V-Vd / V-V | BV_VVlamd, BV_VcVd | 1/3 | 0 | 0 | 0 |
| 2 | V-V / Vd-V / V-V | BV_VcVd, BV_VVlamd | 0 | 1/3 | 0 | 0 |
| 2 | V-V / psib-psibd / V-V | BV_VpsibFbd, BV_Vphibpsibd | 0 | 0 | 2/9 | 0 |
| 2 | V-V / psib-psibd / V-V | psibVpsi, BV_Vphibpsibd | 0 | 0 | 1/9 | 0 |
| 2 | V-V / psibd-psib / V-V | BV_Vphibpsibd, BV_VpsibFbd | 0 | 0 | 0 | 2/9 |
| 2 | V-V / psibd-psib / V-V | BV_Vphibpsibd, psibVpsi | 0 | 0 | 0 | 1/9 |
| 3 | V-V / Dd-c / lam--lam-d | BV_VlbDd, BV_clamlamd | 0 | 1/6 | 0 | 0 |
| 3 | V-V / V-V / Vd-V | BV_VVlamd, BV_VcVd | L + 1/6 | 0 | 0 | 0 |
| 3 | V-V / V-V / lam--lam-d | BV_VVlamd, lbVlam | 1/6 - L | 0 | 0 | 0 |
| 3 | V-V / Vd-c / lam--lam-d | BV_VcVd, BV_clamlamd | 0 | 1/6 | 0 | 0 |
| 3 | V-V / phi-phib / lam--lam-d | phibVphi, BV_lamphibFbd | 0 | 0 | 0 | 2/9 |
| 3 | V-V / phi-phib / lam--lam-d | phibVphi, Yuk_phiblampsi | 0 | 0 | 0 | 1/9 |
| 3 | V-V / psib-psi+ / lam--lam-d | BV_VpsibFbd, Yuk_phiblampsi | 0 | 0 | 2/9 | 0 |
| 3 | V-V / psib-psi+ / lam--lam-d | psibVpsi, Yuk_phiblampsi | 0 | 0 | 1/9 | 0 |
| | | **sum** | 1 | 1 | 1 | 1 |

#### (fhat, fhat) in Q_split
lines: fhat(p1) c(p2): 4 C['o1', 'x', 'k'] C['k', 'y', 'o2'] (d fhat)|x1 (d c)|x2; c(p1) fhat(p2): -4 C['k', 'x', 'o1'] C['o2', 'y', 'k'] (d c)|x1 (d fhat)|x2; psihat(p1) phib(p2): -8*sqrt(2)*I t['x', 'k', 'o1'] t['y', 'o2', 'k'] (d psihat)|x1 (d phib)|x2; phib(p1) psihat(p2): 8*sqrt(2)*I t['x', 'o1', 'k'] t['y', 'k', 'o2'] (d phib)|x1 (d psihat)|x2

| cut | lines O-I1 / I1-I2 / I2-O | vertices | w(line 1) | w(line 2) | w(line 3) | w(line 4) |
|---|---|---|---|---|---|---|
| 1 | lam-d-lam- / Fbd-psib / V-lam-d | BV_lamphibFbd, BV_VpsibFbd | 0 | 0 | 0 | 4/27 |
| 1 | lam-d-lam- / Fbd-psib / V-lam-d | BV_lamphibFbd, psibVpsi | 0 | 0 | 0 | 2/27 |
| 1 | lam-d-lam- / c-Vd / V-lam-d | BV_clamlamd, BV_VcVd | 1/3 | 0 | 0 | 0 |
| 1 | lam-d-lam- / lam-d-V / V-lam-d | BV_clamlamd, BV_VVlamd | 0 | 1/3 | 0 | 0 |
| 1 | lam-d-lam- / phib-psibd / V-lam-d | BV_lamphibFbd, BV_Vphibpsibd | 0 | 0 | 2/9 | 0 |
| 1 | lam-d-lam- / phib-psibd / V-lam-d | Yuk_phiblampsi, BV_Vphibpsibd | 0 | 0 | 1/9 | 0 |
| 1 | lam-d-lam- / psi+-psib / V-lam-d | Yuk_phiblampsi, BV_VpsibFbd | 0 | 0 | 0 | 2/27 |
| 1 | lam-d-lam- / psi+-psib / V-lam-d | Yuk_phiblampsi, psibVpsi | 0 | 0 | 0 | 1/27 |
| 2 | lam-d-V / V-Vd / V-lam-d | BV_VVlamd, BV_VcVd | 1/3 | 0 | 0 | 0 |
| 2 | lam-d-V / Vd-V / V-lam-d | BV_VcVd, BV_VVlamd | 0 | 1/3 | 0 | 0 |
| 2 | lam-d-V / psib-psibd / V-lam-d | BV_VpsibFbd, BV_Vphibpsibd | 0 | 0 | 2/9 | 0 |
| 2 | lam-d-V / psib-psibd / V-lam-d | psibVpsi, BV_Vphibpsibd | 0 | 0 | 1/9 | 0 |
| 2 | lam-d-V / psibd-psib / V-lam-d | BV_Vphibpsibd, BV_VpsibFbd | 0 | 0 | 0 | 2/9 |
| 2 | lam-d-V / psibd-psib / V-lam-d | BV_Vphibpsibd, psibVpsi | 0 | 0 | 0 | 1/9 |
| 3 | lam-d-V / V-lam-d / lam--lam-d | BV_VVlamd, BV_clamlamd | 1/3 | 0 | 0 | 0 |
| 3 | lam-d-V / Vd-c / lam--lam-d | BV_VcVd, BV_clamlamd | 0 | 1/3 | 0 | 0 |
| 3 | lam-d-V / psib-Fbd / lam--lam-d | BV_VpsibFbd, BV_lamphibFbd | 0 | 0 | 4/27 | 0 |
| 3 | lam-d-V / psib-Fbd / lam--lam-d | psibVpsi, BV_lamphibFbd | 0 | 0 | 2/27 | 0 |
| 3 | lam-d-V / psib-psi+ / lam--lam-d | BV_VpsibFbd, Yuk_phiblampsi | 0 | 0 | 2/27 | 0 |
| 3 | lam-d-V / psib-psi+ / lam--lam-d | psibVpsi, Yuk_phiblampsi | 0 | 0 | 1/27 | 0 |
| 3 | lam-d-V / psibd-phib / lam--lam-d | BV_Vphibpsibd, BV_lamphibFbd | 0 | 0 | 0 | 2/9 |
| 3 | lam-d-V / psibd-phib / lam--lam-d | BV_Vphibpsibd, Yuk_phiblampsi | 0 | 0 | 0 | 1/9 |
| | | **sum** | 1 | 1 | 1 | 1 |
