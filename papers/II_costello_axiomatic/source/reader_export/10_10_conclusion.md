# 10 Conclusion

A subtracted heat-kernel cut computes each loop variation. Covariant gauge transport carries the pair kernels and three-letter fan.

Finite changes identify all BPS pages.

In $\mathcal{N}=4$ the Konishi lift is $\gamma_{\mathcal{K}}/2$ in the heat-kernel scheme.

Flow the sourced operator to $L$ and subtract its poles.

Put a subtracted cut on each bridgeless graph.

> Shift loop momenta, rescale proper times by (5.19)–(6.1), and add the counterterms of (3.22).

$$
\begin{aligned}
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\frac{\mathrm{d} v}{(1+u+v)^3} &= \int_1^\infty\frac{\mathrm{d} u}{2(2+u)^2} = \frac{1}{6},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{1}{(1+u+v)^2} - \frac{1}{(u+v)^2}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{1}{2+u} - \frac{1}{1+u}\Big]\mathrm{d} u = -\log\frac{3}{2},\\
\int_1^\infty\!\mathrm{d} u\int_1^\infty\!\Big[\frac{v}{(1+u+v)^3} - \frac{v}{(u+v)^3}\Big]\mathrm{d} v &= \int_1^\infty\Big[\frac{3+u}{2(2+u)^2} - \frac{2+u}{2(1+u)^2}\Big]\mathrm{d} u = -\frac{1}{2}\log\frac{3}{2} - \frac{1}{12}.
\end{aligned} \tag{5.19}
$$

$$
\sum_{\substack{m\in\{1,2,3\}\\\mathrm{cut\ lines}}}\int_{[1,\infty)^2}f\big(x(u,v)\big)\frac{\mathrm{d} u\,\mathrm{d} v}{(1+u+v)^3} = \int_{\Delta_2}f(x)\,\mathrm{d}^2x . \tag{6.1}
$$

$$
s_1\mathcal{O}
= \lim_{\varepsilon\to 0^+}\Bigg[\sum_{\substack{\Gamma\\\mathrm{one\text{-}loop\ graphs}}}\;\sum_{\substack{c\in\mathrm{loop}(\Gamma)\\\mathrm{cut\ lines}}}\mathcal{I}_{\Gamma,c}\big(\check{K}_\varepsilon;\,P(\varepsilon,L)\big)
+ s_0\big(\mathcal{O}_1^{\mathrm{CT}}(\varepsilon)\big) + \big\{S_{\mathrm{int},1}^{\mathrm{CT}}(\varepsilon),\, \mathcal{O}\big\}_0 - \big(s_0\mathcal{O}\big)_1^{\mathrm{CT}}(\varepsilon)\Bigg]. \tag{3.22}
$$

> At $n$ loops subtract the lower variations by (3.26). At most $n+1$ letters contribute.

$$
\begin{aligned}
s_n\mathcal{O} = \lim_{\varepsilon\to 0^+}\Bigg[\mathrm{e}^{S_{\mathrm{int},\varepsilon}[L]/\hbar}\,\mathrm{e}^{\hbar\partial_{P(\varepsilon,L)}}\Big\{\Big(&Q_{\mathrm{BV}}\mathcal{O}^B + \{S^B, \mathcal{O}^B\}_\varepsilon - \hbar\Delta_\varepsilon\mathcal{O}^B - \tfrac{1}{\hbar}E_\varepsilon(S^B)\,\mathcal{O}^B\\
&- \sum_{\substack{m\in\{0,\dots,n-1\}\\\mathrm{lower\ loops}}}\hbar^m(s_m\mathcal{O})_\varepsilon^B\Big)\mathrm{e}^{-S^B/\hbar}\Big\}_{\mathrm{conn}}\Bigg]_{\hbar^n,\,\mathrm{irr}} .
\end{aligned} \tag{3.26}
$$

The finite representative shift and (3.28) give $Q_n$ on gauge invariants modulo equations of motion.

Paper I [26] checks the one-loop kernel and two-loop face. Paper III [27] proves the matched all-order comparison.

Open terms are $U_\sigma$ on $\operatorname{tr}(\hat{f}_{++}\hat{f}_{++})$, the remaining $g^3$ primitives, two-loop two-letter transport, and in $\mathcal{N}=4$ the $K_b$ direction and longer-operator Gram matrices.
