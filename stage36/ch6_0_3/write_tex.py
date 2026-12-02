#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- assemble the LaTeX fragment Ch6-3.tex (tables from out/graph_tables_tex.json)."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
T = json.loads((HERE / "out" / "graph_tables_tex.json").read_text())

NAMES = {"phib,psihat": r"(\bar{\phi}_I, \hat{\psi}_+{}^J)", "c,fhat": r"(\ghc^A, \fhat{}_B)",
         "phib,fhat": r"(\bar{\phi}_I, \fhat{}_B)", "psihat,fhat": r"(\hat{\psi}_+{}^I, \fhat{}_B)",
         "psihat,psihat": r"(\hat{\psi}_+{}^I, \hat{\psi}_+{}^J)", "fhat,fhat": r"(\fhat{}_A, \fhat{}_B)"}
LINES = {
    "phib,psihat": [r"$\ii\sqrt{2}(t_C)^K{}_I(t_E)^J{}_K\,\partial\ghc^C\,\partial\ghc^E$"],
    "c,fhat": [r"$-4C^A{}_{FC}C^F{}_{BE}\,\partial\ghc^C\,\partial\ghc^E$"],
    "phib,fhat": [r"$-4(t_E)^L{}_I(t_B)^K{}_L\,\partial\ghc^E\,\partial\bar{\phi}_K$",
                  r"$4\ii(t_F)^K{}_IC^F{}_{BE}\,\partial\bar{\phi}_K\,\partial\ghc^E$"],
    "psihat,fhat": [r"$-4(t_E)^I{}_L(t_B)^L{}_K\,\partial\ghc^E\,\partial\hat{\psi}_+{}^K$",
                    r"$4\ii(t_F)^I{}_KC^F{}_{BE}\,\partial\hat{\psi}_+{}^K\,\partial\ghc^E$",
                    r"$4\sqrt{2}\Wb^{IKM}(t_B)^L{}_M\,\partial\bar{\phi}_K\,\partial\bar{\phi}_L$"],
    "psihat,psihat": [r"$-2\ii(t_E)^I{}_M\Wb^{MJK}\,\partial\ghc^E\,\partial\bar{\phi}_K$",
                      r"$-2\ii\Wb^{IKM}(t_E)^J{}_M\,\partial\bar{\phi}_K\,\partial\ghc^E$"],
    "fhat,fhat": [r"$4C^E{}_{AF}C^F{}_{BG}\,\partial\fhat{}_E\,\partial\ghc^G$",
                  r"$-4C^F{}_{AE}C^G{}_{BF}\,\partial\ghc^E\,\partial\fhat{}_G$",
                  r"$-8\sqrt{2}\ii(t_A)^M{}_K(t_B)^L{}_M\,\partial\hat{\psi}_+{}^K\,\partial\bar{\phi}_L$",
                  r"$8\sqrt{2}\ii(t_A)^K{}_M(t_B)^M{}_L\,\partial\bar{\phi}_K\,\partial\hat{\psi}_+{}^L$"],
}


def table(key, gauge, label):
    hdr, body, sums, lines = T[f"{key},{gauge}"]
    n = len(lines)
    cols = "@{}c l l " + "c " * n + "@{}"
    out = [r"\begin{table}[H]", r"\centering", r"\scriptsize", r"\setlength{\tabcolsep}{2.4pt}",
           r"\renewcommand{\arraystretch}{1.12}", f"\\begin{{tabular}}{{{cols}}}", r"\toprule",
           " & ".join([r"cut", r"lines $\mathcal{O}I_1\,|\,I_1I_2\,|\,I_2\mathcal{O}$", r"vertices $I_1,\,I_2$"] +
                      [f"line {i + 1}" for i in range(n)]) + r" \\", r"\midrule"]
    out += body
    out += [r"\midrule", sums, r"\bottomrule", r"\end{tabular}"]
    gname = r"\Qstd" if gauge == "std" else r"\Qsplit"
    lines_txt = "; ".join(f"line {i + 1}: {l}" for i, l in enumerate(LINES[key]))
    out.append(f"\\caption{{Cut triangles of $32\\pi^2 s_1$ on ${NAMES[key]}$ in ${gname}$ with nonzero class: weight of each graph "
               f"on each line of~\\eqref{{eq:all-16-general}} ({lines_txt}); every column sums to $1$ and every "
               f"$\\log\\frac{{3}}{{2}}$ cancels.}}")
    out.append(f"\\label{{{label}}}")
    out.append(r"\end{table}")
    return "\n".join(out)


HEAD = r"""% Stage 36 -- answer to [CLAUDE-AUDIT: Ch6-3]: standard-gauge cut triangles on every BPS pair and the explicit
% primitives h^{(2)}_{ac,0} Theta_{t,t'} of eq:two-leg-Theta-homotopy, computed graph by graph from the literal component
% action (eq:L-vec)--(eq:L-bv-xi) in canonical unshifted BV coordinates.  Drop-in after prop:allentries.
% Conventions: L := log(3/2) is written out; the first factor of every bilinear sits at I_1 (next to X), the second at
% I_2 (next to Y); \partial means \partial_{+\dot a} contracted as in eq:all-16-general.

\begin{figure}[H]
\centering
\begin{tikzpicture}[x=1cm, y=1cm, lbl/.style={font=\scriptsize}]
  \foreach \m/\xs/\cutA/\cutB/\cutC in {1/0/1/0/0, 2/4.3/0/1/0, 3/8.6/0/0/1} {
    \begin{scope}[shift={(\xs,0)}]
      \coordinate (O) at (0,0); \coordinate (A) at (1.6,1.1); \coordinate (B) at (1.6,-1.1);
      \fill (O) circle (1.6pt); \fill (A) circle (1.4pt); \fill (B) circle (1.4pt);
      \draw[thick] (O) -- (A); \draw[thick] (A) -- (B); \draw[thick] (B) -- (O);
      \ifnum\cutA=1 \draw[BrickRed, thick] ($(O)!0.5!(A)+(-0.12,0.12)$) -- ($(O)!0.5!(A)+(0.12,-0.12)$); \fi
      \ifnum\cutB=1 \draw[BrickRed, thick] ($(A)!0.5!(B)+(-0.15,0)$) -- ($(A)!0.5!(B)+(0.15,0)$); \fi
      \ifnum\cutC=1 \draw[BrickRed, thick] ($(B)!0.5!(O)+(-0.12,-0.12)$) -- ($(B)!0.5!(O)+(0.12,0.12)$); \fi
      \draw (A) -- ++(0.7,0.25) node[right, lbl] {$I_1(p_1)$};
      \draw (B) -- ++(0.7,-0.25) node[right, lbl] {$I_2(p_2)$};
      \node[left, lbl] at (O) {$\mathcal{X}\mathcal{Y}$};
      \node[lbl] at (0.55,0.85) {$k_1$}; \node[lbl] at (1.95,0) {$k_2$}; \node[lbl] at (0.55,-0.85) {$k_3$};
      \node[lbl] at (1.0,-1.75) {cut on $k_{\m}$};
    \end{scope}
  }
\end{tikzpicture}
\caption{The three cut placements of a one-loop triangle on $\mathcal{X}(x')\mathcal{Y}(x'')$ (crimson slash: $\check{K}_\eps$; the two other lines carry $P(\eps,L)$ of $\QGF_{t,0}$ or $\QGF_{1,t'}$); $\mathcal{X}$ sits on $k_1$ and $\mathcal{Y}$ on $k_3$.}
\label{fig:ch63-cut-placements}
\end{figure}

For every ordered pair $(\mathcal{X},\mathcal{Y})$ of $\{\ghc^A, \bar{\phi}_I, \hat{\psi}_+{}^I, \fhat{}_A\}$ write $\Theta_{t,t'}(\mathcal{X},\mathcal{Y})$ for the sum of the cut triangles of Figure~\ref{fig:ch63-cut-placements} in $s_1(\mathcal{X}\mathcal{Y})$ along $\QGF_{t,0}$ ($t' = 0$) and $\QGF_{1,t'}$ ($t = 1$), as a two-site bilinear in the letters emitted at $(I_1, I_2)$.

\begin{proposition}[Standard-gauge triangles and explicit two-site primitives on all BPS pairs]\label{prop:ch63-std-all-pairs}
For every compact $\fg$, every unitary $\cR$ and every renormalizable $(W, \Wb)$:
\begin{enumerate}[label=(\arabic*),leftmargin=*]
  \item every physical cut triangle is free of $1/\eps$ (after summing the Lorentz components of its lines), $\Theta_{t,0}$ is a polynomial of degree at most $2$ in $\hchg{t}$, $\Theta_{1,t'}$ of degree at most $1$ in $\hchg{t'}$, $(\QBV+\dsusy)\Theta_{t,t'} = 0$, and
  \begin{equation}\label{eq:ch63-class}
  (\iota\pi\otimes\iota\pi)\,\Theta_{t,t'}(\mathcal{X},\mathcal{Y}) = \frac{1}{64\pi^2}\,\mathcal{K}_{\mathrm{hol}}(\mathcal{X},\mathcal{Y})\Big|_{x_1 = x_2 = x},\qquad
  \Theta_{t,t'} = (\iota\pi\otimes\iota\pi)\Theta_{t,t'} + (\QBV+\dsusy)\,h^{(2)}_{\mathrm{ac},0}\Theta_{t,t'},
  \end{equation}
  for every $(t,t')$ on both families, with no $\log\frac{3}{2}$ in the class; the six pairs $(\ghc,\ghc)$, $(\ghc,\bar{\phi})$, $(\bar{\phi},\ghc)$, $(\ghc,\hat{\psi}_+)$, $(\hat{\psi}_+,\ghc)$, $(\bar{\phi},\bar{\phi})$ have no cut triangle except four order-$gW$ graphs on $(\bar{\phi},\bar{\phi})$ in $\Qstd$, whose sum vanishes;
  \item the individual $\Qstd$ and $\Qsplit$ triangles carry the weights of Tables~\ref{tab:ch63-cf-std}--\ref{tab:ch63-ff-split};
  \item the primitives of~\eqref{eq:ch63-class} along $\QGF_{t,0}$ read, in units of $\frac{1}{16\pi^2}$ and with $L := \log\frac{3}{2}$,
  \begin{align}
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\bar{\phi}_I, \hat{\psi}_+{}^J) &= -\frac{\ii\sqrt{2}\,g^2}{8}\hchg{(1-t)}(t_C)^K{}_I(t_E)^J{}_K\Big[(1+2L)(\partial_{+\dot{a}}\ghc^C)V_+{}^{\dot{a}E} + (1-2L)V_+{}^{\dot{a}C}(\partial_{+\dot{a}}\ghc^E)\Big]\nonumber\\
  &\quad + \ii\sqrt{2}\,\hchg{(1-t)^2}L\,W_{ILM}\Wb^{JMN}\,\PacZ(F^L)\,\bar{\phi}_N,\label{eq:ch63-h-kon}\\
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\ghc^A, \fhat{}_B) &= g^2C^A{}_{FC}C^F{}_{BE}\Big[-\tfrac{\hchg{(1-t)}(4L-1+2\hchg{t}L)}{4}(\partial_{+\dot{a}}\ghc^C)V_+{}^{\dot{a}E} + \tfrac{\hchg{(1-t)}(1-2\hchg{t}L)}{4}V_+{}^{\dot{a}C}(\partial_{+\dot{a}}\ghc^E)\nonumber\\
  &\qquad\qquad\qquad + \hchg{(1-t)^2}L\big(\bar{\lambda}_{\dot{a}}{}^C V_+{}^{\dot{a}E} - V_{+\dot{a}}{}^C\bar{\lambda}^{\dot{a}E}\big)\Big],\label{eq:ch63-h-cf}\\
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\bar{\phi}_I, \fhat{}_B) &= \hchg{(1-t)}g^2\Big[\tfrac{1-2L}{2}(t_E)^L{}_I(t_B)^K{}_L\,V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\bar{\phi}_K) + \tfrac{\ii(1-6L)}{4}(t_F)^K{}_IC^F{}_{BE}(\partial_{+\dot{a}}\bar{\phi}_K)V_+{}^{\dot{a}E}\Big]\nonumber\\
  &\quad + 2\sqrt{2}\,g\,\hchg{(1-t)^2}L\,W_{ILM}(t_B)^M{}_N\,\PacZ(F^L)\,\hat{\psi}_+{}^N,\label{eq:ch63-h-phif}\\
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\hat{\psi}_+{}^I, \fhat{}_B) &= \hchg{(1-t)}g^2\Big[(t_E)^I{}_L(t_B)^L{}_K\Big(\tfrac{1-6L}{6}(\partial_{+\dot{a}}V_+{}^{\dot{a}E})\hat{\psi}_+{}^K + \tfrac{1}{3}V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\hat{\psi}_+{}^K)\Big)\nonumber\\
  &\qquad\qquad + \ii(t_F)^I{}_KC^F{}_{BE}\Big(\tfrac{3L-1}{3}(\partial_{+\dot{a}}\hat{\psi}_+{}^K)V_+{}^{\dot{a}E} + \tfrac{6L-5}{12}\hat{\psi}_+{}^K(\partial_{+\dot{a}}V_+{}^{\dot{a}E})\Big)\Big],\label{eq:ch63-h-psif}\\
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\hat{\psi}_+{}^I, \hat{\psi}_+{}^J) &= \tfrac{\ii}{12}\hchg{(1-t)}g\Big[(t_E)^I{}_M\Wb^{MJK}\big((1-6L)(\partial_{+\dot{a}}V_+{}^{\dot{a}E})\bar{\phi}_K + 2V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\bar{\phi}_K)\big)\nonumber\\
  &\qquad\qquad + \Wb^{IKM}(t_E)^J{}_M\big((6L-1)\bar{\phi}_K(\partial_{+\dot{a}}V_+{}^{\dot{a}E}) - 2(\partial_{+\dot{a}}\bar{\phi}_K)V_+{}^{\dot{a}E}\big)\Big],\label{eq:ch63-h-psipsi}
  \end{align}
  and, with $C^E{}_{AF}C^F{}_{BG}$ the colour factor of the first line of~\eqref{eq:all-16-general} on $(\fhat{}_A,\fhat{}_B)$,
  \begin{equation}\label{eq:ch63-h-ff}
  \begin{aligned}
  h^{(2)}_{\mathrm{ac},0}\Theta_{t,0}(\fhat{}_A, \fhat{}_B) &= g^2C^E{}_{AF}C^F{}_{BG}\Big[-\tfrac{2\ii\hchg{(1-t)}(3L-1)}{3}\big((\partial_{+\dot{a}}\lambda^{\ddagger-}{}_E)V_+{}^{\dot{a}G} + V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\lambda^{\ddagger-}{}_G)\big)\\
  &\quad - \tfrac{\ii\hchg{(1-t)}(6L-5)}{6}\big(\lambda^{\ddagger-}{}_E(\partial_{+\dot{a}}V_+{}^{\dot{a}G}) + (\partial_{+\dot{a}}V_+{}^{\dot{a}E})\lambda^{\ddagger-}{}_G\big)\\
  &\quad + \tfrac{19-18\hchg{t}-54L\hchg{(1-t)}}{54}\big((\partial_{+\dot{a}}\partial_{+\dot{b}}V_+{}^{\dot{a}E})V_+{}^{\dot{b}G} + V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\partial_{+\dot{b}}V_+{}^{\dot{b}G})\big)\\
  &\quad + \tfrac{36L+49}{216}(\partial_{+\dot{a}}V_{+\dot{b}}{}^E)(\partial_+{}^{\dot{a}}V_+{}^{\dot{b}G}) + \tfrac{95-90\hchg{t}-144L+108L\hchg{t}}{108}(\partial_{+\dot{a}}V_+{}^{\dot{a}E})(\partial_{+\dot{b}}V_+{}^{\dot{b}G})\Big];
  \end{aligned}
  \end{equation}
  \item along $\QGF_{1,t'}$, $h^{(2)}_{\mathrm{ac},0}\Theta_{1,t'} = 0$ on every pair except $(\fhat{}_A,\fhat{}_B)$, where
  \begin{equation}\label{eq:ch63-h-ff-tp}
  \begin{aligned}
  h^{(2)}_{\mathrm{ac},0}\Theta_{1,t'}(\fhat{}_A, \fhat{}_B) &= g^2C^E{}_{AF}C^F{}_{BG}\Big[\tfrac{4-(36L+5)\hchg{t'}}{216}\big((\partial_{+\dot{a}}\partial_{+\dot{b}}V_+{}^{\dot{a}E})V_+{}^{\dot{b}G} + V_+{}^{\dot{a}E}(\partial_{+\dot{a}}\partial_{+\dot{b}}V_+{}^{\dot{b}G})\big)\\
  &\quad + \tfrac{36L+49-32\hchg{t'}}{216}(\partial_{+\dot{a}}V_{+\dot{b}}{}^E)(\partial_+{}^{\dot{a}}V_+{}^{\dot{b}G}) + \tfrac{5-36L-4\hchg{t'}}{108}(\partial_{+\dot{a}}V_+{}^{\dot{a}E})(\partial_{+\dot{b}}V_+{}^{\dot{b}G})\Big],
  \end{aligned}
  \end{equation}
  so that the raw split-gauge amplitude on $(\fhat{}_A,\fhat{}_B)$ equals its class plus $(\QBV+\dsusy)$ of~\eqref{eq:ch63-h-ff-tp} at $\hchg{t'} = 1$, and carries $\log\frac{3}{2}$ in this exact part.
\end{enumerate}
\end{proposition}

\begin{proof}
Every triangle is evaluated from the vertices of $-S_{\mathrm{int}}/\hbar$ in~\eqref{eq:L-vec}--\eqref{eq:L-bv-xi} and the propagators $P_{t,t'}(\eps,L) = \QGF_{t,t'}\mathcal{D}_{\eps,L}$, with $\{S_{\mathrm{int}},\mathcal{O}\}_{\check{K}_\eps}$ on the operator cuts and $-\frac{1}{2}\{S_{\mathrm{int}},S_{\mathrm{int}}\}_{\check{K}_\eps}$ on the bulk cut as in~\eqref{eq:s1-master-workflow}; after $q = q' + q_0(\tau)$ the proper-time integrals reduce to $\int_{[1,\infty)^2}\big[\tau_2^j\tau_3^k\tau_{\mathrm{tot}}^{-(j+k+2)}\big]^{\tau_m = 1}_{\tau_m = 0}\dd u\,\dd v \in \mathbb{Q} + \mathbb{Q}\log 2 + \mathbb{Q}\log 3$, of which~\eqref{eq:three-master-uv-ints} are the three simplest.\footnote{The propagator of $\QGF_{t,t'}$ is fixed by $\langle\Phi_1(-k)\Phi_2(k)\rangle = (-1)^{|\Phi_1|+1}\{\Phi_2^\ddagger, \Phi_2\}\,[\QGF\Phi_1(-k)]_{\Phi_2^\ddagger}\,\mathcal{D}_{\eps,L}(k)$, which reproduces the $\sigma$-gauge atlas of Section~\ref{sec:action-gauges} entry by entry and obeys $\langle(\QBV+\dsusy)(ab)\rangle = (-1)^{|a|}\{a,b\}(K_\eps - K_L)$ on every pair of letters and for every $(t,t')$.}
The class is evaluated with $\iota\pi$ of Theorem~\ref{thm:split}, and~\eqref{eq:ch63-class} then follows letter by letter from~\eqref{eq:two-leg-homotopy-def}; the weights of the tables are the coefficients of each graph's class on the lines of~\eqref{eq:all-16-general}.
\end{proof}

\noindent
Equation~\eqref{eq:ch63-h-kon} is $h^{(2)}_{\mathrm{ac},0}$ of the colour-open Konishi amplitude and coincides with $h_I{}^J(t)$ of~\eqref{eq:H-Kon-corrected}.\footnote{On the letter pairing of~\eqref{eq:hol-triangle-simplex}: $\{\ghc^M, \fhat{}_N\}_{\mathrm{hol}} = +4\delta^M{}_N = -\{\fhat{}_N, \ghc^M\}_{\mathrm{hol}}$ and $\{\hat{\psi}_+{}^M, \bar{\phi}_N\}_{\mathrm{hol}} = +\ii\sqrt{2}\delta^M{}_N = -\{\bar{\phi}_N, \hat{\psi}_+{}^M\}_{\mathrm{hol}}$, acting as a right derivative on the first slot and a left derivative on the second, reproduce the classes of all sixteen pairs, and with them every absolute sign of~\eqref{eq:all-16-general}; the opposite pairing fails on all ten nonzero pairs with this derivative rule and on five of them with the transposed rule.}
"""


def main():
    parts = [HEAD]
    parts.append(table("phib,psihat", "std", "tab:ch63-kon-std"))
    parts.append(table("c,fhat", "std", "tab:ch63-cf-std"))
    parts.append(table("phib,fhat", "std", "tab:ch63-phif-std"))
    parts.append(table("psihat,fhat", "std", "tab:ch63-psif-std"))
    parts.append(table("psihat,psihat", "std", "tab:ch63-psipsi-std"))
    parts.append(table("fhat,fhat", "std", "tab:ch63-ff-std"))
    parts.append(table("c,fhat", "split", "tab:ch63-cf-split"))
    parts.append(table("phib,fhat", "split", "tab:ch63-phif-split"))
    parts.append(table("fhat,fhat", "split", "tab:ch63-ff-split"))
    (HERE / "Ch6-3.tex").write_text("\n\n".join(parts) + "\n")
    print("wrote Ch6-3.tex")


if __name__ == "__main__":
    main()
