"""Build the author-facing fragment stage36/ch8_1/deformations_for_author.tex from article_rewrite/ch07c_deformations.tex.

Part A is a short summary block for the author's sec6_existence.tex (Section 8.2, after Example ex:n4-stabilizer);
Part B is a new appendix (Appendix D, after appendix_def.tex) carrying the full text with proofs. Label references that
exist only in our rewrite are replaced by the author's equivalents (checked by check_fragment_refs.py).
"""
import pathlib, re

here = pathlib.Path(__file__).resolve().parent
src = (here.parents[1] / "article_rewrite" / "ch07c_deformations.tex").read_text()
body = src[src.index(r"\section{"):]

subs = [
    # section heading -> appendix section
    (r"\section{Deformations of general \texorpdfstring{$\mathcal{N}=1$}{N=1} theories and their image under the twist}\label{sec:deformations}",
     r"\section{Deformations of General \texorpdfstring{$\mathcal{N}=1$}{N=1} Theories and Their Image under the Twist}\label{app:gen-def}\label{sec:deformations}"),
    ("Chapter~\\ref{sec:all-loop}", "Chapters~\\ref{sec:existence}--\\ref{sec:supercharge}"),
    ("theories of Chapters~\\ref{sec:existence}--\\ref{sec:supercharge}", "theories of Chapters~\\ref{sec:existence}--\\ref{sec:supercharge}"),
    ("in the sense of Section~\\ref{subsec:costello-composite}", "in the sense of Section~\\ref{subsec:rev-paqft}"),
    ("As in Definition~\\ref{def:costello-bogoliubov}, the change", "As in~\\eqref{eq:sum-bogoliubov}, the change"),
    ("with the renormalized insertion $(\\delta S)_R[L]$ of Definition~\\ref{def:costello-bogoliubov}.", "with the renormalized insertion $(\\delta S)_R[L]$ of~\\eqref{eq:sum-bogoliubov}."),
    ("The family in item~(1) is $S_{\\mathrm{int}}[L; S_{\\mathrm{int}} + J\\,\\delta S]$ of~\\eqref{eq:costello-SLV}: its counterterms",
     "The family in item~(1) is the effective interaction of $S_{\\mathrm{int}} + J\\,\\delta S$: its counterterms"),
    ("The defect of $S_{\\mathrm{int}}[L]$ vanishes, and Lemma~\\ref{lem:costello-shat}(1) gives",
     "The defect of $S_{\\mathrm{int}}[L]$ vanishes, and the identity $\\hat{s}_LY = \\ee^{S_{\\mathrm{int}}[L]/\\hbar}(\\QBV - \\hbar\\Delta_L)(\\ee^{-S_{\\mathrm{int}}[L]/\\hbar}Y)$ behind~\\eqref{eq:sum-bogoliubov} gives"),
    ("A finite deformation obeys the quantum master equation to all orders in its coupling, and its quadratic term is the bracket of two insertions, which Chapter~\\ref{sec:brackets} builds from Feynman graphs (Theorem~\\ref{thm:br-linf}). The first-order problem",
     "A finite deformation obeys the quantum master equation to all orders in its coupling, and its quadratic term is the bracket of two insertions. The first-order problem"),
    ("\n\nChapter~\\ref{sec:workflow} chooses such finite counterterms loop by loop, and the corollary states when a choice made at order $\\hbar^n$ survives the following $n - 1$ orders.\n", "\n"),
    ("the half-superspace identity~\\eqref{eq:app-half-superspace} of Appendix~\\ref{app:conventions}:", "the half-superspace identity of Appendix~\\ref{app:conventions}:"),
    ("The identities~\\eqref{eq:app-half-superspace} of Appendix~\\ref{app:conventions} give", "The half-superspace identities $Q_-\\int\\dd^4x\\int\\dd\\theta^+M = -\\int\\dd^4x\\int\\dd^2\\theta\\,M$ and $Q_-\\int\\dd^4x\\int\\dd\\theta^+\\dd^2\\bar{\\theta}\\,M = -\\int\\dd^4x\\int\\dd^4\\theta\\,M$ of Appendix~\\ref{app:conventions} give"),
    ("By the derivatives~\\eqref{eq:app-superspace-derivs} of Appendix~\\ref{app:conventions},", "By the supercovariant derivatives of Appendix~\\ref{app:conventions},"),
    ("as in Figure~\\ref{fig:hol-out-degree}.", "as in the proof of Theorem~\\ref{thm:transfer}(2)."),
    ("A graph with a loop has $E = V$ by~\\eqref{eq:out-degree-bound},", "A graph with a loop has $E = V$ by the out-degree bound in the proof of Theorem~\\ref{thm:transfer}(2),"),
    ("The superfield integral is $\\dbar$-closed (Step~1(a) of Appendix~\\ref{app:def});", "The superfield integral is $\\dbar$-closed, since $\\dbar\\int\\Omega\\wedge[\\mathcal{P}]_{(0,2)} = \\int\\dd(\\Omega\\wedge[\\mathcal{P}]_{(0,1)}) = 0$;"),
    ("which induces an isomorphism $H(\\Oloc(\\sE), s) \\cong H(\\Oloc(\\Ehol), \\shol)$ (Step~3 of the proof of Theorem~\\ref{thm:transfer}).", "which induces an isomorphism $H(\\Oloc(\\sE), s) \\cong H(\\Oloc(\\Ehol), \\shol)$ (proof of Theorem~\\ref{thm:transfer}(1))."),
    ("The mapping cone is acyclic by the $\\hbar$-adic argument of Step~3 there, and Card~(a) of Section~\\ref{subsec:obs-comp} gives the isomorphisms of pages.", "The mapping cone is acyclic by the $\\hbar$-adic argument there, and the mapping lemma for spectral sequences~\\cite[\\S5.2]{Weibel} gives the isomorphisms of pages."),
    ("applies with the constant source of Definition~\\ref{def:costello-bogoliubov}.", "applies with a constant source in~\\eqref{eq:sum-bogoliubov}."),
    ("Card~(a) of Section~\\ref{subsec:obs-comp} gives the isomorphisms of pages.", "The mapping lemma for spectral sequences~\\cite[\\S5.2]{Weibel} gives the isomorphisms of pages."),
    ("gives $-\\int\\Omega\\wedge[u_I\\partial^I\\Wb]_{(0,2)}$, as in Step~3 of Appendix~\\ref{app:def}.", "gives $-\\int\\Omega\\wedge[u_I\\partial^I\\Wb]_{(0,2)}$, as in~\\eqref{eq:app-swbar-action}."),
    ("By Step~1(b) of Appendix~\\ref{app:def}, a closed element is", "By Lemma~\\ref{lem:enum} and Step~1 of the proof of Theorem~\\ref{thm:def}, a closed element is"),
    ("As in Step~3 of Appendix~\\ref{app:def}, a closed element is cohomologous", "As in the proof of Theorem~\\ref{thm:def}, a closed element is cohomologous"),
    ("The potentials and the remaining exact terms $\\shol\\mathcal{M}(m)$ are those of Appendix~\\ref{app:def}.", "The potentials and the remaining exact terms $\\shol\\mathcal{M}(m)$ are those of~\\eqref{eq:app-swbar-action}."),
]
for a, b in subs:
    n = body.count(a)
    if n == 0 and a.startswith("theories of Chapters"):
        continue
    assert n >= 1, ("missing", a[:80])
    body = body.replace(a, b)

partA = r"""% =====================================================================================================
% Drop-in fragment for audit item Ch8-1 (CLAUDE-AUDIT: Ch8-1), in the conventions of the live article
% (C135 signs, nabla = d - i g V; letter dictionary lambda-bar -> -(1/2) d_+ c; no new macros).
%
% PART A: insert into sec6_existence.tex, Section 8.2, right after \end{example} of ex:n4-stabilizer
%         (before \subsection{Physical counterterms seen through the twist}).
% PART B: save as appendix_gen_def.tex and \input it in main.tex after \input{appendix_def}; it becomes Appendix D.
% Every \ref below resolves in the live article or inside this fragment (checked against the live main.aux).
% Status of each statement: theorems, propositions, lemmas and corollaries are proved; Remarks rem:dfm-anomaly,
% rem:dfm-general-base and rem:dfm-charges contain the sketched steps and are labelled as such; open items are in
% Section subsec:dfm-open.
% =====================================================================================================

% ------------------------------------------------ PART A ---------------------------------------------
\subsubsection{Deformations of general \texorpdfstring{$\mathcal{N}=1$}{N=1} theories and their image under the twist}\label{subsubsec:gen-def}

Theorem~\ref{thm:comparison} follows the coupling freedom of a renormalizable theory. An effective $\mathcal{N}=1$ gauge theory has many more local couplings: a non-canonical K\"ahler potential $K(\Phi, \bar{\Phi}\ee^{+2gV})$, a field-dependent gauge kinetic function $\tau_{AB}(\Phi)$ (often written $f_{AB}(\Phi)$), superpotentials of any degree, higher-derivative $D$- and $F$-terms, and, on Abelian factors, Fayet--Iliopoulos terms and kinetic mixing. Appendix~\ref{app:gen-def} treats all of them as deformations of a quantization of the theories of this chapter and proves the following summary.

\begin{theorem}[Deformations of general $\mathcal{N}=1$ theories through the twist]\label{thm:gen-def-summary}
Let $S_{\mathrm{int}}$ be a quantization as in Theorem~\ref{thm:comparison}.
\begin{enumerate}[label=(\arabic*),leftmargin=*]
  \item Its first-order deformations in every local direction, of any dimension, form $H^0(\Oloc(\sE)[[\hbar]], \hat{s})$, and the obstructions to extending a classical deformation are the page differentials $d_r$ of the loop corrections $s_n$ on integrated operators (Proposition~\ref{prop:dfm-hierarchy}, Theorem~\ref{thm:dfm-obstruction}).
  \item With the constant ghost $\xi^-$ of $Q_-$ kept as a variable, every $D$-term and every chiral $F$-term is $\xi$-torsion, hence a field and antifield redefinition at $\xi^- = 1$; an antichiral $F$-term $\int\dd^2\bar{\theta}\,P(\bar{\Phi}, \bar{\mathcal{W}}_{\dot{a}})$ is closed and maps to $-\int_{\C^2}\Omega\wedge[P(\gamma, -\frac{1}{2}\partial_+\ghc)]_{(0,2)}$ (Theorem~\ref{thm:dfm-classical}, Table~\ref{tab:dfm-dictionary}).
  \item The twist identifies the deformation complexes of the physical and holomorphic quantizations; potentials receive no loop corrections, and every supersymmetric deformation extends to all orders (Theorem~\ref{thm:dfm-twist}, Proposition~\ref{prop:dfm-nonren}, Corollary~\ref{cor:dfm-unobstructed}).
  \item A finite change of a $Q_-$-exact coupling, such as a quartic K\"ahler term, moves the quantization by a homotopy and leaves every page $(\BPS_r, d_r)$ unchanged (Proposition~\ref{prop:dfm-path}).
  \item For reductive $\fg = \fg_{\mathrm{ss}} \oplus \mathfrak{a}$, the admissible cohomology of Theorem~\ref{thm:def}(1) gains $H^{-2} \cong \mathfrak{a}_0$, the summand $\Hom(\mathfrak{a}, \mathfrak{a}_0)$ of $H^{-1}$, and the charge deformations and Abelian brackets in $H^0$ (Theorem~\ref{thm:dfm-reductive}).
\end{enumerate}
\end{theorem}

\begin{proof}
Appendix~\ref{app:gen-def}.
\end{proof}

% ------------------------------------------------ PART B ---------------------------------------------
% Save from here on as appendix_gen_def.tex (Appendix D).
"""
out = here / "deformations_for_author.tex"
out.write_text(partA + "\n" + body)
print("wrote", out, len((partA + body).splitlines()), "lines")
