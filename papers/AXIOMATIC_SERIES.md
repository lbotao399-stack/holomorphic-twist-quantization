# Axiomatic editions of Papers I–III — rules shared by every writer (production note, not part of any PDF)

Skill: `~/.codex/skills/axiomatic-formula-paper/SKILL.md`. Read it completely first; it is binding.
The author's feedback of 2026-12-09 is binding for all three papers and is summarized here.

## 1. Defined before use (no leaks)

- A symbol, coefficient, operator name or abbreviation appears in a formula only after the block that defines it.
  The author: "you haven't define gamma_K here … at this stage there shouldn't have this detail result";
  "Here you haven't define C yet. inspect the detail leak problem in your paper".
- A forward pointer is allowed only as a number ("Theorem 8.4"), never as a formula with undefined symbols.
- Symbols from earlier sections: use them freely if the contract lists them as defined there; otherwise define
  them in your own section before use (a Definition block, or inline right under the first display).
- Every section begins (after `\section`) with `\storyline{question}{answer}`: the question the section answers and
  a pointer to the red box that answers it, e.g. `\storyline{Which finite counterterm restores supersymmetry?}{\eqref{eq:restoring}}`.
- For each section write `notation/sNN.tsv` (one line per symbol your section DEFINES; tab separated):
  `regex<TAB>LaTeX symbol<TAB>defining label<TAB>meaning (a few words)`. The regex is matched against LaTeX source,
  e.g. `\\gamma_\{\\mathcal K\}` or `\\Cop\b`. The paper owner runs `scripts/first_use.py` on the merged file.

## 2. Origins named by formula, in fraktur

The author: "F(O) comes from δS_fin or δO_fin? … you should write 'operator cut {S,O}_d' like this instead. and the
EDFR is ugly, maybe use another notation, eg: mathfrak". Shared macros (in every `preamble.tex`):

| macro | symbol | name in text | defining expression (Paper I form; Paper II uses its heat-kernel analogue) |
|---|---|---|---|
| `\Cop` | $\mathfrak C_{\rm op}$ | operator cut | $\lim\langle\{S,\mathcal O\}-s_0\mathcal O\rangle$, kernel at the insertion of $\mathcal O$ |
| `\Cdef` | $\mathfrak C_{\rm def}$ | defect cut (I only) | $-\lim\langle\hbar^{-1}\Delta_0\,\mathcal O\rangle$, $\Delta_0=\tfrac12\{S_d,S_d\}_d$ |
| `\Cbulk` | $\mathfrak C_{\rm bulk}$ | bulk cut (II only) | $-\lim\langle\hbar^{-1}\tfrac12\{S_{\rm int},S_{\rm int}\}_{\check K_\varepsilon}\mathcal O\rangle$ |
| `\FS` | $\mathfrak F_S$ | action counterterm | $\{\delta S_1,\mathcal O\}$: from the counterterm of the ACTION |
| `\FO` | $\mathfrak F_{\mathcal O}$ | operator counterterm | $s_0\,\delta\mathcal O_1-\delta(s_0\mathcal O)_1$: from the counterterms of the OPERATORS |

`\origin{...}` tags name the term by words AND symbol, e.g. `\origin{operator cut $\Cop$ (hat remainder of $\ft$)}`.
Paper III has no cut formula of its own; its origins are the factors of the twist map and the matched coupling,
named the same way (`\origin{Gaussian pushforward $\pi$ over the contractible fields}`).

## 3. Notation shared by the series

- Coupling: $\alpha_g:=g^2/8\pi^2$ (macro `\alphag`), defined as an Axiom; it carries NO group factor. The author:
  "define alpha_g as g^2/8pi, not C_2". Write Casimirs, Dynkin indices, $N$ explicitly in every result:
  $\frac{g^2}{16\pi^2}=\tfrac12\alpha_g$, $\frac{g^2}{24\pi^2}=\tfrac13\alpha_g$, $\frac{g^2}{32\pi^2}=\tfrac14\alpha_g$,
  $\frac{g^2}{4\pi^2}=2\alpha_g$, $\frac{g^2}{(16\pi^2)^2}=\tfrac14\alpha_g^2$. Red-boxed coefficients: in $\alpha_g$ with group factors shown.
- BV-completed letters carry a TILDE: `\ft` $=\tilde f_{++}$, `\psit` $=\tilde\psi_+$ (`\fhat` prints the tilde too).
  A hat means the $(d-4)$-dimensional part (Paper I) and nothing else; Papers II–III use no hat on letters.
- Quantum BV differential: `\shb` $=s_\hbar=s_0+\hbar s_1+\hbar^2s_2+\cdots$ (sources write $\hat s$).
- Adjoint indices $A,B,C$; matter indices $I,J,K$ for $\mathcal R$; never $\bar\phi_A$ for matter.
- $\nabla$ in all-order statements; where a calculation uses the linear part, write the restriction, e.g.
  $(\nabla_{+\dot a}\mathfrak c)^A|_{V=0}=\partial_{+\dot a}\mathfrak c^A$.
- Colour open in graph calculations ($(t_At_B)^I{}_J$, $C^A{}_{BC}$); Casimirs only in a final corollary saying so.
- No $\sim,\approx,\propto$; no "only", "does not", hedging, or "open/unknown" in the PDF.

## 4. Writing and building

- Sources, in priority order: `source/reader_export/*.md` (the author's live reader; newest wording; image lines
  point to the reader's figure files), then the LaTeX of the original paper (exact equations), then repository
  checks. Transcribe faithfully (signs, factors, index positions); add no result the sources do not establish.
- Proofs: a chain of equations citing blocks by number. A proof longer than about a page in the source becomes its
  key identities plus `\ghlink{<repo path>}{<text>}` to the full argument (for Paper III: the supplement files).
- One full derivation per mechanism; repeated instances become one table or one sum equation plus a repository link.
- Figures: copy the reader PNGs you use into `figures/` (keep names) or draw TikZ (styles `fpict, ffer, fbos, fglu,
  fgho, fcon, faux, fhol, fcut, fvtx, fins`, `\fxi`). Caption at most two lines; a figure comes after its first mention.
- Own files only: your `sections/sNN_*.tex`, `notation/sNN.tsv`, figures you add. Never edit `preamble.tex`,
  `main.tex`, other sections, the original paper folders, the readers, or anything outside your paper folder.
  New local macros: `\providecommand` at the top of your section, names prefixed by your section key.
- Test build: `./build_one.sh sNN_name`. Required before you finish: no `!` errors, no Overfull boxes,
  `prose check passed`. References into other sections show as undefined there; that is expected.
  Do not run `./build.sh`. Start no servers; touch no running process.
- Final report (short): labels you defined, symbols in `notation/sNN.tsv`, figures added, page count, any place
  where two sources disagree (quote both; do not guess).
