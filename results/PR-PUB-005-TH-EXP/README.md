# PR-PUB-005-TH-EXP — A05

**Source:** [PUB-005: Singular-Perturbation Asymptotics and Rigorous Bounds for the Cosmological Sound Horizon](../../publications/PUB-005/README.md), TeX label `th:exp`, lines 83–100.  
**Source claim IDs:** A05-BASE, A05-GAMMA  
**Version:** 1.0-source-v1 · **Status:** reported preprint; historical model/proof review or targeted replay; human review not established.  
**Novelty:** not established; classical antecedents are identified in the manuscript.

## Exact statement (source LaTeX)

```latex
Under the hypotheses of \eqref{eq:model}--\eqref{eq:def}, as $e\downarrow0$,
\begin{align}
 D(e)={}&\frac{\sqrt e}{a}+\beta e\log\frac{e}{4a}+\Gamma e
 -\frac23\phi_2e^{3/2}+\gamma e^2\log e+O(e^2),\label{eq:exp}\\
 \beta={}&\frac{ak+3b}{8a^{5/2}},\qquad
 \phi_2=\frac{3a^2k^2+8abk+24b^2}{8a^4},\\
 \gamma={}&-\frac{15(ak+3b)(a^2k^2+7b^2)}{256a^{11/2}},\qquad
 \Gamma=\frac{ak+5b}{8a^{5/2}}+\frac12\mathcal F,
\end{align}
where the finite part is
\begin{equation}
 \mathcal F=\lim_{\ell\downarrow0}\left[
 \int_\ell^Y f R Q^{-3/2}\dd y-\frac{a^{-3/2}}{\ell}
 -\frac{ak+3b}{2a^{5/2}}\log\ell\right].\label{eq:FP}
\end{equation}
The remainder is for fixed parameters, not uniform as $a$ or $Y$ approaches zero. If $b>0$ or $k>0$, truncation after the $e^{3/2}$ term has a nonzero leading $e^2\log e$ remainder.
```

[Unmodified statement extract](statement.tex). Assumptions, notation, and domain are defined in the [full manuscript](../../publications/PUB-005/paper.pdf). Do not apply this statement outside that contract.

## Proof and evidence

[Exact adjacent proof extract](proof.tex). References and macros resolve in the full paper.

Historical proof/certificate checks retained; not an observational test, not a solution of Hubble tension. Finer Arb results and sharp constants not certified locally.

## Provenance and review

Human investigator directed programme; model contributions and exact checkers in PHYS P1 source map; individual attribution not inferred beyond source records. The publication page records source and version. No independent human or formal review is asserted. Report a mathematical objection with this result ID, version, and precise line or counterexample.

## Four-graph relation

The paper records the assumptions (quality) and literature (history). Specific contradiction and hook edges must be sourced from the internal archive before being marked as established; no parser graph execution is inferred. [Methodology](../../methodology/README.md).
