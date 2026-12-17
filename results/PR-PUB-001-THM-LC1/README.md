# PR-PUB-001-THM-LC1 — Local certificate

**Source:** [PUB-001: Effective Reconstruction of Regular Differential Subfields of Bounded Index](../../publications/PUB-001/README.md), TeX label `thm:LC1`, lines 164–190.  
**Source claim IDs:** LC-1, P2  
**Version:** 1.0-source-v1 · **Status:** reported preprint; historical model/proof review or targeted replay; human review not established.  
**Novelty:** not established; classical antecedents are identified in the manuscript.

## Exact statement (source LaTeX)

```latex
Let $I$ be a proper maximal ideal of the form \eqref{eq:I} on the target curve with dominant projection. Put $t'=S_\zeta(t)$, $\alpha=y_P(t')$, $\beta=z_P(t')$, and use the chart data of Section~\ref{sec:local}. Normalize the valuation by $\ord t=1$ and extend it to algebraic elements. The following finite conditions imply $I=\ker(\operatorname{ev}_{t'})$, the true joint local kernel.
\begin{enumerate}[label=\textup{C\arabic*.}]
\item The ideal $I$ is differential, i.e. the two coordinate evaluations define a differential field extension with the induced target derivation.
\item Compute a certified lower bound $p_m\le\ord m(\alpha)$. With $r_m=\deg m$, let $s_1=p_m/r_m$ and require $s_1>\ord\alpha$.
\item For a representation $\nu=b^{-1}\sum_{i,j}c_{ij}Y^iZ_2^j$, with $b,c_{ij}\in F_L$ and leading coefficient in $Z_2$ equal to $1$, compute $p_\nu\le\ord\nu(\alpha,\beta)$. Put $r_\nu=\deg_{Z_2}\nu$ and
\begin{align*}
 B_*&=\min\left(p_\nu,\ \min_{\substack{i\ge1,j\ge0\\c_{ij}\ne0}}
 [\ord c_{ij}+j\ord\beta+s_1+(i-1)\ord\alpha-\ord b]\right),\\
 s_2&=B_*/r_\nu.
\end{align*}
Use $+\infty$ for the minimum over an empty set. Finite lower bounds for $\ord\beta$ may be used; terms with $j=0$ contribute zero regardless of $\beta$, and terms with $j>0$ vanish when $\beta=0$.
\item At a finite centre put $s_X=s_1$, $s_Z=s_2$. At infinity with $X=1/y$, $Z=X^q z$, put
\[
 s_X=s_1+2k,\qquad
 s_Z=\begin{cases}
 s_2,&q=0,\\
 \min(kq+s_2,\ s_X+(q-1)k+\ord\beta),&q>0.
 \end{cases}
\]
Set $s_W=s_X-k+1$. Require
\begin{equation}\label{eq:C4}
 s_X>k,\qquad \min(s_Z,s_W)>kD_G/2.
\end{equation}
\end{enumerate}
For an exact true candidate all the conditions are eventually certified at finite precision. A false candidate is eventually excluded by a nonzero coefficient in one of its two generators, or by failure of differential stability.
```

[Unmodified statement extract](statement.tex). Assumptions, notation, and domain are defined in the [full manuscript](../../publications/PUB-001/paper.pdf). Do not apply this statement outside that contract.

## Proof and evidence

[Exact adjacent proof extract](proof.tex). References and macros resolve in the full paper.

Historical corrected PUB04 replay passed; full historical CL2 and review campaign not repeated. Original RUN-019/020 responses missing. General exact procedure is not a general implemented solver.

## Provenance and review

Human investigator directed programme and method; ChatGPT, Gemini and Claude assisted derivations and checks; Claude supplied LC-1/LC-2 and model review. Corrected synthesis and manuscript by ChatGPT. The publication page records source and version. No independent human or formal review is asserted. Report a mathematical objection with this result ID, version, and precise line or counterexample.

## Four-graph relation

The paper records the assumptions (quality) and literature (history). Specific contradiction and hook edges must be sourced from the internal archive before being marked as established; no parser graph execution is inferred. [Methodology](../../methodology/README.md).
