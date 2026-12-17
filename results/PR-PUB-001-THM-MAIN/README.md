# PR-PUB-001-THM-MAIN — Bounded-index reconstruction

**Source:** [PUB-001: Effective Reconstruction of Regular Differential Subfields of Bounded Index](../../publications/PUB-001/README.md), TeX label `thm:main`, lines 52–59.  
**Source claim IDs:** ALG-E-FIXED-N-05, FIXED-N-05  
**Version:** 1.0-source-v1 · **Status:** reported preprint; historical model/proof review or targeted replay; human review not established.  
**Novelty:** not established; classical antecedents are identified in the manuscript.

## Exact statement (source LaTeX)

```latex
For each positive integer $N$, under the preceding hypotheses, there is a finite procedure, using exact differentiation, factorization in finite separable extensions of $K$ and $K(y)$, rational Puiseux expansions and exact polynomial elimination, with the following outcomes:
\begin{enumerate}[label=(\roman*)]
\item $\YES(d)$: generators of a regular factor $E$ such that $[F:E]=d\le N$ and every regular factor $J$ is contained in $E$;
\item $\NO(N)$: there is no regular factor $J$ with $[F:J]\le N$.
\end{enumerate}
The procedure has no artificial resource cutoff. The projection-selection stage may use the finite contact bound $2k[n(N-1)]^2+1$ at a place of projection index $k$; later certificate stages need only finite, data-dependent precision. No bound on total running time or on an index in the unrestricted existence problem is asserted.
```

[Unmodified statement extract](statement.tex). Assumptions, notation, and domain are defined in the [full manuscript](../../publications/PUB-001/paper.pdf). Do not apply this statement outside that contract.

## Proof and evidence

The proof is distributed in the complete [source manuscript](../../publications/PUB-001/source/paper.tex) and PDF; use the source label to locate the full argument. This card does not claim an isolated proof has been reconstructed.

Historical corrected PUB04 replay passed; full historical CL2 and review campaign not repeated. Original RUN-019/020 responses missing. General exact procedure is not a general implemented solver.

## Provenance and review

Human investigator directed programme and method; ChatGPT, Gemini and Claude assisted derivations and checks; Claude supplied LC-1/LC-2 and model review. Corrected synthesis and manuscript by ChatGPT. The publication page records source and version. No independent human or formal review is asserted. Report a mathematical objection with this result ID, version, and precise line or counterexample.

## Four-graph relation

The paper records the assumptions (quality) and literature (history). Specific contradiction and hook edges must be sourced from the internal archive before being marked as established; no parser graph execution is inferred. [Methodology](../../methodology/README.md).
