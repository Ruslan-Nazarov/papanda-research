# PR-PUB-002-ARITH — Arithmetic degree

**Source:** [PUB-002: Arithmetic Descent and Effective Riccati Reduction for Two-Pole Autonomous Differential Equations](../../publications/PUB-002/README.md), TeX label `arith`, lines 70–80.  
**Source claim IDs:** ALG-2POLE-03, ALG-20261211-DESC  
**Version:** 1.0-source-v1 · **Status:** reported preprint; historical model/proof review or targeted replay; human review not established.  
**Novelty:** not established; classical antecedents are identified in the manuscript.

## Exact statement (source LaTeX)

```latex
The maximal regular differential factor has index $m$. If both poles are rational, its field is rational over $K$ and the least Riccati degree over $K$ is $m$. If the poles are conjugate, choose $H\in L(X)^*$ satisfying \eqref{logcrit} at $m$ and put $C=H\sigma(H)\in k^*$. The maximal regular factor is the function field of the conic
\[
 U^2-d V_0^2=CZ^2,
\]
and the least rational Riccati degree over $K$ is
\begin{equation}\label{dichotomy}
 m_{\rm arith}=\begin{cases}m,&C\in \Nm_{L/k}(L^*),\\2m,&C\notin \Nm_{L/k}(L^*).\end{cases}
\end{equation}
In the first case the possible positive degrees over $K$ are the multiples of $m$; in the second they are the multiples of $2m$. If the geometric criterion fails, no regular factor and no rational Riccati reduction exist over $K$.
```

[Unmodified statement extract](statement.tex). Assumptions, notation, and domain are defined in the [full manuscript](../../publications/PUB-002/paper.pdf). Do not apply this statement outside that contract.

## Proof and evidence

[Exact adjacent proof extract](proof.tex). References and macros resolve in the full paper.

Historical 11 CF cases, 30 finite-field and 7 rational exact orders; model review and novelty unresolved. Constant two-simple-pole class only; no universal decidability claim.

## Provenance and review

Human investigator directed programme; ChatGPT, Gemini and Claude assisted derivation, code, drafting and critical review; geometric and Pell–Abel ingredients are classical. The publication page records source and version. No independent human or formal review is asserted. Report a mathematical objection with this result ID, version, and precise line or counterexample.

## Four-graph relation

The paper records the assumptions (quality) and literature (history). Specific contradiction and hook edges must be sourced from the internal archive before being marked as established; no parser graph execution is inferred. [Methodology](../../methodology/README.md).
