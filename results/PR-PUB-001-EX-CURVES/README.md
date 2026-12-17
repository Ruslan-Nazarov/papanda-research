# PR-PUB-001-EX-CURVES — Regular factors not parametrized by a rational generator

**Source:** [PUB-001: Effective Reconstruction of Regular Differential Subfields of Bounded Index](../../publications/PUB-001/README.md), TeX label `ex:curves`, lines 335–351.  
**Source claim IDs:** No source-claim alias assigned; manuscript label retained.  
**Version:** 1.0-source-v1 · **Status:** reported preprint; historical model/proof review or targeted replay; human review not established.  
**Novelty:** not established; classical antecedents are identified in the manuscript.

## Exact statement (source LaTeX)

```latex
Take first the smooth function field given by $z^2=-y^4-1$, $\delta y=z/(2y)$. Set $u=y^2$ and $v=z$. The subfield satisfies
\[
 v^2+u^2+1=0,\qquad \delta u=v,\qquad\delta v=-u.
\]
The displayed derivation is regular on the affine conic. At infinity use $a=1/u$, $b=v/u$; then $\delta a=-ab$, $\delta b=-1-b^2=a^2$. These equations prove regularity there too. The index is two: the involution $y\mapsto-y,z\mapsto z$ fixes $u,v$, and $y$ is quadratic over the subfield. The source is polar at $y=0$ (where $z^2=-1$); hence index one is impossible. The recovered conic is nonsplit over $\Q(x)$: a rational point would specialize at a rational $x$ away from denominators to a projective rational solution of $v^2+u^2+w^2=0$, which is impossible. Thus the maximal regular factor need not be a rational field over $K$.

For $z^2=y^6+1$ with the same $\delta y=z/(2y)$, again set $u=y^2$, $v=z$. This time
\[
 v^2=u^3+1,\qquad \delta u=v,\qquad \delta v=\tfrac32u^2.
\]
The target is a smooth elliptic curve; the polynomial derivation is regular in its finite charts. At its point at infinity $u/v$ is a uniformizer and
\[
 \delta(u/v)=\frac{v^2-\frac32u^3}{v^2}
\]
is regular there. The index is two by the same involution and the source has a pole at $y=0$. This is a regular elliptic factor, not a rational Riccati factor. Both examples exhibit geometric integrality (the defining quadratic discriminants have simple geometric zeros).
```

[Unmodified statement extract](statement.tex). Assumptions, notation, and domain are defined in the [full manuscript](../../publications/PUB-001/paper.pdf). Do not apply this statement outside that contract.

## Proof and evidence

The proof is distributed in the complete [source manuscript](../../publications/PUB-001/source/paper.tex) and PDF; use the source label to locate the full argument. This card does not claim an isolated proof has been reconstructed.

Historical corrected PUB04 replay passed; full historical CL2 and review campaign not repeated. Original RUN-019/020 responses missing. General exact procedure is not a general implemented solver.

## Provenance and review

Human investigator directed programme and method; ChatGPT, Gemini and Claude assisted derivations and checks; Claude supplied LC-1/LC-2 and model review. Corrected synthesis and manuscript by ChatGPT. The publication page records source and version. No independent human or formal review is asserted. Report a mathematical objection with this result ID, version, and precise line or counterexample.

## Four-graph relation

The paper records the assumptions (quality) and literature (history). Specific contradiction and hook edges must be sourced from the internal archive before being marked as established; no parser graph execution is inferred. [Methodology](../../methodology/README.md).
