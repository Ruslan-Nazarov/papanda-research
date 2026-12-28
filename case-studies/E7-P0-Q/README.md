# When Correct Computations Do Not Prove a Theorem
## A case study in quantifier mismatch — Erdős problem 7

**Status (2026-12-28): closed unsuccessful proof attempt; not a proof or disproof.** This note is a methodological postmortem, not a new theorem or a peer-reviewed article.

### Target
For a hypothetical odd distinct covering system with moduli greater than one, let Q be their least common multiple. The proposed E7-CHAIN-01 assertion was that 27 divides Q, or 25 divides Q, or 13 divides Q. The project did not establish this assertion.

### The error
The E58 model certified an aggregate maximum. The ED05 audit identified a missing justification for using a common address configuration across distortion stages. In general, for nonnegative weights, max_x sum_i w_i f_i(x) <= sum_i w_i max_x f_i(x). The reverse inequality does not follow. For example, two configurations with function values (0.7,0.2) and (0.2,0.7) have aggregate maximum 0.9 and sum of maxima 1.4. This is an illustration of the logical issue, not a counterexample to the number-theoretic assertion.

### Evidence and attempted repair
- ED04R: the reported exact replay of 1,312 superorbits agreed between Python and C++ for the aggregate model; maximum approximately 0.9623626156203922.
- ED05: identified P0-Q, the quantifier mismatch.
- ED06–ED07: analytical work reduced the tail correction to below 0.005334068981 and explored address compatibility and hinge envelopes; it did not close the core gap.
- ED07-SEP: Qoder reported STOP-FAIL-F. The first 16 of 72 nonnegative terms already yielded partial route bounds from 1.012322478 to 1.174909633 across 1,312 superorbits, with zero below one. These are reported rounded values, not independently accepted exact certificates. The second implementation was unfinished; the final raw return archive was not yet received at closure.

A failed upper bound does not establish existence of a covering system. The original aggregate computation and the failed repair answer different questions. No theorem is claimed.

### Research process and lessons
The author directed the research; ChatGPT coordinated the proof and computational checks; Claude performed targeted analytical review; Qoder implemented the local computation. Reproducibility of a numerical model does not validate the reduction from the original mathematical problem. Audit the quantifier order, admissible configurations, and direction of inequalities before expensive computation. Use small counterexamples to test interchange of optimization and summation. Stop a nonnegative partial-sum route once its failure is certified.

In the project's four-graph terminology, the contradiction graph records the invalid interchange; the qualitative graph records shared versus independent addresses; the historical graph records ED04R through ED07; the hook graph records orbit reduction and the tail bound. These are retrospective methodological descriptions, not evidence of superiority or an automated graph solver.

### Scope and closure
The author closed this proof attempt on 28 December 2026. No further computations or analytical branches are authorized. Earlier F-005 was not retrospectively audited in this closure; whether the gap affects it is undetermined. This note does not certify earlier publications. The final computation archive and exact tables remain pending archival acceptance. No scientific priority or novelty is claimed.
