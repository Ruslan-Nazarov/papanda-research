# Erdős #7 — research history and claim registry, Stages 37–39

2026-12-21. Public research progress summary; not a peer-reviewed proof. Numerical results below are reported by research branches, not independently rerun by the coordinator.

## Stage 37
- A: candidate S37-T1-P17-DOM-3192; 3192 configurations, reported SEP 0.989145636489. Analytical completeness remained open.
- B: barrier 48 residual reduced from 55 to 6.
- C/D: action-set completeness and rounding audit; legacy certificates require corrections.
- E: pairwise marginals do not determine triple dependence. Example: uniform distributions on x+y+z=0 and x+y+z=1 in Z/11Z have identical pairwise marginals.

## Stage 38
- B38-T1: standard B22 model, TH_44_QM, 1296/1296 passing; reported primal upper bound 0.999893582765. Scope: profile (2,1,2), 11 divides Q. Initially internal certificate pending audit.
- E38: 3192 integer-arithmetic checks of configurations; original SEP 0.996642848717 superseded by corrected C39 bound below.
- D: K monotonicity, subprofiles and DP coefficient soundness identified as proof obligations.

## Stage 39 — claim registry
| Claim | Status | Evidence / limitation |
|---|---|---|
| B38-T1, omega(Q)>=48 in stated B22 scope | Branch-audited strict pass | C39 reports independent verification of 1241 elementary and 55 LP witnesses; D39 confirms scope; no reliance on Q1. |
| S37-T1-P17-DOM-3192 | Internal candidate pending final analytical audit | A39 claims all 36 subprofiles and three obligations closed; D39 rejects unrestricted monotonicity and naive embedding. Specific A39 proof requires review. |
| E38-R1 | Corrected in C39 | Negative constant scaling affected 18631 instances; corrected SEP 0.996642848738, zero failures. |
| E39 real K backup | Reported computational pass, pending audit | 5880 configurations, SEP 0.962649626951; verify labeled coverage and signed scaling. |
| L_K8_MONO unrestricted | Refuted | Adding a layer with larger values can increase normalized top sum; specific replicated-base lemma is a separate claim. |
| L_DP_HEX_SOUND | Reported closure, pending final audit | E39 reports DP coefficient and tail checks; verify full directed arithmetic. |
| E38-L3-EXCL | Restricted to distinct lifts | Valid on L_012, not universally across coincident lifts or infinite tails. |
| Barrier 18 | Open | B39 reports eight remaining L_100 configurations; finite-layer exclusion cannot be blindly extended to infinite v7. |

## Public analytical note
For multisets A and B of equal size with pointwise A>=B, write F_X(t)=sum (x-t)_+. If M(K)=A union (K-1) copies of B and S(K)=Kd-h>0, d>0, h>=0, then the normalized top-S sum is nonincreasing in K: the difference of the threshold representations has the sign of (d-h)F_B-dF_A<=0. Applicability to the actual geometry is a separate obligation.

No private archives, prompts or private links are included. Full certificate source publication is deferred pending review of public eligibility and reproducibility. Branch F and published articles are unchanged.
