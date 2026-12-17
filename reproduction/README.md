# Reproducible computational evidence

Use ordinary Python, without optimization (assertions are essential). The local environment used SymPy 1.14.0 and mpmath 1.3.0. No paid API or network needed for the checks.

| Paper | Command from repository root | Status |
|---|---|---|
| PUB-002 | python3 reproduction/PUB-002/check_orders_rr.py | Replayed: 30 finite-field exact orders, 7 rational orders, 3 nontorsion certificates; exit 0. |
| PUB-004 | cd reproduction/PUB-004; python3 -S code/classify.py | Replayed: 106 closed-case candidates, no solutions; 17,159 local low-leakage candidates, 5 configurations; 3,327 factorizations and 25 Pocklington proofs; exit 0. |
| PUB-005 | python3 reproduction/PUB-005/verification/check_proofs.py; replay_pub01.py | Recovered checkers, historical replay only. |
| PUB-006 | python3 reproduction/PUB-006/code/check_age_sign.py etc. | Seven source scripts recovered; historical replay only. |
| PUB-001 | corrected PUB04 archive reproduce.sh | Historical only; public supplement requires dependency and license screening. |
| PUB-003 | source-to-proof audit and full release replay | Pending; historical G014 smoke test is not full verification. |

[PUB-002 log](PUB-002/replay.log) · [PUB-004 log](PUB-004/replay.log). These are targeted checks, not independent validation of all theorems. The original packages and earlier failed runs remain in the private archive. Do not regenerate certificates by default.

## Public snapshot extension (18 December 2026)

| Paper | Command from repository root | Status |
|---|---|---|
| [PUB-007](PUB-007/README.md) | python3 reproduction/PUB-007/fetch_upstream_sources.py; python3 reproduction/PUB-007/beal_pub_g01_audit.py | Replay on hash-matching recovered public inputs: exit 0. Download helper is provided but live retrieval was not exercised. |
| [PUB-008](PUB-008/README.md) | python3 reproduction/PUB-008/paper_b_verify.py | NumPy required; exit 0. Exact rational Schur witnesses and numerical operator checks; Part 4 is a numerical diagnostic, not full interval certification. |
| [PUB-009](PUB-009/README.md) | python3 reproduction/PUB-009/verify.py | Exact finite test suite: 1,142 checks, 0 failures. |

Previous Zenodo DOI continues to denote the previous archived snapshot, not this extension.
