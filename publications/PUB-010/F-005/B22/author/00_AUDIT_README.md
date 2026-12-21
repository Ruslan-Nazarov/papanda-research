# `B22-FJ (39, 17, 14)` — Self-Contained External Audit Input Package (for Claude)

- **Origin**: Branch `E7-NEXT-B` (Stage 26, 2026-12-20). **Do not publish.**
- **Purpose**: Provide Claude with a complete, self-contained, honest audit package for the three candidate lower bounds `B22-FJ-21-39`, `B22-FJ-22-17`, and `B22-FJ-2INF-14` without expanding numerical bounds or hiding defects.
- **No paid calls, no mass search, no shared oracle assumed.**

## Contents
- `THEOREM_STATEMENTS_AND_PROOF.md`: Exact theorem statements, quantifiers, `n_3` scope, higher powers of 5 and 7, reduction chain, conditional dominance, Jensen, FOSD, tail bounds, `theta_s <= 0.50`, completeness, vacuity check, and logical consequences.
- `OPEN_QUESTIONS_AND_DEFECTS.md`: All known limitations, open audit questions (including Astra's mod-9 geometry / `4+3` vs `(3,3,1)/(3,2,2)` question), and unresolved layers (`n_3 >= 5`).
- `CLAIMS_TABLE.csv`: Summary of all 6 passing candidates, 3 deferred barriers (`40/18/15`), and `RS1962` barrier.
- `REPRODUCE.md`: Exact commands to compile, run, and independently verify all results from scratch.
- `BIBLIOGRAPHY.md`: Primary sources used.
- `historical_counterexamples/COUNTEREXAMPLES_AND_FIXES.md`: Full record of prior audit counterexamples and fixes (`G1/G3` shared placement, `%.12f -> %.17g` truncation, `geo_sq` extra `1/omr`, `RS1962` unconstrained 5-simplex).
- `code/` & `logs/`: Full source code, logs, and exact `530` witnesses (`logs/stage23_witnesses_17g.json`).
