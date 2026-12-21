# Open Questions for Claude & Disclosed Limitations / Defects

## Open Audit Questions (Priority for Claude)
1. **Conditional dominance of `n_3 <= 4` from DLLY Lemma 2.1**: Independently verify that in the exact covering-system distortion model, the `m_3(x) = 1 + 1[br[x]=A] + 1[x in S9]` bound strictly dominates the true 3-adic factor for all `c_3 <= 1, c_9 <= 3` (including `(0,2)` `[3,3,1]/[3,2,2]` and `(0,3)` `[3,3,0]/[3,2,1]/[2,2,2]`), and verify whether `n_3 = 3c_3 + c_9` matches the project's canonical definition of `n_3` without conflating `c_3`/`c_9`.
2. **Astra's mod-9 geometry hypothesis (`4+3` vs `(3,3,1)/(3,2,2)`)**: Confirm that `B24`'s `(3,3,1)` and `(3,2,2)` partitions (verified in `code/stage26_vacuity_and_sanity.py`) faithfully reflect $\mathbb{Z}/9\mathbb{Z}$ and contain no `4+3` branch artifact.
3. **Rigorous independence of `cond_mix` and `cond_dp`**: Audit whether any subtle dependence between `(b=1,c=0)` and `(b>=2,c=0)` remains after decoupling in `eval_b22_dec`.
4. **C99 `FE_UPWARD` pragma warning vs `Decimal(40)`**: GCC warns `ignoring '#pragma STDC FENV_ACCESS ON'`. Therefore **do not** rely on C99 `FE_UPWARD` alone — rely on `code/stage23_verify_b23_independent.py` (`Decimal(40)`, zero shared code with C99) and optionally re-verify in exact `Fraction` / `mpfr`.
5. **Global soundness of `n_3 <= 3` beyond uniform `p`**: Uniform `p` suffices to refute covering for a fixed `(b15,x45,b21,x63)` **provided** `eval_exact_s9` is a valid upper bound for all `p in Delta_{M-1}` (since $\exists p$ with upper bound $< 1$ refutes covering). Audit this quantifier direction!

## Disclosed Defects / Unresolved Items (Not Hidden)
- **`n_3 >= 5` ($M \le 4$) is OPEN**: Not covered by `B22-FJ (39, 17, 14)`.
- **`40 / 18 / 15` barriers**: `B23-FJ-21-40` (`1.00167869`, `6/100`), `B23-FJ-22-18` (`1.029319` probe), `B23-FJ-2INF-15` (`1.02659080`, `22/100`). Deferred per Stage 26.
- **`B22-RS1962-ABS-WC` is `BARRIER_FAIL`**: Unconstrained 5-simplex worst-case `E[u^k]` (`39.375` at `k=2.0`, `59.549` at `k=2.2`) gives `1.599317` / `1.269470 > 1` (`logs/stage22_rs1962_interval.log`). **Not** used in `B22-FJ (39, 17, 14)`.
- **No external novelty/priority claim yet**: Pending Claude/Astra audit and literature confirmation.
