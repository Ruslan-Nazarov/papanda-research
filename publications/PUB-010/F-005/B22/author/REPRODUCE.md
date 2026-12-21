# Reproduction Instructions (`B22-FJ (39, 17, 14)`)

All checks run on standard Linux with `gcc` and `python3` (stdlib only, no paid APIs, < 45 s total):

```bash
# 1. Exact Fraction identities & mod-9 geometry sanity check (< 1 s)
python3 code/stage26_vacuity_and_sanity.py

# 2. Independent Decimal(40) verification of all 530 n_3=4 witnesses (~12 s)
python3 code/stage23_verify_b23_independent.py   # expects logs/stage23_witnesses_17g.json path adjustment if run standalone

# 3. Exact Decimal(40) verification of all 8 n_3<=3 partitions (1,554 checks, ~30 s)
python3 code/stage24_verify_n3_le3_all.py

# 4. Optional: recompile & re-run C99 certifier (~2.5 s)
gcc -O2 -frounding-math -fno-fast-math -Wall -Wextra code/stage23_certify_b23_fj.c -lm -o /tmp/b23_cert
/tmp/b23_cert

# 5. Optional: verify SHA-256 manifest
sha256sum -c MANIFEST.sha256
```
