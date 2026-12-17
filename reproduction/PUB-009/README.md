# PUB-009 — finite-horizon residual-width checks

```sh
python3 reproduction/PUB-009/verify.py
```

Python standard library only; assertions enabled. Exact finite test suite and targeted numerical information on the asymptotic bases. [Historical log](verify.log), [independent replay](replay.log): 1,142 checks, 0 failures. Finite checks test specific cases and identities; they do not constitute a proof of universal statements. See the analytical proofs in the paper. The finite-horizon width is not a universal lower bound on arbitrary algorithms, and the exact variable-multiplier limit remains open.
