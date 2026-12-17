# PUB-008 — operator and frame tests

```sh
python3 -m pip install numpy
python3 reproduction/PUB-008/paper_b_verify.py
```

Use ordinary Python with assertions enabled. NumPy is required. The standalone verifier is the preserved author-review v1.2 script (its header is older than its corrected component counts). [Original log](paper_b_verify.log) and [independent replay](replay.log) are retained verbatim. Part 3 uses exact Fraction arithmetic, including counterexample witnesses and Schur checks. Parts 1–2 exercise numerical norms. **Part 4 is a floating-point budget diagnostic**: selected constants are interval-evaluated but the tail uses W_Q_fast (float64); the remaining cost calculations use floating point. PASS and "strict margin" in the preserved logs mean the numerical assertion passed, not a rigorous certificate. The public v1.3 manuscript states this explicitly. No effective finite-X certificate or global Beal proof follows from the tests. The source proofs appear in the paper.
