# Reproduction

Two exact implementations for the group-adversary rows in the preprint. Original group-presentation and independent Hermite-normal-form implementations and their saved results are provided. Both use exhaustive hitting-set search. The 15 recorded rows agree on adversary counts, minima and boundary sizes. The second implementation also checks five small full-class cases; no full-class calculation for d=2, B=6 is claimed.

Run with Python 3 in a separate working directory:

- `python numaddr005_group_adversaries.py` (standard library; prints results).
- `python ed02_recheck.py` (NumPy required; writes ed02/verification_results.json).

The JSON files contain the original outputs, including witnesses in verification_results.json. The run times may differ. The numerical results are computer-assisted, not a human peer review. For the proof, exact statement, and limitations see the preprint.

Code and recorded outputs are made publicly available for inspection and reproduction; no new software license is asserted.
