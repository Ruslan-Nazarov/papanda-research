#!/usr/bin/env python3
"""Compare the auditor's exact DP (authors' tail convention) with the authors' Decimal(40) DP, componentwise."""
import sys, os, pickle
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
pkg = sys.argv[1]  # path to the unpacked author package code/ dir
sys.path.insert(0, pkg)
import importlib.util
spec = importlib.util.spec_from_file_location("authV", os.path.join(pkg, "stage23_verify_b23_independent.py"))
V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
from specs import SPECS
from fractions import Fraction as F
from decimal import Decimal
mine = pickle.load(open(os.path.join(HERE, "..", "results", "dp_exact_authors.pkl"), "rb"))
worst = 0
for sid, sp in SPECS.items():
    L1, lin, D2, Cq = V.run_dp_dec(sp["m"], sp["th"])
    d = mine[sid]
    e0 = abs(Decimal(d["W0"].numerator) / Decimal(d["W0"].denominator) - (L1 + lin))
    eD = max(abs(Decimal(d["D2"][t].numerator) / Decimal(d["D2"][t].denominator) - D2[t]) for t in range(1, 144))
    eC = abs(Decimal(d["Cq"].numerator) / Decimal(d["Cq"].denominator) - Cq)
    worst = max(worst, e0, eD, eC)
    print(f"{sid:14s} |W0-(L1+lin)|={float(e0):.2e}  max_t|D2|diff={float(eD):.2e}  |Cq diff|={float(eC):.2e}")
print("WORST componentwise difference:", float(worst))
