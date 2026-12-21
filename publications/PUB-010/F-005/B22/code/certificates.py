#!/usr/bin/env python3
"""Emit exact-rational certificates (worst configuration per claim, rigorous tail) and upward-rounded decimals."""
import sys, os, pickle, json
from fractions import Fraction as F
from decimal import Decimal, getcontext, ROUND_CEILING
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
out = pickle.load(open(os.path.join(HERE, "..", "results", "full_config_sweep_rigorous.pkl"), "rb"))
getcontext().prec = 60
best = {}
for sid, pname, cfg, B in out:
    k = sid
    if k not in best or B > best[k][2]:
        best[k] = (pname, cfg, B)
cert = {}
print(f"{'spec':14s} {'#cfgs':>6s} {'max B (rounded UP, 15 d.p.)':>30s} {'margin 1-B (rounded DOWN)':>28s}  worst partition / cfg")
for sid in ["21-39-7DIV","21-39-NO7","22-17-7DIV","22-17-NO7","2INF-14-7DIV","2INF-14-NO7"]:
    pname, cfg, B = best[sid]
    n = sum(1 for r in out if r[0] == sid)
    up = (Decimal(B.numerator) / Decimal(B.denominator)).quantize(Decimal("1e-15"), rounding=ROUND_CEILING)
    mg = (Decimal(1) - up)
    print(f"{sid:14s} {n:6d} {str(up):>30s} {str(mg):>28s}  {pname} {cfg}")
    cert[sid] = dict(n_configs=n, worst_partition=pname, worst_cfg=[None if v is None else v for v in cfg],
                     max_B_upper_15dp=str(up), max_B_numerator=str(B.numerator), max_B_denominator=str(B.denominator),
                     all_below_one=all(r[3] < 1 for r in out if r[0] == sid))
json.dump(cert, open(os.path.join(HERE, "..", "results", "certificates_exact.json"), "w"), indent=1)
print("written results/certificates_exact.json")
