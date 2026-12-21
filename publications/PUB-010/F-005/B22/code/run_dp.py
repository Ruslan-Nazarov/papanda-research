#!/usr/bin/env python3
"""Exact-rational DP for every theorem spec; caches results; compares with the authors' Decimal DP."""
import sys, time, pickle, json, os
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from audit_core import dp_exact, primes_from, dp_identity_check
from specs import SPECS
OUT = os.path.join(HERE, "..", "results")
mode = sys.argv[1] if len(sys.argv) > 1 else "tight"
res = {}
for sid, sp in SPECS.items():
    t0 = time.time()
    pr = primes_from(11, sp["m"])
    d = dp_exact(pr, sp["th"], tail_mode=mode)
    res[sid] = d
    print(f"{sid:22s} m={sp['m']:2d} p_max={pr[-1]:3d} W0={float(d['W0']):.12e} sumD2={float(sum(d['D2'])):.12e} "
          f"Cq={float(d['Cq']):.12e} states={d['nstates_last']} ({time.time()-t0:.1f}s)", flush=True)
pickle.dump(res, open(os.path.join(OUT, f"dp_exact_{mode}.pkl"), "wb"))
# identity check (float) for the three main 7DIV specs
for sid in ["21-39-7DIV", "22-17-7DIV", "2INF-14-7DIV"]:
    sp = SPECS[sid]
    err = dp_identity_check(primes_from(11, sp["m"]), sp["th"])
    print(f"kink-identity max abs error {sid}: {err:.3e}")
