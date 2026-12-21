#!/usr/bin/env python3
"""Exact-rational re-verification of all exported witnesses (authors' JSON).
Usage: verify_witnesses_exact.py <witness_json> [authors|tight]"""
import sys, os, json, pickle, time
from multiprocessing import Pool
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as F
from audit_core import bound_exact, INF
from specs import SPECS
BYID = {sp["id"]: k for k, sp in SPECS.items()}
mode = sys.argv[2] if len(sys.argv) > 2 else "authors"
DP = pickle.load(open(os.path.join(HERE, "..", "results", f"dp_exact_{mode}.pkl"), "rb"))
BR = [0, 0, 0, 1, 1]
def job(w):
    sid = BYID[w["id"]]; sp = SPECS[sid]
    assert w["th_vec"] == sp["th"] and w["m"] == sp["m"] and w["v5_max"] in (1, 2, 99) and w["v7_max"] in (0, 99)
    v5 = sp["v5"]; v7 = sp["v7"]
    p = [F(k, 10000) for k in w["p_num"]]
    assert sum(p) == 1 and min(p) >= 0
    cfg = dict(has5=True, b15=w["b15"], x45=w["x45"], has7=(v7 != 0), b21=w["b21"], x63=w["x63"])
    B = bound_exact(BR, p, cfg, v5, v7, DP[sid])
    return sid, (w["b15"], w["x45"], w["b21"], w["x63"]), B, w["c_ub"]
if __name__ == "__main__":
    data = json.load(open(sys.argv[1]))
    t0 = time.time()
    with Pool(2) as pool:
        out = pool.map(job, data["witnesses"], chunksize=4)
    agg = {}
    rows = []
    for sid, cfg, B, cub in out:
        a = agg.setdefault(sid, dict(n=0, fails=0, maxB=F(0), worst=None, maxdiff=-1.0))
        a["n"] += 1
        if B >= 1: a["fails"] += 1
        if B > a["maxB"]: a["maxB"], a["worst"] = B, cfg
        a["maxdiff"] = max(a["maxdiff"], float(B) - cub)
        rows.append((sid, cfg, B))
    print(f"=== exact-rational witness verification (tail convention: {mode}) — {len(out)} witnesses, {time.time()-t0:.0f}s ===")
    for sid in SPECS:
        if sid in agg:
            a = agg[sid]
            tag = "PASS" if a["fails"] == 0 else "FAIL"
            print(f"[{tag}] {sid:14s} n={a['n']:3d} fails={a['fails']:2d} max_B={float(a['maxB']):.10f} worst={a['worst']} "
                  f"max(B_exact - c_ub_authors)={a['maxdiff']:+.3e}  1-max_B={float(1-a['maxB']):.6e}")
    pickle.dump(rows, open(os.path.join(HERE, "..", "results", f"witness_exact_{mode}.pkl"), "wb"))
    # exact certified margins as rationals (upper bound printed as decimal rounded up)
    for sid in SPECS:
        if sid in agg:
            mb = agg[sid]["maxB"]
            print(f"  {sid:14s} max_B (rational) num/den digits = {len(str(mb.numerator))}/{len(str(mb.denominator))}")
