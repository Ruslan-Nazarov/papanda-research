#!/usr/bin/env python3
"""Quantify the tail-aggregation defect: authors' single max vs per-profile max (rigorous)."""
import sys, os, json, pickle
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as F
from audit_core import bound_exact
from specs import SPECS
DP = pickle.load(open(os.path.join(HERE, "..", "results", "dp_exact_authors.pkl"), "rb"))
BYID = {sp["id"]: k for k, sp in SPECS.items()}
data = json.load(open(sys.argv[1]))
agg = {}
for w in data["witnesses"]:
    sid = BYID[w["id"]]; sp = SPECS[sid]
    p = [F(k, 10000) for k in w["p_num"]]
    cfg = dict(has5=True, b15=w["b15"], x45=w["x45"], has7=(sp["v7"] != 0), b21=w["b21"], x63=w["x63"])
    Ba = bound_exact([0,0,0,1,1], p, cfg, sp["v5"], sp["v7"], DP[sid], tail_agg="authors")
    Br = bound_exact([0,0,0,1,1], p, cfg, sp["v5"], sp["v7"], DP[sid], tail_agg="rigorous")
    a = agg.setdefault(sid, dict(maxd=F(0), maxBr=F(0), fails=0, n=0, nd=0))
    a["n"] += 1; a["maxd"] = max(a["maxd"], Br - Ba); a["maxBr"] = max(a["maxBr"], Br)
    a["nd"] += int(Br > Ba); a["fails"] += int(Br >= 1)
for sid, a in agg.items():
    print(f"{sid:14s} n={a['n']:3d} configs where rigorous>authors: {a['nd']:3d}  max increase={float(a['maxd']):.3e}  "
          f"max_B(rigorous tail)={float(a['maxBr']):.10f} fails={a['fails']}")
