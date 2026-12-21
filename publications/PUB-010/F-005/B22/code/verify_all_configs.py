#!/usr/bin/env python3
"""Full configuration sweep with the CORRECT 3-adic multiplicity m3 = 1+[br=A]+[x=x9] for every
mod-9 partition that a DISTINCT odd covering with v3(Q)=2 can produce (c3,c9 in {0,1}):
   (1,1) [3,2]   (1,0) or (1,1)-inside [3,3]   (0,1) [3,3,2]   (0,0) [3,3,3]
plus absent / outside-U placements of the moduli 5,15,45,7,21,63.
Witness: the authors' (1,1) witness of the projected configuration, placed on a support S of shape [3,2]
(support-reduction lemma, MATH_RECONSTRUCTION.md sec. 5); every bound is then computed EXACTLY for the
actual configuration (no monotonicity assumption is used for the numbers)."""
import sys, os, json, pickle, time, itertools
from multiprocessing import Pool
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as F
from audit_core import bound_exact
from specs import SPECS
DP = pickle.load(open(os.path.join(HERE, "..", "results", "dp_exact_authors.pkl"), "rb"))
WIT = json.load(open(sys.argv[1]))["witnesses"]
TAIL = sys.argv[2] if len(sys.argv) > 2 else "rigorous"
BYID = {sp["id"]: k for k, sp in SPECS.items()}
W = {}
for w in WIT:
    W[(BYID[w["id"]], w["b15"], w["x45"], w["b21"], w["x63"])] = [F(k, 10000) for k in w["p_num"]]
PARTS = {"(1,1)[3,2]": [0,0,0,1,1], "(1,0)[3,3]": [0,0,0,1,1,1],
         "(0,1)[3,3,2]": [0,0,0,1,1,1,2,2], "(0,0)[3,3,3]": [0,0,0,1,1,1,2,2,2]}
S_IDX = [0, 1, 2, 3, 4]        # support of shape [3,2] inside every partition (classes 0-2 branch 0, 3-4 branch 1)
CLAIM_SPECS = ["21-39-7DIV", "21-39-NO7", "22-17-7DIV", "22-17-NO7", "2INF-14-7DIV", "2INF-14-NO7"]
def proj_b(b):  return b if b in (0, 1) else 0
def proj_x(x):  return x if x in S_IDX else 0
def job(args):
    sid, pname, cfg = args
    sp = SPECS[sid]; br = PARTS[pname]; n = len(br)
    key = (sid, proj_b(cfg["b15"]), proj_x(cfg["x45"]),
           proj_b(cfg["b21"]) if sp["v7"] else 0, proj_x(cfg["x63"]) if sp["v7"] else 0)
    p5 = W[key]
    p = [F(0)] * n
    for i, x in enumerate(S_IDX): p[x] = p5[i]
    B = bound_exact(br, p, cfg, sp["v5"], sp["v7"], DP[sid], tail_agg=TAIL)
    return sid, pname, tuple(cfg.values()), B
if __name__ == "__main__":
    jobs = []
    for sid in CLAIM_SPECS:
        sp = SPECS[sid]
        for pname, br in PARTS.items():
            nb = max(br) + 1; n = len(br)
            bopts = list(range(nb)) + [None]; xopts = list(range(n)) + [None]
            if sp["v7"]:
                it = itertools.product([True, False], bopts, xopts, [True, False], bopts, xopts)
            else:
                it = itertools.product([True, False], bopts, xopts, [False], [None], [None])
            for h5, b15, x45, h7, b21, x63 in it:
                jobs.append((sid, pname, dict(has5=h5, b15=b15, x45=x45, has7=h7, b21=b21, x63=x63)))
    t0 = time.time()
    # Compression is exact: weights outside S vanish, so an external branch or point
    # has precisely the effect of an absent placement on S. Full m3 still ranges
    # over every branch and point in S (additional choices off S are dominated).
    def project(t):
        sid,pname,c=t
        return (sid,c['has5'],c['b15'] if c['b15'] in (0,1) else None,c['x45'] if c['x45'] in S_IDX else None,c['has7'],c['b21'] if c['b21'] in (0,1) else None,c['x63'] if c['x63'] in S_IDX else None)
    uniq = list(dict.fromkeys(project(j) for j in jobs))
    reduced = [(u[0],next(iter(PARTS)),dict(zip(jobs[0][2],u[1:]))) for u in uniq]
    with Pool(4) as pool:
        values = dict(zip(uniq,(r[-1] for r in pool.map(job,reduced,chunksize=12))))
    out = [(j[0],j[1],tuple(j[2].values()),values[project(j)]) for j in jobs]
    print("Effective support configurations", len(uniq))
    agg = {}
    for sid, pname, cfg, B in out:
        a = agg.setdefault((sid, pname), dict(n=0, fails=0, maxB=F(0), worst=None))
        a["n"] += 1
        if B >= 1: a["fails"] += 1
        if B > a["maxB"]: a["maxB"], a["worst"] = B, cfg
    print(f"=== full configuration sweep (tail_agg={TAIL}), exact rationals: {len(out)} configurations, {time.time()-t0:.0f}s ===")
    print("cfg tuple = (has5, b15, x45, has7, b21, x63); None = absent or outside U")
    for (sid, pname), a in agg.items():
        tag = "PASS" if a["fails"] == 0 else "FAIL"
        print(f"[{tag}] {sid:13s} {pname:13s} n={a['n']:5d} fails={a['fails']:3d} max_B={float(a['maxB']):.10f} worst={a['worst']}")
    pickle.dump(out, open(os.path.join(HERE, "..", "results", f"full_config_sweep_{TAIL}.pkl"), "wb"))
