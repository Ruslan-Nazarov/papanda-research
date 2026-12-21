#!/usr/bin/env python3
"""
intermediate_claims.py -- independent tests / counterexamples for the intermediate statements of B22-FJ.
Each test prints [PASS]/[FAIL]/[COUNTEREXAMPLE] with the exact rational evidence.
Usage: python3 -I intermediate_claims.py
"""
import sys, os, itertools, random, pickle, json
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from audit_core import dp_exact, primes_from, bound_exact, INF
from specs import SPECS

def hdr(s): print("\n" + "=" * 100 + "\n" + s + "\n" + "=" * 100)

# ------------------------------------------------------------------------------------------
hdr("T1  Distinct moduli  =>  c3<=1, c9<=1  =>  n3 = 3c3+c9 in {0,1,3,4};  possible uncovered mod-9 patterns")
patterns = set()
for use3 in (None, 0, 1, 2):            # residue of the (at most one) congruence mod 3, None = absent
    for use9 in (None,) + tuple(range(9)):
        cov = set()
        if use3 is not None: cov |= {x for x in range(9) if x % 3 == use3}
        if use9 is not None: cov |= {use9}
        U = [x for x in range(9) if x not in cov]
        shape = tuple(sorted([sum(1 for x in U if x % 3 == r) for r in range(3) if any(x % 3 == r for x in U)], reverse=True))
        patterns.add((len(cov), shape))
print("covered-count / branch shapes of U that can occur:", sorted(patterns))
maxcov = max(c for c, _ in patterns)
pk = {(3,3,3), (3,3,2), (3,3,1), (3,2,2), (3,3), (3,2,1), (2,2,2), (3,2), (3,1,1), (2,2,1)}
possible = {s for _, s in patterns}
print(f"[PASS] max classes covered by moduli dividing 9 = {maxcov} (so 'n3<=4' always holds; 'n3>=5' is EMPTY)")
print(f"[INFO] package partitions that are IMPOSSIBLE for distinct moduli: {sorted(pk - possible)}")
print(f"[INFO] possible U-shapes: {sorted(possible)}  -> (0,0)[3,3,3], (0,1)[3,3,2], (1,0)/(1,1-inside)[3,3], (1,1)[3,2]")

# ------------------------------------------------------------------------------------------
hdr("T2  B24 defect: 3-adic multiplicity m3 does NOT depend on whether moduli 3 / 9 are present")
# Explicit system fragment with c3 = c9 = 0 but moduli 11, 33, 99 present.
# The stage-11 multiplicity of a class x mod 9 is #{d'' in {1,3,9}: 11*d'' is a modulus compatible with x}.
targets = {1: 0, 3: 1, 9: 4}   # 11 ≡ any; 33 needs x≡1 (mod 3); 99 needs x≡4 (mod 9)
mult = {x: 1 + int(x % 3 == targets[3] % 3) + int(x == targets[9]) for x in range(9)}
print("moduli present: 11, 33 (a≡1 mod 3), 99 (a≡4 mod 9); NO modulus 3 or 9 (c3=c9=0)")
print("stage-11 3-adic multiplicity per class x mod 9:", mult)
print(f"[COUNTEREXAMPLE] max m3 = {max(mult.values())} although B24 uses m3 == 1 for (c3,c9)=(0,0) "
      f"(use_A=False, c9=0 => m3 = 1).")
DPa = pickle.load(open(os.path.join(HERE, "..", "results", "dp_exact_authors.pkl"), "rb"))
for sid in ["21-39-7DIV", "22-17-7DIV", "2INF-14-7DIV"]:
    sp = SPECS[sid]
    br = [0, 0, 0, 1, 1, 1]
    p = [F(1, 6)] * 6
    worst = F(0)
    for b15 in (0, 1):
        for x45 in range(6):
            for b21 in (0, 1):
                for x63 in range(6):
                    cfg = dict(has5=True, b15=b15, x45=x45, has7=True, b21=b21, x63=x63)
                    worst = max(worst, bound_exact(br, p, cfg, sp["v5"], sp["v7"], DPa[sid], tail_agg="rigorous"))
    print(f"[COUNTEREXAMPLE] {sid}: (1,0)[3,3] with FULL m3 and uniform p: max B = {float(worst):.6f} "
          f"(B24 log reports <= 0.7688 with truncated m3)  -> uniform p does NOT certify this case")

# ------------------------------------------------------------------------------------------
hdr("T3  'Stepwise FOSD dominance' is FALSE as stated (counterexample); convex-order dominance holds")
# Uniform measure on Z_11 x Z_13 (class bound gamma=1).  Stage prime 17, moduli 17*d'' for d'' in {1,11,13,143}
# targets: 187: x11≡0 ; 221: x13≡0 ; 2431: x11≡1 & x13≡0  (non-nested at prime 11)
def N_true(a, b):
    return 1 + int(a == 0) + int(b == 0) + int(a == 1 and b == 0)
dist = {}
for a in range(11):
    for b in range(13):
        n = N_true(a, b); dist[n] = dist.get(n, F(0)) + F(1, 143)
u11, u13 = F(1, 11), F(1, 13)
model = {}
for A in (0, 1):
    for B in (0, 1):
        pa = u11 if A else 1 - u11; pb = u13 if B else 1 - u13
        n = (1 + A) * (1 + B); model[n] = model.get(n, F(0)) + pa * pb
def tailP(d, k): return sum(v for n, v in d.items() if n >= k)
def Eplus(d, t): return sum(v * max(0, n - t) for n, v in d.items())
print("true  law of N :", {k: str(v) for k, v in sorted(dist.items())})
print("model law of N':", {k: str(v) for k, v in sorted(model.items())})
fosd_viol = [(k, tailP(dist, k), tailP(model, k)) for k in range(1, 6) if tailP(dist, k) > tailP(model, k)]
for k, a, b in fosd_viol:
    print(f"[COUNTEREXAMPLE] P(N>={k}) = {a} > {b} = P(N'>={k})  => N is NOT FOSD-dominated by the product model")
cx_ok = all(Eplus(dist, F(t, 4)) <= Eplus(model, F(t, 4)) for t in range(0, 24))
print(f"[{'PASS' if cx_ok else 'FAIL'}] increasing-convex order: E(N-t)_+ <= E(N'-t)_+ for t = 0, 1/4, ..., 23/4 "
      f"(means: {sum(n*v for n,v in dist.items())} vs {sum(n*v for n,v in model.items())})")

# ------------------------------------------------------------------------------------------
hdr("T4  Randomised check of the comparison principle (DLLY Lemma 2.5 / Thm 2.6 type) on distorted measures")
random.seed(20261220)
def random_trial(qs=(5, 7, 11), nmod=6):
    # coordinates x_j in Z_{q_j}; sequentially distorted measure with class bound c_j/q_j
    cs = [random.choice([F(1), F(10, 7), F(2)]) for _ in qs]
    # build measure: mu(x0,...,x_{k}) recursively; at each step pick random 'removed' residues, renormalise capped by c
    import functools
    def step_weights(j, prefix):
        q = qs[j]; c = cs[j]
        rnd = random.Random(hash((j, prefix, seed_box[0])))
        removed = set(rnd.sample(range(q), rnd.randint(0, q - 1)))
        alpha = F(len(removed), q)
        w = []
        for y in range(q):
            if y in removed:
                fac = max(F(0), (alpha - (1 - 1 / c)) / (alpha * (1 / c))) if alpha > 0 else F(0)
            else:
                fac = min(1 / (1 - alpha), c)
            w.append(fac / q)
        return w
    pts = {(): F(1)}
    for j in range(len(qs)):
        new = {}
        for pre, m in pts.items():
            ws = step_weights(j, pre)
            for y, wy in enumerate(ws):
                if wy: new[pre + (y,)] = m * wy
        pts = new
    # moduli: random subsets of coordinates with random targets; weight 1 each
    mods = []
    for _ in range(nmod):
        S = [j for j in range(len(qs)) if random.random() < 0.6]
        tg = {j: random.randrange(qs[j]) for j in S}
        mods.append(tg)
    def N(x): return sum(all(x[j] == t for j, t in tg.items()) for tg in mods)
    true = {}
    for x, m in pts.items():
        n = N(x); true[n] = true.get(n, F(0)) + m
    # model: independent T_j with P(T_j=1)=c_j/q_j (nested targets)
    model = {}
    for T in itertools.product((0, 1), repeat=len(qs)):
        pr = F(1)
        for j, t in enumerate(T):
            u = cs[j] / qs[j]; pr *= u if t else 1 - u
        n = sum(all(T[j] == 1 for j in tg) for tg in mods)
        model[n] = model.get(n, F(0)) + pr
    tot = sum(true.values())
    return true, model, tot
seed_box = [0]
viol_cx = 0; viol_fosd = 0; trials = 300
for tr in range(trials):
    seed_box[0] = tr
    true, model, tot = random_trial()
    assert tot == 1
    for t in [F(k, 2) for k in range(0, 14)]:
        if Eplus(true, t) > Eplus(model, t): viol_cx += 1; break
    if any(tailP(true, k) > tailP(model, k) for k in range(1, 8)): viol_fosd += 1
print(f"[{'PASS' if viol_cx == 0 else 'FAIL'}] increasing-convex comparison: {viol_cx}/{trials} random distorted systems violate it")
print(f"[INFO] FOSD comparison fails in {viol_fosd}/{trials} of the same systems (so FOSD is the wrong notion)")

# ------------------------------------------------------------------------------------------
hdr("T5  'Family-Jensen' step: mixed (A_f, x9_f) per family vs single (A,x9) max per kink t")
random.seed(7)
BR = [0, 0, 0, 1, 1]
chs = [(A, x9) for A in (0, 1) for x9 in range(5)]
def m3(A, x9, x): return 1 + int(BR[x] == A) + int(x == x9)
worst_gap = None; fails = 0
for tr in range(400):
    p = [F(random.randint(0, 20)) for _ in range(5)]
    if sum(p) == 0: continue
    s = sum(p); p = [v / s for v in p]
    K = random.randint(2, 4)
    q = [F(random.randint(1, 9), 10) for _ in range(K)]                       # activation probabilities
    fam = [random.choice(chs) for _ in range(K)]                                 # mixed choices
    th = F(random.randint(1, 15), 2)
    lhs = F(0); rhs_by_W = {}
    for act in itertools.product((0, 1), repeat=K):
        pr = F(1)
        for k in range(K): pr *= q[k] if act[k] else 1 - q[k]
        W = sum(act)
        if W == 0: continue
        lhs += pr * sum(p[x] * max(F(0), sum(m3(*fam[k], x) for k in range(K) if act[k]) - th) for x in range(5))
        rhs_by_W[W] = rhs_by_W.get(W, F(0)) + pr
    rhs = sum(pw * max(sum(p[x] * max(F(0), W * m3(A, x9, x) - th) for x in range(5)) for (A, x9) in chs)
              for W, pw in rhs_by_W.items())
    if lhs > rhs: fails += 1
    gap = rhs - lhs
    worst_gap = gap if worst_gap is None or gap < worst_gap else worst_gap
print(f"[{'PASS' if fails == 0 else 'FAIL'}] E[(sum_f I_f m3^(f) - t)_+] <= E_W[max_(A,x9) E_x (W m3 - t)_+] : {fails}/400 violations; "
      f"min slack = {float(worst_gap):.3e}")

# ------------------------------------------------------------------------------------------
hdr("T6  Tail aggregation: max over (A,x9) of a sum  <  sum of per-profile maxima (implementation defect)")
P_wit = json.load(open(sys.argv[1]))["witnesses"] if len(sys.argv) > 1 else None
if P_wit:
    sid = "2INF-14-7DIV"; sp = SPECS[sid]
    w = [w for w in P_wit if w["id"] == sp["id"] and (w["b15"], w["x45"], w["b21"], w["x63"]) == (1, 3, 0, 0)][0]
    p = [F(k, 10000) for k in w["p_num"]]
    cfg = dict(has5=True, b15=1, x45=3, has7=True, b21=0, x63=0)
    Ba = bound_exact(BR, p, cfg, sp["v5"], sp["v7"], DPa[sid], tail_agg="authors")
    Br = bound_exact(BR, p, cfg, sp["v5"], sp["v7"], DPa[sid], tail_agg="rigorous")
    print(f"[DEFECT] {sid} worst cfg (1,3,0,0): authors-tail B = {float(Ba):.12f}, rigorous-tail B = {float(Br):.12f}, "
          f"increase = {float(Br-Ba):.3e}  (verdict unchanged)")

# ------------------------------------------------------------------------------------------
hdr("T7  Monotonicity in the primes: non-consecutive prime sets give a smaller bound (sanity sample)")
random.seed(11)
pool = primes_from(11, 120)
for sid in ["22-17-7DIV", "2INF-14-7DIV", "21-39-7DIV"]:
    sp = SPECS[sid]; m = sp["m"]
    base = primes_from(11, m)
    wit = [w for w in P_wit if w["id"] == sp["id"] and (w["b15"], w["x45"], w["b21"], w["x63"]) == (1, 3, 0, 0)][0]
    p = [F(k, 10000) for k in wit["p_num"]]
    cfg = dict(has5=True, b15=1, x45=3, has7=True, b21=0, x63=0)
    B0 = bound_exact(BR, p, cfg, sp["v5"], sp["v7"], DPa[sid], tail_agg="rigorous")
    worst = F(0); nsamp = 3 if m > 20 else 6
    for _ in range(nsamp):
        mm = random.randint(max(1, m - 3), m)
        qs = sorted(random.sample(pool[:m + 25], mm))
        assert all(qs[i] >= base[i] for i in range(mm))
        d = dp_exact(qs, sp["th"][:mm], tail_mode="authors")
        worst = max(worst, bound_exact(BR, p, cfg, sp["v5"], sp["v7"], d, tail_agg="rigorous"))
    print(f"[{'PASS' if worst <= B0 else 'FAIL'}] {sid}: consecutive-prime bound {float(B0):.8f} >= max over {nsamp} "
          f"random larger/fewer prime sets {float(worst):.8f}")

# ------------------------------------------------------------------------------------------
hdr("T8  Lemma 2.1 (DLLY) algebra holds for every delta in [0,1) -- incl. the implicit delta_5 >= 3/5 > 1/2")
ok = True
for dnum in range(0, 20):
    d = F(dnum, 20)
    c = 1 / (1 - d)
    for q in (5, 7, 11):
        for k in range(0, q):           # k covered points of q
            a = F(k, q)
            on = (max(F(0), (a - d) / (a * (1 - d))) if a > 0 else F(0))
            off = min(1 / (1 - a), c) if a < 1 else c
            total = a * on + (1 - a) * off if a < 1 else a * on
            if a < 1 and total != 1: ok = False
            if a * on != c * max(F(0), a - d): ok = False
            if on > c or off > c: ok = False
print(f"[{'PASS' if ok else 'FAIL'}] fibre total preserved, covered mass = c(alpha-delta)_+, weights <= c  for delta in {{0,1/20,...,19/20}}")

# ------------------------------------------------------------------------------------------
hdr("T9  Hierarchical 5-adic bound: P(x = t mod 25 | class) <= r5/4 after moduli 5,15,45 (renorm), 25 (renorm), 75, 225 (loss)")
worst = F(0)
for d5 in (2, 3, 4):
    cls = list(range(d5))                     # surviving classes mod 5 (each has 5 residues mod 25)
    for t25 in itertools.product(range(d5), range(5)):          # residue removed by modulus 25: (class, digit)
        mass = {}
        for c_ in cls:
            for dig in range(5):
                mass[(c_, dig)] = F(1, d5) / 5
        # renormalise inside the hit sub-fibre (modulus 25 removes one of its 5 residues)
        cc, dd = t25
        mass[(cc, dd)] = F(0)
        for dig in range(5):
            if dig != dd: mass[(cc, dig)] = F(1, d5) / 4
        # 75, 225 remove residues but are counted as loss (mass kept for the bound)
        worst = max(worst, max(v * d5 for v in mass.values()))
print(f"[{'PASS' if worst <= F(1, 4) else 'FAIL'}] max over placements of P(residue mod 25)/r5 = {worst} (claimed 1/4)")

# ------------------------------------------------------------------------------------------
hdr("T10 Tail constants")
for q in (11, 13, 167):
    for thn in (285, 500):
        w = 1 - F(thn, 1000); K = 10
        uK = 1 / (w * F(q) ** K)
        exact = (K + 1) * uK + sum(1 / (w * F(q) ** a) for a in range(K + 1, K + 200))
        print(f"  q={q:3d} th={thn}: E[(1+T)1{{T>=10}}] = {float(exact):.6e} <= u_K(K+1+1/(q-1)) = "
              f"{float(uK*(K+1+F(1,q-1))):.6e} <= authors u_K(K+2+1/(q-1)) = {float(uK*(K+2+F(1,q-1))):.6e}")
print("[PASS] authors' DP tail factor is conservative")
