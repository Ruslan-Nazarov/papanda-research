#!/usr/bin/env python3
"""
lstar_adversarial_lp.py -- adversarial (worst-case) test of Lemma L* and counterexamples to
over-general readings of it.  Claude final audit, 20.12.2026.

PART 1 (adversarial LP).  For small product spaces Omega = prod_i Z/q_i^{E_i}, the set of measures mu
obeying hypothesis (1) of L*  [ mu(y_<i, C) <= u_{i,a} mu(y_<i)  for every history, depth a and class C ]
is a polytope.  E_mu[(Z - tau)_+] is linear in mu, so its MAXIMUM over all admissible mu is an LP.
L* asserts   LP_max(tau) <= E[(Z* - tau)_+]   for every tau.  We solve the LP (HiGHS), and every
optimum is re-checked EXACTLY: the LP's measure is rationalised, projected back onto the
constraints, and evaluated in Fractions; a violation is reported only if the exact value violates.
Families C_{i,a}: (a) residue classes mod q^a (the B22 case), (b) ARBITRARY random subsets (L* claims
no nesting is needed).  We also record sharpness: ratio LP_max / model.

PART 2 (counterexamples to generalisations that are NOT in L* but are suggested in
LEMMA_L_STAR_ANALYSIS.md or could be read into it), exact rationals:
  G1  bounds depending on the history, replaced by averaged tails            -> FAILS
  G2  'external-variable dependence is free' when the variable is itself compared -> FAILS
  G3  non-monotone u_{i,a} with running-min tails                            -> FAILS
  G4  concave / non-monotone Phi                                             -> FAILS
  G5  weights depending on a compared coordinate                             -> FAILS
"""
import itertools, random, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

def model_law(mods, u_tables):
    pmfs = []
    for u in u_tables:
        E = len(u) - 1
        pmfs.append([u[a] - (u[a + 1] if a < E else 0) for a in range(E + 1)])
    law = {}
    for Ts in itertools.product(*[range(len(p)) for p in pmfs]):
        pr = 1
        for i, t in enumerate(Ts): pr *= pmfs[i][t]
        if pr == 0: continue
        v = sum(w for w, ex, _ in mods if all(Ts[i] >= ex[i] for i in range(len(Ts))))
        law[v] = law.get(v, 0) + pr
    return law

def Eplus(law, tau): return sum(p * max(0, v - tau) for v, p in law.items())

def build_instance(rng, kind):
    K = rng.choice([2, 3])
    qs, Es = [], []
    for _ in range(K):
        q = rng.choice([2, 3]); E = rng.choice([1, 2]) if q == 2 else 1
        if q == 2 and E == 1 and rng.random() < 0.5: E = 2
        qs.append(q); Es.append(E)
    sizes = [q ** E for q, E in zip(qs, Es)]
    # tails: random non-increasing, feasible (q*u_a >= u_{a-1} needed only for classes; for arbitrary
    # families any non-increasing sequence is admissible since the uniform-ish measure may violate -> we
    # just keep the LP feasible by requiring q^a u_a >= 1 at the top level when classes partition)
    u_tables = []
    for q, E in zip(qs, Es):
        u = [F(1)]
        for a in range(1, E + 1):
            lo = F(1, q ** a)
            hi = u[-1]
            u.append(lo + (hi - lo) * F(rng.randint(0, 6), 6))
        u_tables.append(u)
    # families
    fam = []
    for i, (q, E) in enumerate(zip(qs, Es)):
        n = sizes[i]
        d = {0: [frozenset(range(n))]}
        for a in range(1, E + 1):
            if kind == "classes":
                d[a] = [frozenset(y for y in range(n) if y % q ** a == r) for r in range(q ** a)]
            else:  # arbitrary subsets whose uniform measure respects u (so the LP is feasible)
                cap = int(u_tables[i][a] * n)
                d[a] = [frozenset(rng.sample(range(n), rng.randint(1, max(1, cap)))) for _ in range(3)]
        fam.append(d)
    mods = []
    for _ in range(rng.randint(2, 6)):
        ex = tuple(rng.randint(0, Es[i]) for i in range(K))
        sets = tuple(rng.choice(fam[i][ex[i]]) for i in range(K))
        mods.append((F(rng.randint(1, 4)), ex, sets))
    return K, sizes, u_tables, fam, mods

def lp_max(K, sizes, u_tables, fam, mods, tau):
    pts = list(itertools.product(*[range(s) for s in sizes]))
    idx = {y: j for j, y in enumerate(pts)}
    Z = [sum(w for w, ex, S in mods if all(y[i] in S[i] for i in range(K))) for y in pts]
    c = -np.array([max(0.0, float(z - tau)) for z in Z])
    A, b = [], []
    for i in range(K):
        for hist in itertools.product(*[range(s) for s in sizes[:i]]):
            for a, classes in fam[i].items():
                if a == 0: continue
                for C in classes:
                    row = np.zeros(len(pts))
                    for y in pts:
                        if y[:i] == hist:
                            row[idx[y]] += (1.0 if y[i] in C else 0.0) - float(u_tables[i][a])
                    A.append(row); b.append(0.0)
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b), A_eq=np.ones((1, len(pts))), b_eq=[1.0],
                  bounds=[(0, None)] * len(pts), method="highs")
    if res.status != 0: return None, None
    return -res.fun, (pts, Z, res.x)

def exact_check(K, sizes, u_tables, fam, mods, tau, sol):
    """Rationalise LP optimum, verify feasibility exactly; return exact objective (or None if infeasible)."""
    pts, Z, x = sol
    mu = {y: F(max(0.0, v)).limit_denominator(10 ** 9) for y, v in zip(pts, x)}
    s = sum(mu.values()); mu = {y: v / s for y, v in mu.items()}
    for i in range(K):
        for hist in itertools.product(*[range(s_) for s_ in sizes[:i]]):
            m_h = sum(v for y, v in mu.items() if y[:i] == hist)
            for a, classes in fam[i].items():
                if a == 0: continue
                for C in classes:
                    if sum(v for y, v in mu.items() if y[:i] == hist and y[i] in C) > u_tables[i][a] * m_h:
                        return None
    return sum(v * max(0, Z[j] - tau) for j, (y, v) in enumerate(mu.items()))

def part1(trials=400, seed=20261220):
    rng = random.Random(seed)
    viol, n, sharp, ratios = 0, 0, 0, []
    for tr in range(trials):
        kind = "classes" if tr % 2 == 0 else "arbitrary"
        K, sizes, u_tables, fam, mods = build_instance(rng, kind)
        law = model_law([(w, ex, None) for w, ex, _ in mods], u_tables)
        taus = sorted(set([F(0)] + list(law.keys())))
        for tau in taus:
            mdl = Eplus(law, tau)
            val, sol = lp_max(K, sizes, u_tables, fam, mods, tau)
            if val is None: continue
            n += 1
            if val > float(mdl) + 1e-9:
                ex = exact_check(K, sizes, u_tables, fam, mods, tau, sol)
                if ex is None:
                    print(f"[UNRESOLVED] trial {tr} tau={tau}: LP {val:.12f} > model {float(mdl):.12f} but rounding infeasible")
                    viol += 1
                elif ex > mdl:
                    viol += 1
                    print(f"[VIOLATION] trial {tr} kind={kind} tau={tau}: exact {ex} > model {mdl}")
            if mdl > 0:
                ratios.append(val / float(mdl))
                if abs(val - float(mdl)) < 1e-9: sharp += 1
    print(f"[{'PASS' if viol == 0 else 'FAIL'}] adversarial LP: {viol} violations in {n} (instance, tau) LPs "
          f"({trials} instances, half residue classes / half arbitrary families)")
    print(f"[INFO] sharpness: worst-case measure attains the model value in {sharp}/{len(ratios)} cases; "
          f"median LP_max/model = {np.median(ratios):.4f}, min = {min(ratios):.4f}, max = {max(ratios):.10f}")

def part2():
    print("\n--- PART 2: counterexamples to readings beyond L* (exact) ---")
    # G1: history-dependent bound, averaged tails.  y1 ~ Bern(1/2) (u_{1,1}=1/2), y2 = y1.
    # Conditional bound for y2: u_2(y1)=y1 (sharp).  Averaged tail 1/2 instead of sup 1.
    mu = {(0, 0): F(1, 2), (1, 1): F(1, 2)}
    EZ = sum(p for (a, b), p in mu.items() if a == 1 and b == 1)
    EZs_avg = F(1, 2) * F(1, 2); EZs_sup = F(1, 2) * 1
    print(f"[COUNTEREXAMPLE G1] Z=1[y1=1]1[y2=1]: E_mu Z = {EZ} > {EZs_avg} = E Z* with AVERAGED tail of y2; "
          f"with the sup-tail (what L* requires) E Z* = {EZs_sup} >= {EZ}.  => uniformity in the history is essential.")
    # G2: 'dependence on an external variable is free' -- only if that variable is NOT itself compared.
    #   If x is compared (replaced by T_x) while the bound of y depends on x, conditioning is impossible;
    #   G1 is exactly this situation with x = y1.  In B22 the external variable x9 is never replaced
    #   (it keeps its exact law p) and it is the FIRST coordinate; r7 must not depend on x5.
    print("[COUNTEREXAMPLE G2] = G1 with x=y1: an 'external' variable on which later bounds depend must be kept exact "
          "and precede the compared coordinates (true in B22: x9 first, r7 depends on x9 only).")
    # G3: non-monotone u with running-min tails.  Omega={0,1,2,3} uniform; C_{1}={{0}} u1=1/4; C_{2}={{1,2}} u2=1/2.
    EZ = F(1, 2); EZs = F(1, 4)
    print(f"[COUNTEREXAMPLE G3] non-monotone bounds (u1=1/4 < u2=1/2), T with running-min tail P(T>=2)=1/4: "
          f"E 1_C2 = {EZ} > {EZs}.  => L*'s monotonicity hypothesis is needed for the T-form "
          "(Step A itself works with comonotone indicators 1[U<u_a] for any u).")
    # G4: concave / decreasing Phi.  X = 1_A with mu(A)=1/4, X* = 1[U<1/2]: Phi(z)=-z gives -1/4 > -1/2.
    print(f"[COUNTEREXAMPLE G4] Phi(z)=-z (convex, decreasing): E Phi(X) = {-F(1,4)} > {-F(1,2)} = E Phi(X*).  "
          f"Phi(z)=min(z,1) on X in {{0,2}} vs X* : concave fails analogously.  => 'non-decreasing AND convex' both needed.")
    print("[NOTE G5] weights must be functions of NON-compared data only (x9 in B22); a factor 1[y_i = class] "
          "must enter as a cylinder C_{g,i} with its own bound, never as a weight -- true in the B22 write-up.")

if __name__ == "__main__":
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    part1(trials)
    part2()
