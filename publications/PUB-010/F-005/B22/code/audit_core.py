#!/usr/bin/env python3
"""
audit_core.py  --  Independent re-derivation of the B22-FJ upper bound (Claude audit).

Written from the auditor's own reconstruction of the argument (see
MATH_RECONSTRUCTION.md, section 3), NOT by translating the authors' C/Python.
Every number that enters a verdict is an exact rational (fractions.Fraction);
no floating point is used in any certified quantity.  Floats are used only to
*screen* the inner maxima; the screen is made rigorous by re-evaluating every
near-tie candidate exactly (see `_max_exact`).

Bound being certified (one stage-loss budget of the distortion method):

  B = L5 + L7 + L57 + LP  <  1

  * L5, L7, L57 : first-moment losses at the 5- and 7-stages for moduli
                  3^e*5^b (b>=2, e>=1), 3^e*7^c (c>=2, e>=1), 3^e*5^b*7^c (b,c>=1).
  * LP          : sum over primes q_s >= 11 of  E[(alpha_s - th_s)_+]/(1-th_s),
                  bounded via the comparison model
                  alpha_s <= m3 * (1+T5)(1+T7) * M_s / (q_s-1),
                  M_s = prod_{j<s} (1+T_j),  P(T_j >= a) = u_{j,a} = min(1, 1/((1-th_j) q_j^a)),
                  T5 | x  : P(T5>=b) = r5(x) 4^{-(b-1)},   r5(x) = 1/d5(x),
                  T7 | x  : P(T7>=c) = r7(x) 6^{-(c-1)},   r7(x) = 1/d7(x),
                  and Jensen over the active families (max over (A, x9) per (b,c) and per kink t).
"""
from fractions import Fraction as F
from math import floor
import numpy as np

# ----------------------------------------------------------------------------------
# primes
# ----------------------------------------------------------------------------------
def primes_from(lo, count):
    out, n = [], lo
    while len(out) < count:
        if n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1)):
            out.append(n)
        n += 1
    return out

# ----------------------------------------------------------------------------------
# Exact DP for the large-prime stages
# ----------------------------------------------------------------------------------
def dp_exact(primes, th_vec, CAP=16000, MAX_A=10, XMAX=144, tail_mode="tight"):
    """Return exact rationals W0 (coefficient of X), D2[t] (t=1..XMAX-1), Cq.

    E_{M_s}[ phi_s(X M_s/(q_s-1)) ] summed over s equals, for every integer 1<=X<=XMAX,
        W0_part * X + sum_t D2[t] (X-t)_+        (exact kink identity, M_s <= CAP part)
    plus the overflow part (M_s > CAP or T_j >= MAX_A), bounded linearly by
        X * E[M_s ; overflow] / ((q_s-1) w_s)  and folded into W0.
    Cq = sum_s E[M_s^2] / (4 th_s w_s (q_s-1)^2)  (quadratic bound for X > XMAX).
    tail_mode="tight": E[(1+T)1{T>=K}] <= u_K (K+1+1/(q-1));  "authors": u_K (K+2+1/(q-1)).
    """
    assert len(primes) == len(th_vec)
    states = {1: F(1)}
    W0 = F(0)
    D2 = [F(0)] * XMAX
    Cq = F(0)
    E2 = F(1)          # prod_{j<s} E[(1+T_j)^2]
    over_EM = F(0)     # E[M ; overflow]   (overflow mass treated linearly)
    for q, thn in zip(primes, th_vec):
        th = F(thn, 1000); w = 1 - th; den = q - 1
        assert 0 < th <= F(1, 2)
        # exact tails
        u = [F(1)]
        for a in range(1, MAX_A + 1):
            u.append(min(u[-1], 1 / (w * F(q) ** a)))
        # the closed forms below need u_a = 1/(w q^a) for all a>=1  (true iff w*q >= 1)
        assert w * q >= 1
        ET = 1 / (w * den)                         # sum_{a>=1} u_a
        E2T = F(3 * q - 1) / (w * den * den)       # sum_{a>=1} (2a+1) u_a
        # ---- stage-s loss contributions -------------------------------------------
        Cq += E2 / (4 * th * w * den * den)
        W0 += over_EM / (den * w)
        for M, pr in states.items():
            if M * XMAX * 1 <= th * den:   # g(X)=0 for all X<=XMAX
                continue
            c = F(M, den)
            def g(X):
                v = X * c - th
                return v / w if v > 0 else F(0)
            W0 += pr * g(1)
            xs = th / c                       # kink location X*
            k = floor(xs)
            ts = {1, k - 1, k, k + 1, k + 2}
            for t in ts:
                if 1 <= t <= XMAX - 1:
                    d2 = g(t + 1) + g(t - 1) - 2 * g(t)
                    if d2:
                        D2[t] += pr * d2
        # ---- transition -------------------------------------------------------------
        new = {}
        over_EM = over_EM * (1 + ET)
        uK = u[MAX_A]
        tailfac = (MAX_A + 1 + F(1, den)) if tail_mode == "tight" else (MAX_A + 2 + F(1, den))
        for M, pr in states.items():
            for a in range(MAX_A):
                pa = u[a] - u[a + 1]
                if pa == 0:
                    continue
                nM = M * (1 + a)
                if nM <= CAP:
                    new[nM] = new.get(nM, F(0)) + pr * pa
                else:
                    over_EM += pr * pa * nM
            over_EM += pr * M * uK * tailfac
        states = new
        E2 = E2 * (1 + E2T)
    return {"W0": W0, "D2": D2, "Cq": Cq, "nstates_last": len(states)}


def dp_identity_check(primes, th_vec, CAP=16000, MAX_A=10, XMAX=144):
    """Float check of the kink identity: for every X in 1..XMAX,
       sum_s E[g_{s,M}(X); M<=CAP]  ==  sum_s (L1_s X + sum_t D2_s[t] (X-t)_+)."""
    states = {1: 1.0}
    worst = 0.0
    tot_direct = np.zeros(XMAX + 1); tot_kink = np.zeros(XMAX + 1)
    Xs = np.arange(XMAX + 1, dtype=float)
    for q, thn in zip(primes, th_vec):
        th = thn / 1000; w = 1 - th; den = q - 1
        u = [1.0] + [min(1.0, 1 / (w * q ** a)) for a in range(1, MAX_A + 1)]
        for a in range(1, MAX_A + 1):
            u[a] = min(u[a], u[a - 1])
        for M, pr in states.items():
            gX = np.maximum(0.0, Xs * M / den - th) / w
            tot_direct += pr * gX
            # kink form
            L1 = gX[1]
            d2 = gX[2:] + gX[:-2] - 2 * gX[1:-1]        # t = 1..XMAX-1
            kink = L1 * Xs + np.array([np.sum(d2 * np.maximum(0, X - np.arange(1, XMAX))) for X in Xs])
            kink[0] = 0.0
            tot_kink += pr * kink
        new = {}
        for M, pr in states.items():
            for a in range(MAX_A):
                nM = M * (1 + a)
                if nM <= CAP:
                    new[nM] = new.get(nM, 0.0) + pr * (u[a] - u[a + 1])
        states = new
    return float(np.max(np.abs(tot_direct[1:] - tot_kink[1:])))

# ----------------------------------------------------------------------------------
# small-prime (3,5,7) structure
# ----------------------------------------------------------------------------------
INF = 10 ** 9

def small_prime_tables(branches, cfg, v5, v7, K5cap=7, K7cap=5):
    """branches: list br[x] for classes x in U.  cfg = dict with keys
       has5,b15,x45,has7,b21,x63 (b15/x45/b21/x63 may be None = absent / outside U).
       Returns per-class r5, r7 and depth pmfs P5[x][b], P7[x][c] (b<=K5, c<=K7)
       plus tail probabilities q5[x] = P(T5>=K5+1), q7[x] = P(T7>=K7+1)."""
    n = len(branches)
    K5 = v5 if v5 < INF else K5cap
    K7 = 0 if v7 == 0 else (v7 if v7 < INF else K7cap)
    r5, r7, P5, P7, q5, q7 = [], [], [], [], [], []
    for x in range(n):
        d5 = 5 - int(cfg["has5"]) - int(cfg["b15"] is not None and branches[x] == cfg["b15"]) \
               - int(cfg["x45"] is not None and x == cfg["x45"])
        R5 = F(1, d5)
        tail5 = [R5 / F(4) ** (b - 1) if b >= 1 else F(1) for b in range(K5 + 2)]
        if v5 < INF:
            tail5[K5 + 1] = F(0)
        P5.append([tail5[b] - tail5[b + 1] for b in range(K5 + 1)])
        q5.append(tail5[K5 + 1]); r5.append(R5)
        if v7 == 0:
            r7.append(F(0)); P7.append([F(1)]); q7.append(F(0))
        else:
            d7 = 7 - int(cfg["has7"]) - int(cfg["b21"] is not None and branches[x] == cfg["b21"]) \
                   - int(cfg["x63"] is not None and x == cfg["x63"])
            R7 = F(1, d7)
            tail7 = [R7 / F(6) ** (c - 1) if c >= 1 else F(1) for c in range(K7 + 2)]
            if v7 < INF:
                tail7[K7 + 1] = F(0)
            P7.append([tail7[c] - tail7[c + 1] for c in range(K7 + 1)])
            q7.append(tail7[K7 + 1]); r7.append(R7)
    return r5, r7, P5, P7, q5, q7, K5, K7


def geo_second_moment(A, ratio):
    """E[(A+G)^2], G ~ Geom_0 with P(G>=g)=ratio^g (exact)."""
    r = F(ratio); om = 1 - r
    return A * A + 2 * A * r / om + r * (1 + r) / (om * om)


def _choices(branches):
    nb = max(branches) + 1
    return [(A, x9) for A in range(nb) for x9 in range(len(branches))]


def _max_exact(cands_float, exact_fn, rel=1e-9):
    """Rigorous max: exact evaluation of every candidate within rel of the float max."""
    m = max(cands_float)
    best = None
    for k, v in enumerate(cands_float):
        if v >= m * (1 - rel) - 1e-300:
            e = exact_fn(k)
            if best is None or e > best:
                best = e
    return best if best is not None else F(0)


def bound_exact(branches, p, cfg, v5, v7, dpb, XMAX=144, return_parts=False, tail_agg="authors"):
    """Exact rational upper bound B for one configuration and one witness p (list of Fractions)."""
    n = len(branches)
    nb = max(branches) + 1
    r5, r7, P5, P7, q5, q7, K5, K7 = small_prime_tables(branches, cfg, v5, v7)
    # ---------------- first-moment losses at stages 5, 7 -----------------------------
    def branch_max(vals):
        s = [F(0)] * nb
        for x in range(n):
            s[branches[x]] += vals[x]
        return max(s)
    t5 = [p[x] * r5[x] for x in range(n)]
    t7 = [p[x] * r7[x] for x in range(n)]
    t57 = [p[x] * r5[x] * r7[x] for x in range(n)]
    S5b2 = F(0) if v5 == 1 else (sum(F(1, 4 ** (b - 1)) for b in range(2, v5 + 1)) if v5 < INF else F(1, 3))
    if v7 == 0:
        S7c2 = F(0); S57 = F(0)
    else:
        S7c2 = F(0) if v7 == 1 else (sum(F(1, 6 ** (c - 1)) for c in range(2, v7 + 1)) if v7 < INF else F(1, 5))
        S5 = (sum(F(1, 4 ** (b - 1)) for b in range(1, v5 + 1)) if v5 < INF else F(4, 3))
        S7 = (sum(F(1, 6 ** (c - 1)) for c in range(1, v7 + 1)) if v7 < INF else F(6, 5))
        S57 = S5 * S7
    L5 = (branch_max(t5) + max(t5)) * S5b2
    L7 = (branch_max(t7) + max(t7)) * S7c2
    L57 = (sum(t57) + branch_max(t57) + max(t57)) * S57
    # ---------------- large-prime stages -------------------------------------------
    W = [dpb["W0"]] + [dpb["D2"][t] for t in range(1, XMAX)]
    chs = _choices(branches)
    m3 = np.array([[1 + int(branches[x] == A) + int(x == x9) for x in range(n)] for (A, x9) in chs])
    LP = F(0)
    S_t = [F(0)] * XMAX
    for b in range(K5 + 1):
        for c in range(K7 + 1):
            N = (1 + b) * (1 + c)
            wbc = [p[x] * P5[x][b] * P7[x][c] for x in range(n)]
            if all(v == 0 for v in wbc):
                continue
            wf = np.array([float(v) for v in wbc])
            U = m3 * N                                          # (choices, n)
            for t in range(XMAX):
                if 3 * N <= t:
                    break
                vals = (np.maximum(U - t, 0) * wf).sum(axis=1)
                if vals.max() <= 0:
                    continue
                def ex(k, t=t, U=U, wbc=wbc):
                    return sum(wbc[x] * (int(U[k, x]) - t) for x in range(n) if U[k, x] > t)
                S_t[t] += _max_exact(list(vals), ex)
            # overflow X > XMAX inside the truncated range (never happens for 3*8*6=144, kept for safety)
            if 3 * N > XMAX:
                vals = (np.where(U > XMAX, U.astype(float) ** 2, 0) * wf).sum(axis=1)
                if vals.max() > 0:
                    def ex2(k, U=U, wbc=wbc):
                        return sum(wbc[x] * int(U[k, x]) ** 2 for x in range(n) if U[k, x] > XMAX)
                    LP += dpb["Cq"] * _max_exact(list(vals), ex2)
    for t in range(XMAX):
        if S_t[t]:
            LP += W[t] * S_t[t]
    # ---------------- infinite tails of T5, T7 (quadratic bound) ----------------------
    # tail_agg="authors"  : one max over (A,x9) for the whole tail sum (as in the package) -- NOT justified
    #                       by the Jensen step, which yields a max per depth cell (b,c);
    # tail_agg="rigorous" : max taken separately for every group of tail cells whose x-profile differs
    #                       (profiles: depth 0 of the other prime  vs  depth >=1 of the other prime).
    if v5 >= INF or (v7 >= INF and v7 != 0):
        G5 = geo_second_moment(K5 + 2, F(1, 4)); G7 = geo_second_moment(K7 + 2, F(1, 6))
        E2_5 = [sum(P5[x][b] * (1 + b) ** 2 for b in range(K5 + 1)) + (q5[x] * G5 if v5 >= INF else 0) for x in range(n)]
        E2_7 = [sum(P7[x][c] * (1 + c) ** 2 for c in range(K7 + 1)) + (q7[x] * G7 if v7 >= INF else 0) for x in range(n)]
        def m3sq(A, x9):
            return [(1 + int(branches[x] == A) + int(x == x9)) ** 2 for x in range(n)]
        if tail_agg == "authors":
            best5 = F(0); best7 = F(0)
            for (A, x9) in chs:
                m = m3sq(A, x9)
                if v5 >= INF:
                    best5 = max(best5, sum(p[x] * q5[x] * G5 * E2_7[x] * m[x] for x in range(n)))
                if v7 >= INF:
                    best7 = max(best7, sum(p[x] * q7[x] * G7 * E2_5[x] * m[x] for x in range(n)))
            LP += dpb["Cq"] * (best5 + best7)
        else:
            groups = []
            if v5 >= INF:   # T5 in tail; split by T7 = 0 vs T7 >= 1
                g0 = [p[x] * q5[x] * G5 * P7[x][0] for x in range(n)]
                g1 = [p[x] * q5[x] * G5 * (E2_7[x] - P7[x][0]) for x in range(n)]
                groups += [g0, g1]
            if v7 >= INF:   # T7 in tail; split by T5 = 0 vs T5 >= 1
                h0 = [p[x] * q7[x] * G7 * P5[x][0] for x in range(n)]
                h1 = [p[x] * q7[x] * G7 * (E2_5[x] - P5[x][0]) for x in range(n)]
                groups += [h0, h1]
            tot = F(0)
            for g in groups:
                tot += max(sum(g[x] * m3sq(A, x9)[x] for x in range(n)) for (A, x9) in chs)
            LP += dpb["Cq"] * tot
    B = L5 + L7 + L57 + LP
    if return_parts:
        return B, {"L5": L5, "L7": L7, "L57": L57, "LP": LP}
    return B
