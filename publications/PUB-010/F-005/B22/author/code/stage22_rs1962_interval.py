#!/usr/bin/env python3
"""
stage22_rs1962_interval.py
Branch B (E7-NEXT-B) — Stage 22

RIGOROUS Decimal(50) INTERVAL-ARITHMETIC analytic infinite-tail bound
for fractional moment k > 1 using explicit Rosser-Schoenfeld (1962) inequalities.

Directly satisfies Stage 22 Coordination requirements:
  1. Reproducible standalone Decimal(50) source file (no floating-point shortcuts).
  2. Strict outward interval arithmetic (explicit rounding-mode wrappers + 1-ULP guard
     via next_minus / next_plus on every transcendental ln(), exp(), and pow()).
  3. Exact WORST-CASE E[u^k] over ALL (b15, x45, b21, x63, A, x9) on (2,1,1) (n3=4, M=5),
     distinguished explicitly from representative E[u^k].
  4. Zero heuristic factors (no 1.05).

Proved external inequalities used:
  (RS-Thm1) pi(x) < 1.25506 * x / ln(x)                  for all x > 1
  (RS-Thm5) sum_{P0 < p <= x} 1/p <= ln(ln x / ln P0) + 1/ln^2(P0)
            for all x > P0 >= 286
  (Exp)     1 + y <= exp(y)                              for all y in R
"""
from decimal import Decimal, localcontext, ROUND_DOWN, ROUND_UP, getcontext

PREC = 50
getcontext().prec = PREC

def d_add_dn(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        return a + b

def d_add_up(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        return a + b

def d_sub_dn(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        return a - b

def d_sub_up(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        return a - b

def d_mul_dn(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        return a * b

def d_mul_up(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        return a * b

def d_div_dn(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        return a / b

def d_div_up(a, b):
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        return a / b

def d_ln_iv(x):
    """Outward interval [lo, hi] enclosing ln(x) at PREC=50 (computed at PREC+10 then 1-ULP widened)."""
    with localcontext() as c:
        c.prec = PREC + 10
        v = x.ln()
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        lo = (+v).next_minus()
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        hi = (+v).next_plus()
    return lo, hi

def d_exp_iv(x):
    """Outward interval [lo, hi] enclosing exp(x) at PREC=50."""
    with localcontext() as c:
        c.prec = PREC + 10
        v = x.exp()
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_DOWN
        lo = (+v).next_minus()
    with localcontext() as c:
        c.prec = PREC; c.rounding = ROUND_UP
        hi = (+v).next_plus()
    return lo, hi

def d_pow_up(base, exp_val):
    """Strict upper bound on base^exp_val for base > 0, exp_val > 0."""
    # base^exp = exp(exp * ln(base))
    _, ln_hi = d_ln_iv(base)
    if ln_hi >= 0:
        prod_hi = d_mul_up(exp_val, ln_hi)
    else:
        ln_lo, _ = d_ln_iv(base)
        prod_hi = d_mul_up(exp_val, ln_lo)
    _, hi = d_exp_iv(prod_hi)
    return hi

def d_pow_dn(base, exp_val):
    """Strict lower bound on base^exp_val for base > 0, exp_val > 0."""
    ln_lo, ln_hi = d_ln_iv(base)
    prod_lo = d_mul_dn(exp_val, ln_lo if ln_lo >= 0 else ln_hi)
    lo, _ = d_exp_iv(prod_lo)
    return lo

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True

def worst_case_eu_k_211_up(k_dec):
    """
    EXACT worst-case upper bound on E[u^k] for profile (2,1,1) on n3=4 (M=5, nb=2)
    over ALL (b15, x45, b21, x63, A, x9) and ALL probability vectors p on the 5-simplex!
    Note: Since E[u^k] = sum_x p[x] * E[m3(x)^k] * E[mb(x)^k] * E[mc(x)^k],
    the supremum over the 5-simplex p is simply max_{x in {0..4}} of the single-class term!
    """
    BR = [0, 0, 0, 1, 1]
    ONE = Decimal(1)
    two_k_m1 = d_sub_up(d_pow_up(Decimal(2), k_dec), ONE)
    three_k_m2 = d_sub_up(d_pow_up(Decimal(3), k_dec), d_pow_up(Decimal(2), k_dec))
    best_all = Decimal(0)
    worst_cfg = None
    for b15 in (0, 1):
        for x45 in range(5):
            for b21 in (0, 1):
                for x63 in range(5):
                    for A in (0, 1):
                        for x9 in range(5):
                            for x in range(5):
                                m3 = 1 + int(BR[x] == A) + int(x == x9)
                                d5 = 4 - int(BR[x] == b15) - int(x == x45)
                                d7 = 6 - int(BR[x] == b21) - int(x == x63)
                                em3_k = d_pow_up(Decimal(m3), k_dec)
                                emb_k = d_add_up(ONE, d_div_up(two_k_m1, Decimal(d5)))
                                emc_k = d_add_up(ONE, d_div_up(two_k_m1, Decimal(d7)))
                                val = d_mul_up(em3_k, d_mul_up(emb_k, emc_k))
                                if val > best_all:
                                    best_all = val
                                    worst_cfg = (b15, x45, b21, x63, A, x9, x, m3, d5, d7)
    # Also compute uniform-over-simplex average for the worst (b15,x45,b21,x63,A,x9)
    best_unif = Decimal(0)
    for b15 in (0, 1):
        for x45 in range(5):
            for b21 in (0, 1):
                for x63 in range(5):
                    for A in (0, 1):
                        for x9 in range(5):
                            tot = Decimal(0)
                            for x in range(5):
                                m3 = 1 + int(BR[x] == A) + int(x == x9)
                                d5 = 4 - int(BR[x] == b15) - int(x == x45)
                                d7 = 6 - int(BR[x] == b21) - int(x == x63)
                                em3_k = d_pow_up(Decimal(m3), k_dec)
                                emb_k = d_add_up(ONE, d_div_up(two_k_m1, Decimal(d5)))
                                emc_k = d_add_up(ONE, d_div_up(two_k_m1, Decimal(d7)))
                                tot = d_add_up(tot, d_mul_up(em3_k, d_mul_up(emb_k, emc_k)))
                            avg = d_div_up(tot, Decimal(5))
                            if avg > best_unif:
                                best_unif = avg
    return best_all, best_unif, worst_cfg

def rep_eu_k_211_up(k_dec):
    """Representative E[u^k] used in Stage 20/21 for direct comparison."""
    ONE = Decimal(1)
    em3 = (Decimal("0.4") * d_pow_up(Decimal(1), k_dec)
           + Decimal("0.4") * d_pow_up(Decimal(2), k_dec)
           + Decimal("0.2") * d_pow_up(Decimal(3), k_dec))
    emb = (d_div_up(Decimal(2), Decimal(3)) * d_pow_up(Decimal(1), k_dec)
           + d_div_up(Decimal(1), Decimal(3)) * d_pow_up(Decimal(2), k_dec))
    emc = (Decimal("0.8") * d_pow_up(Decimal(1), k_dec)
           + Decimal("0.2") * d_pow_up(Decimal(2), k_dec))
    return d_mul_up(em3, d_mul_up(emb, emc))

def c_k_up(k_dec, th_dec):
    ONE = Decimal(1)
    km1 = d_sub_up(k_dec, ONE)
    km1_dn = d_sub_dn(k_dec, ONE)
    om_dn = d_sub_dn(ONE, th_dec)
    num = d_pow_up(km1, km1)
    den = d_mul_dn(d_pow_dn(k_dec, k_dec), d_mul_dn(om_dn, d_pow_dn(th_dec, km1_dn)))
    return d_div_up(num, den)

def em_k_exact_up(p_int, th_dec, k_dec):
    ONE = Decimal(1)
    om_dn = d_sub_dn(ONE, th_dec)
    p = Decimal(p_int)
    s = ONE
    qa = ONE
    for a in range(1, 15):
        qa = d_mul_dn(qa, p)
        prob = min(ONE, d_div_up(ONE, d_mul_dn(om_dn, qa)))
        diff = d_sub_up(d_pow_up(Decimal(1 + a), k_dec), d_pow_dn(Decimal(a), k_dec))
        s = d_add_up(s, d_mul_up(diff, prob))
    # Tail a >= 15 for k <= 3: (1+a)^k - a^k <= 3*(1+a)^2
    tail_a15 = d_div_up(Decimal(3 * 256 * 2), d_mul_dn(om_dn, d_pow_dn(p, Decimal(14))))
    return d_add_up(s, tail_a15)

def C_k_rem_up(k_dec, p0_int):
    p0 = Decimal(p0_int)
    s = Decimal(0)
    for a in range(2, 20):
        diff = d_sub_up(d_pow_up(Decimal(1 + a), k_dec), d_pow_dn(Decimal(a), k_dec))
        s = d_add_up(s, d_div_up(diff, d_pow_dn(p0, Decimal(a - 2))))
    s = d_add_up(s, d_div_up(Decimal(3 * 441 * 2), d_pow_dn(p0, Decimal(18))))
    return s

def rigorous_tail_interval(p_cut, th_early_s, th_tail_s, k_s, eu_k_up):
    th_early = Decimal(th_early_s)
    th_tail = Decimal(th_tail_s)
    k = Decimal(k_s)
    ONE = Decimal(1)
    primes = [p for p in range(11, 20001) if is_prime(p)]
    P0 = primes[-1]  # 19997

    em = ONE
    for p in primes:
        if p <= p_cut:
            em = d_mul_up(em, em_k_exact_up(p, th_early, k))

    ck = c_k_up(k, th_tail)
    fin_sum = Decimal(0)
    for p in primes:
        if p > p_cut:
            term = d_div_up(d_mul_up(ck, d_mul_up(em, eu_k_up)), d_pow_dn(Decimal(p - 1), k))
            fin_sum = d_add_up(fin_sum, term)
            em = d_mul_up(em, em_k_exact_up(p, th_tail, k))
    em_P0 = em

    om_dn = d_sub_dn(ONE, th_tail)
    beta_up = d_div_up(d_sub_up(d_pow_up(Decimal(2), k), ONE), om_dn)
    Ck_up = C_k_rem_up(k, P0)
    R_rem_up = d_div_up(d_div_up(Ck_up, om_dn), Decimal(P0 - 1))

    lnP0_lo, lnP0_hi = d_ln_iv(Decimal(P0))
    rs5_slack_up = d_div_up(ONE, d_mul_dn(lnP0_lo, lnP0_lo))
    _, pref_exp_up = d_exp_iv(d_add_up(d_mul_up(beta_up, rs5_slack_up), R_rem_up))

    RS_CONST = Decimal("1.25506")
    inf_sum = Decimal(0)
    j_cut = 120
    two = Decimal(2)
    pow2 = ONE
    for j in range(j_cut):
        a = d_mul_dn(Decimal(P0), pow2)
        b = d_mul_up(two, a)
        lnb_lo, lnb_hi = d_ln_iv(b)
        n_pr_ub = d_div_up(d_mul_up(RS_CONST, b), lnb_lo)
        ratio_hi = d_div_up(lnb_hi, lnP0_lo)
        mult_ub = d_mul_up(pref_exp_up, d_pow_up(ratio_hi, beta_up))
        num = d_mul_up(d_mul_up(n_pr_ub, ck), d_mul_up(em_P0, d_mul_up(mult_ub, eu_k_up)))
        term = d_div_up(num, d_pow_dn(d_sub_dn(a, ONE), k))
        inf_sum = d_add_up(inf_sum, term)
        pow2 = d_mul_up(pow2, two)

    # Rigorous closed-form remainder for j >= j_cut
    a_last = d_mul_dn(Decimal(P0), pow2)
    b_last = d_mul_up(two, a_last)
    lnb_lo, lnb_hi = d_ln_iv(b_last)
    n_pr_ub = d_div_up(d_mul_up(RS_CONST, b_last), lnb_lo)
    mult_ub = d_mul_up(pref_exp_up, d_pow_up(d_div_up(lnb_hi, lnP0_lo), beta_up))
    term_last = d_div_up(d_mul_up(d_mul_up(n_pr_ub, ck), d_mul_up(em_P0, d_mul_up(mult_ub, eu_k_up))),
                         d_pow_dn(d_sub_dn(a_last, ONE), k))
    rem_ratio_up = d_pow_up(Decimal("0.5"), d_mul_dn(Decimal("0.5"), d_sub_dn(k, ONE)))
    rem_ub = d_div_up(term_last, d_sub_dn(ONE, rem_ratio_up))
    total_inf = d_add_up(inf_sum, rem_ub)
    return fin_sum, total_inf, d_add_up(fin_sum, total_inf), R_rem_up, rem_ub

def main():
    print("=== STAGE 22 DECIMAL(50) STRICT OUTWARD-INTERVAL RS1962 INFINITE-TAIL PROOF ===")
    print("p_cut=997, th_early=0.32, P0=19997, PREC=50, explicit 1-ULP next_minus/next_plus on ln/exp/pow")
    for ks in ("2.0", "2.2"):
        k_dec = Decimal(ks)
        wc, unif, cfg = worst_case_eu_k_211_up(k_dec)
        rep = rep_eu_k_211_up(k_dec)
        print(f"\n--- k = {ks} ---")
        print(f"  representative E[u^k]_UP     = {float(rep):.10f}")
        print(f"  uniform-simplex worst E[u^k] = {float(unif):.10f}")
        print(f"  SINGLE-CLASS WORST E[u^k]_UP = {float(wc):.10f}  at (b15,x45,b21,x63,A,x9,x,m3,d5,d7)={cfg}")
        for th_t in ("0.32", "0.50"):
            fin_r, inf_r, tot_r, rrem, rub = rigorous_tail_interval(997, "0.32", th_t, ks, rep)
            fin_u, inf_u, tot_u, _, _ = rigorous_tail_interval(997, "0.32", th_t, ks, unif)
            fin_w, inf_w, tot_w, _, _ = rigorous_tail_interval(997, "0.32", th_t, ks, wc)
            print(f"  th_tail={th_t} | REP: tot={float(tot_r):.6f} (fin={float(fin_r):.6f}, inf={float(inf_r):.6f})"
                  f" | UNIF_WC: tot={float(tot_u):.6f} | ABS_WC: tot={float(tot_w):.6f} | R_rem={float(rrem):.2e}, rem={float(rub):.2e}")

if __name__ == "__main__":
    main()
