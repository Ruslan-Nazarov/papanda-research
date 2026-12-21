#!/usr/bin/env python3
"""
stage22_verify_b22_independent.py
Independent 40-digit Decimal verifier for Branch B Stage 22 (B22-FJ).
Verifies ALL exported witnesses from stage23_witnesses_17g.json (530 total:
330 passing + 200 barrier) without sharing any code with the C99 certifier.
Checks:
  1. DLLY Lemma 2.1 domain: 0 < th_vec[s] <= 500 for every slot s.
  2. omega_lb = m + 4 for 7|Q (v7_max > 0), omega_lb = m + 3 for 7∤Q (v7_max == 0).
  3. Sum(p_num) == scale, p_num[x] >= 0.
  4. Soundness: Decimal(40) <= c_ub (FE_UPWARD) for every single witness.
"""
import json
from decimal import Decimal, getcontext

getcontext().prec = 40

PRIMES_11 = [
    11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
    47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
    97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
    257, 263, 269, 271, 277, 281, 283, 293, 307, 311,
    313, 317, 331, 337
]

CAP = 16000
MAX_A = 10
MAX_X0 = 144
BR = [0, 0, 0, 1, 1]
M_CLS = 5
NB = 2
ZERO = Decimal(0)
ONE = Decimal(1)

dp_cache = {}

def run_dp_dec(m, th_vec):
    key = (m, tuple(th_vec))
    if key in dp_cache:
        return dp_cache[key]
    cur = {1: ONE}
    L1 = ZERO
    lin = ZERO
    D2 = [ZERO] * MAX_X0
    C_quad = ZERO
    ey2 = ONE
    tm = ZERO
    tex = ZERO
    for s in range(m):
        p = PRIMES_11[s]
        th_num = th_vec[s]
        th = Decimal(th_num) / Decimal(1000)
        om = Decimal(1000 - th_num) / Decimal(1000)
        den = Decimal(p - 1)

        tu = [ONE]
        qa = ONE
        for a in range(1, MAX_A + 1):
            qa *= Decimal(p)
            v = ONE / (om * qa)
            tu.append(v if v < tu[-1] else tu[-1])
        pm_a = [tu[a] - tu[a + 1] for a in range(MAX_A)]
        tA = tu[MAX_A]
        tm1 = tA * (Decimal(MAX_A + 2) + ONE / den)
        em = ONE + ONE / (den * om)
        em2 = ONE + Decimal(3 * p - 1) / (den * den * om)

        C_quad += ey2 / (Decimal(4) * th * om * den * den)
        ey2 *= em2
        if tm > ZERO:
            lin += (tex / den) / om
        thd = th * den
        for M, pm in cur.items():
            if pm == ZERO:
                continue
            md = Decimal(M)
            if md * Decimal(MAX_X0) <= thd:
                continue
            r1 = md / den
            if r1 > th:
                L1 += pm * (r1 - th) / om
            k = int(thd / md)
            tl = max(1, k - 1)
            th2 = min(MAX_X0 - 1, k + 2)
            for t in range(tl, th2 + 1):
                if md * Decimal(t - 1) / den >= th:
                    continue
                uh = md * Decimal(t + 1) / den
                ul = md * Decimal(t - 1) / den
                um = md * Decimal(t) / den
                fh = (uh - th) / om if uh > th else ZERO
                fl = (ul - th) / om if ul > th else ZERO
                fm = (um - th) / om if um > th else ZERO
                d2 = fh + fl - Decimal(2) * fm
                if d2 > ZERO:
                    D2[t] += pm * d2
        nxt = {}
        ntm = tm
        ntex = tex * em
        for M, pm in cur.items():
            if pm == ZERO:
                continue
            if tA > ZERO:
                ntm += pm * tA
                ntex += pm * Decimal(M) * tm1
            for a in range(MAX_A):
                if pm_a[a] <= ZERO:
                    continue
                nM = M * (1 + a)
                pn = pm * pm_a[a]
                if nM <= CAP:
                    nxt[nM] = nxt.get(nM, ZERO) + pn
                else:
                    ntm += pn
                    ntex += pn * Decimal(nM)
        cur = nxt
        tm = ntm
        tex = ntex
    res = (L1, lin, D2, C_quad)
    dp_cache[key] = res
    return res

def geo_sq_exact_dec(qk1, bf, A):
    bf = Decimal(bf)
    A = Decimal(A)
    omr = (bf - ONE) / bf
    r = ONE / bf
    return qk1 * (A * A + Decimal(2) * A * r / omr + r * (ONE + r) / (omr * omr))

def eval_b22_dec(v5_max, v7_max, b15, x45, b21, x63, dp, p_num, scale):
    L1, lin, D2, C_quad = dp
    p = [Decimal(x) / Decimal(scale) for x in p_num]
    K5 = 7 if v5_max > 10 else v5_max
    K7 = 0 if v7_max == 0 else (5 if v7_max > 10 else v7_max)

    r5 = [ZERO] * M_CLS
    r7 = [ZERO] * M_CLS
    p5 = [[ZERO] * (K5 + 1) for _ in range(M_CLS)]
    p7 = [[ZERO] * (K7 + 1) for _ in range(M_CLS)]
    em2_5 = [ZERO] * M_CLS
    em2_7 = [ZERO] * M_CLS
    q5_t = [ZERO] * M_CLS
    q7_t = [ZERO] * M_CLS

    for x in range(M_CLS):
        d5 = 4 - int(BR[x] == b15) - int(x == x45)
        r5[x] = ONE / Decimal(d5)
        if v5_max == 1:
            p5[x][0] = ONE - r5[x]
            p5[x][1] = r5[x]
            em2_5[x] = ONE + Decimal(3) * r5[x]
        elif v5_max == 2:
            p5[x][0] = ONE - r5[x]
            p5[x][1] = r5[x] * Decimal(3) / Decimal(4)
            p5[x][2] = r5[x] / Decimal(4)
            em2_5[x] = ONE + r5[x] * Decimal(17) / Decimal(4)
        else:
            qu = [ONE]
            bfp = ONE
            for b in range(1, K5 + 2):
                if b > 1:
                    bfp *= Decimal(4)
                qu.append(ONE / (Decimal(d5) * bfp))
            for b in range(K5 + 1):
                p5[x][b] = qu[b] - qu[b + 1]
            q5_t[x] = qu[K5 + 1]
            em2_5[x] = ONE + r5[x] * Decimal(44) / Decimal(9)

        if v7_max == 0:
            r7[x] = ZERO
            p7[x][0] = ONE
            em2_7[x] = ONE
        else:
            d7 = 6 - int(BR[x] == b21) - int(x == x63)
            r7[x] = ONE / Decimal(d7)
            if v7_max == 1:
                p7[x][0] = ONE - r7[x]
                p7[x][1] = r7[x]
                em2_7[x] = ONE + Decimal(3) * r7[x]
            else:
                qu = [ONE]
                bfp = ONE
                for c in range(1, K7 + 2):
                    if c > 1:
                        bfp *= Decimal(6)
                    qu.append(ONE / (Decimal(d7) * bfp))
                for c in range(K7 + 1):
                    p7[x][c] = qu[c] - qu[c + 1]
                q7_t[x] = qu[K7 + 1]
                em2_7[x] = ONE + r7[x] * Decimal(102) / Decimal(25)

    s5_all = ONE if v5_max == 1 else (Decimal(5) / Decimal(4) if v5_max == 2 else Decimal(4) / Decimal(3))
    s5_b2 = ZERO if v5_max == 1 else (Decimal(1) / Decimal(4) if v5_max == 2 else Decimal(1) / Decimal(3))
    s7_all = ONE if v7_max <= 1 else Decimal(6) / Decimal(5)
    s7_c2 = ZERO if v7_max <= 1 else Decimal(1) / Decimal(5)
    s57_all = ZERO if v7_max == 0 else s5_all * s7_all

    sb5 = [ZERO, ZERO]; sb7 = [ZERO, ZERO]; sb57 = [ZERO, ZERO]
    mp5 = ZERO; mp7 = ZERO; mp57 = ZERO
    for x in range(M_CLS):
        t5 = p[x] * r5[x]; t7 = p[x] * r7[x]; t57 = t5 * r7[x]
        sb5[BR[x]] += t5; mp5 = max(mp5, t5)
        sb7[BR[x]] += t7; mp7 = max(mp7, t7)
        sb57[BR[x]] += t57; mp57 = max(mp57, t57)
    cond_mix = (max(sb5) + mp5) * s5_b2 + (max(sb7) + mp7) * s7_c2 + (sb57[0] + sb57[1] + max(sb57) + mp57) * s57_all

    wbc = [[[p[x] * p5[x][b] * p7[x][c] for c in range(K7 + 1)] for b in range(K5 + 1)] for x in range(M_CLS)]
    cond_dp = ZERO
    for t in range(MAX_X0):
        wt = (L1 + lin) if t == 0 else D2[t]
        if wt <= ZERO:
            continue
        sum_bc = ZERO
        for b in range(K5 + 1):
            for c in range(K7 + 1):
                N = (1 + b) * (1 + c)
                if 3 * N <= t:
                    continue
                best = ZERO
                for A in range(NB):
                    for x9 in range(M_CLS):
                        tot = ZERO
                        for x in range(M_CLS):
                            u = (1 + int(BR[x] == A) + int(x == x9)) * N
                            if u > t:
                                tot += wbc[x][b][c] * Decimal(u - t)
                        if tot > best:
                            best = tot
                sum_bc += best
        cond_dp += wt * sum_bc

    max_ov = ZERO
    for b in range(K5 + 1):
        for c in range(K7 + 1):
            N = (1 + b) * (1 + c)
            if 3 * N <= MAX_X0:
                continue
            best = ZERO
            for A in range(NB):
                for x9 in range(M_CLS):
                    tot = ZERO
                    for x in range(M_CLS):
                        u = (1 + int(BR[x] == A) + int(x == x9)) * N
                        if u > MAX_X0:
                            tot += wbc[x][b][c] * Decimal(u * u)
                    if tot > best:
                        best = tot
            max_ov += best

    if v5_max > 10 or v7_max > 10:
        best5 = ZERO; best7 = ZERO
        for A in range(NB):
            for x9 in range(M_CLS):
                t5 = ZERO; t7 = ZERO
                for x in range(M_CLS):
                    m3 = 1 + int(BR[x] == A) + int(x == x9)
                    m32 = Decimal(m3 * m3)
                    if v5_max > 10:
                        t5 += p[x] * geo_sq_exact_dec(q5_t[x], 4, K5 + 2) * em2_7[x] * m32
                    if v7_max > 10:
                        t7 += p[x] * geo_sq_exact_dec(q7_t[x], 6, K7 + 2) * em2_5[x] * m32
                if t5 > best5: best5 = t5
                if t7 > best7: best7 = t7
        max_ov += best5 + best7

    return cond_mix + cond_dp + C_quad * max_ov

def main():
    with open("artifacts/file_generation/ttl=63d/intermediate/stage23_witnesses_17g.json") as f:
        data = json.load(f)
    scale = data["scale"]
    witnesses = data["witnesses"]
    by_id = {}
    sound_fails = 0
    domain_fails = 0
    omega_fails = 0
    max_diff = Decimal("-1")

    for w in witnesses:
        wid = w["id"]
        m = w["m"]
        th_vec = w["th_vec"]
        if len(th_vec) != m or any(t <= 0 or t > 500 for t in th_vec):
            domain_fails += 1
        expected_om = m + (3 if w["v7_max"] == 0 else 4)
        if w["omega_lb"] != expected_om:
            omega_fails += 1
        assert sum(w["p_num"]) == scale and all(x >= 0 for x in w["p_num"])

        dp = run_dp_dec(m, th_vec)
        val = eval_b22_dec(w["v5_max"], w["v7_max"], w["b15"], w["x45"], w["b21"], w["x63"], dp, w["p_num"], scale)
        cub = Decimal(str(w["c_ub"]))
        diff = val - cub
        if diff > max_diff:
            max_diff = diff
        if val > cub:
            sound_fails += 1
        st = by_id.setdefault(wid, {"n": 0, "max_dec": ZERO, "max_c": ZERO, "fails": 0})
        st["n"] += 1
        if val > st["max_dec"]: st["max_dec"] = val
        if cub > st["max_c"]: st["max_c"] = cub
        if val >= ONE: st["fails"] += 1

    print(f"=== STAGE 23 INDEPENDENT (%.17g export) Decimal(40) VERIFICATION ({len(witnesses)} witnesses) ===")
    print(f"domain_fails={domain_fails} | omega_rule_fails={omega_fails} | soundness_fails(Dec>FE_UP)={sound_fails} | max(Dec-FE_UP)={float(max_diff):.3e}")
    for wid, st in by_id.items():
        tag = "PASS" if st["fails"] == 0 else "FAIL"
        print(f"  [{tag}] {wid:<23} | n={st['n']:3d} | dec_fails={st['fails']:2d} | max_Dec40={float(st['max_dec']):.8f} | max_FE_UP={float(st['max_c']):.8f}")

if __name__ == "__main__":
    main()
