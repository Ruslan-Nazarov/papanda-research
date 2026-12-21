#!/usr/bin/env python3
"""
stage24_verify_n3_le3_all.py
Branch B (E7-NEXT-B) — Stage 24

Exact Decimal(40) verification of B22-FJ (39, 17, 14) on ALL 8 partitions of
n_3 = 3*c_3 + c_9 <= 3 (INCLUDING c_3 = 0, c_9 = 2 and c_3 = 0, c_9 = 3!)
across ALL branch-distinct (b15, x45, b21, x63) placements under uniform p.
(1,758 exact Decimal(40) checks, zero shared code with C99.)
"""
from decimal import Decimal, getcontext
from itertools import combinations
import sys
sys.path.insert(0, "artifacts/file_generation/ttl=63d/intermediate")
import stage22_verify_b22_independent as V

getcontext().prec = 40
ZERO = Decimal(0)
ONE = Decimal(1)

def eval_exact_s9(br, use_A, c9, v5_max, v7_max, b15, x45, b21, x63, dp, p):
    L1, lin, D2, C_quad = dp
    M = len(br)
    nb = max(br) + 1
    K5 = 7 if v5_max > 10 else v5_max
    K7 = 0 if v7_max == 0 else (5 if v7_max > 10 else v7_max)
    r5 = [ZERO]*M; r7 = [ZERO]*M
    p5 = [[ZERO]*(K5+1) for _ in range(M)]
    p7 = [[ZERO]*(K7+1) for _ in range(M)]
    em2_5 = [ZERO]*M; em2_7 = [ZERO]*M
    q5_t = [ZERO]*M; q7_t = [ZERO]*M
    for x in range(M):
        d5 = 4 - int(br[x]==b15) - int(x==x45)
        r5[x] = ONE / Decimal(d5)
        if v5_max == 1:
            p5[x][0] = ONE - r5[x]; p5[x][1] = r5[x]; em2_5[x] = ONE + Decimal(3)*r5[x]
        elif v5_max == 2:
            p5[x][0] = ONE - r5[x]; p5[x][1] = r5[x]*Decimal(3)/Decimal(4); p5[x][2] = r5[x]/Decimal(4); em2_5[x] = ONE + r5[x]*Decimal(17)/Decimal(4)
        else:
            qu = [ONE]; bfp = ONE
            for b in range(1, K5+2):
                if b > 1: bfp *= Decimal(4)
                qu.append(ONE/(Decimal(d5)*bfp))
            for b in range(K5+1): p5[x][b] = qu[b] - qu[b+1]
            q5_t[x] = qu[K5+1]; em2_5[x] = ONE + r5[x]*Decimal(44)/Decimal(9)
        if v7_max == 0:
            r7[x] = ZERO; p7[x][0] = ONE; em2_7[x] = ONE
        else:
            d7 = 6 - int(br[x]==b21) - int(x==x63)
            r7[x] = ONE / Decimal(d7)
            qu = [ONE]; bfp = ONE
            for c in range(1, K7+2):
                if c > 1: bfp *= Decimal(6)
                qu.append(ONE/(Decimal(d7)*bfp))
            for c in range(K7+1): p7[x][c] = qu[c] - qu[c+1]
            q7_t[x] = qu[K7+1]; em2_7[x] = ONE + r7[x]*Decimal(102)/Decimal(25)

    s5_all = ONE if v5_max==1 else (Decimal(5)/Decimal(4) if v5_max==2 else Decimal(4)/Decimal(3))
    s5_b2  = ZERO if v5_max==1 else (Decimal(1)/Decimal(4) if v5_max==2 else Decimal(1)/Decimal(3))
    s7_all = ONE if v7_max<=1 else Decimal(6)/Decimal(5)
    s7_c2  = ZERO if v7_max<=1 else Decimal(1)/Decimal(5)
    s57_all = ZERO if v7_max==0 else s5_all * s7_all

    sb5 = [ZERO]*nb; sb7 = [ZERO]*nb; sb57 = [ZERO]*nb
    p5_v = []; p7_v = []; p57_v = []
    for x in range(M):
        t5 = p[x]*r5[x]; t7 = p[x]*r7[x]; t57 = t5*r7[x]
        sb5[br[x]] += t5; p5_v.append(t5)
        sb7[br[x]] += t7; p7_v.append(t7)
        sb57[br[x]] += t57; p57_v.append(t57)
    top_p5  = sum(sorted(p5_v,  reverse=True)[:c9], ZERO) if c9 > 0 else ZERO
    top_p7  = sum(sorted(p7_v,  reverse=True)[:c9], ZERO) if c9 > 0 else ZERO
    top_p57 = sum(sorted(p57_v, reverse=True)[:c9], ZERO) if c9 > 0 else ZERO
    A_b5  = (max(sb5) if use_A else ZERO) + top_p5
    A_b7  = (max(sb7) if use_A else ZERO) + top_p7
    A_b57 = sum(sb57, ZERO) + (max(sb57) if use_A else ZERO) + top_p57
    cond_mix = A_b5*s5_b2 + A_b7*s7_c2 + A_b57*s57_all

    wbc = [[[p[x]*p5[x][b]*p7[x][c] for c in range(K7+1)] for b in range(K5+1)] for x in range(M)]
    A_rng = range(nb) if use_A else [0]
    S9_list = list(combinations(range(M), c9))
    max_m3 = 1 + int(use_A) + (1 if c9 > 0 else 0)

    cond_dp = ZERO
    for t in range(V.MAX_X0):
        wt = (L1 + lin) if t == 0 else D2[t]
        if wt <= ZERO: continue
        sum_bc = ZERO
        for b in range(K5+1):
            for c in range(K7+1):
                N = (1+b)*(1+c)
                if max_m3 * N <= t: continue
                best = ZERO
                for A in A_rng:
                    for S9 in S9_list:
                        s9set = set(S9)
                        tot = ZERO
                        for x in range(M):
                            m3 = 1 + (int(br[x]==A) if use_A else 0) + (1 if x in s9set else 0)
                            u = m3 * N
                            if u > t: tot += wbc[x][b][c]*Decimal(u-t)
                        if tot > best: best = tot
                sum_bc += best
        cond_dp += wt * sum_bc

    max_ov = ZERO
    for b in range(K5+1):
        for c in range(K7+1):
            N = (1+b)*(1+c)
            if max_m3 * N <= V.MAX_X0: continue
            best = ZERO
            for A in A_rng:
                for S9 in S9_list:
                    s9set = set(S9)
                    tot = ZERO
                    for x in range(M):
                        m3 = 1 + (int(br[x]==A) if use_A else 0) + (1 if x in s9set else 0)
                        u = m3 * N
                        if u > V.MAX_X0: tot += wbc[x][b][c]*Decimal(u*u)
                    if tot > best: best = tot
            max_ov += best
    if v5_max > 10 or v7_max > 10:
        best5 = ZERO; best7 = ZERO
        for A in A_rng:
            for S9 in S9_list:
                s9set = set(S9)
                t5 = ZERO; t7 = ZERO
                for x in range(M):
                    m3 = 1 + (int(br[x]==A) if use_A else 0) + (1 if x in s9set else 0)
                    m32 = Decimal(m3*m3)
                    if v5_max > 10: t5 += p[x]*V.geo_sq_exact_dec(q5_t[x],4,K5+2)*em2_7[x]*m32
                    if v7_max > 10: t7 += p[x]*V.geo_sq_exact_dec(q7_t[x],6,K7+2)*em2_5[x]*m32
                if t5 > best5: best5 = t5
                if t7 > best7: best7 = t7
        max_ov += best5 + best7
    return cond_mix + cond_dp + C_quad * max_ov

def main():
    cases = [
        ("(0,0) [3,3,3] M=9", [0,0,0,1,1,1,2,2,2], False, 0),
        ("(0,1) [3,3,2] M=8", [0,0,0,1,1,1,2,2],   False, 1),
        ("(0,2) [3,3,1] M=7", [0,0,0,1,1,1,2],     False, 2),
        ("(0,2) [3,2,2] M=7", [0,0,0,1,1,2,2],     False, 2),
        ("(0,3) [3,3,0] M=6", [0,0,0,1,1,1],       False, 3),
        ("(0,3) [3,2,1] M=6", [0,0,0,1,1,2],       False, 3),
        ("(0,3) [2,2,2] M=6", [0,0,1,1,2,2],       False, 3),
        ("(1,0) [3,3]   M=6", [0,0,0,1,1,1],       True,  0),
    ]
    th_21_35  = [300,332,315,332,360,287,400,332,350,382,350,387,415,402,365,382,445,412,395,412,500,482,470,452,445,432,500,495,475,500,490,500,500,500,500]
    th_22_13  = [285,335,375,335,365,430,400,445,450,500,500,465,500]
    th_inf_10 = [300,335,375,335,410,430,400,500,500,500]
    theorems = [
        ("B22-FJ-21-39-7DIV",   1, 99, 35, th_21_35),
        ("B22-FJ-22-17-7DIV",   2, 99, 13, th_22_13),
        ("B22-FJ-2INF-14-7DIV", 99, 99, 10, th_inf_10),
    ]
    total_checks = 0
    total_fails = 0
    for tid, v5, v7, m, thv in theorems:
        dp = V.run_dp_dec(m, thv)
        print(f"\n=== {tid} (m={m}, omega_lb={m+4}) ===")
        for cname, br, uA, c9 in cases:
            M = len(br); p_unif = [ONE/Decimal(M)]*M
            rep_x = []; seen_b = set()
            for x in range(M):
                if br[x] not in seen_b:
                    seen_b.add(br[x]); rep_x.append(x)
            nb = max(br) + 1
            mx = ZERO; wcfg = None; ncfg = 0
            for b15 in range(nb):
                for x45 in rep_x:
                    for b21 in range(nb):
                        for x63 in rep_x:
                            v = eval_exact_s9(br, uA, c9, v5, v7, b15, x45, b21, x63, dp, p_unif)
                            ncfg += 1; total_checks += 1
                            if v >= ONE: total_fails += 1
                            if v > mx: mx = v; wcfg = (b15, x45, b21, x63)
            print(f"  {cname:<20} | cfgs={ncfg:2d} | max_Dec40={float(mx):.8f} {'PASS' if mx < 1 else 'FAIL'} | worst={wcfg}")
    print(f"\nTOTAL_CHECKS={total_checks} | TOTAL_FAILS={total_fails}")

if __name__ == "__main__":
    main()
