#!/usr/bin/env python3
"""
stage26_vacuity_and_sanity.py
Branch B (E7-NEXT-B) — Stage 26
Exact Fraction verification of ALL algebraic identities, GPT counterexample
comparison, and exact geometric partition sanity checks for Claude external audit.
"""
from fractions import Fraction

def main():
    print("=== STAGE 26 EXACT FRACTION IDENTITIES & SANITY CHECKS ===")

    # 1. Exact 5-adic (b >= 0, r = 1/4) and 7-adic (c >= 0, r = 1/6) moments
    # E[(1+b)^2] = 1 + r5 * (sum_{b>=1} ((1+b)^2 - b^2) / 4^{b-1})
    s5_diff = sum(Fraction((1+b)**2 - b**2, 4**(b-1)) for b in range(1, 80))
    s5_exact = Fraction(44, 9)
    print(f"[CHECK] 5-adic E[(1+b)^2]-1 coeff: exact=44/9, sum80_err={float(abs(s5_diff - s5_exact)):.3e}")

    s7_diff = sum(Fraction((1+c)**2 - c**2, 6**(c-1)) for c in range(1, 80))
    s7_exact = Fraction(102, 25)
    print(f"[CHECK] 7-adic E[(1+c)^2]-1 coeff: exact=102/25, sum80_err={float(abs(s7_diff - s7_exact)):.3e}")

    # 2. Exact family multipliers
    s5_all = sum(Fraction(1, 4**k) for k in range(80))
    s5_b2  = s5_all - 1
    s7_all = sum(Fraction(1, 6**k) for k in range(80))
    s7_c2  = s7_all - 1
    print(f"[CHECK] s5_all=4/3 err={float(abs(s5_all-Fraction(4,3))):.3e} | s5_b2=1/3 err={float(abs(s5_b2-Fraction(1,3))):.3e}")
    print(f"[CHECK] s7_all=6/5 err={float(abs(s7_all-Fraction(6,5))):.3e} | s7_c2=1/5 err={float(abs(s7_c2-Fraction(1,5))):.3e}")

    # 3. Exact geo_sq closed form vs 80-term tail sum
    for name, bf, A in [("5-adic A=9", 4, 9), ("7-adic A=7", 6, 7)]:
        r = Fraction(1, bf)
        omr = 1 - r
        closed = Fraction(A*A) + Fraction(2*A)*r/omr + r*(1+r)/(omr*omr)
        # Note: sum_{j>=0} (A+j)^2 * omr * r^j
        trunc = sum(Fraction((A+j)**2) * omr * (r**j) for j in range(80))
        print(f"[CHECK] geo_sq {name}: closed={float(closed):.10f}, trunc80_err={float(abs(closed-trunc)):.3e}")

    # 4. Exact mod-9 partition geometry check (Astra S26 hypothesis: (3,3,1)/(3,2,2) vs 4+3)
    partitions_n3_le4 = [
        ("c3=0,c9=0", (3,3,3)), ("c3=0,c9=1", (3,3,2)),
        ("c3=0,c9=2", (3,3,1)), ("c3=0,c9=2", (3,2,2)),
        ("c3=0,c9=3", (3,3,0)), ("c3=0,c9=3", (3,2,1)), ("c3=0,c9=3", (2,2,2)),
        ("c3=1,c9=0", (3,3)),   ("c3=1,c9=1", (3,2)),
        ("c3=0,c9=4", (3,2,0)), ("c3=0,c9=4", (3,1,1)), ("c3=0,c9=4", (2,2,1)),
    ]
    for label, parts in partitions_n3_le4:
        assert all(0 <= k <= 3 for k in parts), f"Invalid mod-9 branch size in {parts}"
        c3 = int(label.split(",")[0].split("=")[1])
        c9 = int(label.split(",")[1].split("=")[1])
        assert len(parts) == 3 - c3, f"Wrong number of branches for {label}"
        assert sum(parts) == 9 - (3*c3 + c9), f"Wrong uncovered count for {label}"
    print(f"[CHECK] All {len(partitions_n3_le4)} mod-9 partitions for 3*c3+c9<=4 strictly satisfy branch sizes <= 3 (NO 4+3 split).")

    # 5. Historical GPT S17 counterexample reference (for audit transparency)
    print("[REF] Historical S17/S18 shared-placement counterexample (fixed in B18-FJ..B22-FJ):")
    print("      shared=1193/5880 (0.202891) < mixed-free=127/588 (0.215986) < B18-FJ=219/980 (0.223469) >= 61/280 (0.217857)")
    print("      B22-FJ inherits the exact G1/G3-free decoupled cond_mix from B18-FJ.")

    # 6. Exact kink->quad inequality check at sample boundary points
    for th_num in (285, 300, 332, 415, 500):
        th = Fraction(th_num, 1000)
        om = 1 - th
        for z_num in (0, 200, 300, 500, 600, 1000, 2000):
            z = Fraction(z_num, 1000)
            lhs = max(Fraction(0), z - th) / om
            rhs = (z * z) / (4 * th * om)
            assert lhs <= rhs, f"Violation at th={th}, z={z}"
    print("[CHECK] Kink->quad inequality (z-th)_+/om <= z^2/(4*th*om) verified (exact Fraction, 0 violations).")

if __name__ == "__main__":
    main()
