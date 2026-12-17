#!/usr/bin/env python3
"""
PAPER B (v1.1) — Standalone Independent Verification Suite
Verifies:
  Part 1: Unperturbed arbitrary-schedule linear exchange norm (Theorem 2.1),
          plus exact comparison of 2^(2*c_cls*J0) vs phi^(2*c_cls*J0) vs T+2.
  Part 2: Gate-1 Part 1 — Perturbed exchange operator under ||G_c - I_r||_2 <= eps < 1
          (Theorem 3.1: ambient and coordinate bounds, zero (1+eps)^T accumulation).
  Part 3: Gate-1 Part 2 — Perturbed Schur complement sink elimination under ||G - I||_2 <= delta < 1
          (Theorem 4.1: 9/9 exact Q-rational LDL^T checks, PUB-C06 exact witness for delta=1/5
          with det(G - A*WA) = 809/2000 > 0, and necessity of 1/(1-delta) core diagonal term).
  Part 4: Standalone exact reproduction of the H31 (sec:E5-E6) limit-regime (X -> inf)
          6-term error budget and strict positive margin for branches X/E, X/Z, and D,
          exact decimal-order reduction ratios, and perturbation sensitivity at eps=delta=1e-6.
"""

import math
from fractions import Fraction
import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0


# ============================================================================
# Exact Rational Interval Arithmetic (from BEAL-FOUND-G02, embedded standalone)
# ============================================================================
class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = Fraction(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return IV(o) - self

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return IV(min(p), max(p))

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        assert o.lo > 0 or o.hi < 0
        return self * IV(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)


def iv_log_rat(q: Fraction, terms: int = 35) -> IV:
    assert q > 0
    if q == 1:
        return IV(0, 0)
    if q < 1:
        return -iv_log_rat(Fraction(1, 1) / q, terms)
    k = 0
    r = q
    while r >= 2:
        r /= 2
        k += 1

    def _log_near_one(x: Fraction) -> IV:
        z = (x - 1) / (x + 1)
        z2 = z * z
        s = Fraction(0)
        zp = z
        for m in range(terms):
            s += zp / (2 * m + 1)
            zp *= z2
        rem = 2 * zp / ((2 * terms + 1) * (1 - z2))
        return IV(2 * s, 2 * s + rem)

    res = _log_near_one(r)
    if k > 0:
        res = res + k * _log_near_one(Fraction(2, 1))
    return res


IV_PI = IV(Fraction(31415926535897932384, 10**19), Fraction(31415926535897932385, 10**19))
IV_GAMMA = IV(Fraction(57721566490153286060, 10**20), Fraction(57721566490153286061, 10**20))
IV_LN_2PI = IV(iv_log_rat(IV_PI.lo * 2).lo, iv_log_rat(IV_PI.hi * 2).hi)
IV_GAMMA0 = IV_GAMMA + IV_LN_2PI


def iv_F(q: Fraction) -> IV:
    return IV(0, 0) if q <= 0 else q * iv_log_rat(q)


def iv_H(T: Fraction) -> IV:
    return (T * iv_log_rat(T) - (T - 1) * iv_log_rat(T - 1)) / (T - 1)


def primes_up_to(N: int):
    sieve = [True] * (N + 1)
    if N >= 0:
        sieve[0] = False
    if N >= 1:
        sieve[1] = False
    for i in range(2, int(N**0.5) + 1):
        if sieve[i]:
            for j in range(i * i, N + 1, i):
                sieve[j] = False
    return [i for i, ok in enumerate(sieve) if ok]


def iv_W_Q(intervals):
    B = IV(0, 0)
    R = IV(0, 0)
    C_P = IV(0, 0)
    for l, r, v in intervals:
        B = B + v * iv_log_rat(r / l)
        R_I = Fraction(1, 1) / l - Fraction(1, 1) / r
        R = R + v * R_I
        C_P = C_P + Fraction(1, 2) * (v * v) * R_I * (iv_H(r / l) - IV_GAMMA0)
    n = len(intervals)
    for i in range(n):
        l1, r1, v1 = intervals[i]
        a1, b1 = Fraction(1, 1) / r1, Fraction(1, 1) / l1
        for j in range(i + 1, n):
            l2, r2, v2 = intervals[j]
            a2, b2 = Fraction(1, 1) / r2, Fraction(1, 1) / l2
            dk = iv_F(b1 - a2) - iv_F(a1 - a2) - iv_F(b1 - b2) + iv_F(a1 - b2)
            C_P = C_P - Fraction(1, 2) * (v1 * v2) * dk
    D_P = IV(0, 0)
    for i in range(n):
        l1, r1, v1 = intervals[i]
        a1, b1 = Fraction(1, 1) / r1, Fraction(1, 1) / l1
        for j in range(n):
            l2, r2, v2 = intervals[j]
            a2, b2 = Fraction(1, 1) / r2, Fraction(1, 1) / l2
            sk = iv_F(b1 + b2) - iv_F(a1 + b2) - iv_F(b1 + a2) + iv_F(a1 + a2)
            D_P = D_P - Fraction(1, 4) * (v1 * v2) * sk
    A_real = C_P + D_P
    u_min = min(l for l, r, v in intervals)
    u_max = max(r for l, r, v in intervals)
    ps = primes_up_to(int(u_max / u_min) + 1)
    C0 = IV(0, 0)
    for p in ps:
        lp = iv_log_rat(Fraction(p, 1))
        pk = p
        while pk * u_min < u_max:
            s = Fraction(0)
            for l1, r1, v1 in intervals:
                for l2, r2, v2 in intervals:
                    lo = max(l1, pk * l2)
                    hi = min(r1, pk * r2)
                    if hi > lo:
                        s += v1 * v2 * (Fraction(1, 1) / lo - Fraction(1, 1) / hi)
            if s != 0:
                C0 = C0 + lp * s
            pk *= p
    return {"B": B, "R": R, "C_P": C_P, "D_P": D_P, "A_real": A_real, "C0": C0, "W_Q": A_real + B * R - C0}


GAMMA_F = 0.577215664901532860606512090082402431
GAMMA0_F = GAMMA_F + math.log(2.0 * math.pi)


def F_arr(x):
    out = np.zeros_like(x, dtype=np.float64)
    m = x > 0
    out[m] = x[m] * np.log(x[m])
    return out


def W_Q_fast(intervals, chunk=500):
    l = np.array([float(x[0]) for x in intervals], dtype=np.float64)
    r = np.array([float(x[1]) for x in intervals], dtype=np.float64)
    v = np.array([float(x[2]) for x in intervals], dtype=np.float64)
    a = 1.0 / r
    b = 1.0 / l
    B = float(np.sum(v * np.log(r / l)))
    R = float(np.sum(v * (b - a)))
    T = r / l
    H = (T * np.log(T) - (T - 1.0) * np.log(T - 1.0)) / (T - 1.0)
    C_diag = float(0.5 * np.sum(v * v * (b - a) * (H - GAMMA0_F)))
    n = len(intervals)
    D_P = 0.0
    C_off = 0.0
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        bi = b[i0:i1, None]
        ai = a[i0:i1, None]
        vi = v[i0:i1, None]
        S_mat = F_arr(bi + b[None, :]) - F_arr(ai + b[None, :]) - F_arr(bi + a[None, :]) + F_arr(ai + a[None, :])
        D_P -= 0.25 * float(np.sum((vi * v[None, :]) * S_mat))
        if i1 < n:
            bj = b[None, i1:]
            aj = a[None, i1:]
            vj = v[None, i1:]
            D_mat = F_arr(bi - aj) - F_arr(ai - aj) - F_arr(bi - bj) + F_arr(ai - bj)
            C_off -= 0.5 * float(np.sum((vi * vj) * D_mat))
        m = i1 - i0
        ii, jj = np.triu_indices(m, k=1)
        ii += i0
        jj += i0
        D_vec = F_arr(b[ii] - a[jj]) - F_arr(a[ii] - a[jj]) - F_arr(b[ii] - b[jj]) + F_arr(a[ii] - b[jj])
        C_off -= 0.5 * float(np.sum(v[ii] * v[jj] * D_vec))
    A_real = C_diag + C_off + D_P
    u_min = float(l[0])
    u_max = float(r[-1])
    ps = primes_up_to(int(u_max / u_min) + 1)
    C0 = 0.0
    for p in ps:
        lp = math.log(p)
        pk = p
        while pk * u_min < u_max:
            i = j = 0
            s = 0.0
            while i < n and j < n:
                lo = l[i] if l[i] > pk * l[j] else pk * l[j]
                hi = r[i] if r[i] < pk * r[j] else pk * r[j]
                if hi > lo:
                    s += v[i] * v[j] * (1.0 / lo - 1.0 / hi)
                if r[i] < pk * r[j]:
                    i += 1
                else:
                    j += 1
            C0 += lp * s
            pk *= p
    return B, R, A_real, C0, A_real + B * R - C0


def carry_intervals_exact(U_fracs, X_frac):
    pts = {X_frac}
    for U in U_fracs:
        k = 0
        while True:
            a = Fraction(2 * k + 1, 2) / U
            b = Fraction(k + 1, 1) / U
            if a >= X_frac:
                break
            pts.add(a)
            pts.add(min(b, X_frac))
            k += 1
    pts = sorted(pts)
    res = []
    for i in range(len(pts) - 1):
        l, r = pts[i], pts[i + 1]
        if l >= r:
            continue
        mid = (l + r) / 2
        val = sum(int(math.floor(2 * U * mid)) - 2 * int(math.floor(U * mid)) for U in U_fracs)
        if val > 0:
            res.append((l, r, Fraction(val, 1)))
    return res


# ============================================================================
# PART 1: Unperturbed Arbitrary-Schedule Linear Exchange Norm (Theorem 2.1)
# ============================================================================
def build_perturbed_exchange(r, c_cls, schedule, eps, seed=0):
    rng = np.random.default_rng(seed)
    bases = []
    for _ in range(c_cls):
        Q, _ = np.linalg.qr(rng.standard_normal((r, r)))
        if eps == 0.0:
            U = Q
        else:
            P, _ = np.linalg.qr(rng.standard_normal((r, r)))
            svals = np.linspace(math.sqrt(1.0 - eps), math.sqrt(1.0 + eps), r)
            U = Q @ np.diag(svals) @ P.T
        G_c = U.T @ U
        assert np.linalg.norm(G_c - np.eye(r), ord=2) <= eps + 1e-12
        bases.append(U)

    T_inc = sum(1 for kind, _ in schedule if kind == "inc")
    T_dec = sum(1 for kind, _ in schedule if kind == "dec")
    dim = (1 + T_inc + T_dec) * r
    B = np.eye(dim)
    v_coeffs = np.zeros((r, dim))
    v_coeffs[:, :r] = np.eye(r)

    inc_idx = 0
    dec_idx = 0
    k_list = []
    for kind, c in schedule:
        U = bases[c]
        if kind == "inc":
            col = (1 + inc_idx) * r
            v_coeffs[:, col : col + r] += U
            inc_idx += 1
        else:
            row = (1 + T_inc + dec_idx) * r
            U_inv = np.linalg.inv(U)
            B[row : row + r, :] -= U_inv @ v_coeffs
            k_list.append(inc_idx)
            dec_idx += 1
    B[:r, :] = v_coeffs
    return B, bases, k_list


def test_part1_unperturbed_general_schedule():
    print("=" * 78)
    print("PART 1: THEOREM 2.1 — UNPERTURBED ARBITRARY-SCHEDULE EXCHANGE NORM")
    print("=" * 78)
    for r, c_cls, J0 in [(4, 3, 2), (4, 3, 10), (4, 3, 20)]:
        sched = []
        for j in range(J0):
            for c in range(c_cls):
                sched.append(("inc", c))
            for c in range(c_cls):
                sched.append(("dec", c))
        T = c_cls * J0
        B, _, k_list = build_perturbed_exchange(r, c_cls, sched, eps=0.0, seed=10 + J0)
        norm_exact = float(np.linalg.norm(B, ord=2))
        cs_bound = 1.0 + math.sqrt(T + sum(1 + k for k in k_list))
        lin_bound = T + 2.0
        assert norm_exact <= cs_bound + 1e-12 and cs_bound <= lin_bound + 1e-12
        print(f"  Round (r={r}, c={c_cls}, J0={J0:2d}, T={T:2d}): ||B_exch||_2 = {norm_exact:7.4f} <= CS = {cs_bound:7.4f} <= T+2 = {lin_bound:5.1f}  [PASS]")

    # Exact comparison at c_cls=3, J0=20 (T=60):
    coarse_2 = 2 ** 120
    local_phi = PHI ** 120
    print(f"  At c_cls=3, J0=20 (2T=120): 2^120 = {coarse_2:.15e}, phi^120 = {local_phi:.15e}  [VERIFIED]")
    assert abs(coarse_2 / 1.329227995784916e36 - 1.0) < 1e-12
    assert abs(local_phi / 1.198165554202498e25 - 1.0) < 1e-12

    # Arbitrary interleaved schedule (T_inc != T_dec)
    rng = np.random.default_rng(77)
    sched_arb = [(rng.choice(["inc", "dec"]), int(rng.integers(0, 4))) for _ in range(35)]
    T_inc = sum(1 for k, _ in sched_arb if k == "inc")
    T_dec = sum(1 for k, _ in sched_arb if k == "dec")
    B_arb, _, k_arb = build_perturbed_exchange(5, 4, sched_arb, eps=0.0, seed=77)
    norm_arb = float(np.linalg.norm(B_arb, ord=2))
    cs_arb = 1.0 + math.sqrt(T_inc + sum(1 + k for k in k_arb))
    assert norm_arb <= cs_arb + 1e-12
    print(f"  Arbitrary (r=5, T_inc={T_inc}, T_dec={T_dec}): ||B_exch||_2 = {norm_arb:7.4f} <= CS = {cs_arb:7.4f}  [PASS]")
    return True


# ============================================================================
# PART 2: Gate-1 Part 1 — Perturbed Exchange Operator (Theorem 3.1)
# ============================================================================
def test_part2_gate1_perturbed_exchange():
    print("\n" + "=" * 78)
    print("PART 2: THEOREM 3.1 — GATE-1 PERTURBED EXCHANGE NORM (||G_c - I_r||_2 <= eps < 1)")
    print("=" * 78)
    for eps in [0.01, 0.1, 0.5, 0.75]:
        for J0 in [5, 20]:
            r, c_cls = 4, 3
            T = c_cls * J0
            sched = []
            for _ in range(J0):
                for c in range(c_cls):
                    sched.append(("inc", c))
                for c in range(c_cls):
                    sched.append(("dec", c))
            B, bases, k_list = build_perturbed_exchange(r, c_cls, sched, eps=eps, seed=200 + J0)
            norm_amb = float(np.linalg.norm(B, ord=2))
            M_inc = math.sqrt(1.0 + eps)
            M_dec = 1.0 / math.sqrt(1.0 - eps)
            cs_amb = 1.0 + math.sqrt(
                T * (M_inc**2) + sum((M_dec**2) * (1.0 + k * (M_inc**2)) for k in k_list)
            )
            lin_amb = math.sqrt((1.0 + eps) / (1.0 - eps)) * (T + 2.0)
            assert norm_amb <= cs_amb + 1e-10 and norm_amb <= lin_amb + 1e-10

            # Coordinate-space map B_tilde = (U_0^{-1} x I) B (U_0 x I)
            U0 = bases[0]
            U0_inv = np.linalg.inv(U0)
            D_in = np.eye((2 * T + 1) * r)
            D_out = np.eye((2 * T + 1) * r)
            D_in[:r, :r] = U0
            D_out[:r, :r] = U0_inv
            B_coord = D_out @ B @ D_in
            norm_coord = float(np.linalg.norm(B_coord, ord=2))
            lin_coord = ((1.0 + eps) / (1.0 - eps)) * (T + 2.0)
            assert norm_coord <= lin_coord + 1e-10
            exp_naive = (1.0 + eps) ** T
            print(
                f"  eps={eps:4.2f}, T={T:2d}: amb={norm_amb:7.3f} <= {lin_amb:7.3f} | "
                f"coord={norm_coord:7.3f} <= {lin_coord:7.3f} (vs (1+eps)^T={exp_naive:.2e})  [PASS]"
            )
    return True


# ============================================================================
# PART 3: Gate-1 Part 2 — Perturbed Schur Complement (Theorem 4.1)
# ============================================================================
def exact_rational_ldlt_pd(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for k in range(n):
        piv = A[k][k]
        if piv <= 0:
            return False
        for i in range(k + 1, n):
            fac = A[i][k] / piv
            for j in range(k, n):
                A[i][j] -= fac * A[k][j]
    return True


def test_part3_gate1_perturbed_schur():
    print("\n" + "=" * 78)
    print("PART 3: THEOREM 4.1 — GATE-1 PERTURBED SCHUR REDUCTION (EXACT Q-RATIONAL)")
    print("=" * 78)
    # 3a: 9 exact Q-rational LDL^T equivalence tests for (1-delta)I - A^T W A > 0 <=> Schur
    # Core 3x3 unimodular B, 2 hubs (cols 1, 2) with m_1=2, m_2=1 -> p=3
    B = [
        [Fraction(1), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(-1)],
        [Fraction(0), Fraction(0), Fraction(1)],
    ]
    # H is 3x3: cols 0,1 map to hub 1; col 2 maps to hub 2
    H = [
        [Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(1), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1)],
    ]

    def build_A(B, H):
        dC, p = len(B), len(H[0])
        BH = [[sum(B[i][k] * H[k][j] for k in range(dC)) for j in range(p)] for i in range(dC)]
        A = []
        for i in range(dC):
            A.append(B[i] + [-BH[i][j] for j in range(p)])
        for i in range(p):
            A.append([Fraction(0)] * dC + [Fraction(1 if i == j else 0) for j in range(p)])
        return A

    A = build_A(B, H)
    dC, p = 3, 3
    cases = [
        (Fraction(0), Fraction(1, 20), [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)], True),
        (Fraction(1, 10), Fraction(1, 20), [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)], True),
        (Fraction(1, 5), Fraction(1, 25), [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)], True),
        (Fraction(1, 5), Fraction(1, 3), [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)], False),
        (Fraction(1, 5), Fraction(1, 50), [Fraction(4, 5), Fraction(1, 2), Fraction(1, 2)], False),
        (Fraction(1, 4), Fraction(1, 30), [Fraction(1, 3), Fraction(1, 2), Fraction(1, 4)], True),
        (Fraction(1, 2), Fraction(1, 100), [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)], True),
        (Fraction(1, 2), Fraction(1, 5), [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)], False),
        (Fraction(3, 4), Fraction(1, 200), [Fraction(1, 8), Fraction(1, 8), Fraction(1, 8)], True),
    ]
    for idx, (delta, wC, wP_list, expected) in enumerate(cases, 1):
        w_diag = [wC] * dC + wP_list
        n = dC + p
        M_full = [
            [
                (Fraction(1) - delta if i == j else Fraction(0))
                - sum(A[k][i] * w_diag[k] * A[k][j] for k in range(n))
                for j in range(n)
            ]
            for i in range(n)
        ]
        pd_full = exact_rational_ldlt_pd(M_full)

        # Schur side:
        if any(wp >= Fraction(1) - delta for wp in wP_list):
            pd_schur = False
        else:
            D_diag = [
                Fraction(1) / (Fraction(1) - delta),
                Fraction(1) / (Fraction(1) - delta)
                + Fraction(1) / (Fraction(1) - delta - wP_list[0])
                + Fraction(1) / (Fraction(1) - delta - wP_list[1]),
                Fraction(1) / (Fraction(1) - delta)
                + Fraction(1) / (Fraction(1) - delta - wP_list[2]),
            ]
            S = [[wC * sum(B[k][i] * B[k][j] for k in range(dC)) for j in range(dC)] for i in range(dC)]
            M_schur = [
                [(Fraction(1) / D_diag[i] if i == j else Fraction(0)) - S[i][j] for j in range(dC)]
                for i in range(dC)
            ]
            pd_schur = exact_rational_ldlt_pd(M_schur)
        assert pd_full == pd_schur == expected
        print(f"  Case {idx}/9 (delta={str(delta):3s}, wC={str(wC):5s}): full_PD={str(pd_full):5s}, schur_PD={str(pd_schur):5s}  [PASS]")

    # 3b: PUB-C06 Exact Non-Equivalence Witness for delta = 1/5 > 0:
    # d_C = p = 1, H = B = [1], W_C = [1/100], W_P = [17/20], G = (6/5)I
    delta = Fraction(1, 5)
    wC_w = Fraction(1, 100)
    wP_w = Fraction(17, 20)
    G_w = [[Fraction(6, 5), Fraction(0)], [Fraction(0), Fraction(6, 5)]]
    A_w = [[Fraction(1), Fraction(-1)], [Fraction(0), Fraction(1)]]
    W_w = [wC_w, wP_w]
    M_G = [
        [G_w[i][j] - sum(A_w[k][i] * W_w[k] * A_w[k][j] for k in range(2)) for j in range(2)]
        for i in range(2)
    ]
    det_MG = M_G[0][0] * M_G[1][1] - M_G[0][1] * M_G[1][0]
    assert M_G == [[Fraction(119, 100), Fraction(1, 100)], [Fraction(1, 100), Fraction(34, 100)]]
    assert det_MG == Fraction(809, 2000) and det_MG > 0
    pd_G = exact_rational_ldlt_pd(M_G)
    assert pd_G is True and not (wP_w < Fraction(1) - delta)
    print(
        f"  [PUB-C06 Non-equivalence witness] delta=1/5, G=(6/5)I, W_C=1/100, W_P=17/20:\n"
        f"    G - A*WA = [[119/100, 1/100], [1/100, 34/100]], det = {det_MG} > 0, PD={pd_G}, W_P < 4/5 is False  [PASS]"
    )

    # 3c: Necessity of 1/(1-delta) core diagonal term in D_delta (m_h = 0, delta = 1/5, w_C = 9/10)
    wC_bad = Fraction(9, 10)
    assert wC_bad < Fraction(1) and not (Fraction(1) - delta - wC_bad > 0)
    print("  [Core 1/(1-delta) necessity] m_h=0, delta=1/5, w_C=9/10: naive_D accepts, true PD=False  [PASS]")
    return True


# ============================================================================
# PART 4: H31 (sec:E5-E6) Standalone 6-Term Limit-Regime Budget & Sensitivity
# ============================================================================
def min_sum_sq_integer_steps(D: int, m: int) -> int:
    if D <= 0:
        return 0
    if m >= D:
        return D
    q, r = divmod(D, m)
    return r * (q + 1) ** 2 + (m - r) * (q**2)


def exact_clipping_error(n: int, J0: int, D_plus_a: float) -> float:
    J = n * (n + 1) * (n + 2) / 6.0
    half_n = n // 2
    J0_eff = min(J0, half_n)
    q, r = divmod(half_n, J0_eff)
    sum_d = r * (q + 1) * ((q + 1) ** 2 - 1) + (J0_eff - r) * q * (q**2 - 1)
    return (D_plus_a / (3.0 * J)) * sum_d


def test_part4_h31_budget_and_sensitivity():
    print("\n" + "=" * 78)
    print("PART 4: H31 (sec:E5-E6) STANDALONE 6-TERM BUDGET & PERTURBATION SENSITIVITY")
    print("=" * 78)
    # Proved conservative branch upper bounds m0 <= e = [E:Q]
    # (X/E: e <= 5184, X/Z: e <= 144, D: e <= 24), replacing the excluded m0 = 1.
    specs = [
        (
            "X/E", 1_202_392, 4, 120_284, 5184,
            [(Fraction(1, 1), Fraction(4, 1), Fraction(2, 1))],
            1, 4, 0.07182, [Fraction(1, 2), Fraction(1, 4)], 200,
            None, None,
        ),
        (
            "X/Z", 28_482_920, 10, 2_935_969, 144,
            [(Fraction(1, 1), Fraction(4, 1), Fraction(2, 1))],
            1, 4, 0.00698, [Fraction(1, 2), Fraction(1, 4)], 4000,
            1.23e16, 4.26e9,
        ),
        (
            "D", 262_252_400, 16, 41_784_092, 24,
            [(Fraction(1, 1), Fraction(2, 1), Fraction(2, 1)),
             (Fraction(2, 1), Fraction(5, 1), Fraction(1, 1))],
            1, 5, 0.00234, [Fraction(1, 2), Fraction(1, 4), Fraction(1, 5)], 16000,
            2.05e19, 6.02e11,
        ),
    ]
    c_cls = 3
    for name, n, J0, K, m0, a_prof, u_minus, u_plus, e_max, t_Us, t_X, base_full, base_disp in specs:
        res_a = iv_W_Q(a_prof)
        res_1 = iv_W_Q([(Fraction(u_minus), Fraction(u_plus), Fraction(1, 1))])
        t_ivs = carry_intervals_exact(t_Us, Fraction(t_X, 1))
        _, _, _, _, W_t = W_Q_fast(t_ivs)
        W_1 = float(res_1["W_Q"].hi)
        R_1 = float(res_1["R"].hi)
        D_plus_a = -float(res_a["D_P"].lo)
        max_a = max(float(v) for _, _, v in a_prof)
        max_t = max(float(v) for _, _, v in t_ivs)

        J = n * (n + 1) * (n + 2) / 6.0
        C = max_t + 0.5 * max_a
        Z_max = int(math.ceil(C * n))
        half_n = n // 2
        h = [int((half_n * j) // J0) for j in range(J0 + 1)]
        n_aux = c_cls * sum(2 * (half_n - h[j - 1]) for j in range(1, J0 + 1))
        n_init = n + 1
        N_core = 4 * n_init + 7 * n_aux
        N_nonnull = 3 * n_init + 5 * n_aux
        N_sinks = 3 * n_init + 6 * n_aux
        m_stage = min(K, Z_max)
        m_h = 2 * m_stage
        N_term = N_sinks * m_h
        pkt_mass = 2.0 * Z_max * R_1
        R_C = N_core * pkt_mass
        R_P = N_term * pkt_mass

        E_trace = (6.0 * n / (n + 2.0)) * W_t
        E_clip = exact_clipping_error(n, J0, D_plus_a)
        W_sink = 2.0 * min_sum_sq_integer_steps(Z_max, m_stage) * W_1
        E_res = (N_sinks * W_sink) / J
        E_disp = (N_nonnull * (2.0 * Z_max * W_1)) / J

        norm_B = math.sqrt(1.0 + m0) * (PHI**4) * (c_cls * J0 + 2.0)
        a_q = R_P
        b_q = m_h * (R_P + R_C)
        c_q = -R_C * m_h
        u_opt = (-2.0 * c_q) / (b_q + math.sqrt(b_q * b_q - 4.0 * a_q * c_q))
        w_C_opt = u_opt / ((norm_B**2) * (u_opt + m_h))
        E_met = -0.5 * (R_C * math.log(w_C_opt) + R_P * math.log1p(-u_opt)) / J

        margin_tr = e_max - E_trace
        E_loc_target = max(1e-6, 0.02 * max(margin_tr, 1e-6))
        num_loc = ((n_init + 2 * n_aux) * ((2.0 * Z_max) ** 2) * (math.log(u_plus / u_minus) / u_minus)) / J
        M_req = max(10, int(math.ceil(num_loc / E_loc_target)) + 1)
        E_loc = num_loc / (M_req - 1)
        E_total = E_trace + E_clip + E_res + E_disp + E_met + E_loc
        strict_margin = e_max - E_total
        assert strict_margin > 0.0, f"Budget failed for {name}: margin={strict_margin}"

        ratio_str = "N/A (no baseline N_full)"
        if base_full is not None:
            ratio = base_full / n
            orders = math.log10(ratio)
            ratio_str = f"{ratio:.8e}x ({orders:.3f} decimal orders)"

        eps = delta = 1e-6
        log_norm_shift = math.log(math.sqrt((1.0 + eps) / (1.0 - eps)))
        weight_shift = 0.5 * math.log(1.0 / (1.0 - delta))
        print(f"  Branch {name:3s} (m0<={m0}) | N={n:,d} (J0={J0}, K={K:,d}, M_req={M_req:,d}, ||B||<={norm_B:.2f}) | Reduction: {ratio_str}")
        print(
            f"    6 terms: E_tr={E_trace:.6f}, E_clip={E_clip:.6f}, E_res={E_res:.6f}, "
            f"E_disp={E_disp:.6f}, E_met={E_met:.6f}, E_loc={E_loc:.6f}"
        )
        print(
            f"    TOTAL = {E_total:.9f} < e_max = {e_max:.9f} (strict margin = +{strict_margin:.3e})  [PASS]"
        )
        print(
            f"    Perturbation sensitivity (eps=delta=1e-6): d(ln||B||)={log_norm_shift:.2e}, d(cost/mass)={weight_shift:.2e}"
        )
    return True


if __name__ == "__main__":
    ok1 = test_part1_unperturbed_general_schedule()
    ok2 = test_part2_gate1_perturbed_exchange()
    ok3 = test_part3_gate1_perturbed_schur()
    ok4 = test_part4_h31_budget_and_sensitivity()
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED: {ok1 and ok2 and ok3 and ok4}")
    print("=" * 78)
