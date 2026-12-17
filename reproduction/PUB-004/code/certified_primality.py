#!/usr/bin/env python3
"""
Certified Deterministic Primality & Factorization Module (OP03-GEMINI-015, A01 Repair).

Contract (Sorenson & Webster, "Strong pseudoprimes to twelve prime bases",
Math. Comp. 86 (2017), 985-1003, arXiv:1509.00864, DOI:10.1090/mcom/3134, Theorem 1.1):
  - PSI_12 = 318665857834031151167461  (smallest strong pseudoprime to first 12 prime bases 2..37)
  - PSI_13 = 3317044064679887385961981 (smallest strong pseudoprime to first 13 prime bases 2..41)
  - Strict n < PSI_13 with all 13 prime bases (2..41) is 100% deterministic.
  - For n >= PSI_13, recursive Pocklington-Lehmer certification is required on n - 1:
      exact factorization check, recursive certification of every prime q | F,
      F | (n - 1), gcd(F, (n - 1) // F) == 1, F^2 > n, and explicit witnesses a_q.
  - If certification cannot be completed, status is "UNKNOWN" (raises PrimalityUnknownError
    in boolean wrapper; NEVER silently prunes as prime or composite).
"""

import math
from typing import Dict, List, Optional, Tuple
from sympy import factorint

PSI_12 = 318665857834031151167461
PSI_13 = 3317044064679887385961981
BASES_12 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
BASES_13 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


class PrimalityUnknownError(RuntimeError):
    """Raised when primality cannot be deterministically certified."""


def miller_rabin_bases(n: int, bases: Tuple[int, ...]) -> bool:
    """Return True iff n is a strong probable prime to all given bases."""
    if n < 2:
        return False
    for a in bases:
        if n == a:
            return True
        if n % a == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


class PrimalityCertifier:
    """Stateful deterministic primality certifier with full audit logging."""

    def __init__(self, witness_limit: int = 1000):
        self.witness_limit = witness_limit
        self.cache: Dict[int, str] = {}
        self.pocklington_proofs: Dict[str, dict] = {}
        self.seen_args: set = set()
        self.max_arg: int = 0
        self.args_in_psi12_psi13: set = set()
        self.args_ge_psi13: set = set()

    def certify(self, n: int) -> str:
        """Return 'PRIME', 'COMPOSITE', or 'UNKNOWN' with full deterministic certification."""
        n = int(n)
        self.seen_args.add(n)
        if n > self.max_arg:
            self.max_arg = n
        if PSI_12 <= n < PSI_13:
            self.args_in_psi12_psi13.add(n)
        elif n >= PSI_13:
            self.args_ge_psi13.add(n)

        if n in self.cache:
            return self.cache[n]
        if n < 2:
            self.cache[n] = "COMPOSITE"
            return "COMPOSITE"

        # 13-base strong probable prime test
        if not miller_rabin_bases(n, BASES_13):
            self.cache[n] = "COMPOSITE"
            return "COMPOSITE"

        # Strict n < PSI_13: 100% deterministic by Sorenson & Webster (2017, Thm. 1.1)
        if n < PSI_13:
            self.cache[n] = "PRIME"
            return "PRIME"

        # n >= PSI_13: require recursive Pocklington-Lehmer proof
        # First check if a quick extra MR base rejects a composite (like PSI_13 itself)
        extra_bases = (43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
        if not miller_rabin_bases(n, extra_bases):
            self.cache[n] = "COMPOSITE"
            return "COMPOSITE"

        status = self._prove_pocklington(n)
        self.cache[n] = status
        return status

    def _prove_pocklington(self, n: int) -> str:
        facs = factorint(n - 1)
        # Verify exact product of untrusted oracle factorization
        prod_check = 1
        for p, e in facs.items():
            p_int, e_int = int(p), int(e)
            if p_int < 2 or e_int < 1:
                return "UNKNOWN"
            prod_check *= p_int ** e_int
        if prod_check != n - 1:
            return "UNKNOWN"

        F = 1
        R = n - 1
        used_primes: List[Tuple[int, int]] = []
        for q, e in sorted(((int(p), int(ex)) for p, ex in facs.items()), reverse=True):
            q_status = self.certify(q)
            if q_status != "PRIME":
                return "UNKNOWN"
            qe = q ** e
            F *= qe
            R //= qe
            used_primes.append((q, e))
            if F * F > n and math.gcd(F, R) == 1:
                break

        if not (F * F > n and (n - 1) % F == 0 and math.gcd(F, (n - 1) // F) == 1):
            return "UNKNOWN"

        witnesses: Dict[str, List[int]] = {}
        for q, e in used_primes:
            found = False
            for a in range(2, self.witness_limit):
                if pow(a, n - 1, n) != 1:
                    return "COMPOSITE"
                g = math.gcd(pow(a, (n - 1) // q, n) - 1, n)
                if 1 < g < n:
                    return "COMPOSITE"
                if g == 1:
                    witnesses[str(q)] = [e, a]
                    found = True
                    break
            if not found:
                return "UNKNOWN"

        self.pocklington_proofs[str(n)] = {
            "F": str(F),
            "F_sq_gt_n": (F * F > n),
            "witnesses": witnesses,
        }
        return "PRIME"

    def is_prime(self, n: int) -> bool:
        """Boolean deterministic primality test; raises PrimalityUnknownError if UNKNOWN."""
        st = self.certify(n)
        if st == "PRIME":
            return True
        if st == "COMPOSITE":
            return False
        raise PrimalityUnknownError(f"Could not deterministically certify primality of {n}")

    def factor_certified(self, n: int) -> Dict[int, int]:
        """Factor n using sympy.factorint oracle, certifying exact product and every prime factor."""
        n = int(n)
        assert n >= 1
        if n == 1:
            return {}
        fac = factorint(n)
        out: Dict[int, int] = {}
        prod_chk = 1
        for p, e in fac.items():
            p_int, e_int = int(p), int(e)
            assert e_int >= 1
            assert self.is_prime(p_int), f"Factor {p_int} of {n} failed certified primality"
            out[p_int] = e_int
            prod_chk *= p_int ** e_int
        assert prod_chk == n, f"Factorization product mismatch for {n}"
        return out

    def summary(self) -> dict:
        return {
            "max_arg": self.max_arg,
            "distinct_args": len(self.seen_args),
            "args_in_psi12_to_psi13": sorted(self.args_in_psi12_psi13),
            "args_ge_psi13_count": len(self.args_ge_psi13),
            "pocklington_proven_count": len(self.pocklington_proofs),
            "pocklington_proofs": self.pocklington_proofs,
        }


def verify_boundary_pseudoprimes() -> dict:
    """Verify Sorenson-Webster boundary pseudoprimes PSI_12 and PSI_13 with explicit factors."""
    cert = PrimalityCertifier()
    # 1. PSI_12 must pass 12-base MR (2..37), fail base 41, and be rejected by certifier
    assert miller_rabin_bases(PSI_12, BASES_12), "PSI_12 must pass 12-base MR"
    assert not miller_rabin_bases(PSI_12, BASES_13), "PSI_12 must fail 13-base MR (base 41)"
    assert cert.certify(PSI_12) == "COMPOSITE"
    fac_12 = cert.factor_certified(PSI_12)
    assert len(fac_12) >= 2 and math.prod(p ** e for p, e in fac_12.items()) == PSI_12

    # 2. PSI_13 must pass 13-base MR (2..41), yet be rejected by strict n < PSI_13 + Pocklington
    assert miller_rabin_bases(PSI_13, BASES_13), "PSI_13 must pass 13-base MR"
    assert cert.certify(PSI_13) == "COMPOSITE"
    fac_13 = cert.factor_certified(PSI_13)
    assert len(fac_13) >= 2 and math.prod(p ** e for p, e in fac_13.items()) == PSI_13

    return {
        "PSI_12": {
            "value": str(PSI_12),
            "passes_12_bases_2_to_37": True,
            "passes_13_bases_2_to_41": False,
            "certified_status": "COMPOSITE",
            "certified_factors": {str(p): e for p, e in sorted(fac_12.items())},
        },
        "PSI_13": {
            "value": str(PSI_13),
            "passes_13_bases_2_to_41": True,
            "certified_status": "COMPOSITE",
            "certified_factors": {str(p): e for p, e in sorted(fac_13.items())},
        },
    }


if __name__ == "__main__":
    res = verify_boundary_pseudoprimes()
    print("[OK] Boundary pseudoprimes PSI_12 and PSI_13 verified:")
    for k, v in res.items():
        print(f"  {k}: {v}")
