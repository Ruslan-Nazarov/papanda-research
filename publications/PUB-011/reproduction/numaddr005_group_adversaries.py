#!/usr/bin/env python3
"""NUM-ADDR-005 — group-adversary lower bounds for h(C_B(N^d)) (exact exhaustive search, no LP/MILP).

This is part 1 of the cell run as run_fgv0qm53qkdm6pyz3wdgcv35f1 (stdout recorded in
results/group_adversary_results.json). That run was cancelled during (d=3, B=6) to respect the
60 s budget; the default list below therefore stops at (d=3, B=5).

What is computed, for given d and B:
  * all surjections pi: Z^d -> G, G abelian of order B (invariant-factor form), given by images of e_i;
  * for each such pi, every class c of G that contains no point of U_{B-1} = {x : prod(x_i+1) <= B-1};
    the set A = pi^{-1}(c) is the false set of a predicate of index B (motion congruence = ker pi);
  * these sets are periodic mod B, so they are represented on (Z/B)^d;
  * beta_group = exact minimum number of residues hitting all of them (iterative deepening branch & bound).
Then h(C_B(N^d)) >= |U_{B-1}| + beta_group (points of U_{B-1} are forced and hit none of these sets).
If beta_group = tau_d(B) = |U_B| - |U_{B-1}|, the upper bound h <= |U_B| (N4-THM-03) makes h = |U_B| exact.
Usage: python3 numaddr005_group_adversaries.py            (d=2: B<=12; d=3: B<=5; well under 1 s each)
"""
import itertools, json, sys
from math import prod

def invariant_factor_groups(n):
    divs = [d for d in range(2, n + 1) if n % d == 0]
    out = set()
    def build(chain, p):
        if p == n:
            out.add(tuple(chain)); return
        for d in divs:
            if (n // p) % d == 0 and (not chain or d % chain[-1] == 0):
                build(chain + [d], p * d)
    build([], 1)
    return sorted(out) if n > 1 else [()]

def U(B, d):
    return [x for x in itertools.product(range(B), repeat=d) if prod(xi + 1 for xi in x) <= B]

def group_false_sets(B, d):
    pts = list(itertools.product(range(B), repeat=d)); idx = {p: i for i, p in enumerate(pts)}
    interior = U(B - 1, d) if B > 1 else []
    sets = set()
    for G in invariant_factor_groups(B):
        elems = list(itertools.product(*[range(n) for n in G]))
        add = lambda a, b: tuple((x + y) % n for x, y, n in zip(a, b, G))
        mul = lambda k, g: tuple((k * x) % n for x, n in zip(g, G))
        zero = tuple(0 for _ in G)
        for gens in itertools.product(elems, repeat=d):
            span = {zero}; frontier = [zero]
            while frontier:
                nf = []
                for e in frontier:
                    for g in gens:
                        s = add(e, g)
                        if s not in span: span.add(s); nf.append(s)
                frontier = nf
            if len(span) != B: continue
            def pi(x):
                v = zero
                for xi, g in zip(x, gens): v = add(v, mul(xi, g))
                return v
            hit = {pi(y) for y in interior}
            img = {}
            for p in pts: img.setdefault(pi(p), []).append(idx[p])
            for c, members in img.items():
                if c not in hit: sets.add(sum(1 << i for i in members))
    return pts, sets

def min_hitting_exact(sets, limit):
    sets = sorted(sets, key=lambda s: bin(s).count("1"))
    red = []
    for s in sets:
        if not any((t & s) == t for t in red): red.append(s)
    def search(chosen, k):
        best = None
        for s in red:
            if s & chosen == 0 and (best is None or bin(s).count("1") < bin(best).count("1")): best = s
        if best is None: return True
        if k == 0: return False
        b = best
        while b:
            low = b & -b
            if search(chosen | low, k - 1): return True
            b ^= low
        return False
    for k in range(limit + 1):
        if search(0, k): return k, len(red)
    return None, len(red)

def tau_d(n, d):
    if d == 1: return 1
    return sum(tau_d(n // a, d - 1) for a in range(1, n + 1) if n % a == 0)

if __name__ == "__main__":
    res = {}
    for d, Bmax in ((2, 12), (3, 5)):
        for B in range(2, Bmax + 1):
            pts, sets = group_false_sets(B, d)
            k, nred = min_hitting_exact(sets, tau_d(B, d))
            res[f"d={d},B={B}"] = {"group_adversaries": len(sets), "beta_group_exact": k, "boundary": tau_d(B, d),
                                   "U_B": len(U(B, d)), "U_Bminus1": len(U(B - 1, d))}
            print(d, B, res[f"d={d},B={B}"], flush=True)
    json.dump(res, sys.stdout, indent=1)
