#!/usr/bin/env python3
from collections import Counter, deque
from functools import lru_cache
from fractions import Fraction
from math import prod, isqrt
from pathlib import Path
import json
from certified_primality import PrimalityCertifier
assert __debug__, 'Run without -O'
C=PrimalityCertifier()
@lru_cache(None)
def fac(n): return C.factor_certified(n)
def M(p):
    assert p%3==1
    return (p*p+p+1)//3
def f(p): return Fraction(p*p,M(p))
def primes():
    p=7
    while True:
        if C.is_prime(p): yield p
        p+=6
def bound(S,m,banned):
    assert len(S)<=m and not S.intersection(banned)
    a=prod((f(p) for p in S),start=Fraction(1)); rem=m-len(S)
    if rem:
        for p in primes():
            if p not in S and p not in banned:
                a*=f(p); rem-=1
                if not rem: break
    return a
T=list(range(50*3**6+1))
for p in range(2,isqrt(len(T)-1)+1):
    if T[p]==p:
        for j in range(p*p,len(T),p):
            if T[j]==j: T[j]=p
def small_fac(n):
    d=Counter()
    while n>1:
        p=T[n]; d[p]+=1; n//=p
    return d
smooth={}
for n in range(1,len(T)):
    d=small_fac(n)
    if all(p%3==1 and e<=2 for p,e in d.items()): smooth[n]=d
W7={7,19,127,5419,31}
assert all(C.is_prime(p) for p in W7)
assert all(M(p)%r==0 for p,r in zip([7,19,127,5419],[19,127,5419,31]))
def search(J,m):
    jf=small_fac(J); banned=set(jf); lower=J*bound(set(),m,banned)
    lo=-(-lower.numerator//lower.denominator)
    counts=Counter(); sols=[]; unresolved=[]
    for I in range(lo,J*3**m):
        fd=smooth.get(I)
        if fd is None or set(fd)&banned: continue
        counts['candidates']+=1
        S=set(fd); Q=deque(sorted(S)); known=Counter(); dead=False
        if len(S)>m: counts['seed_size']+=1; continue
        while Q and not dead:
            p=Q.popleft()
            if J==1 and p>3_000_000: continue
            for r,e in fac(M(p)).items():
                assert r%3==1
                known[r]+=e
                if r in banned:
                    if known[r]>jf[r]: dead=True; break
                else:
                    if known[r]+fd.get(r,0)>2: dead=True; break
                    if r not in S:
                        S.add(r); Q.append(r)
                        if len(S)>m: dead=True; break
        if dead: counts['closure_or_capacity']+=1; continue
        if len(S)==m:
            ratio=prod((f(p) for p in S),start=Fraction(1)); Qprod=prod(M(p) for p in S)
            if ratio==Fraction(I,J) and all(Qprod%(p**3)!=0 for p in S): sols.append((sorted(S),I,J))
            else: counts['exact_ratio_or_capacity']+=1
            continue
        if J*bound(S,m,banned)>I: counts['lower_bound']+=1; continue
        if J==1:
            with7=S|W7
            yes_impossible=len(with7)>m or bound(with7,m,set())>I
            no_impossible=7 in S or bound(S,m,{7})>I
            if yes_impossible and no_impossible: counts['seven_split']+=1; continue
        unresolved.append((I,J,sorted(S)))
    assert counts['candidates']==sum(v for k,v in counts.items() if k!='candidates')+len(sols)+len(unresolved)
    return {'J':J,'m':m,'counts':dict(counts),'solutions':sols,'unresolved':unresolved}
def main():
    closed=[search(1,m) for m in range(1,8)]
    assert all(not x['solutions'] and not x['unresolved'] for x in closed),closed
    print('Closed m=1..7:',[(r['m'],r['counts']) for r in closed],flush=True)
    js=[j for j in range(2,301) if all(p%3==1 for p in small_fac(j))]; assert len(js)==35
    low=[search(j,m) for j in js for m in range(1,5)]
    low += [search(j,m) for j in js if j<=50 for m in (5,6)]
    assert all(not r['unresolved'] for r in low)
    sols=[s for r in low for s in r['solutions']]
    assert sols==[([7],49,19),([13],169,61),([13,61],793,97),([19],361,127),([7,19],931,127)],sols
    print('Low leakage candidates:',sum(r['counts'].get('candidates',0) for r in low),'solutions:',sols,flush=True)
    Path(__file__).with_name('small_subsystems_certificate.json').write_text(json.dumps({'closed':closed,'low_leakage':low,'primality':C.summary()},indent=2)+'\n')
if __name__=='__main__': main()
