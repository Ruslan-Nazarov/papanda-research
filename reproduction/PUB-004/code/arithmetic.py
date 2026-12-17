"""Generate or replay the arithmetic certificate. Replay uses the standard library only."""
import json
from pathlib import Path
from math import gcd,prod
from functools import lru_cache
DIR=Path(__file__).resolve().parent.parent/'evidence'
BASES=(2,3,5,7,11,13,17,19,23,29,31,37,41)
LIMIT=3317044064679887385961981

def mr(n):
    if n<2:return False
    for a in BASES:
        if n==a:return True
        if n%a==0:return False
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in BASES:
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True

class Generator:
    def __init__(self):
        from certified_primality import PrimalityCertifier
        self.C=PrimalityCertifier();self.factors={}
    def is_prime(self,n):return self.C.is_prime(n)
    def factor_certified(self,n):
        f=dict(sorted(self.C.factor_certified(n).items()));self.factors[str(n)]=f;return f
    def finish(self,report):
        data={'factorizations':self.factors,'pocklington':self.C.pocklington_proofs,'report':report}
        (DIR/'arithmetic_certificate.json').write_text(json.dumps(data,indent=1,sort_keys=True)+'\n')
        print('Generated:',len(self.factors),'factorizations;',len(self.C.pocklington_proofs),'Pocklington proofs')

class Replay:
    def __init__(self):
        self.data=json.loads((DIR/'arithmetic_certificate.json').read_text());self.used=set();self.proven=set()
    @lru_cache(None)
    def is_prime(self,n):
        if n<LIMIT:return mr(n)
        if not mr(n):return False
        proof=self.data['pocklington'][str(n)];F=int(proof['F']);w=proof['witnesses']
        assert F==prod(int(q)**int(e) for q,(e,a) in w.items())
        assert F*F>n and (n-1)%F==0 and gcd(F,(n-1)//F)==1
        for q,(e,a) in w.items():
            q=int(q);assert 2<=q<n and e>=1 and self.is_prime(q)
            assert pow(a,n-1,n)==1 and gcd(pow(a,(n-1)//q,n)-1,n)==1
        self.proven.add(str(n));return True
    def factor_certified(self,n):
        self.used.add(str(n));f=dict(sorted((int(p),int(e)) for p,e in self.data['factorizations'][str(n)].items()))
        assert all(p>=2 and e>=1 and self.is_prime(p) for p,e in f.items())
        assert prod(p**e for p,e in f.items())==n
        return f
    def finish(self,report):
        assert json.loads(json.dumps(report))==self.data['report']
        assert self.used==set(self.data['factorizations'])
        assert self.proven==set(self.data['pocklington'])
        print('PASS:',len(self.used),'factorizations;',len(self.proven),'Pocklington proofs; exact classification matches')

def backend(generate):return Generator() if generate else Replay()
