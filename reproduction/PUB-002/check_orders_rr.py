"""Independent Laurent-series/Riemann--Roch check of archived CF orders.
Does not import the original continued-fraction or Hilbert-symbol implementation.
Test inputs and reported orders are transcribed from ALG_2POLE_G replay.
"""
import sympy as s
from math import isqrt
Y=s.Symbol('y')
CASES=[
(Y**6+1,[(5,3),(7,3),(11,3)],3),
(Y**8+1,[(5,4),(7,4),(11,4)],4),
(Y**6+3,[(5,3),(7,3),(11,3)],3),
(Y**8+6*Y**4+4,[(7,4),(11,4),(13,4)],4),
((Y**3+Y)**2+2*(Y**2+1),[(5,4),(11,4),(13,4)],4),
((Y**4+Y)**2+2*(Y**3+1),[(5,5),(7,5),(11,5)],5),
(Y**6-2*Y**4-7*Y**2-8,[(5,5),(7,5),(11,5)],5),
(Y**6+Y+1,[(5,31),(7,67),(11,117)],None),
(Y**6+2*Y**2+Y+1,[(5,11),(7,9),(11,85)],None),
(Y**8+Y+1,[(5,142),(7,86),(11,301)],None),
]
def series(poly,n,p=None):
    # S(u)^2 = u^(2d) p(1/u), S(0)=1.
    a=poly.all_coeffs(); v=[1]
    for i in range(1,n):
        t=(a[i] if i<len(a) else 0)-sum(v[j]*v[i-j] for j in range(1,i))
        v.append((int(t)*pow(2,-1,p))%p if p else s.Rational(t,2))
    return v

def rank_mod(A,p,n):
    A=[[int(x)%p for x in row] for row in A]; r=0
    for j in range(n):
        i=next((i for i in range(r,len(A)) if A[i][j]),None)
        if i is None:continue
        A[r],A[i]=A[i],A[r]; inv=pow(A[r][j],-1,p)
        row=[x*inv%p for x in A[r][j:]]
        for k in range(r+1,len(A)):
            c=A[k][j]
            if c: A[k][j:]=[(x-c*y)%p for x,y in zip(A[k][j:],row)]
        r+=1
        if r==len(A):break
    return r

def has_unit(poly,m,p=None):
    d=poly.degree()//2
    if m<d:return False
    S=series(poly,2*m,p); n=m-d+1
    # A_rev - B_rev S = O(u^(2m)); eliminate A_rev (degree <= m).
    A=[[S[k-i] for i in range(n)] for k in range(m+1,2*m)]
    return (rank_mod(A,p,n) if p else s.Matrix(A).rank())<n

def verify_exact(poly,m,p=None):
    assert has_unit(poly,m,p),(poly,m,p)
    for q in s.factorint(m):
        assert not has_unit(poly,m//int(q),p),(poly,m,p,q)

if __name__=='__main__':
    total=0; rational=0
    for expr,orders,m in CASES:
        P=s.Poly(expr,Y,domain='QQ')
        assert s.gcd(P,P.diff()).degree()==0
        for prime,order in orders:
            assert s.isprime(prime) and prime>2
            F=s.Poly(expr,Y,modulus=prime)
            assert s.gcd(F,F.diff()).degree()==0
            verify_exact(P,order,prime);total+=1
            print(f'PASS RR mod {prime}: {expr}; exact order {order}',flush=True)
        if m is not None:
            verify_exact(P,m);rational+=1
            print(f'PASS RR over Q: {expr}; exact order {m}',flush=True)
        else:
            assert len(set(v for _,v in orders))>1
    print(f'PASS {total} finite-field exact orders, {rational} rational exact orders; 3 distinct-order nontorsion certificates')
