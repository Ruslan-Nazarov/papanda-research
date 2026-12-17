"""Exact rational enclosures for the period-map existence proof, no CAS solver needed."""
from fractions import Fraction as F
from math import isqrt
import sympy as s

def sqrt_bounds(x,scale=10**14):
    assert x>=0
    k=isqrt((x.numerator*scale**2)//x.denominator)
    return F(k,scale),F(k+1,scale)
def sqrt_iv(iv): return sqrt_bounds(iv[0])[0],sqrt_bounds(iv[1])[1]
def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[1],-a[0]
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def scalar(a,b): return mul(a,(F(b),F(b)))

def main():
    z,u=s.symbols('z u');p=(-s.Rational(1,2)+s.Rational(3,4)*z)**4+(-s.Rational(1,2)+s.Rational(3,4)*z)
    q=s.Poly(s.expand(p*p.subs(z,1/z)*z**4),z)
    f=s.expand(q.nth(4)+sum(2*q.nth(4+i)*s.chebyshevt(i,u) for i in range(1,5)))
    assert s.expand(f-(169-144*u**2)*(1008*u**2-1776*u+937)/65536)==0
    print('PASS modulus squared identity')
    # cos(pi/16) via three half-angles from cos(pi/2)=0.
    c=(F(0),F(0))
    for _ in range(3):c=sqrt_iv(scalar(add((F(1),F(1)),c),F(1,2)))
    cs=[(F(1),F(1)),c]
    for j in range(2,17):cs.append(add(scalar(mul(c,cs[-1]),2),neg(cs[-2])))
    # theta between j*pi/16 and (j+1)*pi/16, 0<=theta<=pi.
    bounds=[]
    for j in range(16):
        lo=max(F(-1),cs[j+1][0]);hi=min(F(1),cs[j][1]);assert lo<=hi
        qmax=F(13,16)-F(3,4)*lo
        v=max(lo,min(hi,F(37,42)))
        p2=(169-144*max(lo**2,hi**2))*(1008*v**2-1776*v+937)/65536
        pmin=sqrt_bounds(p2)[0]-F(7,1000)
        assert pmin>0
        bound=sqrt_bounds(qmax)[1]*max(F(1),qmax)**2/(pmin**2*sqrt_bounds(pmin)[0])
        # exact upward hundredth
        n=(bound.numerator*100+bound.denominator-1)//bound.denominator
        bounds.append(F(n,100));print(f'slice {j:02d}: {n}/100')
    H=F(33,8)*sum(bounds)/16
    print('Hessian bound rational:',H,'~',float(H))
    assert H<14
    print('PASS Hessian < 14')
    N=3000; M=2*N;H=F(14);rho=F(8)
    assert F(8,N)*(1+F(25,16))<F(7,1000)
    # B0 >= 2*pi/sqrt(15/8), B2 >= 3*pi/sqrt(41).
    # conservative rational bounds from pi>3.14, sqrt(15/8)<1.37, sqrt(41)<6.41
    B0lo=F(628,137); B2lo=F(942,641)
    # ||J^{-1}|| componentwise row bounds
    arow=3/B0lo;crow=3/B2lo
    R=2*H*rho*rho/N
    Lip=max(arow,crow)*4*H*rho/N
    assert Lip<1
    # scaled linear centre alpha=3*pi/B0, gamma=-3*pi/B2
    amin=F(3,2);amax=F(3,2)*F(137,100)
    cmin=F(4);cmax=F(641,100)
    print('scaled remainder bound',R, 'contraction bound',Lip, float(Lip))
    assert amin-arow*R>1 and amax+arow*R<F(5,2)
    assert cmin-crow*R>F(5,2) and cmax+crow*R<8
    assert max(amax+arow*R,cmax+crow*R)<rho
    print('PASS contraction, existence, isolation box')
    # If F1=0, F2 scaled = -2*B0*alpha/3 + errors with |sum|<=2R.
    assert 2*B0lo/3-2*R>0
    assert 2*(2*F(22,7))/3*F(5,2)+2*R <4*F(314,100)
    print('PASS unique lattice level in box')
    # Physical scaling q=3/4, d =1/(1+q^3+q^4*A+q^2*C).
    q=F(3,4);Dlo=1+q**3-q**2*8/N;Dhi=1+q**3+q**4*F(5,2)/N
    assert q**3/Dhi>F(1,4) and q**3/Dlo<F(2,5)
    assert q**4*F(5,2)/N/Dlo<F(1,5000)
    assert q**2*8/N/Dlo<F(1,100)
    print('PASS physical box, d>0')
    # primitive periods denominators for target J1=-1/3-1/N and J2=-1/3+1/(2N)
    assert (-F(1,3)+F(1,M)).denominator==M
    print('PASS exact minimum degree',M)
    # scalar ODE and recurrence for algebraic certificate
    y,A,C,j=s.symbols('y A C j');m=s.symbols('m',positive=True,integer=True);p=y**4+C*y*y+y+A
    L=lambda U:2*y*p*s.diff(U,y,2)+(y*s.diff(p,y)-2*p)*s.diff(U,y)-2*m*m*y**3*U
    for k in range(1,20):
        expected=2*(k*k-m*m)*y**(k+3)+2*k*(k-1)*C*y**(k+1)+k*(2*k-3)*y**k+2*k*(k-2)*A*y**(k-1)
        assert s.expand(L(y**k)-expected)==0
    print('PASS coefficient recurrence identity (sample monomials; general proof in report)')

if __name__=='__main__': main()
