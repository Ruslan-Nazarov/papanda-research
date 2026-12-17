"""New, independent reimplementation of selected elementary checks; not original PHYS code."""
from fractions import Fraction as F
from math import isqrt
import mpmath as mp
import sys
print('Python',sys.version.split()[0], 'mpmath',mp.__version__)
a,b,d,k,Y,C2=F(9,100000),F(63,200),F(68491,100000),F(1680000,2473),F(50,53047),F(22468879468420441,3407070000)
Q=lambda y:a+b*y+d*y**4
s=lambda y:(b*y+4*d*y**4)/Q(y)

def exp_upper(x,n=40):
    t=S=F(1)
    for i in range(1,n+1):
        t=t*x/i; S+=t
    assert x<n+2
    return S+t*x/(n+1)/(1-x/(n+2))
checks=[('normalization',a+b+d==1),('exp(3)<21',exp_upper(F(3))<21),('21Y<.02',21*Y<F(1,50)),('slope Q bound',3*d*F(1,50)**3/b<F(1,1000)),('monotonicity yW',k*Y/(1+k*Y)+s(Y)<2),('m(Y)<97 squared',Y**2*C2<97**2*(1+k*Y)*Q(Y)),('S0<256 squared',C2*Y**2<256**2*a),('reciprocal slopes',F(1,4)+F(1000,3001)<F(7,12)),('exponent bound',F(4)*F(3001,1000)*3/(4+F(3001,1000))<F(5145,1000)),('exp bound',exp_upper(F(5145,1000))<172),('strict upper bound',F(1,2000)*(256+97*171*F(7,12))==F(39727,8000)<5)]
for label,ok in checks:
    assert ok,label
    print('PASS A08',label)
# Reimplement the outward rational interval integration from APP005 §1.2.
# For A>0,z=e/y², the primitive of g(A,z) is (y*sqrt(A)-sqrt(A*y²+e))/A.
# Every square root below is bounded by integer isqrt on a decimal grid.
D=10**65
def sqrt_iv(x):
    assert x>=0
    j=isqrt(x.numerator*D*D//x.denominator)
    return F(j,D),F(j+1,D)
def h_iv(A,y,e):
    l,u=sqrt_iv(A*y*y+e); p,q=sqrt_iv(A)
    return e/(u+q*y),e/(l+p*y)
def G_iv(A,p,q,e):
    pl,pu=h_iv(A,p,e); ql,qu=h_iv(A,q,e)
    return max(F(0),(pl-qu)/A),(pu-ql)/A
def f_iv(y):
    l,u=sqrt_iv(1+k*y);return 1/u,1/l
def enclosure(e,n=800):
    qt=lambda y:a+b*y+(d-e)*y**4
    lower=upper=F(0)
    # quadratically spaced nodes resolve the boundary layer; fixed and deterministic.
    for i in range(n):
        p=Y*F(i,n)**2;q=Y*F(i+1,n)**2
        gl,_=G_iv(qt(q),p,q,e);_,gu=G_iv(qt(p),p,q,e)
        fl,_=f_iv(q);_,fu=f_iv(p)
        # outward round each positive term to avoid enormous common denominators.
        x=gl*fl*D;z=gu*fu*D
        lower+=F(x.numerator//x.denominator,D)
        upper+=F(-(-z.numerator//z.denominator),D)
    cl,cu=sqrt_iv(C2); al,_=sqrt_iv(a)
    tail=e*Y**5/(10*a*al)
    return cl*max(F(0),lower-tail),cu*upper
for label,e,target in [('e=1e-17',F(1,10**17),'below'),('e=1e-16',F(1,10**16),'above'),('e_lo',F('1.243750e-17'),'below'),('e_hi',F('1.244875e-17'),'above')]:
    lo,hi=enclosure(e)
    print('C03',label,'enclosure approximate endpoints',float(lo),float(hi))
    assert (hi<F(1,10) if target=='below' else lo>F(1,10)),label
    print('PASS C03',target)
mp.mp.dps=65
m=lambda q:mp.mpf(q.numerator)/q.denominator
am,bm,dm,km,ym,cm=map(m,[a,b,d,k,Y,C2]);cm=mp.sqrt(cm)
qm=lambda y:am+bm*y+dm*y**4
w=lambda y:cm/mp.sqrt((1+km*y)*qm(y))
S0=mp.quad(w,[0,ym]);print('S0 numerical',mp.nstr(S0,45))
assert abs(S0-mp.mpf('147.7390419843697521978400731549126857902'))<mp.mpf('1e-36')
print('PASS S0 numerical')
print('TOTAL: 11 exact A08 inequalities, 4 exact C03 interval checks, 1 numerical S0 check')
