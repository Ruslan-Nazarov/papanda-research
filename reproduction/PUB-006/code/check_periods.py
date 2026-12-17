"""Independent exact interval audit of the old REALBOX degree 1123 / sequence claim.
Only Fraction and integer square root for the certificate. No floating decisions.
See REPORT for analytic Laurent quadrature error and homology prerequisites.
"""
from fractions import Fraction as F
from math import isqrt
S=10**65

def lo(x): return F((x*S).__floor__(),S)
def hi(x): return F((x*S).__ceil__(),S)
class I:
    def __init__(self,a,b=None):
        self.l=F(a); self.h=F(a if b is None else b); assert self.l<=self.h
    def __add__(a,b):
        b=iv(b); return I(lo(a.l+b.l),hi(a.h+b.h))
    __radd__=__add__
    def __neg__(a): return I(-a.h,-a.l)
    def __sub__(a,b):return a+-iv(b)
    def __rsub__(a,b):return iv(b)+-a
    def __mul__(a,b):
        b=iv(b);v=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(lo(min(v)),hi(max(v)))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=iv(b);assert b.l*b.h>0;return a*I(lo(1/b.h),hi(1/b.l))
    def __rtruediv__(a,b):return iv(b)/a
    def sq(a):return I(0 if a.l<=0<=a.h else lo(min(a.l*a.l,a.h*a.h)),hi(max(a.l*a.l,a.h*a.h)))
    def sqrt(a):
        assert a.l>=0
        return I(F(isqrt((a.l*S*S).__floor__()),S),F(isqrt((a.h*S*S).__floor__())+1,S))
    def bound(a):return max(abs(a.l),abs(a.h))
    def show(a):return f'[{float(a.l):.16g},{float(a.h):.16g}] (display only)'
def iv(a):return a if isinstance(a,I) else I(a)
class C:
    def __init__(self,r=0,i=0):self.r=iv(r);self.i=iv(i)
    def __add__(a,b):b=cv(b);return C(a.r+b.r,a.i+b.i)
    __radd__=__add__
    def __neg__(a):return C(-a.r,-a.i)
    def __sub__(a,b):return a+-cv(b)
    def __rsub__(a,b):return cv(b)+-a
    def __mul__(a,b):b=cv(b);return C(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=cv(b);d=b.r.sq()+b.i.sq();assert d.l>0
        return C((a.r*b.r+a.i*b.i)/d,(a.i*b.r-a.r*b.i)/d)
    def __rtruediv__(a,b):return cv(b)/a
    def sqrt(a):
        # Principal branch; only used with strictly positive real part.
        assert a.r.l>0
        r=(( (a.r.sq()+a.i.sq()).sqrt()+a.r)/2).sqrt()
        return C(r,a.i/(2*r))
def cv(a):return a if isinstance(a,C) else C(a)

def check():
    # Rectangle for local isolation; center taken from approximate quadrature,
    # not assumed to be a zero. Radius 10^-9 in sup norm.
    a=F('0.00115305402668');c=F('-0.00375025221926');rho=F(1,10**9);m=1123
    assert 0<a-rho<a+rho<F(115306,10**8) # 0.00115306
    assert -F(375026,10**8)<c-rho<c+rho<0
    print('PASS isolation rectangle inside stated bounds')
    # Analytic annulus for complex contour factor, |z| in [.9,1.1].
    # u=.75 z; |u| in [.675,.825], |v|<=1.325.
    # |u^2-.25|>.20, |u-(1±i sqrt3/2)|>.49; p0 product >.04802.
    assert F(27,40)**2-F(1,4)>F(1,5)
    assert (F(33,40)+F(49,100))**2<F(7,4)
    assert F(1,5)*F(49,100)**2>F(48,1000)
    perturb=F(115306,10**8)+F(375026,10**8)*F(53,40)**2
    assert perturb<F(11,1000)
    assert (F(53,40)*F(33,40))**2<36*F(37,1000)
    # Laurent error for trapezoid average: both tails, bound 6 on circles.
    n=512;r=F(9,10);R=F(11,10)
    err=6*(1/(R**n-1)+r**n/(1-r**n))
    assert err<F(1,10**19)
    print('PASS Laurent tail < 1e-19 for both normalized periods')
    # roots of unity: start cos(pi/2)=0, half-angle eight times gives cos(pi/512)?
    # for n=512, angle 2pi/n=pi/256: seven halvings from pi/2.
    cs=I(0)
    for _ in range(7): cs=((1+cs)/2).sqrt()
    sn=(1-cs.sq()).sqrt();step=C(cs,sn)
    z=C(1);J1=C();J2=C();rt3=I(3).sqrt();zeta=C(F(-1,2),rt3/2);z2=zeta*zeta
    for j in range(n):
        u=z*F(3,4);v=u-F(1,2);vv=v*v;p0=vv*vv+v
        # W0 = u sqrt(1-.25/u^2) sqrt(7/4) sqrt(1+u/(center-r1)) sqrt(1+u/(center-r2))
        w=u*(1-F(1,4)/(u*u)).sqrt()*C(I(F(7,4)).sqrt())*(1+u/C(-1,-rt3/2)).sqrt()*(1+u/C(-1,rt3/2)).sqrt()
        g=v*u/w
        J1=J1+g/(1+(a+c*vv)/p0).sqrt()
        J2=J2+g/(1+(a+c*z2*vv)/(zeta*p0)).sqrt()
        z=z*step
    J1=J1/n;J2=J2/n
    # Add independent Laurent tail to both components. J1 target rational.
    t=-F(1,3)-F(2,3*m)
    e1=(J1.r-t).bound()+err;e2=J2.i.bound()+err
    print('normalized period residual bound',float(e1),float(e2))
    assert e1<F(1,10**11) and e2<F(1,10**11)
    # F=(2/sqrt3 Re I2, Im I1+2pi/3); target (0,-4pi/(3m)).
    # normalized I2 imaginary part gives first residual, J1 real second residual.
    assert max(8*e2,F(44,7)*e1)<F(1,10**10)
    print('PASS period residual < 1e-10')
    # Hessian bound on larger rectangle 0<=A<=.001154, -.003751<=C<=0.
    # On original contours |v|<=1.25; perturb <.0071; independently recompute old 16 slices.
    Amax=F(115306,10**8);Cmax=F(375026,10**8)
    E=Amax+Cmax*F(25,16)
    assert E<F(8,1000)
    cos=I(0)
    for _ in range(3):cos=((1+cos)/2).sqrt()
    cs=[I(1),cos]
    for j in range(2,17):cs.append(2*cos*cs[-1]-cs[-2])
    bounds=[]
    for j in range(16):
        l=max(F(-1),cs[j+1].l);h=min(F(1),cs[j].h)
        qmax=F(13,16)-F(3,4)*l;v=max(l,min(h,F(37,42)))
        p2=(169-144*max(l*l,h*h))*(1008*v*v-1776*v+937)/65536
        pmin=I(p2).sqrt().l-F(8,1000);assert pmin>0
        B=I(qmax).sqrt().h*max(F(1),qmax)**2/(pmin**2*I(pmin).sqrt().l)
        bounds.append(F((B*100).__ceil__(),100))
    H=F(33,8)*sum(bounds)/16
    assert H<14
    print('PASS Hessian bound',H,'<14')
    # Rouché on 1/4 circles, original proof; extends to rectangle and line from origin.
    assert E<F(27,256)
    print('PASS smoothness by Rouche')
    # J^{-1} row norm bounds from original Jensen inequalities.
    B0lo=F(628,137);B2lo=F(942,641);norm=3/min(B0lo,B2lo)
    # derivative deviation per entry <=14(Amax+Cmax), sup row norm <=2 times.
    dev=14*(Amax+Cmax);Lip=norm*2*dev
    assert Lip<F(1,3) and dev<min(B0lo,B2lo)/3
    assert norm*max(8*e2,F(44,7)*e1)+Lip*rho<rho
    print('PASS contraction maps isolation square to interior; Lipschitz bound',float(Lip))
    # Reviewer patch: explicit sign assertions. J=(1/3)[[-B0,-B2],[-B0,B2]], each entry of DF
    # differs from J by at most dev on R; B0>=B0lo, B2>=B2lo.
    assert -B0lo/3+dev<0   # F1_A<0 and F2_A<0
    assert -B2lo/3+dev<0   # F1_C<0
    assert B2lo/3-dev>0    # F2_C>0
    print('PASS signs F1_A<0,F1_C<0,F2_A<0,F2_C>0 on rectangle (explicit assertions)')
    # physical scaling b fixed slightly >1/4, solve q bracket for all sequence points.
    b=F(250001,10**6);ql=F(6929,10000);qh=F(6936,10000)
    # G(q)=(1-b)q^3-b(1+Aq^4+Cq^2)
    assert (1-b)*ql**3-b*(1-Cmax*ql**2)<0
    assert (1-b)*qh**3-b*(1+Amax*qh**4)>0
    assert 3*(1-b)*ql**2-4*b*Amax*qh**3>0
    assert 0<b*qh*Amax<F(1,5000)
    assert b*Cmax/ql<F(1,100) and F(1,4)<b<F(2,5)
    print('PASS physical box for ALL sequence points, b fixed',b,'upper a',float(b*qh*Amax))
    # m=1 mod 3 -> second period denominator m or divisor? gcd((m-1)/3,m)=1.
    from math import gcd
    for m in [1123,1126,1129,6001,1000000]:
        assert m%3==1 and gcd((m-1)//3,m)==1
        assert (-F(1,3)+F(1,3*m)).denominator==m
    print('PASS primitive lattice sample; general gcd proof in REPORT')
    print('ALL EXACT CHECKS PASSED')
if __name__=='__main__':check()
