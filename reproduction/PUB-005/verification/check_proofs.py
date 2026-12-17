"""Fresh proof identities and numerical diagnostics, not the lost PHYS programs."""
import sympy as s
import mpmath as mp
from fractions import Fraction as F
import sys
print('Python',sys.version.split()[0],'SymPy',s.__version__,'mpmath',mp.__version__)
y,v,a,b,d,k,e,V=s.symbols('y v a b d k e V', positive=True)
Q=a+b*y+d*y**4
ys=v/s.sqrt(a)-b*v**2/(2*a**2)+5*b**2*v**3/(8*a**s.Rational(7,2))
assert s.expand(s.series(ys*s.sqrt(Q.subs(y,ys)),v,0,4).removeO()-v)==0
print('PASS inverse coordinate through cubic order')
ph=s.series(1/s.sqrt(1+k*y)/(Q+y*s.diff(Q,y)/2),y,0,4).removeO()
phv=s.series(ph.subs(y,ys),v,0,4).removeO().expand()
coeff=[1/a,-(a*k+3*b)/(2*a**s.Rational(5,2)),(3*a*a*k*k+8*a*b*k+24*b*b)/(8*a**4),-5*(a*k+3*b)*(a*a*k*k+7*b*b)/(16*a**s.Rational(11,2))]
for j,c in enumerate(coeff):
    assert s.simplify(phv.coeff(v,j)-c)==0
    print('PASS phi',j,s.factor(c))
root=s.sqrt(V*V+e)
I=[V-root+s.sqrt(e), (V*V-V*root+e*s.asinh(V/s.sqrt(e)))/2, V**3/3-root**3/3+e*root-2*e**s.Rational(3,2)/3, V**4/4-V*root*(2*V*V-3*e)/8-3*e*e*s.asinh(V/s.sqrt(e))/8]
for j,mom in enumerate(I):
    assert s.simplify(s.diff(mom,V)-V**j*(1-V/root))==0
    assert mom.subs(V,0)==0
    print('PASS kernel moment',j)
# Expand with z=sqrt(e), replacing asinh by its exact logarithmic form.
z=s.symbols('z',positive=True)
expected=[z-z*z/(2*V), z*z*(s.log(2*V/z)/2-s.Rational(1,4)), z*z*V/2-2*z**3/3, z*z*V**2/4+s.Rational(3,8)*z**4*s.log(z)]
for j,mom in enumerate(I):
    expr=mom.subs(e,z*z).rewrite(s.log)
    got=s.series(expr,z,0,5).removeO().expand(force=True)
    diff=s.expand(got-expected[j]); diff=s.expand_log(diff,force=True).expand()
    if j==3: diff=s.simplify(diff-s.expand(diff).coeff(z,4)*z**4) if not diff.has(s.log(z)) else diff
    # Compare terms strictly below z^4 and coefficient of z^4 log(z).
    low=s.series(diff,z,0,4).removeO().expand()
    assert s.simplify(low)==0,(j,low)
    assert s.simplify(s.expand(diff).coeff(s.log(z)).coeff(z,4))==0,(j,diff)
    print('PASS moment asymptotics',j)
assert s.simplify(-coeff[1]/4-(a*k+3*b)/(8*a**s.Rational(5,2)))==0
assert s.simplify(b/(4*a**s.Rational(5,2))-coeff[1]/4-(a*k+5*b)/(8*a**s.Rational(5,2)))==0
assert s.simplify(s.Rational(3,16)*coeff[3]+15*(a*k+3*b)*(a*a*k*k+7*b*b)/(256*a**s.Rational(11,2)))==0
print('PASS beta, Gamma correction, gamma')
# Pointwise derivatives and integral primitive for envelope inequalities.
A,Z=s.symbols('A Z',positive=True)
g=1/s.sqrt(A)-1/s.sqrt(A+Z)
assert s.simplify(s.diff(g,Z)-1/(2*(A+Z)**s.Rational(3,2)))==0
assert s.simplify(s.diff(g,A)-((A+Z)**(-s.Rational(3,2))-A**(-s.Rational(3,2)))/2)==0
B,F0=s.symbols('B F0',positive=True)
assert s.simplify(s.factor(s.diff((y-s.sqrt(y*y+F0*B*B))/s.sqrt(a),y)-g.subs({A:a,Z:a*F0*(B/y)**2})))==0
q=s.symbols('q',nonnegative=True);h=1-(1+q)**(-s.Rational(1,2))
assert s.simplify(s.diff(h,q,2)+s.Rational(3,4)*(1+q)**(-s.Rational(5,2)))==0
print('PASS monotonicity, A06 primitive, Jensen curvature')
# A05 numerical diagnostics (not interval proof); high precision, fixed parameters.
mp.mp.dps=85
for label,pars in [('generic',('2','0.6','0.3333333333333333333333333333','0.1428571428571428571428571429','0.6666666666666666666666666667')),('zero b,k',('1','0','0.3','0','0.8')),('physical',('0.00009','0.315','0.68491',str(mp.mpf(1680000)/2473),str(mp.mpf(50)/53047)))]:
    aa,bb,dd,kk,YY=map(mp.mpf,pars)
    QQ=lambda x:aa+bb*x+dd*x**4
    ff=lambda x:1/mp.sqrt(1+kk*x)
    G=lambda x:ff(x)/QQ(x)**mp.mpf('1.5')
    A0=aa**(-mp.mpf('1.5'));A1=-(aa*kk+3*bb)/(2*aa**mp.mpf('2.5'))
    # subtract exactly the first two Taylor terms.  O(cutoff) diagnostic only.
    cutoff=mp.mpf('1e-24')*YY
    FP=mp.quad(lambda x:(G(x)-A0-A1*x)/x**2-G(x)*x**4,[cutoff,YY/1000,YY/10,YY])-A0/YY+A1*mp.log(YY)
    beta=(aa*kk+3*bb)/(8*aa**mp.mpf('2.5'));Gamma=(aa*kk+5*bb)/(8*aa**mp.mpf('2.5'))+FP/2
    phi2=(3*aa**2*kk**2+8*aa*bb*kk+24*bb**2)/(8*aa**4)
    gamma=-15*(aa*kk+3*bb)*(aa**2*kk**2+7*bb**2)/(256*aa**mp.mpf('5.5'))
    print('NUMERIC',label,'gamma',mp.nstr(gamma,12))
    for ee in (mp.mpf('1e-4'),mp.mpf('1e-6'),mp.mpf('1e-8'),mp.mpf('1e-10')):
        # Dimensionless perturbation relative to a Y²; stable direct rationalized kernel.
        ee*=aa*YY**2
        def integrand(x):
            if x==0:return 1/mp.sqrt(aa)
            Qx=QQ(x); R=ee*(1-x**6)/x**2; rt=mp.sqrt(Qx+R); rq=mp.sqrt(Qx)
            return ff(x)*R/(rq*rt*(rq+rt))
        ell=mp.sqrt(ee/aa)
        nodes=sorted(set([mp.mpf(0),ell/10,ell,ell*10,YY/2,YY]))
        nodes=[x for x in nodes if x<=YY]
        actual=mp.quad(integrand,nodes)
        base=mp.sqrt(ee)/aa+beta*ee*mp.log(ee/(4*aa))+Gamma*ee-2*phi2*ee**mp.mpf('1.5')/3
        rem=(actual-base-gamma*ee**2*mp.log(ee))/ee**2
        print('  e',mp.nstr(ee,7),'remainder/e²',mp.nstr(rem,12))
        assert mp.isfinite(rem)
print('All symbolic assertions passed. Numerical remainder values are diagnostic, not certified.')
