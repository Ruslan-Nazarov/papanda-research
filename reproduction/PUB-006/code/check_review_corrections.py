from fractions import Fraction as F
from math import gcd
import sympy as s

def check(test, label):
    if not test: raise AssertionError(label)
    print('PASS',label)
a=F(9,100000); C2=F(22468879468420441,3407070000); yB=F(235,10**12)
lo=F(124375,10**22); hi=F(1244875,10**23)
check(C2*yB**2/a < F(64,10**6)**2,'C02 conditional bound at r<=1: Delta < 6.4e-5 Mpc')
check(lo/(a*yB**2)>F(25,10)*10**6 and hi/(a*yB**2)<F(251,100)*10**6,'C03 stiff/radiation ratio at stipulated yB between 2.50e6 and 2.51e6')
check(F(2680000)**2 < a/hi and a/lo < F(2700000)**2,'C03 equality redshift 2.68e6 < 1+z < 2.70e6')
check(F(12,7)**2<3 and F(9)*F(22,7)/(4*F(12,7))==F(33,8),'B3 prefactor bound using pi<22/7 and sqrt3>12/7')
# At v=0 H=H0, H'=0, H''=m*H0/sqrt(A). Chain rule for U=(H+N/H)/2.
v=s.symbols('v', real=True); m,H0,A,N=s.symbols('m H0 A N',positive=True)
H=H0 + m*H0*v**2/(2*s.sqrt(A)); U=(H+N/H)/2
check(s.simplify(s.diff(U,v,2).subs(v,0)-m*H0/(2*s.sqrt(A))*(1-N/H0**2))==0,'B5 exact endpoint second derivative identity')
# Sequence: gcd(m,(m-1)/3)=1 follows from m=3k+1; symbolic identity.
k=s.symbols('k',integer=True,nonnegative=True)
check(s.expand((3*k+1)-3*k)==1,'primitive denominator Bezout identity')
# A=0: U=v^3+1/2, B=v, p=v^4+v.
p=v**4+v; U=v**3+s.Rational(1,2); B=v
check(s.expand(U**2-p*B**2)==s.Rational(1,4) and s.expand(s.diff(U,v)-3*v*B)==0 and s.expand(p*s.diff(B,v)+s.diff(p,v)*B/2-3*v*U)==0,'smooth limit degree-three polynomial identities')
print('ALL 7 CORRECTION CHECKS PASSED')
