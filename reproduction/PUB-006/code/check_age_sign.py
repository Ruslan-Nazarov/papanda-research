"""Exact bound for the sign in P04, independent interval panel reconstruction."""
from fractions import Fraction as F
from math import isqrt

def sqrtlo(x):
    S=10**24;return F(isqrt((x*S*S).__floor__()),S)
def sqrthi(x):return sqrtlo(x)+F(1,10**24)
def cbrtlo(x):
    S=10**18;l=0;h=2*S
    while h-l>1:
        m=(l+h)//2
        if F(m,S)**3<=x:l=m
        else:h=m
    return F(l,S)

def check():
    # I1,I2 each decrease with b, because b+(1-b)t^6 increases with b.
    # On t panel: numerator lower/upper from endpoint powers separately.
    worst=None
    for j in range(30):
        l=F(1,4)+F(j,200);h=l+F(1,200)
        # kappa abs <= (44/7)/(942/641) * q0^-2
        kap=F(44,7)/F(942,641)/cbrtlo((l/(1-l))**2)
        I1=F(0);I2=F(0)
        # accumulate fixed outward rounded sums to avoid exploding denominators
        S=10**22
        for i in range(256):
            u=F(i,256);v=F(i+1,256)
            dh=h+(1-h)*v**6;dl=l+(1-l)*u**6
            a=2*(1-v**8)/(dh*sqrthi(dh))/256
            b=2*v**4*(1-u**4)/(dl*sqrtlo(dl))/256
            I1+=F((a*S).__floor__(),S);I2+=F((b*S).__ceil__(),S)
        gap=I1-kap*I2
        assert gap>3,(j,float(gap))
        worst=gap if worst is None else min(worst,gap)
    print('PASS 30 b cells x 256 t panels; lower gap > 3; min approximate lower bound',float(worst))
    print("PASS T'(0)<-3/2 on [1/4,2/5]")
if __name__=='__main__':check()
