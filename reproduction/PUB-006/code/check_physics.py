"""Numerical diagnostics only: rounded roots, no exact root assertion.
Use original contour branches but independent physical quadratures and inverse branch checks.
"""
import mpmath as mp
mp.mp.dps=70
D=mp.mpf

def get(m,n):
    zeta=mp.exp(2j*mp.pi/3);tab=[]
    for k in range(n):
        u=D(3)/4*mp.exp(2j*mp.pi*k/n);v=u-D(1)/2;p0=v**4+v
        W=u*mp.sqrt(1-D(1)/4/u**2)*mp.sqrt(D(7)/4)*mp.sqrt(1+u/(-1-1j*mp.sqrt(3)/2))*mp.sqrt(1+u/(-1+1j*mp.sqrt(3)/2))
        tab.append((v,p0,v*u/W))
    delta=D(2)/(3*m) if m==1123 else D(2)/m
    def fun(A,C):
        j1=sum(g/mp.sqrt(1+(A+C*v*v)/p) for v,p,g in tab)/n
        j2=sum(g/mp.sqrt(1+(A+C*zeta**2*v*v)/(zeta*p)) for v,p,g in tab)/n
        return j1.real+D(1)/3+delta,j2.imag
    A,C=mp.findroot(fun,(D('0.001153'),D('-.00375')) if m==1123 else (D('0.000647'),D('-.002105')))
    if m==1123:
        b=D('0.250001');q=mp.findroot(lambda q:(1-b)*q**3-b*(1+A*q**4+C*q*q),D('.693'))
    else:q=D(3)/4
    d=1/(1+q**3+q**4*A+q*q*C);a=d*q**4*A;b=d*q**3;c=d*q*q*C
    return A,C,q,a,b,c,d

def run(m):
    A,C,q,a,b,c,d=get(m,512);A0,C0,*_=get(m,256)
    assert max(abs(A-A0),abs(C-C0))<D('1e-40')
    print('m',m,'A,C',mp.nstr(A,28),mp.nstr(C,28),'a,b,c,d',*[mp.nstr(s,18) for s in (a,b,c,d)])
    assert 0<a<D('.0002') and D('.25')<b<D('.4') and abs(c)<D('.01')
    # recurrence at rounded parameters; compare logarithmic time to direct integral.
    u=[D(0)]*(m+5);u[m]=D(1)
    for j in range(m-1,-1,-1):
        u[j]=-(2*(j+2)*(j+1)*C*u[j+2]+(j+3)*(2*j+3)*u[j+3]+2*(j+4)*(j+2)*A*u[j+4])/(2*(j*j-m*m))
    # H may have enormous scale; rescale coefficients by u0. Do not call this an exact polynomial certificate.
    u0=u[0];u=[x/u0 for x in u[:m+1]]
    print('relative terminal residuals',mp.nstr(abs(u[1]),5),mp.nstr(abs(u[2]+3*A*u[3]),5))
    def p(v):return v**4+C*v*v+v+A
    def U(v):return mp.polyval(u[::-1],v)
    Bcoef=[D(j)*u[j]/m for j in range(2,m+1)][::-1]
    def B(v):return mp.polyval(Bcoef,v)
    def H(y):
        v=y/q;return U(v)+B(v)*mp.sqrt(p(v))
    h0=H(D(0));assert h0!=0
    def P(y):return a+b*y+c*y*y+d*y**4
    def T(y):return mp.quad(lambda s:s/mp.sqrt(P(s)),[0,y])
    def Tlog(y):return mp.log(H(y)/h0)/(m*mp.sqrt(d))
    errors=[]
    for y in map(D,['1e-7','1e-4','.001','.01','.1','1']):
        err=abs(Tlog(y)-T(y));errors.append(err);assert err<D('1e-30'),(m,y,err)
    print('PASS six numerical log-time comparisons; max error',mp.nstr(max(errors),8))
    # Negative turning point: divide quartic by its near-zero root, then remove square-root endpoint.
    yr=mp.findroot(P,-a/b);assert yr<0
    def quot(s):return b+c*(s+yr)+d*(s**3+s*s*yr+s*yr**2+yr**3)
    TN=4*mp.sqrt(-yr)*mp.quad(lambda t:abs(yr*(1-t*t))/mp.sqrt(quot(yr*(1-t*t))),[0,1])
    hminus=U(D(0))-B(D(0))*mp.sqrt(A)
    TN_log=mp.log(hminus/h0)/(m*mp.sqrt(d));assert abs(TN-TN_log)<D('1e-30')
    # Invert the strictly increasing physical T, compare two roots of U(v)=const
    y1=mp.findroot(lambda y:Tlog(y)-D('.3')*TN,(D('.0005'),D('.002')))
    y2=mp.findroot(lambda y:Tlog(y)-D('.7')*TN,(D('.001'),D('.003')))
    ym=mp.findroot(lambda y:Tlog(y)-TN/2,(y1,y2))
    N=h0*hminus;h=h0*mp.exp(m*mp.sqrt(d)*D('.3')*TN);target=(h+N/h)/2
    assert max(abs(U(y1/q)-target),abs(U(y2/q)-target))<D('1e-30')*max(1,abs(target))
    assert B(y1/q)*B(y2/q)<0 and abs(B(ym/q))<D('1e-30')*max(1,abs(U(ym/q)))
    print('PASS two-branch relation, TN=',mp.nstr(TN,15),'y1,y2,ym',*[mp.nstr(x,12) for x in (y1,y2,ym)],'z_mid',mp.nstr(1/ym-1,10))
    print('T(1), L(1)',mp.nstr(T(D(1)),15),mp.nstr(mp.quad(lambda y:1/mp.sqrt(P(y)),[0,1]),15))
    return a,b,c,d
if __name__=='__main__':
    for m in (1123,6000):run(m)
    print('NUMERICAL CHECKS PASSED; not interval results or observation fit')
