"""Exact coefficient recurrence; the large root is specified in REPORT.md, not expanded here."""
import sympy as s

def coefficients(m,A,b,C):
    # p = v^4 + C*v^2 + b*v + A. All inputs exact; domain supports +,* and /.
    A,b,C=map(s.sympify,(A,b,C));u=[s.S(0)]*(m+5);u[m]=s.S(1)
    for j in range(m-1,-1,-1):
        u[j]=-(2*(j+2)*(j+1)*C*u[j+2]+(j+3)*(2*j+3)*b*u[j+3]+2*(j+4)*(j+2)*A*u[j+4])/(2*(j*j-m*m))
    return u[:m+1]

def check(m,A,b,C):
    v=s.symbols('v');p=v**4+C*v*v+b*v+A
    u=coefficients(m,A,b,C)
    assert u[1]==0 and b*u[2]+3*A*u[3]==0 if m>=3 else u[1]==0 and b*u[2]==0
    U=sum(c*v**i for i,c in enumerate(u));B=s.cancel(s.diff(U,v)/(m*v))
    assert s.expand(s.diff(U,v)-m*v*B)==0
    assert s.expand(p*s.diff(B,v)+s.diff(p,v)*B/2-m*v*U)==0
    assert not s.expand(U**2-p*B**2).has(v) and s.expand(U**2-p*B**2)!=0
    print('PASS m=',m,'norm=',s.expand(U**2-p*B**2))

if __name__=='__main__':
    for case in [(2,1,0,0),(3,0,1,0),(5,-8,12,4),(8,-71,96,10),(10,1585,960,-50)]:check(*case)
    # Test the recurrence loop at the target size over an exact finite field, on
    # an unrelated specialization. NOT an evaluation at the isolated algebraic point.
    p=1000003;m=6000;A,b,C=1,1,-1;u=[0]*(m+5);u[m]=1
    for j in range(m-1,-1,-1):
        n=2*(j+2)*(j+1)*C*u[j+2]+(j+3)*(2*j+3)*b*u[j+3]+2*(j+4)*(j+2)*A*u[j+4]
        u[j]=-n*pow(2*(j*j-m*m),-1,p)%p
    assert all((2*(j*j-m*m)*u[j]+2*(j+2)*(j+1)*C*u[j+2]+(j+3)*(2*j+3)*b*u[j+3]+2*(j+4)*(j+2)*A*u[j+4])%p==0 for j in range(m))
    print('PASS 6000 recurrence steps at unrelated modular specialization; not a root certificate')
