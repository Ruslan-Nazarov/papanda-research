"""Numerical illustration only; exact construction/isolation is in REPORT.md."""
import mpmath as m
m.mp.dps=45
N=3000
zeta=m.exp(2*m.pi*1j/3)
q=m.mpf(3)/4

def table(n):
    out=[]
    r1=m.mpc('0.5',m.sqrt(3)/2);r2=r1.conjugate(); center=-m.mpf('0.5')
    for k in range(n):
        u=q*m.exp(2*m.pi*1j*k/n);y=center+u
        W=u*m.sqrt(1-m.mpf('0.25')/u**2)*m.sqrt(m.mpf(7)/4)*m.sqrt(1+u/(center-r1))*m.sqrt(1+u/(center-r2))
        p=y**4+y
        assert abs(W*W-p)<m.mpf('1e-40')
        out.append((y,p,y*u/W))
    return out

def run(n):
    tab=table(n)
    def periods(alpha,gamma):
        a=alpha/N;c=gamma/N
        I1=2*m.pi*1j/n*sum(f/m.sqrt(1+(a+c*y*y)/p) for y,p,f in tab)
        I2=2*m.pi*1j/n*sum(f/m.sqrt(1+(a+c*zeta**2*y*y)/(zeta*p)) for y,p,f in tab)
        return I1,I2
    def f(alpha,gamma):
        I1,I2=periods(alpha,gamma)
        return N*2*m.re(I2)/m.sqrt(3),N*(m.im(I1)+2*m.pi/3)+2*m.pi
    a,c=m.findroot(f,(m.mpf('1.94'),-m.mpf('6.31')))
    A=a/N;C=c/N;d=1/(1+q**3+q**4*A+q**2*C)
    print('samples',n)
    for k,v in [('alpha',a),('gamma',c),('A',A),('C',C),('a_phys',d*q**4*A),('b_phys',d*q**3),('c_phys',d*q**2*C),('d_phys',d)]:print(k,m.nstr(v,30))
    I1,I2=periods(a,c)
    print('period1/(2pi i)',m.nstr(I1/(2*m.pi*1j),30))
    print('period2/(2pi i)',m.nstr(I2/(2*m.pi*1j),30))
    return a,c
if __name__=='__main__':
    x=run(256);y=run(512)
    assert max(abs(a-b) for a,b in zip(x,y))<m.mpf('1e-20')
    print('PASS agreement of two quadratures (not interval certification)')
