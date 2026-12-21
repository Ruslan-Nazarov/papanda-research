"""Independent rational audit. Input only the original witness data. --compare reads freshly created local caches only at the end."""
from fractions import Fraction as F
import os,sys,json,itertools as I, math,collections,pathlib
sys.set_int_max_str_digits(0)
assert __debug__
os.chdir(pathlib.Path(__file__).resolve().parent)
data=json.load(open("author/logs/stage23_witnesses_17g.json"))
assert data["scale"]==10000 and len(data["witnesses"])==530
W={}; specs={}
for w in data["witnesses"]:
 s=w["id"].removeprefix("B-22-FJ-")
 assert sum(w["p_num"])==10000 and min(w["p_num"])>=0
 if w["omega_lb"] not in (39,17,14):continue
 a,b=w["v5_max"],w["v7_max"]
 assert (a,b)==({"21":1,"22":2,"2INF":99}[s.split('-')[0]],99 if s.endswith('7DIV') else 0)
 assert w["m"]==len(w["th_vec"])==w["omega_lb"]-3-int(bool(b))
 assert specs.setdefault(s,(a,b,w["th_vec"]))==(a,b,w["th_vec"])
 key=(s,w["b15"],w["x45"],w["b21"],w["x63"])
 assert key not in W
 W[key]=w["p_num"]
assert len(W)==330 and len(specs)==6
def coeff(th):
 # exact integer mass, one common denominator H. Compute values on the whole grid via affine range updates.
 states={1:1}; H=1; M2=F(1); discard=F(0); Z=F(0)
 grid=[F(0)]*145
 primes=[p for p in range(11,200) if all(p%i for i in range(2,math.isqrt(p)+1))]
 for p,t in zip(primes,th):
  d=p-1; w=1000-t; assert 0<t<=500
  Z+=M2*F(10**6,4*t*w*d*d)
  M2*=1+F(1000*(3*p-1),w*d*d)
  S=[0]*145; T=[0]*145
  denom=w*p**10; K=[denom]+[1000*p**(10-i) for i in range(1,11)]
  nxt=collections.defaultdict(int)
  excess=0
  for m,c in states.items():
   j=t*d//(1000*m)+1
   if j<=144:S[j]+=1000*c*m; T[j]+=t*d*c
   for i in range(10):
    k=m*(1+i); num=c*(K[i]-K[i+1])
    if k<=16000:nxt[k]+=num
    else:excess+=num*k
  u=v=0
  for j in range(1,145):
   u+=S[j]; v+=T[j]
   grid[j]+=F(j*u-v,H*d*w)+discard*F(j*1000,d*w)
  discard=discard*(1+F(1000,w*d))+F(excess,H*denom)+F(sum(m*c for m,c in states.items())*1000,H*denom)*(12+F(1,d))
  states=nxt;H*=denom
 G=[grid[1]]+[grid[i+1]-2*grid[i]+grid[i-1] for i in range(1,144)]
 assert min(G)>=0
 return G,Z
def ratios(v,q,r):
 # full second moment minus explicit head, no geometric-tail code reused
 if not v:return [F(1)],F(1),F(0)
 n=min(v,7 if q==5 else 5)
 z=[F(1)]+[r/(q-1)**i for i in range(n+1)]
 if v==n:z[-1]=F(0)
 h=[x-y for x,y in zip(z,z[1:])]
 full=sum(x*(i+1)**2 for i,x in enumerate(h))
 if not z[-1]:return h,full,F(0)
 u=F(1,q-1);total=1+r*(3/(1-u)+2*u/(1-u)**2)
 return h,total,total-full
br=[0,0,0,1,1]; X=range(5)
mats=[[1+(j==br[x])+(x==y) for x in X] for j,y in I.product(range(2),X)]
def bound(s,c):
 v,y,_=specs[s];G,Z=DP[s];h,j,k,l,a,b=c
 pp=W[s,j or 0,k or 0,a or 0,b or 0]
 p=[F(i,10000) for i in pp]
 r=[F(1,5-h-(br[i]==j)-(i==k)) for i in X]
 u=[F(1,7-l-(br[i]==a)-(i==b)) if y else F(0) for i in X]
 def mix(z,all3):
  return max(sum(z[i]*(m[i]-1+all3) for i in X) for m in mats)
 loss=mix([p[i]*r[i] for i in X],0)*{1:0,2:F(1,4),99:F(1,3)}[v]
 if y:
  loss+=mix([p[i]*u[i] for i in X],0)/5+mix([p[i]*r[i]*u[i] for i in X],1)*F(6,5)*{1:1,2:F(5,4),99:F(4,3)}[v]
 L=[ratios(v,5,z) for z in r];R=[ratios(y,7,z) for z in u]
 extra=0
 for A,B in [(L,R),(R,L)]:
  for latter in (0,1):
   z=[p[i]*A[i][2]*((B[i][1]-B[i][0][0]) if latter else B[i][0][0]) for i in X]
   assert min(z)>=0
   extra+=max(sum(z[i]*m[i]**2 for i in X) for m in mats)
 # Integer pointwise maxima over all ten choices at every active knot.
 H=math.lcm(*(z.denominator for i in X for z in [p[i]*f*g for f in L[i][0] for g in R[i][0]]))
 terms=[0]*144
 for i,j in I.product(range(len(L[0][0])),range(len(R[0][0]))):
  N=(i+1)*(j+1)
  z=[int(p[x]*L[x][0][i]*R[x][0][j]*H) for x in X]
  if not any(z):continue
  A,B=sum(z[:3]),sum(z[3:]); U,V=max(z[:3]),max(z[3:])
  # assigned point either in selected branch (m=3), or opposite (m=2)
  for t in range(3*N):
   f=max(N-t,0);d=max(2*N-t,0)-f;e=3*N-t-f-d
   terms[t]+=f*(A+B)+max(A*d+max(U*e,V*d),B*d+max(V*e,U*d))
 return loss+Z*extra+sum(x*z for x,z in zip(terms,G) if x)/H
DP={}; answers={}; summary={}
def proj(c):
 return tuple(x if i%3==0 or x in range(2 if i%3==1 else 5) else None for i,x in enumerate(c))
for s,(a,b,th) in specs.items():
 DP[s]=coeff(th)
 def opts(n,m):return list(I.product((False,True),[None,*range(n)],[None,*range(m)]))
 best=0; count=0
 for n,m in [(2,5),(2,6),(3,8),(3,9)]:
  for r,t in I.product(opts(n,m),opts(n,m) if b else [(False,None,None)]):
   c=proj(r+t);key=s,c
   if key not in answers:answers[key]=bound(s,c)
   val=answers[key];assert val<1
   best=max(best,val);count+=1
 summary[s]=dict(n=count,max_num=str(best.numerator),max_den=str(best.denominator),ceil15=math.ceil(best*10**15))
 print(s,count,summary[s]['ceil15'],flush=True)
assert sum(x['n'] for x in summary.values())==44622 and len(answers)==3996
if '--compare' in sys.argv:
 import pickle
 dp=pickle.load(open("results/dp_exact_authors.pkl","rb"))
 for s,(g,z) in DP.items():
  assert g==[dp[s]['W0']]+dp[s]['D2'][1:] and z==dp[s]['Cq']
 rows=pickle.load(open("results/full_config_sweep_rigorous.pkl","rb"))
 assert len(rows)==len(set((s,n,c) for s,n,c,_ in rows))==44622
 for s,n,c,v in rows:assert answers[s,proj(c)]==v
 print("870 coefficients and 44622 bounds equal exactly")
json.dump(summary,open("results/independent_exact.json","w"),indent=2)
print("PASS",len(W),"target witnesses",len(answers),"effective inputs")
