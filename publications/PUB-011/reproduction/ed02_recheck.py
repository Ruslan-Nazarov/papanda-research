#!/usr/bin/env python3
"""NUM-ADDR-ED-02 — independent recheck (reviewer's own code, written without reusing the executor's code).

Part A. Group-adversary bound beta_group(d,B) (claim N5-PROP-03):
  * sublattices K of Z^d of index B are enumerated by Hermite normal form (upper-triangular bases,
    diagonal product B, entries above the diagonal reduced modulo the diagonal of their column);
    this is a different enumeration from the executor's (generators of abstract groups);
  * cosets of K not met by U_{B-1} are the group adversaries (periodic mod B, represented on (Z/B)^d);
  * exact minimum hitting set by branch-and-bound on the smallest un-hit set; a witness is stored.
Part B. Full class C_B(N^d) (all commutative d-tuples of maps on B states, start state 0, every accepting set)
  for (d,B) in {(2,2),(2,3),(2,4),(3,2),(3,3)} on the window [0, B-2+L]^d, L = lcm(1..B) (N5-AUD-03):
  checks (i) U_B meets every false set, (ii) every point of U_{B-1} is forced (singleton false set),
  (iii) no tau_d(B)-1 further points meet all false sets avoiding U_{B-1}  =>  h = |U_B| exactly.
Runtime about 1 s on one core. Output: verification_results.json (same folder as the run).
"""
import itertools, numpy as np, time, json, os
from math import prod, lcm
t0=time.time()
def U(B,d): return [x for x in itertools.product(range(max(B,1)),repeat=d) if prod(xi+1 for xi in x)<=B]
def tau_d(n,d): return 1 if d==1 else sum(tau_d(n//a,d-1) for a in range(1,n+1) if n%a==0)

def hnf_lattices(B,d):
    out=[]
    for diag in itertools.product(*[[k for k in range(1,B+1) if B%k==0]]*d):
        if prod(diag)!=B: continue
        offs=[(i,j) for i in range(d) for j in range(i+1,d)]
        for vals in itertools.product(*[range(diag[j]) for (i,j) in offs]):
            M=np.diag(diag).astype(int)
            for (i,j),v in zip(offs,vals): M[i,j]=v
            out.append(M)
    return out
def coset_key(M,x):
    x=list(x); d=len(x)
    for i in range(d):
        q=x[i]//M[i,i]; x=[x[k]-q*M[i,k] for k in range(d)]
    return tuple(x)
def group_sets(B,d):
    pts=list(itertools.product(range(B),repeat=d)); idx={p:i for i,p in enumerate(pts)}
    inner=U(B-1,d); sets=set(); L=hnf_lattices(B,d)
    for M in L:
        cls={}
        for p in pts: cls.setdefault(coset_key(M,p),[]).append(idx[p])
        hit={coset_key(M,y) for y in inner}
        for c,mem in cls.items():
            if c not in hit: sets.add(sum(1<<i for i in mem))
    return pts,sets,len(L)

def min_hit(sets,kmax):
    S=sorted(sets,key=lambda s:bin(s).count('1'))
    def rec(chosen,k,wit):
        un=[s for s in S if s&chosen==0]
        if not un: return wit
        if k==0: return None
        s=un[0]
        while s:
            low=s&-s
            r=rec(chosen|low,k-1,wit+[low.bit_length()-1])
            if r is not None: return r
            s^=low
        return None
    for k in range(kmax+1):
        r=rec(0,k,[])
        if r is not None: return k,r
    return None,None

rowsA={}
for d,Bmax in ((2,12),(3,5)):
    for B in range(2,Bmax+1):
        pts,sets,nl=group_sets(B,d); t=tau_d(B,d)
        k,w=min_hit(sets,t)
        rowsA[f"d={d},B={B}"]=dict(sublattices=nl,group_adversaries=len(sets),beta_group=k,witness=[pts[i] for i in w],tau=t,
             U_Bm1=len(U(B-1,d)),U_B=len(U(B,d)),h_lower=len(U(B-1,d))+k,closes=(k==t))
        print(d,B,{kk:v for kk,v in rowsA[f"d={d},B={B}"].items() if kk!='witness'},round(time.time()-t0,1),flush=True)

def full_h(B,d):
    L=lcm(*range(1,B+1)); W=B-1+L
    maps=list(itertools.product(range(B),repeat=B))
    comp=lambda f,g: tuple(f[g[i]] for i in range(B))
    commuting=[]
    for tup in itertools.product(maps,repeat=d):
        if all(comp(tup[i],tup[j])==comp(tup[j],tup[i]) for i in range(d) for j in range(i+1,d)): commuting.append(tup)
    grid=list(itertools.product(range(W),repeat=d)); gi={p:i for i,p in enumerate(grid)}
    false_masks=set()
    for tup in commuting:
        st=np.zeros(len(grid),dtype=np.int8)
        for p in grid:
            if sum(p)==0: st[gi[p]]=0; continue
            i=next(k for k in range(d) if p[k]>0); q=list(p); q[i]-=1
            st[gi[p]]=tup[i][st[gi[tuple(q)]]]
        for A in range(1<<B):
            acc=np.array([(A>>s)&1 for s in range(B)],dtype=bool)
            F=~acc[st]
            if F.any(): false_masks.add(np.packbits(F).tobytes())
    Fm=np.array([np.unpackbits(np.frombuffer(m,dtype=np.uint8))[:len(grid)] for m in false_masks],dtype=bool)
    UB=[gi[p] for p in U(B,d)]; ub_ok=bool(Fm[:,UB].any(axis=1).all())
    Um=[gi[p] for p in U(B-1,d)]
    single=set(np.flatnonzero(Fm.sum(1)==1).tolist())
    sing_pts={int(np.flatnonzero(Fm[r])[0]) for r in single}
    mand_ok=set(Um)<=sing_pts
    R=Fm[~Fm[:,Um].any(axis=1)]
    need=tau_d(B,d)
    cand=[i for i in range(len(grid)) if i not in set(Um)]
    G=(~R[:,cand]).astype(np.int32)
    if need-1==1: ok_lower = not (G.sum(0)==0).any()
    elif need-1==2: ok_lower = not ((G.T@G)==0).any()
    else: ok_lower=None
    return dict(window=W,commuting_tuples=len(commuting),distinct_false_sets=len(false_masks),
                UB_hits_all=ub_ok,U_Bm1_all_mandatory=mand_ok,no_smaller_extra=ok_lower,h=len(Um)+need if (ub_ok and ok_lower) else None)
rowsB={}
for d,B in ((2,2),(2,3),(2,4),(3,2),(3,3)):
    rowsB[f"d={d},B={B}"]=full_h(B,d); print('full',d,B,rowsB[f"d={d},B={B}"],round(time.time()-t0,1),flush=True)
os.makedirs('ed02',exist_ok=True)
json.dump({'group':rowsA,'full_class':rowsB,'seconds':round(time.time()-t0,1)},open('ed02/verification_results.json','w'),indent=1,default=str)
print('total s',round(time.time()-t0,1))
