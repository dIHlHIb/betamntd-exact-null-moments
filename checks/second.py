"""Second exact check, written separately from the statements in PROOF.md (not from the other programs), also by an AI system.
Trees are grown from the root down, the two samples are enumerated as sets. It also tests the relation of Theorem 1 to the
one-sample formulas of Tsirogiannis, Sandel and Kalvisa as they are used in PhyloMeasures 2.1.
Standard library only.  usage: python3 checks/second.py [seed] [nmax] [trees_per_n]"""
import random, sys
from fractions import Fraction as Q
from itertools import combinations
from math import comb
def C(x,y): return comb(x,y) if 0<=y<=x else 0
SEED,NMAX,REP=[int(x) for x in sys.argv[1:4]] or (5,6,4)
rng=random.Random(SEED)
def tree(n):
    """top-down random splitting: list of (frozenset, length); root height given, all tips height 0"""
    out=[]
    def rec(S,h):
        if len(S)==1: return
        S=list(S); rng.shuffle(S); k=rng.choice([2,2,3]) if len(S)>2 else 2
        cuts=sorted(rng.sample(range(1,len(S)),k-1)); parts=[S[i:j] for i,j in zip([0]+cuts,cuts+[len(S)])]
        for P in parts:
            g=0 if len(P)==1 else rng.randint(0,h)
            out.append((frozenset(P),h-g)); rec(P,g)
    rec(range(n),rng.randint(1,12)); return out
def dist(n,E):  # true path length in the tree
    return [[sum(l for v,l in E if (x in v)^(y in v)) for y in range(n)] for x in range(n)]
def pairs(E):
    nest=[];dis=[]
    for v,l in E:
        for w,k in E:
            if v<=w or w<=v: nest.append((min(len(v),len(w)),max(len(v),len(w)),l*k))
            else:
                assert not v&w; dis.append((len(v),len(w),l*k))
    return nest,dis
def m(n,E,k): return Q(2,n)*sum(Q(l*len(v)*C(n-len(v),k),C(n-1,k)) for v,l in E)
def q(n,nest,k): return Q(4,n)*sum(Q(c*N*C(n-M,k),C(n-1,k)) for N,M,c in nest)
def cdis(n,dis,k): return Q(4*sum(c*N*M*C(n-N-M,k) for N,M,c in dis),n*(n-1)*C(n-2,k))
def cnest(n,nest,k): return Q(4*sum(c*N*(M-1)*C(n-M,k) for N,M,c in nest),n*(n-1)*C(n-2,k))
def chi(n,dis,a,b,s):
    p,r=a-s-1,b-s-1; z=0
    for N,M,c in dis:
        o=n-N-M; z+=c*N*M*C(o,s)*sum(C(N-1,p-t)*C(o-s,t)*C(M-1+o-s-t,r) for t in range(p+1))
    return Q(4*z,n*(n-1)*C(n-2,s)*C(n-2-s,p)*C(n-2-s-p,r))
cnt=dict(T1=0,T2=0,pooled=0,T3=0,one_mean=0,one_var=0,pieces=0); bad=dict.fromkeys(cnt,0)
differ=[0,0]
def test(k,x,y):
    cnt[k]+=1
    if x!=y: bad[k]+=1; print('BAD',k,x,y)
for n in range(2,NMAX+1):
  for _ in range(REP):
    E=tree(n); d=dist(n,E); nest,dis=pairs(E)
    sub={k:list(combinations(range(n),k)) for k in range(1,n+1)}
    for a in range(1,n+1):
      for b in range(1,n+1):
        # Theorem 2 by summing over all pairs of sets; accumulates per overlap for Theorem 1
        sa=sb=saa=sbb=sab=0; T=0; per={}
        for A in sub[a]:
          for B in sub[b]:
            DA=[min(d[x][y] for y in B) for x in A]; DB=[min(d[x][y] for y in A) for x in B]
            x,y=sum(DA),sum(DB); sa+=x;sb+=y;saa+=x*x;sbb+=y*y;sab+=x*y;T+=1
            s=len(set(A)&set(B)); u=[z for t,z in zip(A,DA) if t not in B]; v=[z for t,z in zip(B,DB) if t not in A]
            r=per.setdefault(s,[0]*9)
            # given the sets, species within U (and V) are exchangeable: average over their orders
            r[0]+=1; r[1]+=sum(u); r[2]+=sum(z*z for z in u); r[3]+=sum(u)**2-sum(z*z for z in u)
            r[4]+=sum(v); r[5]+=sum(z*z for z in v); r[6]+=sum(v)**2-sum(z*z for z in v); r[7]+=sum(u)*sum(v)
        mu=lambda N,k:Q(C(n-N,k),C(n,k))
        def f1(a,b): return 2*sum(l*Q(a*len(v),n)*mu(len(v),b) for v,l in E)
        def f2(a,b):
            r=Q(a*(a-1),n*(n-1))
            return 4*sum(c*(Q(a*N,n)+r*N*(M-1))*mu(M,b) for N,M,c in nest)+4*sum(c*r*N*M*mu(N+M,b) for N,M,c in dis)
        cr=4*sum(c*Q(N*C(n-M-1,a-1),C(n,a))*Q(M*C(n-N-1,b-1),C(n,b)) for N,M,c in dis)
        test('T2',(f1(a,b),f1(b,a),f2(a,b),f2(b,a),cr),tuple(Q(z,T) for z in (sa,sb,saa,sbb,sab)))
        VY=(f2(a,b)/a**2+f2(b,a)/b**2+2*cr/(a*b))/4-((f1(a,b)/a+f1(b,a)/b)/2)**2
        VC=(f2(a,b)+f2(b,a)+2*cr)/(a+b)**2-((f1(a,b)+f1(b,a))/(a+b))**2
        test('pooled',VC,Q(saa+sbb+2*sab,T*(a+b)**2)-Q(sa+sb,T*(a+b))**2)
        if a!=b and VC: differ[0]+=1; differ[1]+=VY!=VC
        for s,r in per.items():                         # Theorem 1
            U,V=a-s,b-s
            p=[Q(rng.randint(1,30),31) for _ in range(U)]; g=[Q(rng.randint(1,30),29) for _ in range(V)]
            F,F2,G,G2=sum(p),sum(z*z for z in p),sum(g),sum(z*z for z in g); R=r[0]
            EX=(F*Q(r[1],R*U) if U else 0)+(G*Q(r[4],R*V) if V else 0)
            EX2=(F2*Q(r[2],R*U) if U else 0)+(G2*Q(r[5],R*V) if V else 0)
            if U>1: EX2+=(F*F-F2)*Q(r[3],R*U*(U-1))
            if V>1: EX2+=(G*G-G2)*Q(r[6],R*V*(V-1))
            if U and V: EX2+=2*F*G*Q(r[7],R*U*V)
            t1=t2=0
            if U: t1+=F*m(n,E,b); t2+=F2*(q(n,nest,b)-m(n,E,b)**2)
            if U>1: t2+=(F*F-F2)*(cdis(n,dis,b)+cnest(n,nest,b)-m(n,E,b)**2)
            if V: t1+=G*m(n,E,a); t2+=G2*(q(n,nest,a)-m(n,E,a)**2)
            if V>1: t2+=(G*G-G2)*(cdis(n,dis,a)+cnest(n,nest,a)-m(n,E,a)**2)
            if U and V: t2+=2*F*G*(chi(n,dis,a,b,s)-m(n,E,a)*m(n,E,b))
            test('T1',(t1/2,Q(t2)/4),(EX/2,(EX2-EX**2)/4))
    # one-sample formula as in the source of PhyloMeasures 2.1 (compute_variance_uniform_distribution_slow)
    for r in range(2,n+1):
        e=Q(2,r)*sum(l*len(v)*Q(C(n-len(v),r-1),C(n,r)) for v,l in E)
        A1=Q(4,r*r)*sum(c*N*Q(C(n-M,r-1),C(n,r)) for N,M,c in nest); A2=Q(4,r*r)*sum(c*N*M*Q(C(n-N-M,r-2),C(n,r)) for N,M,c in dis)
        X=[Q(sum(min(d[x][y] for y in S if y!=x) for x in S),r) for S in sub[r]]
        test('one_mean',e,sum(X)/len(X)); test('one_var',A1+A2-e*e,sum(x*x for x in X)/len(X)-(sum(X)/len(X))**2)
        test('pieces',(m(n,E,r-1),q(n,nest,r-1),cdis(n,dis,r-2)),(e,r*A1,Q(r,r-1)*A2))
# Theorem 3 on random metrics that are not tree metrics (integers in [L,2L], ties frequent)
for n in range(2,NMAX+1):
  for _ in range(6):
    L=rng.randint(1,6); d=[[0]*n for _ in range(n)]
    for x,y in combinations(range(n),2): d[x][y]=d[y][x]=rng.randint(L,2*L)
    mu=lambda N,k:Q(C(n-N,k),C(n,k))
    st=[[(t2-t,t,sum(z<=t for z in d[x])) for t,t2 in zip(sorted(set(d[x])),sorted(set(d[x]))[1:])] for x in range(n)]
    phi=lambda k,x,r:sum(D*Q(C(n-1-K,k-1),C(n,k)) for D,t,K in st[x] if t<r)
    for a in range(1,n+1):
      for b in range(1,n+1):
        SA=list(combinations(range(n),a)); SB=list(combinations(range(n),b)); s=[0]*3; T=len(SA)*len(SB)
        dx=lambda x,B:min(d[x][y] for y in B)
        for A in SA:
          for B in SB:
            u=sum(dx(x,B) for x in A); v=sum(dx(y,A) for y in B); s[0]+=u;s[1]+=u*u;s[2]+=u*v
        e1=Q(a,n)*sum(D*mu(K,b) for x in range(n) for D,t,K in st[x])
        sq=Q(sum(dx(x,B)**2 for x in range(n) for B in SB),len(SB)); fu=Q(sum(sum(dx(x,B) for x in range(n))**2 for B in SB),len(SB))
        e2=Q(a,n)*(1-Q(a-1,n-1))*sq+Q(a*(a-1),n*(n-1))*fu
        e3=sum(phi(b,x,d[x][y])*phi(a,y,d[x][y]) for x in range(n) for y in range(n))
        test('T3',(e1,e2,e3),tuple(Q(z,T) for z in s))
names=dict(T1='Theorem 1',T2='Theorem 2, five moments each',pooled='variance of (S_A+S_B)/(a+b)',T3='Theorem 3, metrics that are not tree metrics',
  one_mean='one-sample mean formula',one_var='one-sample variance formula',pieces='m(k), q(k), disjoint part of c(k) from the one-sample formula')
for k in cnt: print(f'{names[k]}: cases {cnt[k]}, disagreements {bad[k]}')
print(f'the variances of (S_A+S_B)/(a+b) and 1/2(S_A/a+S_B/b) differ in {differ[1]} of {differ[0]} cases with a != b')
sys.exit(1 if any(bad.values()) else 0)
