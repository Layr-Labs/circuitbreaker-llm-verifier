"""Exact finite calculations for the four-scale radial-penalty CAT(0) pole
theorem (geometry.md section 7 and walks.md sections 6-7)."""
import json
from array import array
import sys
from fractions import Fraction as Q
from itertools import product

if __name__ == "__main__":
  request = json.load(sys.stdin)
  if request != {}:
    raise ValueError("expected empty input object")
if not __debug__:
  raise RuntimeError("Run without -O")
assert __debug__
K=16                    # orientation and matched-pair cutoff
NMAX=20                 # total of segment lengths after pair reductions
CUT=39                  # pruning parameter, affects only retained lower mass
BITS=58
U=1<<BITS
r=Q(".351655")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
FLIP=set("""
010101201012 0101012020 010120101201 010120101202 01012012 010120120 010120121
0101201212 010120201202 0101202101 01012021010 01012021012 0101202102 010120212102
01012120120 010121201212 010121202102 01012121 010121210 010121212 01012121210
010201202012 010210101 0102101012 01021010120 01021010121 010210101210 010210101212
010210102101 010210102102 010210121021 01021020120 01021020121 010210201212 010210202102
010210212 01021021210 010212101021 01021210201 010212102012 012010120101 012010120102
01201012020 01201012021 012010120212 012010121201 012010121202 012010210202 01201201
012012012 01201201210 01201202 01201202101 012012021012 012012101201 012012101202
012012120 012012121 0120121212 012020120102 012020120201 012020120202 0120210101
01202101012 0120210102 012021012102 012021020 012021020120 0120210212 012021210102
012021210201 012021210202 01210 01210120 01210120120 012101201212 012101202102
01210121210 012102012020 0121201202 01212012020 01212012021 012120120212 012120121201
012120121202 012120210102 012120210201 012120210202 01212101 012121012 01212102
012121021012 0121212102 01212121020 01212121021 012121210212 020101202012 020101202121
02012010120 02012010121 020120101212 020120102102 02012012101 020120121012 020120201201
020120201202 020120210120 020120212101 020120212102 0201212012 02012120120 02012120121
020121201212 020121202101 020121202102 0201212121 02012121212 0202101021 020210201
0202102012 02021020120 02021020121 020210201212 020210202101 020210202102 0202102121
02021021212 020212102021 02101 021010120 0210101201 02101012012 021010120121
0210101202 02101012120 02101012121 021010121212 021010210101 021010210102 02101021021
021010210212 021012 0210120 02101201201 021012012012 021012012120 021012012121
021012021021 0210121 02101210120 02101210121 021012101212 021012102101 021012102102
02101212 02101212101 021012121012 0210201201 0210201202 02102012021 021020120212
02102012120 021020121201 021020121202 021020210102 021020210201 021020210202 02102101
021021012 02102102 02102102101 021021021012 0210212102 02102121021 021021210212
02120120101 021201201012 021202102021 02121010121 021210101212 021210102101 021210102102
02121012101 021210121012 021210201201 021210201202 02121021 021210212101 021210212102
02121210101 021212101012 021212102121 10101212012 101012121212 1010210202 10120101202
101201212 101202102 1012101201 1012101202 101210121212 101210210102 10121201201
101212012012 10121201202 101212101212 10121212101 10121212102 10201201012 102021010102
1021010121 10210101212 10210102102 10210121012 10210201201 102102012012 10210201202
102102012121 102102121012 10210212102 102120120202 1021210102 102121020121 102121210202
12010120102 1201202 120120201202 120120210121 120120212102 120121201212 120121202102
12020120202 120210102 12021020121 120210201212 120210202102 12021210202 1210101202
121010121212 121010210102 121012012121 1210121 121012101212 12101212 121012121012
121020120212 121020121202 121020210202 12102102 121021210212 12120120212 12120121202
12120210202 121210101212 121210121012 1212102 121210201202 121210212102 121212101012
12121210212 20101212012 20120101202 201201212 201202102 2012101202 201212012012
20121201202 201212121012 20121212102 20201201012 202101012 20210101212 20210121012
202102012012 20210201202 20210201212 202102121012 20212102012 210121012012 2101212
21020120212 210210101212 212101212
""".split())
assert len(FLIP)==283 and max(map(len,FLIP))==12

B=Q(".063167")
def check_pole():
  b=B
  r,a,g=1-b,Q(1,3)-b,Q(2,3)
  C,D=Q(".139127"),Q(".557619")
  L=[a+g*C-g*D/2,g-g*C+g*D/2,-a+(r+a)*C+g*D/2,-g+g*C+(r+a+g/2)*D]
  u=[(L[i]+j*L[i+2])/2 for i in (0,1) for j in (1,-1)]
  ts=list(map(Q,("1.000022",".978338",".992877",".956997")))
  def lift(k):
    a0,b0,c0,d0=[v*t**k for v,t in zip(u,ts)]
    return [a0+b0,c0+d0,a0-b0,c0-d0]
  X,W=lift(2),lift(1)
  s=2*(W[0]+W[1])/r-1
  e=(X[0]+X[1])/s-r
  h=X[2]/s
  z=g*h
  A=(X[0]-s*z)/(r+e-z)
  H=X[1]/(r+e-z)
  q=[2*v-r*w for v,w in zip(W,(A+C,H+D,C,D))]
  assert min(u+ts+[A,H,C,D,s,e,h])>0
  assert lift(0)==L
  assert q[0]>abs(q[2]) and q[1]>abs(q[3])
  assert abs(A-H/2)<s and C+D<1
  h0=h-e/g
  z0=z-e
  assert 0<z0<r*b and h0+r*r*(1/(6*r)+g/(1-2*b))<r
  M=[[-r+z0,0,0,r,0,0,0],
       [0,-r+z0,0,0,r,0,0],
       [0,0,-r+h0,0,0,r,0],
       [r,0,0,-g,g/2,0,0],
       [0,r,0,g,-g/2,0,0],
       [0,0,r,0,0,-r-a,-g/2],
       [0,0,0,0,0,-g,-r-a-g/2]]
  q7=[Q(0),Q(0),Q(0)]+q
  Z=[list(map(Q,v))+[w] for v,w in zip(M,q7)]
  for i in range(7):
    Z[i]=[v/Z[i][i] for v in Z[i]]
    for j in range(7):
      if j!=i:
        Z[j]=[x-Z[j][i]*y for x,y in zip(Z[j],Z[i])]
  v=[row[-1] for row in Z]
  def dot(l,m):
    return sum(d*f for d,f in zip(l,m,strict=True))
  assert [dot(row,v) for row in M]==q7
  score=sum(q7[i]*v[i]/(2 if i in (1,4,6) else 1) for i in range(7))
  assert score>Q(1,10**6)
  for k in range(14):
    xi,xg,xh,xt,wi,wg,wh,wt,wr,yi,yg,yh,yt,yr=[Q(j==k) for j in range(14)]
    for l in (0,1):
      x,y,w=[xg,xh,xt,Q(0)],[yg,yh,yt,yr],[wg,wh,wt,wr]
      px=[a*yg+g*yh,g*yg/2+(a+g/2)*yh,-a*yt-g*yr,-g*yt/2-(a+g/2)*yr]
      dl=(X[0]+X[1])*xi+r*yi-2*(W[0]+W[1])*wi-dot(X,x)-dot(L,y)+2*dot(W,w)
      ca,cc=[A,H,Q(0),Q(0)],[C,D,C,D]
      ua=(r+e+l-z)*dot(ca,x)-r*dot(ca,w)
      vc=(r+l)*dot(cc,y)-r*dot(cc,w)-dot(cc,px)
      ex=(r+e+l)*xi-z*xg-h*xt-r*wi
      ey=(r+l)*yi-dot(y,[a,g,-a,-g])-r*wi
      assert dl+ua+vc-s*ex-ey-dot(q,w)==l*(dot(ca,x)+dot(cc,y)-s*xi-yi)
  return e,h/r**2,score

e,c,score=check_pole()
scales=list(map(Q,(".98154",".96257",".95322",".94822",".94550",".94357",".94217",".94145",".94058",".94020")))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(1-B+e)/(1-B)**2+Q(2,3)*a*c*nu) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".97344041996641")
w=law(nu)
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
def lower(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def mantissa(i):
  if i==2048:return 1<<28
  a=(2048+i)<<43
  k=0
  for _ in range(28):
    a=a*a>>54
    d=a>>55
    a>>=d
    k=k*2+d
  return k
logs=[mantissa(i) for i in range(2049)]
dlogs=[logs[i+1]-logs[i] for i in range(2048)]
base_k=[(BITS-k)<<28 for k in range(64)]
def price(x):
  k=x.bit_length()-1
  a=(x<<35)>>k
  u=(a>>24)-2048
  return base_k[k]-logs[u]-((dlogs[u]*(a&16777215))>>24)

def std(path):
  a=[(-1)**i*(V[int(j)]-V[int(k)]) for i,(k,j) in enumerate(zip(path,path[1:]))]
  t=(len(a)-1)//2
  x=sum(a) or a[t]+a[-1-t]
  assert x
  return int(x<0)^int(min(path,path[::-1]) in FLIP)

def path_of(i,p,n):
  w=[i]
  for j in reversed(range(n)):
    w.append((w[-1]+1+(p>>j&1))%3)
  return ''.join(map(str,w))

def tables():
  T=[None]+[[bytearray(1<<n) for i in S] for n in range(1,K+1)]
  rev=[[0]]
  for n in range(1,K+1):
    rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
  def fill(i,j,q,n,d):
    if n:
      T[n][i][q]=int(d<0) if n>11 and d else std(path_of(i,q,n))
    if n<K:
      for x in range(2):
        u=(j+1+x)%3
        fill(i,u,q*2+x,n+1,d+(1-2*(n&1))*(V[u]-V[j]))
  for i in S:
    fill(i,i,0,0,0)
  for n in range(1,K+1):
    for i in S:
      for q,s in enumerate(T[n][i]):
        assert s==(n&1)^T[n][(i+n+q.bit_count())%3][((1<<n)-1)^rev[n][q]]
  return T,rev

def single_weights(T):
  corr={}
  for i in S:
    tally=[None]
    for n in range(1,K+1):
      t=[None]*(n+1)
      t[n]=[1-2*x for x in T[n][i]]
      for k in range(n-1,-1,-1):
        v=t[k+1]
        t[k]=[v[j]+v[j+1] for j in range(0,len(v),2)]
      tally.append(t)
    for n,m in product(range(1,K+1),repeat=2):
      h=min(n,m)
      p=[2*sum(a*b for a,b in zip(tally[n][j],tally[m][j])) for j in range(h+1)]
      l=[Q(-p[0],2<<n+m),Q(p[h],2<<n+m-h)]
      l.extend(Q(p[j]-p[j+1],1<<n+m-j) for j in range(h))
      for j,q in enumerate(l):
        corr[n,m,j]=corr.get((n,m,j),Q(0))+q/3
  lo,hi=min(corr.values()),max(corr.values())
  assert lo==-Q(2,3) and hi==1
  n0=38
  p=[Q(0)]+[lower(i) for i in range(1,n0+1)]
  a=[Q(0)]*(2*n0+1)
  for n,m in product(range(1,n0+1),repeat=2):
    h=min(n,m)
    vals=[(n+m,Q(1,2)),(abs(n-m),Q(1,2<<h))]
    vals.extend((n+m-2*j-1,Q(1,4<<j)) for j in range(h))
    assert sum(u for k,u in vals)==1
    assert sum(u*corr.get((n,m,j),0) for j,(k,u) in enumerate(vals))==0
    for j,(k,u) in enumerate(vals):
      if k:
        a[k]+=scale(n)*scale(m)*c*p[n]*p[m]*u*(Q(2,3)+corr.get((n,m,j),0))
  assert all(x>=0 for x in a)
  low=1-B+sum(a)
  high=low+5*c/3*(1-sum(p)**2)
  mean=sum(i*x for i,x in enumerate(a))
  mean+=5*c/3*(2*mu-2*sum(p)*sum(i*x for i,x in enumerate(p)))
  assert 0<low<high and high-low<Q(1,10**13)
  return a,1/high,1/low,mean,lo,hi

def excess(N,a,t,T,mean):
  p=[Q(0)]+[lower(i) for i in range(1,N+1)]
  m,f,h=[Q(0)],[Q(0)],[Q(0)]
  for n in range(1,N+1):
    m.append(t*((Q(1,3)-B)*sum(p[j]*p[n-j] for j in range(1,n))+a[n]))
    f.append((2*t*p[n]+2*m[n]+sum(m[j]*f[n-j] for j in range(1,n)))/3)
    h.append((2*p[n]+sum(p[j]*f[n-j] for j in range(1,n)))/3)
  lam=1-2*t/3
  m1=T*((Q(1,3)-B)*2*mu+mean)
  f1=(2*T*mu/3+m1)/(1-lam/3)
  h1=mu+f1/3
  def tail(mu,law):
    return mu-sum(j*law[j] for j in range(1,N+1))
  pu=[Q(0)]+[upper_p(i) for i in range(1,N+1)]
  omitted=(1/t-1/T)+Q(1,U)
  mm,fu,hu=[Q(0)],[Q(0)],[Q(0)]
  for n in range(1,N+1):
    mm.append(T*((Q(1,3)-B)*sum(pu[j]*pu[n-j] for j in range(1,n))+a[n]+omitted))
    fu.append((2*T*pu[n]+2*mm[n]+sum(mm[j]*fu[n-j] for j in range(1,n)))/3)
    hu.append((2*pu[n]+sum(pu[j]*fu[n-j] for j in range(1,n)))/3)
  def plus(total,y):
    return total-N+sum((N-j)*y[j] for j in range(1,N))
  d,e0=plus(f1,fu),plus(h1,hu)
  assert 0<d<tail(f1,f) and 0<e0<tail(h1,h)
  return (d+T*e0)/(1+t)

def build_blocks(T,rev,ec,P,t,masks):
 bk=[array('Q',[0])*(2<<K) for _ in S]
 qs_l=[None]
 for l in range(1,K):
  rvl,m1=rev[l],masks[l-1]; pj=[]
  for j in S:
   qs=[[[],[]],[[],[]]]; rv=[[[],[]],[[],[]]]; qm=[[[],[]],[[],[]]]
   for q,b in enumerate(T[l][j]):
    r=rvl[q]; pa=r&1; qs[b][pa].append(q); rv[b][pa].append(r); qm[b][pa].append(q&m1)
   pj.append(([qs[0][0]+qs[0][1],qs[1][0]+qs[1][1]],qm,[[list(zip(qs[b][p],rv[b][p])) for p in (0,1)] for b in (0,1)]))
  qs_l.append(pj)
 for n in range(2,K+1):
  for k in range(1,n):
   l=n-k; ms=int(t*(1-3*B)*P[k]*P[l]/U)
   if not ms:continue
   mk=masks[k if k<l else l]; tg,pb,lm1=1-(k&1),1<<k,l-1; qp=qs_l[l]
   slk,mlk=(1<<(l-k),masks[l-k]) if l>k else (0,0)
   for i in S:
    bi,tki,eci=bk[i],T[k][i],ec[k][i]
    for pi,s in enumerate(tki):
     p,j,a0=pb|pi,eci[pi],s^tg; ps=p<<l; qa,qm,qd=qp[j]
     for q in qa[1-a0]:bi[ps|q]+=ms
     p0=p&1; p1s=(p^1)<<lm1
     for q in qm[a0][p0]:bi[p1s|q]+=ms
     qdf=qd[a0][1-p0]
     if k>l:
      fb=p>>l
      for q,rv in qdf:
       sm=~(p^rv)&mk
       if sm:d=(sm&-sm).bit_length()-1; e0=lm1-d; bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
       else:bi[fb]+=ms
     elif k==l:
      for q,rv in qdf:
       sm=~(p^rv)&mk
       if sm:d=(sm&-sm).bit_length()-1; e0=lm1-d; bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
       else:bi[1]+=ms
     else:
      for q,rv in qdf:
       sm=~(p^rv)&mk
       if sm:d=(sm&-sm).bit_length()-1; e0=lm1-d; bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
       else:bi[slk|(q&mlk)]+=ms
 return bk

def verify(N):
 T,rev=tables()
 a,t,tmax,mean,lo,hi=single_weights(T)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=22; tail=excess(charge,a,t,tmax,mean)
 assert 3**200<2**317
 sc=((3*tmax.denominator)<<60)//(tmax.numerator+tmax.denominator)
 assert Q(sc,1<<60)<=Q(3,1+tmax)
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 def ma(m):return [0]*(1<<m) if m<14 else (array('Q',[0])*(1<<m) if m==14 else array('I',[0])*(1<<m))
 total=[[[ma(m) for m in range(N)] for _ in (0,1)] for _ in S]
 svs=[0,0,0]; shs=[0,0,0]; F=[None]; thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N; fm=(6 if n<N-1 else 4) if mid else 3; kb=[]
  for k in range(1,min(n,K+1)):
   fl=fm<<(sh-CUT+2*k+(k-4)//3-2) if n>12 else 0
   sr=F[n-k]; bl=[([],[]) for _ in S]; ab=False
   for j in S:
    for sg in (0,1):
     bj=bl[j][sg]
     for en in sr[j][sg]:
      m=en[0]
      if m==0:
       if en[1]>=fl:bj.append((0,0,0,0,en[1],None,None)); ab=True
       continue
      q0,y0,r0,q1,y1,r1=en[1:]
      if fl>thr:
       fq0,fy0,fr0=array('I'),array('Q'),array('I'); qa,ya,ra=fq0.append,fy0.append,fr0.append
       for q,y,rv in zip(q0,y0,r0):
        if y>=fl:qa(q); ya(y); ra(rv)
       fq1,fy1,fr1=array('I'),array('Q'),array('I'); qa,ya,ra=fq1.append,fy1.append,fr1.append
       for q,y,rv in zip(q1,y1,r1):
        if y>=fl:qa(q); ya(y); ra(rv)
       if not fy0 and not fy1:continue
       b0,b1=(fq0,fy0,fr0),(fq1,fy1,fr1)
      else:b0,b1=(q0,y0,r0),(q1,y1,r1)
      ab=True; bj.append((m,masks[k if k<m else m],masks[m-1],m-1,None,b0,b1))
   if ab:kb.append((k,bl))
  rows=[]
  for i in S:
   t0,t1,bk=total[i][0],total[i][1],blocks[i]
   if not mid:tn0,tn1=array('I',[0])*(1<<N),array('I',[0])*(1<<N); t0x,t1x=t0+[tn0],t1+[tn1]
   else:t0x,t1x=t0,t1
   f0=[ma(m) for m in range(n+1)] if mid else None
   f1=[ma(m) for m in range(n+1)] if mid else None
   if n<=K:
    v,rn=ty[n],rr[n]; t0n,t1n=t0x[n],t1x[n]
    if mid:
     f0n,f1n=f0[n],f1[n]
     for pi,sg in enumerate(T[n][i]):
      b=bk[(1<<n)|pi]+rn
      if sg==0:t0n[pi]+=2*(b+2*v)//3; f0n[pi]=2*(b+v)//3
      else:t1n[pi]+=2*(b+2*v)//3; f1n[pi]=2*(b+v)//3
    else:
     for pi,sg in enumerate(T[n][i]):
      b=bk[(1<<n)|pi]+rn
      if sg==0:t0n[pi]+=2*(b+2*v)//3
      else:t1n[pi]+=2*(b+2*v)//3
   if mid:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k; tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi]; b=bk[p]+bn; c0=b+co; a0=s^tg; p0=p&1
      ts=t0x if s==0 else t1x; fs=f0 if s==0 else f1
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       mo=k+m
       if mo<=N:
        bs=pi<<m; dt=ts[mo]; df=fs[mo]
        for q,y in zip(b0[0],b0[1]):idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
        for q,y in zip(b1[0],b1[1]):idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs[1]:
        bs0=(pi^1)<<mm1; dt=ts[mo0]; df=fs[mo0]
        for q,y in zip(bs[0],bs[1]):idx=bs0|(q&m1); dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
       if bd[1]:
        qd,yd,rd=bd
        if k>m:
         fm0,fi=k-m,pi>>m; dtf,dff=ts[fm0],fs[fm0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:dtf[fi]+=c0*y>>sh; dff[fi]+=b*y>>sh
        elif k==m:
         dt0,df0=t0x[0],f0[0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:dt0[0]+=c0*y>>sh; df0[0]+=b*y>>sh
        else:
         fm0,fmk,sfb=m-k,masks[m-k],a0^ko
         dtf=(t0x if sfb==0 else t1x)[fm0]; dff=(f0 if sfb==0 else f1)[fm0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:idx=q&fmk; dtf[idx]+=c0*y>>sh; dff[idx]+=b*y>>sh
   else:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k; tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi]; c0=bk[p]+bn+co; a0=s^tg; p0=p&1; ts=t0x if s==0 else t1x
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts[k][pi]+=c0*yv>>sh; continue
       mo=k+m
       if mo<=N:
        bs=pi<<m; dt=ts[mo]
        for q,y in zip(b0[0],b0[1]):dt[bs|q]+=c0*y>>sh
        for q,y in zip(b1[0],b1[1]):dt[bs|q]+=c0*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts[k][pi]+=c0*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs[1]:
        bs0=(pi^1)<<mm1; dt=ts[mo0]
        for q,y in zip(bs[0],bs[1]):dt[bs0|(q&m1)]+=c0*y>>sh
       if bd[1]:
        qd,yd,rd=bd
        if k>m:
         dtf,fi=ts[k-m],pi>>m
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
          else:dtf[fi]+=c0*y>>sh
        elif k==m:
         dt0=t0x[0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
          else:dt0[0]+=c0*y>>sh
        else:
         fmk,dtf=masks[m-k],(t0x if (a0^ko)==0 else t1x)[m-k]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
          else:dtf[q&fmk]+=c0*y>>sh
   if mid:
    ri=([],[])
    for sg,fa in ((0,f0),(1,f1)):
     for m in range(n+1):
      am=fa[m]
      if m==0:
       if am[0]>=thr:ri[sg].append((0,am[0]))
       continue
      rvm=rev[m]
      q0,y0,r0=array('I'),array('Q'),array('I'); q1,y1,r1=array('I'),array('Q'),array('I')
      q0a,y0a,r0a=q0.append,y0.append,r0.append; q1a,y1a,r1a=q1.append,y1.append,r1.append
      for q,y in enumerate(am):
       if y>=thr:
        rv=rvm[q]
        if rv&1:q1a(q); y1a(y); r1a(rv)
        else:q0a(q); y0a(y); r0a(rv)
      if y0 or y1:ri[sg].append((m,q0,y0,r0,q1,y1,r1))
    rows.append(ri); del f0,f1
   else:
    sv,sh0=svs[i],shs[i]
    for za in (tn0,tn1):
     for b in za:
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x; kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u]-((dlogs[u]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0; del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[]
 for i in S:
  sv,sh0=svs[i],shs[i]
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m]; total[i][sg][m]=None
    for b in za:
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x; kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u]-((dlogs[u]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  H+=Q(sh0+d*price(d),U<<28)+Q(d*(charge+3),U)+Q(317,200)*tail
 rate=(1+tmax)/3*(1+H/3)
 return gain,rate,dict(
   max_abs_corr_min=str(lo), max_abs_corr_max=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert check_pole()==(e,c,score)
  assert B==Q(63167,1000000)
  gain,rate,result=verify(NMAX)
  energy=Q("3.87250066")
  entropy=Q("3.48342930")
  circuit=Q(".3514560")
  gamma=Q(".8995297")
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  assert circuit==Q(10983,31250) and gamma==Q(8995297,10000000)
  result.update(
    all_passed=True, certified_c="10983/31250", certified_gamma="8995297/10000000",
    pole_score_floor_trillionths=score*10**12//1, flip_count=len(FLIP),
    scope="Finite pole, trace and length parameters, orientation correlations, "
          "run subprobabilities, entropy and strict arithmetic comparisons. "
          "Universal geometric and circuit arguments are in the proof files.")
  print(json.dumps(result, sort_keys=True))
