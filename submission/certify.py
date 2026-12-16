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
K=15                    # orientation and matched-pair cutoff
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
LOW=[0]+[(i&-i).bit_length()-1 for i in range(1,1<<16)]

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
  # Check the complete cone certificate identity on all 14 basis coordinates.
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
_price_dl=[logs[u+1]-logs[u] for u in range(2048)]
_price_base=[((BITS-k)<<28)-logs[u] for k in range(BITS+1) for u in range(2048)]
def price(x):
  k=x.bit_length()-1
  a=(x<<35)>>k
  j=a>>24
  u=j-2048
  return ((BITS-k)<<28)-logs[u]-(((logs[u+1]-logs[u])*(a&16777215))>>24)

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
  n0=35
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

def verify(N):
  T,rev=tables()
  a,t,tmax,mean,lo,hi=single_weights(T)
  # Shorten denominators outwards for the scalar recurrence.
  t=Q((t*U)//1,U)
  tmax=Q(-((-tmax*U)//1),U)
  a=[Q((x*U)//1,U) for x in a]
  mean=Q(-((-mean*U)//1),U)
  gain=g*kappa*t
  charge=21
  tail=excess(charge,a,t,tmax,mean)
  missing=[]
  total=words(N,T,rev,a,t)
  del T,rev
  H=Q(0)
  assert 3**200<2**317
  num,den=3*tmax.denominator,tmax.numerator+tmax.denominator
  for idx in S:
    row=total[idx]
    total[idx]=None
    xs=[(num*b)//den for b in filter(None,row)]
    del row
    s_val=sum(xs)
    s_h=0
    _pb=_price_base; _pd=_price_dl
    for x in xs:
      if x:
        kk=x.bit_length()-1
        aa=(x<<35)>>kk
        uu=(aa>>24)-2048
        s_h+=x*(_pb[(kk<<11)|uu]-((_pd[uu]*(aa&16777215))>>24))
    d=U-s_val
    assert 0<d<U
    missing.append(-(-d*10**12//U))
    H+=Q(s_h+d*price(d),U<<28)
    H+=Q(d*(charge+3),U)+Q(317,200)*tail
  rate=(1+tmax)/3*(1+H/3)
  return gain,rate,dict(
    max_abs_corr_min=str(lo), max_abs_corr_max=str(hi),
    gain_floor_trillionths=gain*10**12//1,
    t_floor_trillionths=t*10**12//1,
    tail_ceiling_trillionths=-(-tail*10**12//1),
    missing_mass_ceilings_trillionths=missing,
    rate_ceiling_trillionths=-(-rate*10**12//1))

def words(N,T,rev,a,t):
  assert N>K
  shift=BITS
  P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
  rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
  ty=[int(x*t) for x in P]
  F=[None]
  # Counts of mass at most U fit in 64 bits. Only exact nonnegative
  # additions are made. An integer overflow would raise an exception.
  total=[array('Q',[0])*(4<<N) for _ in S]
  masks=[(1<<n)-1 for n in range(N+1)]
  for n in range(K+1,N):
    rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
  end_col=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
  blocks=[array('Q',[0])*(2<<K) for _ in S]
  # T stores the signs. A path of length k and bit pattern q uses
  # sentinel key (1<<k)|q. Matched signs become canonical after joining.
  for n in range(1,K+1):
    for i in S:
      block=blocks[i]
      for k in range(1,n):
        l=n-k
        mass=int(t*(1-3*B)*P[k]*P[l]/U)
        rv,mask=rev[l],masks[min(k,l)]
        tki,eci,tl_all=T[k][i],end_col[k][i],T[l]
        toggle,p_base=1-k%2,1<<k
        for pi,s in enumerate(tki):
          p,j,a0=p_base|pi,eci[pi],s^toggle
          ps=p<<l
          for q,b in enumerate(tl_all[j]):
            if a0!=b:
              key=ps|q
            else:
              same=~(p^rv[q])&mask
              if same:
                d=LOW[same&-same]
                e0=l-d-1
                key=(((p>>d)^1)<<e0)|(q&masks[e0])
              elif k>l:
                key=p>>l
              else:
                assert l>k
                key=(1<<(l-k))|(q&masks[l-k])
            block[key]+=mass
  # F is phase zero, total is phase zero plus t times phase one.
  # Each signed key is twice a sentinel key plus the first sign.
  # Count a matched block by its reduced length. Only the scalar
  # excess bound above uses the original pair length.
  for n in range(1,N+1):
    threshold=1<<(shift+2-CUT+(1 if n<=17 else 0))
    is_mid=n<N
    k_bins=[]
    for k in range(1,min(n,K+1)):
      floor=3<<(shift-CUT+2*k+(k-4)//3-2+(1 if n<=17 else 0)) if n>12 else 0
      src_row=F[n-k]
      bins_list=[([],[]) for _ in S]
      any_bin=False
      for j in S:
        for sg in (0,1):
          bl=bins_list[j][sg]
          for m,qs,ys in src_row[j][sg]:
            if floor>threshold:
              fqs,fys=array('I'),array('Q')
              qa,ya=fqs.append,fys.append
              for q,y in zip(qs,ys):
                if y>=floor:
                  qa(q); ya(y)
              if not fqs:
                continue
              qs,ys=fqs,fys
            any_bin=True
            bl.append((m,masks[k if k<m else m],masks[m-1] if m else 0,rev[m],qs,ys,array('I',[q<<1 for q in qs])))
      if any_bin:
        k_bins.append((k,bins_list))
    rows=[]
    for i in S:
      tab,bk=total[i],blocks[i]
      f=array('Q',[0])*(4<<n) if is_mid else None
      if n<=K:
        v,rrn=ty[n],rr[n]
        for p,sign in enumerate(T[n][i],1<<n):
          b=bk[p]+rrn
          key=p*2+sign
          tab[key]+=2*(b+2*v)//3
          if is_mid:
            f[key]=2*(b+v)//3
      for k,bins_list in k_bins:
        bonus,continuation=rr[k],ty[k]
        toggle,k_odd,p_base=1-k%2,k&1,1<<k
        tki,eci=T[k][i],end_col[k][i]
        for pi,s in enumerate(tki):
          p,j=p_base|pi,eci[pi]
          b=bk[p]+bonus
          c0=b+continuation
          a0,d0=s^toggle,p*2
          if is_mid:
            for m,mk,m1,rvm,qs,ys,qs2 in bins_list[j][1-a0]:
              base_k=(d0<<m)+s
              for q2,y in zip(qs2,ys):
                key=base_k+q2
                tab[key]+=c0*y>>shift
                f[key]+=b*y>>shift
          else:
            for m,mk,m1,rvm,qs,ys,qs2 in bins_list[j][1-a0]:
              base_k=(d0<<m)+s
              for q2,y in zip(qs2,ys):
                tab[base_k+q2]+=c0*y>>shift
          p0=p&1
          for m,mk,m1,rvm,qs,ys,qs2 in bins_list[j][a0]:
            if m==0:
              key=d0+s
              for _,y in zip(qs,ys):
                tab[key]+=c0*y>>shift
                if is_mid:f[key]+=b*y>>shift
              continue
            d0_base=((p^1)<<m)+s
            fb=(p>>m)*2+s if k>m else 2
            sh_mk,mask_mk,z_fb=(1<<(m-k),masks[m-k],a0^k_odd) if k<m else (0,0,0)
            for q,y in zip(qs,ys):
              rv=rvm[q]
              if (rv&1)==p0:
                key=d0_base+((q&m1)<<1)
              else:
                same=~(p^rv)&mk
                if same:
                  d=LOW[same&-same]
                  e0=m-d-1
                  key=((((p>>d)^1)<<e0)|(q&masks[e0]))*2+s
                elif k>=m:
                  key=fb
                else:
                  key=(sh_mk|(q&mask_mk))*2+z_fb
              tab[key]+=c0*y>>shift
              if is_mid:f[key]+=b*y>>shift
      if is_mid:
        by_sg=[{},{}]
        for key,y in enumerate(f):
          if y>=threshold:
            m=key.bit_length()-2
            q=(key>>1)^(1<<m)
            d_m=by_sg[key&1]
            pair=d_m.get(m)
            if pair is None:
              pair=(array('I'),array('Q'))
              d_m[m]=pair
            pair[0].append(q)
            pair[1].append(y)
        del f
        rows.append(([(m,qs,ys) for m,(qs,ys) in by_sg[0].items()],
                             [(m,qs,ys) for m,(qs,ys) in by_sg[1].items()]))
    del k_bins
    if is_mid:
      F.append(rows)
      if n>K:
        F[n-K]=None
  return total

if __name__=="__main__":
  assert check_pole()==(e,c,score)
  assert B==Q(63167,1000000)
  gain,rate,result=verify(NMAX)
  energy=Q("3.8725006605")
  entropy=Q("3.48342562")
  circuit=Q(3514561,10000000)
  gamma=Q(899529,1000000)
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  assert circuit==Q(3514561,10000000) and gamma==Q(899529,1000000)
  result.update(
    all_passed=True, certified_c="3514561/10000000", certified_gamma="899529/1000000",
    pole_score_floor_trillionths=score*10**12//1, flip_count=len(FLIP),
    scope="Finite pole, trace and length parameters, orientation correlations, "
              "run subprobabilities, entropy and strict arithmetic comparisons. "
              "Universal geometric and circuit arguments are in the proof files.")
  print(json.dumps(result, sort_keys=True))
