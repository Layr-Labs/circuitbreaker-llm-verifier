"""Exact finite calculations for the split same-slot and overlap-corrected
CAT(0) pole theorem (geometry.md section 7 and walks.md sections 6-7)."""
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
NMAX=19                 # total of segment lengths after pair reductions
CUT=38                  # pruning only
BITS=58
U=1<<BITS
r=Q(".3517396")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
# 3*(sentinel-prefixed binary turn string) + starting color
CODES=(
57,90,180,196,262,268,344,360,363,384,387,450,453,456,480,495,535,574,
717,726,762,765,768,776,780,783,815,858,900,946,960,963,990,993,1118,1134,
1146,1159,1198,1304,1332,1464,1524,1566,1685,1710,1713,1722,1731,1797,1926,1962,1965,2022,
2164,2268,2352,2367,2449,2452,2661,2664,2679,2680,2928,2931,2962,2976,2979,3004,3045,3081,
3114,3125,3174,3177,3269,3274,3335,3420,3462,3465,3472,3506,3594,3597,3648,3681,3736,3796,
3854,3859,3868,3924,3927,3936,3969,4024,4123,4394,4454,4472,4500,4517,4520,4536,4539,4560,
4563,4593,4626,4632,4635,4660,4704,4707,4734,4801,4804,4867,4870,5041,5328,5331,5358,5382,
5389,5646,5682,5691,5760,5780,5826,5832,5835,5856,5868,5871,5949,5961,5964,5989,6007,6046,
6049,6052,6093,6118,6138,6228,6244,6288,6291,6310,6316,6342,6343,6345,6354,6360,6363,6382,
6519,6530,6537,6540,6543,6662,6801,6804,6807,6837,6864,6930,6936,6939,7089,7092,7095,7194,
7284,7302,7341,7494,7591,7630,7728,7731,7779,7845,7878,7917,8076,8221,8293,8311,8356,8422,
8464,8472,8581,8599,8671,8818,8851,8860,8997,9000,9016,9026,9069,9078,9081,9114,9115,9117,
9126,9158,9165,9252,9270,9309,9312,9315,9378,9381,9384,9414,9450,9453,9601,9624,9639,9751,
9823,9970,10111,10545,10662,10698,10701,10764,11042,11121,11292,11319,11364,11382,11418,11421,11424,11427,
11458,11490,11493,11520,11532,11535,11536,11613,11652,11670,11706,11709,11715,11742,11800,11860,11886,11889,
11898,11922,11928,11931,12081,12084,12087,12097,12112,12152,12186,12229,12276,)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (24993671,71106298,94586951,576694080,24495137)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (998719750,984201382,1008281024,964786712)]
fs=iter([-23416881,-2181675,-11439126,-496962,-5450249,16154802,-3144528,538628,371821,6527505,19043888,2817433,12076117,12614746,14145987,839891,6527505,4812599,12516383,17342410,6823866,9124208,15651713,13220669,552094,6841898,15182085,13725399,5157737,597407,9521944,5943544,12307748,15796084,5487180,7493652,17015596,10555853,565509,5140501,13640197,11386851,5208029,506496,4414070,11905011,10853319,7853345,4533197,361603,12516383,8746157,10439971,12173999,4665583,5995265,13763905,8612353,570955,3700858,10396348,9907066,5122991,460710,3216275,9080398,9106266,7202576,2819176,68308,188100,645339,-3140100,-3918666,-727868,-313446,196005,12183020,7754798,9490019,10313765,3834759,5439471,11617050,7758044,553717,3363813,8952033,8794801,4251974,476096,2283933,5847245,4091429,2568937,827883,-103488,-527448,-159317,-2816288,-3347507,-867023,-149232,137750,-753582,-392244,-784779,-870692,-351495,-79339,-36907,-873])
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
eps4=[Q(j,DEN) for j in (647,668,715,1815)]
def lift(k):
  i,j,l,m=[tv**k*v+(k==2)*r for tv,v,r in zip(ts,u,eps4)]
  return [i+j,l+m,i-j,l-m]
X,W=lift(2),lift(1)
s0=2*(W[0]+W[1])/rho-1
e=(X[0]+X[1])/s0-rho
h=X[2]/s0
c=h/rho**2
A=(X[0]-s0*z)/(rho+e-z)
H_c=X[1]/(rho+e-z)
q0,q1,q2,q3=[2*v-rho*w for v,w in zip(W,(A+C,H_c+D,C,D))]

sk=iter((1820502,-259412,3985897,-680680,2233553,-758957,-220192,5155353,504410,3439535,500120,-406576,957882,1040100,-749848,-62740,5171328,1590221,3398803,1691396,-179529,1145607,2337991,-327868,-76131,180034,1044672,209335,-51608,-9073,6024149,1621349,3985257,1746008,-240401,1737869,2200187,-395447,-126070,675374,1140286,-116330,-251898,-51038,409943,72855,-236702,-36038,21364,3097,6636206,1617694,4623903,1834645,-116966,2088890,2074721,-447468,-150354,910375,1228832,-21559,-171927,-43771,697116,548781,127359,23677,11974,2205,217978,263731,73776,15810,-1066,-625,-41));skew={}
for i in range(2,8):
 for j in range(1,i):
  v=[next(sk) for k in range(j+1)];skew[i,j]=v;skew[j,i]=[-x for x in v]
def coef(n,m,k,r=0):
  v=F0.get((min(n,m),max(n,m)),())
  return Q(v[k]+(skew[n,m][k] if r and n!=m else 0),DEN) if k<len(v) else Q(0)
def extra(n,m,j,r=0):
  if n>7 or m>7:return 0
  if j==0:return -coef(n,m,0,r)
  if j==1:return sum(coef(n,m,k,r) for k in range(min(n,m)+1))
  return sum(coef(n,m,k,r) for k in range(j-1))-coef(n,m,j-1,r)
R2=rho**2
def factor(n,m,j,corr):
  if m>K:return z/R2
  return (z+h*corr[n,m,j]+extra(n,m,j))/R2

scales=list(map(Q,".9950228 .9889539 .9851617 .9824921 .9808406 .9795721 .9785722 .9772413 .9768804 .9765578".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99226787436")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9); IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
D0=iter((-4802158,22016686,8515378,44533419,59839611,33215928,69895465,67862742,71076298,40091853,70293012,71076298,71076298,71076298,65119064,70674915,71076298,71076298,71076298,32300030,66695374,71076298,71076298,71076298,62600400,23669174,4907621));dl={}
for i in range(2,8):
 for j in range(1,i+1):dl[i,j]=dl[j,i]=Q(next(D0),DEN)
dl[1,1]=-sum(dl[i,j]*p0[i]*p0[j] for i,j in dl)/p0[1]**2
def delta(i,j):return dl.get((i,j),0)
md=max(map(abs,dl.values()));assert md<min(xx,a0_p-xx,rho)
rw={i:sum(p0[j]*delta(i,j) for j in I) for i in I}
muD=2*sum(i*p0[i]*rw[i] for i in I)
psi=dict(zip(I,[Q(v,DEN) for v in (0,490014,7144915,6533779,7063978,4789408,4640981,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
cc=iter((-14651311,-19788196,-34479188,-10191072,-26543390,11236687,21982158,-337931,3213556,0,9619615,-541118,0,0,0,26052724,21477570,49059612,10807904,26542879,-22473373,2212594,1180833,-6427111,0,1528712,783285,0,0,0));shift={}
for d in S:
 for i in range(1,6):
  for j in range(1,i+1):
   v=Q(next(cc),DEN) if d<2 else -shift[0,i,j]-shift[1,i,j]
   shift[d,i,j]=shift[d,j,i]=v
G=list(product(S,I));GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={}
for d in S:
 for i in I:
  rc[d,i]=sum(p0[j]*shift.get((d,i,j),0) for j in I)+rw[i]
for x,y in GG:
 d,i=x;b,j=y;z0=d==b
 t0=delta(i,j)+shift.get((d,i,j),0)
 assert abs(t0)<min(xx,a0_p-xx)
 r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*psi[j]+(2*rho-xx+rc[y])*psi[i])/2
 v=C*r0-t0+sp if z0 else D*r0+2*sp
 a=0 if z0 else 2
 for h0 in (v/2,-v/2):
  assert u[a]+h0>0 and eps4[a]*(u[a]+h0)>=(h0*(ts[a]-ts[a^1])/2)**2
  a+=1
 if z0:
  rt[d,i,j]=ts[0]*ts[1]*v
  q[x,y]=kt[d,i,j]=q2+(ts[0]+ts[1])*v-rho*psi[j]
  l[x,y]=a0_p-xx+t0
 else:
  q[x,y]=(q3+(ts[2]+ts[3])*v-2*rho*psi[j])/2
  assert q1-2*rho*dp*psi[i]>2*abs(q[x,y])
  l[x,y]=g2/2
 a1[x,y]=l[x,y]*p0[j]+rho*(x==y)
assert all(sum(l[x,y]*p0[y[1]] for y in G)<rho-Q(1,10000) for x in G)

def solve(X,Y):
 a=X.copy();b=Y.copy()
 for i in G:
  t=a[i,i]
  for M in a,b:
   for j in G:M[i,j]/=t
  for n in G:
   if n!=i:
    v=a[n,i]
    for M in a,b:
     for j in G:M[n,j]=Q((M[n,j]-v*M[i,j])*10**32//1,10**32)
 assert all(abs(sum(X[i,k]*b[k,j] for k in G)-Y[i,j])<Q(1,10**26) for i,j in GG)
 return b
L0=solve(a1,l);Z0=solve(a1,{(x,y):q[y,x] for x,y in GG})
base_cost={i:Q(1,10**19) for i in I}
vb={};zb={}
for x,y in GG:
 d,i=x;b,j=y
 assert abs(q[x,y])<1
 base_cost[i]+=p0[j]*q[x,y]*Z0[y,x]/3
 if b==d:
  vb[d,i,j]=rho*(L0[x,y]+L0[y,x])/2-h
  zb[d,i,j]=rho*Z0[y,x]-rt[d,i,j]
upper=3*c+xx+md
def lower(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def check_pole(cor,sd):
  cost=base_cost.copy()
  L_op=[a0_p+g2*C-g2*D/2,g2-g2*C+g2*D/2,-a0_p+xx+(rho+a0_p-xx)*C+g2*D/2,-g2+g2*C+(rho+a0_p-xx+g2/2)*D]
  assert lift(0)==L_op
  assert 0<xx<a0_p and C+D<1
  assert min(u+ts+[A,H_c,C,D,s0,e,h,z,rho*B+e-z])>0
  f_star=max(sum(abs(Q(x,DEN)) for x in v) for v in F0.values())
  u0=rho+e
  J={};pmax=0
  for i,j in IJ:
    for k in range(min(i,j)+2):
      st=max(i,j)<8
      l0=s0*extra(i,j,k,1)-sum(rt[d,i,j]*sd[d,i,j,k] for d in S)/3 if st else -max(abs(rt[d,i,j]) for d in S)
      J[i,j,k]=l0; pmax=max(pmax,abs(l0))
  bnd=pmax/(u0-z)
  assert pm<min(C,D/2) and C+D+3*pm<1
  assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
  for (i,j,k),l0 in J.items():
    for d in S:
      v=sd[d,i,j,k] if max(i,j)<8 else 0
      b=kt[d,i,j]
      assert u0*(q0-rho*dp*psi[i]+(b*v if abs(v)==1 else -abs(b)))+rho*l0>rho*bnd*z
    if max(i,j)<8:
      w0=2 if k==0 else (2<<min(i,j)) if k==1 else 1<<k
      cost[i]-=p0[j]*l0**2/(w0*(u0+z))
  assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
  assert z>h/3 and z+h+f_star<rho+e and z+h+f_star<3*h
  def cap(i):return (q0+q1-3*rho*dp*psi[i])**2*(rho+e-z)/(3*rho*rho)-g2*(q0-q1/2)**2*(rho+e-z)/(rho*B+e-z)
  pi={n:kappa*w[min(n,L)-1]*base(n) for n in range(1,K+1)}
  tail_pi=1-sum(pi.values())
  lp=tail_pi/3;vx=sum(vb[d,8,8] for d in S)/3-Q(1,10**20);wx=abs(sum(zb[d,8,8] for d in S)/3)+Q(1,10**20)
  assert e+vx*lp>0 and cap(8)-cost[8]-wx**2*lp/(e+vx*lp)>Q(1,10**6)
  pad=Q(1,10**15)
  loss={n:cost[min(n,8)] for n in pi}
  for k in range(K+1):
    Idx=range(K,max(k,1)-1,-1)
    def Rfn(B,n,m):
      lv=min(n,m)
      def cf(j):return sum(B[d,min(n,8),min(m,8)]*sd[d,n,m,j] for d in S)/3
      return cf(1)/2**(lv+1)+sum(cf(tv+2)/2**(tv+2) for tv in range(k,lv))-cf(k+1 if k else 0)/2**(k+1)
    M={(n,m):(e/pi[n] if n==m else 0)+Rfn(vb,n,m)-coef(n,m,k)/2**k for n in Idx for m in Idx}
    Z={(n,m):Rfn(zb,n,m)+s0*coef(n,m,k,1)/2**k for n in Idx for m in Idx}
    for nm in M:
      M[nm]=Q(M[nm]*10**17//1,10**17)-pad*(nm[0]==nm[1])
      Z[nm]=Q(Z[nm]*10**17//1,10**17)
    for tv in Idx:
      pivot=M[tv,tv]
      assert pivot>0
      for n in Idx:
        loss[n]+=2**k*(Z[n,tv]**2/pivot+pad*(tv==K))
      for m in Idx:
        if m>=tv:continue
        u0=M[tv,m]/pivot
        for n in Idx:
          if n<tv:M[n,m]-=M[n,tv]*u0
          Z[n,m]-=Z[n,tv]*u0
  margin=min(cap(min(n,8))-lv for n,lv in loss.items())
  assert margin>Q(1,10**6)
  return margin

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
def std(path):
  a=[(-1)**i*(V[int(j)]-V[int(k)]) for i,(k,j) in enumerate(zip(path,path[1:]))]
  t=(len(a)-1)//2
  x=sum(a) or a[t]+a[-1-t]
  assert x
  return int(x<0)^int(min(path,path[::-1]) in FLIP)

def path_of(i,p,n):
  w0=[i]
  for j in reversed(range(n)):
    w0.append((w0[-1]+1+(p>>j&1))%3)
  return ''.join(map(str,w0))

FLIP={path_of(v%3,v//3,(v//3).bit_length()-1) for v in CODES}
assert len(FLIP)==283 and max(map(len,FLIP))==12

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
        u0=(j+1+x)%3
        fill(i,u0,q*2+x,n+1,d+(1-2*(n&1))*(V[u0]-V[j]))
  for i in S:
    fill(i,i,0,0,0)
  for n in range(1,K+1):
    for i in S:
      for q,s in enumerate(T[n][i]):
        assert s==(n&1)^T[n][(i+n+q.bit_count())%3][((1<<n)-1)^rev[n][q]]
  return T,rev

def xi(i,j):return 0 if (0,i,j) in shift else xx-delta(i,j)
bonus=sum((xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
add=sum((i+j)*(xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
diagwt={n:p0[n]**2/(2<<n) for n in range(1,6)}
om=sum((xx-delta(n,n))*v for n,v in diagwt.items())
def single_weights(T):
  corr={};sd={}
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
      hh=min(n,m)
      p=[2*sum(a*b for a,b in zip(tally[n][j],tally[m][j])) for j in range(hh+1)]
      l=[Q(-p[0],2<<n+m),Q(p[hh],2<<n+m-hh)]
      l.extend(Q(p[j]-p[j+1],1<<n+m-j) for j in range(hh))
      for j,q in enumerate(l):
        sd[i,n,m,j]=q;corr[n,m,j]=corr.get((n,m,j),Q(0))+q/3
  lo,hi=min(corr.values()),max(corr.values())
  assert lo==-Q(2,3) and hi==1
  n0=35
  p=[Q(0)]+[lower(i) for i in range(1,n0+1)]
  a=[Q(0)]*(2*n0+1)
  for n,m in product(range(1,n0+1),repeat=2):
    if m<n:continue
    hh=n
    vals=[(n+m,Q(1,2)),(abs(n-m),Q(1,2<<hh))]
    vals.extend((n+m-2*j-1,Q(1,4<<j)) for j in range(hh))
    assert sum(u0 for k,u0 in vals)==1
    assert sum(u0*corr.get((n,m,j),0) for j,(k,u0) in enumerate(vals))==0
    sm=scale(n)*scale(m); wt=p[n]*p[m]*(1+(n!=m))
    for j,(k,u0) in enumerate(vals):
      if k:
        a[k]+=wt*u0*(xi(n,m)+sm*factor(n,m,j,corr))
  assert all(x>=0 for x in a)
  low=1-B-xx+bonus-om+sum(a)
  high=low+upper*(1-sum(p)**2)
  mean=sum(i*x for i,x in enumerate(a))
  mean+=upper*(2*mu-2*sum(p)*sum(i*x for i,x in enumerate(p)))
  assert 0<low<high and high-low<Q(1,10**13)
  return a,1/high,1/low,mean,lo,hi,corr,sd

def excess(N,a,t,Tm,mean,T,ec,bk,P,rr):
 # Gross rows times three; original lengths.
 def up(x):return -(-x//1)
 muM=Tm*((Q(1,3)-B-xx)*2*mu+muD+add+mean)
 gross=1-2*t/3+Tm*om
 assert 101*(2*Tm*mu/3+muM+gross*4/3)<400
 def rem(y):
  mom=mu if y else muM
  prob=1 if y else gross
  r=[]
  for n in range(1,36):
   J=range(1,n)
   def a0(j):return a0_p-xi(j,n-j)
   z=upper_p(n) if y else Tm*(a[n]+1/t-1/Tm+Q(1,U)+sum(a0(j)*upper_p(j)*upper_p(n-j) for j in range(1,n)))
   v=lower(n) if y else t*(a[n]+sum(a0(j)*lower(j)*lower(n-j) for j in range(1,n)))
   w=(3<<n)*(P[n] if y else rr[n]+sum(int(t*3*a0(j)*P[j]*P[n-j]/U) for j in J)) if n<=K else 0
   r.append((n,up(U*z)-w+(6<<n)*sum((0,j,n-j) in shift for j in J))); mom-=n*v; prob-=v
  assert min(w for n,w in r)>=0
  return up(U*(3*mom+10*prob)),r
 ry,rm=rem(True),rem(False)
 J=range(N+1);E=()
 cache={};states=[E]
 for i in (1,2):
  states += [p for p in product(range(4),repeat=i) if i==1 or p[0]^p[1]>=2]
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    key=n,2*b+(p>>(n-1)),p>>max(0,n-2)&1,p&3,ec[n][i][p]
    v,w=D.get(key,(0,0));D[key]=v+3*P[n],w+3*(rr[n]+bk[i][(1<<n)|p])
 for i,u in product(S,states):
  D=cache[i,u]={}
  for (n,b,c,f,j),(v,w) in bins[i].items():
   p=u
   for x in (b,) if n==1 else (b,(b&2)^2^c):
    if p and p[-1]^x<2:p=p[:-1]+((x^1,) if p[-1]==x else ())
    else:p=p+(x,)
   l=((b&2)^(2*((n-1)&1)))+(f&1)
   if n==3:p=p+(l,)
   if n>=4:
    d=len(p)+n-4;p=((l&2)^2^(f>>1),l)
   else:d=max(0,len(p)-2);p=p[-2:]
   key=d,j,p
   a0,a1=D.get(key,(0,0));D[key]=a0+v,a1+w
 def step(i,u,y):
  def remcost(B,stop):
   h,R=B
   return [h*U+sum(w*(3*U*max(0,n+len(u)-q)+(0 if stop else C[max(0,q-n-len(u))])) for n,w in R) for q in J]
  r=remcost(ry,False) if y else [x+up(2*Tm*z/3) for x,z in zip(remcost(rm,False),remcost(ry,True))]
  for (d,j,p),(v,w) in cache[i,u].items():
   L=F[j,p];h=len(p);m=-((-Tm.numerator*v*2)//Tm.denominator)
   for q in J:
    k=q-d if q>d else 0;base=3*U*(d-q) if q<d else 0
    r[q]+=(v if y else w)*(base+2*U*(h-k if h>k else 0)+L[k])
    if not y and d+h>q:r[q]+=m*((d+h-q)*U)
  return [-(-10021*x//(30000*U)) for x in r]
 F={(i,u):[6*U]*(N+1) for i in S for u in states}
 for _ in range(10):
  C=[max(F[i,E][q] for i in S) for q in J]
  F={k:step(*k,False) for k in F}
 return [Q(2501,2500*U)*(F[i,E][N]+Tm*step(i,E,True)[N])/(1+t) for i in S]

def build_blocks(T,rev,ec,P,t,masks):
 bk=[array('Q',[0])*(2<<K) for _ in S]
 qs_l=[None]
 for l in range(1,K):
  rvl,m1=rev[l],masks[l-1]; pj=[]
  for j in S:
   qs=[[[],[]],[[],[]]]; rv=[[[],[]],[[],[]]]; qm=[[[],[]],[[],[]]]
   for q,b in enumerate(T[l][j]):
    r0=rvl[q]; pa=r0&1; qs[b][pa].append(q); rv[b][pa].append(r0); qm[b][pa].append(q&m1)
   pj.append(([qs[0][0]+qs[0][1],qs[1][0]+qs[1][1]],qm,[[list(zip(qs[b][p],rv[b][p])) for p in (0,1)] for b in (0,1)]))
  qs_l.append(pj)
 for n in range(2,K+1):
  for k in range(1,n):
   l=n-k; ms=int(t*(1-3*(B+xx-delta(k,l)))*P[k]*P[l]/U)
   if not ms or (0,k,l) in shift:continue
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
     fb=p>>l if k>=l else 0
     for q,rv in qdf:
      sm=~(p^rv)&mk
      if sm:d=(sm&-sm).bit_length()-1; e0=lm1-d; bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
      else:bi[fb or (slk|(q&mlk))]+=ms
 for (j,k,l),v in shift.items():
  for i in S:
   for p,s in enumerate(T[k][i]):
    if ec[k][i][p]!=j:continue
    for q,b in enumerate(T[l][j]):
     for a in (0,1):
      x,y=(1<<k)+p,(1<<l)+q
      h=x<<l|q
      if s^((k-1)&1)==b^a:
       d=0;r=rev[l][q]
       while d<min(k,l) and (x^r)>>d&1:d+=1
       if d==l:h=x>>l
       elif d==k:h=(1<<(l-k))|(y&masks[l-k])
       else:h=(((x>>d)^1)<<(l-d-1))|(y&masks[l-d-1])
      f=(xx-delta(k,l)-v)/2
      bk[i][h]+=int(3*t*(f if a else a0_p-f)*P[k]*P[l]/U)
 return bk

# Score increments telescope at same-sign joins. Average the total
# coding floor over the starting colors before using the overlap bound.
Vv=(0,3,5)
Gg={}
assert 1090508**8>2*10**48 and 2*917005**8>10**48
a0=1
for s in (-1,1):
 xx0=[1]*3
 for n0 in range(1,101):
  def v0(i,j):
   d=s*(Vv[j]-Vv[i])
   return Q(1090508 if d>0 else 917005,10**6)**abs(d)
  xx0=[sum(xx0[i]*v0(i,j) for i in S if i!=j) for j in S]
  a0+=sum(xx0)*Q(1,4)**max(0,n0-15)/3
  s=-s
assert a0+1<1796500 and 10*Q(31,10)**15*Q(31,40)**85<1
for i in range(-160,96):
 x=1<<(187+i)
 a0=0
 for j in reversed(range(36)):
  if (a0+2**j)**8<=x:a0+=2**j
 assert a0**8<=x<(a0+1)**8
 Gg[i]=a0
def vals(i):
 D=array('b',[0,0]);E=bytearray((0,i))
 for n in range(1,20):
  r=(-1)**(n-1)
  for p in range(1<<(n-1),1<<n):
   u=E[p];v=(u+1)%3;w=(u+2)%3;b=D[p]-r*Vv[u]
   D.extend((b+r*Vv[v],b+r*Vv[w]));E.extend((v,w))
 return D
class TripleView:
 def __init__(self,q,y,r,t):
  self.args=q,y,r
  self.t=t
 def __iter__(self):
  if self.t<=1<<(BITS+2-CUT):return zip(*self.args)
  return (v for v in zip(*self.args) if v[1]>=self.t)
def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 pole_margin=check_pole(corr,sd)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=15
 assert N==19 and 2*(Q(1,3)+Q(1,81)+Q(1,1080))<Q(25,36)
 bw=[];mass=[];scale0=[];low=[]
 for i in S:
  c0=sum(v*(-Q(1,2))**n*shift[i,n,n] for n,v in diagwt.items())
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(3328,10000)<a0<=b0<Q(334,1000)
  low.append(a0*(1-a0)+2*t/9)
  assert Q(33289,100000)<a0<=b0<Q(33358,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(2501,2500)*low[-1]
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr)
 def ma(m):return [0]*(1<<m) if m<13 else (array('Q',[0])*(1<<m) if m<=16 else array('I',[0])*(1<<m))
 total=[[[ma(m) for m in range(N)] for _ in (0,1)] for _ in S]
 svs=[0]*3; shs=[0]*3; cover=0;dc=[0]*3;Yd=[0]*16;Md=0;Ds=[vals(i) for i in S]; F=[None]; thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N; fm=3 if n<16 else 1; kb=[]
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
      if n>=17 and k<=2:
       b0=TripleView(q0,y0,r0,fl);b1=TripleView(q1,y1,r1,fl)
      elif fl>thr:
       b0=[(q,y,r) for q,y,r in zip(q0,y0,r0) if y>=fl]
       b1=[(q,y,r) for q,y,r in zip(q1,y1,r1) if y>=fl]
       if not b0 and not b1:continue
      else:b0,b1=list(zip(q0,y0,r0)),list(zip(q1,y1,r1))
      ab=True; bj.append((m,masks[min(k,m)],masks[m-1],m-1,None,b0,b1))
   if ab:kb.append((k,bl))
  rows=[]
  for i in S:
   sc=scale0[i];ai=3*bw[i]
   t0,t1,bk=total[i][0],total[i][1],blocks[i]
   if not mid:tn0,tn1=array('I',[0])*(1<<N),array('I',[0])*(1<<N); t0x,t1x=t0+[tn0],t1+[tn1]
   else:t0x,t1x=t0,t1
   f0=[ma(m) for m in range(n+1)] if mid else None
   f1=[ma(m) for m in range(n+1)] if mid else None
   if n<=K:
    v,rn=ty[n],rr[n]; t0n,t1n=t0x[n],t1x[n]
    assert mid
    f0n,f1n=f0[n],f1[n]
    for pi,sg in enumerate(T[n][i]):
     b=bk[(1<<n)|pi]+rn
     dd=(1-2*sg)*Ds[i][(1<<n)|pi]
     Yd[n]+=dd;Md+=dd*b
     w0=bw[ec[n][i][pi]];val=(b*w0>>sh)+2*v//3
     (f0n,f1n)[sg][pi]=val
     (t0n,t1n)[sg][pi]+=(ai*val+2*w0*v)>>(sh+1)
   if mid:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k; tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi]; b=bk[p]+bn; c0=(ai*b>>(sh+1))+co; a0=s^tg; p0=p&1
      ts_a=t0x if s==0 else t1x; fs=f0 if s==0 else f1
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       mo=k+m
       if mo<=N:
        bs=pi<<m; dt=ts_a[mo]; df=fs[mo]
        for q,y,_ in b0:idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
        for q,y,_ in b1:idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs:
        bs0=(pi^1)<<mm1; dt=ts_a[mo0]; df=fs[mo0]
        for q,y,_ in bs:idx=bs0|(q&m1); dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
       if bd:
        if k==m:dtf,fi,dff=t0x[0],0,f0[0]
        elif k>m:dtf,fi=ts_a[k-m],pi>>m; dff=fs[k-m]
        else:
         fmk,sfb=masks[m-k],a0^ko; dtf=(t0x if not sfb else t1x)[m-k]; dff=(f0 if not sfb else f1)[m-k]
        for q,y,rv in bd:
         sm=~(p^rv)&mk
         if sm:
          d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
          idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts_a[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
         else:
          idx=fi if k>=m else q&fmk; dtf[idx]+=c0*y>>sh; dff[idx]+=b*y>>sh
   else:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k; tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi]; c0=(ai*(bk[p]+bn)>>(sh+1))+co; a0=s^tg; p0=p&1; ts_a=t0x if s==0 else t1x
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; continue
       mo=k+m
       if mo<=N:
        bs=pi<<m; dt=ts_a[mo]
        for q,y,_ in b0:dt[bs|q]+=c0*y>>sh
        for q,y,_ in b1:dt[bs|q]+=c0*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs:
        bs0=(pi^1)<<mm1; dt=ts_a[mo0]
        for q,y,_ in bs:dt[bs0|(q&m1)]+=c0*y>>sh
       if bd:
        if k==m:dtf,fi=t0x[0],0
        elif k>m:dtf,fi=ts_a[k-m],pi>>m
        else:fmk,dtf=masks[m-k],(t0x if a0^ko==0 else t1x)[m-k]
        for q,y,rv in bd:
         sm=~(p^rv)&mk
         if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts_a[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
         else:dtf[fi if k>=m else q&fmk]+=c0*y>>sh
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
    for sg,za in enumerate((tn0,tn1)):
     for j,b in enumerate(za,1<<N):
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x; di=(1-2*sg)*Ds[i][j];tc=Gg[di-64]
        if x<=tc:cover+=x;dc[i]+=277*x;continue
        cover+=tc;dc[i]+=x*(di-64);kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0; del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[];miss=0
 for i in S:
  sc=scale0[i];sv,sh0=svs[i],shs[i]
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m]; total[i][sg][m]=None
    for j,b in enumerate(za,1<<m):
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x; di=(1-2*sg)*Ds[i][j];tc=Gg[di-16*max(m-15,0)]
       if x<=tc:cover+=x;dc[i]+=277*x;continue
       cover+=tc;dc[i]+=x*(di-16*max(m-15,0));kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  miss+=d;z0=1+Q(sh0,U<<28)+Q(dc[i]+277*d,8*U)+2*tail[i]
  assert z0>0
  H+=mass[i]*z0
 assert min(Yd)>=0 and Md>10**10 and tmax<2 and tmax-t<Q(1,10**12)
 sumY=sum(x*y for x,y in zip(Yd,P))
 Md+=sum(int(t*(1-3*(B+xx-delta(k,j-k)))*2*Yd[k]*P[k]*lower(j-k)/3) for j in range(16,31) for k in range(j-15,16))
 drift=(3*(Md-10**10)+4*t*sumY)/(3*U)
 dz=-(-(max(mass)*(3*1796500*Gg[0]+10**8)-min(low)*(cover+miss))//1)
 assert dz<0
 rate=(H-drift/8+Q(36*dz,25*U))/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   drift_floor_trillionths=drift*10**12//1, normalizer_excess_upper_units=dz,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(".024993671") and xx==Q(".071106298")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.87793412035")
  entropy=Q("3.48258077798")
  circuit=Q(".351745345")
  gamma=Q(".898050526363")
  eps=Q(1,10**10)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
