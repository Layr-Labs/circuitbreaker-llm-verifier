"""Exact finite calculations for the split same-slot and overlap-corrected
CAT(0) pole theorem (geometry.md section 7 and walks.md sections 6-7)."""
import json
from array import array
import sys
from fractions import Fraction as Q
from itertools import product,accumulate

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
r=Q(".3516366")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
# 3*(sentinel-prefixed binary turn string) + starting color
CODES=accumulate([57,33,90,16,66,6,76,16,3,21,3,63,3,3,24,15,40,39,143,9,36,3,3,8,4,3,32,43,42,46,14,3,27,3,125,16,12,13,39,106,28,132,60,42,119,25,3,9,9,66,129,36,3,57,142,104,84,15,82,3,209,3,15,1,248,3,31,14,3,25,41,36,33,11,49,3,92,5,61,85,42,3,7,34,88,3,51,33,55,60,58,5,9,56,3,9,33,55,99,271,60,18,28,17,3,16,3,21,3,30,33,6,3,25,44,3,27,67,3,63,3,171,287,3,27,24,7,257,36,9,69,20,46,6,3,21,12,3,78,12,3,25,18,39,3,3,41,25,20,90,16,44,3,19,6,26,1,2,9,6,3,19,137,11,7,3,3,119,139,3,3,30,27,66,6,3,150,3,3,99,90,18,39,153,97,39,98,3,48,66,33,39,159,145,72,18,45,66,42,8,109,18,72,147,33,9,137,3,16,10,43,9,3,33,1,2,9,32,7,87,18,39,3,3,63,3,3,30,36,3,148,23,15,112,72,147,141,434,117,36,3,63,278,79,171,27,45,18,36,3,3,3,31,32,3,27,12,3,1,77,39,18,36,3,6,27,58,60,26,3,9,24,6,3,150,3,3,10,15,40,34,43,47])
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (20622210,71393881,88516924,575989532,20345899)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (998841223,983203700,1009500795,966573016)]
fs=iter([-20346891,13199034,-10173943,7256783,-5087470,15257429,6110232,-996,5984484,5085478,15257429,8599076,10171951,10170955,14726858,721762,5085478,7747271,10171951,18293378,7025344,12715188,17800666,14350206,476900,9108999,19280950,16167419,6148019,69484,7628715,11659399,10171951,17935029,4807073,11327983,18956698,11433133,504099,7172041,17343992,14719328,7442278,463258,5563237,15157059,12990045,9626369,5703419,312708,10171951,8001721,11896072,15656863,5769720,7832538,18004489,10641649,582567,5159106,14533152,14091167,7563477,506035,4719538,12277078,12200849,9865654,3940272,168362,1298893,2449567,-1628046,-3250240,-576635,-268098,210326,11125665,8720618,10597977,13374807,4753996,6912432,16020069,8975624,601415,4911108,12259836,11181552,5226199,509092,3646388,8217336,6482149,4169534,1446657,-49168,300030,952062,-2148957,-3207591,-849061,-141655,143042,-728670,-341270,-866567,-1009210,-405961,-88359,-40200,273])
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
eps4=[Q(j,DEN) for j in (749,777,1092,2891)]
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

sk=iter((1767313,-399475,4009340,-1260668,2239262,-1165924,-538499,4600408,-5410,2891879,188870,-632238,740285,1020657,-283119,-53603,4775281,1032806,2914209,1058989,-260391,989387,2124185,81760,-51571,362004,996157,306181,-37072,5028,4620278,2332901,3155167,2724838,42726,1518160,3095689,576999,-17592,604791,2199701,711915,-67821,3209,426463,1243972,-9429,-108700,-9379,3471,4776177,2667838,3375516,3095136,-40718,1504155,3864318,303236,-36522,765330,2366412,184535,-142065,-23215,629963,1030156,11529,-45103,-7797,1977,240830,267984,49693,5701,-4303,-1485,-55));skew={}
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

scales=list(map(Q,".997466 .9913675 .9880235 .9859416 .984525 .983317 .9825344 .9811356 .9809049 .9806702".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99478701421")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9); IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
D0=iter((-5504476,18100722,20012017,46138516,50067056,33222650,54823944,64132021,69827747,41296423,58996340,68400528,71363881,70737940,41231923,67294104,71308014,71363881,71363881,32067444,52656800,68137097,71363881,71363881,63885888,24985459,5881061));dl={}
for i in range(2,8):
 for j in range(1,i+1):dl[i,j]=dl[j,i]=Q(next(D0),DEN)
dl[1,1]=-sum(dl[i,j]*p0[i]*p0[j] for i,j in dl)/p0[1]**2
def delta(i,j):return dl.get((i,j),0)
md=max(map(abs,dl.values()));assert md<min(xx,a0_p-xx,rho)
rw={i:sum(p0[j]*delta(i,j) for j in I) for i in I}
muD=2*sum(i*p0[i]*rw[i] for i in I)
psi=dict(zip(I,[Q(v,DEN) for v in (0,1957796,6858573,8839249,8898561,11424910,10289503,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
cc=iter((-14950419,-21667889,-21321692,-3423651,-1425659,4931624,17003683,6487755,6249615,-2319048,12223505,3139271,2629040,0,-16955,25450617,21479286,29100776,-4608722,9687854,-17397991,-5465432,8466250,-7215364,1535412,-1690814,9013430,-4915948,0,222742));shift={}
for d in S:
 for i in range(1,6):
  for j in range(1,i+1):
   v=Q(next(cc),DEN) if d<2 else -shift[0,i,j]-shift[1,i,j]
   shift[d,i,j]=shift[d,j,i]=v
eta={};ee=iter((18336647,4968004,3054825,6387062,-11129977,-16365201,16494493,7265540,-345770,-3855183,14237603,6240052,-233733,0,-642897,-18783697,-9081351,-24162384,-61032,-15537511,11904438,10060214,-1941721,10897582,-723,7288450,-1962587,7733022,0,-403199,14622476,6854000,14364271,7683813,7056238,-8830458,5434706,6864308,-4859949,-752498,6029223,-5125832,-667126,0,-831729))
R5=range(1,6)
for d in S:
 for i in R5:
  for j in range(1,i+1):eta[d,i,j]=eta[d,j,i]=Q(next(ee),DEN)
leg={(d,i,j):Q(v,DEN)for (d,i,j),v in zip(product(S,R5,R5),(10118768,-327389,3628428,-15145946,-12006782,-389636,1707446,8318599,-6470754,-6212800,36174864,15784609,16365201,982246,334313,19722375,7153995,345770,1958018,0,12733656,6683498,233733,0,404166,2272770,-9113147,-9015199,11981510,6505379,8032710,1432796,-462291,2982066,2235547,2458286,-462291,-5791348,-10866366,-7733022,21564939,6557838,13913437,-723,0,16172884,2491337,7879301,0,262981,-13074488,-486007,415484,-4413170,5558414,-15103969,-12879773,4006562,10443822,1912232,-36051163,-29091153,-8830458,-5556380,-676444,-39831606,-24145544,-5569680,-752498,0,-37740164,-15121159,-667126,0,-831729))}
def split(d,i,j,p,b):
 k=d,i,j
 return shift[k]+p*b*eta[k]+p*leg[k]+b*leg[d,j,i]
def tags(i):return (1,-1) if i<=5 else (0,)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*(shift[d,i,j]+p*leg[d,i,j])for j in R5) +rw[i] if p else rw[i]
for x,y in GG:
 d,i,p=x;b,j,w1=y;z0=d==b
 t0=delta(i,j)+(split(d,i,j,p,w1) if p*w1 else 0)
 assert abs(t0)<min(xx,a0_p-xx)
 r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*psi[j]+(2*rho-xx+rc[y])*psi[i])/2
 v=C*r0-t0+sp if z0 else D*r0+2*sp
 a=0 if z0 else 2
 for h0 in (v/2,-v/2):
  assert u[a]+h0>0 and eps4[a]*(u[a]+h0)>=(h0*(ts[a]-ts[a^1])/2)**2
  a+=1
 if z0:
  rt[d,i,j,p,w1]=ts[0]*ts[1]*v
  q[x,y]=kt[d,i,j,p,w1]=q2+(ts[0]+ts[1])*v-rho*psi[j]
  l[x,y]=a0_p-xx+t0
 else:
  q[x,y]=(q3+(ts[2]+ts[3])*v-2*rho*psi[j])/2
  assert q1-2*rho*dp*psi[i]>2*abs(q[x,y])
  l[x,y]=g2/2
 a1[x,y]=l[x,y]*wt[y]+rho*(x==y)
assert all(sum(l[x,y]*wt[y] for y in G)<rho-Q(1,10000) for x in G)

def solve(X,Y,G=G):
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
 assert all(abs(sum(X[i,k]*b[k,j] for k in G)-Y[i,j])<Q(1,10**26) for i in G for j in G)
 return b
L0=solve(a1,l);Z0=solve(a1,{(x,y):q[y,x] for x,y in GG})
base_cost={i:Q(1,10**19) for i in I}
vb={};zb={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 assert abs(q[x,y])<1
 base_cost[i]+=wt[y]*q[x,y]*Z0[y,x]/(3*len(tags(i)))
 if b==d:
  k=d,i,j,p,w1
  vb[k]=rho*(L0[x,y]+L0[y,x])/2-h
  zb[k]=rho*Z0[y,x]-rt[k]
upper=3*c+xx+md
def lower(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def check_pole(cor,sd):
  cost=base_cost.copy()
  def pairs(i,j):return product(S,tags(i),tags(j))
  def cf(B,n,m,j):
    i,l=min(8,n),min(8,m)
    return sum(B[d,i,l,p,q]*v for d,p,q,v,r in sd[n,m,j])/3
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
      l0=s0*extra(i,j,k,1)-cf(rt,i,j,k) if st else -max(abs(rt[d,i,j,p,q]) for d,p,q in pairs(i,j))
      J[i,j,k]=l0; pmax=max(pmax,abs(l0))
  bnd=pmax/(u0-z)
  assert pm<min(C,D/2) and C+D+3*pm<1
  assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
  for (i,j,k),l0 in J.items():
    def lo(u,v,c):return u*v/c if abs(v)==c else -abs(u)
    b=min(lo(kt[d,i,j,p,q],v,c1)for d,p,q,v,c1 in sd[i,j,k]) if max(i,j)<8 else -max(abs(kt[d,i,j,p,q])for d,p,q in pairs(i,j))
    assert u0*(q0-rho*dp*psi[i]+b)+rho*l0>rho*bnd*z
    if max(i,j)<8:
      w0=2 if k==0 else (2<<min(i,j)) if k==1 else 1<<k
      cost[i]-=p0[j]*l0**2/(w0*(u0+z))
  assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
  assert z>h/3 and z+h+f_star<rho+e and z+h+f_star<3*h
  def cap(i):return (q0+q1-3*rho*dp*psi[i])**2*(rho+e-z)/(3*rho*rho)-g2*(q0-q1/2)**2*(rho+e-z)/(rho*B+e-z)
  pi={n:kappa*w[min(n,L)-1]*base(n) for n in range(1,K+1)}
  tail_pi=1-sum(pi.values())
  lp=tail_pi/3;vx=sum(vb[d,8,8,0,0] for d in S)/3-Q(1,10**20);wx=abs(sum(zb[d,8,8,0,0] for d in S)/3)+Q(1,10**20)
  assert e+vx*lp>0 and cap(8)-cost[8]-wx**2*lp/(e+vx*lp)>Q(1,10**6)
  pad=Q(1,10**15)
  loss={n:cost[min(n,8)] for n in pi}
  for k in range(K+1):
    Idx=range(K,max(k,1)-1,-1)
    def Rfn(B,n,m):
      lv=min(n,m)
      def f(j):return cf(B,n,m,j)
      return f(1)/2**(lv+1)+sum(f(tv+2)/2**(tv+2) for tv in range(k,lv))-f(k+1 if k else 0)/2**(k+1)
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
def price(x):
  k=x.bit_length()-1
  a=(x<<35)>>k
  u0=(a>>24)-2048
  return base_k[k]-logs[u0]-((dlogs[u0]*(a&16777215))>>24)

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
ea={n:sum(eta[d,n,n] for d in S)/3 for n in R5}
om=sum((xx-delta(n,n)-ea[n])*v for n,v in diagwt.items())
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
      def inner(k,s):
        l=1<<(k-1);a=tally[n][k];b=tally[m][k];off=0 if s==1 else l
        return Q(sum(a[j]*b[j]for j in range(off,off+l)),1<<(n+m-k))
      def emit(k,s,u,v,w):
        sd.setdefault((n,m,k),[]).append((i,s if n<=5 else 0,u if m<=5 else 0,v,w))
        corr[n,m,k]=corr.get((n,m,k),0)+v/3
      for j,s in enumerate((1,-1)):
        emit(1,s,s,inner(hh,s),Q(1,2))
        for k in range(1,hh):emit(k+2,s,s,2*inner(k,s)-inner(k+1,s),Q(1,2))
        for k,u in enumerate((1,-1)):
          v=Q(-tally[n][1][j]*tally[m][1][k],1<<(n+m))
          emit(0,s,u,v,Q(1,4))
          if k!=j:emit(2,s,u,-2*v,Q(1,2))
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
  return up(U*(3*mom+7*prob)),r
 ry,rm=rem(True),rem(False)
 J=range(N+1); E=4
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    k=n,2*b+(p>>(n-1)),ec[n][i][p],2*(b^((n-1)&1))+(p&1)
    v,w=D.get(k,(0,0)); D[k]=v+3*P[n],w+3*(rr[n]+bk[i][(1<<n)|p])
 def step(i,u,y):
  def remcost(B,stop):
   h,R=B
   return [h*U+sum(w*(3*U*max(0,n+(u!=E)-q)+(0 if stop else C[max(0,q-n-(u!=E))])) for n,w in R) for q in J]
  r=remcost(ry,False) if y else [x+up(2*Tm*z/3) for x,z in zip(remcost(rm,False),remcost(ry,True))]
  for (n,b,j,l),(v,w) in bins[i].items():
   d=n-1+(u!=E); a0=l
   if (u^b)<2:
    d-=1+(u!=b)
    if n==1:
     d=0; a0=E if u!=b else b^1
   L=F[j,a0]; h=a0!=E; m=-((-Tm.numerator*v*2)//Tm.denominator)
   for q in J:
    p=q-d if q>d else 0; base=3*U*(d-q) if q<d else 0
    r[q]+=(v if y else w)*(base+2*U*(h and p==0)+L[p])
    if not y and d+h>q:r[q]+=m*((d+h-q)*U)
  return [-(-101*x//(300*U)) for x in r]
 F={(i,u):[5*U]*(N+1) for i in S for u in range(5)}
 for _ in range(10):
  C=[max(F[i,E][q] for i in S) for q in J]
  F={k:step(*k,False) for k in F}
 return [Q(101,100*U)*(F[i,E][N]+Tm*step(i,E,True)[N])/(1+t) for i in S]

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
      f=(xx-delta(k,l)-split(j,k,l,2*(p&1)-1,1-2*(q>>(l-1))))/2
      bk[i][h]+=int(3*t*(f if a else a0_p-f)*P[k]*P[l]/U)
 return bk

def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 pole_margin=check_pole(corr,sd)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=19
 bw=[];mass=[];scale0=[]
 for i in S:
  c0=sum(v*(-Q(1,2))**n*(shift[i,n,n]+eta[i,n,n]-ea[n]+2*(leg[(i+1)%3,n,n]-leg[(i-1)%3,n,n])) for n,v in diagwt.items())
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(332,1000)<a0<=b0<Q(335,1000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(101,100)*(a0*(1-a0)+2*t/9)
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr)
 def ma(m):return [0]*(1<<m) if m<16 else (array('Q',[0])*(1<<m) if m==16 else array('I',[0])*(1<<m))
 total=[[[ma(m) for m in range(N)] for _ in (0,1)] for _ in S]
 svs=[0]*3; shs=[0]*3; saved=[0]*3; F=[None]; thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N; fm=9 if n<16 else 5 if n==16 else 3 if n==17 else 2; kb=[]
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
    for za in (tn0,tn1):
     for b in za:
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x; saved[i]+=min(x,1441792); v=max(x,1441792); kb0=v.bit_length()-1; am0=(v<<35)>>kb0; u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0; del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[]
 for i in S:
  sc=scale0[i];sv,sh0=svs[i],shs[i]
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m]; total[i][sg][m]=None
    for b in za:
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x; saved[i]+=min(x,1441792); v=max(x,1441792); kb0=v.bit_length()-1; am0=(v<<35)>>kb0; u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  slack=((3<<20)-3)*1441792-saved[i]-d
  H+=mass[i]*(1+Q(sh0+price(1441792)*d,U<<28)+2*tail[i]+Q(max(3*slack,0),2*U))
 rate=H/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(".02062221") and xx==Q(".071393881")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.8776524277")
  entropy=Q("3.4817274179")
  circuit=Q(".35177565")
  gamma=Q(".897895695")
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
