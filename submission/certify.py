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
r=Q(".3518085")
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
B,xx,C,D,z=[Q(i,DEN) for i in (27828208,73577787,84753157,585634242,27150155)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (998895525,985193214,1007958795,964547891)]
F0={(1,1):[-17753035,-10650663],
    (1,2):[-6527487,-6615349],
    (2,2):[-914714,-3562175,-3597390],
    (1,3):[4698060,911033],
    (2,3):[10310834,12417402,2812092],
    (3,3):[9116643,13814703,7554158,839050],
    (1,4):[10310834,7328575],
    (2,4):[12630197,18586900,6896321],
    (3,4):[8711844,19022678,12847228,529029],
    (4,4):[6493697,14769368,13971231,5315871,49612],
    (1,5):[13117221,10317406],
    (2,5):[11850446,16336470,5333400],
    (3,5):[7218849,16695087,9965066,521768],
    (4,5):[4926300,12626677,11127254,5288196,445158],
    (5,5):[4120371,10604797,9468039,7012602,3952900,307286],
    (1,6):[12426099,9589757],
    (2,6):[10261477,13190115,4717626],
    (3,6):[5894040,13817976,8476831,536126],
    (4,6):[3646706,10108296,9865341,5225514,436055],
    (5,6):[3061301,8577042,8298177,6399310,2412576,37008],
    (6,6):[-79559,127901,-3446594,-3943430,-722686,-302724,192437],
    (1,7):[11749634,8402170],
    (2,7):[9400532,11390363,3992527],
    (3,7):[5484378,11987457,7541289,537967],
    (4,7):[3297351,8744123,8599035,4272890,467429],
    (5,7):[1826279,4805586,3087117,1984540,605695,-120058],
    (6,7):[-878082,-552397,-2915674,-3257959,-828007,-139375,136068],
    (7,7):[-794552,-444292,-718111,-781310,-314295,-70485,-32303,-36],
    (1,8):[11718177,8684195],
    (2,8):[9234667,11799928,3597565],
    (3,8):[5440222,12344227,6543724,526392],
    (4,8):[3401289,8784809,7112205,3413461,406373],
    (5,8):[971342,3427011,1925827,1326628,302766,-125960],
    (6,8):[-1102227,-720657,-1652841,-1654318,-377455,-36698,100576],
    (7,8):[-664044,-343734,-428193,-451851,-201426,-44491,-18300,-1126],
    (8,8):[6442,43045,60130,65001,75051,88566,91708,92890,-93880],
    (1,9):[11138745,8278071],
    (2,9):[9259815,11366065,3304370],
    (3,9):[5159315,10510596,5300705,449967],
    (4,9):[2706770,6777731,5410804,2607286,311166],
    (5,9):[640213,2583511,1489588,1027934,225001,-98725],
    (6,9):[-880613,-495132,-1145883,-1142230,-246626,-20541,75321],
    (7,9):[-429941,-220035,-268991,-285529,-124569,-27281,-11262,-664],
    (8,9):[18098,41467,52091,55014,60174,67796,69175,69929,-70527],
    (9,9):[-1644,-365,12,35,16,24,27,28,29,29]}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
eps4=[Q(j,DEN) for j in (557,571,836,2146)]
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

sk=iter((1618673,-9519,3990101,-1105968,2228745,-1620348,-292028,4890242,71179,3269603,-367896,-636001,765347,1043950,-756155,-86327,5244385,611800,3344714,164419,-426174,1094682,1224885,-577213,-119320,202098,390642,-54044,-167865,-30531,6004648,1045379,3942650,842915,-349476,1688876,1708616,-502082,-149414,740856,824877,-102330,-242488,-49766,476067,433366,5301,39159,23221,2343,6366399,1318345,4334878,1282035,-208942,1950339,1949914,-375404,-158575,961880,1113103,75652,-142987,-39545,731622,789561,243783,63964,15583,1011,233907,229873,72524,14417,-1153,-593,-29,6383224,1248742,4513427,1090263,-108641,1874281,1739631,-123786,-123332,1008171,965005,346835,-4737,-14271,774671,589970,299568,82482,16654,-418,190277,120882,103687,60625,17708,4247,71,14792,-1467,21760,17881,8489,2146,773,55,7145426,1424423,4379645,847889,-68355,1879222,1485583,-44007,-68109,849221,720536,312106,22871,-5862,607584,466190,271794,85273,17069,-645,147488,108122,107347,71932,22194,5491,91,20337,9029,28270,24481,11663,2995,1000,83,4693,3574,3510,2914,1794,691,285,137,2));skew={}
for i in range(2,10):
 for j in range(1,i):
  v=[next(sk) for k in range(j+1)];skew[i,j]=v;skew[j,i]=[-x for x in v]
def coef(n,m,k,r=0):
  v=F0.get((min(n,m),max(n,m)),())
  return Q(v[k]+(skew[n,m][k] if r and n!=m else 0),DEN) if k<len(v) else Q(0)
def extra(n,m,j,r=0):
  if n>9 or m>9:return 0
  if j==0:return -coef(n,m,0,r)
  if j==1:return sum(coef(n,m,k,r) for k in range(min(n,m)+1))
  return sum(coef(n,m,k,r) for k in range(j-1))-coef(n,m,j-1,r)
R2=rho**2
def factor(n,m,j,corr):
  if m>K:return z/R2
  return (z+h*corr[n,m,j]+extra(n,m,j))/R2

scales=list(map(Q,".9931225 .9862279 .9828039 .9802183 .9784068 .9768218 .975817 .9753498 .975117 .9738611".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99012196982")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,11); IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,10)};p0[10]=1-sum(p0.values())
D0=iter((-5657136,6191044,18359376,45904445,54696377,42943018,71766161,73547787,73547787,61326346,71724981,73547787,73547787,73547787,67521030,72951299,73547787,73547787,73547787,30058057,68100022,73547787,73547787,73547787,59975698,20683654,4096620,68109944,73547787,73547787,73545934,50072998,13315287,2593348,2136675,68354878,72350025,71635625,70390813,46451178,11780639,2037773,1996806,-2051));dl={}
for i in range(2,10):
 for j in range(1,i+1):dl[i,j]=dl[j,i]=Q(next(D0),DEN)
dl[1,1]=-sum(dl[i,j]*p0[i]*p0[j] for i,j in dl)/p0[1]**2
def delta(i,j):return dl.get((i,j),0)
md=max(map(abs,dl.values()));assert md<min(xx,a0_p-xx,rho)
rw={i:sum(p0[j]*delta(i,j) for j in I) for i in I}
muD=2*sum(i*p0[i]*rw[i] for i in I)
psi=dict(zip(I,[Q(v,DEN) for v in (0,1612438,8862811,8541900,6681762,6043719,5994021,6011529,5867121,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
def shift(i,j):return ((2*rho-xx+rw[i])*psi[j]+(2*rho-xx+rw[j])*psi[i])/2
vb={};zb={};kt={};kr={};base_cost={i:0 for i in I}
for i,j in IJ:
 r0=(rw[i]+rw[j])/2;rt=C*r0-delta(i,j)+shift(i,j);rr0=D*r0+2*shift(i,j)
 for a,bq in enumerate((rt,-rt,rr0,-rr0)):
  h0=bq/2; tv=ts[a];tw=ts[a^1]
  assert u[a]+h0>0 and eps4[a]*(u[a]+h0)>=(h0*(tv-tw)/2)**2
 kt[i,j]=q2+(ts[0]+ts[1])*rt-rho*psi[j];kr[i,j]=q3+(ts[2]+ts[3])*rr0-2*rho*psi[j]
 vb[i,j]=-h;zb[i,j]=-ts[0]*ts[1]*rt
for lam0,pr in ((1,Q(1,3)),(-Q(1,2),Q(2,3))):
 l={(i,j):a0_p-xx+lam0*g2+delta(i,j) for i,j in IJ}
 q={(i,j):kt[i,j]+lam0*kr[i,j] for i,j in IJ}
 A0={(i,j):l[i,j]*p0[j]+rho*(i==j) for i,j in IJ};Z0={(i,j):q[j,i] for i,j in IJ}
 for i in I:
  pivot=A0[i,i]; assert pivot>0
  for M in l,Z0,A0:
   for j in I:M[i,j]/=pivot
  for n in I:
   if n!=i:
    b=A0[n,i]
    for M in l,Z0,A0:
     for j in I:M[n,j]-=b*M[i,j]
 for i,j in IJ:
  vb[i,j]+=pr*rho*l[i,j];zb[i,j]+=pr*rho*Z0[j,i];base_cost[i]+=pr*p0[j]*q[i,j]*Z0[j,i]
upper=3*c+xx+md
def lower(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def check_pole(cor):
  cost=base_cost.copy()
  L_op=[a0_p+g2*C-g2*D/2,g2-g2*C+g2*D/2,-a0_p+xx+(rho+a0_p-xx)*C+g2*D/2,-g2+g2*C+(rho+a0_p-xx+g2/2)*D]
  assert lift(0)==L_op
  assert 0<xx<a0_p and C+D<1
  assert min(u+ts+[A,H_c,C,D,s0,e,h,z,rho*B+e-z])>0
  f_star=max(sum(abs(Q(x,DEN)) for x in v) for v in F0.values())
  u0=rho+e
  J={};pmax=0
  for i,j in IJ:
    rt=ts[0]*ts[1]*(C*(rw[i]+rw[j])/2-delta(i,j)+shift(i,j))
    for k in range(min(i,j)+2):
      v=cor[i,j,k] if max(i,j)<10 else 0
      l0=s0*extra(i,j,k,1)-rt*v if max(i,j)<10 else -abs(rt)
      J[i,j,k]=l0; pmax=max(pmax,abs(l0))
  bnd=pmax/(u0-z)
  assert pm<min(C,D/2) and C+D+3*pm<1
  assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
  assert min(q1-2*rho*dp*psi[i]-abs(kr[i,j]) for i,j in IJ)>0
  for (i,j,k),l0 in J.items():
    v=cor[i,j,k] if max(i,j)<10 else 0
    assert u0*(q0-rho*dp*psi[i]+(kt[i,j] if v==1 else -abs(kt[i,j])))+rho*l0>rho*bnd*z
    if max(i,j)<10:
      w0=2 if k==0 else (2<<min(i,j)) if k==1 else 1<<k
      cost[i]-=p0[j]*l0**2/(w0*(u0+z))
  assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
  assert z>h/3 and z+h+f_star<rho+e and z+h+f_star<3*h
  def cap(i):return (q0+q1-3*rho*dp*psi[i])**2*(rho+e-z)/(3*rho*rho)-g2*(q0-q1/2)**2*(rho+e-z)/(rho*B+e-z)
  pi={n:kappa*w[min(n,L)-1]*base(n) for n in range(1,K+1)}
  tail_pi=1-sum(pi.values())
  assert e+vb[10,10]*tail_pi/3>0
  assert cap(10)-cost[10]-zb[10,10]**2*(tail_pi/3)/(e+vb[10,10]*tail_pi/3)>Q(1,10**6)
  pad=Q(1,10**15)
  loss={n:cost[min(n,10)] for n in pi}
  for k in range(K+1):
    Idx=range(K,max(k,1)-1,-1)
    def Rfn(n,m):
      lv=min(n,m)
      return cor[n,m,1]/2**(lv+1)+sum(cor[n,m,tv+2]/2**(tv+2) for tv in range(k,lv))-cor[n,m,k+1 if k else 0]/2**(k+1)
    M={(n,m):(e/pi[n] if n==m else 0)+vb[min(n,10),min(m,10)]*Rfn(n,m)-coef(n,m,k)/2**k for n in Idx for m in Idx}
    Z={(n,m):zb[min(n,10),min(m,10)]*Rfn(n,m)+s0*coef(n,m,k,1)/2**k for n in Idx for m in Idx}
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
  margin=min(cap(min(n,10))-lv for n,lv in loss.items())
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
      hh=min(n,m)
      p=[2*sum(a*b for a,b in zip(tally[n][j],tally[m][j])) for j in range(hh+1)]
      l=[Q(-p[0],2<<n+m),Q(p[hh],2<<n+m-hh)]
      l.extend(Q(p[j]-p[j+1],1<<n+m-j) for j in range(hh))
      for j,q in enumerate(l):
        corr[n,m,j]=corr.get((n,m,j),Q(0))+q/3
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
        a[k]+=wt*u0*(xx-delta(n,m)+sm*factor(n,m,j,corr))
  assert all(x>=0 for x in a)
  low=1-B-xx+sum(a)
  high=low+upper*(1-sum(p)**2)
  mean=sum(i*x for i,x in enumerate(a))
  mean+=upper*(2*mu-2*sum(p)*sum(i*x for i,x in enumerate(p)))
  assert 0<low<high and high-low<Q(1,10**13)
  return a,1/high,1/low,mean,lo,hi,corr

def excess(N,a,t,Tm,mean,T,ec,bk,P,rr):
 # Y,M conditioned on color (triple row weights); original lengths.
 def up(x):return -(-x//1)
 muM=Tm*((Q(1,3)-B-xx)*2*mu+muD+mean)
 assert (2*Tm*mu/3+muM)/(1-(1-2*t/3)/3)<4
 def rem(y):
  mom=mu if y else muM
  prob=1 if y else 1-2*t/3
  r=[]
  for n in range(1,36):
   J=range(1,n)
   def a0(j):return Q(1,3)-B-xx+delta(j,n-j)
   z=upper_p(n) if y else Tm*(a[n]+1/t-1/Tm+Q(1,U)+sum(a0(j)*upper_p(j)*upper_p(n-j) for j in range(1,n)))
   v=lower(n) if y else t*(a[n]+sum(a0(j)*lower(j)*lower(n-j) for j in range(1,n)))
   w=(3<<n)*(P[n] if y else rr[n]+sum(int(t*3*a0(j)*P[j]*P[n-j]/U) for j in J)) if n<=K else 0
   r.append((n,up(U*z)-w)); mom-=n*v; prob-=v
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
  return [-(-x//(3*U)) for x in r]
 F={(i,u):[5*U]*(N+1) for i in S for u in range(5)}
 for _ in range(10):
  C=[max(F[i,E][q] for i in S) for q in J]
  F={k:step(*k,False) for k in F}
 return sum(F[i,E][N]+Tm*step(i,E,True)[N] for i in S)/(3*U*(1+t))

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
     fb=p>>l if k>=l else 0
     for q,rv in qdf:
      sm=~(p^rv)&mk
      if sm:d=(sm&-sm).bit_length()-1; e0=lm1-d; bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
      else:bi[fb or (slk|(q&mlk))]+=ms
 return bk

# Score increments telescope at same-sign joins. Average the total
# coding floor over the starting colors before using the overlap bound.
Vv=(0,2,3)
Gg={}
assert 1122463**6>2*10**36 and 2*890899**6>10**36
a0=1
for s in (-1,1):
 xx0=[1]*3
 for n0 in range(1,101):
  def v0(i,j):
   d=s*(Vv[j]-Vv[i])
   return Q(1122463 if d>0 else 890899,10**6)**abs(d)
  xx0=[sum(xx0[i]*v0(i,j) for i in S if i!=j) for j in S]
  a0+=sum(xx0)*Q(1,4)**max(0,n0-18)/3
  s=-s
assert a0+1<9872000 and 8*3**18*Q(3,4)**82<1
for i in range(-70,60):
 x=1<<(465+4*i)
 a0=0
 for j in reversed(range(31)):
  if (a0+2**j)**24<=x:a0+=2**j
 assert a0**24<=x<(a0+1)**24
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
 a,t,tmax,mean,lo,hi,corr=single_weights(T)
 pole_margin=check_pole(corr)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=18
 assert N==19 and 2*(Q(1,3)+Q(1,81)+Q(1,1080))<Q(25,36)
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
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr)
 def ma(m):return [0]*(1<<m) if m<13 else (array('Q',[0])*(1<<m) if m<=16 else array('I',[0])*(1<<m))
 total=[[[ma(m) for m in range(N)] for _ in (0,1)] for _ in S]
 svs=[0]*3; shs=[0]*3; cover=0;dc=0;Yd=[0]*16;Md=0;Ds=[vals(i) for i in S]; F=[None]; thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N; fm=9 if n<16 else 5 if n==16 else 2 if n==17 else 1; kb=[]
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
     if sg==0:t0n[pi]+=2*(b+2*v)//3; f0n[pi]=2*(b+v)//3
     else:t1n[pi]+=2*(b+2*v)//3; f1n[pi]=2*(b+v)//3
   if mid:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k; tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi]; b=bk[p]+bn; c0=b+co; a0=s^tg; p0=p&1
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
      p,j=pb|pi,eci[pi]; c0=bk[p]+bn+co; a0=s^tg; p0=p&1; ts_a=t0x if s==0 else t1x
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
        sv+=x; di=(1-2*sg)*Ds[i][j];tc=Gg[di-12]
        if x<=tc:cover+=x;dc+=927*x;continue
        cover+=tc;dc+=4*x*(di-12);kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0; del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[];miss=0
 for i in S:
  sv,sh0=svs[i],shs[i]
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m]; total[i][sg][m]=None
    for j,b in enumerate(za,1<<m):
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x; di=(1-2*sg)*Ds[i][j];tc=Gg[di]
       if x<=tc:cover+=x;dc+=927*x;continue
       cover+=tc;dc+=4*x*(di);kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  miss+=d;H+=Q(sh0,U<<28)
 assert min(Yd)>=0 and Md>10**10 and tmax<2 and tmax-t<Q(1,10**12)
 sumY=sum(x*y for x,y in zip(Yd,P))
 drift=(3*(Md-10**10)+4*t*sumY)/(2*U*(1+tmax))
 dz=3*9872000*Gg[0]+100000000-cover-miss
 # The sum over colors matters. One normalizer can exceed one.
 assert dz<0
 H+=Q(dc+927*miss,24*U)-drift/2+6*tail+Q(36*dz,25*U)
 rate=(1+tmax)/3*(1+H/3)
 return gain,rate,pole_margin,dict(
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   drift_floor_trillionths=drift*10**12//1, normalizer_excess_upper_units=dz,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(".027828208") and xx==Q(".073577787")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.87795689133")
  entropy=Q("3.4830793713")
  circuit=Q(".351721186")
  gamma=Q(".898173824234")
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
