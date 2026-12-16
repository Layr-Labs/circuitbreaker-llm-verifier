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
NMAX=17                 # total of segment lengths after pair reductions
CUT=36                  # pruning only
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
def map36(s):return [int(x,36)for x in s.split()]
CODES=accumulate([*map36("1l x 2i g 1u 6 24 g 3 l 3 1r 3 3 o f 14 13 3z 9 10 3 3 8 4 3 w 17 16 1a e 3 r 3 3h g c d 13 2y s 3o 1o 16 3b p 3 9 9 1u 3l 10 3 1l 3y 2w 2c f 2a 3 5t 3 f 1 6w 3 v e 3 p 15 10 x b 1d 3 2k 5 1p 2d 16 3 7 y 2g 3 1f x 1j 1o 1m 5 9 1k 3 9 x 1j 2r 7j 1o i s h 3 g 3 l 3 u x 6 3 p 18 3 r 1v 3 1r 3 4r 7z 3 r o 7 75 10 9 1x k 1a 6 3 l c 3 26 c 3 p i 13 3 3 15 p k 2i g 18 3 j 6 q 1 2 9 6 3 j 3t b 7 3 3 3b 3v 3 3 u r 1u 6 3 46 3 3 2r 2i i 13 49 2p 13 2q 3 1c 1u x 13 4f 41 20 i 19 1u 16 8 31 i 20 43 x 9 3t 3 g a 17 9 3 x 1 2 9 w 7 2f i 13 3 3 1r 3 3 u 10 3 44 n f 34 20 43 3x c2 39 10 3 1r 7q 27 4r r 19 i 10 3 3 3 v w 3 r c 3 1 25 13 i 10 3 6 r 1m 1o q 3 9 o 6 3 46 3 3 a f 14 y 17 1b")])
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (20622210,71393881,88516924,575989532,20345899)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (998841223,983203700,1009500795,966573016)]
fs =iter([*map36("-c43rf 7uwfu -6229j 4bjdb -311im 930ph 3myoo -ro 3k9no 30zza 930ph 54b38 620q7 61zyj 8rnbe fgwy 30zza 4m1tz 620q7 aw39e 46ksg 7kj3o alj2y 8jkou a7z8 5f8jr bh99y 9miuz 3nrub 1hm4 4jicr 6xwg7 620q7 aoer9 2v15t 6qsq7 bab2y 6t1v1 asyr 49pzd abqpk 8rhi8 4fihy 9xga 3b8md 90v9f 7qf6l 5qbr5 3e8sb 6pac 620q7 4ri61 72z2g 9bkwv 3fny0 4nvmi apwcp 6c35d chif 32ksi 8nhuo 8e0tb 4i40l augj 2t5ma 7b51y 79i8h 5vgdy 2cgc0 3lwq ru8d 1gi3j -yw7i -1xnwg -ccxn -5qv6 4iae 6mgm9 56wve 6b5g9 7yo2f 2tw7g 445o0 9jd5x 5cdmw cw1z 2x9fo 7arr0 6nnqo 340k7 awtg 265kk 4w4jc 3uxnp 2hd8e v08x -11xs 6fi6 kem6 -1a259 -1wqzr -i751 -31av 32de -fm8u -7bbq -iknb -lmpm -8p8p -1w6f -v0o 7l")])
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

sk=iter((map36("11vo1 -8k8j 2dxmk -r0qk 1bztq -ozms -bjib 2qlp4 -46a 1pzdz 41qe -dju6 fv7h lvjl -62gf -15cz 2ucmp m4x2 1qgm9 mp4d -5kx3 l7ez 19j15 1r34 -13sj 7rbo lcn1 6k91 -sls 3vo 2r112 1e02t 1vmjj 1mehy wyu wjf4 1ucnd cd7r -dko cynr 1b5at f9bf -1gbx 2h5 9527 qnus -79x -2bvg -78j 2of 2udbl 1l6im 20ckc 1uc80 -vf2 w8m3 2atq6 6hz8 -s6i gej6 1epxo 3ydz -31m9 -hwv di2z m2vg 8w9 -ysv -60l 1ix 55tq 5qs0 12cd 4ed -3bj -159 -1j")));skew={}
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
D0=iter((map36("-39za4 arylu bwxdd rgwpg tt3zk js2re wn2fc 126kl1 15knfn ol4iv z4hv8 14q26o 16hkq1 1645qs ojqr7 142cgo 16gdm6 16hkq1 16hkq1 j3bec vcm8w 14kex5 16hkq1 16hkq1 121ao0 eviwj 3i1ut")));dl={}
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
cc=iter((map36("-8wftf -cwf1t -cozx8 -21dpf -uk1n 2xp9k a4g4j 3v1zf 3py8f -1dpe0 79zpt 1va9z 1kckw 0 -d2z f5htl csdiu hbqaw -2qs42 5rn72 -acwdj -3955k 51glm -4anes wwqc -108n2 5d6t2 -2xd64 0 4rva")));shift={}
for d in S:
 for i in range(1,6):
  for j in range(1,i+1):
   v=Q(next(cc),DEN) if d<2 else -shift[0,i,j]-shift[1,i,j]
   shift[d,i,j]=shift[d,j,i]=v
eta={};ee=iter((map36("ax0nb 2yhc4 1th49 3swae -6mjy1 -9qrgx 9tj8d 4bq4k -7esq -2amof 8h5sz 3pqus -50cl 0 -ds29 -b6lld -5en7r -edvtc -1b3c -990tj 735iu 5zmie -15m8p 6hkmm -k3 4c7sy -162cb 4lqu6 0 -8n3z 8perw 42wkw 8jvjj 4kov9 478mm -599mi 38hg2 434j8 -2w5yl -g4mq 3l86f -31v48 -eara 0 -htrl")))
R5=range(1,6)
for d in S:
 for i in R5:
  for j in range(1,i+1):eta[d,i,j]=eta[d,j,i]=Q(next(ee),DEN)
leg={(d,i,j):Q(v,DEN)for (d,i,j),v in zip(product(S,R5,R5),(map36("60vow -70m5 25rpo -90moq -75chq -8cn8 10lh2 4yao7 -3uov6 -3p5ts ljcpc 9ebhd 9qrgx l1wm 75yh bqpvr 49c23 7esq 15yte 0 7kxco 3z90q 50cl 0 8nuu 1cpoi -5fbqz -5d867 74szq 3vfkz 4s62u upjw -9wpf 1rwz6 1bwyj 1gotq -9wpf -3g4ms -6gwji -4lqu6 cu7m3 3wk26 8a7od -k3 0 9mn2s 1hebt 4ovph 0 5mx1 -7s8c8 -af07 8wl8 -2ml82 3b4we -8zqap -7o23h 2dvhe 67ui6 14zhk -lgp97 -hbivl -599mi -3b3bw -ehy4 -npq9i -editk -3bdlc -g4mq 0 -mgwhw -903k7 -eara 0 -htrl")))}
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

def solve(X,*Y,G=G):
 import math,operator
 D=1<<115
 h=math.lcm(*(x.denominator for x in X.values()))
 A=[[int(X[i,j]*h)for j in G]for i in G]
 a=[[M[i,j]*D//1 for M in (X,*Y)for j in G]for i in G]
 for n,u in enumerate(a):
  v=a[n]=[x*D//u[n]for x in u]
  for j,w in enumerate(a):
   if j!=n:a[j]=[x-(y*w[n]>>115)for x,y in zip(w,v)]
 for k,M in enumerate(Y,1):
  b=list(zip(*(w[k*len(G):]for w in a)))
  assert all(abs(sum(map(operator.mul,r,c))-M[i,j]*h*D)*10**26<h*D for i,r in zip(G,A)for j,c in zip(G,b))
  yield {(i,j):Q(x,D)for j,c in zip(G,b)for i,x in zip(G,c)}
L0,Z0=solve(a1,l,{(x,y):q[y,x] for x,y in GG})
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
  H={}
  for k in range(K,-1,-1):
   I=range(K,max(k,1)-1,-1)
   def entry(n,m,b):
    d=n,m,b
    def f(j):return cf(zb if b else vb,n,m,j)/(2<<k)
    y=f(1)if k==min(n,m)else H[d]
    x=f(k+1 if k else 0)
    H[d]=y+x
    z=s0*coef(n,m,k,1)if b else -coef(n,m,k)
    return (y-x+z/2**k+((e/pi[n]-pad)if n==m and not b else 0))*10**17//1
   M,Z=({(n,m):entry(n,m,b)for n in I for m in I}for b in(0,1))
   p=1;r=dict.fromkeys(I,0)
   def div(x):
    assert x%p==0
    return x//p
   for i in I:
    q=M[i,i]
    assert q>0
    for n in I:
     r[n]=div(r[n]*q+Z[n,i]**2)
     for m in range(max(k,1),i):
      if n<i:M[n,m]=div(q*M[n,m]-M[n,i]*M[i,m])
      Z[n,m]=div(q*Z[n,m]-Z[n,i]*M[i,m])
    p=q
   for n in I:loss[n]+=2**k*(Q(r[n],p*10**17)+pad)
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
  J=range(1,36)
  p=[0]+[lower(i) for i in J]
  a=[0]*71
  for m in J:
   for n in range(1,m+1):
    vals=[(n+m,2),(m-n,2<<n)]+[(n+m-2*j-1,4<<j) for j in range(n)]
    assert sum((2<<n)//d for k,d in vals)==2<<n
    sm=scale(n)*scale(m);wt=p[n]*p[m]*(1+(n!=m));u=xi(n,m)
    if m>K:wt*=u+sm*z/R2
    else:assert sum(corr[n,m,j]/d for j,(k,d) in enumerate(vals))==0
    for j,(k,d) in enumerate(vals):
     if k:a[k]+=(wt if m>K else wt*(u+sm*factor(n,m,j,corr)))/d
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
 states=[E]
 for i in (1,2):
  states += [p for p in product(range(4),repeat=i) if i==1 or p[0]^p[1]>=2]
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    key=n,2*b+(p>>(n-1)),p>>max(0,n-2)&1,p&3,ec[n][i][p]
    v,w=D.get(key,(0,0));D[key]=v+3*P[n],w+3*(rr[n]+bk[i][(1<<n)|p])
 def setup(i,u,y):
  D={}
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
  h,R=ry if y else rm;r=[0]*38;V=[]
  for n,w in R:
   d=n+len(u);r[d]+=3*w;V.append((None,d,w))
  for (d,j,p),(v,w) in D.items():
   if y:w=v
   m=0 if y else -(-Tm.numerator*2*v//Tm.denominator)
   r[d]+=w;r[d+len(p)]+=2*w+m
   V.append(((j,p),d,w))
  b=[U*(h+sum(r[d]*(d-q) for d in range(q+1,38))) for q in J]
  if not y:
   h,R=ry
   for q in J:b[q]+=up(2*Tm*U*(h+sum(3*w*max(0,n+len(u)-q) for n,w in R))/3)
  return b,V
 def step(r,V):
  for x,d,w in V:r=[a+w*b for a,b in zip(r,F[x][max(0,N-d):])]
  return [-(-10041*x//(30000*U)) for x in r]
 F={(i,u):[6*U]*(N+1) for i in S for u in states}
 Q0={k:setup(*k,0) for k in F}
 for g in range(15):
  if g<14:C=list(map(max,zip(*(F[i,E] for i in S))))
  F[None]=C
  F={k:[v[0]]*N+v for k,v in F.items()}
  if g<14:F={k:step(*v) for k,v in Q0.items()}
 return [Q(10007,10000*U)*(F[i,E][-1]+Tm*step(*setup(i,E,1))[N])/(1+t) for i in S]

def build_blocks(T,rev,ec,P,t,masks):
 bk=[[0]*(2<<K) for _ in S]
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
 x=1<<(191+i)
 a0=0
 for j in reversed(range(39)):
  if (a0+2**j)**8<=x:a0+=2**j
 assert a0**8<=x<(a0+1)**8
 Gg[i]=a0
def vals(i):
 D=array('b',[0,0]);E=bytearray((0,i))
 for n in range(1,NMAX+1):
  r=(-1)**(n-1)
  for p in range(1<<(n-1),1<<n):
   u=E[p];v=(u+1)%3;w=(u+2)%3;b=D[p]-r*Vv[u]
   D.extend((b+r*Vv[v],b+r*Vv[w]));E.extend((v,w))
 return D
def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 pole_margin=check_pole(corr,sd)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=15
 assert N==17 and 2*(Q(1,3)+Q(1,81)+Q(1,1080))<Q(25,36)
 bw=[];mass=[];scale0=[];low=[]
 for i in S:
  c0=sum(v*(-Q(1,2))**n*(shift[i,n,n]+eta[i,n,n]-ea[n]+2*(leg[(i+1)%3,n,n]-leg[(i-1)%3,n,n])) for n,v in diagwt.items())
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  low.append(a0*(1-a0)+2*t/9)
  assert Q(33281,100000)<a0<=b0<Q(33412,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(10007,10000)*low[-1]
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr)
 def ma(m):return [0]*(1<<m) if m<13 else (array('Q',[0])*(1<<m) )
 total=[[[ma(m) for m in range(N+1)] for _ in (0,1)] for _ in S]
 cover=0;dc=[0]*3;Yd=[0]*16;Md=0;Ds=[vals(i) for i in S]; F=[None]; thr=1<<(sh+2-CUT)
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
   t0x,t1x=t0,t1
   f0=[ma(m) for m in range(n+1)]
   f1=[ma(m) for m in range(n+1)]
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
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[];miss=0
 for i in S:
  sc=scale0[i];sv=sh0=0
  for sg in (0,1):
   for m in range(N+1):
    za=total[i][sg][m]; total[i][sg][m]=None
    for j,b in enumerate(za,1<<m):
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x; di=(1-2*sg)*Ds[i][j];tc=Gg[di-16*max(m-15,0)]
       if x<=tc:cover+=x;dc[i]+=273*x;continue
       cover+=tc;dc[i]+=x*(di-16*max(m-15,0));kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  miss+=d;z0=1+Q(sh0,U<<28)+Q(dc[i]+273*d,8*U)+2*tail[i]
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
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.87765242772")
  entropy=Q("3.48170461525")
  circuit=Q("0.351776823")
  gamma=Q("0.897889813528")
  eps=Q(1,10**10)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
