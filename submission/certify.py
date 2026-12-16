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
CUT=38                  # pruning parameter, affects only retained lower mass
BITS=58
U=1<<BITS
r=Q("0.35155")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
codes={
 57,90,180,196,262,268,344,360,363,384,387,450,453,456,480,
 495,535,574,717,726,762,765,768,776,780,783,815,858,900,946,
 960,963,990,993,1118,1134,1146,1159,1198,1304,1332,1464,1524,1566,1685,
 1710,1713,1722,1731,1797,1926,1962,1965,2022,2164,2268,2352,2367,2449,2452,
 2661,2664,2679,2680,2928,2931,2962,2976,2979,3004,3045,3081,3114,3125,3174,
 3177,3269,3274,3335,3420,3462,3465,3472,3506,3594,3597,3648,3681,3736,3796,
 3854,3859,3868,3924,3927,3936,3969,4024,4123,4394,4454,4472,4500,4517,4520,
 4536,4539,4560,4563,4593,4626,4632,4635,4660,4704,4707,4734,4801,4804,4867,
 4870,5041,5328,5331,5358,5382,5389,5646,5682,5691,5760,5780,5826,5832,5835,
 5856,5868,5871,5949,5961,5964,5989,6007,6046,6049,6052,6093,6118,6138,6228,
 6244,6288,6291,6310,6316,6342,6343,6345,6354,6360,6363,6382,6519,6530,6537,
 6540,6543,6662,6801,6804,6807,6837,6864,6930,6936,6939,7089,7092,7095,7194,
 7284,7302,7341,7494,7591,7630,7728,7731,7779,7845,7878,7917,8076,8221,8293,
 8311,8356,8422,8464,8472,8581,8599,8671,8818,8851,8860,8997,9000,9016,9026,
 9069,9078,9081,9114,9115,9117,9126,9158,9165,9252,9270,9309,9312,9315,9378,
 9381,9384,9414,9450,9453,9601,9624,9639,9751,9823,9970,10111,10545,10662,10698,
 10701,10764,11042,11121,11292,11319,11364,11382,11418,11421,11424,11427,11458,11490,11493,
 11520,11532,11535,11536,11613,11652,11670,11706,11709,11715,11742,11800,11860,11886,11889,
 11898,11922,11928,11931,12081,12084,12087,12097,12112,12152,12186,12229,12276,
}

DEN=10**7
B,xx,C,D,z=[Q(i,DEN) for i in (276624, 906808, 419551, 6215084, 270146)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (10000037, 9885496, 10114598, 9628398)]
F0={(1, 1): [-18557, -23732],
    (1, 2): [-9768, -21244],
    (2, 2): [-4922, -8717, -9541],
    (1, 3): [-8426, -20662],
    (2, 3): [948, -7567, -11105],
    (3, 3): [8243, -3132, -4087, 36452],
    (1, 4): [-7828, -14988],
    (2, 4): [5188, -4407, -9968],
    (3, 4): [10374, 10803, 6196, 36925],
    (4, 4): [17488, 49476, 56175, 37481, 1767],
    (1, 5): [-4664, -12088],
    (2, 5): [635, -3533, -609],
    (3, 5): [20099, 30716, 43723, 50410],
    (4, 5): [31614, 61064, 59375, 10319, 512],
    (5, 5): [37530, 39319, 37992, 23224, 8634, 2403]}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
def lift(k):
  i,j,l,m=[tv**k*v for tv,v in zip(ts,u)]
  return [i+j,l+m,i-j,l-m]
X,W=lift(2),lift(1)
s0=2*(W[0]+W[1])/rho-1
e=(X[0]+X[1])/s0-rho
h=X[2]/s0
c=h/rho**2
A=(X[0]-s0*z)/(rho+e-z)
H_c=X[1]/(rho+e-z)
q0,q1,q2,q3=[2*v-rho*w for v,w in zip(W,(A+C,H_c+D,C,D))]

def coef(n,m,k):
  v=F0.get((min(n,m),max(n,m)),())
  return Q(v[k],DEN) if k<len(v) else Q(0)
def extra(n,m,j):
  if j==0:return -coef(n,m,0)
  if j==1:return sum(coef(n,m,k) for k in range(min(n,m)+1))
  return sum(coef(n,m,k) for k in range(j-1))-coef(n,m,j-1)
def factor(n,m,j,corr):
  return (z+h*corr.get((n,m,j),0)+extra(n,m,j))/rho**2

scales=list(map(Q,(".99183",".98332",".97914",".97654",".97520",".97421",".97356",".97333",".97286",".97275")))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q("0.9881814751093")
w=law(nu)
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
def lower(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
  return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def check_pole(cor):
  def dot(l,m):return sum(d0*f0 for d0,f0 in zip(l,m,strict=True))
  L_op=[a0_p+g2*C-g2*D/2,g2-g2*C+g2*D/2,-a0_p+xx+(rho+a0_p-xx)*C+g2*D/2,-g2+g2*C+(rho+a0_p-xx+g2/2)*D]
  assert lift(0)==L_op
  assert 0<xx<a0_p and C+D<1
  assert min(u+ts+[A,H_c,C,D,s0,e,h,z,rho*B+e-z])>0
  f_star=max(sum(abs(Q(x,DEN)) for x in v) for v in F0.values())
  bnd=s0*f_star/(rho+e-h-f_star)
  assert rho+e>h+f_star and A>bnd and abs(A-H_c/2)+bnd<s0
  assert q0>abs(q2)+rho*bnd and q1>abs(q3)
  assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
  assert z>h/3 and z+h+f_star<rho+e and z+h+f_star<2*h
  for k in range(17):
    xi,xg,xh,xt,xf,xuc,wi,wg,wh,wt,wr,wuc,yi,yg,yh,yt,yr=[Q(j==k) for j in range(17)]
    for lv in (0,1):
      x,y,wv=[xg,xh,xt,Q(0)],[yg,yh,yt,yr],[wg,wh,wt,wr]
      px=[a0_p*yg+g2*yh,g2*yg/2+(a0_p+g2/2)*yh,-(a0_p-xx)*yt-g2*yr,-g2*yt/2-(a0_p-xx+g2/2)*yr]
      dl=(X[0]+X[1])*xi+rho*yi-2*(W[0]+W[1])*wi-dot(X,x)-dot(L_op,y)+2*dot(W,wv)
      cc=[C,D,C,D]
      ua=(rho+e+lv-z)*(A*xg+H_c*xh)-s0*xf+lv*xuc-rho*(A*wg+H_c*wh+wuc)
      vc=(rho+lv)*dot(cc,y)-rho*dot(cc,wv)-dot(cc,px)
      ex=(rho+e+lv)*xi-z*xg-h*xt-xf-rho*wi
      ey=(rho+lv)*yi-dot(y,[a0_p,g2,-(a0_p-xx),-g2])-rho*wi
      wq=q0*wg+q1*wh+q2*wt+q3*wr-rho*wuc
      assert dl+ua+vc-s0*ex-ey-wq==lv*(A*xg+H_c*xh+xuc+dot(cc,y)-s0*xi-yi)
  dv=1/(6*rho-3*xx)+g2/(1-2*B-xx)
  jv=1/(3*rho-3*xx/2)-g2/(1-2*B-xx)
  hc=rho-rho*rho*dv
  mm=dv*q2+jv*q3/2
  nn=dv*(q2*q2+q3*q3/2)+jv*(q2*q3+q3*q3/4)
  cap=(q0+q1)**2*(rho+e-z)/(3*rho*rho)-g2*(q0-q1/2)**2*(rho+e-z)/(rho*B+e-z)-nn
  assert hc>h
  pi={n:kappa*w[min(n,L)-1]*base(n) for n in range(1,K+1)}
  tail_pi=1-sum(pi.values())
  assert cap-(rho*mm)**2*(tail_pi/3)/(e+(hc-h)*(tail_pi/3))>Q(1,10**6)
  pi={n:Q(int(p*10**12)+1,10**12) for n,p in pi.items()}
  loss={n:Q(0) for n in pi}
  for k in range(K+1):
    Idx=list(range(max(k,1),K+1))
    def Rfn(n,m):
      lv=min(n,m)
      return cor[n,m,1]/2**(lv+1)+sum(cor[n,m,tv+2]/2**(tv+2) for tv in range(k,lv))-cor[n,m,k+1 if k else 0]/2**(k+1)
    M={(n,m):(e/pi[n] if n==m else 0)+(hc-h)*Rfn(n,m)-coef(n,m,k)/2**k for n in Idx for m in Idx}
    Z={(n,m):rho*mm*Rfn(n,m)+s0*coef(n,m,k)/2**k for n in Idx for m in Idx}
    for tv in Idx:
      pivot=M[tv,tv]
      assert pivot>0
      for n in Idx:
        loss[n]+=2**k*Z[n,tv]**2/pivot
      for m in Idx:
        if m<=tv:continue
        u0=M[tv,m]/pivot
        for n in Idx:
          if n>tv:M[n,m]-=M[n,tv]*u0
          Z[n,m]-=Z[n,tv]*u0
  margin=min(cap-lv for lv in loss.values())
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

def fromcode(a):
 p,i=divmod(a,3)
 return path_of(i,p,p.bit_length()-1)
FLIP=set(map(fromcode,codes))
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
    hh=min(n,m)
    vals=[(n+m,Q(1,2)),(abs(n-m),Q(1,2<<hh))]
    vals.extend((n+m-2*j-1,Q(1,4<<j)) for j in range(hh))
    assert sum(u0 for k,u0 in vals)==1
    assert sum(u0*corr.get((n,m,j),0) for j,(k,u0) in enumerate(vals))==0
    for j,(k,u0) in enumerate(vals):
      if k:
        a[k]+=p[n]*p[m]*u0*(xx+scale(n)*scale(m)*factor(n,m,j,corr))
  assert all(x>=0 for x in a)
  low=1-B-xx+sum(a)
  high=low+(2*c+xx)*(1-sum(p)**2)
  mean=sum(i*x for i,x in enumerate(a))
  mean+=(2*c+xx)*(2*mu-2*sum(p)*sum(i*x for i,x in enumerate(p)))
  assert 0<low<high and high-low<Q(1,10**13)
  return a,1/high,1/low,mean,lo,hi,corr

def excess(N,a,t,T_hi,mean,blocks,T,P,rr):
  l=Q(1,3)-B-xx
  ym=[0]+[3*(1<<n)*P[n] for n in range(1,K+1)]
  mm=[0]+[3*(1<<n)*(rr[n]+sum(int(3*l*t*P[j]*P[n-j]/U) for j in range(1,n))) for n in range(1,K+1)]
  m0=1-2*t/3
  m1=T_hi*(2*mu*l+mean)
  assert m1+2*T_hi*mu/3<4*(1-m0/3)
  def lost(u,v,p,r0):
    return [int(U*(v+Q(4,3)*u-sum(min(q,n)*r0[n] for n in range(K+1,36)))-sum((n+Q(4,3))*x for n,x in enumerate(p)))+1 for q in range(N+1)]
  pu=[0]+[lower(n) for n in range(1,36)]
  e=lost(1,mu,ym,pu)
  g0=lost(m0,m1,mm,[t*(a[n]+l*sum(pu[j]*pu[n-j] for j in range(1,n))) for n in range(36)])
  table=[]
  for i in S:
    w={}
    for n in range(1,K+1):
      for j,s in enumerate(T[n][i]):
        k=(n,s,3*((i+n+j.bit_count())%3)+(s^(1-(n&1))))
        m,y=w.get(k,(0,0))
        w[k]=m+blocks[i][(1<<n)+j]+rr[n],y+P[n]
    for v in range(3):table.append([(n-(s==v),k,m,y) for (n,s,k),(m,y) in w.items()])
  th=int(T_hi*U)
  f=[[4*U]*9]*(N+1)
  for _ in range(12):
    new=[]; h0=[]
    for q in range(N+1):
      row=[]
      for w in table:
        m,y,b=g0[q]*U,e[q]*U,e[q]
        for n,k,x,z0 in w:
          c0=max(n-q,0)*3
          v=c0*U+f[max(q-n,0)][k]
          m+=x*v; y+=z0*v; b+=c0*z0
        row.append((3*m+2*th*b)//(3*U)+1)
        if q==N:h0.append(y//U+1)
      new.append(row)
    f=new
  return sum(f[N][j]+T_hi*h0[j] for j in (2,5,8))/(3*U*(1+t))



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
   l=n-k; ms=int(t*(1-3*(B+xx))*P[k]*P[l]/U)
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
 a,t,tmax,mean,lo,hi,corr=single_weights(T)
 pole_margin=check_pole(corr)
 t=Q((t*U)//1,U); tmax=Q(-((-tmax*U)//1),U); a=[Q((x*U)//1,U) for x in a]; mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t; charge=18
 assert N==19 and charge==18 and 1443*2*(Q(1,3)+Q(1,81)+Q(1,1215))>1000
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
 tail=excess(charge,a,t,tmax,mean,blocks,T,P,rr)
 def ma(m):return [0]*(1<<m) if m<14 else (array('Q',[0])*(1<<m) if m==14 else array('I',[0])*(1<<m))
 total=[[[ma(m) for m in range(N)] for _ in (0,1)] for _ in S]
 cl=[0]*3; svs=[0,0,0]; shs=[0,0,0]; F=[None]; thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N; fm=(5 if n<N-1 else 3) if mid else 3; kb=[]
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
       fq0,fy0,fr0=[],[],[]; qa,ya,ra=fq0.append,fy0.append,fr0.append
       for q,y,rv in zip(q0,y0,r0):
        if y>=fl:qa(q); ya(y); ra(rv)
       fq1,fy1,fr1=[],[],[]; qa,ya,ra=fq1.append,fy1.append,fr1.append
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
      ts_a=t0x if s==0 else t1x; fs=f0 if s==0 else f1
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       mo=k+m
       if mo<=N:
        bs=pi<<m; dt=ts_a[mo]; df=fs[mo]
        for q,y in zip(b0[0],b0[1]):idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
        for q,y in zip(b1[0],b1[1]):idx=bs|q; dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; fs[k][pi]+=b*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs[1]:
        bs0=(pi^1)<<mm1; dt=ts_a[mo0]; df=fs[mo0]
        for q,y in zip(bs[0],bs[1]):idx=bs0|(q&m1); dt[idx]+=c0*y>>sh; df[idx]+=b*y>>sh
       if bd[1]:
        qd,yd,rd=bd
        if k>m:
         fm0,fi=k-m,pi>>m; dtf,dff=ts_a[fm0],fs[fm0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts_a[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:dtf[fi]+=c0*y>>sh; dff[fi]+=b*y>>sh
        elif k==m:
         dt0,df0=t0x[0],f0[0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts_a[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:dt0[0]+=c0*y>>sh; df0[0]+=b*y>>sh
        else:
         fm0,fmk,sfb=m-k,masks[m-k],a0^ko
         dtf=(t0x if sfb==0 else t1x)[fm0]; dff=(f0 if sfb==0 else f1)[fm0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:
           d=(sm&-sm).bit_length()-1; e0=mm1-d; mo=k+m-2*d-1
           idx=(((pi>>d)^1)<<e0)|(q&masks[e0]); ts_a[mo][idx]+=c0*y>>sh; fs[mo][idx]+=b*y>>sh
          else:idx=q&fmk; dtf[idx]+=c0*y>>sh; dff[idx]+=b*y>>sh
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
        for q,y in zip(b0[0],b0[1]):dt[bs|q]+=c0*y>>sh
        for q,y in zip(b1[0],b1[1]):dt[bs|q]+=c0*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh; continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0); mo0=k+m-1
       if mo0<=N and bs[1]:
        bs0=(pi^1)<<mm1; dt=ts_a[mo0]
        for q,y in zip(bs[0],bs[1]):dt[bs0|(q&m1)]+=c0*y>>sh
       if bd[1]:
        qd,yd,rd=bd
        if k>m:
         dtf,fi=ts_a[k-m],pi>>m
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts_a[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
          else:dtf[fi]+=c0*y>>sh
        elif k==m:
         dt0=t0x[0]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts_a[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
          else:dt0[0]+=c0*y>>sh
        else:
         fmk,dtf=masks[m-k],(t0x if (a0^ko)==0 else t1x)[m-k]
         for q,y,rv in zip(qd,yd,rd):
          sm=~(p^rv)&mk
          if sm:d=(sm&-sm).bit_length()-1; e0=mm1-d; ts_a[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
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
    sv,sh0=svs[i],shs[i]; cover=0; tc=U>>38
    for za in (tn0,tn1):
     for b in za:
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x
        if x<=tc:cover+=x; sh0+=x*(36<<28); continue
        cover+=tc; sh0-=x<<29
        kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    cl[i]=cover; svs[i],shs[i]=sv,sh0; del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0); missing=[]
 for i in S:
  sv,sh0=svs[i],shs[i]; cover=cl[i]; tc=U>>36
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m]; total[i][sg][m]=None
    for b in za:
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x
       if x<=tc:cover+=x; sh0+=x*(36<<28); continue
       cover+=tc; kb0=x.bit_length()-1; am0=(x<<35)>>kb0; u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv; assert 0<d<U
  missing.append(-(-d*10**12//U))
  H+=Q(sh0,U<<28)+Q(d*36,U)+2*tail+Q(1443,1000*U)*max(0,(3*(1<<19)-3)*tc-cover-d)
 rate=(1+tmax)/3*(1+H/3)
 return gain,rate,pole_margin,dict(
   max_abs_corr_min=str(lo), max_abs_corr_max=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(276624,10000000) and xx==Q(906808,10000000)
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.87643766")
  entropy=Q("3.48409029")
  circuit=Q("0.35160125")
  gamma=Q("0.898786617")
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  assert circuit==Q(281281,800000) and gamma==Q(898786617,1000000000)
  result.update(
    all_passed=True, certified_c="281281/800000", certified_gamma="898786617/1000000000",
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite pole, Haar-basis Schur complement, trace and length parameters, "
          "orientation correlations, run subprobabilities, entropy and strict "
          "arithmetic comparisons. Universal geometric and circuit arguments are "
          "in the proof files.")
  print(json.dumps(result, sort_keys=True))
