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
CUT=37                  # pruning only
BITS=58
U=1<<BITS
r=Q(".351618")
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
B,xx,C,D,z=[Q(i,DEN) for i in (12678972,68832601,112204804,560028911,12677591)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1001651070,987409807,1013903734,969741118)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
fs=data(b'c-lRTPe_vi7>6IfkZ))VHNtrqfi5EFXcn!=643%rQA6|+v=|$fVj6^tEbX7AUZf^^S~WZ*Wf4vY!B{#Gj94rYcNj5)GVqX0tk8XLec!>;%lkaP-!D70niL6Tw5|cOaZ?u#O6b!v+Tj_gcAVCkgtUtW+rMZLiQkY@+tWD(>!aj73g`|`yV>CXv$z~9IFG9mclk+NnL*tf(SMw351HokG?{JWy){YPzsB{1UGEvrb*`KG*0U6UIYHEO2emJW=UGtSW~s3h_xB#uvM{Yv@3{XyKy)EV=gSmL&KQb1YV7#49oVej4DYZ9cKTPN4XEoe+K1BwCu1azc=7e_!}PF|MkUI~r7ae$6TDE5QTHYcm0sD(byMRoQ}Xn=tj+BaZR4(J;{zy1A5*ybnlm?tIO#5D@<1-N^@CiF9OB7W8^Mww`5mvg)mFuH?`P(Jtl};BgK44-Uw#YW?IOZfg=?t@74}`^6n3$@Xp{1OP2^)*(#>P?d(kJFjG$CBNM@{9vVA{g<H4-_vW&~$dlu0?^otA+LGA5-1^3Ex')
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
eps4=[Q(j,DEN) for j in (543,1162,390,965)]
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

sk=data(b'c-jreODKZ@00;0t_P`!#2W++(Q%piTIEWpT9kz?dYKxNtu^rr8I8hEBhaDW0^CFLfDAZcA_Nlc+l!>Bg5#`y;KDNL8Za<iI_L;RgF<^=EbMFRi!WGk@dHx8e@Xj@$B;|))s)Y3Nni=gPs-}%l`3=lP^`tw9$({r%WLY>?OQ6|2qWE$Ky>%D5*>gym+Q|_EWZ_YifAm78F)+WIAg}M?OGaR>48k$2Mf1%T5GsRdxf@pD1j^Vp8F`1|JAk^me&`-rAomC;^0_FE`B81RLXm2um{Bu5;UzC@49632S`K))z5%yc1@(fPx0RjfSc$_JOQN`Sm2aLW*w&U%BlbZu7y^!K`CKoc#r#!xf;s0D^Wy<Pe#gJA3`!s4z>EtR`UR8`0Iw|g2RG`81O');skew={}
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

scales=list(map(Q,".9990539 .9951064 .9929858 .9916527 .9907501 .9900575 .989491 .9886575 .9883508 .9880151".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99732654445")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
D0=iter((15247184,54838271,66733347,68831601,68232062,26418991,6804232));dl={}
for i in (7,):
 for j in range(1,i+1):dl[i,j]=dl[j,i]=Q(next(D0),DEN)
dl[1,1]=-sum(dl[i,j]*p0[i]*p0[j] for i,j in dl)/p0[1]**2
def delta(i,j):return dl.get((i,j),0)
md=max(map(abs,dl.values()));assert md<min(xx,a0_p-xx,rho)
rw={i:sum(p0[j]*delta(i,j) for j in I) for i in I}
muD=2*sum(i*p0[i]*rw[i] for i in I)
psi=dict(zip(I,[Q(v,DEN) for v in (0,769067,1822993,1446074,1455118,1225490,6176121,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,2,2,2,2,0,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,7)for p in tags(n)]
cc=data(b'c-o~^dsvOx8ef;Mn^G>jeRhSSPINgk8KrdeRCE!QL_!VCpeTgH*@z6PDP7b~jED-QPR1pq(WIu!=t4#{ij7bSCn{sGzqQV>dgeQ`M`zA?X8!n|@B6Lwd*AhY-}S!lN6tU9R3vbh75-b3iQl(96g^l=vzC|h^Z8E|sjYYU7qkAX$lKq@XWP{itx<EJPVtvegtsUzG*t2XHf8Xsuh&A6&1GoYnXb6F@)5`k^y2hAB7XVc>Wvayak&f@d-;&$xH{gg_AM<rXHHF@%;tvswR6LJ!r${~dt3_1^w~lE8t37|u@QLTf-N-W{8Ca?`ZeDmGJMYgBD23!r1FM{Y&$sBvINww_X+=M`bn~R)p))-pz1w`=)7(wL7wto>-hO0<wnL#S9w`2Hc|NqR_Pc6?Z_fNx9&6Ws<a-u+SdP)k2G9|D&gkV(Ijz78|W=QiLTDsj$%$%!Lza;VA148%nAw_CrYE5%)@oySl|nW%SU*@JG(b<Vml*hxiSgF$2`TfMNcVD@x?$1w+_w3J<>Gxy;HII*KxoaYfDaDzFOd4U0lSzHBcAB{YJBB%DfAFb5t(avv46;b^12$yB3T4Ka(+gJ1eo$c?Qx&O8Az^6TU;$4D8(%jt&*7p|BbUP%Ga8;5ifGzUCeCA<cP7b?rRB%SfgV8}2K^wE7{=K?C^COFx{@KA=l|^!`EbMEh|22Q_nF?1}I8@5IgfN8*b^mf_m|3by|JM3KN7dFebS@?8f#GOGXET`N6*id)a_0>;z<=@|ziwfF~o>!Odsyzk?tR)QaN4(uP?bA{8Nc%B;>8O-d&7I~Z`q;xQ!Xi2aMys8#WIF)ayx#wf#_&gEHdl!)-wc5a9i9Xp{`6;X0KL0LQd2Afqd)!1R&gaKsILV>cg1=)H2v(1&fjf^&aGQ)9SXWcyw6&i7Uoj4*(RWP;a+K^v7DX~-88wzywD2%Ap@HAvVNb7CL?G>_&g6?j{?scKBkN`N$*J%c=xCHB{ju{b-QQ|2`0*Svm&&v3>31`ug<evhiK%u}E;N;wgACVD*lbw_O?{IDo5Yo8X!d+-+8ApEG|i(yn(;`%);mcCQjgB3;@!T`B55{mGRR;xwc(ZrXwVv{(aU@oT4CQu#RU{P=4azTcUP9r+UqqiAag6@eA1{1au3fyUb=75=|~=&_dkUjL#`m{ji*AMYg{e^4V@|hFV_lTeyr-<Kd8N&Ya5hs|MzvA_);51Ha7I*G55e1x31$GRj0{U&0b^z&3n(`dli#F#cC6zvMe08>9KhM^Dc69Oj|nYs@;sU@{(CTW+y*K_1?W~-aQ#Q28PZ|z}tK+gr1(bcs8EqVT$~GGht+dHp+S&10QXeD&#ZA*$|8+MV#i$1g6c$h|M|JlQWl76ZhkXx}hwt32DwB)Pf{v>u=Qwet2|0r)%g>aph7RG3gzrcKnpEw@X!(ofFoe$#I6RoQm9s)BJJ*+uNRf1Fx_;jZcLA4Y#)J#<9|Tn!KnRByai)l61RpnzRj^m^v1?lzxpDXa^9#=ur?K_D4fiG;q+co6K((-+}c_gHcP54EMDFyma3vTpt++YR=_Dmz{3FeD5<@Hac9$Q~mwLD5WzRMQxVjBbk2{*8773@tm$ToW2{YTih%$$EwZoFeZeZLw}6u{Jni7+<{BJ1lg3@l5^$D|EMqKFM7cq6wn=kM#+PzOq`FLrrg2JQMGK(y03%NdQ*a{bvmI+Ryj7Eg>cl2aroJ09~R#?PuPsY1<5xDW?Wkqv-@G|EabhQ1UVFLhgYxcR+#^^l%LLt>2lyirVP18w00+hAG(dnsuvk#Ttk7PMCAyd*P70|r+4!Yg6+snGcWR;MhcOXT}L(tvvKM}ZJKytDUE%rjw=fx%VqT_H|kVvNFS$9q3(g!@Xd8+BJC7`3e{j*nlz5u9mu7|)6US6o2OvKl5QfEZ6Qy*72uF(5m3jvq~KWB&pDveqs`IuczppUs(1|g?>3lPk5`<k#3$2xSlqoI%lVd8LURs1B5IMXM0Ii<Obf~;s~>n#2d6Z!eKPz1lKvMHpnI7oT+{4K#rbL=ze5+=%yt4@2AU))Ku#Y>Uc$~a3CrC?j|%X4<al&DU!OY8S_sxx33UgGE(QV5gvmm^&C`3WbeD-E_`!73+{%+mYkE<QDD}24zNgVJ(0d7SXnW{3Q02V_t<5L_hu^i+r&W!xe_|gVzvrJgM6rYMK7VM5?LRWZfja#RpK02JL&OK^*dAvRZ`DfP<rt9cIZe>MY$QoNa2B|3w1YlY7npXNfKV7Wwh60-u47tt$`PKkV;?RmDu(Jkmyq3pJWl+wgws8Fg2k3nS10uU<Hv86W<^;Tt50r-wFARP+;j(xdtGL*lAW|T0U23DVyC(D8J1mez!4#uXj@Se!yO6J*xS=rn9I;uLy9JQx%}^5a#iA>;fvpZo82B1G<*Zd1Ub6<lLZJ@?}hVo3Q?kF0qWcn!~Ea)cTc5GF66{HvFz+cqs=&R{uM#<su?5DBx_fA<*Sv*$T=1#T}tCLb{TN$c4t{$ZI=Z6=iFgxzpc?Nh-q^aT}Q*_#=$qs_3`ZtH@2rcSDh279buZzEZND4%w$TrJ8&-r7t7+6*7mL!W)NCmu><An6{C%|ui%X-yZ!~Zpehs');spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),delta(i,j))
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
for x,y in GG:
 d,i,p=x;b,j,w1=y;z0=d==b
 t0=split(d,i,j,p,w1)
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
  from functools import lru_cache
  @lru_cache(None)
  def cf0(Z,n,m,j):
    B=(rt,vb,zb)[Z]
    i,l=min(8,n),min(8,m)
    return sum(B[d,i,l,p,q]*v for d,p,q,v,r in sd[n,m,j])/3
  def cf(B,n,m,j):return cf0(0 if B is rt else 1 if B is vb else 2,n,m,j)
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
      J[i,j,k]=l0;pmax=max(pmax,abs(l0))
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
  assert z>h/7 and z+h+f_star<rho+e and z+h+f_star<3*h
  def cap(i):return (q0+q1-3*rho*dp*psi[i])**2*(rho+e-z)/(3*rho*rho)-g2*(q0-q1/2)**2*(rho+e-z)/(rho*B+e-z)
  pi={n:kappa*w[min(n,L)-1]*base(n) for n in range(1,K+1)}
  tail_pi=1-sum(pi.values())
  lp=tail_pi/7;vx=sum(vb[d,8,8,0,0] for d in S)/3-Q(1,10**20);wx=abs(sum(zb[d,8,8,0,0] for d in S)/3)+Q(1,10**20)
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

def xi(i,j):return 0 if max(i,j)<=6 else xx-delta(i,j)
bonus=sum((xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
add=sum((i+j)*(xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
def back(p,n):
 v=0
 for k in range(width[n]):v=2*v+1-(p>>k&1)
 return v
def disc(i):
 r=0
 for n in range(1,7):
  for p in range(1<<n):
   d=(i+n+p.bit_count())%3;q=back(p,n)
   r+=p0[n]**2*(xx-split(d,n,n,q,q))/(2<<2*n)
 return r
rmass=list(map(disc,S));om=sum(rmass)/3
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
      def mat(k):
        a=max(k,width[min(n,8)]);b=max(k,width[min(m,8)])
        z={}
        for u in range(1<<a):
          t=(u>>(a-k))<<(b-k)
          for v in range(t,t+(1<<(b-k))):
            r=u>>(a-width[min(n,8)]),v>>(b-width[min(m,8)])
            s,w=z.get(r,(0,0))
            z[r]=s+tally[n][a][u]*tally[m][b][v],w+(1<<(n+m-a-b))
        return {r:(s<<k,w<<k)for r,(s,w) in z.items()}
      def emit(j,X,Y={}):
        for (p,q),(s,w) in X.items():
          v,b=Y.get((p,q),(0,0))
          s,w=((-s,w)if j==0 else (s,w)if j==1 else (2*s-v,2*w-b))
          if w:
            a=Q(s,1<<(n+m))
            sd.setdefault((n,m,j),[]).append((i,p,q,a,Q(w,1<<(n+m))))
            corr[n,m,j]=corr.get((n,m,j),0)+a/3
      x=mat(0);emit(0,x)
      for k in range(hh):y=mat(k+1);emit(k+2,x,y);x=y
      emit(1,x)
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
   r.append((n,up(U*z)-w+(6<<n)*sum(max(j,n-j)<=6 for j in J))); mom-=n*v; prob-=v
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
  return [-(-10044*x//(30000*U)) for x in r]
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
  rvl,m1=rev[l],masks[l-1];pj=[]
  for j in S:
   qs=[[[],[]],[[],[]]];rv=[[[],[]],[[],[]]];qm=[[[],[]],[[],[]]]
   for q,b in enumerate(T[l][j]):
    r0=rvl[q];pa=r0&1;qs[b][pa].append(q);rv[b][pa].append(r0);qm[b][pa].append(q&m1)
   pj.append(([qs[0][0]+qs[0][1],qs[1][0]+qs[1][1]],qm,[[list(zip(qs[b][p],rv[b][p])) for p in (0,1)] for b in (0,1)]))
  qs_l.append(pj)
 for n in range(2,K+1):
  for k in range(1,n):
   l=n-k;ms=int(t*(1-3*(B+xx-delta(k,l)))*P[k]*P[l]/U)
   if not ms or max(k,l)<=6:continue
   mk=masks[k if k<l else l];tg,pb,lm1=1-(k&1),1<<k,l-1;qp=qs_l[l]
   slk,mlk=(1<<(l-k),masks[l-k]) if l>k else (0,0)
   for i in S:
    bi,tki,eci=bk[i],T[k][i],ec[k][i]
    for pi,s in enumerate(tki):
     p,j,a0=pb|pi,eci[pi],s^tg;ps=p<<l;qa,qm,qd=qp[j]
     for q in qa[1-a0]:bi[ps|q]+=ms
     p0=p&1;p1s=(p^1)<<lm1
     for q in qm[a0][p0]:bi[p1s|q]+=ms
     qdf=qd[a0][1-p0]
     fb=p>>l if k>=l else 0
     for q,rv in qdf:
      sm=~(p^rv)&mk
      if sm:d=(sm&-sm).bit_length()-1;e0=lm1-d;bi[(((p>>d)^1)<<e0)|(q&masks[e0])]+=ms
      else:bi[fb or (slk|(q&mlk))]+=ms
 for j,k,l in product(S,range(1,7),range(1,7)):
  wt={}
  for o,r0 in product(tags(k),tags(l)):
   f=(xx-split(j,k,l,o,r0))/2
   wt[o,r0]=[int(3*t*u*P[k]*P[l]/U) for u in (a0_p-f,f)]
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
      bk[i][h]+=wt[back(p,k),q>>(l-width[l])][a]
 return bk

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
  c0=om-rmass[i]
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  low.append(a0*(1-a0)+2*t/9)
  x=(33278,33422,33298)[i]
  assert x<10**5*a0<=10**5*b0<x+1
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(10007,10000)*low[-1]
 assert max(mass)<Q(9,20)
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
 rate=(H-drift/8+Q(36*dz,25*U))/2-Q(318,10**9);tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   drift_floor_trillionths=drift*10**12//1, normalizer_excess_upper_units=dz,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.87787824532")
  entropy=Q("3.48122938212")
  circuit=Q("0.351811076")
  gamma=Q("0.897714977597")
  eps=Q(1,10**10)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
