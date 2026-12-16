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
r=Q(".3515829")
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
B,xx,C,D,z=[Q(i,DEN) for i in (16122019,60345676,89645665,573943892,16040494)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1000693229,985325450,1012371450,966745683)]
from base64 import b85decode
from struct import iter_unpack
def data(t):return (x for x, in iter_unpack(">i",b85decode(t)))
fs=data(b'{|h<t0K3qC|Am_e0H*$6|H8|W0Jn+Q0ZVYB|Ns0P0Gp^U06i?H0Jn+Q0B-U+0D4_90D4(X0cN%Y01JFf06i?H0IlS70D4_90Q9<I0D`7v0GRc60M;TM0YK`;00)%O0GRc60TWWF0Z{3e0E$%k01Jzt09(ZD0JfEq0D4_90TPCK0A0o`0H*ND0RpwQ0Qm&k00-ZL0G<Qq0T^Kz0XWh30E4lX00p3w0Bl{M0QLs;0SIxT0JRs60B41p004z#0D4_90Ded80Fh5+0S!!J0BStS0I%<P0V+(Y0PDEG01LLl0D~u+0TdzP0Z0sz0H?{$00_(}0BTti0QW-x0Sj1o0MjCT08%zq00CBW00<$e07uz}01Z5)|K;(I|NPj^|Na1S00P9A0EN~|0EULl0HB+Q0SrFN0A?dg0F2!+0U_Kd0LA3r01Np;0Cpv?0QO1B0Qb2#0Bx<$00?aL0A56T0I|?50G_4f0BCEj03{)A002F7022(-04RO^|Mg=F|J&sD|MrtI|NgBj00J_J|Mv>{|NbI)|MVju|L~Ob|M|v@|NgNI|NnK*000#|')
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
eps4=[Q(j,DEN) for j in (563,1119,1018,2720)]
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

sk=data(b'03KaT|M(!607w-i|Lwop04X@Q|M4uK|M-L;08O1}|NY#805I7n005MN|Mn0U01Mm(01LV(|NB!h|Njk^08Zt(01eYG05HVz01_le|M`@%01m+E03C8a|Nk;`|Nj~J00ZeL01Qs*00Q?p|MdN?|NVmS00zti050{>|MOWb05`PI00iQ`00Ens05Rk{01}Z?00G(z00@4Q03jHQ01hsI002vb00B>I|M2@B03M8!|Ni0G|M{#G|NMl9|NeV602oNl06x=&00!wd08gx700Pa(00c$-08>w*00v+o00C}m00d0q06W7U|Nlb^|NRVd003Bv|NY~x037CQ|N3}d|N6Es|NcCc000Io00Vzq00prM|Nr>c|NqeK|Nr4||Nr+$|NsBv');skew={}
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

scales=list(map(Q,".9983136 .9935465 .9907987 .9891657 .9880523 .9871292 .9864713 .9852966 .9851646 .9851372".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99620297251")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
D0=iter((9784317,43707316,57596662,60315676,59948305,28869779,17400892,55647554,56282332,60315676,57323770,23699683,6063321));dl={}
for i in (6,7):
 for j in range(1,i+1):dl[i,j]=dl[j,i]=Q(next(D0),DEN)
dl[1,1]=-sum(dl[i,j]*p0[i]*p0[j] for i,j in dl)/p0[1]**2
def delta(i,j):return dl.get((i,j),0)
md=max(map(abs,dl.values()));assert md<min(xx,a0_p-xx,rho)
rw={i:sum(p0[j]*delta(i,j) for j in I) for i in I}
muD=2*sum(i*p0[i]*rw[i] for i in I)
psi=dict(zip(I,[Q(v,DEN) for v in (0,1220188,4455244,8750727,9145262,13763147,12633371,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,2,2,2,0,0,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,6)for p in tags(n)]
cc=data(b'{?bcz{AZ`+{AZ`+{#_Zp{(Tp_06Sm3{ZWwH{AZ`+{!~Vl{PC%Q{U9@W{tl^m09F5C06`5`{SP`N{Qvbp{f!y*08e}r09Lcj{O{4n0VT3C1DIGG1DIGG1DIGG1DIGG155eO12PU$0t;j2{-KEO{Lb;D08*&-|J~l80_UnT0_W4>1CXl-0FT}5{w`}K|7uoK0?De~0$UMF02fyH|2+KJ{aTBG1DIGG03id{{)$@n{w(qs0`SjY0qEH-{(AE-|0Am~{Z$xx1DIGG{gZb7{;|T!1DIGG1DIGG1B)<!1ACyg1AutZ1AwGw056V41A&iF1BM1^1Ag!S0uncE00X%){d;qq0nvd#0w{1U10PQ!10Q<01B>@`0+tZ=1DIGG1DIGG1DIGG0;_py{*$Wr0OALW0l4Bo0b0r10&gu00NsIE{)|u%1DIGG0_KKs|LrfH0h{k{1DIGG0)DY70Z?Z~1Cxx3{*4_A|Kh)v19J-Z19LWw1DIGG19PVk19&v#19E~d1DIGG1DIGG1DIGG0>&N$1Ay+p0}|Q=1BV#z19y2W12DZY12E|I0(4ea18up<19D7B18kGK1DFzN1DIGG1DH<%1DIGG0~;RP048}J{jQ&&0qZs~0lAMu0}V!O0}XO71A2Zt0sB^~1C_&M1CR>V1C<@Z0~+tp1DIGG1C)@&1DIGG0?&Vq{uPLk0OW>`0nl&g0kBuJ0p-Wd0fE{=06;ah1Cm820v<x|0Y+1^0pvGl1DIGG11wJ11C@T(1BfgL1C#dG0@Zmp0~~-D19z#}12-B|11u6j1AK^N1AMe61DIGG18wcK19E^i18m2r1DIGG1DIGG1DIGG0^h5K1DIGG1DIGG1DIGG0?LvW{qBvb0LGwa{b1>(|B^_q0Yf!L{<;_`{~r}Z0a}n4{-*Z>0_2+}|1DWr|8Pj41DIGG1DIGG0+HXy{~J9N|Dtum1DIGG1DIGG{tG&)|43A$0R>q8|Iv{00tBf20XHH-1DIGG1DIGG0z7Wn|B=0c{_w~g06**m0Qqnv1DIGG1DIGG|82u10Ga$){u^&f0TMeM1C=@G1DIGG0l)uY0P(u#1BpLj0+3ae0$Hon{u8D<0Uv^F10@Fr1DIGG0N~Wi0g<<S1Bm*h0za9R0sHW)0zXF#0&jh@|EDOd1DIGG0{O6}1BMWe1B4fn1DIGG0f-7~1AmgO1Aj`*16$Wa1DIGG|C3Id1Ce>|1Cvk?15e4d15MDl1B-i&1AcFg1B7Qg1B4%21DIGG1DF2){qI@_{~0~?0EYs+195}d|4t>t{qMBW18AuA{(;#e0U*|00*uCA1C5`j1CzGG0v%Z}{s@8?0)|QB1BB+=1BeHB0`CPK1A8MC1AojO07n~~0u|M;13%cq1DIGG1DIGG13jAA0|`o)0wT~@|MVvc12{G%0^g|D1A}W71A%Z70@pa@0qal#18obn18n!H18^?z1DIGG0%UYQ1Bx~D0^;-71Bac(|Eyn`1CLbK1CcD-13dMH13LPH19`2#18kIA19Flm19D0J1DIGG17ht41BfWo1DIGG1DIGG0`p3G{rv9I0<LLO137X}13OAn1Aavu16!Dj18)X|0X{5}183^(181Vc1DIGG1DIGG15}-(1C>vD1Biv_1DIGG0^~j{{x?Rh05<<p0^cp%1A3Ia0j}4^0Ve|<0;J+D|6oJx0&OoL0&UMb12Xai1C&5M1DHu$12B*@0~$WS1DIGG1DIGG0?ZqC{AZ`+{E8kx|A+@q{w>bT{f$?w0a&XJ{%QRF{i*s?{MR-o{vf44{Keu5{n@vM{qH#0{qLVp{;OSv0b*qX0xb_6|2Dt8|0yPV0x8{#1DIGG|Hhss{=+XV0BB|i|E2Cf0Qh3n{kw_&0Nw-L|Hi+U{>5x^|9!7S063_h0MQVl{kwH~0Bfv50K+JS|DRey{=it$0`*8G0`y%}|J6G<0DT?O1DIGG1DIGG07V!%1DIGG1DIGG1DIGG1DIGG1DIGG{dn%D13^_Q16Zdy1DIGG1DIGG{pE}O|FQP#{s`1b{n#5R0C+VM{sw6M|I~>00Y;2c1DIGG07R_D0qbjV0X0he|2g7Z0frOk0wRu8|GV*-{usH@0K>?E0qNJK1DIGG0*7y=0^t2h0@dh{|5z?^0B<x711HHb118g`0i4iC{$_Vt1DIGG1DIGG0vuQo1Cj^F1DE7U1DIGG0;)|r1DIGG1DIGG1A)|S1AyM-1AW-J048>#1BQFe1BPXm1B`931DIGG0>*TR1CSa01DIGG1DHL90orq&050<V0u%xy0K*P?|G~?y0y@bk11foJ16)G917cAJ12f!W141&R1B>X?1C7zN1DDH%0?rTz|0Z7={;IXg00OTq|AZQ30DXrZ|G8WS0rn|(0rh751C?3N0WwNZ1DIGG0}PFJ1DIGG0(%CJ1DIGG0=jrv0QyCD0z)aV10_d<10+!Y18m^P0Vf6(17%~z17%Hk18ZBu1CdgF1A}rd1C?Dl1D7>M1DIGG1DIGG1DIGG0`Y4T13)=f1BZo`1AXOq1AOlD19|1F02}=619IO}19Hg)19;a^1A8K{0((-R0~cK?1DIGG1DIGG18qw30`4gX1DIGG0`N6I');spl={}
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

def solve(X,Y):
 u=10**34
 a=[[M[i,j]*u//1 for M in (X,Y) for j in G]for i in G]
 for i,r in enumerate(a):
  r[:]=[x*u//r[i] for x in r]
  for s in a:
   if s is not r:s[:]=[x-y*s[i]//u for x,y in zip(s,r)]
 b={(i,j):Q(x,u)for i,r in zip(G,a)for j,x in zip(G,r[len(G):])}
 from math import lcm
 for i in G:
  z=lcm(*(X[i,j].denominator for j in G))
  w=[int(X[i,j]*z)for j in G]
  for h,j in enumerate(G):
   v=sum(c*r[len(G)+h]for c,r in zip(w,a))
   assert abs(Q(v,z*u)-Y[i,j])<Q(1,10**26)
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

def xi(i,j):return 0 if max(i,j)<=5 else xx-delta(i,j)
bonus=sum((xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
add=sum((i+j)*(xx-delta(i,j))*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
def back(p,n):
 v=0
 for k in range(width[n]):v=2*v+1-(p>>k&1)
 return v
def disc(i):
 r=0
 for n in range(1,6):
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
    sm=scale(n)*scale(m);wt=p[n]*p[m]*(1+(n!=m))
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
 # Gross rows times three;original lengths.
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
   r.append((n,up(U*z)-w+(6<<n)*sum(max(j,n-j)<=5 for j in J)));mom-=n*v;prob-=v
  assert min(w for n,w in r)>=0
  return up(U*(3*mom+7*prob)),r
 ry,rm=rem(True),rem(False)
 J=range(N+1);E=4
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    k=n,2*b+(p>>(n-1)),ec[n][i][p],2*(b^((n-1)&1))+(p&1)
    v,w=D.get(k,(0,0));D[k]=v+3*P[n],w+3*(rr[n]+bk[i][(1<<n)|p])
 def step(i,u,y):
  def remcost(B,stop):
   h,R=B
   return [h*U+sum(w*(3*U*max(0,n+(u!=E)-q)+(0 if stop else C[max(0,q-n-(u!=E))])) for n,w in R) for q in J]
  r=remcost(ry,False) if y else [x+up(2*Tm*z/3) for x,z in zip(remcost(rm,False),remcost(ry,True))]
  for (n,b,j,l),(v,w) in bins[i].items():
   d=n-1+(u!=E);a0=l
   if (u^b)<2:
    d-=1+(u!=b)
    if n==1:
     d=0;a0=E if u!=b else b^1
   L=F[j,a0];h=a0!=E;m=-((-Tm.numerator*v*2)//Tm.denominator)
   for q in J:
    p=q-d if q>d else 0;base=3*U*(d-q) if q<d else 0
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
   if not ms or max(k,l)<=5:continue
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
 for j,k,l in product(S,range(1,6),range(1,6)):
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
      f=(xx-split(j,k,l,back(p,k),q>>(l-width[l])))/2
      bk[i][h]+=int(3*t*(f if a else a0_p-f)*P[k]*P[l]/U)
 return bk

def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 pole_margin=check_pole(corr,sd)
 t=Q((t*U)//1,U);tmax=Q(-((-tmax*U)//1),U);a=[Q((x*U)//1,U) for x in a];mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t;charge=19
 bw=[];mass=[];scale0=[]
 for i in S:
  c0=om-rmass[i]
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
 svs=[0]*3;shs=[0]*3;saved=[0]*3;F=[None];thr=1<<(sh+2-CUT)
 for n in range(1,N+1):
  mid=n<N;fm=9 if n<16 else 5 if n==16 else 3 if n==17 else 2;kb=[]
  for k in range(1,min(n,K+1)):
   fl=fm<<(sh-CUT+2*k+(k-4)//3-2) if n>12 else 0
   sr=F[n-k];bl=[([],[]) for _ in S];ab=False
   for j in S:
    for sg in (0,1):
     bj=bl[j][sg]
     for en in sr[j][sg]:
      m=en[0]
      if m==0:
       if en[1]>=fl:bj.append((0,0,0,0,en[1],None,None));ab=True
       continue
      q0,y0,r0,q1,y1,r1=en[1:]
      if fl>thr:
       b0=[(q,y,r) for q,y,r in zip(q0,y0,r0) if y>=fl]
       b1=[(q,y,r) for q,y,r in zip(q1,y1,r1) if y>=fl]
       if not b0 and not b1:continue
      else:b0,b1=list(zip(q0,y0,r0)),list(zip(q1,y1,r1))
      ab=True;bj.append((m,masks[min(k,m)],masks[m-1],m-1,None,b0,b1))
   if ab:kb.append((k,bl))
  rows=[]
  for i in S:
   sc=scale0[i];ai=3*bw[i]
   t0,t1,bk=total[i][0],total[i][1],blocks[i]
   if not mid:tn0,tn1=array('I',[0])*(1<<N),array('I',[0])*(1<<N);t0x,t1x=t0+[tn0],t1+[tn1]
   else:t0x,t1x=t0,t1
   f0=[ma(m) for m in range(n+1)] if mid else None
   f1=[ma(m) for m in range(n+1)] if mid else None
   if n<=K:
    v,rn=ty[n],rr[n];t0n,t1n=t0x[n],t1x[n]
    assert mid
    f0n,f1n=f0[n],f1[n]
    for pi,sg in enumerate(T[n][i]):
     b=bk[(1<<n)|pi]+rn
     w0=bw[ec[n][i][pi]];val=(b*w0>>sh)+2*v//3
     (f0n,f1n)[sg][pi]=val
     (t0n,t1n)[sg][pi]+=(ai*val+2*w0*v)>>(sh+1)
   if mid:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k;tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi];b=bk[p]+bn;c0=(ai*b>>(sh+1))+co;a0=s^tg;p0=p&1
      ts_a=t0x if s==0 else t1x;fs=f0 if s==0 else f1
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh;fs[k][pi]+=b*yv>>sh;continue
       mo=k+m
       if mo<=N:
        bs=pi<<m;dt=ts_a[mo];df=fs[mo]
        for q,y,_ in b0:idx=bs|q;dt[idx]+=c0*y>>sh;df[idx]+=b*y>>sh
        for q,y,_ in b1:idx=bs|q;dt[idx]+=c0*y>>sh;df[idx]+=b*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh;fs[k][pi]+=b*yv>>sh;continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0);mo0=k+m-1
       if mo0<=N and bs:
        bs0=(pi^1)<<mm1;dt=ts_a[mo0];df=fs[mo0]
        for q,y,_ in bs:idx=bs0|(q&m1);dt[idx]+=c0*y>>sh;df[idx]+=b*y>>sh
       if bd:
        if k==m:dtf,fi,dff=t0x[0],0,f0[0]
        elif k>m:dtf,fi=ts_a[k-m],pi>>m;dff=fs[k-m]
        else:
         fmk,sfb=masks[m-k],a0^ko;dtf=(t0x if not sfb else t1x)[m-k];dff=(f0 if not sfb else f1)[m-k]
        for q,y,rv in bd:
         sm=~(p^rv)&mk
         if sm:
          d=(sm&-sm).bit_length()-1;e0=mm1-d;mo=k+m-2*d-1
          idx=(((pi>>d)^1)<<e0)|(q&masks[e0]);ts_a[mo][idx]+=c0*y>>sh;fs[mo][idx]+=b*y>>sh
         else:
          idx=fi if k>=m else q&fmk;dtf[idx]+=c0*y>>sh;dff[idx]+=b*y>>sh
   else:
    for k,bl in kb:
     bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k;tki,eci=T[k][i],ec[k][i]
     for pi,s in enumerate(tki):
      p,j=pb|pi,eci[pi];c0=(ai*(bk[p]+bn)>>(sh+1))+co;a0=s^tg;p0=p&1;ts_a=t0x if s==0 else t1x
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][1-a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh;continue
       mo=k+m
       if mo<=N:
        bs=pi<<m;dt=ts_a[mo]
        for q,y,_ in b0:dt[bs|q]+=c0*y>>sh
        for q,y,_ in b1:dt[bs|q]+=c0*y>>sh
      for m,mk,m1,mm1,yv,b0,b1 in bl[j][a0]:
       if m==0:ts_a[k][pi]+=c0*yv>>sh;continue
       bs,bd=(b0,b1) if p0==0 else (b1,b0);mo0=k+m-1
       if mo0<=N and bs:
        bs0=(pi^1)<<mm1;dt=ts_a[mo0]
        for q,y,_ in bs:dt[bs0|(q&m1)]+=c0*y>>sh
       if bd:
        if k==m:dtf,fi=t0x[0],0
        elif k>m:dtf,fi=ts_a[k-m],pi>>m
        else:fmk,dtf=masks[m-k],(t0x if a0^ko==0 else t1x)[m-k]
        for q,y,rv in bd:
         sm=~(p^rv)&mk
         if sm:d=(sm&-sm).bit_length()-1;e0=mm1-d;ts_a[k+m-2*d-1][(((pi>>d)^1)<<e0)|(q&masks[e0])]+=c0*y>>sh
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
      q0,y0,r0=array('I'),array('Q'),array('I');q1,y1,r1=array('I'),array('Q'),array('I')
      q0a,y0a,r0a=q0.append,y0.append,r0.append;q1a,y1a,r1a=q1.append,y1.append,r1.append
      for q,y in enumerate(am):
       if y>=thr:
        rv=rvm[q]
        if rv&1:q1a(q);y1a(y);r1a(rv)
        else:q0a(q);y0a(y);r0a(rv)
      if y0 or y1:ri[sg].append((m,q0,y0,r0,q1,y1,r1))
    rows.append(ri);del f0,f1
   else:
    sv,sh0=svs[i],shs[i]
    for za in (tn0,tn1):
     for b in za:
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x;saved[i]+=min(x,1441792);v=max(x,1441792);kb0=v.bit_length()-1;am0=(v<<35)>>kb0;u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0;del tn0,tn1,t0x,t1x
  del kb
  if mid:
   F.append(rows)
   if n>K:F[n-K]=None
 del F,blocks,T,rev
 H=Q(0);missing=[]
 for i in S:
  sc=scale0[i];sv,sh0=svs[i],shs[i]
  for sg in (0,1):
   for m in range(N):
    za=total[i][sg][m];total[i][sg][m]=None
    for b in za:
     if b:
      x=(sc*b)>>60
      if x:
       sv+=x;saved[i]+=min(x,1441792);v=max(x,1441792);kb0=v.bit_length()-1;am0=(v<<35)>>kb0;u0=(am0>>24)-2048
       sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    del za
  d=U-sv;assert 0<d<U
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
  assert B==Q(".016122019") and xx==Q(".060345676")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.8775944102")
  entropy=Q("3.4812228972")
  circuit=Q(".35179851")
  gamma=Q(".897779018")
  eps=Q(1,10**8)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
