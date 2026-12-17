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
NMAX=19                 # final prefix plus reduced suffix cap
CUT=37                  # pruning only
BITS=58
U=1<<BITS
r=Q(".3516201")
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
B,xx,C,D,z=[Q(i,DEN) for i in (12462457,68541842,111169058,560206128,12470781)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1002612210,986343649,1014048213,969600287)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
fs=data(b'c-lRTPe_vi9EP9C+G>`65L&5+)+a;jFm{L-_J={JgqSik7&gISfn_2R7|RYqE%BgYYKVs^M7DV;4<T!KNF`Xwyoih}tO(QoP_A6TzF&Rc!PAf5^StkynfDKfgo0|%noYm&4{u7yKgUk^p12#HYD_{y0i7v%VUff+aoc|zEO*jaUU@Z#Z>?76|FaxhUchmEN)lNL@yk)nRsGtJ<IEQ}x5n|E@?$BBNW%G!z|mE$r#ri=hRV}PtnITzJ=vJ+w`e-BU)yH+&}Y0$E12G-XiYt&=YA2f^Fo`yh>C!U@m8_Eb8Y=DN-$UV$KO8N?RS10$Nb_F9Y4Am?&{;U(M@C0gV}V1`sM;grftlA?PO4KaW)vm;L4ZGjEBnDON#4E^1V<IIcXGiq7*~8m;A_MZk{kv-r(lRg+El33~=S|9D_H;7>&2EZy^U?b%e<6I-Yk}@!I>?8_T11rJc~PULLhI)3tFB=Yv)Z$q5Rr^Ek?e*>g2pKIAwhU9c#EjjWP{Y<EvfX6UD+)@S6~_L8JOO^G^LF4C_;&BcERWW}T')
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
k1,k2=(4020649,1025335)
eps4=[Q(j,DEN) for j in (5,5,5,5)]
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

sk=data(b'c-jTQJxBrp7zW_?3=d8_OYIsmq--!kQYcg?Qwkx1GU#X1!6iZ5#D=J}pyh^^2+D#QYLd(_94dkcp>S|05?so`Xq3xLs{48#nA+dzd+-r+feWhH6R_S(RCkP0qw;~U!va>^hBtozRWwUq*JX4*xS;p>>F>-=G?PTo@Cr`YfZLXWYU!AoLJUGA3~lBdOgT=}R)r!q1;s!WO0ALP{$HX(FM^qU2&EoOI3wsfbkWar0EXoSm}dLHNLM6R>fjn0=tMtQ^B58T35>siEos3=i(qmhHANdqCr3oPVc7XJhMsR>O6TCt*3fcy3C`Dw$<+k($u%&R9Lc&JIB!nTo!<j%>;R)IkQ5MMRhz+$ERwt;kvtp+)G3mRo8Z^IV4k*smlELd0GbfM%>M%=^Ly|');skew={}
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

scales=list(map(Q,".9990738 .9951813 .9930489 .9917925 .9908857 .9902127 .9897509 .9889866 .988658 .9884562".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99736793555")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,642902,2252998,1398676,6682102,7079399,8803878,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,2,3,2,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jHr2p{(%<YO5$h^?VUTN;p~)+8CQB2ADcbOOy4%-GpVMnRUlkd!gcuN>uh?DMmyo1{HAY)c91<mr>8+=*h`X|wCy!Ck5Ou5wpG|3NQ$Y8cILen2&I_?wfU9K9k$3$rFKP!5~Csw7~;EJAN!fXdx%(l%Q^0+`%zyM%s3)TxEDa~NB@5?omqH$J*ybIo6+N{uwjeVoS{l8abOI?}lMNQTU)6aXKzm`kQk%*YK_Ibw}?);A-_l@6PoGWds&_Wdu4>3&x|{P<r1oE5eJ3hZ_jER+Zm)L&&@LLiO8s*(gHQjs*R)tV+NR{>0V*Adrwr-!nICO|N9?}wEvJZ&K3^qRa|w5NT^D0_~6@<H30Nu1-pX!|oUf*MVHplXeH6lJ5WkZOEEy44AunL`$#SGQ;+?xm#CaQcpkV^KogIeUh)B-mg9!)8jEBGBCKEJ9=H%^yN=*zo$wsuk~2uJ!km8QidcU<kIPgwMWyj~oq|=wyyDWxP!!#^|kv<Jndb2Y6mCkVtfFE2CYzFjQ8=aoPWs;S#W327;@kMH>rONE_&BxI#7@Zj9BiHeQ5W<-r*cA$c=Y#BH7kC6>7Pw`#<jVIYgiYJxfg-#}C~adNRU<%*RYf1KUy4?Ei%a0$y9&IrENxK5@pR1Sxh(fJf_nZympC$ZkCGffVYXxw*Yo}ANT^Y@g6t7>{pgX_!laqFY22WIr)8Dus9O*5H^QUHo1XP20gPAw9F<p{MzC|+qA<20mL^JZkCgPRE}p=j9e_D6ZZqG~2cjdrhCb6p839fA<px@Qj{yj^}YVapGhrI#yu-(GMk<Chnh&gENy(NoTv4$9kYSGW~8TFVWVY2B$`86NV9n@%`M+R|m0U9lZcg^UZVr$Nw5X#=b+W@J!CBV+{{viO!6PB>z|t~KdEuACN^u{0E!q>0TJUQ2T$K<BW5=#0@+Yp&w)bztXuUiDYaTE8c{1;@zebCNnEPjeb8n+oMvjLw{mb@MRLd2At9A_$pXWV;16R;YGM-Z>QW(_9V<46cu9T?gAK5$Kp6qBoS*1g7c4IlZX;HD-EiQ#fC(%T3jqLVMFg9#wHP%6W)(2v0rOXd6yK)>K-1bsb+AZLwo>f&DkG=Is5V?bV_6v&eRDY_!~#{*=kziQlphO(~gV_0Qcs7+_^cZDrOQIuub#CZ(^CU~!>6)Sh{=l!=Uo3$PPhV6y9n)HdmtJ|3Fw@~+L1Kzee*OHToM9~jrgf+z%jwd(GR8vi$UCF6qQO;S0UTg$<wcIUB;&xXc{*zD!-{~XIL&V186Hk-S%pRJ|?IA!x@JFiZm6@Me0ucnkXaA%EyD4jDxK|w0gfE7kjw5ZJdz^rM(e#NXBywUiEO1{{4OQM7{95w5dFKF<s8IfPrU9uav6lkWc%$2HgT$M*s7(dA0!5+wZdT;2vgyUo!r#9m;;XO8JW8Us+)T{aTbOdBw^le(-bqPjyh06vbP3bw9S;!M^KqBH(l<Z&>rcYw_eNv<<wsyIbqpQ8sR>Z<Ooa_O>f>TMTx;p34;O2SVG;QaH>g?H9!+O$d`Iy4G$&MTa6ttjsZ~n~lg+ci`;aS+jNP!QAmjrGAnVkT*GWuM@TDF%m5!ahVoXkMvFEx!L>6#lh(XPHobX7l)uT0>1G#^VaDn{T^M5;}XqVZIWfvHQ`e%<w9X%~s6j8gN)Gh|Z?pKO|v#(3WgCi#%+_Zqw{>HM-64oYYc4RaV=z_7>$Dy)IN3FR_GQ<zCt5(H-;BMyZbIT*lH(nZ>>G?lxAu&n-@lr#2C5N=rQ2gJL2s50^#Zmo}nbwBjWE2l=iEAHuH6GfJ~D<`q><)`#zZ5M3?Jo96_Ru!;gZDdBE0!=Y+nf{W@I@q3CMjr0Bot4-Yn{rKY3ADQ5rarAK$l$m07WG;cYS2`6oT4;d`F49oU2(|t(k_S9-v_MeMOr;67U!8+O*#!rLTgI`x>G05XysiYEEHL01q)|^={-L*lljoLoh$uT1@6>Uq?>I2_36#)OoqB+U5E?hcb8_5Z4OFyQiQ(r@n{aTS~08PLu)BjicLp3yK7A8x_>+*np^16rPhsCG!na@eN7AF>8AqPH@XhB&|AHgr|Jsix625YfYp6JPEA^H)YGVp;q7vQU71B3_J-+m<21MWVAauv=6<R2Hcgj4Y{|^&A+JUicTQEgX{<Vxqgkxfq}iJfu;>~9mXUP-vH=CKr(%_?s1Q7^C}ZNf=BxJ=+R{&clMN*P6QtgaCL2M2hAixf#~gOlMu`XWF|Vf6Eax~-QcFI6Sd1~uh-OW!a(7dvs>_|sKqmQiHo4s`$2CSdax(gLr1KnvlHo8a^fLB5Zn1K_*&w6q!3}CBIZ0bLZsaph+)9VdTDfhjAHuO9SW;C_9ww_(76bl~Y>Qj$Etu5(%UFE&E8X(5;_DLUg;M11a;kO_UoeR!Cbjb(-Y|DV<kN$uoTw<$S*AqIGlEMMs#(@);&6lB?Yql#-G!$S8Zymkjpt0pGL*5Eg<^eB;ExMAZQ07x*$mGCWUg;spPGY<I99b*n))Q&*)ATrQ7AU%DbMtZt8ALiUj9mT5d5;lS;@)xA<W1E8+zp!-Z1ir%{eo)yjA0$h|IEIR`maSvk6U^B$%W^od+^q6VkkWOBBj%lFi0@C(M~tXR4D~Jo|<lPE)3dzGIPkF6<u0vKOtqOvW!}_|aoYSO@=q;2-+j0sjzyfA^Xj`Rfn-^aU_LANl5?gTC`Ez`+0*AP1iN4}9wp)?gq301yHIkFx*(KmY&(yT`yE-@gI<|L6}sFb2;W1^55Q^Z%v~j0hkI0s7(3{*ogA@gR7RSdah#|IwHkgD?^a1`G^f00960xD9{+0Ph7r8~etGzy89^2m?UG2l)4*e|sRp0dUYCnX8)SFn}<CVE`Hc&;tG6kO&0<-~a&4{$PL')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(1395,18174,21));cc=(68540800 if bag>>i&1 else next(rest) for i in range(1395));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-jGU0gL|s-08Icu%1c(?RK&Mj1P7H-6CH9+esJzRS_ruqI_Kc!UvH5q)B`LHp$okIiY9&utp*Ou!r9NzoM-Fzo6^@3VuES8@X5jDufsRpi1xmq)dnaC4TMz6o`xe*U&%zp1uG80ZWqq+HTzd0i*Z->|iSY>u{R?^&yV{BKyezIw+U`Y42kIcNr)ELLsaGHo!FiUBy@c0lR?!9Oc6R7uECtHE_59HD?$AhAV0SjV%}dk!zv<zrq9m`Fpzm`F_>_JpGCQID4P}>BdC=`FipIJ>@9?9u~6y%F<5&HlptU3+s^p3#tJC1wOO@4757{59_4=;dgNWGug}k+4GVA*Z+S1xkAYR2<xc-&o-3*&WV}-@lJ*Se$%x7d3DeKsws;9&@kWs&+SbA@H)Q#?!s~ak|V(Yk_xN;`wVvfu!s2o4b7(jSx4#s83=&?;#Q0R2kK)065$R22?#C#1>4{N34Bxl3NWGn`tm&)M!Ib'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
ph={x:psi[x[1]]+theta[x] for x in G};pm=max(pm,max(map(abs,ph.values())))
for x,y in GG:
 d,i,p=x;b,j,w1=y;z0=d==b
 t0=split(d,i,j,p,w1)
 assert abs(t0)<min(xx,a0_p-xx)
 r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*ph[y]+(2*rho-xx+rc[y])*ph[x])/2
 v=C*r0-t0+sp if z0 else D*r0+2*sp
 a=0 if z0 else 2
 h0=v/2;u1,u2=ts[a:a+2];bend=-Q(k1 if z0 else k2,10**6)*(u1-u2)*h0**2
 r1=(u1+u2)*v+4*bend;r2=u1*u2*v+2*(u1+u2)*bend
 for j0 in (a,a+1):
  Uj=u[j0]+h0
  assert Uj>0 and (u[j0]*ts[j0]+r1/4)**2<=Uj*(u[j0]*ts[j0]**2+eps4[j0]+r2/2)
  h0,r1,r2=-h0,-r1,-r2
 if z0:
  rt[d,i,j,p,w1]=r2
  q[x,y]=kt[d,i,j,p,w1]=q2+r1-rho*ph[y]
  l[x,y]=a0_p-xx+t0
 else:
  q[x,y]=(q3+r1-2*rho*ph[y])/2
  assert q1-2*rho*(dp*psi[i]+theta[y])>2*abs(q[x,y])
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
tax=rho*sum(wt[x]*theta[x]**2 for x in G)
base_cost={i:tax+Q(1,10**19) for i in I}
vb={};zb={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 assert abs(q[x,y])<1
 base_cost[i]+=wt[y]*q[x,y]*Z0[y,x]/(3*len(tags(i)))
 if b==d:
  k=d,i,j,p,w1
  vb[k]=rho*(L0[x,y]+L0[y,x])/2-h
  zb[k]=rho*Z0[y,x]-rt[k]
upper=3*c+xx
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
    b=min(lo(kt[d,i,j,p,q],v,c1)-rho*theta[d,j,q] for d,p,q,v,c1 in sd[i,j,k]) if max(i,j)<8 else -max(abs(kt[d,i,j,p,q])+rho*theta[d,j,q] for d,p,q in pairs(i,j))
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
  pmin=1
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
      assert pivot>0;pmin=min(pmin,pivot)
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
  return margin,pmin,cap(8)-cost[8]-wx**2*lp/(e+vx*lp)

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

def xi(i,j):return 0 if max(i,j)<=7 else xx
bonus=sum(xx*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
add=sum((i+j)*xx*p0[i]*p0[j] for i,j in IJ if not xi(i,j))
def back(p,n):
 v=0
 for k in range(width[n]):v=2*v+1-(p>>k&1)
 return v
def disc(i):
 r=0
 for n in range(1,8):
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
 def up(x):return -(-x//1)
 muM=Tm*((Q(1,3)-B-xx)*2*mu+add+mean)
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
   r.append((n,up(U*z)-w+(6<<n)*sum(max(j,n-j)<=7 for j in J)));mom-=n*v;prob-=v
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
   l=n-k;ms=int(t*(1-3*(B+xx))*P[k]*P[l]/U)
   if not ms or max(k,l)<=7:continue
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
 for j,k,l in product(S,range(1,8),range(1,8)):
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

def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 pole_margin,pmin,long_margin=check_pole(corr,sd)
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
 E=17;pool=[[[array('Q',[0])*(1<<m)for m in range(E+1)]for _ in (0,1)]for _ in S]
 svs=[0]*3;shs=[0]*3;saved=[0]*3;F=[None];thr=1<<(sh+2-CUT)
 for n in range(1,E+2):
  mid=n<=E
  if not mid:F=[]
  rows=[];out=[]
  for i in S:
   ai=3*bw[i]
   bk=blocks[i];r0=n if mid else N
   t0x,t1x=([ma(m) for m in range(r0+1)]for _ in (0,1))
   for l0 in ([n] if mid and n<=K else [] if mid else range(1,K+1)):
    v,rn=ty[l0],rr[l0]
    for pi,sg in enumerate(T[l0][i]):
     b=bk[(1<<l0)|pi]+rn
     w0=bw[ec[l0][i][pi]];val=(b*w0>>sh)+2*v//3
     (t0x,t1x)[sg][l0][pi]=val if mid else (ai*val+2*w0*v)>>(sh+1)
   out.append((t0x,t1x))
  for k in range(1,min(n,K+1)):
   fl=1<<(sh+2*k+(k-4)//3-(CUT if mid else 38))
   sr=F[n-k] if mid else pool;bl=[([],[]) for _ in S];ab=False
   for j in S:
    for sg in (0,1):
     bj=bl[j][sg]
     for m,am in enumerate(sr[j][sg]):
      if am is None or not mid and k+m>N:continue
      if m==0:
       if am[0]>=fl:bj.append((0,0,0,0,am[0],None,None));ab=True
       continue
      if mid:lst=[(q,y,rv)for q,y,rv in zip(*am) if y>=fl]
      else:lst=[(q,y,rev[m][q])for q,y in enumerate(am) if y>=fl]
      if not lst:continue
      ab=True;b0=[];b1=[]
      for el in lst:(b0,b1)[el[2]&1].append(el)
      bj.append((m,masks[min(k,m)],masks[m-1],m-1,None,b0,b1))
   if not ab:continue
   for i in S:
    t0x,t1x=out[i];bk=blocks[i];ai=3*bw[i]
    bn,co,tg,ko,pb=rr[k],ty[k],1-(k&1),k&1,1<<k;tki,eci=T[k][i],ec[k][i]
    for pi,s in enumerate(tki):
     p,j=pb|pi,eci[pi];c0=bk[p]+bn if mid else (ai*(bk[p]+bn)>>(sh+1))+co;a0=s^tg;p0=p&1;ts_a=t0x if s==0 else t1x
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
  for i in S:
   t0x,t1x=out[i];sc=scale0[i]
   if mid:
    ri=([None]*(n+1),[None]*(n+1))
    for sg,fa in enumerate((t0x,t1x)):
     for m,am in enumerate(fa):
      po=pool[i][sg][m]
      if not m:ri[sg][0]=am;po[0]+=am[0];continue
      rvm=rev[m];a0=array('I');a1=array('Q');a2=array('I')
      for q,y in enumerate(am):
       if y:po[q]+=y
       if y>=thr:a0.append(q);a1.append(y);a2.append(rvm[q])
      if a0:ri[sg][m]=a0,a1,a2
    rows.append(ri)
   else:
    sv=sh0=0
    for za in t0x+t1x:
     for b in za:
      if b:
       x=(sc*b)>>60
       if x:
        sv+=x;saved[i]+=min(x,1441792);v=max(x,1441792);kb0=v.bit_length()-1;am0=(v<<35)>>kb0;u0=(am0>>24)-2048
        sh0+=x*(base_k[kb0]-logs[u0]-((dlogs[u0]*(am0&16777215))>>24))
    svs[i],shs[i]=sv,sh0
   del t0x,t1x
  del out
  if mid:F.append(rows)
 H=Q(0);missing=[]
 for i in S:
  sv,sh0=svs[i],shs[i]
  d=U-sv;assert 0<d<U
  missing.append(-(-d*10**12//U))
  slack=((3<<20)-3)*1441792-saved[i]-d
  H+=mass[i]*(1+Q(sh0+price(1441792)*d,U<<28)+2*tail[i]+Q(max(3*slack,0),2*U))
 rate=H/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
   min_pivot_floor_trillionths=pmin*10**12//1,long_margin_floor_trillionths=long_margin*10**12//1,
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(".012462457") and xx==Q(".068541842")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.8778788093")
  entropy=Q("3.4811817578")
  circuit=Q(".351813509")
  gamma=Q(".8977025661")
  eps=Q(1,10**10)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
