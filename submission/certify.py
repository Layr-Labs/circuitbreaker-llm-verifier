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
CUT=38                  # pruning only
BITS=58
U=1<<BITS
r=Q(".3516055")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (11879427,70523384,110480876,561019314,11944899)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1003717407,983065388,1015550121,967618224)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
CODES=accumulate(data(b'c-nQ8OD}^_5Qe|Hd{s(aingS;NUEhSu|PwbR3sKIi4Y<-bR!apjaXSoY(x+t5-UHz&Oh;QEWJmcFPStfo}BN@oSAvgnQ1-GTl73HCk{lfs0m-Jvu_oHtW{P=Ld3+lD2PW95o6{|hiKzFD<(uqOo<-sBdk}{i;8Y?o{CX%BbJE06iH$t;51*G+U`yd;zaDAa~t0mtFwi~H~Wmy<nkBE=ia7E%;Gx~?P6K%qRH9AA}{vY&k;M1_6l)M?}E`EoT*DrjI;gRyN`3teMl4M8@-d}Jy)9g^`YDu<4-j7hC<xY=~xwUdgGgVQNB0LcM^>S)9WJkxS6Fu(*QYBym<>XedE97ox>)l>-C-4r_o<Cv9HEor*@$2O&sxk%$XVDbJ*X-lUO6JjK9SEo?&<XXW}C04SLhbY)7!=n(mq9UVDGMTeaza!3@8MVdnJQ)W28iPpuc`ta5~gv~D$e{rg5`YT4goFy~n_3qenv-VL<bIG=MBW;11GH}Ov&I?aDWp0}C)0THw+`T'))
fs=data(b'c-ke5T}YDw7=@p$oL`GzkSvKTDlw`dLqsqvtpxot289kw5$z(P7`aB!(u;l&8|k2C?Iy54hc$#1$Vw?MOlT7#wHPgz7m6Ao2yL!{_Qt-h4(E9|=kHKrRhH{pGZ)jRwVYaSlJ1%yzXNMhVw%V@@fCDvtY&OhlKZSubYM+qjuc@s?#(*Xy6qZYGR$FlVWu#2Tf!d<ympw$ss5Jj<i|((cyJRo_f0mwua)s9pK&iavpdc0JinWYpRd60CDibo4UcU!lr5q*#(7(QANws8C2x?n#!ehv3But%To#q1J>}%24r@ObB0BQDNgNY#ichrs-?y2$I^ag>s>NB+jc4*0lS+i9m`ZN&3a!p!{G08JdV28&VjS{4gfB+)JyX=V{;=cBCs|!ii@fnmX0{65rE?gX@8Vq8k9B$%eZB<8+bd~NgLFQ+%stC6%J2-$BXjg$D<#xh#>u8}6wh~TN8ZuzUL>%sosO+3N^d+sZ;z6foTkJ$Nbc7=G9Rmy^vX-g%%4JE5S8?gXChTrNv(S-E7x7}>+FJLqFY2}#$ZqNKV+=Kpa')
F0={(i,j):[next(fs) for k in range(i+1)] for j in range(1,8) for i in range(1,j+1)}
u=[rho*C+xx*(1-C)/2,0,rho*D-xx*D/2,0]
u[1]=a0_p+g2*C-g2*D/2-u[0]
u[3]=g2-g2*C+g2*D/2-u[2]
from math import isqrt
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
sk=data(b'c-jrk$ty$w9KiAK7{;4t8*50(ff*b)$gb=u8bwkL>KO-9jHM`&ggB6kNpa!eMnXx+k~k<AMF}P4qAVpm#`1oA{(%pvJB{*PTaNa)A^P(+*+a4Nx!NQj`PKBFucKV|;SAYAy=aj4z<y#6+OW;n$#4BFcw7wF;<4nN<GgCXKcH58%XShf6_maOEceYY7LIu;SB!vr)csRTy}HPU7k9Es<erntH9K*EM<Np=BzC(9&%8vLD~6?VG28>Fn=ypiTA}?3qE*y_X{>oem{*47%jXb%R1<j{r0npFjNVQhwj6R7A4Gly<@JWbmK3bs8IhMVF(Rr+JJyK0o5cL{4m%$4&1yI*6s+2=7~@(0XAcA=iC&scSVu5^H7>X~fua%!?gCTuAF4HXod');skew={}
for i in range(2,8):
 for j in range(1,i):
  v=[next(sk) for k in range(j+1)];skew[i,j]=v;skew[j,i]=[-x for x in v]
def coef(n,m,k,r=0):
 if min(n,m)==1 and max(n,m) in (12,13) and not k:return -h/100
 v=F0.get((min(n,m),max(n,m)),())
 return Q(v[k]+(skew[n,m][k] if r and n!=m else 0),DEN) if k<len(v) else Q(0)
def extra(n,m,j,r=0):
 if n>K or m>K:return 0
 if j==0:return -coef(n,m,0,r)
 if j==1:return sum(coef(n,m,k,r) for k in range(min(n,m)+1))
 return sum(coef(n,m,k,r) for k in range(j-1))-coef(n,m,j-1,r)
R2=rho**2
def factor(n,m,j,corr):
 if m>K:return z/R2
 return (z+h*corr[n,m,j]+extra(n,m,j))/R2
scales=list(map(Q,".999086 .9953858 .9933416 .9921148 .9912763 .9906736 .9902334 .9894468 .9891101 .9888279".split()))
def scale(n):
 return scales[min(n,len(scales))-1]
def base(n):
 return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
 return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
 return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99746146379")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,627899,2429929,2548055,8100810,9589976,11467049,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,3,3,3,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jF94)yT@F8z_EON%S)Xap%ZDPymz3)@*{t5VaNi008-q*(`}YV{dk8u!yt3c|p6RsqS;)V_iUwC0znDGc$*>S}t8o*J2!#ZSdaXrf!~8l0;Bg4gC=Z0gnO<kN1>l9Tl*-={$RK!@eDQ!_}J#U;=HhJWVqjR%Zkd<%g`4i4@hZwTzQhrDFntZ|WIMjGl((rT+x7kY@@(~|~xCa}P1b$J{_g;NV=<}kN*B)GCJX8tpo%cd7R)%sJnuSHK4B^I!lb)|9i$D^lXJtRYBR0;}%I#jT;X2lxutZqk<z>I9tX|wxH#rkt}%i<nC+w{IGrTJX<^Wl63bQ}}ULBOgG2|O$B%U~DjnqELs`uEGx-t%n`oQ!m8l!>P#9W^XzTdOooR}*iUIsPRGb1{XR<Vzn{*;eBqp1B@j%@bB+A~Hnvm4~|~xl#j*K?J$`EO^QuW70J1OJY^K7;NLCQzEpvxSh*2PBW=7?Kxi~3N-QM2)ip3F1a(sP4-5?a(4-*PJKG+XDqWpFdAGV%;?1RfAQ+MkfFUhC}wLfI6}HQ{Ll0Tg;1!SX_kLjvK_y!mm9~~0a(MPjv&(NlEq4gJ2(8>yjph{(jLipvxCcdBf8lgE?7u7!kQ_J@Y4I6RQ-!c9A7skt-V}&8DeH15ZYB|H>LsQtKjYR-9JRh1du+mt@zB-N&lM%OfW*BjI74wDQs%G3GvcG&P6_+Pd*!TF%hk&R;>WA<NWhAxOcu_x@vwa|FM(Dp6smi*5EKp0DzM6<$@e^B3^5O1oU7j*ezlD%StXfbHB&2PF7#9i7j_xO)$>sp$|%2x=Vx0?XF*Ka7xpG%M0VCyWi$~($|D}!Ljy|V{}%-aqO!IgT4uGNF+Ko716HUm?|q`IP;gP@QGM213^{N05*@cEE+~&7ndSxr%jC58!tjGa?;3_!bCK-<(TCW0_brHTI1&3s}gO5f-fbyjIM3LKFk^M^grJw1HLSK27!RANoS;wpx+uw(S_T9PFT)xMfSJ%9nwANe>+T9=oW*(`qhdWkV4I$ZG3*=o9k;*Y#BC<$97ryRPYs1xHHwU7oLmI_Kk(Y_e9{uiKP!*PH$`FF=eAHhQDRj8a}XTv4exj{Jv2XitL;uDd2;k#8z!pGPoGB8Zqb5^PXfxvnNH3#2j`CN*O0iM*3uP&4NB?n<S{N>n;Z>7t`rwfVpfUEQsgpiXUmW644B%J}|<QPA?j<8_aB_!)qiRvl#R(Cp=U)wB^YC?vd<=kIQ4Bn_B4W-xrH@KA0uIw+=N&b=n+JIpdhb?pUYuSt$8A!UnFLesJ>ibO2ncw($RWkEBGbCBSKK7ahnm^yzgaLc5@i8%0Pb+?gA&=iR1PZAv(3Q<^w(Gv(7?E_xn>6RW9@SAhGh_mc&5QzdAjVaC=HHc7EKE}YLTgsSWQO<m9JKK$xV2Rco9a!k{l4tCRXx2-bJ3BZwPH$Eqkk*ZgXu>@dp>{%g9<U0mY*fir(6gqNd&#3llsB{oY=eXG0u|}lw#nYBNkf)Jdf{L{O+oQwCQDDStvb+2i9h0r{e3{;Iko}mL4L^)(AMaB5c#vzlWL2XL?P23utlHF^=Yx+u@N*=_m%6oGY9Yt_N9n6G(^{Fr{cc)sPt$xZoW1nDwW8mxG%@8@6AHU{To{DY{5HO8z^`UI=ouT;@rK(LH#i^DwDz04vvz*faoW)O+2lJ-?AmnZ&Fz+(lHZvNJMlZn#owKGP4T*QchjCeo85BB>z}%MFu=-?+SO4u+oiEp^@pQqk|##-8gE&??S7h^(rt{%D`rxfaegU`^j$O_-8)L?5Z3V#yE#=5$0blVrcwN|SL7;Ug`-p=eU{FQyI7Xa&brr(iEd<raj7a1lxEU4g(-R;9E#b@teleLk9!({`f`W6p_SKN?p$?ufZ9BP%15s?Q&~)xtifGtKqeFkF#HAA>@U&VJ7*d9V3uoizcH;a@q$Wb@<QV<(;bysb-vAx&Ss<YC<CMBoMtlN8G}u9GbQPo66M#RGh)%F!E4<nIS<<#keYT!%~&>Sz_Ti8pRW9JR^iu%lWi2RvTypHknD5zNc@5gD7|U6r%eHQg4@%2hLahzz5AeD%=oU#K-%WsnS2b);jML@X48YE4?H9H;M~>-H}E+Jxo@q=D{D!Sel>{s(BT=!E;4#{X|5xL)_3%XafM9G1v5cQ!U+PFG9a=`jdBxel}!=vJWI)6v1<meG=3qHueKOGFt4>kZ)z^3LWW`;!xeofwb2%&aP&^Dm#y3iG*edQO4T_mVab-&8xN@aLkmB+e@$T1!pg^4o*_)}B<9>^JSV2j43Cs#GcIo`Gn(jP*K;Zg9(cbihMag=WX*jtBoe`h(|S&37IFmJkO;Uj-NBV5$1*NmU`i<pTypV$$BY5Axb`Lert3IP$s!2t?E=fQum_qJy(XgQ>z_x1nYN<NG)|L}w3Xd|qzv7Sye20gV>rUP$&MTX_MhM<q|Z$yd|ZTAK2&YzH`KTmFw!73eE<agDbne3cH{~9)n9Lg?xV(R1dCd}2^+M@FPdmubPi{cp*(Rxrz@Jn{|dbhNWl(Cq!UD_piz9&N~67-JNecdGFD{b#KJTvxu`ZPEdb+p3p9>)Ey`GmwuJlD3aqPDeKo?UQ<%vF2z!`CG_jV-Ot3$KZzLN2SU7sarO21sGO-<%sL?viYv!zuu4Aw#XDwShxy)^5lM@iyT%cq<xL0NS>qNU~cQH@j>5d#oM6i67YwO4@gv#$*hzW0BsKH*xw#21z+A_Q=YmSEguY`*)&;3<SQW2~zjAq<sc;gbAN$SeJaMwf5#&a5UCDL*Zs~DmFZylakoX1r|f<!RY)i|#smYwqTCP%2rjYJ>nDDz8&T9F^qqSm1K^wiO1iA!&D$O^_jkM?p=v*-4n8Z_`S@*y{S$Fl2*m>Tr&m#tDW82K2M^AqSu%<fl0mcO#|c;T+32BN!lD(9$`jZErlb%#y5xNK(0cmAAw^zOZ*32hg_WSpwGKMe&>hXA}^C@b<iT9k^rr_z+KJjR*F7t_>Urvr4{%PB;;RZ8bw60VSz3M{h%g|oo)(ch-t4JW7ORdYTVbESW(z`fdvwCydWr+qmG>Aw$56IuW3)0@_r4Rpr45EsbrF3YBdTcc3NJcnZLu7BCbR^mqYmU}FxB7}IAPiJju>a}j@=QnL>ohe~ym}^dJ8Q~<--$sotv}(DamE8mCXo(X<s#<bv(~~W?0IkzCqW9ea2-rPJnpn$GMu<m!SJU+BU8i3CQP1hgt4<o4brGCN1nhP4)~A-89N>;<>bFN#nk@j)g?3A}^qr5S>U_K*XP5^(4LWt#(}~V@xHN$!r(}IQA?YwLP5-&|5YR)ucp|gNDVhf?!;xbU;}2ChyLHXhd~By1mV=eeJiF88&Vw-$`aM|C{PokIu8M04JebyTv;c*k#<Pm&o8bEn=h%oB0GNq2wb-5N)J5`=?`4IiRH`#)L6|np9;IkTy6d-h5!ZztRBBh67QWCI8AvrsoGFKItV8O7uDkY+tNZzBocWI>vv;#7yjfzI)2=?8D=`qabCg?^Y3UdvNh@;AftCUmq=B_U*B1mx(?h3VN+MO6I`_ngwa|d=^c|!dy&{Rn8$LVV+MnChUn8y0qeFI_j##FR=(rP0>AGY6(~~ZoHS<q9o@5O3CQ+sejc-}6QNwT^geo%p*QX{aosi9LFESySHnGXwPOsZ-cxP*xNMHC*@(VkqxaO$GE=FHYw4P&$;w)A5;S3iDU-w@>xU@|(94js>GN4%-B2O5Vax9k3+qn$W_Y$G=R;^lPTMbp>g09F*PC;36JURyF+IL0~>V#R>2=z^4R?KRC<*Yt?714OCyZXS*);z6hAImR+hjyg)btrv7Pgu(4p{gqu-Y|DV<kN$uoTw<JHAM?;P}%B+E?w8N852lEG+E!R-dm>ZEjWnL9&(D2dZGE%4vek^W$U(*YzVTf&RceJwDvWBvAga4hwtn_=PU<3q0h}h$M)_>N?71Z-qzD%TALB{{M{zV31Z31u&8%cHIDHMGpz}sHLfZqlm#@UY5}!P;$qdD5RNxanOcV_H1P#{Q_sF{eb!Q!G?XwJ%@qeVOwPS>eu?i0I9Jsi3k8(E#G!|#SB5xf=5{AD^!#_%TEeWI@pSI@mNgqV-aOv>4Q)JoQVRrOoOmj7ZI+QERxet9)YL0XkA$&p9HG_d^nnzCzo~qPs@IY3mWJqZunUwVoKt5dM7f!4?JXg0kA`?C`mH*Q!fa?!W{bE0dw+la0DJp=Kn}kQ2nM(J`Jw0e{_xNI|8O!eFai1b{%L`M`{WD{-VZbV=Vxb_1_l5F0{{a901^NIo`1f>{qwWTc6oqc05AYB0AK-w{2x5Wm;e9(06+i$1G~Hrz#0Aie*y2`|L6&G@Gt|6{5uAJfB(myKmVY>{0ssD000me06_u#WFSA!=lB2gb@||Acwk8Iz&s3r;AR#EKmY)L|3`)gh7Sw?%m!d)48Xu(V8F%z01yBF`v6IR000M113UrY`}yb}zyItQi~;~0z`($MX#RQz=l}S?z`zU)3;}_GfCGn^4a3X<$HQ0W=k9KKj0^z4z!(?+d4N2?13!L#7y!Tw0e~J41NYzn0PuSV0s')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(2223,28746,21));cc=(70522400 if bag>>i&1 else next(rest) for i in range(2223));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-jTQTS!v@00!V+=0kZl#lnacLFi&+f)`khDM3u9YZ=R?BUG{nq5H+0Bk;k+l#m!?g(%vNfenn1Rs#t$WpkS~wroW$a#WT<j?H38E%^IBF8MSZY05BG;p64$bp|_!7!*#T%Hcpun~9S<OZc#7jqYdr_~`cp#~cN`r_`Y#^cN>K-q2&HrzgIRk#mpfRSfX`pdQK*8%!Oe(1<@NO1mj4TX^eq1MQYm$eH_q<4zg!zUuk%P&1vLdH%Zcf(hF=Bp0-t4jf@Tu#1V+A(W^N;BZ|OmMjhIi$&0fU8u6%fVsU7=DV9wFmsW<rD~L^W!O<Z1H~B`3d?k;X}W|OqZMa!>v45b#jZ#pU%yfztH=#_J8@LrkH+FVsLS38tx3wHH_4dmI@dprakV@fy2J$Xqdg1^_;GOm8Wd?A@@_`?XHyz-!)M6F+g$DyP#NFDchoSl+{*jaA`HhGxo|DRpeo4)r$B#SF;k9VrYzquUfU1RZ=f;Q%m=kDhT2*gI{%a_Ig5;~gfT3wz^HW=a?N(8Rh8_1K1KU?GgHP4N(a@@%08h({RH{#yCHGE<&Rt^_NHgCMfL?k*b0g855m+uH@bTN0~>?rbp'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
flip=int.from_bytes(decompress(b85decode(b'c-n<hyKTcT5Pc*Cg#m<!rGgaZ2rN>#G6YYNlJNu?fp#)Lyb*!48NwsDRAs~xDe)N4$t!sOdv^zZY#|%KLKs!=_ugYf4Ks?JRULQ(?c1$eRi{^=5%5N$9^lvp+-n@a5ODPY*Vr@Oqo)If8lN7&P@x3JCc#LG4iS!<P=UgPfo7&ypqI2E%1x9{)BAV<p&W4+>hwC8yMu@suFX42Jk08%oI<i&x^X9FbzNQ=e<Ix}ZQ@aI(u=ZUcU2}xm(^xbKbw@%<A2B-JiR3oav{pq2Ue$vtxMy-8L}%{YOrjH3o-S%&AJoPs<R|;X7s1ZZ;{=dTmbjkpMHVO2nK3QNBjXS?<aE')),'little');ix=dict(zip(G,range(len(G))))
arc0=list(iter_unpack(">hhh",b85decode(b'cg6~%=p!s>eE>h8`eEuseE>6xDeWlgUygZ0D-lc)_dQ@M5V{+)F9QJzeE=`kY&}N#G%NbhdBO&^ET0b}1sf>{DMSgdMU8Di01riOeE|MX`UZUf_f99m4Ov)L8rLqdeE><sV9+0lN|JC#9Vs@}Ki7Q#a8VBs9Qu6#Hx@mnZb&c1DDhlkF%Lwoa}P9uPLoJGW27lKNt9=M^uv&FTT5G*eDyblH@$3IFQF<#XOT0DFiCv?IUp<COiW?rB8*L{WGnMfg8)swPQ-%%R-#p#9vv)BJa_|NI!G$dYw{#dN`6RgEEY$keE>sf5=VN(L}2{{dx%69YKMIQLaS-OV<lJrW)L0_`?fna0(SXxD?n?bFCa$BOe`y4LaBR>M9dLld9y{v{X=;VOQmQ7dE-nFX3Ak0Oc-TkVk1|#XI&~&`4m4*G*CYI5~EA#SvgTpL>pSuQWirJQA;)bM^|1ELO#Aha{qf~znODOd$xB=Q&4d1co0yiamZvAY5lJEDdF|+L3=dKIRg<)O<GiRQ9wnVR&Y`xN%2AIG=xz>I;c#-zGri3dmF#HbEkWDcP~?`aK(4(Q7v(nT)AmwOO#@FXG>RBDM<I%e8MPJJw|aQN#s^QRmMS0R=`$MC+|V~cYz*_E?9#pxB+=qZ;-i&d2n!3d_+`<Xk~o>Qa))GQCw;Ubk0$?X(n|<Q|4wkn9ehv_!E5q|9m_JaOz4(RkKzRHgZ?OSNAYBK$>;08;>Zdg8;LlctLG0wBdM$ZH{_`SOsS7doxw-XO&XoYBqB^Q!8nibB#zVW)qyQtb}H}nGy')))
av={};cnt={}
for k,(i,p) in enumerate(rows[:14]):
 for hj,(j,q0a) in enumerate(rows[:14]):
  r1,s1=max(hj,k),min(hj,k);key=i,j,((p>>max(0,i-j))^(q0a>>max(0,j-i))).bit_length()
  av[key]=av.get(key,0)+sum(z0*z0 for z0 in arc0[r1*(r1+1)//2+s1]);cnt[key]=cnt.get(key,0)+3
ray=dict(zip(G,data(b'c-jrjTS!xJ9KiAKwsTJBtp7Qr5GV=RjbIPKqTB4Hk_rrQ)sy5jdJt@jvfCOObfKuQ9!w%k6Ja1i_E1E0qd+pkgbJn+y@;Wd5NpjHWShVC@O}JzQT3JBU&Ac_7s9!o#A$nmQ`;_?)SP7cE}(insJ{KEnFMO~GWLoA>>X)IufHv6-xQA3gJU1Z=|77zP>-FTkUx>n@^`LP3h@YPbQtyeBkFA<YW^Gk-*u91YLMJw6f4$?Jspt3-J{};rO+C^SZh{E{z?s=h7ah~o#-pa(AQ0)y*Y#ts=~Oo7A;zX)>e+L_F*J%pzn3ipBB-(qUiTZE*36z3~lm-WV?d+6G@hx2w^-qjPa-+t@0<D*TUC*Roo2+q_|XiHNQt6>A`S2(K>Qcj0Z)&{KDtCgMNBY3LDEr>~Xx$=iz%06&}HAF2}yP8T;XC{JGuY4n9UzY(mw2LhU?>+I120+%V=TQx@_sB}Wrw)p4ATaU5?ecBUQcT?^LisARW>CA)n>ih&vY`B$h!3OjNhb7-3sx^GGD;FK&(?h$!Vi+SV{Ub9Nvp);}+384LmiMSQA*d4^P<^F$vBD7c')));ms={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 if b==(d+1)%3:ms[i,j]=ms.get((i,j),0)+(ray[x]+ray[y])**2
pulse=data(b'c-jqAX+TqF7CkQs0i+~=KoCU%0TC@uRir9vM-jzk>Nd5bLfu+iQEL^K!I7v%MPU#t)NQI%>Na$2t0R_5K^;(RRn$~PO@R^+#*hjal8|@${WyQ#UA}kEJ@>FHD;sXbH3;otptHW5#{DVKy*n8SV>(+Z+|bYbDPQkc!{6PC;NE$XuXon)wc}5G9C#U?`{p8YS1}ETrt@JzDKPLi=(5j2lXM9KPWI(5%Fk#R=pY>mL_FC7U3V!v6RX)|a)np(O6a6w_yrZw()5}Z^Y661OkiiPQ*3%@h1Yx!=ya>#`|uGh4+?3yxsTS(hiTW}W_M~Vf8DnOq2b5jKid=9_;9w(%V1ml0jOp^gevYJxpWT#tA^0xSq<IQBKW7)Lo+CbmhIwOdNfqIC!xAfLPoWbif^Ghu^uj`b+p&F((yBZPH*65puqpgn;Xbm=gEWxWabKTg5d1RCaAA`!}gim*?}*Bk81(vCO~!}H>Z+Yrc<u<CEZ;i4ND+fhr`X%0QHeQY)^8s!@Cez<^a0e1qP5?2aB3k%5|c?XFH_m_sO5Oh&pc?rO{AwGp%|f?cryD1K*Kerv-MAi9e9<E`xM<A~0$#@L?=DOG(c5Bu@<IbHhp~+mdL_Os0L@GZEiN*;FJjo$T*NM*JDlS{0;4R$zHOIrA4$ZzQK~6ZJjWm@oKT@{}DdY3wv_27F!sla>oa0n$@}-sBP$d1xCD)Q`-4LLPWUu9_q;j;x%A@#ChjF7iGi7tTgVeKETu4%68(m(EvNP<rX1R4;{;?FGpmM7iQBxlw3l(=kXK2gzZCRC%8)xejHVk<L46I`omi&;WLPIhNLS$&?4wuvzOw^wD1M%5H&2$mi&jQ^MwrU(j^i9V*{)DB{ZyX!PQ<5rwS%XeWGzy+b)+9#m7tBDB|TKCeyXv(t~^H8+_Kt%`DGA9fux@x|;o1T20DzgT~EUR=$tPx{anXMp0%JG4F0@X24MA~0$e-WnOrjvX6lU2v9NR~N!XUklY<J-e2du;Kn51lQ;gpjgX}5rb&+4x{bX8}OXJ7@D`gf->_AyUJZze|Q!8HD5ySvxV%K?MB<Qw`eomf#-W?p_$VKm-RL%95VXOufQ8kCA1xP(E86^fZ+$=S|KENp(Cw@vb>5M6+@0WOLoc7Rh!V`U*FL_=`p)vV;}|Rk~KTUzV4EX29nd<$gD~-ZwlEF2Dlty**CY~Ir$Phs=sD?Mj;ft{tF~_12;-2Cx1YBhJo_IZp!(Dv|}=)a4nrxV=%BhpU-ahhOapVJqz>cteggE@gmaoI$#<KFbPsX8YHc_y{%`+J<(+2XdwP5U(R{VcFj^Knj)b2b};1!KIHH!vS6#oUkR!2W8goFfpZtgVlnFtG2@)oz$zUuegs<spOW7GP!9PwaJE@+Q9!vdn~dv(6xa$WR0EXV2Yw`3dW-y7^k3Ehq!oxBeSnB6zPPxK@_8>Pa>WfYlT=R@JzU9{Fi0Nz#XnepM}j+pg8aULyca^IED-na2dudYOpFF1J1KwENM74XhPTmfG(efSg7UIqaE(o4Q|f-c3<^Qa?lxLi*T8>!Crv;4)3H}*^+P-DNq3=Gn8lao1}G+c3e6#*)8(6JyJv*Ez6V=9MgkvHL9<^0bwnhT6~1s$IQd&pDEg1T0YB>%no~~FoV}3dx;VJo*TB{PP1cu&AtGxO{Pb_qJjX<{zL4h2MetRZ!d=dQx-1GF6I+1WPia~=kn+$zbmq0tc_|RSm)5}78O&Gu8BqT<4<2<Jfr`OwOwFWhzf3tbgz~W!@Oe;%o&iy8S>nU?@L!?v-%VBtFO-_08WRj$_#2??Ar>IK^ljl|qXz-HcYuIAAow7(VeipiE&L~03-_;rM1B@9Zvv1cJYd`B<aRZ=VKw<lj_{z*gdfd-_O6lLxfx`716*5u#qLYQK8047eJ^sm$h48dPr5~14@|KG;pYL*Sh#4#Y&qwlKJ$RG@+cX<N!&pVnImrCo_MpyCU{;1%n`aOnnhNu7dt&fzA{1j`w2R&sc<{rmyYr0$g%n4F7a0837|=6y&)EOe+V#B=;M^|;tJud<>JnaLU)!l@*km)QvMGqVGA7@W5|&rws#M??<P<xI4M0PG$nMLmPp=zAZo?z*Xn?;1@9L{&*$Of#|4nC<v=<TK>PY8a)j{o%mZSEqax2;<Oy#`?+@tn$h(3+;W4~ERm9SPV$t&_nKZ5Z12O?1`T');Jp={}
for d in S:
 to=[x for x in G if x[0]==d and x[1]<=4 and x[2]]
 for k,x in enumerate(to):
  for y in to[:k+1]:Jp[x,y]=Jp[y,x]=Q(next(pulse),10**8)
def vec(d,i,p):return [((d,i,p),1)] if p else [((d,i,k),-1)for k in tags(i) if k]
def pulse0(d,i,j,p,w):
 if max(i,j)>4:return 0
 return sum(a*b*Jp[x,y] for x,a in vec(d,i,p)for y,b in vec(d,j,w))
cp=W[0]/sum(u[:2]);aux={}
ph={x:psi[x[1]]+theta[x] for x in G};pm=max(pm,max(map(abs,ph.values())))
for x,y in GG:
 if ix[y]>ix[x]:continue
 d,i,p=x;b,j,w1=y;z0=d==b
 t0=split(d,i,j,p,w1)
 assert -Q(1,10)<t0<xx<min(Q(1,10),a0_p-Q(17,100))
 r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*ph[y]+(2*rho-xx+rc[y])*ph[x])/2
 v=C*r0-t0+sp if z0 else D*r0+2*sp
 a=0 if z0 else 2
 u0,u1=u[a:a+2];r3,s=ts[a:a+2];m=u0+u1;c0=(u0*r3+u1*s)/m;g0=(r3-s)/m
 r4=pulse0(d,i,j,p,w1) if z0 else 0
 assert abs(r4)<Q(7,100)<a0_p-xx
 t2,t1=u0+v/2,u1-v/2+r4
 if z0:
  h1,k=sorted((ix[x],ix[y]));z1=1-2*(flip>>(k*(k+1)//2+h1)&1);y1=Q(1)
  if i<=3 and j<=3:
   k%=39;t3=arc0[k*(k+1)//2+h1%39];z1=t3[d];key=i,j,((p>>max(0,i-j))^(w1>>max(0,j-i))).bit_length();y1=Q(cnt[key]*z1*z1,av[key])
 else:
  z1=ray[x]+ray[y];y1=Q(z1*z1*3*len(tags(i))*len(tags(j)),ms[i,j] if b==(d+1)%3 else ms[j,i])
 y1*=m/(m+r4)
 w0=(1-2*(z1<0))*g0*isqrt(10**36*y1*u0*u1*t2*t1//1)/10**18
 W0=c0*t2+w0;X0=c0*c0*t2+2*c0*w0+g0*g0*y1*u0*u1*t1+eps4[a]
 assert min(t2,t1)>0 and W0**2<=t2*X0
 r1=4*(W0-u0*r3)-2*c0*r4;r2=(c0*c0-g0*g0*y1*u0*u1)*(t2-t1)+4*c0*w0-u0*r3*r3+u1*s*s
 for x1,y0 in (((x,y),(y,x)) if x!=y else ((x,y),)):
  d,i,p=x1;b,j,w1=y0
  if z0:
   rt[d,i,j,p,w1]=r2
   q[x1,y0]=kt[d,i,j,p,w1]=q2+r1-rho*ph[y0]
   l[x1,y0]=a0_p-xx+t0+r4
  else:
   q[x1,y0]=(q3+r1-2*rho*ph[y0])/2
   assert q1-2*rho*(dp*psi[i]+theta[y0])>2*abs(q[x1,y0])
   l[x1,y0]=g2/2
  a1[x1,y0]=l[x1,y0]*wt[y0]+rho*(x1==y0)
assert all(sum(l[x,y]*wt[y] for y in G)<rho-Q(1,10000) for x in G)
def solve(X,Y,G=G):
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
   b0=Y[i,j];assert abs(v*b0.denominator-z*u*b0.numerator)*10**26<z*u*b0.denominator
 return b
L0=solve(a1,l);Z0=solve(a1,{(x,y):q[y,x] for x,y in GG})
tax=Q(21,20)*rho*sum(wt[x]*theta[x]**2 for x in G)
base_cost={i:tax+Q(1,10**19) for i in I}
vb={};zb={}
for d in S:
 R=[x for x in G if x[0]==d and x[1]<=4];F=list(product(R,repeat=2));P0={(x,y):pulse0(d,x[1],y[1],x[2],y[2])for x,y in F}
 assert max(sum(abs(P0[x,y])*wt[y] for y in R)for x in R)<rho/21
 T0=solve({(x,y):rho*(x==y)-P0[x,y]*wt[y]for x,y in F},P0,R)
 for x,y in F:
  _,i,p=x;_,j,w1=y;r4=P0[x,y];v0=(T0[x,y]+T0[y,x])/2
  aux[d,i,j,p,w1]=cp**2*r4,-rho*v0,2*cp*rho*v0-cp**2*r4
  base_cost[i]+=4*cp**2*wt[y]*v0*r4/(3*len(tags(i)))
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
  return sum(B[d,i,l,p,q]*v+aux.get((d,i,l,p,q),(0,0,0))[Z]*r for d,p,q,v,r in sd[n,m,j])/3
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
   if {i,j}=={1,8}:l0-=s0*h/100
   J[i,j,k]=l0;pmax=max(pmax,abs(l0))
 bnd=pmax/(u0-z)
 assert pm<min(C,D/2) and C+D+3*pm<1
 assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
 for (i,j,k),l0 in J.items():
  def lo(u,v,c):return u*v/c if abs(v)==c else -abs(u)
  b=min(2*cp*pulse0(d,i,j,p,q)+lo(kt[d,i,j,p,q],v,c1)-rho*theta[d,j,q] for d,p,q,v,c1 in sd[i,j,k]) if max(i,j)<8 else -max(abs(kt[d,i,j,p,q])+rho*theta[d,j,q] for d,p,q in pairs(i,j))
  assert u0*(q0-rho*dp*psi[i]+b)+rho*l0>rho*bnd*z
 assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
 assert f_star>h/100 and z>h/7 and z+h+f_star<rho+e and z+h+f_star<3*h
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
   def f(j):return cor[n,m,j] if B is None else cf(B,n,m,j)
   return f(1)/2**(lv+1)+sum(f(tv+2)/2**(tv+2) for tv in range(k,lv))-f(k+1 if k else 0)/2**(k+1)
  M={(n,m):(e/pi[n] if n==m else 0)+Rfn(vb,n,m)-coef(n,m,k)/2**k for n in Idx for m in Idx}
  Z={(n,m):Rfn(zb,n,m)+s0*coef(n,m,k,1)/2**k for n in Idx for m in Idx}
  I7=range(max(k,1),8)
  u7=rho+e
  for n in I7:
   v={j:pi[j]*(Rfn(rt,n,j)-s0*coef(n,j,k,1)/2**k)/u7 for j in I7}
   loss[n]-=2**k*sum(v[i]*v[j]*((u7/pi[i] if i==j else 0)+h*Rfn(None,i,j)+coef(i,j,k)/2**k)for i in I7 for j in I7)
  for nm in M:
   M[nm]=Q(M[nm]*10**17//1,10**17)-pad*(nm[0]==nm[1])
   Z[nm]=Q(Z[nm]*10**17//1,10**17)
  assert all(M[i,j]==M[j,i] for i,j in M)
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
 assert margin>Q(1,10**7)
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
from math import isqrt
def root(i):return isqrt(isqrt(isqrt(1<<(464+i))))
D0=0,3,5
vol=3*U
for sg in (1,-1):
 f=[U]*3
 for n in range(1,75):
  f=[sum(f[i]*(1+root((D0[j]-D0[i])*sg-17*(n>17)))for i in S if i!=j)//U+1 for j in S];sg=-sg
  vol+=sum(f)*(4 if n==74 else 1)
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
def excess(N,a,t,Tm,mean,T,ec,bk,P,rr,A,den):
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
  return up(U*(mom+4*prob)),r
 ry,rm=rem(True),rem(False)
 J=range(N+1);E=();states=[E]+[(x,) for x in range(4)]+[(x,y) for x in range(4) for y in range(4) if x^y>=2]
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    key=n,p>>max(0,n-2),p&3,b,ec[n][i][p]
    v,w=D.get(key,(0,0));D[key]=v+P[n],w+rr[n]+bk[i][(1<<n)|p]
 def setup(i,u,y):
  D={}
  for (n,l,f,b,j),(v,w) in bins[i].items():
   p=u
   for k in range(min(n,2)):
    x=2*(b^k)+(l>>(min(n,2)-1-k)&1)
    if p and p[-1]^x<2:p=p[:-1]+((x^1,) if p[-1]==x else ())
    else:p=p+(x,)
   if n>2:
    x=2*(b^((n-1)&1))+(f&1)
    if n==3:p+=(x,)
    else:p+=((x^2)&2|f>>1,x)
   d=max(0,n-4)+max(0,len(p)-2);key=d,j,p[-2:]
   a0,a1=D.get(key,(0,0));D[key]=a0+v,a1+w
  h,R=ry if y else rm;V=[];r=[0]*38
  for n,w in R:
   d=n+len(u);r[d]+=w*U;V.append((None,d,w))
  if not y:
   h+=up(2*Tm*ry[0]/3)
   for n,w in ry[1]:r[n+len(u)]+=up(2*Tm*w*U/3)
  for (d,j,p),(v,w) in D.items():
   if y:w=v
   r[d]+=3*w*(U-A[j]);r[d+len(p)]+=3*w*A[j]+(0 if y else up(2*Tm*v*U))
   V.append(((j,p),d,3*w))
  return [U*h+sum(r[d]*(d-q) for d in range(q+1,38)) for q in J],V
 def step(r,V):
  for x,d,w in V:r=[a+w*b for a,b in zip(r,F[x][max(0,N-d):])]
  return [-(-x//(3*U)) for x in r]
 F={(i,u):[3*U]*(N+1) for i in S for u in states}
 plan={k:setup(*k,0) for k in F}
 for g in range(17):
  F[None]=list(map(max,zip(*(F[i,E] for i in S))))
  F={k:[v[0]]*N+v for k,v in F.items()}
  if g<16:F={k:step(*v) for k,v in plan.items()}
 return [(Q(A[i],U)*F[i,E][-1]+2*Tm*step(*setup(i,E,1))[N]/3)/(den[i]*U) for i in S]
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
   wt[o,r0]=[int(3*t*u*P[k]*P[l]/U) for u in (a0_p-f+pulse0(j,k,l,o,r0),f)]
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
 gain=g*kappa*t;charge=17
 A=[];den=[];bw=[];mass=[];scale0=[]
 for i in S:
  c0=om-rmass[i]
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(33263,100000)<a0<=b0<Q(33443,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert a0*(1-a0)+2*t/9>Q(44817,100000) and mass[-1]<Q(44878,100000)
  A.append(U-a0*U//1);den.append(a0*(1-a0)+2*t/9)
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr,A,den)
 def ma(m):return [0]*(1<<m) if m<16 else (array('Q',[0])*(1<<m) if m==16 else array('I',[0])*(1<<m))
 W=304;flr=[root(i-W) for i in range(-129,96)]
 slack=vol*(root(-W)+1)//U+1;drift=0
 for n in range(1,K+1):
  drift-=75*sum(tmax*U*(a0_p-xi(j,n-j))*upper_p(j)*upper_p(n-j)for j in range(1,n))
 drift+=75*sum(map(sum,blocks))
 Y=[0]*16;drift0=0
 E=18;pool=[[[array('Q',[0])*(1<<m)for m in range(E+1)]for _ in (0,1)]for _ in S]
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
   fl=1<<(sh+2*k+(k-4)//3-CUT)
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
       if not y:continue
       po[q]+=y
       if n<E and y>=thr:a0.append(q);a1.append(y);a2.append(rvm[q])
      if a0:ri[sg][m]=a0,a1,a2
    rows.append(ri)
   else:
    sv=sh0=0;phi=[0];cs=[i]
    for m in range(N+1):
     if m:
      cs0=cs;cs=[k for j in cs for k in ((j+1)%3,(j+2)%3)]
      phi=[w+(D0[k]-D0[j])*(1 if m%2 else -1) for w,j in zip(phi,cs0) for k in ((j+1)%3,(j+2)%3)]
     if 0<m<=K:
      for p,b in enumerate(T[m][i]):
       w=(1-2*b)*phi[p];Y[m]+=w;drift0+=w*(rr[m]+blocks[i][(1<<m)|p])
     for sg,za in ((1,t0x[m]),(-1,t1x[m])):
      for p,b in enumerate(za):
       if b:
        x=sc*b>>60
        if x:
         v=sg*phi[p]-17*max(m-17,0);sv+=x;r=flr[v+129]
         if x<=r:saved[i]+=x;sh0+=x*(W<<25)
         else:
          saved[i]+=r;k=x.bit_length()-1;y=x<<35>>k;j=(y>>24)-2048
          sh0+=x*(base_k[k]-logs[j]-(dlogs[j]*(y&16777215)>>24)+(v<<25))
    svs[i],shs[i]=sv,sh0
   del t0x,t1x
  del out
  if mid:F.append(rows)
 assert min(Y)>=0
 drift=(drift+drift0+sum(t*Y[n]*P[n]*(Q(4,3)+2*(a0_p-xx)*sum(lower(m)for m in range(16-n,25))) for n in range(1,16)))/U
 H=0;missing=[]
 for i in S:
  sv,sh0=svs[i],shs[i]
  d=U-sv;assert 0<d<U
  missing.append(-(-d*10**12//U))
  slack-=d+saved[i];h0=1+Q(sh0+d*(W<<25),U<<28)+17*tail[i]/8;assert h0>0
  H+=mass[i]*h0

 slack+=Q(14,10000)*(sum(saved)+3*U-sum(svs))
 rate=(H-drift/8+max(0,3*max(mass)*slack/(2*U)))/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
  drift_floor_trillionths=drift*10**12//1,slack_upper_units=-(-slack//1),
  min_pivot_floor_trillionths=pmin*10**12//1,long_margin_floor_trillionths=long_margin*10**12//1,
  min_signed_corr=str(lo), max_signed_corr=str(hi),
  gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
  tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
  rate_ceiling_trillionths=-(-rate*10**12//1))
if __name__=="__main__":
 assert B==Q(".011879427") and xx==Q(".070523384")
 gain,rate,pole_margin,result=verify(NMAX)
 energy=Q("3.8776788208")
 entropy=Q("3.4806646473")
 circuit=Q("0.351830569")
 gamma=Q("0.8976155087")
 eps=Q(1,10**10)
 assert gain>energy and rate<entropy<gamma*energy
 assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
 result.update(
  all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
  pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
  scope="Finite rational inequalities only.")
 print(json.dumps(result, sort_keys=True))
