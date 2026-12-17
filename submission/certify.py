import json
from array import array
import sys
from fractions import Fraction as Q
from itertools import product,accumulate
PHASE="entropy"
if __name__ == "__main__":
 request = json.load(sys.stdin)
 if request not in ({"phase":"geometry"},{"phase":"entropy"}):
  raise ValueError("bad phase")
 PHASE=request["phase"]
if not __debug__:
 raise RuntimeError("Run without -O")
assert __debug__
K=15
NMAX=19
CUT=38
BITS=58
U=1<<BITS
r=Q(".3516059")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (11548976,71928127,111234859,560292775,11624470)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1003988460,983052625,1015782943,967780160)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
CODES=accumulate(data(b'c-nQ8OD}^_5Qe|Hd{s(aingS;NUEhSu|PwbR3sKIi4Y<-bR!apjaXSoY(x+t5-UHz&Oh;QEWJmcFPStfo}BN@oSAvgnQ1-GTl73HCk{lfs0m-Jvu_oHtW{P=Ld3+lD2PW95o6{|hiKzFD<(uqOo<-sBdk}{i;8Y?o{CX%BbJE06iH$t;51*G+U`yd;zaDAa~t0mtFwi~H~Wmy<nkBE=ia7E%;Gx~?P6K%qRH9AA}{vY&k;M1_6l)M?}E`EoT*DrjI;gRyN`3teMl4M8@-d}Jy)9g^`YDu<4-j7hC<xY=~xwUdgGgVQNB0LcM^>S)9WJkxS6Fu(*QYBym<>XedE97ox>)l>-C-4r_o<Cv9HEor*@$2O&sxk%$XVDbJ*X-lUO6JjK9SEo?&<XXW}C04SLhbY)7!=n(mq9UVDGMTeaza!3@8MVdnJQ)W28iPpuc`ta5~gv~D$e{rg5`YT4goFy~n_3qenv-VL<bIG=MBW;11GH}Ov&I?aDWp0}C)0THw+`T'))
fs=data(b'c-lRTT}V>_7>1uC*tU{2Dr~uvCnYNSfw0CzFeoUZWGWaV+Z-Vhh$0OvQ|cncfk=cH{eXE>7Yi&QQ78FxB0*4!E=;YoTxB@1jEEB2zC7omtB>z}-uFq|KASI-&l;0~w~OZ0UBeP;=u)(wZL-sU%g7|$QDtO!g0Ce$cT6_sO)2(GS8z;g1|v67YUXQQ(!%|y*Sh3^>ZCVy7R&Y?<HzFv&alJ9@#_O@SlA)a{3$9sMva}xGDp7P_QvE}Ym|typ7p2vcr~Zt=E?LtMa~thnN5_24^ifR#M6u*A=h(`&e>Uaso3-c%I!GP+f1&?hyVMKHiqTpd8+<SaCLJTqkDJZyYLaqq|Uj#bXrQ5hz4S`j_Vxp4WVqkh*I~S(<QTL?E|vX+avN~LXw{gQEIXzQD3>{46|opj2lC*C<tcbtKLs_-#G2}2C-GV!GE`#J8CD7m%dV*?ZMiuQglG!e!(^#-gMJ&u$IH(A;qh+r7liRxecplMn28#mf!CplAQOEqE^W2zPQM0Onx=nWH~Y@fAo_gCoaR8A0nMK{{V3V#nJ')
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
sk=data(b'c-jriO(=r_9Khk<W}DZ9nOIroBjlsCq<kbIPBJI+aglIP3Xw4*Cxx7}gPK}7DF-4hYLs?aA`}jqgGebCYz*(8>r)S<*%66PMH%cGmXE*&wcWcCyIPf4*Cw9g6_nL6oTr}{7uw}LxQJ!8ACtX9zN$lD{bqhR3w#b-g(ISd?<C%+!8SUHZaj?k%nONrl)NqZx{hE}*U<LN{+pe#@&E>BCvDx;7+-7T$F+y`*-v`WCHkma<mFb><3;rM6_^SK;QSHNPEhh&QQR5mIz1Bq?Uk5qUgZ6NrVk61+shOmr_eB+i{`fl!`wJ^p?Z=NZlJ&*pXLZ<j#M%yF3{EZ;Amgs4@;Efm`U0>6xCNHs`m|&*CqONk4YayJM@2_T+rMHDPhpe`~iLHc-#');skew={}
for i in range(2,8):
 for j in range(1,i):
  v=[next(sk) for k in range(j+1)];skew[i,j]=v;skew[j,i]=[-x for x in v]
def coef(n,m,k,r=0):
 if min(n,m)==1 and max(n,m) in (8,12,13,14,15) and not k:return -h*(1+r*((n>m)-(n<m)))/(50 if max(n,m) in (12,13) else 200)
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
scales=list(map(Q,".999111 .9955334 .9935274 .9923469 .9915466 .990898 .990477 .9898883 .9895086 .9890923".split()))
def scale(n):
 return scales[min(n,len(scales))-1]
def base(n):
 return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
 return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
 return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99753678503")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,939213,1909130,2872190,7352819,9647010,10844536,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,3,3,3,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jFE4)E~^yY@zvE-bIHpb(_srH;O=FKuO-txHa7Bb!BTkz^i?tJGzDYu`;oD+>YPSO+IZQu+uY)0$qOq%+4Osj2EVcxq-_T4Q*r_?+szOMRnLm0!?W{L9UqTD@GFZQ0UNex*C~=pU#M{I-f_X%jf4x&RQ*{N6F3@r+M_a46xy-NX(NPj;~PjGMKNGAu~LT}ir4Rcb=-Q5(8)V9x~B7!5A3BZ!cyVQk#S7VgBC7Dde8#&bDz!snX5N&miRsp6!f))Nl2u0ELbbnIuOh-}J%N><Y}=5`TCqh2+Q$nrQ5jhan1e`&bCPHvfeL&y7mm&J6yE1v#*FM!U2f_dmT6+yu#g?;&K0{t^f$O>OvB$_MqE+O}mMWs@aG~|P(rHw0fW{Ha8ZSyBT#GwvmFtdD#W9s`V++-8iBg{FXYRrU2NS?B=_hi>9Kyhdwmp^5ZMo`RpMxAMFO1EPToOEhrR+l#uxn`-xbtXNhE97BDo;;x!WnzWbCU~j7$k;AU;WX*br(I0tmS`peON4oy7@n{GJy$XmH>YI`&1L5ZS4Ur&{(#V`6(Gd#?HLwBxAoHFc>5qL7<AFZ8eLLYsZi%;|C@J<PU9Lw*)JAwd2b|lTO*~*2?rQcMKPWlUvp}0%wvB;=H%74tB*r0OvB<EO04Gez&y2l9lpD#=$Rmr2i8@;8JcN7^I++Q2vjkZnB0XejaNZFLUh^4r_;&j!)}HmHMHv0pcWi|o@TcW_skbfPsM-sGI;adm7aRs1_@vg5?)-eLymLmRd{gTj0HOdtUp<4MaNEe`1UEv%k}XkuIx#s8QnA?=}VVMaCv>T%k8cST5vgGe00}){Lh+N@Q*k)KGIBXir8*Fm0=Kf!7b?ohepD>HQTcVMQleb`$Jw4D+S<aD!M=h(e|Z-NX!EA<C19as|y2V=ta(2SrXVthL+s39HFsc72R80eA~5RO|Xzf<hN0k&A2DogFZfo`{clP#gAanFcpa`^pW%&G|5~aTW|@>8O{j4*8bzVN4+oSX^Q;<(0CtOu|rY_S+ni0kK8kefvT4CCegU=%Reff$q=^&dbT3-(Rv=yu()36oEXCTUF(U?8sMg<EM<__?7G88)oX*RaV<XliPH96lZ1sl5Of$}kNT!p0~SL@Jo-L!$KozRIWVr{i(u(PB<oX0UQk;3Lz1GqthgMgUoY7<4z93>vLm0aD1DYU%WS(?_`?cKIJ|1aZ!xl$4XluM%wy2BobgcOZ-*oIx<|4eKP`@iZEK^id|oZo`e2t5AUM?>*JyD>=Z<3&xniHqWTWKg2pYO|`NPZ6&;fF)+lz*0iuDq(m$(}|Tz4SP)X7VuE;gDTEsbcqR|N=YAiE7+*C`ZEPvmif4wuSuyOm0bZ!b$hU?%R%7fcn=Q(_{8hZ|T(*(Su`x^q0X605KIHFrO>`}3(d9O*Ub$umxHIonOn-n7d=Cjv#F-1zajMyXyl#1VnZv1Elakn9;pVAG9AQ0d8=KBL*Hq0m7qp5tR~#Tt{#7fx96LY_r-3M$kCZjTQkMS~Hp%J1-4c22j+@@IL<L-t}|H2yKDf4xiL;z6$Ikyea1wTF#rvujdwo(??s!OW8yUh3Bju!kS*AEvC&O=@Qg^|@)iKTYtua`)2q){B0$(8rZrOe*c+aAFfr@Y?y;60OyiZSwyI^LoB8+hWG&1NwHJ(|49`&)X!yS|3|HhiSc=PMq1jveR-~^C4$`CwUmV^RDT>H%_klbH~$ru30^E_fJL`8B!ZsswUfXwkp1`^lcJE=-wl3RHwIi)rIy_)fpvh%2Q4+#W9|Xri0t3X<Y&u-Xb?=Dxw(Vss{ARKbA`Tg-lSiYJ^X++0mD464}|;TJe!B%#dy~2ofm~T1L>NFGJ&zTJfiol3a1`V^BX%Q1^5)y6e5mj;`<<N02#4_2#N;DU$V=E3Ie*!ht3qfV%yK`a5TA<38*X&2FnRWu_i5Nle~ITxJ?$va3$F*|FKo)P7|EbbQl{##|#XX|9H3y)!~wo!&NjdUW_Ld!)x9`(ttwPRRMI2F+L&Wlb~n-;PS$I`GnMqLvm-^?cGDj;~Ym_DKGo%_zNTwx>-2d4k*1dWMr3w7vVJ%Zyj?%0SxY-kE$1%;Bwdoo3U6r4KwK_u$;t2siLK2f1&p$SZBIWgj{mBRJ*8PfpD>#BiF<{*ewashNPLXeoF>AX3Ie7D;ism#on6;yveyc`NoUVAbZ2#4=U(!v}^H_NZ;`MbxNJ%tN?huca2cBG*~In0ph2r-4R_YTU_MrzMOzGTNhI^&e<qXZH{3tQvS(SnD|`Y1`YJ+l<GA^x2`2@{ERM&E-aOT?|_8l=9=x7v*r%t9`t)eWu?wSTP!JNzB5|K$~&_7V_z5m<=>-1;KrZMIlR$UN89ZfHs#N#J{xNX9?LPK^?uH>ehAu^SHC5)Lk8O=<stk)LF)f(sEXkyRY<to3Xcq#Nkx?7*|;_!+>7X`~>uw>7=iVkc#KZjkMR=s4T`BL<X;*0H38gT`o@Cfj>H{?WCyG#&v*^YgfS|c9|vfO(V*^FR=Stjwm$cb69`jSE0!mA;~m?Xi^p0zm%P{ce7`II>Tm4%$!)5Mu3;s0dr-b94I;Fk<P`rOA%Jk9tPr_Rcf!MSmg?H86bfVa|ouEGTBL%2kzp3gI~)B4_I`$68lD0BeJy`8A=U&)sfZAb_DF@t7msPjjYh$DjQ3b42QQ0?7w|yp}h{~Df|5~!-)u%54{+G0v){Fo-{QEP3#2iE7<np=k8_ESA}hd*`Oe7kwHou2&vs7HHEQ^+l<c~VpC~7Sy#>)=y}-AV@`y+PC?aU6hF=5v&$2h>Zou?h8nu3736Z$zFwrr^%*g!gZ)JwX>hAjBl>h&)E_>Ynk=y?ZSHviSjW-+&Pq0X{?o%oo(5h-ChvImU2!u5UY+vwszzfUBO3E!eF+(z%IH$p_FiusHPnFAS8k<T^%AkEolQ=#>9<!6jM*;#(~q8=*R)|RqWCP6l~*U>#N4pp7mMWuen)Fkkymv3QkCbJ(>UV#dW+QHZkw59D3>a!T?>ZQ(h|W%mS9k}cpjQN^xMIt^!&=MX&+{Euk~0LyHQr1rL?r~ry%_|;pu{FKmB@hdeb4UnAc(g`5ooibkNImY8dB`>|NC<PN^`N$5!G-_H4H+y0V0Ll}~47ma4UG=;t?WX`LxyX_#wHYZ>7r(%(jnF0^X7pq1SN>S&1*M5<bHY}1o1w*alvHK>)10SM4&W}oH@QAUJ6g;&$`>RqQ^{ZY^9$*WEpnspJJNd)Y5^`QTjwLG-w=LB;{Rk}K?(P##YE3#d;r0jhsQ{~|cJis~NY16L0oKADK!K4W-J0t1Y4@rS~Z~f1xhJqdQ!4;lCOwc)I9Ez%KGrT#)+pcc2<7GJ9v>dK!<=&q*bQy@3(dx#B=dPUvbW>PS<i@j&pad-THJn#G-v`)tKEyz{Pj1!-Zp80aqA!$}dn_$7rBRzY48gW&^(#U(*Im1~j=U)Hqf)%kwf2Cx%0a4B;Y>SyVjomL;Tkc`U*F42=gfI6o4uJu;>#4yopJQxS%`(ZoTA*TPe{QUNn4g|46qQjBn_$-x(m3;S*1GyQ4*}l*S;i0u7n3~pzR>t=@d>l+40`~)c)S0`4>QuD28O@a>X=nMZlV0P17IloSAgtubO$>^B`xLGL0})YkJPPJ{y4aAyJp+y*V*V?1pP`d65jswT@2eb$;7x!#iBkNX~MDz<J#*$2CSdax(gLr1Kn4KVr>q2w=EE|GN48#iD7L;aPE6l>*4w5_KZ0yl=K{-N<I2xRno@wQAEU*lMp76?Q^eath0l;m|ie)4DK^R3gr|_e!d&wqsNGEn)N6u8YNG-_{0hvE^$}{#kqsJGCdXsYB`tdd61NEmWWO@q@Y_CY&88r8PwhZBW_jhAv&#vl$agd!%1IZQfg^>@7Hm(H?S&k$R!|)eelV1!e2Dmk=1g7*1Pua<uj}f3dsm{fF=DK<6w6J)zIdLD{jdl*3ryO5WDfVp^LK^lRLv$O(Yd%bZPjRW*+B3p1?=p*5~5CX@v<rD-JgP2ytunh=gRPMKPVDKzl~dsEN8Z++HMUAELP8qF04HB8REa(;>L2sl^O918`K|D>UZrdNhIXy$e&GxYp-*IL4?o$++;_m(DJxZXV8`weY8dr}Jf_*{4@a&4B8BUUe3e$><}Oq<xja`B<n==6aUZM-VrSgO~N?v{q=a;Ioi!*Ww+C5Q?eBgHFA&n|L$%`&5R%$@RW5e9*?0DFIb{s4RXeE<%>3<w6d_xYjc`Tp?F{Qqz=Ffal6`Tl8vf&1hP58e+m{pV+Am<9#_0|Nj90{{{L0G@xo!~OHK%yxNzU;r=xFaTfygZy7S$Cv;B002M$00X<c55O7y{(k}Q-~Z?dbMP<&jQleOe}DhSpFjVg!2ApX0ssII7yv;5{A3_M&*$g=^mX~*WO!&u@W4C_f#7Bq20#D+fB#2@2Zj#}0L%tpW(>f<U|_(;000mF|N8(*fB*moPXjyw;rsdMAHV<X7>ob_9KgW9erWz$2Iv3yz`(!^3=9E*fq(;tm<_|s0ms8v=jZNjd5jDIz`z(70QrDCzym*iei#723;}>14+Hn$007-y92W')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(2223,28788,21));cc=(71927100 if bag>>i&1 else next(rest) for i in range(2223));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-jTQTS!v@00!W{+InbWY%R<YW0~QYdvP!@t7UX(+A`>3sdKIr!*B&bzF0&ox)4+<QZpjQDB41bi8Zw7vh`rtP8*5Z;t;vSXr^t`96|hjAIA^d*{gU=>HQQtjTycS&2dc9!&cf0yJw00witZ{5<{CNIFjGVyNgkJE0u6~dT`3#%E7u<3}#LISh1erqt6+?6@a0<3HAr4u_Mw!zdT2;NyTn<u`BJyYDWaezRRFewsNd0$4l83F4tBwJ^B?ZivMvqvzbXvoO3e`FzrpjS|gytP>su)XRx^+VVk84O(U~#=A}{8C-TMF4KP004f!D#)(*%}=xT(J9fI)7iMHAjoXfY;nUgqKIF41SomlC+f&<qZaWJERwQmco$CF%WnW99I*<w4t)rV2_Lk{&i17l_fgvoxC>^TADPc3IH@1VVy!A9LvCUt*NF@2NbzT1qqZKYqgfFnKS9KHIMv4ojo>H@`UzqzDOa8cAEAXOsJV5AV-&tTCIqhCHS>hp4@+rz}`3HX}bcql}mJ*j6#e}=A5nCHVaoG-Az?AO5jW&rJ_(@^ia1DSAxDZ?j}-48>(y&a1AWysbvBkyxP|K#rd2ZBZG{Q'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
flip=int.from_bytes(decompress(b85decode(b'c-n<hyKTcT5Pc*Cg#m<!rGgaZ2rN>#G6YYNlJNu?fp#)Lyb*!48NwsDRAs~xDe)N4$t!sOdv^zZY#|%KLKs!=_ugYf4Ks?JRULQ(?c1$eRi{^=5%5N$9^lvp+-n@a5ODPY*Vr@Oqo)If8lN7&P@x3JCc#LG4iS!<P=UgPfo7&ypqI2E%1x9{)BAV<p&W4+>hwC8yMu@suFX42Jk08%oI<i&x^X9FbzNQ=e<Ix}ZQ@aI(u=ZUcU2}xm(^xbKbw@%<A2B-JiR3oav{pq2Ue$vtxMy-8L}%{YOrjH3o-S%&AJoPs<R|;X7s1ZZ;{=dTmbjkpMHVO2nK3QNBjXS?<aE')),'little');ix=dict(zip(G,range(len(G))))
arc0=list(iter_unpack(">hhh",b85decode(b'c5?^o<S{A@eE>Xs`e*04eE>6xDeWlgUygZ0EO1N__dQ@M5V{+)F9QRpeE=`kWY#t7Fq-<%dBO&^ET0b}21O|dDMSgdMU8Di2v$XIeE|MX`UZUf?yo1p4Ov)L8rLqdeE><sV9*f8Nw0866rVE}G!1<Ka8VBsKI?q|Hx@mnZb&c1DDh7zE{QtWa}PmxPLn;@O;8tHJ_JW8{y30uTT5G*eDyblH@$3IFQF<#SiUf8DPVm7M0zXSJ2Ol58qPdIO}O?bg8(pCF#Cf5R-#p#9vv)BJa_|NI!G$dYw{#dN`5rbCB`%PeE>8~4lY@TH4go+dx%69YKMIQLaS-OV<lJrW)L0_`?fna0(SXxD?n?bFCa$BHpe9^Fz<ZDHDL{XSt>Ro{or{IOQmQ7dE-nFX39KaFH%1ZVk1|#XI&~&`4m4*G*CYI5~DihMLI(;G}lIXL>@VKMW-g>M^|1ELO#Aha{qf~znODOd$xB=Q&4d1co0yiamZvAY5lJEDdF|+L3=dKIRg<)JOn|9LZvnXLlHxwKU+9^BHvL#I;cVMzGri3dmF#HbEkWDcP~?`aK(4(Q7v(nIjKR5F92e9XG>RBDM<I%e8MPJJw|aQIaNaJOzbkMLr+YzC+|)9cYzu%F)M=rxB+=qZ;-i&d2n!3d_+`<Xk~o>Qa))GQCw;Ubk0$?X(n|<Q|4wkn9ehv-co%4|9m_JaOyduLVisjA#_9+O=d7QOeb}(7o98Wl;yLcctLG0wBdM$ZH{_`SOsS7doxw-XO&XoYBqB^Q!8nibB!$FKYGGEtb}H}nGy')))
av={};cnt={}
for k,(i,p) in enumerate(rows[:14]):
 for hj,(j,q0a) in enumerate(rows[:14]):
  r1,s1=max(hj,k),min(hj,k);key=i,j,((p>>max(0,i-j))^(q0a>>max(0,j-i))).bit_length()
  av[key]=av.get(key,0)+sum(z0*z0 for z0 in arc0[r1*(r1+1)//2+s1]);cnt[key]=cnt.get(key,0)+3
ray=dict(zip(G,data(b'c-jrjTS!xJ9KiAKwsTJBtp7Qr5GV=RjbIPKqTB4Hk_rrQ)sy5jdJt@jvfCOObfKuQ9!w%k6Ja1i_E1E0qd+pkgbJn+y@;Wd5NpjHWShVC@O}JzQT3JBU&Ac_7s9!o#A$nmQ`;_?)SP7cE}(insJ{KEnFMO~GWLoA>>X)IufHv6-xQA3gJU1Z=|77zP>-FTkUx>n@^`LP3h@YPbQtyeBkFA<YW^Gk-*u91YLMJw6f4$?Jspt3-J{};rO+C^SZh{E{z?s=h7ah~o#-pa(AQ0)y*Y#ts=~Oo7A;zX)>e+L_F*J%pzn3ipBB-(qUiTZE*36z3~lm-WV?d+6G@hx2w^-qjPa-+t@0<D*TUC*Roo2+q_|XiHNQt6>A`S2(K>Qcj0Z)&{KDtCgMNBY3LDEr>~Xx$=iz%06&}HAF2}yP8T;XC{JGuY4n9UzY(mw2LhU?>+I120+%V=TQx@_sB}Wrw)p4ATaU5?ecBUQcT?^LisARW>CA)n>ih&vY`B$h!3OjNhb7-3sx^GGD;FK&(?h$!Vi+SV{Ub9Nvp);}+384LmiMSQA*d4^P<^F$vBD7c')));ms={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 if b==(d+1)%3:ms[i,j]=ms.get((i,j),0)+(ray[x]+ray[y])**2
pulse=data(b'c-jqBX;f6_60AFOFRRQbBFl&Z3Pw@!Bq}OlF^Z^Yaui&N3&-ag1>+LjFi$Z#iYH=J;udk&=aT5j^GVPsC~9ztD}sPQL<kDXFu(wFXYNeB`=kGLRrl9lbv5OL5pX)a7y$u^<k`PjX*~m<ZeKtwJ4{ot3xe84@WTREHoKfgS7irVFYl(ge-q0MdGPpQIs#LYS^o4JmKE0m{c7QpbsoCexd_O7%!=siEML%@v}w?%Vm*A6Yit|;fK?B#z^nHj7$Qs2t;cDa-nP?ZY^K~8$2PxHth#;{UH1-#At4)HC1o@{KS9&IAK0<(AgvjHQAr)fveiQolKdz9vW7w*8^Wff&1{O@4RLY_#K>%NekKfe2T?Huz-v?^JX=Gd>pzsHO@nCK7zT0IafrWNAw!!;%_WG(R>99Tjpmd<w#^8Kw*DfOeF;=H{K;n9cD8u_#r7Mu?1(5LM`yw1>RM>qj5J3T()^(s8hHdnmOv7h(009!w&%})#Q+}Ng)lgdd_M#(rW$BV@6a3{L$kdW!kC?qB7-5t%%x3POT}|EaPAHS?`;smW{?lptGF(#5<Z0xahaCofwXmLfcuytpuh(xR47M`r99OE6vvXk!~zS3kqKHd(StlTgs)1MLI^!T%c>)^4G2)N(}0_AfIGV=k4&LF^CVF61OoN}OWu%^U#R#ha>BPNzAOLPR|4UP58F!f*j{lJdZ%hQg<peH#P@Uzo<PUApP>1>4%+cUfgS<mt_pH@3%P8p8Zl&15=O<u^VNJk`c2G6uSX_6ON(I5{*kOXnU3D3C+NLS58e7@=wkVij>3F0%|@=xfxs9Dwkilk#pIRS5U2N~eN{4T8GV7{_h>#D&5jjw=*WM>cX~U*4*8*TmO7uH1MuH@h40divhJ`eM6a9B#1_C%)tQyyC-`#VckmoMl8(3}i1E?r<+qKmUZ%40OgTDFpF^8oq@&26mYh1)Cq}||UL(2<^Jd%S6k1mMQ&x4WIr*4!nT{1-On@OY0UwVDqj}3W?3i_qmi%N$880Dj&!A<=71k7IBJi0Hd^KOw9NwRDmte~GJHg}2dC(32542m)(sI+8Zw@X)z`I;@KX-!WL>I~vKc-yz7#`EkK{v$$X_X9(&4GYxogm%|r;_-T)-hkwY90b1)epj@9B8)-(B@tzYtNJK0!fPl-s7y$Z2p9ba*@^#?zBa_0_is3ZXC2PBOr=1f$%6G>IP{J2Be=^uwpObdd9Q5yqK?d7NP&|D`-1<gNpw~Ryo(RGVU<t_ctgTZ$a2H4nl~Y_PbH&w`o30e%%kB6VdRVk;0DJThMe;HTB;JNXeri{eA&LVIzdAgUAhM$;>eFpHG3<Lu~ANiVaQGYIy}+7Heo}-cDA<0Hc~AWp04<A{0VW8H8yckr&jsGnAZ?0xVN^VN^I9%FnR9We=p<Ezr)*r#w(k{wR`fmqN-`AXUtT@Krp7rD^1~`{W}}a&Zl?X1~he5A?aq`qj~F-?0Ny+&zf@n@zd5I+L9n)jocP^nH%n!)FjOtPnP>CI6@)p9YbOW&ta^0n77&F=0U8Had*a<m|<?A1b5m^Or!!0JipA0Ov6^eB1njmeBDS?z^8IDbL{T`-b%;4$84{5Eoc!ovrSpWgVNv2c-QLbbD2uE?G<YX%$@kI%o_EqQf9Tw?hM`K7FAr^n#?Zv-+SPf}<|OpsA#B(Qz8Hl4-1tgsXKqoV^F~^`$fDi#+)DI78!<IvO)h(3p1`UQXBG>evjY0@WkK3Mrd3e49R*j!*n)-_t;Qt^r=T%i(1YWJ|^*I8EIHeQ+u*rR}UMen^KkkB(Her<||g`MdyKeM8ysFHg3HyoOHoGHuQPwj@o3QxEky<D97+$fL5?4aie<c)mNNkQzt@tw3P5$~%pYqxo#jO^5qdMa>^U#nep2ycw_?fu?qd-*tx6-2{yN3Gkc*{gWzSVKQ4wC&BeWEA5{xqFsBA3YP$F6M?t=AZ|SZDOmmMcq<U{3*a#flD>iML66~oe>Kg=3LqvWs(0X5h$jiR$G72D=*`CP4!$2AMV?L|3s;f1_L41i5Yms);{1ntqoUb5M~3+72BbbgkUqK(_pkTBeb#ZlUs%cd0`(T1QoXoP_12p%s*Y6Mnbwg1?nTGDZ0HO}*_`zhn5XLalKQ?})kl`kq<PzFxOq9l?YCsI__>Nbpw_MiE~WvORn5H$Ay@8)W}=O@!{0*JcOjq*gz))F2$R#<vL=EpH&fwu)dKgKYVH%&LsgIA?FlN!M&N?V`OrbuE&V^os1-W');Jp={}
for d in S:
 to=[x for x in G if x[0]==d and x[1]<=4 and x[2]]
 for k,x in enumerate(to):
  for y in to[:k+1]:Jp[x,y]=Jp[y,x]=Q(next(pulse),10**8)
def vec(d,i,p):return [((d,i,p),1)] if p else [((d,i,k),-1)for k in tags(i) if k]
def pulse0(d,i,j,p,w):
 if max(i,j)>4:return 0
 return sum(a*b*Jp[x,y] for x,a in vec(d,i,p)for y,b in vec(d,j,w))
if PHASE=="geometry":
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
 def solve(X,*Y,G=G):
  u=10**34;n=len(G)
  a=[[M[i,j]*u//1 for M in(X,)+Y for j in G]for i in G]
  for i,r in enumerate(a):
   r[:]=[x*u//r[i] for x in r]
   for s in a:
    if s is not r:f=s[i];s[:]=[x-y*f//u for x,y in zip(s,r)]
  from math import lcm,sumprod
  C=list(zip(*a))[n:]
  for i in G:
   z=lcm(*(X[i,j].denominator for j in G))
   w=[int(X[i,j]*z)for j in G]
   for c,(M,j) in zip(C,product(Y,G)):
    b0=M[i,j];assert abs(sumprod(w,c)*b0.denominator-z*u*b0.numerator)*10**26<z*u*b0.denominator
  return [{(i,j):Q(c[k],u)for k,i in enumerate(G)for j,c in zip(G,C[h:h+n])}for h in range(0,len(C),n)]
 L0,Z0=solve(a1,l,{(x,y):q[y,x] for x,y in GG})
 tax=Q(21,20)*rho*sum(wt[x]*theta[x]**2 for x in G)
 base_cost={i:tax+Q(1,10**19) for i in I}
 vb={};zb={}
 for d in S:
  R=[x for x in G if x[0]==d and x[1]<=4];F=list(product(R,repeat=2));P0={(x,y):pulse0(d,x[1],y[1],x[2],y[2])for x,y in F}
  assert max(sum(abs(P0[x,y])*wt[y] for y in R)for x in R)<rho/21
  T0,=solve({(x,y):rho*(x==y)-P0[x,y]*wt[y]for x,y in F},P0,G=R)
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
   if {i,j}=={1,8}:l0-=s0*h/25
   J[i,j,k]=l0;pmax=max(pmax,abs(l0))
 bnd=pmax/(u0-z)
 assert pm<min(C,D/2) and C+D+3*pm<1
 assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
 for (i,j,k),l0 in J.items():
  def lo(u,v,c):return u*v/c if abs(v)==c else -abs(u)
  b=min(2*cp*pulse0(d,i,j,p,q)+lo(kt[d,i,j,p,q],v,c1)-rho*theta[d,j,q] for d,p,q,v,c1 in sd[i,j,k]) if max(i,j)<8 else -max(abs(kt[d,i,j,p,q])+rho*theta[d,j,q] for d,p,q in pairs(i,j))
  assert u0*(q0-rho*dp*psi[i]+b)+rho*l0>rho*bnd*z
 assert min(z+h*v+extra(n,m,j) for (n,m,j),v in cor.items())>0
 assert f_star>h/50 and z>h/7 and z+h+f_star<rho+e and z+h+f_star<3*h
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
 cs={};sd={}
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
      if PHASE>"f":a=Q(s,1<<(n+m));sd.setdefault((n,m,j),[]).append((i,p,q,a,Q(w,1<<(n+m))))
      cs[n,m,j]=cs.get((n,m,j),0)+s
   x=mat(0);emit(0,x)
   for k in range(hh):y=mat(k+1);emit(k+2,x,y);x=y
   emit(1,x)
 corr={k:Q(v,3<<(k[0]+k[1])) for k,v in cs.items()}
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
OFFM=[39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 39, 43, 43, 43]
OFFP=[39, 39, 39, 39, 39, 39, 39, 43, 39, 39, 39, 39, 43, 43, 39, 39]
def verify(N,logs=logs,base_k=base_k,dlogs=dlogs):
 T,rev=tables()
 a,t,tmax,mean,lo,hi,corr,sd=single_weights(T)
 t=Q((t*U)//1,U);tmax=Q(-((-tmax*U)//1),U);a=[Q((x*U)//1,U) for x in a];mean=Q(-((-mean*U)//1),U)
 gain=g*kappa*t;charge=17
 R=dict(min_signed_corr=str(lo),max_signed_corr=str(hi),gain_floor_trillionths=gain*10**12//1,t_floor_trillionths=t*10**12//1)
 if PHASE=="geometry":
  pm,pmin,lm=check_pole(corr,sd)
  R.update(min_pivot_floor_trillionths=pmin*10**12//1,long_margin_floor_trillionths=lm*10**12//1)
  return gain,None,pm,R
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
   fl=1<<(sh+2*k+(k-4)//3-(OFFM if mid else OFFP)[k])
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
 R.update(drift_floor_trillionths=drift*10**12//1,slack_upper_units=-(-slack//1),
  tail_ceiling_trillionths=-(-tail*10**12//1),missing_mass_ceilings_trillionths=missing,
  rate_ceiling_trillionths=-(-rate*10**12//1))
 return gain,rate,None,R
if __name__=="__main__":
 assert B==Q(".011548976") and xx==Q(".071928127")
 gain,rate,pole_margin,result=verify(NMAX)
 energy=Q("3.8776941208")
 entropy=Q("3.48066788")
 circuit=Q(".3518311")
 gamma=Q(".897612801")
 eps=Q(1,10**10)
 assert gain>energy and entropy<gamma*energy
 assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
 if rate:assert rate<entropy
 else:result.update(pole_margin_floor_trillionths=pole_margin*10**12//1,flip_count=len(FLIP))
 result.update(phase=PHASE,all_passed=True,certified_c=str(circuit),certified_gamma=str(gamma),
  scope="Finite rational inequalities; both phases required.")
 print(json.dumps(result,sort_keys=True))
