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
CUT=39                  # pruning only
BITS=58
U=1<<BITS
r=Q(".3516022")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (12359799,69391562,109382589,561830508,12409876)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1003461402,983266784,1015179950,967460865)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
CODES=accumulate(data(b'c-nQ8OD}^_5Qe|Hd{s(aingS;NUEhSu|PwbR3sKIi4Y<-bR!apjaXSoY(x+t5-UHz&Oh;QEWJmcFPStfo}BN@oSAvgnQ1-GTl73HCk{lfs0m-Jvu_oHtW{P=Ld3+lD2PW95o6{|hiKzFD<(uqOo<-sBdk}{i;8Y?o{CX%BbJE06iH$t;51*G+U`yd;zaDAa~t0mtFwi~H~Wmy<nkBE=ia7E%;Gx~?P6K%qRH9AA}{vY&k;M1_6l)M?}E`EoT*DrjI;gRyN`3teMl4M8@-d}Jy)9g^`YDu<4-j7hC<xY=~xwUdgGgVQNB0LcM^>S)9WJkxS6Fu(*QYBym<>XedE97ox>)l>-C-4r_o<Cv9HEor*@$2O&sxk%$XVDbJ*X-lUO6JjK9SEo?&<XXW}C04SLhbY)7!=n(mq9UVDGMTeaza!3@8MVdnJQ)W28iPpuc`ta5~gv~D$e{rg5`YT4goFy~n_3qenv-VL<bIG=MBW;11GH}Ov&I?aDWp0}C)0THw+`T'))
fs=data(b'c-kG0Pe@Y%9LGNzx}hV`uq2eS7aaz<QbL*7!BE;EkYt39IRm9aYECE{3JpcYNaHzX3<BpYJS21xLxmdAL7zo!9-@(EVTXbk21z3Mez|x0!sq)3zI#jMPLWB&7+9D#bu;LZ$<G%_Ur0(_{h<t#Se|aO(zXqeL{RFALi`){VAIHWc(2Wwd_T*niC)S(Jo4erNnRH(lWV-iQK{lMkYa7ciJB83Ki)2hTTdC)wM@_Slp6sWzAtm+@=a!|Q&>MO;eB*2v(20JZJHArmhgExe81@1O0ih>761Jq>Q_#aV~v_SomV|5>J$3Dg|HVYX5Xzo=k|OWOUVYlvrfhyd_i}#(lQamqBL@4agE5Vi}}F-53|Op{pbhh{ug@^SNlOqM~=#t{e(z&K#X@k$Qp=JFh0iJWGgkc0wOa$TrXC+9(aWoe@Xaf469y2OHCKgY+>d~@^DKr)~S9jH7i6L7nok3qNgfGrK*u#8|QFECuh9X<c9pR85xzoyE|h1E+o6`xNOh77o*B8e{@6A#~#bhy<Ra!nnZ>hpsDLWgloy5')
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

sk=data(b'c-jrj%`1Ze9KiAKX0n%_=OQDdkkDd^G&H4IvsP*)2N#6Ao(L&KNpq9tGB+ic6?r`=3psL-8Z{0RMWNZer02&U@cB?`o|ez2d%Al@<n6r-hteiVqfS!C6U<Z^FwWKBk2q1vM<r=qCeMCGR`^za_pQ+S$oPB_mb)>0*9)i<um6`yu2sQmi;&il5;=Z`s0rgqfb`g|XnUt3kroDTE65y6;3;>I6F!vh`cDc%t7Hw&qAzI|X&xfO*N@`UlVQISZTmpv*NDMYi+L%IZeUe@8k6$zvM!Qv(y*9Gb=L)jo<3Y#N9Y1UOtvU)e=$nuAvD#2*Flx{oa{>t!%ZAw`SR7#i*0QV)8w6Ko7JLue!vovWbhPqX9IoX3dA44?FIGU=%)Sv<8FK1');skew={}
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

scales=list(map(Q,".9990526 .9951816 .9930538 .9918126 .9909361 .9902348 .9897636 .9890126 .9887436 .9884575".split()))
def scale(n):
  return scales[min(n,len(scales))-1]
def base(n):
  return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
  return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
  return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99735594197")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,987997,3076203,3256032,7995423,9342018,10629986,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,3,3,3,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jFB4)gIv$i^~h5nDoxwlyI~tVlCpM4KQ?>Dl*Ay7~cTiso!=r6VBAUC2rp=hu#My!Ltukk3*soBed_!<(c%GycxaR^-SN(8P&i+-bAx-N9X{`L1$TLjOqCS~APivlg7X^wcq$-u$G|<#<;<8X5GC$K~cf2(Ro_Bi(EbioN1`+X}IR46zBlf&(jcw@BG-I|=F8Yfd`Z_!Pn<ZS!UEB$Z4po0!7g*plMNxtsXTXD*mr^H=Fmx*YZ?RFqo6Vb+z$(;kkUjP#KWnNTPX6X#TR!u6DE#<95`M*=akNv6;3Hy7#6(=Uj4|8LUxu9xL=-_M2c8PIS~JqH4)I3)0|zb$}YrhUTw^$Y0kN6cZkB~oHps!}GLkaX0srEaXzF<ajDVky|4C(OncZ;>p0Uu9d2f_mh6hcr!Dkci0>)>a<un&n6iEd&zh?6KlD`Hx7`tu2XG>|wKxjZBKt=HhoO)i}<i$F${qj40E`lp^e`P`Q008-F<)1<BkdojLUDshqOS1i)!<k29ka(5Ar)?m~w2?4g;gyx|Jy>+?U*8WlpJI7V)LCJPY>q%3bAWCddmnmB_?s!J6r9PHooZt-c{V@P`?;?55(<c{lPbh%+5;|ge|4}D8RjZ=LMOIdfwV%lBt=w*qRd_!qfoZgrRmal`i*L3|8BoaXS%D3Y)O(*_r9WcQPhBC7bNhN$9<x@vVvN%SLYMuCP(8NZzom#X4!;kaK*5Tgyg6XOFul~kQ9(%I0&s%`OECK>e(?$Rd@Ysm2=7ZmB=r+}d>n$j_>CXQi#W`7iz9hBXi8RAIri48ya_KG)FSfaTwZSV+2P`h0Q1O!a&i7q-g6Sc8ZvWCuZi?7$J(Xb)car{T1cye#x;5Lg1x0K}9l=dr5i14YXezou2GRDVg{o8jjkOhZ8CJJR*w`B{LN0RB$d<xHM9bv*iw?@z6I5E`=H06jZG?g^CAy5RZNWaw8S(T#-zEdTEAX&}lvG3tWAXIvWVy^8TYyej&TvKcxAz^=J?VctOjqa@gTVULc{1?ljGWn&ZEYR7voV0VHjT%2S@~4(6;Ze|)v*_zi_rFsg?#A8<0XBJuD(upB6Px|V=RWhW!4%#uxYV_gUS59Q51@pex*UMj@Cr5#lnhw`Xbsf=h5??WJI$kMUBK9b_z3a>r6)aWOL1eK4_a6w}$I32PzlXETN@Z>~Y+KY<r3yYwU2|gN8}LK+5tj8nGM9Y^B3%Bo=OiJ~F2zo3-J^#{cg9mWPkaW1*W`=(AX9?`u3`(X*n?3nO@66j3?jn8dP~3OY5djm^H8PCV##K74clR(sz@uE;(4!BcI+i*HJo&9K9yF<lD#p}@-7U@6U=mLAN-8BwPSHn5V_aB{d6rC~283O)D>1MOIdTe>XLPgGWx=%9>7$O<)O@hmc&aK(LGYtn&TI4wIC>C3l4Nt#UB(uCH3zcc*BFT6RDCgxKv5+CuJDvfpAUM{R0?@QjQ`Kwpt_fD}|ah=dEK3J{u7@p&H*wfs`isr((RwFZ~BVByVH0VR1^4Jy%#1S&O$#x2Ctx)WjymDWkm9&jJ25GqePR=+iGP*sbiJB~KSznRr`@?76e?P~Q;S`=hg=H^b%za1ct25JDnZo^UT5nI&d@h{5^u4vB->oz;<yR95yLem}gwy;szH9)msBxPql0Me*uZ%X>vAMwhou{<j<(sqimSEP0*3Ti@Z)Ve{Hg9aS+?M@L$=`|IMlSs8x^IostG=A^^xo^1Ph9=e(S`<8hSsWyw%sj?udF>AM3Fi-h}0X-0!TDe=#tWYNn0|M(~I#;XQJt#_UYPJK!&%7joHemhB+#My)uvGlD{ES6fGK|6YREhW!l8Hc6HXgWJ_}-8;$A$jwddg;i=T<`gaD&xMbv)9DCT*57U%A-3+d}?{ed-yav(a4pKdNs+!7Vy=DsQS^+SiNr&JrzhQok+1ohJy9B9*rU)5m=gYY-H+*jyhM4TC)2;Swc5^i!nLr&MG~+Rs2+SI5p_wmC(3dZpYo7BhMP%L89mGRe+=SDzK5D_URt1?;O#OG`lD7`LG@EFpg_C;&G>2oKvPaJQ=|$^JwK`}E%$>fQ)HImQrSIJy`RK>8Q9^hALCfG~XANtt>o%MnD0$%@zXs;8LBD~>J<EM=L0emx+wccSivIhk`EirevrTavCbPe!LyRhBU@4jkUJytWv5^ImTx+qnTFIESWnqxM{fk&Nd86?Rm3^?m;e~yw8+%c8Dikvi?ij2r9ik;P`K^9#hP{YjQKFi+GFGX{V-8HVsMvi++89~=!}@Cg81^lEy0Rl)Z>KinG2uNnXk>h&A(?Y|QJmL97Q2~HQ0(jp3@%>nuHOfY@ClX-Mw`-eFtd;*+<-;Fj_wSpE;*5M>jF_oQsbA4{ybm}sn|(U+m`}hbFd<BPS@q5oq#wH73nn>M_l?m9L=>BaiVmbm87oh3lnBwRw7rmPlU!5)=Y5V7qtHYJtlf-E8^X}`O(9L(Otn5F@})=tLOkH=}wnRleX`D&A(J8`L0z}U?f`A@JQXJNqo~n+n{qiuoom636N5$v;#LDTCYQrFhi1Q1koxe6kj-x85WV`=(=x*?aM5z$;F9;Xi;-eY*)&k$s<-_)h)$}u@!9z_o@|HN(*{WMQJ;}ad)ldw}-ieQ%f0aq{{>Ndt5`>fu?Nh{0@nIqbm{FT8$RsC#dX5{nj|$R&v#|yPVL`X<+*t5m}xY+l6*yIn;DkjQQNoJDSB<v%$yGu02IU!lMsZ*?vD&(qNi=!DGs&WS_Bq?z5GT_Ek+0JnwH75)&E72*aU9PDU^lG?8|zO(kyOEGs{z;vE_nL>rbnLGdo$stmk`8>?gCT~GZqt?AW+PO`doU(>Z_of`D7yQPRt7Fy`6p2x?QpV5+@e3JI<Cc|lM4HhV9v60?{j^j>al=~c<YXC`O_GSz=FX{#-mXU|Mt><NS1*Y7STtaO-AL-dAPR6=*;L{&gmSk{S`HOn37A<JNcSOcoA)w18{gw0G$AL&BsJb6ld>*r<6=?LNTb^%H^Hpo79349|Y0zp^-BPxv&Ydk?AuJSGW(5mpf$5{aO}rXUPtAOGeZ}WW|5br|wH0aFTT4#*au3sf9+)Px|JSECtuh+vjdma}k=|XGO$@h2p^kYD#ny4vvbve=<O?z8pLuOYAKQ$6s$8l$&D&aMN?2NE8q=D_cu6$3(W6VP8m?$1cR>1@B1F+DmYkb3<jZZqD|F3i7$-=*c1hr;?gF}y;z>hQ^!+-QY1h9_O<Hi&)2NK%NGD^jlC2E1=;s7;M^(BytkGx&j4QHTx1{WSCsXC&3p~I%;AzvYzMM{TwZWtbEjuIW*$+v9dT;&DsD^?a^T8FKK}^s&W*mzrEI9P5#PnWh181mq>qxw=Y31IZHgp+?m(l9Rhv%-H1$0wbQRK$6ji3Z9_BEVWJl_Y{cRs{GxEB9O-A=#gc6(Npp(7fiGNn<QIt;<KX!R>XHP>CcxQ@Ii@}p9`(6#n}xXMAQRN+iJePSO}6g?n}sa=Z8IG0Se8ITqEMdHg8&Yf}e;aP}<yPTrjt4~P58cAE0Yz(jvwG%}a*T~wfCDu9|#F;wx#E7-ffbH}hq#L~=iN_m0JKx%Z<#`62ZBP>?4-jEJ7XoR0H%x!Ja%IzozG>%k%z>U{$~3`It?N6im>=ZOg+^bR^yI}evKg(#=0r0l);T+=wc(wvX&_3{xNKbRmgAbE9Jv{NI?{QLCy23E*Mu-!A%ER`{^HR!I(n@^4B>^Oz_SS*Cl4pvH*VxJPuxm}&04i-m25RviVC|SEja~c$nc$Yox^28wyRewA9hBpaa%E|`<Afz>{mtNvhV8yH(2tusDCWJ1{BCssA;DTJ!Tc8IE2>WTX@0U50g#~nsT6`l+_e1wG0EOU+G=oODDNEI&eT0w|Q=xu(aYMM0v_8Md}p4P^FTFB9%TWa_V3kUpZ~r%G21@{>JaO_8-5o1DvoN_J=<;2OrzHAt_^lD|=f_iE3;|)AMwjASJC)E+uB6YMKC&KY5#!%oez)notzdm8b^QH;Id$2TcMF3omlxp33_+Lj=D0z4uv4T+&d$YcbFq#@l{=OkAY56zPc6uq+l*`x1s8nM9D{8ms7m;<vfCAZ%Xgcg54Y-de(z^ZFD`2d|<1?MN*aw|NipEpV5%<vvSU`%_S@GVuPlxWS7-S=mM9^fM{a1e0DS=X}*@a+7qFqxz~Klu{sGUgb!}n<*I(uI|Z*Y=?T?*2~G_ZxH5C-vE1mfBpb_`+dL;zYGWlxA*y>=lTBd&;0*zGB7X!`T727fr0zv3=iH9GyUghXP5>C00RR60|NjO0016;zQg_Vv&43JfM5VH05AYx0fYP>Jja*-0000$000BKybr(`{r-Oe@8AFE33Ko;1C0DS27iD5$Dcp{puqeL0s;U45EuYK0sLejKhNj)|MYeF;AD7UNbtZs41wTg76w270Du2Sh6jcZ3;@UmKxPbpz+hm&#sB~h|Nr}dNq_(V2Tub$0pa`k=pVoT>==v#035);z<zlCdIsnJ_`txx3=9kbfq{Snhnfw;&H=~6SLf&MetC=x0KmW)7yx;IJir4#etsALzzhL^9uEWY-~a&JH5Gd')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(2223,28767,21));cc=(69390600 if bag>>i&1 else next(rest) for i in range(2223));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-kGzO-Pdg00!WfVM>nGY$+rg4l9YN!w#7<rp1a5Qd-TNgUkX+2v!%%rZ`$qD{QzH>7fnjX9gPh5k=rdn)($V8(T}6M)_BRN@@^Gqq(=}@LV6pj3T`b4L@x5uzS3iv#LJMb~nH<V24F5<B(PPpYS}z(Y-GAZ}rfZTLz=*AdZ{zIClF2$HD~^8(JuiCipWoh>FQHsv2$BooZ*G@-m06Z0DeUgkD!1>M&7L9EI|Up3<fc`UN*rhad2B+y~WMfTA0myH&#EBMquMD^M@wpu--5v($_Or){WAS<$SVgym%+Gx;7a25L~AuwX~E8QQf@6g?JT>Y0Y=%tu^O{KD0Jzj^cF5la0_OmBG4bZa~6@`9-I*s<R+fLiSyu1HOc+MHb7*~hPrS1=|Qu+1b=k{yDf{uH!A9P+MgX4ZSL#d!h+cfy<zZKyhWk<%{<IV0WYNOK0diAKIPf1@<Ni=n$y3`G{Ws{i-4orOPm4!(GlC%eWutW$F;k;QkeH~jJ=$WQYT+}K!->#rk_$6A=S-lKalMz6b-e~vvvk<Wmpr%tpjuOPoyfvi#)*L6u~majokavt*9Tx9#dBd2GWYvR&hjVbV5'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
flip=int.from_bytes(decompress(b85decode(b'c-n<hyKTcT5Pc*Cg#m<!rGgaZ2rN>#G6YYNlJNu?fp#)Lyb*!48NwsDRAs~xDe)N4$t!sOdv^zZY#|%KLKs!=_ugYf4Ks?JRULQ(?c1$eRi{^=5%5N$9^lvp+-n@a5ODPY*Vr@Oqo)If8lN7&P@x3JCc#LG4iS!<P=UgPfo7&ypqI2E%1x9{)BAV<p&W4+>hwC8yMu@suFX42Jk08%oI<i&x^X9FbzNQ=e<Ix}ZQ@aI(u=ZUcU2}xm(^xbKbw@%<A2B-JiR3oav{pq2Ue$vtxMy-8L}%{YOrjH3o-S%&AJoPs<R|;X7s1ZZ;{=dTmbjkpMHVO2nK3QNBjXS?<aE')),'little');ix=dict(zip(G,range(len(G))))
arc0=list(iter_unpack(">hhh",b85decode(b'eE<nZ=yw{DeE=_&{i5qheE@v`b&G2xWjlQUEVw^{?t*;)E{jYseE|MqeE=_=eE=aZAF|(QeE<oVeE>SS5%YN2eE=P0X%l?_C<1FEeE=u6+0lIf^s+R+5=VUi8xS*yeE?^seE{+cY@B@n@=yq81d)9JeE<Wh|G#|zLp4V2eE=>>FDHEfL3L9$eE>ASPee<QeE?WcN|b#7(w~C>ZjEn3eE>t7K<|A3FUBx_eE>ysJWqW9IWi^{VuyVISNCCyeE`*8g8*aCW!i%PZ98o6L{?mXeE<cBeE?gheE>YCZ+Tr|R1$pveE?ysJ@tJ6WdYjLeE?6-Z-0FNO>}Owd0BIKeE>zX_4|DQ3wi4geE@v`P6=yZYo=CdeE@v`VRk-AeE?*M+?#y>Th(tXeE?iIZeVmVYXE%!cfE1=eE?8;<<NZqX$E}&9y@yRWx#y^bW&!8eE?rYeE>IqQb&CNYw4-|b?AKns_AvseE@v`Vc&Q8eE?rqcmjG(eE^b+OPJ<_eE@VLeE=QTdr)boeE@X?XiI$neE@hAKf__wN~V1PsttCdeE_QTc9DGmeE?#Dcl3P#U;%gicY=KYWlwuoeE@OMD@*eSeE>3)ObvYieE?iET9SPLY|vuX8#6$KeE=DGF*Jh!qriOtbS|W^eE@XzeE?t&Ys7s3UFmDoW%G0BeE?<xa<zQ`Z^e6<g8(`^^NM`{`EyB(eE@v`Sdv&hald^4afmHkMAUr%A$K_ug8-a(eE@Wmoi2R<bnJZqX7O%IeE?-SZdz)qb@P1yYPNMBeE@5teE@@xj&6KKg8%')))
ray=dict(zip(G,data(b'c-jroPe_w-9Dwm>d*9c+y}w@tQPCe}un8@TI!q#pI)*J}H)Z`Xi5Nw6D6q>0L(5tdA{1nYf>6rHLkJOMmv$&Du~-pN1g;P&3fd-nr)%q*=jZl$aNf3}xA<{9L+Bk-s8Sp1L%%HM4#?s_79Hq72dn6ldGx6nbm}|$-Zd!~cS-r(A=KA2YQBb!b)kD+q8>b#Qdd;U;h5BqCDEZNbjvpMg*ZBW7AN{iiXCyOI)m8B&*&@DQqT6u@<bl*pSAb`SEW9(8PC=x%v%eXi6BPdFvf5IbN&t1raVUFH%6(3c|VQycqisu1ZzzJ%eafBdND&2n5{h+58K3TbYkx@uogzJ_D^Gla~Q>yR=A82>l61?UK-=wSivV)=TFm=iehdTX>42;iI3qO1@q|<X?S0YoSVfvc@Q$4I5Xd{*T+!3lc<X+R_$$;r56cQ6x0m|mCB*|BiPXzcI273ce=$L+raAa6|agPm2E~P_hFxTk3Dcn+(^5)M?Xr#AI5pqvhrdbdTAKnm!#A)yTuI+O66xt<U}3c^#q>GajD*}$-h}Y#*drOJ}Q6p9Q+#k55jS?fd')));ms={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 if b==(d+1)%3:ms[i,j]=ms.get((i,j),0)+(ray[x]+ray[y])**2
ph={x:psi[x[1]]+theta[x] for x in G};pm=max(pm,max(map(abs,ph.values())))
CA={}
def ka(u0,u1,r3,s):m=u0+u1;c0=(u0*r3+u1*s)/m;g0=(r3-s)/m;return[(c0,g0,c0*c0,g0*g0*u0*u1,u0*r3,u1*s*s-u0*r3*r3,u0*u1)]*2
KA=ka(*u[:2],*ts[:2])+ka(*u[2:],*ts[2:])
for x,y in GG:
 d,i,p=x;b,j,w1=y;z0=d==b;h1,k=sorted((ix[x],ix[y]));t0=split(d,i,j,p,w1)
 if(h1,k)in CA:r1,r2=CA.pop((h1,k))
 else:
  assert abs(t0)<min(xx,a0_p-xx)
  r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*ph[y]+(2*rho-xx+rc[y])*ph[x])/2
  v=C*r0-t0+sp if z0 else D*r0+2*sp
  a=0 if z0 else 2
  c0,g0,cc,gg,ur,bs,uu=KA[a]
  t2,t1=u[a]+v/2,u[a+1]-v/2
  if z0:
   z1=1-2*(flip>>(k*(k+1)//2+h1)&1);y1=Q(1)
   if i<=3 and j<=3:
    k3=k%39;t3=arc0[k3*(k3+1)//2+h1%39];z1=t3[d];y1=Q(3*z1*z1,sum(v1*v1 for v1 in t3))
  else:
   z1=ray[x]+ray[y];y1=Q(z1*z1*3*len(tags(i))*len(tags(j)),ms[i,j] if b==(d+1)%3 else ms[j,i])
  w0=(1-2*(z1<0))*g0*isqrt(10**36*y1*uu*t2*t1//1)/10**18
  W0=c0*t2+w0;X0=cc*t2+2*c0*w0+gg*y1*t1+eps4[a]
  assert min(t2,t1)>0 and W0**2<=t2*X0
  r1=4*(W0-ur);r2=(cc-gg*y1)*(t2-t1)+4*c0*w0+bs;CA[h1,k]=r1,r2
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

def solve(X,*Y):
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
   y=M[i,j];assert abs(sumprod(w,c)*y.denominator-y.numerator*z*u)*10**26<z*u*y.denominator
 return [{(i,j):Q(c[k],u)for k,i in enumerate(G)for j,c in zip(G,C[h:h+n])}for h in range(0,len(C),n)]
L0,Z0=solve(a1,l,{(x,y):q[y,x] for x,y in GG})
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
        z={};sa=a-width[min(n,8)];sb=b-width[min(m,8)];L=1<<b-k;V=tally[m][b];o=1<<n+m-a-b
        for u in range(1<<a):
          t=(u>>a-k)<<b-k;x=tally[n][a][u]
          for c in range(t,t+L,min(L,1<<sb)):
            r=u>>sa,c>>sb;e=c+min(L,1<<sb)
            s,w=z.get(r,(0,0))
            z[r]=s+x*sum(V[c:e]),w+o*(e-c)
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
   r.append((n,up(U*z)-w+(6<<n)*sum(max(j,n-j)<=7 for j in J))); mom-=n*v; prob-=v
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
  return [-(-10048*x//(30000*U)) for x in r]
 F={(i,u):[6*U]*(N+1) for i in S for u in states}
 Q0={k:setup(*k,0) for k in F}
 for g in range(15):
  if g<14:C=list(map(max,zip(*(F[i,E] for i in S))))
  F[None]=C
  F={k:[v[0]]*N+v for k,v in F.items()}
  if g<14:F={k:step(*v) for k,v in Q0.items()}
 return [Q(10008,10000*U)*(F[i,E][-1]+Tm*step(*setup(i,E,1))[N])/(1+t) for i in S]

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
 gain=g*kappa*t;charge=17
 bw=[];mass=[];scale0=[]
 for i in S:
  c0=om-rmass[i]
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(33274,100000)<a0<=b0<Q(33431,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert a0*(1-a0)+2*t/9>Q(44822,100000) and mass[-1]<Q(44875,100000)
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(10008,10000)*(a0*(1-a0)+2*t/9)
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
 W=303;flr=[root(i-W) for i in range(-129,96)]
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
 # relative weighting for floor and overlap
 slack+=Q(12,10000)*(sum(saved)+3*U-sum(svs))
 rate=(H-drift/8+max(0,3*max(mass)*slack/(2*U)))/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
   drift_floor_trillionths=drift*10**12//1,slack_upper_units=-(-slack//1),
   min_pivot_floor_trillionths=pmin*10**12//1,long_margin_floor_trillionths=long_margin*10**12//1,
   min_signed_corr=str(lo), max_signed_corr=str(hi),
   gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
   tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
   rate_ceiling_trillionths=-(-rate*10**12//1))

if __name__=="__main__":
  assert B==Q(".012359799") and xx==Q(".069391562")
  gain,rate,pole_margin,result=verify(NMAX)
  energy=Q("3.8776924320")
  entropy=Q("3.48080782")
  circuit=Q(".351823951")
  gamma=Q(".8976492801")
  eps=Q(1,10**10)
  assert gain>energy and rate<entropy<gamma*energy
  assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
  result.update(
    all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
    pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
    scope="Finite rational inequalities only.")
  print(json.dumps(result, sort_keys=True))
