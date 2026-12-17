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
K=15 # orientation and matched-pair cutoff
NMAX=19 # final prefix plus reduced suffix cap
CUT=38 # pruning only
BITS=58
U=1<<BITS
r=Q(".3516073")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (12300363,69843448,108790016,562132855,12353458)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1003278906,983289494,1015270017,967450240)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
CODES=accumulate(data(b'c-nQ8OD}^_5Qe|Hd{s(aingS;NUEhSu|PwbR3sKIi4Y<-bR!apjaXSoY(x+t5-UHz&Oh;QEWJmcFPStfo}BN@oSAvgnQ1-GTl73HCk{lfs0m-Jvu_oHtW{P=Ld3+lD2PW95o6{|hiKzFD<(uqOo<-sBdk}{i;8Y?o{CX%BbJE06iH$t;51*G+U`yd;zaDAa~t0mtFwi~H~Wmy<nkBE=ia7E%;Gx~?P6K%qRH9AA}{vY&k;M1_6l)M?}E`EoT*DrjI;gRyN`3teMl4M8@-d}Jy)9g^`YDu<4-j7hC<xY=~xwUdgGgVQNB0LcM^>S)9WJkxS6Fu(*QYBym<>XedE97ox>)l>-C-4r_o<Cv9HEor*@$2O&sxk%$XVDbJ*X-lUO6JjK9SEo?&<XXW}C04SLhbY)7!=n(mq9UVDGMTeaza!3@8MVdnJQ)W28iPpuc`ta5~gv~D$e{rg5`YT4goFy~n_3qenv-VL<bIG=MBW;11GH}Ov&I?aDWp0}C)0THw+`T'))
fs=data(b'c-kF|T}V>_7>1uM?O0}Ef0|)!C|V(-l89o7B`OYfBP!=KRO+IPoDF{<2W2D33mFdeMgr?dn-@V>k_C~dkyvR1p^KPcSVWZKT%<&vFL$m!zUO)0cXQ^AQ$+U~58C#a_v^b((Ouh!ds?N;zLaF5ce+iMw>uybeJ+>Q1}!@qv)R@EIq9h1_+;{}ECoM8I8GPJ$ER&fHVvVqZ2kXk;+VCw(4wNnH%X7pOEhdDnBSA^nJ#~yP|;UG*4au%eT(eatI}}HmfU7a`;OMViV|^fBauNs8{%b7A-=H;%1h@+-S0Mce0qSqQ+G{&V!7SySC>2KSS~^-X{Px~jNbms%yh3)f6a?h+=Y58m%+oocriCi@aI)7tlWkgyGW~(s_=1gr$5MQ$vKgG2gQhf!*b^}nSmTSyyKjoR(W_va234bI@N@-DjDz}A#I`*&;2q+{tBaq{M0t3koLF*_t7;TU5pSJsl#6vqqxtG)fM5u)H6;FYixgO$kOnbtS4+@B%WZk^~xXRix{ddzu$MsN@}KTw8zB=Rfz<{;IaM(EG@*7')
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
sk=data(b'c-jTQO(??w7{KA**4DOWV@ed!E_0ZokfKng6*X*0EGH6EA}b2Dq)Zd7I8bV3O0AXos+Eg02Xb<7a8L?~qSy!J|9T#5+X?yE2s3zFBAK~O>JpFgt9_BoWQ2vB1KqI~ci4%+eI;qzDP^{P%*{jc=PH9yKhu|4j1fB>2UVDY?~+XpQ)=155>KJ-+ZDNPN7buA7w$ysn-}HWBXZWoSinzVN{@3OPEli2e#YyumWL=<$)Iky7a2K3xAsk5&l|eeh$u%fk(>uj>oSJVZd4a<^6S+~x>hgpHB94DH+8mrtjPc^7fq0U!QgA6?O~O?nF6Rh6D9Oa_0&GaH7+#K3b@lsE_j38w1Z)BN0hw}QCt&XT$l980p^DUYNrvNioo#%<`}4E{{dpseh&');skew={}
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
scales=list(map(Q,".999061 .9952032 .9930982 .9918486 .99099 .9902784 .9898272 .989055 .9887854 .9885152".split()))
def scale(n):
 return scales[min(n,len(scales))-1]
def base(n):
 return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
 return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
 return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".9973716486")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,1167634,3035225,3402691,8455292,9522199,10931604,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,3,3,3,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jFB4)gIv$i^~h5nDoxwlyI~tVlCpM4KQ?>Dl*Ay7~cTiso!=r6VBAUC2rp=hu#My!Ltukk3*soBed_!<(c%GycxaR`JjjWFLuQ+-bAx-N9X{`L1$TLjOqCS~APivlg7X^wcq$-u$G|<#<;<8X5GC$K~cf2(Ro_Bi(EbioTwP+4IqZ46zBlf&(jcw@BG-I|=F8Yfd`Z_!Pn<ZS!UEWlKygo0!7g*plMNxtsXTXD*mr^H=Fmx*YcP)RbDnVb+z$(;kkUjP#KWnNTPX6X)4x$V;?q#<95`M*=akNv6;3Hy7#6(=Uj4|8LUxu9xL=-_M2c8PIS~JqH4)I3)0|zb$}YrhUTw^$Y0kN6cZj8FENts!}GLkaX0srEaXzF<ajDVky|Q9?ZrTZ;>p0Uu9d2f_mh6hcr!Dkci0>)>a<un&n6iEd&zh?6KlD`Hx7`tu2XG>|wKxjZBKt=HhoO)i}<i$F${qj40E`lp^e`P`Q007BYDo1<BkdojLUDshqOS1i)!<k29ka(5Ay#?m~w2?4g;gyx|Jy>+?U*8WlpJI7V)LC56EU1Z-~~WCddmnmB_?s!J6r9PHooZt-c{V@P`?;?55(<c{lPbh%+5;|ge|4}D8RjZ=LMOIdk(;?V7}=w*qRd_!qfoZgrRmal`i*L3|8BoaXS%D3Y)O(*_r9WcQPhBC7bNhN$9<x@vVvN*O5aGp4A(8NZzom#X4!;kaK*5Tgyg6XOFul~kQ9(%I0&s%`OECK>e(?$Rd@Ysm2=7ZlhXbvNX>n$j_>CXQi#W`7iz9hBXi8RAIri48ya_KG)FSfaTwZSV+2P`h0Q1O!a&i7q-g7SPCr1;WIZi?7$J(Xb)car{T1cye#x;5Lg1x0K}9l=dr5i14YXezou2GRDVg{o8jjkOhZ8(SA$RahG@LN0RB$d<xHM9bv*iw`IG5fNJB=H06jZG?g^CAy5RZNWaw8S(T#-zEdTEAX&}lvG3tWAXIxVtLH+TYyej&TvKcxAz^=J?VctOjqa@gTVULc{1?ljGWn&ZEYR=4Kdj%HjT%2S@~4(6;Ze|)v*_zi_rFsg?#A8<0XBJuD(upp?tgi<1B{1W!4%#uxYV_gUS59Q51@pex*UMj@Cr5#loS``T$xn=h5??WJI$kMUBK9b_z3a>r6)aWOL1eK4_a6w}$I32PzlXETN@Z>?f{=IMa$BYwU2|gN8Uc!W51#8nGM9Y^B3%Bo=OiJ~F2zo3-J^$pjA6lZTJXW1*W`=(AX9?`u3`(X*n?5#)DPtWi1Rn8dP~3OY5djm^H8PDA2xw1jj3R(sz@uE;(4!BcI!qYnkY&9K9yF<lD#m0>#?B&p4vmLAN-8CE)?8WR%LaB{d6qLVLv<~{feFY#FeQ?zdqc@kBvNT7^H$O<)O@hmc&aK(LGYtn&TI4wIC>C3l4Nt#UB(uCH3zcc*BFT6RDCg%TY4eODbDvfpAUM{R0?@QjQ`Kwpt_fD}|ah=dEK3J{u7@p&2DAU}=isr((RwFZ~BVByVH0VR1^4KYPL=iH&$#x2Ctx)WjymDWkm9&jJ25GqePR=+iGP*sbiJB~KSznRr`@?76e?P~Q;S`=hg-LfH>(xi;t25JDnZo^UT5nI&d@h{5^u4vB->oz;<yR95yLem}gwy;szH9)msBxPwLcfe|uZ%X>vAMwhou{<j<(sqin=sag*3Ti@Z)Ve{Hg9aS+?M^2iQkFdMlSs8x^IostG=A^^xo^1Ph9=e(S`<8hSsWyw%sj?udF>AM3Fi-h}0X-0!TD~kCLuFNn0|M(~I#;XQJt#_UYPJK!&%7joHemhB+#My)uvGlD{ES6fGK|6YREhW!l8Hc6HXgWJ_}-8;$A$jwddg;i=T<`kuDVljP)=9DCT*57U%A-3+d}?{ed-yav(a4pKdNs+!7Vy=DsQS^+SiNr&JrzhQok+1ohJy9B9*rU)5m=gZ{TH?(6JhM4TC)2;Swc5^i!nLr&MG~+Rs2+SI5p_wmC(3dZpYo7BhMP%L>-Nn<G+=SDzK5D_URt1?;O#OG`lD7`LG@EFpg_C_@G>2oKvPar~X+`TzwK`}E%$>fQ)HImQrSIJy`RK>8QKVPhZ_D6jXANtt>o%MnD0$%@zXs;8LBD~>J<EM=L0emx+wccSCHnv{nQ@cTvrTavCbPe!LyRhBU@4jkUJytWv5^ImTx+qnTFIEB1>z=x{fk&Nd86?Rm3^?m;e~yw8+%c8Dikvi?ij2r9ik;P`K^BX_PGJzQKFi+GFGX{V-8HVsMvi++89~=!}@Cg81^lEyE0o`G^aM>G2uNnXk>h&A(?Y|QJmL97Q2~HQ0(jp3@%>nuHu?(=+%}CMw`-eFtd;*+<-;Fj_wSpE;*5M>jF_oQsbA4{ybm}sn|(U+m`}hbFd<6q!+s7oq#wVn`t!{M_l?m9L=>BaiVmbm87oh3lnBwRwUT9n9If$)=Y5V7qtHYJtlf-E8^X}`O(9M5>>@Nv4)WWtLOkH=}wnRleX`D&A(JC<Ze=BU?f`A@JQXJNqo~n+n{qiuoom636N5$;@B~_2CqYsFhi1Q1koxe6kj-x85WV`=(>GJ3}<qz$;F9;Xi;-eY*)&k$s<;6_-vdyu@!9z_o@|HN(*{WMQJ;}iR$d1ABVYwQ%f0aq{{>Ndt5`>ftaz(8m@_bqbm{FT8$RsC#dX680JQ%_Hxy;yPVL`X<+*dpn51cTZMLHIn;DkhJ9@ig4)Gcv%$yG8ojVu!lMsB{(m_Q(qNi=!DcNdNzk!=?yzpq3e`#5^y}!AJ|h{(2*aU9PDU^lG?8|zO(kyOEGs{z;vE_nL>rbnLGdo$stmk`8>?gCT~GZqt?AW+PO`doU(>Z_of`D7yQPRt7Fy`6p2x?QpV5+@e3JI<Cc|lM4HhV9v60?{j^j>al=~c<YXC`O_GSx{FbSF`mXU|Mt><NS1*Y7STtaO-AL-dAPR6=*;L{&gmSk{S`HOn37A<JNcSOcoA)w18{gw0FMxi-d=(-<Qd>*r<6=?LNTb^%H^Hpo79349|Y0zp^-BPxv&sRNNAuJSGW(5mpf$5{aO}rXUPtAOGf6Avy|5br|wH0aFTT4#*au3sf9+)Px|JSECtuh+vjdma}k=|XGO$@h2p^kYD#ny4vvbve=<O?z8pLuOYAKWAet5>Qy&D&aMN?2NE8q=D_cu6$3(W6VP8m?$1cR>1@B1F+DmYkb3<jZZqD|F3i7$-=*c1hr;?gGK4ViSE;^!+-QY1h9_O<Hi&)2NK%NGD^jlQqn==;s7;M^(BytkGx&j4QHTx1{WSCsXC&3p~I%;AzvYzMM{TwZWtbEjuIW*$+v9dT;&DsD^?a^T8FKK}^s&W*mzrEI9P5#PnWh17=<V<-okIY31IZHgp+?m(l9Rhv%-H1$0wbQRK$6ji3Z9_BEVWJl_Y{cRs{GxEB9O-A=#gc6(NptV<%b@}*ImIt;<KX!R>XHP>CcxQ@Ii@}p9`(6#n}xXMAQRN+iJePSO}6g?n}sa=Z8IG0S;Wt7VqMdHg8&Yf}e;aP}<yPTrjt4~P58cAE0Yz(jvwG%}a*T~wfCfbrJhxt19#E7-ffbH}hq#L~=iN_m0JKx%Z<#`62ZBP@AcNa$87XoR0H%x!Ja%IzozG>%k%z>U{$~3`It?N6im^tLog+^bR^yI}evKg(#=0r0l);T+=wc(wvX&_3{xNKbRmgAbE9Jv{NI?{QLCy23E*Mu-!A%ER`{^HR!I(n@^4B>^Oz_SNq7Y9XKH*VxJPuxm}&04i-m25RviVC|SEja~c$nc$Yox^28wyRewACzXZAzLx2`<Afz>{mtNvhV8yH(2tusDCWJ1{BCssA;DTJ!Tc84_em@yLiFf50g#~nsT6`l+_e1wG0EOU+G=oODDNF#;{C=w|Q=xu(aYMM0v_8Md}p4P^FTFB9%TWb5CGQEjex3%G21@{>JaO_8-5o1DvoN_J=<;2OrzHAt_^lD|=f_iE3;|)AMwjASJC)E+uB6YMKC&Gei^j!&bPcnotzdm8b^QH;Id$2TcMF3omlxp3nC-3h6%iz4uv4T+&d$YcbFq#@l{=OkAY96OnBqP%IWw`x1s8nM9D{8ms7m;<vfgVGDK4cg54Y-de(z^ZFCLhO~|`?MN*aw|Nio=`Gq34L(a*`%_S@GVuPlxWS7-S=mM9^fM{a1c7QOGWgYKa+7qFqx!MgR4%e!Ugb!}nBk2kiw?<%a$Z8V?o8pNXilb_)c|{cfBpb_`+dL;zYGWlxA*y>=lTBd&;0*zGB7X!`T727fr0zv3=iH9GyUghXP5>C00RR60|NjO0016;zQg_Vv&43JfM5VH05AYx0fYP>Jja*-0000$000BKybr(`{r-Oe@8AFE33Ko;1C0DS27iD5$Dcp{puqeL0s;U45EuYK0sLejKhNj)|MYeF;AD7UNbtZs41wTg76w270Du2Sh6jcZ3;@UmKxPbpz+hm&#sB~h|Nr}dNq_(V2Tub$0pa`k=pVoT>==v#035);z<zlCdIsnJ_`txx3=9kbfq{Snhnfw;&H=~6SLf&MetC=x0KmW)7yx;IJir4#etsALzzhL^9uEWY-~a$DP7sC')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(2223,28767,21));cc=(69842400 if bag>>i&1 else next(rest) for i in range(2223));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-kGqT}YDw00q#SF~U+OnyK4pY)pd?)`Q?mqq06j#8yLS)k7%#`7nYo)Fcg+a5#&IZAC^HR$9y^g6STDWQ*~!Wj1O$SE>DNX(G(pjMfc0aQMz}j&_BYGmTShin$ql?O>2zlsc`b8Jy&hWc+`p`8J)xBlap5+2_$<cmF{c^d64gbaJd;M=?`HQJcdbZ}PDtnTCA_8c<w&iuXpl*>|#uy`c}hHgg?$m*-INy%o|xl>Wu9y!&m0u{;|ivLLdim-)hAWw=t$m34QZ+dhTLFE7!U)q>94Ig}5_pp%cnc(x42syI>xpEI29fmWh|I+_l3Kn+!q0z$bKLg9HdJRL^+(qDFd`bmFAA^*f4GFh{RLoI|}){On)CG3^ExRgE1K#GrX*G5L)8?nbM$Cio<^lRMM<qAVxy^OTh8%(yZ$L6jg<aSs&oxcWMotB}5pP_*gKE5@AZ59V#c?3>wt)_2CM&Gk4u6~~2>f58Ro2;<iFXrJBZaNYoy(JwCT;0jYaU18AIp~q<VVN~S8ad71$pv;<CfFkkFz$W;&9NwsTxo;JoQdp<wMeyqzn+|d@}nIYrAllnsE4G!4jaUACYo*k0G*NYp#'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
flip=int.from_bytes(decompress(b85decode(b'c-n<hyKTcT5Pc*Cg#m<!rGgaZ2rN>#G6YYNlJNu?fp#)Lyb*!48NwsDRAs~xDe)N4$t!sOdv^zZY#|%KLKs!=_ugYf4Ks?JRULQ(?c1$eRi{^=5%5N$9^lvp+-n@a5ODPY*Vr@Oqo)If8lN7&P@x3JCc#LG4iS!<P=UgPfo7&ypqI2E%1x9{)BAV<p&W4+>hwC8yMu@suFX42Jk08%oI<i&x^X9FbzNQ=e<Ix}ZQ@aI(u=ZUcU2}xm(^xbKbw@%<A2B-JiR3oav{pq2Ue$vtxMy-8L}%{YOrjH3o-S%&AJoPs<R|;X7s1ZZ;{=dTmbjkpMHVO2nK3QNBjXS?<aE')),'little');ix=dict(zip(G,range(len(G))))
arc0=list(iter_unpack(">hhh",b85decode(b'eE<Tv-5D=teE>-c^;zIZeE@v`Y87b~T`qk9E&f?Z?2&x{DcVYVeE|M$eE=-#eE==ACj;sveE<eLeE>Dl1F&)CeE=CKOyYe29<w-|eE<<{>W6&*_!~2a5_5e38V50weE?_YeE<l$Q9gYD{;4T193XuFeE<b+^3Ht#GfX}eeE>K1FL!+aL04D<eE>C|QjJRgeE?G%N#=b3*pGt%Y#MCJeE>6QIZ}N9IPWkqeE>o?Jsy1kIAkgYUW<JIPN`lPeE`@cg8*P{VsL{1YME**Igwa9eE<xseE?ddeE>7YWQ=K$Pa=H)eE@8iL1TRYZiw7heE>`iZN_~7Nw;jFc>-~QeE>YN_x^nV4xRK#eE@v`LM>oRcp*{?eE@v`Y~Dc|eE@E?-CTVDS2%5HeE?T%Y({hyXOMjWcNA~meE?UM@^*ayW{rISB@ul9Y@>XRa_4SbeE?*zeE>vIS#^B?W)iQCb(wttu(NfGeE@v`Uha3DeE?h-cdU6xeE^m2R7&nTeE@M;eE=oFeE@3fdnR;3Y#Mz4eE@PLNzrV?P=$Q}ub6gFeE_h#c0GLneE?s9ca?nrT)KCobt8QMVWN6leE@HdEA#q~eE=+dLqmN4eE?%3VMl!cb~|hcB6~skeE=3jA@hR(sRVrhb7rbFeE@VWeE?kVYQud1T8C=WVTp3geE?yYagKceZ2NnDg8(pI`lo#W27g0SeE@v`U{+ukZYg~La<MS$M4f#A7#Ad>g8-s!eE@SpqiB5qbCZ1lV>4`$eE?x3Y@ubdbh~{3Wx;daeE?=#eE@_Yk*0h;g8%')))
ray=dict(zip(G,data(b'c-jrn-Ahw(9KhkvcFx(^&hM905Gaj^qJkpoqKHLh8xf4k%<{rZwen(+R9;0lAx430F?-c33B^z-5_;7jiiL#~#jGo_k{S%mW;^p`+cz(sf8fEH>PPSGz%d@9w>?Aq(x~50<e&GZ%%y^;TaBpO3+O}R=*S~<<2iJDjpT-ABzI#BeZB?V`UCxGE&B5>bhuXjR_u}7;iME#E}_1cQIi?;_B8rP2xmt^W?ObiAr`>jkVH4MNwIHS7P8YA>ngGLElM$Y5l`hR%--FYgI6&MmoOf5VA&6`s=F}H&S0JiVd+!&LJF%UjdeGVmAH&`r--?=ylfU@pjrw$+wfmlkB@Gw`V>}e7slW_jGiz?)ttDKK`F)4n9~zjTN3!f&6rj1rF8VANaqmVdmph@BBlL*M27F<%^rX^UYu+n{*8;M>oHXC8UhF7GXH!Yb)_CPtWo`)sDTJ}<~a7x6XJep68Bq>6=M~s{M+T%2~@j@|CI;-*QercLfp-(rDPg7$68S%uhEGpc04M@wkdI=A0%IPM4GQ*$6ny+?vX-fM9Qf;jL}ipkdURi(|7`r|3{j(Q~')));ms={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 if b==(d+1)%3:ms[i,j]=ms.get((i,j),0)+(ray[x]+ray[y])**2
pulse=data(b'c-jrmX-Ja+0LJm>JyvVB<zg;z70uGty;#<l3cEE*vz0=SQdE#dMRZ`)hwhRJb(P4-)Iuyet)v4wED3^<nRZ!}LFzi)t8;sIJ^A7P`NyAu-xo0W>>P|vvNASu6~Er<f+^4h@wAgabEB}{Ol9<QF?%~#K>MkiftEcC=7!iIsfb&=855?O*w!<Nt?!c{==LF@u>wO;1Dmsv?^apaR(J;Z<;S?cA()c~vETiY-Afh3yVk?pQUIg7g-Yf_Dp|`IY6-J{e;vEi1jOqzVfGqfJeEzx?x!+t7lSDc4Cf4I<cgOa_Ci?8L?nbR!l12XPsI%O92yDf^-f6l>}1|fm^an1C&z{n+w)*H-oeoF1@yfrr|(G`WQ!lN!^v1jKA9MW&|Asqws!tIk_P;&g~pP`KO2k5VOEA6Mwpz_A*3INuKqm4>LiHE$3jrALAK3=Q2!iaMibTR1yq-sV08Hy^Rz;k{S0z*FC$Y9Fp_1#u=Z+3CVn6@3aNf<hM2jR(ZltOX5`ZENn)_TPSx@O;_ERCy<Nm$Ndtu4RWPic&%WEo8Cc_Hutp2bHwAJ@8P#Lc7&WYf)SAqQ<0AXExfuMjp6dDG&|CIG|GNlM)nuxTRSbvTKx`iPz2#xw$s(#LGpSZ~LT@gFL1Tla`7xyAQpSvPfvayBI;mr*z{}pE8!*gU3ymue@*Wd}#TERe=m(52628o0N8l1!`W@ogc1ENb(ArYzwT~jp!-(t5gXmhx@TpPIT|UaLheybxqY>AB8FE5CglHvX&lY-3*_i6_GS)PKzPmf<d%uoKiUS5q2?m{b$F91+n7%oOj2};5Z908#7E%$nB5~Ie7{)h3DszzseSjmL%ugS%gQRXbnYsZ(c6Vb)-2(>wZb<VQ$hJr1{imdJ3}Bu`x(9kCLz`a=?YV09^_Nmj{P7>C8I;r');Jp={}
for d in S:
 to=[x for x in G if x[0]==d and x[1]<=3 and x[2]]
 for k,x in enumerate(to):
  for y in to[:k+1]:Jp[x,y]=Jp[y,x]=Q(next(pulse),10**8)
def vec(d,i,p):return [((d,i,p),1)] if p else [((d,i,k),-1)for k in tags(i) if k]
def pulse0(d,i,j,p,w):
 if max(i,j)>3:return 0
 return sum(a*b*Jp[x,y] for x,a in vec(d,i,p)for y,b in vec(d,j,w))
cp=W[0]/sum(u[:2]);aux={}
ph={x:psi[x[1]]+theta[x] for x in G};pm=max(pm,max(map(abs,ph.values())))
for x,y in GG:
 if ix[y]>ix[x]:continue
 d,i,p=x;b,j,w1=y;z0=d==b
 t0=split(d,i,j,p,w1)
 assert abs(t0)<min(xx,a0_p-xx)
 r0=(rc[x]+rc[y])/2;sp=((2*rho-xx+rc[x])*ph[y]+(2*rho-xx+rc[y])*ph[x])/2
 v=C*r0-t0+sp if z0 else D*r0+2*sp
 a=0 if z0 else 2
 u0,u1=u[a:a+2];r3,s=ts[a:a+2];m=u0+u1;c0=(u0*r3+u1*s)/m;g0=(r3-s)/m
 r4=pulse0(d,i,j,p,w1) if z0 else 0
 assert abs(r4)<Q(1,25)<a0_p-xx
 t2,t1=u0+v/2,u1-v/2+r4
 if z0:
  h1,k=sorted((ix[x],ix[y]));z1=1-2*(flip>>(k*(k+1)//2+h1)&1);y1=Q(1)
  if i<=3 and j<=3:
   k%=39;t3=arc0[k*(k+1)//2+h1%39];z1=t3[d];y1=Q(3*z1*z1,sum(v1*v1 for v1 in t3))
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
   y=M[i,j];assert abs(sumprod(w,c)*y.denominator-y.numerator*z*u)*10**26<z*u*y.denominator
 return [{(i,j):Q(c[k],u)for k,i in enumerate(G)for j,c in zip(G,C[h:h+n])}for h in range(0,len(C),n)]
L0,Z0=solve(a1,l,{(x,y):q[y,x] for x,y in GG})
tax=Q(21,20)*rho*sum(wt[x]*theta[x]**2 for x in G)
base_cost={i:tax+Q(1,10**19) for i in I}
vb={};zb={}
for d in S:
 R=[x for x in G if x[0]==d and x[1]<=3];F=list(product(R,repeat=2));P0={(x,y):pulse0(d,x[1],y[1],x[2],y[2])for x,y in F}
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
   J[i,j,k]=l0;pmax=max(pmax,abs(l0))
 bnd=pmax/(u0-z)
 assert pm<min(C,D/2) and C+D+3*pm<1
 assert min(A-bnd,H_c/2)>(1+dp)*pm and abs(A-H_c/2)+bnd+3*(1+dp)*pm<s0
 for (i,j,k),l0 in J.items():
  def lo(u,v,c):return u*v/c if abs(v)==c else -abs(u)
  b=min(2*cp*pulse0(d,i,j,p,q)+lo(kt[d,i,j,p,q],v,c1)-rho*theta[d,j,q] for d,p,q,v,c1 in sd[i,j,k]) if max(i,j)<8 else -max(abs(kt[d,i,j,p,q])+rho*theta[d,j,q] for d,p,q in pairs(i,j))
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
  return [-(-10052*x//(30000*U)) for x in r]
 F={(i,u):[6*U]*(N+1) for i in S for u in states}
 Q0={k:setup(*k,0) for k in F}
 for g in range(15):
  if g<14:C=list(map(max,zip(*(F[i,E] for i in S))))
  F[None]=C
  F={k:[v[0]]*N+v for k,v in F.items()}
  if g<14:F={k:step(*v) for k,v in Q0.items()}
 return [Q(10009,10000*U)*(F[i,E][-1]+Tm*step(*setup(i,E,1))[N])/(1+t) for i in S]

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
 bw=[];mass=[];scale0=[]
 for i in S:
  c0=om-rmass[i]
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(33267,100000)<a0<=b0<Q(33438,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert a0*(1-a0)+2*t/9>Q(44820,100000) and mass[-1]<Q(44878,100000)
  assert (1+tmax)*max(mass[-1]-2*tmax/9,Q(2,9))<Q(10009,10000)*(a0*(1-a0)+2*t/9)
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
 slack+=Q(13,10000)*(sum(saved)+3*U-sum(svs))
 rate=(H-drift/8+max(0,3*max(mass)*slack/(2*U)))/2;tail=sum(tail)/3
 return gain,rate,pole_margin,dict(
  drift_floor_trillionths=drift*10**12//1,slack_upper_units=-(-slack//1),
  min_pivot_floor_trillionths=pmin*10**12//1,long_margin_floor_trillionths=long_margin*10**12//1,
  min_signed_corr=str(lo), max_signed_corr=str(hi),
  gain_floor_trillionths=gain*10**12//1, t_floor_trillionths=t*10**12//1,
  tail_ceiling_trillionths=-(-tail*10**12//1), missing_mass_ceilings_trillionths=missing,
  rate_ceiling_trillionths=-(-rate*10**12//1))
if __name__=="__main__":
 assert B==Q(".012300363") and xx==Q(".069843448")
 gain,rate,pole_margin,result=verify(NMAX)
 energy=Q("3.8777317711")
 entropy=Q("3.48080857")
 circuit=Q(".351825697")
 gamma=Q(".89764037")
 eps=Q(1,10**10)
 assert gain>energy and rate<entropy<gamma*energy
 assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
 result.update(
  all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
  pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
  scope="Finite rational inequalities only.")
 print(json.dumps(result, sort_keys=True))
