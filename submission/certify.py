from array import array as AR
from bisect import bisect_left as _bl
from operator import lt as _lt,itemgetter as _ig,mul as a0
from itertools import accumulate as AC
import gc,json,math,sys,lzma
from decimal import Decimal as Dc,getcontext
getcontext().prec=50
gc.disable()
PH=json.loads(sys.stdin.read()or'{}').get('phase')
EN=PH=='entropy'
from fractions import Fraction as Fr
V=range;bs=None;VF=V(1,17);VR=V(1,16);e2=1+1e-12;e3=1-1e-12;e4=1e-14;e5=1e-12;G9=10**9;e6=1e-11;e7=1e-15;W4=10000;W3=1000;VA=V(1,8);VB=V(1,9);VC=V(1,5);G2=lambda f,e:[[f(x,y)for y in V(e)]for x in V(e)]
a2=V(13)
aD=V(16)
aE=V(17)
Dx=V(17);Ex=V(18)
V2=V(2)
V3=V(3)
aG=V(39)
V8=V(8)
V9=V(9)
en=enumerate
aa=float
mx=max
mn=min
su=sum
ab=abs
ln=len
pr=print
zp=zip
dp=math.sqrt
aB=math.fsum
NA=math.nextafter
oo=math.inf
def iV(fr):
	lo=aa(fr)
	while Fr(lo)>fr:lo=NA(lo,-oo)
	hi=aa(fr)
	while Fr(hi)<fr:hi=NA(hi,oo)
	return lo,hi
iA=lambda a,b,N=NA,o=oo:(N(a[0]+b[0],-o),N(a[1]+b[1],o))
iB=lambda a,b,_NA=NA,_INF=oo:(_NA(a[0]-b[1],-_INF),_NA(a[1]-b[0],_INF))
def iM(a,b,N=NA,o=oo):
	p,q=a;r,s=b
	if p>=0<=r:return N(p*r,-o),N(q*s,o)
	v=p*r,p*s,q*r,q*s;return N(mn(v),-o),N(mx(v),o)
def iD(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return NA(mn(v),-oo),NA(mx(v),oo)
def sg(x,y):p,q=x.as_integer_ratio();r,s=y.as_integer_ratio();return p*p*s-r*q*q
def iQ(a):
	assert a[0]>=0;lo=dp(a[0]);hi=dp(a[1])
	while sg(lo,a[0])>0:lo=NA(lo,-oo)
	while sg(hi,a[1])<0:hi=NA(hi,oo)
	return NA(lo,-oo),NA(hi,oo)
def iL(a):assert a[0]>0;dw=Dc(2).ln();w=Dc(10)**-40;lo=(Dc(a[0]).ln()-w)/dw;hi=(Dc(a[1]).ln()+w)/dw;return NA(aa(lo),-oo),NA(aa(hi),oo)
def iP(k):
	q,r=divmod(k,16);a=aa(1<<r),aa(1<<r)
	for _ in V(4):a=iQ(a)
	f=2.**q;return NA(a[0]*f,-oo),NA(a[1]*f,oo)
def aC(n,bJ):u=2.**-53;g=n*u/(1-n*u);return NA(g*bJ,oo)
Z=.0,.0
O1=1.,1.
def iS(a,c,N=NA,o=oo):return(N(c*a[0],-o),N(c*a[1],o))if c>=0 else(N(c*a[1],-o),N(c*a[0],o))
aA=lambda a:mx(ab(a[0]),ab(a[1]))
def aR(a):return.0 if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def ai(a):return(.0,NA(mx(a[0]*a[0],a[1]*a[1]),oo))if a[0]<=0<=a[1]else iM(a,a)
iw=lambda c,r:(NA(c-r,-oo),NA(c+r,oo))
def ig(v,s):n=int(round(v*s));assert ab(v-n/s)<.4/s;return NA(n/s,-oo),NA(n/s,oo)
def am(ts):
	a=Z
	for t in ts:a=iA(a,t)
	return a
es=lambda f,a:mx(f-a[0],a[1]-f)
aO={}
for _k in V(-320,321,37):_a=iP(_k);_v=Dc(2)**(Dc(_k)/16);assert Dc(_a[0])<=_v<=Dc(_a[1])
_LN2D=Dc(2).ln()
_LOGT=[0]*512+[aa((Dc(j)/1024).ln()/_LN2D)for j in V(512,1024)]
def bo(x):m,e=math.frexp(x);j=int(m*1024);u=m*1024/j-1;return e+_LOGT[j]+(u-u*u/2+u*u*u/3)*1.4426950408889634
def bK(k):
	v=aO.get(k)
	if v is None:v=iP(k);aO[k]=v
	return v
ly=[1.]*(1<<15)
_e='^x=m)SG7#aP=.zo{[07s<r6dc8<t^u)wX4~gQ<)KYQIS*%jo ?l`I7-c6Z#x/X_9G[e0 Hiz8ES.Vv#_|^$Vp} VrCm:RcS;w.cgE?75dr*+@Je* Pe}9$e%]/0Ki8m_OjqZ/174nP8$GUA)b,z21k,l`|l@JK+xUm^ysjQftdGV,]o[ NK 4<^wVVNrGI*d ZaeYW<G%kll=r)Fh JP+|I7ZZQ~:8JiD/^pT{Vm.dykF6S6+4B5j4v3X{6>Y4n$K<t6u4mA* u2`G&P"u.q)Mt%3sli*k~~4j]sGA<(=|xx;E@PpU%El>N~_Nj3CY`?r[zCCa+B,Tfa/jCH>/ql,6~e*jSzRO>^;7,t)1Eb|.uprWg/uL6g^6>iqbt*_-z*wwk@EkB+6WLB9uA_2<GN+m#?Qr8}fxE!PeIt1Ltv"g^>lYEU[jU+ORGu6T Ve#^lTJIzJCP&RH04IL}zOjpb^6`z#7rx_}Ru!oH5MmCzlVQ9>TWmruO{HvGh!#$hKiE35Wrt]xNw!:d%i*F5a-Koon*2Mis=nHu62mQ5F5{o^W+@jsE1s[}YF18jPuUuhX@sLkdxjf2?xcIW 0McBgN2D R,tdthCsO@tY ?9"F%9irMQPtg-`)"{LHyh{&@;Za,G"_|3]`rZAle<^0/Gmn5YK]c7tc|B8ka!TNH1&D8M]<sQbZmv`3@fHNob~OqxGx:RhDa!B~w{GE6=;"Lc%M2YWg.eHa~X%eg0"]dOGnC$U1F9)^i#7#(]#7fUm(RNo#K54`9J^=qyQ:hWqG~/Pr%D{~3lSf1(1Fb,u])$Xt4&V8 }8D(rZJKs82`i1dS[1!4a<eJ8!f!FwT Of1W22K?6Ae%(!X%H`S QJC4?M9ruX~S490=~La:H]?-u,[[ea:U$C@ptZkg.LPt~=yJqN8J{Fi2bC~6}z3Iyj9BYXc2%Oo*tI)L0Qyvypi3CSQkScl0Ag([XG$Xn|@3b$O;c0"Y #@O1;&@dl)x6XO#{rj5n07rlZBvi,&3Y8<{B4w/b7g_xx5!<EexRTA,0#W"4^0/IMa;aeNo>QqJt7<Q;=?P:<;FQb)B%7bV[/-#gKfn{5*J:uwj^IB$|CO;d?xD$R`Ze.X pW`PvSgsZ9nC97u&G/WdJ~X= 7`DrpZjGVJiJ15t{aZQln4ef#Jc7n(Q>{(7rz-!#p;x4SfCakeMkDVr,IODUVm* m}aZm(F={cId`j.((sb{8D,:a{n0P^[KxgB0!]vhFhu/"@+9MI-9zCpE*U{" j3HTJnHMcGly)-UOKmV,!s>">CVPnThXzUg<B4LdzD&ja`Ffr?EH$:,6>:&3B@!,"8azkVDh_E 4A.l6*$5(-tp61jSSxNne?Pe-"[ESC9jFTtBBgymFxAamrjDzzqj*(D=>.Gv7vyI]PM_1hOAR3<ZM-YsERpH^?5lKwXNFT"L)17J.[}aw^DoGy4!N]B(sP#NxmZK&&6R_QO[g>Y)3SMr[&^q"up:I[*0HAe"],r=*zYx;O_G^s;Iuc1:_2<Ehq<F{B)+]ih)vZ/]*|yb~Dl~UBpB}"pwK`9[AV_@L `bx(NK _eL-Em*Hw]p.qy#w5/NrX+.ae`K.J6dj<,OzLdK6?W>xKlZ/R+nV0B@|T~P7I7Zyta[m;:t]2:m8,N4,Uf]~U5IsN03avH[Ae487M!=4bUVO^N?{3Uil5W;ue%y@IE!oq-r|m[LH*?B6zc*:;J8zUZ>6>hXE,J@2L})d 3M<pwRG}3Pk;^jT.>9/E.WE<3Sn{9i;B{gPfF6qNk+ilI)%wjr2W{CJ!SDofbtC{eNcZ)f=tu;`v^*>C"qMnqOgL#j=HYDoO}?[,lH<j0kDn<x+l,DDN[(lZsx(@UkyClhhgBOLIEX{S5Y8]ZrvZ whnD}N=6{W,CS+/Srg4/@J8:,S  bZSDn6ZD$|9ss"B=2NdO;~eMOik`CW"=avllU@q^K6lU0`Xf/O~CTdLP{QXg>4CSR`Vd#wG(B}gQBSqQ.9(0p~a9x/j6}z5AapaEbRwh{*Kj|CyJ>;pH5>l&rNl5r"WWi%_Qc*~XvvS4uY-A%C+D@u7P kE8x4!/D*@z;GzV8o&(qerTDP-r39TkAONZ"5`#k60"W.1el/$uwq6:5K`aA^`{:qrc"#a||(`a[Sf{#:`JL(HZp"9p497.8A{TWEbV2pW4(?y~uFD@d6(^{!/yBFDYQ?Q(;l^!qx8gt:c8];H!4Pus#*Lg2JaT^Hh$L@O06(+l#}TsRkV6ASD6yrw`(j@4^oD ~^.jfi?V!Ol?<T(iE1+AT%NT1OU0mi_L!@nX~6MwmHJ:*8 c+]F,Giv,QNMG+S"],)k~y"_^W}S)Lu)bLW:u0wEEYu3$|((6IYCK7A7ZgZ2ZTz$<]tryc H&DZU{.`zr1K!r7u5Qup*"Ghg5$:}7|%JP4wU P{sru 7U$}zkj4N&)Z"UqICwYM#^bKqK>fP|i=AS.*[EL2@60nMG*yuV&t1SD !s>*0?{-%M}OQJ[LK CRD&YAA3MEhO`0)=`6{EFM44&{Y:[ qTxF3k6o^Z-rz==s3&f,zyz]N.emrd[)d<vnm#WqtTNW3a{c|y Q*A$LDNNgO!o_LH=<LOxuR^r4,pn1hUN)@.0+#4n"F;9IH,n46^ qny3;?/SHRf-"3kY#kS]U7r|f^KCmObHk}k>"-%{>:Wwha2? G~=k_6<Pr]]TH02])3Xl`!RJNx"6a DYc ba${_5`YK(&!-{.G;Ym8lhHte}Yiu{T*Vca?PO}T&)7VvN=PL?rawi+WspR`@]}[eGR3t7f}c)b{x1kVSS=2S=%@z6z$mooK9kuj,2*y_5rQrsTk6o53let)v(X4m&FnWuz4JBc~Kq+VdVxSB*2B/!8~l~tUff]EZE. ej&nesz)!XY#G2<c`/jH*YxwN$- Yxm!cO!X@p2Fe4 <(x}`[&3L%"mCG~@OC lRIF^W3Q~2pXDBq7hc Eh^Smj8=Yy 1:vw,5%V5;uDc*a37yIK<5_WeB$GfGvJJ"&,ecNv*[TKP7_?u4oEbZ37=SuT+G2z{8)j7a.(m}?S Xu@$9JKs7;^(6=<SFk0:$`nHPMrhCIM]w.0(D: D38p-SPNA7&dpO9/#9&?P>]ZulMF?m}KoSLMb6=Cr5@@l6vaQmd`wCI)X]$]m] $hEl618L :Bc:Gw/!n^-,sVS:NA:uFCc@*9-lU?x(lT`<-;?d420EhVV2R u3xaQL+i;ga[GgVa!m_/{rrcabHk M-|I:>*{WF{[5P|0<FP&jxX}q t@&LHB.2>!SJ,,Gh~dr#=ll?Hj&E0Kq`J6G{va=wd]]5ih}YP<xkL8vmxtA(]mA,o-3jAn7aLQE6;.:I%XY^l,q@NrDd4=)W}34Uh{^=TN_G8CJiP9F_]B*{mf#deC{*vIcrPWBx|i?o1eZJe{I:1[yf*4X5u$)z3&J`;qR.y[N=R>qNL9_QyX@TqbtDU[kfofK,yHy,;(b!QKM*)^][TKM4hIVpgLg>,"az,`Z}};cd@{QW:H@wrSS~G(/Of"W~MPeg}D(&B2RNPadB{kp")lTo}ZU{!F+w@QL?u#!*<D.[A88{T`%W6&_{w*_lAnL*awFNxZ=#]M5.d?IK/^y4Yxp;[y"9>&gIDwGZhKlY*5n/35%$GOXhTeQj%}QJ#H.(^*cx^[6ath|gveO+w8|oD*{}uFtO[@e0]Ydke.Sq_SHjuh]0mibDF7(:1E"f1knz^`_cj`3Ah?6K3KBpF!!9@FI_*/B+2R:GunXDbmrQlE *|D.<J-&ch:}]#6)L>.|MqM__8O9BD7qQ=Phi)3TK7"iRkrELRWJm>NjKPpSwic1M7u+m3/RZ:X{YHGY10;!A-$n_![N.Tk,sl6W!2nf@A|hQFO=BG"XDzgUSxHK%vF_.2)03HXRDnv{4mA75IRi-@f H7a9R-H9mj?h,8Nh2?9<348x.EO#^_%Vg_Se5:_oL!w)| =)0G6nO+iak4wgF]tJyos`>bNn`b)D:+?.BF?}EV:?TX<sQbH"Y>2W7GtY,~`Qo[{3LFv&Qv58wb%s<MhYVr3b$QE2E*@IARQm9$3;;J&]n]{>9TS,"_x#{,S_.b";5&4{HcBZzJQ4t.94k-@D]q{*rMzlb1n<^N/;,:%~OD9^5~%h/FEnDu2(OwZ`][PE%9h>? <K]<8lQdJgodttB#BpK[XDh-/)YLz(D V"&Vtk`P?.wm^ ^Ta-l/R+=H}T^9W(WC)Dno!WYw];!W:%1nV3H:0Zn,t_TS}4-].X^BH^zXX!iUT-t[?nLh|X+V4=#C-(HTF$:TR1ex~F=ylsN}gAF-T0.b+95U`-.,JPwdU<Q79S38Dvn@0(!wpO9NX>24?4ESMQIz4wf1+xcg)n2-Z4P[f;[1&`B:@+u_N?$r~lEtW7eg7qn 9ekVw*DFha($=cr+HszTdDtY|Yc?6nKh:lflwJ$X9DItj`mKC++/q3,)m&:lh-o)Gm-F-{bCE}:zpdB[)j}cYt)1gUA6=MBl4`W"d9Yhq~l!=&l%+{ffGrc:GBA/5f"xn7<f4/;Emf+k}4$dg!ZW/W*`-$p6!"[]~~/M2oQv^|;I67eg:ab{Onw`PJchNNK8,"rH/M+OP|<b.%Ha2g!{JVGj8UPJ0ouMcsLi)#i%9Jwxh,xc7&AvK.|)NCzcYU C=="*0.-5"!rWiU=h?]XRqAolOAd|BD5H4lo~{g=i<1r2M(nBs0U{JQs?k"Y]IDSsW(;htzhz#WgP>T<]$[A{3+:c>x"nY(,O>(g?,0%RE*c:9n|bHz~<w-d~W935jgDt5@G9O0/!|QK+r`G+W!@(k<//@e,i!ThyxHFp9bpY`7*Ga?omLywqffFY%vn0!+DZR+{ PdUI/{vcZf+GAP<Z2CDJzsS0WS,|P,rJvoV0^b9(2zmcGuhhvj4G?6j3Fd1A}Lu^|NB`&zhE.1&S-yD4XY&+h ok|IKD*z5<mV4xy(s:Rs2d*-6t5uW-Wcn-8Qk}bG;j6!)mr]U;51) mL-y-5z$af<~j&^D_Brp}!LhB~$M23.m-?Dh0O*.r`3MTAbUrafx}>HnHuf.Q}c`}- 0Jgom(+Wdy?_=xc[6,NO_-MdM<S*15*zXRpr-+Ofs]NAA]Y4|N(QG?X%$HK_?U"1o.`JJ8<59$:Iy-9N`H(KS0(;6>?A*Ff|!Q@ozp~$W G1a*%gaP:31#nN /=M:l<<1K#Aa"YYQ9XZ/NmxOxe8ygsnx]*:B],AFsxbJOf*+T4Oyicu3"-?WoGJ%sjp(DjAJF76F<;qA:< |9wDwRuuzJjLB.pW ;^r9z:R}T`9W&-}`_{p(9ZPM{8[GW@=%k2=dor,gh{asJ]$}uc6fk!?C9^hy1Ln20O?T9"iFF7}e|r*>zZrTu;xC/F R7!IuK?~ql81dgq#!6?JCkNkEWl_)VFcGo2=L=t>z~0#JZ;W}]IY{1&pO@V8%WwC1OefP%6cmh0-eMU8@~f3{0(mCIRo7 UH*)|V-fhKOWTXrF/PC(XOBFgH[D;kUmYpy !0nU:IVK}#L2>(vd;,[|/1@NJ{"$u^sD%vL1-ptLG:J%n6M9}mNAEmc41=g+A-Iamr/S87HfLYi<al!;Am_l<=E=/#q3e{e cSl)(Ozd,oE?^.,aT<8#pup/$p8TQXf3R!|t:Sg:<SrjbZ<=!sKNjdq~8LH_6zV#:kXR_.wkN{Dl8,gmBoCS%(-g>Pa5 .inzxtDdhy[mCNG6Cej}Wge=_kJpl(|zxjj&-wy=_ic!C&b^6Xl]c7~-W"xiV,RE[]&[C~~4~m8"?c@ld]V<0Cjw];/%XjSEM/WVZ duvpdmQy&Sn1O2^RAF@.TP1yO(Dz 2]#FVvA.(}NXDif!W_${L+eG|r[ BU<4z+=7Y7DU_@_fk:Zq>.^<D-L3BK*|%k~`9W[@tCTda:K2g3S]/|Xzf-p1vu^?=2!gpHj[0bA]q3s)iss`@{VI&A::vvo1%L4nul>&2a$?=3O7W7R[x]K!,mg-pe?,T%@eVbgyV@~p 0,J3W%F:;%_{];6Q(nNqE.mCbUi0TTu8`#4Pq~Kgu!L?k^$}PMFUS&$# IWj "}&mTJM9p*:R:zm[aBf3r9#kmT>jH.YCgr_>BDT=;6! P:-QUW|;qsJ%C81FIVNO533;*N~:$eEp$dk|83fjp_,QZigRB"~jdUenzrzGX7Or |yUKl5K9Q4Lw1H9HE>0Uz#g.1D]9&5XHUK57xk1<6 hFn*%>sE.-sF}ZFzi|vx;B}qq`U*Kavk<)5x!^zcJp%SUj8}INk_edzGHl`oc6}*JB>#$sN6[de}/14RFe6j*H|oMY8`U`=aNI(4v ]_<lps`1$aM$rDj#U-/z!PbiK#BIRcc.~C0#s0A-ow/kCP^U"<PAvFZikA~=yLz.25ZrAVx$L1^cWLx,0}RvR(4<07O y*s=]4pye/b7M@"%/0}isdA 75pP{]R#/OzOd1)E;T_aG*J%)xrb}^*WD1t[ 9297etB^bE a)so 76S~OA(efY R3EX*5, k:]ISW`I+Y2/p3cK@ ChWdinWrDl=3 m?2)Jc"- PWfSQ&|vYSn_dQub.Rf=T&JA,;7[psx:TzzYk4V*{ ,jd@D4xSA&2GmF`7yb04k=grS#CC#Vvc>cN}B<WcxT3B.q_,5>V"m|)N^|T .]]@d#W%3%.";_daf)_uNYDBTwz!fha]0h>if:aY7_o@5GR~1)a{9kIEtgh!*6P2;SU5;~JO}:cSuix0e#]waCa(n.A]6+xh;%6EJ&e824buDM#VU!&3=?VGng]?!J2~|I]&zdzBOBYvWDy3w+9;#d:Al*$Q$PyK4eLRE<52G+;jO_kLk)Q}w.9$YakDf3>mSHr`J2@V]zbT0RjNUv2b)c]%/4R#yd|1TtLXsEx#NO.v4~]B+8yo$RXR @%GIDRe[L,Ya=^6.JE}#Lw32-:V1hxH#sxHm~pBISM$pRm72pUXa"oXpW@XW .:;k{98(Yo1Iv8<L3*|X;3mv&Ivw6GIT]=R{=mWNki&kiGwj2k-_m~vkwmX![G41b89lj+v!9LHKNuJ8g1It.*nq&5#VS7A40LN;M:~3>B*,G7g`y>UAhK693fqO6*b}{Y$?/nJLkYL*Ft.Ab;T=X(#l1T)QY8;,2,Evy03|w4UinSeD<!R_~sOpR[dA=~C$i{pXm4/pA#Bcz7*m<sY~$j~^b>X"E<[#]5~^ Lg(~#%p( #wn!W`b8VvCB;")f7BvOg /J/Gz;$^2,SDfai:?,o3it==kMB-hy:Jr0!"y:`u)iffF;x*90yj3AxRfPld{|_t}LFNW7!U_`tF^`Ij4;#:J2y*;&/"!V}*qQj"?-cMN^"vxKpE ;38l| Vu|ARD}lpK;,-r$*?Ha;7>R^wnl$?Cp%9;^;X/MR R<&U80i%]fq{n}K=e!l.Cp~fjUiH<rIcJ]aHJ%ED+QOvvzV$44i$KB oQA08I.oE6bc,sSe:9u8Ys+S}zRTj%S:{1*V|q/rBmftR9#A/)Ff@4D-"a[Lj<!hZD$Zh1O?tSr06,5U*Gj-cZnp;(xm/G;65u7Y;5qG!8:-?p7sAHj+5`8+C69`SdZnvs1t5CT^tP1..|A"nf@*T9+wu`p@)B3!N<##FwEwl23Cr/QF/~,`{;:6a s{WY)8Ez(]mtj6M[hC]D&E}:Bo3y?JO[7=IL%9ux6G!;:%@:PmTa?EXq68CELa_?2l1*klv>:RjrF}P/@/@y0]h32+3![tCNWdN}4.]&gBMueJ5aMWq`|WB@/P}Hkx{}Aw8M~<4om4Pff_t^>$CZUw/1.1^G!M.{W/5>Vi&.N[JbKB5E)(;(Z6s)3gVl^-!Dk.xf*O=u+WY/[0SS]$f$?gBdq4m5"UvSfNw=),<="nNlYD${!b)_qLSohYbomfMb2-NA(f:Nh&QBRF=gD;Z{s:OoU?m{LM,;.)"ab51Lk%;z t6=`|e{Q~ik{HKQ5MxHyr"N0B0/@ux7;(G"9f,6#5!/m[&y?h}L%G?grfKv1~^I&=x0T)zAeyn@[yTzR2+g;nl7|^T[nmXj>KqG)hRxCxOdogr6jf{R]mGq]>RP^}^.QE1 /n!j}qDu.!10:G_3%K#4?-<|YRcwz5P3Y?m?J57{5sYgGq7A6x@$YoC{?`s[Fd@Ebm+Xw#xXPHX{n=ZB6!.#)em"xm}2u?S]ew)eVggUm-ppkD:JgIQ]1y<w}|k@6IJP|XA3:r6;JuE$HvNgR?NhHsh6C~8-ROw8N"iFCI?I=gly63Lz3ikX1}(trU4|5C^^at8/yojS~k~f)XiMP+T0icHWAYw<Y[gy(uhUY0oTFp~euYx*=n<c<r"7O7*!#nPs}?OoV}SlhAn`IHR11@Hfg7$I,!d.;f7sRPqF57(oW`?s]<&KA=8b[a<-__#0*c"9vQ.BNc7vY*{;I7,#&q-w?|^X1mUP`<}c]d=y_G-aZg`?6Nt,qPXcsg2V4{f&`8J<=V=S)n.eBTQWuOZ3*WgWXu{utXh!r2Jb@#niRK.joFi/f ^V1Q4]d/H1Jd?Fl,EC.L{#r/9bYw7Sh&`=@hGU5@A$+GVcBf2jaQt4tQ|as{zs3Wyx{7:+bZ/Vq$gPTBy!:pL2RupPZSDqCy)I:VR@at3lpqp}mHk^vr?0km5gAnT(TE/04U>v+&A5rfm`~aKB^t~mHjb9eWg&Sr+(.+|.wVy{ bZqMVC:juF/#>A}!}Cg[;H&wGJOLEHq~qBe>L<;=[sjs[l!s*cie/%mH/.Deo?1Q3/Q]k1%JN3Q)adWTr_j.6vJ&!m|[@`5 wjn$H@D7c9YP|r}RC<1N7FC{u:6PCXMC(f>*t]7 w2pi{fXkAm`7*+e ">ZSp}X6SW5d%2kJPb!R+>i,xQNU%4O^%,0AL7h<M*v-vJ>t>/6tu6Hes(In.Z;`3zS{$|G^3r#7XUp*g,sEV=.F4OgyV>)DnAx/+P5fm9)s$uD^*B#{R<4-sFGuc9;;q~Ora#x #gUR.CyNbi*7V8wda-mc.u7VN|uA]flr0;vYl42Q:M^t`z}Ul&90#o6VN>![;I]RE6b5[Yy=iTsR(|.DFKm Z3;F=cCYuTKnzw[x5 sZ,Hu"$$OD5]q7,H7z4+Rk,U0"5D6g4I*UM4L.@g+IU9*Jt+.g-N^!H&|P&1*PRk`=PZ;Ix7E2w:Y>&?OwJ&-8nK9NM(Qt0F~V@GpoI-JSG0>1Vc&e;eIk<LK)~|`@*=>/x-sS6"=s-"%em>s`Aoh-K^4E/ ,$0F<V3SM$s:CZj1bg;N[Fn^S)SM_7fjqsa<*^EXJ=w[ ,*2|k#0 kzK9F.g>r7Z@O(:GL6B&WjM|G2"B:[l@7Z!]O,-q,^8GQ@WD%9Q)!bV)Rs:VwFEL<_GQnJo]|`=#yp^io;&]E<B[Fq6>X:|>GOv^^h#th1dc%2J44?01B+7)x;-XLQ "Z8EsqX8S/THr$h"hXt_1/[j,~vwIucpv!7 YZO<X(]EFA|~2VSmDSD|2b]*VF`3UU?;"iu[] ZB=t{)jNo$6wX0`o0iOf&?@ *eUNjCIN~reE}7F@6{GZbsT?69zbyC2a@Tous:#Zg{i[}h"6@CDXY}x+&h3O7^E |3y*/b!D]LdtLS9zdm-p68%|lVP6pXnKN0Ua`t@v!BEF|>1K*-7&Q4!$XIuEi2zasSlIQLZR,tYZFdpj=Tz(kZk4]_Kt9Wt}a7MAzfOhBM3{dRESjno7Y79;}fDGnxHi>di9@ oT^Fv2}mvVX$:T;2c0Y 8<!kzKlc^}JakqHl1^;`bNJWmc1/f1%Xuq^rJ:>k?-.M_]7at/5R-lY]Ts}m:>Zb(Hb}C }d//^b27$MG57#Mm!,aGn&j};wYVYG,7hM] )y4Yo15sWc90W3>nwxU)uOj,x#>l}0jw-M=oL>lj^%9fgV)BowOal=..t=5~-S HOV-a [9bD~Qnr0paVW% M}+}:&)3h%ON73>6k8RB;-Yxu7meLcQT(rMLy[3IG.eIe6(OLu<E4kR7lotf!&6(@{Yq)sW~=r >|5Nh@Ia/^!-xPb!a__W%S,@l!"5yJe9Cb`jk~$kS^E}@|xMT:#Muk*M7v3VeU./9<{MC9LO2I[MeUUa$GPLNj@bZJ"]Q"WTgw._l#^>Lda=f~:l&/0C} LM^F+>m!|^,.+7635%~jxKTV^K!TrB J+oR0gX?2FkiE[Yc5a6D7?&>hb; Udj]}?&:1|)~30B^K=BsJ- EEwLn[a8.Ny]f4x dF(+U$k$C@Huc>s?dk_aL(PpfG?l)5y&S5P{]9&Vh>D10+<NcL;7,>{3*n{^vnZ(?n >g)8S`U}U:b"07pCuXi5S|42PA&)G?S&A#9{W>i+B.ZauS{z]CUR6=DMRVg~ATd NPN`}PD=?BKhcfh0Zo+tT%1EllI"svz|e"f 8a7lBR-5^8}UsV<RiEl:T^-gnz]ECR}pY/4w6+.M[.vxHN4]sBJ8OUw7b3Qh2zE-la$fjFkRbn%0f&!-p1pX:;1d>Hh8IQ3[t/L,;Lw,aqxvhHixMmYSqL{95)z1"$QU+boi)xKI5QpKElM7GD&It~E|7L86S))zGpD)2XB<;lHuM(9KYYBggG3,>at({_yH:UO7ZCp~eX?}TKJvRSqIIQ-Gb/3B`vj7]FeJvkxr7h<(}/=Fsn,}<9hK1JUC2c2<D1apI&o3y|Du6#I/GZC-(U}g#pRg(T.U2qeI*64Q4@ypJI(x#8 !q/BpiLUYyX=sq.v1Ug^Y)lR(*Jz(5AE%eZM_4IZRiL#NG-4Bm"Iw^>uws(?Z!aOV-Tr@`y~`RU76Cp#b+"xixT2g}sn8;PZ:E_Z?uLX85Qk1c+SvhS=MNLk]`2|TKc|%05&^9)O.cN9,c1{jnGZ=pwH<S*@54[2|Zu!zn$zry</mKPv:w`_$AKcXun6>2V{d;^Qy*^!0sa}32u:#0Y&/fZ~3|ev3QZ]HXsjsiuwlvV"@S/8g#F6e!~n t+F)0 =P74~uT3^OR[ T cIe{87cYW^YFY)2l^HV)kL_n4UFH!C;^3Ea?m>BR#)vON 3W}HyLIEQmfZ+mw}[m)Aa QM/>b[8@J<qtwOC$VD53@ :knloT(q+P!)Em/HQ}&yYQ9JyJb"LIw<MhIN/H#dgq@}<KwE<m~|,b1zKrnqJX7Tq"y0J|/g**5CC^FS9S-=Zo8Njxo!ejJcL"@0X6N({}7tXt X?Nx^F|+r:@zXs@R`B3z7691~o}omHQ<Hcu)OWxP6E=B9pfFn[w?}o5euE.D[|nr+I61_+(ktx("= YHO:tt2J5=DWDv&$UEQCR7_e}VW.,di|p~IElc^|QidWgfce]^H]bV-bAHCv<Oy9j3;> +&,dP}dMkRhl4Rf{>Qd ,0.sM{ `~8yq}.><<y?1;o][EMilZtpg|( ^<51]dC.bH%_692hwo/I86.d<lZUG2!twFL(dz|JV kW2#>#"R:q4:[Z-G({ZWFtO",_M2,,SAkmI}2T1+Sf7Kq1u?^N9?k$E<iN+roBI /Yoc;%Y!@.ao8K]|G0va{&Z_@a?/m:FB+2<}:e-PF-npo)**Lx6J!gVs;},}OhX$ ^`=Sw';_b=lzma.decompress(b''.join(int.to_bytes(__import__('functools').reduce(lambda n,c:n*93+ord(c)-32-(c>'&')-(c>'['),_e[i:i+49],0),40)for i in V(0,11466,49))[:9344],lzma.FORMAT_RAW,bs,[{'id':33}])
lz={}
_o=0
for(_k,_n)in zp('ray pulse fs codes arc0 c12 dirF flip psi ray2 sk theta c34 cc'.split(),(351,1539,624,1058,630,144,64,860,32,234,336,468,256,6669)):lz[_k]=_b[_o:_o+_n];_o+=_n
bk=lambda fl:lz[fl]
def gb(fl,w):ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in V(w)),'big',signed=True)for j in V(n)]
ac={'cn':231213,'cd':657169,'gn':7798415,'gd':8687988,'be':.0115453632,'ch':.0719290253,'C':.111230734,'D':.560327995,'z':.011621363,'ta':[1.003843665,.982937514,1.015840865,.967760429],'eps4':[5e-9]*4,'sc':[.9990968868,.995524646,.993534894,.992364126,.991525892,.990861655,.990449039,.989340294,.989600304,.989785586],'nu':.997526803,'rp':.351497067,'ze':[0,0,0],'zb':18,'zc':[[0.0003121337214, 0.0003196904205, 0.0003159369816], [0.0004834763826, 0.0004963876786, 0.0004897960794], [8.790490485e-06, 9.025241307e-06, 8.905394021e-06], [2.965317359e-06, 3.321633466e-06, 3.099157318e-06], [8.79046836e-06, 9.025219195e-06, 8.905371935e-06], 4.8343e-11],'eg':20,'lm':19,'po':42,'fl':{'pmin':3e-9,'plong':.03,'Qf':2e-8,'mcl':7e-10,'Rmu':7e-10,'pdet':1e-10,'mDel':6e-7,'abnu':2e-9,'mpiv':.002,'spf':2e-7,'rows':9e-5}}
hf,chi=ac['be'],ac['ch']
C,D,z=ac['C'],ac['D'],ac['z']
nv,mb,aJ=ac['ta'],ac['eps4'],ac['sc']
wq,bG=ac['nu'],ac['rp']
nw,fm,zb=[[v/1e9 for v in gb(f,4)]for f in('psi','theta','fs')]
hg=[v/1e9 for v in gb('sk',3)]
qu=gb('ray',3)
mc=[W3*v for v in gb('ray2',2)]
yg,yh=[[v/1e4 for v in gb(f,2)]for f in('c12','c34')]
md=[v/1e8 for v in gb('pulse',3)]
hk=[v/1e9 for v in gb('dirF',4)]
jg=[]
ts=0
for pj in gb('codes',2):ts+=pj;jg.append(ts)
me=[*zp(*[iter(gb('arc0',2))]*3)]
jm=int.from_bytes(bk('flip'),'little')
zc=[v/1e7 for v in gb('cc',3)]
assert ln(fm)==ln(qu)==ln(mc)==117
assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223
assert ln(md)==513 and ln(jg)==529 and ln(me)==105
assert ln(hk)==16
del lz
cj=0,1,2,3,3,3,2,2,0
W=[1<<cj[i]for i in V9];IX=[(d,n,m,p,H)for d in V3 for n in VA for m in VA for p in V(W[n])for H in V(W[m])]
eb=[(d,i,p)for d in V3 for i in VB for p in V(W[i])]
e=117
XY=[(x,y)for x in V(e)for y in V(e)]
O=[s[0]for s in eb]
Q=[s[1]for s in eb]
kv=[s[2]for s in eb]
kw={s:i for(i,s)in en(eb)}
qv=[(n,p)for n in VA for p in V(W[n])]
cb={}
for pj in jg:
	se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
	for zd in V(se-1,-1,-1):ck.append((ck[-1]+1+(_p>>zd&1))%3)
	gd=0
	for wr in ck:gd=gd*3+wr
	cb.setdefault(se+1,set()).add(gd)
ec=0,50,79
qw=[i.bit_count()for i in V(1<<16)]
jh=[bs]*9
for ge in V9:
	jn=[]
	for ze in V3:
		ed=[]
		for tt in V(1<<ge):
			hl=ze;nx=0
			for ny in V(ge):
				gf=hl+1+(tt>>ge-1-ny&1)
				if gf>=3:gf-=3
				qx=ec[gf]-ec[hl];nx+=qx if ny%2==0 else-qx;hl=gf
			ed.append(nx)
		jn.append(ed)
	jh[ge]=jn
def nz(n,d,r):
	def ak(k):return(d+k+qw[r>>n-k])%3
	if n%2==1:j=(n-1)//2;mf=(1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])
	else:j=n//2-1;mf=(1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])+(1 if(j+1)%2==0 else-1)*(ec[ak(j+2)]-ec[ak(j+1)])
	assert mf!=0;return 1 if mf>0 else-1
fn={}
for(qy,tu)in cb.items():
	se=qy-1
	if not 1<=se<=15:continue
	for gd in tu:
		ck=[];wr=gd
		for _ in V(qy):ck.append(wr%3);wr//=3
		ck.reverse()
		for pk in(ck,ck[::-1]):
			bu=0;yi=True
			for ny in V(se):
				qz=(pk[ny+1]-pk[ny])%3
				if qz==0:yi=False;break
				bu=bu<<1|qz-1
			if yi:fn.setdefault((se,pk[0]),set()).add(bu)
bw={}
dh={}
for n in VF:
	cr=n//2;sf=n-cr
	for d in V3:
		hm=[]
		for yj in V(1<<cr):
			tw=jh[cr][d][yj];tx=jh[sf][(d+cr+qw[yj])%3]
			if cr%2==0:hm.extend([tw+ty for ty in tx])
			else:hm.extend([tw-ty for ty in tx])
		tz=[1 if yk>0 else-1 if yk<0 else nz(n,d,bu)for(bu,yk)in en(hm)]
		for bu in fn.get((n,d),()):tz[bu]=-tz[bu]
		bw[n,d]=tz
		if n<16:dh[n,d]=[(d+n+qw[bu])%3 for bu in V(1<<n)]
del cb,fn,jh,jg
ce={}
for n in VF:
	for d in V3:
		ce[n,d,n]=bw[n,d][:]
		for a in V(n-1,-1,-1):ny=ce[n,d,a+1];ce[n,d,a]=[zf+ua for(zf,ua)in zp(ny[::2],ny[1::2])]
zg={}
def ic(n,d,k):
	au=zg.get((n,d,k))
	if au is not bs:return au
	si=cj[mn(n,8)];a=mx(k,si);U=[[]for _ in V(1<<k)]
	for(ub,tv)in en(ce[n,d,a]):U[ub>>a-k].append((ub>>a-si if si else 0,tv))
	zg[n,d,k]=U;return U
mg={}
mh={}
for n in VF:
	for m in VF:
		si=cj[mn(n,8)];wm=cj[mn(m,8)]
		for d in V3:
			for k in V(mn(n,m)+1):
				cs=aa(1<<k);wf=cs*2.**(n+m-mx(k,si)-mx(k,wm))
				if n>m:zh=mg[m,n,d,k];zi=mh[m,n,d,k];mg[n,m,d,k]=[[zh[q][p]for q in V8]for p in V8];mh[n,m,d,k]=[[zi[q][p]for q in V8]for p in V8];continue
				if si==0 and wm==0:uc=[[.0]*8 for _ in V8];ud=[[.0]*8 for _ in V8];uc[0][0]=cs*su(map(a0,ce[n,d,k],ce[m,d,k]));ud[0][0]=wf*aa(1<<k);mg[n,m,d,k]=uc;mh[n,m,d,k]=ud;continue
				Un=ic(n,d,k);ws=ic(m,d,k);uc=[[.0]*8 for _ in V8];ud=[[.0]*8 for _ in V8]
				for fo in V(1<<k):
					for(ff,un)in Un[fo]:
						ew=uc[ff];ex=ud[ff]
						for(q,mi)in ws[fo]:ew[q]+=un*mi;ex[q]+=1.
				mg[n,m,d,k]=[[cs*v for v in I]for I in uc];mh[n,m,d,k]=[[wf*v for v in I]for I in ud]
del ce,zg
mj={}
mk={}
bz={}
cg={}
ch={}
for n in VF:
	for m in VF:
		zj=mn(n,m);cl=2.**(n+m);jo=W[mn(n,8)];bd=W[mn(m,8)]
		for j in V(zj+2):
			ml=[.0]*192;kx=[.0]*192
			for d in V3:
				if j==0:
					ue=mg[n,m,d,0];uf=mh[n,m,d,0]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[-v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
				elif j==1:
					ue=mg[n,m,d,zj];uf=mh[n,m,d,zj]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
				else:
					hn=j-2;ue=mg[n,m,d,hn];Sb=mg[n,m,d,hn+1];uf=mh[n,m,d,hn];Wb=mh[n,m,d,hn+1]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[(2*x-y)/cl for(x,y)in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for(x,y)in zp(uf[ff][:bd],Wb[ff][:bd])]
			assert all((v*cl*8).is_integer()and ab(v*cl)<2**50 for v in ml);mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=aB(ml)/3.;cg[n,m,j]=[(i,v)for(i,v)in en(ml)if v];ch[n,m,j]=[(i,v)for(i,v)in en(kx)if v]
del mg,mh
jp={}
for n in VF:
	for m in VF:
		oa=mn(n,m);jp[n,m,0]=.5;jp[n,m,1]=2.**(-1-oa)
		for j in V(2,oa+2):jp[n,m,j]=2.**-j
et={}
for n in VF:
	for m in VF:et[n,m]=[(j,jp[n,m,j])for j in V(mn(n,m)+2)]
ev={}
for k in Dx:
	for n in VF:
		for m in VF:
			oa=mn(n,m);cm={};cm[1]=cm.get(1,.0)+2.**-(oa+1)
			for hn in V(k,oa):cm[hn+2]=cm.get(hn+2,.0)+2.**-(hn+2)
			ct=0 if k==0 else k+1;cm[ct]=cm.get(ct,.0)-2.**-(k+1);ev[k,n,m]=[(j,w)for(j,w)in cm.items()if w]
def mm():
	J=G2(lambda x,y:qu[x]+qu[y]+mc[x]-mc[y],e);ms=[[[0]*9 for _ in V9]for _ in V2]
	for x,y in XY:
		o=(O[y]-O[x])%3
		if o:ms[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
	bL=iD(O1,iQ(iV(Fr(2))));bC=iD(O1,iQ(iV(Fr(6))));eA=(bL,iS(bL,-1),Z),(bC,bC,iS(bC,-2))
	def dy(co,eC):
		fp={}
		for(v,(i,j,b))in zp(co,eC):
			if v:
				zk=fp.setdefault((i,j),[Z,Z,Z]);gv=ig(v,10**4)
				for d in V3:zk[d]=iA(zk[d],iM(gv,eA[b][d]))
		return fp
	fp=dy(yh,[(i,j,b)for i in VB for j in VB for b in V2]);lf=[[Z]*e for _ in V(e)]
	for x,y in XY:
		o=(O[y]-O[x])%3
		if o:v=iD((aa(J[x][y]),aa(J[x][y])),iQ(iV(Fr(ms[0 if o==1 else 1][Q[x]][Q[y]],3*W[Q[x]]*W[Q[y]]))));lf[x][y]=iA(v,fp[Q[x],Q[y]][O[x]])if(Q[x],Q[y])in fp else v
	uh=[[[Z]*9 for _ in V9]for _ in V2]
	for x,y in XY:
		o=(O[y]-O[x])%3
		if o:uh[0 if o==1 else 1][Q[x]][Q[y]]=iA(uh[0 if o==1 else 1][Q[x]][Q[y]],ai(lf[x][y]))
	a6=[[[iQ(iD(uh[o][i][j],(aa(3*W[i]*W[j]),aa(3*W[i]*W[j]))))if i and j else O1 for j in V9]for i in V9]for o in V2];lf=G2(lambda x,y:iD(lf[x][y],a6[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z,e);od=[(n,p)for n in V(1,4)for p in V(W[n])];cu={};ui={}
	for(k_,(zm,p_))in en(od):
		for(hj,(zn,q_))in en(od):r1,s1=mx(hj,k_),mn(hj,k_);key=zm,zn,(p_>>mx(0,zm-zn)^q_>>mx(0,zn-zm)).bit_length();cu[key]=cu.get(key,0)+su(v*v for v in me[r1*(r1+1)//2+s1]);ui[key]=ui.get(key,0)+3
	fp=dy(yg,[(i,j,b)for i in VB for j in V(i,9)for b in V2]);lg=[[Z]*e for _ in V(e)]
	for x,y in XY:
		if O[x]!=O[y]:continue
		h1,k=sorted((x,y));ba,b_=sorted((x%39,y%39))
		if Q[x]<=3 and Q[y]<=3:zq=me[b_*(b_+1)//2+ba][O[x]];key=Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length();v=iS(iQ(iV(Fr(ui[key]*zq*zq,cu[key]))),1 if zq>=0 else-1)
		else:bit=jm>>k*(k+1)//2+h1&1;v=aa(1-2*bit),aa(1-2*bit)
		key=mn(Q[x],Q[y]),mx(Q[x],Q[y]);lg[x][y]=iA(v,fp[key][O[x]])if key in fp else v
	def dC(x,y):return(Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%39,y%39,-1)
	mo={};jq={}
	for x,y in XY:
		if O[x]==O[y]:key=dC(x,y);mo[key]=iA(mo.get(key,Z),ai(lg[x][y]));jq[key]=jq.get(key,0)+1
	sj={key:iQ((mx(iD(mo[key],(aa(jq[key]),aa(jq[key])))[0],.0),iD(mo[key],(aa(jq[key]),aa(jq[key])))[1]))for key in mo};lg=G2(lambda x,y:iD(lg[x][y],sj[dC(x,y)])if O[x]==O[y]else Z,e);return lg,lf
if not EN:uk,ul=mm()
def gh(A,B):
	n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for(i,I)in en(A)]
	for ak in V(n):
		uo=mx(V(ak,n),key=lambda rr:ab(M[rr][ak]));assert ab(M[uo][ak])>0;M[ak],M[uo]=M[uo],M[ak];uq=M[ak][ak]
		for rr in V(ak+1,n):
			f=M[rr][ak]/uq
			if f:Mr=M[rr];ur=M[ak];M[rr]=Mr[:ak]+[ba-f*b_ for(ba,b_)in zp(Mr[ak:],ur[ak:])]
	from operator import mul as a0;X=[[.0]*m for _ in V(n)];zr=[[.0]*n for _ in V(m)]
	for ak in V(n-1,-1,-1):
		ur=M[ak];uq=ur[ak];po=ur[ak+1:n]
		for j in V(m):v=(ur[n+j]-su(map(a0,po,zr[j][ak+1:n])))/uq;X[ak][j]=v;zr[j][ak]=v
	aj=.0
	for i in V(n):
		Ai=A[i];Bi=B[i]
		for j in V(m):
			r_=ab(su(map(a0,Ai,zr[j]))-Bi[j])
			if r_>aj:aj=r_
	return X,aj
def pq():
	def aS(A,B,Af,Bf,X):
		n=ln(A);m=ln(B[0]);dA=mx(mx(Af[i][j]-A[i][j][0],A[i][j][1]-Af[i][j])for i in V(n)for j in V(n));dB=mx(mx(Bf[i][j]-B[i][j][0],B[i][j][1]-Bf[i][j])for i in V(n)for j in V(m));Xc=[[X[k][j]for k in V(n)]for j in V(m)];dD=[[ab(v)for v in c]for c in Xc];eD=mx(su(c)for c in dD);rm=mg=.0
		for i in V(n):
			Ai=Af[i];eE=[ab(v)for v in Ai]
			for j in V(m):rm=mx(rm,ab(Bf[i][j]-su(map(a0,Ai,Xc[j]))));mg=mx(mg,ab(Bf[i][j])+su(map(a0,eE,dD[j])))
		bM=NA((rm+aC(n+5,mg)+dB+dA*eD)*e2,oo);a6=oo
		for i in V(n):off=su(aA(A[i][j])for j in V(n)if j!=i);a6=mn(a6,aR(A[i][i])-off-aC(n,off+aA(A[i][i])))
		if a6>0:inv=NA(1/a6*e2,oo)
		else:
			Y,_=gh(Af,[[1. if i==j else.0 for j in V(n)]for i in V(n)]);rho=yn=.0
			for i in V(n):
				rs=su(ab(v)for v in Y[i]);yn=mx(yn,rs+aC(n,rs));rr=.0
				for k in V(n):
					s=Z
					for j in V(n):s=iA(s,iS(A[j][k],Y[i][j]))
					rr+=aA(iB(O1 if i==k else Z,s))
				rho=mx(rho,rr+aC(n,rr))
			assert rho<1;inv=NA(yn*e2/(1-rho),oo)
		dE=NA(inv*bM,oo);assert dE<1e-6;return dE
	dG=lambda a:(a[0]+a[1])/2;an=lambda M:[[dG(v)for v in I]for I in M];Fd=lambda x:Fr(str(x));bF,cF,CF,DF,zF=map(Fd,(hf,chi,C,D,z));PF=1-bF;KF=Fr(2,3);uF=[PF*CF+cF*(1-CF)/2,0,(PF-cF/2)*DF,0];uF[1]=PF-KF+KF*CF-KF*DF/2-uF[0];uF[3]=KF-KF*CF+KF*DF/2-uF[2];tF=[Fd(v)for v in nv];eF=[Fd(v)for v in mb]
	def jF(k):v=[tF[t]**k*uF[t]+(eF[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	mF,xF=jF(1),jF(2);hF=2*(mF[0]+mF[1])/PF-1;aF=(xF[0]+xF[1])/hF-PF;rF=xF[2]/hF;dF=PF+aF-zF;dH=(xF[0]-hF*zF)/dF;dI=xF[1]/dF;qF=[2*mF[0]-PF*(dH+CF),2*mF[1]-PF*(dI+DF),2*mF[2]-PF*CF,2*mF[3]-PF*DF];eG=(PF+aF)/dF;sF=[Fd(v)for v in aJ];pF=Fd(bG);nF=Fd(wq);wF=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(PF+aF)/PF**2+zF*k*nF/PF**2)),1<<58)for k in sF];dJ=1/(su((1-pF)*pF**i*wF[i]for i in V9)+wF[9]*pF**9);eH=dJ*(su(sF[i]*wF[i]*(1-pF)*pF**i for i in V9)+sF[9]*wF[9]*pF**9);b9=[dJ*(1-pF)*pF**i*wF[mn(i,9)]for i in V(16)];bW=b9[:7]+[1-su(b9[:7])];iF=[Fr(round(nw[i]*G9),G9)for i in V8];iF[0]=-su(iF[i]*bW[i]for i in VA)/bW[0];a7=[Fr(round(fm[x]*G9),G9)for x in V(e)]
	for i in VB:uv=[x for x in V(e)if Q[x]==i];pl=su(a7[x]for x in uv)/ln(uv);a7=[a7[x]-pl if Q[x]==i else a7[x]for x in V(e)]
	oF=[iF[Q[x]-1]+a7[x]for x in V(e)];IP,bv,bX,a3,aZ,aU,dK,dL,a4,eI=map(iV,(PF,KF,PF-KF,hF,aF,rF,dH,dI,eG,eH));Iu,Iq,It,Ie,dM,bY,eJ,bt,a1,bA=[[iV(v)for v in L]for L in(uF,qF,tF,eF,sF,b9,bW,iF,a7,oF)];aX=[iV(bW[Q[x]-1]/W[Q[x]])for x in V(e)];Ib,Ic,IC,ID,Iz,In=map(iV,(bF,cF,CF,DF,zF,nF));ky=dG(bv);bZ=mx(mx(aA(v)for v in bt),mx(aA(v)for v in bA));aw=[[[.0]*18 for _ in Dx]for _ in Dx];zu=iter(zb)
	for j in VB:
		for i in V(1,j+1):
			for k in V(i+1):v=next(zu);aw[i][j][k]=v;aw[j][i][k]=v
	pt=[[[.0]*18 for _ in Dx]for _ in Dx];zu=iter(hg)
	for i in V(2,9):
		for j in V(1,i):
			for k in V(j+1):v=next(zu);pt[i][j][k]=v;pt[j][i][k]=-v
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
	gi=[[[aw[n][m][k]+pt[n][m][k]for k in Ex]for m in Dx]for n in Dx]
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];gi[1][m][k]-=v;gi[m][1][k]+=v
	def ju(kx):
		E=[[[.0]*18 for _ in Dx]for _ in Dx]
		for n in VF:
			for m in VF:
				E[n][m][0]=-kx[n][m][0];E[n][m][1]=su(kx[n][m]);yl=.0
				for j in V(2,18):yl+=kx[n][m][j-2];E[n][m][j]=yl-kx[n][m][j-1]
		return E
	di=ju(aw);uw=ju(gi);gj=mx(su(ab(aw[n][m][k])for k in Ex)for n in VF for m in VF);lh=[[[[[.0]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3];yn=0
	for d in V3:
		for(ba,(n,p))in en(qv):
			for(m,H)in qv[:ba+1]:v=zc[yn];yn+=1;lh[d][n][m][p][H]=v;lh[d][m][n][H][p]=v
	ee=[[[[I[:]for I in lh[d][n][m]]for m in V9]for n in V9]for d in V3];mr=[(n,p)for n in VC for p in V(1,W[n])];mt=[(d,mr[ba],mr[b_])for d in V3 for ba in V(ln(mr))for b_ in V(ba+1)];of=[[[[[.0]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
	for(v,(d,(n,p),(m,H)))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
	for d in V3:
		for n in VC:
			for m in VC:
				li=of[d][n][m]
				for H in V(1,W[m]):li[0][H]=-su(li[p][H]for p in V(1,W[n]))
				for p in V(1,W[n]):li[p][0]=-su(li[p][H]for H in V(1,W[m]))
				li[0][0]=su(li[p][H]for p in V(1,W[n])for H in V(1,W[m]))
	if EN:return{'SW':ee,'JT':of,'ex':di,'fs':gj}
	fq=G2(lambda x,y:of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else.0,e);T0=G2(lambda x,y:lh[O[x]][Q[x]][Q[y]][kv[x]][kv[y]],e)
	def dN(T,s):return[[[[[ig(T[d][i][j][p][H],s)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def eK(T):return[[[ig(T[n][m][k],G9)for k in Ex]for m in Dx]for n in Dx]
	bN,dO=dN(lh,10**7),dN(of,10**8);dP,dQ,dR,Iuw=map(eK,(aw,gi,di,uw));bO=[[ig(v,10**7)for v in I]for I in T0];aV=[[ig(v,10**8)for v in I]for I in fq]
	eL=lambda T:mx(ab(T[n][m][k]-round(T[n][m][k]*G9)/G9)for n in Dx for m in Dx for k in Ex)+1e-18
	raw=eL(aw);eM=gj+17*raw+aC(20,gj);cc={k:(bz[k]-(eN:=aC(200,su(ab(v)for v in ml)/3)),bz[k]+eN)for(k,ml)in mj.items()};cd=mx(bN[d][n][m][p][H][1]for d,n,m,p,H in IX);ci=mn(bN[d][n][m][p][H][0]for d,n,m,p,H in IX);bB=mn(iA(iB(bX,iS(iB(Ic,bN[d][n][m][p][H]),.5)),dO[d][n][m][p][H])[0]for d in V3 for n in VC for m in VC for p in V(W[n])for H in V(W[m]));bP=[am(iM(bN[d][i][j][p][H],iS(eJ[j-1],1/W[j]))for j in VB for H in V(W[j]))for(d,i,p)in eb];b1=[iA(iB(iS(IP,2),Ic),bP[x])for x in V(e)];cv=G2(lambda x,y:iB(iA(iM(IC,iS(iA(bP[x],bP[y]),.5)),iS(iA(iM(b1[x],bA[y]),iM(b1[y],bA[x])),.5)),bO[x][y])if O[x]==O[y]else iA(iM(ID,iS(iA(bP[x],bP[y]),.5)),iA(iM(b1[x],bA[y]),iM(b1[y],bA[x]))),e);del bN,dO
	def dS(oh,Is,mw):
		jv,u1=Iu[oh],Iu[oh+1];wz,v1=It[oh],It[oh+1];m0=iA(jv,u1);kz=iD(iA(iM(jv,wz),iM(u1,v1)),m0);xa=iD(iB(wz,v1),m0);dT=[[Z]*e for _ in V(e)];dU=[[Z]*e for _ in V(e)];det=cw=oo;dV=iA(Iu[0],Iu[1])
		for x in V(e):
			for y in V(e):
				if(oh==0)!=(O[x]==O[y]):continue
				s=Is[x][y];assert s[0]>0 or s[1]<0;sn=1. if s[0]>0 else-1.;pu=iA(jv,iS(cv[x][y],.5));mi=iB(u1,iS(cv[x][y],.5))
				if mw:mi=iA(mi,aV[x][y])
				rb=iM(ai(s),iD(dV,iA(dV,aV[x][y])))if mw else ai(s);arg=iM(iM(rb,iM(jv,u1)),iM(pu,mi));assert arg[0]>0;pw=iM(iS(xa,sn),iQ(arg));W0=iA(iM(kz,pu),pw);cf=iM(ai(xa),iM(rb,iM(jv,u1)));X0=iA(iA(iM(ai(kz),pu),iM(iS(kz,2),pw)),iA(iM(cf,mi),Ie[oh]));zi=iB(iM(kz,mi),pw);Xm=iA(iB(iM(ai(kz),mi),iM(iS(kz,2),pw)),iA(iM(cf,pu),Ie[oh]));r1=iS(iB(W0,iM(jv,wz)),4)
				if mw:r1=iB(r1,iM(iS(kz,2),aV[x][y]))
				dT[x][y]=r1;dU[x][y]=iA(iA(iM(iB(ai(kz),cf),iB(pu,mi)),iM(iS(kz,4),pw)),iB(iM(u1,ai(v1)),iM(jv,ai(wz))));det=mn(det,iB(iM(pu,X0),ai(W0))[0],iB(iM(mi,Xm),ai(zi))[0]);cw=mn(cw,pu[0],mi[0])
		return dT,dU,det,cw,kz
	cy,dW,cA,U1,Ikz=dS(0,uk,True);aQ,_,cB,U2,_=dS(2,ul,False);del cv;aQ=G2(lambda x,y:iS(iA(aQ[x][y],aQ[y][x]),.5),e);dX=G2(lambda x,y:iB(iA(Iq[2],cy[x][y]),iM(IP,bA[y]))if O[x]==O[y]else Z,e);Ikr=G2(lambda x,y:iS(iB(iA(Iq[3],aQ[x][y]),iM(iS(IP,2),bA[y])),.5)if O[x]!=O[y]else Z,e);cC=G2(lambda x,y:dX[x][y]if O[x]==O[y]else Ikr[x][y],e);cD=G2(lambda x,y:iA(iB(bX,Ic),iA(bO[x][y],aV[x][y]))if O[x]==O[y]else iS(bv,.5),e);eO=mn(iB(iB(Iq[1],iM(iS(IP,2),iA(iM(a4,bt[Q[x]-1]),a1[y]))),(.0,2*aA(cC[x][y])))[0]for x in V(e)for y in V(e)if O[x]!=O[y]);dY=G2(lambda x,y:iA(IP if x==y else Z,iM(cD[x][y],aX[y])),e);bQ=[cD[x][:]+[cC[y][x]for y in V(e)]+[O1]for x in V(e)];zy=[];zz=[];aj=rz=.0
	for d in V3:ve=list(V(39*d,39*d+39));A=[[dY[x][y]for y in ve]for x in ve];B=[bQ[x]for x in ve];Af,Bf=an(A),an(B);Xf,rr=gh(Af,Bf);aj=mx(aj,rr);rz=mx(rz,aS(A,B,Af,Bf,Xf));zy.append([I[:-1]for I in Xf]);zz.append([I[-1]for I in Xf])
	cE=[];dZ=[]
	for d in V3:ve=list(V(39*d,39*d+39));dZ.append(am(iM(aX[ve[i]],iw(zz[d][i],rz))for i in aG));cE.append([am(iM(aX[ve[i]],iw(zy[d][i][j],rz))for i in aG)for j in V(2*e)])
	del dY,bQ;d0=[[O1 if i==j else iM(iS(bv,.5),dZ[i])for j in V3]for i in V3];xf,ok=an(d0),an(cE);om,rr=gh(xf,ok);aj=mx(aj,rr);cG=aS(d0,cE,xf,ok,om);eP=[am(iw(om[d][j],cG)for d in V3)for j in V(2*e)];xg=[su(om[d][j]for d in V3)for j in V(2*e)];lj=[[.0]*(2*e)for _ in V(e)]
	for d in V3:
		for i in aG:lj[39*d+i]=[zy[d][i][j]-ky/2*zz[d][i]*(xg[j]-om[d][j])for j in V(2*e)]
	eQ=mx(es(xg[j],eP[j])for j in V(2*e));cH=mx(ab(v)for d in zz for v in d);cI=mx(ab(xg[j]-om[d][j])for d in V3 for j in V(2*e));bE=NA((rz+bv[1]/2*((cH+rz)*(eQ+cG)+rz*cI)+(bv[1]-bv[0])/2*cH*cI+aC(10,mx(ab(v)for I in lj for v in I)+cH*cI/3))*e2,oo);L0=[I[:e]for I in lj];Z0=[I[e:]for I in lj];b2=G2(lambda x,y:iM(aV[x][y],aX[y]),e);cJ=G2(lambda x,y:iB(IP if x==y else Z,b2[x][y]),e);At,yr=an(cJ),an(b2);d1,rr=gh(At,yr);aj=mx(aj,rr);bH=aS(cJ,b2,At,yr,d1);del b2,cJ;aH=G2(lambda x,y:iD(iw(d1[x][y],bH),aX[y])if O[x]==O[y]else Z,e);Iun=[iM(iS(ai(Ikz),4),am(iD(am(iM(aX[y],iM(aV[x][y],aH[y][x]))for y in V(e)),(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def a8(M):
		T=[[[[[Z]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
		for x in V(e):
			for y in V(e):
				if O[x]==O[y]:T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=M[x][y]
		return T
	bm=G2(lambda x,y:iB(iM(IP,iS(iA(iw(L0[x][y],bE),iw(L0[y][x],bE)),.5)),aU)if O[x]==O[y]else Z,e);bp=G2(lambda x,y:iB(iM(IP,iw(Z0[y][x],bE)),dW[x][y])if O[x]==O[y]else Z,e);eR=iD(am(bm[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));eS=iD(am(bp[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));b3,cK,b4,bR,d2,d3=a8(aV),a8(aH),a8(dW),a8(dX),a8(bm),a8(bp);del bm,bp,aH
	def a9(B,so):
		cz=[[[Z]*18 for _ in Dx]for _ in Dx]
		for n in VF:
			for m in VF:
				xh=[B[d][mn(n,8)][mn(m,8)][p][H]for d in V3 for p in V8 for H in V8]
				for j in V(mn(n,m)+2):cz[n][m][j]=iD(am(iS(xh[r],c)for(r,c)in so[n,m,j]),(3.,3.))
		return cz
	def b5(B,f):return[[[[[iM(B[d][i][j][p][H],f)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def bS(A,B):return[[[[[iA(A[d][i][j][p][H],B[d][i][j][p][H])for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def cL(A,B):return[[[iA(A[n][m][j],B[n][m][j])for j in Ex]for m in Dx]for n in Dx]
	Irf=cL(a9(b4,cg),a9(b5(b3,ai(Ikz)),ch));eT=cL(a9(d2,cg),a9(b5(cK,iS(IP,-1)),ch));eU=cL(a9(d3,cg),a9(bS(b5(cK,iM(iS(Ikz,2),IP)),b5(b3,iS(ai(Ikz),-1))),ch));del cK,d2,d3;Isq=[[[iB(iM(a3,Iuw[n][m][k]),Irf[n][m][k])for k in Ex]for m in Dx]for n in Dx];L=[Isq[n][m][k]for n in VF for m in VF for k in V(mn(n,m)+2)]+[b4[d][8][8][0][0]for d in V3];Iji=iD((mx(aR(v)for v in L),mx(aA(v)for v in L)),iB(iA(IP,aZ),Iz));bi=oo
	cM=lambda ds:(mn(v[0]for v in ds),mn(v[1]for v in ds))
	b6=lambda ps,qb,l0:iA(iB(iM(iA(IP,aZ),iA(iB(Iq[0],iM(IP,iM(a4,ps))),qb)),iM(IP,iM(Iji,Iz))),iM(IP,l0))[0]
	for n in VF:
		for m in VF:
			i,j=mn(n,8),mn(m,8)
			for k in V(mn(n,m)+2):
				a,b=mj[n,m,k],mk[n,m,k];ds=[]
				for d in V3:
					for p in V(W[i]):
						for H in V(W[j]):
							x=(d*8+p)*8+H;ml,vg=a[x],b[x]
							if vg==0:continue
							vf=bR[d][i][j][p][H];dj=iS(vf,ml/vg)if ab(ml)==vg else(-aA(vf),-aR(vf));ds.append(iA(iB(dj,iM(IP,a1[kw[d,j,H]])),iM(iS(Ikz,2),b3[d][i][j][p][H])))
				assert ds;bi=mn(bi,b6(bt[i-1],cM(ds),Isq[n][m][k]))
	def G(v):return-aA(v),-aR(v)
	for m in VF:j=mn(m,8);bi=mn(bi,b6(bt[7],cM([iB(G(bR[d][8][j][0][H]),iM(IP,a1[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),b6(bt[j-1],cM([iB(G(bR[d][j][8][H][0]),iM(IP,a1[kw[d,8,0]]))for d in V3 for H in V(W[j])]),Z))
	for d in V3:
		for sg in(O1,iV(Fr(-1,7))):bi=mn(bi,b6(bt[7],iB(G(bR[d][8][8][0][0]),iM(IP,a1[kw[d,8,0]])),iS(iM(b4[d][8][8][0][0],sg),-1)))
	del b3,bR,b4;cN=iM(IP,am(iM(aX[x],ai(a1[x]))for x in V(e)));Isr=[am(iM(aX[y],iM(cC[x][y],iw(Z0[y][x],bE)))for y in V(e))for x in V(e)];Ion=[iA(iA(iA(iM(iV(Fr(21,20)),cN),iV(Fr(1,10**19))),Iun[i-1]),am(iD(Isr[x],(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def eV(i):A=iB(iA(Iq[0],Iq[1]),iM(iS(IP,3),iM(a4,bt[i])));B=iB(Iq[0],iS(Iq[1],.5));dn=iB(iA(IP,aZ),Iz);return iB(iD(iM(ai(A),dn),iS(ai(IP),3)),iD(iM(iM(bv,ai(B)),dn),iB(iA(iM(IP,Ib),aZ),Iz)))
	d4=[eV(i)for i in V8];bT=[Ion[mn(n,8)-1]for n in VF];cO=oo;aI=.0
	for ct in Dx:
		xl=list(V(16,mx(ct,1)-1,-1));iy=ln(xl);aW=[[Z]*iy for _ in V(iy)];b7=[[Z]*iy for _ in V(iy)]
		for(iz,n)in en(xl):
			for(vj,m)in en(xl):aW[iz][vj]=iB(am(iS(eT[n][m][j],w)for(j,w)in ev[ct,n,m]),iS(dP[n][m][ct],2.**-ct));b7[iz][vj]=iA(am(iS(eU[n][m][j],w)for(j,w)in ev[ct,n,m]),iM(a3,iS(dQ[n][m][ct],2.**-ct)))
			aW[iz][iz]=iA(aW[iz][iz],iD(aZ,bY[n-1]))
		aW=[[iS(iA(aW[a][b],aW[b][a]),.5)for b in V(iy)]for a in V(iy)];qe,Zk=an(aW),an(b7);bU=[[Z]*iy for _ in V(iy)]
		for a in V(iy):
			for b in V(a+1):
				fo=aW[a][b]
				for t in V(b):fo=iB(fo,iM(bU[a][t],bU[b][t]))
				if a==b:assert fo[0]>.0023;cO=mn(cO,fo[0]);bU[a][b]=iQ(fo)
				else:bU[a][b]=iD(fo,bU[b][b])
		Xf,rr=gh(qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)]);aj=mx(aj,rr);rX=aS(aW,[[b7[j][i]for j in V(iy)]for i in V(iy)],qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)],Xf);aI=mx(aI,rX)
		for(iz,n)in en(xl):bT[n-1]=iA(bT[n-1],iS(am(iM(b7[iz][j],iw(Xf[j][iz],rX))for j in V(iy)),2.**ct))
		fr=list(V(mx(ct,1),8));d5=[[iM(bY[m-1],iD(iB(am(iS(Irf[n][m][j],w)for(j,w)in ev[ct,n,m]),iM(a3,iS(dQ[n][m][ct],2.**-ct))),iA(IP,aZ)))for m in fr]for n in fr];eW=[[iA(iA(iM(aU,am(iS(cc[n,m,j],w)for(j,w)in ev[ct,n,m])),iS(dP[n][m][ct],2.**-ct)),iD(iA(IP,aZ),bY[n-1])if n==m else Z)for m in fr]for n in fr]
		for(iz,n)in en(fr):bT[n-1]=iB(bT[n-1],iS(am(iM(iM(d5[iz][vj],eW[vj][vl]),d5[iz][vl])for vj in V(ln(fr))for vl in V(ln(fr))),2.**ct))
	d6=[iB(d4[mn(n,8)-1],bT[n-1])for n in VF];d7=iD(iB(O1,am(bY[:7])),(7.,7.));eX=iB(iB(d4[7],Ion[7]),iD(iM(ai(eS),d7),iA(aZ,iM(eR,d7))));eY=mn(iA(iA(Iz,iM(aU,cc[n,m,j])),dR[n][m][j])[0]for n in VF for m in VF for j in V(mn(n,m)+2));eZ=[[[iD(iA(iA(Iz,iM(aU,cc[n,m,j])),dR[n][m][j]),ai(IP))if n and m and j<mn(n,m)+2 else Z for j in Ex]for m in Dx]for n in Dx];cP=iD(Iz,ai(IP));cQ=oo
	for n in V(18):
		for m in V(18):
			for j in Ex:
				if j==1 and n==m or j>=2 and j>=mn(n,m)+2:continue
				gl=eZ[n][m][j]if 0<n<17>m>0 else cP;cQ=mn(cQ,iA(Ic if mx(n,m)>7 else Z,iM(iM(dM[mn(mx(n-1,0),9)],dM[mn(mx(m-1,0),9)]),gl))[0])
	cR=[su(aA(aV[x][y])*aX[y][1]for y in V(e))for x in V(e)];jb=Fr(int(round(chi*G9))-mx(int(round(ee[d][n][m][p][H]*G9))for d,n,m,p,H in IX),2*G9);hq=[int(round(T0[x][y]*10**7))for x in V(e)for y in V(e)];hr=mn(Fr(1,10)-Fr(mx(ab(v)for v in hq),10**7),Fr(int(round(chi*G9)),G9)-Fr(mx(hq),10**7),Fr(mn(hq),10**7)+Fr(1,10));im={'pmin':mn(v[0]for v in d6),'plong':eX[0],'Qf':bi,'q1':eO,'mcl':eY,'Rmu':cQ,'pdet':mn(cA,cB),'pU':mn(U1,U2),'mDel':mn(iV(Fr(1,10))[0]-mx(aA(v)for I in bO for v in I),Ic[0]-mx(v[1]for I in bO for v in I),mn(v[0]for I in bO for v in I)+iV(Fr(1,10))[0]),'abnu':eI[0]-In[1],'mpiv':cO,'spf':(Ic[0]-cd)/2,'spa0':iV(Fr(1,3))[0]-Ib[1]-(Ic[1]-ci)/2,'rows':IP[0]-iV(Fr(1,W4))[1]-mx(am(iM(cD[x][y],aX[y])for y in V(e))[1]for x in V(e)),'pmax':iV(Fr(7,100))[0]-mx(aA(v)for I in aV for v in I),'prow':iD(IP,(21.,21.))[0]-mx(v+aC(120,v)for v in cR),'chi_a2':mn(bX[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-Ic[1]),'chi_a':bX[0]-Ic[1],'ds1':mn(dK[0]-Iji[1],dL[0]/2)-(1+a4[1])*bZ,'ds2':a3[0]-(aA(iB(dK,iS(dL,.5)))+Iji[1]+3*(1+a4[1])*bZ),'cup':mn(IP[0]+aZ[0],3*aU[0])-(Iz[1]+aU[1]+eM),'z_h7':Iz[0]-iD(aU,(7.,7.))[1],'rbez':iB(iA(iM(IP,Ib),aZ),Iz)[0],'CD3':1-(IC[1]+ID[1]+3*bZ),'pm_CD':mn(IC[0],ID[0]/2)-bZ,'u_min':mn(v[0]for v in Iu),'pcoef':bB,'tau_min':mn(v[0]for v in It),'epar':aZ[0],'s0':a3[0],'hgeom':aU[0]};im={k:v-aC(20,ab(v)+1)for(k,v)in im.items()};return{'mg':im,'rs':aj,'SW':ee,'JT':of,'ex':di,'fs':gj,'pole':[v[0]for v in d6],'iradii':(rz,cG,bH,bE,aI),'es':jb,'em':hr}
bb=pq()
del mj,mk,cg,ch,jp,et,ev
if EN:del bw[16,0],bw[16,1],bw[16,2]
if not EN:del uk,ul
del nw,fm,zb,hg,qu,mc
del yg,yh,md,hk,me,jm,zc
ft=[]
for _k in aD:
	ed=[]
	for zf in V(1<<_k):
		ua=0
		for zd in V(_k):ua=ua<<1|1-(zf>>zd&1)
		ed.append(ua)
	ft.append(ed)
def hs():return[[[[[],[],{},bs],[[],[],{},bs]]for _ in V3]for _ in V3]
def qg(I,k):
	mz=(1<<k)-1;na=ft[k];ll=k+1;la,e0=I[0],I[1]
	if 1<<ll>2*ln(la):ae={};go=ae.get
	else:ae=[bs]*(1<<ll);go=ae.__getitem__
	for(x,cu)in zp(la,e0):
		key=(x>>k&1)<<k|na[x&mz];g=go(key)
		if g is bs:g=ae[key]=AR('I'),AR('d')
		g[0].append(x>>ll);g[1].append(cu)
	I[2][k]=ae;return ae
def jy(I,l,k,av):
	sy=l-k;ll=sy-1;qh,bI=I[0],ly if av else I[1];n=ln(qh);ae={}if 1<<k+1>2*n else[bs]*(1<<k+1);assert n<=ln(bI)and(I[2]or all(map(_lt,qh,qh[1:])));i=0;hb=1<<ll
	while i<n:y=qh[i];p=y>>sy;b=y>>ll&1;hi=_bl(qh,(p<<sy)+(b+1)*hb,i,n);ae[b<<k|p]=qh[i:hi],bI[i:hi],(p<<sy)+(2*b-1)*hb;i=hi
	xm=[(key,*g,1/mx(g[1]))for(key,g)in(ae.items()if type(ae)is dict else en(ae))if g is not bs];au=xm,ae;I[2][k]=au;return au
def ei(I,av):
	au=I[4]
	if au is not bs:return au
	au=dict.fromkeys(I[0],1.)if av else dict(zp(I[0],I[1]));I[4]=au;return au
gp={}
def ej(A,a):
	fu=[]
	for d in V3:
		for i in V3:
			for jz in V2:
				I=A[d][i][jz]
				if I[0]:ri=1 if jz else-1;xn=ri if a%2 else-ri;fu.append((d,i,jz,0 if xn==1 else 1,I))
	return fu
FP={}
FS=[('f',),0]
EP={}
TQ=[1e-17]*22 if EN else[1e-16]*22
def nb(rj,B,a,l,bx,cz,apr=True,av=False,tL=0):
	P=[2]*9;rk=[.0,.0,.0];fu=gp.get((a,l,bx))
	if fu is None:af=[(a+l-2*k-1,k,l-k)for k in V(mn(a,l))if a+l-2*k-1<=bx];fu=a+l<=bx,af;gp[a,l,bx]=fu
	sz,af=fu;ka=[[],[],[]];T=TQ[tL]
	if tL:sz=sz and a+l==tL;af=[m for m in af if m[0]==tL]
	for rl in rj:ka[rl[0]].append(rl)
	if sz:
		for d in V3:
			if not ka[d]:continue
			kb={}
			for(ze,i,jz,fi,ax)in ka[d]:
				ay=B[d][fi]
				if not ay[0]:continue
				qi=kb.get(fi)
				if qi is None:
					if ln(ax[0])<2:qi=zp(ay[0],ly if av else ay[1]),0
					else:q_=list(zp(ay[0],ly if av else ay[1]));qi=kb[fi]=q_,TQ[tL]/max(map(_ig(1),q_))if tL else 0
				qi,th=qi;br=cz[a+l][i][jz];P[2*i+jz]+=1
				for(x,cu)in zp(ax[0],ax[1]):
					if cu<th:continue
					ad=x<<l
					for(y,dj)in qi:br[ad+y]+=cu*dj
	for(L,k,sy)in af:
		for d in V3:
			if not ka[d]:continue
			fj={}
			for(ze,i,jz,fi,ax)in ka[d]:
				ay=B[d][1-fi]
				if not ay[0]:continue
				br=cz[L][i][jz]
				if apr:
					gq=fj.get(fi)
					if gq is None:
						au=ay[2].get(k)
						if au is None:au=jy(ay,l,k,av)
						gq=au[0];fj[fi]=gq
					da=ax[2].get(k)
					if da is None:da=qg(ax,k)
					cS=da.get if type(da)is dict else da.__getitem__;P[2*i+jz]+=ln(gq)
					for(key,xo,bI,cT,th)in gq:
						th*=T;ap=cS(key)
						if ap is None:continue
						if ln(xo)<3:
							o=xo[0]-cT;dj=bI[0]
							if ln(xo)<2:
								for(r,cu)in zp(ap[0],ap[1]):
									if cu>=th:br[(r<<sy)+o]+=cu*dj
							else:
								p=xo[1]-cT;dk=bI[1]
								for(r,cu)in zp(ap[0],ap[1]):
									if cu>=th:r<<=sy;br[r+o]+=cu*dj;br[r+p]+=cu*dk
							continue
						pp=zp(xo,bI)if ln(ap[0])<2 else[*zp(xo,bI)]
						for(cU,cu)in zp(ap[0],ap[1]):
							if cu<th:continue
							ad=(cU<<sy)-cT
							for(ek,dj)in pp:br[ad+ek]+=cu*dj
				else:
					au=ay[2].get(k)
					if au is None:au=jy(ay,l,k,av)
					P[2*i+jz]+=mn(2<<k,ln(ax[0]));ht=au[1];mz=(1<<k)-1;na=ft[k];cV=ht.get if type(ht)is dict else ht.__getitem__
					for(x,cu)in zp(ax[0],ax[1]):
						key=(x>>k&1)<<k|na[x&mz];qi=cV(key)
						if qi is None:continue
						ad=(x>>k+1<<sy)-qi[2]
						for ek in qi[0]:br[ad+ek]+=cu
	for(d,i,jz,fi,ax)in rj:
		ay=B[d][1-fi]
		if not ay[0]:continue
		if a<l:
			L=l-a
			if L<=bx and(not tL or L==tL):
				rm=1 if 1-fi else-1;xp=(1 if rm==1 else 0)if a%2==0 else 0 if rm==1 else 1;br=cz[L][i][xp];il=ax[3]
				if il is None:
					il=[.0]*(1<<a);nd=ft[a]
					for(x,cu)in zp(ax[0],ax[1]):il[nd[x]]+=cu
					ax[3]=il
				P[2*i+xp]+=ln(ax[0])+ln(ay[0]);A0=ay[0];A1=ly if av else ay[1];e_=0
				for(h,cu)in en(il):
					if cu:
						hb=h<<L;s_=_bl(A0,hb,e_);e_=_bl(A0,hb+(1<<L),s_)
						for(y,dj)in zp(A0[s_:e_],A1[s_:e_]):br[y-hb]+=cu*dj
		elif a>l:
			L=a-l
			if L<=bx and(not tL or L==tL):
				br=cz[L][i][jz];xr=(1<<l)-1;P[2*i+jz]+=mn(1<<l,ln(ax[0]));au=ei(ay,av);D=au.get(-1)
				if D is None:xq=ft[l];D=au[-1]=[au.get(xq[r])or 0 for r in V(xr+1)]
				for(x,cu)in zp(ax[0],ax[1]):
					dj=D[x&xr]
					if dj:br[x>>l]+=cu*dj
		elif tL<2:
			go=ei(ay,av).get;nd=ft[a];bj=.0;P[6+i]+=ln(ax[0])
			for(x,cu)in zp(ax[0],ax[1]):
				dj=go(nd[x])
				if dj:bj+=cu*dj
			rk[i]+=bj
	k_=FS[0],tL;FP[k_]=FP.get(k_,0)+mx(P);FS[1]+=1;return rk
def gr(ey):return{L:[[[.0]*(1<<L)for _ in V2]for _ in V3]for L in ey}
def lm(bx):
	cz={}
	for L in V(1,bx+1):cz[L]=[[[.0]*(1<<L)for _ in V2]for _ in V3]
	return cz
db=lambda x,cl:Fr(int(round(x*cl)),cl)
def gs():
	ea={}
	for(k,v)in(('be',hf),('ch',chi),('C',C),('D',D),('z',z),('nu',wq),('r',bG)):ea[k]=db(v,10**12)
	for(k,v)in(('ta',nv),('eps4',mb),('sc',aJ)):ea[k]=[db(w,10**12)for w in v]
	b_,ot,xt,D_,z_=ea['be'],ea['ch'],ea['C'],ea['D'],ea['z'];cp=1-b_;ba=cp-Fr(2,3);u=[cp*xt+ot*(1-xt)/2,bs,(cp-ot/2)*D_,bs];u[1]=ba+Fr(2,3)*xt-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xt+Fr(1,3)*D_-u[2]
	def jr(k):v=[ea['ta'][t]**k*u[t]+(ea['eps4'][t]if k==2 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	mq,Xc=jr(1),jr(2);ho=2*(mq[0]+mq[1])/cp-1;al=(Xc[0]+Xc[1])/ho-cp;ar=Xc[2]/ho;w=[]
	for kd in ea['sc']:cl=2*kd-kd*kd*(cp+al)/cp**2+z_*kd*ea['nu']/cp**2;assert cl>0;w.append(Fr(math.ceil(Fr(2**58,1)/cl),2**58))
	rr=ea['r'];be=1/(su((1-rr)*rr**i*w[i]for i in V9)+w[9]*rr**9);cx=[Fr(0)]+[be*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in V(1,81)];jt=be*(su(ea['sc'][i]*w[i]*(1-rr)*rr**i for i in V9)+ea['sc'][9]*w[9]*rr**9);ps=81*rr/((1+rr)*(2+rr)**2);ee=bb['SW'];oq=7;mt=su(cx[1:oq+1]);dk=ot*(1-mt**2);xu=[];im={}
	for i in V3:
		bj=Fr(0)
		for n in V(1,oq+1):
			vp=[]
			for r in V(1<<n):
				qf=dh[n,i][r];H=0
				for k in V(cj[n]):H=2*H+1-(r>>k&1)
				vp.append(ot-db(ee[qf][n][n][H][H],G9))
			dn=cx[n]**2*su(vp)/2**(2*n+1);im[i,n]=dn;bj+=dn
		xu.append(bj)
	dl=su(xu)/3;vl=[dl-xu[i]for i in V3];di=bb['ex'];gj=bb['fs'];vq=[aa(v)for v in cx]+[.0]*20;kd=[.0]+[aa(ea['sc'][mn(n,10)-1])for n in V(1,100)];bf,yu,vr,aP=aa(ot),aa(z_),aa(ar),aa(cp);tc=mx(ab(v)for v in bz.values());ne=bf+(yu+vr*tc+gj)/aP**2;R=[.0]*81;qj=[.0]*81;gt=[];fv=.0
	R=[[]for _ in V(81)];dX={}
	for n in VF:
		for m in VF:
			for j in Ex:
				x=di[n][m][j]*G9;k=round(x);assert ab(x-k)<1e-3;dX[n,m,j]=k/G9
	for n in V(1,61):
		for m in V(1,61):
			ja=.0 if n<=oq and m<=oq else bf;oa=mn(n,m);lp=[(.5,n+m,0),(2.**(-1-oa),ab(n-m),1)];lp+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(oa)];ad=vq[n]*vq[m];oh=kd[n]*kd[m]/aP**2
			for(prob,J,j)in lp:
				bv=vr*bz.get((n,m,j),.0);dv=dX[n,m,j]if mx(n,m)<17 else.0;hn=ad*prob*(ja+oh*(yu+bv+dv));mu=ad*prob*(ja+oh*(yu+ab(bv)+ab(dv)))
				if J<=80:R[J].append(hn);qj[J]+=mu
				if J>=1:gt.append(hn);fv+=mu
	R=[aB(L)for L in R]
	ou=aa(be*w[9]*rr**60)*e2;gu=ne*2*ou;cW=[R[j]-(qj[j]*2e-13+gu+1e-18)for j in V(81)];cX=[R[j]+(qj[j]*2e-13+gu+1e-18)for j in V(81)];ke=aB(gt);lq=ke-(fv*2e-13+gu);lr=ke+(fv*2e-13+gu);ov=aa(1-b_-dk-dl)+lq;vs=aa(1-b_-dk-dl)+lr;assert ov>0;hu=NA(1/vs,-oo)*e3;hv=NA(1/ov,oo)*e2;xv=.5*(hu+hv);kf=[];kh=[]
	for i in V3:rn=aa(vl[i]);kf.append(NA((1+(hu if rn>=0 else hv)*rn)/3,-oo)*e3);kh.append(NA((1+(hv if rn>=0 else hu)*rn)/3,oo)*e2)
	cY=[NA((1-kf[i])*kf[i]+2*hu/9,-oo)*e3 for i in V3];cZ=[NA((1-kh[i])*kh[i]+2*hv/9,oo)*e2 for i in V3];kg=aa(be*ps);do=NA(hu*kg,-oo)*e3;return{'ex':ea,'a':ba,'ab':jt,'Di':xu,'db':im,'Rm':R,'Rl':cW,'Rh':cX,'tl':hu,'th':hv,'tm':xv,'B_lo':kf,'B_hi':kh,'Wl':cY,'Wh':cZ,'Gl':do,'pl':[NA(aa(v),-oo)*e3 for v in cx],'ph':[NA(aa(v),oo)*e2 for v in cx],'pm':[aa(v)for v in cx],'fs':gj}
K=gs()
Kt=K['tl'];Kh=K['th'];Kp=K['pl'];Pm=K['pm'];Ka=K['a']
del bz
def vt(n,r):ow=cj[n];return r>>n-ow if ow else 0
def td(n,r):
	H=0
	for k in V(cj[n]):H=2*H+1-(r>>k&1)
	return H
def fw():
	T3=3*K['tm'];ee=bb['SW'];of=bb['JT'];bf,a5=chi,aa(Ka);Y={a:[[Pm[a]/(3*2**a)]*(1<<a)for _ in V3]for a in VR};M={a:[[.0]*(1<<a)for _ in V3]for a in VR};X={a:[[.0]*(1<<a)for _ in V3]for a in VR};el=[.0]*3;gv=[.0]*3;dq=(Kh-Kt)/(2*K['tm']);jj=oo;cn=oo;fx=[None]+[[[[[[]for _ in V2]for _ in V(W[n]if n<=8 else 1)]for _ in V3]for _ in V3]for n in VR];fy=[None]+[[[[[]for _ in V2]for _ in V(W[m]if m<=8 else 1)]for _ in V3]for m in VR];lc=[None]+[[td(n,r)for r in V(1<<n)]if n<=8 else None for n in VR];nf=[None]+[[vt(m,r)for r in V(1<<m)]if m<=8 else None for m in VR]
	for n in VR:
		tb=lc[n];pn=W[n]if n<=8 else 1
		for i in V3:
			de=bw[n,i];tm=dh[n,i];fz=[fx[n][i][d][p][fo].append for d in V3 for p in V(pn)for fo in V2]
			if tb is not None:
				for r in V(1<<n):fz[(tm[r]*pn+tb[r])*2+(de[r]>0)](r)
			else:
				for r in V(1<<n):fz[tm[r]*2+(de[r]>0)](r)
	for m in VR:
		to=nf[m];sk=W[m]if m<=8 else 1
		for d in V3:
			de=bw[m,d];fz=[fy[m][d][q][fo].append for q in V(sk)for fo in V2]
			if to is not None:
				for r in V(1<<m):fz[to[r]*2+(de[r]>0)](r)
			else:
				for r in V(1<<m):fz[de[r]>0](r)
	lt={}
	def ox(m,dr,ca):
		key=m,dr,ca;au=lt.get(key)
		if au is not bs:return au
		qk=Pm[m]/(3*2**m);B=[]
		for d in V3:
			bl=[]
			for sB in V2:
				df=1-sB if ca==2 else sB
				if dr is bs:
					qh=[]
					for q in V(W[m]if m<=8 else 1):qh.extend(fy[m][d][q][df])
				else:qh=fy[m][d][dr][df]
				bl.append([qh,bs,{},qk*ln(qh),bs])
			B.append(bl)
		lt[key]=B;return B
	OD={};OE={};MG=gr(VR);XG={};RQ={};EY={};cF=Fr(str(chi));aF=Fr(Ka);tF=3*Fr(K['tm'])
	def gF(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<e7;return q
	for n in VR:
		for m in V(1,mn(16,20-n)):
			FS[0]='f',n,m;hw=n<=7 and m<=7;bq=hw;ja=.0 if hw else bf;ey=[L for L in V(ab(n-m),mn(n+m,15)+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];ng=MG if n+m<16 else XG.get(n+m)or XG.setdefault(n+m,gr(VR))
			if bq:
				xx,qm=W[n],W[m];assert ja==0;fF=[[[(cF-gF(ee[d][n][m][p][H],7))/2 for H in V(qm)]for p in V(xx)]for d in V3];nF=[[[tF*(aF-fF[d][p][H])+(tF*gF(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0)for H in V(qm)]for p in V(xx)]for d in V3];f=[[[float(v)for v in I]for I in J]for J in fF];nh=[[[float(v)for v in I]for I in J]for J in nF];jj=mn(jj,mn(v for J in fF for I in J for v in I));cn=mn(cn,mn(v for J in nF for I in J for v in I));assert jj>=0 and cn>=0
				for d in V3:
					for p in V(xx):
						for H in V(qm):
							for(vu,dc)in((nh[d][p][H],nh[d][p][H]*3e-16),(T3*f[d][p][H]/2,T3*f[d][p][H]*3e-16)):
								if vu>0:dq=mx(dq,dc/vu)
				qk=Pm[n]/(3*2**n)*Pm[m]/(3*2**m)
				for ca in V3:
					for dr in V(qm):
						A=hs()
						for d in V3:
							for i in V3:
								for p in V(xx):
									vu=nh[d][p][dr]if ca==0 else T3*f[d][p][dr]/2
									if vu==0:continue
									vh=qk*vu
									for df in V2:
										la=fx[n][i][d][p][df]
										if not la:continue
										jz=1-df if ca==1 else df;I=A[d][i][jz];I[0].extend(la);I[1].extend([vh]*ln(la))
						io=nb(ej(A,n),ox(m,dr,ca),n,m,15,ng,apr=False,av=True)
						for i in V3:
							if hw:gv[i]+=io[i]
							else:el[i]+=io[i]
			else:
				aw=T3*(a5-bf);assert aw>=0;qk=Pm[n]/(3*2**n)*aw*Pm[m]/(3*2**m);A=hs()
				for d in V3:
					for i in V3:
						for p in V(W[n]if n<=8 else 1):
							for s in V2:
								la=fx[n][i][d][p][s]
								if not la:continue
								I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
				io=nb(ej(A,n),ox(m,None,0),n,m,15,ng,apr=False,av=True)
				for i in V3:el[i]+=io[i]
			if n+m>15:N=n+m;RQ[N]=mn(RQ.get(N,9.),Kt*Kp[n]*Kp[m]*aa(Ka-Fr(chi))/(3*2**N)*e3/qk);EY.setdefault(N,set()).update(ey)
	for L in VR:
		for i in V3:M[L][i]=[x+y for(x,y)in zp(*MG[L][i])]
	for(N,ng)in XG.items():
		rq=RQ[N]
		for L in sorted(EY[N]):
			for i in V3:r0,r1=ng[L][i];de=bw[L,i];X[L][i]=[vv+(y if s_>0 else x)for(vv,x,y,s_)in zp(X[L][i],r0,r1,de)];k=i,N,L;OD[k]=rq*(aB(r0)+aB(r1));OE[k]=rq*aB([x if s_>0 else y for(x,y,s_)in zp(r0,r1,de)])
	OX={}
	for j in VR:
		if K['Rm'][j]==0:continue
		assert K['Rl'][j]>0;dq=mx(dq,(K['Rh'][j]-K['Rl'][j])/(2*K['Rm'][j]));add=K['tm']*K['Rm'][j]/(3*2**j)
		for i in V3:M[j][i]=[vv+add for vv in M[j][i]]
	u=2.**-53*1.01;Df=su(v for(k,v)in FP.items()if'f'==k[0][0])+FS[1]+260;EF=Df*u;EO=40*u;assert EF<1e-10>EO
	for k in OX:OX[k]*=1-EO
	for k in OD:OX[k]=OD[k]*(1-EF-e4);OE[k]*=1-EF-e4
	dq+=EF+e4;FP.clear();FS[0]=0;assert dq<.0001;return{'Y':Y,'M':{a:[[u+v for(u,v)in zp(p,q)]for(p,q)in zp(M[a],X[a])]for a in M},'M0':M,'OE':OE,'delta':dq,'er':el,'OX':OX}
at=fw()
del ly
ni=0,7,11
oy=[bs]*11
oy[0]=[[[0],[0]]for _ in V3]
for ge in V(1,11):
	jn=[]
	for hl in V3:
		ro=[]
		for _s in V2:
			c0=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<ge-1
			for vw in V2:
				gf=hl+1+vw
				if gf>=3:gf-=3
				te=c0*(ni[gf]-ni[hl]);c1=oy[ge-1][gf][1-_s];xz=vw*xy
				for(bu,pj)in en(c1):ed[xz+bu]=te+pj
			ro.append(ed)
		jn.append(ro)
	oy[ge]=jn
def ds(L,i,dz):em=L//2;az=L-em;dt=1 if dz>0 else 0;c2=dt^em&1;return oy[em][i][dt],[oy[az][c][c2]for c in V3],[(i+em+qw[gw])%3 for gw in V(1<<em)],az,(1<<az)-1
def ld():
	d=at['delta'];ip=[];iq=[];S=[Fr(0)]*17
	for n in VF:
		bj=0
		for i in V3:
			de=bw[n,i]
			for dz in(-1,1):ki,gx,eo,az,bV=ds(n,i,dz);bj+=su(ki[r>>az]+gx[eo[r>>az]][r&bV]for r in V(1<<n)if de[r]==dz)
		S[n]=Fr(bj,3*2**n);assert S[n]>0
	for a in VR:
		for i in V3:
			c3={dz:ds(a,i,dz)for dz in(-1,1)};de=bw[a,i];Mi=at['M0'][a][i]
			for r in V(1<<a):ki,gx,eo,az,bV=c3[de[r]];gw=r>>az;ph=ki[gw]+gx[eo[gw]][r&bV];ow=Mi[r];ip.append(ow*ph*(1-d if ph>0 else 1+d));iq.append(ow*ab(ph))
	ya=aB(iq);rp=aB(ip)-ya*e5;rq=aB(Kp[n]*aa(S[n])for n in VF);bf,a5=chi,aa(Ka);ql=mn(bb['SW'][d][n][m][p][H]for d,n,m,p,H in IX);tf=mx(.0,(bf-ql)/2);gy=[]
	for n in V(1,41):
		for m in V(1,41):
			if n+m<=15:continue
			ja=.0 if n<=7 and m<=7 else bf;jc=tf if n<=7 and m<=7 else.0;aw=a5-ja-jc
			if aw<=0:continue
			Sn=aa(S[n])if n<=16 else.0;zh=aa(S[m])if m<=16 else.0;gy.append(aw*Kp[n]*Kp[m]*(Sn+zh))
	vy=aB(gy)*Kt;yb=rp+4*Kt/3*rq+vy;return yb,rp,rq,vy
SP=(20.1460494229, [0.000179285819, 0.000182615555, 0.000181841889], [4.3089888e-05, 4.1726747e-05, 4.2677327e-05])
if EN:
	Pz={(d,0):1 for d in(0,7,11)};S6=0;Ep=[0];P=Kp;Fc=[0]
	for j in V(1,31):
		Uz={}
		for(c,s),w in Pz.items():
			for e in{0,7,11}-{c}:k=e,c-e-s;Uz[k]=Uz.get(k,0)+w
		Pz=Uz;F=[[0]*400 for _ in V3]
		for(c,s),w in Pz.items():F[c%3][ab(s)]+=w/(1<<j)
		F=[y for f in F for y in AC(f)];Fc+=F,;Ep+=400-su(F)/3,;S6+=(j>15)*mx(0,K['Rl'][j])*Ep[j]
	S6+=2*mx(0,aa(Ka)-chi)*su(P[n]*P[m]*(400-su(map(a0,Fc[n],Fc[m]))/3-Ep[n])for n in VF for m in V(17,31))
rs=SP[0]+Kt*S6*e3 if EN else ld()[0]
del bb['SW'],bb['JT']
def oz(jd):
	def il(ye):
		cz=[]
		for a in VR:
			for i in V3:
				dd={};I=ye[a][i];de=bw[a,i];tm=dh[a,i]
				for(r,pw)in en(I):
					if pw:ep=1 if de[r]>0 else 0;key=(tm[r]*2+ep)*16+(r>>a-1&1)*8+(r>>a-2&1 if a>1 else 0)*4+(r>>1&1 if a>1 else 0)*2+(r&1);dd[key]=dd.get(key,.0)+pw*jd
				for(key,ag)in dd.items():cz.append((i,key>>5,a*32+(key>>4&1)*16+(key&15),ag))
		return cz
	return il(at['M']),il(at['Y'])
def gz():
	bf,a5=chi,aa(Ka);ez={};fa={};yO={}
	for N in V(16,61):
		bj=.0
		for n in V(1,N):m=N-n;ja=.0 if n<=7 and m<=7 else bf;bj+=(a5-ja)*K['ph'][n]*K['ph'][m]
		ez[N]=Kh/3*bj;fa[N]=Kh*mx(K['Rh'][N],.0)/3;yO[N]=K['ph'][N]/3
	return ez,fa,yO
def je():
	tg,aK=oz(1+at['delta']);tM=[[t for t in tg if t[0]==i]for i in V3];tY=[[t for t in aK if t[0]==i]for i in V3];ez,fa,yO=gz();qo=[1-K['B_lo'][j]for j in V3];qp=[at['er'][i]*(1+at['delta'])for i in V3];pd=[[]]+[[u-1]for u in VC]+[[(u-5)//2,(1-(u-5)//4)*2+(u-5)%2]for u in V(5,13)];PL=[0]+[1]*4+[2]*8
	def c4(u,n,ep,f1,f2,l2,l1):
		st=pd[u][:]
		for k in V(n):
			s=ep^k&1;b8=(f1,f2,l2,l1,0)[k if k<2 else k-n+4 if k>n-3 else 4]+1
			if st and st[-1]//2==s:
				d8=st.pop()%2+1+b8
				if d8%3:st.append(s*2+d8%3-1)
			else:st.append(s*2+b8-1)
		aT=st[-2:];u2=0 if not aT else 1+aT[0]if ln(aT)==1 else 5+aT[0]*2+aT[1]%2;return ln(st)-ln(aT),u2
	qr=[c4(u,n,ep,f1,f2,l2,l1)for u in a2 for n in aD for ep in V2 for f1 in V2 for f2 in V2 for l2 in V2 for l1 in V2]
	def d9(tt):
		out=[]
		for i in V3:
			per=[]
			for u in a2:
				dd={}
				for(ii,j,base,ag)in tt[i]:k=(j,)+qr[u*512+base];dd[k]=dd.get(k,.0)+ag
				per.append([k+(ag,)for(k,ag)in dd.items()])
			out.append(per)
		return out
	aM=d9(tM);aY=d9(tY);eg=lambda:[[[.0]*20 for _ in a2]for _ in V3];G1=eg();ti=eg();du=.0;aL=2*Kh/3;OX=at['OX'];om=[[(N,ez[N]+fa[N]-su(v for((j,M_,L),v)in OX.items()if j==i and M_==N),yO[N])for N in V(16,61)]+[(L,v,.0)for((j,M_,L),v)in at['OE'].items()if j==i]for i in V3];nT=mx(3*ln(aM[i][u])+2*ln(aY[i][u])+3*ln(om[i])+9 for i in V3 for u in a2)+mx(ln(t)for t in tM+tY);assert(nT+8)*2.**-53<e6
	tm=[0]*20
	for H in V(20):
		tj=[[.0]*39 for _ in aG];ha=[.0]*39
		for i in V3:
			for u in a2:
				ga=i*13+u;pu=PL[u];aN=.0;row=tj[ga]
				for(j,fg,u2,ag)in aM[i][u]:
					eq=PL[u2];dr=H-fg if fg<H else 0;aN+=ag*((fg-H if fg>H else 0)+qo[j]*(eq-dr if eq>dr else 0))
					if dr==H:row[j*13+u2]+=ag
					else:aN+=ag*ti[j][u2][dr]
				ag=qp[i]
				if ag:aN+=ag*qo[i]*(pu-H if pu>H else 0);row[ga]+=ag
				for(j,fg,u2,ag)in aY[i][u]:
					v=fg+PL[u2]-H
					if v>0:aN+=aL*ag*v
				for(N,ag,yo)in om[i]:
					fg=N+pu
					if ag>0:
						aN+=ag*(fg-H if fg>H else 0)
						if H==0:
							for j in V3:row[j*13]+=ag
						else:aN+=ag*tm[H-fg if fg<H else 0]
					v=fg-H
					if v>0:aN+=aL*yo*v
				ha[ga]=aN
		qs,_=gh([[(1. if ba==b_ else.0)-tj[ba][b_]for b_ in aG]for ba in aG],[[v]for v in ha]);dl=1+Fr(1,10**10);T_=[[(b_,Fr(v)*dl)for b_,v in en(I)if v]for I in tj];h_=[Fr(v)*dl for v in ha];ef=mx(su(t for _,t in I)for I in T_);du=mx(du,aa(ef));assert ef<Fr(1,2);Q_=[Fr(I[0])for I in qs];aj=mx(h_[ba]+su(t*Q_[b_]for b_,t in T_[ba])-Q_[ba]for ba in aG)
		if aj>0:Q_=[v+aj/(1-ef)for v in Q_]
		qs=[iV(v)[1]for v in Q_]
		for i in V3:
			for u in a2:ti[i][u][H]=qs[i*13+u]*(1+1e-9)+e7
		tm=[mx(ti[j][0][d]for j in V3)for d in V(20)]
		for i in V3:
			for u in a2:
				bj=.0;pu=PL[u]
				for(j,fg,u2,ag)in aY[i][u]:dr=H-fg if fg<H else 0;eq=PL[u2];bj+=ag*((fg-H if fg>H else 0)+qo[j]*(eq-dr if eq>dr else 0)+ti[j][u2][dr])
				for(N,ag,yo)in om[i]:fg=N+pu;bj+=yo*((fg-H if fg>H else 0)+tm[H-fg if fg<H else 0])
				G1[i][u][H]=bj*(1+1e-9)+e7
	pa=[su(t*(((1-K['B_lo'][i])*ti[i][0][H]+aL*G1[i][0][H])/K['Wl'][i])*(1+1e-9)for(t,H)in((26,15),(2,16),(7,19)))/16+3e-14 for i in V3];return pa,du
ir=SP[1]if EN else je()[0]
iu=2.**-(ac['po']+EN)
cq=ac['lm']
bn=ac['eg']if EN else 19
def pb(pc):
	A={}
	for a in VR:
		bl=hs()
		for i in V3:
			I=pc[a][i];de=bw[a,i];tm=dh[a,i];fz=[(bl[d][i][fo][0].append,bl[d][i][fo][1].append)for d in V3 for fo in V2]
			for(r,v)in en(I):
				if v:d=tm[r];c5,c6=fz[d*2+(de[r]>0)];c5(r);c6(v)
		A[a]=ej(bl,a)
	return A
def tk():
	global TQ
	vz=iu;ru=Kt;yx=at['delta'];kl={a:[[v*(1-yx)for v in at['M'][a][i]]for i in V3]for a in VR};pd={a:[[v*(1-yx)for v in at['Y'][a][i]]for i in V3]for a in VR};km=[1-K['B_hi'][j]for j in V3];AM=pb(kl);fc={}
	for a in VR:
		fc[a]=[]
		for i in V3:cs=1.5*km[i];fc[a].append([cs*vv+ru*qk for(vv,qk)in zp(kl[a][i],pd[a][i])])
	AP=pb(fc);del at['M'],at['Y'];F=[None]*(bn+1);hc=[None]*(bn+1)
	for g in V(1,bn+1):
		FS[0]=g;bx=(17 if g<20 else 16)if g>18 else g;iw=[.0]*3;Fg={}
		for L in V(1,bx+1):
			pe={L:[[[.0]*(1<<L)for _ in V2]for _ in V3]}
			if g<=15 and g==L:
				wa=2*ru/3
				for i in V3:
					de=bw[g,i];tm=dh[g,i];bl=pe[g][i];kn=kl[g][i];nm=pd[g][i]
					for r in V(1<<g):s=1 if de[r]>0 else 0;bl[s][r]+=wa*nm[r]+kn[r]*km[tm[r]]
			for a in V(1,mn(g,15)+1):
				b=g-a
				if b<1 or F[b]is None or g>19 and L>12>b or g==19 and L>16 and b<6:continue
				if a==L and any(hc[b]):
					for i in V3:
						de=bw[a,i];tm=dh[a,i];bl=pe[a][i];kn=kl[a][i];fe=hc[b]
						for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=kn[r]*fe[tm[r]]
				for(l,by)in F[b].items():
					io=nb(AM[a],by,a,l,bx,pe,tL=L)
					if L==1:
						for i in V3:iw[i]+=io[i]
			by=[[None,None]for _ in V3];kp=False
			for i in V3:
				for s in V2:
					I=pe[L][i][s];aq=AR('I',[r for(r,v)in en(I)if v>=vz]);ao=AR('d',map(I.__getitem__,aq));by[i][s]=[aq,ao,{},su(ao),None]
					if aq:kp=True
			if kp:Fg[L]=by
			del pe
		F[g]=Fg;hc[g]=iw
		for Fb in F[1:g]:
			for(l_,by)in Fb.items():
				if l_>13:[t[2].clear()for r in by for t in r]
	del AM;dv=[.0]*3;dg={}
	for g in V(1,bn+1):
		for i in V3:dv[i]+=hc[g][i]
	for L in V(1,cq+1):
		cm=None
		for g in V(1,bn+1):
			by=F[g].pop(L,None)
			if by is None:continue
			if cm is None:cm=[[AR('d',bytes(8<<L))for _ in V2]for _ in V3]
			for d in V3:
				for s in V2:
					I=by[d][s];c7=cm[d][s]
					for(r,v)in zp(I[0],I[1]):c7[r]+=v
		if cm is None:continue
		by=[[None,None]for _ in V3]
		for d in V3:
			for s in V2:I=cm[d][s];aq=AR('I',[r for(r,v)in en(I)if v>=vz]);ao=AR('d',map(I.__getitem__,aq));by[d][s]=[aq,ao,{},su(ao),None]
		dg[L]=by;del cm
	del F;pf=[.0]*3;cs=[2/(3*K['Wh'][i])*(1-e4)for i in V3];er={};bc={};lv=[.0]*3;FS[0]='Z'
	if not EN:TQ=[e4]*19+[5e-14]*3
	for L in ZL:
		k9=13;q9=7*(L==18)*(EN<1);Z={L:[[AR('d',bytes(8<<L))if L==cq else[.0]*(1<<L)for _ in V2]for _ in V3]};bD=set()
		for a in VR:
			wa=2*ru/3
			if a==L:
				for i in CI(L):
					de=bw[a,i];tm=dh[a,i];bl=Z[a][i];kn=kl[a][i];nm=pd[a][i];iz=km[i]
					for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=1.5*iz*(kn[r]*km[tm[r]]+wa*nm[r])+ru*nm[r]*km[tm[r]]
					if any(dv):
						c8=fc[a][i]
						for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=c8[r]*dv[tm[r]]
			for(l,by)in dg.items():
				if l in bD:continue
				if a+l>19+(a<k9)+(a<q9)+(L<18):continue
				io=nb(AP[a]if L-ZB else[t for t in AP[a]if t[1]in CI(L)],by,a,l,cq,Z,tL=L)
				if L==1:
					for i in V3:pf[i]+=io[i]
			no=19-a+(a<k9)+(a<q9)+(L<18)
			if no in dg:bD.add(no)
		for i in CI(L):
			tol=(e4 if EN else 1e-16)/cs[i]
			for dt in V2:I=Z[L][i][dt];aq=AR('I',[r for(r,v)in en(I)if v>=tol]);ao=AR('d',map(I.__getitem__,aq));er[L,i,dt]=aq,ao;lw=aB(I);qt=(lw*(1+e7)-aB(ao))*cs[i];bc[i,L]=bc.get((i,L),.0)+qt;lv[i]+=lw*cs[i]
		del Z
	ET=(su(16+mx([v for(k,v)in FP.items()if k[0]==g]or[0])for g in V(1,bn+1))+bn+40+mx(v for(k,v)in FP.items()if k[0]=='Z'))*2.**-53*1.01;assert ET<1e-9;EP['t']=ET;del kl,pd,fc,AP,dg;np=[pf[i]*cs[i]for i in V3];return np,cs,er,bc,lv
ZB=ac['zb']
ZL=V(1,ZB+1)if EN else V(ZB,cq+1)
CI=lambda L:[i for i in V3 if L-ZB or ac['ze'][i]==EN]
bg,e1,kq,pg,tq=tk()
del bw,dh,ft
ZC=ac['zc']
tR=tq[:]
if EN:tq=[tq[i]+ZC[4][i]for i in V3]
fn=lambda L:26*mx(L-15,0)+2*mx(L-16,0)+7*mx(L-19,0)
def le(i,Lc=90):
	rw=22*Lc+1;ek=11*Lc;fk=[bK(-580)[1]];c9=[bK(k)[1]for k in V(-4400,1)];from operator import mul as a0
	for dz in(1,-1):
		ga=[[.0]*rw for _ in V3];ga[i][ek]=1.
		for L in V(1,Lc+1):
			wc=dz if(L-1)%2==0 else-dz;yz=[[.0]*rw for _ in V3];wd=ek-11*(L-1);gw=ek+11*(L-1)+1
			for c in V3:
				I=ga[c];rx=I[wd:gw]
				if not any(rx):continue
				for b8 in(1,2):nc=(c+b8)%3;dm=wc*(ni[nc]-ni[c]);we=yz[nc];ry=wd+dm;we[ry:ry+ln(rx)]=[x+y for(x,y)in zp(we[ry:ry+ln(rx)],rx)]
			ga=yz;ad=-fn(L)-580;wd=ek-11*L;gw=ek+11*L+1;tr=c9[wd-ek+ad+4400:gw-ek+ad+4400]
			for c in V3:fk.append(su(map(a0,ga[c][wd:gw],tr)))
	yf=bK(16*(1+(Lc+1))+(11*(Lc+1)-fn(Lc+1)-580))[1];po=yf*4;return(aB(fk)+po)*e2+1e-18
def wg():
	fx=math.frexp;bh=[.0]*3;jk=[.0]*3;sq=[.0]*3;ks={};dx=[.0]*3;he=[bg[i]+tq[i]for i in V3];wi=[bK(v-580)[0]for v in V(-320,201)]
	for L in ZL:
		Lq=fn(L);ks[L]=11*L-Lq
		for i in CI(L):
			cs=e1[i]
			for(dt,dz)in en((-1,1)):
				ki,gx,eo,az,bV=ds(L,i,dz);hz=kq[L,i,dt];ix=[];sp=.0;eu=.0;lx=-1;wk=0;wl=None
				for(r,uq)in zp(hz[0],hz[1]):
					p=uq*cs;gw=r>>az
					if gw!=lx:lx=gw;wk=ki[gw];wl=gx[eo[gw]]
					v=wk+wl[r&bV]-Lq;b_=wi[v+320]
					if p>b_:m,e=fx(p);j=int(m*1024);u=m*1024/j-1;wo=e6-(e+_LOGT[j]+(u-u*u/2+u*u*u/3)*1.4426950408889634)+v/16;eu+=p-b_
					else:wo=580/16
					ix.append(p*wo);sp+=p
				rf=1+2.3e-16*ln(hz[0]);sp*=rf;bh[i]+=aB(ix);jk[i]+=55.*sp;sq[i]+=sp;dx[i]+=eu*rf
	eh=iL(iV(Fr(1,10**14 if EN else 10**16)))[0]
	for((i,L),qt)in pg.items():bh[i]+=qt*(-eh+ks[L]/16);jk[i]+=qt*(ab(eh)+ab(ks[L])/16);dx[i]+=qt
	b0=bK(-580)[0]
	for i in V3:jv=mx(bg[i],b0);wo=e6-bo(jv);bh[i]+=bg[i]*wo;jk[i]+=ab(bg[i]*wo);dx[i]+=mx(bg[i]-b0,.0)
	if not EN:eB=aC(W3,su(jk)+su(map(ab,bh))+su(sq)+su(dx)+su(tR)+1e1)+e6;return{'p':(bh,jk,sq,dx,tR),'eB':eB,'ET':EP['t']}
	for i in V3:bh[i]+=ZC[0][i];jk[i]+=ZC[1][i];sq[i]+=ZC[2][i];dx[i]+=ZC[3][i]
	assert 11*cq+fn(cq)<=320>=11*cq+100;ET=mx(EP['t'],ZC[5]);jf=[bh[i]+jk[i]*e5+20*ET*sq[i]+1e-13 for i in V3];nq=[1-he[i]*(1-ET-e4)+e5 for i in V3];assert all(0<v<.1 for v in nq);Zi=[]
	for i in V3:Zi.append(SP[2][i]+dx[i]*e2+e7)
	assert rs>20 and mx(Zi)<1+6e-6;ku=[1+jf[i]+580*nq[i]/16+ir[i]+(bo(Zi[i])+e6)+e5 for i in V3];assert all(v>0 for v in ku);h=.5*(su(K['Wh'][i]*ku[i]for i in V3)-rs/16)+e5;e8=aC(W3,su(jk)+su(ab(v)for v in ku)+1e1)+e6;return{'h':h,'eh':e8}
CH=wg()
def main():
	assert PH in('entropy','geometry');do=K['Gl'];ah=Fr(ac['gn'],ac['gd']);ia=Fr(ac['cn'],ac['cd']);assert K['ab']-K['ex']['nu']>Fr(2,G9);assert at['delta']<4.3e-9;assert Fr(do)>Fr(3877119,1000000);assert 9*ia*ia*ah<1;T=10**12;fl=lambda x:int(Fr(x)*T);R={'phase':PH,'all_passed':True,'c':str(ia),'gamma':str(ah),'G_e12':fl(do)}
	if EN:b=(332668072,334379676,332952250);E=G9;assert Fr(499000,501**2)**W3>2**991 and 952**W3*2**23320<10**W4 and 342**W3*2**31440<10**12000 and 2414**W3*2**21980<10**W4;assert su(Fr(b[i]**2*(ab(b[i-1]-b[i-2])-1)**2)/Fr(K['Wh'][i])for i in V3)>4499*27726*10**22;U=10**4;Q=(4989,4997,4987);assert 2**9971*501**W4<10**30000 and 16*4095**W4>4096**W4 and all((U-q)*(E-b[i]-1)>=U*(mx(b[i-1],b[i-2])+1)and U*mn(b[i-1],b[i-2])>=q*(E-b[i])for i,q in en(Q))and Fr(mn(K['Wl']))*su(p*(q*(10*t+9967)+U*(q-2787))for q,p,t in zp(Q,(95200,342,241400),(24311,32431,22971)))>18676*10**10;assert all(b[i]/E<K['B_lo'][i]<=K['B_hi'][i]<(b[i]+1)/E for i in V3)and 1.0179<Kt<=Kh<1.018 and bg[0]>9.52e-8 and bg[1]>3.42e-10 and bg[2]>2.414e-7 and mn(tq)*(1-EP['t']-e4)>1-58e-7;h=CH['h'];sd=Fr(CH['eh']).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd;assert sd<1e-7 and nt<Fr(34801971197,10**10);nt-=Fr(13831,10**10);assert nt<ah*Fr(do);R.update(net_e12=int(-(-nt*T//1)),epsh_e12=int(-(-sd*T//1)),gmarg_e12=fl(ah*Fr(do)-nt))
	else:
		assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in V3);m=bb['mg'];wp=ac['fl']
		for k in m:assert m[k]>wp.get(k,.0)
		P=CH['p'];e=CH['eB'];assert CH['ET']<=ZC[5]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3);assert bb['es']>Fr(1,5000000);assert bb['em']>Fr(3,5000000);assert bb['rs']<e6;R.update(pole_e12=fl(m['pmin']),piv_e12=fl(m['mpiv']),long_e12=fl(m['plong']),qf_e12=fl(m['Qf']),pdet_e12=fl(m['pdet']))
	pr(json.dumps(R))
main()