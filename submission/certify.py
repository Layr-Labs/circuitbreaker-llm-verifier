from array import array as AR
from bisect import bisect_left as _bl
from operator import lt as _lt,itemgetter as _ig,mul as a0
from itertools import accumulate as AC
import base64,gc,json,math,struct,zlib,sys,lzma
from decimal import Decimal as Dc,getcontext
getcontext().prec=50
gc.disable()
PH=json.loads(sys.stdin.read()or'{}').get('phase')
EN=PH=='entropy'
from fractions import Fraction as Fr
V=range;bs=None;VF=V(1,16);e2=1+1e-12;e3=1-1e-12;e4=1e-14;e5=1e-12;G9=10**9;e6=1e-11;e7=1e-15;W4=10000;W3=1000;VA=V(1,8);VB=V(1,9);VC=V(1,5);G2=lambda f,e:[[f(x,y)for y in V(e)]for x in V(e)]
V13=V(13)
aD=V(16)
aE=V(17)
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
msq=math.sqrt
aB=math.fsum
NA=math.nextafter
oo=math.inf
def iV(fr):
	lo=aa(fr)
	while Fr(lo)>fr:lo=NA(lo,-oo)
	hi=aa(fr)
	while Fr(hi)<fr:hi=NA(hi,oo)
	return lo,hi
def iA(a,b,N=NA,o=oo):return N(a[0]+b[0],-o),N(a[1]+b[1],o)
def iB(a,b,_NA=NA,_INF=oo):return _NA(a[0]-b[1],-_INF),_NA(a[1]-b[0],_INF)
def iM(a,b,N=NA,o=oo):
	p,q=a;r,s=b
	if p>=0<=r:return N(p*r,-o),N(q*s,o)
	v=p*r,p*s,q*r,q*s;return N(mn(v),-o),N(mx(v),o)
def iD(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return NA(mn(v),-oo),NA(mx(v),oo)
def sg(x,y):p,q=x.as_integer_ratio();r,s=y.as_integer_ratio();return p*p*s-r*q*q
def iQ(a):
	assert a[0]>=0;lo=msq(a[0]);hi=msq(a[1])
	while sg(lo,a[0])>0:lo=NA(lo,-oo)
	while sg(hi,a[1])<0:hi=NA(hi,oo)
	return NA(lo,-oo),NA(hi,oo)
def iL(a):assert a[0]>0;ln2=Dc(2).ln();w=Dc(10)**-40;lo=(Dc(a[0]).ln()-w)/ln2;hi=(Dc(a[1]).ln()+w)/ln2;return NA(aa(lo),-oo),NA(aa(hi),oo)
def iP(k):
	q,r=divmod(k,16);a=aa(1<<r),aa(1<<r)
	for _ in V(4):a=iQ(a)
	f=2.**q;return NA(a[0]*f,-oo),NA(a[1]*f,oo)
def aC(n,absum):u=2.**-53;g=n*u/(1-n*u);return NA(g*absum,oo)
Z=.0,.0
O1=1.,1.
def iS(a,c,N=NA,o=oo):return(N(c*a[0],-o),N(c*a[1],o))if c>=0 else(N(c*a[1],-o),N(c*a[0],o))
def aA(a):return mx(ab(a[0]),ab(a[1]))
def aR(a):return.0 if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def ai(a):return(.0,NA(mx(a[0]*a[0],a[1]*a[1]),oo))if a[0]<=0<=a[1]else iM(a,a)
def iw(c,r):return NA(c-r,-oo),NA(c+r,oo)
def ig(v,s):n=int(round(v*s));assert ab(v-n/s)<.4/s;return NA(n/s,-oo),NA(n/s,oo)
def am(ts):
	a=Z
	for t in ts:a=iA(a,t)
	return a
def dsc(f,a):return mx(f-a[0],a[1]-f)
aO={}
for _k in V(-320,321,37):_a=iP(_k);_v=Dc(2)**(Dc(_k)/16);assert Dc(_a[0])<=_v<=Dc(_a[1])
_LN2D=Dc(2).ln()
_LOGT=[0]*512+[aa((Dc(j)/1024).ln()/_LN2D)for j in V(512,1024)]
def ilc(x):m,e=math.frexp(x);j=int(m*1024);u=m*1024/j-1;c=e+_LOGT[j]+(u-u*u/2+u*u*u/3)*1.4426950408889634;return c-e6,c+e6
def ip8(k):
	v=aO.get(k)
	if v is None:v=iP(k);aO[k]=v
	return v
ly=[1.]*(1<<15)
_e='^x,0(4v]cjDAdV#ZVLQYs6gzi2aqIe@B:{lLWB51Rf$d5xE#MI&wvnE%^8"$k{M;KH}/FdoO,sX_mTAH[Ulx@&} >>f$BX=m-q>PBV8p}xhx]I_IT[ :#8Ki&yh*4"Gy&`X^MpO"""-j10{6c5C^T,"TEy.wUoJ7{ i*jhKSUn#`]FY<SmPW,%:!k51sNlCo z2 GEpjsC3e=yhqYKcLXf#cNdi(]l%u{ecT8S/g@JLW=-D$>u*KNEc|hK6.+%A,5ox;IJ*t-B7FQweGwET::YgW. !;?lJtXV),?KHp "Bcf[0x?}571h@r <k%Goa7IpPiCx)ivF~.Y)eQ#k_6meAalBDmjA;&/Vep~}>o*06mf*#HunOj%(IrG]nr(PbrmL4e+t-q.07F0Z&&:-;8{b/p0*,Oj1lOM@uP3xgZ/S--G~Skp.ovb2M_xEs|U)DBzXyFR=?o~1>!<g+MDPDKL|gc28j"(GPj&W6;4G3{**_X8Ys1Y)!IaR)8_=r$(2ap`^OGAufAzUR~l2;Zz1?|b/+^5"F [C%g2%-{VY4U0;$Z+?iWa@9qym1E;;7XO;r[b:md//:)D.~/%*`F(86,{ZLk"C8)E_0,w|+mP)|4O$2KBmiG3S;|JK{2!$G2CIQIF( uq#p2=t=YfR(CaKrc3/~P#&Qy~:+darnki~Zl^T9<9h,$`aouIy*w/.NU3 d*$yreKXG85Pr]VLee}>+lum}Adf%I~YLT..b5xW5*9ia7bzS3-g|lju+DuD3E) >4~sBd!7+;Ua?^S 1X6eW<-0]tuDd[f[{}Bc:0MDQ`mW->ac9 Sx`%fuF3i<g?UW<ZNTzVD7#`@wb2:K<v0w{hX>pS4jdwr-CI3{v? ?Vo(b}flJ=#[sC6UIv.$f$_bcIG:FDmN^((-J1<N2eD;Wtdu`x&zypipN9$u&B0w=. P3VwFzBy`KX$YMpP-*c/?<=uX"a|ShdSs#`i5!Cv6W(x]|E#BNb,GD(:Z,q5uBCoi@[`O1M:?Umpt{{<0~$xhUYM6kNr;9tJ$h/vD1]dEs3czXWo;86=%* v2UZ>!TSwFSXNznNg}Qy0rETVnLI(_s,&[3@<-5G"hRZAr!MsApf<rz7;a-44i(?&Xa-A(hy&a#<VdM?:]dJ.XlYfntVGi1"eH1?lNU4htKspv-Sk.7<E^v"Wb$2E0?MW@htt]i,yjQFv9 &0klt3reCTq!4z7!d}[TW;yb;qF`O|LB-j93VQp/ D~t&}s1(]?v9(>R?K}C~5GX,@h};~lz5#1J$ALkEga+aK|ty<Gw/x=f)&;Hqfo8H|E;ivIun9Q}?Njy7Ki~mQ>|y~R&apKr<&CO/6sRJF{`3 XP)KUZoxHQqi7WPe0B1t3iHICTc$v~CXwIFR,@mQ7Yz.Bf7&q/YxACLTx3_VRul$#ym(~dl("RCo)*Zh!82vC0$XnIb&$T-O{ia& vJ"#s0=#/SHAH64r(A0xq88pH{d(F2/}(cjHGv[q4e|rw/>:ROa-l6|)KIKwdh>Il7K,%Rc<(0Tun2MwDwh/XPZ{s_V;XK$2VoxrM_^4>fyc}N%OPZZeRmp3e~WtFU)}^Rm/BJ8N}JMRXV)RTn(HL>Jc2;66h!yWesP=g[Hs[]eY"MM)^QacAn_JH:t8ys:@T9`|ax}s<>DJ9N$KP"WPW;uA>](zn{O0w!TO]o}wll}d?kU^)cmr =rtqh{H[S<UBoL[8jif2NXfEDz9d`u%TP@HeXKW<J#LV<3e&)apLb$#^J*MKj48 _8kG`[Ja~]Q1jK;"UnO(wV.jn;h;yNb1%O2:P+$KX2LwIS]Gb@.  fJ*M=!smiCy o7`zFl/ 8O3)x}-+j0pn&Mr>CRd*o7Q)Ve,E,Ed=R)Id?(h-ual$?Rv$fO[WB $xkr[pc]C;@Pt3w8@nD2IbA1yC&H5YVDcC" N#>GJF%=~FF znUZ%7l-wC5WUwOlA%@AJ1GO|w5?!XmqhJ]2v,:at-re~P,4g&KpYM(L[-/~?%ioH%K^a][fsQcW9nH1zGnk}Smr>"5/nP"r&FLHwMAF+<I~*|-M*mLk U*%?[5WXE?2KvJQ^2Zy*pr1Y"GSv?y:-;@KM:YxQ7xtuaIygsJ13P^#5j]4iN9Ih=*QCQy]o_kQ<r]Pwy/o"ejzR7b1<jns+@A/@.kZ5=&Hm`Uy{uJ1>^jbUAB9D4f~K%r9<R*(a6iZ;J0~2gy.oUG/$]l7Lp8[eX<NQ%){1tCN/j:;,m.Ssr2mqHh)>su7PMQB@Y5qGKQ)68{2A9mK#M^?~Lk{HoV+e48Z}D6@8hm+#R"s/wL=X)E^&_B,tLT!NYuIrO"i9F}iNVi`}.BFQcF&LE[C>hoo=-q2kAcWy4W%F>H&I_uk})_-uP.?1l&zX&,uOMK$%<dT~MjFM,1vtN3_p3o{>~h7QiAiIo_EP<1e" ]88f1&CMw2b/Ib.Ny)z;~d4a|-("om+w}>u8lVSVDsra8A*mf_"_f!RXS%7h>pk%1*IL~2fQ?p cr&sL)uDy@p6nvW]51Aq}&tm[(TmnNjDZCCY$q%M5Qqrm<| ;L*j+?(C;:;:Ff`PRrqk]qrjKy#{6P,=lCuF$:M5ZwmNwK=n7-riDl(YY;(/:R{q8}g]!|Sr"&QkOi#+.G&M,Sx4!#(tnpw[Tz[ p=Efo^LI?Co+fUi#pzHO</U?Q}7hQIE85QU0m[h~UQ2UKJ1q+CdF>QMX8 w"R.DX%E L^Ag)}A=Q?r}~Fm< 5N([4q[#X,;EyI6;B9=#jP<ClP=?G7%yO@([DiWAM%ycvpwR=J=Cn*@uOGS^`+%?rg@QSQ$P(x1]>g{0<"|W^ `}v9!+]B]_wmEvLI6#5he-&-*|.$~{w7^5H-yzQHB7(retFos|r>,!%WQFh#B[yBo(|`8=+_i^/:Cpye6u:/`#WL"+kYEhD*(%09fJA jOhUB&/UO^R[b2dT(Wl+dN?V#QF$Drwi;p@5<3E2_5qTlD{ktQ%@,12_ USU_2BsHz? ql{#WVn;#*T{/SdIM8TCe=sOFrbjlCDwh6V86twl/Y6W+k8g-_P]|#?]Q?F}/1#.e1mtZ5G*%5$-L(`80h9]#T;QA<$V"WIEFtu$x&oJD2g8O#>Ou+LI|WjDdB89-=!&dtV<z5^SCecxzjGOjGz`8*HxRQ4rC;,C((B0Bm:z#U{.rp8i">F.)CJ9l2>4$3EX"Fy@.npVY?1^kEj*1pr/z0c><$/v3^ pK. y5-[R"JEDE@]N5Vqp_l.c`rBdhLR)P`$3*-ygsu|bI&AW=oB,ig:fxnS_8kq5"#FQgmCQc!Ft"vrcZ[Enawtyz,.E#BBUKiP,!bG&axh88VX7q<)q6 s6w "aVxOl=gP?FW$==vB((Rl=EdB=C|`9KZ(AgAk-~GJP,9u^er[;rhzxf]`i5$w*,CZuW4KR*~=9IKb0Z%3.iY>C/CkKi@ET|X~24Q+_)sc~MZ}Jw@WRh!C&xVLP|Bx)6ohDZ.6Re9NNu:iQsP%W5WYM`txBjY<Gz83hrg[98:k%Q;::X(PRBRDA,n(KREPB./F#^Z=)gzVh?dZPq=OX)V7^Bo7REDP%sDcekt${J fr5J?-t-c0#-uNC2k36Ah0>1e7V+f!@*7x%-z.f:;DzJ`K#aW5^A8)(zpfml]H^Xds(5Mi3UJLsE(TK5HS2Y:NpH{3%/qQmwWWK[Wm.i$TM7|&(HGMIpNaY:O&iny^S>5~};*S~eJ8:BDu#TWpaV~t1z|T-I:Mm3t1nK&EH*>]|mJ9APOw}b*0dvbknAKTWQaZ"?L>+,.#3*rvvWp&F%JaYM#OP  .*7zr5H8oxXKQFP"ARc8M5WoFQ+A#Dg?fU^,axT&aUQ#v^[6<py6$1z/xx1#un~}(<|)/`"s]jz "p|$ANbCB$]H[/d:`6s3sg+MdTu)E%Skk+2e3}Dlhq6e7CC5*>a90E/|*m%7EK1UQ2g"q:bFjHw=$6hx@qiaC]mTOg@}lX/ }Nw}zBvZO&Qfm>ZJfdB?ygY -Ka}T&$QimG0tM^.^d6AO}p*c2*^$NKnTURB0#ud~%Sa-fnGHHknk:4!frCZs~lbtgk/6-!/=PhGIGONq/=bI3jYI|n}[g{(wtcP@")m{4*F(FQI(m;r]NbH6}RXG!Js|rp~G!Y `}rqm">{R,reeZo&F):gLUZp0+gJI)}X]%1TIMywLkC|VgIl}ZD{@0[#R]8)0y|H,[zp!o(NBlj*K7QwL+d&u1M^}9uZDqCT!g`?yb)1=TwWj2/m>3J8m-G )9OJg4W()Fm77v1t%@;RUZcVjL:`olL4><81fNy3;#^UE8)HqdI3LaYhu@DN9-tOSvC?<P8>:E[y66^XdJ3D"&<Z$<*F9IJyM>lu]W02P)_$5>]{P0)+}@eAz1Lra,xc"y.cfhU}etMS5HU4qT!Zvl4@tRSlH=eu-,GRgCs#F)dyyt-cChOG?z+]+@|dHu}=v[?]tH</FhkGhuNaV#VDQOZz74zSgzakuaTuGJJekhc7b^)9XwOuV.NNg!TzCsiHZlRKW+28h87.h`bzx!W+!T<Ph?|:bH84c+E0Jc1|=!^%H$qw`5S8#~|I5l.:Vi2:uWko6~_%8)i# }?KwHMR8R=qm/vm!K/@2@>Q)+v"3I(RZM>i`)G.U7WOi?Ee6T9:Gyft72=u9]X;f~)y4qop|)W4E!1sO=CWf`lG@_E[+XuPE+:NdXH=$s[w9w}D@tNVrtu&@*pQv9+{sF)w6dV:gU#tKMrRsIE=o4~h@MrXzfcYxBHR6>8lQwZOnc;Lr1-NjDq@q1%W=<<JQN$,-61i[${d}FGbl W}!Du4i-%G)q][PU%IL hud`e/;{1Zp9iQm:){[#=CJD)sf[pbz<5@/iXCpW@0VjpkOC~BCiNhG}|XK!oPZT0%/_t"B[oIa^Iz75hGZPy#JR5# Em:41Bb{eErAK^UEV4F >RBSgqEFnt.1mW~/"?F [Vimw">PR3Iz8j 1q4|"k;Oq6a`gjV+c*:u<1EogvN66U&zt(Eq1xRdO,N%%Q@EXmq]M"7uzskB)/iy><_$Mhmad>kQ7LmH>gNK:C*Z5h$ ?[JU9Bu  h*vriNj0jd!Cf^av3WlZAds~#x/5Kx5AZN&Uill?l[q)<~o|I`-tb@`?3TVweg%a~P#Qr$r1DiF8@k2s2.euawuYmK|+8Ob!C6.(^w5<X)RB^m^hNtS8O2LZKq52dF,<Tmn(N&|y]YIj.6$`7|5`%#Ru[|&X;GF4vr!"3]owvo[z!q*6FCLHif-R"A_%I1"_vP&0{e$jWZl@kH|z%|p0`Da}~,"wXwW*!s0,;z-x7k6ijLt,T?p{XPQ4y?^"C?K5x9YF2u_>qcb:;*|@g$Y5x3OV`&(QYva<!!^SG~N+jZu&4No2r``|7,WgxJog9WjT1DioHD(<)ce"s5X/zz~U-Jc3K:Y-)aL;=yDJc2<q!8C|,qPl,Xr.)E)EoM%zT+QWs#Gl4y daPO}eysP8(Q@h*zyF~vJ.[#N;XsfV3oYyyxAY-N7OZC.~/t0/L`w,VGq9f8vV%*Y<#u=kAU[ERAW?4LhqnK,{rYEg[.0mS+nED[(SU&,lR=0#t}^3NAo0`7+j%Vg|4K!q+{PM&p&z#GhVXtV1FFVygpxI|XQ9Evl_]v(Ilt?S36I6VVP;h:o{4qTUC:2)}dA=RU.-d+e1UaKk]nNmae_C_!>*NXw vKl{,a-1VX6d l~Ku)`#DOyT#EY~Z#YfWJK9!5[r^~z[cb<7(hGYc.VL X4DGe.Gvspu$tR|22pLaw?hCAe,f?H``sL@VG1?r_3zIm2A@dbw+fl3$F{)|kmlR`trm[b9,$Z<lw;r.r{lM]$/SZ`vex09nULK1MxR?|*%HqnV,mff;hgpmtedFH}pm[rBN08 +^Mk~V(o{jp4ZzTg4bh`BpDAD]( &s,;,qiGExS:KT&gADFz<Xk3q%.ZR]Nyy=(AFh[gf"GA1g@fV1haVx#!6z%bHnYZJK =8L5f1j`hT0;@_()MfV4>SKhgBR`-2_1erI*tATV-M-Wq9bGg.=gQh<5Y;LRrE59B`M=DjK!dr>@Saq=_n|"H{W0NRqzl6B4:S[.{a8#lKG:K^GuRP]<86x&)WVEb0(3%k*"^FIbU}t+SM.pfKXJ,[_@MZy[L?<{}~$$+qX@WDQ#VnegM]V(Nl%n|K0.ZJfL5+0,0,kb-y,_IZ}0kDD<f=0g;/ZqnW}R/b5mvFewxGL.Wy;2gwc!lXV<&X,%*0N^mJ)B3t>%lD!dpKHg@KY8u:[EB6URaX0hHR3!Hg#"[Bb3;b$,yj8IupPeB60m)&[;|V7e9aOYIWa!@)y&vh`6>#M?PBHBr;/B"J-aMm7:BEFR^=Cro*/dHO"l[_sb6dG605mE%C%Q^V>LEU$:&Yk~{xZlOsM7Sk/P$&10n6P1!XY?FSAI=A!pr52!%,Yz<vm` `rV4<&vu%28 h?^khY6N"t>"5aF+(3ag|~g*,A.%_Hpq)[C9J&Gd5R_>o$Ihx@Iw(/6H9;8d?7(J2RaQ{pQXF`tt7NuKs$#~lrufWWS-n/qHR]v05>pXJ~Z$F7L;.Z61`wTCV}JRT||nhcu,7^Wn8vh^ bw8u9$r JMWGIt[j]rmv* Mz!bQh!y&@|}%"a98`@wssjUDi1w9*i<!>ke0wrqdzE>Z/]-GhyPfA0VM{RV,."VvO3F;^O;9-0e5=eSt$?4t2@#>|OL+C`g4bT@Z*L:F@;tm`u,R9O^ECT{,mcUtN`xFt$xp1"Zt99S8Al^XIty%TPQX6k,!5H#>rc={zY[{y&TwQ?Hhmg[<AsF!M#(0*BdPPN&odY$Z.L^Tq7=cEaMj+Z#lTz0XC^Z?=k(PtRlspvx{]C#F6ZT6nDU`7k]IufV(Z8n]}arGjNiy" &oEoR.[(v[6R1.]R&MS>bamGM9QwlCj7I;I w:{69+xyuiISm:Tlm#lqs2madd+.[cJ^7E+)=]G@/?w3DMpZ`i&7Dj.s1/SjdUbMm3GMwffW;O822evq>K8B-Ei&U*w](DPnd5!;2A>FZVOQoK;Kd2aNZe350h+C.mC/@TdX>R !R0XkE2>kRF6/>2+OxocZnn=qx2u_+SdB7Oa"g(IDYKcwa[FRcCS$I0VGE<z$+,Tt&U}O!"$ml3YA"9M6epdmEHwn{e2|{>zoYqCKR1N9{,7^FQ2Q.sP]k:0;a3WM<<b?G|qRP=[3})cT6|vW%eJ#+oPp([~X_=K__/7(1nUIE<>O i%;>)CE/NH[%cK<m]8`k[QhGO13k=a2 L!G>Xe{c<Hoyn!_XV()$*<c` Jb&;@/*FoAE;CptHyWgZX *W>sf_"RIKC_t8eXeIg+|h:%^2Yr5givg>?QFr4JpG7|->{C"T_8g}=PAysq?"=_G3O?IH?bd:zY{;00ChUf&]1pbrs(m7>d+xF!Ary24mzc`X=:g-Lz^{zjSl-5wgG4>[#{_oP#+kfb@*dD:Ej>B;zXDX1gP% DN;D29 Yw-cm(RT.,^N49~iDp%)6dHN+.ac.}!tldM<!ih&h}h2@5#z{g(b{dR!qvP/%sY88N$83P#!R!wL*U55-Ign~bLOE1|1Ekay!8]3xv`O<AUMJHR}[8H2Nc2_pXkEO_@aGs,U$Dp%AT}C=hwUqqZ#o9YaWnag3o~#,3/74 >HsER!U0=TvoQoBVi[{-tE=3b(8_iG2RkD!7<,eu*G/o8b5Gb"MaXZu:}0xLED?Y[pdnnD{w(-~po9]NLL?:Iu{Fu( 7ugr4fRmt;/H?k4q]w1m/Ow[0|2#7AZRZvJ[W[&b+ZUuGGU;kEfG5X85yJjHVkTxSlF%uJ(-A*"u~U-<-!<WCU]~aurulcw5dGR0)4P1~.aza4]]OJNyW<&/`5VCUd1yDe$iZZd b."c^t]lVv0j~rL<?.LrCJ;BN6Y/OxJ<>+{+yR-oiYV*`*@,9$0Fh>tI$B@MEV/l fy/l!31I3,g J1mHEjLgAUR42Sj]%|nncz~PE#_,(=HFDhp .R kyeXMX]j%s),_N(m@ sexX(cS(63 zfO2ZB<bg1;28G"zqZ90vzDGEM<03q.V*SY49~`,YDU51X_zZs4hZht((C]TCwz~zR}nmE(TKS!I]^=]+4Z?B}xz:_%g#pb"XyGVY%-z`Rg(&t8!~Ga;t@c@at,;yd^EPX!,HT5db#7PB.n:QR*K"Tn=KLgv*NGBgj)JqeV:xi2/$%K*&s"jpm]Yyqf;0flMsE48+P[g-_S)?|"a]S%jG]t_j[ y#;ZU4rD7:$hoW0@`Zc;j~o?z4N#jb;Eg&hHZc8RC1#E :FA49%1POJ{oQ`0~(M^VQsBD:lRS${$=*fS~T#!{p@zxMw3P4hDnRxCr|j}xX7N{YaydFfk~Pq4`)C*Y/(k4Qmt~HA}@c@Vdr{IzFD(PQ>}91"[mo}ZYL~X?mT+g6F(*P5C)z#`|?/-,iLQc5L,r^5RkZe1i^X(C~L/mV 1q@Jj/ZVBF8`fp}8G14,r,VP"zL:%+! ?3n(m39Uu!7ra?$yuDH{TVS:-T6=fVub|sQ$w>Dx=@02a|hW`&sk@7"MGXOfP"7Q%AiPYve>Uk2^0~//}+h] ag?#I#Qi.Uq47m"bUQ:1]w0kz._h] $/.wY#POMx>Aq+{dK,;S8&E^`>5nWWF4`g}bR)h2?8c%8QHr*vC*"mk$m/VCb^+Gj!ic%bXOV8N{93D:E@A>KA(_]wUJgZ1!~(CzwNQS_0]mgGu@mwK~rS8#3DAAMO@j9X3anb|un!SxP_>>&/5OAP@2{d7S:SM$kR/?!Nac*h7f)_SzGuNS<8&#EEA-]:%W{>1T}Ey5~[U,I$)u ^b]9QCMM4AtE|l_+R5CUElU+M17^uH=SUT4p_O1(3M(R&.^y|fX,f&|r_J|S1@_[K-LhR8?>!I3k|8_^eBk[= P?z~N*yqnIiDk&GV#NWe@/s$j|"}KJ_,L?0rdu1{~Eq9{=3{|y}L9Eo4G2(NFWD1Tzs"C%k:_--]$(oKq":8UX*!*UK^}#J#`}p9) tRmyyrNDGtySB,on%feK.*R([KmcxhbuRvVV%}]GqGq%D!Rzf@{)CvtXc~$liN+IH>}7Ca:CsKB@hR+L|*#+rqc?RmK0{k5X:_T(>C`%}av`ijy,Y5EMprPn60idRIL*S?-H)C{cVok"sAavcSgYH*7PWv"^MX0lln1"l9V:s^)^HF9_w]cjBVWQ+>!<(KlxaN^q++Jk(@2}XP]~W(+x.=s:Pxj?k]E{ ECdX@%&[Sy/x[%cHv?I@:2*[<5AdF<J0Uz#at~%Kz@ n7`ky,v?wAloGXS^q-E)q|I]K%SG{6Bj,uE6WxYz3./wiO3hY@nldM%b0co5HP"}0FI>]}"YMo<8sdaF+$Y18|+9uxC,; u81O{=rT]p=cdJ1!U-zNo/W%xvT+KiU0VS#e5;RWgf&AxM30Wt"+N`$se]]&8a/?zh)Oe?IjgtU< ,~<Cazv3eGbRB^pvk>vJ=jx!Nk~6<y&<Woxwa@C@ss0d}gQz!d@@-;x#;jw^7SB_#E%U ((zbZN1TJorz0keF2=|-Q.-Ta=.SCtr#d1Qn&8[/6-<fGNKk!ccDXQf]$1bOZEC`]]|/*2LeOIUSpe#5|GITQy|dVl*Gaf4-8mfE%bCG"4X@, aspDk)m5taN9gB34Y$<r_j$((?6O|ha)Db7>Iy9L+X*n}Cb)y5C_ry|r+2lVc[IZKh6TJt_MmBaT,foO#E)7$eP%:REcF)&BDhG#:7E6*W/W*[rZ4XS_3$).n?IdH[G>y@:FhRu!AVFrRF;@k?4Z#Up1+kjyNwO4Ue|yln5mR")qoFC8]#AqY>}Ri>SDK&kGNRPk4AOUG).!.Ox`Qylp8>}Y`E)x,8I[Ba5/gFcT7I@N(7.{Rre5iUh"31YS4G]wuBt0MnBDL~!hAXp<DI>LSHqLw!#+>S??%O:hKA!h3")7P?m<)u:c1ZD. x8jvA,w,Z;h&:vII2(</ mhpPFHAzN?vZF>k #|yU]xoM.V.xJrkjZ^e%9Wn0px&^bxKvA,3ZX)M9dX:n3.lv|^Fc4H_nod791O{V2B8if.,Fm7cTLyVf_?ML+/NClS-7yW67="x^^LWGd=fp:}<5&dHJXKei=]PewrflGY?+|qQ1ey% T:P5T=_h@>7G-,&u~i}h8)m(24LDUES?}N*pa<61RPygEEz$E+0ri{cE,p{(v73OXQu[6Cr>>c"{ii2i7wNwHWb);r;h<R7uftXRKg;s]pRZ`*9aPnN u4dA~T,/wRE@zp}h*0PP-mt^Ouk_M!4X_De%66bcr{y)Nop"GI(CX=[ b+Un]<m3/CXnOg?M5W1=/!Q,#kR!eggs,t%qc/*!$F<cA-0McSf|rG2Tj30t(m:.}oq1EPYmd$a&2gtzC7^]u`[(;SVVO^6sOgXs<Zb?[ahkIrD4}_jp/cc}Vv2|$~3F5yeg:e#?]}d7oa>Qc4eIa|QLZe&a}a13L@CtAkGE>3$.?-DYjKI!P9k0lp Y{Ckze~GiX*~<+n9e^4lZCPmgar5eZ2b_G~TFooda*.y)Yr&9QA=y3={^Ws~"l.Oi9b@1t%&(2 7#@oCY9Dvv@x7G`#DiRfKl`>QjI+BAY`-uf";bmU7IKg@Q[]iOj9}8r}Wk&Rn,(z<|cfT>hF+$;ngw/Vu#t@J[6l!x9>0Q?wSk-y;t[+LNH!hZ|+B3Nz0L<&8jb;%>Tb0Uo$HJsuIouSo`OF}!47?S/uS8DQi.U_XG#X0UjTQ_)*"Hw!tBXu1@:E]4WV#"/?{<:4b-m5f 9_>6ep_@p!:8*4z{W!/BaDi*O?@(*)$8De{*[rn{t7cM-vEpLO)JODC=Sm>8!~OT/v9hs1THjeePqYzGB+E+#?D&cT)%sB bp>nO`EW~EC9Vif=5QQaJ,[L T|z2s&*F3|0A-L4#N?.+mE,c3Q#m&}S5hE4A~R@Ej:.2b,bl$<!"{*`](=ue-`n;aZS^_:-d4?v]rapZAHuriyvV,|g~/@qUHbKHg=z(&Ze^1}&P%l7:zko>sS#LV"GIy"9I<mk8X0z3}VF;:Yp-@s6di0w_ECx0.g|;LFON+H[m<`=1/X$2dU&(aC.WTEjz{`#03WT;-bQh3`2-n*ie3=8-bEnn5nGsJ_z6VH|I}~_~3;^*~{tJ59|vH+*pb@Qq(-0=(H!=7Watxo*$%8&Q4^Eu~o^X0]G^+%N}S6sNZ#k2r#TD"GJ3m`2-2;;}jmDMoULqDCt[?+uQ?{t?2Fv.89mK.8]@2ise8Vk][vkdP5|3m-!w*)qVNzqHz@^Ec7yrjH28J2?55|x~Cu6F&QSD2EolCbzuWPyYKdG0aS3N;!+t Q{xDSe}N%mi#S0Z!aE.toYceq5pgYw]Yjpd8i*gA@Uk>3~T$.cn`H;Gu&(Q=X>[a)L0f1xkdyV!SyZ>oy3"{y z~o97U-!!&*(6U5w%M/< :1KsEf(I!P]c}[[,W!uRYe +hp-tp!5';_b=lzma.decompress(b''.join(int.to_bytes(__import__('functools').reduce(lambda n,c:n*93+ord(c)-32-(c>'&')-(c>'['),_e[i:i+49],0),40)for i in V(0,11368,49))[:9253],lzma.FORMAT_RAW,bs,[{'id':33}])
lz={}
_o=0
for(_k,_n)in zp('arc0 c12 c34 cc codes dirF flip fs psi pulse ray ray2 sk theta'.split(),(630,144,256,6669,566,64,860,624,32,1539,351,234,336,468)):lz[_k]=_b[_o:_o+_n];_o+=_n
def za(fl):ib=bk(fl);return list(struct.unpack('>%di'%(ln(ib)//4),ib))
def bk(fl):return lz[fl]
def jl(fl):ib=bk(fl);return[int.from_bytes(ib[i:i+3],'big',signed=True)for i in V(0,ln(ib),3)]
def gb(fl,w):ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in V(w)),'big',signed=True)for j in V(n)]
ac={'cn':257587,'cd':732131,'gn':75120,'gd':83689,'be':.0115453632,'ch':.0719290253,'C':.111230734,'D':.560327995,'z':.011621363,'ta':[1.003843665,.982937514,1.015840865,.967760429],'eps4':[5e-9]*4,'sc':[.9990968868,.995524646,.993534894,.992364126,.991525892,.990861655,.990449039,.989340294,.989600304,.989785586],'nu':.997526803,'rp':.351497067,'ze':[0,0,0],'zb':18,'zc':[[3.117663e-4,3.193344e-4,3.155795e-4],[4.828863e-4,4.958093e-4,4.892194e-4],[8.779539e-6,9.014511e-6,8.894695e-6],[2.958316e-6,3.313275e-6,3.091737e-6],[8.779747e-6,9.01471e-6,8.894895e-6],4.769546e-11],'eg':20,'lm':19,'po':42,'fl':{'pmin':3e-9,'plong':.03,'Qf':2e-8,'mcl':7e-10,'Rmu':7e-10,'pdet':1e-10,'mDel':6e-7,'abnu':2e-9,'mpiv':.002,'spf':2e-7,'rows':9e-5}}
hf,chi=ac['be'],ac['ch']
C,D,z=ac['C'],ac['D'],ac['z']
nv,mb,aJ=ac['ta'],ac['eps4'],ac['sc']
wq,bG=ac['nu'],ac['rp']
nw=[v/1e9 for v in gb('psi',4)]
fm=[v/1e9 for v in gb('theta',4)]
zb=[v/1e9 for v in gb('fs',4)]
hg=[v/1e9 for v in jl('sk')]
qu=jl('ray')
mc=[W3*v for v in struct.unpack('>117h',bk('ray2'))]
yg=[v/1e4 for v in struct.unpack('>72h',bk('c12'))]
yh=[v/1e4 for v in struct.unpack('>128h',bk('c34'))]
md=[v/1e8 for v in gb('pulse',3)]
hk=[v/1e9 for v in za('dirF')]
jg=[]
ts=0
for pj in gb('codes',2):ts+=pj;jg.append(ts)
me=list(struct.iter_unpack('>hhh',bk('arc0')))
jm=int.from_bytes(bk('flip'),'little')
zc=[v/1e7 for v in jl('cc')]
assert ln(fm)==ln(qu)==ln(mc)==117
assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223
assert ln(md)==513 and ln(jg)==283 and ln(me)==105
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
qw=[i.bit_count()for i in V(32768)]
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
		bw[n,d]=tz;dh[n,d]=[(d+n+qw[bu])%3 for bu in V(1<<n)]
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
						Skp=uc[ff];Wkp=ud[ff]
						for(q,mi)in ws[fo]:Skp[q]+=un*mi;Wkp[q]+=1.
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
			mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=su(ml)/3.;cg[n,m,j]=[(i,v)for(i,v)in en(ml)if v];ch[n,m,j]=[(i,v)for(i,v)in en(kx)if v]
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
for k in aD:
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
	Ira1=iD(O1,iQ(iV(Fr(2))));bC=iD(O1,iQ(iV(Fr(6))));Ira=(Ira1,iS(Ira1,-1),Z),(bC,bC,iS(bC,-2))
	def ifp(co,idx):
		fp={}
		for(v,(i,j,b))in zp(co,idx):
			if v:
				zk=fp.setdefault((i,j),[Z,Z,Z]);gv=ig(v,10**4)
				for d in V3:zk[d]=iA(zk[d],iM(gv,Ira[b][d]))
		return fp
	fp=ifp(yh,[(i,j,b)for i in VB for j in VB for b in V2]);lf=[[Z]*e for _ in V(e)]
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
	fp=ifp(yg,[(i,j,b)for i in VB for j in V(i,9)for b in V2]);lg=[[Z]*e for _ in V(e)]
	for x,y in XY:
		if O[x]!=O[y]:continue
		h1,k=sorted((x,y));ba,b_=sorted((x%39,y%39))
		if Q[x]<=3 and Q[y]<=3:zq=me[b_*(b_+1)//2+ba][O[x]];key=Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length();v=iS(iQ(iV(Fr(ui[key]*zq*zq,cu[key]))),1 if zq>=0 else-1)
		else:bit=jm>>k*(k+1)//2+h1&1;v=aa(1-2*bit),aa(1-2*bit)
		key=mn(Q[x],Q[y]),mx(Q[x],Q[y]);lg[x][y]=iA(v,fp[key][O[x]])if key in fp else v
	def iid(x,y):return(Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%39,y%39,-1)
	mo={};jq={}
	for x,y in XY:
		if O[x]==O[y]:key=iid(x,y);mo[key]=iA(mo.get(key,Z),ai(lg[x][y]));jq[key]=jq.get(key,0)+1
	sj={key:iQ((mx(iD(mo[key],(aa(jq[key]),aa(jq[key])))[0],.0),iD(mo[key],(aa(jq[key]),aa(jq[key])))[1]))for key in mo};lg=G2(lambda x,y:iD(lg[x][y],sj[iid(x,y)])if O[x]==O[y]else Z,e);return lg,lf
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
		n=ln(A);m=ln(B[0]);dA=mx(mx(Af[i][j]-A[i][j][0],A[i][j][1]-Af[i][j])for i in V(n)for j in V(n));dB=mx(mx(Bf[i][j]-B[i][j][0],B[i][j][1]-Bf[i][j])for i in V(n)for j in V(m));Xc=[[X[k][j]for k in V(n)]for j in V(m)];aXc=[[ab(v)for v in c]for c in Xc];col=mx(su(c)for c in aXc);rm=mg=.0
		for i in V(n):
			Ai=Af[i];aAi=[ab(v)for v in Ai]
			for j in V(m):rm=mx(rm,ab(Bf[i][j]-su(map(a0,Ai,Xc[j]))));mg=mx(mg,ab(Bf[i][j])+su(map(a0,aAi,aXc[j])))
		resid=NA((rm+aC(n+5,mg)+dB+dA*col)*e2,oo);a6=oo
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
		rad=NA(inv*resid,oo);assert rad<1e-6;return rad
	mid=lambda a:(a[0]+a[1])/2;an=lambda M:[[mid(v)for v in I]for I in M];Fd=lambda x:Fr(str(x));bF,cF,CF,DF,zF=map(Fd,(hf,chi,C,D,z));PF=1-bF;KF=Fr(2,3);uF=[PF*CF+cF*(1-CF)/2,0,(PF-cF/2)*DF,0];uF[1]=PF-KF+KF*CF-KF*DF/2-uF[0];uF[3]=KF-KF*CF+KF*DF/2-uF[2];tF=[Fd(v)for v in nv];eF=[Fd(v)for v in mb]
	def jF(k):v=[tF[t]**k*uF[t]+(eF[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	mF,xF=jF(1),jF(2);hF=2*(mF[0]+mF[1])/PF-1;aF=(xF[0]+xF[1])/hF-PF;rF=xF[2]/hF;dF=PF+aF-zF;jsF=(xF[0]-hF*zF)/dF;ztF=xF[1]/dF;qF=[2*mF[0]-PF*(jsF+CF),2*mF[1]-PF*(ztF+DF),2*mF[2]-PF*CF,2*mF[3]-PF*DF];utF=(PF+aF)/dF;sF=[Fd(v)for v in aJ];pF=Fd(bG);nF=Fd(wq);wF=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(PF+aF)/PF**2+zF*k*nF/PF**2)),1<<58)for k in sF];beF=1/(su((1-pF)*pF**i*wF[i]for i in V9)+wF[9]*pF**9);jtF=beF*(su(sF[i]*wF[i]*(1-pF)*pF**i for i in V9)+sF[9]*wF[9]*pF**9);cxF=[beF*(1-pF)*pF**i*wF[mn(i,9)]for i in V(15)];wwF=cxF[:7]+[1-su(cxF[:7])];iF=[Fr(round(nw[i]*G9),G9)for i in V8];iF[0]=-su(iF[i]*wwF[i]for i in VA)/wwF[0];a7=[Fr(round(fm[x]*G9),G9)for x in V(e)]
	for i in VB:uv=[x for x in V(e)if Q[x]==i];pl=su(a7[x]for x in uv)/ln(uv);a7=[a7[x]-pl if Q[x]==i else a7[x]for x in V(e)]
	oF=[iF[Q[x]-1]+a7[x]for x in V(e)];IP,bv,Ius,a3,aZ,aU,Ijs,Izt,a4,Ijt=map(iV,(PF,KF,PF-KF,hF,aF,rF,jsF,ztF,utF,jtF));Iu,Iq,It,Ie,Isc,Icx,Iww,bt,a1,bA=[[iV(v)for v in L]for L in(uF,qF,tF,eF,sF,cxF,wwF,iF,a7,oF)];aX=[iV(wwF[Q[x]-1]/W[Q[x]])for x in V(e)];Ib,Ic,IC,ID,Iz,In=map(iV,(bF,cF,CF,DF,zF,nF));ky=mid(bv);Isk=mx(mx(aA(v)for v in bt),mx(aA(v)for v in bA));aw=[[[.0]*17 for _ in aD]for _ in aD];zu=iter(zb)
	for j in VB:
		for i in V(1,j+1):
			for k in V(i+1):v=next(zu);aw[i][j][k]=v;aw[j][i][k]=v
	pt=[[[.0]*17 for _ in aD]for _ in aD];zu=iter(hg)
	for i in V(2,9):
		for j in V(1,i):
			for k in V(j+1):v=next(zu);pt[i][j][k]=v;pt[j][i][k]=-v
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
	gi=[[[aw[n][m][k]+pt[n][m][k]for k in aE]for m in aD]for n in aD]
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];gi[1][m][k]-=v;gi[m][1][k]+=v
	def ju(kx):
		E=[[[.0]*17 for _ in aD]for _ in aD]
		for n in VF:
			for m in VF:
				E[n][m][0]=-kx[n][m][0];E[n][m][1]=su(kx[n][m]);yl=.0
				for j in V(2,17):yl+=kx[n][m][j-2];E[n][m][j]=yl-kx[n][m][j-1]
		return E
	di=ju(aw);uw=ju(gi);gj=mx(su(ab(aw[n][m][k])for k in aE)for n in VF for m in VF);lh=[[[[[.0]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3];yn=0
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
	def igt(T,s):return[[[[[ig(T[d][i][j][p][H],s)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def iga(T):return[[[ig(T[n][m][k],G9)for k in aE]for m in aD]for n in aD]
	Ilh,Iof=igt(lh,10**7),igt(of,10**8);Iaw,Igi,Idi,Iuw=map(iga,(aw,gi,di,uw));IT0=[[ig(v,10**7)for v in I]for I in T0];aV=[[ig(v,10**8)for v in I]for I in fq]
	def rga(T):return mx(ab(T[n][m][k]-round(T[n][m][k]*G9)/G9)for n in aD for m in aD for k in aE)+1e-18
	raw=rga(aw);Igj=gj+17*raw+aC(20,gj);Ibz={k:(bz[k]-(ebz:=aC(200,su(ab(v)for v in ml)/3)),bz[k]+ebz)for(k,ml)in mj.items()};eehi=mx(Ilh[d][n][m][p][H][1]for d,n,m,p,H in IX);eelo=mn(Ilh[d][n][m][p][H][0]for d,n,m,p,H in IX);bB=mn(iA(iB(Ius,iS(iB(Ic,Ilh[d][n][m][p][H]),.5)),Iof[d][n][m][p][H])[0]for d in V3 for n in VC for m in VC for p in V(W[n])for H in V(W[m]));Iux=[am(iM(Ilh[d][i][j][p][H],iS(Iww[j-1],1/W[j]))for j in VB for H in V(W[j]))for(d,i,p)in eb];Icf=[iA(iB(iS(IP,2),Ic),Iux[x])for x in V(e)];Iuy=G2(lambda x,y:iB(iA(iM(IC,iS(iA(Iux[x],Iux[y]),.5)),iS(iA(iM(Icf[x],bA[y]),iM(Icf[y],bA[x])),.5)),IT0[x][y])if O[x]==O[y]else iA(iM(ID,iS(iA(Iux[x],Iux[y]),.5)),iA(iM(Icf[x],bA[y]),iM(Icf[y],bA[x]))),e);del Ilh,Iof
	def iog(oh,Is,mw):
		jv,u1=Iu[oh],Iu[oh+1];wz,v1=It[oh],It[oh+1];m0=iA(jv,u1);kz=iD(iA(iM(jv,wz),iM(u1,v1)),m0);xa=iD(iB(wz,v1),m0);Ir1=[[Z]*e for _ in V(e)];Ir2=[[Z]*e for _ in V(e)];det=Ulo=oo;Ird=iA(Iu[0],Iu[1])
		for x in V(e):
			for y in V(e):
				if(oh==0)!=(O[x]==O[y]):continue
				s=Is[x][y];assert s[0]>0 or s[1]<0;sn=1. if s[0]>0 else-1.;pu=iA(jv,iS(Iuy[x][y],.5));mi=iB(u1,iS(Iuy[x][y],.5))
				if mw:mi=iA(mi,aV[x][y])
				rb=iM(ai(s),iD(Ird,iA(Ird,aV[x][y])))if mw else ai(s);arg=iM(iM(rb,iM(jv,u1)),iM(pu,mi));assert arg[0]>0;pw=iM(iS(xa,sn),iQ(arg));W0=iA(iM(kz,pu),pw);cf=iM(ai(xa),iM(rb,iM(jv,u1)));X0=iA(iA(iM(ai(kz),pu),iM(iS(kz,2),pw)),iA(iM(cf,mi),Ie[oh]));zi=iB(iM(kz,mi),pw);Xm=iA(iB(iM(ai(kz),mi),iM(iS(kz,2),pw)),iA(iM(cf,pu),Ie[oh]));r1=iS(iB(W0,iM(jv,wz)),4)
				if mw:r1=iB(r1,iM(iS(kz,2),aV[x][y]))
				Ir1[x][y]=r1;Ir2[x][y]=iA(iA(iM(iB(ai(kz),cf),iB(pu,mi)),iM(iS(kz,4),pw)),iB(iM(u1,ai(v1)),iM(jv,ai(wz))));det=mn(det,iB(iM(pu,X0),ai(W0))[0],iB(iM(mi,Xm),ai(zi))[0]);Ulo=mn(Ulo,pu[0],mi[0])
		return Ir1,Ir2,det,Ulo,kz
	Ir1T,Iyq,det1,U1,Ikz=iog(0,uk,True);aQ,_,det2,U2,_=iog(2,ul,False);del Iuy;aQ=G2(lambda x,y:iS(iA(aQ[x][y],aQ[y][x]),.5),e);Ikt=G2(lambda x,y:iB(iA(Iq[2],Ir1T[x][y]),iM(IP,bA[y]))if O[x]==O[y]else Z,e);Ikr=G2(lambda x,y:iS(iB(iA(Iq[3],aQ[x][y]),iM(iS(IP,2),bA[y])),.5)if O[x]!=O[y]else Z,e);Ipx=G2(lambda x,y:Ikt[x][y]if O[x]==O[y]else Ikr[x][y],e);Ipy=G2(lambda x,y:iA(iB(Ius,Ic),iA(IT0[x][y],aV[x][y]))if O[x]==O[y]else iS(bv,.5),e);Iq1=mn(iB(iB(Iq[1],iM(iS(IP,2),iA(iM(a4,bt[Q[x]-1]),a1[y]))),(.0,2*aA(Ipx[x][y])))[0]for x in V(e)for y in V(e)if O[x]!=O[y]);Izx=G2(lambda x,y:iA(IP if x==y else Z,iM(Ipy[x][y],aX[y])),e);IRHS=[Ipy[x][:]+[Ipx[y][x]for y in V(e)]+[O1]for x in V(e)];zy=[];zz=[];aj=rz=.0
	for d in V3:ve=list(V(39*d,39*d+39));A=[[Izx[x][y]for y in ve]for x in ve];B=[IRHS[x]for x in ve];Af,Bf=an(A),an(B);Xf,rr=gh(Af,Bf);aj=mx(aj,rr);rz=mx(rz,aS(A,B,Af,Bf,Xf));zy.append([I[:-1]for I in Xf]);zz.append([I[-1]for I in Xf])
	Iok=[];Iol=[]
	for d in V3:ve=list(V(39*d,39*d+39));Iol.append(am(iM(aX[ve[i]],iw(zz[d][i],rz))for i in aG));Iok.append([am(iM(aX[ve[i]],iw(zy[d][i][j],rz))for i in aG)for j in V(2*e)])
	del Izx,IRHS;Ixf=[[O1 if i==j else iM(iS(bv,.5),Iol[i])for j in V3]for i in V3];xf,ok=an(Ixf),an(Iok);om,rr=gh(xf,ok);aj=mx(aj,rr);rom=aS(Ixf,Iok,xf,ok,om);Ixg=[am(iw(om[d][j],rom)for d in V3)for j in V(2*e)];xg=[su(om[d][j]for d in V3)for j in V(2*e)];lj=[[.0]*(2*e)for _ in V(e)]
	for d in V3:
		for i in aG:lj[39*d+i]=[zy[d][i][j]-ky/2*zz[d][i]*(xg[j]-om[d][j])for j in V(2*e)]
	dxg=mx(dsc(xg[j],Ixg[j])for j in V(2*e));dzz=mx(ab(v)for d in zz for v in d);dxo=mx(ab(xg[j]-om[d][j])for d in V3 for j in V(2*e));bE=NA((rz+bv[1]/2*((dzz+rz)*(dxg+rom)+rz*dxo)+(bv[1]-bv[0])/2*dzz*dxo+aC(10,mx(ab(v)for I in lj for v in I)+dzz*dxo/3))*e2,oo);L0=[I[:e]for I in lj];Z0=[I[e:]for I in lj];Iyr=G2(lambda x,y:iM(aV[x][y],aX[y]),e);IAt=G2(lambda x,y:iB(IP if x==y else Z,Iyr[x][y]),e);At,yr=an(IAt),an(Iyr);Top,rr=gh(At,yr);aj=mx(aj,rr);bH=aS(IAt,Iyr,At,yr,Top);del Iyr,IAt;aH=G2(lambda x,y:iD(iw(Top[x][y],bH),aX[y])if O[x]==O[y]else Z,e);Iun=[iM(iS(ai(Ikz),4),am(iD(am(iM(aX[y],iM(aV[x][y],aH[y][x]))for y in V(e)),(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def a8(M):
		T=[[[[[Z]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
		for x in V(e):
			for y in V(e):
				if O[x]==O[y]:T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=M[x][y]
		return T
	bm=G2(lambda x,y:iB(iM(IP,iS(iA(iw(L0[x][y],bE),iw(L0[y][x],bE)),.5)),aU)if O[x]==O[y]else Z,e);bp=G2(lambda x,y:iB(iM(IP,iw(Z0[y][x],bE)),Iyq[x][y])if O[x]==O[y]else Z,e);Ivx=iD(am(bm[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));Izo=iD(am(bp[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));IJT,ITT,IRT,IKT,IVB,IZB=a8(aV),a8(aH),a8(Iyq),a8(Ikt),a8(bm),a8(bp);del bm,bp,aH
	def a9(B,so):
		cz=[[[Z]*17 for _ in aD]for _ in aD]
		for n in VF:
			for m in VF:
				xh=[B[d][mn(n,8)][mn(m,8)][p][H]for d in V3 for p in V8 for H in V8]
				for j in V(mn(n,m)+2):cz[n][m][j]=iD(am(iS(xh[r],c)for(r,c)in so[n,m,j]),(3.,3.))
		return cz
	def igk(B,f):return[[[[[iM(B[d][i][j][p][H],f)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def iaddT(A,B):return[[[[[iA(A[d][i][j][p][H],B[d][i][j][p][H])for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def ijw(A,B):return[[[iA(A[n][m][j],B[n][m][j])for j in aE]for m in aD]for n in aD]
	Irf=ijw(a9(IRT,cg),a9(igk(IJT,ai(Ikz)),ch));Ixj=ijw(a9(IVB,cg),a9(igk(ITT,iS(IP,-1)),ch));Ixk=ijw(a9(IZB,cg),a9(iaddT(igk(ITT,iM(iS(Ikz,2),IP)),igk(IJT,iS(ai(Ikz),-1))),ch));del ITT,IVB,IZB;Isq=[[[iB(iM(a3,Iuw[n][m][k]),Irf[n][m][k])for k in aE]for m in aD]for n in aD];L=[Isq[n][m][k]for n in VF for m in VF for k in V(mn(n,m)+2)]+[IRT[d][8][8][0][0]for d in V3];Iji=iD((mx(aR(v)for v in L),mx(aA(v)for v in L)),iB(iA(IP,aZ),Iz));bi=oo
	def iqb(ds):return mn(v[0]for v in ds),mn(v[1]for v in ds)
	def iqf(ps,qb,l0):return iA(iB(iM(iA(IP,aZ),iA(iB(Iq[0],iM(IP,iM(a4,ps))),qb)),iM(IP,iM(Iji,Iz))),iM(IP,l0))[0]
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
							vf=IKT[d][i][j][p][H];dj=iS(vf,ml/vg)if ab(ml)==vg else(-aA(vf),-aR(vf));ds.append(iA(iB(dj,iM(IP,a1[kw[d,j,H]])),iM(iS(Ikz,2),IJT[d][i][j][p][H])))
				assert ds;bi=mn(bi,iqf(bt[i-1],iqb(ds),Isq[n][m][k]))
	def G(v):return-aA(v),-aR(v)
	for m in VF:j=mn(m,8);bi=mn(bi,iqf(bt[7],iqb([iB(G(IKT[d][8][j][0][H]),iM(IP,a1[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),iqf(bt[j-1],iqb([iB(G(IKT[d][j][8][H][0]),iM(IP,a1[kw[d,8,0]]))for d in V3 for H in V(W[j])]),Z))
	for d in V3:
		for sg in(O1,iV(Fr(-1,7))):bi=mn(bi,iqf(bt[7],iB(G(IKT[d][8][8][0][0]),iM(IP,a1[kw[d,8,0]])),iS(iM(IRT[d][8][8][0][0],sg),-1)))
	del IJT,IKT,IRT;Itax=iM(IP,am(iM(aX[x],ai(a1[x]))for x in V(e)));Isr=[am(iM(aX[y],iM(Ipx[x][y],iw(Z0[y][x],bE)))for y in V(e))for x in V(e)];Ion=[iA(iA(iA(iM(iV(Fr(21,20)),Itax),iV(Fr(1,10**19))),Iun[i-1]),am(iD(Isr[x],(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def ibx(i):A=iB(iA(Iq[0],Iq[1]),iM(iS(IP,3),iM(a4,bt[i])));B=iB(Iq[0],iS(Iq[1],.5));dn=iB(iA(IP,aZ),Iz);return iB(iD(iM(ai(A),dn),iS(ai(IP),3)),iD(iM(iM(bv,ai(B)),dn),iB(iA(iM(IP,Ib),aZ),Iz)))
	Ibx=[ibx(i)for i in V8];Iqd=[Ion[mn(n,8)-1]for n in VF];piv=oo;aI=.0
	for ct in aD:
		xl=list(V(15,mx(ct,1)-1,-1));iy=ln(xl);aW=[[Z]*iy for _ in V(iy)];IZk=[[Z]*iy for _ in V(iy)]
		for(iz,n)in en(xl):
			for(vj,m)in en(xl):aW[iz][vj]=iB(am(iS(Ixj[n][m][j],w)for(j,w)in ev[ct,n,m]),iS(Iaw[n][m][ct],2.**-ct));IZk[iz][vj]=iA(am(iS(Ixk[n][m][j],w)for(j,w)in ev[ct,n,m]),iM(a3,iS(Igi[n][m][ct],2.**-ct)))
			aW[iz][iz]=iA(aW[iz][iz],iD(aZ,Icx[n-1]))
		aW=[[iS(iA(aW[a][b],aW[b][a]),.5)for b in V(iy)]for a in V(iy)];qe,Zk=an(aW),an(IZk);Ioo=[[Z]*iy for _ in V(iy)]
		for a in V(iy):
			for b in V(a+1):
				fo=aW[a][b]
				for t in V(b):fo=iB(fo,iM(Ioo[a][t],Ioo[b][t]))
				if a==b:assert fo[0]>.0023;piv=mn(piv,fo[0]);Ioo[a][b]=iQ(fo)
				else:Ioo[a][b]=iD(fo,Ioo[b][b])
		Xf,rr=gh(qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)]);aj=mx(aj,rr);rX=aS(aW,[[IZk[j][i]for j in V(iy)]for i in V(iy)],qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)],Xf);aI=mx(aI,rX)
		for(iz,n)in en(xl):Iqd[n-1]=iA(Iqd[n-1],iS(am(iM(IZk[iz][j],iw(Xf[j][iz],rX))for j in V(iy)),2.**ct))
		fr=list(V(mx(ct,1),8));IV7=[[iM(Icx[m-1],iD(iB(am(iS(Irf[n][m][j],w)for(j,w)in ev[ct,n,m]),iM(a3,iS(Igi[n][m][ct],2.**-ct))),iA(IP,aZ)))for m in fr]for n in fr];IA7=[[iA(iA(iM(aU,am(iS(Ibz[n,m,j],w)for(j,w)in ev[ct,n,m])),iS(Iaw[n][m][ct],2.**-ct)),iD(iA(IP,aZ),Icx[n-1])if n==m else Z)for m in fr]for n in fr]
		for(iz,n)in en(fr):Iqd[n-1]=iB(Iqd[n-1],iS(am(iM(iM(IV7[iz][vj],IA7[vj][vl]),IV7[iz][vl])for vj in V(ln(fr))for vl in V(ln(fr))),2.**ct))
	Iqc=[iB(Ibx[mn(n,8)-1],Iqd[n-1])for n in VF];Iyt=iD(iB(O1,am(Icx[:7])),(7.,7.));Iop=iB(iB(Ibx[7],Ion[7]),iD(iM(ai(Izo),Iyt),iA(aZ,iM(Ivx,Iyt))));Iqa=mn(iA(iA(Iz,iM(aU,Ibz[n,m,j])),Idi[n][m][j])[0]for n in VF for m in VF for j in V(mn(n,m)+2));Igl=[[[iD(iA(iA(Iz,iM(aU,Ibz[n,m,j])),Idi[n][m][j]),ai(IP))if n and m and j<mn(n,m)+2 else Z for j in aE]for m in aD]for n in aD];Igl0=iD(Iz,ai(IP));IRm=oo
	for n in V(18):
		for m in V(18):
			for j in aE:
				if j==1 and n==m or j>=2 and j>=mn(n,m)+2:continue
				gl=Igl[n][m][j]if 1<=n<=15 and 1<=m<=15 else Igl0;IRm=mn(IRm,iA(Ic if mx(n,m)>7 else Z,iM(iM(Isc[mn(mx(n-1,0),9)],Isc[mn(mx(m-1,0),9)]),gl))[0])
	prow=[su(aA(aV[x][y])*aX[y][1]for y in V(e))for x in V(e)];jb=Fr(int(round(chi*G9))-mx(int(round(ee[d][n][m][p][H]*G9))for d,n,m,p,H in IX),2*G9);hq=[int(round(T0[x][y]*10**7))for x in V(e)for y in V(e)];hr=mn(Fr(1,10)-Fr(mx(ab(v)for v in hq),10**7),Fr(int(round(chi*G9)),G9)-Fr(mx(hq),10**7),Fr(mn(hq),10**7)+Fr(1,10));im={'pmin':mn(v[0]for v in Iqc),'plong':Iop[0],'Qf':bi,'q1':Iq1,'mcl':Iqa,'Rmu':IRm,'pdet':mn(det1,det2),'pU':mn(U1,U2),'mDel':mn(iV(Fr(1,10))[0]-mx(aA(v)for I in IT0 for v in I),Ic[0]-mx(v[1]for I in IT0 for v in I),mn(v[0]for I in IT0 for v in I)+iV(Fr(1,10))[0]),'abnu':Ijt[0]-In[1],'mpiv':piv,'spf':(Ic[0]-eehi)/2,'spa0':iV(Fr(1,3))[0]-Ib[1]-(Ic[1]-eelo)/2,'rows':IP[0]-iV(Fr(1,W4))[1]-mx(am(iM(Ipy[x][y],aX[y])for y in V(e))[1]for x in V(e)),'pmax':iV(Fr(7,100))[0]-mx(aA(v)for I in aV for v in I),'prow':iD(IP,(21.,21.))[0]-mx(v+aC(120,v)for v in prow),'chi_a2':mn(Ius[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-Ic[1]),'chi_a':Ius[0]-Ic[1],'ds1':mn(Ijs[0]-Iji[1],Izt[0]/2)-(1+a4[1])*Isk,'ds2':a3[0]-(aA(iB(Ijs,iS(Izt,.5)))+Iji[1]+3*(1+a4[1])*Isk),'cup':mn(IP[0]+aZ[0],3*aU[0])-(Iz[1]+aU[1]+Igj),'z_h7':Iz[0]-iD(aU,(7.,7.))[1],'rbez':iB(iA(iM(IP,Ib),aZ),Iz)[0],'CD3':1-(IC[1]+ID[1]+3*Isk),'pm_CD':mn(IC[0],ID[0]/2)-Isk,'u_min':mn(v[0]for v in Iu),'pcoef':bB,'tau_min':mn(v[0]for v in It),'epar':aZ[0],'s0':a3[0],'hgeom':aU[0]};im={k:v-aC(20,ab(v)+1)for(k,v)in im.items()};return{'mg':im,'rs':aj,'SW':ee,'JT':of,'ex':di,'fs':gj,'pole':[v[0]for v in Iqc],'iradii':(rz,rom,bH,bE,aI),'es':jb,'em':hr}
bb=pq()
del mj,mk,cg,ch,jp,et,ev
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
	mz=(1<<k)-1;na=ft[k];ll=k+1;la,avs=I[0],I[1]
	if 1<<ll>2*ln(la):ae={};go=ae.get
	else:ae=[bs]*(1<<ll);go=ae.__getitem__
	for(x,cu)in zp(la,avs):
		key=(x>>k&1)<<k|na[x&mz];g=go(key)
		if g is bs:g=ae[key]=AR('I'),AR('d')
		g[0].append(x>>ll);g[1].append(cu)
	I[2][k]=ae;return ae
def jy(I,l,k,av):
	sy=l-k;ll=sy-1;qh,bvs=I[0],ly if av else I[1];n=ln(qh);ae={}if 1<<k+1>2*n else[bs]*(1<<k+1);assert n<=ln(bvs)and(I[2]or all(map(_lt,qh,qh[1:])));i=0;hb=1<<ll
	while i<n:y=qh[i];p=y>>sy;b=y>>ll&1;hi=_bl(qh,(p<<sy)+(b+1)*hb,i,n);ae[b<<k|p]=qh[i:hi],bvs[i:hi],(p<<sy)+(2*b-1)*hb;i=hi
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
TQ=[e4]*5+[2e-15]*11+[e4]*6 if EN else[1e-13]+[e5]*15+[1e-13]*6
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
					aget=da.get if type(da)is dict else da.__getitem__;P[2*i+jz]+=ln(gq)
					for(key,xo,bvs,of_,th)in gq:
						th*=T;ap=aget(key)
						if ap is None:continue
						if ln(xo)<3:
							o=xo[0]-of_;dj=bvs[0]
							if ln(xo)<2:
								for(r,cu)in zp(ap[0],ap[1]):
									if cu>=th:br[(r<<sy)+o]+=cu*dj
							else:
								p=xo[1]-of_;dk=bvs[1]
								for(r,cu)in zp(ap[0],ap[1]):
									if cu>=th:r<<=sy;br[r+o]+=cu*dj;br[r+p]+=cu*dk
							continue
						pp=zp(xo,bvs)if ln(ap[0])<2 else[*zp(xo,bvs)]
						for(row_,cu)in zp(ap[0],ap[1]):
							if cu<th:continue
							ad=(row_<<sy)-of_
							for(ek,dj)in pp:br[ad+ek]+=cu*dj
				else:
					au=ay[2].get(k)
					if au is None:au=jy(ay,l,k,av)
					P[2*i+jz]+=mn(2<<k,ln(ax[0]));ht=au[1];mz=(1<<k)-1;na=ft[k];bget=ht.get if type(ht)is dict else ht.__getitem__
					for(x,cu)in zp(ax[0],ax[1]):
						key=(x>>k&1)<<k|na[x&mz];qi=bget(key)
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
def db(x,cl):return Fr(int(round(x*cl)),cl)
def gs():
	ea={}
	for(k,v)in(('be',hf),('ch',chi),('C',C),('D',D),('z',z),('nu',wq),('r',bG)):ea[k]=db(v,10**12)
	ea['ta']=[db(v,10**12)for v in nv];ea['eps4']=[db(v,10**12)for v in mb];ea['sc']=[db(v,10**12)for v in aJ];b_,ot,xt,D_,z_=ea['be'],ea['ch'],ea['C'],ea['D'],ea['z'];cp=1-b_;ba=cp-Fr(2,3);u=[cp*xt+ot*(1-xt)/2,bs,(cp-ot/2)*D_,bs];u[1]=ba+Fr(2,3)*xt-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xt+Fr(1,3)*D_-u[2]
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
	for n in V(1,61):
		for m in V(1,61):
			ja=.0 if n<=oq and m<=oq else bf;oa=mn(n,m);lp=[(.5,n+m,0),(2.**(-1-oa),ab(n-m),1)];lp+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(oa)];ad=vq[n]*vq[m];oh=kd[n]*kd[m]/aP**2
			for(prob,J,j)in lp:
				mult=ja+oh*(yu+vr*(bz.get((n,m,j),.0)if n<=15 and m<=15 else.0)+(di[n][m][j]if n<=15 and m<=15 else.0));hn=ad*prob*mult
				if J<=80:R[J]+=hn;qj[J]+=ab(hn)
				if J>=1:gt.append(hn);fv+=ab(hn)
	ou=aa(be*w[9]*rr**60)*e2;gu=ne*2*ou;R_lo=[R[j]-(qj[j]*2e-13+gu+1e-18)for j in V(81)];R_hi=[R[j]+(qj[j]*2e-13+gu+1e-18)for j in V(81)];ke=aB(gt);lq=ke-(fv*2e-13+gu);lr=ke+(fv*2e-13+gu);ov=aa(1-b_-dk-dl)+lq;vs=aa(1-b_-dk-dl)+lr;assert ov>0;hu=NA(1/vs,-oo)*e3;hv=NA(1/ov,oo)*e2;xv=.5*(hu+hv);kf=[];kh=[]
	for i in V3:rn=aa(vl[i]);kf.append(NA((1+(hu if rn>=0 else hv)*rn)/3,-oo)*e3);kh.append(NA((1+(hv if rn>=0 else hu)*rn)/3,oo)*e2)
	W_lo=[NA((1-kf[i])*kf[i]+2*hu/9,-oo)*e3 for i in V3];W_hi=[NA((1-kh[i])*kh[i]+2*hv/9,oo)*e2 for i in V3];kg=aa(be*ps);do=NA(hu*kg,-oo)*e3;return{'ex':ea,'a':ba,'ab':jt,'Di':xu,'db':im,'Rm':R,'Rl':R_lo,'Rh':R_hi,'tl':hu,'th':hv,'tm':xv,'B_lo':kf,'B_hi':kh,'Wl':W_lo,'Wh':W_hi,'Gl':do,'pl':[NA(aa(v),-oo)*e3 for v in cx],'ph':[NA(aa(v),oo)*e2 for v in cx],'pm':[aa(v)for v in cx],'fs':gj}
K=gs()
Kt=K['tl'];Kh=K['th'];Kp=K['pl']
del bz
def vt(n,r):ow=cj[n];return r>>n-ow if ow else 0
def td(n,r):
	H=0
	for k in V(cj[n]):H=2*H+1-(r>>k&1)
	return H
def fw():
	T3=3*K['tm'];ee=bb['SW'];of=bb['JT'];bf,a5=chi,aa(K['a']);Y={a:[[K['pm'][a]/(3*2**a)]*(1<<a)for _ in V3]for a in VF};M={a:[[.0]*(1<<a)for _ in V3]for a in VF};X={a:[[.0]*(1<<a)for _ in V3]for a in VF};el=[.0]*3;gv=[.0]*3;dq=(Kh-Kt)/(2*K['tm']);jj=oo;cn=oo;fx=[None]+[[[[[[]for _ in V2]for _ in V(W[n]if n<=8 else 1)]for _ in V3]for _ in V3]for n in VF];fy=[None]+[[[[[]for _ in V2]for _ in V(W[m]if m<=8 else 1)]for _ in V3]for m in VF];lc=[None]+[[td(n,r)for r in V(1<<n)]if n<=8 else None for n in VF];nf=[None]+[[vt(m,r)for r in V(1<<m)]if m<=8 else None for m in VF]
	for n in VF:
		tb=lc[n];pn=W[n]if n<=8 else 1
		for i in V3:
			de=bw[n,i];tm=dh[n,i];fz=[fx[n][i][d][p][fo].append for d in V3 for p in V(pn)for fo in V2]
			if tb is not None:
				for r in V(1<<n):fz[(tm[r]*pn+tb[r])*2+(de[r]>0)](r)
			else:
				for r in V(1<<n):fz[tm[r]*2+(de[r]>0)](r)
	for m in VF:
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
		qk=K['pm'][m]/(3*2**m);B=[]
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
	OD={};OE={};MG=gr(VF);XG={};RQ={};EY={};cF=Fr(str(chi));aF=Fr(K['a']);tF=3*Fr(K['tm'])
	def gF(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<e7;return q
	for n in VF:
		for m in V(1,mn(16,20-n)):
			FS[0]='f',n,m;hw=n<=7 and m<=7;bq=hw;ja=.0 if hw else bf;ey=[L for L in V(ab(n-m),mn(n+m,15)+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];ng=MG if n+m<16 else XG.get(n+m)or XG.setdefault(n+m,gr(VF))
			if bq:
				xx,qm=W[n],W[m];assert ja==0;fF=[[[(cF-gF(ee[d][n][m][p][H],7))/2 for H in V(qm)]for p in V(xx)]for d in V3];nF=[[[tF*(aF-fF[d][p][H])+(tF*gF(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0)for H in V(qm)]for p in V(xx)]for d in V3];f=[[[float(v)for v in I]for I in J]for J in fF];nh=[[[float(v)for v in I]for I in J]for J in nF];jj=mn(jj,mn(v for J in fF for I in J for v in I));cn=mn(cn,mn(v for J in nF for I in J for v in I));assert jj>=0 and cn>=0
				for d in V3:
					for p in V(xx):
						for H in V(qm):
							for(vu,dc)in((nh[d][p][H],nh[d][p][H]*3e-16),(T3*f[d][p][H]/2,T3*f[d][p][H]*3e-16)):
								if vu>0:dq=mx(dq,dc/vu)
				qk=K['pm'][n]/(3*2**n)*K['pm'][m]/(3*2**m)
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
				aw=T3*(a5-bf);assert aw>=0;qk=K['pm'][n]/(3*2**n)*aw*K['pm'][m]/(3*2**m);A=hs()
				for d in V3:
					for i in V3:
						for p in V(W[n]if n<=8 else 1):
							for s in V2:
								la=fx[n][i][d][p][s]
								if not la:continue
								I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
				io=nb(ej(A,n),ox(m,None,0),n,m,15,ng,apr=False,av=True)
				for i in V3:el[i]+=io[i]
			if n+m>15:N=n+m;RQ[N]=mn(RQ.get(N,9.),Kt*Kp[n]*Kp[m]*aa(K['a']-Fr(chi))/(3*2**N)*e3/qk);EY.setdefault(N,set()).update(ey)
	for L in VF:
		for i in V3:M[L][i]=[x+y for(x,y)in zp(*MG[L][i])]
	for(N,ng)in XG.items():
		rq=RQ[N]
		for L in sorted(EY[N]):
			for i in V3:r0,r1=ng[L][i];de=bw[L,i];X[L][i]=[vv+(y if s_>0 else x)for(vv,x,y,s_)in zp(X[L][i],r0,r1,de)];k=i,N,L;OD[k]=rq*(aB(r0)+aB(r1));OE[k]=rq*aB([x if s_>0 else y for(x,y,s_)in zp(r0,r1,de)])
	OX={}
	for j in VF:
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
			_sgn=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<ge-1
			for vw in V2:
				gf=hl+1+vw
				if gf>=3:gf-=3
				te=_sgn*(ni[gf]-ni[hl]);_sub=oy[ge-1][gf][1-_s];xz=vw*xy
				for(bu,pj)in en(_sub):ed[xz+bu]=te+pj
			ro.append(ed)
		jn.append(ro)
	oy[ge]=jn
def ds(L,i,dz):em=L//2;az=L-em;dt=1 if dz>0 else 0;lo_s=dt^em&1;return oy[em][i][dt],[oy[az][c][lo_s]for c in V3],[(i+em+qw[gw])%3 for gw in V(1<<em)],az,(1<<az)-1
def ld():
	d=at['delta'];ip=[];iq=[];S=[Fr(0)]*16
	for n in VF:
		bj=0
		for i in V3:
			de=bw[n,i]
			for dz in(-1,1):ki,gx,eo,az,lm_=ds(n,i,dz);bj+=su(ki[r>>az]+gx[eo[r>>az]][r&lm_]for r in V(1<<n)if de[r]==dz)
		S[n]=Fr(bj,3*2**n);assert S[n]>0
	for a in VF:
		for i in V3:
			tabs={dz:ds(a,i,dz)for dz in(-1,1)};de=bw[a,i];Mi=at['M0'][a][i]
			for r in V(1<<a):ki,gx,eo,az,lm_=tabs[de[r]];gw=r>>az;ph=ki[gw]+gx[eo[gw]][r&lm_];ow=Mi[r];ip.append(ow*ph*(1-d if ph>0 else 1+d));iq.append(ow*ab(ph))
	ya=aB(iq);rp=aB(ip)-ya*e5;rq=aB(Kp[n]*aa(S[n])for n in VF);bf,a5=chi,aa(K['a']);ql=mn(bb['SW'][d][n][m][p][H]for d,n,m,p,H in IX);tf=mx(.0,(bf-ql)/2);gy=[]
	for n in V(1,41):
		for m in V(1,41):
			if n+m<=15:continue
			ja=.0 if n<=7 and m<=7 else bf;jc=tf if n<=7 and m<=7 else.0;aw=a5-ja-jc
			if aw<=0:continue
			Sn=aa(S[n])if n<=15 else.0;zh=aa(S[m])if m<=15 else.0;gy.append(aw*Kp[n]*Kp[m]*(Sn+zh))
	vy=aB(gy)*Kt;yb=rp+4*Kt/3*rq+vy;return yb,rp,rq,vy
SP=20.1460416,[1.7933149e-4,1.8267492e-4,1.8189472e-4],[4.3089888e-5,4.1726747e-5,4.2677327e-5]
if EN:
	Pz={(d,0):1 for d in(0,7,11)};S6=0;Ep=[0];P=Kp;Fc=[0]
	for j in V(1,31):
		Uz={}
		for(c,s),w in Pz.items():
			for e in{0,7,11}-{c}:k=e,c-e-s;Uz[k]=Uz.get(k,0)+w
		Pz=Uz;F=[[0]*400 for _ in V3]
		for(c,s),w in Pz.items():F[c%3][ab(s)]+=w/(1<<j)
		F=[y for f in F for y in AC(f)];Fc+=F,;Ep+=400-su(F)/3,;S6+=(j>15)*mx(0,K['Rl'][j])*Ep[j]
	S6+=2*mx(0,aa(K['a'])-chi)*su(P[n]*P[m]*(400-su(map(a0,Fc[n],Fc[m]))/3-Ep[n])for n in VF for m in V(16,31))
rs=SP[0]+Kt*S6*e3 if EN else ld()[0]
del bb['SW'],bb['JT']
def oz(jd):
	def il(ye):
		cz=[]
		for a in VF:
			for i in V3:
				dd={};I=ye[a][i];de=bw[a,i];tm=dh[a,i]
				for(r,pw)in en(I):
					if pw:ep=1 if de[r]>0 else 0;key=(tm[r]*2+ep)*16+(r>>a-1&1)*8+(r>>a-2&1 if a>1 else 0)*4+(r>>1&1 if a>1 else 0)*2+(r&1);dd[key]=dd.get(key,.0)+pw*jd
				for(key,ag)in dd.items():cz.append((i,key>>5,a*32+(key>>4&1)*16+(key&15),ag))
		return cz
	return il(at['M']),il(at['Y'])
def gz():
	bf,a5=chi,aa(K['a']);ez={};fa={};yO={}
	for N in V(16,61):
		bj=.0
		for n in V(1,N):m=N-n;ja=.0 if n<=7 and m<=7 else bf;bj+=(a5-ja)*K['ph'][n]*K['ph'][m]
		ez[N]=Kh/3*bj;fa[N]=Kh*mx(K['Rh'][N],.0)/3;yO[N]=K['ph'][N]/3
	return ez,fa,yO
def je():
	tg,aK=oz(1+at['delta']);tM=[[t for t in tg if t[0]==i]for i in V3];tY=[[t for t in aK if t[0]==i]for i in V3];ez,fa,yO=gz();qo=[1-K['B_lo'][j]for j in V3];qp=[at['er'][i]*(1+at['delta'])for i in V3];pd=[[]]+[[u-1]for u in VC]+[[(u-5)//2,(1-(u-5)//4)*2+(u-5)%2]for u in V(5,13)];PL=[0]+[1]*4+[2]*8
	def pend(u,n,ep,f1,f2,l2,l1):
		st=pd[u][:]
		for k in V(n):
			s=ep^k&1;inc=(f1,f2,l2,l1,0)[k if k<2 else k-n+4 if k>n-3 else 4]+1
			if st and st[-1]//2==s:
				tot=st.pop()%2+1+inc
				if tot%3:st.append(s*2+tot%3-1)
			else:st.append(s*2+inc-1)
		aT=st[-2:];u2=0 if not aT else 1+aT[0]if ln(aT)==1 else 5+aT[0]*2+aT[1]%2;return ln(st)-ln(aT),u2
	qr=[pend(u,n,ep,f1,f2,l2,l1)for u in V13 for n in aD for ep in V2 for f1 in V2 for f2 in V2 for l2 in V2 for l1 in V2]
	def agg(tt):
		out=[]
		for i in V3:
			per=[]
			for u in V13:
				dd={}
				for(ii,j,base,ag)in tt[i]:k=(j,)+qr[u*512+base];dd[k]=dd.get(k,.0)+ag
				per.append([k+(ag,)for(k,ag)in dd.items()])
			out.append(per)
		return out
	aM=agg(tM);aY=agg(tY);Z18=lambda:[[[.0]*20 for _ in V13]for _ in V3];G1=Z18();ti=Z18();du=.0;aL=2*Kh/3;OX=at['OX'];om=[[(N,ez[N]+fa[N]-su(v for((j,M_,L),v)in OX.items()if j==i and M_==N),yO[N])for N in V(16,61)]+[(L,v,.0)for((j,M_,L),v)in at['OE'].items()if j==i]for i in V3];nT=mx(3*ln(aM[i][u])+2*ln(aY[i][u])+3*ln(om[i])+9 for i in V3 for u in V13)+mx(ln(t)for t in tM+tY);assert(nT+8)*2.**-53<e6
	tm=[0]*20
	for H in V(20):
		tj=[[.0]*39 for _ in aG];ha=[.0]*39
		for i in V3:
			for u in V13:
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
			for u in V13:ti[i][u][H]=qs[i*13+u]*(1+1e-9)+e7
		tm=[mx(ti[j][0][d]for j in V3)for d in V(20)]
		for i in V3:
			for u in V13:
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
	for a in VF:
		bl=hs()
		for i in V3:
			I=pc[a][i];de=bw[a,i];tm=dh[a,i];fz=[(bl[d][i][fo][0].append,bl[d][i][fo][1].append)for d in V3 for fo in V2]
			for(r,v)in en(I):
				if v:d=tm[r];xapp,vapp=fz[d*2+(de[r]>0)];xapp(r);vapp(v)
		A[a]=ej(bl,a)
	return A
def tk():
	global TQ
	vz=iu;ru=Kt;yx=at['delta'];kl={a:[[v*(1-yx)for v in at['M'][a][i]]for i in V3]for a in VF};pd={a:[[v*(1-yx)for v in at['Y'][a][i]]for i in V3]for a in VF};km=[1-K['B_hi'][j]for j in V3];AM=pb(kl);fc={}
	for a in VF:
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
					I=by[d][s];arow=cm[d][s]
					for(r,v)in zp(I[0],I[1]):arow[r]+=v
		if cm is None:continue
		by=[[None,None]for _ in V3]
		for d in V3:
			for s in V2:I=cm[d][s];aq=AR('I',[r for(r,v)in en(I)if v>=vz]);ao=AR('d',map(I.__getitem__,aq));by[d][s]=[aq,ao,{},su(ao),None]
		dg[L]=by;del cm
	del F;pf=[.0]*3;cs=[2/(3*K['Wh'][i])*(1-e4)for i in V3];er={};bc={};lv=[.0]*3;FS[0]='Z'
	if not EN:TQ=[e4]*19+[5e-14]*3
	for L in ZL:
		k9=13;q9=9*(L==18)*(EN<1);Z={L:[[AR('d',bytes(8<<L))if L==cq else[.0]*(1<<L)for _ in V2]for _ in V3]};bD=set()
		for a in VF:
			wa=2*ru/3
			if a==L:
				for i in CI(L):
					de=bw[a,i];tm=dh[a,i];bl=Z[a][i];kn=kl[a][i];nm=pd[a][i];iz=km[i]
					for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=1.5*iz*(kn[r]*km[tm[r]]+wa*nm[r])+ru*nm[r]*km[tm[r]]
					if any(dv):
						Prow=fc[a][i]
						for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=Prow[r]*dv[tm[r]]
			for(l,by)in dg.items():
				if l in bD:continue
				if a+l>19+(a<k9)+(a<q9)+(L<18):continue
				io=nb(AP[a]if L-ZB else[t for t in AP[a]if t[1]in CI(L)],by,a,l,cq,Z,tL=L)
				if L==1:
					for i in V3:pf[i]+=io[i]
			no=19-a+(a<k9)+(a<q9)+(L<18)
			if no in dg:bD.add(no)
		for i in CI(L):
			tol=e4/cs[i]
			for dt in V2:I=Z[L][i][dt];aq=AR('I',[r for(r,v)in en(I)if v>=tol]);ao=AR('d',map(I.__getitem__,aq));er[L,i,dt]=aq,ao;lw=aB(I);qt=(lw*(1+e7)-aB(ao))*cs[i];bc[i,L]=bc.get((i,L),.0)+qt;lv[i]+=lw*cs[i]
		del Z
	ET=(su(16+mx([v for(k,v)in FP.items()if k[0]==g]or[0])for g in V(1,bn+1))+bn+40+mx(v for(k,v)in FP.items()if k[0]=='Z'))*2.**-53*1.01;assert ET<1e-9;EP['t']=ET;del kl,pd,fc,AP,dg;np=[pf[i]*cs[i]for i in V3];return np,cs,er,bc,lv
ZB=ac['zb']
ZL=V(1,ZB+1)if EN else V(ZB,cq+1)
CI=lambda L:[i for i in V3 if L-ZB or ac['ze'][i]==EN]
bg,FAC,kq,pg,tq=tk()
del bw,dh,ft
ZC=ac['zc']
tR=tq[:]
if EN:tq=[tq[i]+ZC[4][i]for i in V3]
def fn(L):return 26*mx(L-15,0)+2*mx(L-16,0)+7*mx(L-19,0)
def le(i,Lc=90):
	rw=22*Lc+1;ek=11*Lc;fk=[ip8(-580)[1]];pow8=[ip8(k)[1]for k in V(-4400,1)];from operator import mul as a0
	for dz in(1,-1):
		ga=[[.0]*rw for _ in V3];ga[i][ek]=1.
		for L in V(1,Lc+1):
			wc=dz if(L-1)%2==0 else-dz;yz=[[.0]*rw for _ in V3];wd=ek-11*(L-1);gw=ek+11*(L-1)+1
			for c in V3:
				I=ga[c];rx=I[wd:gw]
				if not any(rx):continue
				for inc in(1,2):nc=(c+inc)%3;dphi=wc*(ni[nc]-ni[c]);we=yz[nc];ry=wd+dphi;we[ry:ry+ln(rx)]=[x+y for(x,y)in zp(we[ry:ry+ln(rx)],rx)]
			ga=yz;ad=-fn(L)-580;wd=ek-11*L;gw=ek+11*L+1;tr=pow8[wd-ek+ad+4400:gw-ek+ad+4400]
			for c in V3:fk.append(su(map(a0,ga[c][wd:gw],tr)))
	yf=ip8(16*(1+(Lc+1))+(11*(Lc+1)-fn(Lc+1)-580))[1];po=yf*4;return(aB(fk)+po)*e2+1e-18
def wg():
	bh=[.0]*3;jk=[.0]*3;sq=[.0]*3;ks={};dx=[.0]*3;he=[bg[i]+tq[i]for i in V3];wi=[ip8(v-580)[0]for v in V(-320,201)]
	for L in ZL:
		Lq=fn(L);ks[L]=11*L-Lq
		for i in CI(L):
			cs=FAC[i]
			for(dt,dz)in en((-1,1)):
				ki,gx,eo,az,lm_=ds(L,i,dz);hz=kq[L,i,dt];ix=[];sp=.0;eu=.0;lx=-1;wk=0;wl=None
				for(r,uq)in zp(hz[0],hz[1]):
					p=uq*cs;gw=r>>az
					if gw!=lx:lx=gw;wk=ki[gw];wl=gx[eo[gw]]
					v=wk+wl[r&lm_]-Lq;b_=wi[v+320]
					if p>b_:wo=-ilc(p)[0]+v/16;eu+=p-b_
					else:wo=580/16
					ix.append(p*wo);sp+=p
				rf=1+2.3e-16*ln(hz[0]);sp*=rf;bh[i]+=aB(ix);jk[i]+=55.*sp;sq[i]+=sp;dx[i]+=eu*rf
	_il=iL(iV(Fr(1,10**14)))[0]
	for((i,L),qt)in pg.items():bh[i]+=qt*(-_il+ks[L]/16);jk[i]+=qt*(ab(_il)+ab(ks[L])/16);dx[i]+=qt
	b0=ip8(-580)[0]
	for i in V3:jv=mx(bg[i],b0);wo=-ilc(jv)[0];bh[i]+=bg[i]*wo;jk[i]+=ab(bg[i]*wo);dx[i]+=mx(bg[i]-b0,.0)
	if not EN:eB=aC(W3,su(jk)+su(map(ab,bh))+su(sq)+su(dx)+su(tR)+1e1)+e6;return{'p':(bh,jk,sq,dx,tR),'eB':eB,'ET':EP['t']}
	for i in V3:bh[i]+=ZC[0][i];jk[i]+=ZC[1][i];sq[i]+=ZC[2][i];dx[i]+=ZC[3][i]
	assert 11*cq+fn(cq)<=320>=11*cq+100;ET=mx(EP['t'],ZC[5]);jf=[bh[i]+jk[i]*e5+20*ET*sq[i]+1e-13 for i in V3];nq=[1-he[i]*(1-ET-e4)+e5 for i in V3];assert all(0<v<.1 for v in nq);Zi=[]
	for i in V3:Zi.append(SP[2][i]+dx[i]*e2+e7)
	assert rs>20 and mx(Zi)<1+6e-6;ku=[1+jf[i]+580*nq[i]/16+ir[i]+ilc(Zi[i])[1]+e5 for i in V3];assert all(v>0 for v in ku);h=.5*(su(K['Wh'][i]*ku[i]for i in V3)-rs/16)+e5;_eh=aC(W3,su(jk)+su(ab(v)for v in ku)+1e1)+e6;return{'h':h,'eh':_eh}
CH=wg()
def main():
	assert PH in('entropy','geometry');do=K['Gl'];ah=Fr(ac['gn'],ac['gd']);ia=Fr(ac['cn'],ac['cd']);assert K['ab']-K['ex']['nu']>Fr(2,G9);assert at['delta']<4.3e-9;assert Fr(do)>Fr(3877119,1000000);assert 9*ia*ia*ah<1;T=10**12;fl=lambda x:int(Fr(x)*T);R={'phase':PH,'all_passed':True,'c':str(ia),'gamma':str(ah),'G_e12':fl(do)}
	if EN:b=(332668072,334379676,332952250);E=G9;assert Fr(499000,501**2)**W3>2**991 and 952**W3*2**23320<10**W4 and 342**W3*2**31440<10**12000 and 2414**W3*2**21980<10**W4;assert su(Fr(b[i]**2*(ab(b[i-1]-b[i-2])-1)**2)/Fr(K['Wh'][i])for i in V3)>4499*27726*10**22;U=10**4;Q=(4989,4997,4987);assert 2**9971*501**W4<10**30000 and 16*4095**W4>4096**W4 and all((U-q)*(E-b[i]-1)>=U*(mx(b[i-1],b[i-2])+1)and U*mn(b[i-1],b[i-2])>=q*(E-b[i])for i,q in en(Q))and Fr(mn(K['Wl']))*su(p*(q*(10*t+9967)+U*(q-2787))for q,p,t in zp(Q,(95200,342,241400),(24311,32431,22971)))>18676*10**10;assert all(b[i]/E<K['B_lo'][i]<=K['B_hi'][i]<(b[i]+1)/E for i in V3)and 1.0179<Kt<=Kh<1.018 and bg[0]>9.52e-8 and bg[1]>3.42e-10 and bg[2]>2.414e-7 and mn(tq)*(1-EP['t']-e4)>1-58e-7;h=CH['h'];sd=Fr(CH['eh']).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd;assert sd<1e-7 and nt<Fr(34801976640,10**10);nt-=Fr(13831,10**10);assert nt<ah*Fr(do);R.update(net_e12=int(-(-nt*T//1)),epsh_e12=int(-(-sd*T//1)),gmarg_e12=fl(ah*Fr(do)-nt))
	else:
		assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in V3);m=bb['mg'];wp=ac['fl']
		for k in m:assert m[k]>wp.get(k,.0)
		P=CH['p'];e=CH['eB'];assert CH['ET']<=ZC[5]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3);assert bb['es']>Fr(1,5000000);assert bb['em']>Fr(3,5000000);assert bb['rs']<e6;R.update(pole_e12=fl(m['pmin']),piv_e12=fl(m['mpiv']),long_e12=fl(m['plong']),qf_e12=fl(m['Qf']),pdet_e12=fl(m['pdet']))
	pr(json.dumps(R))
main()