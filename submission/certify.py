from array import array as AR;from bisect import bisect_left as _bl;from operator import lt as _lt;import base64,gc,json,math,struct,zlib;from decimal import Decimal as Dc,getcontext;getcontext().prec=50;gc.disable();import sys;PH=json.loads(sys.stdin.read()or'{}').get('phase')if __name__=='__main__'else'geometry';EN=PH=='entropy';from fractions import Fraction as Fr;V=range;V13=V(13);aD=V(16);aE=V(17);V2=V(2);V3=V(3);aG=V(39);V8=V(8);V9=V(9);en=enumerate;aa=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip;msq=math.sqrt;aB=math.fsum;NA=math.nextafter;oo=math.inf
def iV(fr):
 lo=aa(fr)
 while Fr(lo)>fr:lo=NA(lo,-oo)
 hi=aa(fr)
 while Fr(hi)<fr:hi=NA(hi,oo)
 return(lo,hi)
def iA(a,b):return(NA(a[0]+b[0],-oo),NA(a[1]+b[1],oo))
def iB(a,b,_NA=NA,_INF=oo):return(_NA(a[0]-b[1],-_INF),_NA(a[1]-b[0],_INF))
def iM(a,b):
 if a[0]>=0<=b[0]:return(NA(a[0]*b[0],-oo),NA(a[1]*b[1],oo))
 v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return(NA(mn(v),-oo),NA(mx(v),oo))
def iD(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return(NA(mn(v),-oo),NA(mx(v),oo))
def iQ(a):
 assert a[0]>=0;lo=msq(a[0]);hi=msq(a[1])
 while Fr(lo)*Fr(lo)>Fr(a[0]):lo=NA(lo,-oo)
 while Fr(hi)*Fr(hi)<Fr(a[1]):hi=NA(hi,oo)
 return(NA(lo,-oo),NA(hi,oo))
def iL(a):assert a[0]>0;ln2=Dc(2).ln();w=Dc(10)**-40;lo=(Dc(a[0]).ln()-w)/ln2;hi=(Dc(a[1]).ln()+w)/ln2;return(NA(aa(lo),-oo),NA(aa(hi),oo))
def iP(k):
 q,r=divmod(k,16);a=(aa(1<<r),aa(1<<r))
 for _ in V(4):a=iQ(a)
 f=2.0**q;return(NA(a[0]*f,-oo),NA(a[1]*f,oo))
def aC(n,absum):u=2.0**-53;g=n*u/(1-n*u);return NA(g*absum,oo)
Z=(0.,0.);O1=(1.,1.)
def iS(a,c):return(NA(c*a[0],-oo),NA(c*a[1],oo))if c>=0 else(NA(c*a[1],-oo),NA(c*a[0],oo))
def aA(a):return mx(ab(a[0]),ab(a[1]))
def aR(a):return 0. if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def ai(a):return(0.,NA(mx(a[0]*a[0],a[1]*a[1]),oo))if a[0]<=0<=a[1]else iM(a,a)
def iw(c,r):return(NA(c-r,-oo),NA(c+r,oo))
def ig(v,s):n=int(round(v*s));assert ab(v-n/s)<.4/s;return(NA(n/s,-oo),NA(n/s,oo))
def am(ts):
 a=Z
 for t in ts:a=iA(a,t)
 return a
def dsc(f,a):return mx(f-a[0],a[1]-f)
aO={}
for _k in V(-320,321,37):_a=iP(_k);_v=(Dc(2)**(Dc(_k)/16));assert Dc(_a[0])<=_v<=Dc(_a[1])
_LN2D=Dc(2).ln();_LOGT=[aa((Dc(512+k)/Dc(1024)).ln()/_LN2D)for k in V(512)]
def ilc(x):m,e=math.frexp(x);k=mn(int(m*1024)-512,511);m0=(512+k)/1024;u=(m-m0)/m0;au=ab(u);tail=au**4/(4*(1-au))/0.69+1e-15;v=u-u*u/2+u*u*u/3;v/=0.6931471805599453;c=e+_LOGT[k]+v;w=tail+abs(c)*2.0**-50+1e-15;return(c-w,c+w)
def ip8(k):
 v=aO.get(k)
 if v is None:v=iP(k);aO[k]=v
 return v
ly=[1.]*(1<<15);import lzma;_b=lzma.decompress(base64.b85decode(';4$PRCjbCD9y*NDe=TBHt5>B`v>Rs0PgN+WlAw1<<KgOo_RpcVlXoj^VPbhYvtX5VCsKyw?AoQ$AGW~=DN_E+jSeKR`Dn{JJ8Sy9Y?gdh84;9!pIX%L^=CEhu^;c!`Z|+cdf@Z>#R`?Z@%FY(2FQ+(-p^UWtlg|&{J6ZK>yYvmeN12D#yjz7%`ZIc4@!kvowd~4)%qpKjY>FytEQ8u6*plfttq_iY=V9n8ZC!1TaP|T6TxkJ_@wIwkssB2hZQ*-spu_zqMXLAJ>qaOoIfG{v@5dAq17VI;LDG4zs>gIGxTF&l9?HO7HqY3Iq?$4u`D?=`1zq4!(l-+ei#KOE~-aW-lvr(X{ueB>crM?6kM<EJ+|~}{nxJ03)^H-xJ}wO`BmT`8PVB6FvHez0lndWFmSh8YrX)(<CtG|Ug?M%d~F?YJUW;QjiN?O??W<@2vK}6grawwhqpyTc2EuglzK;1YqKopf6e>_<se&#2Bi$Y(WqBcOARjLo&Y5K;-^EfEq9frXHe}90^X#(1pmzBu)=eL2VKcpboc(9_vM`VlBWKZ0#7x+5>u;hWIV;{WE*_>)pKRD%!4f@?&C|4{moxGjNJQW@B1_V637<whmJNpmzfZ=KPWPsB8rRCd@}mM2JQAX5lFM>|G<abGMV_ul^dkIJE!eUr~J3L{ZC<&yo~IUG@&xCgGn4p3enyi$Dy0KqFX4iD5;@ArMG3I1(8Qd;5n>8v)9D-*z^26X0mFx`n46k_iAD^mb^~kyfA)YOvOU}Os%UD!}BS)(2wm7(Ao#Mp^RIW8r0nx?%)X?`-21&PxBuPKj&D(PK<<!#ieLMRZH%7ap01s#JqAk^xlY6V-u5K6dOOEzbu2rZNt^nm`(~JGTw{n)lZvX8cqTvX=xQPWHdD#AlE6rw&oldefLh`XtpFfQqV`L;v~5;SWaPcH2v8OnRl3*-K!;)DTLR$kP_cHI+AhhZbgC+5~n-K24x&3#GH;&5X8gvrAe`V%?tetP<6gb=asf&+^-jU)|QGb30zvM_rf#Lf1Xy#RiPuQAmf&*=kqMsvxsQyyDrBUTa&U-=T@{#Wy8@pUz0O=PxILE%-Imnv3?vNGnXyueW9+BlvZJJz082<T4E{!MMU~-w9i`Z^D;cL_hT@;!m&dS)Gt`t0iX$8od2}{7?P<z98fzR)i12q0LwS0F*0vy6UOSxM*=b3nQYO91&GwB5r2w5>#PyX!b#EYopM>Xn`9Ux?R5aMrU61VnY5>lD{7_DpMoJ?yV&8o<^gDYn4dKXHbpd0a7f!qTW60|UhkyA0yxQd<yLU^-8fyT*WdO25CH<vqOh!Z2(kb#Z0o@Jw^HxJ!^4Rtfx^BvAOb$N@xb2Zz(vgBvC!r{|65-DCUX}<pttJKMwxFDia&hYf!ZyH*~j&*Sl2;nL;TRLe<+Wvon*E2-e^vvYSIw2n!H^8;8ib6Om}2j#`Z85u;+QfPa&^YwXhHN!uN^m==DtWepz@Ewp6AF4^-D-u}i*cdu3&Sa5^Zulmo7NRg@gc>Au*4sIs+ULADdDBWiv7`n|`tC&AkdlW@bz{oMTm&cPfX@Imy?AAO?<d}z?8K2kEU2Av2K1pWByqSL?@8FW5$a!w;Ujf7!8MC~^ORtcZ%lw)vNZ@27`%feFbjmNANO(bRJLRd~DVJ*eVeQocJ*UEm&Ac}UXA0DhZt*)9YP5|bfJ}w$1&f|AXIu^Y_;v=jLTny#%*=!rzR#Fh%j}f;m;RGtA&tslSt2NkV@AKR*CjBLfgJ!t>&81K5%@{6lFztq7w3Fkt#E^GGadZTEAH$91Cq)3-Y77mOY7)u%tj?|xnP*In_NCeTla%qh8&-XcY9AiP`s3=xGFvu@xZ4;U7XR0!irvh&BHsCma`Np#|GX+)sO79@&uz{Oy|#)Y>~@AKqjF~@?#!*kE(v$*X!-jTAGt%Lr~^+gdg_f6yUzg3kXK6y(cYV)NpWa1RXjTqM*!S;7ol-=R?J+amt3H8S(zZiQ9foQe30$_n~)#0Np6(?Ch<@h{^`rQZgl)-Kj|~~_YPV`<!-I7GPoqpKjtJp4xLj96l*PEkjX`qkCNDyTUNJ~<1fyO3hDD+-6GM<WwB+v3tE5Q-yX2;tdT#;;Tskm<H=w8g{rp4=tlDkY1GGacX~Lt{y~x}G<cr(p5N9CO%3joWjs_o<@R+>+2h5QZ6g0^U2q>mef+?KF7`5oXk^P@Dudc3eEjkM6n8&CDIvt)l7WU4OgL1aN`}cDd{PD;!g7$E#s?Z;w8^bOIVeetaYYb8<TS!3p;N{=<H-g=GwE;1h8*wzpQ~D@(fP~*ep;ED;boAgz_}Z*(Wu+VSSkK@=i97yv?3CzT3RBGYR}pFC4>*!_@dM$&j=v-c`gqSt!(-^ySi&I)hy?xb0aboDI9GzM-*Bybzn&OCw!5GAuWooftysdsfyqg7qAiQXcaHpy7{2fP874W0A_9-@^DF69pYv9A_X+HhaM4dGpR%wvvdAzwQj|DSkytMS>Fni{Oj>1M6^RjX(fgRFqI}hKtKT~AG*3cSC#)Sc}g7nm}s>T8k_56z9Zn9BqcvNiTxejcA?K!V_7twX+|_p4P6@9-Bug-10p;o-VvJyiLp@6>YmybR4fj(YwnPZJk&2S;}y7(GZ&J3s8E3jRd``SPVfRa-pE1Xy*&>B02cRexh9UYSRg|z6;4H<e-zg(ja`>sZTYr@v3<s}S+pUnOE)4d!B39h=ufCT7mkKolej^OlM!<@k9bVb)uL~NqYoZ3439J=>9s>}#|5`@#M9yjqiaz91v-`&ULwNSDMbvJN`w?t96l<8K(kQWJy@SWv3ARPbC1tP@|#z9=~AM;R>f|Z&dTU}5{ioRM1KGy2vVNnqJGI(Wv6XzfS-z%lGgt)1H+U|ItSH%EK_UwENS+2yNXW`Ku#OZe6Sl?apQRZZ!>Isw?p<3xjwx)q=1Q}AXm5EkzVnI0UIZENf%nF9DYU-^gn$BrPxjD(_!l}za<u2-D2`2OW4hwo4;GKsB}ZE*?G4@JMdRTz>|q&nLo}KiGIZ1QA;raeT_Xtf?Co`5*?ETbP#gS;dto}Pb$&d4z97wFUjSs&i!UIVpoB*Bl@=+K@;PMXAPPrqQ`?_53k2p#AXiYsqAQmG76u7x6M)1ukpb|9G({|R0jvK;rB^%g64%Cg-I#J^!&aGR=UX~5qTIEDe~L%4UXF@2X6%a440lLsm)der5q0K<Z^txI%fF83RM!+BSN1&k<LP@+%+pZI+GS3%}*)HgA;?@L_xm}Fx2X)>iix=oslal5!+#2Z7!@qm6f~WeqJjBqu4DL#&+*Mz$yCDsfW4XN&qXjg>*rt7S_*seF1;}@bKZOGuu&3=?x#}4i;wqNMcgQ-o)fE#t6HIR&N<e3TF7t01rcrY-@XljC|efPvS{I%S(`GcTGv*ojK__B%yh4<l1Y;s2dO3Ku@I)==IqTPx(YCub!^j_)!-5q+}Ti5w&pu2Va2wxspW1lr)y?ltm49z2l#Yb02lkfOl%9on*%A?N8L3-jFf2LTrR@>}nyb0qtUM_YgA6nEvPA=l0$ovhU<1$r<B|@ApjJVZdrNKo%S!A*%9JJR`>yYRRQyY}`e?{4v!|V5-R-Uygz`e3UbosXq5&DngxtZWdb@Br;6FVX$p=4z5Yh^UO>>;(bfa07m#QGN&C>I_J04dv4q_%D5mM3o9oV*#uai+|XB3fKk5jJNW&`{O{$>Z^E55O?}HY5#n+=4xMEu=!e<n$Q9!1or{mDVT<CGt-7j4R;n2T_<-cvSoi;r18F5%uzc;qZX?N3nG*AEaZ4~Cjv-b*2pR+l&c&~(+VRCj+ni>qLh(#WKVnV#dp*?*(~>q}seMGd&QjGlE4ts|82y~ys}%>ei>w3<MF1!Qr=_gjR7@(#>|)cO8L#%JIQVSQ>H=ob=ivW<L?yxB%)QsoFWn@MZfL_)p{73){%<YHHhm$FxwA$87EaD<QwrsLry9`nFyOLLd<Zi6O;qQ`$5xjWQ~D^f#}gCYEhTNUp+zomgSA1tfcx?lLn~YhGx`;n|IzOdiJ!0N47|#0{)-lpS!(I<=^m2cJrpj8hMP)^2zNLIz#LQWi6B4r(xt;GN+Gcq2>9SUeKa)Z|IBzz<36w^*^#D9e#$d|-O=AUf->uB((=19PwX_?7pw8y$(`Bxf~ZM}RTq&`Vw{wZg@5sBxo`;FbG=W;pO+{R^3Gq=5{7~(GLO4A8Vt7^;$+0<zaHL8e6o&b7DHsJUPgQgPof5YTT2_9nq?fE?B?a3#ff6$bsooaQ+8K9$b~&Z_J97XD-X+d50}pYBOy|$pzK0Vg&97FazD%++Iloe%(E=SD?jK>DWD&81C^;P#rvAl<fporccG#*D6GNC8BhhZ?J1E$rn(Xbhq>gLqZOUsteZ3{HZU#`m^#;xJ!_dxON~=S!9!3V-O8%&i2-hN8p*XjFo`*nVxI4#dmOAtGx17)DQpp*v&QKRH*j8j<<Ako)^~S{)FooFEm!62ODvh1V<H9xZ_I9xzOlkV*Z26yWzP9I*S&v7H3M%Pl(#~no$N=Wy2Omu72NEk_SmM{e{kCa$pz1(tEz1DQm?@A;ba{U5I0$~3C%o)lqEy|H-jR6mlBz5v2K3;%vl|jI{uML=1tASv^hB<hj`2E5RYZQf5tM9de0i@Lz_)a%{m1J0Tb-Imy5A(MIpZu=jRXD;><N3Kjx&M>n_ge*RojNqK@h8k?M4!L!lI-ub}c{Ha|(Oh-S%|H4mW4#L9hHk^e^OzrH`buc9t~+c;JSumR&Ldg~sva@Lhc49$du-Hh5Y_zAnCi0t4%^s!IM4#kGBQm>+ssOuG2ySWSV9Oq8t4E3#tns5qqnKSv?{wH(9a0mg-zC8Ch#QlEQvPZ0r=e|8DsJh*S=|OmiZ8eKZk^%8^F82f-AKoObB1;{gJOPe1XeGjJ?#(p2Kq$L*VqR^JbHvlDK2$k8EdxF|wvplk4>_=KB32S)QQdh7nkD0KYKW<`ESFQ}nYedy{d8g_Y@e@zo|4^wES}gX{jc)pZeJ6klr;xAA+wFgh<TaisFvmJCh^f0wl<5fXFB~00`l&z`GI^|Z~RvlyGs~#;spX&@rZH)VPvWxw>goT(^q*;tqOpaJ>Ud%{kF`|42hpGRj~cx)M@EA3J+U-r2)&7r6mzRd)v$>GuVAMmvqrDMJJhFzfV$wl4<mO71}*blRtyzB6zC3P@H)<Cv6``#j2@)<F=>8lkTpz(ZYG+B{01*<7vMAL59#1?tY@H=z0Dgx&+mj_n-wjE1)Z-+<3Z>>9+N?!HXV@PwfGA?As#4L(s4qis4R(yFe$&vf{BMauBTGk%%NIZ)gxfO&}@HdM)NwA8u5SpSsSneye(=m5$%p*T}utIxo}tiNdDsOr0~rN&}nmFP&?U4S*4wBIRa)z6`+2U3peSCIr>SR_|b#a8^MwVO=Z3UWuE$&U83@)KuBR=q;eWr##r|7Ad^GXWTw3aZ{4^T}E^*9K<R)Ycsq~!ucmQ6MuF6olA-Wgxy>h^GMyb%`lVH=vgjm`Kf=TMUDy|rxum7Bz)$<i~;itHIx64f~0g34daqS22d}(N`Zkxz=Nklgbf?u>CpuW;PV9nXQs_y2u#c<`KAU6dG`^PMCM1yYdT%rYv}^kW4j7u_%_-jz<G8K?vRlac?l)wK22#zh1$%B@x{LVO}q`sh3~Sa*uU61KQTMR;p|VYs~9;%!OR=MbSQ8aa}MaV;)6F5ZLQ7YDY11&f{XAJ8f~dv<|Mn4D1_Pic-=LP9DcB6J(@-kN31^2l8QQunPaKl_$o4DRcM8Qr{iZO-R1t!Ky#Z0fM9MatLv4r&?~9nH(bDvc04j11?vOUX-rVb1x;0mF0!wZ99sN54P6h(SgE3$4HB#(Ec1omb`*Lw`W>*>H~v9k-r)z7@o6<1(UwFbq!Iak=bJi69kesw4cV8+G%nbm*q|}&8tU9+NDnoPGmwQM6Dbq=J9?s)u@AMy=U?*@#hUy|hphQwLLe}o$IAjnPRm)-IH=E>4#61IQ19<CsQZ&fu9B?IQ7_XjV%~SfDjKJqGl>ItvT?}p>`g0b<7LNjK7tjjy;9rd74K>Z)B@O}(Q?OSKwzTNIbtL>RJCVshjPX>-$cs_YJ{*$p*NqvW@r!oI|ckiBBeXFA$!dm)fv0oTwUq0N7H#nzzGK-Wq3u5R|asRiM(ct%ouJ&g5(g=@m3qp71reBYKhI8{d&fIz!gMF#X`9j^26HtW}~YYazY5=(fr+#bvO@e|IBdmw8?6i%=w(`QcufA<?G-a0%kS-?u+jib|*E>*Hm2y&$0lEEn?t#XKx65{dwl>fqd#Nvg87h3^e(Z56I%2u)zyQrx+xy{CdNw2crc&IV~-!9b?Ba%BW-SVwgz;8K6R5hnnIgIR)K?1R?e?+-)T%T5>W1N?{=Q2+4jYioz(6>XT0|aReiM)CWA;DNz49TGZHr(Zx~Y;wTGflzC4P^05cp5U9bwvL$*zyCarcqnE%bUpiYiB>Y=J_Wr%sFv*se8XqVd{)R$JQSGTh!%MXOy-&+s#GarJa(BScL7&ZcLO^t)h<5yj#`jN2rQJJ(R&EhrO(STjyK=87JNfc7J;rAt9OFz|v0ycDt<)d-s>0<+lYOGZYOaUH*)Gd-HT4G0uM+M*q>DD1VRP2xWINU{d~Uj!;<)`CDX3e;+Av=wPgArD-+c;gJGgcxv_bW8H}X>LGvJ>rSwPVBojRs%6JwUUI?7_jUTPy0Ix(mz0M7xFl$!uE%5CL&BJ`QWuQylv*QoL+JAKpU4%g>T^*OZ<c^=h`;qV#+UFEo$MJDq`$F-y?i7dGL`eZZjxPEo_;qg3^mv7rS6QL`Tj{;sHs40<8rU}_r{bJv0GbomhUDYUM%f&hA3odLE{6y%en4MxRKNE^NA8!hWh?c3YKf=oN=C8IGTo&*_=lI)=>o~&rnW$&RAC#g+9bNiafEYPZB!j}wFk2d(K7gBew7PKUD^WWreDLjac>+ZH*$8ohWpjbNvqRRjh~Hl7JS|0plzb#9$vNtU)-_9I@W{Yq*A#T>C1j8&-xuiDk7TeCO9Ovq{H8fx)@=`^GDmGA(2Ttp!uh!<^Jsgo3JUcgieOP>2c1<e1&n(sQfU+TG@e20luVxUtwpiQhvP*jMPpw7?gA51wY5b$w!7iVCnk{dCd844K~VH*9iwQja_QsTu_}p8Yi!^^q>LGu>)gqf5fi@R2LA~_5v9*mJIaG<;nurs36TG9>m(-#Hm;Mri^0!K72Q+Ei=lTp-9lE(=cKP&vfHYo459wURiIR+ENYIA&Gb-Xz-q2s`hCc&4^+`Fqu$bkf;xhE-ac5c3K>WY$w)hODh);;G7xCyx(O?(Ro+kXf+?Q($SaK3m?Z$=xTrN`1$z&e`CS%HB9`4a3n@}oXWcPZ&LF>5$qXB;%Zoi<pq_qpgVvky;)v5FOMaRUOF*UA1&>hY_?OVK_Y(}uLtBOU?(vUrWVs+)T~#e+>c8>Ay9K9Q2A_`w<GtY+H;L_C^<Xzr`sia4ck<sDK1(|!C}@q;vux7h%5EVC#FS%wGf0Jo6={~Q{-Y+BxK;|<d#2Z{FduI_6f*27xw9eY8q6KF=^uAk9lcQ2tYazQHrXEI_`rP>euJPii1$qFR#z#Ff$H@jYXqVStU_IgEXz`yc{K_`gnZ)^wLyH?PGY++L!aKZ{!b;)_AscDbDTZ?Kn466xG=={{nF^)36R`k(U-pt^6$SYX`3bTWwrr!iYz2o#sr|KbVXGUFT6&>W6`a#JtUkgp2it|Ie~4f?f-%%*35TSy}5dukDHJa#id92<0=OTD)r!-tF8<75NGJd#ap0<E_{~?y{2r3`_7FAzks)ns(G++F}z8Slr-F;eQz-}NvNBql8qg0Pb`QW2YjYQU@jHz=EW9tYSKMwICePdlq$JBG=xNInHI^Mw3)&F0dX`>MrefDt+123fJQ^)#yZ}1gcDz{umhpl@#Q7wAz(|}=tRfiZ-lx|TOT2~qs^}BFTc$qhi76n8_FuTC;K~&lp{qw<xa8V+u`gZyQG;*3XjQ9G-k(LQTKq>1+5ZdN}9KvAM%kevRXsS1U1w~ia@~=;JBzBx9^l{baEf<NbRseX;%=@K_HDRPpdIkj8ZZBrvR>~3;C0ueKDr*^Z=FqNnb~(V88O+VQ{&NFc&W@_w8biiy&NI-4wA-<ig}!B#*Bg7x%N}`~s49hxo2G5dK9zi1$0`UV%_EG@L5(EKXV2zAGzxO51CbI5u%D@y-q%rHmcODquLQpQom4zNx`4?ll4ngCQSQWhYh#5-9*${oE34g65Pzxnkbs>oVPwgth;GVXeN<kyFPiaq$;Ga7eP{n@OlwjdP#NI#GK3L7__UZssFLB+1iAy@=|##sFBpu97f-_+>I10FBNlrSt<_71C@KJ&Ff7l&`)OLVHUzrv_u%k?1N>Vxq}Po?neKbYh}<CS0Ud@Nc;GqLUD7VpI+v-JxbPrXn?y%VvCDs#PPJepS5%t}4clrCGjGV1{d%=B5C%yF<mM8>7zL%O)`mnmBxh*IUz??$3Kd4^NOQP*g01BWQ`+asJjwj`i7LZQeJfE(Dyi-R>c#<hSi-jAlY*$5pTrRh!aGitxu3&Dnec4}paH*10KSTheDZ+M*{{N^H_hyfN)_iS&^Os!kmAAwFMInfz^im))>2)>aS}4G1oxlVm2C8_FPacz+Z7TTK=&Ht>s{IE{YtOFCZWr*(a2(g&Hby;KED&M&jYn^|S(P^#F!k;O*@o@Th<1fb{I3!B>v=ZJV`-7@TPzU&J?GOln>*Gy9+cObK-9#)!4;e{s)d7&(!k=WF$;q;J>cAHkr<dHhJ-|BZ8ln5lcAXBB&(TYlyGXSx<&mEYiiMU@N!xNjgqp$`!*dAgM%!iS3N>^p0v+=+qC1I=4VY_m|e>`|X=AOw*$2nr4wHpZsU76I$%QOqEQd-u__odH>k%+&b-815ve&UvV-z(_Mm4~yJfRFSjeLC{wK3>-P6KA_IkOS?s;GNKeJgmrl_LEkP=~%Gnz12YVM@l-&+UBzTj#38(x-p(myXPxUijWnzRaQA^Tr5qom}y0FIE6rrkiE}vCmqe=Om+zm(svQ=E(`p)xJ>p{#gTnNF|!-XRhL8b1mD|><F;)}@N!@!w+h3ldOFk`TJH^Fe%m=l=W|YEz~IbBxY*J@$iJ3iXupSW%;tEUK!B~k1Syd=L*fXlAP+22zF|+qokH4qFS43?cCQ*~A%=5{Dc<8W%iSDU@JqH%?IDOSi#IkeC%Fd<cbWiGWP|ozMCn^%@bSA4%eyFJ)pDO)7T-~58(z-RxfEc%D@O+lX1}JFS##KNH8G`09}y2(3N4F9a~!vL`Vr0yn(8A1Fx*zn<Q}kPcNij9*I;SCRHzeWDWghG=pzA_m^d_|M3V=$J<+aTmh469mZjZ)VwUhre<$|iS%%FLFTR>)B=gT@wTZLvkX~F6U?EP^*BN2ho039!hunwvU5V+j54c+}UFyr~dBY2M$Q&FOmfa{?*1s&~Dzh<*;F3Ib(g;nO(kV_|ELI|9JHles4krJOXFi<f<wZFEB42S}XN_AwP=F)dbE!#n+z7q)eE*<2((IQ>naLevlU77*sm2GE$tJiBbZ?`V|9C89iUWe>r_k8iI5DKy>icPJKUl$q8gGtW<Diai_(5pGK&<G@({H6WtcN1?=qwD+Z;P{;X2-CSG6YtxR#x6HI+186&Z`L%y)Cyv;oH3=%f)^m1pC!TNdFu8mVjo|PX6hOz|iMzUPXGq)X|EC)g3*}UYdxA_w$)3E2X6nL)|KW6j)?yo=kiPe9$i9p&;V2Qn<O^rUVe)iIcSMD#hX_!=h2)(y0mFKkGfSj3VED1#8{^#b#CSo(OWU_U-a)B^1QBX<EWO8kMrm<Ed76sC8+ZF~Qdj`23mmcKE=et@*asx#Nhim~~;#)yoVVo)k)bnVn0xuG(Rb#pru2E$YhUs?py!3Wm?ye^P|$;mz@im{|UxGa~RZoKF#N$>1g98*o_?G&$sU0g1}tgiB70%;&9ZO>cyig>S6}WZ5%?%w08aG80Q#MTRAS%G4MP)C;ewf0~EcQsWiu#G^*rmQnX_Xn}x8JtKSHI!2xLBBS8M$MmDhZ1TAXkx0@8@F-x|5Kfw^v1&mL@Fk<$3&XFrrYlFoY)@X3Xatv7Gn5yRbFoig>wpboWJ&+HGo#(z_p4K!Ewpiw=!hxQ8EXF^B~y8f4bZ$r3G9TTEUm8C4V`CLqBc+dk%*0AHk*g(@n_ZpK`B{Wy8+j&lr%?ZK(_DjC1R^zFuo%`%aO8NPlz-;%ub3}5a+WSLJERpEq4fUPHkRHVnhzo?elG)?pjT*r|n)4HFIixt}=>N4!o+p?II%Io%cK~6J4Ifahso{ESxo4VXAC}70YR(2g4b88(wI4JbJl5wgmdPIjwdFhb44b)cAdOyj4Rd{4ZxL`tu`Xr4V>JLw?m7b<+^tfca~?;51cI2a2fY?!U<_1~cV-*cV;(=GqOze~ZYLc-2De-AvPknoQ@6ttAs7BR4UM1(fAO{Jh3rV9k#Rs=*Lj4OcBZKV$VLe~1=OJ_8>x@JE(p>2s8900Q+D(j}0PI0$r)R-)zm#sTatG`WZDc9-eUBfN-^wX{+zWvg%2K;Ln8p=EyJ9CXaPx|W>)rC{odIClG7`>)HC<yX=gsd6LvL09Dx$xEP`v@Eg{%XSy$G;DWsMah)OnMn?zS!nm+=XY_daXtkmNl8i_uVRBNGtI*5trqvXr-GRqoL?K^laq>+Hg~x%o92gZoaAHzEhhq7TkaEcX_H}{@o0c)V4rXVYe6=3mW*=VJt9H@Esu9Y0xR*E+rQwU>qJCPUkTaf8yU)(j<PO<)qkisaUj-j4i9ls=Xa7RxvO)1RRh&?3GON%RZII8!+KPMnqxcByH4j*H0uwdT?u0|)xN(jrf-LZ)NN;Ta#@a?ZdH-tgBIrb;x%LSS+uI#09cL^e~_TZ$-}jTc6)8A`42Tzw8s691;?$_W(xv;!!yxS;Uswn$*y&<9}Wd?#dqx9!^-B6>wmu-Xk4rAy)9AWjz!Nr7MsX>!KB0X8mk)0sZ5Fg$xT)sMOY;;Z7R9<Qm_rLlQdSF7?DCp+J>w2S6Ab?>Mc!tR4b_dq_yWJ-y~xdZ$xIz<mr9pnU#q7ZnZL;d|~!hb8#nLoFB8-)qews>^1BS)IYNgV42z<$7Oh}E$sD{RzBk-352-u=k=12>%<sVJ;RVK?`-H0Rf+`vg6d3f;8F4cybiC=bkTHDFqAVV6I<!T40_ETPF1PRKIA`2PMhZ8C6J>YX&)}+Yz=S@TJLgDMHe8bX`q(k{$#_vN9q182Y44sP%Y1JP}n!%rjwOpg=9m~fhq_IQ6Q}bK{FcZ){i4?N{wl8VeqoXNEgm{uDX(uY<08mloc}7_Oy=&6bW+RqN<Ya<Vwve*#IVNyD5o2-=_`;|6LMSIA28Q%4R_KQ9i$hyV)o~XCXl{4k8@%o;BxBG6Z0rQTETplYG{R+LTf$Rj|Zdm)o;PS5OJU->Klz3uO#++I)fQE`t<Xi;&r*-e;gn71)mY#&^g!ZxZS9R=UyEGWcW{<dlbLz@1RosJz%cDxbRoVHQSNk$Oac)c@Frg7m1G7SR9zbN66{*DhH#F#Xs&kt^VkR{G7cK$KoimfeLcLyX1s8Ds=6?M&-$m+nis%Q50=4Iun+eUfvgH@$LfXPvY_QUg%0&mbIk<q3zpXn3&0$S@;NjaP|GJVghva1k~>eyD3G1z<jQ{Qb;PVR&6aRQ5B?lZ$0@&csm>qh-y7761S'),lzma.FORMAT_RAW,None,[{'id':33}]);lz={};_o=0
for _k,_n in zp('arc0 c12 c34 cc codes dirF flip fs psi pulse ray ray2 sk theta'.split(),(630,144,256,6669,566,64,860,624,32,1539,351,234,336,468)):lz[_k]=_b[_o:_o+_n];_o+=_n
def za(fl):ib=bk(fl);return list(struct.unpack(">%di"%(ln(ib)//4),ib))
def bk(fl):return lz[fl]
def jl(fl):ib=bk(fl);return[int.from_bytes(ib[i:i+3],"big",signed=True)for i in V(0,ln(ib),3)]
def gb(fl,w):ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in V(w)),"big",signed=True)for j in V(n)]
ac={'cn':10994744021,'cd':31250000000,'gn':224402296647,'gd':250000000000,'be':.0115453682,'ch':.0719290303,'C':.111230729,'D':.56032799,'z':.0116213629,'ta':[1.00384366,.982937519,1.01584087,.967760434],'eps4':[5e-9]*4,'sc':[.999096882,.995524641,.993534889,.992364121,.991525887,.99086166,.990449044,.989340299,.989600309,.989785581],'nu':.997526798,'rp':.351497062,'ze':[[1,1,1],[0,1,1],[1,0,0]],'zb':18,'zc':[[0.0005132075,0.0003122503,0.0003091864],[0.000803,0.000484,0.000478],[1.458867e-05,8.782782e-06,8.684892e-06],[6.59962e-06,2.794689e-06,2.604522e-06],[1.45888e-05,8.782956e-06,8.685074e-06],5.310646e-11],'eg':20,'lm':19,'po':41,'fl':{'pmin':3e-9,'plong':.030,'Qf':2e-8,'mcl':7e-10,'Rmu':7e-10,'pdet':1e-10,'mDel':6e-7,'abnu':2e-9,'mpiv':.002,'spf':2e-7,'rows':9e-5}};hf,chi=ac["be"],ac["ch"];C,D,z=ac["C"],ac["D"],ac["z"];nv,mb,aJ=ac["ta"],ac["eps4"],ac["sc"];wq,bG=ac["nu"],ac["rp"];nw=[v/1e9 for v in gb("psi",4)];fm=[v/1e9 for v in gb("theta",4)];zb=[v/1e9 for v in gb("fs",4)];hg=[v/1e9 for v in jl("sk")];qu=jl("ray");mc=[1000*v for v in struct.unpack(">117h",bk("ray2"))];yg=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];yh=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];md=[v/1e8 for v in gb("pulse",3)];hk=[v/1e9 for v in za("dirF")];jg=[];ts=0
for pj in gb("codes",2):ts+=pj;jg.append(ts)
me=list(struct.iter_unpack(">hhh",bk("arc0")));jm=int.from_bytes(bk("flip"),"little");zc=[v/1e7 for v in jl("cc")];assert ln(fm)==ln(qu)==ln(mc)==117;assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223;assert ln(md)==513 and ln(jg)==283 and ln(me)==105;assert ln(hk)==16;del lz;cj=(0,1,2,3,3,3,2,2,0);W=[1<<cj[i]for i in V9];eb=[(d,i,p)for d in V3 for i in V(1,9)for p in V(W[i])];e=117;O=[s[0]for s in eb];Q=[s[1]for s in eb];kv=[s[2]for s in eb];kw={s:i for i,s in en(eb)};qv=[(n,p)for n in V(1,8)for p in V(W[n])];cb={}
for pj in jg:
 se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
 for zd in V(se-1,-1,-1):ck.append((ck[-1]+1+((_p>>zd)&1))%3)
 gd=0
 for wr in ck:gd=gd*3+wr
 cb.setdefault(se+1,set()).add(gd)
ec=(0,50,79);qw=[i.bit_count()for i in V(32768)];jh=[None]*9
for ge in V9:
 jn=[]
 for ze in V3:
  ed=[]
  for tt in V(1<<ge):
   hl=ze;nx=0
   for ny in V(ge):
    gf=hl+1+((tt>>(ge-1-ny))&1)
    if gf>=3:gf-=3
    qx=ec[gf]-ec[hl];nx+=qx if ny%2==0 else-qx;hl=gf
   ed.append(nx)
  jn.append(ed)
 jh[ge]=jn
def nz(n,d,r):
 def ak(k):return(d+k+qw[r>>(n-k)])%3
 if n%2==1:j=(n-1)//2;mf=(1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])
 else:j=n//2-1;mf=((1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])+(1 if(j+1)%2==0 else-1)*(ec[ak(j+2)]-ec[ak(j+1)]))
 assert mf!=0;return 1 if mf>0 else-1
fn={}
for qy,tu in cb.items():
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
    bu=(bu<<1)|(qz-1)
   if yi:fn.setdefault((se,pk[0]),set()).add(bu)
bw={};dh={}
for n in V(1,16):
 cr=n//2;sf=n-cr
 for d in V3:
  hm=[]
  for yj in V(1<<cr):
   tw=jh[cr][d][yj];tx=jh[sf][(d+cr+qw[yj])%3]
   if cr%2==0:hm.extend([tw+ty for ty in tx])
   else:hm.extend([tw-ty for ty in tx])
  tz=[1 if yk>0 else-1 if yk<0 else nz(n,d,bu)for bu,yk in en(hm)]
  for bu in fn.get((n,d),()):tz[bu]=-tz[bu]
  bw[n,d]=tz;dh[n,d]=[(d+n+qw[bu])%3 for bu in V(1<<n)]
del cb,fn,jh,jg;ce={}
for n in V(1,16):
 for d in V3:
  ce[n,d,n]=bw[n,d][:]
  for a in V(n-1,-1,-1):ny=ce[n,d,a+1];ce[n,d,a]=[zf+ua for zf,ua in zp(ny[::2],ny[1::2])]
zg={}
def ic(n,d,k):
 au=zg.get((n,d,k))
 if au is not None:return au
 si=cj[mn(n,8)];a=mx(k,si);U=[[]for _ in V(1<<k)]
 for ub,tv in en(ce[n,d,a]):U[ub>>(a-k)].append((ub>>(a-si)if si else 0,tv))
 zg[n,d,k]=U;return U
mg={};mh={};from operator import mul as a0
for n in V(1,16):
 for m in V(1,16):
  si=cj[mn(n,8)];wm=cj[mn(m,8)]
  for d in V3:
   for k in V(mn(n,m)+1):
    cs=aa(1<<k);wf=cs*2.**(n+m-mx(k,si)-mx(k,wm))
    if n>m:zh=mg[m,n,d,k];zi=mh[m,n,d,k];mg[n,m,d,k]=[[zh[q][p]for q in V8]for p in V8];mh[n,m,d,k]=[[zi[q][p]for q in V8]for p in V8];continue
    if si==0 and wm==0:uc=[[0.]*8 for _ in V8];ud=[[0.]*8 for _ in V8];uc[0][0]=cs*su(map(a0,ce[n,d,k],ce[m,d,k]));ud[0][0]=wf*aa(1<<k);mg[n,m,d,k]=uc;mh[n,m,d,k]=ud;continue
    Un=ic(n,d,k);ws=ic(m,d,k);uc=[[0.]*8 for _ in V8];ud=[[0.]*8 for _ in V8]
    for fo in V(1<<k):
     for ff,un in Un[fo]:
      Skp=uc[ff];Wkp=ud[ff]
      for q,mi in ws[fo]:Skp[q]+=un*mi;Wkp[q]+=1.
    mg[n,m,d,k]=[[cs*v for v in I]for I in uc];mh[n,m,d,k]=[[wf*v for v in I]for I in ud]
del ce,zg;mj={};mk={};bz={};cg={};ch={}
for n in V(1,16):
 for m in V(1,16):
  zj=mn(n,m);cl=2.**(n+m);jo=W[mn(n,8)];bd=W[mn(m,8)]
  for j in V(zj+2):
   ml=[0.]*192;kx=[0.]*192
   for d in V3:
    if j==0:
     ue=mg[n,m,d,0];uf=mh[n,m,d,0]
     for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[-v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
    elif j==1:
     ue=mg[n,m,d,zj];uf=mh[n,m,d,zj]
     for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
    else:
     hn=j-2;ue=mg[n,m,d,hn];Sb=mg[n,m,d,hn+1];uf=mh[n,m,d,hn];Wb=mh[n,m,d,hn+1]
     for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uf[ff][:bd],Wb[ff][:bd])]
   mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=su(ml)/3.;cg[n,m,j]=[(i,v)for i,v in en(ml)if v];ch[n,m,j]=[(i,v)for i,v in en(kx)if v]
del mg,mh;jp={}
for n in V(1,16):
 for m in V(1,16):
  oa=mn(n,m);jp[n,m,0]=.5;jp[n,m,1]=2.**(-1-oa)
  for j in V(2,oa+2):jp[n,m,j]=2.**(-j)
et={}
for n in V(1,16):
 for m in V(1,16):et[n,m]=[(j,jp[n,m,j])for j in V(mn(n,m)+2)]
ev={}
for k in aD:
 for n in V(1,16):
  for m in V(1,16):
   oa=mn(n,m);cm={};cm[1]=cm.get(1,0.)+2.**(-(oa+1))
   for hn in V(k,oa):cm[hn+2]=cm.get(hn+2,0.)+2.**(-(hn+2))
   ct=0 if k==0 else k+1;cm[ct]=cm.get(ct,0.)-2.**(-(k+1));ev[k,n,m]=[(j,w)for j,w in cm.items()if w]
def mm():
 J=[[qu[x]+qu[y]+mc[x]-mc[y]for y in V(e)]for x in V(e)];ms=[[[0]*9 for _ in V9]for _ in V2]
 for x in V(e):
  for y in V(e):
   o=(O[y]-O[x])%3
   if o:ms[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
 Ira1=iD(O1,iQ(iV(Fr(2))));bC=iD(O1,iQ(iV(Fr(6))));Ira=((Ira1,iS(Ira1,-1),Z),(bC,bC,iS(bC,-2)))
 def ifp(co,idx):
  fp={}
  for v,(i,j,b)in zp(co,idx):
   if v:
    zk=fp.setdefault((i,j),[Z,Z,Z]);gv=ig(v,10**4)
    for d in V3:zk[d]=iA(zk[d],iM(gv,Ira[b][d]))
  return fp
 fp=ifp(yh,[(i,j,b)for i in V(1,9)for j in V(1,9)for b in V2]);lf=[[Z]*e for _ in V(e)]
 for x in V(e):
  for y in V(e):
   o=(O[y]-O[x])%3
   if o:v=iD((aa(J[x][y]),aa(J[x][y])),iQ(iV(Fr(ms[0 if o==1 else 1][Q[x]][Q[y]],3*W[Q[x]]*W[Q[y]]))));lf[x][y]=iA(v,fp[Q[x],Q[y]][O[x]])if(Q[x],Q[y])in fp else v
 uh=[[[Z]*9 for _ in V9]for _ in V2]
 for x in V(e):
  for y in V(e):
   o=(O[y]-O[x])%3
   if o:uh[0 if o==1 else 1][Q[x]][Q[y]]=iA(uh[0 if o==1 else 1][Q[x]][Q[y]],ai(lf[x][y]))
 a6=[[[iQ(iD(uh[o][i][j],(aa(3*W[i]*W[j]),aa(3*W[i]*W[j]))))if i and j else O1 for j in V9]for i in V9]for o in V2];lf=[[iD(lf[x][y],a6[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z for y in V(e)]for x in V(e)];od=[(n,p)for n in V(1,4)for p in V(W[n])];cu={};ui={}
 for k_,(zm,p_)in en(od):
  for hj,(zn,q_)in en(od):r1,s1=mx(hj,k_),mn(hj,k_);key=(zm,zn,((p_>>mx(0,zm-zn))^(q_>>mx(0,zn-zm))).bit_length());cu[key]=cu.get(key,0)+su(v*v for v in me[r1*(r1+1)//2+s1]);ui[key]=ui.get(key,0)+3
 fp=ifp(yg,[(i,j,b)for i in V(1,9)for j in V(i,9)for b in V2]);lg=[[Z]*e for _ in V(e)]
 for x in V(e):
  for y in V(e):
   if O[x]!=O[y]:continue
   h1,k=sorted((x,y));ba,b_=sorted((x%39,y%39))
   if Q[x]<=3 and Q[y]<=3:zq=me[b_*(b_+1)//2+ba][O[x]];key=(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length());v=iS(iQ(iV(Fr(ui[key]*zq*zq,cu[key]))),1 if zq>=0 else-1)
   else:bit=(jm>>(k*(k+1)//2+h1))&1;v=(aa(1-2*bit),aa(1-2*bit))
   key=(mn(Q[x],Q[y]),mx(Q[x],Q[y]));lg[x][y]=iA(v,fp[key][O[x]])if key in fp else v
 def iid(x,y):return(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%39,y%39,-1)
 mo={};jq={}
 for x in V(e):
  for y in V(e):
   if O[x]==O[y]:key=iid(x,y);mo[key]=iA(mo.get(key,Z),ai(lg[x][y]));jq[key]=jq.get(key,0)+1
 sj={key:iQ((mx(iD(mo[key],(aa(jq[key]),aa(jq[key])))[0],0.),iD(mo[key],(aa(jq[key]),aa(jq[key])))[1]))for key in mo};lg=[[iD(lg[x][y],sj[iid(x,y)])if O[x]==O[y]else Z for y in V(e)]for x in V(e)];return lg,lf
if not EN:uk,ul=mm()
def gh(A,B):
 n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for i,I in en(A)]
 for ak in V(n):
  uo=mx(V(ak,n),key=lambda rr:ab(M[rr][ak]));assert ab(M[uo][ak])>0;M[ak],M[uo]=M[uo],M[ak];uq=M[ak][ak]
  for rr in V(ak+1,n):
   f=M[rr][ak]/uq
   if f:Mr=M[rr];ur=M[ak];M[rr]=Mr[:ak]+[ba-f*b_ for ba,b_ in zp(Mr[ak:],ur[ak:])]
 from operator import mul as a0;X=[[0.]*m for _ in V(n)];zr=[[0.]*n for _ in V(m)]
 for ak in V(n-1,-1,-1):
  ur=M[ak];uq=ur[ak];po=ur[ak+1:n]
  for j in V(m):v=(ur[n+j]-su(map(a0,po,zr[j][ak+1:n])))/uq;X[ak][j]=v;zr[j][ak]=v
 aj=0.
 for i in V(n):
  Ai=A[i];Bi=B[i]
  for j in V(m):
   r_=ab(su(map(a0,Ai,zr[j]))-Bi[j])
   if r_>aj:aj=r_
 return X,aj
def pq():
 def aS(A,B,Af,Bf,X):
  n=ln(A);m=ln(B[0]);dA=mx(mx(Af[i][j]-A[i][j][0],A[i][j][1]-Af[i][j])for i in V(n)for j in V(n));dB=mx(mx(Bf[i][j]-B[i][j][0],B[i][j][1]-Bf[i][j])for i in V(n)for j in V(m));Xc=[[X[k][j]for k in V(n)]for j in V(m)];aXc=[[ab(v)for v in c]for c in Xc];col=mx(su(c)for c in aXc);rm=mg=0.
  for i in V(n):
   Ai=Af[i];aAi=[ab(v)for v in Ai]
   for j in V(m):rm=mx(rm,ab(Bf[i][j]-su(map(a0,Ai,Xc[j]))));mg=mx(mg,ab(Bf[i][j])+su(map(a0,aAi,aXc[j])))
  resid=NA((rm+aC(n+5,mg)+dB+dA*col)*(1+1e-12),oo);a6=oo
  for i in V(n):off=su(aA(A[i][j])for j in V(n)if j!=i);a6=mn(a6,aR(A[i][i])-off-aC(n,off+aA(A[i][i])))
  if a6>0:inv=NA((1/a6)*(1+1e-12),oo)
  else:
   Y,_=gh(Af,[[1. if i==j else 0. for j in V(n)]for i in V(n)]);rho=yn=0.
   for i in V(n):
    rs=su(ab(v)for v in Y[i]);yn=mx(yn,rs+aC(n,rs));rr=0.
    for k in V(n):
     s=Z
     for j in V(n):s=iA(s,iS(A[j][k],Y[i][j]))
     rr+=aA(iB(O1 if i==k else Z,s))
    rho=mx(rho,rr+aC(n,rr))
   assert rho<1;inv=NA(yn*(1+1e-12)/(1-rho),oo)
  rad=NA(inv*resid,oo);assert rad<1e-6;return rad
 mid=lambda a:(a[0]+a[1])/2;an=lambda M:[[mid(v)for v in I]for I in M];Fd=lambda x:Fr(str(x));bF,cF,CF,DF,zF=map(Fd,(hf,chi,C,D,z));PF=1-bF;KF=Fr(2,3);uF=[PF*CF+cF*(1-CF)/2,0,(PF-cF/2)*DF,0];uF[1]=PF-KF+KF*CF-KF*DF/2-uF[0];uF[3]=KF-KF*CF+KF*DF/2-uF[2];tF=[Fd(v)for v in nv];eF=[Fd(v)for v in mb]
 def jF(k):v=[tF[t]**k*uF[t]+(eF[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mF,xF=jF(1),jF(2);hF=2*(mF[0]+mF[1])/PF-1;aF=(xF[0]+xF[1])/hF-PF;rF=xF[2]/hF;dF=PF+aF-zF;jsF=(xF[0]-hF*zF)/dF;ztF=xF[1]/dF;qF=[2*mF[0]-PF*(jsF+CF),2*mF[1]-PF*(ztF+DF),2*mF[2]-PF*CF,2*mF[3]-PF*DF];utF=(PF+aF)/dF;sF=[Fd(v)for v in aJ];pF=Fd(bG);nF=Fd(wq);wF=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(PF+aF)/PF**2+zF*k*nF/PF**2)),1<<58)for k in sF];beF=1/(su((1-pF)*pF**i*wF[i]for i in V9)+wF[9]*pF**9);jtF=beF*(su(sF[i]*wF[i]*(1-pF)*pF**i for i in V9)+sF[9]*wF[9]*pF**9);cxF=[beF*(1-pF)*pF**i*wF[mn(i,9)]for i in V(15)];wwF=cxF[:7]+[1-su(cxF[:7])];iF=[Fr(round(nw[i]*10**9),10**9)for i in V8];iF[0]=-su(iF[i]*wwF[i]for i in V(1,8))/wwF[0];a7=[Fr(round(fm[x]*10**9),10**9)for x in V(e)]
 for i in V(1,9):uv=[x for x in V(e)if Q[x]==i];pl=su(a7[x]for x in uv)/ln(uv);a7=[a7[x]-pl if Q[x]==i else a7[x]for x in V(e)]
 oF=[iF[Q[x]-1]+a7[x]for x in V(e)];IP,bv,Ius,a3,aZ,aU,Ijs,Izt,a4,Ijt=map(iV,(PF,KF,PF-KF,hF,aF,rF,jsF,ztF,utF,jtF));Iu,Iq,It,Ie,Isc,Icx,Iww,bt,a1,bA=[[iV(v)for v in L]for L in(uF,qF,tF,eF,sF,cxF,wwF,iF,a7,oF)];aX=[iV(wwF[Q[x]-1]/W[Q[x]])for x in V(e)];Ib,Ic,IC,ID,Iz,In=map(iV,(bF,cF,CF,DF,zF,nF));ky=mid(bv);Isk=mx(mx(aA(v)for v in bt),mx(aA(v)for v in bA));aw=[[[0.]*17 for _ in aD]for _ in aD];zu=iter(zb)
 for j in V(1,9):
  for i in V(1,j+1):
   for k in V(i+1):v=next(zu);aw[i][j][k]=v;aw[j][i][k]=v
 pt=[[[0.]*17 for _ in aD]for _ in aD];zu=iter(hg)
 for i in V(2,9):
  for j in V(1,i):
   for k in V(j+1):v=next(zu);pt[i][j][k]=v;pt[j][i][k]=-v
 for m in V(8,16):
  for k in(0,1):v=hk[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
 gi=[[[aw[n][m][k]+pt[n][m][k]for k in aE]for m in aD]for n in aD]
 for m in V(8,16):
  for k in(0,1):v=hk[m-8+8*k];gi[1][m][k]-=v;gi[m][1][k]+=v
 def ju(kx):
  E=[[[0.]*17 for _ in aD]for _ in aD]
  for n in V(1,16):
   for m in V(1,16):
    E[n][m][0]=-kx[n][m][0];E[n][m][1]=su(kx[n][m]);yl=0.
    for j in V(2,17):yl+=kx[n][m][j-2];E[n][m][j]=yl-kx[n][m][j-1]
  return E
 di=ju(aw);uw=ju(gi);gj=mx(su(ab(aw[n][m][k])for k in aE)for n in V(1,16)for m in V(1,16));lh=[[[[[0.]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3];yn=0
 for d in V3:
  for ba,(n,p)in en(qv):
   for(m,H)in qv[:ba+1]:v=zc[yn];yn+=1;lh[d][n][m][p][H]=v;lh[d][m][n][H][p]=v
 ee=[[[[I[:]for I in lh[d][n][m]]for m in V9]for n in V9]for d in V3];mr=[(n,p)for n in V(1,5)for p in V(1,W[n])];mt=[(d,mr[ba],mr[b_])for d in V3 for ba in V(ln(mr))for b_ in V(ba+1)];of=[[[[[0.]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
 for v,(d,(n,p),(m,H))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
 for d in V3:
  for n in V(1,5):
   for m in V(1,5):
    li=of[d][n][m]
    for H in V(1,W[m]):li[0][H]=-su(li[p][H]for p in V(1,W[n]))
    for p in V(1,W[n]):li[p][0]=-su(li[p][H]for H in V(1,W[m]))
    li[0][0]=su(li[p][H]for p in V(1,W[n])for H in V(1,W[m]))
 if EN:return{'SW':ee,'JT':of,'ex':di,'fs':gj}
 fq=[[of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else 0. for y in V(e)]for x in V(e)];T0=[[lh[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]for y in V(e)]for x in V(e)]
 def igt(T,s):return[[[[[ig(T[d][i][j][p][H],s)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
 def iga(T):return[[[ig(T[n][m][k],10**9)for k in aE]for m in aD]for n in aD]
 Ilh,Iof=igt(lh,10**7),igt(of,10**8);Iaw,Igi,Idi,Iuw=map(iga,(aw,gi,di,uw));IT0=[[ig(v,10**7)for v in I]for I in T0];aV=[[ig(v,10**8)for v in I]for I in fq]
 def rga(T):return mx(ab(T[n][m][k]-round(T[n][m][k]*10**9)/10**9)for n in aD for m in aD for k in aE)+1e-18
 raw=rga(aw);Igj=gj+17*raw+aC(20,gj);Ibz={k:(bz[k]-(ebz:=aC(200,su(ab(v)for v in ml)/3)),bz[k]+ebz)for k,ml in mj.items()};eehi=mx(Ilh[d][n][m][p][H][1]for d in V3 for n in V(1,8)for m in V(1,8)for p in V(W[n])for H in V(W[m]));eelo=mn(Ilh[d][n][m][p][H][0]for d in V3 for n in V(1,8)for m in V(1,8)for p in V(W[n])for H in V(W[m]));bB=mn(iA(iB(Ius,iS(iB(Ic,Ilh[d][n][m][p][H]),.5)),Iof[d][n][m][p][H])[0]for d in V3 for n in V(1,5)for m in V(1,5)for p in V(W[n])for H in V(W[m]));Iux=[am(iM(Ilh[d][i][j][p][H],iS(Iww[j-1],1/W[j]))for j in V(1,9)for H in V(W[j]))for d,i,p in eb];Icf=[iA(iB(iS(IP,2),Ic),Iux[x])for x in V(e)];Iuy=[[iB(iA(iM(IC,iS(iA(Iux[x],Iux[y]),.5)),iS(iA(iM(Icf[x],bA[y]),iM(Icf[y],bA[x])),.5)),IT0[x][y])if O[x]==O[y]else iA(iM(ID,iS(iA(Iux[x],Iux[y]),.5)),iA(iM(Icf[x],bA[y]),iM(Icf[y],bA[x])))for y in V(e)]for x in V(e)];del Ilh,Iof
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
 Ir1T,Iyq,det1,U1,Ikz=iog(0,uk,True);aQ,_,det2,U2,_=iog(2,ul,False);del Iuy;aQ=[[iS(iA(aQ[x][y],aQ[y][x]),.5)for y in V(e)]for x in V(e)];Ikt=[[iB(iA(Iq[2],Ir1T[x][y]),iM(IP,bA[y]))if O[x]==O[y]else Z for y in V(e)]for x in V(e)];Ikr=[[iS(iB(iA(Iq[3],aQ[x][y]),iM(iS(IP,2),bA[y])),.5)if O[x]!=O[y]else Z for y in V(e)]for x in V(e)];Ipx=[[Ikt[x][y]if O[x]==O[y]else Ikr[x][y]for y in V(e)]for x in V(e)];Ipy=[[iA(iB(Ius,Ic),iA(IT0[x][y],aV[x][y]))if O[x]==O[y]else iS(bv,.5)for y in V(e)]for x in V(e)];Iq1=mn(iB(iB(Iq[1],iM(iS(IP,2),iA(iM(a4,bt[Q[x]-1]),a1[y]))),(0.,2*aA(Ipx[x][y])))[0]for x in V(e)for y in V(e)if O[x]!=O[y]);Izx=[[iA(IP if x==y else Z,iM(Ipy[x][y],aX[y]))for y in V(e)]for x in V(e)];IRHS=[Ipy[x][:]+[Ipx[y][x]for y in V(e)]+[O1]for x in V(e)];zy=[];zz=[];aj=rz=0.
 for d in V3:ve=list(V(39*d,39*d+39));A=[[Izx[x][y]for y in ve]for x in ve];B=[IRHS[x]for x in ve];Af,Bf=an(A),an(B);Xf,rr=gh(Af,Bf);aj=mx(aj,rr);rz=mx(rz,aS(A,B,Af,Bf,Xf));zy.append([I[:-1]for I in Xf]);zz.append([I[-1]for I in Xf])
 Iok=[];Iol=[]
 for d in V3:ve=list(V(39*d,39*d+39));Iol.append(am(iM(aX[ve[i]],iw(zz[d][i],rz))for i in aG));Iok.append([am(iM(aX[ve[i]],iw(zy[d][i][j],rz))for i in aG)for j in V(2*e)])
 del Izx,IRHS;Ixf=[[O1 if i==j else iM(iS(bv,.5),Iol[i])for j in V3]for i in V3];xf,ok=an(Ixf),an(Iok);om,rr=gh(xf,ok);aj=mx(aj,rr);rom=aS(Ixf,Iok,xf,ok,om);Ixg=[am(iw(om[d][j],rom)for d in V3)for j in V(2*e)];xg=[su(om[d][j]for d in V3)for j in V(2*e)];lj=[[0.]*(2*e)for _ in V(e)]
 for d in V3:
  for i in aG:lj[39*d+i]=[zy[d][i][j]-(ky/2)*zz[d][i]*(xg[j]-om[d][j])for j in V(2*e)]
 dxg=mx(dsc(xg[j],Ixg[j])for j in V(2*e));dzz=mx(ab(v)for d in zz for v in d);dxo=mx(ab(xg[j]-om[d][j])for d in V3 for j in V(2*e));bE=NA((rz+(bv[1]/2)*((dzz+rz)*(dxg+rom)+rz*dxo)+(bv[1]-bv[0])/2*dzz*dxo+aC(10,mx(ab(v)for I in lj for v in I)+dzz*dxo/3))*(1+1e-12),oo);L0=[I[:e]for I in lj];Z0=[I[e:]for I in lj];Iyr=[[iM(aV[x][y],aX[y])for y in V(e)]for x in V(e)];IAt=[[iB(IP if x==y else Z,Iyr[x][y])for y in V(e)]for x in V(e)];At,yr=an(IAt),an(Iyr);Top,rr=gh(At,yr);aj=mx(aj,rr);bH=aS(IAt,Iyr,At,yr,Top);del Iyr,IAt;aH=[[iD(iw(Top[x][y],bH),aX[y])if O[x]==O[y]else Z for y in V(e)]for x in V(e)];Iun=[iM(iS(ai(Ikz),4),am(iD(am(iM(aX[y],iM(aV[x][y],aH[y][x]))for y in V(e)),(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in V(1,9)]
 def a8(M):
  T=[[[[[Z]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
  for x in V(e):
   for y in V(e):
    if O[x]==O[y]:T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=M[x][y]
  return T
 bm=[[iB(iM(IP,iS(iA(iw(L0[x][y],bE),iw(L0[y][x],bE)),.5)),aU)if O[x]==O[y]else Z for y in V(e)]for x in V(e)];bp=[[iB(iM(IP,iw(Z0[y][x],bE)),Iyq[x][y])if O[x]==O[y]else Z for y in V(e)]for x in V(e)];Ivx=iD(am(bm[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));Izo=iD(am(bp[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));IJT,ITT,IRT,IKT,IVB,IZB=a8(aV),a8(aH),a8(Iyq),a8(Ikt),a8(bm),a8(bp);del bm,bp,aH
 def a9(B,so):
  cz=[[[Z]*17 for _ in aD]for _ in aD]
  for n in V(1,16):
   for m in V(1,16):
    xh=[B[d][mn(n,8)][mn(m,8)][p][H]for d in V3 for p in V8 for H in V8]
    for j in V(mn(n,m)+2):cz[n][m][j]=iD(am(iS(xh[r],c)for r,c in so[n,m,j]),(3.,3.))
  return cz
 def igk(B,f):return[[[[[iM(B[d][i][j][p][H],f)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
 def iaddT(A,B):return[[[[[iA(A[d][i][j][p][H],B[d][i][j][p][H])for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
 def ijw(A,B):return[[[iA(A[n][m][j],B[n][m][j])for j in aE]for m in aD]for n in aD]
 Irf=ijw(a9(IRT,cg),a9(igk(IJT,ai(Ikz)),ch));Ixj=ijw(a9(IVB,cg),a9(igk(ITT,iS(IP,-1)),ch));Ixk=ijw(a9(IZB,cg),a9(iaddT(igk(ITT,iM(iS(Ikz,2),IP)),igk(IJT,iS(ai(Ikz),-1))),ch));del ITT,IVB,IZB;Isq=[[[iB(iM(a3,Iuw[n][m][k]),Irf[n][m][k])for k in aE]for m in aD]for n in aD];L=[Isq[n][m][k]for n in V(1,16)for m in V(1,16)for k in V(mn(n,m)+2)]+[IRT[d][8][8][0][0]for d in V3];Iji=iD((mx(aR(v)for v in L),mx(aA(v)for v in L)),iB(iA(IP,aZ),Iz));bi=oo
 def iqb(ds):return(mn(v[0]for v in ds),mn(v[1]for v in ds))
 def iqf(ps,qb,l0):return iA(iB(iM(iA(IP,aZ),iA(iB(Iq[0],iM(IP,iM(a4,ps))),qb)),iM(IP,iM(Iji,Iz))),iM(IP,l0))[0]
 for n in V(1,16):
  for m in V(1,16):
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
 def G(v):return(-aA(v),-aR(v))
 for m in V(1,16):j=mn(m,8);bi=mn(bi,iqf(bt[7],iqb([iB(G(IKT[d][8][j][0][H]),iM(IP,a1[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),iqf(bt[j-1],iqb([iB(G(IKT[d][j][8][H][0]),iM(IP,a1[kw[d,8,0]]))for d in V3 for H in V(W[j])]),Z))
 for d in V3:
  for sg in(O1,iV(Fr(-1,7))):bi=mn(bi,iqf(bt[7],iB(G(IKT[d][8][8][0][0]),iM(IP,a1[kw[d,8,0]])),iS(iM(IRT[d][8][8][0][0],sg),-1)))
 del IJT,IKT,IRT;Itax=iM(IP,am(iM(aX[x],ai(a1[x]))for x in V(e)));Isr=[am(iM(aX[y],iM(Ipx[x][y],iw(Z0[y][x],bE)))for y in V(e))for x in V(e)];Ion=[iA(iA(iA(iM(iV(Fr(21,20)),Itax),iV(Fr(1,10**19))),Iun[i-1]),am(iD(Isr[x],(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in V(1,9)]
 def ibx(i):A=iB(iA(Iq[0],Iq[1]),iM(iS(IP,3),iM(a4,bt[i])));B=iB(Iq[0],iS(Iq[1],.5));dn=iB(iA(IP,aZ),Iz);return iB(iD(iM(ai(A),dn),iS(ai(IP),3)),iD(iM(iM(bv,ai(B)),dn),iB(iA(iM(IP,Ib),aZ),Iz)))
 Ibx=[ibx(i)for i in V8];Iqd=[Ion[mn(n,8)-1]for n in V(1,16)];piv=oo;aI=0.
 for ct in aD:
  xl=list(V(15,mx(ct,1)-1,-1));iy=ln(xl);aW=[[Z]*iy for _ in V(iy)];IZk=[[Z]*iy for _ in V(iy)]
  for iz,n in en(xl):
   for vj,m in en(xl):aW[iz][vj]=iB(am(iS(Ixj[n][m][j],w)for j,w in ev[ct,n,m]),iS(Iaw[n][m][ct],2.**-ct));IZk[iz][vj]=iA(am(iS(Ixk[n][m][j],w)for j,w in ev[ct,n,m]),iM(a3,iS(Igi[n][m][ct],2.**-ct)))
   aW[iz][iz]=iA(aW[iz][iz],iD(aZ,Icx[n-1]))
  aW=[[iS(iA(aW[a][b],aW[b][a]),.5)for b in V(iy)]for a in V(iy)];qe,Zk=an(aW),an(IZk);Ioo=[[Z]*iy for _ in V(iy)]
  for a in V(iy):
   for b in V(a+1):
    fo=aW[a][b]
    for t in V(b):fo=iB(fo,iM(Ioo[a][t],Ioo[b][t]))
    if a==b:assert fo[0]>0.0023;piv=mn(piv,fo[0]);Ioo[a][b]=iQ(fo)
    else:Ioo[a][b]=iD(fo,Ioo[b][b])
  Xf,rr=gh(qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)]);aj=mx(aj,rr);rX=aS(aW,[[IZk[j][i]for j in V(iy)]for i in V(iy)],qe,[[Zk[j][i]for j in V(iy)]for i in V(iy)],Xf);aI=mx(aI,rX)
  for iz,n in en(xl):Iqd[n-1]=iA(Iqd[n-1],iS(am(iM(IZk[iz][j],iw(Xf[j][iz],rX))for j in V(iy)),2.**ct))
  fr=list(V(mx(ct,1),8));IV7=[[iM(Icx[m-1],iD(iB(am(iS(Irf[n][m][j],w)for j,w in ev[ct,n,m]),iM(a3,iS(Igi[n][m][ct],2.**-ct))),iA(IP,aZ)))for m in fr]for n in fr];IA7=[[iA(iA(iM(aU,am(iS(Ibz[n,m,j],w)for j,w in ev[ct,n,m])),iS(Iaw[n][m][ct],2.**-ct)),iD(iA(IP,aZ),Icx[n-1])if n==m else Z)for m in fr]for n in fr]
  for iz,n in en(fr):Iqd[n-1]=iB(Iqd[n-1],iS(am(iM(iM(IV7[iz][vj],IA7[vj][vl]),IV7[iz][vl])for vj in V(ln(fr))for vl in V(ln(fr))),2.**ct))
 Iqc=[iB(Ibx[mn(n,8)-1],Iqd[n-1])for n in V(1,16)];Iyt=iD(iB(O1,am(Icx[:7])),(7.,7.));Iop=iB(iB(Ibx[7],Ion[7]),iD(iM(ai(Izo),Iyt),iA(aZ,iM(Ivx,Iyt))));Iqa=mn(iA(iA(Iz,iM(aU,Ibz[n,m,j])),Idi[n][m][j])[0]for n in V(1,16)for m in V(1,16)for j in V(mn(n,m)+2));Igl=[[[iD(iA(iA(Iz,iM(aU,Ibz[n,m,j])),Idi[n][m][j]),ai(IP))if n and m and j<mn(n,m)+2 else Z for j in aE]for m in aD]for n in aD];Igl0=iD(Iz,ai(IP));IRm=oo
 for n in V(41):
  for m in V(41):
   for j in aE:
    if(j==1 and n==m)or(j>=2 and j>=mn(n,m)+2):continue
    gl=Igl[n][m][j]if 1<=n<=15 and 1<=m<=15 else Igl0;IRm=mn(IRm,iA(Ic if mx(n,m)>7 else Z,iM(iM(Isc[mn(mx(n-1,0),9)],Isc[mn(mx(m-1,0),9)]),gl))[0])
 prow=[su(aA(aV[x][y])*aX[y][1]for y in V(e))for x in V(e)];jb=Fr(int(round(chi*10**9))-mx(int(round(ee[d][n][m][p][H]*10**9))for d in V3 for n in V(1,8)for m in V(1,8)for p in V(W[n])for H in V(W[m])),2*10**9);hq=[int(round(T0[x][y]*10**7))for x in V(e)for y in V(e)];hr=mn(Fr(1,10)-Fr(mx(ab(v)for v in hq),10**7),Fr(int(round(chi*10**9)),10**9)-Fr(mx(hq),10**7),Fr(mn(hq),10**7)+Fr(1,10));im={"pmin":mn(v[0]for v in Iqc),"plong":Iop[0],"Qf":bi,"q1":Iq1,"mcl":Iqa,"Rmu":IRm,"pdet":mn(det1,det2),"pU":mn(U1,U2),"mDel":mn(iV(Fr(1,10))[0]-mx(aA(v)for I in IT0 for v in I),Ic[0]-mx(v[1]for I in IT0 for v in I),mn(v[0]for I in IT0 for v in I)+iV(Fr(1,10))[0]),"abnu":Ijt[0]-In[1],"mpiv":piv,"spf":(Ic[0]-eehi)/2,"spa0":iV(Fr(1,3))[0]-Ib[1]-(Ic[1]-eelo)/2,"rows":IP[0]-iV(Fr(1,10000))[1]-mx(am(iM(Ipy[x][y],aX[y])for y in V(e))[1]for x in V(e)),"pmax":iV(Fr(7,100))[0]-mx(aA(v)for I in aV for v in I),"prow":iD(IP,(21.,21.))[0]-mx(v+aC(120,v)for v in prow),"chi_a2":mn(Ius[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-Ic[1]),"chi_a":Ius[0]-Ic[1],"ds1":mn(Ijs[0]-Iji[1],Izt[0]/2)-(1+a4[1])*Isk,"ds2":a3[0]-(aA(iB(Ijs,iS(Izt,.5)))+Iji[1]+3*(1+a4[1])*Isk),"cup":mn(IP[0]+aZ[0],3*aU[0])-(Iz[1]+aU[1]+Igj),"z_h7":Iz[0]-iD(aU,(7.,7.))[1],"rbez":iB(iA(iM(IP,Ib),aZ),Iz)[0],"CD3":1-(IC[1]+ID[1]+3*Isk),"pm_CD":mn(IC[0],ID[0]/2)-Isk,"u_min":mn(v[0]for v in Iu),"pcoef":bB,"tau_min":mn(v[0]for v in It),"epar":aZ[0],"s0":a3[0],"hgeom":aU[0]};im={k:v-aC(20,ab(v)+1)for k,v in im.items()};return{"mg":im,"rs":aj,"SW":ee,"JT":of,"ex":di,"fs":gj,"pole":[v[0]for v in Iqc],"iradii":(rz,rom,bH,bE,aI),"es":jb,"em":hr}
bb=pq();del mj,mk,cg,ch,jp,et,ev
if not EN:del uk,ul
del nw,fm,zb,hg,qu,mc;del yg,yh,md,hk,me,jm,zc;ft=[]
for _k in aD:
 ed=[]
 for zf in V(1<<_k):
  ua=0
  for zd in V(_k):ua=(ua<<1)|(1-((zf>>zd)&1))
  ed.append(ua)
 ft.append(ed)
def hs():return[[[[[],[],{},None],[[],[],{},None]]for _ in V3]for _ in V3]
def qg(I,k):
 mz=(1<<k)-1;na=ft[k];ll=k+1;la,avs=I[0],I[1]
 if(1<<ll)>2*ln(la):ae={};go=ae.get
 else:ae=[None]*(1<<ll);go=ae.__getitem__
 for x,cu in zp(la,avs):
  key=(((x>>k)&1)<<k)|na[x&mz];g=go(key)
  if g is None:g=ae[key]=(AR('I'),AR('d'))
  g[0].append(x>>ll);g[1].append(cu)
 I[2][k]=ae;return ae
def jy(I,l,k,av):
 sy=l-k;ll=sy-1;qh,bvs=I[0],ly if av else I[1];n=ln(qh)
 ae={}if(1<<(k+1))>2*n else[None]*(1<<(k+1))
 assert n<=ln(bvs)and(I[2]or all(map(_lt,qh,qh[1:])));i=0;hb=1<<ll
 while i<n:y=qh[i];p=y>>sy;b=(y>>ll)&1;hi=_bl(qh,(p<<sy)+(b+1)*hb,i,n);ae[(b<<k)|p]=(qh[i:hi],bvs[i:hi],(p<<sy)+(2*b-1)*hb);i=hi
 xm=[(key,*g)for key,g in(ae.items()if type(ae)is dict else en(ae))if g is not None];au=(xm,ae);I[2][k]=au;return au
def ei(I,av):
 au=I[4]
 if au is not None:return au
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
FP={};FS=[('f',),0];EP={}
def nb(rj,B,a,l,bx,cz,apr=True,av=False,tL=0):
 P=[2]*9;rk=[0.,0.,0.];fu=gp.get((a,l,bx))
 if fu is None:af=[(a+l-2*k-1,k,l-k)for k in V(mn(a,l))if a+l-2*k-1<=bx];fu=(a+l<=bx,af);gp[a,l,bx]=fu
 sz,af=fu;ka=[[],[],[]]
 if tL:sz=sz and a+l==tL;af=[m for m in af if m[0]==tL]
 for rl in rj:ka[rl[0]].append(rl)
 if sz:
  for d in V3:
   if not ka[d]:continue
   kb={}
   for ze,i,jz,fi,ax in ka[d]:
    ay=B[d][fi]
    if not ay[0]:continue
    qi=kb.get(fi)
    if qi is None:
     if ln(ax[0])<2:qi=zp(ay[0],ly if av else ay[1])
     else:qi=list(zp(ay[0],ly if av else ay[1]));kb[fi]=qi
    br=cz[a+l][i][jz];P[2*i+jz]+=1
    for x,cu in zp(ax[0],ax[1]):
     ad=x<<l
     for y,dj in qi:br[ad+y]+=cu*dj
 for L,k,sy in af:
  for d in V3:
   if not ka[d]:continue
   fj={}
   for ze,i,jz,fi,ax in ka[d]:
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
     for key,xo,bvs,of_ in gq:
      ap=aget(key)
      if ap is None:continue
      pp=zp(xo,bvs)if ln(ap[0])<2 else[*zp(xo,bvs)]
      for row_,cu in zp(ap[0],ap[1]):
       ad=(row_<<sy)-of_
       for ek,dj in pp:br[ad+ek]+=cu*dj
    else:
     au=ay[2].get(k)
     if au is None:au=jy(ay,l,k,av)
     P[2*i+jz]+=mn(2<<k,ln(ax[0]));ht=au[1];mz=(1<<k)-1;na=ft[k];bget=ht.get if type(ht)is dict else ht.__getitem__
     for x,cu in zp(ax[0],ax[1]):
      key=(((x>>k)&1)<<k)|na[x&mz];qi=bget(key)
      if qi is None:continue
      ad=((x>>(k+1))<<sy)-qi[2]
      for ek in qi[0]:br[ad+ek]+=cu
 for d,i,jz,fi,ax in rj:
  ay=B[d][1-fi]
  if not ay[0]:continue
  if a<l:
   L=l-a
   if L<=bx and(not tL or L==tL):
    rm=1 if(1-fi)else-1;xp=(1 if rm==1 else 0)if a%2==0 else(0 if rm==1 else 1);br=cz[L][i][xp];il=ax[3]
    if il is None:
     il=[0.]*(1<<a);nd=ft[a]
     for x,cu in zp(ax[0],ax[1]):il[nd[x]]+=cu
     ax[3]=il
    P[2*i+xp]+=ln(ax[0])+ln(ay[0]);A0=ay[0];A1=ly if av else ay[1];e_=0
    for h,cu in en(il):
     if cu:
      hb=h<<L;s_=_bl(A0,hb,e_);e_=_bl(A0,hb+(1<<L),s_)
      for y,dj in zp(A0[s_:e_],A1[s_:e_]):br[y-hb]+=cu*dj
  elif a>l:
   L=a-l
   if L<=bx and(not tL or L==tL):
    br=cz[L][i][jz];go=ei(ay,av).get;xq=ft[l];xr=(1<<l)-1;P[2*i+jz]+=mn(1<<l,ln(ax[0]))
    for x,cu in zp(ax[0],ax[1]):
     dj=go(xq[x&xr])
     if dj:br[x>>l]+=cu*dj
  elif tL<2:
   go=ei(ay,av).get;nd=ft[a];bj=0.;P[6+i]+=ln(ax[0])
   for x,cu in zp(ax[0],ax[1]):
    dj=go(nd[x])
    if dj:bj+=cu*dj
   rk[i]+=bj
 k_=FS[0],tL;FP[k_]=FP.get(k_,0)+mx(P);FS[1]+=1
 return rk
def gr(ey):return{L:[[[0.]*(1<<L)for _ in V2]for _ in V3]for L in ey}
def lm(bx):
 cz={}
 for L in V(1,bx+1):cz[L]=[[[0.]*(1<<L)for _ in V2]for _ in V3]
 return cz
def db(x,cl):return Fr(int(round(x*cl)),cl)
def gs():
 ea={}
 for k,v in(("be",hf),("ch",chi),("C",C),("D",D),("z",z),("nu",wq),("r",bG)):ea[k]=db(v,10**12)
 ea["ta"]=[db(v,10**12)for v in nv];ea["eps4"]=[db(v,10**12)for v in mb];ea["sc"]=[db(v,10**12)for v in aJ];b_,ot,xt,D_,z_=ea["be"],ea["ch"],ea["C"],ea["D"],ea["z"];cp=1-b_;ba=cp-Fr(2,3);u=[cp*xt+ot*(1-xt)/2,None,(cp-ot/2)*D_,None];u[1]=ba+Fr(2,3)*xt-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xt+Fr(1,3)*D_-u[2]
 def jr(k):v=[ea["ta"][t]**k*u[t]+(ea["eps4"][t]if k==2 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mq,Xc=jr(1),jr(2);ho=2*(mq[0]+mq[1])/cp-1;al=(Xc[0]+Xc[1])/ho-cp;ar=Xc[2]/ho;w=[]
 for kd in ea["sc"]:cl=(2*kd-kd*kd*(cp+al)/cp**2+z_*kd*ea["nu"]/cp**2);assert cl>0;w.append(Fr(math.ceil(Fr(2**58,1)/cl),2**58))
 rr=ea["r"];be=1/(su((1-rr)*rr**i*w[i]for i in V9)+w[9]*rr**9);cx=[Fr(0)]+[be*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in V(1,81)];jt=be*(su(ea["sc"][i]*w[i]*(1-rr)*rr**i for i in V9)+ea["sc"][9]*w[9]*rr**9);ps=81*rr/((1+rr)*(2+rr)**2);ee=bb["SW"];oq=7;mt=su(cx[1:oq+1]);dk=ot*(1-mt**2);xu=[];im={}
 for i in V3:
  bj=Fr(0)
  for n in V(1,oq+1):
   vp=[]
   for r in V(1<<n):
    qf=dh[n,i][r];H=0
    for k in V(cj[n]):H=2*H+1-((r>>k)&1)
    vp.append(ot-db(ee[qf][n][n][H][H],10**9))
   dn=cx[n]**2*su(vp)/2**(2*n+1);im[i,n]=dn;bj+=dn
  xu.append(bj)
 dl=su(xu)/3;vl=[dl-xu[i]for i in V3];di=bb["ex"];gj=bb["fs"];vq=[aa(v)for v in cx]+[0.]*20;kd=[0.]+[aa(ea["sc"][mn(n,10)-1])for n in V(1,100)];bf,yu,vr,aP=aa(ot),aa(z_),aa(ar),aa(cp);tc=mx(ab(v)for v in bz.values());ne=bf+(yu+vr*tc+gj)/aP**2;R=[0.]*81;qj=[0.]*81;gt=[];fv=0.
 for n in V(1,61):
  for m in V(1,61):
   ja=0. if(n<=oq and m<=oq)else bf;oa=mn(n,m);lp=[(.5,n+m,0),(2.**(-1-oa),ab(n-m),1)];lp+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(oa)];ad=vq[n]*vq[m];oh=kd[n]*kd[m]/aP**2
   for prob,J,j in lp:
    mult=ja+oh*(yu+vr*(bz.get((n,m,j),0.)if n<=15 and m<=15 else 0.)+(di[n][m][j]if n<=15 and m<=15 else 0.));hn=ad*prob*mult
    if J<=80:R[J]+=hn;qj[J]+=ab(hn)
    if J>=1:gt.append(hn);fv+=ab(hn)
 ou=aa(be*w[9]*rr**60)*(1+1e-12);gu=ne*2*ou;R_lo=[R[j]-(qj[j]*2e-13+gu+1e-18)for j in V(81)];R_hi=[R[j]+(qj[j]*2e-13+gu+1e-18)for j in V(81)];ke=aB(gt);lq=ke-(fv*2e-13+gu);lr=ke+(fv*2e-13+gu);ov=aa(1-b_-dk-dl)+lq;vs=aa(1-b_-dk-dl)+lr;assert ov>0;hu=NA(1/vs,-oo)*(1-1e-12);hv=NA(1/ov,oo)*(1+1e-12);xv=.5*(hu+hv);kf=[];kh=[]
 for i in V3:rn=aa(vl[i]);kf.append(NA((1+(hu if rn>=0 else hv)*rn)/3,-oo)*(1-1e-12));kh.append(NA((1+(hv if rn>=0 else hu)*rn)/3,oo)*(1+1e-12))
 W_lo=[NA((1-kf[i])*kf[i]+2*hu/9,-oo)*(1-1e-12)for i in V3];W_hi=[NA((1-kh[i])*kh[i]+2*hv/9,oo)*(1+1e-12)for i in V3];kg=aa(be*ps);do=NA(hu*kg,-oo)*(1-1e-12);return{"ex":ea,"a":ba,"ab":jt,"Di":xu,"db":im,"Rm":R,"Rl":R_lo,"Rh":R_hi,"tl":hu,"th":hv,"tm":xv,"B_lo":kf,"B_hi":kh,"Wl":W_lo,"Wh":W_hi,"Gl":do,"pl":[NA(aa(v),-oo)*(1-1e-12)for v in cx],"ph":[NA(aa(v),oo)*(1+1e-12)for v in cx],"pm":[aa(v)for v in cx],"fs":gj}
K=gs();del bz
def vt(n,r):ow=cj[n];return r>>(n-ow)if ow else 0
def td(n,r):
 H=0
 for k in V(cj[n]):H=2*H+1-((r>>k)&1)
 return H
def fw():
 ee=bb["SW"];of=bb["JT"];bf,a5=chi,aa(K["a"]);Y={a:[[K["pm"][a]/(3*2**a)]*(1<<a)for _ in V3]for a in V(1,16)};M={a:[[0.]*(1<<a)for _ in V3]for a in V(1,16)};X={a:[[0.]*(1<<a)for _ in V3]for a in V(1,16)};el=[0.]*3;gv=[0.]*3;dq=(K["th"]-K["tl"])/(2*K["tm"]);jj=oo;cn=oo;fx=[None]+[[[[[[]for _ in V2]for _ in V(W[n]if n<=8 else 1)]for _ in V3]for _ in V3]for n in V(1,16)];fy=[None]+[[[[[]for _ in V2]for _ in V(W[m]if m<=8 else 1)]for _ in V3]for m in V(1,16)];lc=[None]+[[td(n,r)for r in V(1<<n)]if n<=8 else None for n in V(1,16)];nf=[None]+[[vt(m,r)for r in V(1<<m)]if m<=8 else None for m in V(1,16)]
 for n in V(1,16):
  tb=lc[n];pn=W[n]if n<=8 else 1
  for i in V3:
   de=bw[n,i];tm=dh[n,i];fz=[fx[n][i][d][p][fo].append for d in V3 for p in V(pn)for fo in V2]
   if tb is not None:
    for r in V(1<<n):fz[(tm[r]*pn+tb[r])*2+(de[r]>0)](r)
   else:
    for r in V(1<<n):fz[tm[r]*2+(de[r]>0)](r)
 for m in V(1,16):
  to=nf[m];sk=W[m]if m<=8 else 1
  for d in V3:
   de=bw[m,d];fz=[fy[m][d][q][fo].append for q in V(sk)for fo in V2]
   if to is not None:
    for r in V(1<<m):fz[to[r]*2+(de[r]>0)](r)
   else:
    for r in V(1<<m):fz[de[r]>0](r)
 lt={}
 def ox(m,dr,ca):
  key=(m,dr,ca);au=lt.get(key)
  if au is not None:return au
  qk=K["pm"][m]/(3*2**m);B=[]
  for d in V3:
   bl=[]
   for sB in V2:
    df=1-sB if ca==2 else sB
    if dr is None:
     qh=[]
     for q in V(W[m]if m<=8 else 1):qh.extend(fy[m][d][q][df])
    else:qh=fy[m][d][dr][df]
    bl.append([qh,None,{},qk*ln(qh),None])
   B.append(bl)
  lt[key]=B;return B
 OD={};OE={};MG=gr(V(1,16));XG={};RQ={};EY={};cF=Fr(str(chi));aF=Fr(K["a"]);tF=3*Fr(K["tm"])
 def gF(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<1e-15;return q
 for n in V(1,16):
  for m in V(1,mn(16,20-n)):
   FS[0]='f',n,m;hw=n<=7 and m<=7;bq=hw;ja=0. if hw else bf;ey=[L for L in V(ab(n-m),mn(n+m,15)+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];ng=MG if n+m<16 else XG.get(n+m)or XG.setdefault(n+m,gr(V(1,16)))
   if bq:
    xx,qm=W[n],W[m];assert ja==0;fF=[[[(cF-gF(ee[d][n][m][p][H],7))/2 for H in V(qm)]for p in V(xx)]for d in V3];nF=[[[tF*(aF-fF[d][p][H])+(tF*gF(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0)for H in V(qm)]for p in V(xx)]for d in V3];f=[[[float(v)for v in I]for I in J]for J in fF];nh=[[[float(v)for v in I]for I in J]for J in nF];jj=mn(jj,mn(v for J in fF for I in J for v in I));cn=mn(cn,mn(v for J in nF for I in J for v in I));assert jj>=0 and cn>=0
    for d in V3:
     for p in V(xx):
      for H in V(qm):
       for vu,dc in((nh[d][p][H],nh[d][p][H]*3e-16),(3*K["tm"]*f[d][p][H]/2,3*K["tm"]*f[d][p][H]*3e-16)):
        if vu>0:dq=mx(dq,dc/vu)
    qk=K["pm"][n]/(3*2**n)*K["pm"][m]/(3*2**m)
    for ca in V3:
     for dr in V(qm):
      A=hs()
      for d in V3:
       for i in V3:
        for p in V(xx):
         vu=nh[d][p][dr]if ca==0 else 3*K["tm"]*f[d][p][dr]/2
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
    aw=3*K["tm"]*(a5-bf);assert aw>=0;qk=K["pm"][n]/(3*2**n)*aw*K["pm"][m]/(3*2**m);A=hs()
    for d in V3:
     for i in V3:
      for p in V(W[n]if n<=8 else 1):
       for s in V2:
        la=fx[n][i][d][p][s]
        if not la:continue
        I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
    io=nb(ej(A,n),ox(m,None,0),n,m,15,ng,apr=False,av=True)
    for i in V3:el[i]+=io[i]
   if n+m>15:N=n+m;RQ[N]=mn(RQ.get(N,9.),K["tl"]*K["pl"][n]*K["pl"][m]*aa(K["a"]-Fr(chi))/(3*2**N)*(1-1e-12)/qk);EY.setdefault(N,set()).update(ey)
 for L in V(1,16):
  for i in V3:M[L][i]=[x+y for x,y in zp(*MG[L][i])]
 for N,ng in XG.items():
  rq=RQ[N]
  for L in sorted(EY[N]):
   for i in V3:r0,r1=ng[L][i];de=bw[L,i];X[L][i]=[vv+(y if s_>0 else x)for vv,x,y,s_ in zp(X[L][i],r0,r1,de)];k=i,N,L;OD[k]=rq*(aB(r0)+aB(r1));OE[k]=rq*aB([x if s_>0 else y for x,y,s_ in zp(r0,r1,de)])
 OX={}
 for j in V(1,16):
  if K["Rm"][j]==0:continue
  assert K["Rl"][j]>0;dq=mx(dq,(K["Rh"][j]-K["Rl"][j])/(2*K["Rm"][j]));add=K["tm"]*K["Rm"][j]/(3*2**j)
  for i in V3:M[j][i]=[vv+add for vv in M[j][i]]
 u=2.**-53*1.01;Df=su(v for k,v in FP.items()if'f'==k[0][0])+FS[1]+260;EF=Df*u;EO=40*u;assert EF<1e-10>EO
 for k in OX:OX[k]*=1-EO
 for k in OD:OX[k]=OD[k]*(1-EF-1e-14);OE[k]*=1-EF-1e-14
 dq+=EF+1e-14;FP.clear();FS[0]=0;assert dq<1e-4;return{"Y":Y,"M":{a:[[u+v for u,v in zp(p,q)]for p,q in zp(M[a],X[a])]for a in M},"M0":M,"OE":OE,"delta":dq,"er":el,"OX":OX}
at=fw();del ly;ni=(0,7,11);oy=[None]*11;oy[0]=[[[0],[0]]for _ in V3]
for ge in V(1,11):
 jn=[]
 for hl in V3:
  ro=[]
  for _s in V2:
   _sgn=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<(ge-1)
   for vw in V2:
    gf=hl+1+vw
    if gf>=3:gf-=3
    te=_sgn*(ni[gf]-ni[hl]);_sub=oy[ge-1][gf][1-_s];xz=vw*xy
    for bu,pj in en(_sub):ed[xz+bu]=te+pj
   ro.append(ed)
  jn.append(ro)
 oy[ge]=jn
def ds(L,i,dz):em=L//2;az=L-em;dt=1 if dz>0 else 0;lo_s=dt^(em&1);return(oy[em][i][dt],[oy[az][c][lo_s]for c in V3],[(i+em+qw[gw])%3 for gw in V(1<<em)],az,(1<<az)-1)
def ld():
 d=at["delta"];ip=[];iq=[];S=[Fr(0)]*16
 for n in V(1,16):
  bj=0
  for i in V3:
   de=bw[n,i]
   for dz in(-1,1):ki,gx,eo,az,lm_=ds(n,i,dz);bj+=su(ki[r>>az]+gx[eo[r>>az]][r&lm_]for r in V(1<<n)if de[r]==dz)
  S[n]=Fr(bj,3*2**n);assert S[n]>0
 for a in V(1,16):
  for i in V3:
   tabs={dz:ds(a,i,dz)for dz in(-1,1)};de=bw[a,i];Mi=at["M0"][a][i]
   for r in V(1<<a):ki,gx,eo,az,lm_=tabs[de[r]];gw=r>>az;ph=ki[gw]+gx[eo[gw]][r&lm_];ow=Mi[r];ip.append(ow*ph*((1-d)if ph>0 else(1+d)));iq.append(ow*ab(ph))
 ya=aB(iq);rp=aB(ip)-ya*1e-12;rq=aB(K["pl"][n]*aa(S[n])for n in V(1,16));bf,a5=chi,aa(K["a"]);ql=mn(bb["SW"][d][n][m][p][H]for d in V3 for n in V(1,8)for m in V(1,8)for p in V(W[n])for H in V(W[m]));tf=mx(0.,(bf-ql)/2);gy=[]
 for n in V(1,41):
  for m in V(1,41):
   if n+m<=15:continue
   ja=0. if(n<=7 and m<=7)else bf;jc=tf if(n<=7 and m<=7)else 0.;aw=a5-ja-jc
   if aw<=0:continue
   Sn=aa(S[n])if n<=15 else 0.;zh=aa(S[m])if m<=15 else 0.;gy.append(aw*K["pl"][n]*K["pl"][m]*(Sn+zh))
 vy=aB(gy)*K["tl"];yb=rp+4*K["tl"]/3*rq+vy;return yb,rp,rq,vy
SP=(20.1460413,[1.7690339e-4,1.8019376e-4,1.7941809e-4],[4.4297513e-5,4.2895964e-5,4.387306e-5]);rs=SP[0]if EN else ld()[0];del bb["SW"],bb["JT"]
def oz(jd):
 def il(ye):
  cz=[]
  for a in V(1,16):
   for i in V3:
    dd={};I=ye[a][i];de=bw[a,i];tm=dh[a,i]
    for r,pw in en(I):
     if pw:ep=1 if de[r]>0 else 0;key=((tm[r]*2+ep)*16+((r>>(a-1))&1)*8+(((r>>(a-2))&1)if a>1 else 0)*4+(((r>>1)&1)if a>1 else 0)*2+(r&1));dd[key]=dd.get(key,0.)+pw*jd
    for key,ag in dd.items():cz.append((i,key>>5,a*32+((key>>4)&1)*16+(key&15),ag))
  return cz
 return il(at["M"]),il(at["Y"])
def gz():
 bf,a5=chi,aa(K["a"]);ez={};fa={};yO={}
 for N in V(16,61):
  bj=0.
  for n in V(1,N):m=N-n;ja=0. if(n<=7 and m<=7)else bf;bj+=(a5-ja)*K["ph"][n]*K["ph"][m]
  ez[N]=K["th"]/3*bj;fa[N]=K["th"]*mx(K["Rh"][N],0.)/3;yO[N]=K["ph"][N]/3
 return ez,fa,yO
def je():
 tg,aK=oz(1+at["delta"]);tM=[[t for t in tg if t[0]==i]for i in V3];tY=[[t for t in aK if t[0]==i]for i in V3];ez,fa,yO=gz();qo=[1-K["B_lo"][j]for j in V3];qp=[at["er"][i]*(1+at["delta"])for i in V3];pd=[[]]+[[u-1]for u in V(1,5)]+[[(u-5)//2,(1-(u-5)//4)*2+(u-5)%2]for u in V(5,13)];PL=[0]+[1]*4+[2]*8
 def pend(u,n,ep,f1,f2,l2,l1):
  st=pd[u][:]
  for k in V(n):
   s=ep^(k&1);inc=(f1,f2,l2,l1,0)[k if k<2 else k-n+4 if k>n-3 else 4]+1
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
    for ii,j,base,ag in tt[i]:k=(j,)+qr[u*512+base];dd[k]=dd.get(k,0.)+ag
    per.append([k+(ag,)for k,ag in dd.items()])
   out.append(per)
  return out
 aM=agg(tM);aY=agg(tY);Z18=lambda:[[[0.]*20 for _ in V13]for _ in V3];G1=Z18();ti=Z18();du=0.;aL=2*K["th"]/3;OX=at["OX"];om=[[(N,ez[N]+fa[N]-su(v for(j,M_,L),v in OX.items()if j==i and M_==N),yO[N])for N in V(16,61)]+[(L,v,0.)for(j,M_,L),v in at["OE"].items()if j==i]for i in V3]
 nT=mx(3*ln(aM[i][u])+2*ln(aY[i][u])+3*ln(om[i])+9 for i in V3 for u in V13)+mx(ln(t)for t in tM+tY);assert(nT+8)*2.**-53<1e-11
 for H in V(20):
  tj=[[0.]*39 for _ in aG];ha=[0.]*39
  for i in V3:
   for u in V13:
    ga=i*13+u;pu=PL[u];aN=0.;row=tj[ga]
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
      else:aN+=ag*mx(ti[j][0][H-fg if fg<H else 0]for j in V3)
     v=fg-H
     if v>0:aN+=aL*yo*v
    ha[ga]=aN
  qs,_=gh([[(1. if ba==b_ else 0.)-tj[ba][b_]for b_ in aG]for ba in aG],[[v]for v in ha]);dl=1+Fr(1,10**10);T_=[[Fr(v)*dl for v in I]for I in tj];h_=[Fr(v)*dl for v in ha];ef=mx(su(I)for I in T_);du=mx(du,aa(ef));assert ef<Fr(1,2);Q_=[Fr(I[0])for I in qs];aj=mx(h_[ba]+su(T_[ba][b_]*Q_[b_]for b_ in aG)-Q_[ba]for ba in aG)
  if aj>0:Q_=[v+aj/(1-ef)for v in Q_]
  qs=[iV(v)[1]for v in Q_]
  for i in V3:
   for u in V13:ti[i][u][H]=qs[i*13+u]*(1+1e-9)+1e-15
  for i in V3:
   for u in V13:
    bj=0.;pu=PL[u]
    for(j,fg,u2,ag)in aY[i][u]:dr=H-fg if fg<H else 0;eq=PL[u2];bj+=ag*((fg-H if fg>H else 0)+qo[j]*(eq-dr if eq>dr else 0)+ti[j][u2][dr])
    for(N,ag,yo)in om[i]:fg=N+pu;bj+=yo*((fg-H if fg>H else 0)+mx(ti[j][0][H-fg if fg<H else 0]for j in V3))
    G1[i][u][H]=bj*(1+1e-9)+1e-15
 pa=[su(t*(((1-K["B_lo"][i])*ti[i][0][H]+aL*G1[i][0][H])/K["Wl"][i])*(1+1e-9)for t,H in((26,15),(1,16),(9,19)))/16+3e-14 for i in V3];return pa,du
ir=SP[1]if EN else je()[0];iu=2.**-ac["po"]if ac["po"]else 4e-12;cq=ac["lm"];bn=ac["eg"]if EN else 19
def pb(pc):
 A={}
 for a in V(1,16):
  bl=hs()
  for i in V3:
   I=pc[a][i];de=bw[a,i];tm=dh[a,i];fz=[(bl[d][i][fo][0].append,bl[d][i][fo][1].append)for d in V3 for fo in V2]
   for r,v in en(I):
    if v:d=tm[r];xapp,vapp=fz[d*2+(de[r]>0)];xapp(r);vapp(v)
  A[a]=ej(bl,a)
 return A
def tk():
 vz=iu;ru=K["tl"];yx=at["delta"];kl={a:[[v*(1-yx)for v in at["M"][a][i]]for i in V3]for a in V(1,16)};pd={a:[[v*(1-yx)for v in at["Y"][a][i]]for i in V3]for a in V(1,16)};km=[1-K["B_hi"][j]for j in V3];AM=pb(kl);fc={}
 for a in V(1,16):
  fc[a]=[]
  for i in V3:cs=1.5*km[i];fc[a].append([cs*vv+ru*qk for vv,qk in zp(kl[a][i],pd[a][i])])
 AP=pb(fc);del at["M"],at["Y"];F=[None]*(bn+1);hc=[None]*(bn+1)
 for g in V(1,bn+1):
  FS[0]=g
  bx=16 if g>18 else g;iw=[0.]*3;Fg={}
  for L in V(1,bx+1):
   pe={L:[[[0.]*(1<<L)for _ in V2]for _ in V3]}
   if g<=15 and g==L:
    wa=2*ru/3
    for i in V3:
     de=bw[g,i];tm=dh[g,i];bl=pe[g][i];kn=kl[g][i];nm=pd[g][i]
     for r in V(1<<g):s=1 if de[r]>0 else 0;bl[s][r]+=wa*nm[r]+kn[r]*km[tm[r]]
   for a in V(1,mn(g,15)+1):
    b=g-a
    if b<1 or F[b]is None or g>19 and L>14>b:continue
    if a==L and any(hc[b]):
     for i in V3:
      de=bw[a,i];tm=dh[a,i];bl=pe[a][i];kn=kl[a][i];fe=hc[b]
      for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=kn[r]*fe[tm[r]]
    for l,by in F[b].items():
     io=nb(AM[a],by,a,l,bx,pe,tL=L)
     if L==1:
      for i in V3:iw[i]+=io[i]
   by=[[None,None]for _ in V3];kp=False
   for i in V3:
    for s in V2:
     I=pe[L][i][s];aq=AR('I',[r for r,v in en(I)if v>=vz]);ao=AR('d',map(I.__getitem__,aq));by[i][s]=[aq,ao,{},su(ao),None]
     if aq:kp=True
   if kp:Fg[L]=by
   del pe
  F[g]=Fg;hc[g]=iw
  for Fb in F[1:g]:
   for l_,by in Fb.items():
    if l_>13:[t[2].clear()for r in by for t in r]
 del AM;dv=[0.]*3;dg={}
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
     for r,v in zp(I[0],I[1]):arow[r]+=v
  if cm is None:continue
  by=[[None,None]for _ in V3]
  for d in V3:
   for s in V2:I=cm[d][s];aq=AR('I',[r for r,v in en(I)if v>=vz*(1+3*(L==18))]);ao=AR('d',map(I.__getitem__,aq));by[d][s]=[aq,ao,{},su(ao),None]
  dg[L]=by;del cm
 del F;pf=[0.]*3;cs=[2/(3*K["Wh"][i])*(1-1e-14)for i in V3];er={};bc={};lv=[0.]*3
 FS[0]='Z'
 for L in ZL:
  k9=9+2*(L<18);Z={L:[[AR('d',bytes(8<<L))if L==cq else[0.]*(1<<L)for _ in V2]for _ in V3]};bD=set()
  for a in V(1,16):
   wa=2*ru/3
   if a==L:
    for i in CI(L):
     de=bw[a,i];tm=dh[a,i];bl=Z[a][i];kn=kl[a][i];nm=pd[a][i];iz=km[i]
     for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=1.5*iz*(kn[r]*km[tm[r]]+wa*nm[r])+ru*nm[r]*km[tm[r]]
     if any(dv):
      Prow=fc[a][i]
      for r in V(1<<a):s=1 if de[r]>0 else 0;bl[s][r]+=Prow[r]*dv[tm[r]]
   for l,by in dg.items():
    if l in bD:continue
    if a+l>19+(a<k9)+(L<18):continue
    io=nb(AP[a]if L<16 or L>18 else[t for t in AP[a]if t[1]in CI(L)],by,a,l,cq,Z,tL=L)
    if L==1:
     for i in V3:pf[i]+=io[i]
   no=19-a+(a<k9)+(L<18)
   if no in dg:bD.add(no)
  for i in CI(L):
   tol=1e-14/cs[i]
   for dt in V2:I=Z[L][i][dt];aq=AR('I',[r for r,v in en(I)if v>=tol]);ao=AR('d',map(I.__getitem__,aq));er[L,i,dt]=(aq,ao);lw=aB(I);qt=(lw*(1+1e-15)-aB(ao))*cs[i];bc[i,L]=bc.get((i,L),0.)+qt;lv[i]+=lw*cs[i]
  del Z
 ET=(su(16+mx([v for k,v in FP.items()if k[0]==g]or[0])for g in V(1,bn+1))+bn+40+mx(v for k,v in FP.items()if k[0]=='Z'))*2.**-53*1.01;assert ET<1e-9;EP['t']=ET
 del kl,pd,fc,AP,dg;np=[pf[i]*cs[i]for i in V3]
 return(np,cs,er,bc,lv)
ZB=ac['zb'];ZL=V(1,19)if EN else V(16,20);CI=lambda L:[i for i in V3 if L<16 or L>18 or ac['ze'][L-16][i]==EN];(bg,FAC,kq,pg,tq)=tk();del bw,dh,ft
ZC=ac['zc'];tR=tq[:]
if EN:tq=[tq[i]+ZC[4][i]for i in V3]
def fn(L):return 26*mx(L-15,0)+mx(L-16,0)+9*mx(L-19,0)
def le(i,Lc=90):
 rw=22*Lc+1;ek=11*Lc;fk=[ip8(-580)[1]];pow8=[ip8(k)[1]for k in V(-4400,1)];from operator import mul as a0
 for dz in(1,-1):
  ga=[[0.]*rw for _ in V3];ga[i][ek]=1.
  for L in V(1,Lc+1):
   wc=dz if(L-1)%2==0 else-dz;yz=[[0.]*rw for _ in V3];wd=ek-11*(L-1);gw=ek+11*(L-1)+1
   for c in V3:
    I=ga[c];rx=I[wd:gw]
    if not any(rx):continue
    for inc in(1,2):nc=(c+inc)%3;dphi=wc*(ni[nc]-ni[c]);we=yz[nc];ry=wd+dphi;we[ry:ry+ln(rx)]=[x+y for x,y in zp(we[ry:ry+ln(rx)],rx)]
   ga=yz;ad=-fn(L)-580;wd=ek-11*L;gw=ek+11*L+1;tr=pow8[wd-ek+ad+4400:gw-ek+ad+4400]
   for c in V3:fk.append(su(map(a0,ga[c][wd:gw],tr)))
 yf=ip8(16*(1+(Lc+1))+(11*(Lc+1)-fn(Lc+1)-580))[1];po=yf*4;return(aB(fk)+po)*(1+1e-12)+1e-18
def wg():
 bh=[0.]*3;jk=[0.]*3;sq=[0.]*3;ks={};dx=[0.]*3;he=[bg[i]+tq[i]for i in V3];wi=[ip8(v-580)[0]for v in V(-320,201)]
 for L in ZL:
  Lq=fn(L);ks[L]=11*L-Lq
  for i in CI(L):
   cs=FAC[i]
   for dt,dz in en((-1,1)):
    ki,gx,eo,az,lm_=ds(L,i,dz);hz=kq[L,i,dt];ix=[];sp=0.;eu=0.;lx=-1;wk=0;wl=None
    for r,uq in zp(hz[0],hz[1]):
     p=uq*cs;gw=r>>az
     if gw!=lx:lx=gw;wk=ki[gw];wl=gx[eo[gw]]
     v=wk+wl[r&lm_]-Lq;b_=wi[v+320]
     if p>b_:wo=-ilc(p)[0]+v/16;eu+=p-b_
     else:wo=580/16
     ix.append(p*wo);sp+=p
    rf=1+2.3e-16*ln(hz[0]);sp*=rf;bh[i]+=aB(ix);jk[i]+=55.*sp;sq[i]+=sp;dx[i]+=eu*rf
 _il=iL(iV(Fr(1,10**14)))[0]
 for(i,L),qt in pg.items():bh[i]+=qt*(-_il+ks[L]/16);jk[i]+=qt*(ab(_il)+ab(ks[L])/16);dx[i]+=qt
 b0=ip8(-580)[0]
 for i in V3:jv=mx(bg[i],b0);wo=-ilc(jv)[0];bh[i]+=bg[i]*wo;jk[i]+=ab(bg[i]*wo);dx[i]+=mx(bg[i]-b0,0.)
 if not EN:eB=aC(1000,su(jk)+su(map(ab,bh))+su(sq)+su(dx)+su(tR)+10.)+1e-11;return{'p':(bh,jk,sq,dx,tR),'eB':eB,'ET':EP['t']}
 for i in V3:bh[i]+=ZC[0][i];jk[i]+=ZC[1][i];sq[i]+=ZC[2][i];dx[i]+=ZC[3][i]
 assert 11*cq+fn(cq)<=320>=11*cq+100;ET=mx(EP['t'],ZC[5]);jf=[bh[i]+jk[i]*1e-12+20*ET*sq[i]+1e-13 for i in V3];nq=[1-he[i]*(1-ET-1e-14)+1e-12 for i in V3];assert all(0<v<.1 for v in nq);Zi=[]
 for i in V3:Zi.append(SP[2][i]+dx[i]*(1+1e-12)+1e-15)
 assert rs>20 and mx(Zi)<1+6e-6;ku=[1+jf[i]+580*nq[i]/16+ir[i]+ilc(Zi[i])[1]+1e-12 for i in V3];assert all(v>0 for v in ku);h=.5*(su(K["Wh"][i]*ku[i]for i in V3)-rs/16)+1e-12;_eh=aC(1000,su(jk)+su(ab(v)for v in ku)+10.)+1e-11;return{"h":h,"eh":_eh}
CH=wg()
def main():
 assert PH in("entropy","geometry");do=K["Gl"];ah=Fr(ac["gn"],ac["gd"]);ia=Fr(ac["cn"],ac["cd"]);assert K["ab"]-K["ex"]["nu"]>Fr(2,10**9);assert at["delta"]<4.3e-9;assert Fr(do)>Fr(3877119,1000000);assert 9*ia*ia*ah<1
 T=10**12;fl=lambda x:int(Fr(x)*T);R={"phase":PH,"all_passed":True,"certified_c":str(ia),"certified_gamma":str(ah),"gain_floor_trillionths":fl(do),"scope":"Finite; both phases."}
 if EN:
  assert Fr(499000,501**2)**100>2**99 and 95**100*2**2332<10**900 and 241**100*2**2198<10**900
  assert 3326**2*(1427425**2+284177**2+1711603**2)>448*4*449*694*10**11 and 334380*10**4<5013*667047
  assert 4987*448*(95*2431+241*2297)>876*2*10**9
  assert all(x<K["B_lo"][i]<=K["B_hi"][i]<x+1e-9 for i,x in en((.332668072,.334379676,.332952250)))
  assert 1.0179<K["tl"]<=K["th"]<1.018 and bg[0]>95e-9 and bg[2]>241e-9 and mn(tq)>.89
  h=CH["h"];sd=Fr(CH["eh"]).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd;assert sd<Fr(1,10**7);assert nt<Fr(3480198272,10**9);nt-=Fr(1324,10**9);assert nt<ah*Fr(do)
  R.update(net_rate_ceiling_trillionths=int(-(-nt*T//1)),interval_eps_h_ceiling_trillionths=int(-(-sd*T//1)),gamma_margin_floor_trillionths=fl(ah*Fr(do)-nt))
 else:
  assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in V3);m=bb["mg"];wp=ac["fl"]
  for k in m:assert m[k]>wp.get(k,0.)
  P=CH['p'];e=CH['eB'];assert CH['ET']<=ZC[5]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3)
  assert bb["es"]>Fr(1,5000000);assert bb["em"]>Fr(3,5000000);assert bb["rs"]<1e-11
  R.update(pole_margin_floor_trillionths=fl(m["pmin"]),min_pivot_floor_trillionths=fl(m["mpiv"]),long_margin_floor_trillionths=fl(m["plong"]),qf_floor_trillionths=fl(m["Qf"]),pair_det_floor_trillionths=fl(m["pdet"]))
 pr(json.dumps(R))
if __name__=="__main__":main()
