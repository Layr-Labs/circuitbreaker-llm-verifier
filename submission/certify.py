# certify.py: stdlib-only verifier; see proof.md/geometry.md/walks.md.
import base64,gc,json,math,struct,time,zlib;from decimal import Decimal,getcontext;getcontext().prec=50;gc.disable();from fractions import Fraction as Fr;rg=range;en=enumerate;flo=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip

# Interval enclosures.
NA=math.nextafter;INF=math.inf
def ivfr(fr):
 lo=flo(fr)
 while Fr(lo)>fr:lo=NA(lo,-INF)
 hi=flo(fr)
 while Fr(hi)<fr:hi=NA(hi,INF)
 return(lo,hi)
def ivx(x):return(NA(x,-INF),NA(x,INF))
def iadd(a,b):return(NA(a[0]+b[0],-INF),NA(a[1]+b[1],INF))
def isub(a,b):return(NA(a[0]-b[1],-INF),NA(a[1]-b[0],INF))
def imul(a,b):
 v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return(NA(mn(v),-INF),NA(mx(v),INF))
def idiv(a,b):
 assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return(NA(mn(v),-INF),NA(mx(v),INF))
def isqrt(a):
 assert a[0]>=0;lo=math.sqrt(a[0]);hi=math.sqrt(a[1])
 while Fr(lo)*Fr(lo)>Fr(a[0]):lo=NA(lo,-INF)
 while Fr(hi)*Fr(hi)<Fr(a[1]):hi=NA(hi,INF)
 return(NA(lo,-INF),NA(hi,INF))
def ilog2(a):
 assert a[0]>0;ln2=Decimal(2).ln();w=Decimal(10)**-40
 lo=(Decimal(a[0]).ln()-w)/ln2;hi=(Decimal(a[1]).ln()+w)/ln2
 return(NA(flo(lo),-INF),NA(flo(hi),INF))
def ipow2_8(k):
 # enclosure of 2^(k/8) by exact power-of-two scaling and interval sqrt x3
 q,r=divmod(k,8);a=(flo(1<<r),flo(1<<r))
 for _ in rg(3):a=isqrt(a)
 f=2.0**q;return(NA(a[0]*f,-INF),NA(a[1]*f,INF))
def err_gamma(n,absum):
 u=2.0**-53;g=n*u/(1-n*u);return NA(g*absum,INF)
IVLOG2={};IVPOW={}
for _k in rg(-320,321,37):
 _a=ipow2_8(_k);_v=(Decimal(2)**(Decimal(_k)/8))
 assert Decimal(_a[0])<=_v<=Decimal(_a[1]),(_k,_a)
_LN2D=Decimal(2).ln()
_LOGT=[flo((Decimal(512+k)/Decimal(1024)).ln()/_LN2D) for k in rg(512)]
def ilog2c(x):
 # interval log2: frexp+Decimal grid+Taylor tail bound.
 m,e=math.frexp(x);k=mn(int(m*1024)-512,511);m0=(512+k)/1024
 u=(m-m0)/m0;au=ab(u);tail=au**4/(4*(1-au))/0.69+1e-15
 v=u-u*u/2+u*u*u/3;v/=0.6931471805599453
 c=e+_LOGT[k]+v;w=tail+abs(c)*2.0**-50+1e-15
 return(c-w,c+w)
def ipow2_8c(k):
 v=IVPOW.get(k)
 if v is None:v=ipow2_8(k);IVPOW[k]=v
 return v
T0=time.time();bt=list(rg(1<<18));ly=[1.]*(1<<15);lz={'arc0':'c-jGW0*U>0a|i3>F)9sx06cv9XXm+n05ggy?I`MBj(I~Ya7+>RJzy&kx*M}E0|Tgi058^L)-~%en)=Xr!Unc1pARDjMJWg=L<z7(jcq{)Rz+@o0RB(<27LhTuP4F{Sy)yY*DkSr07=AP&=AH+uW&~cpEDOU4SfJ`Q4bJ4>wN$>7CokJNH4`G@lPo(i8|PG4?%ZMlRel?P#0W21V<_UIFN8#OIw(H^*4n#y=+@Ap(;dJzA$SkV0{2YdMn&JGfVXv&OAa*xb`T605DiE`-1>hqE(w79V|{fcmrQLNGi{3@+416el*f0#xwbS05nYwE?I{)4*joth(s1@hkXD-t7*VvC0GAu5FQZwwmUWgcKLHFKx?BfAV$hI$0aK;?|j8IVGVs*DmEki;CT;ArDy|r<4h1{$~<8&Qa=r1BUiU)T`E)g6hBQgP(Jw*qdMh9Izuot*G73n9yxeLrzYY@S6&f9KE6S6|9fV?nR82fws%WYP;l&c5KyRb$Yd62{jT>Z;q~u9do;~C0})I-1VM*Fr8WaY5ksOsTR3|n-%&w2s6p|*XLD(L8^5}9r+apHFH@^<#dqpaEpe7PsX>b`0AhD%OIKDYNcY!#!YEcfMsX!MRYL4c>@uoDPfW8X?@jr4ff_C`D}w;I0eMz$khzF?aBx$6L{y1rWqklrK4}(FTxte%&QZ5%CUrzp=4LpU&NH6gQhfmbd^`nk>N%rAeoY@CbVL_TW-vBPCv~qEoh#~;<+GxAL2WLy;dq8^j(UVx1!nDgGga+pl~UqrHgh^tD`}Z?jV$3mdcr)cgl4;$5~*1Jjs','c12':'c-mtK`@jDGg8$1IlK!1wi2bk2xZz&_qx*k0Mw@@%{{{Se_dg#<Zf1~U2xVkvjA7(wbYPhOe=1N6C<j!V!8nWI3`5YrEsXyEzyEvp@6W$7pm_AZfd5&HLW~>!?`7a;sDY?uYysk||B?Uxf%pvXfT{!FH~_{50BTrKr~','c34':'c-mtz|FeO`{QpcA^S@JA%zvK*(qDo69EMK}N`L<{2(g$mYp|HZAoE@ri_wC`<X;ctBo_03`<O2<8UFwG|KY#oe|s6WGgL8LW-R-s%$V|@_y2h&!`~+v5C1*&kL&lzKR$na{vG}^@qhcj$$#JfSNs3ye+-N4zqc%W%-Sp}48B0K<bfv30r7q&1x7Wdl>Y`SYK+UEcJE;^XSxox--J1ysfTgJ-`Rh(nXdogW&RApK-cqud;r1B$9|vu8$t*J0MW#Biv','cc':'c-nPX30O|q8^8O#=QU<z8|x@pTZj>&h$2Lmu{5&(EeY)um32%bOEg3(TazW#$QCJ-Eo8|S$(WH6vbKHqTkidT_kQ<NS)S*8?sM*Y&w0<go%j9SqazPh-%76@oub|}U7Q>wT3hiR?$x;qG~eH>vb9prvQ_W$$BHcRH?dU{mZ(ofsfrqjL!V$T`KoIx$)$IIPyLLjt`%Q0$r_Q42-BH6)^t88^!rEiu93|5Gkg_2%XHqot5tV|-tJo0a+&FG_$0i)Bh<{)G`JyXO2~>w<dNn=OHXaeBX!HW{3=Vs9Lyq1tvM^Ao@9j;nQAA@&(+>;sct!!5ALPN&omdanrj}P*7ZL_H|$Q8`KyLJ*Sws_XC?BTMgzY?PyBvUKCxOeS%bwktcnGu-(KP6bxmw@Eq$Lq=AnAjSebV8C;q6FCiJ+b)sZjF6#v{H<n{WB`5$V&WC}}P34ZeoW42}~TNBLmeZcg7NN#l_xBZ4M58!<c5>@wz^qG)g0SV(2_x{q88tP;e(gt`J@b?1W*36rGcvxTFtu@*5JK`;Zea|7`J7vk}snpm(^_J)demB^`>zVf!>O@ca#5t<copM-6J~GAL-q6?-YQ{|hK1EOT#yj-N!Rl*s)i3^sX@-dZd~cA$TsKiC-K5WZ)9ear`YW<L94l+8>ApuZdZ)ZFl@5GK2f3(^XRGgx!ZeilBtfy%bP$ubT9cJaCV3Nm;z`SC^bT+8##OeN4Lh~eFozpFlyjcO9Y4<PE&#XrC{#%X?u8jwhNH*jpmNg_)wT=K)5$Paw93#iSsN6Np3XKk@R0+7`U0r7$mE71KLD@yd^qrCGRZOWXiwU``Z7%5mx{tZi)py@G;x(w@|hyZf4EX{wU-&?*%iG=L@#3MEzxhf-x>UEAmFT#nGAC#!qiHz?u@%W=W{tCyt`)i0@x4^dzKsK;7_jLmzDsZAd$hMp$oyODWfW29g`HkUWceI^86HJcOExc%oo@a6M9n3Lt)={5OqlYbeK5%lE~{)Pt=Ix;4+i#x{U4neXXc<i@=|TAX7Bc5jh{$KKX%c+mwm1rgg(~Ef6O7X@@vz?H?E<5Q%q*NE02_LI(_<l#V5u1HWHSY@<Ewlv&V(g#iiZw@c_aZ^$Jy)=&F)0kP#2vv(uY=`y{l7Z!g_J7l)jUS$wSF1t*wJEE;D(h9kFsy&w2UJ>Y2#Ex<W(;66%hSt5W6}ZF=dBo}RcH+mXP-Yh{^Cp=UMUT%xzsI57<x1#F7NP%&0o_K`^TDSIMv{vEgW@1)4-B$JkHW#<7lLf0i15kiX)!7ZLBS=pS@em%%#FJIF&K<7tqphg<+AdJp+^aH>jU;Q*fZ$d1>_YdX|+(lR~+!WAzum*d1N^me&uWO{UP8K_*+B31?lxKm27wdEJ=cZ`v&I#A1l*H{g|HdGZwyBGZv$SpQx5|fb@b0MHEvuh$%cIrC-1$=&%mVw#oe8fe8Vw3-mq#y_>+)LFm~}!0(jA1~h}Ydkj92UdOd#?mJR}+tv3DX^;L+k8!0s98|yUp?x?-=(t+@{4D%+7!sRcuPN+OG4VK?C>w@9J&6<dVfIOwvq^DO;9bDF!HlMoOy7J6XbY2903Rw@wD>6NnNLsZLhcWNp)Zu!MV~Ob;;>Ag`DeRPy@WdC4WlO-(!;naPI`K;f%#F)&F0MXnG9D&FZPu9%`eMelMMoiLm5QW$FD`<JS>VZz8WMaOETlKU};a3>x*7&G-@J!rS|_uFRrE!n$Rj6JghtRbdAt)1AVnE()XIW3Dd1Bbazk|E?EP9Es%{nx9A)!R72eFbv8<doqt0_npC^CW*hk_us)Z*+nHR}j~3q3w@%?PC-H$zv|haSe`Dx_Z>YBewC63g8LXfx6U`Sw&;SV9$b=*^zAC(;6M?%k|2i_izJUe4@Y_2GSOJ@zVd@&-=Sz02-v+;zN_wu(f~aBAUcnZ0aZCDv57GW9J-Pz7^TZ!+z{JatqSrr3(r|Q}+Oqa}q!K=P#+b1(>Ak9_Pv(3gJu_e_({mtwYbPD@2epUB!z=L}5%~JmcygvX=ohMw7vHoUX2LQ*-BiDuC(NDC{@6=hS;KK#vDvX=tJg}xf3(3cOw4*|cvU%hX?@~IRVDUjEqS{kp;hWI^Djj;T!lSaLG>;sTeVl1!Fh~dC|<CUu-l~z*@azI>c2MCRGVUkck|Hp->hvr9rMZ&{#&GcN^7Z2x5C}lVpRp&$XLqaveFT*meBJjD!s3{6U7xWX5+OU)#UL16!fwuTzgFEQ!J53F+Vb$z3A;vwY^=)^V^M$AexBUX&BQ*El8)Agj+MB$6z}6f_7jv8LgBK{K73vtt2Y_>H#^zl^9t>^j$@#*fCf+#N_G{qS3u#)^wN>8V_d}H&PU;F@3G56EZIQ9USVU+i!tBc4p0#jt|3kgKMn#HUooIbtfYmFD`o~H*vej*`UloRuiKn`A8QSoq(=9L+P4&`QWe^>>XjGg;XS;Y_4}AzEx~LHSU6*q_FVAPalM9A*@Ghe)$RBuM3wQ$YtB}0Uh|E%LMpS*Ro9PmMvO4ApAKZFQb^F;Jc4F-<>}hgXZjm(^4pj^hRQTMmhDnPiUvOkTH>DkP0>MM{RE@n|gPZDs!6*a%T&^@Bq5zpybBHpSfQ4O6<f6?8JB~bQtATf_kh%mRw!6i3ww<do#EuKk(VRVOA-WZ<ZlSYdSPgS^mxs+xLO;_(0jla}!r_)3?`KK0clb&E<NTvafM2+5>NQn;cxqj(w)6F{~eBa|IiE1{+&%6^FWWzXZULE&3xydi13)U6q?%4)UGC4e5thE(cXIQ_xPyw|3)MtFu_2RLpU1Jt4M5+|X0{+>nGUXhj#?RARle2rawM_8moRdcvjIgPRHPluYu%853dDIr$XF8%61>>ml%|kYcww-&hS2VBT6-WDeun>iOd9AzzF5HybX}T!FLG>o5&P!wsCr>#Fa6o=b)^c(ef(m;JTul0Xy}_y<=!9`VuW&&Md)10_$FfB}D)dwf6`9M7IfgpdHejp&s~W*$(mqSK#bXH)Qs1b($qV4O@+EVv;ocRdXp8lk9zD7Fk8>j_J$B!RETa(NlLl3AR&4-;dhpG?oOCGxf))oE0;MN@T4lh%X$ejdpkrVk&Wqwk<m@6q83xw)qjo1>_pBzDOI*6KfY+HH36dKpP3b9YX1&(@+oZ*@zLh#SAB_Q!!s3holD&2dHTZBbKOO=`Zz^E^?Gh=;+HSqI9p7&Z8S=5jDsDoVuu9BR-7c1}L?u8<w{lpSLU^8+QZH_ExJGiZ1t)WMdBwx(xI7QNRp_xb{_@7GhQMW-m245n=_rt2K0NMH^>lOrB)bcMd!ZzmEXsab_choQM{;1dP`w`Am54ohx>56hOBuu%ia^FK&GP1miy5@?Bb)_*m4cq91eaa032k>Zr*uBXL&!Pl&A-)DkO(EA?gqSUfJvBm}+Q%{<tZ6_m6*bDq$hTeoumr5Hc{1oFe85YGr&}zdjZ12lVfjb>G1Y6mIQC*i$!BlpF3;Y*u5RMg%!(tzDlh1MEKT8t*k7NQGzX0Ze1n~6yZUrzs9sI}3ZBaih3Va)Y&v)#rmQ3Q0jHgJgh{lS8*@jby>Lk)!X>jPR1$r7mANZF(6v!MM!ED@IuUbmRZevFkb6YOf@}tWn<^PxmEBz$=9PtPZFCaYc(3#atn||~^;dtv1{h`42mVPZ937?RXkqmvjR3e9Mb^5#ENS4Bivbvp};qs}9-<bY=7;7i|Krx>FK?qH%Bhy{4urfx=(P6dhG(AE{G@MhT0?DZ267U1+V?256*ATWeQub=_lxZ-6x)sM*_Q6;B<HxVyNu~Jn(a_MmzL(_VygG#J_A4q3Lys!KzYF+Q)P;E{zp<=|Jb!CpEtm=211bSjyY+nfaU!j|!I+FAV+Y`N;rNkC{J16VG_GpYpZuCg;d*-w!D;R`p-pyZGCFEXLaU*Y*9_yE{;GZ#p|bW;{}87+ZoypkgLwz2xoYa#3dCLn)l9JkE&4UVyS^tcnh93b!o=nH&4WTacVSnI@PnuxP$iZ`3Z*IdjWf8@CLz;7=sim?cN7!-#Aa87b4_)r8+4I**!w*~RH-l=gx*L99wrX@TPXZnmvT_IO~BiB#DhYy#JAco4}&XoY5Bwzebj=1_cf5vxdZ-F3$1x41?RNcKnSbrO_=b9kQV+~wh$A-mEv6S7#>*E*5uEog)imO=W*`W5IAtUT?&6-9@uPpe>sA7W2;-Zs`@@4n$&2HUFGxR`ReuR!jJ0vN_p4XKG4*h#J9ep?rsoTe-tNIVOaz4-VZh5?ZtU3MCVB60?pE9hRMwEf5bctFLEFj<j^An1al16tRTxZ*q}h|IBU#d3TBx~UF=AmbvDdrM~q=Hd(1hWxYUaICxgy;C$yeMxLn0Myu!L=YD1@EZFY#&zT~q=^0lY3q^}+GdOha6o>*wfycU`CJ@}L~?BTzPvDf!vchl;b|KJ^w@1wjnJ`Man!wF(&e?gOjU!ASsga$ui^WW87h*yoog(u2ugUZ^4FpqwE`ZFgpp)<bq>q;M8%*?`}PcP`>ZFGL_=a*WmBEGepX*`29HLu6F;9yuU{U@$h3A@IWEO8L3_prJ9xz>}o4vkRg6g|NR3mCfr=EuRTYBumXd%*#@cjPK>OWCrx1&q5U_0X_AWZE&&#e;q}R|tE9IXe;`PH;pS_uURuIv&081C^Jaxa+OBG+WlSn$1c^$zGhUSSdk71}wS2g@<w86Up2og7Zu)Ruoq4CLWq;y`N(jb=bKya{6X+*nWc{;+1n^Dn+nY$d45apU$M}GgklqzMRV5Mtg4N)-L6CbmKm1)P=jmohP;473zf_2=xo?ypvdB4=l0;p1%PvvQ<QNcMyNPO0@MQ(-$#svKa3i`44wFbtsP>afVy<kqZdsM3H;Kisb@6XRGl7u!LIeThEita*<BCGz0qyat)Nres&3p*=oGRIP|HyA~?%cl6CP9S>XOHOoev&!PHQtsB)dr)w}i3RFE|+aYX$rQL8Ro(xZBpmKo+>CIgx@3_0GX7TD7j>$sXK?v_sB&+$j;&ZxP-y|QL{_GCI8m-tHrw8_MPlxp*NNZeP%@^^vBqgMB4+^(Zv?;&$VNfg-~?fn_G%Rr19Gs%Q;G@$M{l=&KMUoR!kHcz?H$B><@*(S?m!z1hcP|I)y?L{ytu|8jRh^Ghv9qaTL#ly5~7sAs{FxBDHB3aHKYc`YYg)>-3x_Sd=zMX5LFPn{lXUW?;$$fU*)Pv~lCYUw@re-Q_3(G}eap2z?_|4$m2Ns?&v=Xk+9kt11`i4>qbC^c9XuqA&1EEB8_s_3`K1DFv1BO49vt19X4%R8H2AvJJ3U6Unuwl$>Eo2&-(H+%bxn2e#@dhG=-QPOhC}kAP%KL)vFUuc^Zsef2`*IxjOSdlk8n$V<bewIhs0;U{DEtv3-%8D7C-&uLZZvlDI+)FHY58=}7u{Sw!hS69zevo8-qJIwsdBp#N78o(Gv*xA#|Pg^Ge=ypb?sT-F8VHv=U8wpJh+QDxl0yE7>tB;#gNO(QEWU~a0XVK{PZs=drS_u|4FHjZ*`FIfUJh=LGbBGzpNoW|E5(*v?dup=!bV(OU4S^p^<Pm9AeJsZJ`!r8O<>wikKlvbe_Meje_doC!_&uUe-ZG%fRm=a60Jk&tOFiai4NV^xIMR)*bk9Gkmsw!t7e%`s4pe$d`xO>PDTJb>L0JKqa@gR~eO&_>6lN(|jspx0i}vgzrknXLrE=nuZ65{2!$oAe8','codes':'c-p;>KTE?<0K^l|zVx-RiD|1zUrF*x;I&Cx6^GgqDMW+}{sB>x;G$hb5L~2_gWys`MJj@mAE2Ax#Bbwh>IV=U^tL;=`*D)==aPSjW$8clJ7kw9dPKH#l+g!Ftu7v^2V`gA27bE$hHG7&6X(_2&>vc$G`jK7eK_0K_V58s{)AJ2)$n+J1;?5710PE52&=pk_A+!0ly?SNXjJDhCD@$6YJzQ~tce3=DzZm6OKpO(iX9b}A%KQeO7td*q$1Byg5oHz0K+@LW)Z;)Fh~sXdLmA-9C7jX6dSF`&t4eun9~vTTtLCormGxI*V0qAhv!A@G9KT*UwP;+>`qwANI$}H!BoiGB6WoI!V0MQO~`5WTCns5t3fLI','dirF':'c-s5_<Lqq)zI0gz3F80|{{LEt`Tv)UMgRZqn#aJfWiA8nvl$GGIwu%}bRuB*|KEokaK3nc1OT<W7&-','flip':'c-n<hyKTcT5Pc*Cg$9I(rGgaU2rOK<G6YZIlJNu?fp#)LvJru_8NwsDRAt06De-8~$t!sOdv^zZY#<xJLKs!=_ugYf4Ks?JRULQ(?c0resgAEeBjAlhJ;1RwxYzjlM!>}fTw+VSM^6U|H9kFVP@x3Ju7Z&i9U>fep#p^o15He^K+kDIl<O#;ukX_tgmT0~sMD)p?hYbmxHj)7@i?ioatz6C?#7*%)Kz(9{E2j@w24Q-NiWKZ-Bp<&T~?b}{cKW3kN+X>@bs2U$b~3ZA6T6xwl0nTX2`B+sll=(&cxKGHtSAEtIm?ZiP4`be?)e7ase!|KfQ&`2nK3s^9#0zCvy','fs':'c-s5>{~r)C{s#hv|Nj{oKqLc@gn<8G7K{fI!wSF#;F0<du>xY`|NqExFcP8&p>O)t*sBMN6jZLZ7n#4}=M!kRcy*OWX2~{o8TS3IJUg>qvCEmhTgl~Txjuj+DsFR;BipN3fjAjI%OdvN+N0s@(Oo-x>=+rn<v;xY$N0BMqt7QicM50BjCFw=0rQqtn=pwOaXkM1kLl<CuWx?<-No`#{2!<I@9*Le!2kE{UvY7Pe=py1h>P?5c=6)PcUA$Y9AC)(8~dc{<zx2FtI2#|W%^{^zXu0bG%9F%H741v7q(w=KjD1PL>Uhy<_|g+UDmAZ$0j^T7q|SQ#4K@E$<i+Sty6;MCTEwv;O^NQAI_-~e7V`PU~g^A9O-*Pt8|=71^!g$CTnckdDk=IdqK|<&8EZaPPiH|x>_%Fg#gvWvg@v{ckU(5N^y0)o%rCvvS+?`pmGnkajyzoET_<YZt@GZp8t!KC;RkB-|LWK+u9)}vs<y3S7cf<^TdVons|fl9v?h;Snd1<iGs*Hz9#Nc(~nENB#nQ>xVb15J=^#tFiA^ER5?u|$bDj;qiDa9$)q1oe=p`Zv^`XX{o|dq*9De+l7*iv&aFv&c`<S6szeCzjh*!(G4bFRpLHh_6JxdJ%n_42dJrmC0suK?08I','psi':'c-muNfC4^Qor1|r85o|d$h2axpT;mRui+h|EE51)aR;6','pulse':'c-mc$dpuML6vyX2=26Ue%&TF>Bbh=Xl(N}sdWd}5QlBWRRaRvaEww75JVK--de|*O9-B55i7k&x?}re><WWc_Gc@ClJ9qBAJMAC)$NqE9`F_tI=Xa24)|75D`k3u!rRju9YGmEjNeYau^mUFv)yFpDD95M%?c?JJigk$vMhXQClOi3LZKP1bFhNkc6JJ4+RI5=GFrcc{R5~5Q2^_+|0l;A31WAE$yca}uOdLlL3JK|S#Q%^O0uYS>1Q8g80^vA8kdhud+t))wVzCJq&>x|~Agn_vlau&}lQGkLbOfgGyQLfqww3j;HJC=uV<VFq2<<j^QL7OeZEDbJhH4UJ8B?b|S_)N&exkwFbPUBnfCAt+zySyyhT|Ye0tC?D)%)I_AZ0xo4FGHH+5~)r3ep++_dpyNlhaHQ0-`fOkRWvc@L5fR5Q6-Vfe|$oMo7KT=Lf$DfFQLfKF%0K7b1dTgs!EI=}Z9BP_8wBD2##GLZw{JoZjzXHZGU*nRFxU6Q;#@d=<?Y9mX+?!;!0uDU+}kMIngBAWSiYsYSIgOs5lsDTo+i+Hb%hNs_9u)BqsJWGcsW1PKACNDaaei#0Z?UxE-xvJ^N$K{V5*g8&FY07>c$aFQ~iHZah~)C<79DVN>v^t{$caWJHE$ND}mdDL##8@}@Q+#{uT<!{eSYFTwjJx;+DA?(%b*JNweyB^28TC9#!A1ElovZ8Z7os}v4Ji{%aq-);I@fLB%RI=2vEEm@8IQRG<KULbCtvzXF4yHECXI_*gN{Y*lzx2PCP*#^jJAA*Ys<a}o#33!Ytekl=qP-yXi_ntSn10<|C<+J=`POD{2>c<i$1#`vep|4B_o1D$#-QecO6qe&YMUZG*s<i{${FPjE8R|RjZ$B0P3Rqt*fMV<d#CWvX_EdHh}*EyJ`X8TnNi|)MfgbPS1A|PF54>{?uyAR>i`4Xd=lLD{@Apm66>x%-6+~s+;Biz@80Tj>Wt&k$~1TTe$ng~@8&IbzT=muOFs9d&T~P~ZBX8@uBY!_PS+``{KB2y4b)2)6HQc|*}fk3iQ|!*_*vj?KaKqBgWO-%rJ#v}GKkj6X)toFw>!F+J^ImbU9cOCEHx+<Z4B_1MJu?@q2?irPPbSK95cBog@v4I=jD<BwXAt#Vo-~9!)f*Y_V|R@ia+wZU$Krmmd3wZHe))tZL(1=^F4c_rpgEiHyWidx?P66mTu}Cm7Qj1><eKsN5cEXR@XCP(vGa$QLHt1V^g%>t8Z2)?M0X(;>5GpPOdJqnFEK8-Zfj?c}Wuf>?zOiEOP{eRP>PE{oYlw{_VD<lBm}+lFv%7JzE^xzwgey)I`s`*5K+XJH&ZZDE@MNRqTMO>F5EUone_NPu69X9J8u#jm<t6tGs2(9N#o&9@gSQbdvrNHi5@}qtdQcT!xihDL?n!U0?0-n(G|pKewa0TP8`cmE=WUtMmL)l735?%Civq59`DgOZfe(!)?PJc8p~t@!Y*3_uP!f!S*H#Ldw?;CLauYdO7DKk#qQQm_=nwY|?XdkB37?^+QMQQRt@_4+yeyiTV4(hLa8#@~F=g8+P|TdOMN8><BoRB?|7f%X}j$H#7+<Y7Kl)yJh&w3u?YKD|6)h=0g5dg{|q>;E8!Ni$iDTho@&AzkOZ_jqs7UzOEIC59v8^4+=%onj`P$9kv@++N|GwyUnV0Yp!#V6x$Yk)r!?y`8YcCW`SGD6En#&ZQt@1|C?dbf`(PDeW{JdU1FLBQ@0dej<yh6DBIkAj|(nMioDXe72H+d#(8TV^pf=O+%Eq9oS$FYv59c0Q_QyLznbG7&E`*p@)X*(E9}sy<bCHgMFNvq?Y=v6@^92k-AbMuvcD<lns~LA$N?JDzZV2t7iNXkD=RDCIc3-^`Iz=y@Sa6pcP?Iyg(8K;1#9L$k^XADV*ZIk17h=*=EIxCO=&?f{!7zqGK0!z9^&x+0c`UF5d','ray':'c-jG90iga2QveO%H4D`_4rrtfO?M6@aq_`1@`_IkmctB}O$_?!4E*{HCm0P+Y4Adg@FCX?>y!=eY7T#N4uMS#-OcWM(DC1%{Baiy(<ltgNDR){4Et9K`N{BB3HIwE34NFi@+ka;qxZZh1a|@nFtYn@Ljf_z1vAnGDI5hWH3Yqm22bV&ovs9IWdv$H1o=t^s@nxphy}^31)cu|s9Ob!Pz8!&1oXM|sxb<eqz8*R2GCOm%AEuV<^%By1A&G2D!~2tIR#C}1)P=!=6(cS_Wfye|G*pq<BkQ6-~1GY{_`sW)$0JfF$_Y92|yAJm~IWNTMG@b_rA9b8nFysA`DK&3{%qxdUptQ&Gq1O_2)AY0(TBw%MIja4b*W7*Ut(5GxSqX^i|FMC8`Sw_Y8<d4Qu8Ix%T{wvGz;D_0RnOj6w)+Hv#JC_nFcDKPm+JZ2#F9`G<r77ML6-p5g','ray2':'c-n=IQ3}8?2tz}=kKX^Zt+k{UoXo)(`G^lS1Pvi}c6{=oHz!~B&95ef!z95<^`vU9<g>@w#0)a^s3^IaXNv#9{NhC0XH9j=','sk':'c-qr+^8dBudrGm~*F&c*Eg8N)-}BvgdS!4g$Noa!4~kry{J*^J6knMv5Ec3}<rss<pZcT#hMEtd0*wE*W&P4PBo|@E65Y*obuI&!KL_KBpX>U$?q6lH+WG%QR)M4gTk=*P|7flYVt;JRq@U*t{J6;ah~@uvn}2gQv+m&I|F?o+mDc~KG3@`>a)kD>*q{FO=>K<Hr~k*dI^J4hJSkdj^E11s4~&lt*~(v7&#>Wo$NvA<rSD(YYYE;L4O_$_oyst2%dgAw8ayjFmudfNKJza;>Hodi->%)^|22mx;tIpHAO_>u{|`?7zf#E|wm{r9kx}p@kOZRdOIL|6_kgg!oU{|Ta}bU`Wrjk;AqXe}RDdi35d<2=e^pfY=R!CFinB?i0s!nzo2&','theta':'c-s5_9|RZ}{v*>25E@27m=FMG!Nj22AW{&u|Iy5Z83xn+|MKL!m3vNm$IM%}ednzCak-l|oj-I@GsbTDf{7E@5`|7RfB(d=^YI%a_tI8x>$rHO-8!uNlCG{9Rq@xEnFE8|-QVB){J=xxf{U8ab2;fpR_89R2s?4%+}ST*R<3l}c<$V@+l!XUeaxwOYi61)!t&ZkgqxZ7+q;je-iOaQsJgYWuOjZa-p8j66V@dxvWi?`u(p<=YWeQED}I|}Huz7RHL>xE{bkinE$b!Qj5?cNS8QIt!oufq*Y|fF%7@D%W=;Lxa3!#7=gISVQ?EF<gnrtcuui*UM}oeb?~hymPnDY=useUSLEwPNq1vbUNuDf`Ha4--CZ4-3RdG6cO8U2~^94#V1?5)mJ5*WO(v5pg%_~;C9HFv-yZrh5m!B^LT($V7u`N;4mGzoqhhK5;)1Aj`4+P!bGIgcGF^{#2u7|Wdm^Z<==AA}PUet_jRyQv2wH(#jJZ;hsnUW{oy_!d~au-C;0sw-!@IC',}
def za(fl):
 ib=zlib.decompress(base64.b85decode(lz[fl]));return list(struct.unpack(">%di"%(ln(ib)//4),ib))
def bk(fl):
 return zlib.decompress(base64.b85decode(lz[fl]))
def jl(fl):
 ib=bk(fl);return[int.from_bytes(ib[i:i+3],"big",signed=True)for i in rg(0,ln(ib),3)]
def gb(fl,w):
 ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in rg(w)),"big",signed=True)for j in rg(n)]
ac={'c_num':4397921,'c_den':12500000,'gamma_num':17951991,'gamma_den':20000000,'g_floor':3.8776782,'h_ceil':3.4806018,'beta':.011549277,'chi':.071928614,'C':.111240088,'D':.560297951,'z':.011625615,'tau':[1.003997242,.983090948,1.015797472,.967802068],'eps4':[5e-09,5e-09,5e-09,5e-09],'scales':[.9991162,.9955422,.9935306,.9923273,.9914891,.9908249,.9904094,.9897443,.9895561,.9892363],'nu':.99754093428,'rpar':.3516021,'e_grade':17,'lmax':18,'prune_offset':38,'block_tol':3e-09,'floors':{'pole_min':2.8e-06,'pole_long':.032,'Qf':1.8e-07,'minclass':1.2e-08,'R_mult':1.2e-08,'pair_det':1.5e-10,'maxDelta':7e-07,'abar_nu':2e-09,'min_pivot':.0023,'special_f':3.5e-07,'rowsum':9e-05}};hf,chi=ac["beta"],ac["chi"];C,D,z=ac["C"],ac["D"],ac["z"];nv,mb,scales=ac["tau"],ac["eps4"],ac["scales"];wq,rpar=ac["nu"],ac["rpar"];nw=[v/1e9 for v in gb("psi",4)];fm=[v/1e9 for v in gb("theta",4)];zb=[v/1e9 for v in gb("fs",4)];hg=[v/1e9 for v in jl("sk")];qu=jl("ray");mc=[1000*v for v in struct.unpack(">117h",bk("ray2"))];yg=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];yh=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];md=[v/1e8 for v in gb("pulse",3)];hk=[v/1e9 for v in za("dirF")];jg=[];ts=0
for pj in gb("codes",2):
 ts+=pj;jg.append(ts)
me=list(struct.iter_unpack(">hhh",bk("arc0")));jm=int.from_bytes(bk("flip"),"little");zc=[v/1e7 for v in jl("cc")];assert ln(fm)==ln(qu)==ln(mc)==117;assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223;assert ln(md)==513 and ln(jg)==283 and ln(me)==105;assert ln(hk)==17;del lz;cj=(0,1,2,3,3,3,2,2,0);W=[1<<cj[i]for i in rg(9)];eb=[(d,i,p)for d in rg(3)for i in rg(1,9)for p in rg(W[i])];e=117;O=[s[0]for s in eb];Q=[s[1]for s in eb];kv=[s[2]for s in eb];kw={s:i for i,s in en(eb)};qv=[(n,p)for n in rg(1,8)for p in rg(W[n])];cb={}
for pj in jg:
 se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
 for zd in rg(se-1,-1,-1):
  ck.append((ck[-1]+1+((_p>>zd)&1))%3)
 gd=0
 for wr in ck:gd=gd*3+wr
 cb.setdefault(se+1,set()).add(gd)
ec=(0,50,79);qw=[i.bit_count()for i in rg(32768)];jh=[None]*9
for ge in rg(9):
 jn=[]
 for ze in rg(3):
  ed=[]
  for tt in rg(1<<ge):
   hl=ze;nx=0
   for ny in rg(ge):
    gf=hl+1+((tt>>(ge-1-ny))&1)
    if gf>=3:gf-=3
    qx=ec[gf]-ec[hl];nx+=qx if ny%2==0 else-qx;hl=gf
   ed.append(nx)
  jn.append(ed)
 jh[ge]=jn
def nz(n,d,r):
 def ak(k):
  return(d+k+qw[r>>(n-k)])%3
 if n%2==1:
  j=(n-1)//2;mf=(1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])
 else:
  j=n//2-1;mf=((1 if j%2==0 else-1)*(ec[ak(j+1)]-ec[ak(j)])+(1 if(j+1)%2==0 else-1)*(ec[ak(j+2)]-ec[ak(j+1)]))
 assert mf!=0;return 1 if mf>0 else-1
fn={}
for qy,tu in cb.items():
 se=qy-1
 if not 1<=se<=15:continue
 for gd in tu:
  ck=[];wr=gd
  for _ in rg(qy):
   ck.append(wr%3);wr//=3
  ck.reverse()
  for pk in(ck,ck[::-1]):
   bu=0;yi=True
   for ny in rg(se):
    qz=(pk[ny+1]-pk[ny])%3
    if qz==0:
     yi=False;break
    bu=(bu<<1)|(qz-1)
   if yi:
    fn.setdefault((se,pk[0]),set()).add(bu)
bw={};dh={}
for n in rg(1,16):
 cr=n//2;sf=n-cr
 for d in rg(3):
  hm=[]
  for yj in rg(1<<cr):
   tw=jh[cr][d][yj];tx=jh[sf][(d+cr+qw[yj])%3]
   if cr%2==0:
    hm.extend([tw+ty for ty in tx])
   else:
    hm.extend([tw-ty for ty in tx])
  tz=[1 if yk>0 else-1 if yk<0 else nz(n,d,bu)for bu,yk in en(hm)]
  for bu in fn.get((n,d),()):
   tz[bu]= -tz[bu]
  bw[n,d]=tz;dh[n,d]=[(d+n+qw[bu])%3 for bu in rg(1<<n)]
del cb,fn,jh,jg;ce={}
for n in rg(1,16):
 for d in rg(3):
  ce[n,d,n]=bw[n,d][:]
  for a in rg(n-1,-1,-1):
   ny=ce[n,d,a+1];ce[n,d,a]=[zf+ua for zf,ua in zp(ny[::2],ny[1::2])]
zg={}
def ic(n,d,k):
 au=zg.get((n,d,k))
 if au is not None:return au
 si=cj[mn(n,8)];a=mx(k,si);U=[[]for _ in rg(1<<k)]
 for ub,tv in en(ce[n,d,a]):
  U[ub>>(a-k)].append((ub>>(a-si)if si else 0,tv))
 zg[n,d,k]=U;return U
mg={};mh={};from operator import mul as _mul
for n in rg(1,16):
 for m in rg(1,16):
  si=cj[mn(n,8)];wm=cj[mn(m,8)]
  for d in rg(3):
   for k in rg(mn(n,m)+1):
    cs=flo(1<<k);wf=cs*2.**(n+m-mx(k,si)-mx(k,wm))
    if n>m:
     zh=mg[m,n,d,k];zi=mh[m,n,d,k];mg[n,m,d,k]=[[zh[q][p]for q in rg(8)]for p in rg(8)];mh[n,m,d,k]=[[zi[q][p]for q in rg(8)]for p in rg(8)];continue
    if si==0 and wm==0:
     uc=[[0.]*8 for _ in rg(8)];ud=[[0.]*8 for _ in rg(8)];uc[0][0]=cs*su(map(_mul,ce[n,d,k],ce[m,d,k]));ud[0][0]=wf*flo(1<<k);mg[n,m,d,k]=uc;mh[n,m,d,k]=ud;continue
    Un=ic(n,d,k);ws=ic(m,d,k);uc=[[0.]*8 for _ in rg(8)];ud=[[0.]*8 for _ in rg(8)]
    for fo in rg(1<<k):
     for ff,un in Un[fo]:
      Skp=uc[ff];Wkp=ud[ff]
      for q,mi in ws[fo]:
       Skp[q]+=un*mi;Wkp[q]+=1.
    mg[n,m,d,k]=[[cs*v for v in I]for I in uc];mh[n,m,d,k]=[[wf*v for v in I]for I in ud]
del ce,zg;mj={};mk={};bz={};cg={};ch={}
for n in rg(1,16):
 for m in rg(1,16):
  zj=mn(n,m);cl=2.**(n+m);jo=W[mn(n,8)];bd=W[mn(m,8)]
  for j in rg(zj+2):
   ml=[0.]*192;kx=[0.]*192
   for d in rg(3):
    if j==0:
     ue=mg[n,m,d,0];uf=mh[n,m,d,0]
     for ff in rg(jo):
      ad=(d*8+ff)*8;ml[ad:ad+bd]=[-v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
    elif j==1:
     ue=mg[n,m,d,zj];uf=mh[n,m,d,zj]
     for ff in rg(jo):
      ad=(d*8+ff)*8;ml[ad:ad+bd]=[v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
    else:
     hn=j-2;ue=mg[n,m,d,hn];Sb=mg[n,m,d,hn+1];uf=mh[n,m,d,hn];Wb=mh[n,m,d,hn+1]
     for ff in rg(jo):
      ad=(d*8+ff)*8;ml[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uf[ff][:bd],Wb[ff][:bd])]
   mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=su(ml)/3.;cg[n,m,j]=[(i,v)for i,v in en(ml)if v];ch[n,m,j]=[(i,v)for i,v in en(kx)if v]
del mg,mh;jp={}
for n in rg(1,16):
 for m in rg(1,16):
  oa=mn(n,m);jp[n,m,0]=.5;jp[n,m,1]=2.**(-1-oa)
  for j in rg(2,oa+2):jp[n,m,j]=2.**(-j)
et={}
for n in rg(1,16):
 for m in rg(1,16):
  et[n,m]=[(j,jp[n,m,j])for j in rg(mn(n,m)+2)]
ev={}
for k in rg(16):
 for n in rg(1,16):
  for m in rg(1,16):
   oa=mn(n,m);cm={};cm[1]=cm.get(1,0.)+2.**(-(oa+1))
   for hn in rg(k,oa):
    cm[hn+2]=cm.get(hn+2,0.)+2.**(-(hn+2))
   ct=0 if k==0 else k+1;cm[ct]=cm.get(ct,0.)-2.**(-(k+1));ev[k,n,m]=[(j,w)for j,w in cm.items()if w]
ra=((1/math.sqrt(2),-1/math.sqrt(2),0.),(1/math.sqrt(6),1/math.sqrt(6),-2/math.sqrt(6)))
def mm():
 J=[[qu[x]+qu[y]+mc[x]-mc[y]for y in rg(e)]for x in rg(e)];ms=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  Jx=J[x];ob=O[x];oc=Q[x]
  for y in rg(e):
   o=(O[y]-ob)%3
   if o:
    ms[0 if o==1 else 1][oc][Q[y]]+=Jx[y]**2
 lf=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    cl=ms[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);lf[x][y]=J[x][y]/math.sqrt(cl)
 fp={};ug=[(i,j,b)for i in rg(1,9)for j in rg(1,9)for b in rg(2)]
 for v,(i,j,b)in zp(yh,ug):
  if v:
   zk=fp.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):zk[d]+=v*ra[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]and(Q[x],Q[y])in fp:
    lf[x][y]+=fp[Q[x],Q[y]][O[x]]
 uh=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  zl=lf[x];ob=O[x];oc=Q[x]
  for y in rg(e):
   o=(O[y]-ob)%3
   if o:uh[0 if o==1 else 1][oc][Q[y]]+=zl[y]**2
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    pl=uh[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);lf[x][y]/=math.sqrt(pl)
 od=[(n,p)for n in rg(1,4)for p in rg(W[n])];cu={};ui={}
 for k_,(zm,p_)in en(od):
  for hj,(zn,q_)in en(od):
   r1,s1=mx(hj,k_),mn(hj,k_);key=(zm,zn,((p_>>mx(0,zm-zn))^(q_>>mx(0,zn-zm))).bit_length());cu[key]=cu.get(key,0)+su(v*v for v in me[r1*(r1+1)//2+s1]);ui[key]=ui.get(key,0)+3
 lg=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]:continue
   h1,k=sorted((x,y));zo,wy=x%39,y%39;ba,b_=sorted((zo,wy))
   if Q[x]<=3 and Q[y]<=3:
    tri=me[b_*(b_+1)//2+ba];zq=tri[O[x]];key=(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length());lg[x][y]=(1. if zq>=0 else-1.)*math.sqrt(ui[key]*zq*zq/cu[key])
   else:
    bit=(jm>>(k*(k+1)//2+h1))&1;lg[x][y]=1.-2.*bit
 fp={};uj=[(i,j,b)for i in rg(1,9)for j in rg(i,9)for b in rg(2)]
 for v,(i,j,b)in zp(yg,uj):
  if v:
   zk=fp.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):zk[d]+=v*ra[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    key=(mn(Q[x],Q[y]),mx(Q[x],Q[y]))
    if key in fp:lg[x][y]+=fp[key][O[x]]
 def id(x,y):
  if Q[x]<=3 and Q[y]<=3:
   return(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length())
  return(x%39,y%39,-1)
 def fh():
  mo={};jq={}
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     key=id(x,y);mo[key]=mo.get(key,0.)+lg[x][y]**2;jq[key]=jq.get(key,0)+1
  return{key:mo[key]/jq[key]for key in mo}
 sj=fh()
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    lg[x][y]/=math.sqrt(sj[id(x,y)])
 gg=0.;uh=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  zl=lf[x];ob=O[x];oc=Q[x]
  for y in rg(e):
   o=(O[y]-ob)%3
   if o:uh[0 if o==1 else 1][oc][Q[y]]+=zl[y]**2
 for oi in rg(2):
  for i in rg(1,9):
   for j in rg(1,9):
    v=uh[oi][i][j];gg=mx(gg,ab(v/(3.*W[i]*W[j])-1.))
 mp=mx(ab(v-1.)for v in fh().values());assert mp<1e-12 and gg<1e-12,(mp,gg);return lg,lf,mp,gg
uk,ul,wu,ERR34=mm();_s2=isqrt(ivfr(Fr(2)));_s6=isqrt(ivfr(Fr(6)));assert _s2[1]-_s2[0]<2e-15 and _s6[1]-_s6[0]<2e-15
def gh(A,B):
 n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for i,I in en(A)]
 for ak in rg(n):
  uo=mx(rg(ak,n),key=lambda rr:ab(M[rr][ak]));assert ab(M[uo][ak])>0;M[ak],M[uo]=M[uo],M[ak];uq=M[ak][ak]
  for rr in rg(ak+1,n):
   f=M[rr][ak]/uq
   if f:
    Mr=M[rr];ur=M[ak];M[rr]=Mr[:ak]+[ba-f*b_ for ba,b_ in zp(Mr[ak:],ur[ak:])]
 from operator import mul as _mul;X=[[0.]*m for _ in rg(n)];zr=[[0.]*n for _ in rg(m)]
 for ak in rg(n-1,-1,-1):
  ur=M[ak];uq=ur[ak];po=ur[ak+1:n]
  for j in rg(m):
   v=(ur[n+j]-su(map(_mul,po,zr[j][ak+1:n])))/uq;X[ak][j]=v;zr[j][ak]=v
 aj=0.
 for i in rg(n):
  Ai=A[i];Bi=B[i]
  for j in rg(m):
   r_=ab(su(map(_mul,Ai,zr[j]))-Bi[j])
   if r_>aj:aj=r_
 return X,aj
def pq():
 P=1.-hf;ky=2./3.;us=P-ky;u=[0.]*4;u[0]=P*C+chi*(1-C)/2;u[2]=P*D-chi*D/2;u[1]=us+ky*C-ky*D/2-u[0];u[3]=ky-ky*C+ky*D/2-u[2]
 def jr(k):
  v=[nv[t]**k*u[t]+(mb[t]if k==2 else 0.)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mq,Xc=jr(1),jr(2);ho=2*(mq[0]+mq[1])/P-1;al=(Xc[0]+Xc[1])/ho-P;ar=Xc[2]/ho;js=(Xc[0]-ho*z)/(P+al-z);zt=Xc[1]/(P+al-z);q=[2*mq[0]-P*(js+C),2*mq[1]-P*(zt+D),2*mq[2]-P*C,2*mq[3]-P*D];ut=(P+al)/(P+al-z);w=[math.ceil(2.**58/(2*wv-wv*wv*(P+al)/P**2+z*wv*wq/P**2))/2.**58 for wv in scales];uu=[(1-rpar)*rpar**i for i in rg(9)];be=1./(math.fsum(w[i]*uu[i]for i in rg(9))+w[9]*rpar**9);jt=be*(math.fsum(scales[i]*w[i]*uu[i]for i in rg(9))+scales[9]*w[9]*rpar**9);ps=81*rpar/((1+rpar)*(2+rpar)**2);cx=[be*(1-rpar)*rpar**i*w[mn(i,9)]for i in rg(15)];ww=cx[:7]+[1.-su(cx[:7])];ie=nw[:];ie[0]= -su(ie[i]*ww[i]for i in rg(1,8))/ww[0];ew=fm[:]
 for i in rg(1,9):
  uv=[x for x in rg(e)if Q[x]==i];pl=su(ew[x]for x in uv)/ln(uv)
  for x in uv:ew[x]-=pl
 oe=[ie[Q[x]-1]+ew[x]for x in rg(e)];sk=mx(mx(ab(v)for v in ie),mx(ab(v)for v in oe));aw=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zu=iter(zb)
 for j in rg(1,9):
  for i in rg(1,j+1):
   for k in rg(i+1):
    v=next(zu);aw[i][j][k]=v;aw[j][i][k]=v
 pt=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zu=iter(hg)
 for i in rg(2,9):
  for j in rg(1,i):
   for k in rg(j+1):
    v=next(zu);pt[i][j][k]=v;pt[j][i][k]= -v
 for m in rg(8,16):
  for k in(0,1):
   v=hk[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
 gi=[[[aw[n][m][k]+pt[n][m][k]for k in rg(17)]for m in rg(16)]for n in rg(16)]
 for m in rg(8,16):
  for k in(0,1):
   v=hk[m-8+8*k];gi[1][m][k]-=v;gi[m][1][k]+=v
 def ju(kx):
  E=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   for m in rg(1,16):
    E[n][m][0]= -kx[n][m][0];E[n][m][1]=su(kx[n][m]);yl=0.
    for j in rg(2,17):
     yl+=kx[n][m][j-2];E[n][m][j]=yl-kx[n][m][j-1]
  return E
 di=ju(aw);uw=ju(gi);ym=mx(su(ab(aw[n][m][k])for k in rg(17))for n in rg(1,9)for m in rg(1,9));gj=mx(su(ab(aw[n][m][k])for k in rg(17))for n in rg(1,16)for m in rg(1,16));lh=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)];yn=0
 for d in rg(3):
  for ba,(n,p)in en(qv):
   for(m,H)in qv[:ba+1]:
    v=zc[yn];yn+=1;lh[d][n][m][p][H]=v;lh[d][m][n][H][p]=v
 ee=[[[[I[:]for I in lh[d][n][m]]for m in rg(9)]for n in rg(9)]for d in rg(3)];mr=[(n,p)for n in rg(1,5)for p in rg(1,W[n])];mt=[(d,mr[ba],mr[b_])for d in rg(3)for ba in rg(ln(mr))for b_ in rg(ba+1)];of=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
 for v,(d,(n,p),(m,H))in zp(md,mt):
  of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
 for d in rg(3):
  for n in rg(1,5):
   for m in rg(1,5):
    zw,tm=W[n],W[m];li=of[d][n][m]
    for H in rg(1,tm):
     li[0][H]= -su(li[p][H]for p in rg(1,zw))
    for p in rg(1,zw):
     li[p][0]= -su(li[p][H]for H in rg(1,tm))
    li[0][0]=su(li[p][H]for p in rg(1,zw)for H in rg(1,tm))
 fq=[[of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else 0. for y in rg(e)]for x in rg(e)];wj=[[0.]*8 for _ in rg(9)]
 for j in rg(1,9):
  for H in rg(W[j]):wj[j][H]=ww[j-1]/W[j]
 ux=[0.]*e
 for x in rg(e):
  d,i,p=eb[x];ux[x]=su(lh[d][i][j][p][H]*wj[j][H]for j in rg(1,9)for H in rg(W[j]))
 mu=[ww[Q[x]-1]/W[Q[x]]for x in rg(e)];tax=P*su(mu[x]*ew[x]**2 for x in rg(e));T0=[[lh[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]for y in rg(e)]for x in rg(e)];uy=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   yo=(ux[x]+ux[y])/2;yp=((2*P-chi+ux[x])*oe[y]+(2*P-chi+ux[y])*oe[x])/2;uy[x][y]=(C*yo-T0[x][y]+yp)if O[x]==O[y]else(D*yo+2*yp)
 def og(oh,sn,rb,mw):
  jv,u1=u[oh],u[oh+1];wz,v1=nv[oh],nv[oh+1];m0=jv+u1;kz=(jv*wz+u1*v1)/m0;xa=(wz-v1)/m0;r1=[[0.]*e for _ in rg(e)];r2=[[0.]*e for _ in rg(e)];uz=[[0.]*e for _ in rg(e)];va=[[0.]*e for _ in rg(e)];Up=[[0.]*e for _ in rg(e)];ws=[[0.]*e for _ in rg(e)]
  for x in rg(e):
   for y in rg(e):
    V=uy[x][y];pu=jv+V/2;mi=u1-V/2+(mw[x][y]if mw else 0.);pw=sn[x][y]*xa*math.sqrt(mx(rb[x][y]*jv*u1*pu*mi,0.));W0=kz*pu+pw;X0=kz**2*pu+2*kz*pw+xa**2*rb[x][y]*jv*u1*mi+mb[oh];zi=kz*mi-pw;Xm=kz**2*mi-2*kz*pw+xa**2*rb[x][y]*jv*u1*pu+mb[oh];r1[x][y]=4*(W0-jv*wz)-(2*kz*mw[x][y]if mw else 0.);r2[x][y]=(kz**2-xa**2*rb[x][y]*jv*u1)*(pu-mi)+4*kz*pw-jv*wz**2+u1*v1**2;uz[x][y]=pu*X0-W0**2;va[x][y]=mi*Xm-zi**2;Up[x][y]=pu;ws[x][y]=mi
  return r1,r2,uz,va,Up,ws,kz
 vb=[[1. if uk[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];vc=[[1. if ul[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];rd=u[0]+u[1];D12=[[uk[x][y]**2*rd/(rd+fq[x][y])for y in rg(e)]for x in rg(e)];D34=[[ul[x][y]**2 for y in rg(e)]for x in rg(e)];r1T,yq,xb,xc,UpT,UmT,c12_=og(0,vb,D12,fq);r1R,r2R,xd,xe,UpR,UmR,_=og(2,vc,D34,None);kt=[[q[2]+r1T[x][y]-P*oe[y]for y in rg(e)]for x in rg(e)];kr=[[(q[3]+r1R[x][y]-2*P*oe[y])/2 for y in rg(e)]for x in rg(e)];px=[[kt[x][y]if O[x]==O[y]else kr[x][y]for y in rg(e)]for x in rg(e)];py=[[us-chi+T0[x][y]+fq[x][y]if O[x]==O[y]else ky/2 for y in rg(e)]for x in rg(e)];oj=mx(ab(T0[x][y])for x in rg(e)for y in rg(e));_pd=INF
 for _oh,_sn,_rb,_mw,_uu,_vv in((0,vb,D12,fq,xb,xc),(2,vc,D34,None,xd,xe)):
  _jv,_u1=u[_oh],u[_oh+1];_wz,_v1=nv[_oh],nv[_oh+1];_m0=_jv+_u1;_kz=(_jv*_wz+_u1*_v1)/_m0;_xa=(_wz-_v1)/_m0
  for x in rg(e):
   for y in rg(e):
    if(_oh==0)!=(O[x]==O[y]):continue
    _V=ivx(uy[x][y]);_pu=iadd(ivx(_jv),idiv(_V,(2.,2.)));_mi=isub(ivx(_u1),idiv(_V,(2.,2.)))
    if _mw:_mi=iadd(_mi,ivx(_mw[x][y]))
    _arg=imul(imul(ivx(_rb[x][y]),ivx(_jv*_u1)),imul(_pu,_mi));_arg=(mx(_arg[0],0.),mx(_arg[1],0.))
    _pw=imul(ivx(_sn[x][y]*_xa),isqrt(_arg));_W0=iadd(imul(ivx(_kz),_pu),_pw)
    _X0=iadd(iadd(imul(ivx(_kz*_kz),_pu),imul((2*_kz,2*_kz),_pw)),iadd(imul(ivx(_xa*_xa*_rb[x][y]*_jv*_u1),_mi),ivx(mb[_oh])))
    _zi=isub(imul(ivx(_kz),_mi),_pw)
    _Xm=iadd(isub(imul(ivx(_kz*_kz),_mi),imul((2*_kz,2*_kz),_pw)),iadd(imul(ivx(_xa*_xa*_rb[x][y]*_jv*_u1),_pu),ivx(mb[_oh])))
    _pd=mn(_pd,isub(imul(_pu,_X0),imul(_W0,_W0))[0],isub(imul(_mi,_Xm),imul(_zi,_zi))[0])
 pz=mn([xb[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[xc[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[xd[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[xe[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);vd=mn([UpT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UmT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UpR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[UmR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);ef=mx(su(py[x][y]*mu[y]for y in rg(e))for x in rg(e));q1=mn(q[1]-2*P*(ut*ie[Q[x]-1]+ew[y])-2*ab(px[x][y])for x in rg(e)for y in rg(e)if O[x]!=O[y]);re=[(chi-ee[d][n][m][p][H])/2 for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m])];ig=mn(re);dy=mx(re);qa=mn(z+ar*bz[n,m,j]+di[n][m][j]for n in rg(1,16)for m in rg(1,16)for j in rg(mn(n,m)+2));zx=[[(P if x==y else 0.)+py[x][y]*mu[y]for y in rg(e)]for x in rg(e)];RHS=[py[x][:]+[px[y][x]for y in rg(e)]for x in rg(e)];zy=[];zz=[];ok=[];ol=[];aj=0.
 for d in rg(3):
  ve=list(rg(39*d,39*d+39));lj,rr=gh([[zx[x][y]for y in ve]for x in ve],[RHS[x][:]+[1.]for x in ve]);aj=mx(aj,rr);zy.append([I[:-1]for I in lj]);zz.append([I[-1]for I in lj]);ok.append([su(mu[ve[i]]*zy[-1][i][j]for i in rg(39))for j in rg(2*e)]);ol.append(su(mu[ve[i]]*zz[-1][i]for i in rg(39)))
 xf=[[(1. if i==j else 0.)+(ky/2)*ol[i]*(0. if i==j else 1.)for j in rg(3)]for i in rg(3)];om,rr=gh(xf,ok);aj=mx(aj,rr);xg=[su(om[d][j]for d in rg(3))for j in rg(2*e)];lj=[[0.]*(2*e)for _ in rg(e)]
 for d in rg(3):
  for i in rg(39):
   x=39*d+i;lj[x]=[zy[d][i][j]-(ky/2)*zz[d][i]*(xg[j]-om[d][j])for j in rg(2*e)]
 L0=[I[:e]for I in lj];Z0=[I[e:]for I in lj];yr=[[fq[x][y]*mu[y]for y in rg(e)]for x in rg(e)];Top,rr=gh([[(P if x==y else 0.)-yr[x][y]for y in rg(e)]for x in rg(e)],yr);aj=mx(aj,rr);Tmat=[[Top[x][y]/mu[y]for y in rg(e)]for x in rg(e)]
 def bq(mat):
  T=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=mat[x][y]
  return T
 JT=bq(fq);TT=bq(Tmat);RT=bq(yq);KT=bq(kt);VB=bq([[(P*(L0[x][y]+L0[y][x])/2-ar)for y in rg(e)]for x in rg(e)]);ZB=bq([[P*Z0[y][x]-yq[x][y]for y in rg(e)]for x in rg(e)])
 def cy(B,so):
  cz=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   gn=mn(n,8)
   for m in rg(1,16):
    gm=mn(m,8);xh=[B[d][gn][gm][p][H]for d in rg(3)for p in rg(8)for H in rg(8)]
    for j in rg(mn(n,m)+2):
     cz[n][m][j]=su(xh[r]*c_ for r,c_ in so[n,m,j])/3.
  return cz
 def gk(B,f):
  return[[[[[f*B[d][i][j][p][H]for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def addT(B1,B2):
  return[[[[[B1[d][i][j][p][H]+B2[d][i][j][p][H]for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def jw(X,Y):
  return[[[X[n][m][j]+Y[n][m][j]for j in rg(17)]for m in rg(16)]for n in rg(16)]
 rf=jw(cy(RT,cg),cy(gk(JT,c12_**2),ch));xj=jw(cy(VB,cg),cy(gk(TT,-P),ch));xk=jw(cy(ZB,cg),cy(addT(gk(TT,2*c12_*P),gk(JT,-c12_**2)),ch));my=[[mx(ab(RT[d][i][j][p][H])for d in rg(3)for p in rg(8)for H in rg(8))for j in rg(9)]for i in rg(9)];sq=[[[0.]*10 for _ in rg(9)]for _ in rg(9)]
 for i in rg(1,9):
  for j in rg(1,9):
   for k in rg(10):
    if mx(i,j)>=8:
     sq[i][j][k]= -my[i][j]
    else:
     sq[i][j][k]=ho*uw[i][j][k]-rf[i][j][k]
 for k in rg(10):
  sq[1][8][k]-=hk[16];sq[8][1][k]-=hk[16]
 jo=mx(ab(sq[i][j][k])for i in rg(1,9)for j in rg(1,9)for k in rg(mn(i,j)+2));ji=jo/(P+al-z);Qf=math.inf
 for i in rg(1,9):
  for j in rg(1,9):
   lk=mx(i,j)>=8
   for k in rg(mn(i,j)+2):
    qb=math.inf
    for d in rg(3):
     for p in rg(8):
      for H in rg(8):
       if lk and H>=W[j]:continue
       vf=KT[d][i][j][p][H];th=ew[kw[d,j,mn(H,W[j]-1)]]
       if lk:
        if p>=W[i]:continue
        dj= -(ab(vf)+P*th)
       else:
        ml=mj[i,j,k][(d*8+p)*8+H];vg=mk[i,j,k][(d*8+p)*8+H]
        if vg==0:continue
        if ab(ml)==vg:
         dj=vf*(ml/vg)
        else:
         dj= -ab(vf)
        dj=dj-P*th+2*c12_*JT[d][i][j][p][H]
       qb=mn(qb,dj)
    vh=(P+al)*(q[0]-P*ut*ie[i-1]+qb)+P*sq[i][j][k]-P*ji*z;Qf=mn(Qf,vh)
 sr=[su(mu[y]*px[x][y]*Z0[y][x]for y in rg(e))for x in rg(e)];on=[1.05*tax+1e-19+su(sr[x]/(3*W[Q[x]])for x in rg(e)if Q[x]==i)for i in rg(1,9)];vi=on[:];bx=[(q[0]+q[1]-3*P*ut*ie[i])**2*(P+al-z)/(3*P**2)-ky*(q[0]-q[1]/2)**2*(P+al-z)/(P*hf+al-z)for i in rg(8)];qc=[];eg=math.inf;qd=[vi[mn(n,8)-1]for n in rg(1,16)];ih=[0.]*15
 for ct in rg(16):
  xl=list(rg(15,mx(ct,1)-1,-1));iy=ln(xl);qe=[[0.]*iy for _ in rg(iy)];Zk=[[0.]*iy for _ in rg(iy)]
  for iz,n in en(xl):
   for vj,m in en(xl):
    rv=su(w*xj[n][m][j]for j,w in ev[ct,n,m]);rz=su(w*xk[n][m][j]for j,w in ev[ct,n,m]);qe[iz][vj]=rv-aw[n][m][ct]/2**ct;Zk[iz][vj]=rz+ho*gi[n][m][ct]/2**ct
   qe[iz][iz]+=al/cx[n-1]
  qe=[[(qe[ba][b_]+qe[b_][ba])/2 for b_ in rg(iy)]for ba in rg(iy)];oo=[[0.]*iy for _ in rg(iy)]
  for ba in rg(iy):
   for b_ in rg(ba+1):
    fo=qe[ba][b_]-su(oo[ba][t]*oo[b_][t]for t in rg(b_))
    if ba==b_:
     assert fo>0,(ct,ba,fo);oo[ba][b_]=math.sqrt(fo);eg=mn(eg,fo)
    else:
     oo[ba][b_]=fo/oo[b_][b_]
  _ew=err_gamma(400,mx(su(ab(v)for v in I)for I in qe))+1e-13;_oo=[[None]*iy for _ in rg(iy)]
  for ba in rg(iy):
   for b_ in rg(ba+1):
    _fo=isub((qe[ba][b_]-_ew,qe[ba][b_]+_ew),(0.,0.))
    for t in rg(b_):_fo=isub(_fo,imul(_oo[ba][t],_oo[b_][t]))
    if ba==b_:
     assert _fo[0]>0.0023,(ct,ba,_fo);_oo[ba][b_]=isqrt(_fo)
    else:_oo[ba][b_]=idiv(_fo,_oo[b_][b_])
  X,rr=gh(qe,[[Zk[b_][ba]for b_ in rg(iy)]for ba in rg(iy)]);aj=mx(aj,rr)
  for iz,n in en(xl):
   hd=su(Zk[iz][b_]*X[b_][iz]for b_ in rg(iy));qd[n-1]+=(2.**ct)*hd
  fr=list(rg(mx(ct,1),8));u7=P+al;V7=[[cx[m-1]*(su(w*rf[n][m][j]for j,w in ev[ct,n,m])-ho*gi[n][m][ct]/2**ct)/u7 for m in fr]for n in fr];A7=[[ar*su(w*bz[n,m,j]for j,w in ev[ct,n,m])+aw[n][m][ct]/2**ct+(u7/cx[n-1]if n==m else 0.)for m in fr]for n in fr]
  for iz,n in en(fr):
   vk=(2.**ct)*su(su(V7[iz][vj]*A7[vj][vl]for vj in rg(ln(fr)))*V7[iz][vl]for vl in rg(ln(fr)));qd[n-1]-=vk;ih[n-1]+=vk
 qc=[bx[mn(n,8)-1]-qd[n-1]for n in rg(1,16)];sv=1.-su(cx);yt=sv/7;vx=su(VB[d][8][8][0][0]for d in rg(3))/3;zo=su(ZB[d][8][8][0][0]for d in rg(3))/3;op=bx[7]-vi[7]-zo**2*yt/(al+vx*yt);oq=7;Psm=su(cx[:oq]);dk=chi*(1-Psm**2);ij=[[0.]*16 for _ in rg(16)];ik=[[0.]*16 for _ in rg(16)]
 for n in rg(1,16):
  for m in rg(1,16):
   ij[n][m]=su(p*di[n][m][j]for j,p in et[n,m]);ik[n][m]=su(p*bz[n,m,j]for j,p in et[n,m])
 os=0.
 for n in rg(1,16):
  for m in rg(1,16):
   S15=(z+ar*ik[n][m]+ij[n][m])/P**2;os+=cx[n-1]*scales[mn(n,10)-1]*cx[m-1]*scales[mn(m,10)-1]*(S15-z/P**2)
 eh=0.
 for n in rg(1,16):
  ja=0. if n<=oq else chi;gl=(z+ar*bz[n,n,1]+di[n][n][1])/P**2;eh+=cx[n-1]**2*2.**(-n-1)*(ja+scales[mn(n,10)-1]**2*gl)
 c_pi=be*(1-rpar)*w[9];eh+=(chi+scales[9]**2*z/P**2)*c_pi**2*rpar**30*2.** -17/(1-rpar**2/2);vm=dk+z/P**2*jt**2+os-eh;jx=math.inf
 for n in rg(41):
  for m in rg(41):
   ja=0. if mx(n,m)<=oq else chi;an=scales[mn(mx(n-1,0),9)];am=scales[mn(mx(m-1,0),9)]
   for j in rg(17):
    if j==1 and n==m:continue
    if j>=2 and j>=mn(n,m)+2:continue
    if n<=15 and m<=15 and n>=1 and m>=1:
     gl=(z+ar*bz.get((n,m,j),0.)+di[n][m][j])/P**2
    else:
     gl=z/P**2
    jx=mn(jx,ja+an*am*gl)
 rh=[0.]*3
 for i in rg(3):
  for n in rg(1,8):
   bj=0.
   for p in rg(1<<n):
    qf=(i+n+bin(p).count("1"))%3;H=0
    for k in rg(cj[n]):
     H=2*H+1-((p>>k)&1)
    bj+=chi-ee[qf][n][n][H][H]
   rh[i]+=cx[n-1]**2*bj/2**(2*n+1)
 dl=su(rh)/3;vn=1./(1-hf-dk-dl+vm);G=vn*be*ps;assert ig>0 and dy<.1;jb=Fr(int(round(chi*10**9))-mx(int(round(ee[d][n][m][p][H]*10**9))for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m])),2*10**9);hq=[int(round(T0[x][y]*10**7))for x in rg(e)for y in rg(e)];hr=mn(Fr(1,10)-Fr(mx(ab(v)for v in hq),10**7),Fr(int(round(chi*10**9)),10**9)-Fr(mx(hq),10**7),Fr(mn(hq),10**7)+Fr(1,10));sw={"pole_min":mn(qc),"pole_long":op,"Qf":Qf,"q1":q1,"minclass":qa,"R_mult":jx,"pair_det":_pd,"pair_U":vd,"maxDelta":mn(.1-oj,chi-mx(T0[x][y]for x in rg(e)for y in rg(e)),mn(T0[x][y]for x in rg(e)for y in rg(e))+.1),"abar_nu":jt-wq,"min_pivot":eg,"special_f":ig,"special_a0":(1/3-hf)-dy,"rowsum":P-1e-4-ef,"pulse_max":.07-mx(ab(fq[x][y])for x in rg(e)for y in rg(e)),"pulse_rowsum":P/21-mx(su(ab(fq[x][y])*mu[y]for y in rg(e))for x in rg(e)),"chi_a2":mn(us-.27,.1-chi),"chi_a":us-chi,"dstar1":mn(js-ji,zt/2)-(1+ut)*sk,"dstar2":ho-(ab(js-zt/2)+ji+3*(1+ut)*sk),"class_upper":mn(P+al,3*ar)-(z+ar+gj),"z_h7":z-ar/7,"rho_beta_e_z":P*hf+al-z,"C_D_3pm":1-(C+D+3*sk),"pm_CD":mn(C,D/2)-sk,"u_min":mn(u),"pulse_coef":mn(us-(chi-lh[d][n][m][p][H])/2+of[d][n][m][p][H]for d in rg(3)for n in rg(1,5)for m in rg(1,5)for p in rg(W[n])for H in rg(W[m])),"tau_min":mn(nv),"epar":al,"s0":ho,"hgeom":ar};return{"G":G,"t":vn,"kappa":be,"abar":jt,"sumR":vm,"xibar":dk,"Omega":dl,"s0":ho,"e":al,"h":ar,"pole":qc,"margins":sw,"resid":aj,"SPLw":ee,"Jt":of,"extra":di,"fstar":gj,"pi":cx,"i7_credit":ih,"dstar":ji,"psi":ie,"exact_special":jb,"exact_maxdelta":hr}
bb=pq();del mj,mk,cg,ch,jp,et,ev;del uk,ul,nw,fm,zb,hg,qu,mc;del yg,yh,md,hk,me,jm,zc;ft=[]
for _k in rg(16):
 ed=[]
 for zf in rg(1<<_k):
  ua=0
  for zd in rg(_k):
   ua=(ua<<1)|(1-((zf>>zd)&1))
  ed.append(bt[ua])
 ft.append(ed)
def hs():
 return[[[[[],[],{},None],[[],[],{},None]]for _ in rg(3)]for _ in rg(3)]
def qg(I,k):
 mz=(1<<k)-1;na=ft[k];ll=k+1;la,avs=I[0],I[1]
 if(1<<ll)>2*ln(la):
  ae={};go=ae.get
 else:
  ae=[None]*(1<<ll);go=ae.__getitem__
 for x,cu in zp(la,avs):
  key=(((x>>k)&1)<<k)|na[x&mz];g=go(key)
  if g is None:
   g=ae[key]=([],[])
  g[0].append(bt[x>>ll]);g[1].append(cu)
 I[2][k]=ae;return ae
def jy(I,l,k,b_unit):
 sy=l-k;ll=sy-1;vo=(1<<sy)-1;flip=1<<ll;qh,bvs=I[0],ly if b_unit else I[1]
 if(1<<(k+1))>2*ln(qh):
  ae={};go=ae.get
 else:
  ae=[None]*(1<<(k+1));go=ae.__getitem__
 for y,dj in zp(qh,bvs):
  key=(((y>>ll)&1)<<k)|(y>>sy);g=go(key)
  if g is None:
   g=ae[key]=([],[])
  g[0].append(bt[(y&vo)^flip]);g[1].append(dj)
 xm=[(key,g[0],g[1])for key,g in(ae.items()if type(ae)is dict else en(ae))if g is not None];au=(xm,ae);I[2][k]=au;return au
def ei(I,b_unit):
 au=I[4]
 if au is not None:return au
 au=dict.fromkeys(I[0],1.)if b_unit else dict(zp(I[0],I[1]));I[4]=au;return au
gp={}
def ej(A,a):
 fu=[]
 for d in rg(3):
  for i in rg(3):
   for jz in rg(2):
    I=A[d][i][jz]
    if I[0]:
     ri=1 if jz else-1;xn=ri if a%2 else-ri;fu.append((d,i,jz,0 if xn==1 else 1,I))
 return fu
def nb(rj,B,a,l,bx,cz,a_prep=True,b_unit=False):
 rk=[0.,0.,0.];fu=gp.get((a,l,bx))
 if fu is None:
  merges=[(a+l-2*k-1,k,l-k)for k in rg(mn(a,l))if a+l-2*k-1<=bx];fu=(a+l<=bx,merges);gp[a,l,bx]=fu
 sz,merges=fu;ka=[[],[],[]]
 for rl in rj:
  ka[rl[0]].append(rl)
 if sz:
  for d in rg(3):
   if not ka[d]:continue
   kb={}
   for ze,i,jz,fi,ax in ka[d]:
    ay=B[d][fi]
    if not ay[0]:continue
    qi=kb.get(fi)
    if qi is None:
     qi=list(zp(ay[0],ly if b_unit else ay[1]));kb[fi]=qi
    br=cz[a+l][i][jz]
    for x,cu in zp(ax[0],ax[1]):
     ad=x<<l
     for y,dj in qi:
      br[ad+y]+=cu*dj
 for L,k,sy in merges:
  for d in rg(3):
   if not ka[d]:continue
   fj={}
   for ze,i,jz,fi,ax in ka[d]:
    ay=B[d][1-fi]
    if not ay[0]:continue
    br=cz[L][i][jz]
    if a_prep:
     gq=fj.get(fi)
     if gq is None:
      au=ay[2].get(k)
      if au is None:
       au=jy(ay,l,k,b_unit)
      gq=[(key,list(zp(xo,bvs)))for key,xo,bvs in au[0]];fj[fi]=gq
     da=ax[2].get(k)
     if da is None:
      da=qg(ax,k)
     aget=da.get if type(da)is dict else da.__getitem__
     for key,kc in gq:
      ap=aget(key)
      if ap is None:continue
      for row_,cu in zp(ap[0],ap[1]):
       ad=row_<<sy
       for ek,dj in kc:
        br[ad+ek]+=cu*dj
    else:
     au=ay[2].get(k)
     if au is None:
      au=jy(ay,l,k,b_unit)
     ht=au[1];mz=(1<<k)-1;na=ft[k];bget=ht.get if type(ht)is dict else ht.__getitem__
     for x,cu in zp(ax[0],ax[1]):
      key=(((x>>k)&1)<<k)|na[x&mz];qi=bget(key)
      if qi is None:continue
      ad=(x>>(k+1))<<sy
      for ek in qi[0]:
       br[ad+ek]+=cu
 for d,i,jz,fi,ax in rj:
  ay=B[d][1-fi]
  if not ay[0]:continue
  if a<l:
   L=l-a
   if L<=bx:
    rm=1 if(1-fi)else-1;xp=(1 if rm==1 else 0)if a%2==0 else(0 if rm==1 else 1);br=cz[L][i][xp];il=ax[3]
    if il is None:
     il=[0.]*(1<<a);nd=ft[a]
     for x,cu in zp(ax[0],ax[1]):
      il[nd[x]]+=cu
     ax[3]=il
    ta=(1<<L)-1;kc=zp(ay[0],ly)if b_unit else zp(ay[0],ay[1])
    for y,dj in kc:
     cu=il[y>>L]
     if cu:
      br[y&ta]+=cu*dj
  elif a>l:
   L=a-l
   if L<=bx:
    br=cz[L][i][jz];go=ei(ay,b_unit).get;xq=ft[l];xr=(1<<l)-1
    for x,cu in zp(ax[0],ax[1]):
     dj=go(xq[x&xr])
     if dj:
      br[x>>l]+=cu*dj
  else:
   go=ei(ay,b_unit).get;nd=ft[a];bj=0.
   for x,cu in zp(ax[0],ax[1]):
    dj=go(nd[x])
    if dj:bj+=cu*dj
   rk[i]+=bj
 return rk
def gr(ey):
 return{L:[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]for L in ey}
def lm(bx):
 cz={}
 for L in rg(1,bx+1):
  cz[L]=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]
 return cz
def db(x,cl):
 return Fr(int(round(x*cl)),cl)
def gs():
 ea={}
 for k,v in(("beta",hf),("chi",chi),("C",C),("D",D),("z",z),("nu",wq),("r",rpar)):
  ea[k]=db(v,10**12)
 ea["tau"]=[db(v,10**12)for v in nv];ea["eps4"]=[db(v,10**12)for v in mb];ea["scales"]=[db(v,10**12)for v in scales];b_,ot,xt,D_,z_=ea["beta"],ea["chi"],ea["C"],ea["D"],ea["z"];cp=1-b_;ba=cp-Fr(2,3);u=[cp*xt+ot*(1-xt)/2,None,(cp-ot/2)*D_,None];u[1]=ba+Fr(2,3)*xt-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xt+Fr(1,3)*D_-u[2]
 def jr(k):
  v=[ea["tau"][t]**k*u[t]+(ea["eps4"][t]if k==2 else 0)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mq,Xc=jr(1),jr(2);ho=2*(mq[0]+mq[1])/cp-1;al=(Xc[0]+Xc[1])/ho-cp;ar=Xc[2]/ho;w=[]
 for kd in ea["scales"]:
  cl=(2*kd-kd*kd*(cp+al)/cp**2+z_*kd*ea["nu"]/cp**2);assert cl>0;w.append(Fr(math.ceil(Fr(2**58,1)/cl),2**58))
 rr=ea["r"];be=1/(su((1-rr)*rr**i*w[i]for i in rg(9))+w[9]*rr**9);cx=[Fr(0)]+[be*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in rg(1,81)];jt=be*(su(ea["scales"][i]*w[i]*(1-rr)*rr**i for i in rg(9))+ea["scales"][9]*w[9]*rr**9);ps=81*rr/((1+rr)*(2+rr)**2);ee=bb["SPLw"];oq=7;mt=su(cx[1:oq+1]);dk=ot*(1-mt**2);xu=[];im={}
 for i in rg(3):
  bj=Fr(0)
  for n in rg(1,oq+1):
   vp=[]
   for r in rg(1<<n):
    qf=dh[n,i][r];H=0
    for k in rg(cj[n]):
     H=2*H+1-((r>>k)&1)
    vp.append(ot-db(ee[qf][n][n][H][H],10**9))
   dn=cx[n]**2*su(vp)/2**(2*n+1);im[i,n]=dn;bj+=dn
  xu.append(bj)
 dl=su(xu)/3;vl=[dl-xu[i]for i in rg(3)];di=bb["extra"];gj=bb["fstar"];vq=[flo(v)for v in cx]+[0.]*20;kd=[0.]+[flo(ea["scales"][mn(n,10)-1])for n in rg(1,100)];bf,yu,vr,rho_f=flo(ot),flo(z_),flo(ar),flo(cp);tc=mx(ab(v)for v in bz.values());ne=bf+(yu+vr*tc+gj)/rho_f**2;R=[0.]*81;qj=[0.]*81;gt=[];fv=0.
 for n in rg(1,61):
  for m in rg(1,61):
   ja=0. if(n<=oq and m<=oq)else bf;oa=mn(n,m);lp=[(.5,n+m,0),(2.**(-1-oa),ab(n-m),1)];lp+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in rg(oa)];ad=vq[n]*vq[m];oh=kd[n]*kd[m]/rho_f**2
   for prob,J,j in lp:
    mult=ja+oh*(yu+vr*(bz.get((n,m,j),0.)if n<=15 and m<=15 else 0.)+(di[n][m][j]if n<=15 and m<=15 else 0.));hn=ad*prob*mult
    if J<=80:
     R[J]+=hn;qj[J]+=ab(hn)
    if J>=1:
     gt.append(hn);fv+=ab(hn)
 ou=flo(be*w[9]*rr**60)*(1+1e-12);gu=ne*2*ou;R_lo=[R[j]-(qj[j]*2e-13+gu+1e-18)for j in rg(81)];R_hi=[R[j]+(qj[j]*2e-13+gu+1e-18)for j in rg(81)];ke=math.fsum(gt);lq=ke-(fv*2e-13+gu);lr=ke+(fv*2e-13+gu);ov=flo(1-b_-dk-dl)+lq;vs=flo(1-b_-dk-dl)+lr;assert ov>0;hu=math.nextafter(1/vs,-math.inf)*(1-1e-12);hv=math.nextafter(1/ov,math.inf)*(1+1e-12);xv=.5*(hu+hv);kf=[];kh=[]
 for i in rg(3):
  rn=flo(vl[i]);kf.append(math.nextafter((1+(hu if rn>=0 else hv)*rn)/3,-math.inf)*(1-1e-12));kh.append(math.nextafter((1+(hv if rn>=0 else hu)*rn)/3,math.inf)*(1+1e-12))
 xw=[.5*(kf[i]+kh[i])for i in rg(3)];W_lo=[math.nextafter((1-kf[i])*kf[i]+2*hu/9,-math.inf)*(1-1e-12)for i in rg(3)];W_hi=[math.nextafter((1-kh[i])*kh[i]+2*hv/9,math.inf)*(1+1e-12)for i in rg(3)];kg=flo(be*ps);do=math.nextafter(hu*kg,-math.inf)*(1-1e-12);G_hi=math.nextafter(hv*kg,math.inf)*(1+1e-12);return{"ex":ea,"rho":cp,"a":ba,"s0":ho,"epar":al,"hgeom":ar,"kappa":be,"pi":cx,"abar":jt,"xibar":dk,"Di":xu,"Omega":dl,"ci":vl,"disc_by_n":im,"R_mid":R,"R_lo":R_lo,"R_hi":R_hi,"sumR_lo":lq,"sumR_hi":lr,"t_lo":hu,"t_hi":hv,"t_mid":xv,"B_lo":kf,"B_hi":kh,"B_mid":xw,"W_lo":W_lo,"W_hi":W_hi,"G_lo":do,"G_hi":G_hi,"pi_lo":[math.nextafter(flo(v),-math.inf)*(1-1e-12)for v in cx],"pi_hi":[math.nextafter(flo(v),math.inf)*(1+1e-12)for v in cx],"pi_mid":[flo(v)for v in cx],"fstar":gj}
K=gs();del bz
def vt(n,r):
 ow=cj[n];return r>>(n-ow)if ow else 0
def td(n,r):
 H=0
 for k in rg(cj[n]):
  H=2*H+1-((r>>k)&1)
 return H
def fw():
 ee=bb["SPLw"];of=bb["Jt"];bf,a_f=chi,flo(K["a"]);Y={a:[[K["pi_mid"][a]/(3*2**a)]*(1<<a)for _ in rg(3)]for a in rg(1,16)};M={a:[[0.]*(1<<a)for _ in rg(3)]for a in rg(1,16)};el=[0.]*3;gv=[0.]*3;dq=(K["t_hi"]-K["t_lo"])/(2*K["t_mid"]);jj=math.inf;cn=math.inf;fx=[None]+[[[[[[]for _ in rg(2)]for _ in rg(W[n]if n<=8 else 1)]for _ in rg(3)]for _ in rg(3)]for n in rg(1,16)];fy=[None]+[[[[[]for _ in rg(2)]for _ in rg(W[m]if m<=8 else 1)]for _ in rg(3)]for m in rg(1,16)];lc=[None]+[[td(n,r)for r in rg(1<<n)]if n<=8 else None for n in rg(1,16)];nf=[None]+[[vt(m,r)for r in rg(1<<m)]if m<=8 else None for m in rg(1,16)]
 for n in rg(1,16):
  tb=lc[n];pn=W[n]if n<=8 else 1
  for i in rg(3):
   de=bw[n,i];tm=dh[n,i];fz=[fx[n][i][d][p][fo].append for d in rg(3)for p in rg(pn)for fo in rg(2)]
   if tb is not None:
    for r in rg(1<<n):
     fz[(tm[r]*pn+tb[r])*2+(de[r]>0)](bt[r])
   else:
    for r in rg(1<<n):
     fz[tm[r]*2+(de[r]>0)](bt[r])
 for m in rg(1,16):
  to=nf[m];sk=W[m]if m<=8 else 1
  for d in rg(3):
   de=bw[m,d];fz=[fy[m][d][q][fo].append for q in rg(sk)for fo in rg(2)]
   if to is not None:
    for r in rg(1<<m):
     fz[to[r]*2+(de[r]>0)](bt[r])
   else:
    for r in rg(1<<m):
     fz[de[r]>0](bt[r])
 lt={}
 def ox(m,dr,ca):
  key=(m,dr,ca);au=lt.get(key)
  if au is not None:return au
  qk=K["pi_mid"][m]/(3*2**m);B=[]
  for d in rg(3):
   bl=[]
   for sB in rg(2):
    df=1-sB if ca==2 else sB
    if dr is None:
     qh=[]
     for q in rg(W[m]if m<=8 else 1):
      qh.extend(fy[m][d][q][df])
    else:
     qh=fy[m][d][dr][df]
    bl.append([qh,None,{},qk*ln(qh),None])
   B.append(bl)
  lt[key]=B;return B
 for n in rg(1,15):
  for m in rg(1,16-n):
   hw=n<=7 and m<=7;bq=hw;ja=0. if hw else bf;ey=[L for L in rg(ab(n-m),n+m+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];ng=gr(ey)
   if bq:
    xx,qm=W[n],W[m];f=[[[(bf-ee[d][n][m][p][H]-ja)/2 for H in rg(qm)]for p in rg(xx)]for d in rg(3)];jj=mn(jj,mn(v for d in rg(3)for I in f[d]for v in I));nh=[[[3*K["t_mid"]*(a_f-ja-f[d][p][H])+(3*K["t_mid"]*of[d][n][m][p][H]if n<=4 and m<=4 else 0.)for H in rg(qm)]for p in rg(xx)]for d in rg(3)];cn=mn(cn,mn(v for d in rg(3)for I in nh[d]for v in I));assert jj>= -1e-15 and cn>=0
    for d in rg(3):
     for p in rg(xx):
      for H in rg(qm):
       for vu,dc in((nh[d][p][H],3*K["t_mid"]*1e-15),(3*K["t_mid"]*f[d][p][H]/2,3*K["t_mid"]*1e-15/2)):
        if vu>0:
         dq=mx(dq,dc/vu)
    qk=K["pi_mid"][n]/(3*2**n)*K["pi_mid"][m]/(3*2**m)
    for ca in rg(3):
     for dr in rg(qm):
      A=hs()
      for d in rg(3):
       for i in rg(3):
        for p in rg(xx):
         vu=nh[d][p][dr]if ca==0 else 3*K["t_mid"]*f[d][p][dr]/2
         if vu==0:continue
         vh=qk*vu
         for df in rg(2):
          la=fx[n][i][d][p][df]
          if not la:continue
          jz=1-df if ca==1 else df;I=A[d][i][jz];I[0].extend(la);I[1].extend([vh]*ln(la))
      io=nb(ej(A,n),ox(m,dr,ca),n,m,15,ng,a_prep=False,b_unit=True)
      for i in rg(3):
       if hw:
        gv[i]+=io[i]
       else:
        el[i]+=io[i]
   else:
    aw=3*K["t_mid"]*(a_f-bf);assert aw>=0;qk=K["pi_mid"][n]/(3*2**n)*aw*K["pi_mid"][m]/(3*2**m);A=hs()
    for d in rg(3):
     for i in rg(3):
      for p in rg(W[n]if n<=8 else 1):
       for s in rg(2):
        la=fx[n][i][d][p][s]
        if not la:continue
        I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
    io=nb(ej(A,n),ox(m,None,0),n,m,15,ng,a_prep=False,b_unit=True)
    for i in rg(3):el[i]+=io[i]
   for L in ey:
    for i in rg(3):
     r0,r1=ng[L][i][0],ng[L][i][1];Mi=M[L][i];M[L][i]=[vv+x+y for vv,x,y in zp(Mi,r0,r1)]
 for j in rg(1,16):
  if K["R_mid"][j]==0:continue
  assert K["R_lo"][j]>0;dq=mx(dq,(K["R_hi"][j]-K["R_lo"][j])/(2*K["R_mid"][j]));add=K["t_mid"]*K["R_mid"][j]/(3*2**j)
  for i in rg(3):
   M[j][i]=[vv+add for vv in M[j][i]]
 dq+=1e-9;assert dq<1e-4;return{"Y":Y,"M":M,"delta":dq,"empty_ret":el,"empty_disc":gv,"f_min":jj,"coef0_min":cn}
at=fw();del ly;ni=(0,3,5);oy=[None]*11;oy[0]=[[[0],[0]]for _ in rg(3)]
for ge in rg(1,11):
 jn=[]
 for hl in rg(3):
  ro=[]
  for _s in rg(2):
   _sgn=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<(ge-1)
   for vw in rg(2):
    gf=hl+1+vw
    if gf>=3:gf-=3
    te=_sgn*(ni[gf]-ni[hl]);_sub=oy[ge-1][gf][1-_s];xz=vw*xy
    for bu,pj in en(_sub):
     ed[xz+bu]=te+pj
   ro.append(ed)
  jn.append(ro)
 oy[ge]=jn
def ds(L,i,dz):
 em=L//2;az=L-em;dt=1 if dz>0 else 0;lo_s=dt^(em&1);return(oy[em][i][dt],[oy[az][c][lo_s]for c in rg(3)],[(i+em+qw[gw])%3 for gw in rg(1<<em)],az,(1<<az)-1)
def ld():
 d=at["delta"];ip=[];iq=[];S=[Fr(0)]*16
 for n in rg(1,16):
  bj=0
  for i in rg(3):
   de=bw[n,i]
   for dz in(-1,1):
    ki,gx,eo,az,lo_mask=ds(n,i,dz);bj+=su(ki[r>>az]+gx[eo[r>>az]][r&lo_mask]for r in rg(1<<n)if de[r]==dz)
  S[n]=Fr(bj,3*2**n);assert S[n]>=0
 for a in rg(1,16):
  for i in rg(3):
   tabs={dz:ds(a,i,dz)for dz in(-1,1)};de=bw[a,i];Mi=at["M"][a][i]
   for r in rg(1<<a):
    ki,gx,eo,az,lo_mask=tabs[de[r]];gw=r>>az;ph=ki[gw]+gx[eo[gw]][r&lo_mask];ow=Mi[r];ip.append(ow*ph*((1-d)if ph>0 else(1+d)));iq.append(ow*ab(ph))
 ya=math.fsum(iq);rp=math.fsum(ip)-ya*1e-12;rq=math.fsum(K["pi_lo"][n]*flo(S[n])for n in rg(1,16));bf,a_f=chi,flo(K["a"]);ql=mn(bb["SPLw"][d][n][m][p][H]for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m]));tf=mx(0.,(bf-ql)/2);gy=[]
 for n in rg(1,41):
  for m in rg(1,41):
   if n+m<=15:continue
   ja=0. if(n<=7 and m<=7)else bf;jc=tf if(n<=7 and m<=7)else 0.;aw=a_f-ja-jc
   if aw<=0:continue
   Sn=flo(S[n])if n<=15 else 0.;zh=flo(S[m])if m<=15 else 0.;gy.append(aw*K["pi_lo"][n]*K["pi_lo"][m]*(Sn+zh))
 vy=math.fsum(gy)*K["t_lo"];yb=rp+4*K["t_lo"]/3*rq+vy;return yb,rp,rq,vy
rs,yc,yd,OMIT_DRIFT=ld();del bb["SPLw"],bb["Jt"]
def oz(jd):
 def il(ye):
  cz=[]
  for a in rg(1,16):
   for i in rg(3):
    hx=[0.]*24;rt=[];I=ye[a][i];de=bw[a,i];tm=dh[a,i]
    for r,pw in en(I):
     ow=pw*jd
     if ow==0:continue
     ep=1 if de[r]>0 else 0;key=((tm[r]*2+ep)*4+((r>>(a-1))&1)*2+(r&1))
     if not hx[key]:rt.append(key)
     hx[key]+=ow
    for key in rt:
     ag=hx[key];ep=(key>>2)&1;kj=ep if a%2==1 else 1-ep;cz.append((i,key>>3,a,ep,(key>>1)&1,kj,key&1,ag))
  return cz
 return il(at["M"]),il(at["Y"])
def gz():
 bf,a_f=chi,flo(K["a"]);ez={};fa={};yomit={}
 for N in rg(16,61):
  bj=0.
  for n in rg(1,N):
   m=N-n;ja=0. if(n<=7 and m<=7)else bf;bj+=(a_f-ja)*K["pi_hi"][n]*K["pi_hi"][m]
  ez[N]=K["t_hi"]/3*bj;fa[N]=K["t_hi"]*mx(K["R_hi"][N],0.)/3;yomit[N]=K["pi_hi"][N]/3
 nj={i:{}for i in rg(3)}
 for i in rg(3):
  for n in rg(1,8):
   if 2*n>15:
    nj[i][2*n]=K["t_lo"]*flo(K["disc_by_n"][i,n])/3
 return ez,nj,fa,yomit
def je():
 tg,trans_Y=oz(1+at["delta"]);tM=[[t for t in tg if t[0]==i]for i in rg(3)];tY=[[t for t in trans_Y if t[0]==i]for i in rg(3)];ez,nj,fa,yomit=gz();qo=[1-K["B_lo"][j]for j in rg(3)];qp=[at["empty_ret"][i]*(1+at["delta"])for i in rg(3)]
 def pend(u,n,ep,jc,kj,nk):
  if n==1 and u!=4 and u//2==ep:
   yw=(u%2+1)+(jc+1);return 0,(4 if yw==3 else ep*2+(yw%3-1))
  fg=n-1+(1 if u!=4 else 0)
  if u!=4 and u//2==ep:
   fg-=1+(1 if u%2!=jc else 0)
  return fg,kj*2+nk
 qr=[pend(u,n,ep,jc,kj,nk)for u in rg(5)for n in rg(16)for ep in rg(2)for jc in rg(2)for kj in rg(2)for nk in rg(2)];ti=[[[0.]*18 for _ in rg(5)]for _ in rg(3)];du=0.
 for H in rg(18):
  tj=[[0.]*15 for _ in rg(15)];ha=[0.]*15
  for i in rg(3):
   for u in rg(5):
    ga=i*5+u
    for(ii,j,n,ep,jc,kj,nk,ag)in tM[i]:
     fg,u2=qr[((u*16+n)*8+ep*4+jc*2+kj)*2+nk];dr=mx(H-fg,0);eq=0 if u2==4 else 1;ha[ga]+=ag*(mx(fg-H,0)+qo[j]*mx(eq-dr,0))
     if dr==H:tj[ga][j*5+u2]+=ag
     else:ha[ga]+=ag*ti[j][u2][dr]
    ag=qp[i]
    if ag:
     flush=0 if u==4 else 1;ha[ga]+=ag*qo[i]*mx(flush-H,0);tj[ga][i*5+u]+=ag
    for(ii,j,n,ep,jc,kj,nk,ag)in tY[i]:
     fg,u2=qr[((u*16+n)*8+ep*4+jc*2+kj)*2+nk];eq=0 if u2==4 else 1;ha[ga]+=(2*K["t_hi"]/3)*ag*mx(fg+eq-H,0)
    for N in rg(16,61):
     ag=ez[N]-nj[i].get(N,0.)+fa[N]
     if ag>0:
      fg=N+1;dr=mx(H-fg,0);ha[ga]+=ag*mx(fg-H,0)
      if dr==H:
       for j in rg(3):tj[ga][j*5+4]+=ag
      else:
       ha[ga]+=ag*mx(ti[j][4][dr]for j in rg(3))
     ha[ga]+=(2*K["t_hi"]/3)*yomit[N]*mx(N+1-H,0)
  ef=mx(su(I)for I in tj);du=mx(du,ef);assert ef<.5;qs,_=gh([[(1. if ba==b_ else 0.)-tj[ba][b_]for b_ in rg(15)]for ba in rg(15)],[[v]for v in ha]);qs=[I[0]for I in qs];aj=mx(ha[ba]+su(tj[ba][b_]*qs[b_]for b_ in rg(15))-qs[ba]for ba in rg(15))
  if aj>0:
   qs=[v+aj/(1-ef)for v in qs]
  for i in rg(3):
   for u in rg(5):
    ti[i][u][H]=qs[i*5+u]*(1+1e-9)+1e-15
 G1=[[[0.]*18 for _ in rg(5)]for _ in rg(3)]
 for H in rg(18):
  for i in rg(3):
   for u in rg(5):
    bj=0.
    for(ii,j,n,ep,jc,kj,nk,ag)in tY[i]:
     fg,u2=qr[((u*16+n)*8+ep*4+jc*2+kj)*2+nk];dr=mx(H-fg,0);eq=0 if u2==4 else 1;bj+=ag*(mx(fg-H,0)+qo[j]*mx(eq-dr,0)+ti[j][u2][dr])
    for N in rg(16,61):
     fg=N+1;dr=mx(H-fg,0);bj+=yomit[N]*(mx(fg-H,0)+mx(ti[j][4][dr]for j in rg(3)))
    G1[i][u][H]=bj*(1+1e-9)+1e-15
 pa=[(((1-K["B_lo"][i])*ti[i][4][17]+2*K["t_hi"]/3*G1[i][4][17])/K["W_lo"][i])*(1+1e-9)+1e-14 for i in rg(3)];return pa,du
ir,EXCESS_ROWSUM=je();iu=2.** -ac["prune_offset"]if ac["prune_offset"]else 4e-12;iv=ac["block_tol"];cq=ac["lmax"];bn=ac["e_grade"]
def pb(pc):
 A={};ag={}
 for a in rg(1,16):
  bl=hs();ag[a]=[0.]*3;ma=ag[a]
  for i in rg(3):
   I=pc[a][i];de=bw[a,i];tm=dh[a,i];fz=[(bl[d][i][fo][0].append,bl[d][i][fo][1].append)for d in rg(3)for fo in rg(2)]
   for r,v in en(I):
    if v:
     d=tm[r];xapp,vapp=fz[d*2+(de[r]>0)];xapp(bt[r]);vapp(v);ma[d]+=v
  A[a]=ej(bl,a)
 return A,ag
def lu(by):
 return[by[d][0][3]+by[d][1][3]for d in rg(3)]
def tk():
 vz=iu;ru=K["t_lo"];yx=at["delta"];kl={a:[[v*(1-yx)for v in at["M"][a][i]]for i in rg(3)]for a in rg(1,16)};pd={a:[[v*(1-yx)for v in at["Y"][a][i]]for i in rg(3)]for a in rg(1,16)};km=[1-K["B_hi"][j]for j in rg(3)];AM,massAM=pb(kl);fc={}
 for a in rg(1,16):
  fc[a]=[]
  for i in rg(3):
   cs=1.5*km[i];fc[a].append([cs*vv+ru*qk for vv,qk in zp(kl[a][i],pd[a][i])])
 AP,massAP=pb(fc);del at["M"],at["Y"];bo=0.;hb=0;hy=0;F=[None]*(bn+1);hc=[None]*(bn+1);nl=[None]*(bn+1)
 for g in rg(1,bn+1):
  bx=cq-1 if g==bn and g>=cq else g;pe=lm(bx);iw=[0.]*3
  if g<=15 and g<=bx:
   wa=2*ru/3
   for i in rg(3):
    de=bw[g,i];tm=dh[g,i];bl=pe[g][i];kn=kl[g][i];nm=pd[g][i]
    for r in rg(1<<g):
     s=1 if de[r]>0 else 0;bl[s][r]+=wa*nm[r]+kn[r]*km[tm[r]]
  for a in rg(1,mn(g,15)+1):
   b=g-a
   if b<1 or F[b]is None:continue
   if any(hc[b]):
    for i in rg(3):
     de=bw[a,i];tm=dh[a,i];bl=pe[a][i];kn=kl[a][i];fe=hc[b]
     for r in rg(1<<a):
      s=1 if de[r]>0 else 0;bl[s][r]+=kn[r]*fe[tm[r]]
   for l,by in F[b].items():
    ko=nl[b][l];fd=massAM[a][0]*ko[0]+massAM[a][1]*ko[1]+massAM[a][2]*ko[2];hb+=1
    if fd<iv:
     bo+=fd;hy+=1;continue
    io=nb(AM[a],by,a,l,bx,pe)
    for i in rg(3):iw[i]+=io[i]
  Fg={};yy={}
  for L in rg(1,bx+1):
   by=[[None,None]for _ in rg(3)];kp=False
   for i in rg(3):
    for s in rg(2):
     I=pe[L][i][s];aq=[bt[r]for r,v in en(I)if v>=vz];ao=[I[r]for r in aq];bs=su(ao);bo+=su(I)-bs
     if aq:
      kp=True
     by[i][s]=[aq,ao,{},bs,None]
   if kp:
    Fg[L]=by;yy[L]=lu(by)
  F[g]=Fg;hc[g]=iw;nl[g]=yy
 del AM,massAM,pe;dv=[0.]*3;dw={}
 for g in rg(1,bn+1):
  for i in rg(3):dv[i]+=hc[g][i]
  for L,by in F[g].items():
   if L>=cq:continue
   cm=dw.get(L)
   if cm is None:
    cm=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)];dw[L]=cm
   for d in rg(3):
    for s in rg(2):
     I=by[d][s];arow=cm[d][s]
     for r,v in zp(I[0],I[1]):
      arow[r]+=v
 del F,nl;dg={};co={}
 for L,cm in dw.items():
  by=[[None,None]for _ in rg(3)]
  for d in rg(3):
   for s in rg(2):
    I=cm[d][s];aq=[bt[r]for r,v in en(I)if v>=vz];ao=[I[r]for r in aq];bs=su(ao);bo+=su(I)-bs;by[d][s]=[aq,ao,{},bs,None]
  dg[L]=by;co[L]=lu(by)
 del dw;Z=lm(cq);pf=[0.]*3
 for a in rg(1,16):
  wa=2*ru/3
  for i in rg(3):
   de=bw[a,i];tm=dh[a,i];bl=Z[a][i];kn=kl[a][i];nm=pd[a][i];iz=km[i]
   for r in rg(1<<a):
    s=1 if de[r]>0 else 0;bl[s][r]+=1.5*iz*(kn[r]*km[tm[r]]+wa*nm[r])+ru*nm[r]*km[tm[r]]
   if any(dv):
    Prow=fc[a][i]
    for r in rg(1<<a):
     s=1 if de[r]>0 else 0;bl[s][r]+=Prow[r]*dv[tm[r]]
  for l,by in dg.items():
   ko=co[l];fd=(massAP[a][0]*ko[0]+massAP[a][1]*ko[1]+massAP[a][2]*ko[2])/3.;hb+=1
   if a+l>cq:
    bo+=fd;continue
   if fd<iv:
    bo+=fd;hy+=1;continue
   io=nb(AP[a],by,a,l,cq,Z)
   for i in rg(3):pf[i]+=io[i]
  del AP[a],kl[a],pd[a],fc[a];no=cq-a
  if no in dg:
   ko=co.pop(no);del dg[no]
   for a2 in rg(a+1,16):
    bo+=(massAP[a2][0]*ko[0]+massAP[a2][1]*ko[1]+massAP[a2][2]*ko[2])/3.;hb+=1
 del kl,pd,fc,AP,massAP,dg,co;cs=[2/(3*K["W_hi"][i])*(1-1e-9)for i in rg(3)];np=[pf[i]*cs[i]for i in rg(3)];er={};bc={};lv=[0.]*3
 for L in rg(1,cq+1):
  for i in rg(3):
   tol=5e-14/cs[i]
   for dt in rg(2):
    I=Z[L][i][dt];aq=[bt[r]for r,v in en(I)if v>=tol];ao=[I[r]for r in aq];er[L,i,dt]=(aq,ao);lw=su(I);qt=(lw-su(ao))*cs[i];bc[i,L]=bc.get((i,L),0.)+qt;lv[i]+=lw*cs[i]
  del Z[L]
 return(np,cs,bo,hb,hy,er,bc,lv)
(bg,FAC,tl,wb,tp,kq,pg,tq)=tk();del bw,dh,ft,bt
def le(i,Lcap=90):
 rw=10*Lcap+1;ek=5*Lcap;fk=[ipow2_8c(-303)[1]];pow8=[ipow2_8c(k)[1]for k in rg(-2100,1)];from operator import mul as _mul
 for dz in(1,-1):
  ga=[[0.]*rw for _ in rg(3)];ga[i][ek]=1.
  for L in rg(1,Lcap+1):
   wc=dz if(L-1)%2==0 else-dz;yz=[[0.]*rw for _ in rg(3)];wd=ek-5*(L-1);gw=ek+5*(L-1)+1
   for c in rg(3):
    I=ga[c];rx=I[wd:gw]
    if not any(rx):continue
    for inc in(1,2):
     nc=(c+inc)%3;dphi=wc*(ni[nc]-ni[c]);we=yz[nc];ry=wd+dphi;we[ry:ry+ln(rx)]=[x+y for x,y in zp(we[ry:ry+ln(rx)],rx)]
   ga=yz;ad= -17*mx(L-17,0)-303;wd=ek-5*L;gw=ek+5*L+1;tr=pow8[wd-ek+ad+2100:gw-ek+ad+2100]
   for c in rg(3):
    fk.append(su(map(_mul,ga[c][wd:gw],tr)))
 rate=1.+(5.-17)/8;yf=ipow2_8c(8*(1+(Lcap+1))+(5*(Lcap+1)-17*(Lcap+1-17)-303))[1];po=yf/(1-2.**rate);return(math.fsum(fk)+po)*(1+1e-12)+1e-18
def wg():
 bh=[0.]*3;jk=[0.]*3;es=[0.]*3;wh=[0]*3;bc=pg;ks={};dx=[0.]*3;he=[bg[i]+tq[i]for i in rg(3)];wi=[ipow2_8c(v-303)[0]for v in rg(-100,101)]
 for(i,L),qt in bc.items():es[i]+=qt
 for L in rg(1,cq+1):
  Lq=mx(L-17,0);ks[L]=5*L-17*Lq
  for i in rg(3):
   cs=FAC[i]
   for dt,dz in en((-1,1)):
    ki,gx,eo,az,lo_mask=ds(L,i,dz);hz=kq[L,i,dt];wh[i]+=ln(hz[0]);ix=[];sp=0.;eu=0.;lx= -1;wk=0;wl=None
    for r,uq in zp(hz[0],hz[1]):
     p=uq*cs;gw=r>>az
     if gw!=lx:
      lx=gw;wk=ki[gw];wl=gx[eo[gw]]
     v=wk+wl[r&lo_mask]-17*Lq;b_=wi[v+100]
     if p>b_:
      wo= -ilog2c(p)[0]+v/8;eu+=p-b_
     else:
      wo=303/8
     ix.append(p*wo);sp+=p
    bh[i]+=math.fsum(ix);jk[i]+=52.2*sp;dx[i]+=eu
 for(i,L),qt in bc.items():
  bh[i]+=qt*(-ilog2(ivfr(Fr(5,10**14)))[0]+ks[L]/8);jk[i]+=qt*(ab(ilog2(ivfr(Fr(5,10**14)))[0])+ab(ks[L])/8);dx[i]+=qt
 b0=ipow2_8c(-303)[0]
 for i in rg(3):
  jv=mx(bg[i],b0);wo= -ilog2c(jv)[0];bh[i]+=bg[i]*wo;jk[i]+=ab(bg[i]*wo);dx[i]+=mx(bg[i]-b0,0.)
 jf=[bh[i]+jk[i]*1e-12+1e-13 for i in rg(3)];nq=[1-he[i]+1e-12 for i in rg(3)];assert all(0<v<.1 for v in nq),nq;Zi=[];sa=[]
 for i in rg(3):
  sb=le(i);sa.append(sb);Zi.append(sb+dx[i]*(1+1e-12)+1e-15)
 ku=[1+jf[i]+303*nq[i]/8+17*ir[i]/8+ilog2c(Zi[i])[1]+1e-12 for i in rg(3)];assert all(v>0 for v in ku);h=.5*(su(K["W_hi"][i]*ku[i]for i in rg(3))-rs/8)+1e-12;_eh=err_gamma(mx(wh)+1000,su(jk)+su(ab(v)for v in ku)+10.)+1e-11;return{"h":h,"eps_h":_eh,"inside":ku,"sum_phat_c":bh,"d":nq,"Zi":Zi,"sum_b":sa,"total_mass":he,"dropped_mass":es,"kept":wh}
CH=wg()
def main():
 m=bb["margins"];wp=ac["floors"]
 # Computed gamma_n error bounds; interval endpoints asserted in pq/wg.
 eb={}
 for k in m:
  eb[k]=err_gamma(2000,1.0)+bb["resid"]*10+wu+ERR34
 eb["pair_det"]=0.;eb["min_pivot"]=0.
 for k in m:
  assert m[k]-eb[k]>wp.get(k,0.),(k,m[k],eb[k])
 assert bb["exact_special"]>Fr(7,20000000);assert bb["exact_maxdelta"]>Fr(7,10000000)
 assert bb["resid"]<1e-11,bb["resid"];assert K["abar"]-K["ex"]["nu"]>Fr(2,10**9)
 assert at["delta"]<3.6e-9,at["delta"]
 do,h=K["G_lo"],CH["h"];ah=Fr(ac["gamma_num"],ac["gamma_den"]);ia=Fr(ac["c_num"],ac["c_den"])
 sd=Fr(CH["eps_h"]).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd
 assert sd<Fr(1,10**7),sd
 assert Fr(do)>Fr(19388391,5000000),do;assert nt<Fr(17403009,5000000),h
 assert nt<ah*Fr(do),h;assert(3*ia)**2*ah<1
 result={
  "all_passed":True,
  "certified_c":str(ia),"certified_gamma":str(ah),
  "gain_floor_trillionths":int(Fr(do)*10**12),
  "rate_ceiling_trillionths":int(-(-nt*10**12//1)),
  "pole_margin_floor_trillionths":int(Fr(m["pole_min"]-eb["pole_min"])*10**12),
  "min_pivot_floor_trillionths":int(Fr(m["min_pivot"])*10**12),
  "long_margin_floor_trillionths":int(Fr(m["pole_long"]-eb["pole_long"])*10**12),
  "qf_floor_trillionths":int(Fr(m["Qf"]-eb["Qf"])*10**12),
  "pair_det_floor_trillionths":int(Fr(m["pair_det"])*10**12),
  "interval_eps_h_ceiling_trillionths":int(-(-sd*10**12//1)),
  "gamma_margin_floor_trillionths":int((ah*Fr(do)-nt)*10**12),
  "scope":"Finite rational inequalities only."}
 pr(json.dumps(result,sort_keys=True))
if __name__=="__main__":
 main()
