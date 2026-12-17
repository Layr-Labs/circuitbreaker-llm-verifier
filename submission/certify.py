import base64,gc,json,math,struct,zlib;from decimal import Decimal as Dc,getcontext;getcontext().prec=50;gc.disable();from fractions import Fraction as Fr;rg=range;en=enumerate;flo=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip;msq=math.sqrt;mfs=math.fsum
NA=math.nextafter;INF=math.inf
def ivfr(fr):
 lo=flo(fr)
 while Fr(lo)>fr:lo=NA(lo,-INF)
 hi=flo(fr)
 while Fr(hi)<fr:hi=NA(hi,INF)
 return(lo,hi)
def iadd(a,b):return(NA(a[0]+b[0],-INF),NA(a[1]+b[1],INF))
def isub(a,b):return(NA(a[0]-b[1],-INF),NA(a[1]-b[0],INF))
def imul(a,b):
 v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return(NA(mn(v),-INF),NA(mx(v),INF))
def idiv(a,b):
 assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return(NA(mn(v),-INF),NA(mx(v),INF))
def isqrt(a):
 assert a[0]>=0;lo=msq(a[0]);hi=msq(a[1])
 while Fr(lo)*Fr(lo)>Fr(a[0]):lo=NA(lo,-INF)
 while Fr(hi)*Fr(hi)<Fr(a[1]):hi=NA(hi,INF)
 return(NA(lo,-INF),NA(hi,INF))
def ilog2(a):
 assert a[0]>0;ln2=Dc(2).ln();w=Dc(10)**-40
 lo=(Dc(a[0]).ln()-w)/ln2;hi=(Dc(a[1]).ln()+w)/ln2
 return(NA(flo(lo),-INF),NA(flo(hi),INF))
def ipow2_8(k):
 q,r=divmod(k,8);a=(flo(1<<r),flo(1<<r))
 for _ in rg(3):a=isqrt(a)
 f=2.0**q;return(NA(a[0]*f,-INF),NA(a[1]*f,INF))
def egm(n,absum):
 u=2.0**-53;g=n*u/(1-n*u);return NA(g*absum,INF)
Z=(0.,0.);O1=(1.,1.)
def isc(a,c):return(NA(c*a[0],-INF),NA(c*a[1],INF))if c>=0 else(NA(c*a[1],-INF),NA(c*a[0],INF))
def iab(a):return mx(ab(a[0]),ab(a[1]))
def ialo(a):return 0. if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def isq(a):return(0.,NA(mx(a[0]*a[0],a[1]*a[1]),INF))if a[0]<=0<=a[1]else imul(a,a)
def iw(c,r):return(NA(c-r,-INF),NA(c+r,INF))
def ig(v,s):
 n=int(round(v*s));assert ab(v-n/s)<.4/s,(v,s);return(NA(n/s,-INF),NA(n/s,INF))
def ism(ts):
 a=Z
 for t in ts:a=iadd(a,t)
 return a
def dsc(f,a):return mx(f-a[0],a[1]-f)
IVPOW={}
for _k in rg(-320,321,37):
 _a=ipow2_8(_k);_v=(Dc(2)**(Dc(_k)/8))
 assert Dc(_a[0])<=_v<=Dc(_a[1]),(_k,_a)
_LN2D=Dc(2).ln()
_LOGT=[flo((Dc(512+k)/Dc(1024)).ln()/_LN2D)for k in rg(512)]
def ilc(x):
 m,e=math.frexp(x);k=mn(int(m*1024)-512,511);m0=(512+k)/1024
 u=(m-m0)/m0;au=ab(u);tail=au**4/(4*(1-au))/0.69+1e-15
 v=u-u*u/2+u*u*u/3;v/=0.6931471805599453
 c=e+_LOGT[k]+v;w=tail+abs(c)*2.0**-50+1e-15
 return(c-w,c+w)
def ip8(k):
 v=IVPOW.get(k)
 if v is None:v=ipow2_8(k);IVPOW[k]=v
 return v
bt=list(rg(1<<18));ly=[1.]*(1<<15);lz={'arc0':'c-jGW0*U>0a|i3>F)9sx06cv9XXm+n05ggy?I`MBj(I~Ya7+>RJzy&kx*M}E0|Tgi058^L)-~%en)=Xr!Unc1pARDjMJWg=L<z7(jcq{)Rz+@o0RB(<27LhTuP4F{Sy)yY*DkSr07=AP&=AH+uW&~cpEDOU4SfJ`Q4bJ4>wN$>7CokJNH4`G@lPo(i8|PG4?%ZMlRel?P#0W21V<_UIFN8#OIw(H^*4n#y=+@Ap(;dJzA$SkV0{2YdMn&JGfVXv&OAa*xb`T605DiE`-1>hqE(w79V|{fcmrQLNGi{3@+416el*f0#xwbS05nYwE?I{)4*joth(s1@hkXD-t7*VvC0GAu5FQZwwmUWgcKLHFKx?BfAV$hI$0aK;?|j8IVGVs*DmEki;CT;ArDy|r<4h1{$~<8&Qa=r1BUiU)T`E)g6hBQgP(Jw*qdMh9Izuot*G73n9yxeLrzYY@S6&f9KE6S6|9fV?nR82fws%WYP;l&c5KyRb$Yd62{jT>Z;q~u9do;~C0})I-1VM*Fr8WaY5ksOsTR3|n-%&w2s6p|*XLD(L8^5}9r+apHFH@^<#dqpaEpe7PsX>b`0AhD%OIKDYNcY!#!YEcfMsX!MRYL4c>@uoDPfW8X?@jr4ff_C`D}w;I0eMz$khzF?aBx$6L{y1rWqklrK4}(FTxte%&QZ5%CUrzp=4LpU&NH6gQhfmbd^`nk>N%rAeoY@CbVL_TW-vBPCv~qEoh#~;<+GxAL2WLy;dq8^j(UVx1!nDgGga+pl~UqrHgh^tD`}Z?jV$3mdcr)cgl4;$5~*1Jjs','c12':'c-jGw0B`>QQvbXEkpJfZoBodg1^+ApW&R5R{QhwP!Txps1^&hVsQsJ&1OQb4ya5XV;Q@vL#Q_NaYW<=A1^(>;_x<+*9st7t^ZvX6zW`eQo&PWYCI0RKdi~J;#sR_tW&f@KTmVe{oBoLcWdaQXWdP#;^#3XTOa6TUqyMA+yZ@v9Q2!$SaQ+MZ!~SXgoBlbQLr-)','c34':'c-mwA^XDAvpa1EsfBq)1{`u9(`sbf8kZ;9k&fxI(GlK@}ALeJQf54Cj$o>Om|6wd+<@~pn$)3gc-yIf7CVvL^|Ns9p|6R=}%rJxD6=TvrD@MzI@Bi;%D*0{C#QsnHU-s|Mf5LyY|JVPsn?d#8-haLS8yNilUuJ#u-<|a`vnQ)5!&H`~|5AY_r?bW|?qE`2Ol9Ky-^u!#i4kHWi#X7Jbs#Gb$PQ(WVb)~g{I~Lt1+&O657r%E%))vZi2nd_z%LdS``?xSe1Eb0oA`_6zXX)#gwX$Vp?Dzxm6moa','cc':'c-n1P30zHS8$bIw??cv+N%kyXk+lqpQ1%Gf_mFK=C`&?iV@#Hkb%>P4hsGA7tQpxgm_#vlGa~6O=iGblx!-%vxqUL<_xt^S_jh`Gp66Yj?f<?ux|8WngefT3vVN<5%piNKUDDWVrfZd~RbLvtvMiG_EJ@Fa!og&5qH*{eOJ)u6X@tFJKJl*1cylWq(;dX4U|tF4Vi2Q1T!FzfoA&jfj6vH5uxmYSO`n+ELlmDK){jrXjKK68NDVOTp|ov|Vv_xo?`p~ewt=}Om~!=hDaLh5S&Y>wTCr`SKM$qTGZfdFa(bf0b+@#_2vQUV(d?1MHp31@bZHuW_>nRrLB99U;@U=vR&)XT#V7X6w$^9OZCyvOmCrNpNU>Lv^{+<K#eC^sE+9?AkPeViYQA+uE#l`)<DNXOa~tKOyLH#^GQUj9XevG~bch|ZOUIq8%V$}gZ-BTK#7q#oYQP_v_N~6ktvC>)L0qp-4d!3LJc=%9`oF?Tbg&Xt8^rPW(0DnFmuGQZZg4)g=<PN-{y4d`ObWk1iO$s79guPoerW+_BbY;(VON=+ajJb4ULX#Hxve4MIamCGjNL8;)u8LOqDp-rB?8h!O~uFzOk;u{e5GO@0&^1ho(s8>j+WH7?5XX{=WUG7UAk}s@%f|GE8jYNm@dz53T0#CEO*XX-k%|f1pCXeAZBB5HyT(D4PY<zX4&)1_yKf@ktp`Iw%=_H-tJJ0YR^VLwq!b69wn2+VEc<wU6FV5<Zf=VUU8;>&7yqY(`^p3yR(@4wfSnk{K(I`uHb)3=;bP8{vxE@guZprf+o7IP#htA2tv<0K^cj`d^?-+T(5tFl!U>ZnZ}(pL0K0K9&qNGK8`vDqxNH<EI<Q^61#$_2S_X!#;cHAG3W_<Xx|i&h%XSYfp{F|hoYEmx*ZTZs4!emzny82S_zRgRQm-U_#1->^<*Y{qhcRa99wP#Cq)F5HAQ>PFs~FA#OiwiF$-qyhtXBRy$9K+rIZsytxC4;o&cMYA=L|{YFL+iT%Wvj8>DqA%zuD64Ekq6pAgQ(^1kmtN>w4|3h~+6@>(J9$D~u1bbm25<N#B%1X7$~TZn2(ET+!+QMpUMGBt>Vz;wRp8Q$CXi>V(eSTF=)STt@l>ULEw7*4y4;dVu^_8)Dv#}d}pa-R=!w`J<dnE#-X-Kq7{WI5c%jV056CJrKydSmcTcleQeq1Get+l+oVgw8w#sUrp&uwFh~pNg|{`|on@0=qPg*wsbuTSe}ctQ({k)TP&Oa%nr+TAw`Lh&aeQ40fx-_lpL%T<}XmaSy*3oI4$jIAzOwOJ@3`OY?-wuJq+U+0oU|@`Grnq$ePHw-&v=2vx2i>sa_c1bX)e>E9|Ag~6gZ&}#*H&>7}+gqT_&ZNNZJ&!bnv(URScxGLMG;Y*BxX{!ojoC-bC^zk8iFr*YD7cdv8G3Ip(qzu)j_W@`tLieW7y%{<?A4Rmp?m)8}Yc8$<_uW8zK_79ZS55dj_MU=x3(Wp7`z=H%Fn<e}UqIS*Fx~;_1jK|u#3ztEG&E6R3dYm1Q{EG+j#vlHV3ZK1&O;Cy!B5XX!Ye1aS6N)X8!S8q3(tW2VrcdQm_5Mw8_)*<Z3JHmd?v!A4X7vrBsbOUTwj<`6~w_H2C5qwFo(PQnTZav<ozihzs?S$8TW~n(ipkmrqcM6{GtWyuMGRw5N~6N%j2j&?o%&ElSL+ytOYY^nE3>Zi&ZQ<gDlTs+;R{LV19jAI1@%408@s#quEw|@=A8>eELv(2*Bm>E>20bGfdA-kg8~?a6Z_%#=0PRst`|Cz<wCw58^=;QcDd@)!#@b2(QQ8pTdo<$<b+SbQy?mz&T9wf{Pv!)PYvi#;K0FU2!hMZ!i-t$s5GcUy>Jlc8@R28-Q*NL+|I7uLMupkvZhc&i;i>zQWp;l1uZ5Czq5)H`%LWP~)vo22i%k5ilOhpv4vt4}&Pd!dQs>26@#H<}8Pq?yv)&$sP?G)VcO-fel;1z`~|NJ@Qp-Ji^{CpqGB;=o;)TZ*un_vRj5cgOMj}VE12P{;DNs&6Q8}ROHR}=CvTY5Eeyo3odYBHOP;(NVzxnvIaNy0?f{aAAMnVI>bf7q<dgEs-D%xMexISV6FmdAHjynAU=YH*Vv+)?2~M&`Bt`HD%trB`QS52je?`BcET<&<UzTos{W6s)`4i(%Ogm2z5t)9@s-0<6=7%x5nDK~B=*J&c7A6j<s=!`o!q{jT;olq`&j0kW;%Q))%=yHv4E>T(DEr?36*%~lNOVc05mamo87g!z7no1i6CwE3nTSE#ei6OP9@qR5$_A=yBsB_Im8MVGF8_S`S%&`BDzi`$KaA8F6<MTpGS3QYl~S+T(75(%ZC@qhhj*NyRzR%xn3t?=3wPd8%}2o`KTnHu1p4ZAxcZ-Eq^gBz4dV>cNIJRwZ47cr4v(W9#=114hf+9$LRvZ-r91;aEAbUnGsHKEgP{3lI)X6U*>fgvZyJwxsxu#KC43aT1^EyQ?32ks3N&%0KI*#L+r`~!s6l(`*4d6d`tB!qB<;RkCn1E4tDmo?H__3eZx0ir!x>3-xda!5_CFIe-wzHR7lG(go`#fm}*OXgN&niw;+db-vAi+gS~7HQFUHLVbp$va4|v{^V&|mM3*iJ#9K$r9P}E3v(fF=DC;8_LcXBKW#}FUgBPepve5Ud(pomA9AtSKYWQ#CE{tV}JEd-~l-vINxL4A$5NTdtA*Yv+Q$<=hSLz?GI5oAow6nKAX>ZpCF{co>9c{5flqZ!vPC6TcCKbThdw4I@nOJ-0L_L?O<h62$552vBj-G%jUqKBTIdXi)9K0mDK^ncSm-KWRx{(E98?4KXj1s&L=`ti+k2vebEcaz13Xs<~$RpUHYj}lqsZk13P*tebMY{4cOb&&Tk*a#uST^>BE=Cx35owp0iLaT?n}uOFg-PyTtM_M?FA%<S;@`Cv;*&|Y)^xW~e9$mQhz6u{o<4+sYhu9his>eB<Ag!`pwA?bj?v?R&E2IMT$F%j%@?{aC(VUm<hTd%x)I(rmv?VRc)1b2%fB+x9t8h4Fsz<xB&?WyyjNcs+G<AgOZYCksC65KQ$Ip5rcXUo=<W-}wfDHj`DcQ-8qBvrJOScanAc79-Li>b{>f3LXLf~%LKyxKkJ~?WbOelpVnwU?-xyG<w2L}OegoNITE*7nr2{JPc;8Ak>vc^_D>aU|(pcH)QOv%K@`kRDtCtH9&*9c1MED3#Ib`UIHf%sgyP=~25VIPWH6j0!($$N<xC7>&!+S&}r|3(#M>oR;>0S+K_h1PB08(2hOM|j_ZKo%|h)*m@=;1Bgn+V_CLUB`2(rt9QHY_@VE4lE77V>7;-dz+LoZ@!k^xwix`h~i|AbAh^bG}u|u%67OVL8oQWz#OP@x^HHF_fMIrdw(-tPf!3j^(2m-n{`o=@cJ5M`e=O=I!Z1Q7G~fY)h)z*9~XVY|yV0+3S{^(+f3oMc=wwkDs>A3Z&k-Q4ivodR>|3HiWs*^v4j&s%G~^F~0NoNp|jo!1uh$53LSiEmgC*dxSH)P)`rkFo;Un$xgX$pVN=Kk4f4ZF!g3;4q^g^aNmY<O?<d#^SSiVYBR;qyFBh$hJI9vm6_ZD+4Inhh7kTIM7C4AyrBgw%7B@p_`h%RTO>LM^K-&}uR(ctsE8ym{`oZ{(oR^K2vPmer9w4|q*@xZF2ATHL>;Qw_qoUxY}#a7yvD)QuH>S9q?g;rH!^%vcn+ckL`B0XEjTkV+d(IHs1rH(Lo4-HHM;?3oP@<~_5RDZtHRySW|!Y3RwQvIO3eb}w|wxw;e}aW81bwLv1gDlEKvv=1!V;)^eq@Lw>g0ZwS`G}VCKLu8ro&S<ewpIw@S3s;G70?7eRP?{?$!xZyXmsfLS$=cy@uWmP36mr5m=>=?eP0Cwh{~CKt0Q&A5y|xXpFT>B>$Oc(vwr{GbeB%T^Fwv}+3s3AEbHe+q<E!|{&LhVy7ZHWl8G%^btkUcnZ0A{*cfsY2|z^8Y+?LhIudJG<7$O&pjOg5Ps3r?e4AA0GjW>5845V|p`Ud#+=9&clyPc}8YND2uCWPSFUt^dm@z9CJBMM!&9BPt1rbiB<EC&h9Yp@<bmOf;py~2(@&02P5oX5Wi6$=lJHF(2IG{pKG(4T(ODFs6-x~LcTo(Xp&<(17;wN_37v}A#~f<=wTc5APvI(A*@P8nul%=R#&2*>h=r&rFpO*7>to%sDTfb{bK}cY0o+DrISpg4@+hYCXa3=d%iLT4w6=-D!J}fa+~#jJX_OjJ(p;GZ8cQ}Oc$hY3M?Nlh%F*5PN~+6^W4=^n0B6-Udr5>hxjBgZ??M}wa-0Ix@XZ>J}4~`mErfu8&{M@jFQYNHN!03BkiwRD{o84-y=!CgG%;aN~gPuTP1s{ul<{8%EjTf^f23|0;2ewvL#*#T%dSAP@>E1-GY=SrM4sMY}<frR7gf{BMy#{V=>dn2eHt0Y&UhS3YZlzOF9%cKeEwkxk;XS9})B9x+5stFJB3a?xq|`22+vx?4!N*U{IrKYS-s$U>pMl4IK5>;QCLo^{jAqoG|7ha%zu=Ee^4OBJiX?U5{l4$D3TtqK`M_oM6oel^(Q_j1Mi(-dG+dgE1A1+vLtURyl=?cVX^bQR>dMj}0ZVZj;`=)*mj|r(U=BG;%o!JohV@vM{*7DEpm6@|im|{S!MNP;pyE+V|0)JPE&iIrs+ABZz3TkNNEklZ_MS3<e+ghNtp~zJb*B>)exf?3G-_wGY+*J^8N@gl9u}iA*$FZ?{gNpBK;{tPYjVce#&^h`ybv*^jx8#oWm|<X9u|#7|8+sSb5JkjRTDe}_>)6|A7{VRE%wMa@H62~xQhN9|SYFUgxZAWj5v5K;LuF)h8KB5Bx4kr58X%CEmDIt^u?UQ_+zcy3Z(oVcZxzv`sA5xihiclOkG+?4y!nT5`HkpU{Y=Kn+8zH;OLQ8#tR7C7g|d}CvIvS{k9PD5{hT*QRd+xR8F)6Ytj&*%7CKMBq~h5B~1pg#umbb-Ja2tNYTc|KwZpIw56<O?M$z%&o$Pll1T)gBssmOf3|0|&Bi>nkf#h(2bj*e0+mg=$9hd^UO)r-f_2aLZ3PK8o+#gugrnr8N`8az4PWhv-CMMQb6FrE|<mw}Zrvxk_wJ>T!}B;YnN?N@NN2m^XBQ42Hij>^EoFj~$_?X!=7cXL`;3dpd}?Y`$c!#;}+;Eo&hpI0+@SEPuSVZ&l>*UY1!yDO;#KtrfBF2V#8$dHW^#XuZQ!yEk^%xzx9A^zjDVUsmpWOqCN=Q%8=o1NRAwQ-tslg6tv`G_rs0PtIJc6~Gg`yqj5a=BsnA(-bJuktyBUfP_n2E(ZE-3))&<pJO(tmqgKke^J#i;iKL@T-94}8A%r&P%E~$&{3`{JXWB6Jz(MhM^U97qntJ6>`N=8F*RUOQ{+{IoO=lA@#^J5zubxYm8|Jsw*VC=I16>@%Y-|zrZIx$n(+Hw$1I^o(8)+tx4-bQCfDIx&SR%KzPLa75f^Qzie^dwYX8TqsSnWInbl6*;N58K0n{wjVfLr-XkR#LDj@LUMw>bRkJ|XJDANNa98iNN0f*4{xYyGjulZ_yz)&5;o!X1^O8t=sBpw6p%7U@M+P&WUtCxh(I<VkAh#?^M(=OnS{>28Jph6ET^}Wdn3Xh%>bzJDyeOYTqwlqm-SY4<#8BF0|>OkLbL#NyoMunrlhrxtvF#5gYWr^O2mW9KtJ0MMk*^A-(8@h4fX;;)Rnd@?cnX`y<nuSsagM?c-z7me6wp;*l7>G4M!~xkC3|{J9)F+E-XxA?g)KYt5!hP9QWf6`v)QAceHXnwV-7r2u-x{~skE<QQdK`pSc+0q1S63l!XNdle+gwE$T4SK2^&xaOm~+7F;QuPSGyAIz*LWS}rJ=oNL29h7!GzBzjIZXUrnARWCO1y?!m94Lc7b^)Kj?2^>Juolfnf%Syat_d%~Cf~VEAV@*I7hZV=zC|9y(U4n@W^)FED$LvyV1$&8KqhE|Q5Wxx?#-)gk<>skoby*`!c!wQwO@xafi`JCL=CdR&I;=tgst)C*0MAjatE<6<Wbn!CehfFS}lja2WLcse{wP#i?oW=nd~VbfTf$ePBJDfwiZ=Jbv=LRus|42GRJ*@Kuln1Qd>pe3xK3nc#R2+_amlt&sS!$le&(^}iwJ6|4f%%33K2`aw;zY!c$h2wap&l&ceo!q35N7s^5gTOpdCDjggR8ONT6%#~DSlm)ET2mm-aJ)`CTCKLt4NbIo@Pu8D9TAR6pn>IvR^h5w<-CHK<a1;)NlptV(~`(V_5K4ya%r^','codes':'c-p;>KTE?<0K^l|zVx-RiD|1zUrF*x;I&Cx6^GgqDMW+}{sB>x;G$hb5L~2_gWys`MJj@mAE2Ax#Bbwh>IV=U^tL;=`*D)==aPSjW$8clJ7kw9dPKH#l+g!Ftu7v^2V`gA27bE$hHG7&6X(_2&>vc$G`jK7eK_0K_V58s{)AJ2)$n+J1;?5710PE52&=pk_A+!0ly?SNXjJDhCD@$6YJzQ~tce3=DzZm6OKpO(iX9b}A%KQeO7td*q$1Byg5oHz0K+@LW)Z;)Fh~sXdLmA-9C7jX6dSF`&t4eun9~vTTtLCormGxI*V0qAhv!A@G9KT*UwP;+>`qwANI$}H!BoiGB6WoI!V0MQO~`5WTCns5t3fLI','dirF':'c-jF(0K5PH_T`fR4vSj=9Z)*}9QTX=>neT!^oJ||{m`iZ0Lr-l6($h>{tN&B4Ct@`6xZ+o8{E+U`Xm4V1YIxy5Rxze37{}fupG$','flip':'c-n<hyKTcT5Pc*Cg$9I(rGgaU2rOK<G6YZIlJNu?fp#)LvJru_8NwsDRAt06De-8~$t!sOdv^zZY#<xJLKs!=_ugYf4Ks?JRULQ(?c0resgAEeBjAlhJ;1RwxYzjlM!>}fTw+VSM^6U|H9kFVP@x3Ju7Z&i9U>fep#p^o15He^K+kDIl<O#;ukX_tgmT0~sMD)p?hYbmxHj)7@i?ioatz6C?#7*%)Kz(9{E2j@w24Q-NiWKZ-Bp<&T~?b}{cKW3kN+X>@bs2U$b~3ZA6T6xwl0nTX2`B+sll=(&cxKGHtSAEtIm?ZiP4`be?)e7ase!|KfQ&`2nK3s^9#0zCvy','fs':'c-s5>{~r)C{s#hv|Nj{oKqLc@gn<8G7K{fI!wSF#;FJ1~q~ia7WI2Su|NqEFOurg;^<a^_%GLHF^H=<Q0__&BuJXt%-o`G&zTcH+XVxorIn#G5x%@2G2XI8iZ7OtRdlf4XC*x;X#GYGwG@L!UYe$bABcr$c2cXaX7HRbPgy&A-jG3`6kRxE;(kfFX5hISr-~TcFWcd2_2heS7407DuYXAO-Dv7bMh-xVRfAv>FQ&sTV4-ru<Mec_W|8ok+YN=|d>*z=*_HJk2EN=TPd+u6S*OP*rQ&(;~(A<!FU(i0^ENKb5|LSL@n?hEJ=_v@G<&^34I(IGm-tz)Um*Wb;T$dyrqzx`+Pk9&4J?U0TtHUz!SB(;{-l*rEig!Nacb0KuRa(R+&y$lk227drZu$Y&@Vqwe)cI>8*ef>*sDw`cFY@>A`}qa8Cj476QNwJ`z5~-4)jmi_=&BUny!yHM`N@+U8ru);6>2rww6I>u+2ca)22ROklUEkV{@Nm4Fmsn;`-G}pf@c|J^li>h^fY;>_*t^$@4Nu3N#9<a`~ADRF3n-Sp{QO-QAGmF`lfn^6#^oApXR)I60(NBi{-|v9nUl+4}RMa>O4u6|5k`*9Qzvcet}O4F*_m;v9RQCtlhYAW5LC_x>-Ly9v5_(V|R0-_u5}MIca*Kj|>e94Gj%9ssI3Px%`d','psi':'c-muNfC4@_-GWI=85y<+s@QH(=wMLOYWgp*cLe}Xv<J!','pulse':'c-lpfYdBO10EW-qF*D3eZW*LUYMUjL)HdB{kknEuZ8t?pwJQ(ZsI*&BTHQ#cz0}HzkV-4jwj#Hd)M!_T!IWIaHD|^-Gv_kPvp@FN_r2eb_s2&WIdW}Q=;#dfh&iEc70zgFVI(4l)>cL;A-crY7N0(mgi17-T8eI&IaN3^f*=Mv##}5Ko@gA4SP%pZ03@lWIX*Tv2J?8Vfn|V6AOIfUVBk2A<2oRUF=ZG+0~!#Pr6*DNKhhr|jg}8WEX}eo$1x1+)i&F)p{Mt=&&1{vb_79DnAHK=akkGzB#@|k5lEtJv(h26l<j8YI#O+Arq$|TU5m|JLPKFF*=;{{jHFG42&I~4M@%*ho{sA&76t);Wf4n=(Q|q|3~~TxDEH}5I&qw`og!hBmMSFH1d8Cs7)k>MXmAiW*U~7CLlDQY5ZJH95Rzq#CYhaJpihIL<NpmTz=9w+VPy5dm{B+7K}veYQ9U}snZY{2AZ><1Sf``SuzEm<cg&UytJT&*BU8Fh&oGvjW0;WcWf;cHTuq2T4aSa-Lm+I-iS?9_B}o{bxSO5=ktQ5P!4QHP7zQTo#z7bsiAD!$hCw;Xo`5h!EFMx%co38W1VbzUYP38)0)P+%vYd{`fzX&nAeeY{VgU6Pyc1rL%jV$U{cLi3^SS%{>RbP8If3^Ak-xrHR=>OQ8n(KS4L`9+l-o*X?8sxBz@Vg<ZQ*OM*gI}2UTN!TdTLB<0G@u#eQUYwkB#q39(?fK-FCp^&r;8vq_dxU_dv3jjU^{?Yby)P=9N0THQAYH$im9<I^XyPsjGYbmv|NPpwPcA*Q>c~dDf%rMsG%wX3n~sKx969d8ko`7USX7U;f=hQ=#b}D)U3ajoR!r;Xw2<@ijWhs4epFk$~ilRm)Av2#@pkYV2ZzyWam(dyfsi+%dmX-aO4FA@`D}syNDe_w3`<zOQ0=p<nfS9FN`Kjo^M|z6%n68?iQY6;VqU-A$D3it5iF@Yhe5?a4Y&TC)99MSIV+PgKZlZL+*7<8Ex?(&VE7_Jw_C%SKZ>H|Je$eRpw=^ubX^@l;=VXT__hY|X6aq$-r4wdGS8a;wkSPc<5=z$aIyv_{qX1zSpNhXx(pGfGTV)^%4K9rB%voSBVtzmM+hY+t)Wx#W$!SbF>YE*EJU5tq{_s|-DeFZWpTv_y1qC~aNWoLg2)BNT57E@#BCiW|+gtDbw!z0TZ>@$$bK-23xl|AspUB41)FauoqT${siXxdE~=&*tKfy1H46%Z-TNss0_=^8626MaKD}+=mMQ7c2!cD-18LtdNiP{BlT<mp^cS^#&&9NY#rY#|=fPId1JSjozJZX?XSPrqRt7uXJ$@Lu<9T!}`p(HS-fn>t9|JWKKJoHFSBWXkq1xoyI$poaB$`%}ph1%4>+v_iu0=y6<{AXj8^T?q)H`f5sH7sY{*xcWkYg%DdEkp*tZ<^0gfp6^|qwattZUOAj0#HxDemGA+|J@Mu7yk=Ui6+MA9#&xx{4f-dzvv{AlFb&nKy#;BA2aEi1^eqEUO$Q~XjT6bWDyOQ0pp54RG+1}-(@~ab0`H6iLQ{i$WKHE4BJN?5C={^@kZi{?gBvpjrO<`4k`3&ez(OqHNBv~PZ^jg*Q3~tq>XonjihgN4^OO7|GOH*t*=N!LQOCNrAGbJa*k7QQXFQ!|o3vGKNw#`%B$&uQ6%IbICd(Ps5TP>DO+rGexKR){wJBqin3Wt=0hv|ztTvNjuufJQmcz5TE^g3_jr>>2=7Op-s{C4GlV7_-j%9aF~_^W6`RgUvFL@=739$D%VF`_tFf298knDc8fKl;hRKLeNVRhAuozD~~%@psx6?s_g&cgES=B|a-|rCYvp!M^uARmLhCvx;N6duB$oZ?Bo3UC|ud5V!1DT78_aV^E8`XW%B_<A?mPUG09M>pdIy_UokyLB;`c-IG%{m-Pb{fv%5F-aB|&?te>Q`Y)DP7yk','ray':'c-jG90iga2Mr;k!p$o?q4qBKFKWh#bW%9i=@`h6kmR}5(=?wnm4FL8HD-;b=W$-}(@E}VK@IVdp77m0U4u$y*;(6|RMDg3A{B0Wy+tduy^bFMm4E)mz0(J0G4ff;)35G-s`^5Zw2lv5@1bY4nCQkcvrvWe{1wJ+fGk^srVFbRq222tLnc4(unFMHY1oZv}sSgECJO#@C1)oy|sjmfy#07}f1oJKQsHF;+m<Nfi2F}L@$q@tm$^+!@19fTlG6enhy#+z51(13M+F}GzV*O|M|F(bv*K!4kd;Av4{`ijq)aL-oRSY>52{V2Tp27{YuL~Fz_rW6!8tn{XZVXcq3|Jose%lCoG4<K^_29P<_R|herw!IZ4am(2&;tqfXY^6T^i)CpA+8Gs(+q?m4QIj#!;<`nwf0I!^~?bOipB_aV*&L{_n1}wM2-aY2>;`J`HbiR3{2xkoAU','ray2':'c-nQ2+X{d%3`4_);KTm^OK0a0%v$M&6(p4O&<jDq5-Tfy+33r`Z>>XRd()>PHOjLg&L=y&f7;Y9q<0RRtUe=!93W#d|0#Z#)ps_O0jh3u(*','sk':'c-jF_0k8fkC7JrSA!KEw_0!2X{HFK|diNo1c`$<r(#K8M&kDeO^yc>$x=#=>=lOE<08z$&LgN5idQ|R^{_N=bT96)K4+K-~0}E#WJxK?-BKd$t3fl()HS7Q5oNxmy2C<_|N$3ii#QX;292*@FntKK6&i~*B{>H@xZ%7aM+5n|o|KN@XufqraKLiAw`lBKDd-VU+FG0w9Gjw?;0n|P{4gthZ2EtN1s16F)S^woE_y|!c^GOwHL<BAe0Dso{rU574iV1za{#LI3Mr8lCE%wFU5IIf)PTl~m<Nylq|F~QKwQC7A>nnfE3t>Jo<FOtiG5meiGFvz?`B4q_k@`QbEKD&hOfe}w@eM0+`ISX3>=7>P5hyiL9&u3%)3N=@?k?;RF6<F5>=7pX(H%I^3)8Xx75Nrq#T&uV8^O^V!O<FtQ5*nK1RRx#cAYZ','theta':'c-s5_9|RZ}{v*>25Sjrd3}!+AoCOnuYJ*7q2XRr&LNW}d`~T%BcPjUs@rjwYaQlu~^W*b3Z8~@Gf@ZA!vIP_RS&~FfHvRnkf5+2Th90G@-d6GP%6oKJ_$A!jvMS?lurLP%xqE)R_vya7=tXBW;TLi;kF3sLToHES!nw0wKCfEovhnQMr?-|YSNM=!{np$pSCsjUu^1N%-?z;RUdmswtG&1<ne$8i!3ja0w#z;jCr_|FEcC_a;(4}`M6(Tn3_@@BJn^yBoYMa=Pb2+;-OJZcd_wcIl()9W`}uO@{7jOYuD7rH;gR+?oA)b4YrU`MmEU7_C+qpU=q)W>^P_A+X76HVpU)zGNhYUDxtQa^Y^_%u-Z7O`SI@p#$Me5l;<ez4%WCH;Y<@e6=vaAPn*92*pVIqF;a41vte4JKK6`!3k%?b6J+XSa)^YM9-#1+Bj2l%oYHif6S1j4EB<Gaju}PfMOSYCgH(0cXA;_*LYG2F|D-O?Z-`&b`7L;tzKi4>6U1sn7Pyj7z>-q'}
def za(fl):
 ib=zlib.decompress(base64.b85decode(lz[fl]));return list(struct.unpack(">%di"%(ln(ib)//4),ib))
def bk(fl):
 return zlib.decompress(base64.b85decode(lz[fl]))
def jl(fl):
 ib=bk(fl);return[int.from_bytes(ib[i:i+3],"big",signed=True)for i in rg(0,ln(ib),3)]
def gb(fl,w):
 ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in rg(w)),"big",signed=True)for j in rg(n)]
ac={'cn':1759159,'cd':5000000,'gn':897609,'gd':1000000,'be':.011550127,'ch':.071929764,'C':.111224371,'D':.560285801,'z':.011625024,'ta':[1.003911306,.983058325,1.015876222,.967672318],'eps4':[5e-9]*4,'sc':[.9991151,.9955624,.9935474,.992333,.9914948,.9908192,.990415,.9894232,.9895654,.9895756],'nu':.99753850428,'rp':.3515941,'eg':17,'lm':17,'po':44,'btol':3e-9,'fl':{'pmin':2.8e-6,'plong':.032,'Qf':1.8e-7,'mcl':1.2e-8,'Rmu':1.2e-8,'pdet':1.5e-10,'mDel':7e-7,'abnu':2e-9,'mpiv':.0023,'spf':3.5e-7,'rows':9e-5}};hf,chi=ac["be"],ac["ch"];C,D,z=ac["C"],ac["D"],ac["z"];nv,mb,scales=ac["ta"],ac["eps4"],ac["sc"];wq,rpar=ac["nu"],ac["rp"];nw=[v/1e9 for v in gb("psi",4)];fm=[v/1e9 for v in gb("theta",4)];zb=[v/1e9 for v in gb("fs",4)];hg=[v/1e9 for v in jl("sk")];qu=jl("ray");mc=[1000*v for v in struct.unpack(">117h",bk("ray2"))];yg=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];yh=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];md=[v/1e8 for v in gb("pulse",3)];hk=[v/1e9 for v in za("dirF")];jg=[];ts=0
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
   tz[bu]=-tz[bu]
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
def mm():
 J=[[qu[x]+qu[y]+mc[x]-mc[y]for y in rg(e)]for x in rg(e)];ms=[[[0]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:ms[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
 Ira1=idiv(O1,isqrt(ivfr(Fr(2))));Ira2=idiv(O1,isqrt(ivfr(Fr(6))));Ira=((Ira1,isc(Ira1,-1),Z),(Ira2,Ira2,isc(Ira2,-2)))
 def ifp(co,idx):
  fp={}
  for v,(i,j,b)in zp(co,idx):
   if v:
    zk=fp.setdefault((i,j),[Z,Z,Z]);gv=ig(v,10**4)
    for d in rg(3):zk[d]=iadd(zk[d],imul(gv,Ira[b][d]))
  return fp
 fp=ifp(yh,[(i,j,b)for i in rg(1,9)for j in rg(1,9)for b in rg(2)]);lf=[[Z]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    v=idiv((flo(J[x][y]),flo(J[x][y])),isqrt(ivfr(Fr(ms[0 if o==1 else 1][Q[x]][Q[y]],3*W[Q[x]]*W[Q[y]]))));lf[x][y]=iadd(v,fp[Q[x],Q[y]][O[x]])if(Q[x],Q[y])in fp else v
 uh=[[[Z]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:uh[0 if o==1 else 1][Q[x]][Q[y]]=iadd(uh[0 if o==1 else 1][Q[x]][Q[y]],isq(lf[x][y]))
 den=[[[isqrt(idiv(uh[o][i][j],(flo(3*W[i]*W[j]),flo(3*W[i]*W[j]))))if i and j else O1 for j in rg(9)]for i in rg(9)]for o in rg(2)];lf=[[idiv(lf[x][y],den[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z for y in rg(e)]for x in rg(e)]
 od=[(n,p)for n in rg(1,4)for p in rg(W[n])];cu={};ui={}
 for k_,(zm,p_)in en(od):
  for hj,(zn,q_)in en(od):
   r1,s1=mx(hj,k_),mn(hj,k_);key=(zm,zn,((p_>>mx(0,zm-zn))^(q_>>mx(0,zn-zm))).bit_length());cu[key]=cu.get(key,0)+su(v*v for v in me[r1*(r1+1)//2+s1]);ui[key]=ui.get(key,0)+3
 fp=ifp(yg,[(i,j,b)for i in rg(1,9)for j in rg(i,9)for b in rg(2)]);lg=[[Z]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]:continue
   h1,k=sorted((x,y));ba,b_=sorted((x%39,y%39))
   if Q[x]<=3 and Q[y]<=3:
    zq=me[b_*(b_+1)//2+ba][O[x]];key=(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length());v=isc(isqrt(ivfr(Fr(ui[key]*zq*zq,cu[key]))),1 if zq>=0 else-1)
   else:bit=(jm>>(k*(k+1)//2+h1))&1;v=(flo(1-2*bit),flo(1-2*bit))
   key=(mn(Q[x],Q[y]),mx(Q[x],Q[y]));lg[x][y]=iadd(v,fp[key][O[x]])if key in fp else v
 def iid(x,y):return(Q[x],Q[y],((kv[x]>>mx(0,Q[x]-Q[y]))^(kv[y]>>mx(0,Q[y]-Q[x]))).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%39,y%39,-1)
 mo={};jq={}
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:key=iid(x,y);mo[key]=iadd(mo.get(key,Z),isq(lg[x][y]));jq[key]=jq.get(key,0)+1
 sj={key:isqrt((mx(idiv(mo[key],(flo(jq[key]),flo(jq[key])))[0],0.),idiv(mo[key],(flo(jq[key]),flo(jq[key])))[1]))for key in mo};lg=[[idiv(lg[x][y],sj[iid(x,y)])if O[x]==O[y]else Z for y in rg(e)]for x in rg(e)];return lg,lf
uk,ul=mm()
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
 def isol(A,B,Af,Bf,X):
  n=ln(A);m=ln(B[0]);dA=mx(mx(Af[i][j]-A[i][j][0],A[i][j][1]-Af[i][j])for i in rg(n)for j in rg(n));dB=mx(mx(Bf[i][j]-B[i][j][0],B[i][j][1]-Bf[i][j])for i in rg(n)for j in rg(m));Xc=[[X[k][j]for k in rg(n)]for j in rg(m)];aXc=[[ab(v)for v in c]for c in Xc];col=mx(su(c)for c in aXc);rm=mg=0.
  for i in rg(n):
   Ai=Af[i];aAi=[ab(v)for v in Ai]
   for j in rg(m):rm=mx(rm,ab(Bf[i][j]-su(map(_mul,Ai,Xc[j]))));mg=mx(mg,ab(Bf[i][j])+su(map(_mul,aAi,aXc[j])))
  resid=NA((rm+egm(n+5,mg)+dB+dA*col)*(1+1e-12),INF);den=INF
  for i in rg(n):
   off=su(iab(A[i][j])for j in rg(n)if j!=i);den=mn(den,ialo(A[i][i])-off-egm(n,off+iab(A[i][i])))
  if den>0:inv=NA((1/den)*(1+1e-12),INF)
  else:
   Y,_=gh(Af,[[1. if i==j else 0. for j in rg(n)]for i in rg(n)]);rho=yn=0.
   for i in rg(n):
    rs=su(ab(v)for v in Y[i]);yn=mx(yn,rs+egm(n,rs));rr=0.
    for k in rg(n):
     s=Z
     for j in rg(n):s=iadd(s,isc(A[j][k],Y[i][j]))
     rr+=iab(isub(O1 if i==k else Z,s))
    rho=mx(rho,rr+egm(n,rr))
   assert rho<1,(rho,n);inv=NA(yn*(1+1e-12)/(1-rho),INF)
  rad=NA(inv*resid,INF);assert rad<1e-6,(rad,n,m);return rad
 mid=lambda a:(a[0]+a[1])/2;midm=lambda M:[[mid(v)for v in I]for I in M]
 Fd=lambda x:Fr(str(x));bF,cF,CF,DF,zF=map(Fd,(hf,chi,C,D,z));PF=1-bF;KF=Fr(2,3);uF=[PF*CF+cF*(1-CF)/2,0,(PF-cF/2)*DF,0];uF[1]=PF-KF+KF*CF-KF*DF/2-uF[0];uF[3]=KF-KF*CF+KF*DF/2-uF[2];tF=[Fd(v)for v in nv];eF=[Fd(v)for v in mb]
 def jF(k):
  v=[tF[t]**k*uF[t]+(eF[t]if k>1 else 0)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mF,xF=jF(1),jF(2);hF=2*(mF[0]+mF[1])/PF-1;aF=(xF[0]+xF[1])/hF-PF;rF=xF[2]/hF;dF=PF+aF-zF;jsF=(xF[0]-hF*zF)/dF;ztF=xF[1]/dF;qF=[2*mF[0]-PF*(jsF+CF),2*mF[1]-PF*(ztF+DF),2*mF[2]-PF*CF,2*mF[3]-PF*DF];utF=(PF+aF)/dF;sF=[Fd(v)for v in scales];pF=Fd(rpar);nF=Fd(wq);wF=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(PF+aF)/PF**2+zF*k*nF/PF**2)),1<<58)for k in sF];beF=1/(su((1-pF)*pF**i*wF[i]for i in rg(9))+wF[9]*pF**9);jtF=beF*(su(sF[i]*wF[i]*(1-pF)*pF**i for i in rg(9))+sF[9]*wF[9]*pF**9);cxF=[beF*(1-pF)*pF**i*wF[mn(i,9)]for i in rg(15)];wwF=cxF[:7]+[1-su(cxF[:7])];iF=[Fr(round(nw[i]*10**9),10**9)for i in rg(8)];iF[0]=-su(iF[i]*wwF[i]for i in rg(1,8))/wwF[0];ewF=[Fr(round(fm[x]*10**9),10**9)for x in rg(e)]
 for i in rg(1,9):
  uv=[x for x in rg(e)if Q[x]==i];pl=su(ewF[x]for x in uv)/ln(uv);ewF=[ewF[x]-pl if Q[x]==i else ewF[x]for x in rg(e)]
 oF=[iF[Q[x]-1]+ewF[x]for x in rg(e)];IP,Iky,Ius,Iho,Ial,Iar,Ijs,Izt,Iut,Ijt=map(ivfr,(PF,KF,PF-KF,hF,aF,rF,jsF,ztF,utF,jtF));Iu,Iq,It,Ie,Isc,Icx,Iww,Iie,Iew,Ioe=[[ivfr(v)for v in L]for L in(uF,qF,tF,eF,sF,cxF,wwF,iF,ewF,oF)];Imu=[ivfr(wwF[Q[x]-1]/W[Q[x]])for x in rg(e)];Ib,Ic,IC,ID,Iz,In=map(ivfr,(bF,cF,CF,DF,zF,nF));P,ky,ho,al,ar,js,zt,ut=map(mid,(IP,Iky,Iho,Ial,Iar,Ijs,Izt,Iut));cx=[mid(v)for v in Icx];ie=[mid(v)for v in Iie];ew=[mid(v)for v in Iew];mu=[mid(v)for v in Imu];Isk=mx(mx(iab(v)for v in Iie),mx(iab(v)for v in Ioe))
 aw=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zu=iter(zb)
 for j in rg(1,9):
  for i in rg(1,j+1):
   for k in rg(i+1):v=next(zu);aw[i][j][k]=v;aw[j][i][k]=v
 pt=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zu=iter(hg)
 for i in rg(2,9):
  for j in rg(1,i):
   for k in rg(j+1):v=next(zu);pt[i][j][k]=v;pt[j][i][k]=-v
 for m in rg(8,16):
  for k in(0,1):v=hk[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
 gi=[[[aw[n][m][k]+pt[n][m][k]for k in rg(17)]for m in rg(16)]for n in rg(16)]
 for m in rg(8,16):
  for k in(0,1):v=hk[m-8+8*k];gi[1][m][k]-=v;gi[m][1][k]+=v
 def ju(kx):
  E=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   for m in rg(1,16):
    E[n][m][0]=-kx[n][m][0];E[n][m][1]=su(kx[n][m]);yl=0.
    for j in rg(2,17):yl+=kx[n][m][j-2];E[n][m][j]=yl-kx[n][m][j-1]
  return E
 di=ju(aw);uw=ju(gi);gj=mx(su(ab(aw[n][m][k])for k in rg(17))for n in rg(1,16)for m in rg(1,16));lh=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)];yn=0
 for d in rg(3):
  for ba,(n,p)in en(qv):
   for(m,H)in qv[:ba+1]:v=zc[yn];yn+=1;lh[d][n][m][p][H]=v;lh[d][m][n][H][p]=v
 ee=[[[[I[:]for I in lh[d][n][m]]for m in rg(9)]for n in rg(9)]for d in rg(3)];mr=[(n,p)for n in rg(1,5)for p in rg(1,W[n])];mt=[(d,mr[ba],mr[b_])for d in rg(3)for ba in rg(ln(mr))for b_ in rg(ba+1)];of=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
 for v,(d,(n,p),(m,H))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
 for d in rg(3):
  for n in rg(1,5):
   for m in rg(1,5):
    li=of[d][n][m]
    for H in rg(1,W[m]):li[0][H]=-su(li[p][H]for p in rg(1,W[n]))
    for p in rg(1,W[n]):li[p][0]=-su(li[p][H]for H in rg(1,W[m]))
    li[0][0]=su(li[p][H]for p in rg(1,W[n])for H in rg(1,W[m]))
 fq=[[of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else 0. for y in rg(e)]for x in rg(e)];T0=[[lh[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]for y in rg(e)]for x in rg(e)]
 def igt(T,s):return[[[[[ig(T[d][i][j][p][H],s)for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def iga(T):return[[[ig(T[n][m][k],10**9)for k in rg(17)]for m in rg(16)]for n in rg(16)]
 Ilh,Iof=igt(lh,10**7),igt(of,10**8);Iaw,Igi,Idi,Iuw=map(iga,(aw,gi,di,uw));IT0=[[ig(v,10**7)for v in I]for I in T0];Ifq=[[ig(v,10**8)for v in I]for I in fq]
 def rga(T):return mx(ab(T[n][m][k]-round(T[n][m][k]*10**9)/10**9)for n in rg(16)for m in rg(16)for k in rg(17))+1e-18
 raw=rga(aw);Igj=gj+17*raw+egm(20,gj);Ibz={k:(bz[k]-(ebz:=egm(200,su(ab(v)for v in ml)/3)),bz[k]+ebz)for k,ml in mj.items()}
 eehi=mx(Ilh[d][n][m][p][H][1]for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m]));eelo=mn(Ilh[d][n][m][p][H][0]for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m]));Ipulse=mn(iadd(isub(Ius,isc(isub(Ic,Ilh[d][n][m][p][H]),.5)),Iof[d][n][m][p][H])[0]for d in rg(3)for n in rg(1,5)for m in rg(1,5)for p in rg(W[n])for H in rg(W[m]))
 Iux=[ism(imul(Ilh[d][i][j][p][H],isc(Iww[j-1],1/W[j]))for j in rg(1,9)for H in rg(W[j]))for d,i,p in eb];Icf=[iadd(isub(isc(IP,2),Ic),Iux[x])for x in rg(e)];Iuy=[[isub(iadd(imul(IC,isc(iadd(Iux[x],Iux[y]),.5)),isc(iadd(imul(Icf[x],Ioe[y]),imul(Icf[y],Ioe[x])),.5)),IT0[x][y])if O[x]==O[y]else iadd(imul(ID,isc(iadd(Iux[x],Iux[y]),.5)),iadd(imul(Icf[x],Ioe[y]),imul(Icf[y],Ioe[x])))for y in rg(e)]for x in rg(e)];del Ilh,Iof
 def iog(oh,Is,mw):
  jv,u1=Iu[oh],Iu[oh+1];wz,v1=It[oh],It[oh+1];m0=iadd(jv,u1);kz=idiv(iadd(imul(jv,wz),imul(u1,v1)),m0);xa=idiv(isub(wz,v1),m0);Ir1=[[Z]*e for _ in rg(e)];Ir2=[[Z]*e for _ in rg(e)];det=Ulo=INF;Ird=iadd(Iu[0],Iu[1])
  for x in rg(e):
   for y in rg(e):
    if(oh==0)!=(O[x]==O[y]):continue
    s=Is[x][y];assert s[0]>0 or s[1]<0,(oh,x,y,s);sn=1. if s[0]>0 else-1.;pu=iadd(jv,isc(Iuy[x][y],.5));mi=isub(u1,isc(Iuy[x][y],.5))
    if mw:mi=iadd(mi,Ifq[x][y])
    rb=imul(isq(s),idiv(Ird,iadd(Ird,Ifq[x][y])))if mw else isq(s);arg=imul(imul(rb,imul(jv,u1)),imul(pu,mi));assert arg[0]>0,(oh,x,y,arg);pw=imul(isc(xa,sn),isqrt(arg));W0=iadd(imul(kz,pu),pw);cf=imul(isq(xa),imul(rb,imul(jv,u1)));X0=iadd(iadd(imul(isq(kz),pu),imul(isc(kz,2),pw)),iadd(imul(cf,mi),Ie[oh]));zi=isub(imul(kz,mi),pw);Xm=iadd(isub(imul(isq(kz),mi),imul(isc(kz,2),pw)),iadd(imul(cf,pu),Ie[oh]));r1=isc(isub(W0,imul(jv,wz)),4)
    if mw:r1=isub(r1,imul(isc(kz,2),Ifq[x][y]))
    Ir1[x][y]=r1;Ir2[x][y]=iadd(iadd(imul(isub(isq(kz),cf),isub(pu,mi)),imul(isc(kz,4),pw)),isub(imul(u1,isq(v1)),imul(jv,isq(wz))));det=mn(det,isub(imul(pu,X0),isq(W0))[0],isub(imul(mi,Xm),isq(zi))[0]);Ulo=mn(Ulo,pu[0],mi[0])
  return Ir1,Ir2,det,Ulo,kz
 Ir1T,Iyq,det1,U1,Ikz=iog(0,uk,True);Ir1R,_,det2,U2,_=iog(2,ul,False);del Iuy
 Ikt=[[isub(iadd(Iq[2],Ir1T[x][y]),imul(IP,Ioe[y]))if O[x]==O[y]else Z for y in rg(e)]for x in rg(e)];Ikr=[[isc(isub(iadd(Iq[3],Ir1R[x][y]),imul(isc(IP,2),Ioe[y])),.5)if O[x]!=O[y]else Z for y in rg(e)]for x in rg(e)];Ipx=[[Ikt[x][y]if O[x]==O[y]else Ikr[x][y]for y in rg(e)]for x in rg(e)];Ipy=[[iadd(isub(Ius,Ic),iadd(IT0[x][y],Ifq[x][y]))if O[x]==O[y]else isc(Iky,.5)for y in rg(e)]for x in rg(e)];Iq1=mn(isub(isub(Iq[1],imul(isc(IP,2),iadd(imul(Iut,Iie[Q[x]-1]),Iew[y]))),(0.,2*iab(Ipx[x][y])))[0]for x in rg(e)for y in rg(e)if O[x]!=O[y])
 Izx=[[iadd(IP if x==y else Z,imul(Ipy[x][y],Imu[y]))for y in rg(e)]for x in rg(e)];IRHS=[Ipy[x][:]+[Ipx[y][x]for y in rg(e)]+[O1]for x in rg(e)];zy=[];zz=[];aj=rz=0.
 for d in rg(3):
  ve=list(rg(39*d,39*d+39));A=[[Izx[x][y]for y in ve]for x in ve];B=[IRHS[x]for x in ve];Af,Bf=midm(A),midm(B);Xf,rr=gh(Af,Bf);aj=mx(aj,rr);rz=mx(rz,isol(A,B,Af,Bf,Xf));zy.append([I[:-1]for I in Xf]);zz.append([I[-1]for I in Xf])
 Iok=[];Iol=[]
 for d in rg(3):
  ve=list(rg(39*d,39*d+39));Iol.append(ism(imul(Imu[ve[i]],iw(zz[d][i],rz))for i in rg(39)));Iok.append([ism(imul(Imu[ve[i]],iw(zy[d][i][j],rz))for i in rg(39))for j in rg(2*e)])
 del Izx,IRHS;Ixf=[[O1 if i==j else imul(isc(Iky,.5),Iol[i])for j in rg(3)]for i in rg(3)];xf,ok=midm(Ixf),midm(Iok);om,rr=gh(xf,ok);aj=mx(aj,rr);rom=isol(Ixf,Iok,xf,ok,om);Ixg=[ism(iw(om[d][j],rom)for d in rg(3))for j in rg(2*e)];xg=[su(om[d][j]for d in rg(3))for j in rg(2*e)];lj=[[0.]*(2*e)for _ in rg(e)]
 for d in rg(3):
  for i in rg(39):lj[39*d+i]=[zy[d][i][j]-(ky/2)*zz[d][i]*(xg[j]-om[d][j])for j in rg(2*e)]
 dxg=mx(dsc(xg[j],Ixg[j])for j in rg(2*e));dzz=mx(ab(v)for d in zz for v in d);dxo=mx(ab(xg[j]-om[d][j])for d in rg(3)for j in rg(2*e));rlj=NA((rz+(Iky[1]/2)*((dzz+rz)*(dxg+rom)+rz*dxo)+(Iky[1]-Iky[0])/2*dzz*dxo+egm(10,mx(ab(v)for I in lj for v in I)+dzz*dxo/3))*(1+1e-12),INF);L0=[I[:e]for I in lj];Z0=[I[e:]for I in lj]
 Iyr=[[imul(Ifq[x][y],Imu[y])for y in rg(e)]for x in rg(e)];IAt=[[isub(IP if x==y else Z,Iyr[x][y])for y in rg(e)]for x in rg(e)];At,yr=midm(IAt),midm(Iyr);Top,rr=gh(At,yr);aj=mx(aj,rr);rtop=isol(IAt,Iyr,At,yr,Top);del Iyr,IAt;ITmat=[[idiv(iw(Top[x][y],rtop),Imu[y])if O[x]==O[y]else Z for y in rg(e)]for x in rg(e)]
 Iun=[imul(isc(isq(Ikz),4),ism(idiv(ism(imul(Imu[y],imul(Ifq[x][y],ITmat[y][x]))for y in rg(e)),(flo(3*W[Q[x]]),flo(3*W[Q[x]])))for x in rg(e)if Q[x]==i))for i in rg(1,9)]
 def ibq(M):
  T=[[[[[Z]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=M[x][y]
  return T
 IVBm=[[isub(imul(IP,isc(iadd(iw(L0[x][y],rlj),iw(L0[y][x],rlj)),.5)),Iar)if O[x]==O[y]else Z for y in rg(e)]for x in rg(e)];IZBm=[[isub(imul(IP,iw(Z0[y][x],rlj)),Iyq[x][y])if O[x]==O[y]else Z for y in rg(e)]for x in rg(e)];Ivx=idiv(ism(IVBm[kw[d,8,0]][kw[d,8,0]]for d in rg(3)),(3.,3.));Izo=idiv(ism(IZBm[kw[d,8,0]][kw[d,8,0]]for d in rg(3)),(3.,3.));IJT,ITT,IRT,IKT,IVB,IZB=ibq(Ifq),ibq(ITmat),ibq(Iyq),ibq(Ikt),ibq(IVBm),ibq(IZBm);del IVBm,IZBm,ITmat
 def icy(B,so):
  cz=[[[Z]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   for m in rg(1,16):
    xh=[B[d][mn(n,8)][mn(m,8)][p][H]for d in rg(3)for p in rg(8)for H in rg(8)]
    for j in rg(mn(n,m)+2):cz[n][m][j]=idiv(ism(isc(xh[r],c)for r,c in so[n,m,j]),(3.,3.))
  return cz
 def igk(B,f):return[[[[[imul(B[d][i][j][p][H],f)for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def iaddT(A,B):return[[[[[iadd(A[d][i][j][p][H],B[d][i][j][p][H])for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def ijw(A,B):return[[[iadd(A[n][m][j],B[n][m][j])for j in rg(17)]for m in rg(16)]for n in rg(16)]
 Irf=ijw(icy(IRT,cg),icy(igk(IJT,isq(Ikz)),ch));Ixj=ijw(icy(IVB,cg),icy(igk(ITT,isc(IP,-1)),ch));Ixk=ijw(icy(IZB,cg),icy(iaddT(igk(ITT,imul(isc(Ikz,2),IP)),igk(IJT,isc(isq(Ikz),-1))),ch));del ITT,IVB,IZB
 Isq=[[[Z]*10 for _ in rg(9)]for _ in rg(9)]
 for i in rg(1,9):
  for j in rg(1,9):
   my=(mx(ialo(IRT[d][i][j][p][H])for d in rg(3)for p in rg(8)for H in rg(8)),mx(iab(IRT[d][i][j][p][H])for d in rg(3)for p in rg(8)for H in rg(8)))
   for k in rg(10):Isq[i][j][k]=(-my[1],-my[0])if mx(i,j)>=8 else isub(imul(Iho,Iuw[i][j][k]),Irf[i][j][k])
 for k in rg(10):Isq[1][8][k]=isub(Isq[1][8][k],ig(hk[16],10**9));Isq[8][1][k]=isub(Isq[8][1][k],ig(hk[16],10**9))
 Iji=idiv((mx(ialo(Isq[i][j][k])for i in rg(1,9)for j in rg(1,9)for k in rg(mn(i,j)+2)),mx(iab(Isq[i][j][k])for i in rg(1,9)for j in rg(1,9)for k in rg(mn(i,j)+2))),isub(iadd(IP,Ial),Iz));IQf=INF
 for i in rg(1,9):
  for j in rg(1,9):
   lk=mx(i,j)>=8
   for k in rg(mn(i,j)+2):
    qb=(INF,INF)
    for d in rg(3):
     for p in rg(8):
      for H in rg(8):
       if lk and(H>=W[j]or p>=W[i]):continue
       vf=IKT[d][i][j][p][H];th=Iew[kw[d,j,mn(H,W[j]-1)]]
       if lk:dj=isc(iadd((ialo(vf),iab(vf)),imul(IP,th)),-1)
       else:
        ml=mj[i,j,k][(d*8+p)*8+H];vg=mk[i,j,k][(d*8+p)*8+H]
        if vg==0:continue
        dj=isc(vf,ml/vg)if ab(ml)==vg else(-iab(vf),-ialo(vf));dj=iadd(isub(dj,imul(IP,th)),imul(isc(Ikz,2),IJT[d][i][j][p][H]))
       qb=(mn(qb[0],dj[0]),mn(qb[1],dj[1]))
    vh=iadd(isub(imul(iadd(IP,Ial),iadd(isub(Iq[0],imul(IP,imul(Iut,Iie[i-1]))),qb)),imul(IP,imul(Iji,Iz))),imul(IP,Isq[i][j][k]));IQf=mn(IQf,vh[0])
 del IJT,IKT,IRT
 Itax=imul(IP,ism(imul(Imu[x],isq(Iew[x]))for x in rg(e)));Isr=[ism(imul(Imu[y],imul(Ipx[x][y],iw(Z0[y][x],rlj)))for y in rg(e))for x in rg(e)];Ion=[iadd(iadd(iadd(imul(ivfr(Fr(21,20)),Itax),ivfr(Fr(1,10**19))),Iun[i-1]),ism(idiv(Isr[x],(flo(3*W[Q[x]]),flo(3*W[Q[x]])))for x in rg(e)if Q[x]==i))for i in rg(1,9)]
 def ibx(i):
  A=isub(iadd(Iq[0],Iq[1]),imul(isc(IP,3),imul(Iut,Iie[i])));B=isub(Iq[0],isc(Iq[1],.5));dn=isub(iadd(IP,Ial),Iz);return isub(idiv(imul(isq(A),dn),isc(isq(IP),3)),idiv(imul(imul(Iky,isq(B)),dn),isub(iadd(imul(IP,Ib),Ial),Iz)))
 Ibx=[ibx(i)for i in rg(8)];Iqd=[Ion[mn(n,8)-1]for n in rg(1,16)];piv=INF;rqmax=0.
 for ct in rg(16):
  xl=list(rg(15,mx(ct,1)-1,-1));iy=ln(xl);Iqe=[[Z]*iy for _ in rg(iy)];IZk=[[Z]*iy for _ in rg(iy)]
  for iz,n in en(xl):
   for vj,m in en(xl):Iqe[iz][vj]=isub(ism(isc(Ixj[n][m][j],w)for j,w in ev[ct,n,m]),isc(Iaw[n][m][ct],2.**-ct));IZk[iz][vj]=iadd(ism(isc(Ixk[n][m][j],w)for j,w in ev[ct,n,m]),imul(Iho,isc(Igi[n][m][ct],2.**-ct)))
   Iqe[iz][iz]=iadd(Iqe[iz][iz],idiv(Ial,Icx[n-1]))
  Iqe=[[isc(iadd(Iqe[a][b],Iqe[b][a]),.5)for b in rg(iy)]for a in rg(iy)];qe,Zk=midm(Iqe),midm(IZk);Ioo=[[Z]*iy for _ in rg(iy)]
  for a in rg(iy):
   for b in rg(a+1):
    fo=Iqe[a][b]
    for t in rg(b):fo=isub(fo,imul(Ioo[a][t],Ioo[b][t]))
    if a==b:assert fo[0]>0.0023,(ct,a,fo);piv=mn(piv,fo[0]);Ioo[a][b]=isqrt(fo)
    else:Ioo[a][b]=idiv(fo,Ioo[b][b])
  Xf,rr=gh(qe,[[Zk[j][i]for j in rg(iy)]for i in rg(iy)]);aj=mx(aj,rr);rX=isol(Iqe,[[IZk[j][i]for j in rg(iy)]for i in rg(iy)],qe,[[Zk[j][i]for j in rg(iy)]for i in rg(iy)],Xf);rqmax=mx(rqmax,rX)
  for iz,n in en(xl):Iqd[n-1]=iadd(Iqd[n-1],isc(ism(imul(IZk[iz][j],iw(Xf[j][iz],rX))for j in rg(iy)),2.**ct))
  fr=list(rg(mx(ct,1),8));IV7=[[imul(Icx[m-1],idiv(isub(ism(isc(Irf[n][m][j],w)for j,w in ev[ct,n,m]),imul(Iho,isc(Igi[n][m][ct],2.**-ct))),iadd(IP,Ial)))for m in fr]for n in fr];IA7=[[iadd(iadd(imul(Iar,ism(isc(Ibz[n,m,j],w)for j,w in ev[ct,n,m])),isc(Iaw[n][m][ct],2.**-ct)),idiv(iadd(IP,Ial),Icx[n-1])if n==m else Z)for m in fr]for n in fr]
  for iz,n in en(fr):Iqd[n-1]=isub(Iqd[n-1],isc(ism(imul(imul(IV7[iz][vj],IA7[vj][vl]),IV7[iz][vl])for vj in rg(ln(fr))for vl in rg(ln(fr))),2.**ct))
 Iqc=[isub(Ibx[mn(n,8)-1],Iqd[n-1])for n in rg(1,16)];Iyt=idiv(isub(O1,ism(Icx[:7])),(7.,7.));Iop=isub(isub(Ibx[7],Ion[7]),idiv(imul(isq(Izo),Iyt),iadd(Ial,imul(Ivx,Iyt))))
 Iqa=mn(iadd(iadd(Iz,imul(Iar,Ibz[n,m,j])),Idi[n][m][j])[0]for n in rg(1,16)for m in rg(1,16)for j in rg(mn(n,m)+2));Igl=[[[idiv(iadd(iadd(Iz,imul(Iar,Ibz[n,m,j])),Idi[n][m][j]),isq(IP))if n and m and j<mn(n,m)+2 else Z for j in rg(17)]for m in rg(16)]for n in rg(16)];Igl0=idiv(Iz,isq(IP));IRm=INF
 for n in rg(41):
  for m in rg(41):
   for j in rg(17):
    if(j==1 and n==m)or(j>=2 and j>=mn(n,m)+2):continue
    gl=Igl[n][m][j]if 1<=n<=15 and 1<=m<=15 else Igl0;IRm=mn(IRm,iadd(Ic if mx(n,m)>7 else Z,imul(imul(Isc[mn(mx(n-1,0),9)],Isc[mn(mx(m-1,0),9)]),gl))[0])
 prow=[su(iab(Ifq[x][y])*Imu[y][1]for y in rg(e))for x in rg(e)];jb=Fr(int(round(chi*10**9))-mx(int(round(ee[d][n][m][p][H]*10**9))for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m])),2*10**9);hq=[int(round(T0[x][y]*10**7))for x in rg(e)for y in rg(e)];hr=mn(Fr(1,10)-Fr(mx(ab(v)for v in hq),10**7),Fr(int(round(chi*10**9)),10**9)-Fr(mx(hq),10**7),Fr(mn(hq),10**7)+Fr(1,10))
 im={"pmin":mn(v[0]for v in Iqc),"plong":Iop[0],"Qf":IQf,"q1":Iq1,"mcl":Iqa,"Rmu":IRm,"pdet":mn(det1,det2),"pU":mn(U1,U2),"mDel":mn(ivfr(Fr(1,10))[0]-mx(iab(v)for I in IT0 for v in I),Ic[0]-mx(v[1]for I in IT0 for v in I),mn(v[0]for I in IT0 for v in I)+ivfr(Fr(1,10))[0]),"abnu":Ijt[0]-In[1],"mpiv":piv,"spf":(Ic[0]-eehi)/2,"spa0":ivfr(Fr(1,3))[0]-Ib[1]-(Ic[1]-eelo)/2,"rows":IP[0]-ivfr(Fr(1,10000))[1]-mx(ism(imul(Ipy[x][y],Imu[y])for y in rg(e))[1]for x in rg(e)),"pmax":ivfr(Fr(7,100))[0]-mx(iab(v)for I in Ifq for v in I),"prow":idiv(IP,(21.,21.))[0]-mx(v+egm(120,v)for v in prow),"chi_a2":mn(Ius[0]-ivfr(Fr(27,100))[1],ivfr(Fr(1,10))[0]-Ic[1]),"chi_a":Ius[0]-Ic[1],"ds1":mn(Ijs[0]-Iji[1],Izt[0]/2)-(1+Iut[1])*Isk,"ds2":Iho[0]-(iab(isub(Ijs,isc(Izt,.5)))+Iji[1]+3*(1+Iut[1])*Isk),"cup":mn(IP[0]+Ial[0],3*Iar[0])-(Iz[1]+Iar[1]+Igj),"z_h7":Iz[0]-idiv(Iar,(7.,7.))[1],"rbez":isub(iadd(imul(IP,Ib),Ial),Iz)[0],"CD3":1-(IC[1]+ID[1]+3*Isk),"pm_CD":mn(IC[0],ID[0]/2)-Isk,"u_min":mn(v[0]for v in Iu),"pcoef":Ipulse,"tau_min":mn(v[0]for v in It),"epar":Ial[0],"s0":Iho[0],"hgeom":Iar[0]}
 im={k:v-egm(20,ab(v)+1)for k,v in im.items()};return{"mg":im,"rs":aj,"SW":ee,"JT":of,"ex":di,"fs":gj,"pole":[v[0]for v in Iqc],"iradii":(rz,rom,rtop,rlj,rqmax),"es":jb,"em":hr}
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
def jy(I,l,k,bun):
 sy=l-k;ll=sy-1;vo=(1<<sy)-1;flip=1<<ll;qh,bvs=I[0],ly if bun else I[1]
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
def ei(I,bun):
 au=I[4]
 if au is not None:return au
 au=dict.fromkeys(I[0],1.)if bun else dict(zp(I[0],I[1]));I[4]=au;return au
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
def nb(rj,B,a,l,bx,cz,apr=True,bun=False):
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
     qi=list(zp(ay[0],ly if bun else ay[1]));kb[fi]=qi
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
    if apr:
     gq=fj.get(fi)
     if gq is None:
      au=ay[2].get(k)
      if au is None:
       au=jy(ay,l,k,bun)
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
      au=jy(ay,l,k,bun)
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
    ta=(1<<L)-1;kc=zp(ay[0],ly)if bun else zp(ay[0],ay[1])
    for y,dj in kc:
     cu=il[y>>L]
     if cu:
      br[y&ta]+=cu*dj
  elif a>l:
   L=a-l
   if L<=bx:
    br=cz[L][i][jz];go=ei(ay,bun).get;xq=ft[l];xr=(1<<l)-1
    for x,cu in zp(ax[0],ax[1]):
     dj=go(xq[x&xr])
     if dj:
      br[x>>l]+=cu*dj
  else:
   go=ei(ay,bun).get;nd=ft[a];bj=0.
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
 for k,v in(("be",hf),("ch",chi),("C",C),("D",D),("z",z),("nu",wq),("r",rpar)):
  ea[k]=db(v,10**12)
 ea["ta"]=[db(v,10**12)for v in nv];ea["eps4"]=[db(v,10**12)for v in mb];ea["sc"]=[db(v,10**12)for v in scales];b_,ot,xt,D_,z_=ea["be"],ea["ch"],ea["C"],ea["D"],ea["z"];cp=1-b_;ba=cp-Fr(2,3);u=[cp*xt+ot*(1-xt)/2,None,(cp-ot/2)*D_,None];u[1]=ba+Fr(2,3)*xt-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xt+Fr(1,3)*D_-u[2]
 def jr(k):
  v=[ea["ta"][t]**k*u[t]+(ea["eps4"][t]if k==2 else 0)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mq,Xc=jr(1),jr(2);ho=2*(mq[0]+mq[1])/cp-1;al=(Xc[0]+Xc[1])/ho-cp;ar=Xc[2]/ho;w=[]
 for kd in ea["sc"]:
  cl=(2*kd-kd*kd*(cp+al)/cp**2+z_*kd*ea["nu"]/cp**2);assert cl>0;w.append(Fr(math.ceil(Fr(2**58,1)/cl),2**58))
 rr=ea["r"];be=1/(su((1-rr)*rr**i*w[i]for i in rg(9))+w[9]*rr**9);cx=[Fr(0)]+[be*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in rg(1,81)];jt=be*(su(ea["sc"][i]*w[i]*(1-rr)*rr**i for i in rg(9))+ea["sc"][9]*w[9]*rr**9);ps=81*rr/((1+rr)*(2+rr)**2);ee=bb["SW"];oq=7;mt=su(cx[1:oq+1]);dk=ot*(1-mt**2);xu=[];im={}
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
 dl=su(xu)/3;vl=[dl-xu[i]for i in rg(3)];di=bb["ex"];gj=bb["fs"];vq=[flo(v)for v in cx]+[0.]*20;kd=[0.]+[flo(ea["sc"][mn(n,10)-1])for n in rg(1,100)];bf,yu,vr,rho_f=flo(ot),flo(z_),flo(ar),flo(cp);tc=mx(ab(v)for v in bz.values());ne=bf+(yu+vr*tc+gj)/rho_f**2;R=[0.]*81;qj=[0.]*81;gt=[];fv=0.
 for n in rg(1,61):
  for m in rg(1,61):
   ja=0. if(n<=oq and m<=oq)else bf;oa=mn(n,m);lp=[(.5,n+m,0),(2.**(-1-oa),ab(n-m),1)];lp+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in rg(oa)];ad=vq[n]*vq[m];oh=kd[n]*kd[m]/rho_f**2
   for prob,J,j in lp:
    mult=ja+oh*(yu+vr*(bz.get((n,m,j),0.)if n<=15 and m<=15 else 0.)+(di[n][m][j]if n<=15 and m<=15 else 0.));hn=ad*prob*mult
    if J<=80:
     R[J]+=hn;qj[J]+=ab(hn)
    if J>=1:
     gt.append(hn);fv+=ab(hn)
 ou=flo(be*w[9]*rr**60)*(1+1e-12);gu=ne*2*ou;R_lo=[R[j]-(qj[j]*2e-13+gu+1e-18)for j in rg(81)];R_hi=[R[j]+(qj[j]*2e-13+gu+1e-18)for j in rg(81)];ke=mfs(gt);lq=ke-(fv*2e-13+gu);lr=ke+(fv*2e-13+gu);ov=flo(1-b_-dk-dl)+lq;vs=flo(1-b_-dk-dl)+lr;assert ov>0;hu=NA(1/vs,-INF)*(1-1e-12);hv=NA(1/ov,INF)*(1+1e-12);xv=.5*(hu+hv);kf=[];kh=[]
 for i in rg(3):
  rn=flo(vl[i]);kf.append(NA((1+(hu if rn>=0 else hv)*rn)/3,-INF)*(1-1e-12));kh.append(NA((1+(hv if rn>=0 else hu)*rn)/3,INF)*(1+1e-12))
 xw=[.5*(kf[i]+kh[i])for i in rg(3)];W_lo=[NA((1-kf[i])*kf[i]+2*hu/9,-INF)*(1-1e-12)for i in rg(3)];W_hi=[NA((1-kh[i])*kh[i]+2*hv/9,INF)*(1+1e-12)for i in rg(3)];kg=flo(be*ps);do=NA(hu*kg,-INF)*(1-1e-12);G_hi=NA(hv*kg,INF)*(1+1e-12);return{"ex":ea,"a":ba,"ab":jt,"Di":xu,"db":im,"Rm":R,"Rl":R_lo,"Rh":R_hi,"tl":hu,"th":hv,"tm":xv,"B_lo":kf,"B_hi":kh,"Wl":W_lo,"Wh":W_hi,"Gl":do,"pl":[NA(flo(v),-INF)*(1-1e-12)for v in cx],"ph":[NA(flo(v),INF)*(1+1e-12)for v in cx],"pm":[flo(v)for v in cx],"fs":gj}
K=gs();del bz
def vt(n,r):
 ow=cj[n];return r>>(n-ow)if ow else 0
def td(n,r):
 H=0
 for k in rg(cj[n]):
  H=2*H+1-((r>>k)&1)
 return H
def fw():
 ee=bb["SW"];of=bb["JT"];bf,a_f=chi,flo(K["a"]);Y={a:[[K["pm"][a]/(3*2**a)]*(1<<a)for _ in rg(3)]for a in rg(1,16)};M={a:[[0.]*(1<<a)for _ in rg(3)]for a in rg(1,16)};el=[0.]*3;gv=[0.]*3;dq=(K["th"]-K["tl"])/(2*K["tm"]);jj=INF;cn=INF;fx=[None]+[[[[[[]for _ in rg(2)]for _ in rg(W[n]if n<=8 else 1)]for _ in rg(3)]for _ in rg(3)]for n in rg(1,16)];fy=[None]+[[[[[]for _ in rg(2)]for _ in rg(W[m]if m<=8 else 1)]for _ in rg(3)]for m in rg(1,16)];lc=[None]+[[td(n,r)for r in rg(1<<n)]if n<=8 else None for n in rg(1,16)];nf=[None]+[[vt(m,r)for r in rg(1<<m)]if m<=8 else None for m in rg(1,16)]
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
  qk=K["pm"][m]/(3*2**m);B=[]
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
    xx,qm=W[n],W[m];f=[[[(bf-ee[d][n][m][p][H]-ja)/2 for H in rg(qm)]for p in rg(xx)]for d in rg(3)];jj=mn(jj,mn(v for d in rg(3)for I in f[d]for v in I));nh=[[[3*K["tm"]*(a_f-ja-f[d][p][H])+(3*K["tm"]*of[d][n][m][p][H]if n<=4 and m<=4 else 0.)for H in rg(qm)]for p in rg(xx)]for d in rg(3)];cn=mn(cn,mn(v for d in rg(3)for I in nh[d]for v in I));assert jj>=-1e-15 and cn>=0
    for d in rg(3):
     for p in rg(xx):
      for H in rg(qm):
       for vu,dc in((nh[d][p][H],3*K["tm"]*1e-15),(3*K["tm"]*f[d][p][H]/2,3*K["tm"]*1e-15/2)):
        if vu>0:
         dq=mx(dq,dc/vu)
    qk=K["pm"][n]/(3*2**n)*K["pm"][m]/(3*2**m)
    for ca in rg(3):
     for dr in rg(qm):
      A=hs()
      for d in rg(3):
       for i in rg(3):
        for p in rg(xx):
         vu=nh[d][p][dr]if ca==0 else 3*K["tm"]*f[d][p][dr]/2
         if vu==0:continue
         vh=qk*vu
         for df in rg(2):
          la=fx[n][i][d][p][df]
          if not la:continue
          jz=1-df if ca==1 else df;I=A[d][i][jz];I[0].extend(la);I[1].extend([vh]*ln(la))
      io=nb(ej(A,n),ox(m,dr,ca),n,m,15,ng,apr=False,bun=True)
      for i in rg(3):
       if hw:
        gv[i]+=io[i]
       else:
        el[i]+=io[i]
   else:
    aw=3*K["tm"]*(a_f-bf);assert aw>=0;qk=K["pm"][n]/(3*2**n)*aw*K["pm"][m]/(3*2**m);A=hs()
    for d in rg(3):
     for i in rg(3):
      for p in rg(W[n]if n<=8 else 1):
       for s in rg(2):
        la=fx[n][i][d][p][s]
        if not la:continue
        I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
    io=nb(ej(A,n),ox(m,None,0),n,m,15,ng,apr=False,bun=True)
    for i in rg(3):el[i]+=io[i]
   for L in ey:
    for i in rg(3):
     r0,r1=ng[L][i][0],ng[L][i][1];Mi=M[L][i];M[L][i]=[vv+x+y for vv,x,y in zp(Mi,r0,r1)]
 for j in rg(1,16):
  if K["Rm"][j]==0:continue
  assert K["Rl"][j]>0;dq=mx(dq,(K["Rh"][j]-K["Rl"][j])/(2*K["Rm"][j]));add=K["tm"]*K["Rm"][j]/(3*2**j)
  for i in rg(3):
   M[j][i]=[vv+add for vv in M[j][i]]
 dq+=1e-9;assert dq<1e-4;return{"Y":Y,"M":M,"delta":dq,"er":el}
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
    ki,gx,eo,az,lm_=ds(n,i,dz);bj+=su(ki[r>>az]+gx[eo[r>>az]][r&lm_]for r in rg(1<<n)if de[r]==dz)
  S[n]=Fr(bj,3*2**n);assert S[n]>=0
 for a in rg(1,16):
  for i in rg(3):
   tabs={dz:ds(a,i,dz)for dz in(-1,1)};de=bw[a,i];Mi=at["M"][a][i]
   for r in rg(1<<a):
    ki,gx,eo,az,lm_=tabs[de[r]];gw=r>>az;ph=ki[gw]+gx[eo[gw]][r&lm_];ow=Mi[r];ip.append(ow*ph*((1-d)if ph>0 else(1+d)));iq.append(ow*ab(ph))
 ya=mfs(iq);rp=mfs(ip)-ya*1e-12;rq=mfs(K["pl"][n]*flo(S[n])for n in rg(1,16));bf,a_f=chi,flo(K["a"]);ql=mn(bb["SW"][d][n][m][p][H]for d in rg(3)for n in rg(1,8)for m in rg(1,8)for p in rg(W[n])for H in rg(W[m]));tf=mx(0.,(bf-ql)/2);gy=[]
 for n in rg(1,41):
  for m in rg(1,41):
   if n+m<=15:continue
   ja=0. if(n<=7 and m<=7)else bf;jc=tf if(n<=7 and m<=7)else 0.;aw=a_f-ja-jc
   if aw<=0:continue
   Sn=flo(S[n])if n<=15 else 0.;zh=flo(S[m])if m<=15 else 0.;gy.append(aw*K["pl"][n]*K["pl"][m]*(Sn+zh))
 vy=mfs(gy)*K["tl"];yb=rp+4*K["tl"]/3*rq+vy;return yb,rp,rq,vy
rs,yc,yd,OMIT_DRIFT=ld();del bb["SW"],bb["JT"]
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
   m=N-n;ja=0. if(n<=7 and m<=7)else bf;bj+=(a_f-ja)*K["ph"][n]*K["ph"][m]
  ez[N]=K["th"]/3*bj;fa[N]=K["th"]*mx(K["Rh"][N],0.)/3;yomit[N]=K["ph"][N]/3
 nj={i:{}for i in rg(3)}
 for i in rg(3):
  for n in rg(1,8):
   if 2*n>15:
    nj[i][2*n]=K["tl"]*flo(K["db"][i,n])/3
 return ez,nj,fa,yomit
def je():
 tg,trans_Y=oz(1+at["delta"]);tM=[[t for t in tg if t[0]==i]for i in rg(3)];tY=[[t for t in trans_Y if t[0]==i]for i in rg(3)];ez,nj,fa,yomit=gz();qo=[1-K["B_lo"][j]for j in rg(3)];qp=[at["er"][i]*(1+at["delta"])for i in rg(3)]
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
     fg,u2=qr[((u*16+n)*8+ep*4+jc*2+kj)*2+nk];eq=0 if u2==4 else 1;ha[ga]+=(2*K["th"]/3)*ag*mx(fg+eq-H,0)
    for N in rg(16,61):
     ag=ez[N]-nj[i].get(N,0.)+fa[N]
     if ag>0:
      fg=N+1;dr=mx(H-fg,0);ha[ga]+=ag*mx(fg-H,0)
      if dr==H:
       for j in rg(3):tj[ga][j*5+4]+=ag
      else:
       ha[ga]+=ag*mx(ti[j][4][dr]for j in rg(3))
     ha[ga]+=(2*K["th"]/3)*yomit[N]*mx(N+1-H,0)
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
 pa=[(((1-K["B_lo"][i])*ti[i][4][17]+2*K["th"]/3*G1[i][4][17])/K["Wl"][i])*(1+1e-9)+1e-14 for i in rg(3)];return pa,du
ir,EXCESS_ROWSUM=je();iu=2.**-ac["po"]if ac["po"]else 4e-12;iv=ac["btol"];cq=ac["lm"];bn=ac["eg"]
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
 vz=iu;ru=K["tl"];yx=at["delta"];kl={a:[[v*(1-yx)for v in at["M"][a][i]]for i in rg(3)]for a in rg(1,16)};pd={a:[[v*(1-yx)for v in at["Y"][a][i]]for i in rg(3)]for a in rg(1,16)};km=[1-K["B_hi"][j]for j in rg(3)];AM,mB=pb(kl);fc={}
 for a in rg(1,16):
  fc[a]=[]
  for i in rg(3):
   cs=1.5*km[i];fc[a].append([cs*vv+ru*qk for vv,qk in zp(kl[a][i],pd[a][i])])
 AP,mA=pb(fc);del at["M"],at["Y"];bo=0.;hb=0;hy=0;F=[None]*(bn+1);hc=[None]*(bn+1);nl=[None]*(bn+1)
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
    ko=nl[b][l];fd=mB[a][0]*ko[0]+mB[a][1]*ko[1]+mB[a][2]*ko[2];hb+=1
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
 del AM,mB,pe;dv=[0.]*3;dw={}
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
   ko=co[l];fd=(mA[a][0]*ko[0]+mA[a][1]*ko[1]+mA[a][2]*ko[2])/3.;hb+=1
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
    bo+=(mA[a2][0]*ko[0]+mA[a2][1]*ko[1]+mA[a2][2]*ko[2])/3.;hb+=1
 del kl,pd,fc,AP,mA,dg,co;cs=[2/(3*K["Wh"][i])*(1-1e-9)for i in rg(3)];np=[pf[i]*cs[i]for i in rg(3)];er={};bc={};lv=[0.]*3
 for L in rg(1,cq+1):
  for i in rg(3):
   tol=5e-14/cs[i]
   for dt in rg(2):
    I=Z[L][i][dt];aq=[bt[r]for r,v in en(I)if v>=tol];ao=[I[r]for r in aq];er[L,i,dt]=(aq,ao);lw=su(I);qt=(lw-su(ao))*cs[i];bc[i,L]=bc.get((i,L),0.)+qt;lv[i]+=lw*cs[i]
  del Z[L]
 return(np,cs,bo,hb,hy,er,bc,lv)
(bg,FAC,tl,wb,tp,kq,pg,tq)=tk();del bw,dh,ft,bt
def le(i,Lcap=90):
 rw=10*Lcap+1;ek=5*Lcap;fk=[ip8(-303)[1]];pow8=[ip8(k)[1]for k in rg(-2100,1)];from operator import mul as _mul
 for dz in(1,-1):
  ga=[[0.]*rw for _ in rg(3)];ga[i][ek]=1.
  for L in rg(1,Lcap+1):
   wc=dz if(L-1)%2==0 else-dz;yz=[[0.]*rw for _ in rg(3)];wd=ek-5*(L-1);gw=ek+5*(L-1)+1
   for c in rg(3):
    I=ga[c];rx=I[wd:gw]
    if not any(rx):continue
    for inc in(1,2):
     nc=(c+inc)%3;dphi=wc*(ni[nc]-ni[c]);we=yz[nc];ry=wd+dphi;we[ry:ry+ln(rx)]=[x+y for x,y in zp(we[ry:ry+ln(rx)],rx)]
   ga=yz;ad=-17*mx(L-17,0)-303;wd=ek-5*L;gw=ek+5*L+1;tr=pow8[wd-ek+ad+2100:gw-ek+ad+2100]
   for c in rg(3):
    fk.append(su(map(_mul,ga[c][wd:gw],tr)))
 rate=1.+(5.-17)/8;yf=ip8(8*(1+(Lcap+1))+(5*(Lcap+1)-17*(Lcap+1-17)-303))[1];po=yf/(1-2.**rate);return(mfs(fk)+po)*(1+1e-12)+1e-18
def wg():
 bh=[0.]*3;jk=[0.]*3;es=[0.]*3;wh=[0]*3;bc=pg;ks={};dx=[0.]*3;he=[bg[i]+tq[i]for i in rg(3)];wi=[ip8(v-303)[0]for v in rg(-100,101)]
 for(i,L),qt in bc.items():es[i]+=qt
 for L in rg(1,cq+1):
  Lq=mx(L-17,0);ks[L]=5*L-17*Lq
  for i in rg(3):
   cs=FAC[i]
   for dt,dz in en((-1,1)):
    ki,gx,eo,az,lm_=ds(L,i,dz);hz=kq[L,i,dt];wh[i]+=ln(hz[0]);ix=[];sp=0.;eu=0.;lx=-1;wk=0;wl=None
    for r,uq in zp(hz[0],hz[1]):
     p=uq*cs;gw=r>>az
     if gw!=lx:
      lx=gw;wk=ki[gw];wl=gx[eo[gw]]
     v=wk+wl[r&lm_]-17*Lq;b_=wi[v+100]
     if p>b_:
      wo=-ilc(p)[0]+v/8;eu+=p-b_
     else:
      wo=303/8
     ix.append(p*wo);sp+=p
    bh[i]+=mfs(ix);jk[i]+=52.2*sp;dx[i]+=eu
 for(i,L),qt in bc.items():
  bh[i]+=qt*(-ilog2(ivfr(Fr(5,10**14)))[0]+ks[L]/8);jk[i]+=qt*(ab(ilog2(ivfr(Fr(5,10**14)))[0])+ab(ks[L])/8);dx[i]+=qt
 b0=ip8(-303)[0]
 for i in rg(3):
  jv=mx(bg[i],b0);wo=-ilc(jv)[0];bh[i]+=bg[i]*wo;jk[i]+=ab(bg[i]*wo);dx[i]+=mx(bg[i]-b0,0.)
 jf=[bh[i]+jk[i]*1e-12+1e-13 for i in rg(3)];nq=[1-he[i]+1e-12 for i in rg(3)];assert all(0<v<.1 for v in nq),nq;Zi=[];sa=[]
 for i in rg(3):
  sb=le(i);sa.append(sb);Zi.append(sb+dx[i]*(1+1e-12)+1e-15)
 ku=[1+jf[i]+303*nq[i]/8+17*ir[i]/8+ilc(Zi[i])[1]+1e-12 for i in rg(3)];assert all(v>0 for v in ku);h=.5*(su(K["Wh"][i]*ku[i]for i in rg(3))-rs/8)+1e-12;_eh=egm(mx(wh)+1000,su(jk)+su(ab(v)for v in ku)+10.)+1e-11;return{"h":h,"eh":_eh}
CH=wg()
def main():
 m=bb["mg"];wp=ac["fl"]
 for k in m:
  assert m[k]>wp.get(k,0.),(k,m[k])
 assert bb["es"]>Fr(7,20000000);assert bb["em"]>Fr(7,10000000)
 assert bb["rs"]<1e-11,bb["rs"];assert K["ab"]-K["ex"]["nu"]>Fr(2,10**9)
 assert at["delta"]<3.6e-9,at["delta"]
 do,h=K["Gl"],CH["h"];ah=Fr(ac["gn"],ac["gd"]);ia=Fr(ac["cn"],ac["cd"])
 sd=Fr(CH["eh"]).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd
 assert sd<Fr(1,10**7),sd
 assert Fr(do)>Fr(38776243,10000000),do;assert nt<Fr(278447,80000),h
 assert nt<ah*Fr(do),h;assert(3*ia)**2*ah<1
 result={
 "all_passed":True,
 "certified_c":str(ia),"certified_gamma":str(ah),
 "gain_floor_trillionths":int(Fr(do)*10**12),
 "rate_ceiling_trillionths":int(-(-nt*10**12//1)),
 "pole_margin_floor_trillionths":int(Fr(m["pmin"])*10**12),
 "min_pivot_floor_trillionths":int(Fr(m["mpiv"])*10**12),
 "long_margin_floor_trillionths":int(Fr(m["plong"])*10**12),
 "qf_floor_trillionths":int(Fr(m["Qf"])*10**12),
 "pair_det_floor_trillionths":int(Fr(m["pdet"])*10**12),
 "interval_eps_h_ceiling_trillionths":int(-(-sd*10**12//1)),
 "gamma_margin_floor_trillionths":int((ah*Fr(do)-nt)*10**12),
 "scope":"Finite inequalities only."}
 pr(json.dumps(result))
if __name__=="__main__":
 main()
