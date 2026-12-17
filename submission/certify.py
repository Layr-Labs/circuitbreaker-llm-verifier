# certify.py: stdlib-only verifier; see proof.md/geometry.md/walks.md.
import base64,gc,math,struct,time,zlib;gc.disable();from fractions import Fraction as Fr;rg=range;en=enumerate;flo=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip
T0=time.time();bt=list(rg(1<<18));mb=[1.]*(1<<15);mc={'arc0':'c-jGW0*U>0a|i3>F)9sx06cv9XXm+n05ggy?I`MBj(I~Ya7+>RJzy&kx*M}E0|Tgi058^L)-~%en)=Xr!Unc1pARDjMJWg=L<z7(jcq{)Rz+@o0RB(<27LhTuP4F{Sy)yY*DkSr07=AP&=AH+uW&~cpEDOU4SfJ`Q4bJ4>wN$>7CokJNH4`G@lPo(i8|PG4?%ZMlRel?P#0W21V<_UIFN8#OIw(H^*4n#y=+@Ap(;dJzA$SkV0{2YdMn&JGfVXv&OAa*xb`T605DiE`-1>hqE(w79V|{fcmrQLNGi{3@+416el*f0#xwbS05nYwE?I{)4*joth(s1@hkXD-t7*VvC0GAu5FQZwwmUWgcKLHFKx?BfAV$hI$0aK;?|j8IVGVs*DmEki;CT;ArDy|r<4h1{$~<8&Qa=r1BUiU)T`E)g6hBQgP(Jw*qdMh9Izuot*G73n9yxeLrzYY@S6&f9KE6S6|9fV?nR82fws%WYP;l&c5KyRb$Yd62{jT>Z;q~u9do;~C0})I-1VM*Fr8WaY5ksOsTR3|n-%&w2s6p|*XLD(L8^5}9r+apHFH@^<#dqpaEpe7PsX>b`0AhD%OIKDYNcY!#!YEcfMsX!MRYL4c>@uoDPfW8X?@jr4ff_C`D}w;I0eMz$khzF?aBx$6L{y1rWqklrK4}(FTxte%&QZ5%CUrzp=4LpU&NH6gQhfmbd^`nk>N%rAeoY@CbVL_TW-vBPCv~qEoh#~;<+GxAL2WLy;dq8^j(UVx1!nDgGga+pl~UqrHgh^tD`}Z?jV$3mdcr)cgl4;$5~*1Jjs','c12':'c-mtK`@jDGg8$1IlK!1wi2bk2xZz&_qx*k0Mw@@%{{{Se_dg#<Zf1~U2xVkvjA7(wbYPhOe=1N6C<j!V!8nWI3`5YrEsXyEzyEvp@6W$7pm_AZfd5&HLW~>!?`7a;sDY?uYysk||B?Uxf%pvXfT{!FH~_{50BTrKr~','c34':'c-mtz|FeO`{QpcA^S@JA%zvK*(qDo69EMK}N`L<{2(g$mYp|HZAoE@ri_wC`<X;ctBo_03`<O2<8UFwG|KY#oe|s6WGgL8LW-R-s%$V|@_y2h&!`~+v5C1*&kL&lzKR$na{vG}^@qhcj$$#JfSNs3ye+-N4zqc%W%-Sp}48B0K<bfv30r7q&1x7Wdl>Y`SYK+UEcJE;^XSxox--J1ysfTgJ-`Rh(nXdogW&RApK-cqud;r1B$9|vu8$t*J0MW#Biv','cc':'c-nPX30O|q8^8O#=QU<z8|x@pTZj>&h$2Lmu{5&(EeY)um32%bOEg3(TazW#$QCJ-Eo8|S$(WH6vbKHqTkidT_kQ<NS)S*8?sM*Y&w0<go%j9SqazPh-%76@oub|}U7Q>wT3hiR?$x;qG~eH>vb9prvQ_W$$BHcRH?dU{mZ(ofsfrqjL!V$T`KoIx$)$IIPyLLjt`%Q0$r_Q42-BH6)^t88^!rEiu93|5Gkg_2%XHqot5tV|-tJo0a+&FG_$0i)Bh<{)G`JyXO2~>w<dNn=OHXaeBX!HW{3=Vs9Lyq1tvM^Ao@9j;nQAA@&(+>;sct!!5ALPN&omdanrj}P*7ZL_H|$Q8`KyLJ*Sws_XC?BTMgzY?PyBvUKCxOeS%bwktcnGu-(KP6bxmw@Eq$Lq=AnAjSebV8C;q6FCiJ+b)sZjF6#v{H<n{WB`5$V&WC}}P34ZeoW42}~TNBLmeZcg7NN#l_xBZ4M58!<c5>@wz^qG)g0SV(2_x{q88tP;e(gt`J@b?1W*36rGcvxTFtu@*5JK`;Zea|7`J7vk}snpm(^_J)demB^`>zVf!>O@ca#5t<copM-6J~GAL-q6?-YQ{|hK1EOT#yj-N!Rl*s)i3^sX@-dZd~cA$TsKiC-K5WZ)9ear`YW<L94l+8>ApuZdZ)ZFl@5GK2f3(^XRGgx!ZeilBtfy%bP$ubT9cJaCV3Nm;z`SC^bT+8##OeN4Lh~eFozpFlyjcO9Y4<PE&#XrC{#%X?u8jwhNH*jpmNg_)wT=K)5$Paw93#iSsN6Np3XKk@R0+7`U0r7$mE71KLD@yd^qrCGRZOWXiwU``Z7%5mx{tZi)py@G;x(w@|hyZf4EX{wU-&?*%iG=L@#3MEzxhf-x>UEAmFT#nGAC#!qiHz?u@%W=W{tCyt`)i0@x4^dzKsK;7_jLmzDsZAd$hMp$oyODWfW29g`HkUWceI^86HJcOExc%oo@a6M9n3Lt)={5OqlYbeK5%lE~{)Pt=Ix;4+i#x{U4neXXc<i@=|TAX7Bc5jh{$KKX%c+mwm1rgg(~Ef6O7X@@vz?H?E<5Q%q*NE02_LI(_<l#V5u1HWHSY@<Ewlv&V(g#iiZw@c_aZ^$Jy)=&F)0kP#2vv(uY=`y{l7Z!g_J7l)jUS$wSF1t*wJEE;D(h9kFsy&w2UJ>Y2#Ex<W(;66%hSt5W6}ZF=dBo}RcH+mXP-Yh{^Cp=UMUT%xzsI57<x1#F7NP%&0o_K`^TDSIMv{vEgW@1)4-B$JkHW#<7lLf0i15kiX)!7ZLBS=pS@em%%#FJIF&K<7tqphg<+AdJp+^aH>jU;Q*fZ$d1>_YdX|+(lR~+!WAzum*d1N^me&uWO{UP8K_*+B31?lxKm27wdEJ=cZ`v&I#A1l*H{g|HdGZwyBGZv$SpQx5|fb@b0MHEvuh$%cIrC-1$=&%mVw#oe8fe8Vw3-mq#y_>+)LFm~}!0(jA1~h}Ydkj92UdOd#?mJR}+tv3DX^;L+k8!0s98|yUp?x?-=(t+@{4D%+7!sRcuPN+OG4VK?C>w@9J&6<dVfIOwvq^DO;9bDF!HlMoOy7J6XbY2903Rw@wD>6NnNLsZLhcWNp)Zu!MV~Ob;;>Ag`DeRPy@WdC4WlO-(!;naPI`K;f%#F)&F0MXnG9D&FZPu9%`eMelMMoiLm5QW$FD`<JS>VZz8WMaOETlKU};a3>x*7&G-@J!rS|_uFRrE!n$Rj6JghtRbdAt)1AVnE()XIW3Dd1Bbazk|E?EP9Es%{nx9A)!R72eFbv8<doqt0_npC^CW*hk_us)Z*+nHR}j~3q3w@%?PC-H$zv|haSe`Dx_Z>YBewC63g8LXfx6U`Sw&;SV9$b=*^zAC(;6M?%k|2i_izJUe4@Y_2GSOJ@zVd@&-=Sz02-v+;zN_wu(f~aBAUcnZ0aZCDv57GW9J-Pz7^TZ!+z{JatqSrr3(r|Q}+Oqa}q!K=P#+b1(>Ak9_Pv(3gJu_e_({mtwYbPD@2epUB!z=L}5%~JmcygvX=ohMw7vHoUX2LQ*-BiDuC(NDC{@6=hS;KK#vDvX=tJg}xf3(3cOw4*|cvU%hX?@~IRVDUjEqS{kp;hWI^Djj;T!lSaLG>;sTeVl1!Fh~dC|<CUu-l~z*@azI>c2MCRGVUkck|Hp->hvr9rMZ&{#&GcN^7Z2x5C}lVpRp&$XLqaveFT*meBJjD!s3{6U7xWX5+OU)#UL16!fwuTzgFEQ!J53F+Vb$z3A;vwY^=)^V^M$AexBUX&BQ*El8)Agj+MB$6z}6f_7jv8LgBK{K73vtt2Y_>H#^zl^9t>^j$@#*fCf+#N_G{qS3u#)^wN>8V_d}H&PU;F@3G56EZIQ9USVU+i!tBc4p0#jt|3kgKMn#HUooIbtfYmFD`o~H*vej*`UloRuiKn`A8QSoq(=9L+P4&`QWe^>>XjGg;XS;Y_4}AzEx~LHSU6*q_FVAPalM9A*@Ghe)$RBuM3wQ$YtB}0Uh|E%LMpS*Ro9PmMvO4ApAKZFQb^F;Jc4F-<>}hgXZjm(^4pj^hRQTMmhDnPiUvOkTH>DkP0>MM{RE@n|gPZDs!6*a%T&^@Bq5zpybBHpSfQ4O6<f6?8JB~bQtATf_kh%mRw!6i3ww<do#EuKk(VRVOA-WZ<ZlSYdSPgS^mxs+xLO;_(0jla}!r_)3?`KK0clb&E<NTvafM2+5>NQn;cxqj(w)6F{~eBa|IiE1{+&%6^FWWzXZULE&3xydi13)U6q?%4)UGC4e5thE(cXIQ_xPyw|3)MtFu_2RLpU1Jt4M5+|X0{+>nGUXhj#?RARle2rawM_8moRdcvjIgPRHPluYu%853dDIr$XF8%61>>ml%|kYcww-&hS2VBT6-WDeun>iOd9AzzF5HybX}T!FLG>o5&P!wsCr>#Fa6o=b)^c(ef(m;JTul0Xy}_y<=!9`VuW&&Md)10_$FfB}D)dwf6`9M7IfgpdHejp&s~W*$(mqSK#bXH)Qs1b($qV4O@+EVv;ocRdXp8lk9zD7Fk8>j_J$B!RETa(NlLl3AR&4-;dhpG?oOCGxf))oE0;MN@T4lh%X$ejdpkrVk&Wqwk<m@6q83xw)qjo1>_pBzDOI*6KfY+HH36dKpP3b9YX1&(@+oZ*@zLh#SAB_Q!!s3holD&2dHTZBbKOO=`Zz^E^?Gh=;+HSqI9p7&Z8S=5jDsDoVuu9BR-7c1}L?u8<w{lpSLU^8+QZH_ExJGiZ1t)WMdBwx(xI7QNRp_xb{_@7GhQMW-m245n=_rt2K0NMH^>lOrB)bcMd!ZzmEXsab_choQM{;1dP`w`Am54ohx>56hOBuu%ia^FK&GP1miy5@?Bb)_*m4cq91eaa032k>Zr*uBXL&!Pl&A-)DkO(EA?gqSUfJvBm}+Q%{<tZ6_m6*bDq$hTeoumr5Hc{1oFe85YGr&}zdjZ12lVfjb>G1Y6mIQC*i$!BlpF3;Y*u5RMg%!(tzDlh1MEKT8t*k7NQGzX0Ze1n~6yZUrzs9sI}3ZBaih3Va)Y&v)#rmQ3Q0jHgJgh{lS8*@jby>Lk)!X>jPR1$r7mANZF(6v!MM!ED@IuUbmRZevFkb6YOf@}tWn<^PxmEBz$=9PtPZFCaYc(3#atn||~^;dtv1{h`42mVPZ937?RXkqmvjR3e9Mb^5#ENS4Bivbvp};qs}9-<bY=7;7i|Krx>FK?qH%Bhy{4urfx=(P6dhG(AE{G@MhT0?DZ267U1+V?256*ATWeQub=_lxZ-6x)sM*_Q6;B<HxVyNu~Jn(a_MmzL(_VygG#J_A4q3Lys!KzYF+Q)P;E{zp<=|Jb!CpEtm=211bSjyY+nfaU!j|!I+FAV+Y`N;rNkC{J16VG_GpYpZuCg;d*-w!D;R`p-pyZGCFEXLaU*Y*9_yE{;GZ#p|bW;{}87+ZoypkgLwz2xoYa#3dCLn)l9JkE&4UVyS^tcnh93b!o=nH&4WTacVSnI@PnuxP$iZ`3Z*IdjWf8@CLz;7=sim?cN7!-#Aa87b4_)r8+4I**!w*~RH-l=gx*L99wrX@TPXZnmvT_IO~BiB#DhYy#JAco4}&XoY5Bwzebj=1_cf5vxdZ-F3$1x41?RNcKnSbrO_=b9kQV+~wh$A-mEv6S7#>*E*5uEog)imO=W*`W5IAtUT?&6-9@uPpe>sA7W2;-Zs`@@4n$&2HUFGxR`ReuR!jJ0vN_p4XKG4*h#J9ep?rsoTe-tNIVOaz4-VZh5?ZtU3MCVB60?pE9hRMwEf5bctFLEFj<j^An1al16tRTxZ*q}h|IBU#d3TBx~UF=AmbvDdrM~q=Hd(1hWxYUaICxgy;C$yeMxLn0Myu!L=YD1@EZFY#&zT~q=^0lY3q^}+GdOha6o>*wfycU`CJ@}L~?BTzPvDf!vchl;b|KJ^w@1wjnJ`Man!wF(&e?gOjU!ASsga$ui^WW87h*yoog(u2ugUZ^4FpqwE`ZFgpp)<bq>q;M8%*?`}PcP`>ZFGL_=a*WmBEGepX*`29HLu6F;9yuU{U@$h3A@IWEO8L3_prJ9xz>}o4vkRg6g|NR3mCfr=EuRTYBumXd%*#@cjPK>OWCrx1&q5U_0X_AWZE&&#e;q}R|tE9IXe;`PH;pS_uURuIv&081C^Jaxa+OBG+WlSn$1c^$zGhUSSdk71}wS2g@<w86Up2og7Zu)Ruoq4CLWq;y`N(jb=bKya{6X+*nWc{;+1n^Dn+nY$d45apU$M}GgklqzMRV5Mtg4N)-L6CbmKm1)P=jmohP;473zf_2=xo?ypvdB4=l0;p1%PvvQ<QNcMyNPO0@MQ(-$#svKa3i`44wFbtsP>afVy<kqZdsM3H;Kisb@6XRGl7u!LIeThEita*<BCGz0qyat)Nres&3p*=oGRIP|HyA~?%cl6CP9S>XOHOoev&!PHQtsB)dr)w}i3RFE|+aYX$rQL8Ro(xZBpmKo+>CIgx@3_0GX7TD7j>$sXK?v_sB&+$j;&ZxP-y|QL{_GCI8m-tHrw8_MPlxp*NNZeP%@^^vBqgMB4+^(Zv?;&$VNfg-~?fn_G%Rr19Gs%Q;G@$M{l=&KMUoR!kHcz?H$B><@*(S?m!z1hcP|I)y?L{ytu|8jRh^Ghv9qaTL#ly5~7sAs{FxBDHB3aHKYc`YYg)>-3x_Sd=zMX5LFPn{lXUW?;$$fU*)Pv~lCYUw@re-Q_3(G}eap2z?_|4$m2Ns?&v=Xk+9kt11`i4>qbC^c9XuqA&1EEB8_s_3`K1DFv1BO49vt19X4%R8H2AvJJ3U6Unuwl$>Eo2&-(H+%bxn2e#@dhG=-QPOhC}kAP%KL)vFUuc^Zsef2`*IxjOSdlk8n$V<bewIhs0;U{DEtv3-%8D7C-&uLZZvlDI+)FHY58=}7u{Sw!hS69zevo8-qJIwsdBp#N78o(Gv*xA#|Pg^Ge=ypb?sT-F8VHv=U8wpJh+QDxl0yE7>tB;#gNO(QEWU~a0XVK{PZs=drS_u|4FHjZ*`FIfUJh=LGbBGzpNoW|E5(*v?dup=!bV(OU4S^p^<Pm9AeJsZJ`!r8O<>wikKlvbe_Meje_doC!_&uUe-ZG%fRm=a60Jk&tOFiai4NV^xIMR)*bk9Gkmsw!t7e%`s4pe$d`xO>PDTJb>L0JKqa@gR~eO&_>6lN(|jspx0i}vgzrknXLrE=nuZ65{2!$oAe8','codes':'c-p;>KTE?<0K^l|zVx-RiD|1zUrF*x;I&Cx6^GgqDMW+}{sB>x;G$hb5L~2_gWys`MJj@mAE2Ax#Bbwh>IV=U^tL;=`*D)==aPSjW$8clJ7kw9dPKH#l+g!Ftu7v^2V`gA27bE$hHG7&6X(_2&>vc$G`jK7eK_0K_V58s{)AJ2)$n+J1;?5710PE52&=pk_A+!0ly?SNXjJDhCD@$6YJzQ~tce3=DzZm6OKpO(iX9b}A%KQeO7td*q$1Byg5oHz0K+@LW)Z;)Fh~sXdLmA-9C7jX6dSF`&t4eun9~vTTtLCormGxI*V0qAhv!A@G9KT*UwP;+>`qwANI$}H!BoiGB6WoI!V0MQO~`5WTCns5t3fLI','dirF':'c-s5_<Lqq)zI0gz3F80|{{LEt`Tv)UMgRZqn#aJfWiA8nvl$GGIwu%}bRuB*|KEokaK3nc1OT<W7&-','dw':'c-mudTej%`&d4|hAkBcrM#nHY5KV7P$bHD_2Eu)~?8fCzT4DfS4hWP','flip':'c-n<hyKTcT5Pc*Cg$9I(rGgaU2rOK<G6YZIlJNu?fp#)LvJru_8NwsDRAt06De-8~$t!sOdv^zZY#<xJLKs!=_ugYf4Ks?JRULQ(?c0resgAEeBjAlhJ;1RwxYzjlM!>}fTw+VSM^6U|H9kFVP@x3Ju7Z&i9U>fep#p^o15He^K+kDIl<O#;ukX_tgmT0~sMD)p?hYbmxHj)7@i?ioatz6C?#7*%)Kz(9{E2j@w24Q-NiWKZ-Bp<&T~?b}{cKW3kN+X>@bs2U$b~3ZA6T6xwl0nTX2`B+sll=(&cxKGHtSAEtIm?ZiP4`be?)e7ase!|KfQ&`2nK3s^9#0zCvy','fs':'c-s5>{~r)C{s#hv|Nj{oKqLc@gn<8G7K{fI!wSF#;F0<du>xY`|NqExFcP8&p>O)t*sBMN6jZLZ7n#4}=M!kRcy*OWX2~{o8TS3IJUg>qvCEmhTgl~Txjuj+DsFR;BipN3fjAjI%OdvN+N0s@(Oo-x>=+rn<v;xY$N0BMqt7QicM50BjCFw=0rQqtn=pwOaXkM1kLl<CuWx?<-No`#{2!<I@9*Le!2kE{UvY7Pe=py1h>P?5c=6)PcUA$Y9AC)(8~dc{<zx2FtI2#|W%^{^zXu0bG%9F%H741v7q(w=KjD1PL>Uhy<_|g+UDmAZ$0j^T7q|SQ#4K@E$<i+Sty6;MCTEwv;O^NQAI_-~e7V`PU~g^A9O-*Pt8|=71^!g$CTnckdDk=IdqK|<&8EZaPPiH|x>_%Fg#gvWvg@v{ckU(5N^y0)o%rCvvS+?`pmGnkajyzoET_<YZt@GZp8t!KC;RkB-|LWK+u9)}vs<y3S7cf<^TdVons|fl9v?h;Snd1<iGs*Hz9#Nc(~nENB#nQ>xVb15J=^#tFiA^ER5?u|$bDj;qiDa9$)q1oe=p`Zv^`XX{o|dq*9De+l7*iv&aFv&c`<S6szeCzjh*!(G4bFRpLHh_6JxdJ%n_42dJrmC0suK?08I','psi':'c-muNfC4^Qor1|r85o|d$h2axpT;mRui+h|EE51)aR;6','pulse':'c-mc$dpuML6vyX2=26Ue%&TF>Bbh=Xl(N}sdWd}5QlBWRRaRvaEww75JVK--de|*O9-B55i7k&x?}re><WWc_Gc@ClJ9qBAJMAC)$NqE9`F_tI=Xa24)|75D`k3u!rRju9YGmEjNeYau^mUFv)yFpDD95M%?c?JJigk$vMhXQClOi3LZKP1bFhNkc6JJ4+RI5=GFrcc{R5~5Q2^_+|0l;A31WAE$yca}uOdLlL3JK|S#Q%^O0uYS>1Q8g80^vA8kdhud+t))wVzCJq&>x|~Agn_vlau&}lQGkLbOfgGyQLfqww3j;HJC=uV<VFq2<<j^QL7OeZEDbJhH4UJ8B?b|S_)N&exkwFbPUBnfCAt+zySyyhT|Ye0tC?D)%)I_AZ0xo4FGHH+5~)r3ep++_dpyNlhaHQ0-`fOkRWvc@L5fR5Q6-Vfe|$oMo7KT=Lf$DfFQLfKF%0K7b1dTgs!EI=}Z9BP_8wBD2##GLZw{JoZjzXHZGU*nRFxU6Q;#@d=<?Y9mX+?!;!0uDU+}kMIngBAWSiYsYSIgOs5lsDTo+i+Hb%hNs_9u)BqsJWGcsW1PKACNDaaei#0Z?UxE-xvJ^N$K{V5*g8&FY07>c$aFQ~iHZah~)C<79DVN>v^t{$caWJHE$ND}mdDL##8@}@Q+#{uT<!{eSYFTwjJx;+DA?(%b*JNweyB^28TC9#!A1ElovZ8Z7os}v4Ji{%aq-);I@fLB%RI=2vEEm@8IQRG<KULbCtvzXF4yHECXI_*gN{Y*lzx2PCP*#^jJAA*Ys<a}o#33!Ytekl=qP-yXi_ntSn10<|C<+J=`POD{2>c<i$1#`vep|4B_o1D$#-QecO6qe&YMUZG*s<i{${FPjE8R|RjZ$B0P3Rqt*fMV<d#CWvX_EdHh}*EyJ`X8TnNi|)MfgbPS1A|PF54>{?uyAR>i`4Xd=lLD{@Apm66>x%-6+~s+;Biz@80Tj>Wt&k$~1TTe$ng~@8&IbzT=muOFs9d&T~P~ZBX8@uBY!_PS+``{KB2y4b)2)6HQc|*}fk3iQ|!*_*vj?KaKqBgWO-%rJ#v}GKkj6X)toFw>!F+J^ImbU9cOCEHx+<Z4B_1MJu?@q2?irPPbSK95cBog@v4I=jD<BwXAt#Vo-~9!)f*Y_V|R@ia+wZU$Krmmd3wZHe))tZL(1=^F4c_rpgEiHyWidx?P66mTu}Cm7Qj1><eKsN5cEXR@XCP(vGa$QLHt1V^g%>t8Z2)?M0X(;>5GpPOdJqnFEK8-Zfj?c}Wuf>?zOiEOP{eRP>PE{oYlw{_VD<lBm}+lFv%7JzE^xzwgey)I`s`*5K+XJH&ZZDE@MNRqTMO>F5EUone_NPu69X9J8u#jm<t6tGs2(9N#o&9@gSQbdvrNHi5@}qtdQcT!xihDL?n!U0?0-n(G|pKewa0TP8`cmE=WUtMmL)l735?%Civq59`DgOZfe(!)?PJc8p~t@!Y*3_uP!f!S*H#Ldw?;CLauYdO7DKk#qQQm_=nwY|?XdkB37?^+QMQQRt@_4+yeyiTV4(hLa8#@~F=g8+P|TdOMN8><BoRB?|7f%X}j$H#7+<Y7Kl)yJh&w3u?YKD|6)h=0g5dg{|q>;E8!Ni$iDTho@&AzkOZ_jqs7UzOEIC59v8^4+=%onj`P$9kv@++N|GwyUnV0Yp!#V6x$Yk)r!?y`8YcCW`SGD6En#&ZQt@1|C?dbf`(PDeW{JdU1FLBQ@0dej<yh6DBIkAj|(nMioDXe72H+d#(8TV^pf=O+%Eq9oS$FYv59c0Q_QyLznbG7&E`*p@)X*(E9}sy<bCHgMFNvq?Y=v6@^92k-AbMuvcD<lns~LA$N?JDzZV2t7iNXkD=RDCIc3-^`Iz=y@Sa6pcP?Iyg(8K;1#9L$k^XADV*ZIk17h=*=EIxCO=&?f{!7zqGK0!z9^&x+0c`UF5d','ray':'c-jG90iga2QveO%H4D`_4rrtfO?M6@aq_`1@`_IkmctB}O$_?!4E*{HCm0P+Y4Adg@FCX?>y!=eY7T#N4uMS#-OcWM(DC1%{Baiy(<ltgNDR){4Et9K`N{BB3HIwE34NFi@+ka;qxZZh1a|@nFtYn@Ljf_z1vAnGDI5hWH3Yqm22bV&ovs9IWdv$H1o=t^s@nxphy}^31)cu|s9Ob!Pz8!&1oXM|sxb<eqz8*R2GCOm%AEuV<^%By1A&G2D!~2tIR#C}1)P=!=6(cS_Wfye|G*pq<BkQ6-~1GY{_`sW)$0JfF$_Y92|yAJm~IWNTMG@b_rA9b8nFysA`DK&3{%qxdUptQ&Gq1O_2)AY0(TBw%MIja4b*W7*Ut(5GxSqX^i|FMC8`Sw_Y8<d4Qu8Ix%T{wvGz;D_0RnOj6w)+Hv#JC_nFcDKPm+JZ2#F9`G<r77ML6-p5g','ray2':'c-n=IQ3}8?2tz}=kKX^Zt+k{UoXo)(`G^lS1Pvi}c6{=oHz!~B&95ef!z95<^`vU9<g>@w#0)a^s3^IaXNv#9{NhC0XH9j=','sk':'c-qr+^8dBudrGm~*F&c*Eg8N)-}BvgdS!4g$Noa!4~kry{J*^J6knMv5Ec3}<rss<pZcT#hMEtd0*wE*W&P4PBo|@E65Y*obuI&!KL_KBpX>U$?q6lH+WG%QR)M4gTk=*P|7flYVt;JRq@U*t{J6;ah~@uvn}2gQv+m&I|F?o+mDc~KG3@`>a)kD>*q{FO=>K<Hr~k*dI^J4hJSkdj^E11s4~&lt*~(v7&#>Wo$NvA<rSD(YYYE;L4O_$_oyst2%dgAw8ayjFmudfNKJza;>Hodi->%)^|22mx;tIpHAO_>u{|`?7zf#E|wm{r9kx}p@kOZRdOIL|6_kgg!oU{|Ta}bU`Wrjk;AqXe}RDdi35d<2=e^pfY=R!CFinB?i0s!nzo2&','theta':'c-s5_9|RZ}{v*>25E@27m=FMG!Nj22AW{&u|Iy5Z83xn+|MKL!m3vNm$IM%}ednzCak-l|oj-I@GsbTDf{7E@5`|7RfB(d=^YI%a_tI8x>$rHO-8!uNlCG{9Rq@xEnFE8|-QVB){J=xxf{U8ab2;fpR_89R2s?4%+}ST*R<3l}c<$V@+l!XUeaxwOYi61)!t&ZkgqxZ7+q;je-iOaQsJgYWuOjZa-p8j66V@dxvWi?`u(p<=YWeQED}I|}Huz7RHL>xE{bkinE$b!Qj5?cNS8QIt!oufq*Y|fF%7@D%W=;Lxa3!#7=gISVQ?EF<gnrtcuui*UM}oeb?~hymPnDY=useUSLEwPNq1vbUNuDf`Ha4--CZ4-3RdG6cO8U2~^94#V1?5)mJ5*WO(v5pg%_~;C9HFv-yZrh5m!B^LT($V7u`N;4mGzoqhhK5;)1Aj`4+P!bGIgcGF^{#2u7|Wdm^Z<==AA}PUet_jRyQv2wH(#jJZ;hsnUW{oy_!d~au-C;0sw-!@IC',}
def tw(fm):
 ic=zlib.decompress(base64.b85decode(mc[fm]));return list(struct.unpack(">%di"%(ln(ic)//4),ic))
def bk(fm):
 return zlib.decompress(base64.b85decode(mc[fm]))
def jm(fm):
 ic=bk(fm);return[int.from_bytes(ic[i:i+3],"big",signed=True)for i in rg(0,ln(ic),3)]
def gd(fm,w):
 ic=bk(fm);n=ln(ic)//w;return[int.from_bytes(bytes(ic[i*n+j]for i in rg(w)),"big",signed=True)for j in rg(n)]
ac={'c_num':4397921,'c_den':12500000,'gamma_num':17951991,'gamma_den':20000000,'g_floor':3.8776782,'h_ceil':3.4806018,'beta':.011549277,'chi':.071928614,'C':.111240088,'D':.560297951,'z':.011625615,'tau':[1.003997242,.983090948,1.015797472,.967802068],'eps4':[5e-09,5e-09,5e-09,5e-09],'scales':[.9991162,.9955422,.9935306,.9923273,.9914891,.9908249,.9904094,.9897443,.9895561,.9892363],'nu':.99754093428,'rpar':.3516021,'e_grade':17,'lmax':18,'prune_offset':38,'block_tol':3e-09,'floors':{'pole_min':2.8e-06,'pole_long':.032,'Qf':1.8e-07,'minclass':1.2e-08,'R_mult':1.2e-08,'pair_det':1.5e-10,'maxDelta':7e-07,'abar_nu':2e-09,'min_pivot':.0023,'special_f':3.5e-07,'rowsum':9e-05}};hg,chi=ac["beta"],ac["chi"];C,D,z=ac["C"],ac["D"],ac["z"];nx,md,scales=ac["tau"],ac["eps4"],ac["scales"];ww,rpar=ac["nu"],ac["rpar"];ny=[v/1e9 for v in gd("psi",4)];fn=[v/1e9 for v in gd("theta",4)];zf=[v/1e9 for v in gd("fs",4)];hk=[v/1e9 for v in jm("sk")];tx=[v/1e9 for v in tw("dw")];qw=jm("ray");me=[1000*v for v in struct.unpack(">117h",bk("ray2"))];yl=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];ym=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];mf=[v/1e8 for v in gd("pulse",3)];hl=[v/1e9 for v in tw("dirF")];jh=[];ty=0
for pl in gd("codes",2):
 ty+=pl;jh.append(ty)
mg=list(struct.iter_unpack(">hhh",bk("arc0")));jn=int.from_bytes(bk("flip"),"little");zg=[v/1e7 for v in jm("cc")];assert ln(fn)==ln(qw)==ln(me)==ln(tx)==117;assert ln(zf)==156 and ln(hk)==112 and ln(zg)==2223;assert ln(mf)==513 and ln(jh)==283 and ln(mg)==105;assert ln(hl)==17;del mc;cj=(0,1,2,3,3,3,2,2,0);W=[1<<cj[i]for i in rg(9)];ed=[(d,i,p)for d in rg(3)for i in rg(1,9)for p in rg(W[i])];e=117;O=[s[0]for s in ed];Q=[s[1]for s in ed];kw=[s[2]for s in ed];kx={s:i for i,s in en(ed)};qx=[(n,p)for n in rg(1,8)for p in rg(W[n])];cb={}
for pl in jh:
 si=(pl//3).bit_length()-1;ck=[pl%3];_p=pl//3
 for zh in rg(si-1,-1,-1):
  ck.append((ck[-1]+1+((_p>>zh)&1))%3)
 ge=0
 for wz in ck:ge=ge*3+wz
 cb.setdefault(si+1,set()).add(ge)
ee=(0,50,79);qy=[i.bit_count()for i in rg(32768)];ji=[None]*9
for gf in rg(9):
 jo=[]
 for zi in rg(3):
  ef=[]
  for tz in rg(1<<gf):
   hm=zi;nz=0
   for oa in rg(gf):
    gg=hm+1+((tz>>(gf-1-oa))&1)
    if gg>=3:gg-=3
    qz=ee[gg]-ee[hm];nz+=qz if oa%2==0 else-qz;hm=gg
   ef.append(nz)
  jo.append(ef)
 ji[gf]=jo
def ob(n,d,r):
 def ak(k):
  return(d+k+qy[r>>(n-k)])%3
 if n%2==1:
  j=(n-1)//2;mh=(1 if j%2==0 else-1)*(ee[ak(j+1)]-ee[ak(j)])
 else:
  j=n//2-1;mh=((1 if j%2==0 else-1)*(ee[ak(j+1)]-ee[ak(j)])+(1 if(j+1)%2==0 else-1)*(ee[ak(j+2)]-ee[ak(j+1)]))
 assert mh!=0;return 1 if mh>0 else-1
fo={}
for ra,ua in cb.items():
 si=ra-1
 if not 1<=si<=15:continue
 for ge in ua:
  ck=[];wz=ge
  for _ in rg(ra):
   ck.append(wz%3);wz//=3
  ck.reverse()
  for po in(ck,ck[::-1]):
   bu=0;yn=True
   for oa in rg(si):
    rb=(po[oa+1]-po[oa])%3
    if rb==0:
     yn=False;break
    bu=(bu<<1)|(rb-1)
   if yn:
    fo.setdefault((si,po[0]),set()).add(bu)
bw={};di={}
for n in rg(1,16):
 cs=n//2;sj=n-cs
 for d in rg(3):
  hn=[]
  for yo in rg(1<<cs):
   ub=ji[cs][d][yo];uc=ji[sj][(d+cs+qy[yo])%3]
   if cs%2==0:
    hn.extend([ub+ud for ud in uc])
   else:
    hn.extend([ub-ud for ud in uc])
  ue=[1 if yp>0 else-1 if yp<0 else ob(n,d,bu)for bu,yp in en(hn)]
  for bu in fo.get((n,d),()):
   ue[bu]= -ue[bu]
  bw[n,d]=ue;di[n,d]=[(d+n+qy[bu])%3 for bu in rg(1<<n)]
del cb,fo,ji,jh;ce={}
for n in rg(1,16):
 for d in rg(3):
  ce[n,d,n]=bw[n,d][:]
  for a in rg(n-1,-1,-1):
   oa=ce[n,d,a+1];ce[n,d,a]=[zj+uf for zj,uf in zp(oa[::2],oa[1::2])]
zk={}
def id(n,d,k):
 au=zk.get((n,d,k))
 if au is not None:return au
 sk=cj[mn(n,8)];a=mx(k,sk);U=[[]for _ in rg(1<<k)]
 for ug,tv in en(ce[n,d,a]):
  U[ug>>(a-k)].append((ug>>(a-sk)if sk else 0,tv))
 zk[n,d,k]=U;return U
mi={};mj={};from operator import mul as _mul
for n in rg(1,16):
 for m in rg(1,16):
  sk=cj[mn(n,8)];wm=cj[mn(m,8)]
  for d in rg(3):
   for k in rg(mn(n,m)+1):
    ct=flo(1<<k);wf=ct*2.**(n+m-mx(k,sk)-mx(k,wm))
    if n>m:
     zl=mi[m,n,d,k];zm=mj[m,n,d,k];mi[n,m,d,k]=[[zl[q][p]for q in rg(8)]for p in rg(8)];mj[n,m,d,k]=[[zm[q][p]for q in rg(8)]for p in rg(8)];continue
    if sk==0 and wm==0:
     uh=[[0.]*8 for _ in rg(8)];ui=[[0.]*8 for _ in rg(8)];uh[0][0]=ct*su(map(_mul,ce[n,d,k],ce[m,d,k]));ui[0][0]=wf*flo(1<<k);mi[n,m,d,k]=uh;mj[n,m,d,k]=ui;continue
    Un=id(n,d,k);xa=id(m,d,k);uh=[[0.]*8 for _ in rg(8)];ui=[[0.]*8 for _ in rg(8)]
    for fp in rg(1<<k):
     for fg,un in Un[fp]:
      Skp=uh[fg];Wkp=ui[fg]
      for q,mk in xa[fp]:
       Skp[q]+=un*mk;Wkp[q]+=1.
    mi[n,m,d,k]=[[ct*v for v in I]for I in uh];mj[n,m,d,k]=[[wf*v for v in I]for I in ui]
del ce,zk;ml={};mm={};bz={};cg={};ch={}
for n in rg(1,16):
 for m in rg(1,16):
  zn=mn(n,m);cl=2.**(n+m);jp=W[mn(n,8)];bd=W[mn(m,8)]
  for j in rg(zn+2):
   mo=[0.]*192;ky=[0.]*192
   for d in rg(3):
    if j==0:
     uj=mi[n,m,d,0];uk=mj[n,m,d,0]
     for fg in rg(jp):
      ad=(d*8+fg)*8;mo[ad:ad+bd]=[-v/cl for v in uj[fg][:bd]];ky[ad:ad+bd]=[v/cl for v in uk[fg][:bd]]
    elif j==1:
     uj=mi[n,m,d,zn];uk=mj[n,m,d,zn]
     for fg in rg(jp):
      ad=(d*8+fg)*8;mo[ad:ad+bd]=[v/cl for v in uj[fg][:bd]];ky[ad:ad+bd]=[v/cl for v in uk[fg][:bd]]
    else:
     ho=j-2;uj=mi[n,m,d,ho];Sb=mi[n,m,d,ho+1];uk=mj[n,m,d,ho];Wb=mj[n,m,d,ho+1]
     for fg in rg(jp):
      ad=(d*8+fg)*8;mo[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uj[fg][:bd],Sb[fg][:bd])];ky[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uk[fg][:bd],Wb[fg][:bd])]
   ml[n,m,j]=mo;mm[n,m,j]=ky;bz[n,m,j]=su(mo)/3.;cg[n,m,j]=[(i,v)for i,v in en(mo)if v];ch[n,m,j]=[(i,v)for i,v in en(ky)if v]
del mi,mj;jq={}
for n in rg(1,16):
 for m in rg(1,16):
  oc=mn(n,m);jq[n,m,0]=.5;jq[n,m,1]=2.**(-1-oc)
  for j in rg(2,oc+2):jq[n,m,j]=2.**(-j)
ev={}
for n in rg(1,16):
 for m in rg(1,16):
  ev[n,m]=[(j,jq[n,m,j])for j in rg(mn(n,m)+2)]
ew={}
for k in rg(16):
 for n in rg(1,16):
  for m in rg(1,16):
   oc=mn(n,m);cm={};cm[1]=cm.get(1,0.)+2.**(-(oc+1))
   for ho in rg(k,oc):
    cm[ho+2]=cm.get(ho+2,0.)+2.**(-(ho+2))
   cu=0 if k==0 else k+1;cm[cu]=cm.get(cu,0.)-2.**(-(k+1));ew[k,n,m]=[(j,w)for j,w in cm.items()if w]
rd=((1/math.sqrt(2),-1/math.sqrt(2),0.),(1/math.sqrt(6),1/math.sqrt(6),-2/math.sqrt(6)))
def mp():
 J=[[qw[x]+qw[y]+me[x]-me[y]for y in rg(e)]for x in rg(e)];ms=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  Jx=J[x];od=O[x];oe=Q[x]
  for y in rg(e):
   o=(O[y]-od)%3
   if o:
    ms[0 if o==1 else 1][oe][Q[y]]+=Jx[y]**2
 lg=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    cl=ms[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);lg[x][y]=J[x][y]/math.sqrt(cl)
 fq={};ul=[(i,j,b)for i in rg(1,9)for j in rg(1,9)for b in rg(2)]
 for v,(i,j,b)in zp(ym,ul):
  if v:
   zo=fq.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):zo[d]+=v*rd[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]and(Q[x],Q[y])in fq:
    lg[x][y]+=fq[Q[x],Q[y]][O[x]]
 uo=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  zq=lg[x];od=O[x];oe=Q[x]
  for y in rg(e):
   o=(O[y]-od)%3
   if o:uo[0 if o==1 else 1][oe][Q[y]]+=zq[y]**2
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    pq=uo[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);lg[x][y]/=math.sqrt(pq)
 of=[(n,p)for n in rg(1,4)for p in rg(W[n])];cx={};uq={}
 for k_,(zr,p_)in en(of):
  for hj,(zt,q_)in en(of):
   r1,s1=mx(hj,k_),mn(hj,k_);key=(zr,zt,((p_>>mx(0,zr-zt))^(q_>>mx(0,zt-zr))).bit_length());cx[key]=cx.get(key,0)+su(v*v for v in mg[r1*(r1+1)//2+s1]);uq[key]=uq.get(key,0)+3
 lh=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]:continue
   h1,k=sorted((x,y));zu,wy=x%39,y%39;ba,b_=sorted((zu,wy))
   if Q[x]<=3 and Q[y]<=3:
    tri=mg[b_*(b_+1)//2+ba];zw=tri[O[x]];key=(Q[x],Q[y],((kw[x]>>mx(0,Q[x]-Q[y]))^(kw[y]>>mx(0,Q[y]-Q[x]))).bit_length());lh[x][y]=(1. if zw>=0 else-1.)*math.sqrt(uq[key]*zw*zw/cx[key])
   else:
    bit=(jn>>(k*(k+1)//2+h1))&1;lh[x][y]=1.-2.*bit
 fq={};ur=[(i,j,b)for i in rg(1,9)for j in rg(i,9)for b in rg(2)]
 for v,(i,j,b)in zp(yl,ur):
  if v:
   zo=fq.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):zo[d]+=v*rd[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    key=(mn(Q[x],Q[y]),mx(Q[x],Q[y]))
    if key in fq:lh[x][y]+=fq[key][O[x]]
 def ie(x,y):
  if Q[x]<=3 and Q[y]<=3:
   return(Q[x],Q[y],((kw[x]>>mx(0,Q[x]-Q[y]))^(kw[y]>>mx(0,Q[y]-Q[x]))).bit_length())
  return(x%39,y%39,-1)
 def fi():
  mq={};jr={}
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     key=ie(x,y);mq[key]=mq.get(key,0.)+lh[x][y]**2;jr[key]=jr.get(key,0)+1
  return{key:mq[key]/jr[key]for key in mq}
 sn=fi()
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    lh[x][y]/=math.sqrt(sn[ie(x,y)])
 gh=0.;uo=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  zq=lg[x];od=O[x];oe=Q[x]
  for y in rg(e):
   o=(O[y]-od)%3
   if o:uo[0 if o==1 else 1][oe][Q[y]]+=zq[y]**2
 for oi in rg(2):
  for i in rg(1,9):
   for j in rg(1,9):
    v=uo[oi][i][j];gh=mx(gh,ab(v/(3.*W[i]*W[j])-1.))
 mr=mx(ab(v-1.)for v in fi().values());assert mr<1e-12 and gh<1e-12,(mr,gh);return lh,lg,mr,gh
us,ut,xb,ERR34=mp()
def gi(A,B):
 n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for i,I in en(A)]
 for ak in rg(n):
  uu=mx(rg(ak,n),key=lambda rr:ab(M[rr][ak]));assert ab(M[uu][ak])>0;M[ak],M[uu]=M[uu],M[ak];uv=M[ak][ak]
  for rr in rg(ak+1,n):
   f=M[rr][ak]/uv
   if f:
    Mr=M[rr];uw=M[ak];M[rr]=Mr[:ak]+[ba-f*b_ for ba,b_ in zp(Mr[ak:],uw[ak:])]
 from operator import mul as _mul;X=[[0.]*m for _ in rg(n)];zx=[[0.]*n for _ in rg(m)]
 for ak in rg(n-1,-1,-1):
  uw=M[ak];uv=uw[ak];ps=uw[ak+1:n]
  for j in rg(m):
   v=(uw[n+j]-su(map(_mul,ps,zx[j][ak+1:n])))/uv;X[ak][j]=v;zx[j][ak]=v
 aj=0.
 for i in rg(n):
  Ai=A[i];Bi=B[i]
  for j in rg(m):
   r_=ab(su(map(_mul,Ai,zx[j]))-Bi[j])
   if r_>aj:aj=r_
 return X,aj
def pt():
 P=1.-hg;kz=2./3.;ux=P-kz;u=[0.]*4;u[0]=P*C+chi*(1-C)/2;u[2]=P*D-chi*D/2;u[1]=ux+kz*C-kz*D/2-u[0];u[3]=kz-kz*C+kz*D/2-u[2]
 def js(k):
  v=[nx[t]**k*u[t]+(md[t]if k==2 else 0.)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mt,Xc=js(1),js(2);hq=2*(mt[0]+mt[1])/P-1;al=(Xc[0]+Xc[1])/hq-P;ar=Xc[2]/hq;jt=(Xc[0]-hq*z)/(P+al-z);zy=Xc[1]/(P+al-z);q=[2*mt[0]-P*(jt+C),2*mt[1]-P*(zy+D),2*mt[2]-P*C,2*mt[3]-P*D];uy=(P+al)/(P+al-z);w=[math.ceil(2.**58/(2*xc-xc*xc*(P+al)/P**2+z*xc*ww/P**2))/2.**58 for xc in scales];uz=[(1-rpar)*rpar**i for i in rg(9)];be=1./(math.fsum(w[i]*uz[i]for i in rg(9))+w[9]*rpar**9);ju=be*(math.fsum(scales[i]*w[i]*uz[i]for i in rg(9))+scales[9]*w[9]*rpar**9);pu=81*rpar/((1+rpar)*(2+rpar)**2);cy=[be*(1-rpar)*rpar**i*w[mn(i,9)]for i in rg(15)];xd=cy[:7]+[1.-su(cy[:7])];ig=ny[:];ig[0]= -su(ig[i]*xd[i]for i in rg(1,8))/xd[0];ey=fn[:]
 for i in rg(1,9):
  va=[x for x in rg(e)if Q[x]==i];pq=su(ey[x]for x in va)/ln(va)
  for x in va:ey[x]-=pq
 og=[ig[Q[x]-1]+ey[x]for x in rg(e)];so=mx(mx(ab(v)for v in ig),mx(ab(v)for v in og));aw=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zz=iter(zf)
 for j in rg(1,9):
  for i in rg(1,j+1):
   for k in rg(i+1):
    v=next(zz);aw[i][j][k]=v;aw[j][i][k]=v
 pw=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zz=iter(hk)
 for i in rg(2,9):
  for j in rg(1,i):
   for k in rg(j+1):
    v=next(zz);pw[i][j][k]=v;pw[j][i][k]= -v
 for m in rg(8,16):
  for k in(0,1):
   v=hl[m-8+8*k];aw[1][m][k]+=v;aw[m][1][k]+=v
 gj=[[[aw[n][m][k]+pw[n][m][k]for k in rg(17)]for m in rg(16)]for n in rg(16)]
 for m in rg(8,16):
  for k in(0,1):
   v=hl[m-8+8*k];gj[1][m][k]-=v;gj[m][1][k]+=v
 def jv(ky):
  E=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   for m in rg(1,16):
    E[n][m][0]= -ky[n][m][0];E[n][m][1]=su(ky[n][m]);yq=0.
    for j in rg(2,17):
     yq+=ky[n][m][j-2];E[n][m][j]=yq-ky[n][m][j-1]
  return E
 dj=jv(aw);vb=jv(gj);yr=mx(su(ab(aw[n][m][k])for k in rg(17))for n in rg(1,9)for m in rg(1,9));gk=mx(su(ab(aw[n][m][k])for k in rg(17))for n in rg(1,16)for m in rg(1,16));li=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)];yt=0
 for d in rg(3):
  for ba,(n,p)in en(qx):
   for(m,H)in qx[:ba+1]:
    v=zg[yt];yt+=1;li[d][n][m][p][H]=v;li[d][m][n][H][p]=v
 cp=[[[[I[:]for I in li[d][n][m]]for m in rg(9)]for n in rg(9)]for d in rg(3)];sq=[(m,H)for m in rg(1,9)for H in rg(W[m])];lj=[(d,m,H)for d in rg(3)for(m,H)in sq]
 for v,(d,m,H)in zp(tx,lj):
  cp[d][8][m][0][H]=v;cp[d][m][8][H][0]=v
 mu=[(n,p)for n in rg(1,5)for p in rg(1,W[n])];mw=[(d,mu[ba],mu[b_])for d in rg(3)for ba in rg(ln(mu))for b_ in rg(ba+1)];oh=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
 for v,(d,(n,p),(m,H))in zp(mf,mw):
  oh[d][n][m][p][H]=v;oh[d][m][n][H][p]=v
 for d in rg(3):
  for n in rg(1,5):
   for m in rg(1,5):
    tn,tm=W[n],W[m];lk=oh[d][n][m]
    for H in rg(1,tm):
     lk[0][H]= -su(lk[p][H]for p in rg(1,tn))
    for p in rg(1,tn):
     lk[p][0]= -su(lk[p][H]for H in rg(1,tm))
    lk[0][0]=su(lk[p][H]for p in rg(1,tn)for H in rg(1,tm))
 fr=[[oh[O[x]][Q[x]][Q[y]][kw[x]][kw[y]]if O[x]==O[y]else 0. for y in rg(e)]for x in rg(e)];wj=[[0.]*8 for _ in rg(9)]
 for j in rg(1,9):
  for H in rg(W[j]):wj[j][H]=xd[j-1]/W[j]
 vc=[0.]*e
 for x in rg(e):
  d,i,p=ed[x];vc[x]=su(li[d][i][j][p][H]*wj[j][H]for j in rg(1,9)for H in rg(W[j]))
 my=[xd[Q[x]-1]/W[Q[x]]for x in rg(e)];tax=P*su(my[x]*ey[x]**2 for x in rg(e));T0=[[li[O[x]][Q[x]][Q[y]][kw[x]][kw[y]]for y in rg(e)]for x in rg(e)];vd=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   yu=(vc[x]+vc[y])/2;yw=((2*P-chi+vc[x])*og[y]+(2*P-chi+vc[y])*og[x])/2;vd[x][y]=(C*yu-T0[x][y]+yw)if O[x]==O[y]else(D*yu+2*yw)
 def oj(ok,sr,re,mz):
  jw,u1=u[ok],u[ok+1];xe,v1=nx[ok],nx[ok+1];m0=jw+u1;la=(jw*xe+u1*v1)/m0;xf=(xe-v1)/m0;r1=[[0.]*e for _ in rg(e)];r2=[[0.]*e for _ in rg(e)];ve=[[0.]*e for _ in rg(e)];vf=[[0.]*e for _ in rg(e)];Up=[[0.]*e for _ in rg(e)];xa=[[0.]*e for _ in rg(e)]
  for x in rg(e):
   for y in rg(e):
    V=vd[x][y];px=jw+V/2;mk=u1-V/2+(mz[x][y]if mz else 0.);py=sr[x][y]*xf*math.sqrt(mx(re[x][y]*jw*u1*px*mk,0.));W0=la*px+py;X0=la**2*px+2*la*py+xf**2*re[x][y]*jw*u1*mk+md[ok];zm=la*mk-py;Xm=la**2*mk-2*la*py+xf**2*re[x][y]*jw*u1*px+md[ok];r1[x][y]=4*(W0-jw*xe)-(2*la*mz[x][y]if mz else 0.);r2[x][y]=(la**2-xf**2*re[x][y]*jw*u1)*(px-mk)+4*la*py-jw*xe**2+u1*v1**2;ve[x][y]=px*X0-W0**2;vf[x][y]=mk*Xm-zm**2;Up[x][y]=px;xa[x][y]=mk
  return r1,r2,ve,vf,Up,xa,la
 vg=[[1. if us[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];vh=[[1. if ut[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];rf=u[0]+u[1];D12=[[us[x][y]**2*rf/(rf+fr[x][y])for y in rg(e)]for x in rg(e)];D34=[[ut[x][y]**2 for y in rg(e)]for x in rg(e)];r1T,yx,xg,xh,UpT,UmT,c12_=oj(0,vg,D12,fr);r1R,r2R,xj,xk,UpR,UmR,_=oj(2,vh,D34,None);kt=[[q[2]+r1T[x][y]-P*og[y]for y in rg(e)]for x in rg(e)];kr=[[(q[3]+r1R[x][y]-2*P*og[y])/2 for y in rg(e)]for x in rg(e)];pz=[[kt[x][y]if O[x]==O[y]else kr[x][y]for y in rg(e)]for x in rg(e)];qa=[[ux-chi+T0[x][y]+fr[x][y]if O[x]==O[y]else kz/2 for y in rg(e)]for x in rg(e)];ol=mx(ab(T0[x][y])for x in rg(e)for y in rg(e));qb=mn([xg[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[xh[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[xj[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[xk[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);vi=mn([UpT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UmT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UpR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[UmR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);eg=mx(su(qa[x][y]*my[y]for y in rg(e))for x in rg(e));q1=mn(q[1]-2*P*(uy*ig[Q[x]-1]+ey[y])-2*ab(pz[x][y])for x in rg(e)for y in rg(e)if O[x]!=O[y]);rh=[(chi-cp[d][n][m][p][H])/2 for d in rg(3)for n in rg(1,9)for m in rg(1,9)for p in rg(W[n])for H in rg(W[m])];ih=mn(rh);ea=mx(rh);qc=mn(z+ar*bz[n,m,j]+dj[n][m][j]for n in rg(1,16)for m in rg(1,16)for j in rg(mn(n,m)+2));Amat=[[(P if x==y else 0.)+qa[x][y]*my[y]for y in rg(e)]for x in rg(e)];RHS=[qa[x][:]+[pz[y][x]for y in rg(e)]for x in rg(e)];Ys=[];zs=[];om=[];on=[];aj=0.
 for d in rg(3):
  vj=list(rg(39*d,39*d+39));ll,rr=gi([[Amat[x][y]for y in vj]for x in vj],[RHS[x][:]+[1.]for x in vj]);aj=mx(aj,rr);Ys.append([I[:-1]for I in ll]);zs.append([I[-1]for I in ll]);om.append([su(my[vj[i]]*Ys[-1][i][j]for i in rg(39))for j in rg(2*e)]);on.append(su(my[vj[i]]*zs[-1][i]for i in rg(39)))
 xl=[[(1. if i==j else 0.)+(kz/2)*on[i]*(0. if i==j else 1.)for j in rg(3)]for i in rg(3)];oo,rr=gi(xl,om);aj=mx(aj,rr);xm=[su(oo[d][j]for d in rg(3))for j in rg(2*e)];ll=[[0.]*(2*e)for _ in rg(e)]
 for d in rg(3):
  for i in rg(39):
   x=39*d+i;ll[x]=[Ys[d][i][j]-(kz/2)*zs[d][i]*(xm[j]-oo[d][j])for j in rg(2*e)]
 L0=[I[:e]for I in ll];Z0=[I[e:]for I in ll];yy=[[fr[x][y]*my[y]for y in rg(e)]for x in rg(e)];Top,rr=gi([[(P if x==y else 0.)-yy[x][y]for y in rg(e)]for x in rg(e)],yy);aj=mx(aj,rr);Tmat=[[Top[x][y]/my[y]for y in rg(e)]for x in rg(e)]
 def bq(mat):
  T=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     T[O[x]][Q[x]][Q[y]][kw[x]][kw[y]]=mat[x][y]
  return T
 JT=bq(fr);TT=bq(Tmat);RT=bq(yx);KT=bq(kt);VB=bq([[(P*(L0[x][y]+L0[y][x])/2-ar)for y in rg(e)]for x in rg(e)]);ZB=bq([[P*Z0[y][x]-yx[x][y]for y in rg(e)]for x in rg(e)])
 def cz(B,sv):
  da=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   gn=mn(n,8)
   for m in rg(1,16):
    gm=mn(m,8);xn=[B[d][gn][gm][p][H]for d in rg(3)for p in rg(8)for H in rg(8)]
    for j in rg(mn(n,m)+2):
     da[n][m][j]=su(xn[r]*c_ for r,c_ in sv[n,m,j])/3.
  return da
 def gl(B,f):
  return[[[[[f*B[d][i][j][p][H]for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def addT(B1,B2):
  return[[[[[B1[d][i][j][p][H]+B2[d][i][j][p][H]for H in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def jx(X,Y):
  return[[[X[n][m][j]+Y[n][m][j]for j in rg(17)]for m in rg(16)]for n in rg(16)]
 ri=jx(cz(RT,cg),cz(gl(JT,c12_**2),ch));xo=jx(cz(VB,cg),cz(gl(TT,-P),ch));xp=jx(cz(ZB,cg),cz(addT(gl(TT,2*c12_*P),gl(JT,-c12_**2)),ch));na=[[mx(ab(RT[d][i][j][p][H])for d in rg(3)for p in rg(8)for H in rg(8))for j in rg(9)]for i in rg(9)];sw=[[[0.]*10 for _ in rg(9)]for _ in rg(9)]
 for i in rg(1,9):
  for j in rg(1,9):
   for k in rg(10):
    if mx(i,j)>=8:
     sw[i][j][k]= -na[i][j]
    else:
     sw[i][j][k]=hq*vb[i][j][k]-ri[i][j][k]
 for k in rg(10):
  sw[1][8][k]-=hl[16];sw[8][1][k]-=hl[16]
 jp=mx(ab(sw[i][j][k])for i in rg(1,9)for j in rg(1,9)for k in rg(mn(i,j)+2));jj=jp/(P+al-z);Qf=math.inf
 for i in rg(1,9):
  for j in rg(1,9):
   lm=mx(i,j)>=8
   for k in rg(mn(i,j)+2):
    qd=math.inf
    for d in rg(3):
     for p in rg(8):
      for H in rg(8):
       if lm and H>=W[j]:continue
       vk=KT[d][i][j][p][H];th=ey[kx[d,j,mn(H,W[j]-1)]]
       if lm:
        if p>=W[i]:continue
        dk= -(ab(vk)+P*th)
       else:
        mo=ml[i,j,k][(d*8+p)*8+H];vl=mm[i,j,k][(d*8+p)*8+H]
        if vl==0:continue
        if ab(mo)==vl:
         dk=vk*(mo/vl)
        else:
         dk= -ab(vk)
        dk=dk-P*th+2*c12_*JT[d][i][j][p][H]
       qd=mn(qd,dk)
    vm=(P+al)*(q[0]-P*uy*ig[i-1]+qd)+P*sw[i][j][k]-P*jj*z;Qf=mn(Qf,vm)
 sy=[su(my[y]*pz[x][y]*Z0[y][x]for y in rg(e))for x in rg(e)];op=[1.05*tax+1e-19+su(sy[x]/(3*W[Q[x]])for x in rg(e)if Q[x]==i)for i in rg(1,9)];vn=op[:];bx=[(q[0]+q[1]-3*P*uy*ig[i])**2*(P+al-z)/(3*P**2)-kz*(q[0]-q[1]/2)**2*(P+al-z)/(P*hg+al-z)for i in rg(8)];qe=[];eh=math.inf;qf=[vn[mn(n,8)-1]for n in rg(1,16)];ij=[0.]*15
 for cu in rg(16):
  xq=list(rg(15,mx(cu,1)-1,-1));iz=ln(xq);qg=[[0.]*iz for _ in rg(iz)];Zk=[[0.]*iz for _ in rg(iz)]
  for ja,n in en(xq):
   for vo,m in en(xq):
    rv=su(w*xo[n][m][j]for j,w in ew[cu,n,m]);rz=su(w*xp[n][m][j]for j,w in ew[cu,n,m]);qg[ja][vo]=rv-aw[n][m][cu]/2**cu;Zk[ja][vo]=rz+hq*gj[n][m][cu]/2**cu
   qg[ja][ja]+=al/cy[n-1]
  qg=[[(qg[ba][b_]+qg[b_][ba])/2 for b_ in rg(iz)]for ba in rg(iz)];oq=[[0.]*iz for _ in rg(iz)]
  for ba in rg(iz):
   for b_ in rg(ba+1):
    fp=qg[ba][b_]-su(oq[ba][t]*oq[b_][t]for t in rg(b_))
    if ba==b_:
     assert fp>0,(cu,ba,fp);oq[ba][b_]=math.sqrt(fp);eh=mn(eh,fp)
    else:
     oq[ba][b_]=fp/oq[b_][b_]
  X,rr=gi(qg,[[Zk[b_][ba]for b_ in rg(iz)]for ba in rg(iz)]);aj=mx(aj,rr)
  for ja,n in en(xq):
   hd=su(Zk[ja][b_]*X[b_][ja]for b_ in rg(iz));qf[n-1]+=(2.**cu)*hd
  ft=list(rg(mx(cu,1),8));u7=P+al;V7=[[cy[m-1]*(su(w*ri[n][m][j]for j,w in ew[cu,n,m])-hq*gj[n][m][cu]/2**cu)/u7 for m in ft]for n in ft];A7=[[ar*su(w*bz[n,m,j]for j,w in ew[cu,n,m])+aw[n][m][cu]/2**cu+(u7/cy[n-1]if n==m else 0.)for m in ft]for n in ft]
  for ja,n in en(ft):
   vp=(2.**cu)*su(su(V7[ja][vo]*A7[vo][vq]for vo in rg(ln(ft)))*V7[ja][vq]for vq in rg(ln(ft)));qf[n-1]-=vp;ij[n-1]+=vp
 qe=[bx[mn(n,8)-1]-qf[n-1]for n in rg(1,16)];sz=1.-su(cy);yz=sz/7;vx=su(VB[d][8][8][0][0]for d in rg(3))/3;zu=su(ZB[d][8][8][0][0]for d in rg(3))/3;os=bx[7]-vn[7]-zu**2*yz/(al+vx*yz);ot=8;Psm=su(cy[:ot]);dl=chi*(1-Psm**2);ik=[[0.]*16 for _ in rg(16)];il=[[0.]*16 for _ in rg(16)]
 for n in rg(1,16):
  for m in rg(1,16):
   ik[n][m]=su(p*dj[n][m][j]for j,p in ev[n,m]);il[n][m]=su(p*bz[n,m,j]for j,p in ev[n,m])
 ou=0.
 for n in rg(1,16):
  for m in rg(1,16):
   S15=(z+ar*il[n][m]+ik[n][m])/P**2;ou+=cy[n-1]*scales[mn(n,10)-1]*cy[m-1]*scales[mn(m,10)-1]*(S15-z/P**2)
 ei=0.
 for n in rg(1,16):
  jb=0. if n<=ot else chi;go=(z+ar*bz[n,n,1]+dj[n][n][1])/P**2;ei+=cy[n-1]**2*2.**(-n-1)*(jb+scales[mn(n,10)-1]**2*go)
 c_pi=be*(1-rpar)*w[9];ei+=(chi+scales[9]**2*z/P**2)*c_pi**2*rpar**30*2.** -17/(1-rpar**2/2);vr=dl+z/P**2*ju**2+ou-ei;jy=math.inf
 for n in rg(41):
  for m in rg(41):
   jb=0. if mx(n,m)<=ot else chi;an=scales[mn(mx(n-1,0),9)];am=scales[mn(mx(m-1,0),9)]
   for j in rg(17):
    if j==1 and n==m:continue
    if j>=2 and j>=mn(n,m)+2:continue
    if n<=15 and m<=15 and n>=1 and m>=1:
     go=(z+ar*bz.get((n,m,j),0.)+dj[n][m][j])/P**2
    else:
     go=z/P**2
    jy=mn(jy,jb+an*am*go)
 rj=[0.]*3
 for i in rg(3):
  for n in rg(1,9):
   bj=0.
   for p in rg(1<<n):
    qh=(i+n+bin(p).count("1"))%3;H=0
    for k in rg(cj[n]):
     H=2*H+1-((p>>k)&1)
    bj+=chi-cp[qh][n][n][H][H]
   rj[i]+=cy[n-1]**2*bj/2**(2*n+1)
 do=su(rj)/3;vs=1./(1-hg-dl-do+vr);G=vs*be*pu;assert ih>0 and ea<.1;jc=Fr(int(round(chi*10**9))-mx(int(round(cp[d][n][m][p][H]*10**9))for d in rg(3)for n in rg(1,9)for m in rg(1,9)for p in rg(W[n])for H in rg(W[m])),2*10**9);hr=[int(round(T0[x][y]*10**7))for x in rg(e)for y in rg(e)];hs=mn(Fr(1,10)-Fr(mx(ab(v)for v in hr),10**7),Fr(int(round(chi*10**9)),10**9)-Fr(mx(hr),10**7),Fr(mn(hr),10**7)+Fr(1,10));ta={"pole_min":mn(qe),"pole_long":os,"Qf":Qf,"q1":q1,"minclass":qc,"R_mult":jy,"pair_det":qb,"pair_U":vi,"maxDelta":mn(.1-ol,chi-mx(T0[x][y]for x in rg(e)for y in rg(e)),mn(T0[x][y]for x in rg(e)for y in rg(e))+.1),"abar_nu":ju-ww,"min_pivot":eh,"special_f":ih,"special_a0":(1/3-hg)-ea,"rowsum":P-1e-4-eg,"pulse_max":.07-mx(ab(fr[x][y])for x in rg(e)for y in rg(e)),"pulse_rowsum":P/21-mx(su(ab(fr[x][y])*my[y]for y in rg(e))for x in rg(e)),"chi_a2":mn(ux-.27,.1-chi),"chi_a":ux-chi,"dstar1":mn(jt-jj,zy/2)-(1+uy)*so,"dstar2":hq-(ab(jt-zy/2)+jj+3*(1+uy)*so),"class_upper":mn(P+al,3*ar)-(z+ar+gk),"z_h7":z-ar/7,"rho_beta_e_z":P*hg+al-z,"C_D_3pm":1-(C+D+3*so),"pm_CD":mn(C,D/2)-so,"u_min":mn(u),"f8_min":mn((chi-v)/2 for v in tx),"disc8":chi-mx(tx[i]for i,(d,m,H)in en(lj)if m==8),"pulse_coef":mn(ux-(chi-li[d][n][m][p][H])/2+oh[d][n][m][p][H]for d in rg(3)for n in rg(1,5)for m in rg(1,5)for p in rg(W[n])for H in rg(W[m])),"tau_min":mn(nx),"epar":al,"s0":hq,"hgeom":ar};return{"G":G,"t":vs,"kappa":be,"abar":ju,"sumR":vr,"xibar":dl,"Omega":do,"s0":hq,"e":al,"h":ar,"pole":qe,"margins":ta,"resid":aj,"SPLw":cp,"Jt":oh,"extra":dj,"fstar":gk,"pi":cy,"i7_credit":ij,"dstar":jj,"psi":ig,"exact_special":jc,"exact_maxdelta":hs}
bb=pt();del ml,mm,cg,ch,jq,ev,ew;del us,ut,ny,fn,zf,hk,tx,qw,me;del yl,ym,mf,hl,mg,jn,zg;fu=[]
for _k in rg(16):
 ef=[]
 for zj in rg(1<<_k):
  uf=0
  for zh in rg(_k):
   uf=(uf<<1)|(1-((zj>>zh)&1))
  ef.append(bt[uf])
 fu.append(ef)
def ht():
 return[[[[[],[],{},None],[[],[],{},None]]for _ in rg(3)]for _ in rg(3)]
def qi(I,k):
 nb=(1<<k)-1;nd=fu[k];lp=k+1;lc,avs=I[0],I[1]
 if(1<<lp)>2*ln(lc):
  ae={};gp=ae.get
 else:
  ae=[None]*(1<<lp);gp=ae.__getitem__
 for x,cx in zp(lc,avs):
  key=(((x>>k)&1)<<k)|nd[x&nb];g=gp(key)
  if g is None:
   g=ae[key]=([],[])
  g[0].append(bt[x>>lp]);g[1].append(cx)
 I[2][k]=ae;return ae
def jz(I,l,k,b_unit):
 tc=l-k;lp=tc-1;vt=(1<<tc)-1;flip=1<<lp;qj,bvs=I[0],mb if b_unit else I[1]
 if(1<<(k+1))>2*ln(qj):
  ae={};gp=ae.get
 else:
  ae=[None]*(1<<(k+1));gp=ae.__getitem__
 for y,dk in zp(qj,bvs):
  key=(((y>>lp)&1)<<k)|(y>>tc);g=gp(key)
  if g is None:
   g=ae[key]=([],[])
  g[0].append(bt[(y&vt)^flip]);g[1].append(dk)
 xr=[(key,g[0],g[1])for key,g in(ae.items()if type(ae)is dict else en(ae))if g is not None];au=(xr,ae);I[2][k]=au;return au
def ej(I,b_unit):
 au=I[4]
 if au is not None:return au
 au=dict.fromkeys(I[0],1.)if b_unit else dict(zp(I[0],I[1]));I[4]=au;return au
gq={}
def ek(A,a):
 fv=[]
 for d in rg(3):
  for i in rg(3):
   for ka in rg(2):
    I=A[d][i][ka]
    if I[0]:
     rk=1 if ka else-1;xt=rk if a%2 else-rk;fv.append((d,i,ka,0 if xt==1 else 1,I))
 return fv
def ne(rl,B,a,l,bx,da,a_prep=True,b_unit=False):
 rm=[0.,0.,0.];fv=gq.get((a,l,bx))
 if fv is None:
  merges=[(a+l-2*k-1,k,l-k)for k in rg(mn(a,l))if a+l-2*k-1<=bx];fv=(a+l<=bx,merges);gq[a,l,bx]=fv
 td,merges=fv;kb=[[],[],[]]
 for rn in rl:
  kb[rn[0]].append(rn)
 if td:
  for d in rg(3):
   if not kb[d]:continue
   kc={}
   for zi,i,ka,fj,ax in kb[d]:
    ay=B[d][fj]
    if not ay[0]:continue
    qk=kc.get(fj)
    if qk is None:
     qk=list(zp(ay[0],mb if b_unit else ay[1]));kc[fj]=qk
    br=da[a+l][i][ka]
    for x,cx in zp(ax[0],ax[1]):
     ad=x<<l
     for y,dk in qk:
      br[ad+y]+=cx*dk
 for L,k,tc in merges:
  for d in rg(3):
   if not kb[d]:continue
   fk={}
   for zi,i,ka,fj,ax in kb[d]:
    ay=B[d][1-fj]
    if not ay[0]:continue
    br=da[L][i][ka]
    if a_prep:
     gr=fk.get(fj)
     if gr is None:
      au=ay[2].get(k)
      if au is None:
       au=jz(ay,l,k,b_unit)
      gr=[(key,list(zp(xu,bvs)))for key,xu,bvs in au[0]];fk[fj]=gr
     db=ax[2].get(k)
     if db is None:
      db=qi(ax,k)
     aget=db.get if type(db)is dict else db.__getitem__
     for key,kd in gr:
      ap=aget(key)
      if ap is None:continue
      for row_,cx in zp(ap[0],ap[1]):
       ad=row_<<tc
       for el,dk in kd:
        br[ad+el]+=cx*dk
    else:
     au=ay[2].get(k)
     if au is None:
      au=jz(ay,l,k,b_unit)
     hu=au[1];nb=(1<<k)-1;nd=fu[k];bget=hu.get if type(hu)is dict else hu.__getitem__
     for x,cx in zp(ax[0],ax[1]):
      key=(((x>>k)&1)<<k)|nd[x&nb];qk=bget(key)
      if qk is None:continue
      ad=(x>>(k+1))<<tc
      for el in qk[0]:
       br[ad+el]+=cx
 for d,i,ka,fj,ax in rl:
  ay=B[d][1-fj]
  if not ay[0]:continue
  if a<l:
   L=l-a
   if L<=bx:
    ro=1 if(1-fj)else-1;xv=(1 if ro==1 else 0)if a%2==0 else(0 if ro==1 else 1);br=da[L][i][xv];im=ax[3]
    if im is None:
     im=[0.]*(1<<a);nf=fu[a]
     for x,cx in zp(ax[0],ax[1]):
      im[nf[x]]+=cx
     ax[3]=im
    te=(1<<L)-1;kd=zp(ay[0],mb)if b_unit else zp(ay[0],ay[1])
    for y,dk in kd:
     cx=im[y>>L]
     if cx:
      br[y&te]+=cx*dk
  elif a>l:
   L=a-l
   if L<=bx:
    br=da[L][i][ka];gp=ej(ay,b_unit).get;xw=fu[l];xx=(1<<l)-1
    for x,cx in zp(ax[0],ax[1]):
     dk=gp(xw[x&xx])
     if dk:
      br[x>>l]+=cx*dk
  else:
   gp=ej(ay,b_unit).get;nf=fu[a];bj=0.
   for x,cx in zp(ax[0],ax[1]):
    dk=gp(nf[x])
    if dk:bj+=cx*dk
   rm[i]+=bj
 return rm
def gs(ez):
 return{L:[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]for L in ez}
def lq(bx):
 da={}
 for L in rg(1,bx+1):
  da[L]=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]
 return da
def de(x,cl):
 return Fr(int(round(x*cl)),cl)
def gt():
 ec={}
 for k,v in(("beta",hg),("chi",chi),("C",C),("D",D),("z",z),("nu",ww),("r",rpar)):
  ec[k]=de(v,10**12)
 ec["tau"]=[de(v,10**12)for v in nx];ec["eps4"]=[de(v,10**12)for v in md];ec["scales"]=[de(v,10**12)for v in scales];b_,ov,xy,D_,z_=ec["beta"],ec["chi"],ec["C"],ec["D"],ec["z"];cq=1-b_;ba=cq-Fr(2,3);u=[cq*xy+ov*(1-xy)/2,None,(cq-ov/2)*D_,None];u[1]=ba+Fr(2,3)*xy-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*xy+Fr(1,3)*D_-u[2]
 def js(k):
  v=[ec["tau"][t]**k*u[t]+(ec["eps4"][t]if k==2 else 0)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 mt,Xc=js(1),js(2);hq=2*(mt[0]+mt[1])/cq-1;al=(Xc[0]+Xc[1])/hq-cq;ar=Xc[2]/hq;w=[]
 for ke in ec["scales"]:
  cl=(2*ke-ke*ke*(cq+al)/cq**2+z_*ke*ec["nu"]/cq**2);assert cl>0;w.append(Fr(math.ceil(Fr(2**58,1)/cl),2**58))
 rr=ec["r"];be=1/(su((1-rr)*rr**i*w[i]for i in rg(9))+w[9]*rr**9);cy=[Fr(0)]+[be*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in rg(1,81)];ju=be*(su(ec["scales"][i]*w[i]*(1-rr)*rr**i for i in rg(9))+ec["scales"][9]*w[9]*rr**9);pu=81*rr/((1+rr)*(2+rr)**2);cp=bb["SPLw"];ot=8;mw=su(cy[1:ot+1]);dl=ov*(1-mw**2);xz=[];io={}
 for i in rg(3):
  bj=Fr(0)
  for n in rg(1,ot+1):
   vu=[]
   for r in rg(1<<n):
    qh=di[n,i][r];H=0
    for k in rg(cj[n]):
     H=2*H+1-((r>>k)&1)
    vu.append(ov-de(cp[qh][n][n][H][H],10**9))
   dn=cy[n]**2*su(vu)/2**(2*n+1);io[i,n]=dn;bj+=dn
  xz.append(bj)
 do=su(xz)/3;vq=[do-xz[i]for i in rg(3)];dj=bb["extra"];gk=bb["fstar"];vv=[flo(v)for v in cy]+[0.]*20;ke=[0.]+[flo(ec["scales"][mn(n,10)-1])for n in rg(1,100)];bf,za,vw,rho_f=flo(ov),flo(z_),flo(ar),flo(cq);tf=mx(ab(v)for v in bz.values());ng=bf+(za+vw*tf+gk)/rho_f**2;R=[0.]*81;ql=[0.]*81;gu=[];fw=0.
 for n in rg(1,61):
  for m in rg(1,61):
   jb=0. if(n<=ot and m<=ot)else bf;oc=mn(n,m);lr=[(.5,n+m,0),(2.**(-1-oc),ab(n-m),1)];lr+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in rg(oc)];ad=vv[n]*vv[m];ok=ke[n]*ke[m]/rho_f**2
   for prob,J,j in lr:
    mult=jb+ok*(za+vw*(bz.get((n,m,j),0.)if n<=15 and m<=15 else 0.)+(dj[n][m][j]if n<=15 and m<=15 else 0.));ho=ad*prob*mult
    if J<=80:
     R[J]+=ho;ql[J]+=ab(ho)
    if J>=1:
     gu.append(ho);fw+=ab(ho)
 ow=flo(be*w[9]*rr**60)*(1+1e-12);gv=ng*2*ow;R_lo=[R[j]-(ql[j]*2e-13+gv+1e-18)for j in rg(81)];R_hi=[R[j]+(ql[j]*2e-13+gv+1e-18)for j in rg(81)];kf=math.fsum(gu);lt=kf-(fw*2e-13+gv);lu=kf+(fw*2e-13+gv);ox=flo(1-b_-dl-do)+lt;vy=flo(1-b_-dl-do)+lu;assert ox>0;hv=math.nextafter(1/vy,-math.inf)*(1-1e-12);hw=math.nextafter(1/ox,math.inf)*(1+1e-12);ya=.5*(hv+hw);kh=[];ki=[]
 for i in rg(3):
  rp=flo(vq[i]);kh.append(math.nextafter((1+(hv if rp>=0 else hw)*rp)/3,-math.inf)*(1-1e-12));ki.append(math.nextafter((1+(hw if rp>=0 else hv)*rp)/3,math.inf)*(1+1e-12))
 yb=[.5*(kh[i]+ki[i])for i in rg(3)];W_lo=[math.nextafter((1-kh[i])*kh[i]+2*hv/9,-math.inf)*(1-1e-12)for i in rg(3)];W_hi=[math.nextafter((1-ki[i])*ki[i]+2*hw/9,math.inf)*(1+1e-12)for i in rg(3)];kg=flo(be*pu);dq=math.nextafter(hv*kg,-math.inf)*(1-1e-12);G_hi=math.nextafter(hw*kg,math.inf)*(1+1e-12);return{"ex":ec,"rho":cq,"a":ba,"s0":hq,"epar":al,"hgeom":ar,"kappa":be,"pi":cy,"abar":ju,"xibar":dl,"Di":xz,"Omega":do,"ci":vq,"disc_by_n":io,"R_mid":R,"R_lo":R_lo,"R_hi":R_hi,"sumR_lo":lt,"sumR_hi":lu,"t_lo":hv,"t_hi":hw,"t_mid":ya,"B_lo":kh,"B_hi":ki,"B_mid":yb,"W_lo":W_lo,"W_hi":W_hi,"G_lo":dq,"G_hi":G_hi,"pi_lo":[math.nextafter(flo(v),-math.inf)*(1-1e-12)for v in cy],"pi_hi":[math.nextafter(flo(v),math.inf)*(1+1e-12)for v in cy],"pi_mid":[flo(v)for v in cy],"fstar":gk}
K=gt();del bz
def vz(n,r):
 oy=cj[n];return r>>(n-oy)if oy else 0
def tg(n,r):
 H=0
 for k in rg(cj[n]):
  H=2*H+1-((r>>k)&1)
 return H
def fx():
 cp=bb["SPLw"];oh=bb["Jt"];bf,a_f=chi,flo(K["a"]);Y={a:[[K["pi_mid"][a]/(3*2**a)]*(1<<a)for _ in rg(3)]for a in rg(1,16)};M={a:[[0.]*(1<<a)for _ in rg(3)]for a in rg(1,16)};em=[0.]*3;gw=[0.]*3;dr=(K["t_hi"]-K["t_lo"])/(2*K["t_mid"]);jk=math.inf;cn=math.inf;fy=[None]+[[[[[[]for _ in rg(2)]for _ in rg(W[n]if n<=8 else 1)]for _ in rg(3)]for _ in rg(3)]for n in rg(1,16)];fz=[None]+[[[[[]for _ in rg(2)]for _ in rg(W[m]if m<=8 else 1)]for _ in rg(3)]for m in rg(1,16)];ld=[None]+[[tg(n,r)for r in rg(1<<n)]if n<=8 else None for n in rg(1,16)];nh=[None]+[[vz(m,r)for r in rg(1<<m)]if m<=8 else None for m in rg(1,16)]
 for n in rg(1,16):
  tb=ld[n];pn=W[n]if n<=8 else 1
  for i in rg(3):
   df=bw[n,i];tm=di[n,i];ga=[fy[n][i][d][p][fp].append for d in rg(3)for p in rg(pn)for fp in rg(2)]
   if tb is not None:
    for r in rg(1<<n):
     ga[(tm[r]*pn+tb[r])*2+(df[r]>0)](bt[r])
   else:
    for r in rg(1<<n):
     ga[tm[r]*2+(df[r]>0)](bt[r])
 for m in rg(1,16):
  to=nh[m];so=W[m]if m<=8 else 1
  for d in rg(3):
   df=bw[m,d];ga=[fz[m][d][q][fp].append for q in rg(so)for fp in rg(2)]
   if to is not None:
    for r in rg(1<<m):
     ga[to[r]*2+(df[r]>0)](bt[r])
   else:
    for r in rg(1<<m):
     ga[df[r]>0](bt[r])
 lv={}
 def oz(m,ds,ca):
  key=(m,ds,ca);au=lv.get(key)
  if au is not None:return au
  qo=K["pi_mid"][m]/(3*2**m);B=[]
  for d in rg(3):
   bl=[]
   for sB in rg(2):
    dg=1-sB if ca==2 else sB
    if ds is None:
     qj=[]
     for q in rg(W[m]if m<=8 else 1):
      qj.extend(fz[m][d][q][dg])
    else:
     qj=fz[m][d][ds][dg]
    bl.append([qj,None,{},qo*ln(qj),None])
   B.append(bl)
  lv[key]=B;return B
 for n in rg(1,15):
  for m in rg(1,16-n):
   hx=n<=8 and m<=8;bq=hx;jb=0. if hx else bf;ez=[L for L in rg(ab(n-m),n+m+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];ni=gs(ez)
   if bq:
    yc,qm=W[n],W[m];f=[[[(bf-cp[d][n][m][p][H]-jb)/2 for H in rg(qm)]for p in rg(yc)]for d in rg(3)];jk=mn(jk,mn(v for d in rg(3)for I in f[d]for v in I));nj=[[[3*K["t_mid"]*(a_f-jb-f[d][p][H])+(3*K["t_mid"]*oh[d][n][m][p][H]if n<=4 and m<=4 else 0.)for H in rg(qm)]for p in rg(yc)]for d in rg(3)];cn=mn(cn,mn(v for d in rg(3)for I in nj[d]for v in I));assert jk>= -1e-15 and cn>=0
    for d in rg(3):
     for p in rg(yc):
      for H in rg(qm):
       for wa,dc in((nj[d][p][H],3*K["t_mid"]*1e-15),(3*K["t_mid"]*f[d][p][H]/2,3*K["t_mid"]*1e-15/2)):
        if wa>0:
         dr=mx(dr,dc/wa)
    qo=K["pi_mid"][n]/(3*2**n)*K["pi_mid"][m]/(3*2**m)
    for ca in rg(3):
     for ds in rg(qm):
      A=ht()
      for d in rg(3):
       for i in rg(3):
        for p in rg(yc):
         wa=nj[d][p][ds]if ca==0 else 3*K["t_mid"]*f[d][p][ds]/2
         if wa==0:continue
         vm=qo*wa
         for dg in rg(2):
          lc=fy[n][i][d][p][dg]
          if not lc:continue
          ka=1-dg if ca==1 else dg;I=A[d][i][ka];I[0].extend(lc);I[1].extend([vm]*ln(lc))
      ip=ne(ek(A,n),oz(m,ds,ca),n,m,15,ni,a_prep=False,b_unit=True)
      for i in rg(3):
       if hx:
        gw[i]+=ip[i]
       else:
        em[i]+=ip[i]
   else:
    aw=3*K["t_mid"]*(a_f-bf);assert aw>=0;qo=K["pi_mid"][n]/(3*2**n)*aw*K["pi_mid"][m]/(3*2**m);A=ht()
    for d in rg(3):
     for i in rg(3):
      for p in rg(W[n]if n<=8 else 1):
       for s in rg(2):
        lc=fy[n][i][d][p][s]
        if not lc:continue
        I=A[d][i][s];I[0].extend(lc);I[1].extend([qo]*ln(lc))
    ip=ne(ek(A,n),oz(m,None,0),n,m,15,ni,a_prep=False,b_unit=True)
    for i in rg(3):em[i]+=ip[i]
   for L in ez:
    for i in rg(3):
     r0,r1=ni[L][i][0],ni[L][i][1];Mi=M[L][i];M[L][i]=[wb+x+y for wb,x,y in zp(Mi,r0,r1)]
 for j in rg(1,16):
  if K["R_mid"][j]==0:continue
  assert K["R_lo"][j]>0;dr=mx(dr,(K["R_hi"][j]-K["R_lo"][j])/(2*K["R_mid"][j]));add=K["t_mid"]*K["R_mid"][j]/(3*2**j)
  for i in rg(3):
   M[j][i]=[wb+add for wb in M[j][i]]
 dr+=1e-9;assert dr<1e-4;return{"Y":Y,"M":M,"delta":dr,"empty_ret":em,"empty_disc":gw,"f_min":jk,"coef0_min":cn}
at=fx();del mb;nk=(0,3,5);pa=[None]*11;pa[0]=[[[0],[0]]for _ in rg(3)]
for gf in rg(1,11):
 jo=[]
 for hm in rg(3):
  rq=[]
  for _s in rg(2):
   _sgn=1 if _s else-1;ef=[0]*(1<<gf);yd=1<<(gf-1)
   for wc in rg(2):
    gg=hm+1+wc
    if gg>=3:gg-=3
    ti=_sgn*(nk[gg]-nk[hm]);_sub=pa[gf-1][gg][1-_s];ye=wc*yd
    for bu,pl in en(_sub):
     ef[ye+bu]=ti+pl
   rq.append(ef)
  jo.append(rq)
 pa[gf]=jo
def dt(L,i,eb):
 eo=L//2;az=L-eo;du=1 if eb>0 else 0;lo_s=du^(eo&1);return(pa[eo][i][du],[pa[az][c][lo_s]for c in rg(3)],[(i+eo+qy[gx])%3 for gx in rg(1<<eo)],az,(1<<az)-1)
def le():
 d=at["delta"];iq=[];ir=[];S=[Fr(0)]*16
 for n in rg(1,16):
  bj=0
  for i in rg(3):
   df=bw[n,i]
   for eb in(-1,1):
    kj,gy,ep,az,lo_mask=dt(n,i,eb);bj+=su(kj[r>>az]+gy[ep[r>>az]][r&lo_mask]for r in rg(1<<n)if df[r]==eb)
  S[n]=Fr(bj,3*2**n);assert S[n]>=0
 for a in rg(1,16):
  for i in rg(3):
   tabs={eb:dt(a,i,eb)for eb in(-1,1)};df=bw[a,i];Mi=at["M"][a][i]
   for r in rg(1<<a):
    kj,gy,ep,az,lo_mask=tabs[df[r]];gx=r>>az;ph=kj[gx]+gy[ep[gx]][r&lo_mask];oy=Mi[r];iq.append(oy*ph*((1-d)if ph>0 else(1+d)));ir.append(oy*ab(ph))
 yf=math.fsum(ir);rs=math.fsum(iq)-yf*1e-12;rt=math.fsum(K["pi_lo"][n]*flo(S[n])for n in rg(1,16));bf,a_f=chi,flo(K["a"]);qp=mn(bb["SPLw"][d][n][m][p][H]for d in rg(3)for n in rg(1,9)for m in rg(1,9)for p in rg(W[n])for H in rg(W[m]));tj=mx(0.,(bf-qp)/2);gz=[]
 for n in rg(1,41):
  for m in rg(1,41):
   if n+m<=15:continue
   jb=0. if(n<=8 and m<=8)else bf;jd=tj if(n<=8 and m<=8)else 0.;aw=a_f-jb-jd
   if aw<=0:continue
   Sn=flo(S[n])if n<=15 else 0.;zl=flo(S[m])if m<=15 else 0.;gz.append(aw*K["pi_lo"][n]*K["pi_lo"][m]*(Sn+zl))
 wd=math.fsum(gz)*K["t_lo"];yg=rs+4*K["t_lo"]/3*rt+wd;return yg,rs,rt,wd
ru,yh,yi,OMIT_DRIFT=le();del bb["SPLw"],bb["Jt"]
def pb(je):
 def im(yj):
  da=[]
  for a in rg(1,16):
   for i in rg(3):
    hy=[0.]*24;rw=[];I=yj[a][i];df=bw[a,i];tm=di[a,i]
    for r,py in en(I):
     oy=py*je
     if oy==0:continue
     eq=1 if df[r]>0 else 0;key=((tm[r]*2+eq)*4+((r>>(a-1))&1)*2+(r&1))
     if not hy[key]:rw.append(key)
     hy[key]+=oy
    for key in rw:
     ag=hy[key];eq=(key>>2)&1;kl=eq if a%2==1 else 1-eq;da.append((i,key>>3,a,eq,(key>>1)&1,kl,key&1,ag))
  return da
 return im(at["M"]),im(at["Y"])
def ha():
 bf,a_f=chi,flo(K["a"]);fa={};fc={};yomit={}
 for N in rg(16,61):
  bj=0.
  for n in rg(1,N):
   m=N-n;jb=0. if(n<=8 and m<=8)else bf;bj+=(a_f-jb)*K["pi_hi"][n]*K["pi_hi"][m]
  fa[N]=K["t_hi"]/3*bj;fc[N]=K["t_hi"]*mx(K["R_hi"][N],0.)/3;yomit[N]=K["pi_hi"][N]/3
 nl={i:{}for i in rg(3)}
 for i in rg(3):
  for n in rg(1,9):
   if 2*n>15:
    nl[i][2*n]=K["t_lo"]*flo(K["disc_by_n"][i,n])/3
 return fa,nl,fc,yomit
def jf():
 tk,trans_Y=pb(1+at["delta"]);tM=[[t for t in tk if t[0]==i]for i in rg(3)];tY=[[t for t in trans_Y if t[0]==i]for i in rg(3)];fa,nl,fc,yomit=ha();qr=[1-K["B_lo"][j]for j in rg(3)];qs=[at["empty_ret"][i]*(1+at["delta"])for i in rg(3)]
 def pend(u,n,eq,jd,kl,nm):
  if n==1 and u!=4 and u//2==eq:
   zb=(u%2+1)+(jd+1);return 0,(4 if zb==3 else eq*2+(zb%3-1))
  fh=n-1+(1 if u!=4 else 0)
  if u!=4 and u//2==eq:
   fh-=1+(1 if u%2!=jd else 0)
  return fh,kl*2+nm
 qt=[pend(u,n,eq,jd,kl,nm)for u in rg(5)for n in rg(16)for eq in rg(2)for jd in rg(2)for kl in rg(2)for nm in rg(2)];tl=[[[0.]*18 for _ in rg(5)]for _ in rg(3)];dv=0.
 for H in rg(18):
  tp=[[0.]*15 for _ in rg(15)];hb=[0.]*15
  for i in rg(3):
   for u in rg(5):
    gb=i*5+u
    for(ii,j,n,eq,jd,kl,nm,ag)in tM[i]:
     fh,u2=qt[((u*16+n)*8+eq*4+jd*2+kl)*2+nm];ds=mx(H-fh,0);er=0 if u2==4 else 1;hb[gb]+=ag*(mx(fh-H,0)+qr[j]*mx(er-ds,0))
     if ds==H:tp[gb][j*5+u2]+=ag
     else:hb[gb]+=ag*tl[j][u2][ds]
    ag=qs[i]
    if ag:
     flush=0 if u==4 else 1;hb[gb]+=ag*qr[i]*mx(flush-H,0);tp[gb][i*5+u]+=ag
    for(ii,j,n,eq,jd,kl,nm,ag)in tY[i]:
     fh,u2=qt[((u*16+n)*8+eq*4+jd*2+kl)*2+nm];er=0 if u2==4 else 1;hb[gb]+=(2*K["t_hi"]/3)*ag*mx(fh+er-H,0)
    for N in rg(16,61):
     ag=fa[N]-nl[i].get(N,0.)+fc[N]
     if ag>0:
      fh=N+1;ds=mx(H-fh,0);hb[gb]+=ag*mx(fh-H,0)
      if ds==H:
       for j in rg(3):tp[gb][j*5+4]+=ag
      else:
       hb[gb]+=ag*mx(tl[j][4][ds]for j in rg(3))
     hb[gb]+=(2*K["t_hi"]/3)*yomit[N]*mx(N+1-H,0)
  eg=mx(su(I)for I in tp);dv=mx(dv,eg);assert eg<.5;qu,_=gi([[(1. if ba==b_ else 0.)-tp[ba][b_]for b_ in rg(15)]for ba in rg(15)],[[v]for v in hb]);qu=[I[0]for I in qu];aj=mx(hb[ba]+su(tp[ba][b_]*qu[b_]for b_ in rg(15))-qu[ba]for ba in rg(15))
  if aj>0:
   qu=[v+aj/(1-eg)for v in qu]
  for i in rg(3):
   for u in rg(5):
    tl[i][u][H]=qu[i*5+u]*(1+1e-9)+1e-15
 G1=[[[0.]*18 for _ in rg(5)]for _ in rg(3)]
 for H in rg(18):
  for i in rg(3):
   for u in rg(5):
    bj=0.
    for(ii,j,n,eq,jd,kl,nm,ag)in tY[i]:
     fh,u2=qt[((u*16+n)*8+eq*4+jd*2+kl)*2+nm];ds=mx(H-fh,0);er=0 if u2==4 else 1;bj+=ag*(mx(fh-H,0)+qr[j]*mx(er-ds,0)+tl[j][u2][ds])
    for N in rg(16,61):
     fh=N+1;ds=mx(H-fh,0);bj+=yomit[N]*(mx(fh-H,0)+mx(tl[j][4][ds]for j in rg(3)))
    G1[i][u][H]=bj*(1+1e-9)+1e-15
 pc=[(((1-K["B_lo"][i])*tl[i][4][17]+2*K["t_hi"]/3*G1[i][4][17])/K["W_lo"][i])*(1+1e-9)+1e-14 for i in rg(3)];return pc,dv
iu,EXCESS_ROWSUM=jf();iv=2.** -ac["prune_offset"]if ac["prune_offset"]else 4e-12;iw=ac["block_tol"];cr=ac["lmax"];bn=ac["e_grade"]
def pd(pe):
 A={};ag={}
 for a in rg(1,16):
  bl=ht();ag[a]=[0.]*3;ma=ag[a]
  for i in rg(3):
   I=pe[a][i];df=bw[a,i];tm=di[a,i];ga=[(bl[d][i][fp][0].append,bl[d][i][fp][1].append)for d in rg(3)for fp in rg(2)]
   for r,v in en(I):
    if v:
     d=tm[r];xapp,vapp=ga[d*2+(df[r]>0)];xapp(bt[r]);vapp(v);ma[d]+=v
  A[a]=ek(bl,a)
 return A,ag
def lw(by):
 return[by[d][0][3]+by[d][1][3]for d in rg(3)]
def tq():
 we=iv;rx=K["t_lo"];zc=at["delta"];km={a:[[v*(1-zc)for v in at["M"][a][i]]for i in rg(3)]for a in rg(1,16)};pf={a:[[v*(1-zc)for v in at["Y"][a][i]]for i in rg(3)]for a in rg(1,16)};kn=[1-K["B_hi"][j]for j in rg(3)];AM,massAM=pd(km);fd={}
 for a in rg(1,16):
  fd[a]=[]
  for i in rg(3):
   ct=1.5*kn[i];fd[a].append([ct*wb+rx*qo for wb,qo in zp(km[a][i],pf[a][i])])
 AP,massAP=pd(fd);del at["M"],at["Y"];bo=0.;hc=0;hz=0;F=[None]*(bn+1);he=[None]*(bn+1);no=[None]*(bn+1)
 for g in rg(1,bn+1):
  bx=cr-1 if g==bn and g>=cr else g;pg=lq(bx);ix=[0.]*3
  if g<=15 and g<=bx:
   wg=2*rx/3
   for i in rg(3):
    df=bw[g,i];tm=di[g,i];bl=pg[g][i];ko=km[g][i];np=pf[g][i]
    for r in rg(1<<g):
     s=1 if df[r]>0 else 0;bl[s][r]+=wg*np[r]+ko[r]*kn[tm[r]]
  for a in rg(1,mn(g,15)+1):
   b=g-a
   if b<1 or F[b]is None:continue
   if any(he[b]):
    for i in rg(3):
     df=bw[a,i];tm=di[a,i];bl=pg[a][i];ko=km[a][i];fe=he[b]
     for r in rg(1<<a):
      s=1 if df[r]>0 else 0;bl[s][r]+=ko[r]*fe[tm[r]]
   for l,by in F[b].items():
    kp=no[b][l];ff=massAM[a][0]*kp[0]+massAM[a][1]*kp[1]+massAM[a][2]*kp[2];hc+=1
    if ff<iw:
     bo+=ff;hz+=1;continue
    ip=ne(AM[a],by,a,l,bx,pg)
    for i in rg(3):ix[i]+=ip[i]
  Fg={};zd={}
  for L in rg(1,bx+1):
   by=[[None,None]for _ in rg(3)];kq=False
   for i in rg(3):
    for s in rg(2):
     I=pg[L][i][s];aq=[bt[r]for r,v in en(I)if v>=we];ao=[I[r]for r in aq];bs=su(ao);bo+=su(I)-bs
     if aq:
      kq=True
     by[i][s]=[aq,ao,{},bs,None]
   if kq:
    Fg[L]=by;zd[L]=lw(by)
  F[g]=Fg;he[g]=ix;no[g]=zd
 del AM,massAM,pg;dx=[0.]*3;dy={}
 for g in rg(1,bn+1):
  for i in rg(3):dx[i]+=he[g][i]
  for L,by in F[g].items():
   if L>=cr:continue
   cm=dy.get(L)
   if cm is None:
    cm=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)];dy[L]=cm
   for d in rg(3):
    for s in rg(2):
     I=by[d][s];arow=cm[d][s]
     for r,v in zp(I[0],I[1]):
      arow[r]+=v
 del F,no;dh={};co={}
 for L,cm in dy.items():
  by=[[None,None]for _ in rg(3)]
  for d in rg(3):
   for s in rg(2):
    I=cm[d][s];aq=[bt[r]for r,v in en(I)if v>=we];ao=[I[r]for r in aq];bs=su(ao);bo+=su(I)-bs;by[d][s]=[aq,ao,{},bs,None]
  dh[L]=by;co[L]=lw(by)
 del dy;Z=lq(cr);pj=[0.]*3
 for a in rg(1,16):
  wg=2*rx/3
  for i in rg(3):
   df=bw[a,i];tm=di[a,i];bl=Z[a][i];ko=km[a][i];np=pf[a][i];ja=kn[i]
   for r in rg(1<<a):
    s=1 if df[r]>0 else 0;bl[s][r]+=1.5*ja*(ko[r]*kn[tm[r]]+wg*np[r])+rx*np[r]*kn[tm[r]]
   if any(dx):
    Prow=fd[a][i]
    for r in rg(1<<a):
     s=1 if df[r]>0 else 0;bl[s][r]+=Prow[r]*dx[tm[r]]
  for l,by in dh.items():
   kp=co[l];ff=(massAP[a][0]*kp[0]+massAP[a][1]*kp[1]+massAP[a][2]*kp[2])/3.;hc+=1
   if a+l>cr:
    bo+=ff;continue
   if ff<iw:
    bo+=ff;hz+=1;continue
   ip=ne(AP[a],by,a,l,cr,Z)
   for i in rg(3):pj[i]+=ip[i]
  del AP[a],km[a],pf[a],fd[a];nq=cr-a
  if nq in dh:
   kp=co.pop(nq);del dh[nq]
   for a2 in rg(a+1,16):
    bo+=(massAP[a2][0]*kp[0]+massAP[a2][1]*kp[1]+massAP[a2][2]*kp[2])/3.;hc+=1
 del km,pf,fd,AP,massAP,dh,co;ct=[2/(3*K["W_hi"][i])*(1-1e-9)for i in rg(3)];nr=[pj[i]*ct[i]for i in rg(3)];es={};bc={};lx=[0.]*3
 for L in rg(1,cr+1):
  for i in rg(3):
   tol=5e-14/ct[i]
   for du in rg(2):
    I=Z[L][i][du];aq=[bt[r]for r,v in en(I)if v>=tol];ao=[I[r]for r in aq];es[L,i,du]=(aq,ao);ly=su(I);qv=(ly-su(ao))*ct[i];bc[i,L]=bc.get((i,L),0.)+qv;lx[i]+=ly*ct[i]
  del Z[L]
 return(nr,ct,bo,hc,hz,es,bc,lx)
(bg,FAC,tr,wh,ts,ks,pk,tt)=tq();del bw,di,fu,bt
def lf(i,Lcap=90):
 ry=10*Lcap+1;el=5*Lcap;fl=[2.**(-303/8)];pow8=[2.**(k/8)for k in rg(-2100,1)];from operator import mul as _mul
 for eb in(1,-1):
  gb=[[0.]*ry for _ in rg(3)];gb[i][el]=1.
  for L in rg(1,Lcap+1):
   wi=eb if(L-1)%2==0 else-eb;ze=[[0.]*ry for _ in rg(3)];wk=el-5*(L-1);gx=el+5*(L-1)+1
   for c in rg(3):
    I=gb[c];sa=I[wk:gx]
    if not any(sa):continue
    for inc in(1,2):
     nc=(c+inc)%3;dphi=wi*(nk[nc]-nk[c]);wl=ze[nc];sd=wk+dphi;wl[sd:sd+ln(sa)]=[x+y for x,y in zp(wl[sd:sd+ln(sa)],sa)]
   gb=ze;ad= -17*mx(L-17,0)-303;wk=el-5*L;gx=el+5*L+1;tu=pow8[wk-el+ad+2100:gx-el+ad+2100]
   for c in rg(3):
    fl.append(su(map(_mul,gb[c][wk:gx],tu)))
 rate=1.+(5.-17)/8;yk=2.**(1+(Lcap+1)+(5*(Lcap+1)-17*(Lcap+1-17)-303)/8);ps=yk/(1-2.**rate);return(math.fsum(fl)+ps)*(1+1e-12)+1e-18
def wo():
 bh=[0.]*3;jl=[0.]*3;et=[0.]*3;wp=[0]*3;bc=pk;ku={};dz=[0.]*3;hf=[bg[i]+tt[i]for i in rg(3)];log2=math.log2;wq=[2.**((v-303)/8)for v in rg(-100,101)]
 for(i,L),qv in bc.items():et[i]+=qv
 for L in rg(1,cr+1):
  Lq=mx(L-17,0);ku[L]=5*L-17*Lq
  for i in rg(3):
   ct=FAC[i]
   for du,eb in en((-1,1)):
    kj,gy,ep,az,lo_mask=dt(L,i,eb);ia=ks[L,i,du];wp[i]+=ln(ia[0]);iy=[];sp=0.;eu=0.;lz= -1;wr=0;ws=None
    for r,uv in zp(ia[0],ia[1]):
     p=uv*ct;gx=r>>az
     if gx!=lz:
      lz=gx;wr=kj[gx];ws=gy[ep[gx]]
     v=wr+ws[r&lo_mask]-17*Lq;b_=wq[v+100]
     if p>b_:
      wu= -log2(p)+v/8;eu+=p-b_
     else:
      wu=303/8
     iy.append(p*wu);sp+=p
    bh[i]+=math.fsum(iy);jl[i]+=52.2*sp;dz[i]+=eu
 for(i,L),qv in bc.items():
  bh[i]+=qv*(-math.log2(5e-14)+ku[L]/8);jl[i]+=qv*(ab(math.log2(5e-14))+ab(ku[L])/8);dz[i]+=qv
 b0=2.**(-303/8)
 for i in rg(3):
  jw=mx(bg[i],b0);wu= -math.log2(jw);bh[i]+=bg[i]*wu;jl[i]+=ab(bg[i]*wu);dz[i]+=mx(bg[i]-b0,0.)
 jg=[bh[i]+jl[i]*1e-12+1e-13 for i in rg(3)];nt=[1-hf[i]+1e-12 for i in rg(3)];assert all(0<v<.1 for v in nt),nt;Zi=[];se=[]
 for i in rg(3):
  sb=lf(i);se.append(sb);Zi.append(sb+dz[i]*(1+1e-12)+1e-15)
 kv=[1+jg[i]+303*nt[i]/8+17*iu[i]/8+math.log2(Zi[i])+1e-12 for i in rg(3)];assert all(v>0 for v in kv);h=.5*(su(K["W_hi"][i]*kv[i]for i in rg(3))-ru/8)+1e-12;return{"h":h,"inside":kv,"sum_phat_c":bh,"d":nt,"Zi":Zi,"sum_b":se,"total_mass":hf,"dropped_mass":et,"kept":wp}
CH=wo()
def main():
 m=bb["margins"];wv=ac["floors"];eps={"pair_det":1e-15,"Qf":1e-13,"pole_min":2e-9,"min_pivot":1e-11,"minclass":1e-13,"R_mult":1e-13}
 for k in m:
  assert m[k]>wv.get(k,0.)+eps.get(k,1e-12),(k,m[k])
 assert bb["exact_special"]>Fr(7,20000000);assert bb["exact_maxdelta"]>Fr(7,10000000);assert bb["resid"]<1e-11,bb["resid"];assert K["abar"]-K["ex"]["nu"]>Fr(2,10**9);assert at["delta"]<3.6e-9,at["delta"];dq,h=K["G_lo"],CH["h"];nv=h/dq;ah=Fr(ac["gamma_num"],ac["gamma_den"]);ib=Fr(ac["c_num"],ac["c_den"]);sf=Fr(1,10**8);nw=Fr(h)+sf;assert Fr(dq)>Fr(19388391,5000000),dq;assert nw<Fr(17403009,5000000),h;assert nw<ah*Fr(dq),h;assert nv<flo(ah),nv;assert(3*ib)**2*ah<1;pr("c_claim =",flo(ib),"= %d/%d"%(ac["c_num"],ac["c_den"]),"gamma_claim =",flo(ah),"(3c)^2*gamma =",flo((3*ib)**2*ah));pr("G_lo = %.12f  G_hi = %.12f  G_float = %.12f"%(dq,K["G_hi"],bb["G"]));pr("h_rigorous = %.12f  gamma = %.12f  margin = %.3e"%(h,nv,flo(ah)*dq-h));pr("eps_h = %.3e  h_hi = %.12f  " "gamma*G_lo-h_hi = %.3e  exact_special_f = %.9e  " "exact_maxDelta = %.9e"%(flo(sf),flo(nw),flo(ah*Fr(dq)-nw),flo(bb["exact_special"]),flo(bb["exact_maxdelta"])));pr("t in [%.12f, %.12f]  sumR in [%.12f, %.12f]"%(K["t_lo"],K["t_hi"],K["sumR_lo"],K["sumR_hi"]));pr("B_mid =",["%.9f"%v for v in K["B_mid"]]," W_hi =",["%.9f"%v for v in K["W_hi"]]);pr("drift_lo = %.9f (phi_M %.9f phi_Y %.9f omit %.3e)"%(ru,yh,yi,OMIT_DRIFT));pr("e_pending =",["%.6e"%v for v in iu]," excess_rowsum = %.6f"%EXCESS_ROWSUM);pr("d =",["%.6e"%v for v in CH["d"]]," Zi-1 =",["%.3e"%(v-1)for v in CH["Zi"]]);pr("coef_delta = %.3e  f_min = %.3e  coef0_min = %.6f"%(at["delta"],at["f_min"],at["coef0_min"]));pr("dropped_mass_bound = %.3e  blocks = %d skipped = %d"%(tr,wh,ts));pr("prune_offset = %s entry tol = %.3e E = %d Lmax = %d"%(ac["prune_offset"],iv,bn,cr));pr("frame_err = %.3e %.3e  resid = %.3e"%(xb,ERR34,bb["resid"]));pr("pole_margins =",["%.6e"%v for v in bb["pole"]]);pr("i7_credit =",["%.6e"%v for v in bb["i7_credit"][:7]]," dstar = %.6e"%bb["dstar"])
 for k in sorted(m):
  pr("margin %-14s %.9e"%(k,m[k]))
 pr("abar = %.12f  nu = %.12f"%(flo(K["abar"]),ww));pr("ALL CHECKS PASSED  elapsed = %.2fs"%(time.time()-T0))
if __name__=="__main__":
 main()
