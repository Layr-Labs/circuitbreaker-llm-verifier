# certify.py: stdlib-only verifier; see proof.md/geometry.md/walks.md.
import base64,gc,math,struct,time,zlib;gc.disable();from fractions import Fraction as Fr;rg=range;en=enumerate;flo=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip
T0=time.time();py={'arc0':'c-jGW0*U>0a|i3>F)9sx06cv9XXm+n05ggy?I`MBj(I~Ya7+>RJzy&kx*M}E0|Tgi058^L)-~%en)=Xr!Unc1pARDjMJWg=L<z7(jcq{)Rz+@o0RB(<27LhTuP4F{Sy)yY*DkSr07=AP&=AH+uW&~cpEDOU4SfJ`Q4bJ4>wN$>7CokJNH4`G@lPo(i8|PG4?%ZMlRel?P#0W21V<_UIFN8#OIw(H^*4n#y=+@Ap(;dJzA$SkV0{2YdMn&JGfVXv&OAa*xb`T605DiE`-1>hqE(w79V|{fcmrQLNGi{3@+416el*f0#xwbS05nYwE?I{)4*joth(s1@hkXD-t7*VvC0GAu5FQZwwmUWgcKLHFKx?BfAV$hI$0aK;?|j8IVGVs*DmEki;CT;ArDy|r<4h1{$~<8&Qa=r1BUiU)T`E)g6hBQgP(Jw*qdMh9Izuot*G73n9yxeLrzYY@S6&f9KE6S6|9fV?nR82fws%WYP;l&c5KyRb$Yd62{jT>Z;q~u9do;~C0})I-1VM*Fr8WaY5ksOsTR3|n-%&w2s6p|*XLD(L8^5}9r+apHFH@^<#dqpaEpe7PsX>b`0AhD%OIKDYNcY!#!YEcfMsX!MRYL4c>@uoDPfW8X?@jr4ff_C`D}w;I0eMz$khzF?aBx$6L{y1rWqklrK4}(FTxte%&QZ5%CUrzp=4LpU&NH6gQhfmbd^`nk>N%rAeoY@CbVL_TW-vBPCv~qEoh#~;<+GxAL2WLy;dq8^j(UVx1!nDgGga+pl~UqrHgh^tD`}Z?jV$3mdcr)cgl4;$5~*1Jjs','c12':'c-mtK`@jDGg8$1IlK!1wi2bk2xZz&_qx*k0Mw@@%{{{Se_dg#<Zf1~U2xVkvjA7(wbYPhOe=1N6C<j!V!8nWI3`5YrEsXyEzyEvp@6W$7pm_AZfd5&HLW~>!?`7a;sDY?uYysk||B?Uxf%pvXfT{!FH~_{50BTrKr~','c34':'c-mtz|FeO`{QpcA^S@JA%zvK*(qDo69EMK}N`L<{2(g$mYp|HZAoE@ri_wC`<X;ctBo_03`<O2<8UFwG|KY#oe|s6WGgL8LW-R-s%$V|@_y2h&!`~+v5C1*&kL&lzKR$na{vG}^@qhcj$$#JfSNs3ye+-N4zqc%W%-Sp}48B0K<bfv30r7q&1x7Wdl>Y`SYK+UEcJE;^XSxox--J1ysfTgJ-`Rh(nXdogW&RApK-cqud;r1B$9|vu8$t*J0MW#Biv','cc':'c-nPX30O|q8^8O#=QU<z8|x@pTZj>&h$2Lmu{5&(EeY)um32%bOEg3(TazW#$QCJ-Eo8|S$(WH6vbKHqTkidT_kQ<NS)S*8?sM*Y&w0<go%j9SqazPh-%76@oub|}U7Q>wT3hiR?$x;qG~eH>vb9prvQ_W$$BHcRH?dU{mZ(ofsfrqjL!V$T`KoIx$)$IIPyLLjt`%Q0$r_Q42-BH6)^t88^!rEiu93|5Gkg_2%XHqot5tV|-tJo0a+&FG_$0i)Bh<{)G`JyXO2~>w<dNn=OHXaeBX!HW{3=Vs9Lyq1tvM^Ao@9j;nQAA@&(+>;sct!!5ALPN&omdanrj}P*7ZL_H|$Q8`KyLJ*Sws_XC?BTMgzY?PyBvUKCxOeS%bwktcnGu-(KP6bxmw@Eq$Lq=AnAjSebV8C;q6FCiJ+b)sZjF6#v{H<n{WB`5$V&WC}}P34ZeoW42}~TNBLmeZcg7NN#l_xBZ4M58!<c5>@wz^qG)g0SV(2_x{q88tP;e(gt`J@b?1W*36rGcvxTFtu@*5JK`;Zea|7`J7vk}snpm(^_J)demB^`>zVf!>O@ca#5t<copM-6J~GAL-q6?-YQ{|hK1EOT#yj-N!Rl*s)i3^sX@-dZd~cA$TsKiC-K5WZ)9ear`YW<L94l+8>ApuZdZ)ZFl@5GK2f3(^XRGgx!ZeilBtfy%bP$ubT9cJaCV3Nm;z`SC^bT+8##OeN4Lh~eFozpFlyjcO9Y4<PE&#XrC{#%X?u8jwhNH*jpmNg_)wT=K)5$Paw93#iSsN6Np3XKk@R0+7`U0r7$mE71KLD@yd^qrCGRZOWXiwU``Z7%5mx{tZi)py@G;x(w@|hyZf4EX{wU-&?*%iG=L@#3MEzxhf-x>UEAmFT#nGAC#!qiHz?u@%W=W{tCyt`)i0@x4^dzKsK;7_jLmzDsZAd$hMp$oyODWfW29g`HkUWceI^86HJcOExc%oo@a6M9n3Lt)={5OqlYbeK5%lE~{)Pt=Ix;4+i#x{U4neXXc<i@=|TAX7Bc5jh{$KKX%c+mwm1rgg(~Ef6O7X@@vz?H?E<5Q%q*NE02_LI(_<l#V5u1HWHSY@<Ewlv&V(g#iiZw@c_aZ^$Jy)=&F)0kP#2vv(uY=`y{l7Z!g_J7l)jUS$wSF1t*wJEE;D(h9kFsy&w2UJ>Y2#Ex<W(;66%hSt5W6}ZF=dBo}RcH+mXP-Yh{^Cp=UMUT%xzsI57<x1#F7NP%&0o_K`^TDSIMv{vEgW@1)4-B$JkHW#<7lLf0i15kiX)!7ZLBS=pS@em%%#FJIF&K<7tqphg<+AdJp+^aH>jU;Q*fZ$d1>_YdX|+(lR~+!WAzum*d1N^me&uWO{UP8K_*+B31?lxKm27wdEJ=cZ`v&I#A1l*H{g|HdGZwyBGZv$SpQx5|fb@b0MHEvuh$%cIrC-1$=&%mVw#oe8fe8Vw3-mq#y_>+)LFm~}!0(jA1~h}Ydkj92UdOd#?mJR}+tv3DX^;L+k8!0s98|yUp?x?-=(t+@{4D%+7!sRcuPN+OG4VK?C>w@9J&6<dVfIOwvq^DO;9bDF!HlMoOy7J6XbY2903Rw@wD>6NnNLsZLhcWNp)Zu!MV~Ob;;>Ag`DeRPy@WdC4WlO-(!;naPI`K;f%#F)&F0MXnG9D&FZPu9%`eMelMMoiLm5QW$FD`<JS>VZz8WMaOETlKU};a3>x*7&G-@J!rS|_uFRrE!n$Rj6JghtRbdAt)1AVnE()XIW3Dd1Bbazk|E?EP9Es%{nx9A)!R72eFbv8<doqt0_npC^CW*hk_us)Z*+nHR}j~3q3w@%?PC-H$zv|haSe`Dx_Z>YBewC63g8LXfx6U`Sw&;SV9$b=*^zAC(;6M?%k|2i_izJUe4@Y_2GSOJ@zVd@&-=Sz02-v+;zN_wu(f~aBAUcnZ0aZCDv57GW9J-Pz7^TZ!+z{JatqSrr3(r|Q}+Oqa}q!K=P#+b1(>Ak9_Pv(3gJu_e_({mtwYbPD@2epUB!z=L}5%~JmcygvX=ohMw7vHoUX2LQ*-BiDuC(NDC{@6=hS;KK#vDvX=tJg}xf3(3cOw4*|cvU%hX?@~IRVDUjEqS{kp;hWI^Djj;T!lSaLG>;sTeVl1!Fh~dC|<CUu-l~z*@azI>c2MCRGVUkck|Hp->hvr9rMZ&{#&GcN^7Z2x5C}lVpRp&$XLqaveFT*meBJjD!s3{6U7xWX5+OU)#UL16!fwuTzgFEQ!J53F+Vb$z3A;vwY^=)^V^M$AexBUX&BQ*El8)Agj+MB$6z}6f_7jv8LgBK{K73vtt2Y_>H#^zl^9t>^j$@#*fCf+#N_G{qS3u#)^wN>8V_d}H&PU;F@3G56EZIQ9USVU+i!tBc4p0#jt|3kgKMn#HUooIbtfYmFD`o~H*vej*`UloRuiKn`A8QSoq(=9L+P4&`QWe^>>XjGg;XS;Y_4}AzEx~LHSU6*q_FVAPalM9A*@Ghe)$RBuM3wQ$YtB}0Uh|E%LMpS*Ro9PmMvO4ApAKZFQb^F;Jc4F-<>}hgXZjm(^4pj^hRQTMmhDnPiUvOkTH>DkP0>MM{RE@n|gPZDs!6*a%T&^@Bq5zpybBHpSfQ4O6<f6?8JB~bQtATf_kh%mRw!6i3ww<do#EuKk(VRVOA-WZ<ZlSYdSPgS^mxs+xLO;_(0jla}!r_)3?`KK0clb&E<NTvafM2+5>NQn;cxqj(w)6F{~eBa|IiE1{+&%6^FWWzXZULE&3xydi13)U6q?%4)UGC4e5thE(cXIQ_xPyw|3)MtFu_2RLpU1Jt4M5+|X0{+>nGUXhj#?RARle2rawM_8moRdcvjIgPRHPluYu%853dDIr$XF8%61>>ml%|kYcww-&hS2VBT6-WDeun>iOd9AzzF5HybX}T!FLG>o5&P!wsCr>#Fa6o=b)^c(ef(m;JTul0Xy}_y<=!9`VuW&&Md)10_$FfB}D)dwf6`9M7IfgpdHejp&s~W*$(mqSK#bXH)Qs1b($qV4O@+EVv;ocRdXp8lk9zD7Fk8>j_J$B!RETa(NlLl3AR&4-;dhpG?oOCGxf))oE0;MN@T4lh%X$ejdpkrVk&Wqwk<m@6q83xw)qjo1>_pBzDOI*6KfY+HH36dKpP3b9YX1&(@+oZ*@zLh#SAB_Q!!s3holD&2dHTZBbKOO=`Zz^E^?Gh=;+HSqI9p7&Z8S=5jDsDoVuu9BR-7c1}L?u8<w{lpSLU^8+QZH_ExJGiZ1t)WMdBwx(xI7QNRp_xb{_@7GhQMW-m245n=_rt2K0NMH^>lOrB)bcMd!ZzmEXsab_choQM{;1dP`w`Am54ohx>56hOBuu%ia^FK&GP1miy5@?Bb)_*m4cq91eaa032k>Zr*uBXL&!Pl&A-)DkO(EA?gqSUfJvBm}+Q%{<tZ6_m6*bDq$hTeoumr5Hc{1oFe85YGr&}zdjZ12lVfjb>G1Y6mIQC*i$!BlpF3;Y*u5RMg%!(tzDlh1MEKT8t*k7NQGzX0Ze1n~6yZUrzs9sI}3ZBaih3Va)Y&v)#rmQ3Q0jHgJgh{lS8*@jby>Lk)!X>jPR1$r7mANZF(6v!MM!ED@IuUbmRZevFkb6YOf@}tWn<^PxmEBz$=9PtPZFCaYc(3#atn||~^;dtv1{h`42mVPZ937?RXkqmvjR3e9Mb^5#ENS4Bivbvp};qs}9-<bY=7;7i|Krx>FK?qH%Bhy{4urfx=(P6dhG(AE{G@MhT0?DZ267U1+V?256*ATWeQub=_lxZ-6x)sM*_Q6;B<HxVyNu~Jn(a_MmzL(_VygG#J_A4q3Lys!KzYF+Q)P;E{zp<=|Jb!CpEtm=211bSjyY+nfaU!j|!I+FAV+Y`N;rNkC{J16VG_GpYpZuCg;d*-w!D;R`p-pyZGCFEXLaU*Y*9_yE{;GZ#p|bW;{}87+ZoypkgLwz2xoYa#3dCLn)l9JkE&4UVyS^tcnh93b!o=nH&4WTacVSnI@PnuxP$iZ`3Z*IdjWf8@CLz;7=sim?cN7!-#Aa87b4_)r8+4I**!w*~RH-l=gx*L99wrX@TPXZnmvT_IO~BiB#DhYy#JAco4}&XoY5Bwzebj=1_cf5vxdZ-F3$1x41?RNcKnSbrO_=b9kQV+~wh$A-mEv6S7#>*E*5uEog)imO=W*`W5IAtUT?&6-9@uPpe>sA7W2;-Zs`@@4n$&2HUFGxR`ReuR!jJ0vN_p4XKG4*h#J9ep?rsoTe-tNIVOaz4-VZh5?ZtU3MCVB60?pE9hRMwEf5bctFLEFj<j^An1al16tRTxZ*q}h|IBU#d3TBx~UF=AmbvDdrM~q=Hd(1hWxYUaICxgy;C$yeMxLn0Myu!L=YD1@EZFY#&zT~q=^0lY3q^}+GdOha6o>*wfycU`CJ@}L~?BTzPvDf!vchl;b|KJ^w@1wjnJ`Man!wF(&e?gOjU!ASsga$ui^WW87h*yoog(u2ugUZ^4FpqwE`ZFgpp)<bq>q;M8%*?`}PcP`>ZFGL_=a*WmBEGepX*`29HLu6F;9yuU{U@$h3A@IWEO8L3_prJ9xz>}o4vkRg6g|NR3mCfr=EuRTYBumXd%*#@cjPK>OWCrx1&q5U_0X_AWZE&&#e;q}R|tE9IXe;`PH;pS_uURuIv&081C^Jaxa+OBG+WlSn$1c^$zGhUSSdk71}wS2g@<w86Up2og7Zu)Ruoq4CLWq;y`N(jb=bKya{6X+*nWc{;+1n^Dn+nY$d45apU$M}GgklqzMRV5Mtg4N)-L6CbmKm1)P=jmohP;473zf_2=xo?ypvdB4=l0;p1%PvvQ<QNcMyNPO0@MQ(-$#svKa3i`44wFbtsP>afVy<kqZdsM3H;Kisb@6XRGl7u!LIeThEita*<BCGz0qyat)Nres&3p*=oGRIP|HyA~?%cl6CP9S>XOHOoev&!PHQtsB)dr)w}i3RFE|+aYX$rQL8Ro(xZBpmKo+>CIgx@3_0GX7TD7j>$sXK?v_sB&+$j;&ZxP-y|QL{_GCI8m-tHrw8_MPlxp*NNZeP%@^^vBqgMB4+^(Zv?;&$VNfg-~?fn_G%Rr19Gs%Q;G@$M{l=&KMUoR!kHcz?H$B><@*(S?m!z1hcP|I)y?L{ytu|8jRh^Ghv9qaTL#ly5~7sAs{FxBDHB3aHKYc`YYg)>-3x_Sd=zMX5LFPn{lXUW?;$$fU*)Pv~lCYUw@re-Q_3(G}eap2z?_|4$m2Ns?&v=Xk+9kt11`i4>qbC^c9XuqA&1EEB8_s_3`K1DFv1BO49vt19X4%R8H2AvJJ3U6Unuwl$>Eo2&-(H+%bxn2e#@dhG=-QPOhC}kAP%KL)vFUuc^Zsef2`*IxjOSdlk8n$V<bewIhs0;U{DEtv3-%8D7C-&uLZZvlDI+)FHY58=}7u{Sw!hS69zevo8-qJIwsdBp#N78o(Gv*xA#|Pg^Ge=ypb?sT-F8VHv=U8wpJh+QDxl0yE7>tB;#gNO(QEWU~a0XVK{PZs=drS_u|4FHjZ*`FIfUJh=LGbBGzpNoW|E5(*v?dup=!bV(OU4S^p^<Pm9AeJsZJ`!r8O<>wikKlvbe_Meje_doC!_&uUe-ZG%fRm=a60Jk&tOFiai4NV^xIMR)*bk9Gkmsw!t7e%`s4pe$d`xO>PDTJb>L0JKqa@gR~eO&_>6lN(|jspx0i}vgzrknXLrE=nuZ65{2!$oAe8','codes':'c-p;>KTE?<0K^l|zVx-RiD|1zUrF*x;I&Cx6^GgqDMW+}{sB>x;G$hb5L~2_gWys`MJj@mAE2Ax#Bbwh>IV=U^tL;=`*D)==aPSjW$8clJ7kw9dPKH#l+g!Ftu7v^2V`gA27bE$hHG7&6X(_2&>vc$G`jK7eK_0K_V58s{)AJ2)$n+J1;?5710PE52&=pk_A+!0ly?SNXjJDhCD@$6YJzQ~tce3=DzZm6OKpO(iX9b}A%KQeO7td*q$1Byg5oHz0K+@LW)Z;)Fh~sXdLmA-9C7jX6dSF`&t4eun9~vTTtLCormGxI*V0qAhv!A@G9KT*UwP;+>`qwANI$}H!BoiGB6WoI!V0MQO~`5WTCns5t3fLI','dirF':'c-s5_<Lqq)zI0gz3F80|{{LEt`Tv)UMgRZqn#aJfWiA8nvl$GGIwu%}bRuB*|KEokaK3nc1OT<W7&-','dw':'c-mudTej%`&d4|hAkBcrM#nHY5KV7P$bHD_2Eu)~?8fCzT4DfS4hWP','flip':'c-n<hyKTcT5Pc*Cg$9I(rGgaU2rOK<G6YZIlJNu?fp#)LvJru_8NwsDRAt06De-8~$t!sOdv^zZY#<xJLKs!=_ugYf4Ks?JRULQ(?c0resgAEeBjAlhJ;1RwxYzjlM!>}fTw+VSM^6U|H9kFVP@x3Ju7Z&i9U>fep#p^o15He^K+kDIl<O#;ukX_tgmT0~sMD)p?hYbmxHj)7@i?ioatz6C?#7*%)Kz(9{E2j@w24Q-NiWKZ-Bp<&T~?b}{cKW3kN+X>@bs2U$b~3ZA6T6xwl0nTX2`B+sll=(&cxKGHtSAEtIm?ZiP4`be?)e7ase!|KfQ&`2nK3s^9#0zCvy','fs':'c-s5>{~r)C{s#hv|Nj{oKqLc@gn<8G7K{fI!wSF#;F0<du>xY`|NqExFcP8&p>O)t*sBMN6jZLZ7n#4}=M!kRcy*OWX2~{o8TS3IJUg>qvCEmhTgl~Txjuj+DsFR;BipN3fjAjI%OdvN+N0s@(Oo-x>=+rn<v;xY$N0BMqt7QicM50BjCFw=0rQqtn=pwOaXkM1kLl<CuWx?<-No`#{2!<I@9*Le!2kE{UvY7Pe=py1h>P?5c=6)PcUA$Y9AC)(8~dc{<zx2FtI2#|W%^{^zXu0bG%9F%H741v7q(w=KjD1PL>Uhy<_|g+UDmAZ$0j^T7q|SQ#4K@E$<i+Sty6;MCTEwv;O^NQAI_-~e7V`PU~g^A9O-*Pt8|=71^!g$CTnckdDk=IdqK|<&8EZaPPiH|x>_%Fg#gvWvg@v{ckU(5N^y0)o%rCvvS+?`pmGnkajyzoET_<YZt@GZp8t!KC;RkB-|LWK+u9)}vs<y3S7cf<^TdVons|fl9v?h;Snd1<iGs*Hz9#Nc(~nENB#nQ>xVb15J=^#tFiA^ER5?u|$bDj;qiDa9$)q1oe=p`Zv^`XX{o|dq*9De+l7*iv&aFv&c`<S6szeCzjh*!(G4bFRpLHh_6JxdJ%n_42dJrmC0suK?08I','psi':'c-muNfC4^Qor1|r85o|d$h2axpT;mRui+h|EE51)aR;6','pulse':'c-mc$dpuML6vyX2=26Ue%&TF>Bbh=Xl(N}sdWd}5QlBWRRaRvaEww75JVK--de|*O9-B55i7k&x?}re><WWc_Gc@ClJ9qBAJMAC)$NqE9`F_tI=Xa24)|75D`k3u!rRju9YGmEjNeYau^mUFv)yFpDD95M%?c?JJigk$vMhXQClOi3LZKP1bFhNkc6JJ4+RI5=GFrcc{R5~5Q2^_+|0l;A31WAE$yca}uOdLlL3JK|S#Q%^O0uYS>1Q8g80^vA8kdhud+t))wVzCJq&>x|~Agn_vlau&}lQGkLbOfgGyQLfqww3j;HJC=uV<VFq2<<j^QL7OeZEDbJhH4UJ8B?b|S_)N&exkwFbPUBnfCAt+zySyyhT|Ye0tC?D)%)I_AZ0xo4FGHH+5~)r3ep++_dpyNlhaHQ0-`fOkRWvc@L5fR5Q6-Vfe|$oMo7KT=Lf$DfFQLfKF%0K7b1dTgs!EI=}Z9BP_8wBD2##GLZw{JoZjzXHZGU*nRFxU6Q;#@d=<?Y9mX+?!;!0uDU+}kMIngBAWSiYsYSIgOs5lsDTo+i+Hb%hNs_9u)BqsJWGcsW1PKACNDaaei#0Z?UxE-xvJ^N$K{V5*g8&FY07>c$aFQ~iHZah~)C<79DVN>v^t{$caWJHE$ND}mdDL##8@}@Q+#{uT<!{eSYFTwjJx;+DA?(%b*JNweyB^28TC9#!A1ElovZ8Z7os}v4Ji{%aq-);I@fLB%RI=2vEEm@8IQRG<KULbCtvzXF4yHECXI_*gN{Y*lzx2PCP*#^jJAA*Ys<a}o#33!Ytekl=qP-yXi_ntSn10<|C<+J=`POD{2>c<i$1#`vep|4B_o1D$#-QecO6qe&YMUZG*s<i{${FPjE8R|RjZ$B0P3Rqt*fMV<d#CWvX_EdHh}*EyJ`X8TnNi|)MfgbPS1A|PF54>{?uyAR>i`4Xd=lLD{@Apm66>x%-6+~s+;Biz@80Tj>Wt&k$~1TTe$ng~@8&IbzT=muOFs9d&T~P~ZBX8@uBY!_PS+``{KB2y4b)2)6HQc|*}fk3iQ|!*_*vj?KaKqBgWO-%rJ#v}GKkj6X)toFw>!F+J^ImbU9cOCEHx+<Z4B_1MJu?@q2?irPPbSK95cBog@v4I=jD<BwXAt#Vo-~9!)f*Y_V|R@ia+wZU$Krmmd3wZHe))tZL(1=^F4c_rpgEiHyWidx?P66mTu}Cm7Qj1><eKsN5cEXR@XCP(vGa$QLHt1V^g%>t8Z2)?M0X(;>5GpPOdJqnFEK8-Zfj?c}Wuf>?zOiEOP{eRP>PE{oYlw{_VD<lBm}+lFv%7JzE^xzwgey)I`s`*5K+XJH&ZZDE@MNRqTMO>F5EUone_NPu69X9J8u#jm<t6tGs2(9N#o&9@gSQbdvrNHi5@}qtdQcT!xihDL?n!U0?0-n(G|pKewa0TP8`cmE=WUtMmL)l735?%Civq59`DgOZfe(!)?PJc8p~t@!Y*3_uP!f!S*H#Ldw?;CLauYdO7DKk#qQQm_=nwY|?XdkB37?^+QMQQRt@_4+yeyiTV4(hLa8#@~F=g8+P|TdOMN8><BoRB?|7f%X}j$H#7+<Y7Kl)yJh&w3u?YKD|6)h=0g5dg{|q>;E8!Ni$iDTho@&AzkOZ_jqs7UzOEIC59v8^4+=%onj`P$9kv@++N|GwyUnV0Yp!#V6x$Yk)r!?y`8YcCW`SGD6En#&ZQt@1|C?dbf`(PDeW{JdU1FLBQ@0dej<yh6DBIkAj|(nMioDXe72H+d#(8TV^pf=O+%Eq9oS$FYv59c0Q_QyLznbG7&E`*p@)X*(E9}sy<bCHgMFNvq?Y=v6@^92k-AbMuvcD<lns~LA$N?JDzZV2t7iNXkD=RDCIc3-^`Iz=y@Sa6pcP?Iyg(8K;1#9L$k^XADV*ZIk17h=*=EIxCO=&?f{!7zqGK0!z9^&x+0c`UF5d','ray':'c-jG90iga2QveO%H4D`_4rrtfO?M6@aq_`1@`_IkmctB}O$_?!4E*{HCm0P+Y4Adg@FCX?>y!=eY7T#N4uMS#-OcWM(DC1%{Baiy(<ltgNDR){4Et9K`N{BB3HIwE34NFi@+ka;qxZZh1a|@nFtYn@Ljf_z1vAnGDI5hWH3Yqm22bV&ovs9IWdv$H1o=t^s@nxphy}^31)cu|s9Ob!Pz8!&1oXM|sxb<eqz8*R2GCOm%AEuV<^%By1A&G2D!~2tIR#C}1)P=!=6(cS_Wfye|G*pq<BkQ6-~1GY{_`sW)$0JfF$_Y92|yAJm~IWNTMG@b_rA9b8nFysA`DK&3{%qxdUptQ&Gq1O_2)AY0(TBw%MIja4b*W7*Ut(5GxSqX^i|FMC8`Sw_Y8<d4Qu8Ix%T{wvGz;D_0RnOj6w)+Hv#JC_nFcDKPm+JZ2#F9`G<r77ML6-p5g','ray2':'c-n=IQ3}8?2tz}=kKX^Zt+k{UoXo)(`G^lS1Pvi}c6{=oHz!~B&95ef!z95<^`vU9<g>@w#0)a^s3^IaXNv#9{NhC0XH9j=','sk':'c-qr+^8dBudrGm~*F&c*Eg8N)-}BvgdS!4g$Noa!4~kry{J*^J6knMv5Ec3}<rss<pZcT#hMEtd0*wE*W&P4PBo|@E65Y*obuI&!KL_KBpX>U$?q6lH+WG%QR)M4gTk=*P|7flYVt;JRq@U*t{J6;ah~@uvn}2gQv+m&I|F?o+mDc~KG3@`>a)kD>*q{FO=>K<Hr~k*dI^J4hJSkdj^E11s4~&lt*~(v7&#>Wo$NvA<rSD(YYYE;L4O_$_oyst2%dgAw8ayjFmudfNKJza;>Hodi->%)^|22mx;tIpHAO_>u{|`?7zf#E|wm{r9kx}p@kOZRdOIL|6_kgg!oU{|Ta}bU`Wrjk;AqXe}RDdi35d<2=e^pfY=R!CFinB?i0s!nzo2&','theta':'c-s5_9|RZ}{v*>25E@27m=FMG!Nj22AW{&u|Iy5Z83xn+|MKL!m3vNm$IM%}ednzCak-l|oj-I@GsbTDf{7E@5`|7RfB(d=^YI%a_tI8x>$rHO-8!uNlCG{9Rq@xEnFE8|-QVB){J=xxf{U8ab2;fpR_89R2s?4%+}ST*R<3l}c<$V@+l!XUeaxwOYi61)!t&ZkgqxZ7+q;je-iOaQsJgYWuOjZa-p8j66V@dxvWi?`u(p<=YWeQED}I|}Huz7RHL>xE{bkinE$b!Qj5?cNS8QIt!oufq*Y|fF%7@D%W=;Lxa3!#7=gISVQ?EF<gnrtcuui*UM}oeb?~hymPnDY=useUSLEwPNq1vbUNuDf`Ha4--CZ4-3RdG6cO8U2~^94#V1?5)mJ5*WO(v5pg%_~;C9HFv-yZrh5m!B^LT($V7u`N;4mGzoqhhK5;)1Aj`4+P!bGIgcGF^{#2u7|Wdm^Z<==AA}PUet_jRyQv2wH(#jJZ;hsnUW{oy_!d~au-C;0sw-!@IC',}
def sr(fh):
 hs=zlib.decompress(base64.b85decode(py[fh]));return list(struct.unpack(">%di"%(ln(hs)//4),hs))
def bk(fh):
 return zlib.decompress(base64.b85decode(py[fh]))
def ja(fh):
 hs=bk(fh);return[int.from_bytes(hs[i:i+3],"big",signed=True)for i in rg(0,ln(hs),3)]
def fw(fh,w):
 hs=bk(fh);n=ln(hs)//w;return[int.from_bytes(bytes(hs[i*n+j]for i in rg(w)),"big",signed=True)for j in rg(n)]
ac={'c_num':35183368,'c_den':100000000,'gamma_num':89759955,'gamma_den':100000000,'g_floor':3.8776782,'h_ceil':3.4806018,'beta':.011549277,'chi':.071928614,'C':.111240088,'D':.560297951,'z':.011625615,'tau':[1.003997242,.983090948,1.015797472,.967802068],'eps4':[5e-09]*4,'scales':[.9991162,.9955422,.9935306,.9923273,.9914891,.9908249,.9904094,.9897443,.9895561,.9892363],'nu':.99754093428,'rpar':.3516021,'e_grade':17,'lmax':18,'prune_offset':38,'block_tol':3e-09,'floors':{'pole_min':2.8e-06,'pole_long':.032,'Qf':1.8e-07,'minclass':1.2e-08,'R_mult':1.2e-08,'pair_det':1.5e-10,'maxDelta':7e-07,'abar_nu':2e-09,'min_pivot':.0023,'special_f':3.5e-07,'rowsum':9e-05}};gz,chi=ac["beta"],ac["chi"];C,D,z=ac["C"],ac["D"],ac["z"];mw,lj,scales=ac["tau"],ac["eps4"],ac["scales"];sv,rpar=ac["nu"],ac["rpar"];sw=[v/1e9 for v in fw("psi",4)];jb=[v/1e9 for v in fw("theta",4)];F0=[v/1e9 for v in fw("fs",4)];km=[v/1e9 for v in ja("sk")];vw=[v/1e9 for v in sr("dw")];sy=ja("ray");on=[1000*v for v in struct.unpack(">117h",bk("ray2"))];c12=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];c34=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];pz=[v/1e8 for v in fw("pulse",3)];jc=[v/1e9 for v in sr("dirF")];lk=[];sz=0
for oo in fw("codes",2):
 sz+=oo;lk.append(sz)
op=list(struct.iter_unpack(">hhh",bk("arc0")));oq=int.from_bytes(bk("flip"),"little");cc=[v/1e7 for v in ja("cc")];assert ln(jb)==ln(sy)==ln(on)==ln(vw)==117;assert ln(F0)==156 and ln(km)==112 and ln(cc)==2223;assert ln(pz)==513 and ln(lk)==283 and ln(op)==105;assert ln(jc)==17;cb=(0,1,2,3,3,3,2,2,0);W=[1<<cb[i]for i in rg(9)];ec=[(d,i,p)for d in rg(3)for i in rg(1,9)for p in rg(W[i])];e=117;O=[s[0]for s in ec];Q=[s[1]for s in ec];kc=[s[2]for s in ec];kd={s:i for i,s in en(ec)};qa=[(n,p)for n in rg(1,8)for p in rg(W[n])];bx={}
for oo in lk:
 ri=(oo//3).bit_length()-1;ce=[oo%3];_p=oo//3
 for yk in rg(ri-1,-1,-1):
  ce.append((ce[-1]+1+((_p>>yk)&1))%3)
 fx=0
 for vy in ce:fx=fx*3+vy
 bx.setdefault(ri+1,set()).add(fx)
ed=(0,50,79);qb=[i.bit_count()for i in rg(32768)];ll=[None]*9
for fy in rg(9):
 jd=[]
 for _d in rg(3):
  ee=[]
  for ta in rg(1<<fy):
   ha=_d;my=0
   for mz in rg(fy):
    fz=ha+1+((ta>>(fy-1-mz))&1)
    if fz>=3:fz-=3
    qc=ed[fz]-ed[ha];my+=qc if mz%2==0 else-qc;ha=fz
   ee.append(my)
  jd.append(ee)
 ll[fy]=jd
def na(n,d,H):
 def ah(k):
  return(d+k+qb[H>>(n-k)])%3
 if n%2==1:
  j=(n-1)//2;lm=(1 if j%2==0 else-1)*(ed[ah(j+1)]-ed[ah(j)])
 else:
  j=n//2-1;lm=((1 if j%2==0 else-1)*(ed[ah(j+1)]-ed[ah(j)])+(1 if(j+1)%2==0 else-1)*(ed[ah(j+2)]-ed[ah(j+1)]))
 assert lm!=0;return 1 if lm>0 else-1
fi={}
for qd,tc in bx.items():
 ri=qd-1
 if not 1<=ri<=15:continue
 for fx in tc:
  ce=[];vy=fx
  for _ in rg(qd):
   ce.append(vy%3);vy//=3
  ce.reverse()
  for os in(ce,ce[::-1]):
   br=0;xq=True
   for mz in rg(ri):
    qe=(os[mz+1]-os[mz])%3
    if qe==0:
     xq=False;break
    br=(br<<1)|(qe-1)
   if xq:
    fi.setdefault((ri,os[0]),set()).add(br)
by={};ef={}
for n in rg(1,16):
 cp=n//2;rj=n-cp
 for d in rg(3):
  hb=[]
  for xr in rg(1<<cp):
   td=ll[cp][d][xr];te=ll[rj][(d+cp+qb[xr])%3]
   if cp%2==0:
    hb.extend([td+tf for tf in te])
   else:
    hb.extend([td-tf for tf in te])
  tg=[1 if xt>0 else-1 if xt<0 else na(n,d,br)for br,xt in en(hb)]
  for br in fi.get((n,d),()):
   tg[br]= -tg[br]
  by[n,d]=tg;ef[n,d]=[(d+n+qb[br])%3 for br in rg(1<<n)]
del bx,fi;bz={}
for n in rg(1,16):
 for d in rg(3):
  bz[n,d,n]=by[n,d][:]
  for a in rg(n-1,-1,-1):
   mz=bz[n,d,a+1];bz[n,d,a]=[yl+ti for yl,ti in zp(mz[::2],mz[1::2])]
ym={}
def ht(n,d,k):
 ap=ym.get((n,d,k))
 if ap is not None:return ap
 rk=cb[mn(n,8)];a=mx(k,rk);U=[[]for _ in rg(1<<k)]
 for tj,tv in en(bz[n,d,a]):
  U[tj>>(a-k)].append((tj>>(a-rk)if rk else 0,tv))
 ym[n,d,k]=U;return U
lp={};lq={};from operator import mul as _mul
for n in rg(1,16):
 for m in rg(1,16):
  rk=cb[mn(n,8)];wm=cb[mn(m,8)]
  for d in rg(3):
   for k in rg(mn(n,m)+1):
    cq=flo(1<<k);wf=cq*2.**(n+m-mx(k,rk)-mx(k,wm))
    if n>m:
     yn=lp[m,n,d,k];yo=lq[m,n,d,k];lp[n,m,d,k]=[[yn[q][p]for q in rg(8)]for p in rg(8)];lq[n,m,d,k]=[[yo[q][p]for q in rg(8)]for p in rg(8)];continue
    if rk==0 and wm==0:
     tk=[[0.]*8 for _ in rg(8)];tl=[[0.]*8 for _ in rg(8)];tk[0][0]=cq*su(map(_mul,bz[n,d,k],bz[m,d,k]));tl[0][0]=wf*flo(1<<k);lp[n,m,d,k]=tk;lq[n,m,d,k]=tl;continue
    Un=ht(n,d,k);vz=ht(m,d,k);tk=[[0.]*8 for _ in rg(8)];tl=[[0.]*8 for _ in rg(8)]
    for nb in rg(1<<k):
     for fc,un in Un[nb]:
      Skp=tk[fc];Wkp=tl[fc]
      for q,lr in vz[nb]:
       Skp[q]+=un*lr;Wkp[q]+=1.
    lp[n,m,d,k]=[[cq*v for v in I]for I in tk];lq[n,m,d,k]=[[wf*v for v in I]for I in tl]
del bz,ym;qf={};qg={};cg={};da={};db={}
for n in rg(1,16):
 for m in rg(1,16):
  yp=mn(n,m);ch=2.**(n+m);je=W[mn(n,8)];bc=W[mn(m,8)]
  for j in rg(yp+2):
   lt=[0.]*192;ke=[0.]*192
   for d in rg(3):
    if j==0:
     tp=lp[n,m,d,0];tq=lq[n,m,d,0]
     for fc in rg(je):
      ad=(d*8+fc)*8;lt[ad:ad+bc]=[-v/ch for v in tp[fc][:bc]];ke[ad:ad+bc]=[v/ch for v in tq[fc][:bc]]
    elif j==1:
     tp=lp[n,m,d,yp];tq=lq[n,m,d,yp]
     for fc in rg(je):
      ad=(d*8+fc)*8;lt[ad:ad+bc]=[v/ch for v in tp[fc][:bc]];ke[ad:ad+bc]=[v/ch for v in tq[fc][:bc]]
    else:
     hc=j-2;tp=lp[n,m,d,hc];Sb=lp[n,m,d,hc+1];tq=lq[n,m,d,hc];Wb=lq[n,m,d,hc+1]
     for fc in rg(je):
      ad=(d*8+fc)*8;lt[ad:ad+bc]=[(2*x-y)/ch for x,y in zp(tp[fc][:bc],Sb[fc][:bc])];ke[ad:ad+bc]=[(2*x-y)/ch for x,y in zp(tq[fc][:bc],Wb[fc][:bc])]
   qf[n,m,j]=lt;qg[n,m,j]=ke;cg[n,m,j]=su(lt)/3.;da[n,m,j]=[(i,v)for i,v in en(lt)if v];db[n,m,j]=[(i,v)for i,v in en(ke)if v]
del lp,lq;lu={}
for n in rg(1,16):
 for m in rg(1,16):
  nd=mn(n,m);lu[n,m,0]=.5;lu[n,m,1]=2.**(-1-nd)
  for j in rg(2,nd+2):lu[n,m,j]=2.**(-j)
he={}
for n in rg(1,16):
 for m in rg(1,16):
  he[n,m]=[(j,lu[n,m,j])for j in rg(mn(n,m)+2)]
ga={}
for k in rg(16):
 for n in rg(1,16):
  for m in rg(1,16):
   nd=mn(n,m);cj={};cj[1]=cj.get(1,0.)+2.**(-(nd+1))
   for hc in rg(k,nd):
    cj[hc+2]=cj.get(hc+2,0.)+2.**(-(hc+2))
   cr=0 if k==0 else k+1;cj[cr]=cj.get(cr,0.)-2.**(-(k+1));ga[k,n,m]=[(j,w)for j,w in cj.items()if w]
qh=((1/math.sqrt(2),-1/math.sqrt(2),0.),(1/math.sqrt(6),1/math.sqrt(6),-2/math.sqrt(6)))
def lv():
 J=[[sy[x]+sy[y]+on[x]-on[y]for y in rg(e)]for x in rg(e)];ms=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  Jx=J[x];ne=O[x];nf=Q[x]
  for y in rg(e):
   o=(O[y]-ne)%3
   if o:
    ms[0 if o==1 else 1][nf][Q[y]]+=Jx[y]**2
 kn=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    ch=ms[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);kn[x][y]=J[x][y]/math.sqrt(ch)
 fj={};tr=[(i,j,b)for i in rg(1,9)for j in rg(1,9)for b in rg(2)]
 for v,(i,j,b)in zp(c34,tr):
  if v:
   yq=fj.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):yq[d]+=v*qh[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]and(Q[x],Q[y])in fj:
    kn[x][y]+=fj[Q[x],Q[y]][O[x]]
 ts=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  yr=kn[x];ne=O[x];nf=Q[x]
  for y in rg(e):
   o=(O[y]-ne)%3
   if o:ts[0 if o==1 else 1][nf][Q[y]]+=yr[y]**2
 for x in rg(e):
  for y in rg(e):
   o=(O[y]-O[x])%3
   if o:
    ot=ts[0 if o==1 else 1][Q[x]][Q[y]]/(3.*W[Q[x]]*W[Q[y]]);kn[x][y]/=math.sqrt(ot)
 ng=[(n,p)for n in rg(1,4)for p in rg(W[n])];aw={};tt={}
 for k_,(yt,yu)in en(ng):
  for hj,(yw,yx)in en(ng):
   r1,s1=mx(hj,k_),mn(hj,k_);key=(yt,yw,((yu>>mx(0,yt-yw))^(yx>>mx(0,yw-yt))).bit_length());aw[key]=aw.get(key,0)+su(v*v for v in op[r1*(r1+1)//2+s1]);tt[key]=tt.get(key,0)+3
 ko=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   if O[x]!=O[y]:continue
   h1,k=sorted((x,y));yy,wy=x%39,y%39;ax,b_=sorted((yy,wy))
   if Q[x]<=3 and Q[y]<=3:
    tri=op[b_*(b_+1)//2+ax];yz=tri[O[x]];key=(Q[x],Q[y],((kc[x]>>mx(0,Q[x]-Q[y]))^(kc[y]>>mx(0,Q[y]-Q[x]))).bit_length());ko[x][y]=(1. if yz>=0 else-1.)*math.sqrt(tt[key]*yz*yz/aw[key])
   else:
    bit=(oq>>(k*(k+1)//2+h1))&1;ko[x][y]=1.-2.*bit
 fj={};tu=[(i,j,b)for i in rg(1,9)for j in rg(i,9)for b in rg(2)]
 for v,(i,j,b)in zp(c12,tu):
  if v:
   yq=fj.setdefault((i,j),[0.,0.,0.])
   for d in rg(3):yq[d]+=v*qh[b][d]
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    key=(mn(Q[x],Q[y]),mx(Q[x],Q[y]))
    if key in fj:ko[x][y]+=fj[key][O[x]]
 def hu(x,y):
  if Q[x]<=3 and Q[y]<=3:
   return(Q[x],Q[y],((kc[x]>>mx(0,Q[x]-Q[y]))^(kc[y]>>mx(0,Q[y]-Q[x]))).bit_length())
  return(x%39,y%39,-1)
 def ff():
  lw={};jf={}
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     key=hu(x,y);lw[key]=lw.get(key,0.)+ko[x][y]**2;jf[key]=jf.get(key,0)+1
  return{key:lw[key]/jf[key]for key in lw}
 rl=ff()
 for x in rg(e):
  for y in rg(e):
   if O[x]==O[y]:
    ko[x][y]/=math.sqrt(rl[hu(x,y)])
 gb=0.;ts=[[[0.]*9 for _ in rg(9)]for _ in rg(2)]
 for x in rg(e):
  yr=kn[x];ne=O[x];nf=Q[x]
  for y in rg(e):
   o=(O[y]-ne)%3
   if o:ts[0 if o==1 else 1][nf][Q[y]]+=yr[y]**2
 for oi in rg(2):
  for i in rg(1,9):
   for j in rg(1,9):
    v=ts[oi][i][j];gb=mx(gb,ab(v/(3.*W[i]*W[j])-1.))
 lx=mx(ab(v-1.)for v in ff().values());assert lx<1e-12 and gb<1e-12,(lx,gb);return ko,kn,lx,gb
xu,xv,wa,ERR34=lv()
def gd(A,B):
 n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for i,I in en(A)]
 for ah in rg(n):
  tw=mx(rg(ah,n),key=lambda rr:ab(M[rr][ah]));assert ab(M[tw][ah])>0;M[ah],M[tw]=M[tw],M[ah];tx=M[ah][ah]
  for rr in rg(ah+1,n):
   f=M[rr][ah]/tx
   if f:
    Mr=M[rr];ty=M[ah];M[rr]=Mr[:ah]+[ax-f*b_ for ax,b_ in zp(Mr[ah:],ty[ah:])]
 from operator import mul as _mul;X=[[0.]*m for _ in rg(n)];za=[[0.]*n for _ in rg(m)]
 for ah in rg(n-1,-1,-1):
  ty=M[ah];tx=ty[ah];ou=ty[ah+1:n]
  for j in rg(m):
   v=(ty[n+j]-su(map(_mul,ou,za[j][ah+1:n])))/tx;X[ah][j]=v;za[j][ah]=v
 ag=0.
 for i in rg(n):
  Ai=A[i];Bi=B[i]
  for j in rg(m):
   r_=ab(su(map(_mul,Ai,za[j]))-Bi[j])
   if r_>ag:ag=r_
 return X,ag
def ov():
 P=1.-gz;kf=2./3.;tz=P-kf;u=[0.]*4;u[0]=P*C+chi*(1-C)/2;u[2]=P*D-chi*D/2;u[1]=tz+kf*C-kf*D/2-u[0];u[3]=kf-kf*C+kf*D/2-u[2]
 def jg(k):
  v=[mw[t]**k*u[t]+(lj[t]if k==2 else 0.)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 ly,Xc=jg(1),jg(2);hf=2*(ly[0]+ly[1])/P-1;aj=(Xc[0]+Xc[1])/hf-P;aq=Xc[2]/hf;jh=(Xc[0]-hf*z)/(P+aj-z);zb=Xc[1]/(P+aj-z);q=[2*ly[0]-P*(jh+C),2*ly[1]-P*(zb+D),2*ly[2]-P*C,2*ly[3]-P*D];ua=(P+aj)/(P+aj-z);w=[math.ceil(2.**58/(2*wb-wb*wb*(P+aj)/P**2+z*wb*sv/P**2))/2.**58 for wb in scales];ub=[(1-rpar)*rpar**i for i in rg(9)];bd=1./(math.fsum(w[i]*ub[i]for i in rg(9))+w[9]*rpar**9);ji=bd*(math.fsum(scales[i]*w[i]*ub[i]for i in rg(9))+scales[9]*w[9]*rpar**9);ow=81*rpar/((1+rpar)*(2+rpar)**2);cs=[bd*(1-rpar)*rpar**i*w[mn(i,9)]for i in rg(15)];wc=cs[:7]+[1.-su(cs[:7])];hv=sw[:];hv[0]= -su(hv[i]*wc[i]for i in rg(1,8))/wc[0];ev=jb[:]
 for i in rg(1,9):
  uc=[x for x in rg(e)if Q[x]==i];ot=su(ev[x]for x in uc)/ln(uc)
  for x in uc:ev[x]-=ot
 nh=[hv[Q[x]-1]+ev[x]for x in rg(e)];wd=mx(mx(ab(v)for v in hv),mx(ab(v)for v in nh));ar=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zc=iter(F0)
 for j in rg(1,9):
  for i in rg(1,j+1):
   for k in rg(i+1):
    v=next(zc);ar[i][j][k]=v;ar[j][i][k]=v
 ox=[[[0.]*17 for _ in rg(16)]for _ in rg(16)];zc=iter(km)
 for i in rg(2,9):
  for j in rg(1,i):
   for k in rg(j+1):
    v=next(zc);ox[i][j][k]=v;ox[j][i][k]= -v
 for m in rg(8,16):
  for k in(0,1):
   v=jc[m-8+8*k];ar[1][m][k]+=v;ar[m][1][k]+=v
 ge=[[[ar[n][m][k]+ox[n][m][k]for k in rg(17)]for m in rg(16)]for n in rg(16)]
 for m in rg(8,16):
  for k in(0,1):
   v=jc[m-8+8*k];ge[1][m][k]-=v;ge[m][1][k]+=v
 def jj(ke):
  E=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   for m in rg(1,16):
    E[n][m][0]= -ke[n][m][0];E[n][m][1]=su(ke[n][m]);xw=0.
    for j in rg(2,17):
     xw+=ke[n][m][j-2];E[n][m][j]=xw-ke[n][m][j-1]
  return E
 de=jj(ar);ud=jj(ge);xx=mx(su(ab(ar[n][m][k])for k in rg(17))for n in rg(1,9)for m in rg(1,9));gf=mx(su(ab(ar[n][m][k])for k in rg(17))for n in rg(1,16)for m in rg(1,16));kp=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)];xy=0
 for d in rg(3):
  for ax,(n,p)in en(qa):
   for(m,r)in qa[:ax+1]:
    v=cc[xy];xy+=1;kp[d][n][m][p][r]=v;kp[d][m][n][r][p]=v
 df=[[[[I[:]for I in kp[d][n][m]]for m in rg(9)]for n in rg(9)]for d in rg(3)];rm=[(m,r)for m in rg(1,9)for r in rg(W[m])];kq=[(d,m,r)for d in rg(3)for(m,r)in rm]
 for v,(d,m,r)in zp(vw,kq):
  df[d][8][m][0][r]=v;df[d][m][8][r][0]=v
 lz=[(n,p)for n in rg(1,5)for p in rg(1,W[n])];ma=[(d,lz[ax],lz[b_])for d in rg(3)for ax in rg(ln(lz))for b_ in rg(ax+1)];ni=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
 for v,(d,(n,p),(m,r))in zp(pz,ma):
  ni[d][n][m][p][r]=v;ni[d][m][n][r][p]=v
 for d in rg(3):
  for n in rg(1,5):
   for m in rg(1,5):
    zd,tm=W[n],W[m];ks=ni[d][n][m]
    for r in rg(1,tm):
     ks[0][r]= -su(ks[p][r]for p in rg(1,zd))
    for p in rg(1,zd):
     ks[p][0]= -su(ks[p][r]for r in rg(1,tm))
    ks[0][0]=su(ks[p][r]for p in rg(1,zd)for r in rg(1,tm))
 fk=[[ni[O[x]][Q[x]][Q[y]][kc[x]][kc[y]]if O[x]==O[y]else 0. for y in rg(e)]for x in rg(e)];wj=[[0.]*8 for _ in rg(9)]
 for j in rg(1,9):
  for r in rg(W[j]):wj[j][r]=wc[j-1]/W[j]
 ue=[0.]*e
 for x in rg(e):
  d,i,p=ec[x];ue[x]=su(kp[d][i][j][p][r]*wj[j][r]for j in rg(1,9)for r in rg(W[j]))
 mb=[wc[Q[x]-1]/W[Q[x]]for x in rg(e)];tax=P*su(mb[x]*ev[x]**2 for x in rg(e));T0=[[kp[O[x]][Q[x]][Q[y]][kc[x]][kc[y]]for y in rg(e)]for x in rg(e)];uf=[[0.]*e for _ in rg(e)]
 for x in rg(e):
  for y in rg(e):
   xz=(ue[x]+ue[y])/2;ya=((2*P-chi+ue[x])*nh[y]+(2*P-chi+ue[y])*nh[x])/2;uf[x][y]=(C*xz-T0[x][y]+ya)if O[x]==O[y]else(D*xz+2*ya)
 def nj(nk,rn,qi,mc):
  jk,u1=u[nk],u[nk+1];we,v1=mw[nk],mw[nk+1];m0=jk+u1;kh=(jk*we+u1*v1)/m0;wg=(we-v1)/m0;r1=[[0.]*e for _ in rg(e)];r2=[[0.]*e for _ in rg(e)];ug=[[0.]*e for _ in rg(e)];uh=[[0.]*e for _ in rg(e)];Up=[[0.]*e for _ in rg(e)];vz=[[0.]*e for _ in rg(e)]
  for x in rg(e):
   for y in rg(e):
    V=uf[x][y];oy=jk+V/2;lr=u1-V/2+(mc[x][y]if mc else 0.);ui=rn[x][y]*wg*math.sqrt(mx(qi[x][y]*jk*u1*oy*lr,0.));W0=kh*oy+ui;X0=kh**2*oy+2*kh*ui+wg**2*qi[x][y]*jk*u1*lr+lj[nk];yo=kh*lr-ui;Xm=kh**2*lr-2*kh*ui+wg**2*qi[x][y]*jk*u1*oy+lj[nk];r1[x][y]=4*(W0-jk*we)-(2*kh*mc[x][y]if mc else 0.);r2[x][y]=(kh**2-wg**2*qi[x][y]*jk*u1)*(oy-lr)+4*kh*ui-jk*we**2+u1*v1**2;ug[x][y]=oy*X0-W0**2;uh[x][y]=lr*Xm-yo**2;Up[x][y]=oy;vz[x][y]=lr
  return r1,r2,ug,uh,Up,vz,kh
 uj=[[1. if xu[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];uk=[[1. if xv[x][y]>=0 else-1. for y in rg(e)]for x in rg(e)];qj=u[0]+u[1];D12=[[xu[x][y]**2*qj/(qj+fk[x][y])for y in rg(e)]for x in rg(e)];D34=[[xv[x][y]**2 for y in rg(e)]for x in rg(e)];r1T,yb,wh,wi,UpT,UmT,c12_=nj(0,uj,D12,fk);r1R,r2R,wk,wl,UpR,UmR,_=nj(2,uk,D34,None);kt=[[q[2]+r1T[x][y]-P*nh[y]for y in rg(e)]for x in rg(e)];kr=[[(q[3]+r1R[x][y]-2*P*nh[y])/2 for y in rg(e)]for x in rg(e)];oz=[[kt[x][y]if O[x]==O[y]else kr[x][y]for y in rg(e)]for x in rg(e)];pa=[[tz-chi+T0[x][y]+fk[x][y]if O[x]==O[y]else kf/2 for y in rg(e)]for x in rg(e)];nl=mx(ab(T0[x][y])for x in rg(e)for y in rg(e));pb=mn([wh[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[wi[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[wk[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[wl[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);ul=mn([UpT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UmT[x][y]for x in rg(e)for y in rg(e)if O[x]==O[y]]+[UpR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]+[UmR[x][y]for x in rg(e)for y in rg(e)if O[x]!=O[y]]);eg=mx(su(pa[x][y]*mb[y]for y in rg(e))for x in rg(e));q1=mn(q[1]-2*P*(ua*hv[Q[x]-1]+ev[y])-2*ab(oz[x][y])for x in rg(e)for y in rg(e)if O[x]!=O[y]);qk=[(chi-df[d][n][m][p][r])/2 for d in rg(3)for n in rg(1,9)for m in rg(1,9)for p in rg(W[n])for r in rg(W[m])];nm=mn(qk);ij=mx(qk);pc=mn(z+aq*cg[n,m,j]+de[n][m][j]for n in rg(1,16)for m in rg(1,16)for j in rg(mn(n,m)+2));ze=[[(P if x==y else 0.)+pa[x][y]*mb[y]for y in rg(e)]for x in rg(e)];RHS=[pa[x][:]+[oz[y][x]for y in rg(e)]for x in rg(e)];zf=[];zg=[];no=[];np=[];ag=0.
 for d in rg(3):
  uo=list(rg(39*d,39*d+39));ku,rr=gd([[ze[x][y]for y in uo]for x in uo],[RHS[x][:]+[1.]for x in uo]);ag=mx(ag,rr);zf.append([I[:-1]for I in ku]);zg.append([I[-1]for I in ku]);no.append([su(mb[uo[i]]*zf[-1][i][j]for i in rg(39))for j in rg(2*e)]);np.append(su(mb[uo[i]]*zg[-1][i]for i in rg(39)))
 wo=[[(1. if i==j else 0.)+(kf/2)*np[i]*(0. if i==j else 1.)for j in rg(3)]for i in rg(3)];nq,rr=gd(wo,no);ag=mx(ag,rr);wp=[su(nq[d][j]for d in rg(3))for j in rg(2*e)];ku=[[0.]*(2*e)for _ in rg(e)]
 for d in rg(3):
  for i in rg(39):
   x=39*d+i;ku[x]=[zf[d][i][j]-(kf/2)*zg[d][i]*(wp[j]-nq[d][j])for j in rg(2*e)]
 L0=[I[:e]for I in ku];Z0=[I[e:]for I in ku];yc=[[fk[x][y]*mb[y]for y in rg(e)]for x in rg(e)];Top,rr=gd([[(P if x==y else 0.)-yc[x][y]for y in rg(e)]for x in rg(e)],yc);ag=mx(ag,rr);zh=[[Top[x][y]/mb[y]for y in rg(e)]for x in rg(e)]
 def bo(mat):
  T=[[[[[0.]*8 for _ in rg(8)]for _ in rg(9)]for _ in rg(9)]for _ in rg(3)]
  for x in rg(e):
   for y in rg(e):
    if O[x]==O[y]:
     T[O[x]][Q[x]][Q[y]][kc[x]][kc[y]]=mat[x][y]
  return T
 zi=bo(fk);TT=bo(zh);RT=bo(yb);KT=bo(kt);VB=bo([[(P*(L0[x][y]+L0[y][x])/2-aq)for y in rg(e)]for x in rg(e)]);ZB=bo([[P*Z0[y][x]-yb[x][y]for y in rg(e)]for x in rg(e)])
 def ct(B,ro):
  cu=[[[0.]*17 for _ in rg(16)]for _ in rg(16)]
  for n in rg(1,16):
   gn=mn(n,8)
   for m in rg(1,16):
    gm=mn(m,8);wq=[B[d][gn][gm][p][r]for d in rg(3)for p in rg(8)for r in rg(8)]
    for j in rg(mn(n,m)+2):
     cu[n][m][j]=su(wq[H]*c_ for H,c_ in ro[n,m,j])/3.
  return cu
 def gg(B,f):
  return[[[[[f*B[d][i][j][p][r]for r in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def zj(B1,B2):
  return[[[[[B1[d][i][j][p][r]+B2[d][i][j][p][r]for r in rg(8)]for p in rg(8)]for j in rg(9)]for i in rg(9)]for d in rg(3)]
 def jl(X,Y):
  return[[[X[n][m][j]+Y[n][m][j]for j in rg(17)]for m in rg(16)]for n in rg(16)]
 ql=jl(ct(RT,da),ct(gg(zi,c12_**2),db));wr=jl(ct(VB,da),ct(gg(TT,-P),db));ws=jl(ct(ZB,da),ct(zj(gg(TT,2*c12_*P),gg(zi,-c12_**2)),db));md=[[mx(ab(RT[d][i][j][p][r])for d in rg(3)for p in rg(8)for r in rg(8))for j in rg(9)]for i in rg(9)];rp=[[[0.]*10 for _ in rg(9)]for _ in rg(9)]
 for i in rg(1,9):
  for j in rg(1,9):
   for k in rg(10):
    if mx(i,j)>=8:
     rp[i][j][k]= -md[i][j]
    else:
     rp[i][j][k]=hf*ud[i][j][k]-ql[i][j][k]
 for k in rg(10):
  rp[1][8][k]-=jc[16];rp[8][1][k]-=jc[16]
 je=mx(ab(rp[i][j][k])for i in rg(1,9)for j in rg(1,9)for k in rg(mn(i,j)+2));iv=je/(P+aj-z);zk=math.inf
 for i in rg(1,9):
  for j in rg(1,9):
   kv=mx(i,j)>=8
   for k in rg(mn(i,j)+2):
    pd=math.inf
    for d in rg(3):
     for p in rg(8):
      for r in rg(8):
       if kv and r>=W[j]:continue
       uq=KT[d][i][j][p][r];th=ev[kd[d,j,mn(r,W[j]-1)]]
       if kv:
        if p>=W[i]:continue
        ay= -(ab(uq)+P*th)
       else:
        lt=qf[i,j,k][(d*8+p)*8+r];ur=qg[i,j,k][(d*8+p)*8+r]
        if ur==0:continue
        if ab(lt)==ur:
         ay=uq*(lt/ur)
        else:
         ay= -ab(uq)
        ay=ay-P*th+2*c12_*zi[d][i][j][p][r]
       pd=mn(pd,ay)
    us=(P+aj)*(q[0]-P*ua*hv[i-1]+pd)+P*rp[i][j][k]-P*iv*z;zk=mn(zk,us)
 rq=[su(mb[y]*oz[x][y]*Z0[y][x]for y in rg(e))for x in rg(e)];nr=[1.05*tax+1e-19+su(rq[x]/(3*W[Q[x]])for x in rg(e)if Q[x]==i)for i in rg(1,9)];ut=nr[:];bt=[(q[0]+q[1]-3*P*ua*hv[i])**2*(P+aj-z)/(3*P**2)-kf*(q[0]-q[1]/2)**2*(P+aj-z)/(P*gz+aj-z)for i in rg(8)];pe=[];eh=math.inf;pf=[ut[mn(n,8)-1]for n in rg(1,16)];hw=[0.]*15
 for cr in rg(16):
  wu=list(rg(15,mx(cr,1)-1,-1));ik=ln(wu);pg=[[0.]*ik for _ in rg(ik)];zl=[[0.]*ik for _ in rg(ik)]
  for il,n in en(wu):
   for uu,m in en(wu):
    rv=su(w*wr[n][m][j]for j,w in ga[cr,n,m]);rz=su(w*ws[n][m][j]for j,w in ga[cr,n,m]);pg[il][uu]=rv-ar[n][m][cr]/2**cr;zl[il][uu]=rz+hf*ge[n][m][cr]/2**cr
   pg[il][il]+=aj/cs[n-1]
  pg=[[(pg[ax][b_]+pg[b_][ax])/2 for b_ in rg(ik)]for ax in rg(ik)];nt=[[0.]*ik for _ in rg(ik)]
  for ax in rg(ik):
   for b_ in rg(ax+1):
    nb=pg[ax][b_]-su(nt[ax][t]*nt[b_][t]for t in rg(b_))
    if ax==b_:
     assert nb>0,(cr,ax,nb);nt[ax][b_]=math.sqrt(nb);eh=mn(eh,nb)
    else:
     nt[ax][b_]=nb/nt[b_][b_]
  X,rr=gd(pg,[[zl[b_][ax]for b_ in rg(ik)]for ax in rg(ik)]);ag=mx(ag,rr)
  for il,n in en(wu):
   hd=su(zl[il][b_]*X[b_][il]for b_ in rg(ik));pf[n-1]+=(2.**cr)*hd
  fl=list(rg(mx(cr,1),8));u7=P+aj;V7=[[cs[m-1]*(su(w*ql[n][m][j]for j,w in ga[cr,n,m])-hf*ge[n][m][cr]/2**cr)/u7 for m in fl]for n in fl];A7=[[aq*su(w*cg[n,m,j]for j,w in ga[cr,n,m])+ar[n][m][cr]/2**cr+(u7/cs[n-1]if n==m else 0.)for m in fl]for n in fl]
  for il,n in en(fl):
   uv=(2.**cr)*su(su(V7[il][uu]*A7[uu][uw]for uu in rg(ln(fl)))*V7[il][uw]for uw in rg(ln(fl)));pf[n-1]-=uv;hw[n-1]+=uv
 pe=[bt[mn(n,8)-1]-pf[n-1]for n in rg(1,16)];rs=1.-su(cs);yd=rs/7;vx=su(VB[d][8][8][0][0]for d in rg(3))/3;yy=su(ZB[d][8][8][0][0]for d in rg(3))/3;nv=bt[7]-ut[7]-yy**2*yd/(aj+vx*yd);nw=8;Psm=su(cs[:nw]);dg=chi*(1-Psm**2);hx=[[0.]*16 for _ in rg(16)];hy=[[0.]*16 for _ in rg(16)]
 for n in rg(1,16):
  for m in rg(1,16):
   hx[n][m]=su(p*de[n][m][j]for j,p in he[n,m]);hy[n][m]=su(p*cg[n,m,j]for j,p in he[n,m])
 nx=0.
 for n in rg(1,16):
  for m in rg(1,16):
   S15=(z+aq*hy[n][m]+hx[n][m])/P**2;nx+=cs[n-1]*scales[mn(n,10)-1]*cs[m-1]*scales[mn(m,10)-1]*(S15-z/P**2)
 ei=0.
 for n in rg(1,16):
  im=0. if n<=nw else chi;gh=(z+aq*cg[n,n,1]+de[n][n][1])/P**2;ei+=cs[n-1]**2*2.**(-n-1)*(im+scales[mn(n,10)-1]**2*gh)
 zm=bd*(1-rpar)*w[9];ei+=(chi+scales[9]**2*z/P**2)*zm**2*rpar**30*2.** -17/(1-rpar**2/2);ux=dg+z/P**2*ji**2+nx-ei;jm=math.inf
 for n in rg(41):
  for m in rg(41):
   im=0. if mx(n,m)<=nw else chi;an=scales[mn(mx(n-1,0),9)];am=scales[mn(mx(m-1,0),9)]
   for j in rg(17):
    if j==1 and n==m:continue
    if j>=2 and j>=mn(n,m)+2:continue
    if n<=15 and m<=15 and n>=1 and m>=1:
     gh=(z+aq*cg.get((n,m,j),0.)+de[n][m][j])/P**2
    else:
     gh=z/P**2
    jm=mn(jm,im+an*am*gh)
 qo=[0.]*3
 for i in rg(3):
  for n in rg(1,9):
   bj=0.
   for p in rg(1<<n):
    pj=(i+n+bin(p).count("1"))%3;r=0
    for k in rg(cb[n]):
     r=2*r+1-((p>>k)&1)
    bj+=chi-df[pj][n][n][r][r]
   qo[i]+=cs[n-1]**2*bj/2**(2*n+1)
 dh=su(qo)/3;uy=1./(1-gz-dg-dh+ux);G=uy*bd*ow;rt={"pole_min":mn(pe),"pole_long":nv,"Qf":zk,"q1":q1,"minclass":pc,"R_mult":jm,"pair_det":pb,"pair_U":ul,"maxDelta":mn(.1-nl,chi-mx(T0[x][y]for x in rg(e)for y in rg(e)),mn(T0[x][y]for x in rg(e)for y in rg(e))+.1),"abar_nu":ji-sv,"min_pivot":eh,"special_f":nm,"special_a0":(1/3-gz)-ij,"rowsum":P-1e-4-eg,"pulse_max":.07-mx(ab(fk[x][y])for x in rg(e)for y in rg(e)),"pulse_rowsum":P/21-mx(su(ab(fk[x][y])*mb[y]for y in rg(e))for x in rg(e)),"chi_a2":mn(tz-.27,.1-chi),"chi_a":tz-chi,"dstar1":mn(jh-iv,zb/2)-(1+ua)*wd,"dstar2":hf-(ab(jh-zb/2)+iv+3*(1+ua)*wd),"class_upper":mn(P+aj,3*aq)-(z+aq+gf),"z_h7":z-aq/7,"rho_beta_e_z":P*gz+aj-z,"C_D_3pm":1-(C+D+3*wd),"pm_CD":mn(C,D/2)-wd,"u_min":mn(u),"f8_min":mn((chi-v)/2 for v in vw),"disc8":chi-mx(vw[i]for i,(d,m,r)in en(kq)if m==8),"pulse_coef":mn(tz-(chi-kp[d][n][m][p][r])/2+ni[d][n][m][p][r]for d in rg(3)for n in rg(1,5)for m in rg(1,5)for p in rg(W[n])for r in rg(W[m])),"tau_min":mn(mw),"epar":aj,"s0":hf,"hgeom":aq};return{"G":G,"t":uy,"kappa":bd,"abar":ji,"sumR":ux,"xibar":dg,"Omega":dh,"s0":hf,"e":aj,"h":aq,"pole":pe,"margins":rt,"resid":ag,"SPLw":df,"Jt":ni,"extra":de,"fstar":gf,"pi":cs,"i7_credit":hw,"dstar":iv,"psi":hv}
ck=ov();fm=[]
for _k in rg(16):
 ee=[]
 for yl in rg(1<<_k):
  ti=0
  for yk in rg(_k):
   ti=(ti<<1)|(1-((yl>>yk)&1))
  ee.append(ti)
 fm.append(ee)
def hg():
 return[[[[[],{},None],[[],{},None]]for _ in rg(3)]for _ in rg(3)]
kw={};kx={}
def pk(I,k,a=None):
 ap=I[1].get(k)
 if ap is not None:return ap
 di=I[0]
 if a is not None:
  dj=kw.get((a,k))
  if dj is None:
   gi=(1<<k)-1;gj=fm[k];dj=[(((x>>k)&1)<<k)|gj[x&gi]for x in rg(1<<a)];kw[a,k]=dj
  jn=dj.__getitem__
 else:
  gi=(1<<k)-1;gj=fm[k];jn=lambda x:(((x>>k)&1)<<k)|gj[x&gi]
 if(1<<(k+1))>2*ln(di):
  ak={};zn=ak.setdefault
  for x,aw in di:
   zn(jn(x),[]).append((x>>(k+1),aw))
 else:
  ak=[[]for _ in rg(1<<(k+1))]
  for x,aw in di:
   ak[jn(x)].append((x>>(k+1),aw))
 I[1][k]=ak;return ak
def pl(I,l,k):
 ap=I[1].get(k)
 if ap is not None:return ap
 jo=l-k;gk=kx.get((l,k))
 if gk is None:
  hk=(1<<(jo-1))-1;dj=[((((y>>(jo-1))&1)<<k)|(y>>jo))for y in rg(1<<l)];offs=[((1-((y>>(jo-1))&1))<<(jo-1))|(y&hk)for y in rg(1<<l)];gk=(dj,offs);kx[l,k]=gk
 dj,offs=gk;di=I[0]
 if(1<<(k+1))>2*ln(di):
  ak={};zn=ak.setdefault
  for y,ay in di:
   zn(dj[y],[]).append((offs[y],ay))
 else:
  ak=[[]for _ in rg(1<<(k+1))]
  for y,ay in di:
   ak[dj[y]].append((offs[y],ay))
 if type(ak)is dict:
  qp=list(ak.items())
 else:
  qp=[(key,g)for key,g in en(ak)if g]
 ap=(qp,ak);I[1][k]=ap;return ap
def ej(I):
 ap=I[2]
 if ap is not None:return ap
 cl={}
 for y,ay in I[0]:
  cl[y]=cl.get(y,0.)+ay
 I[2]=cl;return cl
gl={}
def ek(A,a):
 fn=[]
 for d in rg(3):
  for i in rg(3):
   for me in rg(2):
    I=A[d][i][me]
    if I[0]:
     qr=1 if me else-1;wv=qr if a%2 else-qr;fn.append((d,i,me,0 if wv==1 else 1,I))
 return fn
def mf(ww,B,a,l,bt,cu,a_prep=True,b_unit=False):
 qs=[0.,0.,0.];fn=gl.get((a,l,bt))
 if fn is None:
  merges=[(a+l-2*k-1,k,l-k)for k in rg(mn(a,l))if a+l-2*k-1<=bt];fn=(a+l<=bt,merges);gl[a,l,bt]=fn
 ru,merges=fn
 for d,i,me,uz,cn in ww:
  Bd=B[d]
  if ru:
   el=Bd[uz];al=el[0]
   if al:
    ao=cu[a+l][i][me]
    if b_unit:
     for x,aw in cn[0]:
      ad=x<<l
      for y,ay in al:
       ao[ad+y]+=aw
    else:
     for x,aw in cn[0]:
      ad=x<<l
      for y,ay in al:
       ao[ad+y]+=aw*ay
  el=Bd[1-uz]
  if not el[0]:continue
  for L,k,jo in merges:
   ao=cu[L][i][me];ap=el[1].get(k)
   if ap is None:ap=pl(el,l,k)
   ny,bgroups=ap
   if a_prep:
    cx=cn[1].get(k)
    if cx is None:
     cx=pk(cn,k,a)
    if type(cx)is dict:
     zo=cx.get
     for key,al in ny:
      ca=zo(key)
      if not ca:continue
      if b_unit:
       for fo,aw in ca:
        ad=fo<<jo
        for be,ay in al:
         ao[ad+be]+=aw
      else:
       for fo,aw in ca:
        ad=fo<<jo
        for be,ay in al:
         ao[ad+be]+=aw*ay
    else:
     for key,al in ny:
      ca=cx[key]
      if not ca:continue
      if b_unit:
       for fo,aw in ca:
        ad=fo<<jo
        for be,ay in al:
         ao[ad+be]+=aw
      else:
       for fo,aw in ca:
        ad=fo<<jo
        for be,ay in al:
         ao[ad+be]+=aw*ay
   else:
    gi=(1<<k)-1;gj=fm[k];zq=bgroups.get if type(bgroups)is dict else bgroups.__getitem__
    for x,aw in cn[0]:
     key=(((x>>k)&1)<<k)|gj[x&gi];al=zq(key)
     if not al:continue
     ad=(x>>(k+1))<<jo
     if b_unit:
      for be,ay in al:
       ao[ad+be]+=aw
     else:
      for be,ay in al:
       ao[ad+be]+=aw*ay
  if a<l:
   L=l-a
   if L<=bt:
    qt=1 if(1-uz)else-1;wz=(1 if qt==1 else 0)if a%2==0 else(0 if qt==1 else 1);ao=cu[L][i][wz];hz=cn[2]
    if hz is None:
     hz=[0.]*(1<<a);mg=fm[a]
     for x,aw in cn[0]:
      hz[mg[x]]+=aw
     cn[2]=hz
    hk=(1<<L)-1
    for y,ay in el[0]:
     aw=hz[y>>L]
     if aw:
      ao[y&hk]+=aw*ay
  elif a>l:
   L=a-l
   if L<=bt:
    ao=cu[L][i][me];cl=ej(el);xa=fm[l];xb=(1<<l)-1;va=cl.get
    for x,aw in cn[0]:
     ay=va(xa[x&xb])
     if ay:
      ao[x>>l]+=aw*ay
  else:
   cl=ej(el);mg=fm[a];va=cl.get;bj=0.
   for x,aw in cn[0]:
    ay=va(mg[x])
    if ay:bj+=aw*ay
   qs[i]+=bj
 return qs
def go(ew):
 return{L:[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]for L in ew}
def ky(bt):
 cu={}
 for L in rg(1,bt+1):
  cu[L]=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)]
 return cu
def cy(x,ch):
 return Fr(int(round(x*ch)),ch)
def gp():
 dz={}
 for k,v in(("beta",gz),("chi",chi),("C",C),("D",D),("z",z),("nu",sv),("r",rpar)):
  dz[k]=cy(v,10**12)
 dz["tau"]=[cy(v,10**12)for v in mw];dz["eps4"]=[cy(v,10**12)for v in lj];dz["scales"]=[cy(v,10**12)for v in scales];b_,nz,xc,zr,z_=dz["beta"],dz["chi"],dz["C"],dz["D"],dz["z"];co=1-b_;ax=co-Fr(2,3);u=[co*xc+nz*(1-xc)/2,None,(co-nz/2)*zr,None];u[1]=ax+Fr(2,3)*xc-Fr(1,3)*zr-u[0];u[3]=Fr(2,3)-Fr(2,3)*xc+Fr(1,3)*zr-u[2]
 def jg(k):
  v=[dz["tau"][t]**k*u[t]+(dz["eps4"][t]if k==2 else 0)for t in rg(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
 ly,Xc=jg(1),jg(2);hf=2*(ly[0]+ly[1])/co-1;aj=(Xc[0]+Xc[1])/hf-co;aq=Xc[2]/hf;w=[]
 for jp in dz["scales"]:
  ch=(2*jp-jp*jp*(co+aj)/co**2+z_*jp*dz["nu"]/co**2);assert ch>0;w.append(Fr(math.ceil(Fr(2**58,1)/ch),2**58))
 rr=dz["r"];bd=1/(su((1-rr)*rr**i*w[i]for i in rg(9))+w[9]*rr**9);cs=[Fr(0)]+[bd*(1-rr)*rr**(n-1)*w[mn(n,10)-1]for n in rg(1,81)];ji=bd*(su(dz["scales"][i]*w[i]*(1-rr)*rr**i for i in rg(9))+dz["scales"][9]*w[9]*rr**9);ow=81*rr/((1+rr)*(2+rr)**2);df=ck["SPLw"];nw=8;ma=su(cs[1:nw+1]);dg=nz*(1-ma**2);xd=[];ia={}
 for i in rg(3):
  bj=Fr(0)
  for n in rg(1,nw+1):
   vb=[]
   for H in rg(1<<n):
    pj=ef[n,i][H];r=0
    for k in rg(cb[n]):
     r=2*r+1-((H>>k)&1)
    vb.append(nz-cy(df[pj][n][n][r][r],10**9))
   dn=cs[n]**2*su(vb)/2**(2*n+1);ia[i,n]=dn;bj+=dn
  xd.append(bj)
 dh=su(xd)/3;uw=[dh-xd[i]for i in rg(3)];de=ck["extra"];gf=ck["fstar"];vc=[flo(v)for v in cs]+[0.]*20;jp=[0.]+[flo(dz["scales"][mn(n,10)-1])for n in rg(1,100)];bf,ye,vd,rho_f=flo(nz),flo(z_),flo(aq),flo(co);rw=mx(ab(v)for v in cg.values());mh=bf+(ye+vd*rw+gf)/rho_f**2;R=[0.]*81;pn=[0.]*81;gq=[];fp=0.
 for n in rg(1,61):
  for m in rg(1,61):
   im=0. if(n<=nw and m<=nw)else bf;nd=mn(n,m);kz=[(.5,n+m,0),(2.**(-1-nd),ab(n-m),1)];kz+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in rg(nd)];ad=vc[n]*vc[m];nk=jp[n]*jp[m]/rho_f**2
   for zt,J,j in kz:
    zu=im+nk*(ye+vd*(cg.get((n,m,j),0.)if n<=15 and m<=15 else 0.)+(de[n][m][j]if n<=15 and m<=15 else 0.));hc=ad*zt*zu
    if J<=80:
     R[J]+=hc;pn[J]+=ab(hc)
    if J>=1:
     gq.append(hc);fp+=ab(hc)
 oa=flo(bd*w[9]*rr**60)*(1+1e-12);gr=mh*2*oa;zw=[R[j]-(pn[j]*2e-13+gr+1e-18)for j in rg(81)];zx=[R[j]+(pn[j]*2e-13+gr+1e-18)for j in rg(81)];jq=math.fsum(gq);la=jq-(fp*2e-13+gr);lc=jq+(fp*2e-13+gr);ob=flo(1-b_-dg-dh)+la;ve=flo(1-b_-dg-dh)+lc;assert ob>0;hl=math.nextafter(1/ve,-math.inf)*(1-1e-12);hm=math.nextafter(1/ob,math.inf)*(1+1e-12);xe=.5*(hl+hm);jr=[];js=[]
 for i in rg(3):
  qu=flo(uw[i]);jr.append(math.nextafter((1+(hl if qu>=0 else hm)*qu)/3,-math.inf)*(1-1e-12));js.append(math.nextafter((1+(hm if qu>=0 else hl)*qu)/3,math.inf)*(1+1e-12))
 xf=[.5*(jr[i]+js[i])for i in rg(3)];zy=[math.nextafter((1-jr[i])*jr[i]+2*hl/9,-math.inf)*(1-1e-12)for i in rg(3)];zz=[math.nextafter((1-js[i])*js[i]+2*hm/9,math.inf)*(1+1e-12)for i in rg(3)];kg=flo(bd*ow);fq=math.nextafter(hl*kg,-math.inf)*(1-1e-12);G_hi=math.nextafter(hm*kg,math.inf)*(1+1e-12);return{"ex":dz,"rho":co,"a":ax,"s0":hf,"epar":aj,"hgeom":aq,"kappa":bd,"pi":cs,"abar":ji,"xibar":dg,"Di":xd,"Omega":dh,"ci":uw,"disc_by_n":ia,"R_mid":R,"R_lo":zw,"R_hi":zx,"sumR_lo":la,"sumR_hi":lc,"t_lo":hl,"t_hi":hm,"t_mid":xe,"B_lo":jr,"B_hi":js,"B_mid":xf,"W_lo":zy,"W_hi":zz,"G_lo":fq,"G_hi":G_hi,"pi_lo":[math.nextafter(flo(v),-math.inf)*(1-1e-12)for v in cs],"pi_hi":[math.nextafter(flo(v),math.inf)*(1+1e-12)for v in cs],"pi_mid":[flo(v)for v in cs],"fstar":gf}
K=gp()
def vf(n,H):
 oc=cb[n];return H>>(n-oc)if oc else 0
def rx(n,H):
 r=0
 for k in rg(cb[n]):
  r=2*r+1-((H>>k)&1)
 return r
def fr():
 df=ck["SPLw"];ni=ck["Jt"];bf,a_f=chi,flo(K["a"]);Y={a:[[K["pi_mid"][a]/(3*2**a)]*(1<<a)for _ in rg(3)]for a in rg(1,16)};M={a:[[0.]*(1<<a)for _ in rg(3)]for a in rg(1,16)};em=[0.]*3;gs=[0.]*3;dk=(K["t_hi"]-K["t_lo"])/(2*K["t_mid"]);iw=math.inf;cm=math.inf;ft=[None]+[[[[[[]for _ in rg(2)]for _ in rg(W[n]if n<=8 else 1)]for _ in rg(3)]for _ in rg(3)]for n in rg(1,16)];fu=[None]+[[[[[]for _ in rg(2)]for _ in rg(W[m]if m<=8 else 1)]for _ in rg(3)]for m in rg(1,16)];ki=[None]+[[rx(n,H)for H in rg(1<<n)]if n<=8 else None for n in rg(1,16)];mi=[None]+[[vf(m,H)for H in rg(1<<m)]if m<=8 else None for m in rg(1,16)]
 for n in rg(1,16):
  tb=ki[n]
  for i in rg(3):
   ea=by[n,i];tm=ef[n,i];ba=ft[n][i]
   for H in rg(1<<n):
    s=1 if ea[H]>0 else 0;yu=tb[H]if tb is not None else 0;ba[tm[H]][yu][s].append(H)
 for m in rg(1,16):
  to=mi[m]
  for d in rg(3):
   ea=by[m,d];bb=fu[m][d]
   for H in rg(1<<m):
    s=1 if ea[H]>0 else 0;yx=to[H]if to is not None else 0;bb[yx][s].append(H)
 ld={}
 def od(m,dl,bu):
  key=(m,dl,bu);ap=ld.get(key)
  if ap is not None:return ap
  po=K["pi_mid"][m]/(3*2**m);B=[]
  for d in rg(3):
   do=[]
   for sB in rg(2):
    cz=1-sB if bu==2 else sB
    if dl is None:
     xg=[]
     for q in rg(W[m]if m<=8 else 1):
      xg.extend(fu[m][d][q][cz])
    else:
     xg=fu[m][d][dl][cz]
    do.append([[(y,1.)for y in xg],{},None,po*ln(xg)])
   B.append(do)
  ld[key]=B;return B
 for n in rg(1,15):
  for m in rg(1,16-n):
   hn=n<=8 and m<=8;bo=hn;im=0. if hn else bf;ew=[L for L in rg(ab(n-m),n+m+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];mj=go(ew)
   if bo:
    xh,qm=W[n],W[m];f=[[[(bf-df[d][n][m][p][r]-im)/2 for r in rg(qm)]for p in rg(xh)]for d in rg(3)];iw=mn(iw,mn(v for d in rg(3)for I in f[d]for v in I));mk=[[[3*K["t_mid"]*(a_f-im-f[d][p][r])+(3*K["t_mid"]*ni[d][n][m][p][r]if n<=4 and m<=4 else 0.)for r in rg(qm)]for p in rg(xh)]for d in rg(3)];cm=mn(cm,mn(v for d in rg(3)for I in mk[d]for v in I));assert iw>= -1e-15 and cm>=0
    for d in rg(3):
     for p in rg(xh):
      for r in rg(qm):
       for vg,dc in((mk[d][p][r],3*K["t_mid"]*1e-15),(3*K["t_mid"]*f[d][p][r]/2,3*K["t_mid"]*1e-15/2)):
        if vg>0:
         dk=mx(dk,dc/vg)
    po=K["pi_mid"][n]/(3*2**n)*K["pi_mid"][m]/(3*2**m)
    for bu in rg(3):
     for dl in rg(qm):
      A=hg()
      for d in rg(3):
       for i in rg(3):
        for p in rg(xh):
         vg=mk[d][p][dl]if bu==0 else 3*K["t_mid"]*f[d][p][dl]/2
         if vg==0:continue
         us=po*vg
         for cz in rg(2):
          vh=ft[n][i][d][p][cz]
          if not vh:continue
          me=1-cz if bu==1 else cz;I=A[d][i][me];I[0].extend([(x,us)for x in vh])
      ib=mf(ek(A,n),od(m,dl,bu),n,m,15,mj,a_prep=False,b_unit=True)
      for i in rg(3):
       if hn:
        gs[i]+=ib[i]
       else:
        em[i]+=ib[i]
   else:
    ar=3*K["t_mid"]*(a_f-bf);assert ar>=0;po=K["pi_mid"][n]/(3*2**n)*ar*K["pi_mid"][m]/(3*2**m);A=hg()
    for d in rg(3):
     for i in rg(3):
      for p in rg(W[n]if n<=8 else 1):
       for s in rg(2):
        vh=ft[n][i][d][p][s]
        if not vh:continue
        I=A[d][i][s];I[0].extend([(x,po)for x in vh])
    ib=mf(ek(A,n),od(m,None,0),n,m,15,mj,a_prep=False,b_unit=True)
    for i in rg(3):em[i]+=ib[i]
   for L in ew:
    for i in rg(3):
     r0,r1=mj[L][i][0],mj[L][i][1];Mi=M[L][i];M[L][i]=[vi+x+y for vi,x,y in zp(Mi,r0,r1)]
 for j in rg(1,16):
  if K["R_mid"][j]==0:continue
  assert K["R_lo"][j]>0;dk=mx(dk,(K["R_hi"][j]-K["R_lo"][j])/(2*K["R_mid"][j]));add=K["t_mid"]*K["R_mid"][j]/(3*2**j)
  for i in rg(3):
   M[j][i]=[vi+add for vi in M[j][i]]
 dk+=1e-9;assert dk<1e-4;return{"Y":Y,"M":M,"delta":dk,"empty_ret":em,"empty_disc":gs,"f_min":iw,"coef0_min":cm}
bl=fr();ml=(0,3,5);oe=[None]*11;oe[0]=[[[0],[0]]for _ in rg(3)]
for fy in rg(1,11):
 jd=[]
 for ha in rg(3):
  qv=[]
  for _s in rg(2):
   _sgn=1 if _s else-1;ee=[0]*(1<<fy);xj=1<<(fy-1)
   for vj in rg(2):
    fz=ha+1+vj
    if fz>=3:fz-=3
    ry=_sgn*(ml[fz]-ml[ha]);_sub=oe[fy-1][fz][1-_s];xk=vj*xj
    for br,oo in en(_sub):
     ee[xk+br]=ry+oo
   qv.append(ee)
  jd.append(qv)
 oe[fy]=jd
def dq(L,i,dy):
 eo=L//2;at=L-eo;dr=1 if dy>0 else 0;lo_s=dr^(eo&1);return(oe[eo][i][dr],[oe[at][c][lo_s]for c in rg(3)],[(i+eo+qb[io])%3 for io in rg(1<<eo)],at,(1<<at)-1)
def kj():
 d=bl["delta"];ix=0.;qw=0.;S=[Fr(0)]*16
 for n in rg(1,16):
  bj=0
  for i in rg(3):
   ea=by[n,i]
   for dy in(-1,1):
    jt,gt,ep,at,lo_mask=dq(n,i,dy);bj+=su(jt[H>>at]+gt[ep[H>>at]][H&lo_mask]for H in rg(1<<n)if ea[H]==dy)
  S[n]=Fr(bj,3*2**n);assert S[n]>=0
 for a in rg(1,16):
  for i in rg(3):
   tabs={dy:dq(a,i,dy)for dy in(-1,1)};ea=by[a,i];Mi=bl["M"][a][i]
   for H in rg(1<<a):
    jt,gt,ep,at,lo_mask=tabs[ea[H]];io=H>>at;ph=jt[io]+gt[ep[io]][H&lo_mask];oc=Mi[H];ix+=oc*ph*((1-d)if ph>0 else(1+d));qw+=oc*ab(ph)
 ix-=qw*1e-12;qx=su(K["pi_lo"][n]*flo(S[n])for n in rg(1,16));bf,a_f=chi,flo(K["a"]);pq=mn(ck["SPLw"][d][n][m][p][r]for d in rg(3)for n in rg(1,9)for m in rg(1,9)for p in rg(W[n])for r in rg(W[m]));sa=mx(0.,(bf-pq)/2);mm=0.
 for n in rg(1,41):
  for m in rg(1,41):
   if n+m<=15:continue
   im=0. if(n<=8 and m<=8)else bf;eq=sa if(n<=8 and m<=8)else 0.;ar=a_f-im-eq
   if ar<=0:continue
   Sn=flo(S[n])if n<=15 else 0.;yn=flo(S[m])if m<=15 else 0.;mm+=ar*K["pi_lo"][n]*K["pi_lo"][m]*(Sn+yn)
 mm*=K["t_lo"];xl=ix+4*K["t_lo"]/3*qx+mm;return xl,ix,qx,mm
qy,xm,xn,OMIT_DRIFT=kj()
def of(ip):
 def hz(xo):
  cu=[]
  for a in rg(1,16):
   for i in rg(3):
    ho={};I=xo[a][i];ea=by[a,i];tm=ef[a,i]
    for H in rg(1<<a):
     oc=I[H]*ip
     if oc==0:continue
     eb=1 if ea[H]>0 else 0;eq=(H>>(a-1))&1;gu=eb if a%2==1 else 1-eb;key=(tm[H],eb,eq,gu,H&1);ho[key]=ho.get(key,0.)+oc
    for(j,eb,eq,gu,iq),ae in ho.items():
     cu.append((i,j,a,eb,eq,gu,iq,ae))
  return cu
 return hz(bl["M"]),hz(bl["Y"])
def gv():
 bf,a_f=chi,flo(K["a"]);ey={};ez={};yomit={}
 for N in rg(16,61):
  bj=0.
  for n in rg(1,N):
   m=N-n;im=0. if(n<=8 and m<=8)else bf;bj+=(a_f-im)*K["pi_hi"][n]*K["pi_hi"][m]
  ey[N]=K["t_hi"]/3*bj;ez[N]=K["t_hi"]*mx(K["R_hi"][N],0.)/3;yomit[N]=K["pi_hi"][N]/3
 mo={i:{}for i in rg(3)}
 for i in rg(3):
  for n in rg(1,9):
   if 2*n>15:
    mo[i][2*n]=K["t_lo"]*flo(K["disc_by_n"][i,n])/3
 return ey,mo,ez,yomit
def ir():
 se,trans_Y=of(1+bl["delta"]);tM=[[t for t in se if t[0]==i]for i in rg(3)];tY=[[t for t in trans_Y if t[0]==i]for i in rg(3)];ey,mo,ez,yomit=gv();ps=[1-K["B_lo"][j]for j in rg(3)];pt=[bl["empty_ret"][i]*(1+bl["delta"])for i in rg(3)]
 def ju(u,n,eb,eq,gu,iq):
  if n==1 and u!=4 and u//2==eb:
   yf=(u%2+1)+(eq+1);return 0,(4 if yf==3 else eb*2+(yf%3-1))
  fd=n-1+(1 if u!=4 else 0)
  if u!=4 and u//2==eb:
   fd-=1+(1 if u%2!=eq else 0)
  return fd,gu*2+iq
 fg={};vk=ju
 def ju(u,n,eb,eq,gu,iq):
  key=(u,n,eb,eq,gu,iq);ap=fg.get(key)
  if ap is None:
   ap=vk(u,n,eb,eq,gu,iq);fg[key]=ap
  return ap
 sf=[[[0.]*18 for _ in rg(5)]for _ in rg(3)];ds=0.
 for r in rg(18):
  si=[[0.]*15 for _ in rg(15)];gw=[0.]*15
  for i in rg(3):
   for u in rg(5):
    fv=i*5+u
    for(ii,j,n,eb,eq,gu,iq,ae)in tM[i]:
     fd,u2=ju(u,n,eb,eq,gu,iq);dl=mx(r-fd,0);er=0 if u2==4 else 1;gw[fv]+=ae*(mx(fd-r,0)+ps[j]*mx(er-dl,0))
     if dl==r:si[fv][j*5+u2]+=ae
     else:gw[fv]+=ae*sf[j][u2][dl]
    ae=pt[i]
    if ae:
     flush=0 if u==4 else 1;gw[fv]+=ae*ps[i]*mx(flush-r,0);si[fv][i*5+u]+=ae
    for(ii,j,n,eb,eq,gu,iq,ae)in tY[i]:
     fd,u2=ju(u,n,eb,eq,gu,iq);er=0 if u2==4 else 1;gw[fv]+=(2*K["t_hi"]/3)*ae*mx(fd+er-r,0)
    for N in rg(16,61):
     ae=ey[N]-mo[i].get(N,0.)+ez[N]
     if ae>0:
      fd=N+1;dl=mx(r-fd,0);gw[fv]+=ae*mx(fd-r,0)
      if dl==r:
       for j in rg(3):si[fv][j*5+4]+=ae
      else:
       gw[fv]+=ae*mx(sf[j][4][dl]for j in rg(3))
     gw[fv]+=(2*K["t_hi"]/3)*yomit[N]*mx(N+1-r,0)
  eg=mx(su(I)for I in si);ds=mx(ds,eg);assert eg<.5;pu,_=gd([[(1. if ax==b_ else 0.)-si[ax][b_]for b_ in rg(15)]for ax in rg(15)],[[v]for v in gw]);pu=[I[0]for I in pu];ag=mx(gw[ax]+su(si[ax][b_]*pu[b_]for b_ in rg(15))-pu[ax]for ax in rg(15))
  if ag>0:
   pu=[v+ag/(1-eg)for v in pu]
  for i in rg(3):
   for u in rg(5):
    sf[i][u][r]=pu[i*5+u]*(1+1e-9)+1e-15
 G1=[[[0.]*18 for _ in rg(5)]for _ in rg(3)]
 for r in rg(18):
  for i in rg(3):
   for u in rg(5):
    bj=0.
    for(ii,j,n,eb,eq,gu,iq,ae)in tY[i]:
     fd,u2=ju(u,n,eb,eq,gu,iq);dl=mx(r-fd,0);er=0 if u2==4 else 1;bj+=ae*(mx(fd-r,0)+ps[j]*mx(er-dl,0)+sf[j][u2][dl])
    for N in rg(16,61):
     fd=N+1;dl=mx(r-fd,0);bj+=yomit[N]*(mx(fd-r,0)+mx(sf[j][4][dl]for j in rg(3)))
    G1[i][u][r]=bj*(1+1e-9)+1e-15
 og=[(((1-K["B_lo"][i])*sf[i][4][17]+2*K["t_hi"]/3*G1[i][4][17])/K["W_lo"][i])*(1+1e-9)+1e-14 for i in rg(3)];return og,ds
ic,EXCESS_ROWSUM=ir();id=2.** -ac["prune_offset"]if ac["prune_offset"]else 4e-12;ie=ac["block_tol"];dt=ac["lmax"];bn=ac["e_grade"]
def oh(oj):
 A={};ae={}
 for a in rg(1,16):
  A[a]=hg();ae[a]=[0.]*3
  for i in rg(3):
   I=oj[a][i];ea=by[a,i];tm=ef[a,i]
   for H in rg(1<<a):
    v=I[H]
    if v:
     d=tm[H];s=1 if ea[H]>0 else 0;A[a][d][i][s][0].append((H,v));ae[a][d]+=v
 for a in A:A[a]=ek(A[a],a)
 return A,ae
def le(bp):
 return[bp[d][0][3]+bp[d][1][3]for d in rg(3)]
def sj():
 vl=id;qz=K["t_lo"];yg=bl["delta"];ok={a:[[v*(1-yg)for v in bl["M"][a][i]]for i in rg(3)]for a in rg(1,16)};vm={a:[[v*(1-yg)for v in bl["Y"][a][i]]for i in rg(3)]for a in rg(1,16)};jv=[1-K["B_hi"][j]for j in rg(3)];AM,massAM=oh(ok);iy={}
 for a in rg(1,16):
  iy[a]=[]
  for i in rg(3):
   cq=1.5*jv[i];iy[a].append([cq*vi+qz*po for vi,po in zp(ok[a][i],vm[a][i])])
 AP,massAP=oh(iy);bw=0.;jw=0;hq=0;F=[None]*(bn+1);gx=[None]*(bn+1);mp=[None]*(bn+1)
 for g in rg(1,bn+1):
  bt=dt-1 if g==bn and g>=dt else g;ra=ky(bt);ig=[0.]*3
  if g<=15 and g<=bt:
   vn=2*qz/3
   for i in rg(3):
    ea=by[g,i];tm=ef[g,i];do=ra[g][i];jx=ok[g][i];mq=vm[g][i]
    for H in rg(1<<g):
     s=1 if ea[H]>0 else 0;do[s][H]+=vn*mq[H]+jx[H]*jv[tm[H]]
  for a in rg(1,mn(g,15)+1):
   b=g-a
   if b<1 or F[b]is None:continue
   if any(gx[b]):
    for i in rg(3):
     ea=by[a,i];tm=ef[a,i];do=ra[a][i];jx=ok[a][i];fe=gx[b]
     for H in rg(1<<a):
      s=1 if ea[H]>0 else 0;do[s][H]+=jx[H]*fe[tm[H]]
   for l,bp in F[b].items():
    pw=mp[b][l];fa=massAM[a][0]*pw[0]+massAM[a][1]*pw[1]+massAM[a][2]*pw[2];jw+=1
    if fa<ie:
     bw+=fa;hq+=1;continue
    ib=mf(AM[a],bp,a,l,bt,ra)
    for i in rg(3):ig[i]+=ib[i]
  Fg={};yh={}
  for L in rg(1,bt+1):
   bp=[[None,None]for _ in rg(3)];jy=False
   for i in rg(3):
    for s in rg(2):
     I=ra[L][i][s];bs=[(H,v)for H,v in en(I)if v>=vl];bq=su(v for _,v in bs);bw+=su(I)-bq
     if bs:
      jy=True;bp[i][s]=[bs,{},None,bq]
     else:
      bp[i][s]=[[],{},None,0.]
   if jy:
    Fg[L]=bp;yh[L]=le(bp)
  F[g]=Fg;gx[g]=ig;mp[g]=yh
 du=[0.]*3;dv={}
 for g in rg(1,bn+1):
  for i in rg(3):du[i]+=gx[g][i]
  for L,bp in F[g].items():
   if L>=dt:continue
   cj=dv.get(L)
   if cj is None:
    cj=[[[0.]*(1<<L)for _ in rg(2)]for _ in rg(3)];dv[L]=cj
   for d in rg(3):
    for s in rg(2):
     I=bp[d][s];arow=cj[d][s]
     for H,v in I[0]:
      arow[H]+=v
 del F,mp;lf={};ih={}
 for L,cj in dv.items():
  bp=[[None,None]for _ in rg(3)]
  for d in rg(3):
   for s in rg(2):
    I=cj[d][s];bs=[(H,v)for H,v in en(I)if v>=vl];bq=su(v for _,v in bs);bw+=su(I)-bq;bp[d][s]=[bs,{},None,bq]
  lf[L]=bp;ih[L]=le(bp)
 del dv;Z=ky(dt);ol=[0.]*3
 for a in rg(1,16):
  vn=2*qz/3
  for i in rg(3):
   ea=by[a,i];tm=ef[a,i];do=Z[a][i];jx=ok[a][i];mq=vm[a][i];il=jv[i]
   for H in rg(1<<a):
    s=1 if ea[H]>0 else 0;do[s][H]+=1.5*il*(jx[H]*jv[tm[H]]+vn*mq[H])+qz*mq[H]*jv[tm[H]]
   if any(du):
    Prow=iy[a][i]
    for H in rg(1<<a):
     s=1 if ea[H]>0 else 0;do[s][H]+=Prow[H]*du[tm[H]]
  for l,bp in lf.items():
   pw=ih[l];fa=(massAP[a][0]*pw[0]+massAP[a][1]*pw[1]+massAP[a][2]*pw[2])/3.;jw+=1
   if a+l>dt:
    bw+=fa;continue
   if fa<ie:
    bw+=fa;hq+=1;continue
   ib=mf(AP[a],bp,a,l,dt,Z)
   for i in rg(3):ol[i]+=ib[i]
 cq=[2/(3*K["W_hi"][i])*(1-1e-9)for i in rg(3)];mr=[ol[i]*cq[i]for i in rg(3)];es={};az={};lg=[0.]*3
 for L in rg(1,dt+1):
  for i in rg(3):
   tol=5e-14/cq[i]
   for dr in rg(2):
    I=Z[L][i][dr];bs=[(H,v)for H,v in en(I)if v>=tol];es[L,i,dr]=bs;lh=su(I);px=(lh-su(v for _,v in bs))*cq[i];az[i,L]=az.get((i,L),0.)+px;lg[i]+=lh*cq[i]
 return(Z,mr,cq,bw,jw,hq,es,az,lg)
(ZARR,bg,FAC,sk,vo,sn,jz,om,so)=sj()
def kl(i,Lcap=90):
 rb=10*Lcap+1;be=5*Lcap;rd=2.**(-303/8);pow8=[2.**(k/8)for k in rg(-2100,1)];from operator import mul as _mul
 for dy in(1,-1):
  fv=[[0.]*rb for _ in rg(3)];fv[i][be]=1.
  for L in rg(1,Lcap+1):
   vp=dy if(L-1)%2==0 else-dy;yi=[[0.]*rb for _ in rg(3)];vq=be-5*(L-1);io=be+5*(L-1)+1
   for c in rg(3):
    I=fv[c];re=I[vq:io]
    if not any(re):continue
    for inc in(1,2):
     nc=(c+inc)%3;dphi=vp*(ml[nc]-ml[c]);vr=yi[nc];rf=vq+dphi;vr[rf:rf+ln(re)]=[x+y for x,y in zp(vr[rf:rf+ln(re)],re)]
   fv=yi;ad= -17*mx(L-17,0)-303;vq=be-5*L;io=be+5*L+1;sq=pow8[vq-be+ad+2100:io-be+ad+2100]
   for c in rg(3):
    rd+=su(map(_mul,fv[c][vq:io],sq))
 rate=1.+(5.-17)/8;xp=2.**(1+(Lcap+1)+(5*(Lcap+1)-17*(Lcap+1-17)-303)/8);ou=xp/(1-2.**rate);return(rd+ou)*(1+1e-12)+1e-18
def vs():
 bh=[0.]*3;iz=[0.]*3;et=[0.]*3;bs=[0]*3;az=om;ka={};dx=[0.]*3;gy=[bg[i]+so[i]for i in rg(3)];log2=math.log2;vt=[2.**((v-303)/8)for v in rg(-100,101)]
 for(i,L),px in az.items():et[i]+=px
 for L in rg(1,dt+1):
  Lq=mx(L-17,0);ka[L]=5*L-17*Lq
  for i in rg(3):
   cq=FAC[i]
   for dr,dy in en((-1,1)):
    jt,gt,ep,at,lo_mask=dq(L,i,dy);li=jz[L,i,dr];bs[i]+=ln(li);yj=0.;sp=0.;eu=0.
    for H,tx in li:
     p=tx*cq;io=H>>at;v=jt[io]+gt[ep[io]][H&lo_mask]-17*Lq;b_=vt[v+100]
     if p>b_:
      vu= -log2(p)+v/8;eu+=p-b_
     else:
      vu=303/8
     yj+=p*vu;sp+=p
    bh[i]+=yj;iz[i]+=52.2*sp;dx[i]+=eu
 for(i,L),px in az.items():
  bh[i]+=px*(-math.log2(5e-14)+ka[L]/8);iz[i]+=px*(ab(math.log2(5e-14))+ab(ka[L])/8);dx[i]+=px
 b0=2.**(-303/8)
 for i in rg(3):
  jk=mx(bg[i],b0);vu= -math.log2(jk);bh[i]+=bg[i]*vu;iz[i]+=ab(bg[i]*vu);dx[i]+=mx(bg[i]-b0,0.)
 iu=[bh[i]+iz[i]*1e-12+1e-13 for i in rg(3)];mt=[1-gy[i]+1e-12 for i in rg(3)];assert all(0<v<.1 for v in mt),mt;Zi=[];rh=[]
 for i in rg(3):
  sb=kl(i);rh.append(sb);Zi.append(sb+dx[i]*(1+1e-12)+1e-15)
 kb=[1+iu[i]+303*mt[i]/8+17*ic[i]/8+math.log2(Zi[i])+1e-12 for i in rg(3)];assert all(v>0 for v in kb);h=.5*(su(K["W_hi"][i]*kb[i]for i in rg(3))-qy/8)+1e-12;return{"h":h,"inside":kb,"sum_phat_c":bh,"d":mt,"Zi":Zi,"sum_b":rh,"total_mass":gy,"dropped_mass":et,"kept":bs}
CH=vs()
def main():
 m=ck["margins"];vv=ac["floors"]
 for k in m:
  assert m[k]>vv.get(k,0.),(k,m[k])
 assert ck["resid"]<1e-11,ck["resid"];assert flo(K["abar"])>sv;fq,h=K["G_lo"],CH["h"];mu=h/fq;au=Fr(ac["gamma_num"],ac["gamma_den"]);hr=Fr(ac["c_num"],ac["c_den"]);assert fq>ac["g_floor"],fq;assert h<ac["h_ceil"],h;assert mu<flo(au),mu;assert(3*hr)**2*au<1;pr("c_claim =",flo(hr),"= %d/%d"%(ac["c_num"],ac["c_den"]),"gamma_claim =",flo(au),"(3c)^2*gamma =",flo((3*hr)**2*au));pr("G_lo = %.12f  G_hi = %.12f  G_float = %.12f"%(fq,K["G_hi"],ck["G"]));pr("h_rigorous = %.12f  gamma = %.12f  margin = %.3e"%(h,mu,flo(au)*fq-h));pr("t in [%.12f, %.12f]  sumR in [%.12f, %.12f]"%(K["t_lo"],K["t_hi"],K["sumR_lo"],K["sumR_hi"]));pr("B_mid =",["%.9f"%v for v in K["B_mid"]]," W_hi =",["%.9f"%v for v in K["W_hi"]]);pr("drift_lo = %.9f (phi_M %.9f phi_Y %.9f omit %.3e)"%(qy,xm,xn,OMIT_DRIFT));pr("e_pending =",["%.6e"%v for v in ic]," excess_rowsum = %.6f"%EXCESS_ROWSUM);pr("d =",["%.6e"%v for v in CH["d"]]," Zi-1 =",["%.3e"%(v-1)for v in CH["Zi"]]);pr("coef_delta = %.3e  f_min = %.3e  coef0_min = %.6f"%(bl["delta"],bl["f_min"],bl["coef0_min"]));pr("dropped_mass_bound = %.3e  blocks = %d skipped = %d"%(sk,vo,sn));pr("prune_offset = %s entry tol = %.3e E = %d Lmax = %d"%(ac["prune_offset"],id,bn,dt));pr("frame_err = %.3e %.3e  resid = %.3e"%(wa,ERR34,ck["resid"]));pr("pole_margins =",["%.6e"%v for v in ck["pole"]]);pr("i7_credit =",["%.6e"%v for v in ck["i7_credit"][:7]]," dstar = %.6e"%ck["dstar"])
 for k in sorted(m):
  pr("margin %-14s %.9e"%(k,m[k]))
 pr("abar = %.12f  nu = %.12f"%(flo(K["abar"]),sv));pr("ALL CHECKS PASSED  elapsed = %.2fs"%(time.time()-T0))
if __name__=="__main__":
 main()
