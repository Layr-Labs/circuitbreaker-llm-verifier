import base64,gc,json,math,struct,zlib;from decimal import Decimal as Dc,getcontext;getcontext().prec=50;gc.disable();from fractions import Fraction as Fr;rg=range;en=enumerate;flo=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip;msq=math.sqrt;mfs=math.fsum
NA=math.nextafter;INF=math.inf
def ivfr(fr,NA=NA):
 lo=flo(fr)
 while Fr(lo)>fr:lo=NA(lo,-INF)
 hi=flo(fr)
 while Fr(hi)<fr:hi=NA(hi,INF)
 return(lo,hi)
def iadd(a,b,NA=NA):return(NA(a[0]+b[0],-INF),NA(a[1]+b[1],INF))
def isub(a,b,NA=NA):return(NA(a[0]-b[1],-INF),NA(a[1]-b[0],INF))
def imul(a,b,NA=NA):
 a0,a1,b0,b1=a[0],a[1],b[0],b[1];w=a0*b0;x=a0*b1;y=a1*b0;z=a1*b1
 return(NA(mn(w,x,y,z),-INF),NA(mx(w,x,y,z),INF))
def idiv(a,b,NA=NA):
 assert b[0]>0 or b[1]<0;a0,a1,b0,b1=a[0],a[1],b[0],b[1];w=a0/b0;x=a0/b1;y=a1/b0;z=a1/b1
 return(NA(mn(w,x,y,z),-INF),NA(mx(w,x,y,z),INF))
def isqrt(a,NA=NA,msq=msq):
 assert a[0]>=0;lo=msq(a[0]);hi=msq(a[1])
 while lo*lo>a[0]:lo=NA(lo,-INF)
 while hi*hi<a[1]:hi=NA(hi,INF)
 for _ in rg(4):lo=NA(lo,-INF);hi=NA(hi,INF)
 return(lo,hi)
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
def isc(a,c,NA=NA):return(NA(c*a[0],-INF),NA(c*a[1],INF))if c>=0 else(NA(c*a[1],-INF),NA(c*a[0],INF))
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
def ilc(x,_LOGT=_LOGT,_f=math.frexp):
 m,e=_f(x);k=mn(int(m*1024)-512,511);m0=(512+k)/1024
 u=(m-m0)/m0;au=ab(u);tail=au**4/(4*(1-au))/0.69+1e-15
 v=u-u*u/2+u*u*u/3;v/=0.6931471805599453
 c=e+_LOGT[k]+v;w=tail+abs(c)*2.0**-50+1e-15
 return(c-w,c+w)
def ip8(k):
 v=IVPOW.get(k)
 if v is None:v=ipow2_8(k);IVPOW[k]=v
 return v
bt=list(rg(1<<18));ly=[1.]*(1<<15);lz={'arc0':'c-jGW0*U>0a|i3>F)9sx06cv9XXm+n05ggy?I`MBj(I~Ya7+>RJzy&kx*M}E0|Tgi058^L)-~%en)=Xr!Unc1pARDjMJWg=L<z7(jcq{)Rz+@o0RB(<27LhTuP4F{Sy)yY*DkSr07=AP&=AH+uW&~cpEDOU4SfJ`Q4bJ4>wN$>7CokJNH4`G@lPo(i8|PG4?%ZMlRel?P#0W21V<_UIFN8#OIw(H^*4n#y=+@Ap(;dJzA$SkV0{2YdMn&JGfVXv&OAa*xb`T605DiE`-1>hqE(w79V|{fcmrQLNGi{3@+416el*f0#xwbS05nYwE?I{)4*joth(s1@hkXD-t7*VvC0GAu5FQZwwmUWgcKLHFKx?BfAV$hI$0aK;?|j8IVGVs*DmEki;CT;ArDy|r<4h1{$~<8&Qa=r1BUiU)T`E)g6hBQgP(Jw*qdMh9Izuot*G73n9yxeLrzYY@S6&f9KE6S6|9fV?nR82fws%WYP;l&c5KyRb$Yd62{jT>Z;q~u9do;~C0})I-1VM*Fr8WaY5ksOsTR3|n-%&w2s6p|*XLD(L8^5}9r+apHFH@^<#dqpaEpe7PsX>b`0AhD%OIKDYNcY!#!YEcfMsX!MRYL4c>@uoDPfW8X?@jr4ff_C`D}w;I0eMz$khzF?aBx$6L{y1rWqklrK4}(FTxte%&QZ5%CUrzp=4LpU&NH6gQhfmbd^`nk>N%rAeoY@CbVL_TW-vBPCv~qEoh#~;<+GxAL2WLy;dq8^j(UVx1!nDgGga+pl~UqrHgh^tD`}Z?jV$3mdcr)cgl4;$5~*1Jjs','c12':'c-jGw0B`^Q)c>0QL;xlLuKw)*M*ijlT>TOP>iv8ISpA&-nEx{Wiv2MDvj5%z8Ug|W*8+P2x&e3omi*2BGXKB==KdN35dazi;{C<~wg1unzW+l0NdL?M?EKjM(gK<TTK>iX4gj+Jr2l9GTmdWtS^%v7I{()FRR44U$o{bX#{RJVeEu-~lKmF^_WgGJr2Rw_E>pJ','c34':'c-jq&u}cDR9L3-FH#j+ncvI1EgF=CVLxV%KxHyDEe?f?@H#CTZgi}LA98Slf5aMvd1rE{FBq@RoH#Uj&Clr+Mz2}cNecp%n_`{gryrJ-q@5teeOBT6df`v}l#f8l!ikzZ=7W$HtL!2PS8g0(uA%ue_PT``0Bb@UE9zSr6Asp$XRXkW~Fv7roH~7Ud>-@CKS45_%JCt~jJS+HTPmZ~e3`dCAF&+oTQ(tQIZGS7S^)>!ti7a9s$Q^y_M=Uc)SDdlMDSL3!EXta|)lfq`X`nk<=@!pAmzhpvtG+qYp}Eq)wDl3yJ(1{pB>','cc':'c-n1P3s@D^_Mi96UTSiQ)Qjl#B0eJX5|XJGP0<h)l@t+8;cAFH3_;Kk0SUYKMnf_)LPAAEL_t&}<szXHnIa~6@evV{62jqq=A1b*|1*!HaQ}VZ?>pbjI%}`J*V=2Z^_y)XeY>lP?uAbbyD4cUC5`vwSLAiys5ZWGuxr8w!-v_1j3DgMe!Qio%g4=7?4f^LF1c^Op8eKU=}B(!1pW;0Yk|*J9*&zqjdboS%r%3;N6_2!rco_Dj+Nr%Wya?m@GhXg0sLt*q*Ya>h@5Uyj_499%)0=*C+KT{&oe{hSBN@y<G>`*<U#6k$UIl^ub&IKn+(H5{@>of7n*^MJZ6wKNw9-#706saG3YhnR<>c-em>SuRglWhO6LXRulr4|6?DJxRHLtcR-W;9YyP__ykm^2!ygagk54l$uEWy(x-zyglQB_eYy2`xpda!Vlk|^VHMIhQFR(KHdz$gpgNk=&RR@*lGt!qJ-gdIc&jDWm{5Ig-$v<?eLT_d9V-NA;%c?RfWwKHRGh-9;ZY-I0i`*BFZ=J}8JtTVe5SOyy#BDgm1D^wY9JOpTHM7BDEd}^*V51L2vdptQeCtzwp%ZC$kkCzm6Wig`HD$;*l&457ooE@d5BLMXXF${?c8(p>Oc}Bg=nKV^j-w_|Cm*fGy5<<)DKajbq%Mp;aGj28H2m0N_+vFrmP(D=)i^NMn+>NN=&SBD=|p`{Lh2H*mVL&F@kXCSZQzDobeyZ9$ir}dI8Me(jdtolc62pUvBG%$DS0lLm|jA<#M9p-Q#DO&{|)StvFccEwjDR;F?S_~%T9y$=A+0(>R3+a#<kg_Ck(W@m_gap5{`4#XKhs%W0+!q)(8bFq0p$x(d6sM<tDUlRN#WXM9?z<_#x1CL593d1>`D>oP11uwjf{L$LMJ&`mkz8%}MC^m;5~VzPzMOb+Y{jca-fuN3DvY{9{pT2hvSaC5n-JFiXCE2R1uGOtB_0TMi2YpH(m_8h>vzf7O%tB;9y;IUHC8+4bsJyyhuha!{MP^Bi<~!@@}L9LBU)vy%%fxm3t~epz$V*$#&yzAA=Tm`PbRK~@5MWu@jJQ3S-bxqVD6{uaD~So=iQnR{t!F99+Ch4|ZOSpk~L2{k_CARp#%5iR<fY<w|&y)ds+n3)7UuR^ygk={w{a1!(_CejBlScK&&!7*<!q_Imvz&aIX{tfLJjxK+#Y-<9Vb5l6EiP&Xejt*hQ)X-Zpu|rb?Pa9#DqiT?hY$Ow_h3AEWeh_}X2FuM+W6ruZu(M~uh$xsj4t+LHF_<753@bs4^`?8p_?02(+H~$(GkN_iz49@NuSbWplt9f3(6c14PDavL_$V0W_-H|h%YwL*Fn2zx3Weym%`R*Db?Z?hi?&8-dDU8>;AM^hzf6WcNk(gwoN20j$xT?&qCB6Gb8J$&CZCiEE*&sytQqLSDHOq&cOOMMYB_fIFXmVB<Wuq!=U!Q7LHAPl=qg0Jz~&0zPr)ey+8NnqybY}TrzOD@^lUWC>9x18ZMMeugDB$)>aPI(8es1e)hzRCGIO^ZV&fooJG|)uj!U4Y5;~3p775G>c()ARb%4MH=)XrbgJIiX?S~eZ3t?V1bJL!Rbu`=#6bgK4-)L%FjiIGc__<abr4ybwLgq)1`2=h5#{M&bxLZopEyC+eIAsSPRYBM(XrC`5b_41e4u1Bs{mn;Uiw>4_LI)w+4;#t)U!YgEka;%X9<92Mz7Dd4;>A&V5uZZn2(rk}_Chu+*=?!4z2Xz~6vC~UpC>XtowW3jjy0E~)iC(E(z8yeJ`zU*h&{0um(RRJ`#o6O0s52|T}f$ed61q75jWB8YpCTH%c|tsPMvv$UU#29GMd3X@PtEHt&jLOhAt~dBQR*a1-g~m6l1=EvANpw#%mD16uo21MJ2-8065t3;z$CY1>e*|iZ|$rVeg)o9pr!&UD=;ZEMb^>x^g(4F$i~CAOvOzekpXuF6v3GaOt6N?yM-qOO6<9W?}Q!OjHdMG8S)g$Mu_-Cj#T24Us!x?|bl36YM$-fk&V{PPUw4gq;!4QxBhRhut=^r!gE|JDz^*NxTt6dz9l-bMfkNI5iv!oRv_VfF;3le#$swX@B{a=RzgI`Mo4+RDXcZ-F@~*McZQdXb|)Er}X!g^oB4h+Xvqrf`6WfCw_{b@i1(xrY5xTuU28!I>v67K}U#z6Ih!TLuUbp%CI%RNkd!IxtI<w49k%IQ?0)0XF3Ss0i>Y>Yr0DQ=t39>?OgnK7B$cltGPtE0692N6Mk}*3Av2lYbTsVQ*=9a!$y@0xhsTI1^AdW!Oc+^UW%=a5Pxx0?F;!gg^OkQQfsWGMEE>`dc#$TMm}|Y6TPNUb&VaGMh&Q8Y^MkT968TNRlts<357A50%uS4vtj<xN$)QgT$9PGWvUKd>qhJwr|QtZhLIi(gl9A1luk$F2=2ScLz6VM(sWE8sj2D4kqh04d5?*A9@6K_X}%f`XP7c`P|Z_zq?@({tM-D|LX1eohPhdakJ4waRKUq{)A4Dja~L~vzotC<D7^o>)V>^hWmRuwG*RHLxN`o5qGW}xea2D6(0W6LcRnoLiK<Mf^b)i+LR$y4JIQe03-7IjC9~xs`KX~!X>HwWfy>LvBg-v~yKX*(H?@t)7pt7ve>L!*r1G2Exf==G4G(_HB7T9NXcc1`yi0PimYh=%TaQo~O3}l|Mxxk}FCK*aYvHn)6Xp@;6Qy?!sT)TeFB1aV$%B6677x@f2My=6N)oiwJT*CTE}3e>KPo^!43@bTe}?fb;wIRrV{y(8yYeBGU{9@2LGJ`2`8X?MyY|WT#J7m5$>j!cd|3mm{v6r|%fm0n&|5VQfc4a3r!dO@CN*U)=WWle*<~3%N*PX3TWz>01#E+X+n0flb|$C#u%6ypiq1%69AClSJ%`Pm)SI+$<XCQg7|iaF7r$yE{X?ZZSKPNKsEC^uj~gCCJICDFuPU=c(%8`q=5!33O!YDHj~Z@z0eGL5jYJHgA601u`M@VA(utiBM*RCSSG*jSz7B1Np)Fe5rr=2MiC3~EPx(Ee72(YT<-JSblmIFYu6xs5IbqpWvs~)rw1nwhcv}zrZw_dg-~!YyP;%%`<nu0?q{F>(>1AF~-#Svq&CS~NC0;g^LM}9jt93!TIJE0KRM;OCTESK?nT6hM7pK0;mWM#(Y-rnvIugliPHGP#=h&0ud|;iK`=x^JB<Q}-maTtHHu$a!S3L<_CZnCz=;(A*ybt2!NOJYg+?^cLA3>a5A(LjN2g$U57IA|@(p~ghmQiRjUTh~>hQz1S$5QEirO3Mu<u?HzCMU!80xGPM4X<KHHM4;sY}{ywiIZ)9e~7E~Lr!x|@y=4xA}Z$<@N~mxRtRM~(d!G)P%q>8X5;!qq9L2OV@uguQw~+=FFLf2gCM!>5??n^lNwn6O6J*5?3@^O>2(MnCz~z5#hp(@GYXL1e&WCe`olzN{bQ!eT*vI7tA<)@Pt9;(Uh`%C?!?p|WAb+>9~wDYmp8|}?F^AUo(c>B5<}~}A#^;fk5lB{5WgOReb|<0_D~FYBg?!C((S50=>jrM&FL#q`+EU={2X2Dr#)M$5X9QTrmWr)Cc>RQxx<tS%4;u8&6+|abkCHP_af>_N}#j%|6lH%le2n_3AQ4Ye6r(bF?VX|PYLW37pAKo+Crfto%PCrUuP>ePh<5C*f%lUq6E&<9du`9sP@}9d5Zb=;9mh9KR}x!Obmdv?hyJ|$y-;szlZ+<AzRsBF(y5WiKwQwkH;Rnv(_<$ZUs3kO)I>=`=R^)p^rGw8GcOBbtbjH#tqu;$uK*pKgBLi=e~$nPGYvqANCc<UhJ)f9p*&MMJZFz`_qVscKYHb#s;JBt;0t=G;3mMZ(4Yc+N>>%>t!GB)y+GLpvwu|YI|ua@oe{nnEt(YkRkp>8Ecq{3z)IX@k|3=93#d*>=j{u<;zsDU^O2VtOs2qbiS$(jBLw#PRWipodbP?rOv23tI&+#P&k08R|*X2$I#By&&|w)QarH%KQ|FS9fLP51U65bu5BZ<?N!Z^J3UF4YIG+ERs8~?D<NczWx6bRy2_REO4O*PO?g4{AaXl&`hl+899X(~53Qfe4E~fnT7gfk#LvazdAa!P_%6@&{EjK&jcOx781J>vHa5m@D~wNlyP=F1LipFx4K3w*$A^agWybUOnetKyd_V=SqkgPHoB?{?mWEuCHq_x`a>-Ire7!~VU4h?77XN-kJT^$QDKyM<l<Kp@XNU0`cic5fymC<dXPx->!P3!dlJ!-wj53|6Fs0;R&vuBZ)5HZk#0m9cOp-M1r1&V!l-FQ7^cWwNi-)hqas(khSq+QnOfpd+0)O-c#1VkoHwg|}kr!+W2q~(Mf}f3;69#%yuLQ^^me0}%VNVe}h|%P_=l`p=XDoNQg!3DL2BspSTa$a7gxBxsZidi{blpR3^^=o{*A5wrrt?3i@SWogbs2^S%b_y}IzJGmIvb@%Jh`6wv0St(m6iozmu}$`P8xTQkOCG+9&4EIJXzYT`I#Ba!b0iJ1H8V9SaX@4pCgW3OyJFAt1C8bw%{`ko8gT)J*O&%P~SE}*LE{luhA@Hjm<75ZcJkC7t-Gah_(&H0(bm%SL}^_LV_PQqE<2%kabRE+j4ElG%Kbp0Gpjngw18zQ<(h2_zJ)tWN6<Pl^3u(zP-Ozh=&Am>yY+3Xr<C0WldTNlkjQy%`deJu71H-(4O7{@%AQys?uHu-hDBUvC`8IQh?vzi)rUFTQ>DAWtP9X&(fCym>>+M{sX24YdQbV?Ee`qZ9DcS!@JMQWah66*wOZuRVl-rx4|qcbLZvWC}%f|<U>2LrJ1c-!C6OhL!D7%ycsZK4tSh~4I3e}h7HYOi|x=tiu>a%^gMx&@4yH3as%4fOcqy5Uc>077BMLr^Q<7A1#;vD&e|J2jzUk8p~uz??zS6u-j8*+XUkpC(NwMrlxmO*+%||!=Hgdyk(0=)?c%hd*ugL{wm)&dMhH*BuKb7<C6c~H<cwR;_RI|F);CgN9WFMKO*TwN0dv9`x{g9u3-!G{9X_0k_2u?6+#kM%yN{(*Um?`Z5bQ;ml7t`vOSi_hx8s!s_`T(tsfmN6;hBWZell+l(|DZ;D$z{kFQ*rIaM9IVs28UX=k5ha-NW&)<r?M2!l=!Sed0W{7)fo~iJ1B63puI?LkB9f*RAtk&@J?rAzV|v!g=!5D+sbK+ES&}JE({kmlfz(ID8nZZXA*ZqSA}KrY?Z^n-KR1y#>fRipx*6e0R%bRxI)8dqpM#dF@A2hEox)G{1v0b#wPbZI;yuDBlB(u;bd2naP#Rcu!fLFc>9;St@{L7N6e#Pt11M17=I@aAmx2BLAPz>py8`cTPm<9%yVW8j#2M<uJ3g^M%e|K>MD{!92*Q64Eh)eWg_C@_RsEDMRy7VY6TG;NNY@^IjZaRUpJLeFCC>QoUbG1SE;W&4*fG*=o#APmT+x^$v8)9?q_T8{h)nR%Yf;){G}l+~R!v(C>3$#h0-3irSYEa|><DfMAec!>S?ZHI-LzzcwQWFJ?v>6}6n{*Nl#-?9@y_KO?><>5~#|H0XZQoIMf<i&`vyt%EiP%Q4Kid~~Nlyc;aPt2N(LJu`F){iYARwb&B*)AD5n*4($JE5SEU)JCIoUJ&#>@F!pP{r08MIZ!s<eFfcHh>rPdRIP)C?izN$K{m9I9b-lP5H9b+Hgi*W3-s&Q`Pp2E1L*cb`$l<He5PeCbA!l3HE&qDd3v7;6C40~2YHbP-j`?jvPgB1I<|m*xSAQWfN}E14<2T6e!>zf*<kZQ-iu!<<3^Nn-|D!_o~Wk)=|@A`TV|jiUqzV{&>8|ZlUg6wkCLHwsNi(y7yx?#TGd;ZJXnliQ!3qFOGZp$@Evq}DxTSizg0pWa^p@E!p|=7l^=A>qM`=%-JSK2az@*o=g(de&W<vLk10;=Rw;)}Afe|ugzN&Vnc!B$uyqWor96}9C(igjTl{o6zV<2foOp3JB|pe?rPuw5HtE|k-rB0Hyw?qk>gH#^X~+MFk3ymfWfG_>W|q1$12!;D2~<`xp6P>!#N#<<@huJi2N>KZ5d','codes':'c-p;>KTE?<0K^l|zVx-RiD|1zUrF*x;I&Cx6^GgqDMW+}{sB>x;G$hb5L~2_gWys`MJj@mAE2Ax#Bbwh>IV=U^tL;=`*D)==aPSjW$8clJ7kw9dPKH#l+g!Ftu7v^2V`gA27bE$hHG7&6X(_2&>vc$G`jK7eK_0K_V58s{)AJ2)$n+J1;?5710PE52&=pk_A+!0ly?SNXjJDhCD@$6YJzQ~tce3=DzZm6OKpO(iX9b}A%KQeO7td*q$1Byg5oHz0K+@LW)Z;)Fh~sXdLmA-9C7jX6dSF`&t4eun9~vTTtLCormGxI*V0qAhv!A@G9KT*UwP;+>`qwANI$}H!BoiGB6WoI!V0MQO~`5WTCns5t3fLI','dirF':'c-jF#0KfnL^$hm_4vI1WBWG9uBBs;->k$<H^mpg~{kQ)B0I&A|9I<Qw0;sA06VFNj9j4L%EHz^P|J&XG6s95oAlo9(-yFC','flip':'c-n<hyKTcT5Pc*Cg$9I(rGgaU2rOK<G6YZIlJNu?fp#)LvJru_8NwsDRAt06De-8~$t!sOdv^zZY#<xJLKs!=_ugYf4Ks?JRULQ(?c0resgAEeBjAlhJ;1RwxYzjlM!>}fTw+VSM^6U|H9kFVP@x3Ju7Z&i9U>fep#p^o15He^K+kDIl<O#;ukX_tgmT0~sMD)p?hYbmxHj)7@i?ioatz6C?#7*%)Kz(9{E2j@w24Q-NiWKZ-Bp<&T~?b}{cKW3kN+X>@bs2U$b~3ZA6T6xwl0nTX2`B+sll=(&cxKGHtSAEtIm?ZiP4`be?)e7ase!|KfQ&`2nK3s^9#0zCvy','fs':'c-s5>{~r)C{s#hv|Nj{oKqLc@gn<8G7K{fI!wSF#;FJ1~tO9K8e+D!XMnRQKzZ!e>V3C5#)%GIuSNwbe?G~@D^2jXS$}Ypc-<5l3)+=^7(|0Sm{4CZ7a74vzDs*Ij6)O-Y<7ZLCkz0Etj6J$*XOA5tleheb|Noi(7HRbPgy&A-jG3`6fFoeu(kfGC5hISr-~TiHV)**@$3KSu9L!qs%o_6lc?~o^eB`xo;e7IePt%6`#7kx#4OOwb51Dy6SPfleg{36^DJJiIv|AyWIbqZMJezyw%CYnJ+}qMx_xn~{UF5V2H|*!$k9*<Q=aVP*_qMQ0o9X)>m0I`Lh?yRc`^(9rWcl>>`_1S0Jaq0#u0JVxBgv#(<=Ho$ob4XwABxsLI<dJm>`S%ChDS-g(}W)~mW4zW{cw3|Zgb(zfd$L%PV!xJW>?Rh?eg9Gyd+Lq8khYRwowqPnYHmaN2A8h+@^O+dQ<l8l>H-NG1ub8ipO3e7Q53AFA3~*P3{(a64(2@{pQp(G3B?D<F+cMp8M{9JaT5TI(xZ<;n{NAyi4(|LKa^`r7A+!hw`$wgn#+u?Z5rW;Sk-2l4g6ZS9AP(-21ascCpi8XXWaTFFSt++Zw0GKlas3m?16M$D(rLYtu$Y-Y<e@EYnhYe{L4gnDa1H+i~&?rq$~vm4$xot$p~>aRUINcmur','psi':'c-muNfC4^Qox;gWnHWOubc^|`v@#s%RTI!!_XYq}%m@<','pulse':'c-jF22K@Q?1|t966$J1h?C=rw_t_33+S&aY4<g&y{V5yt;Sm@W@$vWc;Sd-V@$vNc``INI5AN;+1pgfT6A=*Z?gRw>{Q?sA_W}X}`T70*`wR&1@Bj=9{{Q{_|NjgJ@bLZ(4gdfB{{R2~-UImk68QM>@c{n_`~3Od0{Q+D`1tYh0sjd5{Q3Fi0`&C`0RsH_`}+j_{rdX+Lfa`N%IN4RDGw6{1Ox~O2nhuJ`T+Fz{^u_d3mWO>0|Fb}+Z*@<Cf(c?^Y!=Y7ZddL`UCmd95M3r`345~;~yCD_xleJ1o+_|9`X454-f_e9}4;R00sm8{rmd{76tnF0rvL+000620lz}q+ARD0-re~30|WRe%^Vx=0|*KX2nhN80R-&p3KsMD2nh-T0{i~`1Ow{z2L$&1`UwgG0{#5{1Oo!;^als^|N00D0|Wg2{sRL70{{R2`~LL@;`lcB8|U^0`vvg*76$qX?)(-81O(wA9O~!i69(WU8tUig9TNu){pb1n{1_PW1`hn@{QLVB7V7g60PzU`^78-x0}cNZ_xuk4`1k?=0s;Z~6ao4R0s8p?00II6`S}C)8~FVJ0TdMS?f3lr3H$XU_5K0^6&3I6`ThL}3H$^J>iPl$_xB461pfg60R#L2_Xqm{0`&F_4FmrG0RRI7K+7zvizUrzZd*Z)d>^E_eWY&Km(Vv6(TboZiogcEv_Df8RQ(5CYivuRtA`wPQmm$TTuDw5E$9P;$L6EMB$yo&nIMrN1x~IG8LLS=_<Xyv!sg~>az+WMf#vpALR~@Z)Hc0lpX^59&4tp|YPQ<d6O%5s$KN^$+11%U;t8T`lN~_7r`qLuZQ4<@Gsu2nKtZB;H#f3=Lv3bqTRcs>zNM#MTf<5$pAC6=6^Lc2A()0|p9q+4M{FG{S9*|LMHl7RuUJK!7!F~pDN6yHFKRzO5197%JIu!~R<nPk&2V=Vz$<bvxaS?{*93eY7f;qi6{q3y-skB)>6uy&M3sF1yIBlSIiT(Ypcu~%yD3OVm*5fk2DcKgCl#gLWi1+hLA1;q$D7tA+8|a*#pj-b+|q6!i<2t*DQHw*73)bi&^>UfRdY>t;wOz*ePI|s%MboR@UChQO9N3sBLtK>p+uc_Ifgi<jlx@w!Yxph>TZZfh3u?Qqp_}xtPP(R5F~;9%-k!M_DLd?DU!iTtI_yb?dj%HGLQs{5hrwHWpZXh-%tcuk3f{t=W$FbV%?}oqH%h{qZrz04uX0`0F3K@&ZD~F3@K0EJ|GO(+|Vrn%$?lMthj&%9aPQ>pPSV`-K7?|YEx|n&+z+e#uinn1drB@m56V!;x|(RbCM`SX%vLt1gmx423X0~wWL0$`l>02ZP<c6Mqk{4ktmh<n*NM}G0c`}>w-kW6p~gM&=%9i?JHhe=Yyy4{o5Ym-=OA&-X9vl{ZE~g`OHQk_VTTc`xl(Ga5U(J>5!T;7?lv(zg&MyoUXE`J=-c&PX?t_)i%&!$A(5UZ<A0imGgso{I@5Xg~i=u8?M3aT042c{WwuqOx&?k0HD+#k7bplMBgKO@!S8EE89fj9a2NdS;|Ir;H7gbl$TEx%F*7szQH7IE_W2hc^Hn7W6=kR{eb9kRn!>C(Zog3<mn+X+eJ4hi@+>KACGy2h{SA8T@eZpOUV(bdQR`GP?n3^^kedvfKUAxVM3_0l+b^KQC0gp6Xl_x9fo4cqnlSVb}$N?Dn1JJPEvhIAf;@Q+CH_9b3m$4%-g))*xXu~(=NARG1;Kp>$ic!z7}>`D`1z46=yFvR$6-pxW+J{ERSC5o1CCYx<}l8IiEG*$*|evz_qCe3vmgQ0mqT-tH)|Yy-z<8{d{8b9_Cd&>~#@xMQw{2Kwu2^lq9??;%B;}wbVZ5aLFUXzj?iUL%6t25L71N_m7#rV97~8l4hixfOBAPji$44H5VJlXfV;(uP@tzRb}O~7$d0OT~0BfNH={U9nIPXFAWOGxK4xG0xb','ray':'c-jG90iga2L--BIG7HC04p6KPN~#VKVDhjk@_RlEpsWm_(hUuM4Gv@tID!pe((pH!@E1l6^fC?j2o8<z4wE7c^Cs?Y`tjwm{Ci{!*AxuTb_~pV4D?6}|ETa>F!tu$35cu?0LuJ&eD}n_1d1F9EY$mE;sHBG1vcgdA|M48Dg>?41~`HShDrookOW(31n2YyoN5I@mIcPt1(`ktoeBkavITd<1m<Y;o8StOA_sgR2E!x<y>0{c{sZ0k18<)9MRfiFG6g!c1&L4w(>Me|Wc_Ih|E$Ua$|MDtnEVH<{^@c8<OBfQ5DY4=2`vr{l70=RY6}%e_pho95cUjakPKHc3|v46fHDYzEcMLp_0z5p>^u%bfDOy64a2Spy&ehVO7ukj^hlolEFudIk_?OB4R3-7%|`r^#`aXa_11L%f6xeWTmk8h_m~|1HE;z4CjZpJ`H6S{{ycQIm?8','ray2':'c-noAK@Pwm2m}ZD|C5oXcB$5w?i@HUfd$C;p}$0a)2TRZ;Mn9=So1ih*|aYoU2qvTK1SK=<rBF_t!K9j{3Kn^','sk':'c-jF_0k8fk6*>BqD`aLt_2L~k^yv6EZ}&o*c=Bin*X>QFnF^Mx^r8Y6fO`-5^Z8^605WcWgfRet>s2SE|1#nFlc^qt`viAX15+aac})kD>G_@J3nC{1eG338yKqPM2K(_$l#2?GMf@Z!9916>X(I*l5C7!v{|!$CK%o#oV*u;r02EjUWX1=xLIcjY`dB3QkeC072SLp?Gh^K+GaNoD5COv#2Id_*o(T%xz5nZn_$6K`;{6qGI|MWT09ZHrix4NnZ3%2G{yV+?HR1ni1@^Va5HytnKF9!_&Hwt@|AuG(X|EFqAT}*S7(IDe1!)()umbi7S1{-_1i=I@sQ|f(P@5e?Eu9x)tpz5v1E*y}Xw5Se$sNIo6a9$;so4UYPD1-EE^f0Y6JZ(#bq>4L1OBH53@jdflO#K{BpD|g2t^j8;21fD1ST&nT8)<','theta':'c-s5_9|RZ}{v*>25Sjrd3}!+AoCOnuYJ*7q2XRr&LNW}d`~T&scPn<E_KlspVB3zF^AZX+ZajPNyk?xkviTGGS&~IgH2(VXZ~N2NMxLdu-q!K)DtmNT1SH+vvnpb5va$pQd3b)h`}w|`*hObmk(Y8Z53SB$SP_2W{MoagKd)Zpvf<2`r?-}_Q2dZx_13~PSB&Y6i5Mp{|M%Cdl4ox9R-HdnY{I<qN3wT9$WHbSWm$gtW!2oev6rSCGR&;hyqW3X{rLPN*R8)5ZhgAT?s;(c(R=eW6gRWIVf(_mcei$;m#zNcWmPf-Z+g?_-hcH$KAmN$dC+-=H<uPQC<K|x%I6sB%yitbJK~!DhKuVgwU4;H3uk-x)o<m=rLXQDP&#rWf5yX#L+?L)Ncdv)EvDeuF8i9W4J|Fl?&xgj(3|uuDCrkl0Yi<t-m8BzSQdTJk}|vXGe(KCj6rE1QwxhwiA08&>Ww%Di#4y7X^3n%QX-TU@JLDH$QO@yQAV%0)+M#MG+4|y0s!dC>9h'}
def za(fl):
 ib=zlib.decompress(base64.b85decode(lz[fl]));return list(struct.unpack(">%di"%(ln(ib)//4),ib))
def bk(fl):
 return zlib.decompress(base64.b85decode(lz[fl]))
def jl(fl):
 ib=bk(fl);return[int.from_bytes(ib[i:i+3],"big",signed=True)for i in rg(0,ln(ib),3)]
def gb(fl,w):
 ib=bk(fl);n=ln(ib)//w;return[int.from_bytes(bytes(ib[i*n+j]for i in rg(w)),"big",signed=True)for j in rg(n)]
ac={'cn':87957821,'cd':250000000,'gn':897611861,'gd':1000000000,'be':.011547541,'ch':.071929198,'C':.111236445,'D':.560299706,'z':.011623924,'ta':[1.003976408,.983080546,1.015860401,.967663034],'eps4':[5e-9]*4,'sc':[.9991133,.9955412,.9935286,.9923242,.991486,.9908218,.9904088,.9893016,.9895604,.9898196],'nu':.99753840528,'rp':.3515886,'eg':18,'lm':18,'po':42,'btol':0,'fl':{'pmin':5e-7,'plong':.030,'Qf':9e-8,'mcl':6e-9,'Rmu':6e-9,'pdet':1e-10,'mDel':6e-7,'abnu':2e-9,'mpiv':.002,'spf':2e-7,'rows':9e-5}};hf,chi=ac["be"],ac["ch"];C,D,z=ac["C"],ac["D"],ac["z"];nv,mb,scales=ac["ta"],ac["eps4"],ac["sc"];wq,rpar=ac["nu"],ac["rp"];nw=[v/1e9 for v in gb("psi",4)];fm=[v/1e9 for v in gb("theta",4)];zb=[v/1e9 for v in gb("fs",4)];hg=[v/1e9 for v in jl("sk")];qu=jl("ray");mc=[1000*v for v in struct.unpack(">117h",bk("ray2"))];yg=[v/1e4 for v in struct.unpack(">72h",bk("c12"))];yh=[v/1e4 for v in struct.unpack(">128h",bk("c34"))];md=[v/1e8 for v in gb("pulse",3)];hk=[v/1e9 for v in za("dirF")];jg=[];ts=0
for pj in gb("codes",2):
 ts+=pj;jg.append(ts)
me=list(struct.iter_unpack(">hhh",bk("arc0")));jm=int.from_bytes(bk("flip"),"little");zc=[v/1e7 for v in jl("cc")];assert ln(fm)==ln(qu)==ln(mc)==117;assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223;assert ln(md)==513 and ln(jg)==283 and ln(me)==105;assert ln(hk)==16;del lz;cj=(0,1,2,3,3,3,2,2,0);W=[1<<cj[i]for i in rg(9)];eb=[(d,i,p)for d in rg(3)for i in rg(1,9)for p in rg(W[i])];e=117;O=[s[0]for s in eb];Q=[s[1]for s in eb];kv=[s[2]for s in eb];kw={s:i for i,s in en(eb)};qv=[(n,p)for n in rg(1,8)for p in rg(W[n])];cb={}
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
  jv,u1=Iu[oh],Iu[oh+1];wz,v1=It[oh],It[oh+1];m0=iadd(jv,u1);kz=idiv(iadd(imul(jv,wz),imul(u1,v1)),m0);xa=idiv(isub(wz,v1),m0);Ir1=[[Z]*e for _ in rg(e)];Ir2=[[Z]*e for _ in rg(e)];det=Ulo=INF;Ird=iadd(Iu[0],Iu[1]);Iju=imul(jv,u1);Ixa=isq(xa);Ik2=isc(kz,2);Ik4=isc(kz,4);Iqk=isq(kz);Ijw=imul(jv,wz);Iuv=imul(u1,isq(v1));Ijz=imul(jv,isq(wz))
  for x in rg(e):
   for y in rg(e):
    if(oh==0)!=(O[x]==O[y]):continue
    s=Is[x][y];assert s[0]>0 or s[1]<0,(oh,x,y,s);sn=1. if s[0]>0 else-1.;pu=iadd(jv,isc(Iuy[x][y],.5));mi=isub(u1,isc(Iuy[x][y],.5))
    if mw:mi=iadd(mi,Ifq[x][y])
    rb=imul(isq(s),idiv(Ird,iadd(Ird,Ifq[x][y])))if mw else isq(s);arg=imul(imul(rb,Iju),imul(pu,mi));assert arg[0]>0,(oh,x,y,arg);pw=imul(isc(xa,sn),isqrt(arg));W0=iadd(imul(kz,pu),pw);cf=imul(Ixa,imul(rb,Iju));X0=iadd(iadd(imul(Iqk,pu),imul(Ik2,pw)),iadd(imul(cf,mi),Ie[oh]));zi=isub(imul(kz,mi),pw);Xm=iadd(isub(imul(Iqk,mi),imul(Ik2,pw)),iadd(imul(cf,pu),Ie[oh]));r1=isc(isub(W0,Ijw),4)
    if mw:r1=isub(r1,imul(Ik2,Ifq[x][y]))
    Ir1[x][y]=r1;Ir2[x][y]=iadd(iadd(imul(isub(Iqk,cf),isub(pu,mi)),imul(Ik4,pw)),isub(Iuv,Ijz));det=mn(det,isub(imul(pu,X0),isq(W0))[0],isub(imul(mi,Xm),isq(zi))[0]);Ulo=mn(Ulo,pu[0],mi[0])
  return Ir1,Ir2,det,Ulo,kz
 Ir1T,Iyq,det1,U1,Ikz=iog(0,uk,True);Ir1R,_,det2,U2,_=iog(2,ul,False);del Iuy;Ir1R=[[isc(iadd(Ir1R[x][y],Ir1R[y][x]),.5)for y in rg(e)]for x in rg(e)]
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
 Isq=[[[isub(imul(Iho,Iuw[n][m][k]),Irf[n][m][k])for k in rg(17)]for m in rg(16)]for n in rg(16)]
 L=[Isq[n][m][k]for n in rg(1,16)for m in rg(1,16)for k in rg(mn(n,m)+2)]+[IRT[d][8][8][0][0]for d in rg(3)];Iji=idiv((mx(ialo(v)for v in L),mx(iab(v)for v in L)),isub(iadd(IP,Ial),Iz));IQf=INF
 def iqb(ds):return(mn(v[0]for v in ds),mn(v[1]for v in ds))
 def iqf(ps,qb,l0):return iadd(isub(imul(iadd(IP,Ial),iadd(isub(Iq[0],imul(IP,imul(Iut,ps))),qb)),imul(IP,imul(Iji,Iz))),imul(IP,l0))[0]
 for n in rg(1,16):
  for m in rg(1,16):
   i,j=mn(n,8),mn(m,8)
   for k in rg(mn(n,m)+2):
    a,b=mj[n,m,k],mk[n,m,k];ds=[]
    for d in rg(3):
     for p in rg(W[i]):
      for H in rg(W[j]):
       x=(d*8+p)*8+H;ml,vg=a[x],b[x]
       if vg==0:continue
       vf=IKT[d][i][j][p][H];dj=isc(vf,ml/vg)if ab(ml)==vg else(-iab(vf),-ialo(vf));ds.append(iadd(isub(dj,imul(IP,Iew[kw[d,j,H]])),imul(isc(Ikz,2),IJT[d][i][j][p][H])))
    assert ds,(n,m,k);IQf=mn(IQf,iqf(Iie[i-1],iqb(ds),Isq[n][m][k]))
 qbL=iqb([isc(imul(IP,Iew[kw[d,8,0]]),-1)for d in rg(3)])
 for m in rg(1,16):
  j=mn(m,8);IQf=mn(IQf,iqf(Iie[7],iqb([isc(imul(IP,Iew[kw[d,j,H]]),-1)for d in rg(3)for H in rg(W[j])]),Z),iqf(Iie[j-1],qbL,Z))
 for d in rg(3):
  for sg in(O1,ivfr(Fr(-1,7))):IQf=mn(IQf,iqf(Iie[7],isub(imul(IKT[d][8][8][0][0],sg),imul(IP,Iew[kw[d,8,0]])),isc(imul(IRT[d][8][8][0][0],sg),-1)))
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
   _a=[];_b=[];g=ae[key]=[_a,_b,_a.append,_b.append]
  g[2](bt[x>>ll]);g[3](cu)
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
   _a=[];_b=[];g=ae[key]=[_a,_b,_a.append,_b.append]
  g[2](bt[(y&vo)^flip]);g[3](dj)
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
    if fd<iv or(g==17 and a>=13)or(g>=18 and a>=12):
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
 bh=[0.]*3;jk=[0.]*3;es=[0.]*3;wh=[0]*3;bc=pg;ks={};dx=[0.]*3;he=[bg[i]+tq[i]for i in rg(3)];wi=[ip8(v-303)[0]for v in rg(-100,101)];_fr=math.frexp;_LT=_LOGT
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
      m,e=_fr(p);k=mn(int(m*1024)-512,511);o=(512+k)/1024;u=(m-o)/o;a=ab(u);c=e+_LT[k]+(u-u*u/2+u*u*u/3)/0.6931471805599453;wo=-(c-(a**4/(4*(1-a))/0.69+1e-15+ab(c)*2.0**-50+1e-15))+v/8;eu+=p-b_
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
 assert Fr(do)>Fr(38776101,10000000),do;assert nt<Fr(3480593,1000000),h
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
 "scope":"Finite."}
 pr(json.dumps(result))
if __name__=="__main__":
 main()
