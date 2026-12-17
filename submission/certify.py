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
K=15
NMAX=19
CUT=38
BITS=58
U=1<<BITS
r=Q(".351602")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
DEN=10**9
B,xx,C,D,z=[Q(i,DEN) for i in (12189898,69447342,108500232,562575503,12245802)]
rho,g2=1-B,Q(2,3)
a0_p=rho-g2
ts=[Q(i,DEN) for i in (1003359635,983366058,1015340173,967482481)]
from base64 import b85decode
from struct import iter_unpack
from zlib import decompress
def data(t):return (x for x, in iter_unpack(">i",decompress(b85decode(t))))
CODES=accumulate(data(b'c-nQ8OD}^_5Qe|Hd{s(aingS;NUEhSu|PwbR3sKIi4Y<-bR!apjaXSoY(x+t5-UHz&Oh;QEWJmcFPStfo}BN@oSAvgnQ1-GTl73HCk{lfs0m-Jvu_oHtW{P=Ld3+lD2PW95o6{|hiKzFD<(uqOo<-sBdk}{i;8Y?o{CX%BbJE06iH$t;51*G+U`yd;zaDAa~t0mtFwi~H~Wmy<nkBE=ia7E%;Gx~?P6K%qRH9AA}{vY&k;M1_6l)M?}E`EoT*DrjI;gRyN`3teMl4M8@-d}Jy)9g^`YDu<4-j7hC<xY=~xwUdgGgVQNB0LcM^>S)9WJkxS6Fu(*QYBym<>XedE97ox>)l>-C-4r_o<Cv9HEor*@$2O&sxk%$XVDbJ*X-lUO6JjK9SEo?&<XXW}C04SLhbY)7!=n(mq9UVDGMTeaza!3@8MVdnJQ)W28iPpuc`ta5~gv~D$e{rg5`YT4goFy~n_3qenv-VL<bIG=MBW;11GH}Ov&I?aDWp0}C)0THw+`T'))
fs=data(b'c-kF|T}YDw7=<5|wVAFMiNPp~N~SA@(ht;HNqk+5zAj42zl{h*5)}NY%)HQU0+AV3${-0^VGD#vnae?RAvq|D7ExkBva!re6kA!L-<#Xj;XH@utiBm(6Y(9@x}H^~a^{#S_eL%J{ZS-J*pX!7Q*Gi~zeK^EYa)^DqIlhDxuFkamoz6g+?LD~*R0)GbIY;a^2*yUVJ5zN(6xU~c5F3Incme#dEYcyQ6#eAA>Ff&lHS_pC;#gN#}n__oY79e=fp7k3inyl+IJD-lfzW>>d*)FQ@8Fhod>fB1{Y|0cL~K|M^`$T`f2%inH|x8bVSdvTUJtj#ix2&Zw#T|8=$%F3Vmu5FZ0ji3VlO=Do)wr1H8sU#s=o-F|BZ<&<Z^lMV6;<t~$w6N@TIxE7Gx5v=`4wtE|OTX{7bZ0Ed(V^h+%#Vhz-EM(`XqbGttqgXcO`1t%H&)yS~9m(m$KhMO_eaFDx+3k*7ba&>4E`;7IZyH1l6nxi-`2fcknVq-0`95;)$w1@O<JLUK5`=a^dk{ET#yx$^!)QzHbjf;4;z`2G0X;{Z{')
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
sk=data(b'c-jTQODMwu00-dTHq&g&!o*e%s~tvjTMo1~wlM85nUNN)c3ABo?ci~;gc287qqgLt$m_D=fXh-uqNw3$aqw)fzpeK3eK0t!EOi}X)DvSN7KiC*n?hul`NtDXw)H{gxPbG^0@=zPvz<fG3>u(vMOoT91A+mB{N0eh$I<Iqg7PiOg0>8eFb7rm781LN{27O2zy<Mh1ElMEa?nJcwjeNJLrqc&d*%S@$S(z920B$9%HteFd*9@|0y5t<<hVgqkC){uKlxcg<;VwQJ2{A_&RJX>W9}hHW)d*}^`rGS3;l~3?Y?Ews)anY220Z><WeJ<PO+GF!+5!f`qf%g=o*2fn!=L}%?n{vP2aP;QDE6y1QZVDB?+jk9T2<sf!A5UHVjnP0iw`9&|rkd');skew={}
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
scales=list(map(Q,".9990635 .9952504 .9931553 .991916 .9910742 .9903743 .9899083 .9891339 .988845 .9885485".split()))
def scale(n):
 return scales[min(n,len(scales))-1]
def base(n):
 return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
 return [1/(2*a-a*a*(rho+e)/rho**2+z*a*nu/rho**2) for a in scales]
def norm(w,p,tail):
 return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".99739185136")
w=[Q(-(-x*U//1),U) for x in law(nu)]
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
I=range(1,9);IJ=list(product(I,repeat=2))
p0={i:kappa*w[i-1]*base(i) for i in range(1,8)};p0[8]=1-sum(p0.values())
psi=dict(zip(I,[Q(v,DEN) for v in (0,681905,3015126,4045190,8978674,10162371,12068840,0)]))
psi[1]=-sum(psi[i]*p0[i] for i in I)/p0[1]
dp=(rho+e)/(rho+e-z);pm=max(map(abs,psi.values()))
width=(0,1,2,3,3,3,2,2,0)
def tags(n):return range(1<<width[min(n,8)])
rows=[(n,p)for n in range(1,8)for p in tags(n)]
bag=int.from_bytes(decompress(b85decode(b'c-jH|4Fd837Z!NT-9>h8GZPe!^|4lMf{g5wpQsxhKAUJ%1}nJ{v6+m7op_pPajRbhy7-J}Z+kwR+Hp_Q$Zl|rwF+5942(*h)xFXsOfjY2uZrz?k7mLBU9e3l;ArkAP?H*QXVWbvVi+>rb(pOD{oiN%V;o^v;l;q1e0r5`@+kB+do!CxAEL!Nwh<Yw7u6)vbpMN|wp}><=cIoM-B*LL#QL=`wr*n!cVbJ6BIa-7Ih?v-bIo6+J9_iX3sO;Q35Qx&A53~Wb~DmMHf2Dds57NY3pQ*~uNubWc^nAF%_f^awA^2(H%z`E<Nd!&;<{gz&woA_z-K|hJoFq2px~3jzWlZUewn4@1uw6By&dm1(Fw@MMyW`eazWEl#+ACWM8$D7`IDdGP=_-ZS-wQE^?j9YG70OE<{Z&AW<nz*Pgz)dvTKzfIJ6K;pR&h{q2@g!PPDcqTd{`DIyEvYOPh(@vsB|clOEHR@-U-M9#D(2u|nyoJXGIgY!@eRnsn#WuBLL!G!p@(!aUB5PgnmQtC<QL)3SzUvh##1qp!^WKxkD8iPo8C^^cr8`ss1JeUKH5I%whzE~zY3sB^P_&AY{?ag8DDmy0+&w~{-pk<#UagN!Mnn9mI_xwTK&w1LI*a%$b2$Dx)cVet*6R&#n_9$LN*-(A!6Opr+f>nh)j%`~6+uyn%&Dj3SlZbFvEtDv79BrN1p>E!d_w?h#c+I4Es3l2ZeGh2sy<_o5$;=lVDJbCWQ&pmDf1h5DRFD_Ui$3i9MxDZc90-b`^AFQ;Z<EK0Pdlcnm`uLL9b|ljb?wSzvrOTwaJiglH_SXchI2^FPI%~cDXU#2mN1PiUX(l&CY&Ratu!uY0mh^%{qhVbd?b(8&wj+-@danqTg77pIT_6K!`%=NAW&wF}p1*I3wSltqBIhkEiEJc8OKw??QMzt_S4FNqZQ8LW*hnJsTd2zB+!O4<pC3d0@?bmS$FOJ^3dELrNcs)n)Trz|xCG^l=LBDCe{tO--k0;V#eRWkJP)l{p{WEc+4k4R?iss{RH2iTXxw*YpOsGmRU3mnTM>Eay$@*ETrYG^3|N{_^~C1shS40lGRSN8U16i^2Adc-JfF+u5lE|3-a?)TIt)c-)N~|D&V!>KeIGgIL`yPsSlmI!V55l3w8U?wM?Bag=83VxAMUc?a-n@|Js2oHz5Do%ez>9bvSTd-tYNeyDKz5os}a1$%3L<GL5(f4O~7%DBV@9ikKX3y7<l})IvKUDjAN6M597?E8);VKRCi6P#S@-6j7&t=m#MO{oZFrD>DT80+{Zu#iH}mAP>A|OCmkFHmhOJ6OAJnzQdBFsVFt0zs%x%MyAFNYWqq+B<+(WoXGpkP8S?8{=gpM0rB!%oy7~1Z$t7n&iTTuQQ6pFt67{*sc-R3#z7@6APSe50pOW*?JEjJ$F~jGvt37TL6YQF4=4`T}1lbw!2-ny}>I%b2)Whqq*nNN4^#c{B9i06~W&;~HyzXSqjb(&r)vP+3Vy{Yc+1Ka8PXwADW`v!5KdEc5HDMEK*m22`Zzl-3Yev(=j-Cm13?qfbYpIRdRZ7jR71T4Xkmh})Gy+R9BPn*d)fMgof^>eGvpqGboG;epru6+c!s*N3OWRs4`qM)mRdFz@w}ruoO+UkH=DZ5_W4?iry<Zq@v14<A{X0)-yURCc?N=SG53Qa<wBF69PHf)UX}K-=kh8xNyo_D>*L2?-r&oPB<LSNEES|ahr=tuEsST}F6K%R%6<=6-Hi;s1ZxN>To9@@?sm&(X%#yZcDW@0Wn9oJiLG9DDu7M425gW6WQ4Dfb1A1j2%O!q7rYKr9LMPd5=*zW<Z0zf;c*vIKNH-dip&3SPBWO~Wq3t#eoXW|`E;#qGs2`^&d%782b>8L2S9lGh$Q-14^HnvJ$$HEc*0cg)K$8!^U4Fv-9kaG^pLPjmw@dRH(+?OVrf(!JGYv7>Ri|6**zD$NKQe$iK552dE)keC*F!R1nV~LSdIL5s8hjSJwR@2LvAGGSWPH_wW~>V`rkVQh$0cqZcxg7#OA99dsp$^KKV*-{AkvH0n`(5>7nwVKH>hbbn@iui1>Dby?4%8@#_^ZH%+4CuS=MbhI#Bb%KYk6(V1s`Hkb9Q;+=8~WnHS?&kDU$$ZgS%%r)HYsI8A4NNQW3y%)nDL6ucmiDPtlFB)HchHmOw69`nS!mHQU3YV$|p87li>gTo5@R5tda>QpFZA>1)n(u-XYYDW(uCac4Nz@tSqZe*=flExgFZBelLkF+qe`-k+_4LmHYb%{+S_W#ap#$&>IY|zO0Mnf{@@}oJfhAnq8prPlB^0;Zog_aWG7bIgW7>zfi=3!?bO}PMzgB{!%Qe1N)<<<nEkfp~j7yNj@8%vL3U)pZ7gzS<dI~6<?3p)UG=8Mv5E{?hMcsZMDEaOD!IV(wB*ZM%s*xV74?<9GQE3BB|z%Ob30(wmJ(pSaEMRVmw`^9{VNn;Hn16R-hPtu((mnUvOpPg0r*)n8Ks=!FKtKgBlOp^Jgg||TFc}w-kaz1#RY(Ma;(BzB|<eEV=N{R&+&PfJG6cg@WVY4M>PAp6#LW`P%V!N=yLK8DtA7b34h^uH%y-=#kskGD2o`;l7kH&|&gi}iyY^2Kr_*`SeTmg%I>=*xueWNQ8*;<VkEZ2vyNV%dubarypv%8$vqUobS3WmBblUs#$XYG`V&xNyf5+K;&#ER9&#X!Ah#@Q*Z^W%PQo&BU1ofT#e#~j2f!nUgi5A8!o+2rmDl+u?P7pTL=Mo`8uLv)rLt9T`FTP!|Xrwi>JCd34CI{5K1bgDG`h%f7bw_SlPHi>Es3s4{Wd%)B1rj~!S%Y~)4O(Cr4;@-+S_Q4sEca(`H?ID9{ZA~&hX{8O}l}`0EWxLxgnre=NU_1ty)Udt&CtLB3R<0f8dDv#<SzL)7K85NR|4(@Of=kob?v`D!p`DKuT`HmJmqSKndM=>IEk$(s8Q5POzUaEx*Pu$Y2o-FFq_6IB&vR(4r%~NQ&S|VxREn~<9nN&6T_G$KS!M+bXMyRXzfHUvPfyIM=6o>cO8-@Xd$kp5+FMIb`f?A`ejb=6v;WtpH?1-n>5X<EFOl9|mrV?}Mxl;*4#n1S)v~&o<(|ta$e|u3Q`y^EdaQLSInCQzXG&OFW*XC)#&}6Ix6z|Zts1UqC3isjnj%EeDwdp^G~~-|z$<jkXubD9LN*Ulrj|0rFd`A(RrLKjmuc6(PEA^H)YGVp;z%cBuaWg!wCLvqb4OLWI;_!X28=7RUALs{eJ4}p;R`&#IpAs2uD+a3bG5;w2`xJ#>DdoSfqHNK&!~oi9rM8zo<U5|Ic6M-7>5{osm0r_ZnNY5fZVhku4(1opEh(Eh?mjo#)s#wodtALSW)E0vyGqxEcP{=S3KVb*mpj}K)3|NNv*EL?^dEOl$U!fEi$E1n>q}^wrKS$LN(W2ySR?LDDtCHywJ7wfVj#*s#M`jJAGmwR1J0Cw0&RS%S`9Yc`cj0nMLBu6waM-^x;{Eg}a=h+^bJW!5T?hmTU~L5Va%?7X(PtL#LeXH2qmR_r!>`(17jq9i$t*B8kTvK0Dvqi{y2=^k{C=mNg#ZJr@FLeK$;hx^iXHhQ4X%bIgIBWXd$bQLXDW>NqiU(1k`{n)KwwGqM@2#pXmaCe}GSskPyqu4y5E;LDmk?v~@4qa3*zeLB*4jwgt*SJ#9vTp@qmeE#CmG|X_UxU9;7WNe8h&2}pATQ_dxGf&(~hs|2GX_ag>SBeU|AuTxtWytX88=q<27)PoRXF@Bb)?M2%sr#0&`RrFk;<E4S12<UmwWxnAz6KrIliAdv^#wg+C_G}jdAoSQ-4Bya4w`bHqLkGXEwulUr|nsHUd&`oE$h)2GPikdo3OOvBSd-1Dn;r4i%;GXxD}VK+F~eTBH1}@*~-({)&9osxAq^uu>+j29QKDlH3uKtxgjZIfh&7kO^Ir3N7M6kn;<25`7Oe7VV79Djx3DiCWO|wsG3j|(v_$N)i;TYGbTp}?a7a?<Vw;+MeR>M`Mvj9N?g)Vz-uSI99^?#I=hHdybtkTRB$X7Qu`8y9+>x7-X<F|r(7oG-smd|vUkPPyWUv^-sz#Ud+aqT_3cP3Hi>jPvB|btSJysES^HB^turhb*^&B<<8gNgA=T*gffRZ9D6&ki39-HJg#${hC==k?R&*6Dg_uw!EaZ-EcXg2Js~JqLK4q`gi?{%Le}Db}d;5LB4!;Zt2DkV5q38Mj@X!4Ja56A30r~m<X@P<J<O~nq4>SGeXJ?oO1^@#C00RR65&!_6f4;;0^Rvu$d4OO5FaR(BU;%^tA3VpH00000KmY&(ySxv;8U6l$0q@`c=m~T1FawPII|hG$|Hq#{|DeG93<3fG01y}eK>_?^AV1IN_y6>D`QT)DU`X)5JPd*0W)=oO004jgM}`N64-5dz24H3kz`$T&z{UUo5C8xBfJuM=00&P4JOSbR`RE_N|Lhoy0{|Srz`%ZZ{(1)I|M<Ybzzhrw0fB*l1BaRo!_EQ6!&m3$?tXcU3;@8u7#IL~fIPqhKYo4~0Kg0ZfF2J6@!$XexApza')),'big');rest=(((bag>>i&2097151)-1048576)*100 for i in range(2223,28641,21));cc=(69446300 if bag>>i&1 else next(rest) for i in range(2223));spl={}
for d in S:
 for k,(n,p) in enumerate(rows):
  for m,q in rows[:k+1]:spl[d,n,m,p,q]=spl[d,m,n,q,p]=Q(next(cc),DEN)
def split(d,i,j,p,q):return spl.get((d,i,j,p,q),0)
G=[(d,i,p) for d,i in product(S,I) for p in tags(i)];GG=list(product(G,repeat=2))
l={};q={};a1={};kt={};rt={};rc={};wt={}
for x in G:
 d,i,p=x;wt[x]=p0[i]/len(tags(i))
 rc[x]=sum(p0[j]*split(d,i,j,p,q)/len(tags(j)) for j in I for q in tags(j))
theta=dict(zip(G,(Q(v,DEN)for v in data(b'c-jTQT}YDw00q#C57nCDCRz#&#bSnJHI#C~V7k^)d&rcj`4IUs`hy{X5EJ@{sY4f)tzwxj8xn#23>~Z>QTeJhY~t3kNyBD^trkm|ktMft_+Ivcj)6OjJUPV+V^<hHJI!$XHOi$DG|lPh@fXum6r?wCj}vVw4u@vxR%lSKiQ?qce)=jz`XU~RlS33oUHq8)5(nEKpy5O{)MhnD@-!S#WYV$MLZNRHGQXdJaX<mNYMB8;8He;sT>UY}Z;h?U*7tGJah<WAG5+kj4E2$I7}gii@wOF$<uUZ*HdOxog66b<7KItI1{VX~HS9}&Mxmz{yUdFyZp%YW@;quj9mcsFC%UuNX>}?YtQ5FWYvsnc8pn5=(3oEjgZ2=rS8g#GsNx4(7k}lNxKg+Sx_&!yMhh71z6ed?5_aY*kyTpCfA3bY&FV&h*vZBAIvjW!WH{|&q{+nlSBp^Fxx`oVJq(<V(|>f9{?J{f>Lg6*Y#59R7*xsGJeA->S)8I|58r5`T$Y3w9iG7rcLr|8bl84uhHFkIEe1Pnf37h#FGZO$3Z3ybI<#LQe<Z`^XC+M9D^TJ!BYPnM>DF>&^cu0HD#qW>eg6TwIqr@'))))
for i in I:
 Z=[x for x in G if x[1]==i];r0=sum(theta[x] for x in Z)/len(Z)
 for x in Z:theta[x]-=r0
flip=int.from_bytes(decompress(b85decode(b'c-n<hyKTcT5Pc*Cg#m<!rGgaZ2rN>#G6YYNlJNu?fp#)Lyb*!48NwsDRAs~xDe)N4$t!sOdv^zZY#|%KLKs!=_ugYf4Ks?JRULQ(?c1$eRi{^=5%5N$9^lvp+-n@a5ODPY*Vr@Oqo)If8lN7&P@x3JCc#LG4iS!<P=UgPfo7&ypqI2E%1x9{)BAV<p&W4+>hwC8yMu@suFX42Jk08%oI<i&x^X9FbzNQ=e<Ix}ZQ@aI(u=ZUcU2}xm(^xbKbw@%<A2B-JiR3oav{pq2Ue$vtxMy-8L}%{YOrjH3o-S%&AJoPs<R|;X7s1ZZ;{=dTmbjkpMHVO2nK3QNBjXS?<aE')),'little');ix=dict(zip(G,range(len(G))))
arc0=list(iter_unpack(">hhh",b85decode(b'eE<ut=&Ue^eE>?|{2}Uxd@U`*Cfp`-T}ykjE}Tpe_dQ@M4(k^XC=>w*eE=_dY&}N#G%NbhdBO&^C8!M@1DhjIBi#s~MU8Di{U=3keE|HR`UZUf`Zgza4((I68H+BbeE>)9V9+FqN|JC#A_+FuKi7Q#a8VBs2Z4P6Hx@mnZecKpDj!{aF{MR+a}P9uPLoHjV&N#~Nd#uF^x2D7Uv^)|eDyblH@$3*Fk~w6XwEb#Fx`CsIUp<COSfSqB1ugWV`uYeg8)w~P&R`AT9;Xb9vv)BJa`2=JfJNzYw{#dN`6Z2ES*Z(eE>be5+i&lKWhC7dx%69YKMIQLaS-OXRKTVYPlW|`?fna1XlYpF+yvjFCa$BPV6h?MSgtGKBN&qd+k6Z{YZHaOQmQ7dE-nFX3ApWO@3!VW}jQRY!xi{`G7(5G*CYI5~E90Sc*=GLzP-0PclQ`QbRVPM^|1ELO#Aha{qf~znODOd$xB=Q&4d1co0yiamZ+>Zq%zpEOz%pL+UimIRg<)Ou|#nPM}2;RmM+dOshh)H6>9&I;c)_zGri3dmF#HbEkWDcP~?`aK(4(Q7v(nUTtetO!sE?Yyw+TDvtNHeE=v{Jw|aQNmEsqRUSaiRu@&OC+|V~cYz-3E02SJxB+=qZ;-i&d2n!3d_+`<Xk~o>Qa))GQCw;Ubk0$?X(n|<SG#KClovE{_ws!A|9m_JaOz37RSQ*VHV0Q0S4%K9K$>;08{;V@g8;LlctLG0wBdM$ZH{_`SOsS7doxw-XO&XoYBqB^Q!8nibB#%VXY`udsIzNqlwJ')))
av={};cnt={}
for k,(i,p) in enumerate(rows[:14]):
 for hj,(j,q0a) in enumerate(rows[:14]):
  r1,s1=max(hj,k),min(hj,k);key=i,j,((p>>max(0,i-j))^(q0a>>max(0,j-i))).bit_length()
  av[key]=av.get(key,0)+sum(z0*z0 for z0 in arc0[r1*(r1+1)//2+s1]);cnt[key]=cnt.get(key,0)+3
ray=dict(zip(G,data(b'c-jrmTS!xJ9KiAKwsX!dp8p~0EwQXs5FtkSpdr?*w1-ekWKb9z7SjE#Ffl^XD8g2fN%qiF5=Dp=GH4GD3A?G4MRY+TBS@G>+>$tRzxMEX{62g!hhAb0CMY;Mg!&jp-S0(pZWVj!qS%u`tk`3$dxcmf<5;^MVhzk;Jv}e>^;WUZw4<86sK`}R>L<#MqZ+#;^)4s#KWfCOuf}X$iFu+7^T1}z&Orj_8YOjUNizF-@cX(^cS^*GOv=*OWwecb_&TP=x!sJbtQ&omjb1U2R{I;zpAdTeGxVD`&`XE&X3!Hsyw9i6KlNc$Mlp)7VQhJgHuE6w7Ft8Oq+c!L|J;S~tpOu=3S-S~JWYr2R7G(oYb8DRMzZZuwA1g=M(<*H4Ya~haTcPIi#@`<vj=_0qGU_kB)43SyMGoYY|ODNfr0_d;VI0C4g&k9<nOPy`TrVJtPpiPi8@(_zp@zr_ON6QCM6TGSaD=MYT+!ZZ4>I)2tMa4{$NbfBVQyP?-l3!HUjY?%spw;x)1o))`=5(BI&&qviM?Aa{c*cLp83J)skttBDtC{+ToB$OO^baP2eiJ@E^*py6p')));ms={}
for x,y in GG:
 d,i,p=x;b,j,w1=y
 if b==(d+1)%3:ms[i,j]=ms.get((i,j),0)+(ray[x]+ray[y])**2
pulse=data(b'c-jqBdsvip8a>}!xD5jXAs~yb$wf(&OvMP&ykEjHWfRF8ritm4sfc%7P+4`wk|Og`=_(efNn4LQ<_**kSJ6PB#1(~vcCnpd1exJuzSH~1d7gRZ_g;SQ`#a}+boo}p=R`H0(OKweEaSb+Um$c`E_4m+*?P4Ky*nq<eW0AqL&xCDI6f(u!OlQC@6SzuzuJg?yAoOZ`EA}lz81PP4?^!<hWYwP^!@q>>&%g?9ex_R#Dj>9EkoGYfo!+^g)R01SlXNj3$-FBH<=Dk7~3$MT@_ZgZ%bfH!$w%<7a}aaKZ2ILN=M^iI%;fmr5>XC>OZOer;PWDOz4vkgV2T7U_SXa?J)~zHywiE!37vD&n8O}5i!h0N7z(^T^WGTyhHF$jG`l5rDJLgj0r1XoUoYOkVno>V0UF6Fy?b|$`ER|cK{thKxKsBN3t@Tyn2irH<QeNha6o1G;V`2E0yYvda6BBfMxZ7XBD6s$<^<YYbH~x4<UWMp$r~Jwhn<3-VWo$K2-0fQ+;*>kfj3Mj|F|nwegbEO6`H<KlK>Oz;yEZ8p#Xdqry{A^1h{3_X`m6E3o@J((<KX3pw#D`C1l~y<>qFmjVlhkyG{LG&6Z{2p?@vfMPvKt#%m@H(1VBQfn?2OeUjxkg+47EHyyM>;x7ylCRfEegpZ+2FZVl_L)`C2W8WfRZWj~2oU^VVEiJ%vw(6}@F(&u16i~I==Epv!#m_|C%I(2U<6r_ft13Ve0079=AN@)o{_}v*uC`pZ#q5B9nf2Hq4$~(rN9EEs~5HMbL2{uTy+2nM?g^<pj6b5woA~b{X*?;rPMZclS>2XFq)`-TujfZZ~5!3F&N~Ui(o$k{6EWw>0dc?`|YQzI0}Z4GU#-NVEV#CN2Kti<b4DWewo_13@B}f5wPSwo!e9B+!_hX^x0Gc4b&<k*{PP&9kB>rWnJ)Ed7T~KTj^R6Nq0&ubcb)SE3QB7!6V>z?l{6)r?EXRo1HUD=sGtS#@u=sw&&9I=4w8!c^_u$P#EiausyLq-9gcGU-gIi&3OoT;VAU^U(r?Oq|<g5{?-NX$vVdNX+CtP4x+pE2F!1iARx^J<8n82ss_ulo-l6QN%cfOs#YUVdltC(4=BFEqd*5WZ3+3}Q1Yb`(xt(?DI11|`>57jp<3`el-?hb)tlwLZjzaCWU3Fjqk=4)M7Bo*#(k`NTn@kZOMJ36mQP0Yg>K6!U}86L*+y;l9BNZ)seRN<?Gp+&CqRh_r02>@u=M+m9ocWd+hv7!TPQshsZi!+lHQkq=H~&<5*_3~3A734zaqB{Bp)V=_V&{qUq`oTBa8$5;630+YPW*PAy>#fYbAa$l&6LNC+7iQmy#!B*2^+uniW_Q28>FiYi={uj%XMfqM=_b+78@9?O_3#(g7u+6-u7~;Cu~mf#jL1WR=v<Y65chNR3D!_6j@OM^gRZX&6Sn1H%PB(rbd$@Fs^wLow}?J2-%!Wp}kY@`on!r)S88Ge!SBfcMS;V+R8LI_RnWO#ZXevwaucqkQPeGr_kt4&Lcs(th1R`@%9rCm*28at)#D?()I;{nV<Gq4%{?#lPVbK8e4boDNLT!JKprdjD2-t+)ff(^j^OPbUAr8RqBYT`TuNw_q!bM>_di?^eWT^%OnLp#AqTbcE>Xc>5j#=8b~4tuLETmm;CZeCQM3rM+Pt9p)rDMyDWrc`gE$CW~)A1V*2Ne%euX?cGWKwVqm&ypi!|_&1AwBQp79Lk0}%#J7r#&^g=Kl_9$K?;tmc=YDe(CR-*<P757(KH!t$7Wf_rhcd@O&n6F){WE}4fnN4X@zNK>$CCR4VJ`#Wg+T9*;8)U2&(U!CeH!}Y-4ZWeoG}`hB_6QhQ|aSHW?RV>yTpS&7C)K-)AaYq;9X?%ThJAlfD)U$r*Jjv2Z?o&IZ5It;u-66fk|CJ%rU?`3@BQ|?rTNRS3L*aGP%;2RicAxa+he}C+S)32Igb}X?Mxusbu+b@?sI`lsoDNu{-~H7^Bjl*fx^GKOwhBul$2Ri*UV3>Zd0FuM0nph!>ZOx0Z>{8iaR_9ID1r=z57Rnlh<w)yO0{+rEwbdnIs2c5>#3@aMR2b0S%DOLArQiw}TrRs!Ek&3iHIa*Hlk8vwEVuGR8ANEA=c-z_ujmpEUE+XAeQ0&)w<o3g($;qj$c<ZL}~LTX-@zRipO0OC>)RR');Jp={}
for d in S:
 to=[x for x in G if x[0]==d and x[1]<=4 and x[2]]
 for k,x in enumerate(to):
  for y in to[:k+1]:Jp[x,y]=Jp[y,x]=Q(next(pulse),10**8)
def vec(d,i,p):return [((d,i,p),1)] if p else [((d,i,k),-1)for k in tags(i) if k]
def pulse0(d,i,j,p,w):
 if max(i,j)>4:return 0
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
   k%=39;t3=arc0[k*(k+1)//2+h1%39];z1=t3[d];key=i,j,((p>>max(0,i-j))^(w1>>max(0,j-i))).bit_length();y1=Q(cnt[key]*z1*z1,av[key])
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
   b0=M[i,j];assert abs(sumprod(w,c)*b0.denominator-z*u*b0.numerator)*10**26<z*u*b0.denominator
 return [{(i,j):Q(c[k],u)for k,i in enumerate(G)for j,c in zip(G,C[h:h+n])}for h in range(0,len(C),n)]
L0,Z0=solve(a1,l,{(x,y):q[y,x] for x,y in GG})
tax=Q(21,20)*rho*sum(wt[x]*theta[x]**2 for x in G)
base_cost={i:tax+Q(1,10**19) for i in I}
vb={};zb={}
for d in S:
 R=[x for x in G if x[0]==d and x[1]<=4];F=list(product(R,repeat=2));P0={(x,y):pulse0(d,x[1],y[1],x[2],y[2])for x,y in F}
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
   def f(j):return cor[n,m,j] if B is None else cf(B,n,m,j)
   return f(1)/2**(lv+1)+sum(f(tv+2)/2**(tv+2) for tv in range(k,lv))-f(k+1 if k else 0)/2**(k+1)
  M={(n,m):(e/pi[n] if n==m else 0)+Rfn(vb,n,m)-coef(n,m,k)/2**k for n in Idx for m in Idx}
  Z={(n,m):Rfn(zb,n,m)+s0*coef(n,m,k,1)/2**k for n in Idx for m in Idx}
  I7=range(max(k,1),8)
  u7=rho+e
  for n in I7:
   v={j:pi[j]*(Rfn(rt,n,j)-s0*coef(n,j,k,1)/2**k)/u7 for j in I7}
   loss[n]-=2**k*sum(v[i]*v[j]*((u7/pi[i] if i==j else 0)+h*Rfn(None,i,j)+coef(i,j,k)/2**k)for i in I7 for j in I7)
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
def excess(N,a,t,Tm,mean,T,ec,bk,P,rr,A,den):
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
   r.append((n,up(U*z)-w+(6<<n)*sum(max(j,n-j)<=7 for j in J)));mom-=n*v;prob-=v
  assert min(w for n,w in r)>=0
  return up(U*(mom+4*prob)),r
 ry,rm=rem(True),rem(False)
 J=range(N+1);E=();states=[E]+[(x,) for x in range(4)]+[(x,y) for x in range(4) for y in range(4) if x^y>=2]
 bins=[{} for i in S]
 for n in range(1,K+1):
  for i in S:
   D=bins[i]
   for p,b in enumerate(T[n][i]):
    key=n,p>>max(0,n-2),p&3,b,ec[n][i][p]
    v,w=D.get(key,(0,0));D[key]=v+P[n],w+rr[n]+bk[i][(1<<n)|p]
 def setup(i,u,y):
  D={}
  for (n,l,f,b,j),(v,w) in bins[i].items():
   p=u
   for k in range(min(n,2)):
    x=2*(b^k)+(l>>(min(n,2)-1-k)&1)
    if p and p[-1]^x<2:p=p[:-1]+((x^1,) if p[-1]==x else ())
    else:p=p+(x,)
   if n>2:
    x=2*(b^((n-1)&1))+(f&1)
    if n==3:p+=(x,)
    else:p+=((x^2)&2|f>>1,x)
   d=max(0,n-4)+max(0,len(p)-2);key=d,j,p[-2:]
   a0,a1=D.get(key,(0,0));D[key]=a0+v,a1+w
  h,R=ry if y else rm;V=[];r=[0]*38
  for n,w in R:
   d=n+len(u);r[d]+=w*U;V.append((None,d,w))
  if not y:
   h+=up(2*Tm*ry[0]/3)
   for n,w in ry[1]:r[n+len(u)]+=up(2*Tm*w*U/3)
  for (d,j,p),(v,w) in D.items():
   if y:w=v
   r[d]+=3*w*(U-A[j]);r[d+len(p)]+=3*w*A[j]+(0 if y else up(2*Tm*v*U))
   V.append(((j,p),d,3*w))
  return [U*h+sum(r[d]*(d-q) for d in range(q+1,38)) for q in J],V
 def step(r,V):
  for x,d,w in V:r=[a+w*b for a,b in zip(r,F[x][max(0,N-d):])]
  return [-(-x//(3*U)) for x in r]
 F={(i,u):[3*U]*(N+1) for i in S for u in states}
 plan={k:setup(*k,0) for k in F}
 for g in range(17):
  F[None]=list(map(max,zip(*(F[i,E] for i in S))))
  F={k:[v[0]]*N+v for k,v in F.items()}
  if g<16:F={k:step(*v) for k,v in plan.items()}
 return [(Q(A[i],U)*F[i,E][-1]+2*Tm*step(*setup(i,E,1))[N]/3)/(den[i]*U) for i in S]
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
 A=[];den=[];bw=[];mass=[];scale0=[]
 for i in S:
  c0=om-rmass[i]
  a0,b0=sorted((1+c0*x)/3 for x in (t,tmax))
  assert Q(33267,100000)<a0<=b0<Q(33438,100000)
  bw.append(int((1-b0)*U));mass.append(b0*(1-b0)+2*tmax/9)
  scale0.append(int((2<<60)/(3*mass[-1])))
  assert a0*(1-a0)+2*t/9>Q(44820,100000) and mass[-1]<Q(44878,100000)
  A.append(U-a0*U//1);den.append(a0*(1-a0)+2*t/9)
 sh=BITS
 P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
 rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
 ty=[int(x*t) for x in P]
 masks=[(1<<n)-1 for n in range(N+2)]
 for n in range(K+1,N):rev.append(array("I",[v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
 ec=[None]+[[bytearray((i+k+q.bit_count())%3 for q in range(1<<k)) for i in S] for k in range(1,K+1)]
 blocks=build_blocks(T,rev,ec,P,t,masks)
 tail=excess(charge,a,t,tmax,mean,T,ec,blocks,P,rr,A,den)
 def ma(m):return [0]*(1<<m) if m<16 else (array('Q',[0])*(1<<m) if m==16 else array('I',[0])*(1<<m))
 W=304;flr=[root(i-W) for i in range(-129,96)]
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
   fl=1<<(sh+2*k+(k-4)//3-(CUT if mid else 39))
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
       if not y:continue
       po[q]+=y
       if n<E and y>=thr:a0.append(q);a1.append(y);a2.append(rvm[q])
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
 assert B==Q(".012189898") and xx==Q(".069447342")
 gain,rate,pole_margin,result=verify(NMAX)
 energy=Q("3.8776946046")
 entropy=Q("3.4807032")
 circuit=Q(".351829337")
 gamma=Q(".8976217973")
 eps=Q(1,10**10)
 assert gain>energy and rate<entropy<gamma*energy
 assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
 result.update(
  all_passed=True, certified_c=str(circuit), certified_gamma=str(gamma),
  pole_margin_floor_trillionths=pole_margin*10**12//1, flip_count=len(FLIP),
  scope="Finite rational inequalities only.")
 print(json.dumps(result, sort_keys=True))
