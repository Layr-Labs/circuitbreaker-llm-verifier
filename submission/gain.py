import sys
from pathlib import Path
_ROOT="/snapshot/files" if Path("/snapshot/files").exists() else str(Path(__file__).resolve().parent)
if _ROOT not in sys.path:sys.path.insert(0,_ROOT)
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,comb,prod,lcm,factorial,sumprod,gcd
from itertools import product
from ast import literal_eval
from bz2 import decompress as unpack
from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
from base64 import b85decode
from zlib import decompress as inflate
def unpack_literal(text):return literal_eval(unpack(b85decode(text)).decode("ascii"))
S=2**72
def need(c,m):
 if not c:raise ValueError(m)
def up(p,q):return-((-p)//q)
def ratio(p,q):p<<=72;return p//q,-((-p)//q)
def iv(x):
 if type(x)not in(F,int):x=F(x)
 return ratio(x.numerator,x.denominator)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return-x[1],-x[0]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def scalar(x,n):return(x[0]*n,x[1]*n)if n>=0 else neg(scalar(x,-n))
def mul(x,y):
 a,b=x;c,d=y
 if a>=0:p,q=(a*c if c>=0 else b*c),(b*d if d>=0 else a*d)
 elif b<=0:p,q=(a*d if d>=0 else b*d),(b*c if c>=0 else a*c)
 elif c>=0:p,q=a*d,b*d
 elif d<=0:p,q=b*c,a*c
 else:p,q=min(a*d,b*c),max(a*c,b*d)
 return p>>72,-((-q)>>72)
def plus(xs):
 l=h=0
 for x,y in xs:l+=x;h+=y
 return l,h
def sqrtf(x):need(x>0,'sqrt input');p=isqrt(x.numerator*S*S//x.denominator);return F(p,S),F(p+1,S)
def machin():
 def at(x):l=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(16));return l,l+x**33/33
 x,y=at(F(1,5));t,u=at(F(1,239));return 16*x-4*u,16*y-4*t
PI=machin();mu=(iv(sqrtf(2/PI[1])[0])[0],iv(sqrtf(2/PI[0])[1])[1])
one=iv(1);zero=iv(0);mu2=mul(mu,mu)
raw=[one,mu]
for j in range(2,7):raw.append(scalar(raw[j-2],j-1))
pows=[one]
for k in range(6):pows.append(mul(pows[-1],neg(mu)))
mom=[plus(scalar(mul(raw[j],pows[k-j]),comb(k,j))for j in range(k+1))for k in range(7)]
v2=mom[2]
T=F(-293,800);a=F(28,57);t=F(41,57)
@lru_cache(None)
def r(d):return F(1)if d==0 else a*t**(d-1)+t**d/2+(F(d-1,2)*a*a*t**(d-2)if d>1 else 0)
@lru_cache(None)
def h(d):return F(1)if d==0 else a*t**(d-1)
def cov(u,z):
 i,x=u;j,y=z
 if x*y==0:return r(abs(x+y))
 if i==j:return r(abs(x-y))
 return h(abs(x))*r(abs(y))+h(abs(y))*r(abs(x))-h(abs(x))*h(abs(y))
@lru_cache(None)
def precision(coords):return inverse([[cov(x,y)for y in coords]for x in coords])
def inverse(C):
 n=len(C)
 if not n:return[],F(1)
 D=lcm(*(f.denominator for row in C for f in row));B=[[f.numerator*(D//f.denominator)for f in row]for row in C];need(B==list(map(list,zip(*B))),'symmetric');f=[1]*n
 for i,r in enumerate(B):
  u,e=gcd(*r),r[i]
  while u%57==e%3249==0:u//=57;e//=3249;f[i]*=57
  if f[i]>1:
   for j,x in enumerate(r):B[j][i]=r[j]=x//f[i]
   r[i]=e
 J=[[1]];det=B[0][0];need(det>0,'positive')
 for k in range(1,n):
  row=B[k][:k];v=[sumprod(r,row)for r in J];nxt=B[k][k]*det-sumprod(row,v);need(nxt>0,'positive')
  for i in range(k):
   for j in range(i,k):J[i][j]=J[j][i]=(nxt*J[i][j]+v[i]*v[j])//det
  for r,b in zip(J,v):r.append(-b)
  J.append([-b for b in v]+[det]);det=nxt
 need(all(sumprod(B[i],col)==det*(i==j)for j,col in enumerate(zip(*J))for i in range(n)),'adjugate i');J=[[F(D*x,det*u*v)for x,v in zip(r,f)]for r,u in zip(J,f)];return J,F(det*prod(f)**2,D**n)
def coords(pat):return((0,0),)+tuple((i//2,(j+1)*(-1)**(i%2))for i,ss in enumerate(pat)for j in range(len(ss)))
def controls():
 def msg(bits):
  q=1
  for b in reversed(bits):q=int(q!=-1)if b=='1' else-int(q!=1)
  return q
 words=[''.join(w)for w in product('01',repeat=6)]
 def prefix(f):
  st={w for w in words if f(msg(w))}
  for j in range(5,-1,-1):
   for w in map(''.join,product('01',repeat=j)):
    if w+'1' in st and w+'0' in st:st.remove(w+'1');st.remove(w+'0');st.add(w)
  need(all(sum(w.startswith(x)for x in st)==int(f(msg(w)))for w in words),'ray cylind');return sorted(st)
 m,h,z=[prefix(f)for f in(lambda x:x==-1,lambda x:x<=0,lambda x:x==0)];su={}
 for p,q in list(product(m,h))+list(product(z,m)):
  for c in m:k=(*sorted((p,q)),c);su[k]=su.get(k,0)+1
 need(all((msg(w)!=-1 or(w[0]=='0' and('0' in w[1:3])))and(msg(w)>0 or '0' in w[:2])for w in words),'overlap co');return su
def lower(pattern,sc,root_sign=1):
 coord=coords(pattern);K,det=precision(coord);sign=[root_sign]+[int(b)*2-1 for w in pattern for b in w]
 if not sc:return lower_motif(K,det,sign,[6000]*len(sign),8)
 return lower_signed(K,det,sign,sc)
def propose_triangle(K,sign,scales,rounds=32):
 from math import sqrt;n=len(scales);mean=sqrt(2/float(sum(PI)/2));variance=1-mean*mean;precision=[[float(K[i][j])*sign[i]*sign[j]for j in range(n)]for i in range(n)];baseline=[scales[i]/10000 for i in range(n)];transform=[[baseline[i]if i==j else 0.0 for j in range(n)]for i in range(n)]
 product=[[precision[i][j]*baseline[j]for j in range(n)]for i in range(n)];sums=[sum(row)for row in product];offset=[0.0]*n;offset_trace=[float(T)*sum(a*b for a,b in zip(row,sign))for row in precision]
 for _ in range(rounds):
  for i,row in enumerate(transform):
   d=precision[i][i]
   for j in range(i+1):
    old=row[j];bias=variance*product[i][j]+mean*mean*sums[i]+mean*offset_trace[i]-d*old;new=2/(sqrt(bias*bias+4*d)+bias)if i==j else max(0,-bias/d);change=new-old;row[j]=new
    for k in range(n):delta=precision[k][i]*change;product[k][j]+=delta;sums[k]+=delta
   old=offset[i];bias=offset_trace[i]+mean*sums[i]-d*old;offset[i]=max(0,-bias/d)
   for k in range(n):offset_trace[k]+=precision[k][i]*(offset[i]-old)
 return[max(0,round(10000*x))for x in offset],[[max(int(i==j),round(10000*x))for j,x in enumerate(row)]for i,row in enumerate(transform)]
def precision_int(K):den=lcm(*(v.denominator for row in K for v in row));return den,[[v.numerator*(den//v.denominator)for v in row]for row in K]
def tilted_products(K,sign,shift,mat,threshold,centered=True):
 n=len(K);need(len(shift)==len(mat)==n and min(shift)>=0,'shape');need(all(len(row)==n and row[i]>0 and min(row)>=0 and not any(row[i+1:])for i,row in enumerate(mat)),'triangular nonnegative');den,J=precision_int(K);origin=20000*threshold;need(origin.denominator==1,'center den')
 z=[int(origin)+2*a*b for a,b in zip(sign,shift)];columns=[[(i,sign[i]*mat[i][j])for i in range(n)if mat[i][j]]for j in range(n)];JU=[[sum(row[i]*v for i,v in col)for col in columns]for row in J];gram=[[sum(v*JU[k][j]for k,v in col)for j in range(n)]for col in columns];linear=[sumprod(z,col)for col in zip(*JU)]
 scale=den*10**8;D=F(sumprod(z,(sumprod(row,z)for row in J)),4*scale);B=[[ratio(int(i==j)*scale-v,2*scale)for j,v in enumerate(row)]for i,row in enumerate(gram)]if centered else();ell=[ratio(-v,2*scale)for v in linear]if centered else();jacobian=F(prod(mat[i][i]for i in range(n)),10000**n)
 return B,ell,D,jacobian,gram,linear,scale
@lru_cache(None)
def exp_interval(x):
 shifts=0
 while abs(x)>F(1,2):x/=2;shifts+=1
 a,b=iv(x);lo=hi=S
 for j in range(16,0,-1):v=(a*lo,a*hi,b*lo,b*hi);lo=S+min(v)//(S*j);hi=S+up(max(v),S*j)
 error=up(36*S,35*2**17*factorial(17));lo-=error;hi+=error;need(lo>0,'positive')
 for _ in range(shifts):lo=lo*lo//S;hi=up(hi*hi,S)
 return F(lo,S),F(hi,S)
def hermite_expectation(nodes,moments):
 def convolve(u,v):
  out=[0]*(len(u)+len(v)-1)
  for i,a in enumerate(u):
   for j,b in enumerate(v):out[i+j]+=a*b
  return out
 need(len(set(nodes))==len(nodes)and 2*len(nodes)==len(moments),'interpolat');total=F(0)
 for x in nodes:
  l=[F(1)];slope=0
  for y in nodes:
   if x!=y:l=convolve(l,[-y/(x-y),1/(x-y)]);slope+=1/(x-y)
  v=1-2*slope;p=convolve([1-v*x,v],convolve(l,l));a=sum(c*(lo if c>=0 else hi)for c,(lo,hi)in zip(p,moments));lo,hi=exp_interval(x);total+=a*(lo if a>=0 else hi)
 return total
def lower_signed(K,det,sign,sc,transform=None):
 n=len(K);need(len(sc)==n and min(sc)>0,'witness sc')
 if transform is None:
  den,J=precision_int(K);v=[x*j for x,j in zip(sc,sign)];row=list(map(sum,J));t,u=T.numerator,T.denominator;s=den*10**8;B=[[ratio(int(i==j)*s-v[i]*v[j]*J[i][j],2*s)for j in range(n)]for i in range(n)];ell=[ratio(-t*v[i]*row[i],u*den*10000)for i in range(n)];constant=ratio(-t*t*sum(row),2*u*u*den)
  jacobian=F(prod(sc),10000**n)
 else:B,ell,D,jacobian,*_=tilted_products(K,sign,*transform,T);constant=iv(-D/2)
 mean=plus([mul(v2,plus(B[i][i]for i in range(n))),mul(mu2,plus(map(plus,B))),mul(mu,plus(ell)),constant]);var,third=centered_moments(B,ell);low=two_node_lower(F(mean[0],S),var,third)*jacobian/(2**n*sqrtf(det)[1]);return iv(low)[0]
def two_node_lower(mean,var,third):
 from math import sqrt;v=F(sum(var),2*S);k=F(sum(third),2*S);value=F(1)
 if v>0:
  a=float(k/v);b=sqrt(a*a+4*float(v));x=F(round(512*(a-b)),1024);y=F(round(512*(a+b)),1024)
  if x<y:
   def term(a,b):h=b-a;p=1+2/h;w=1-p*(a+2*b);ev=b*b*(1-p*a)+(w*var[w<0]+p*third[p<0])/S;ev/=h*h;return ev*exp_interval(a)[ev<0]
   value=max(value,term(x,y)+term(y,x))
 return exp_interval(mean)[0]*value
def lower_motif(K,det,sign,scales,rounds=32):order=sorted(range(len(sign)),key=sign.__getitem__);precision=[[K[i][j]for j in order]for i in order];signs=[sign[i]for i in order];widths=[scales[i]for i in order];chart=propose_triangle(precision,signs,widths,rounds);return lower_signed(precision,det,signs,widths,chart)
@lru_cache(None)
def marked_cov(same,turn):return t**same*a**turn*(a+t/2+(same*a*a/t+turn*t)/2)
def marked_gram(n,edges):
 adjacent=[[]for _ in range(n)]
 for u,v,tag in edges:adjacent[u].append((v,tag));adjacent[v].append((u,tag))
 rows=[]
 for root in range(n):
  row=[None]*n;stack=[(root,-1,-1,0,0)]
  while stack:
   u,parent,prior,same,turn=stack.pop();row[u]=F(1)if parent==-1 else marked_cov(same,turn)
   for v,tag in adjacent[u]:
    if v!=parent:stack.append((v,u,tag,same+(tag==prior),turn+(prior!=-1 and tag!=prior)))
  need(all(x is not None for x in row),'marked tre');rows.append(row)
 return rows
MN=(-4634,-1629,379)
def edge_motif_gain(orthant=0):
 raw=unpack_chart(';7AM&%K!iZ0Njis;dz!8UrowW36uxF)xHS{Q>9vrJ(6$aI-uD;GB}2%Y8SFos9WR<#S=;#ajmv@wu>&aK=*ssi#%b&)q=YslY4yM-4CrkLEgBxS<_H6rN%WhAw<i@OZ{q|3ylMxJJv}bzWk!pX>iusw_DDWYO7QkGt<AWV*PF&v+SEZ>fqw8ugih@_6w*C=q5;-PqdQYUihn{%PGNu3FM1NHO_X_V`D3Yb{^6r>Dg0NmF<>%^0Ht%?7Y8&<C-uR9O6cLUdadWr1Q+j(<v!Y8*BfK5%p(BTP3}q{4B|1X@0}1(0n9|J0U(6T&*$>*`b}UU#7QG4zlE!onnA20Jd)lz@SO{Bi-xPjNKJ+Et@!Xc}wvKh>krUY$)B2Pu{6JX;+Wgrl294S$4M!2IBaX%>{1;73zh$YuiFyOar6|lWtRwOePI}nf5kL;fP6niY;e*?_o>~JvUP@X>c&NR4{!_tF9xmYFO69Il`xeaUkLJhFEA+DiwGF>eq(z_8)3$fFmNTY@3bam$4W9I*MGKucRA<YQ|1kD}aXBHfbsvNi3vPBn$HxJxk*achBXez0Z%HMoa-j=RJd0Z@8cHn`X}XV*_wdz?dCb@Lt2KytVj-cI%SM=G>7WolrKI(3pqOoxUJ?h3xsd_BA6`Q2eq=>%l$yEM=lp>OG5Nl#Y$#h)DU1tWyoYT&*O>CXmF5R8C?h2i^6x-wpD`B?LZ{X&Dv^0UOyz!WeG1ayw}67En#=LLRz;I@KqNcSP#`fIx<<35pZr5IiJAGXO2DoOw0`&YEZR=Z!Hq>Xgyv3NLCz)vM-irHn62PYimkJa<sD>JiW`scVY&DK{*zFUNrz68y)--K>74F9a2>V(H&PUbe~rMp4nmEn?Hr>W4tL;9LEJ^;w+tnu+*Q@tPYfhk(2A>tvtE%CSceUUg})J@hg8FL8K%@nPaTv0`}(uOwfTDEs~{8^R+aCG(#vWM)j)TbSuBFk|D4tBkon=CmaefSuAG{V*Vgu)82J&A6CrNEh@!oOrxRLJidI<@fb?6Q_gW`F;gY3QBxxdmICE23h5J#uPnK#3yX*FMJvHc$U-o&iy$R8czOOWf)`gJ1N2e(47J!ugcN<yIr;e!Ie?xkkT1V@KdG;H&`v!d=Sm}IbhK?%_W4ydwL$b)$5BMcq<#f$8-o@jzugPp?z?W+pmw%#B6fqSTOJ1b>o!Pnnr)OX%^OCBPvHY0{Yp~xi1h8?f?&Nm5<VyU}wmjO_phVa>oqZpjkWUu6HYYTe~F_*aD-T@D&`>NF+Pe`|lI$DnRF;J`ElY6a^D#-2fL`&*^}9CI7w9e3EZk9mj@tv+|av93Aq)APN3s8jeYbEs5MobM1T%v_;~NS8@UxZz+6&2WX!JLzDWxD01KLHy1B@bs%Rw6ukhWcW_%?=_Q8q;iFR`5ZPueB^ZeSZcgw>!1|?m`SvTYze3sLu~d1qA2d=%cQx(bQ_<c4UGa_E?Yl&5h?Vn-0yCm0Dik;4gVH;JnE@KPL&W^<;El71PIj%i0hk;c%Kx%_4AV`B5RrfW$I9W~WQR<D@x7hBfODFWT?S(Y8byJ%k%{%oIgAi`c!psLz2}l^5Z6$o!hqH4M-a+D11yFFi8wu>pcI6cP0Lh-aI{ZfshF0yeiIU(x1%B&L6u-XC!#>oRHQ>Sw**1&WcE*tAeFc3{3x*Z1MI;tz+aAEmZ-ih#sk-#FoihwVdUAF=|cYD`(0>FS<M?QC^di1*>@*`|Irn#N#(E|%TXku?l{cEHg^IQh!APaHU#P~UUXyLGK)4P{%QiV_+2nJ7VIPS;<Z`JR*Awd0f+kXz-m|_MLqVL=MIMW!@N)gw=uSVLtiC*wf|#WUs!)T(VN4KuY@e|u(Tm?U>SjB$-t-g-LngA&Z-DM$At8PAn2}>DUE>&3kY3$LN7re%JGZxC-D0un~K<jqexZiP0tzeOyg_aXW##cj;rkY|Gje<D?i1OFq4}=U?zs{^~02{?pS>r=s*UwDf2V!F&vV}i!)_gdB3aP*6lWEDOe9{gl}fvC#q_lJp;baS~7p4#+2bFreW^bcCI!7G%;BjnHIW<iHG?4*7nA<hUvG8AhEM8ky0014z=j$7vycB<95g}0Ibd1_nkLwG(9t^Az#&_v>*gEYw%<`C;8yi_Qn1!2L#qz(z}{7waXs$SA!4GP~A)rI&4ccb?yGZ6d9N}KJtYc=n3Oh!&D7Bek2P;&S*iPkmjCZ<5OF5H``$?hG?q+k`xU}gP*w?@dmEW3FMHLNVN)M_44{uVe8k)J-Me6t)jYf29#i>-dXzOm?TKi&Mc|O-h(fJY97hMG~S8qn`e2_JB;_;o;N5Low^|xE^IsvQ{l;Z?<EF@jpYOj-;b0xNZkwM2sv)8&WfSp;9zm$-0iL`>s;dN&H3rkJ2-p^i-&YHUr__7x@vGns7=Dyn17w@><e(M<<ayZ3Y!C?>1d2*Ygf{&w)Nd_t0k*BL8iLD>-;J3;4UC8uC%?HRpJpVUV;d+6&pK)5aH6UgX?L;otoLQ`%m+STD<Frrt;0!(K`my0j_?fb~<HvI%X&j_in5CWH)BcHjq-d$x?f!T<`d)o}X2Iu@W;*|6D22Tw2In481_d*M!|s`=cWKnqRB*eT3;HTkdX29o3O}d=4Wxzf5*B{r&B%jxcS)W0?rJ8ydzn-x?#?Pt4f<%yca_OH=`bJMyKb2tIpQ0r1*o%4-p4KtIRi5PW?Oi5##ecsmKvG?t>|P)^hk3jE!XV>3#1b^Ypd#Ube>f}oQeYq<^`Yh&IO6B5)gzFlQl<KxTn*fsqn`Nh++!H=*Yvn|b0HB+=U4#Lp8>%-(#{E;~jlvG79ruHLVTSceqvmc2K|6QU;+qM|Rrv+qG5Vt4%>2YO}eTU??f!Yl+qBtGiTU?6!U&54}jwa2EI+m{=JGLFrA*RhOOG=QZsTc2h_u}Q!_8tJR3YrFYD-~1z`Un&B11Qs`9|<=FGJ~FL!!iCM+Yj<~%<P<&(s!gioH+%Qf9I+`2nd0hNT%-o9Sw<*xXGX(*@FSUmIt#-NUKwIy{mQOE_QpqH9-J{3b;1mbQ$-6zj*FDbWW=tTQ;C!kBYsrsJVrZ@)EP82&Eu8y4ERJ)Ptp&cL}!SGD5+~Jzem<hK=Zyq#Ylw=M}aycmK%6LEpdAdi^Jfh_D6#BCkfoh(w!jIL6>D&zlEKZNA1uxC+oo`n$t~#=km_R(0-dgHq(2qW9FAPA;mA`0d|qY`A`pmqGwWE^o|UrFaE9O05Ut#blv-oQ2^|_1?JA8yjr%qt=;o6f)oSfmGEZM^Zp=R=~G(C(Du_Ijh(s|JDAxS6-F%nWz&^cOu45o#fU4Ur-HyaJ2d?K0x&g>+M&dF95a!==WSk1ky2_)EW9mtL$_7<{-RBB=vD8W|ez*THEdY{G=EBk&eRvtRx4Rjsb6<onXTtk}Ko!u^x&p@H}M#wvKWtAG151dMM|KXZmwlQX}=-ylO|~E;IOiuUQn`cfi*{qyS3zVmmE>&Ug>v+Yvm-JZ^RpN2Sx9N=o8z?PtogLmehu=vN^En2<1b=OiPDfK>6pT(K|>PHwlJx|^@)_2!lAfwF%}qu=fmrZ!2+Z`IB8v#o&|0LLMo6MV|@B#WsX(JbSZ=kwU2wIAGl<bSYkfa5H^vN~lrw<Xewxywwg?ct`29FRc(q|q}n!h7IffJQM~T@9>e6TC`^1F>S&v3-EAH+5Tn7v4Lcc*K*4dd0r?11Js|QPhR*=KqaDBr<!S3xUYv-SOq;=^4gP-!EspOgXksRwQX4oT=+$8!(n!szC))Nrt~N1|f=QD081<)d0>V2cBP20OZz&fK_8-Z*qA~9EqL8jnSy2+342WwC0w)`4d(TY7@TFRGk-PZE!BV;M8XIwgvqhk{>HOin9>o_Ut<kOB-cC5v}6CUhThK{kc>&Cm0eW?@Td8`2}CeFH6`L8Y|;yLA|7G6q(k;Q?qPHAjlearRExK%(Ll|TEg!fvuv#B5#JhygrAgySsajx<f&U)xQ@W0g5}WFeUDkc2o?FEz^$XPo;tSB=3Z9O#nP~SS5O|Qr1&ZJg2~vWd+ivBYEGDpbTe?+IQ)LZC_OnCeL{}&<dY*oBfm;j*_fUL$iZ~d(JXji!8hH|0Vh55^RMk|j$1D`Y+z@#%g^3Z8RgKQ6x#g14qL<@0?JhT@PEJo_>!I4W=@ma6}RClwXu;ha^8(e2o!Wg;D`=3;yP-0+U9X~kWpLTyBdZzqDDMhp?jc?4WlZXi%FDR016QA-S`!ELS~~OJd><ipH+N>It6GVAz9zj(ka1HfW*hnl&%YHXfA}B6#GPAaHL-7hQNb#VpXf!c)nqr%=~sL`N<Ap%EURc=)r*3q43azU#zRPQ}ii-u-|O?S5lW*cK7%W9f;*2T+y{}^0D0_6@ZVi-$>($fr>3W22$1$NQK!d6~h4I`HP##sb%l5jpf%5gy_ad$5FtO9)BDN+GE%j9{`wh*b0aqkgt!grN7?Nv=Mqz#Y6k+0WXXE8k_(')
 witnesses=[];at=0
 while at<len(raw):
  pins=tuple(bin(v)[3:]for v in raw[at:at+6]);mode=raw[at+6];need(min(raw[at:at+6])>0 and 0<=mode<10,'singleton');at+=7;n=2+sum(map(len,pins));shift=[v*60 for v in raw[at:at+n]];at+=n;mat=[]
  for i in range(n):mat.append([v*60 for v in raw[at:at+i+1]]+[0]*(n-1-i));at+=i+1
  witnesses.append((pins,mode,(shift,mat)))
 need(at==len(raw)and len(witnesses)==120,'singleton')
 def incoming(prefix):
  outcomes=set()
  for exterior in(-1,0,1):
   trit=exterior
   for pin in reversed(prefix):trit=step(trit,int(pin))
   outcomes.add(trit)
  return outcomes
 def step(trit,pin):value=trit+2*pin-1;return(value>0)-(value<0)
 def line_bits(left,right):return int(left+step(right,1)>0)+int(right+step(left,1)>0)
 def matching_bit(main,perpendicular):return int((main==2)+(perpendicular==2)>(main==0)+(perpendicular==0))
 for i,(prefixes,_,_)in enumerate(witnesses):
  for earlier,_,_ in witnesses[:i]:need(any(not(u.startswith(v)or v.startswith(u))for u,v in zip(prefixes,earlier)),'disjoint singleton cylinders')
  for x,y,l1,l2,r1,r2 in product(*(incoming(p)for p in prefixes)):
   left=line_bits(x,step(y,1));right=line_bits(step(x,1),y);left_perp,right_perp=line_bits(l1,l2),line_bits(r1,r2);need(step(x,1)+step(y,1)>0 and left==1 and right==2 and matching_bit(left,left_perp)==matching_bit(right,right_perp)==0,'singleton positive edge and degrees 1, 2')
 @lru_cache(None)
 def geometry(lengths):
  x,y,*rays=lengths;n=2+x+y;edges=[(i,i+1,0)for i in range(n-1)]
  for j,length in enumerate(rays):
   endpoint=x+j//2;previous=endpoint
   for _ in range(length):edges.append((previous,n,1+j//2));previous=n;n+=1
  return inverse(marked_gram(n,edges))
 def lower(pattern,mode,transform,o=0):
  x,y,*rays=pattern;lengths=tuple(map(len,pattern));shape=list(lengths);j=2+len(x)+len(y);indices=list(range(j))
  for i in(2,4):
   a,b=shape[i:i+2];r=range(j,j+a+b);j+=a+b
   if a>b:shape[i:i+2]=(b,a);r=(*r[b:],*r[:b])
   indices.extend(r)
  K,det=geometry(tuple(shape));sign=[2*int(b)-1 for b in x[::-1]+'11'+y+''.join(rays)];n=len(sign);dist=[*range(len(x),0,-1),0,0]
  for length in lengths[1:]:dist.extend(range(1,length+1))
  def key(i):s,d=sign[i],dist[i];return((s,),(-s,),(s,-d),(s,d),(d,s),(-d,s),(-s,-d),(-s,d),(s,-i),(-s,-i))[mode]
  order=sorted(range(n),key=key);ids=[indices[i]for i in order];precision=[[K[i][j]for j in ids]for i in ids];s=[sign[i]for i in order];return iv(o(precision,det,s,[1]*n,T,PI,tuple(F(x,1024)for x in MN),hermite_expectation,tilted_products(precision,s,*transform,T,0)[2:]))[0]if o else lower_signed(precision,det,s,[10000]*n,transform)
 oriented=sum(lower(*w,i<1 and orthant)for i,w in enumerate(witnesses));return{'oriented_lower':oriented,'gain_lower':2*oriented,'scale':S,'cases':len(witnesses)}
def radial_moments(v,n):
 def pair(a,b):return F(iv(a)[0],S),F(iv(b)[1],S)
 zl,zh=sqrtf(v);pl,ph=sqrtf(PI[0]/2)[0],sqrtf(PI[1]/2)[1];z=-v/2;p=sum(z**k/(factorial(k)*(2*k+1))for k in range(18));q=p+z**18/(factorial(18)*37);el,eh=exp_interval(v/2);need(0<v<2 and 0<p<=q and pl>zh*q,'radial mom');a,b=el*zl*(pl-zh*q),eh*zh*(ph-zl*p);I=[None,pair(a,b),pair(v*(1-b),v*(1-a))]
 for j in range(2,n):a,b=I[-2];c,d=I[-1];I.append(pair(v*((j-1)*a-d),v*((j-1)*b-c)))
 return I
def angle_coefficients(K,v,W):
 entries=[((1<<(4*i))+(1<<(4*j)),(1+(i!=j))*(((-1)**((i==0)+(j==0)))*K[i][j]/(v[i]*v[j])-1/W)/2)for i in range(8)for j in range(i+1)];den=1<<32;terms=[(e,up(a.numerator*den,a.denominator))for e,a in entries if a];polys=[{0:1}]
 for k in range(1,5):
  p={}
  for i,a in polys[-1].items():
   for j,b in terms:p[i+j]=p.get(i+j,0)+a*b
  polys.append(p)
 def weight(e):
  r=1
  while e:r*=factorial(e&15);e>>=4
  return r
 out=[]
 for k,p in enumerate(polys):
  a=[0]*(2*k+1)
  for e,c in p.items():a[e&15]+=c*weight(e)
  out.append([F(c,den**k)for c in a])
 return out
def radial_overlap_upper(C,v,K):
 W=C-T*T;gamma=-T/v[0];need(0<gamma<1,'radial til');J=6;shapes=angle_coefficients(K,v,W);I=radial_moments(W,8+J+2*(len(shapes)-1));bounds=[]
 for k,a in enumerate(shapes):
  n=8+2*k;u=0
  for j in range(J+1):
   coef=sum(w*comb(j+h,h)for h,w in enumerate(a))
   if k%2:err=sum(w*comb(j+h,h)for h,w in enumerate(shapes[k-1]));coef=max(0,coef-F(k,1<<32)*err*(n+j-1)*(n+j-2))
   need(coef>=0,'angular mo');t=coef*gamma**j*I[n+j][k%2==0]/factorial(n+j-1);u+=t
  if k%2==0:speed=gamma*(sqrtf(W/(n+J))[1]if not k else sqrtf((n+J)*W)[1]/(J+1));need(0<speed<1,'radial tai');u+=t*speed/(1-speed)
  bounds.append(F(iv(u)[k%2==0],S))
 u,a,b,c,d=bounds;need(c>0<d,'radial nod');h=d/c;return exp_interval(-C/2)[1]*(u-a+b/2+c/h**3*(exp_interval(-h)[1]-1+h-h*h/2))
def overlap_credits():
 def sent(w):
  out=set()
  for tail in(-1,0,1):
   x=tail
   for p in reversed(w):z=x+2*int(p)-1;x=(z>0)-(z<0)
   out.add(x)
  return out
 need(sent('01011')=={0}and sent('1011')=={1}and sent('00')==sent('0100')=={-1},'overlap exclusions');raw=bytes.fromhex('2b060404010406042b02041b040401141b040401041b0414020a1b040a02041b0a0a01090608080304060908010a060908010906080a0109060a08010906080901');seen=[[],[]];total=0
 for i in range(0,len(raw),5):
  a,b,c,d=[bin(x)[3:]for x in raw[i:i+4]];w=raw[i+4];s=i>=35
  for p in((a,b,c,d),(a,b,d,c))[:1+(not s and w==2)]:need(all(any(not(u.startswith(v)or v.startswith(u))for u,v in zip(p,q))for q in seen[s]),'credit ove');seen[s].append(p)
  ix=coords((a,b,c,d));sg=[1]+[2*int(x)-1 for p in(a,b,c,d)for x in p];K,det=precision(ix);total+=w*lower_motif(K,det,sg,[7000-2000*s]*len(ix))
 return total
def overlaps():
 tot=0;rows=[]
 for a,b,c,d in product((2,3),(1,2),(2,3),(2,3)):
  pts=((0,0),(0,1),(0,a),(0,-b),(1,1),(1,c),(1,-1),(1,-d));rows.append(pts)
  if c>d:continue
  K,det=precision(pts);v=[T*(1 if i==0 else-1)*sum(k)for i,k in enumerate(K)];C=T*T*sum(map(sum,K));need(C>0 and min(v)>0,'positive s');v[0]-=T;val=radial_overlap_upper(C,v,K)/((2*PI[0])**4*sqrtf(det)[0]*prod(v));tot+=2*(1+(c!=d))*iv(val)[1]
 seen={0}
 for e in bytes.fromhex('088aabb3b9a291bffefdf7ece6d5c4'):i,j=e>>4,e&15;need(i in seen and j not in seen,'overlap tr');seen.add(j);ix=tuple(sorted(set(rows[i])|set(rows[j]),key=lambda p:(p!=(0,0),p)));n=len(ix);K,det=precision(ix);tot-=2*lower_motif(K,det,[1]+[-1]*(n-1),[5000]*n)
 tot-=2*overlap_credits();need(len(seen)==16 and tot>0,'overlap cr');return tot
ROWS=unpack_literal('LRx4!F+o`-Q(0BaDHi|%tQ!D8fPdfs1ONeG2)}#0LN1}kmz9OE-kY}A*KwOiTr|XLo=SjfdKijIXf;p5nWa)>5}uI)Ndy1@5T!Je+MbeP9Styq#4se&695DNX<9%bL8Sdn+xqVP`9E`)`uT5h%z4qI@wmHiMI@-UVO9{KmXuSv9y~70P?RT=EcwMdr*9v7uEBL-LFcWP<wP51$KF@eW6yeE)pU-*OP;CR_|uXgeG^B=cVDpCwR?J*+#!S9;)Oes?;9skI_-`Yv{A#&)??vU(iGdgPY(2}1gwzGQn#IVV%QrwFD)}eo=!tda%xt)w~|5y#-&;^DqDzEtg(>QE!wrV$6Ld0UnJ^UQu*Rekj~MSkyX9kx7l6rKI^B43i3etYT)o-_iwFnNB1-u%kCF92a{{K=Q6zWg|%TllS9#ou(zZ&Ey!F7*F!-+V^-XSiRedqw-IK$j^i`TXvLZ6E2X@3H?5V2b^hRa6jHG?tuY9PocqtWes4dmXe>ovw0?O-XKrRKFERER#4?p$(h1G3{MDna{B~jUIfv+{(n?Zgq$UO$AgG#G3L?iMp*`;n^D}NCo}A9NL~NQOVklxLsv;?ZCMvS5qN1q`a7Km@imIxruD#9s``M|VUbBbxySrXaX5=hyJFE_+u>)BxsMQljwq$7gJnIZ}*IqPxGj2z`6j4PKQAIxofIoa;>*Fs{b@NM3h(5Sw8Z|N5D4n~!_K$M!W693ZUo?JJstrL}sD)9y?S*NrEFeY=Myi8fp+VoqwcXs8b>aB;%KTWt5KtcsJ_54V$LK;n-I(oJps8X|+ei}A{5m(@njj-ke!+e<VH^!<4l4!MVj~7<pbCi?#FkzA&@9i7*6&5Ew?t%@roh4+t#1ycV0Cm0)<GbhNNLNm%7QnQgFF&J4~O2#H(1$~O*Jf%`gd+>ghbS>jh7=Dgp+)ozIP5*Cj#hd(!|K&0_JIDTa@bCmPuBH)yPg?-rt^Z_aZ2Wq9Th$(IGb|VCw4{h!Lb{Q%rRB$6rCG>IEN~1Ojy+Eg=%7rO23m_lMM;oAg<4a~fT|HqbU52yd_>!F2_EJ?Zaz&XZpzGL)*uiXhNN^u4n}s%a>VUW@e6$6-rBL#aW$+s&VBD`{L#ZM?-OjFZ{Ma{J{s*^Tur`^VbmZfkKU<3&nBG;K4Tjn<my2vsO5ScS<<(WplczL&o*zK?k8cSU-Ae!n<==C>@FwuZHX&xZ!<8RdfZuY2%mV3Rv`$H&ul$a$&QDN?Ux)A?2u!7%rIy*O@j2(!fBtymO@09)1F<=z?uAS&7lXWZ_wtsy3RTsKF~a!@p8-Dfm0yOC3NPR=4s_&(b-=uu}K#W%QEy}do##VI?MNPFO_!|%7+ML&rT?=kdB1eGdrJ+9AeIPyv)mEN50RgGxf*=RUbV;sZCY4?voBNTjC)xC!>G1jyf_1BQ^F9U*S5J*W2;snItR|JdLi{!=8KGiI!!tpBpaQW`T>f@ZY33l8U-wx{`e6>aN7vv1v_tACd)mRM@85DafvO9;~-39hgDMwO>Gy*ZcZR=Hv0H_d~4^0G6zC8oUBXpV=ja|T^;usNq*Yk7dh~O(gAhy_L{R3BLWDmfHVG+FWKT!c1T9es&iDsAFglD~&RINpz#&lWh>h7Iw^`+=~FMaGhNd<1aEi3v4!4Q2^MaXvWwCq;OkU;{Y>l>Gby?eQfh%FGu%tnorAwi(3H9(gz<j6}6;jo*X0|N9wC3Za3Df&xhc#0$JqZP@o1W(sghK;jck%e~Tt9MB7<hQ6z*hK)QDp@HWBKD{BAfKtUaoP5rGB1K9phZ!(_>6fWEQD1ScpS`n9iDJ_g%MtvuE2gmzfRzwyU7icWE{jbXB8v(qK8i7;j>&h%bFXjmu0Htyg}ZtG-RwpZ07O}E2|$UzK7n%2^-<PhTG}X)j`-GdXy^A%_oEyo}Y&3H$JbUU(_g9_`8xR!i0jZVMw?')
PACKED_EXTENSIONS='LRx4!F+o`-Q(5%2RnY(i6B+<O<bU7*3Qz-C%wVqAlyK8VK`5q}G;LET$)E`}6G1980wkJ%4FwG}zy_caLkT9;ixf~6Mll%_kS-t7WhDwFKtxJWsRWFXl!*qAOanr+02qrxy9#|4DY&gbM1s5y@lt`fixlfNbLHRK8F%~bGVZfORa9K!{jt3HBf(mmyK`czb>|Bu!gRVqz)bH8yX?~X=4@7VWvsoPxU&|7+fML|;AzsbxK{~`kYzoZh!jAQqWd-Ly>hjGv{;EEfU+zFfQT$uC@3f_RTNZIKJd{kSp`)ANQ{dXEEX(L7%DMD5ELRHELf<l7(h``6-0DvK6lyyPh}ZpPVk|u&~9jqc0iBMl~eL`c`fug_e`D{0wduNOe_V6$q1mNQDQPcWEGH`_Jp9UUhN8~8EQxywwjjY7B=Si%qWkjC1Be7_dM#xKUf}!6)+@>QvoB=sMYg#KIIm!G%!&eDa$vvey>-?x%Wo8b-f=FA&;(@X`A1(L@-IzDT@!embsM-d0B8=^;#zCh4d1P`@HYjn8o`vC!VE5d$I1k!D>(<2@s4y6>U0I)o#ZR7p_d`6_&6U8FDkKm@s9{(d(9;b5{y^&36;M-mU7Lx(0%RUD-j+<p?GrzZqNX$(r|5-jJwhcg5~g?cW0<gv91^T0Dh!j*HjQL7F_7ClI>`$7XY^fy+R(rgOChfgkWA^XL)r1NOyE-yVaX#oUoj6eK+@Rdhf'
def gain_extensions():
 def message(bits):
  x=1
  for b in reversed(bits):x=int(x!=-1)if b=='1' else-int(x!=1)
  return x
 def regions(prefix):
  if len(prefix)==8:return{prefix:(message(prefix[:6]),message(prefix))}
  a,b=regions(prefix+'0'),regions(prefix+'1')
  if len(a)==len(b)==1:
   x,y=next(iter(a.values())),next(iter(b.values()))
   if x==y:return{prefix:x}
  return a|b
 parts=regions('');total=0;seen=set()
 for term,multiplicity,scales in unpack_literal(PACKED_EXTENSIONS):p,q,r=term;key=(*sorted((p,q)),r);need(key not in seen and multiplicity==1+(p!=q),'fresh ray');seen.add(key);(a,A),(b,B),(c,C)=(parts[x]for x in term);need(A+B<0 and C<0 and(a+b>=0 or c>=0),'fresh ray');total+=multiplicity*lower(tuple(term),scales)
 return total
CH={'00 0 00':(-2604,-1219,-383,1553),'00 100 00':(-2908,-1227,-271,1747),'011 00 00':(-4734,-1902,-461,1404),'00 0 0100':(-2988,-1246,-233,1700),'0100 0 00':(-2774,-1154,-186,1806),'00 100 0100':(-2348,-736,701),'011 00 0100':(-2699,-707,953),'100 0100 00':(-2340,-741,694),'00 10100 00':(-2452,-778,645),'011 0100 00':(-2650,-702,956),'01011 00 00':(-2221,-673,879),'0100 0 0100':(-2313,-699,761)}
EIGHT={'00 100 00':513165417687050454,'011 00 00':547471531168765332,'00 0 0100':226651553862534470,'0100 0 00':185483100197012020}
def cfloor(rays,sc,chart,orthant):K,d=precision(coords(rays));signs=[1]+[2*int(b)-1 for w in rays for b in w];return iv(orthant(K,d,signs,sc,T,PI,tuple(F(x,1024)for x in chart),hermite_expectation))[0]
def eight(orthant):
 for line in ROWS.strip().splitlines():
  p,q,c,k,*v=line.split();r=' '.join((p,q,c))
  if r in EIGHT:need(cfloor((p,q,c),list(map(int,v)),CH[r],orthant)==EIGHT[r],'eight-site')
 return len(EIGHT)
def compute(orthant=None):
 budget=controls();seen={};one_side=0
 for line in ROWS.strip().splitlines():
  p,q,c,k,*v=line.split();key=(*sorted((p,q)),c);need(key not in seen and int(k)==budget.get(key),'disjoint c');seen[key]=int(k);rays=(p,q,c);sc=list(map(int,v));chart=CH.get(' '.join(rays))
  if orthant and chart:w=EIGHT.get(' '.join(rays))or cfloor(rays,sc,chart,orthant)
  else:w=lower(rays,sc)
  one_side+=int(k)*w
 need(seen==budget,'all cylind');one_side+=gain_extensions();overlap=overlaps();gain=2*one_side-overlap;need(gain*10**6>1287*S,'shifted ra');return{'scale':S,'one_ray_lower':one_side,'overlap_upper':overlap,'gain_lower':gain}
def centered_moments(B,ell):
 n=len(ell);di=[B[i][i]for i in range(n)];rs=[plus(r)for r in B];bs=[add(mul(scalar(mu,2),rr),l)for rr,l in zip(rs,ell)];q=[(neg(mul(d,v2)),b,d)for d,b in zip(di,bs)];hz=[plus(mul(x,mom[j+1])for j,x in enumerate(p))for p in q];hzz=[plus(mul(x,mom[j+2])for j,x in enumerate(p))for p in q];var=third=(0,0)
 for p in q:
  for i in range(3):
   for j in range(i+1):
    u=mul(p[i],p[j]);d=1+(i!=j);var=add(var,scalar(mul(u,mom[i+j]),d))
    for k in range(3):third=add(third,scalar(mul(mul(u,p[k]),mom[i+j+k]),d))
 ed=[[scalar(x,2)for x in row]for row in B];v22=mul(v2,v2);v23=mul(v22,v2);cm32=mul(mom[3],mom[3])
 for i in range(n):
  for j in range(i):e=ed[i][j];e2=mul(e,e);var=add(var,mul(e2,v22));third=plus((third,scalar(mul(e,mul(hz[i],hz[j])),6),scalar(mul(e2,mul(v2,add(hzz[i],hzz[j]))),3),mul(mul(e2,e),cm32),scalar(mul(mul(e,v23),plus(mul(ed[i][k],ed[j][k])for k in range(j))),6)))
 return var,third
def unpack_chart(payload):return decompress(b85decode(payload),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def unpack_adjacent(payload,quantum=125):
 data=unpack_chart(payload);witnesses=[]
 while data:
  need(len(data)>=9 and 0 not in data[:9],'packed rep');words=[bin(x)[3:]for x in data[:9]];n=sum(map(len,words));start=9+2*n;end=start+n*(n+1)//2;need(end<=len(data),'packed rep');entries=[(i,j,quantum*value)for i in range(n)for j in range(i+1)if(value:=data[start+i*(i+1)//2+j])]
  witnesses.append((words[0],words[1:],list(data[9:9+n]),[quantum*x for x in data[9+n:start]],entries));data=data[end:]
 return witnesses
def adjacent_floor(*,bridge=False):
 L=6
 def source(L):
  edges=[(0,1,0),(1,2,0)]
  for ray,anchor in enumerate((0,2,0,0,1,1,2,2)):
   tag=0 if ray<2 else anchor+1
   for node in range(3+L*ray,3+L*(ray+1)):edges.append((anchor,node,tag));anchor=node
  return marked_gram(3+8*L,edges)
 def sg(x):return(x>0)-(x<0)
 def out(x,b):return sg(x+2*b-1)
 @lru_cache(None)
 def bounds(p):
  a,b=-1,1
  for x in p[::-1]:a,b=out(a,int(x)),out(b,int(x))
  return a,b
 @lru_cache(None)
 def cbit(x,y,b):return int(x+out(y,b)>0),int(y+out(x,b)>0)
 def mbit(b,c,d):return b*int((c==2)+(d==2)>(c==0)+(d==0))
 def masks(p):w=''.join(x.ljust(7,'.')for x in p);return int(w.replace('.','0'),2),~int(w.replace('.','1'),2)
 def literal(core,p):
  pins=list(map(int,core));n=len(pins);limits=list(map(bounds,p))
  for side,(a,b,*rest)in enumerate(zip(*limits)):
   l=[a];r=[b]
   for u,v in zip(pins[:-1],pins[:0:-1]):l.append(out(l[-1],u));r.append(out(r[-1],v))
   e=[cbit(u,v,pin)for u,v,pin in zip(l,reversed(r),pins)]
   if not side:need(all(x[1]and y[0]for x,y in zip(e,e[1:])),'positive a')
   d=[c+mbit(pin,c,sum(cbit(u,v,pin)))for pin,c,u,v in zip(pins,map(sum,e),rest[::2],rest[1::2])]
   for j,(u,v)in enumerate(zip(d,d[1:])):
    if n>3 and 0<j<n-2:need(u+v==5,'run gain')
    elif side:need(u+v<=4,'nonnegativ')
   if side and n==3:need(9-d[0]-2*d[1]-d[2]>=1,'center saving')
  return prod(b-a+1 for a,b in limits)
 if bridge=='matching':
  rows=[tuple(v.split())for v in('00 . 00 0','1 00 00 0','00 . 01 00','1 00 01 00','00 . 00 100','00 . 100 00')];seen=[];mass=0;old=[]
  for row in rows:
   words=('00','1','1','00')+tuple('' if x=='.' else x for x in row);need(all(any(not(x.startswith(y)or y.startswith(x))for x,y in zip(words,w))for w in seen),'disjoint matching cylinders');seen.append(words);a,b,c,d=words[4:];old.append(('11110',('00','','1','0',a,b,'','',c,d,'','')))
   for u,x,v,y,l,r,a,b in zip(*map(bounds,words)):A=cbit(out(u,1),x,1);B=cbit(out(v,1),y,1);C=cbit(u,out(x,1),1);D=cbit(v,out(y,1),1);need(A==(1,1)and B==(1,0)and C==(0,1)and D==(1,1)and mbit(1,2,1)==1 and mbit(1,1,sum(cbit(l,r,1)))==0 and mbit(1,2,sum(cbit(a,b,1)))==0,'matching bridge')
   edges=[(0,1,0),(0,2,1)];n=3
   for word,anchor,tag in zip(words,(1,0,2,0,1,1,2,2),(0,0,1,1,2,2,3,3)):
    for _ in word:edges.append((anchor,n,tag));anchor=n;n+=1
   signs=[2*int(b)-1 for b in '111'+''.join(words)];K,det=inverse(marked_gram(n,edges));mass+=lower_motif(K,det,signs,[7000]*n)
  def images(c,p):
   for j,f,h in product((0,1),repeat=3):
    a=tuple((i^(f if i<2 else h))^(2*j)for i in range(4))
    for d in product((0,1),repeat=4):yield c[0]+''.join(c[1+i]for i in a),tuple(p[i]for i in a)+tuple(p[4+2*i+(x^v)]for i,x in zip(a,d)for v in(0,1))
  seen={}
  for c,p in old:
   for d,r in images(c,p):seen.setdefault(d,set()).add(masks(r))
  raw=inflate(b85decode('c-mc1%L>CV3`4e{7ax7wZ={q_(*8vM|63+IV}}*$Sc)G~F2Vx@Xut)!4v+&l%#q5K5|c1jmA;I9qwcB+!3oAcD3o!!rH%#P9xuk4zzdI-iZ0?9t~F4t!0Do_u>ReA6KADP+R}R#6(`cZdq$S(sD|hPV~wp<XIU!)ReDo-(~2{HejW)OvfoI1^dK!D6l7a|`X;Ru^kY=%5#6p-Wgia?46y'));gain=0
  for k in range(0,len(raw),13):
   c,*p=[bin(x)[3:]for x in raw[k:k+13]];need(len(c)==5 and len(p)==12 and max(map(len,p))<=7,'matching s');count=0
   for d,r in images(c,p):
    x,y=masks(r);a=seen.setdefault(d,set())
    if all(x&v or y&u for u,v in a):a.add((x,y));count+=1
   root,*pins=map(int,c);tr=[range(a,b+1)for a,b in map(bounds,p)];w=2
   for v in product(*tr[:4]):
    x=[out(a,b)for a,b in zip(v,pins)];e=cbit(*x[:2],root)+cbit(*x[2:],root);h,l=sum(e[:2]),sum(e[2:]);need(mbit(root,h,l),'matching p');z=2-h-l
    for i in range(4):
     if not e[i]:continue
     b=pins[i];d=sum(cbit(out(x[i^1],root),v[i],b));a,f=(x.stop-1 for x in tr[4+2*i:6+2*i]);z+=int((h if i<2 else l)+1+d+mbit(b,d,sum(cbit(a,f,b)))<=4)
    w=min(w,z)
   need(w>=1,'matching g');edges=[(0,i+1,i//2)for i in range(4)];n=5
   for i,s in enumerate(p):
    a,tag=(i+1,i//2)if i<4 else((i-4)//2+1,2+(i-4)//2)
    for _ in s:edges.append((a,n,tag));a=n;n+=1
   K,det=inverse(marked_gram(n,edges));gain+=w*count*lower_motif(K,det,[2*int(x)-1 for x in c+''.join(p)],[7000]*n)
  return F(8*mass+gain,2*S)
 if bridge:
  rows="""1011 1 00 0 00 . . . 11 . 00
1101 00 1 . 00 . 11 . . 0 00
1111 00 00 . . 0 00 11 . 00 .
1111 00 00 00 . 11 . 0 00 . .
0111 11 00 . . 0 00 11 . 00 .
1110 00 11 00 . 11 . 0 00 . .
10101 1 1 00 0 . . 11 . . . 0 00
11101 00 1 . . 00 0 11 . . . 00 0
10111 1 00 0 00 . . 11 . 00 0 . .
01101 11 1 . . 0 00 11 . . . 0 00
10110 1 11 0 00 . . 11 . 0 00 . .
110101 00 1 00 . 11 . . . 11 . . . 0 00
101011 1 00 0 00 . . 11 . . . 11 . 00 .
111011 00 00 . . 00 0 11 . . . 11 . 00 .
110111 00 00 00 . 11 . . . 11 . 00 0 . .
011011 11 00 . . 0 00 11 . . . 11 . 00 .
110110 00 11 00 . 11 . . . 11 . 0 00 . ."""
  seen=[];mass=0
  for line in rows.splitlines():
   core,*rays=line.split();rays=['' if w=='.' else w for w in rays];k=len(core);need(len(rays)==2+2*k,'run ray co')
   for old_core,old_rays in seen:need(core!=old_core or any(not(x.startswith(y)or y.startswith(x))for x,y in zip(rays,old_rays)),'disjoint same-core runs')
   seen.append((core,rays));literal(core,rays);edges=[(i,i+1,0)for i in range(k-1)];parents=[0,k-1]+[j for j in range(k)for _ in range(2)]
   for i,(anchor,word)in enumerate(zip(parents,rays)):
    tag=0 if i<2 else anchor+1
    for _ in word:edges.append((anchor,k,tag));anchor=k;k+=1
   signs=[2*int(b)-1 for b in core+''.join(rays)];K,det=inverse(marked_gram(k,edges));mass+=lower_motif(K,det,signs,[7000]*k)
  return F(mass,S)
 def coords(core,p):return list(range(3))+[3+i*L+j for i,w in enumerate(p)for j in range(len(w))],[2*int(b)-1 for b in core+''.join(p)]
 def lower_shift(sign,mat,shift,T,K,det,jensen):
  n=len(K);B,ell,D,jacobian,gram,linear,scale=tilted_products(K,sign,shift,mat,T,not jensen);tr=F(sum(row[i]for i,row in enumerate(gram)),scale);q=F(sum(map(sum,gram)),scale);lin=F(sum(linear),2*scale);p0,p1=PI;ml=sqrtf(2/p1)[0];mh=sqrtf(2/p0)[1];E=F(n,2)-tr/2+min((tr-q)/p0,(tr-q)/p1)+min(-lin*ml,-lin*mh)-D/2
  if jensen:lower=exp_interval(E)[0]
  else:var,third=centered_moments(B,ell);lower=two_node_lower(E,var,third)
  return jacobian*lower/(2**n*sqrtf(det)[1])
 w=unpack_adjacent(';1wwbt6cyGflY9qok~<kThWBsq9||~I-QepDA&OvhK$vt;T|GKwOV-}8wX7pxgM$6ya`JBhs4)|le>FmBMwC4SxHBeyyKH&?&<mi?seR%O9@+?s<`PUquHh(oGRu3Y`abg&HDWpik0P;5&?PJ&DB{$)f$Y8gk`#4ccgt6aIx?rh!OYPXTSrL<cGuO$F1Z7TT{-OAA5QRq8oeCqmk*jq(<U2D6_3@IF9nb4rm<U32;RR!Z!_j(3sp>7=kOBD!_jtWi*E*l5g`fbgALEiThpOTz4O;MQ3V#`psrhn(%zR#t4Y2yBb#Usn5HoHcV&Yo-_U&17Mk1KEwckR`ttRG86V0Q=zJWAYhe*^gA2U(MQbYK)sY5B7)vN_=}Ol%YNDFAr%O>{}k6p=O3QN&S{n&1{)($Ny03`fT5N&Up=yVhvwM+(GwK$EnpepJw9MqBJ(M?jeq=TmYNGl9@#dq*ys7)3#oWpGo)bQm8gieGI&WEFn=>gptG0Z!=uPUX#&~`$5sixnIOvuCIq-WlsPc8j#18FDjyB1fmX<9pGyE$od12nh(`)J(}xavt|(rPA}WLxDmkq!#M$h}xcb#~T=Wjf(zfIo9#`ZsrKcE_F<p`B_n@!xlxgbGlS*M&cP$$_)$PI#PZz#kf%#rL%dg2-oq7Hv-O#1;j?T=+4-Y7Fm_s_3UM%d(@cFq-by}PBNC~|8&qmgf&u=)t?`pSL`OdX=gFLf>1mP%+?)hW!MRpJ-!g>zY%r>C{&?WOv<*Q;vP^9^=c31WcUp{v2^b5Iu?V=YOwp;TR74@hdu;GqIG?sQWwO{~2`xOm%n_rZ8NZ7Z%6VDmCHYR_ij@1>?PKG#GMly=Tsdi5|F03Lqr=WAiHJ#DDKf{cOX87*Q6ybn#<l*|!WY7Mo&g#^FB*%&uO_aQKZ#fW%wV`Ia0Sa4O8#s>mUX<M?Ab=$4a9<Hc4SR|^_~MVr$=<Vfh(5ghB;V8rn@nbpms~EL3q5$Mw<TB8wOG4j9b={yx#Er&a%s~suS2^-b`}WOwsN%Itr|Th`iu7~56v38hDO6+>F*p{N$`H>>LWpQ^|P}>BaQ2_?-i%ydN^IfZwlwvy>-vJ)G3LPyFK_)@IXIGX*?H1L>*~b3p4G~1Zy9BvKzCYgBe54Ht6G0Lsz{fcMIBEZ#b1W7+2U^<&WKOz8f!m`{Sp*ZKwm)_$0GS$HEZMkEO(HqmD<ueu_TJJ=wnmC_uP#>Mr{>z=Y87jejn$$wlCrmaDq*+r3_R4vbcUH?CUYS|vmqs)+Zfi15>?3&YA8hp-unt|)tZKPnC`BH)v!{bVUngr2t)d405((d&YS6^C*_;dTXwBDMa+3Hx(^W|q5e0@nE<EC#}n1e>#XE`AjghU}jGlY7@IHrp}<gZ21Dm~t4-|GoP;EoB`qc%A>N_pr~lergw|e_)p&va>*OMH#?nd)kb79<!ZVR2T7<|6oQq6d%Jll&B}dOb$LyBK>8ACetAo`r=zEE#f_7i^O?Wk~cj}mZuZsMj_K-7lp$bT7pdF>7Lt?p=t3TGmgsO^EF|PePFbQ8_2DPzk(IZr*u=C)J+9}(vkE#8aK9uF|VZuY4@SBRdI0q>+Ys1TcHx`7>h5?);}3tUnARj?+lb7znJ0;c!><c-FOahLP5lifcQATltS9762WDTaTlS(REY!ta6<```|=hYxxiC^4p-+T<cbdMHI%&#N})|yC%o=m?MvP1%t3Yak@RWmZ}-{tDg)fL7U(@-5Otg<s!l$&5vzo%tcN0u0*1xd(sSA5K=L*w+*M_p^}$e8T{OfgK0%4D@&J_$%75EAFQ~i;v3X1(a~iGjK;V0@VBsI?He=xPD?<=`th?Zq&y^gSs5;(*(!tOWDY597lYhHO7YzmY1N1<jXRPptlM^FNuw5hN;HR)O!)B^?yug-^fC+L-Xzk%d)E?VoGPY>GkmU!seOGgl=u7v{jNk{^;D=fvmIly3#R`%}3~$WV)SB*5{F}u<JI*n9qY9fLL&4Ea^CxbB#g=eLVeR2_HWH5x6A|WL-eJYkD!vxF1YXT#COD)9Lg$x3%%4YHuogGf6OxwX<EFMjJFZCUvY7Rw2ihfgm{hkwg`1c%x>o*Mp#l`Rc0yt(VZS@vdJ2aBeqO$K;>ra0hK0$DTmLsYf?SdO4aT^O6Y+o3UcfGYimNR%RPq1',250)
 raw=inflate(b85decode('c-m!CNpj^d2o(a2fb_dcyS_$_lKY>fA9kGT{4Bfy1aI;dVPV2oi<pnz5@nrR4hxZxN|{s>TlYNLW>Lv#ltx2y60ftfZRRYJv*hBbY8!nrnP3SvFm|^hK1W~JUDdV-%ETvbwx!)Er#Wn&yN>x<o_WDM<E9iMltocTnPUs#2s3|G1G%}jLwH4;O6w?7m1kJLhMUezX>{|=CxHLr15wT+%GP-SX~WSVh*C`4u8U|hRynibDikQ|o4;QIoOnP1SW0buOf_E~dZGRij9h~#`t#9IOg&c+p0?W9iTj2{R77n3JUm+qT0|*>6ozUUedFl0-=t`G=Y6g)?^EPKBbCd82J*uCFty4upz)SD5i%g3&wQUHTp2O14PZpGq*kG!LXgaJ+}dP2x~PrvE#?aM!@Xac=?PMhohzP`dFu<1!$7giKsUSy14-A0BLEIn-$VfZV`1XEYB+H$PQc!6VPgd`8OTULg*>U$dsUq9m@grl?k@%l4E)abiG06bxTFYQQeA#60wknR+imZ=@sQ$NNPkLn+4ylK^#8x@7TPR?UgjY&U=|Hxu^c(EF<;(Rp}w(=E07uzWFR^15B{x<*6VH|&uEyu-UYnwAb20|jrq5Qr4cUy0gkx#e-m09tp'))
 extra=0
 while raw:core,*prefixes=[bin(mask)[3:]for mask in raw[:9]];n=len(core)+sum(map(len,prefixes));need(len(core)==3 and len(prefixes)==8 and len(raw)>=9+n,'repair row');w.append((core,prefixes,list(raw[9:9+n]),[0]*n,[(j,j,5000)for j in range(n)]));raw=raw[9+n:];extra+=1
 raw=inflate(b85decode('c-l=;L2lbH5ajGG!v<tb$ze{pG`{u{SiTh~&_6h@=qGwKkYj%#1IaxF@}Tq+ou!nt5^ODJXJ=;wU8%ML6w3*KSZN!(1x$cVOA2W~ZN^qpT&WsMvue#0YFbsr#4LL&vUR9l5GmEnR1!IMT*;JxlPk}#XgMd!TZZ~LZ8Ww_kHk>>rh}sTwD3SATW`_D!5vcB1ru^QcF)|^+-gGKWyNHpskBbkCQGrHZ%!sF!MYzB`?98JH?=h`a?iAp#PniK+Daeqxz?mi;kJtCQruv9EtbWWBCZ??r2bl<$M@~VslL7CeCy-UQ>=&=i7Cnwhk^)T1cXspk%TaX7-K-c@3t7=7i%3mH+<ZFM!djha$IBRD89%4I33|{=uh86MIEU%ez2EG8MiU&$i|&NF<iD7Au-g4Y5K)~Vwk3Xe&i?MO1rS%cMQAx_nl){cE;w;?oWfraJ>)s#1y9;!li#&!Q-AzTM>SNVW<yg^ZYXNdOOcg=hr{;^Vi=mPtT78f1KZlzs}$O0!^|mi2'))
 choices=raw[432:702];modes=raw[702:]
 for i in range(0,432,9):c,*p=[bin(x)[3:]for x in raw[i:i+9]];signs=c+''.join(p);n=len(signs);order=sorted(range(n),key=signs.__getitem__);w.append((c,p,order,[0]*n,[(j,j,5000)for j in range(n)]))
 need(extra==45 and len(w)==135,'witness co');need(len(choices)==2*len(w)and len(modes)==(len(w)+3)//4,'selection');seen={};mult=[]
 for i,(c,p,*_)in enumerate(w):
  bits=int.from_bytes(choices[2*i:2*i+2],'little');mult.append(bits.bit_count())
  for j,(d,q)in enumerate(((c,p),(c[::-1],p[1::-1]+p[6:8]+p[4:6]+p[2:4]))):
   for f,g,h in product((0,1),repeat=3):
    if not bits>>(8*j+4*f+2*g+h)&1:continue
    v=q[:2]+[q[2+f],q[3-f],q[4+g],q[5-g],q[6+h],q[7-h]];x,y=masks(v);local=seen.setdefault(d,[]);need(all(x&b or y&a for a,b in local),'disjointne');local.append((x,y))
 C=source(L);N=[0,0];s=[0,0]
 for i,(core,p,perm,b,entries)in enumerate(w):
  part=int(i>=24);need(len(core)==3 and len(p)==8 and all(set(x)<=set('01')and len(x)<=L for x in[core]+p),'prefix sha');cnt=literal(core,p)
  if not mult[i]:continue
  N[part]+=mult[i]*cnt;ii,ss=coords(core,p);n=len(ii);need(sorted(perm)==list(range(n)),'permutatio')
  ii=[ii[j]for j in perm];sp=[ss[j]for j in perm];cp=[[C[x][y]for y in ii]for x in ii];m=[[0]*n for _ in range(n)]
  for a,k,v in entries:need(0<=k<=a<n and type(v)is int and v>0 and m[a][k]==0,'sparse ent');m[a][k]=v
  from math import pi,sqrt;K,det=inverse(cp);P=[[float(v)*sp[j]*sp[k]for k,v in enumerate(row)]for j,row in enumerate(K)];alpha=sqrt(2/pi);scale=1-alpha*alpha;L1=[[v/10000 for v in row]for row in m];b1=[v/10000 for v in b];mean=[v+alpha*sum(row)for v,row in zip(b1,L1)]
  g=[sum(v*u for v,u in zip(row,mean))+sp[j]*float(T*sum(K[j]))for j,row in enumerate(P)];PL=[[sum(a*b for a,b in zip(row,col))for row in P]for col in zip(*L1)];active=[tuple(k for k in range(j+1)if i>=42 or m[j][k])for j in range(n)];mode=(modes[i//4]>>(2*(i%4)))&3
  for _ in range((8,16,32,64)[mode]):
   for j,row in enumerate(P):
    diag=row[j]
    for k in active[j]:
     v=L1[j][k];column=PL[k];t=alpha*g[j]+scale*column[j]
     if k==j:z=t-diag*v;u=2/(sqrt(z*z+4*diag)+z)
     else:u=max(0,v-t/diag)
     L1[j][k]=u;delta=u-v
     if delta:
      for l,entry in enumerate(row):change=delta*entry;g[l]+=alpha*change;column[l]+=change
    u=max(0,b1[j]-g[j]/diag)
    if u!=b1[j]:
     delta=u-b1[j]
     for l,entry in enumerate(row):g[l]+=delta*entry
     b1[j]=u
  m=[[round(10000*v)for v in row]for row in L1];b=[round(10000*v)for v in b1];v=lower_shift(sp,m,b,T,K,det,mode<2);s[part]+=mult[i]*(v.numerator*10**35//v.denominator)
 return(*map(lambda v:F(v,10**35),s),*N)

def _semantic_verify():
 from functools import cache
 from struct import iter_unpack,unpack_from
 D=10**10;SL=1<<42;QL=1<<62;RL=160000;ONE=D*RL;RESERVE=100
 WEIGHTS={0:725055507,1:374221846,2:725615262,4:1820958294,6:-321016890,8:2974427,9:149452097,20:2655119614,21:290226664,22:-1700667768,24:47230642,36:1920810702,38:-396720009,40:19747498,51:-492368333,53:-544204513,66:26968729,67:-72823796,69:256604399,70:-464235167,72:-843506272,73:537140508,75:-36536930,76:-619495312,80:16774332}
 def ln_q(x,y):
  a,b=x-y,x+y;aa,bb=a*a,b*b;l=QL*a//b;h=-(-QL*a//b);lo=hi=0
  for j in range(1,24,2):lo+=2*l//j;hi-=(-2*h)//j;l=l*aa//bb;h=-(-h*aa//bb)
  return lo,hi-(-2*h*bb//(25*(bb-aa)))
 L2,U2=ln_q(2,1);PREFIX=[ln_q(i,128)[0]for i in range(128,256)]
 @cache
 def loglo(x):
  need(0<x<=SL,"log range");n=x.bit_length()-1;a=x<<7;j=a>>n;b=j<<n;p,q=a-b,a+b;r=(QL*p)//q;y=(r*p*p)//(q*q);l=PREFIX[j-128]+2*(r+y//3+(y*p*p)//(5*q*q));return(n-42)*QL+l*QL//U2
 @cache
 def entropy(x):
  def f(t):
   if not t:return 0
   y=1<<(t.bit_length()-1);_l,h=ln_q(t,y);return t*((42+1-t.bit_length())*QL+(-h*QL)//L2)
  return f(x)+f(SL-x)
 @cache
 def support(x):return loglo(SL-x),loglo(x)
 def configurations():
  for b in range(3):
   for j in range(3-b):
    for out in range(8):
     for t in range(3 if b==2 else 1):
      for flags in product((0,1),repeat=b):
       for sign in range(2 if out else 1):
        tags=range(3)if b==1 and j==1 else range(1+(t if b==2 else b))
        for tag in tags:
         yield b,j,out,t,tag,flags,sign
         if b==2 and out==0 and t<2 and flags[1]:
          yield b,j,out,t,tag+3,flags,sign
          if not t and flags[0]:yield b,j,out,t,6,flags,sign
 def row(cf,W):
  b,j,out,t,tag,flags,sign=cf;o=out if out<4 else 3 if out==7 else 2;kind=0 if not b else 1+j if b==1 else 3;horizon=out-2 if out in(4,5,6)else int(out==2);depth=min(horizon,3);hin=min(3,horizon+1)if kind==2 else 0;idx=16*kind-13;odx=16*o-13;cu=W[idx+6]if b else D;cv=cu if b==2 else D;cz=D-(W[odx+6]if o else 0);tagged=tag%3 if b==2 else int(tag==1);tr=b==2 and out==0;marked=not b and o==3;ranks=tagged*(W[idx+5]if b else 0)-(W[odx+5]if j==2 and o else 0)
  rhs=W[0]*j+RESERVE+ranks+W[66]*(t-int(marked))
  if b:rhs+=b*W[idx]
  if o:rhs-=W[odx]
  if hin>1:rhs+=W[51+2*(hin-2)]
  if depth>1:rhs-=W[51+2*(depth-2)]
  if tr:rhs+=2*W[68]+t*W[75]+tagged*W[78]+sum(flags[:tagged])*W[79]+(tag//3)*W[80]
  if out==7:
   rhs-=W[68]+(W[75]if not b else 0)
   if j==2:rhs-=W[78]+sign*W[79]
   if kind==2 and tag==1 and flags[0]and sign:rhs-=W[80]
  base=cz+(cu+cv if not j else cu if j==1 else 0)-rhs;clips=[0,0,0]
  for i in range(b):
   clips[i]=-W[idx+1]-(W[67]if i<t else 0)
   if tr:clips[i]-=W[69]+(W[76]if i<t else 0)
   if kind==2 and tag:clips[i]-=W[72]
   if hin>1:clips[i]-=W[52+2*(hin-2)]
  if o:clips[2]=W[odx+1]+(W[67]if marked else 0)
  if out==7:clips[2]+=W[69]+(W[76]if marked else 0)
  if not b and o==2:clips[2]+=W[72]
  if depth>1:clips[2]+=W[52+2*(depth-2)]
  def affine(i):
   if not j:u,v,z=RL*(i&1),RL*(i>>1),RL*(i==3)
   else:u=RL*i if j==1 else RL//2;v,z=RL//2,u//2
   q=RL-z if sign else z;lin=base*RL
   for m,e in enumerate(flags):p=(u,v)[m];lin-=W[idx+2]*RL*e+W[idx+3]*p+W[idx+4]*(RL-p if e else p)
   if o:lin+=W[odx+2]*RL*sign+W[odx+3]*q+W[odx+4]*z
   if tr:lin-=W[70]*(u+v)+W[77]*sum((u,v)[:t])
   if out==7:lin+=W[70]*q+(W[77]*q if not b else 0)
   if not b and o==2:lin+=W[71]*RL+W[73]*q+W[74]*sign*RL
   if kind==2 and tag:lin-=W[71]*RL+W[73]*u+W[74]*flags[0]*RL
   L=RL+(z if o else 0)if not b else(u if o else u-z)if b==1 else 0;G,K=0,RL+z
   if kind==1:G=RL-v if flags[0]else 2*(u-z);K=RL+z+(v-z if flags[0]else z)
   elif kind==2:G=(u-RL)//2;K=(RL+u)//2
   elif kind==3:e,f=flags;G=RL*(1+max(e,f),2-e,2-f,0)[i];K=RL*(1+min(e,f),1+f,1+e,4-e-f)[i]
   C=L-j*RL-G-K+(K>>depth)
   if not b:J=(RL if j==2 else 0)if not o else RL+(z*317//400 if out==2 else z)
   elif b==1:
    J=u if o else 0
    if kind==2 and o in(1,3)and tag:
     J+=(RL-u if flags[0]else u)*83//400
     if flags[0]:J-=u//2
    if kind==2 and o==2:J=RL
   else:J=sum((v,u)[:t])//2 if tr else 0
   if out==7:J//=2
   if horizon>=2:J>>=horizon-1
   return lin-W[1]*C-W[2]*J
  return tuple(affine(i)for i in range((4,2,1)[j])),tuple(x*RL for x in clips),cu*RL,cv*RL,cz*RL
 def fixed_margins(cf):
  b,j,o,t,f,s,os=cf;u=v=None
  if f%3>=1 and not(b==1 and j==1 and f==2):u=SL//4*(1+2*s[0])
  if f%3==2 and b==2:v=SL//4*(1+2*s[1])
  if f>=3:v=5*SL//8
  if f==6:u=5*SL//8
  return u,v
 def psi(x):return x if x<=SL-x else SL-x
 def rank_positive(cf,data,W):
  A,(a,_,c),cu,cv,cz=data;b,j,o,*_=cf;u,_=fixed_margins(cf)
  if j==2:return int((A[0]*SL+c*psi(SL//4))*QL+cz*sum(x*y for x,y in zip(support(SL//4),(3*SL//4,SL//4)))>0)
  if not b and not o:cu+=RL*W[2]
  todo=[(0,SL//2),(SL//2,SL)]if u is None else[(u,u)];count=0
  while todo:
   l,r=todo.pop();m=(l+r)//2;p,q=support(m);f,g=support(m//2)
   def bound(x):z=x//2;return(A[0]*(SL-x)+A[1]*x+a*psi(x)+c*z)*QL+cu*(p*(SL-x)+q*x)+cz*(f*(SL-z)+g*z)
   if min(bound(l),bound(r))>0:count+=1
   else:need(r-l>=8,"rank");todo.extend(((l,m),(m,r)))
  return count
 def prepare(cf,data,W):
  A,(a,b,c),cu,cv,cz=data;u,v=fixed_margins(cf);L=[x*QL for x in A]
  if not cf[0]and not cf[2]:
   x,y=19366064*SL//10**8,22630929*SL//10**8;ref=(x,y,y,SL-x-2*y);need(0<min(ref)and max(ref)*2<=SL and sum(ref)==SL,"pair hull")
   for i,p in enumerate(ref):L[i]+=W[2]*RL*loglo(2*p)
  if u is None and v is not None:L[1],L[2]=L[2],L[1];u,v=v,None;a,b=b,a;cu,cv=cv,cu
  return L,(a,b,c),cu,cv,cz,u,v
 def branch_one(cf,data):
  L,(a,b,c),cu,cv,cz,u,v=data;hu,hv=ONE-cu+min(a,0)//2,ONE-cv+min(b,0)//2;need(min(hu,hv)>=0,"coeff");a,b=max(a,0),max(b,0);need(min(a,b,c)>=0,"clip");l,r=0,SL
  if u is not None:r=u
  if v is not None:l,r=max(0,u+v-SL),min(u,v)
  c*=QL;m0,m1,m2,m3=L
  if u is None:
   def endpoint(z):hz,hp=entropy(z),QL*psi(z);f=hu*hz+a*hp;g=hv*hz+b*hp;w=SL-z;return m3*z+c*psi(z)+min(m0*w+f+g,m1*w+g,m2*w+f)
  elif v is None:
   val=hu*entropy(u)+QL*a*psi(u)
   def endpoint(z):y=SL-u+z;return val+(u-z)*m1+z*m3+c*psi(z)+min((SL-u)*m0+hv*entropy(z)+QL*b*psi(z),(SL-u)*m2+hv*entropy(y)+QL*b*psi(y))
  else:
   val=hu*entropy(u)+hv*entropy(v)+QL*(a*psi(u)+b*psi(v))
   def endpoint(z):return val+(SL-u-v+z)*m0+(u-z)*m1+(v-z)*m2+z*m3+c*psi(z)
  todo=[(l,r,endpoint(l),endpoint(r))];count=0
  while todo:
   l,r,fl,fr=todo.pop();m=(l+r)//2;p,q=support(max(1,min(SL-1,m)));p*=ONE+cz;q*=ONE+cz
   if min(fl+p*(SL-l)+q*l,fr+p*(SL-r)+q*r)>0:count+=1
   else:need(r-l>1,"branch1");fm=endpoint(m);todo.extend(((l,m,fl,fm),(m,r,fm,fr)))
  return count
 def check_plane(data,l,r,side,t):
  L,(a,b,c),cu,cv,cz,u,v=data;p0,p1,p2,p3,p4,k=t;h0,h1=support(p0);h2,h3=support(p1);g0,g2=support(p2);g1,g3=support(p3);d,e=support(p4);h=2*ONE-cv;c*=QL;s0=cz*d+(c if side==2 else 0);s1=cz*e+(c if side==1 else 0);k0=b*k*(QL//SL);k1=b*QL-k0;m0=L[0]+h*h0+cv*g0+s0+k0;m1=L[1]+h*h1+cv*g1+s0+k0;m2=L[2]+h*h2+cv*g2+s0+k1;m3=L[3]+h*h3+cv*g3+s1+k1
  if side:c=0
  d=2*ONE-cu-cv
  if v is None:
   m02=min(m0,m2)
   for x in(l,r)if l!=r else(l,):f=psi(x);need((SL-x)*m02+min(x*m1,x*m3+c*f)+d*entropy(x)+a*QL*f>0,"rectangle")
  else:
   w=d*entropy(u)+a*QL*psi(u)
   for z in(max(0,u+v-SL),min(u,v)):need(w+(SL-u-v+z)*m0+(u-z)*m1+(v-z)*m2+z*m3+c*psi(z)>0,"segment")
 def planes(blob):
  raw=unpack_chart(blob);(n,)=unpack_from("<I",raw);off=4+n*8;val=tuple(v for(v,)in iter_unpack("<Q",raw[4:off]));need(all(0<=v<=SL for v in val),"table");m=(len(raw)-off)//20;cols=[unpack_from(f"<{m}H",raw,off+2*m*k)for k in range(10)];i=0
  for r in range(m):i+=cols[0][r];yield i,val[cols[1][r]],val[cols[2][r]],cols[3][r],tuple(val[cols[k][r]]for k in range(4,10))
 def coverage(data,group):
  _L,(_a,b,c),cu,cv,cz,u,_v=data;need(0<=cv<=ONE and 0<=cu<=ONE and cz>=0 and c>=0 and b<=0,"slopes");start,end=(0,SL)if u is None else(u,u);one=two=start;mask=0
  for l,r,side,t in group:
   need(start<=l<=r<=end and side in(0,1,2),"slab");need(data[1][0]>=0 or not l<SL//2<r,"kink")
   if side!=2:need(l==one,"first cover");one=r;mask|=1
   if side!=1:need(l==two,"second cover");two=r;mask|=2
   check_plane(data,l,r,side,t)
  need(mask==3 and one==two==end,"domain");return len(group)
 need(3**2000<2**3170,"pair");W=[WEIGHTS.get(i,0)for i in range(81)];need(min(W[:3])>=0 and RESERVE>0,"multipliers");need(all(0<=W[i]<=D for i in(9,25,41)),"transfer weights");need(RL==160000 and SL==2**42 and QL==2**62,"scale");need(sum(1 for _ in configurations())==562,"cfg count")
 weights=[0]*8
 for mask in range(1,8):
  for x in range(8):weights[x]+=5*(((x^7)&mask).bit_count()%2)
  weights[7]+=1;weights[mask-1]+=1
 need(weights==[21]*7+[7],"incidence");from collections import defaultdict;groups=defaultdict(list)
 for i,l,r,side,t in planes(";YKqrKV<+Kfjk@%dpC+6a@hd^A$Pv?DY1hAMvD=#($ze^c+hD9Kc;S=J_KUQ{5+Nm_$bM_xx>;&@8<|Mc*WcPLOZ*Vk83}QE6zQNKH;rG^%eekgM!1T)`*;7SK$m>z9zC{BK*bj{SMiFja=x!-E9X+_l};na5i$ev8mguOO0GYmLaWaOS+&q{vVFXr9Lc1%?C%#1>3DSmqM$BmNKs@CV@PZxC><xNx}u$%q<X!2oCPgDYz<kS9+ic9|?XFy*zGWxI6F!^E4Z6`dlK5LPgl3&F1{94a=y%-tV#{)I8F&qG9|y>w|kflp|Q?F>_Q`WXyagRjVY(Th;5T$d6>)wH2vg3YYk$-P|br6rUXE3IKf(w0-bYqTc~VO&s#rw6Au|r?>G`7)fk}hq$Ry5}65aM_05~!dQ&E>J2X1jHzBzC~X0rcJ<3qP+wTd$Q{kRaL>5iz4hXU$#H>D5X6CKdRs~Z4qmpzcHlnz$a21pn`46E5b7pQB*K?OT%_OXS2iw+eV0!5<%FCdeH3$O?0qGvKr9Eyu<wI_@z#~^Pvi%uIMBC7ZYr@CI@hGH>i>?pZM)`{-I}pluj|JoZNMn_;8!NoQ$3l-!G#}&Gqcd+tB%xJ75GRv*){{*p_8YSjy&hUExdqLz&r8&Deoq#5ZLwXo?zLBy@nSzJ2vl4pAkwZFJYXOV(9%c=D!I8BVeTNyvU{?nqS52Q`wqf`jE#0RfOn55M)Mh_>vx772z?HWD1*493d>?dEQxr3^MUv_@2`MzTVT{zgzy(e#gy38cr&<O?7#UvL)Gm8$4evhl^ruvi$v#7x-F+{;32qB_Rq^NYD|&6Gd-mAflH{l#cEu;37MR$PpwA%oNZjvQUJh<Fgc&CsJx{lTalwcUlmI9`4Ymd#;d_%MZwRe9eZVF<(@{LmvGfX*KzWm{Vkayahn2+V&u8Hv$^BB1`l|>ek1Sn7&_cMI%I#6Bv51hR!U&yg9tZSFm3lO(R^3KftI?9+j46rB##2pkJx$NohPaINt!Qo+v=iPJe$~P@BiQm$a<KON)qW$@Yw6PU-e|HZ#1Ps|K3zg?4B7x0Yk;EpdUI<=LMRmx{I2%hg9r@EER8afeU-tVMY=F4YndQ;3Dt-S?Q>->-hly^Tq}+uHu2GgfFve}^(*Gv4nqYb&H`WDRsxyuhf8o@6PAAHfBHl5^6K>w0&@uU-|IbO~6|+Av6~7|;kZs%Rgs^5SOBZ!Zn)5rd2x;|0#%?ptslu+6-EZ1rac%F7U#m0~>I_gHB95^qVV2KfGC*UBsn8%1WnFaa7io2K!MUyl~6)e;GeQeK}m7BIf71@;_!9}vqdxxab99u=jR#_*s2?h@tA{W@>vxj*W}?t76-@4Jh70iUEJH9a?0^;Bg}N!Dv#)t~wYWNb(+U&DrQ-TnE<M06M9F0o1=_c@Q~RjwiVbS~7$x2{qB$;^c%wc{F4Ac|O*BQyDoT_T3mZiwtDSdrGhQ5v;Q$j4QlwqQ<Jpwx<B#;%cd;tx|qxi&fbxbHxfhWhP?MI-R8IC!~-gP%BBIU0VTf^WrfWd{1-UGNEQP<xSZ1;>^bdzv+@jRaim7-H5!JcIdUa#-cXzujg}u2aG{g%Yd?_Tz74ZQ*I@k*H_FWGp{)S&C=FxNmQHX`H9M8`H5|yxt{SY3!ufPe|_X&QUmhDc;bYyFKtPN^=2Z80<g{*JkW_hj}JTbmlc8<d!r_0`*(5;WxXTUI_3H<Tyfubt_|8^pS=%TkFkquKK9`ceH^!IPQWSSbrVqRq^(tGAp}P%jZ)<(O;1KC`}&XU|Be*OGI#wiRwmBLU!MQ%d)7wHWSi}!CvBnD^2zarJq)du17T9xCFNo0bruXX|Y7p?U_*Wd!}&ekKPwX=d0hPqD%}Eps}e~<VsR$ame^xmb2blepVv|J1Rloi~_jg|JWhl6)pKVTf^s@jlHLUb+Pt1^r<ivIX4BHuUtQ4z;m+Qkdu>80ucL)b}qYOED53l5bzXC>KL{E4q2xKDX+c3Ity(*3`JG@bhi>(3=D<R1`#1G-IzZSL9`C#8mEt`0}R4R-25Wv!%jD`J<d3aDe{=$UT|MemdWz$VRbS;QkhlZ6@{^ldH%fPVzL@<uf|Y|S2~IgFG@9s9lX^N&5UGtDmf+V;(dp>+M5?R=EB#iQctHDiK{fhN&7@rgrzU^+p0%erv$PHn9@N*)kkMFsam57qfP(LI7}mcAHPF{O8Q)XJ987x^8~NB3(rKfY#n@I*~&m+pfM$XQC>z@lTGCQqllh;rI2&W@Xul3AaW)#J?O}nCa6PN5lT~;{y?`)3&Z^WLujpOz_UX1y|BHw{)t)kskf1s7n2>eV~Iqg)2Y{f0~V7SmA~RSLX80Ap$B@zT>+#3DB!c}^`Ez7zoYRs-ztD{Dr>wjI5wxl`pb(Yt2N}*Mp(c4CkP24hypBufjD1jVx~o^yu+WZCyUh%R_MN9xD$(yt9L@Fb+k$Kr@Zu%9YLX&-vsIk9I}LCh9O2=q&Y;m5W;@z^D9Gu1*2IH9Ht6emG7QD8-7A4L}1z!5|eHk{nYwc*8F+TJF&gUJ=K(5qLx-`34KifA_b;&{+y?rE!heTlczxY_UEAaIL)cU1F@b(is>%fqCjpdw({tGqJ<<T&k-B4#lX`*bQ`m|c$k5X?zH><E-6=pfix6+eYHc(M;IZ#leBUZldb-4m1KIKv2+E&E0iUzx61#ywbBZdIcOZ%iwvjofMx*9aU5jO5gMog&)LtsY3Wj6UdbE9fx2UN0i;H~avaJwH9E*~S}<r9{)%#X@{0fv1JE^~IKW1c8(b|V5euGMftfc&Xo3^PSC?)Z)rQa(&Ad>S-6arJw%t0oW!Bs?9T*V2tWGdJ7_F8EO?NilN?iaj*EwMN)Sq@Gj0?x{0rwgoadQqR*{s<zjPT5t5I1ur0{~JA-=8p?htDdDpM9DsBkE_InjaOqTX_>a#a!cxaJt?eVU7;-9n>ROtkbI1-x_3H3yuBu7CMc(1zV<8cl&3=&x#{l-|M6O<uck9e7;UQVC2P=E7enk$*E$N1tMO;TAF0xUrZ)&y5jc>?<O9fesocCtD~6B39}vTcMqhzlepa*ZYeWA=*hyZ8=P54|C^f1OAE#G-p4F(5jLH6gag3L*YdF*4we$r+5KULxA5MUFU|6TM<~J$U74|PdIXt7y1gK@k%0Ri?qrquS_^lJS`y#PCY_laoPv_LrB&A>Rc1^mY9O4*EZk*VW3WETa!6gd-jc+cup9cH(r?zT*zRIOg<$E5t_N`Qc+CP_0NkYS;j^2yg7^QV`>^uZ#o7Lp?sjXbeIGBKOKltf>l<1}KHl)EKJ~3rb^w83w)P6PuxA8#+cl@exqk0XC{8h}s0KL$t`iz|W<%?P0EZV9M^i-!R-7Tp(c-jW6Y)-HqQ1@MT8jI_D9dm!_*r}$C>||O51-aK$_{nksh)Ta#uTQ4Sx3DTe;Aw7lSIPjp8#eDRlxEJ_RzoFdeBBrUkPA0%Zm*qbDa-{5|Osyk>S;iPp7^F^<qSeV`s<}isktq0J2UwF}#)4M5k-ce^dt0#i^tF9{FyO8iX*#P1DX;n>F)o0$YI)mCMmwLU`Cl=m9er6ODP*ePSiOb{tIn$FV-$oDUikFVBdNs2ZGLhy;(<UvSG+Mrsp6j{-(NyHQR1!2jp$yRLUmv_cQXf-+u@^I52-iHvtT8_AEYM`h2Nef>bd4l4bY88_efz*oF8bv%W*u6@97tn_`(ZNdlOKi&vC`F7phUcW~WjO(eUAc;?MX+P*VQ8Wp7p5RyTsz@QdY&!L?{Smc40-;@^wENm)G~ePB00{Xt>1&tX0TUIn2~P_qfoE<R*;0aJ;&E1%sWs={3m~$@X9RT}*SHm|mGBh3n-!OtUj#Huuq39b5q$Z-MOL0UO;#fGd%y4Mc!gieXR+j#R(&+J<QkaI)?ytWzK-jNaZaMcN%6*l9g_bkVV>O6bj%&C_6h|q6G&`#emw~+1(p?*nf=m-)deoOo)Ebn5`NSrL#+)oc0DMhvleJ8z6Hhnh2y1_Qi5aum!9!>Jc?ZeeZ=#ownt6RwYfV1^*7-REoXW?g67Gex}zK+X@$9tkH1z@OK%e63f*N4uJHBa)M4Wvvmw(|bSGQ4(pv*nh7ML!z^KNkqQ$M~Ttf7>wNn+{_vi+FT0w1P2*)>1CwGD=#b(Mb?@Oum&T3B94m7p69Sm}=C7Kf~2gQJR_OE9ujv~-WKOOEf75IuFpe3bR2;hU79KdyFP2flObf$38hrye&1EEJu%dg1Ht14IyTmK!hMaBRTwXat2LdYhtpK54Z5_@v&;f>hZsov{Y{VX%{@am@+&@Ar*@z8z~Vw1#AwFg?(*b15@%)$6+-Tuslhyy?WZP#;2$Ir1Z>B0@^u=$ioCoCDyuOi|F<7h{zSm!|FRY(l#@6>BERN7U+rYK&T6tP7;Y@ND}))J%}i{CC-ms+Qw&!$3F>dpI$-&*KMjydX;29i=aa8r4)iyp4-M6Yzlidwc8uEa7T?@mR7YJJ44azoFov144EqajEJp5$7?pG->1=J_k^u$e`z_fWu`IGpOE;WFUF7mtGosnd*1HY{*|9i<y%T1OHuXHNDr8nlx8(sB%$6Arz*yvvZQA7xmyHf%u52QSgwf{BmZ2l=@x^8!C-Xvp?7akS!cm=O@|AzxsaYS8v5E7cnJFzOnyHE{)kw;!Oe<AjEVlA0~BKWMY9bb}IiEdXZq6GNBPu2E?L5e{zGeH8uq2X1k+e^|#cWdhk_Gur1^=#T}sR6u?ui*AS|co8Bqgke9^mwm2RtwKEtdljLxp_ft{kExB}2mLR0q06b%W@2>}gd<n}vMY8mS(SEcclBVVdr8yT&!%c2fe&_S0UuFZEqj$^-?#M1E4D?^XVmezfI;x@9)4y8tPl{49KIB8P#$<4-YnrM?0tO$%G&b6H(#r4wNp`=*nD}^5R5_E@?5D_h+^UKH_ooGR8MMmk<9)3Bbt{5a^^f4lHi}@NOL6v+DB9_NztmnQjE?wY**w-=+gKj+G$>>uZ)S;M>vKM5>~lk9nKgX5ztLhj=^5y46-eWyh?O@-+Tg))?rMs`-RbgJEV;V-ZJ*|4yh>`-d7A)@?hFPs|b?dZxrgy%$;qf`7K`8^V$E7RwrB{h^5mcUWE60le5$oa^`&2zZkDlf{wvy(~yw=fvzyo!%?P%tKWFpn}fXU0!&pjokO{)j!@l*lwkDI!1Lf#@g%V~+-;F)9}9(PWk{ZUFR}d8JRIsj-j7|yDZOF#9L29gxLtR}I*jaXnPEOoJmb!N6=w*h<Ub7$2>7;_GmYR_tMA|fNr|1f-}s9=ydPv5jjCJf{j_N8d|uswJlj0Uzv(C1qF6V@$F|dM;Z3Z`JDo<w*0+9>rl4@N@viNx6rHO_9NkUV#51v9uhavPXj{-G<`uaj@qZmNlhZ=s#C`E|$krq6sqEuk@6NPvLN5d8I<ioradYQew-{enT!C4Cl5y`Nb8lts?G%eV2LMvD`s$|0s!^YgkEKy+t*5r88z_9Kjp?vDiwI{%4W)V-x}S0zU<R1oeR8-CetQipVj1x=ex{YiG`;&w|IWIPU*_kzh^`RY0w@yv1HN?w>3p9&KYKVLSlWL^LaH-6e2yq9yeW-MQBckU$r$FCv2ahFBB1>Re&>WaC0LThn2e`7UQ={SvWd7zZy#uL+)UT>AJP9gkOWF>Nr-;1p@y!nF8q4>x%1>(AF1Xa)<_w1Tc15+&j)c21$+C&hk>CGqL0td7B-8y$+%uKgzDN#Y-1xdwUglC(0z{HS&G%?YMC3<l$76kD@GZaNzQ}P1zA%|#3wTvKgNLZC{UN-2^EYS?(U`h2t_~HL2%>;Vq%sP|FFfGC!mRxY5<cu(jq%Ahzeub`a6r$rG<_V_EW-Z4Z-g5{gol4i&|Bf#Z1$S&I~c+(dSE^@9bgt%i>)P*niF&YfJPSQlGj0o&=yXR@Lq~X25hd$l(~Z@)fN0drCi_4F;7f>hl{H)2vnALz0N+rBVF;BdVY+n27<MiuWt-B)LY2e{$q_5Nl~$UTXai>{M4??6*#IDNHah=61c=bgzs)D6EP+{K<&@C|P{qVb}*w>T;*|qN0GaPir72ztD_=y{R6_hg$~+noJw@tARyafnOau32Me*3ST4sPjX6fu`&IKRoH7M@AA8@8yCAl0Nh%^V%hJ*E6(o`LTEh>Bez0|B#`Z=n$qK7P2Jx3CN#}2PsYn1+DzsL>1hAj;EWeO5o)aC4oi<5ftL{T+O3F3J=yy+3kd|(Z^^%{(jaOi_|+E&7(h!y@9w#J&1U{S*YiPybs4&;;If5wI~YQBYM8QIu1TY|XShm=3C%7dx3VPf`b{QnGSDOlW+7}Zb+d#FPtmi}vAylRVd)&heA;vo@VzlCNNlG_#28;epr0_pyE4z=U<LU^17UnqR?rb^s!!Ojf)EI*0u24^c&(M#@)3>C+^Vt?yp0Eh?fotGs-1M!CCTuU5Yv|xShOG0uY8z%*t;r7CLVi!!CT&yvBmLqYO$Z;<-4lU^q2eJiLf#$J)Jr{D*Ti;OK_<X-GS6(MsI3cJySx-8yo<GZR7LirzsIQ$IEq}1aie%?`gaD0NU}MSF3}9XJ|!ybXCKy6!7tv=|B@&R?B)9vT1E0E?v64bFLS(uvKJp`Z^ts(lDsFd`;80ct%~>KBRn)d*BwW_g+8xj#j}`C}r$uMNmlDU+=&Xni&z6v>N)3NtgMBV`p%S+fTn}Z_^xd^~b8;D7=D4JLg*WPgF%HJ=cjBOq3UIWUjjHtC`=&zXdRZ8zXTUAxRkWeXFi@Vv{5}vtAG9h-b#jN}Yq2Gx=9EGbl{UBT)KTH|3BIbiYwX*2{~Yjdlxrcld=3!x&(NSeh%7rf9zz3d00JlQ_8yjU;4=i>*3)PK7=vLqV1P?(qf4YnlN8JdO{t0P0`T0Ko>m^FhhNWn{yNc-@@E!;A!d`3%*RxU4h({jRSBVcQMILObqWjje)tpULt>;oMn?V$gJc?X0!J;(^tsMI?UN#;}4nGzW|%96}lBPX0YjIr<O0Z1Yh%;NXS2zb5;o=~V8T=@=g7Lk+Ku$+hn0U^te;pWQvZ7d5W_tvDi=v{o`v3Ub`7q!rTHZ}}lK2I>ivSc{9vE`rvIesyhhySpK%i5%qQk-FTz80OF27&+}Fa>fy%XNkYAD9{shUStNb0;FHW&WH70!>q9Kbym|5vqc^wQrG{`-+ghZCd6e}9Hen=KAlRnicvaPx{?3~JD`Y@i<sD5(d=imsmo@_z?PR-(}xnk-)4JO7rYx_Nu~&nA;z(Cj4v82Bo><T8Qy7aOD`%Pv>+lSi7OwnmKnnYa_7}PVyK{$aEptad!>0(3T2<VPT5fmadZs%B&E%7u7?OTUVV*}jJE@qx3Gz0QS^ySWKzg?{0tD~V=-5xWF)uY;ra9L#{}5s%70d`Vm>!1Fw>G3cB($&H+o=mEfJ4#hqHwh0tO|=J<4J%Zd9@+;IqxEjP^tme^0dXh{7G_;V^0K8qdJD{>r>sF)3UeR*KN;y<e4Tk9gi-g`XZYO|z$g8YsT_BrGSueQzrZ!prAAR4v1;iqxYTr3t*15MLG_IfmWw)3V%(`w2mk%MdYZ7DMlMmal29L5Y@fiEY)uZ-5!!><5yryS!7HToYM^WOryYVFCyy(F^OSym8MK`|HYAt0d?S$0tHKb7<MCrC%DkWMJHepKOz<s1Abn=5Ms?9=3|btTVYWQ<XGE=VaYnY184%^|A&z@b{?A089KcSPOgAH%MWsW;P4fU~f1GPxyeS4O^qh_f$*nGhh*Ea$$6+rh?|biiCF_lL*`c`yD8)TeD@)5YdQXeSi~>f$&uhPJR_myq@ZO2nK)*<k%nG5cr9QlC1j_OZ!Lj?$NH-sjDQGA|l^<hJE|va-vtFo`)<Ivv+v$!w*}mJronZ5#~i9Qx}j0+Wg8&GC)-n#NQk}n_x^19t7)|_RRdryor$iN&4MRPK($}T0t$Ju@2_X_h8!wXU;@9l4~;ktOhAq#2gRGjfxPA*+6m@yth`Jf9}9aG^PwK<p}zz{XbAbz*8i|nt`u9ruCCaHaV%cp?!+R^6^KhM#+k(bk5PcTg|Be0qqB%AZHPq3c(<a{k7nZPF@~9(EL;8DIXrMlvMy*5igCD5kOOKgG7b+Q$;5$SDJzll-B#+U`WYMul<d8eFJlyB|#vFzzAEdVjcixb3IO8_5p-0xhI-Y#5@$NNP@{e`dFiL4Uu2%O!*LtJ)<#Ht10dOCYxk^^JH12;LI8hlc{eJvfhfY%xBEFk)n1!ykbqgz>NKLBr_jx_d~OknS&4OD_AxSs*wUU5c6B&?0A=RKVnE6!m(^mN`w;7ecsPt@ruKA0nx%pX-x9>`}2*YqN;+cfXE1tN4_9`dRftdbA!p&VN1^~^BM}VTz9!tul45sn;N**b9))|#ogTpR_AV$2#_GC@=HfTa@l{z1>Q9^PMIMNV)O5X3(3PrL_PK#<4{cy&r_ZqMKjN?rsQL?T)W7qgF418iFN!IC&#`n0<$)+juThIib?@{s(IAmC0=t|;!2#e(EzGO99Xec@WBCfEmk=10gr@pV6<;dEcy-cs=1p4NxskFWCa-;j8y{h*#9%ES7&rI)ADQ@R{{LuK$)oX`29?kf!7s`BD7mcnY5SYsyf|`LkyTf!%Y~Min`w>D!L<&=*SoJ(Eb-G!AVbMiNV5l7XNVlVb~>YHT;FYtye)gbOBkFWpyQ_gxg-=g3cb8JJ<0{n*n2*93d0_4u@QvAFYD`SQ+ngsH-PIWDNxiN?&ior0ET=Wh?cPI28=TmNl(k>^8h2|5&|^qc%AU!q}No>_G^s%$y9IgP-@2;-~Je8<GSJkTNG%F-@>)WSQytN9h%9e19f*f@O#XH<y4%+N*7DmQGyxR8o-izwA1cvvt=Cyn91_y{E|@1(mi}Cu(=i6Vso(?c5bKeRZ_Yf&yn=OuH*9%R3;U=CE*>6T85RhjX&;Q7GX1lDROR;&K;U`l8XynE$ny41I`0({zP4PW<PJxk?gh!g3nQqE|>W6#&X>pd4l)_skNUPQ%<TxjhJn7>LY~_u8LRl*@7H2TBWb+ijC#aU_TQ^xjK)=r9dSPJ(ACNcF$CC-=H8{h_~ZF_+x>jOf;V7c)VdV!^YQ)$ppHt-55uXIj(z_kujs0>dqrnY7nS1B6iiv5IG0h<9RXQfqKwrBjm#65&iXWwe73?pJLUt<IvQ`Wf%el@8umk&DZ}y?-h0tvDZsA0lgl<F4>~dhX{^$?Sg&eODS5TU?_s5PO}rh1B&O3ND7_Y79Ivx}q<?dENo_R?$op@7aFh!yfU9N@=RX4sTG|-mgTXC<MmQ7t9G}<ZIRrRm?689pQS2TS5)wEUN94SRs{1ygPI9eX6P8Alk)NVtttmgVDwBSX95xC(o=PYcrkv%wQ;<w{);Sg_T3sEk8q}>kYejCc`uM^+izTl2(qCfm#jIe~x9PyVY#{HVA7_F2+w8xha>CJY%cYJ+|_l%7%z;CPdhwI0Eh=(ZBbNu6NX{g|2~<4ioYxewtV%3@R(7o6KdSh^Nb@j2^neqIFydu0XxPTFkzYFnxiFZna}fVN55bIaxpV@a9W$@vLqp5}WeBbl}T(fG`Jy<ATW?;jLh%d!lhc76o-hFCtT7w7V%;pB*43Q`uTh9I62$;tvK~=%2gN{7jU|={xx$Em?L2m0W6&k265^jjVE-ejNTns1CXYwy58jHhuGV#7v?G!t%tPn51-%cQyM>fUJhlrENV4mImY(_xuvYZ@XhX@*uwr*BC8ct*-qM^RXkE$QnCi%le9f&O?exzjEpucAEHHWP(!~087`45{T6-XE*-9o>%&aNh(s`c*RN*NlBmnYMi|RD2~76zgtC-v1CewlP&Jgs<h^S)QOy9RRwO@t8dYvC`s8P9`u|Tb+H)aZ&WZ83U&vU9`XkED)PTZ9}(ojY8K)0KpKb=+<<wDYnSpzusG#Uw?%aVL#jhMCOrg6bE2*D-Qx9}*5P)^94D&Ww6^~yE!tJUarRDfiDK_fP?;mUF@fJMM;G+v<-kpc_I==3Ro=*Zk5|QPD*9Co6PzFbKZ+(%aa=WI1>B{H1RX(L!kXwVLhrJsDNO6WrHK}&40vKT`A0VmbdlID2tisCTI=P?4EVX0@9KOmUbw;6QW_G{E9dh0lyC@2L(-v8fV^-<gH%>bjlSj>(@N>{w=vaiR`K_8D(SuJWq`@7!ZZMa0<SwsicmI?3W;{s`avCMh2UdsXp#Im;h(dfq)KZwom&+jIl5}qD>mrB!jHMq7c`Z!T!Vv;S2^wQgDwhc_T8<*;7<YhTxafpr7FoIE?AuQP~cMnvfY6l&czkhPFA^WQMxnDHxHd29a-Vv@==D{@OToCI*5i-@K|HP#v-sd%U}P88zDruA?5)TDEHo;uF)QMNm>y1?Ub9)y7aM!aPPO<h;V1@?5G6+?KNTKA;~nQ0aQh%o{?9#XU3F60=)wuao_Xs3P?!}TsXY)!o3Ow$M%JFhreWjwWo|sRO4?heZR35{rSgQ1FyY;&CP3aG>{IgogW7pL=;m4QH@PMmQfuXN0qfg6U1n`OTSUv)?fYmnU310FTpD%6f}?B3m{myAUDD$rGq9SeV@9wvkLxvEsnG71d&w3*y?bNaxtkPpnrYAf9<H6O#KCxt~zIA#mPSUI{+H??$<e7$|~Q9htsp8j59Pg*dnVMZ|Jya52WJg!!gysGTyM&`z`{5WBt6DBB0+Ay-IF-YS+&QRie(`Gwpk-5GTSyF{zxTH*Y)ScZ`kWibw<Ur$brdYAi4)38!{h^mzkAS|1^&d|npKR!bd)I@QO4gF#wq!^U1r48M~?yNO<=zi<KqJe+>0J=G(rIkkXvXenZ@w9^c%SJ*^Wphm1Vja($}<TfKc{Yo|&{utSeu5w~`Mm<(m0<zCK%$+3U8Smy_IW3V$21Yo+grEiQ%|BgK7m-crnihh}N2CRNadx?)ops6X4pm>dmyLiOaHvj=Gf-Mhxg)XsC$Xz32MG+Q8Nm;n2q(Y*A*){?0<6@~PoAiS43A2-C+4iSafU(X8`5)7?fi)--xI|`>xB=+Rgxg$@MjV&8;VM+a;#InT-F~Qo#5*DS|}TDe`Bt0b;s?oiszDQkr}^ZLTX_X4z1^-aI8xl;mB{!$!|z-%r)vRgcZOKXin)amS-t8D91tB5a7>0mn3)nSP)+IqaE)E*(#YFvpGGBUf|8HA{-ibZR1f#M#ct|)_{AABtkh=Z^?M}O)M5}(FR!lauYWzYONOH66JJ{;!eQlhI2UY%8qr-WbtKgXe<$Lc+!7jez#-M_$vi!M_Xy-So-%lWB=rh<ae$=i!leF1#g<^QW*@MKb9cC)U8-Xp_o{!ctBv1G_bsvPPk)4;)GA(uWVS&#vJanrvfW6XmWJxpcL$7ClzW>)N3}HlrF4_7jf*4z2q*2i0uP01hzFh@D%b#nN$M7FLWV4P@D74CjN(g6v!r?0BGn{z9s!N`U?+qI8326IrK{~Zn%3|>B$5XROJWPyhyaeo3<@OsKnp_`D{_~z;IgVhzx`dn>-^pg&rwY>UGn!KbXNob}$Z_#oOYQ-8pY{Z|&7Ny;Y808^d^@n*;#X;hp@#)$f&Nm$i;)ji4BZ?QEOKvaG&72CuV^FxF^(+)z-kNi*a0;KA4<j8&R73EE~0UJy&Q+1)#Uj~{^4oD`EoF-rgA{HeB=o5F=_1*20-?Za(A)u*}>0hAdDV=VZf?c?4pEYpm+_~3JH9d)}o#DUyP_VqdT)ZlufS^ctV-dxDt-p8yK3SQ(!9sC2O?*Ufg-lPbhmyVT~*LWop(cw0!eOmU~oF=az5tKDr_175_&I~3Ksb)9BJj)SrlkrNVA8bEl7QaUujxN>HbmWQF;U$860a5Z<&GvV}9bBM&Jiyy{oV7l;2w7MC@Pj_36B(8w6R*O_IHR!XXO~#cFtStwfV0rv94l85((Jx)vwH*mhzw+c9A_qGOmBjgi@1+^`R)lO!NeTJ>p;rl6zEsO{^-smH6LF)3B8GAZEVsBYI_{pqSzCjjB&hP9461>EYpLl{M#a<NCsWSxLG9gO+BOg0YzpnT`2E`wOSTETg*^>;}%T<T$>Q!t~EF6vpLf}I(3kkr{P)>Tl|KLK=|9A4@Cc`wq4@s*^WlG=Bi13juRkM&+hMc2o@vc)c;b3ep&GwBVUZNp>A>Fwp8}E3um~a{)(uUsXRVuf}+iWma}lluqTVVCf*bkbbnUztz3;Um4S(ewg4L}%zgf~k5{`5Jwihj?yL~wg&HDD)Qfq>Gp;5wD{DNhgw%_!LUdD9_QuPYu*`R5Eb-(VZm-!%H5i&EYVo#XNl|l9m&XDS(^INY5GJod`MFO4C>0!=y(}sgHF|nr`&<R3e{ga5Zv&=GCg{oDE|F=Wa*e&ByvNG!Y-LaqPZlK&d4MODsa<q8^`K#MEId7q|GEJDc!F<H7JON)wTY||b>{~O=_12&y#emhtp`Fc9}U8UiwRFd7K>1cJSn*n`W@&V3ER{I0Jl202~jBa_KF0v1FS1orpCsYzIkipr)xZ(+3)58q1_Vh*`Me7amw&D)wuvnO%WA>bD@tSNc4Y$M0*TI%2?fn-}KmhF<x(ivu&5-y<n1ddiuokrwcwQ)va9s`V6xmtj%C(Nhd1Y=sxlfk9tTF44!0{w{uJ+F(|My5lQO`ZHO*sUX~w6;0$~mi9*UK<7oIpza$_>UO--qorpN=Ll3_~fmMa~_9^7`I(+0vBdDTcAA6@f0>$NC^u>3dO%*rqSrLDg4$tOC)fAP`710f@>1B4pOxE`%jqa;ByT!=La<&o$$v=1#elGEQvb0H4rqs6_U#kW5{cYMoC_U+mwKWsdu*&}rgkAhrw$!ZA8csvsZT!n}p&miYLIYOhC07An`Z1IHLjW=_GZxcx!O=mD6fToRzHB6&DlaTfkv<J;e19uT?CnhB(TCCR<?oo^)0JSBURmd+_kKUbl%Y63yNi>-?I@iRI6)?C3sg}5k=Vj%)7DYOZY;5^pdtnzOp}NhTDzaFyxAyFLk8j@!Xh>gz%_2tB@}ii5wOF|2sU1$oS>-eub)h^i*aC%i-mmS0jBR4Gg}uiDKVp2z%Ye|p!Rt|k&MYF5n`O8u$CR)P&5D12QG<xwb7~7myvy2gGUwD>~!r{u`Lyj8P5YW3<(5NCsV4iy;?{PW1TW8yL(>H+{Fj1WW7>X2}V+6s{GUQf`Utf!^1tZ#&c`bNE<$MYEDL6fbAtWq7+LnRJf5Ar!eUhzRU6rh>{xnxXyTWo8idp8C#O?6IT!#YhzAR%QO&&Do`vXg87p~$VmKNvQ+~bRIUiqdzw*vG69*Wjdsk)nT%IyGO;3xa-$_F<=kUd`K?<ZAVBciLdL?sxwkLxpchE8dD9Fv_~1>^XU{^er6Gb3&b@|v3*P~?P6CG~H*`-`trLgMZ8900r-r2miw8#gR5n&UENYntx|*bL3D+<2eMoF}vgsn$Eqd1GDe)VJ#>GwpDV&m4s^*R48Rvkztgc@>;7VG1bo1aBA*Shb9YKV?BOzoF2<|#sA|)CaU|F-5ZQ<izLcZ*<>!8|iF9x9WjzOF$r8Zk{3BMb<amCR7P+M?uM~onEF0RbEDs759uVRh+kOE3+)H?Zp!YKhtJbvaxK=K3c@V*&9^@Ep2kF*_7tTteo&VLV76~H~+$zINEAMo^;O{*1QLc#d3oZBhMwd(|IMR%7Y8IB=a%D2-zE{Z{7RTB5wou^~mO31E-Q0he|8U9hG0lJSEL-Q7g)X*%(BDMoV=*`F2>4|bnCT=l*Y)Tb$ZuYJ}6-)O`m|jJ7YkdBQp|L==c2`hE8;#DD-+7)4*4xcN+mgTv=2R!_;<8_a;Pc2Q%MJt@!7=brJF@X96+I5vGPq^zA}Qj<^wrtPMI<BOE$WonoxA`Eq{i>A)ok4Lz0Ut=?%OzOAT}x?<VFe~quSVDLj=NetKlbVI;jRMmxE;*COea>eEp7kR8>5}M(&s8{X-ZTCyC)4B=+bGbkJ(zqM+X6O8fx4hyXoQALkX$ww<x8PLcl;J6(KsHlWW8!aw+TWge7b^xJKC-kqX@fOwdy*Z*n1^;OQ1LOw2aX&tou)b#?chSRdTv9iXX{p~aWL+~DY7e=~P$BFcHBu}BKepIE06seOf3I*qJ1<zmeuxVc$21O528ER3YfVv(TcI@WIB5yoP91eYjk9a1zvq{Vq*3-Ao!@YFRG~MEzE1yO_gi5HwhzB_!_GN(+%)v^;Gi{WHUGT=kihQ$WM{LeVZZ82l3UDDYo^d$~AJ4uRCvZ0MiU}g(ErY+9TS#A{2@Z4IEqx-)I)~FOMg!x&ws$UF41~q>8otH^PRmK8iM>e%Ij5;t9S?8nbt-5&CzLq#k16?kn6^mR;9r{yLa}5Q<#LuMF@i_&c8jS++0;J7ygGrc*eR>2NffU~l9z*n*c(JE&kCFPL>`jZS>9?jhpthoEF=H>pnpK((CgaJk|A?Lnp7eQ>4ovNghp%7M$y!@`zMF-mj1WVZ>SJNJvgJPnl%HCSIxWaIv2f9=&QFB{$bXVhX<tlSpP?A@3Gnui$(Z!p-!B^h_tYR1tT|aNkO1W<|5k$a6dfb8AE)N9!GfQuXhAOr>;F;5nZsc1Y9i5k|E~)rZxf&T4_A3ksUHiTsg=1FuG-7aiDwvz!rbx*A6BogcH!JNd*8guDZ65vF5b*fJypv45wq9=YGBj>p2DI!_KazCvKcb0ZRYCku{PkoWTjnjx#}Yv68R=jHAEycvJLZY6cNq*Z890OgAWw|C^h*F&-8}Z(e86Fx_RWZXm&lVO2bO|HWyIoP%@JX_*Roi)1P!RvYB}y=ht1_W-q{Dn=JRj|H~S-dDd3eF`hrFtD*lSY-P)pl;hnF?Zienh-84+s)HL+<h2*<=D>><VNI3iM|ezke}J=>-R{aNE#MgFM}wao)j2gLxh{`*eCP6syftI-U@$$XBbq$aCAdf-z<eYyx(}IFo^4y9z8#<E>UO`Q4~!8*CcWtv5`@qUwZi@I1Eda79+2kg!PV3oOfM$C9vN{=+r@;dX*1!pUn|VOZTmHiJ<%5rt!M7u-RxRax5ayN7W)EfkZa7PNX4oju;<@zxNb;uh=|S$Y6}pc5Nt^<G%K})IWvd7s?)kGReXnh$VT|&{8X?4SAM+KVkNL0Ux49=Oi>6c!mS+MrbC?0K0|X_#Zi!XDx}1@ZVu056G>9N7=WtSK9PgGNyfhnU}_;NIYOZ$Ol?iW_A7Cne!sgKFD<m;?EG{JXx_Or5<H1F*HH|TY`S;o1xmn=BZ)hW^+)5WRJM=Da*r79Nf2tI6ym5rEkT&jRX^`{uEgdyO@q`HhpKYCjg~=wShCj^`A33RURFq$!ht({D2%6ZE5Y|w_54(t#ggZXum&vS{5zc#KQ=4E-QmS0r9{dj5C);FH;0Ty+}MwZ@pJ8{{R3"):groups[i].append((l,r,side,t))
 checks=[[0,0,0],[0,0,0]]
 for i,cf in enumerate(configurations()):
  b,j,out,t,_f,_s,_os=cf;cnt=checks[int(b==0 and out==0)];d=row(cf,W)
  if j:n=rank_positive(cf,d,W);need(n,cf);cnt[2]+=n
  else:p=prepare(cf,d,W);cnt[0]+=coverage(p,groups.pop(i));cnt[1]+=branch_one(cf,p)
 need(not groups,"extra data");need(checks==[[3641,1595,457],[1,1,9]],"cell counts");saving=F(W[0]+W[2],D);need(saving==F(1450670769,D),"saving");return checks,saving,saving+F(RESERVE,D)
_SEM_CACHE=[]
def semantic(part,cap_numerator):
 need(part in(0,1),"entropy ph")
 if not _SEM_CACHE:_SEM_CACHE.append(_semantic_verify())
 checks,saving,s0=_SEM_CACHE[0];cap=F(cap_numerator,10**20);coefficient=1+1/(2*cap)+saving/3
 return{'checks':sum(checks[part]),'local_reserve':str(s0-saving),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
if __name__=='__main__':
 import json
 for part in(0,1):print(part,semantic(part,12227520643535741765))
