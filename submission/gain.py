from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,comb,prod,lcm,factorial,sumprod
from itertools import product
from ast import literal_eval
from bz2 import decompress as unpack
from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
from base64 import b85decode
from zlib import decompress as inflate
def unpack_literal(text):
 return literal_eval(unpack(b85decode(text)).decode("ascii"))
S=2**72
def need(c,m):
 if not c:raise ValueError(m)
def up(p,q):return-((-p)//q)
def iv(x):
 x=F(x);return(x.numerator*S//x.denominator,up(x.numerator*S,x.denominator))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return-x[1],-x[0]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def scalar(x,n):
 return(x[0]*n,x[1]*n)if n>=0 else neg(scalar(x,-n))
def mul(x,y):
 a,b=x;c,d=y
 if a>=0:p,q=(a*c if c>=0 else b*c),(b*d if d>=0 else a*d)
 elif b<=0:p,q=(a*d if d>=0 else b*d),(b*c if c>=0 else a*c)
 elif c>=0:p,q=a*d,b*d
 elif d<=0:p,q=b*c,a*c
 else:p,q=min(a*d,b*c),max(a*c,b*d)
 return p//S,up(q,S)
def plus(xs):
 l=h=0
 for x,y in xs:l+=x;h+=y
 return l,h
def sqrtf(x):
 need(x>0,'sqrt input');p=isqrt(x.numerator*S*S//x.denominator);return F(p,S),F(p+1,S)
def machin():
 def at(x):
  l=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(16));return l,l+x**33/33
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
def precision(coords):
 return inverse([[cov(x,y)for y in coords]for x in coords])
def inverse(C):
 n=len(C)
 if not n:return[],F(1)
 D=lcm(*(f.denominator for row in C for f in row))
 B=[[f.numerator*(D//f.denominator)for f in row]for row in C]
 need(all(B[i][j]==B[j][i]for i in range(n)for j in range(i)),'symmetric covariance')
 J=[[1]]
 det=B[0][0]
 need(det>0,'positive covariance pivot')
 for k in range(1,n):
  row=B[k][:k]
  v=[sumprod(r,row)for r in J]
  nxt=B[k][k]*det-sumprod(row,v)
  need(nxt>0,'positive covariance pivot')
  for i in range(k):
   for j in range(i,k):
    J[i][j]=J[j][i]=(nxt*J[i][j]+v[i]*v[j])//det
  for r,b in zip(J,v):r.append(-b)
  J.append([-b for b in v]+[det])
  det=nxt
 need(all(sumprod(B[i],col)==det*(i==j)for j,col in enumerate(zip(*J))for i in range(n)),'adjugate identity')
 return[[F(D*b,det)for b in rr]for rr in J],F(det,D**n)
def coords(pat):
 return((0,0),)+tuple((i//2,(j+1)*(-1)**(i%2))for i,ss in enumerate(pat)for j in range(len(ss)))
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
  need(all(sum(w.startswith(x)for x in st)==int(f(msg(w)))for w in words),'ray cylinder partition')
  return sorted(st)
 m,h,z=[prefix(f)for f in(lambda x:x==-1,lambda x:x<=0,lambda x:x==0)]
 su={}
 for p,q in list(product(m,h))+list(product(z,m)):
  for c in m:
   k=(*sorted((p,q)),c);su[k]=su.get(k,0)+1
 need(all((msg(w)!=-1 or(w[0]=='0' and('0' in w[1:3])))and(msg(w)>0 or '0' in w[:2])for w in words),'overlap cover')
 return su
def lower(pattern,sc,z,root_sign=1):
 coord=coords(pattern);K,det=precision(coord);sign=[root_sign]+[int(b)*2-1 for w in pattern for b in w]
 return lower_signed(K,det,sign,sc,z)
def propose_triangle(K,sign,scales):
 from math import sqrt
 n=len(scales)
 mean=sqrt(2/float(sum(PI)/2))
 variance=1-mean*mean
 precision=[[float(K[i][j])*sign[i]*sign[j]for j in range(n)]for i in range(n)]
 baseline=[scales[i]/10000 for i in range(n)]
 transform=[[baseline[i]if i==j else 0.0 for j in range(n)]for i in range(n)]
 product=[[precision[i][j]*baseline[j]for j in range(n)]for i in range(n)]
 sums=[sum(row)for row in product]
 offset=[0.0]*n
 offset_trace=[float(T)*sum(a*b for a,b in zip(row,sign))for row in precision]
 for _ in range(32):
  for i,row in enumerate(transform):
   d=precision[i][i]
   for j in range(i+1):
    old=row[j]
    bias=variance*product[i][j]+mean*mean*sums[i]+mean*offset_trace[i]-d*old
    new=2/(sqrt(bias*bias+4*d)+bias)if i==j else max(0,-bias/d)
    change=new-old
    row[j]=new
    for k in range(n):
     delta=precision[k][i]*change
     product[k][j]+=delta
     sums[k]+=delta
   old=offset[i]
   bias=offset_trace[i]+mean*sums[i]-d*old
   offset[i]=max(0,-bias/d)
   for k in range(n):
    offset_trace[k]+=precision[k][i]*(offset[i]-old)
 return[max(0,round(10000*x))for x in offset],[
 [max(int(i==j),round(10000*x))for j,x in enumerate(row)]
 for i,row in enumerate(transform)
 ]
def tilted_products(K,sign,shift,mat,threshold,centered=True):
 n=len(K)
 need(len(shift)==len(mat)==n and min(shift)>=0,'shape')
 need(all(len(row)==n and row[i]>0 and min(row)>=0 and not any(row[i+1:])
 for i,row in enumerate(mat)),'triangular nonnegative')
 den=lcm(*(v.denominator for row in K for v in row))
 J=[[v.numerator*(den//v.denominator)for v in row]for row in K]
 origin=20000*threshold
 need(origin.denominator==1,'center denominator')
 z=[int(origin)+2*a*b for a,b in zip(sign,shift)]
 columns=[[(i,sign[i]*mat[i][j])for i in range(n)if mat[i][j]]
 for j in range(n)]
 JU=[[sum(row[i]*v for i,v in col)for col in columns]for row in J]
 gram=[[sum(v*JU[k][j]for k,v in col)for j in range(n)]for col in columns]
 linear=[sumprod(z,col)for col in zip(*JU)]
 scale=den*10**8
 D=F(sumprod(z,(sumprod(row,z)for row in J)),4*scale)
 B=[[iv(F(int(i==j)*scale-v,2*scale))for j,v in enumerate(row)]
 for i,row in enumerate(gram)]if centered else ()
 ell=[iv(F(-v,2*scale))for v in linear]if centered else ()
 jacobian=F(prod(mat[i][i]for i in range(n)),10000**n)
 return B,ell,D,jacobian,gram,linear,scale
@lru_cache(None)
def exp_interval(x):
 shifts=0
 while abs(x)>F(1,2):
  x/=2
  shifts+=1
 a,b=iv(x)
 lo=hi=S
 for j in range(16,0,-1):
  v=(a*lo,a*hi,b*lo,b*hi)
  lo=S+min(v)//(S*j)
  hi=S+up(max(v),S*j)
 error=up(36*S,35*2**17*factorial(17))
 lo-=error
 hi+=error
 need(lo>0,'positive exponential')
 for _ in range(shifts):
  lo=lo*lo//S
  hi=up(hi*hi,S)
 return F(lo,S),F(hi,S)
def hermite_expectation(nodes,moments):
 def convolve(u,v):
  out=[0]*(len(u)+len(v)-1)
  for i,a in enumerate(u):
   for j,b in enumerate(v):out[i+j]+=a*b
  return out
 need(len(set(nodes))==len(nodes)and 2*len(nodes)==len(moments),'interpolation nodes')
 total=F(0)
 for x in nodes:
  l=[F(1)]
  slope=0
  for y in nodes:
   if x!=y:
    l=convolve(l,[-y/(x-y),1/(x-y)])
    slope+=1/(x-y)
  v=1-2*slope
  p=convolve([1-v*x,v],convolve(l,l))
  a=sum(c*(lo if c>=0 else hi)for c,(lo,hi)in zip(p,moments))
  lo,hi=exp_interval(x)
  total+=a*(lo if a>=0 else hi)
 return total
def lower_signed(K,det,sign,sc,z,transform=None):
 n=len(K);v=[F(i,10000)for i in sc];s=F(z,10000)
 need(len(v)==n and min(v)>0,'witness scales')
 if transform is None:
  V=[x*j for x,j in zip(v,sign)];row=[sum(k)for k in K];D=sum(row)
  B=[[iv((int(i==j)-V[i]*V[j]*K[i][j])/2)for j in range(n)]for i in range(n)]
  ell=[iv(-T*V[i]*row[i])for i in range(n)]
  constant=iv(-T*T*D/2)
  jacobian=prod(v)
 else:
  B,ell,D,jacobian,*_=tilted_products(K,sign,*transform,T)
  constant=iv(-D/2)
 mean=plus([mul(v2,plus(B[i][i]for i in range(n))),mul(mu2,plus(map(plus,B))),
 mul(mu,plus(ell)),constant])
 var,third=centered_moments(B,ell)
 low=two_node_lower(F(mean[0],S),var,third)*jacobian/(2**n*sqrtf(det)[1])
 return iv(low)[0]
def two_node_lower(mean,var,third):
 from math import sqrt
 v=F(sum(var),2*S)
 k=F(sum(third),2*S)
 value=F(1)
 if v>0:
  a=float(k/v)
  b=sqrt(a*a+4*float(v))
  x=F(round(512*(a-b)),1024)
  y=F(round(512*(a+b)),1024)
  if x<y:
   def term(a,b):
    h=b-a
    p=1+2/h
    w=1-p*(a+2*b)
    ev=b*b*(1-p*a)+(w*var[w<0]+p*third[p<0])/S
    ev/=h*h
    return ev*exp_interval(a)[ev<0]
   value=max(value,term(x,y)+term(y,x))
 return exp_interval(mean)[0]*value
def lower_motif(K,det,sign,scales,center):
 order=sorted(range(len(sign)),key=sign.__getitem__)
 precision=[[K[i][j]for j in order]for i in order]
 signs=[sign[i]for i in order]
 widths=[scales[i]for i in order]
 chart=propose_triangle(precision,signs,widths)
 return lower_signed(precision,det,signs,widths,center,chart)
@lru_cache(None)
def marked_cov(same,turn):
 return t**same*a**turn*(a+t/2+(same*a*a/t+turn*t)/2)
def marked_gram(n,edges):
 adjacent=[[]for _ in range(n)]
 for u,v,tag in edges:
  adjacent[u].append((v,tag))
  adjacent[v].append((u,tag))
 rows=[]
 for root in range(n):
  row=[None]*n
  stack=[(root,-1,-1,0,0)]
  while stack:
   u,parent,prior,same,turn=stack.pop()
   row[u]=F(1)if parent==-1 else marked_cov(same,turn)
   for v,tag in adjacent[u]:
    if v!=parent:
     stack.append((v,u,tag,same+(tag==prior),turn+(prior!=-1 and tag!=prior)))
  need(all(x is not None for x in row),'marked tree')
  rows.append(row)
 return rows
def edge_motif_gain():
 raw=decompress(b85decode(';7AM&m0bV=0M)Se(_#W;l69%YyPc%0nv3S^hDR$W+xa1#3z6w52W5K0kJ)J-vCtx$wV!Cg%G$Nccx1pk6B~5|i3IZ;M@kVjeBGurTD)Njbj~OTz(CFx?IC*J3w3<JUsHZ`T*vCSw;rFFvDkHyJ+Hx#d3(GHowQtCdGjCt8F*4iUe!_#f1MH##UW0NgbQ!m`&6kmyj!yMrf%CrQhkI+%-<9eY7LppnzVDlKn^we@*2+2#|iweU&I|bW!GJW=Vel={*{WnA<vEr1$oAjs+Z6=icrI3bGpX`WWMmO>gibGAYOqS<zF}@Gxra|`)dkMPKd-hQchc~J4sf&feZ1f`yESP;UdC&5a-7>8*dDFnj_c4AAU~p$=>cL)z{3h7(zLFhORc{&*Uz7Cu%#X>-#_@&AC84$jz(M_Ee$O<kS!zZgD4<TXs1YXt4y=I##SbCK$6dx@t|x=P{q}b2D_R@&WX{IiOJrREFapF$XkTS!Ft$qO^p?GN%q)y{36movdJXmueh$c`4~4{@jF+T`Xy=nZD=4$(3?b3P`38Rh!HvDC@%{u5}SyT0V>fZ8BP!q({9M!*MvaF^1J;zZa5J3F%NJ#j(i+FgUHkzX4#KJ&X{+UHEFOTFC-;rTT)>>GKe@Um0XEHhL${^*e4EF0E#~u}e(%>d(hTPpQv-4lP@5s!=M3w48<g=#pZc(+;BS4TQaTn*T4p0%ImVVlI-95X6C>cyqo{zZ#3J+uhml1VMQvWDEzXhai*lpV!j*J`?yfSVrox^{dtPlRZXY?Bq3QF%_(rnkY5}<lP{Bdr4V7z|ZZH75K^5g4z5m^#X)D+@D8aQX2zI^Mx(Si(}f$h#u+Z=<!ds;YsJL8i7B0k0O_XcHNPj_~ur*V)Hk>MLJ0)+8}P*xXIE4po~D?KPF{n#7?8$;bq^6b9R3y<}VnuxnDuH)-guuFV4sEy3>Aej~W}m=?f<92+xyCuY7Qx!iyb<K|a&|hevi!bz-BCB0f#nhb0e<E>HHaDAEHTo$dfE1cu+OhZi>zq{EwK^G54xw$<Pd6~F04{jAnm{EE5{Ai*{VhsQY{nch5d>B1~-bTodNYdI|csG`#kfLjli5%w!<j}F8{j3Xn7M1BQLUdDHZskr8i=YR1P##A+Y9Wo+}apa9D@imvTSmF{0=o@<PIQfaM8%punj)U~7IcL=xM@oo^R2K6g_SUCY#Txg5P@13H=6^e-C|`@?^AN4NvQb?=<7Q}kdzSF9+c2afK$$`7FxX$zrZl%O=yPIW*z{A9#IrgCW|31r!wR3FV;F5ER?#PUzTaq(UoaAYJA6WH125~7%^IOo<&#_BOgj*I82p?|)=1c#Rh(9IwxYWq9f*HJ+JU?Q+uiF-$TQwby$pj+=UfrR`{-#6*ac+Zh}{_jrsrt_x06kK&x7iB0)4uDoJR`#AOa&K-RR|+!#fRA3oE82L;P)eqGQEy6OS0>aIpND3<KXH=u>Z;8PN@)e0e}ig16n++}a}1J_U{d?8#DM*ds6-6#Voq;>hu5YO@M!aD|3B=cWY#l0_;}ej&bGI1Y|S$xl2MdqcKc8HLx)YU4hh-i}!J9!59iy&Q&7T{U)Qlu<;)s?V4Y*zsl80Q&QVlIJ{le@S?EpVh}V<>S!e0mw>}=ek7+`Oo`zO2TO1Qb}~#-GJmB(8uHdK_ptrCekJpQz2?MJ5sd?k7i<aQ6rd>zgw~&=yjpdMrc3F+dk<j@FJCJX@+8-N*A^gi>~us&DfpV?|_|IDf$!yKd=;=)w_5~eB+I}rly{AK>c9~wf6f@(=2R_lY8etvd&JL!dox7G>~|d689AJ%Aw$+8PpRy2d#&2>gdB!kf;Olk1aGl@_8EzGvqt?Bz}ne7oU8%&JT6W5ptv-fqFTK+@Spr>kEe}j>a%!s6zU4y^d%-Ris4x^CofXVyg+HvOS?A$0uHX3E|o!ti2YSC1B`ikqhyhg&yNn#q&Yajw<$>!sdg1r>p?-SK!vn8|b7$=52v_kS0*9Jg}rSs|B@htE5{Qo?NoYj<l)E7s}$qzn3fola)cek^&{@1*y{NRDArTc6u-0vd8-A40IUZ>WDTr4gVUB?;$56C8iBc%CG|HJx(|4(uE&%p);O0l)W7O6Zx^!_-&6tZm5+`cvT41W*M@8IWgmjM1Omi&w_MYjjZ1PTD_V$;c%|4%mU`rl3wT^L20L+|6WX;rj{lk59Zo=uhYO>d4TRPyyQCy&~TKvQi1QrqK-m!+DJ7~fdZF}e3vb&<$Rt1n?Pa2FJ_(2OLp1hcet!h7(Jsx7^WWBW9>EA<&7fz+0+|8OXnAQHGQcCGuuGGiRV!(Og@#{nDP&;U;dd#^}Ga{Csj<$gYy}34FEq4w<S7pmN~`r<p?0Sv^|6riqbO-+7l0~IO}aqni38|Cdf8^jYd?=yDf!Xrn%!@sEvLVm$3`JD^{hq69n!Ac7=uHnYAV-MIH5a26<kEX%*r-uh-o|J?9^J*K{T|tp)-r+$6al)t#_9Gxa_RRho>ZfN<au6Nk1)wVoQlHj-2<O>P_(fe^0?X$G?z(?)X~i!c|AS`a|b)+%jab3~*2;x3y(2!#2ViM}*!x*K7GBq5<16fw~z>+R0pjR0m4NG!CzuF(*riT8n@ea2+#wE?Vy8CI+WQ55a<8yU7P?{Ci4*xmh7{G~O-Ys!<sxbi)Z;bQ0x3RrVw;)bK>F)d|%X?B@PTWmj^$(f=WD$7NQk8{*~m{CREg~~JswuMERtp&dIZr8hNR>;F@UEBYiKQd06BWXTn;Vn2bC-$BfM@w8n{l^?orkj9~3O|#I!nDxz*h28%DPTx7P95VEWz!Ba;qXC>tYAqJ;r#-lea=j;kN<jG1Y~X5SCqmNzYcZ&ugq3m@C2gR)vTOCdFrCuLx(qFHXn2nR#LV&J_x5?(D#jFrr0cm1>G7y-Z7p}-z_o4CoR8bso=)GX44VFkhNve06Vr7(E@+<ncP)BjGR9nLSh!d9+9x+3ABVoWhwOl5D%;Dp_}lji775y{$Hgv_#Q0P*9a=~-$D}>=l^VhaL5u|%Z^O(QKCJd(DFbjoxgR!=#|$yImPmaI9+~)RoP1R_yHHMgAU5G8N0d&HZ4h;NY&Z!8VVIS;>2LuA3GNqHZV}g^ppMjuy!XRw^p`xpIH-q@h}@iZFbENy`}*pm+O>f`UJdUtW!y=?~K5<?(3w^&LW4&avS=7MnpoU@{x|$`VmM}9+|vDyO5tAoNio`N)BBg#pn>NE7&!6AW+qrsR}O#C50H~wC$4nTm%H~KZ}bCawPzQE>;7z)`=Muk=B*e2{RYJ;}-mo2Gd7@hn89Sw}+<1I*0c5n==mK?kG@^L=6I)2YcQ5FJgxoO@cQ9IdUEe$0*(Prq(?x(G=FG`pQc^c!zV3@BtgxTK@-z{h@p#d5K_N%gKaCe!n3-C$&$Y;cLzc`ZN(Poqf4RoVb81t{ZCDS-Qf|jBfv57AplT>)<%N1Gj1!XdlF`4R;*kO@j-q<5Un3GNF^De6kC})Y(6`Ujtz6zNT$72J3sz5H_Ej3|gzAxRCnCU3<R_+HrFg(;V<QHGK{8ut<OLG5Itr+mAbWsx-j1Njmg`8h!B&dw#g7^fAO<e&XnJo8O=A^f{JsvIRQr9v#dNaIBXClgQaEMw+ital`9i7lD1-=eu7|TNKWlHl6IP-Ll)GQt8{B)1AY88YK=G^x_RZvmf`&)esE~Zwt5P5ra!zbBg^;*%AE&OSaY`v2q9h4KmvbvXc&vzn+|5O!{k}?$4>2P7$p`6qTCPi;LzCKY`>{cgw{@VE)~%-l?m5N>~h<)HMC0S9H4jU3P|l@M}bW@6XD=HP7X#{*Z`y6E&l(si&u$Z)Pz*PC&4dd9Q6IA-0Hso`U}C^qj9Lem_R!yE?2~@eAUz-<<tq5yEr$7$~xiayz9Yd1-hPjqs!$og>%4AC$Q0#b(gQ5;TK@ISO~QNwrGQo7^D?qF@o1x&kZkyU6O1tK{u!+Rgu<RIn1%0pDh$@0cPCz$Xq59H@+Sp5zV6odYM`bg<#<z(DM9S&KAenH9A6^|;(n+XFc(uw#4<_6hl<?RkElYf>3DpGB>B+-0hsT<bW7rLFAITa=9;;20t+;TgZY_;4K?qe(92?omHtNOprMqx`gn56HZ59<iOpquB<R6pk=?DE-q=9|R{DyBhv&a!icS&1%d5moo)CoGs6mc#YQvcq2}9*CxiLfhr}fwnC|9K#_4`yF_d(q7Zv~{+}}z???=g9o`g{EnzWoODGC*pX3wlM@E^Kj(MLmI;4<+4}#9AbZkZB2MHo0#9X70on63%Da4K3tJ|+jIj%>5xffAGvcd|6L)mOn+NQYG&rBy31b^ZEz;9Bkg1eFE%s-{Odlr-vS8ba$fL$!h#GrbMo?1u*87_r?bFZrP5{H>v#Nc)D;K{gC?Ao}0n4fk98&4N0B|EvZeh@eV00'),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
 witnesses=[];at=0
 while at<len(raw):
  pins=tuple(bin(v)[3:]for v in raw[at:at+6]);mode=raw[at+6]
  need(min(raw[at:at+6])>0 and 0<=mode<10,'singleton row')
  at+=7;n=2+sum(map(len,pins))
  shift=[v*60 for v in raw[at:at+n]];at+=n
  mat=[]
  for i in range(n):
   mat.append([v*60 for v in raw[at:at+i+1]]+[0]*(n-1-i));at+=i+1
  witnesses.append((pins,mode,(shift,mat)))
 need(at==len(raw) and len(witnesses)==120,'singleton data')
 def incoming(prefix):
  outcomes=set()
  for exterior in(-1,0,1):
   trit=exterior
   for pin in reversed(prefix):
    trit=step(trit,int(pin))
   outcomes.add(trit)
  return outcomes
 def step(trit,pin):
  value=trit+2*pin-1
  return(value>0)-(value<0)
 def line_bits(left,right):
  return int(left+step(right,1)>0)+int(right+step(left,1)>0)
 def matching_bit(main,perpendicular):
  return int((main==2)+(perpendicular==2)>
  (main==0)+(perpendicular==0))
 for i,(prefixes,_,_)in enumerate(witnesses):
  need(len(prefixes)==6 and
  all(set(prefix)<={'0','1'}for prefix in prefixes),
  'singleton prefix shape')
  for earlier,_,_ in witnesses[:i]:
   need(any(not(u.startswith(v)or v.startswith(u))
   for u,v in zip(prefixes,earlier)),
   'disjoint singleton cylinders')
  for x,y,l1,l2,r1,r2 in product(*(incoming(p)for p in prefixes)):
   left=line_bits(x,step(y,1))
   right=line_bits(step(x,1),y)
   left_perp,right_perp=line_bits(l1,l2),line_bits(r1,r2)
   need(step(x,1)+step(y,1)>0 and left==1 and right==2 and
   matching_bit(left,left_perp)==matching_bit(right,right_perp)==0,
   'singleton positive edge and degrees 1, 2')
 @lru_cache(None)
 def geometry(lengths):
  x,y,*rays=lengths;n=2+x+y
  edges=[(i,i+1,0)for i in range(n-1)]
  for j,length in enumerate(rays):
   endpoint=x+j//2;previous=endpoint
   for _ in range(length):
    edges.append((previous,n,1+j//2));previous=n;n+=1
  return inverse(marked_gram(n,edges))
 def lower(pattern,mode,transform):
  x,y,*rays=pattern
  lengths=tuple(map(len,pattern))
  K,det=geometry(lengths)
  sign=[2*int(b)-1 for b in x[::-1]+'11'+y+''.join(rays)]
  n=len(sign)
  dist=[*range(len(x),0,-1),0,0]
  for length in lengths[1:]:dist.extend(range(1,length+1))
  def key(i):
   s,d=sign[i],dist[i]
   return ((s,),(-s,),(s,-d),(s,d),(d,s),(-d,s),(-s,-d),(-s,d),(s,-i),(-s,-i))[mode]
  order=sorted(range(n),key=key)
  precision=[[K[i][j]for j in order]for i in order]
  return lower_signed(precision,det,[sign[i]for i in order],[10000]*n,0,transform)
 oriented=sum(lower(*witness)for witness in witnesses)
 return{'oriented_lower':oriented,'gain_lower':2*oriented,'scale':S,'cases':len(witnesses)}
def radial_moments(v,n):
 def pair(a,b):
  return F(iv(a)[0],S),F(iv(b)[1],S)
 zl,zh=sqrtf(v)
 pl,ph=sqrtf(PI[0]/2)[0],sqrtf(PI[1]/2)[1]
 z=-v/2
 p=sum(z**k/(factorial(k)*(2*k+1))for k in range(18))
 q=p+z**18/(factorial(18)*37)
 el,eh=exp_interval(v/2)
 need(0<v<2 and 0<p<=q and pl>zh*q,'radial moment base')
 a,b=el*zl*(pl-zh*q),eh*zh*(ph-zl*p)
 I=[None,pair(a,b),pair(v*(1-b),v*(1-a))]
 for j in range(2,n):
  a,b=I[-2];c,d=I[-1]
  I.append(pair(v*((j-1)*a-d),v*((j-1)*b-c)))
 return I
def angle_coefficients(K,v,W):
 entries=[((1<<(4*i))+(1<<(4*j)),(1+(i!=j))*(((-1)**((i==0)+(j==0)))*K[i][j]/(v[i]*v[j])-1/W)/2)
          for i in range(8)for j in range(i+1)]
 den=1<<32
 terms=[(e,up(a.numerator*den,a.denominator))for e,a in entries if a]
 polys=[{0:1}]
 for k in range(1,5):
  p={}
  for i,a in polys[-1].items():
   for j,b in terms:p[i+j]=p.get(i+j,0)+a*b
  polys.append(p)
 def weight(e):
  r=1
  while e:
   r*=factorial(e&15)
   e>>=4
  return r
 out=[]
 for k,p in enumerate(polys):
  a=[0]*(2*k+1)
  for e,c in p.items():a[e&15]+=c*weight(e)
  out.append([F(c,den**k)for c in a])
 return out
def radial_overlap_upper(C,v,K):
 W=C-T*T
 gamma=-T/v[0]
 need(0<gamma<1,'radial tilt')
 J=6
 shapes=angle_coefficients(K,v,W)
 I=radial_moments(W,8+J+2*(len(shapes)-1))
 bounds=[]
 for k,a in enumerate(shapes):
  n=8+2*k
  u=0
  for j in range(J+1):
   coef=sum(w*comb(j+h,h)for h,w in enumerate(a))
   if k%2:
    err=sum(w*comb(j+h,h)for h,w in enumerate(shapes[k-1]))
    coef=max(0,coef-F(k,1<<32)*err*(n+j-1)*(n+j-2))
   need(coef>=0,'angular moment')
   t=coef*gamma**j*I[n+j][k%2==0]/factorial(n+j-1)
   u+=t
  if k%2==0:
   speed=gamma*(sqrtf(W/(n+J))[1]if not k else sqrtf((n+J)*W)[1]/(J+1))
   need(0<speed<1,'radial tail ratio')
   u+=t*speed/(1-speed)
  bounds.append(F(iv(u)[k%2==0],S))
 u,a,b,c,d=bounds
 e=23*a/3-8*b+3*c-19*d/48
 return exp_interval(-C/2)[1]*(u-2*a+(3*b-c)/2+d/16+e*exp_interval(F(-2))[e>=0])
def overlap_exclusions():
 def sent(w):
  out=set()
  for tail in (-1,0,1):
   x=tail
   for p in reversed(w):
    z=x+2*int(p)-1
    x=(z>0)-(z<0)
   out.add(x)
  return out
 need(sent('01011')=={0} and sent('1011')=={1} and
      sent('00')==sent('0100')=={-1},'overlap exclusions')
 rows=(('01011','10','00','00',1),('00','10','00','01011',2),
       ('00','1011','00','00',1),('0100','1011','00','00',1),
       ('00','1011','00','0100',2),('010','1011','00','010',2),('00','1011','010','010',1))
 seen=[];total=0
 for a,b,c,d,w in rows:
  for p in ((a,b,c,d),(a,b,d,c))[:w]:
   need(all(any(not(u.startswith(v)or v.startswith(u))for u,v in zip(p,q))for q in seen),
        'disjoint overlap exclusions')
   seen.append(p)
  coords=[(0,0)];sg=[1]
  for (x,h),p in zip(((0,1),(0,-1),(1,1),(1,-1)),(a,b,c,d)):
   coords.extend((x,h*i)for i in range(1,len(p)+1))
   sg.extend(2*int(bit)-1 for bit in p)
  K,det=precision(tuple(coords))
  total+=w*lower_motif(K,det,sg,[7000]*len(coords),0)
 return total
def overlaps():
 tot=0;rows=[]
 for a,b,c,d in product((2,3),(1,2),(2,3),(2,3)):
  pts=((0,0),(0,1),(0,a),(0,-b),(1,1),(1,c),(1,-1),(1,-d))
  rows.append(pts)
  if c>d:continue
  K,det=precision(pts);v=[T*(1 if i==0 else-1)*sum(k)for i,k in enumerate(K)]
  C=T*T*sum(map(sum,K));need(C>0 and min(v)>0,'positive shifted precision')
  v[0]-=T
  val=radial_overlap_upper(C,v,K)/((2*PI[0])**4*sqrtf(det)[0]*prod(v))
  tot+=2*(1+(c!=d))*iv(val)[1]
 seen={0}
 for e in bytes.fromhex('088aabb3b9a291bffefdf7ece6d5c4'):
  i,j=e>>4,e&15
  need(i in seen and j not in seen,'overlap tree')
  seen.add(j)
  ix=tuple(sorted(set(rows[i])|set(rows[j]),key=lambda p:(p!=(0,0),p)))
  n=len(ix)
  K,det=precision(ix)
  tot-=2*lower_motif(K,det,[1]+[-1]*(n-1),[5000]*n,0)
 tot-=2*overlap_exclusions()
 need(len(seen)==16 and tot>0,'overlap credit')
 return tot
ROWS=unpack_literal('LRx4!F+o`-Q&}0Jt9$?f$XftF06>C&-~a>w0bmJ!?p1qMUoQq<XT-k68sA;bS$)rQK;Et@f2paFwMKx{^wE(?Q%oA0Oopnbrlt)~5DHY&1gGkx(?}_%2?{X@L~eNU$%wPerG_k~C5p+0C#V1bu9UuqNjmtm>I~N}yG2_)YRSSTlSail6rhuyj{$^jjK_>8?AWxKk2?(#uImFDgu%jwH6;Y5os8NBS{TmBCTi-VN`=8oY`*8xwTYD$_Ju|iW}~%v+q}`{Tv=u1)zL$fd$gN5ys@bUk=r+-bQC$3w;bfFOxJl$bGUSzM80#+u9ie9@to6oC0r@mt{bL<;t|(LCp(j3(S6etZ*RIYmQJi%>YLn*?{#QubAXbaj_TnYuGZG8!k=@x*5Tq2A*DAnl&GlcQKk1`*%s!_^wL6GFa0))yJue{5tUA4;_xLfQx&G~vWc#&!OSPZ?58MfJeAOhQM{Kh%My;ReA9Pj$4z0rn$?YMUnRtLS_PsVEV<LHh{=+v%8enihP)bgtE)iTVyNIpOJ-iHeAV`B&dttir~mi$Bz_<oVg@m>0~p#sy4w(Ez324ZSEt&Stjn`&d-Bk?brJ4ZWy65PBU|p;?4DwHKhEfnvWmip$jG8BVlsv@i5k)k>!D&|ao@L}e)F|AtJJ*8d~bdC@E5=Z0bns>0FVP(HB1XFW~{KWnOcAVbC=BFYrXvIzkJ;HJ7IY8_Ei$9W4BisuSYecHugbAZs9J@T?p1|TjX@Px}Y3(<ITpKdpsguA|fIpHE(@;bH1K>=iYngrr@9)VN1q|bVbT4`bJWA^^%S5i@28_dF}6Hb5(iXSF+F?XU(u9axtVv0yM#Ctv3h}!J;%E&!5{;*+LI{|KC=<W>Q2Xhk|#(P{_iUWRZlN)K7wWmvjLjNhO~Urw4TjBe}l?9g1U-Cd<Ahgen2f%~zCXGesdDC(wLLNRUo<quI7t$lGcTxi&iAy>*0!AZ$&p$TVXQHC9()vh?s&^*=SokGDP^Pfw0R`6cVF58-W=MQIaxi{Z)bE4y2LS_2O!*q<L0?kP$2Hf3q_zDAbVHYn-uN->k4O$ggrIi)tSRdUg6<E9hYR#7q~Z5hU0>_wRZ_X}r_uYK>mt|QF=+S5d6>gDHIOEcQ+=7O3DsE+2k($5p(d<g^|&dp%)eZl&?zI%elE0%6uJ@uTClJ~<$7YbLZ<Ka7$Z=qg5?ro!tOJfnSfz}@7-E-MgL>yu!q9X<AdDYKv1h0@sSeq5=lJ%|ATGZ14KJhz0N8Ok208eD@j@#3kyb1IKgQpv!gS7y*0WxWtXl+%DwqDR%4c1q3SSax{jYw%G!ysnL&fdCDF87*4egUQC!^5`&(YH-NYUbe#A2_Z^ZyuYCyUkH+9rqd}k;dl^#^SFM)_vIlAcH%*gKHwwX@z|nYsmY+N${mTaxA56AjZWyL?ewOOh(?L<Qvl%##b?2WlIp=rf8NniRLX04Vz>c-0tajub~-q>ZFu;rS>C5ZiMc|Zrp6+-A6e(UH3{IN8c38jvUsiO^j%58j+wg1|L!L#?2F7ra4pre{M%W$bngN^9rh^eG<%qLYp1kIfp(zc>Y-ig1B^G7omk|2vzcgQ4<_~eS=-@P^_4(O&QjO(#ux3cH)kxwkqcI>7nTpG1u=sYtqdc@z+d@(>JZS-bIE)RgZ8%4$&meT`opJjrz=M#n3kU3}ZCqcX4L?tJkv|8p#n8_TZZh&B-#!)|)Y9&~6*_Uk(JmCCpZ;UJnLQMGMXXkAWCF4n-^2iLa;UR>h_q-C0*RQ+a<j>(uyKQf*>uI`3r8<|{hr!`9myZS4)uzFTGb`n${-la4NBKO8M?|28@q@7qBUL?Ze)M35u+fQXw$F^2qa$b=peed9TUsJ3BzT2dj7TcfqLg&kt(tCXV`e&%0v(L1^e?{@<rRvi+3or*SoLV~&;d)A8|pTB<mU(=(&G5*^48|TN5Yi{s-M<J{m_jnC-k+y5bz|tQGv5j7y6hRJL(!DThX7lqsvxLSUwu0x9ULFeQWpRbv@VM176DKY_oHS_?k|Cz9T*#&?0iQ`H$}&VbRJEjOx>WALHmw%rJAS_rHl+?OeUMC%z}sj#NtFmK<6?y)hK67<73!wHe2~9|+>uTcBnD`z-v9')
PACKED_EXTENSIONS='LRx4!F+o`-Q(4HX1vLNy-5LNu<bU7*3P1v!#}Xr*4NoC6N{s;15v0{A=?o=3D9|c20z{cKQwF4@fhx;D*e{7-(9=yclmcN5C<Q<(NZ>BM=+Bcpqw3E*(~8Z`ikZe8Mc@7pc6Hg|a@3O)4g1-=Avsr$`3ulW_X#I&j&w=~y!KwtE|m>WfK~^yCiso`3&(KZ!1yZE3cT`lL5ivhiR`{^^=I!iw4kD@(xRaPz0tsBrjS%Zl8l+ZI^+RP+%E*KY=bW)+`?}3o|1ZO?sLA?&is+-zobzTia`Q@afg>az{X=~z+E(=2o#HA{-ZbR4d6L{e(z(0bD$q;gH#b4YK7V5Y^Sl;w+t(68Wcw=Zw9pMv$Mu`?hN6_89Y@XZ*dwj*0tNoMTuNOG_-qng}annxp<*(vk01yUeJ)gbA0vQ?AN#9dA}X9K6dB5o1$8<MG`8_Q4VF}x6Wi7J{<NUyZ{en=s8;u-fsb-u||Axk;g62M|S;$d(zqQBh3I%2nub4F-w8MdCILSb8ga&aahop7%QySTvN=@P+@Uhx||y#9-JM@Xo8@*qD{!}WPtAXShQ|*8J#%2>PnHE1@B<J1t)%4h}`M>{9VZu;X*?qtQ6D'
def gain_extensions():
 def message(bits):
  x=1
  for b in reversed(bits):x=int(x!=-1)if b=='1' else-int(x!=1)
  return x
 def regions(prefix):
  if len(prefix)==8:
   return{prefix:(message(prefix[:6]),message(prefix))}
  a,b=regions(prefix+'0'),regions(prefix+'1')
  if len(a)==len(b)==1:
   x,y=next(iter(a.values())),next(iter(b.values()))
   if x==y:return{prefix:x}
  return a|b
 parts=regions('')
 total=0
 seen=set()
 for term,multiplicity,scales,center in unpack_literal(PACKED_EXTENSIONS):
  p,q,r=term
  key=(*sorted((p,q)),r)
  need(key not in seen and multiplicity==1+(p!=q),'fresh ray classes')
  seen.add(key)
  (a,A),(b,B),(c,C)=(parts[x]for x in term)
  need(A+B<0 and C<0 and(a+b>=0 or c>=0),'fresh ray cylinder')
  total+=multiplicity*lower(tuple(term),scales,center)
 return total
def compute(orthant=None):
 budget=controls();seen={};one_side=0
 for line in ROWS.strip().splitlines():
  p,q,c,k,z,*v=line.split();key=(*sorted((p,q)),c);need(key not in seen and int(k)==budget.get(key),'disjoint cylinder multiplicity')
  seen[key]=int(k)
  rays=(p,q,c);sc=list(map(int,v))
  chart={('00', '0', '00'):(7, (-1231, -475, 585, 3139)),('00', '100', '00'):(5, (-1548, -437, 1135)),('011', '00', '00'):(5, (-3323, -619, 871)),('00', '0', '0100'):(5, (-1563, -403, 1190)),('0100', '0', '00'):(5, (-1509, -403, 1188))}.get(rays)
  if orthant and chart:
   K,d=precision(coords(rays))
   signs=[1]+[2*int(b)-1 for w in rays for b in w]
   _,nodes=chart
   w=iv(orthant(K,d,signs,sc,T,PI,tuple(F(x,1024)for x in nodes),hermite_expectation))[0]
  else:
   w=lower(rays,sc,int(z))
  one_side+=int(k)*w
 need(seen==budget,'all cylinder classes represented')
 one_side+=gain_extensions();overlap=overlaps();gain=2*one_side-overlap
 need(gain*10**6>1287*S,'shifted ray-gain threshold missed')
 return{'method':'Directed halfnormal interpolation on disjoint cylinders','threshold':'-293/800','scale':S,'one_ray_lower':one_side,'overlap_upper':overlap,'gain_lower':gain,'cylinders':sum(seen.values()),'classes':len(seen)}
def centered_moments(B,ell):
 n=len(ell)
 di=[B[i][i]for i in range(n)];rs=[plus(r)for r in B]
 bs=[add(mul(scalar(mu,2),rr),l)for rr,l in zip(rs,ell)]
 q=[(neg(mul(d,v2)),b,d)for d,b in zip(di,bs)]
 hz=[plus(mul(x,mom[j+1])for j,x in enumerate(p))for p in q]
 hzz=[plus(mul(x,mom[j+2])for j,x in enumerate(p))for p in q]
 var=third=(0,0)
 for p in q:
  for i in range(3):
   for j in range(i+1):
    u=mul(p[i],p[j]);d=1+(i!=j)
    var=add(var,scalar(mul(u,mom[i+j]),d))
    for k in range(3):
     third=add(third,scalar(mul(mul(u,p[k]),mom[i+j+k]),d))
 ed=[[scalar(x,2)for x in row]for row in B];v22=mul(v2,v2);v23=mul(v22,v2);cm32=mul(mom[3],mom[3])
 for i in range(n):
  for j in range(i):
   e=ed[i][j];e2=mul(e,e);var=add(var,mul(e2,v22))
   third=plus((third,scalar(mul(e,mul(hz[i],hz[j])),6),scalar(mul(e2,mul(v2,add(hzz[i],hzz[j]))),3),mul(mul(e2,e),cm32),
   scalar(mul(mul(e,v23),plus(mul(ed[i][k],ed[j][k])for k in range(j))),6)))
 return var,third
def unpack_chart(payload):
 return decompress(b85decode(payload),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def unpack_adjacent(payload,quantum=125):
 data=unpack_chart(payload)
 witnesses=[]
 while data:
  need(len(data)>=9 and 0 not in data[:9],'packed repair prefixes')
  words=[bin(x)[3:]for x in data[:9]]
  n=sum(map(len,words))
  start=9+2*n
  end=start+n*(n+1)//2
  need(end<=len(data),'packed repair length')
  entries=[(i,j,quantum*value)for i in range(n)for j in range(i+1)
  if(value:=data[start+i*(i+1)//2+j])]
  witnesses.append((words[0],words[1:],list(data[9:9+n]),
  [quantum*x for x in data[9+n:start]],entries))
  data=data[end:]
 return witnesses
def adjacent_floor(*,bridge=False):
 L=6
 def source(L):
  edges=[(0,1,0),(1,2,0)]
  for ray,anchor in enumerate((0,2,0,0,1,1,2,2)):
   tag=0 if ray<2 else anchor+1
   for node in range(3+L*ray,3+L*(ray+1)):
    edges.append((anchor,node,tag))
    anchor=node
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
 def masks(p):
  w=''.join(x.ljust(7,'.')for x in p)
  return int(w.replace('.','0'),2),~int(w.replace('.','1'),2)
 def literal(core,p):
  pins=list(map(int,core));n=len(pins);limits=list(map(bounds,p))
  for side,(a,b,*rest) in enumerate(zip(*limits)):
   l=[a];r=[b]
   for u,v in zip(pins[:-1],pins[:0:-1]):
    l.append(out(l[-1],u));r.append(out(r[-1],v))
   e=[cbit(u,v,pin)for u,v,pin in zip(l,reversed(r),pins)]
   if not side:need(all(x[1]and y[0]for x,y in zip(e,e[1:])),'positive adjacent C edges')
   d=[c+mbit(pin,c,sum(cbit(u,v,pin)))for pin,c,u,v in zip(pins,map(sum,e),rest[::2],rest[1::2])]
   for j,(u,v) in enumerate(zip(d,d[1:])):
    if n>3 and 0<j<n-2:need(u+v==5,'run gain')
    elif side:need(u+v<=4,'nonnegative gain')
  return prod(b-a+1 for a,b in limits)
 if bridge=='matching':
  rows=[tuple(v.split())for v in(
  '00 . 00 0','1 00 00 0','00 . 01 00','1 00 01 00','00 . 00 100','00 . 100 00')]
  seen=[];mass=0;old=[]
  for row in rows:
   words=('00','1','1','00')+tuple('' if x=='.' else x for x in row)
   need(all(any(not(x.startswith(y)or y.startswith(x))for x,y in zip(words,w))
   for w in seen),'disjoint matching cylinders')
   seen.append(words)
   a,b,c,d=words[4:]
   old.append(('11110',('00','','1','0',a,b,'','',c,d,'','')))
   for u,x,v,y,l,r,a,b in zip(*map(bounds,words)):
    A=cbit(out(u,1),x,1);B=cbit(out(v,1),y,1)
    C=cbit(u,out(x,1),1);D=cbit(v,out(y,1),1)
    need(A==(1,1)and B==(1,0)and C==(0,1)and D==(1,1)
    and mbit(1,2,1)==1 and mbit(1,1,sum(cbit(l,r,1)))==0
    and mbit(1,2,sum(cbit(a,b,1)))==0,'matching bridge')
   edges=[(0,1,0),(0,2,1)];n=3
   for word,anchor,tag in zip(words,(1,0,2,0,1,1,2,2),(0,0,1,1,2,2,3,3)):
    for _ in word:
     edges.append((anchor,n,tag));anchor=n;n+=1
   signs=[2*int(b)-1 for b in '111'+''.join(words)]
   K,det=inverse(marked_gram(n,edges))
   mass+=lower_motif(K,det,signs,[7000]*n,0)
  def images(c,p):
   for j,f,h in product((0,1),repeat=3):
    a=tuple((i^(f if i<2 else h))^(2*j)for i in range(4))
    for d in product((0,1),repeat=4):
     yield c[0]+''.join(c[1+i]for i in a),tuple(p[i]for i in a)+tuple(p[4+2*i+(x^v)]for i,x in zip(a,d)for v in (0,1))
  seen={}
  for c,p in old:
   for d,r in images(c,p):seen.setdefault(d,set()).add(masks(r))
  raw=inflate(b85decode('c-mc1%L>CV3`4e{7ax7wZ={q_(*8vM|63+IV}}*$Sc)G~F2Vx@Xut)!4v+&l%#q5K5|c1jmA;I9qwcB+!3oAcD3o!!rH%#P9xuk4zzdI-iZ0?9t~F4t!0Do_u>ReA6KADP+R}R#6(`cZdq$S(sD|hPV~wp<XIU!)ReDo-(~2{HejW)OvfoI1^dK!D6l7a|`X;Ru^kY=%5#6p-Wgia?46y'))
  gain=0
  for k in range(0,len(raw),13):
   c,*p=[bin(x)[3:]for x in raw[k:k+13]]
   need(len(c)==5 and len(p)==12 and max(map(len,p))<=7,'matching shape')
   count=0
   for d,r in images(c,p):
    x,y=masks(r);a=seen.setdefault(d,set())
    if all(x&v or y&u for u,v in a):a.add((x,y));count+=1
   root,*pins=map(int,c)
   tr=[range(a,b+1)for a,b in map(bounds,p)];w=2
   for v in product(*tr[:4]):
    x=[out(a,b)for a,b in zip(v,pins)]
    e=cbit(*x[:2],root)+cbit(*x[2:],root)
    h,l=sum(e[:2]),sum(e[2:]);need(mbit(root,h,l),'matching positive')
    z=2-h-l
    for i in range(4):
     if not e[i]:continue
     b=pins[i];d=sum(cbit(out(x[i^1],root),v[i],b))
     a,f=(x.stop-1 for x in tr[4+2*i:6+2*i]);z+=int((h if i<2 else l)+1+d+mbit(b,d,sum(cbit(a,f,b)))<=4)
    w=min(w,z)
   need(w>=1,'matching gain')
   edges=[(0,i+1,i//2)for i in range(4)];n=5
   for i,s in enumerate(p):
    a,tag=(i+1,i//2)if i<4 else((i-4)//2+1,2+(i-4)//2)
    for _ in s:edges.append((a,n,tag));a=n;n+=1
   K,det=inverse(marked_gram(n,edges))
   gain+=w*count*lower_motif(K,det,[2*int(x)-1 for x in c+''.join(p)],[7000]*n,0)
  return F(8*mass+gain,2*S)
 if bridge:
  rows= """1011 1 00 0 00 . . . 11 . 00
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
  seen=[]
  mass=0
  for line in rows.splitlines():
   core,*rays=line.split()
   rays=['' if w=='.' else w for w in rays]
   k=len(core)
   need(len(rays)==2+2*k,'run ray count')
   for old_core,old_rays in seen:
    need(core!=old_core or any(not(x.startswith(y)or y.startswith(x))
    for x,y in zip(rays,old_rays)),'disjoint same-core runs')
   seen.append((core,rays))
   literal(core,rays)
   edges=[(i,i+1,0)for i in range(k-1)]
   parents=[0,k-1]+[j for j in range(k)for _ in range(2)]
   for i,(anchor,word)in enumerate(zip(parents,rays)):
    tag=0 if i<2 else anchor+1
    for _ in word:
     edges.append((anchor,k,tag))
     anchor=k
     k+=1
   signs=[2*int(b)-1 for b in core+''.join(rays)]
   K,det=inverse(marked_gram(k,edges))
   mass+=lower_motif(K,det,signs,[7000]*k,0)
  return F(mass,S)
 def coords(core,p):
  return list(range(3))+[3+i*L+j for i,w in enumerate(p)for j in range(len(w))],[2*int(b)-1 for b in core+''.join(p)]
 def lower_shift(sign,mat,shift,T,K,det,jensen):
  n=len(K)
  B,ell,D,jacobian,gram,linear,scale=tilted_products(K,sign,shift,mat,T,not jensen)
  tr=F(sum(row[i]for i,row in enumerate(gram)),scale)
  q=F(sum(map(sum,gram)),scale)
  lin=F(sum(linear),2*scale)
  p0,p1=PI;ml=sqrtf(2/p1)[0];mh=sqrtf(2/p0)[1]
  E=F(n,2)-tr/2+min((tr-q)/p0,(tr-q)/p1)+min(-lin*ml,-lin*mh)-D/2
  if jensen:lower=exp_interval(E)[0]
  else:
   var,third=centered_moments(B,ell)
   lower=two_node_lower(E,var,third)
  return jacobian*lower/(2**n*sqrtf(det)[1])
 w=unpack_adjacent(';1wwbt6cyGflY9qok~<kThWBsq9||~I-QepDA&OvhK$vt;T|GKwOV-}8wX7pxgM$6ya`JBhs4)|le>FmBMwC4SxHBeyyKH&?&<mi?seR%O9@+?s<`PUquHh(oGRu3Y`abg&HDWpik0P;5&?PJ&DB{$)f$Y8gk`#4ccgt6aIx?rh!OYPXTSrL<cGuO$F1Z7TT{-OAA5QRq8oeCqmk*jq(<U2D6_3@IF9nb4rm<U32;RR!Z!_j(3sp>7=kOBD!_jtWi*E*l5g`fbgALEiThpOTz4O;MQ3V#`psrhn(%zR#t4Y2yBb#Usn5HoHcV&Yo-_U&17Mk1KEwckR`ttRG86V0Q=zJWAYhe*^gA2U(MQbYK)sY5B7)vN_=}Ol%YNDFAr%O>{}k6p=O3QN&S{n&1{)($Ny03`fT5N&Up=yVhvwM+(GwK$EnpepJw9MqBJ(M?jeq=TmYNGl9@#dq*ys7)3#oWpGo)bQm8gieGI&WEFn=>gptG0Z!=uPUX#&~`$5sixnIOvuCIq-WlsPc8j#18FDjyB1fmX<9pGyE$od12nh(`)J(}xavt|(rPA}WLxDmkq!#M$h}xcb#~T=Wjf(zfIo9#`ZsrKcE_F<p`B_n@!xlxgbGlS*M&cP$$_)$PI#PZz#kf%#rL%dg2-oq7Hv-O#1;j?T=+4-Y7Fm_s_3UM%d(@cFq-by}PBNC~|8&qmgf&u=)t?`pSL`OdX=gFLf>1mP%+?)hW!MRpJ-!g>zY%r>C{&?WOv<*Q;vP^9^=c31WcUp{v2^b5Iu?V=YOwp;TR74@hdu;GqIG?sQWwO{~2`xOm%n_rZ8NZ7Z%6VDmCHYR_ij@1>?PKG#GMly=Tsdi5|F03Lqr=WAiHJ#DDKf{cOX87*Q6ybn#<l*|!WY7Mo&g#^FB*%&uO_aQKZ#fW%wV`Ia0Sa4O8#s>mUX<M?Ab=$4a9<Hc4SR|^_~MVr$=<Vfh(5ghB;V8rn@nbpms~EL3q5$Mw<TB8wOG4j9b={yx#Er&a%s~suS2^-b`}WOwsN%Itr|Th`iu7~56v38hDO6+>F*p{N$`H>>LWpQ^|P}>BaQ2_?-i%ydN^IfZwlwvy>-vJ)G3LPyFK_)@IXIGX*?H1L>*~b3p4G~1Zy9BvKzCYgBe54Ht6G0Lsz{fcMIBEZ#b1W7+2U^<&WKOz8f!m`{Sp*ZKwm)_$0GS$HEZMkEO(HqmD<ueu_TJJ=wnmC_uP#>Mr{>z=Y87jejn$$wlCrmaDq*+r3_R4vbcUH?CUYS|vmqs)+Zfi15>?3&YA8hp-unt|)tZKPnC`BH)v!{bVUngr2t)d405((d&YS6^C*_;dTXwBDMa+3Hx(^W|q5e0@nE<EC#}n1e>#XE`AjghU}jGlY7@IHrp}<gZ21Dm~t4-|GoP;EoB`qc%A>N_pr~lergw|e_)p&va>*OMH#?nd)kb79<!ZVR2T7<|6oQq6d%Jll&B}dOb$LyBK>8ACetAo`r=zEE#f_7i^O?Wk~cj}mZuZsMj_K-7lp$bT7pdF>7Lt?p=t3TGmgsO^EF|PePFbQ8_2DPzk(IZr*u=C)J+9}(vkE#8aK9uF|VZuY4@SBRdI0q>+Ys1TcHx`7>h5?);}3tUnARj?+lb7znJ0;c!><c-FOahLP5lifcQATltS9762WDTaTlS(REY!ta6<```|=hYxxiC^4p-+T<cbdMHI%&#N})|yC%o=m?MvP1%t3Yak@RWmZ}-{tDg)fL7U(@-5Otg<s!l$&5vzo%tcN0u0*1xd(sSA5K=L*w+*M_p^}$e8T{OfgK0%4D@&J_$%75EAFQ~i;v3X1(a~iGjK;V0@VBsI?He=xPD?<=`th?Zq&y^gSs5;(*(!tOWDY597lYhHO7YzmY1N1<jXRPptlM^FNuw5hN;HR)O!)B^?yug-^fC+L-Xzk%d)E?VoGPY>GkmU!seOGgl=u7v{jNk{^;D=fvmIly3#R`%}3~$WV)SB*5{F}u<JI*n9qY9fLL&4Ea^CxbB#g=eLVeR2_HWH5x6A|WL-eJYkD!vxF1YXT#COD)9Lg$x3%%4YHuogGf6OxwX<EFMjJFZCUvY7Rw2ihfgm{hkwg`1c%x>o*Mp#l`Rc0yt(VZS@vdJ2aBeqO$K;>ra0hK0$DTmLsYf?SdO4aT^O6Y+o3UcfGYimNR%RPq1',250)
 raw=inflate(b85decode('c-m!CNpj^d2o(a2fb_dcyS_$_lKY>fA9kGT{4Bfy1aI;dVPV2oi<pnz5@nrR4hxZxN|{s>TlYNLW>Lv#ltx2y60ftfZRRYJv*hBbY8!nrnP3SvFm|^hK1W~JUDdV-%ETvbwx!)Er#Wn&yN>x<o_WDM<E9iMltocTnPUs#2s3|G1G%}jLwH4;O6w?7m1kJLhMUezX>{|=CxHLr15wT+%GP-SX~WSVh*C`4u8U|hRynibDikQ|o4;QIoOnP1SW0buOf_E~dZGRij9h~#`t#9IOg&c+p0?W9iTj2{R77n3JUm+qT0|*>6ozUUedFl0-=t`G=Y6g)?^EPKBbCd82J*uCFty4upz)SD5i%g3&wQUHTp2O14PZpGq*kG!LXgaJ+}dP2x~PrvE#?aM!@Xac=?PMhohzP`dFu<1!$7giKsUSy14-A0BLEIn-$VfZV`1XEYB+H$PQc!6VPgd`8OTULg*>U$dsUq9m@grl?k@%l4E)abiG06bxTFYQQeA#60wknR+imZ=@sQ$NNPkLn+4ylK^#8x@7TPR?UgjY&U=|Hxu^c(EF<;(Rp}w(=E07uzWFR^15B{x<*6VH|&uEyu-UYnwAb20|jrq5Qr4cUy0gkx#e-m09tp'))
 extra=0
 while raw:
  core,*prefixes=[bin(mask)[3:]for mask in raw[:9]]
  n=len(core)+sum(map(len,prefixes))
  need(len(core)==3 and len(prefixes)==8 and len(raw)>=9+n,'repair row packing')
  w.append((core,prefixes,list(raw[9:9+n]),[0]*n,[(j,j,5000)for j in range(n)]))
  raw=raw[9+n:]
  extra+=1
 raw=inflate(b85decode('c-l=)K~4iP49vu1Rw&zMQ{~2m_R0mZ+&J+E_z!oE{9-G$_agBi_ym)H3bqp4<MG%lvpNDJ(*PiHtZQBYjKI1MhFF1Isa7?t%&3&itTY%cn?*)4wU(=OpIahi%p@%i;_&I0ED1DnRt-8+8YIsIYvVejCIo0TLNR4xBh10w1G;ZFn9xkQmCg-kZ#Db^*WxsdsiS!Gf1Hl!O+B_fQnVtia%TTb#<Fp@qQ<sGOqbOi(L;Wo=QsVrFwcMY#226`?ZVw%$FRFymeV5p+%Jdy$JcUvct0JEuL5tr0Wd=xJp'))
 choices=raw[144:350];modes=raw[350:]
 for i in range(0,144,9):
  c,*p=[bin(x)[3:]for x in raw[i:i+9]]
  signs=c+''.join(p);n=len(signs)
  order=sorted(range(n),key=signs.__getitem__)
  w.append((c,p,order,[0]*n,[(j,j,5000)for j in range(n)]))
 need(extra==45 and len(w)==103,'witness counts')
 need(len(choices)==2*len(w) and len(modes)==(len(w)+3)//4,'selection length')
 seen={};mult=[]
 for i,(c,p,*_) in enumerate(w):
  bits=int.from_bytes(choices[2*i:2*i+2],'little');mult.append(bits.bit_count())
  for j,(d,q) in enumerate(((c,p),(c[::-1],p[1::-1]+p[6:8]+p[4:6]+p[2:4]))):
   for f,g,h in product((0,1),repeat=3):
    if not bits>>(8*j+4*f+2*g+h)&1:continue
    v=q[:2]+[q[2+f],q[3-f],q[4+g],q[5-g],q[6+h],q[7-h]]
    x,y=masks(v);local=seen.setdefault(d,[])
    need(all(x&b or y&a for a,b in local),'disjointness');local.append((x,y))
 C=source(L);N=[0,0];s=[0,0]
 for i,(core,p,perm,b,entries)in enumerate(w):
  if not mult[i]:continue
  part=int(i>=24)
  need(len(core)==3 and len(p)==8 and all(set(x)<=set('01')and len(x)<=L for x in[core]+p),'prefix shape')
  N[part]+=mult[i]*literal(core,p)
  ii,ss=coords(core,p);n=len(ii);need(sorted(perm)==list(range(n)),'permutation')
  ii=[ii[j]for j in perm];sp=[ss[j]for j in perm];cp=[[C[x][y]for y in ii]for x in ii];m=[[0]*n for _ in range(n)]
  for a,k,v in entries:
   need(0<=k<=a<n and type(v)is int and v>0 and m[a][k]==0,'sparse entry');m[a][k]=v
  from math import pi,sqrt
  K,det=inverse(cp)
  P=[[float(v)*sp[j]*sp[k]for k,v in enumerate(row)]for j,row in enumerate(K)]
  alpha=sqrt(2/pi)
  scale=1-alpha*alpha
  L1=[[v/10000 for v in row]for row in m]
  b1=[v/10000 for v in b]
  mean=[v+alpha*sum(row)for v,row in zip(b1,L1)]
  g=[sum(v*u for v,u in zip(row,mean))+sp[j]*float(T*sum(K[j]))for j,row in enumerate(P)]
  PL=[[sum(a*b for a,b in zip(row,col))for row in P]for col in zip(*L1)]
  active=[tuple(k for k in range(j+1)if i>=42 or m[j][k])for j in range(n)]
  mode=(modes[i//4]>>(2*(i%4)))&3
  for _ in range((8,16,32,64)[mode]):
   for j,row in enumerate(P):
    diag=row[j]
    for k in active[j]:
     v=L1[j][k]
     column=PL[k]
     t=alpha*g[j]+scale*column[j]
     if k==j:
      z=t-diag*v
      u=2/(sqrt(z*z+4*diag)+z)
     else:
      u=max(0,v-t/diag)
     L1[j][k]=u
     delta=u-v
     if delta:
      for l,entry in enumerate(row):
       change=delta*entry
       g[l]+=alpha*change
       column[l]+=change
    u=max(0,b1[j]-g[j]/diag)
    if u!=b1[j]:
     delta=u-b1[j]
     for l,entry in enumerate(row):g[l]+=delta*entry
     b1[j]=u
  m=[[round(10000*v)for v in row]for row in L1]
  b=[round(10000*v)for v in b1]
  v=lower_shift(sp,m,b,T,K,det,mode<2);s[part]+=mult[i]*(v.numerator*10**15//v.denominator)
 return (*map(lambda v:F(v,10**15),s),*N)
def semantic(part,cap_numerator):
 from bisect import bisect_left,bisect_right
 from collections import defaultdict
 from itertools import combinations,product
 from math import lcm
 S=1<<74
 def ceil(x,y):
  return-((-x)//y)
 Q=1<<80
 X_DEN=1<<75
 def ln_interval(num,den):
  a,b=num-den,num+den
  aa,bb=a*a,b*b
  ax,bx=a,b
  lower=0
  upper=0
  for j in range(1,24,2):
   q,r=divmod(2*Q*ax,j*bx)
   lower+=q
   upper+=q+bool(r)
   ax*=aa
   bx*=bb
  return lower,upper+ceil(2*Q*ax*bb,25*bx*(bb-aa))
 ln2_lo,ln2_hi=ln_interval(2,1)

 inv_ln2_lo=(Q*Q)//ln2_hi
 inv_ln2_hi=ceil(Q*Q,ln2_lo)
 @lru_cache(maxsize=None)
 def phi_units(num):
  if num==0:
   return 0,0,0,0
  need(0<num<=X_DEN,'entropy argument')
  shift=num.bit_length()-1
  tz=(num&-num).bit_length()-1
  ln_lo,ln_hi=ln_interval(num>>tz,1<<(shift-tz))
  e=(shift-75)*Q
  log_lo=e+(Q*ln_lo)//ln2_hi
  log_hi=e+ceil(Q*ln_hi,ln2_lo)
  return(-S*num*log_hi//(Q*X_DEN),
  ceil(-S*num*log_lo,Q*X_DEN),
  S*(-log_hi-inv_ln2_hi)//Q,
  ceil(S*(-log_lo-inv_ln2_lo),Q))
 need(7**1024<2**(2048+827) and 7**1024>3**1024*2**1251,'short cover logarithms')
 need(part in(0,1),'entropy phase')
 PART_ZERO={(0,0),(0,2),(1,0),(1,2),(2,0)}
 split_pairs={}
 mark_cells={}
 @lru_cache(maxsize=None)
 def binary_units(num):
  a,b,c,d=phi_units(num)
  p,q,r,s=phi_units(X_DEN-num)
  return a+p,b+q,c-s,d-r
 @lru_cache(maxsize=None)
 def entropy_support(masses,paired):
  units=binary_units if paired else phi_units
  lo,hi=min(masses),max(masses)
  if lo==hi:
   lower,upper,*_=units(2*lo)
   size=len(masses)
   return(upper,)*size
  origin=max(1,min(X_DEN-1,(lo+hi+2*sum(masses)//len(masses))//2+(1-2*(paired and lo+hi>X_DEN//2))*(hi-lo)//16))
  _,upper,neg,pos=units(origin)
  tangent=[]
  for x in masses:
   dx=2*x-origin
   tangent.append(upper+ceil(dx*(pos if dx>=0 else neg),1<<75))
  return tuple(tangent)
 def clip_curve(entries):
  cuts,intercepts,slopes=[],[0],[sum(weight for _,weight in entries)]
  for cap,weight in sorted(entries):
   cuts.append(cap)
   intercepts.append(intercepts[-1]+weight*cap)
   slopes.append(slopes[-1]-weight)
  return tuple(cuts),tuple(intercepts),tuple(slopes)
 def grouped_clips(terms):
  groups=defaultdict(lambda:([],[]))
  for index,weight,cap in terms:
   groups[index][weight<0].append((cap,weight))
  return[(index,*map(clip_curve,entries))for index,entries in groups.items()]
 @lru_cache(maxsize=12000)
 def clip_value(masses,negative):
  whole=1<<74
  center_twice=min(masses)+max(masses)
  folded_center=min(center_twice,2*whole-center_twice)
  cuts,intercepts,slopes=negative
  j=bisect_left(cuts,(folded_center+1)//2)
  whole=whole if center_twice>whole else 0
  c,k=intercepts[j]+slopes[j]*whole,slopes[j]*(1 if not whole else -1)
  return tuple(c+k*mass for mass in masses)
 def affine_blend(a,b):
  lo,ld,hi,hd=0,1,1,1
  for x,y in zip(a,b):
   if x<=0:
    if y<=0:return False
    d=y-x
    if -x*ld>lo*d:lo,ld=-x,d
   elif y<=0:
    d=x-y
    if x*hd<hi*d:hi,hd=x,d
  return lo*hd<hi*ld
 def clip_blend(vertices,lower,biases):
  for i,(cuts,ints,slopes) in biases:
   a=tuple(v[i]for v in vertices)
   low,high=min(a),max(a)
   if low+high>S:
    a=tuple(S-p for p in a)
    low,high=S-high,S-low
   j=bisect_left(cuts,(low+high+1)//2)
   for k in (j-1,j+1):
    if not 0<=k<=len(cuts) or not low<cuts[min(j,k)]<high:continue
    c,d=ints[k]-ints[j],slopes[k]-slopes[j]
    alt=tuple(v+c+d*x for v,x in zip(lower,a))
    if affine_blend(lower,alt):return True
  return False
 def prove_simplex(linear,constant,terms,biases=(),symmetric=False,region=-1,interval=(0,8),signed=(),credit=(0,False,F(0)),marked_rate=F(0),marked_sides=0,fixed=(),lanes=()):
  dim=len(linear)
  grouped=defaultdict(F)
  for key,weight,*cap in biases:
   grouped[min(key,tuple(4-x for x in key)),cap[0]if cap else 32]+=weight
  biases=[(key,weight,cap)for(key,cap),weight in grouped.items()if weight]
  bonus_count,deep_bonus,coupon=credit
  common=lcm(constant.denominator,coupon.denominator,marked_rate.denominator,*(x.denominator for x in linear),
  *(x.denominator for row in signed for x in row),
  *(x.denominator for x in terms.values()),*(x.denominator for _,x,_ in biases))
  c=S*int(constant*common)
  line=[int(x*common)for x in linear]
  keys=tuple(dict.fromkeys((*terms,*(k for k,_,_ in biases))))
  first=dim+1+len(signed)
  indices={k:first+i for i,k in enumerate(keys)}
  paired=[]
  for key in tuple(terms):
   other=tuple(4-x for x in key)
   if key<other and terms[key]*terms.get(other,0)>0:
    u,v=terms[key],terms[other]
    weight=min(u,v)if u>0 else max(u,v)
    terms[key]-=weight
    terms[other]-=weight
    paired.append((indices[key],int(weight*common),True))
  terms=paired+[(indices[k],int(v*common),False)for k,v in terms.items()if v]
  biases=grouped_clips((indices[k],int(v*common),cap<<68)for k,v,cap in biases)
  positive=[(i,k,binary_units if p else phi_units)for i,k,p in terms if k>0]
  terms=[(i,k,p)for i,k,p in terms if k<0]
  positive_clips=[(i,p)for i,p,n in biases if p[0]]
  biases=[(i,n)for i,p,n in biases if n[0]]
  def vertex_credit(v):
   a=sum(k*units(2*v[i])[0]for i,k,units in positive)
   for i,(cuts,cs,ks)in positive_clips:
    q=min(v[i],S-v[i])
    j=bisect_right(cuts,q)
    a+=cs[j]+ks[j]*q
   return a
  n=1<<72
  signed=[tuple(int(x*common)for x in row)for row in signed]
  vertices=tuple(tuple(n*int(i==j)for i in range(dim))+(n*line[j],)
  +tuple(n*row[j]for row in signed)+tuple(int(n*k[j])for k in keys)for j in range(dim))
  unit=int(common*coupon)
  munit=int(common*marked_rate)
  marks=mark_cells.setdefault((dim,symmetric,region,interval,fixed),{}) if munit else None
  def linear_lower(v):
   signs=v[dim+1:first]
   if munit:
    x,y,z=v[1:4]
    (a,u),(b,beta),(f,h),(g,k)=deals
    a=a*(x+z)+u*z;b=b*(x+z)+beta*x
    f=f*(y+z)+h*z;g=g*(y+z)+k*y
    if marked_sides==1:a=b=0
    corr=(a+f,b+f,a+g,b+g)
    signs=tuple(s+munit*corr[i//(len(signs)//4)]for i,s in enumerate(signs))
   if fixed:signs=tuple(signs[i]for i in lanes)
   if bonus_count:
    z=v[3]
    sides=v[1:1+bonus_count]
    pos=unit*sum(min(z,2*x)for x in sides)
    neg=0 if deep_bonus else unit*sum(min(2*z,x)for x in sides)
    lower=min(min(signs[::2])+pos,min(signs[1::2])+neg)
   else:
    lower=min(signs)
   return c+((v[dim]+lower)<<2)
  if symmetric:
   mid=tuple((x+y)//2 for x,y in zip(vertices[1],vertices[2]))
   vertices=(vertices[0],mid,vertices[2],vertices[3])
  pairs=tuple(combinations(range(dim),2))
  splits=split_pairs.setdefault((dim,symmetric,region,interval,fixed),{})
  pending=[(vertices,int(symmetric),1)]
  if interval!=(0,8)and dim==2:
   ends=tuple(tuple((q*x+(8-q)*y)//8 for x,y in zip(*vertices))for q in interval)
   pending=[(ends,3,1)]
  if region>=0:
   def midpoint(i,j):
    return tuple((a+b)//2 for a,b in zip(vertices[i],vertices[j],strict=True))
   if region>=5:
    if region==5:
     base=(midpoint(0,1),midpoint(0,2),midpoint(1,2))
    else:
     corner=region-6
     base=(vertices[corner],*(midpoint(corner,j)for j in range(3)if j!=corner))
    apex=vertices[3]
    low,high=interval
    if interval==(0,8):
     pending=[((*base,apex),1,1)]
    else:
     def slice_at(k):
      return tuple(tuple(((8-k)*x+k*y)//8 for x,y in zip(a,apex))for a in base)
     lo,hi=slice_at(low),slice_at(high)
     pending=[((lo[0],lo[1],lo[2],hi[2]),4,4)]
     if high!=8:
      pending.extend((((lo[0],lo[1],hi[1],hi[2]),4,5),((lo[0],hi[0],hi[1],hi[2]),4,6)))
   elif region:
    corner=region-1
    part=(vertices[corner],*(midpoint(corner,j)for j in range(4)if j!=corner))
    pending=[(part,1,1)]
   else:
    left,right=midpoint(0,1),midpoint(2,3)
    cycle=[midpoint(i,j)for i,j in((0,2),(0,3),(1,3),(1,2))]
    pending=[((left,right,cycle[i],cycle[(i+1)%4]),1,4+i)for i in range(4)]
  if fixed:
   q=1+2*fixed[0]
   div=4
   if dim==2:
    rows=((q,4-q),)
   elif len(fixed)==1:
    rows=((4-q,q,0,0),(4-q,0,0,q),(0,q,4-q,0),(0,0,4-q,q))
   else:
    r=1+2*fixed[1]
    rows=(((4-q)*(4-r),q*(4-r),(4-q)*r,q*r),)
    div=16
   vs=tuple(tuple(sum(w*a for w,a in zip(row,col))//div
                  for col in zip(*vertices))for row in rows)
   if len(fixed)==1 and dim==4:
    a,b,d,e=vs
    pending=[((a,b,e),2,2),((a,d,e),2,3)]
    pairs=((0,1),(0,2),(1,2))
   else:
    pending=[(vs,2,1)]
    pairs=tuple(combinations(range(len(vs)),2))
  def with_lower(v):
   p=vertex_credit(v)
   return (*v,[None,p,0] if munit else p+linear_lower(v))
  def cached_lower(v):
   x=v[-1]
   if x[0]!=deals:x[0],x[2]=deals,x[1]+linear_lower(v)
   return x[2]
  lower=cached_lower if munit else (lambda v:v[-1])
  pending=[(tuple(map(with_lower,vs)),d,k)for vs,d,k in pending]
  checked=0
  while pending:
   vertices,depth,shape=pending.pop()
   checked+=1
   if munit:
    deals=marks.get(shape)
    if deals is None:
     x,y,z=map(sum,zip(*(v[1:4]for v in vertices)))
     deals=tuple(mark_choice(q,w)for q,w in ((x+z,z),(x+z,x),(y+z,z),(y+z,y)))
     marks[shape]=deals
   if len(vertices)==4:
    a,b,d,e=vertices
    w,x,y,z=map(lower,vertices)
    for i,k,paired in terms:
     support=entropy_support((a[i],b[i],d[i],e[i]),paired)
     h0,h1,h2,h3=support
     w+=k*h0;x+=k*h1;y+=k*h2;z+=k*h3
    for i,neg in biases:
     h0,h1,h2,h3=clip_value((a[i],b[i],d[i],e[i]),neg)
     w+=h0;x+=h1;y+=h2;z+=h3
    if min(w,x,y,z)>0:continue
    if depth>=12 and clip_blend(vertices,(w,x,y,z),biases):continue
   else:
    v=list(map(lower,vertices))
    for i,k,paired in terms:
     support=entropy_support(tuple(p[i]for p in vertices),paired)
     v=[w+k*h for h,w in zip(support,v)]
    for i,neg in biases:
     v=[w+(h)for h,w in zip(clip_value(tuple(p[i]for p in vertices),neg),v)]
    if min(v)>0:continue
    if depth>=12 and clip_blend(vertices,v,biases):continue
   if depth>=70 or not pairs:
    raise ValueError('unproved entropy simplex')
   split=splits.get(shape)
   if split is None:
    def distance(pair):
     p,q=(vertices[i]for i in pair)
     x,y=p[0]-q[0],p[1]-q[1]
     if dim==2:return x*x+y*y
     z,w=p[2]-q[2],p[3]-q[3]
     return x*x+y*y+z*z+2*w*w+(y+w)**2+(z+w)**2
    split=max(pairs,key=distance)
    splits[shape]=split
   a,b=split
   p,q=vertices[a],vertices[b]
   midpoint=with_lower(tuple((x+y)>>1 for x,y in zip(p[:-1],q[:-1])))
   for branch,j in enumerate((a,b)):
    part=list(vertices)
    part[j]=midpoint
    pending.append((part,depth+1,2*shape+branch))
  return checked
 def add(terms,key,weight):
  terms[tuple(key)]+=weight
 def subset(mask,dim=4):
  return tuple(4*int(i in mask)for i in range(dim))
 def hb(terms,key,weight):
  add(terms,key,weight)
  add(terms,(4-i for i in key),weight)
 def case(eta,scores,b,o,j,t,branch,marked,region,interval,pair,fixed):
  beta,_,theta_new,_,kappa,*tail=scores
  xis,gammas=tail[:3],tail[3:6]
  deep_counts=(tail[8],tail[46])
  deep_biases=(tail[9],tail[47])
  marked_weight,marked_bias=scores[53:55]
  reserve=tail[-1]
  horizon=o-2 if o>=4 else int(o==2)
  out_horizon=min(horizon,3)
  deep_out=horizon>=4
  deep_in=b==1 and j==1 and horizon>=3
  if o>=4:
   o=2
  in_horizon=min(out_horizon+1,3)if b==1 and j==1 else 0
  a=(F(0),F(1),F(1),F(1,2))[o]
  kind=(0,1+int(j==1),3)[b]
  cz=1-eta[o]
  constant=-beta*j-reserve-scores[11]*(t-int(b==0 and o==3))
  constant-=sum(xi*(b*int(kind==i)-int(o==i))for i,xi in enumerate(xis,1))
  constant+=six_count*(deep_out-deep_in)
  if in_horizon>1:
   constant-=deep_counts[in_horizon-2]
  if out_horizon>1:
   constant+=deep_counts[out_horizon-2]
  eligible=b==2 and t
  constant-=marked_weight*(eligible-marked)
  if fixed:constant-=len(fixed)*rank_rates[kind-1]
  if j==2 and o:constant+=rank_rates[o-1]
  terms=defaultdict(F)
  biases=[]
  if j==0:
   cu,cv=eta[kind]if b else F(1),eta[kind]if b==2 else F(1)
   constant+=cz+cu+cv
   line=[F(0)]*4
   az,au,av=subset([3]),subset([1,3]),subset([2,3])
   L0,L=(F(1),az)if b==0 else(F(0),au)if b==1 else(F(0),(0,0,0,0))
   wu,wv,wz=1+int(branch==0)-cu,1+int(branch==0)-cv,-cz-int(branch==1)
   for i in range(4):
    add(terms,subset([i]),-1-int(branch==0)+int(branch==1))
   if pair and out_horizon==1:
    constant-=kappa*F(827,1024)
    line[3]+=kappa*F(1251,2048)
    hb(terms,(0,0,0,2),-kappa)
   elif pair:
    slope=F(-19,64) if out_horizon==2 else -1
    constant-=kappa
    line[3]-=kappa*slope
   elif region>=0:
    fraction=kappa/2 if marked else kappa
    for i in range(4):
     add(terms,subset([i]),-fraction)
    if region>5:
     corner=region-6
     for mask,weight in(([corner],1),([i for i in range(3)if i!=corner],1),([0,1,2],-1)):
      add(terms,subset(mask),fraction*weight)
    elif region==5:
     constant+=fraction
     line[3]-=fraction
    elif region:
     hb(terms,subset([region-1]),fraction)
    else:
     constant+=fraction
   if b:
    for mu,corner in((au,1),(av,2))[:b]:
     for mask,weight in((az,1),(subset([corner]),1),(mu,-1)):
      add(terms,mask,-kappa*a*weight/b)
     biases.append((mu,-gammas[kind-1]))
   for mask,weight in((au,wu),(av,wv),(az,wz)):
    hb(terms,mask,weight)
   if eligible:
    biases.extend((field,-marked_bias)for field in (au,av)[:t])
    line[1]-=kappa/2*(t==2)
    line[2]-=kappa/2
    line[3]-=kappa*t/2
  elif j==1:
   w=eta[kind]if b else F(1)
   az=(2,0)
   L0,L=(F(0),(4,0))if b else(F(1),az)
   line=[F(0),F(0)]
   constant+=cz+w
   h_weight=-w
   if b:
    line[0]+=-kappa*a+theta_new/2+(kappa*((F(9,20)if deep_out else F(27,64))if out_horizon>=3 else F(3,10)) if out_horizon>=2 else 0)
    constant-=theta_new/2
    biases.append(((4,0),-gammas[kind-1]))
    if o==2:
     chain=theta_new*(1-F(1,2**out_horizon))
     constant+=chain/2
     line[0]-=chain/2
   elif pair and out_horizon==1:
    constant-=kappa*F(827,1024)
    line[0]+=kappa*F(1251,4096)
    hb(terms,(1,0),-kappa)
   elif pair:
    constant-=kappa
    line[0]-=kappa*(F(-19,128) if out_horizon==2 else F(-1,2))
   elif o in(1,2):
    weight=kappa
    constant-=weight
    h_weight-=kappa
    add(terms,az,weight)
    add(terms,(0,4),weight)
    add(terms,(2,4),-weight)
   elif o:
    fraction=kappa/2
    constant-=fraction
    h_weight-=fraction
    for field,weight in((az,1),((0,4),1),((2,4),-1)):
     add(terms,field,weight*fraction)
   else:
    h_weight-=kappa
   hb(terms,az,-cz)
   hb(terms,(4,0),h_weight)
  else:
   az=(1,)
   L0,L=F(5,4),(0,)
   line=[F(0)]
   cost=F(5,8)if marked else F(5,4)if o in(1,2)else 1+a/2
   constant+=cz-kappa*cost
   if o==2:
    constant+=kappa*(F(1,20),F(83,256),F(1,2))[out_horizon-1]
   hb(terms,az,-cz)
  if marked:
   biases.append((az,marked_bias))
  if o:
   biases.append((az,gammas[o-1]))
  if deep_in:biases.append(((4,0),-six_bias))
  if deep_out:biases.append((az,six_bias))
  if in_horizon>1:
   biases.append(((4,0),-deep_biases[in_horizon-2]))
  if out_horizon>1:
   biases.append((az,deep_biases[out_horizon-2]))
  for k,cap in enumerate((6,9,12,15,18,21,24,27,30)):
   credits=tail[10+4*k:14+4*k]
   for field in((au,av)[:b]if b and j==0 else((4,0),)*bool(b)):
    biases.append((field,-credits[kind-1],cap))
    if in_horizon>1:
     biases.append((field,-credits[3],cap))
   if o:
    biases.append((az,credits[o-1],cap))
   if out_horizon>1:
    biases.append((az,credits[3],cap))
  coeff=-theta_new+(theta_new/2 if o==2 else 0)
  if out_horizon>1:
   coeff+=theta_new*(F(1,2)-F(1,2**out_horizon))
  constant+=theta_new*j+coeff*L0
  for i,weight in enumerate(L):
   line[i]+=coeff*F(weight,4)
  signed=[]
  lanes=[]
  flag_fields=(au,av)[:b]if j==0 else ((4,0),)*b
  incoming=product((0,1),repeat=b)
  for flags in incoming:
   for sign in range(2 if o else 1):
    extra=[]
    for x in range(len(line)):
     z=F(az[x],4)
     v=F(0)
     for i,field in enumerate(flag_fields):
      e=flags[i];q=F(field[x],4)
      c,u,w=signed_rates[3*kind-3:3*kind]
      v-=c*e+u*q+w*(1-q if e else q)
     if o:
      c,u,w=signed_rates[3*o-3:3*o]
      v+=c*sign+u*(1-z if sign else z)+w*z
     if j==0 and b:
      chain=theta_new*(1-F(1,2**out_horizon))
      if b==1:
       e,=flags
       v+=theta_new*(int(x in (0,1))if e else 2*int(x==1))
       v+=chain*(1+(x==3)+(x==(2 if e else 3))-int(x in (1,3)))
      else:
       e,f=flags
       v+=theta_new*(1+max(e,f),2-e,2-f,0)[x]
       v+=chain*(1+min(e,f),1+f,1+e,4-e-f)[x]
     if sign and not b and out_horizon>=2 and (pair or j==2):
      v+=kappa*(F(1,2)-F(83,64)*z if out_horizon==2 else F(4,5)-F(41,20)*z)
     if out_horizon>=3:
      if j==0 and b and not sign:
       v-=kappa*z*(F(9,20)if deep_out else F(3,10))
      elif not b and (pair or j==2):
       if deep_out:v-=kappa*(F(29,40)-5*z/8 if sign else 49*z/40-F(1,20))
       else:v-=kappa*(1-z if sign else z)*F(3,10)
     extra.append(v)
    if flags[:len(fixed)]==fixed:lanes.append(len(signed))
    signed.append(extra)
  count=b if j==0 and out_horizon>=2 else 0
  return prove_simplex(line,constant,terms,biases=biases,symmetric=j==0 and b!=1 and t!=1 and region<0 and not fixed,
                        region=region,interval=interval,signed=signed,
                        credit=(count,out_horizon>=3,kappa/(2*count)if count else F(0)),marked_rate=kappa/512 if eligible else F(0),marked_sides=eligible,fixed=fixed,lanes=lanes)
 def prove_combined(eta,scores):
  need(len(eta)==4 and eta[0]==0 and all(-2<=x<=2 for x in eta),'signed carrier coefficients')
  need(len(scores)==57 and min(scores[:5])>=0 and scores[-1]>0 and scores[1]==scores[3]==0 and scores[-2]==scores[4],'dual coefficients')
  need(scores[11]>=0 and scores[12]==0,'dominated flag counts')
  total=0
  for b,o,j,t in product(range(3),range(7),range(3),range(3)):
   if not(j==0 or(j==1 and b<2)or(j==2 and b==0))or(b!=2 and t):
    continue
   if((b,o)in PART_ZERO and (b,o,t)!=(2,0,1))!=(part==0):
    continue
   for branch in range(2 if j==0 else 1):
    for marked in (int(b==0 and o==3),):
     regions=(-1,)
     if b==0 and j==0:
      if o==0:
       regions=range(5)
      elif o:
       regions=range(5,9)
     for region in regions:
      intervals=(((0,8),0),)
      if b==0 and o in(2,4,5,6)and j<2:
       lo,hi=(3,6)if j else(1,3)
       if o==2:lo,hi=(0,6)if j else(1,4)
       intervals=(((0,lo),0),((lo,hi),1),((hi,8),0))
       if not lo:intervals=intervals[1:]
      for interval,pair in intervals:
       count=(t if b==2 else b)
       for r in range(count+1):
        for fixed in product((0,1),repeat=r):
         total+=case(eta,scores,b,o,j,t,branch,marked,region,interval,pair,fixed)
  return total
 mrates=((82,-595),(56,-313),(29,-136),(0,0),(-33,114),(-68,217),(-107,312),(-150,405))
 need(all(F(16-i,12)**256>=F(2)**c and F(3*i,16-i)**256>=F(2)**s
          for i,(c,s)in enumerate(mrates,1)),'marked resolving incidence weights')
 edges=[(a-b,v-u)for (a,u),(b,v)in zip(mrates,mrates[1:])]
 need(all(a*d<b*c for (a,c),(b,d)in zip(edges,edges[1:])),'increasing marked breakpoints')
 def mark_choice(q,w):
  lo,hi=0,len(edges)
  while lo<hi:
   m=(lo+hi)//2
   a,b=edges[m]
   if w*b>q*a:lo=m+1
   else:hi=m
  return mrates[lo]
 d=100000000
 eta=[F(x,d)for x in (0, -151204075, 76762744, -32467165)]
 scores=[F(x,d)for x in (5044485, 0, 1882357, 0, 8500547, -249304014, 65013973, -135420179, -63072098, 178599653, 16140932, 1, 0, -105994789, -314371832, 392292400, -244875214, 240607544, 399840000, 244724039, -256185736, 269160000, 400000000, 237284506, -29272629, -155033334, 287121854, 178811090, 137809603, 289740058, -186964356, 27437251, -21396865, 29812620, 7051392, 60837583, -37063264, 507786, 7760604, 81951847, 12988523, 29977020, -24333338, -14749184, -45435133, 27962657, -19657669, 203438572, -127786300, 25251487, 346869209, -109273018, -303156942, -6486335, 9530313, 8500547, 1)]
 signed_rates=[F(x,d)for x in (-4167635, 4312667, -36707228, -65352, 130704, -39597545, -4558977, 9938351, -27972837)]
 rank_rates=[F(x,d)for x in (-243276, 364757, 1363368)]
 six_count,six_bias=F(46950,d),F(-134998,d)
 checks=prove_combined(eta,scores)
 saving=sum(scores[i]for i in(0,3,4,56))
 cap=F(cap_numerator,10**20)
 coefficient=1+1/(2*cap)+saving/3
 return{'checks':checks,'local_reserve':str(scores[-1]),'saving':str(saving),
 'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
if __name__=='__main__':print(json.dumps(compute(),sort_keys=True))
