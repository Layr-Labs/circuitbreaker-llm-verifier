import sys
from pathlib import Path
_ROOT="/snapshot/files" if Path("/snapshot/files").exists() else str(Path(__file__).resolve().parent)
if _ROOT not in sys.path:sys.path.insert(0,_ROOT)
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,comb,prod,lcm,factorial,sumprod,gcd
from itertools import product,zip_longest
from ast import literal_eval
from bz2 import decompress as unpack
from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
from base64 import b85decode
from zlib import decompress as inflate
def unpack_literal(text):return literal_eval(unpack(b85decode(text)).decode("ascii"))
S=2**72
def need(c,m=0):
 if not c:raise ValueError(m)
def up(p,q):return-((-p)//q)
def ratio(p,q):p<<=72;return p//q,-((-p)//q)
def iv(x):
 if type(x)not in(F,int):x=F(x)
 return ratio(x.numerator,x.denominator)
def add(x,y):return x[0]+y[0],x[1]+y[1]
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
def sqrtf(x):need(x>0);p=isqrt(x.numerator*S*S//x.denominator);return F(p,S),F(p+1,S)
def machin():
 def at(x):l=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(16));return l,l+x**33/33
 x,y=at(F(1,5));t,u=at(F(1,239));return 16*x-4*u,16*y-4*t
PI=machin();mu=(iv(sqrtf(2/PI[1])[0])[0],iv(sqrtf(2/PI[0])[1])[1])
mu2=mul(mu,mu)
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
 D=lcm(*(f.denominator for row in C for f in row));B=[[f.numerator*(D//f.denominator)for f in row]for row in C];need(B==list(map(list,zip(*B))));f=[1]*n
 for i,r in enumerate(B):
  u,e=gcd(*r),r[i]
  while u%57==e%3249==0:u//=57;e//=3249;f[i]*=57
  if f[i]>1:
   for j,x in enumerate(r):B[j][i]=r[j]=x//f[i]
   r[i]=e
 J=[[1]];det=B[0][0];need(det>0)
 for k in range(1,n):
  row=B[k][:k];v=[sumprod(r,row)for r in J];nxt=B[k][k]*det-sumprod(row,v);need(nxt>0)
  for i in range(k):
   for j in range(i,k):J[i][j]=J[j][i]=(nxt*J[i][j]+v[i]*v[j])//det
  for r,b in zip(J,v):r.append(-b)
  J.append([-b for b in v]+[det]);det=nxt
 need(all(sumprod(B[i],col)==det*(i==j)for j,col in enumerate(zip(*J))for i in range(n)));J=[[F(D*x,det*u*v)for x,v in zip(r,f)]for r,u in zip(J,f)];return J,F(det*prod(f)**2,D**n)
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
  need(all(sum(w.startswith(x)for x in st)==int(f(msg(w)))for w in words));return sorted(st)
 m,h,z=[prefix(f)for f in(lambda x:x==-1,lambda x:x<=0,lambda x:x==0)];su={}
 for p,q in list(product(m,h))+list(product(z,m)):
  for c in m:k=(*sorted((p,q)),c);su[k]=su.get(k,0)+1
 need(all((msg(w)!=-1 or(w[0]=='0' and('0' in w[1:3])))and(msg(w)>0 or '0' in w[:2])for w in words));return su
def lower(pattern,sc,root_sign=1):
 coord=coords(pattern);K,det=precision(coord);sign=[root_sign]+[int(b)*2-1 for w in pattern for b in w]
 if not sc:return lower_motif(K,det,sign,[6000]*len(sign),8)
 return lower_signed(K,det,sign,sc)
def propose_triangle(K,sign,scales,rounds=32,lin=0):
 from math import sqrt;n=len(scales);mean=sqrt(2/float(sum(PI)/2));variance=1-mean*mean;precision=[[float(K[i][j])*sign[i]*sign[j]for j in range(n)]for i in range(n)];baseline=[scales[i]/10000 for i in range(n)];transform=[[baseline[i]if i==j else 0.0 for j in range(n)]for i in range(n)]
 cols=list(zip(*precision));diag=[precision[i][i]for i in range(n)];prodT=[[c*baseline[j]for c in cols[j]]for j in range(n)];sums=[sum(c)for c in zip(*prodT)];offset=[0.0]*n;offset_trace=lin or[float(T)*sum(a*b for a,b in zip(row,sign))for row in precision];mm=mean*mean
 for _ in range(rounds):
  for i,row in enumerate(transform):
   d=diag[i];col=cols[i];oti=offset_trace[i];c0=mm*sums[i]+mean*oti
   for j in range(i+1):
    old=row[j];bias=variance*prodT[j][i]+c0-d*old;new=2/(sqrt(bias*bias+4*d)+bias)if i==j else-bias/d if bias<0 else 0;change=new-old;row[j]=new
    if change:prodT[j]=[x+c*change for x,c in zip(prodT[j],col)];sums=[x+c*change for x,c in zip(sums,col)];c0=mm*sums[i]+mean*oti
   old=offset[i];bias=oti+mean*sums[i]-d*old;offset[i]=-bias/d if bias<0 else 0;change=offset[i]-old
   if change:offset_trace=[x+c*change for x,c in zip(offset_trace,col)]
 return[max(0,round(10000*x))for x in offset],[[max(int(i==j),round(10000*x))for j,x in enumerate(row)]for i,row in enumerate(transform)]
def precision_int(K):den=lcm(*(v.denominator for row in K for v in row));return den,[[v.numerator*(den//v.denominator)for v in row]for row in K]
def tilted_products(K,sign,shift,mat,threshold,centered=True,U=10000):
 n=len(K);need(len(shift)==len(mat)==n and min(shift)>=0);need(all(len(row)==n and row[i]>0 and min(row)>=0 and not any(row[i+1:])for i,row in enumerate(mat)));den,J=precision_int(K);origin=2*U*threshold;need(origin.denominator==1)
 z=[int(origin)+2*a*b for a,b in zip(sign,shift)];columns=[[(i,sign[i]*mat[i][j])for i in range(n)if mat[i][j]]for j in range(n)];JU=[[sum(row[i]*v for i,v in col)for col in columns]for row in J];gram=[[sum(v*JU[k][j]for k,v in col)for j in range(n)]for col in columns];linear=[sumprod(z,col)for col in zip(*JU)]
 scale=den*U*U;D=F(sumprod(z,(sumprod(row,z)for row in J)),4*scale);B=[[ratio(int(i==j)*scale-v,2*scale)for j,v in enumerate(row)]for i,row in enumerate(gram)]if centered else();ell=[ratio(-v,2*scale)for v in linear]if centered else();jacobian=F(prod(mat[i][i]for i in range(n)),U**n)
 return B,ell,D,jacobian,gram,linear,scale
@lru_cache(None)
def exp_interval(x):
 shifts=0
 while abs(x)>F(1,2):x/=2;shifts+=1
 a,b=iv(x);lo=hi=S
 for j in range(16,0,-1):v=(a*lo,a*hi,b*lo,b*hi);lo=S+min(v)//(S*j);hi=S+up(max(v),S*j)
 error=up(36*S,35*2**17*factorial(17));lo-=error;hi+=error;need(lo>0)
 for _ in range(shifts):lo=lo*lo//S;hi=up(hi*hi,S)
 return F(lo,S),F(hi,S)
def hermite_expectation(nodes,moments):
 def convolve(u,v):
  out=[0]*(len(u)+len(v)-1)
  for i,a in enumerate(u):
   for j,b in enumerate(v):out[i+j]+=a*b
  return out
 need(len(set(nodes))==len(nodes)and 2*len(nodes)==len(moments));total=F(0)
 for x in nodes:
  l=[F(1)];slope=0
  for y in nodes:
   if x!=y:l=convolve(l,[-y/(x-y),1/(x-y)]);slope+=1/(x-y)
  v=1-2*slope;p=convolve([1-v*x,v],convolve(l,l));a=sum(c*(lo if c>=0 else hi)for c,(lo,hi)in zip(p,moments));lo,hi=exp_interval(x);total+=a*(lo if a>=0 else hi)
 return total
def lower_signed(K,det,sign,sc,transform=None):
 n=len(K);need(len(sc)==n and min(sc)>0)
 if transform is None:
  den,J=precision_int(K);v=[x*j for x,j in zip(sc,sign)];row=list(map(sum,J));t,u=T.numerator,T.denominator;s=den*10**8;B=[[ratio(int(i==j)*s-v[i]*v[j]*J[i][j],2*s)for j in range(n)]for i in range(n)];ell=[ratio(-t*v[i]*row[i],u*den*10000)for i in range(n)];constant=ratio(-t*t*sum(row),2*u*u*den)
  jacobian=F(prod(sc),10000**n);g_=[[u*v[i]*v[j]*J[i][j]for j in range(n)]for i in range(n)];l_=[2*10**4*t*v[i]*row[i]for i in range(n)];c_=s*u
 else:B,ell,D,jacobian,g_,l_,c_=tilted_products(K,sign,*transform,T);constant=iv(-D/2)
 mean=plus([mul(v2,plus(B[i][i]for i in range(n))),mul(mu2,plus(map(plus,B))),mul(mu,plus(ell)),constant]);var,third=centered_moments(g_,l_,c_);low=two_node_lower(F(mean[0],S),var,third)*jacobian/(2**n*sqrtf(det)[1]);return iv(low)[0]
def two_node_lower(mean,var,third):
 from math import sqrt;v=F(sum(var),2*S);k=F(sum(third),2*S);value=F(1)
 if v>0:
  a=float(k/v);b=sqrt(a*a+4*float(v));x=F(round(512*(a-b)),1024);y=F(round(512*(a+b)),1024)
  if x<y:
   def term(a,b):h=b-a;p=1+2/h;w=1-p*(a+2*b);ev=b*b*(1-p*a)+(w*var[w<0]+p*third[p<0])/S;ev/=h*h;return ev*exp_interval(a)[ev<0]
   value=max(value,term(x,y)+term(y,x))
 return exp_interval(mean)[0]*value
def lower_motif(K,det,sign,scales,rounds=32,Z=0,Q=0):order=sorted(range(len(sign)),key=sign.__getitem__);precision=[[K[i][j]for j in order]for i in order];signs=[sign[i]for i in order];widths=[scales[i]for i in order];chart=propose_triangle(precision,signs,widths,rounds);return lower_signed(precision,det,signs,widths,chart)+(Z and stellar(precision,det,signs,chart[1],chart[0],Z,Q)*S//10**35)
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
  need(all(x is not None for x in row));rows.append(row)
 return rows
MN={0:(-4634,-1629,379),1:(-6219,-1943,425),2:(-9891,-2579,599)}
def edge_motif_gain(orthant=0):
 raw=unpack_chart(';7AM&%mM%c0Njis;dz!8UrY<{(8Uels@7e9fefeq^g(r958B&VoxYLqh{LCwHi*tC&*hW7Pgg0nhWDUHeVG2ZNjoetpk^gW*Q3&>B|2bPca;&L3jYyvQgYzEe=AfrB{zi}2qKBlWbx6bC)w(EQQuJZP+4G6BWaxg$)>-SI>hvaou|ypkM>ZRET3yzw?46I0!;uC1`7|RDa%8LN{ev|QVSvzx=18HLd70{GkuLCnq&c`U|gDeBIANx+q%A_q%!WIxtgq0+VD4ms7xE#+2)~r142JMs$>CM94Esu*hXD*rBFc|<EF*%|McRhEK@EQLIJI!-{(1U`pVgUJ=|g|c7NEm^AAsu3g~)1`3ud=UiZ^atVuPr{_7*9_G&J>&Qs2a12T7*=5#)4-Dz*T<X%xM&SM;^+8h|*p$wHgyy7l>r~ye(POjx?{a-SuT<hPV?cgFbE$&xH5<MgABWSV{ogK7dr7orL?&l)sQ$q6czsf40fzoDh8vi===j7}r9Cwr&Lgf<1w8oe5C{LAZaCofVA6)wRViu+POE(&vU_}x}7tYL#?okYr#MI6$e=}JHxaX!mP*0ll2Kz@@;0(cxO3*e{nsv_`k6i~yWLX~^=MEDZw5SeS(*JSpNc_G0d$o||ptrfv>^2?|Y|NF=py{nqLa5oybz~n`Y{MN+F0<sV*?f@J4JzdviOFtmm4RTg8GYBnkmEQ-<k`Z|QkAUYnlzaK-BS);TU1bASIC9T{B~APywN!j7zB|Ue<hMM60%|FBrsBWp$(HiRvvJ%t3Xr%yO)qWr3cB02E1^6%+By!0m+6OHS~b@0A&F~qq*=p{y^+&j9o?Dmk~39Plxr%&g>mbnx6*QBfA@lN?do9*)71dR+1MC5aMmr5J5>Uk2<y&>)&1*$F5@UMycJexE;rIzM*#n#4sAJUoqYsYu}5iF9F@fFd5xfrVE6;%moA-&w@!gO60zX{Zv_pjB{c(hm)q)T3cB|_s?(>rrOimeX~8&v-i*xj0@;aw&D;pn>^OHlfc?&QweBoACvx_SN%v>CE%a<c?=$meLT^nX5+f<!jfal40lB|@vK(b`ceb6!+Jls{c9^u&)nf4xCEU5P8E@oiE22ZIVa~nKlZ4x@?9!Gl?434eDqt6O&YDhDOZmqt90tkOP<x~FxZ443hzG3>qXJjI*CORPsX3<h}7rKY?N+`a3)89A9(Ll8axCe<+B=%BFUUm<|5gVxKBX%m0z!0G@}bg$EJIGRd-zl!w<$XGwOkRj8i+M334$rgtf2tdQA9jddQV|BK~X{gf4RGh6c`ka+Xm+IM4Fb)8QioM2!f7FtK&nc}6>Vqr?vgUc3TJZAvJxx3}8I!gO{b$^t67T75RMScZ7-X9L~kV5KFu2H0&~D9Mms5^N4dUy?QeAXUyRgQb00`af@vmY@qxoq54dT&A~bF-JqVw<j}@{N|#aWGsM8=mMqo(oWiG@uzDfm^1c?bHPI7Q6TuOU_e)UsnKcYTK8!go=y5y#yKg*VzkG%`)`Vyu|AW;P(Iq8Emld8<gFzO8q`Y`A#YK1xVP)J9izBet)%wA)g=LCd(zCLDynD#6GO^R-|fMrhC?6i!jnlg5Oep8m!yy`moF-~4S-Ok`Kgo#z1pdo4bR0r7RY6=Ov(S(Ob$eflq!!F6l*~+>AobkyUOj|u>Z44)d-Tfaxi{(zEHqsZ;V*D#sE^t|2?Y@vw`Ymwz3jTbBV!fa+B<84&^wie`K~i5wiwa_TAo=1M*fn)o!ib&N_>duGa38@2;IU-{pwup-X0Nri~_Xv=?)Nz1DH&#-|5I)bUwOI^^@A$^DNxo%VA=3MW&?fjR|!Y7J#fBovo(cMIqDWc}BBo;ZLxWxG2iW)rt)htG8mgr9EA4}W$VNw`sizR+G>pFN2@o)(MJx6GCjh&t0b!On1qgRhr1Ij%WSTRI*Ex_Bq+%xU!ycJP9!!jCE!1z{@it4(B$H}!_t210uIBwaAmPxv{#f!LCJe>vvHWr-J*Nny{Oq!Zt(ut(C;(GS14Za8@2$DwNM)gOe+RvVKSgs+S3M|kX+p=t?NF_lr$wm6DkT6_%=t$c9sS#@5~@qlM4K~P4Z>4YEU!ClPfy|x4zB8&3XG$BRxG6(tW0{=ZVHta$QwhaI{mrf8Zg1)^ef>dXdZpvO%&ltDA5oY+Bf@Cre?JzOYfZ$qqv1|9QeP=`qg0S00v=mH7*Y5vs2)Cuf@R4f&16}ru`k8a2_2fYPZ3~olO~EW?fjT0R%5GG!H}&&Fq3GsrPJGA5^O^LgN$^Z10Z@v}Et_<<qiVqUfKrZGpsa{%x%V(ReAKCM+auqnCb6{M(_&v7eHw@6MEt0wQ)f^k%Ex;lYRFk4+9;}u3XvjmcKBOq7$@|{LmXnEDFy042##kJ#I^1Zt;XJG(<2^DqKh46jOwpuH2bk7UwLZ_PT*EuRRHy{M{y6FS7h&>rmg3>I;8HpN0jS3E=&(OaMZ|d=DUea#)9*G5-bU@c8`2Tq@B9coAt)sybe$!AquyZNrLL8*``WB49ZO<<w}W>Z3E{4LPQC8cFS3+#mE=MdfE6?y#@3rF1R1{zf>B&lTSgFtJ|{{cNtw03+buz2T~Er5^ISJ?mBlDDv?o$6m9V-NCgYku36OlpLAdXf0cw?1nI^Q&m}xUaEMK~GK<?!$FnZ%xkJKfjr>WNF^Sq?`&mntZ|B$yaJd#pLOP}Z2yyuVtFWW0;KP*%)8fm9Y&Dkj^&M~tbx2Pf){$Cy57=G%?^FV`*?6e~+U0(TpeaG&%Q<lug%^y2@-)(THT!)*rpYRWOk2k%`p(G-I$|a8Ak~OijUZ_ha>ZVNzy`(sUOm49?B8y^-2hvD{Mn=(plxmCk^~1>9?)B%%bj7(jE5*xZwYr(RigLTC*Sf&U19R-sBnArH=>4Yl(zh203+GJh@y<c$7ec(oTWhEdSHNRV|W_}F#Is|Yf-$D|3GuZe^z)iI7oayn|5(68|f0vt-^g>rOD14(LGF-1EAA&ZspCtDAo>H$&kATVkJOWDT!h?b-Yx8+JAhq$~G_HmNpP!GhJHadtVWXf$69%ki#-qfMzBS_E8keGbRb=q6aL>j#mGC&Cb;ydIS)W`f)EbOQVq<4I5w)y%yveBt&Mbvwx2cpfh&#ujk7GC_G?6&%UaI;X(Mz9jdP|v1ca%>6Ii}$)LrrP}2(cF*UUqINKJR!^((kPy5M5+Le<7YVeVoLM=!XCr6$2;z(3dal>yX&2oM<#jXNHOHcShqLWqWR8p9|)b7$IGY@2b)XSMvQ(PO9zJ><R5qVRnJ$e~C?;I07n>b8CdTGvSjDVqjuPy}ILuE9%?gj(*jhsYdL~R|qRnUAPVp*;F&1mmrMmiC<mD;~Y@vlWPm~!jyBd{COVFiP$tu2oUW7-TI&I0&Az-4y|l5oAH+iWX4jT<%kGUMxnweWUNXmtP~8Xu*mQdfE;)`1T3<Ov4lCj?4H>Um_|d_=rwpn}SXHB1Z0kHCPBA<X82n&GR`m?;r-mM;9}^k!eJ=L<^_c*T}pvN}r!ROiDnJyebj(lq}B8mhmtNr8E}*1Mlqrq_(e>uZC)G}ftpHYJnP<<pW%@>h+_{Lju*LcF|hqSw3b^3hP>3L`E#$Y$7F;h*Mm;^%yHJc<Bh9NyZ!No)iQFEU+9;+}JP>4q$Y2l53TuicB6GGa4JM&X*1n$JASSAQ_Y4@0ZVJ8!pk%iv%n#-O9{_w!riyiMg@51T%Tq5NS7+O=8t9Ac^8M+>9DJBkoo-$=Q2i9KVED37Q~Wb$Lxj?2h(a1rN!pL?=s14(|3`#?g`jzscWycxZ1A3RqV>=ptOiDSf;O|0(+Fe)~v98Q}`bl2~gx(D}X(dt1Uc53K4i`HAatsUhbQgWP0z&A~F%h36dT(q9U(1!0CYJq}^DV25>unI|tCx_86AK)H$-DV$f7K#?Ok!8IQ@NFJo_N}_=)`DKkqpYZ`n>f{A!2&dm%QtpM`&0ZXfZ5c{2`xm*j4O1gQ)=QnIMn?(sQ3#vbLJFbQ|<D+@{=K^(Z3grv0Mb3Ka~3vv;Nb7I)01Fl*+_iW9(VvZi#jo_s1%{<S4v4Wu;~xswiJLsozX(09?HGPq>i9#*husDkMPwd3Tlo#vzc`>nE^rW<XXIeh!J|TJ!@9zqENla;mg&kYy|TMzbq^ef_4_3U==qNAN@-4y_9*u`$~HbQP>~KrpPjnfAx{u)dfI(4Eyu5y6{uC%Zyxs=7xN8IL=1*NR<#8YPdaJ5+2}4<Qd_TSe$Zht}Uf8R|gDgUxh6gI(0ce@bQx-eu^c4!9%L(Xw&ah@pm2*!SB7WJ`@c-gKQzK46dz+_8}Ow9TUA_S~oXnh~nKHg%h0X4Klw;!Z2J<31hDbG<&Hy~c8?wOx*GL_ffBthbEYe(0%Mqy#B#_>mO=vr^N+1>!4id)%kkxonh8WnsDf$S>Aw0Io~97BD9L>esyAFKD{UnHxNwYdbT#=*NA@*u9^ZZ&x{z)5iKJiTnp6ivMdF?S%jU')
 witnesses=[];at=0
 while at<len(raw):
  pins=tuple(bin(v)[3:]for v in raw[at:at+6]);mode=raw[at+6];need(min(raw[at:at+6])>0 and 0<=mode<10);at+=7;n=2+sum(map(len,pins));shift=[v*60 for v in raw[at:at+n]];at+=n;mat=[]
  for i in range(n):mat.append([v*60 for v in raw[at:at+i+1]]+[0]*(n-1-i));at+=i+1
  witnesses.append((pins,mode,(shift,mat)))
 need(at==len(raw)and len(witnesses)==120)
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
  for earlier,_,_ in witnesses[:i]:need(any(not(u.startswith(v)or v.startswith(u))for u,v in zip(prefixes,earlier)))
  for x,y,l1,l2,r1,r2 in product(*(incoming(p)for p in prefixes)):
   left=line_bits(x,step(y,1));right=line_bits(step(x,1),y);left_perp,right_perp=line_bits(l1,l2),line_bits(r1,r2);need(step(x,1)+step(y,1)>0 and left==1 and right==2 and matching_bit(left,left_perp)==matching_bit(right,right_perp)==0)
 @lru_cache(None)
 def geometry(lengths):
  x,y,*rays=lengths;n=2+x+y;edges=[(i,i+1,0)for i in range(n-1)]
  for j,length in enumerate(rays):
   endpoint=x+j//2;previous=endpoint
   for _ in range(length):edges.append((previous,n,1+j//2));previous=n;n+=1
  return inverse(marked_gram(n,edges))
 def lower(pattern,mode,transform,o=0,ix=0):
  x,y,*rays=pattern;lengths=tuple(map(len,pattern));shape=list(lengths);j=2+len(x)+len(y);indices=list(range(j))
  for i in(2,4):
   a,b=shape[i:i+2];r=range(j,j+a+b);j+=a+b
   if a>b:shape[i:i+2]=(b,a);r=(*r[b:],*r[:b])
   indices.extend(r)
  K,det=geometry(tuple(shape));sign=[2*int(b)-1 for b in x[::-1]+'11'+y+''.join(rays)];n=len(sign);dist=[*range(len(x),0,-1),0,0]
  for length in lengths[1:]:dist.extend(range(1,length+1))
  def key(i):s,d=sign[i],dist[i];return((s,),(-s,),(s,-d),(s,d),(d,s),(-d,s),(-s,-d),(-s,d),(s,-i),(-s,-i))[mode]
  order=sorted(range(n),key=key);ids=[indices[i]for i in order];precision=[[K[i][j]for j in ids]for i in ids];s=[sign[i]for i in order];return(iv(o(precision,det,s,[1]*n,T,PI,tuple(F(a,1024)for a in MN[ix]),hermite_expectation,tilted_products(precision,s,*transform,T,0)[2:]))[0]if o else lower_signed(precision,det,s,[10000]*n,transform))+stellar(precision,det,s,transform[1],transform[0],MZ,MQ,MR)*S//10**35
 MZ=set();MQ=[-1];g=-1
 for c in b85decode('0RaI40s#R50s#R50RaI40RaI50RaI40RaI40|5g90|fyB2m%HI0RaI40RaI40RaI40RaL50RaI50RaI50s#R50RaI40RaL60RaI40RaI40s;X60RaI40RaL50RaI70RaI40RaI40RjO50RaL50RaI40RaI40RaL50RaL50RaI40s#R50s#R50s#R60R#a70R#a70s#U60s#R50s#R50RsU60RjO60RaL50RjO50RaI40s;X60s#R50RaI60RjO60RaI40RjO50|5a60RaL50RaI40RjO51OWj70RaL50RjO50RjR70RaRA0RaO60RaR70RaI50s#U60RaI50RaI50RaI40RjO50s#R60s;X60RsU60RaO60RaR70|5j90RjU71OWj90s#gA1_1;C1pxyA0s;a70R;gD0R;gB0R#aB0R;gE0RaR71_1;C1_1^E2m}EE1qB8M3IPEK0RajD0SW;D3IPEM0Ra*L0SN&C2mt{O0RajD0T2)m2^|3g5CQ`R1{D'):g+=c;c<255 and MZ.add(g)
 oriented=sum(lower(*w,i in MN and orthant,i)for i,w in enumerate(witnesses));return{'oriented_lower':oriented,'gain_lower':2*oriented,'scale':S,'cases':len(witnesses)}
def radial_moments(v,n):
 def pair(a,b):return F(iv(a)[0],S),F(iv(b)[1],S)
 zl,zh=sqrtf(v);pl,ph=sqrtf(PI[0]/2)[0],sqrtf(PI[1]/2)[1];z=-v/2;p=sum(z**k/(factorial(k)*(2*k+1))for k in range(18));q=p+z**18/(factorial(18)*37);el,eh=exp_interval(v/2);need(0<v<2 and 0<p<=q and pl>zh*q);a,b=el*zl*(pl-zh*q),eh*zh*(ph-zl*p);I=[None,pair(a,b),pair(v*(1-b),v*(1-a))]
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
 W=C-T*T;gamma=-T/v[0];need(0<gamma<1);J=6;shapes=angle_coefficients(K,v,W);I=radial_moments(W,8+J+2*(len(shapes)-1));bounds=[]
 for k,a in enumerate(shapes):
  n=8+2*k;u=0
  for j in range(J+1):
   coef=sum(w*comb(j+h,h)for h,w in enumerate(a))
   if k%2:err=sum(w*comb(j+h,h)for h,w in enumerate(shapes[k-1]));coef=max(0,coef-F(k,1<<32)*err*(n+j-1)*(n+j-2))
   need(coef>=0);t=coef*gamma**j*I[n+j][k%2==0]/factorial(n+j-1);u+=t
  if k%2==0:speed=gamma*(sqrtf(W/(n+J))[1]if not k else sqrtf((n+J)*W)[1]/(J+1));need(0<speed<1);u+=t*speed/(1-speed)
  bounds.append(F(iv(u)[k%2==0],S))
 u,a,b,c,d=bounds;need(c>0<d);h=d/c;return exp_interval(-C/2)[1]*(u-a+b/2+c/h**3*(exp_interval(-h)[1]-1+h-h*h/2))
def overlap_credits():
 def sent(w):
  out=set()
  for tail in(-1,0,1):
   x=tail
   for p in reversed(w):z=x+2*int(p)-1;x=(z>0)-(z<0)
   out.add(x)
  return out
 need(sent('01011')=={0}and sent('1011')=={1}and sent('00')==sent('0100')=={-1});raw=bytes.fromhex('2b060404010406042b02041b040401141b040401041b0414020a1b040a02041b0a0a01090608080304060908010a060908010906080a0109060a08010906080901');seen=[[],[]];total=0
 for i in range(0,len(raw),5):
  a,b,c,d=[bin(x)[3:]for x in raw[i:i+4]];w=raw[i+4];s=i>=35
  for p in((a,b,c,d),(a,b,d,c))[:1+(not s and w==2)]:need(all(any(not(u.startswith(v)or v.startswith(u))for u,v in zip(p,q))for q in seen[s]));seen[s].append(p)
  ix=coords((a,b,c,d));sg=[1]+[2*int(x)-1 for p in(a,b,c,d)for x in p];K,det=precision(ix);total+=w*lower_motif(K,det,sg,[7000-2000*s]*len(ix))
 return total
def overlaps():
 tot=0;rows=[]
 for a,b,c,d in product((2,3),(1,2),(2,3),(2,3)):
  pts=((0,0),(0,1),(0,a),(0,-b),(1,1),(1,c),(1,-1),(1,-d));rows.append(pts)
  if c>d:continue
  K,det=precision(pts);v=[T*(1 if i==0 else-1)*sum(k)for i,k in enumerate(K)];C=T*T*sum(map(sum,K));need(C>0 and min(v)>0);v[0]-=T;val=radial_overlap_upper(C,v,K)/((2*PI[0])**4*sqrtf(det)[0]*prod(v));tot+=2*(1+(c!=d))*iv(val)[1]
 seen={0}
 for e in bytes.fromhex('088aabb3b9a291bffefdf7ece6d5c4'):i,j=e>>4,e&15;need(i in seen and j not in seen);seen.add(j);ix=tuple(sorted(set(rows[i])|set(rows[j]),key=lambda p:(p!=(0,0),p)));n=len(ix);K,det=precision(ix);tot-=2*lower_motif(K,det,[1]+[-1]*(n-1),[5000]*n)
 tot-=2*overlap_credits();need(len(seen)==16 and tot>0);return tot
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
 for term,multiplicity,scales in unpack_literal(PACKED_EXTENSIONS):p,q,r=term;key=(*sorted((p,q)),r);need(key not in seen and multiplicity==1+(p!=q));seen.add(key);(a,A),(b,B),(c,C)=(parts[x]for x in term);need(A+B<0 and C<0 and(a+b>=0 or c>=0));total+=multiplicity*lower(tuple(term),scales)
 return total
CH={'00 0 00':(-2604,-1219,-383,1553),'00 100 00':(-2136,-741,571),'011 00 00':(-3078,-994,540),'00 0 0100':(-2160,-720,628),'0100 0 00':(-2018,-682,690),'00 100 0100':(-2348,-736,701),'011 00 0100':(-2699,-707,953),'100 0100 00':(-2340,-741,694),'00 10100 00':(-2452,-778,645),'011 0100 00':(-2650,-702,956),'01011 00 00':(-2221,-673,879),'0100 0 0100':(-2313,-699,761)}
EIGHT={}
def cfloor(rays,sc,chart,orthant):K,d=precision(coords(rays));signs=[1]+[2*int(b)-1 for w in rays for b in w];return iv(orthant(K,d,signs,sc,T,PI,tuple(F(x,1024)for x in chart),hermite_expectation))[0]
def eight(orthant):
 for line in ROWS.strip().splitlines():
  p,q,c,k,*v=line.split();r=' '.join((p,q,c))
  if r in EIGHT:need(cfloor((p,q,c),list(map(int,v)),CH[r],orthant)==EIGHT[r])
 return len(EIGHT)
def compute(orthant=None):
 budget=controls();seen={};one_side=0
 for line in ROWS.strip().splitlines():
  p,q,c,k,*v=line.split();key=(*sorted((p,q)),c);need(key not in seen and int(k)==budget.get(key));seen[key]=int(k);rays=(p,q,c);sc=list(map(int,v));chart=CH.get(' '.join(rays))
  if orthant and chart:w=EIGHT.get(' '.join(rays))or cfloor(rays,sc,chart,orthant)
  else:w=lower(rays,sc)
  one_side+=int(k)*w
 need(seen==budget);one_side+=gain_extensions();overlap=overlaps();gain=2*one_side-overlap;need(gain*10**6>1287*S);return{'scale':S,'one_ray_lower':one_side,'overlap_upper':overlap,'gain_lower':gain}
def pm(*a):
 o=[0]*(sum(map(len,a))-len(a)+1)
 for k in product(*map(enumerate,a)):o[sum(i for i,_ in k)]+=prod(x for _,x in k)
 return o
def pa(*a):return[sum(x)for x in zip_longest(*a,fillvalue=0)]
def pz(q,k):return[k*x for x in q]
def basis():
 r=[[1],[0,1]];u=r[1];N=[[1]];G=lambda q,k:[pm([0]*i+[1],q)for i in range(k)]
 for j in range(2,7):r.append(pz(r[j-2],j-1))
 for k in range(1,7):N.append(pa(*(pz(pm(r[j],[0]*(k-j)+[(-1)**(k-j)]),comb(k,j))for j in range(k+1))))
 w,m,m4,m5,m6=N[2:];v=pa(m4,pz(pm(w,w),-1));x=pa(m5,pz(pm(w,m),-2));H=(w,pm(u,w),m);f=lambda q,x,y:sum(c*(x if c>=0 else y)**j*S**(16-j)for j,c in enumerate(q));a,b=mu
 return[(f(q,a,b),f(q,b,a))for q in[v,*G(w,3),*G(m,2),pm(w,w),*G(m,4),*G(v,3),*G(x,2),pa(m6,pz(pm(w,m4),-3),pz(pm(w,w,w),2)),*(pm(a,b)for a in H for b in H),pm(w,m),pm(w,u,m),pm(w,v),pm(m,m),pm(w,w,w)]]
BASIS=basis();v2=BASIS[1][0]//S**15,-(-BASIS[1][1]//S**15)
def centered_moments(g,l,c):
 n=len(l);R=range(n);B=[[(i==j)*c-g[i][j]for j in R]for i in R];d=[B[i][i]for i in R];L=[-x for x in l];Y=[2*sum(r)for r in B];E=[[2*x*(i!=j)for j,x in enumerate(r)]for i,r in enumerate(B)];s=sumprod;t=lambda a,b,c:s(a,map(int.__mul__,b,c));U=(L,Y,d);Q=[s(r,r)for r in E]
 K=[s(d,d),s(L,L),2*s(L,Y),s(Y,Y),2*s(d,L),2*s(d,Y),sum(Q)//2,t(L,L,L),3*t(L,L,Y),3*t(L,Y,Y),t(Y,Y,Y),3*t(L,L,d),6*t(L,Y,d),3*t(Y,Y,d),3*t(L,d,d),3*t(Y,d,d),t(d,d,d),*(3*s(a,[s(r,b)for r in E])for a in U for b in U),3*s(L,Q),3*s(Y,Q),3*s(d,Q),sum(t(r,r,r)for r in E)//2,6*sum(E[i][j]*s(E[i][:j],E[j][:j])for i in R for j in range(i))]
 def e(K,Z,k):h=S**15*(2*c)**k;return sum(x*b[x<0]for x,b in zip(K,Z))//h,-(-sum(x*b[x>=0]for x,b in zip(K,Z))//h)
 return e(K[:7],BASIS[:7],2),e(K[7:],BASIS[7:],3)
def unpack_chart(payload):return decompress(b85decode(payload),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def unpack_adjacent(payload,quantum=125):
 data=unpack_chart(payload);witnesses=[]
 while data:
  need(len(data)>=9 and 0 not in data[:9]);words=[bin(x)[3:]for x in data[:9]];n=sum(map(len,words));start=9+2*n;end=start+n*(n+1)//2;need(end<=len(data));entries=[(i,j,quantum*value)for i in range(n)for j in range(i+1)if(value:=data[start+i*(i+1)//2+j])]
  witnesses.append((words[0],words[1:],list(data[9:9+n]),[quantum*x for x in data[9+n:start]],entries));data=data[end:]
 return witnesses
def lower_shift(sign,mat,shift,T,K,det,jensen,U=10000):
 n=len(K);B,ell,D,jacobian,gram,linear,scale=tilted_products(K,sign,shift,mat,T,0,U);tr=F(sum(row[i]for i,row in enumerate(gram)),scale);q=F(sum(map(sum,gram)),scale);lin=F(sum(linear),2*scale);p0,p1=PI;ml=sqrtf(2/p1)[0];mh=sqrtf(2/p0)[1];E=F(n,2)-tr/2+min((tr-q)/p0,(tr-q)/p1)+min(-lin*ml,-lin*mh)-D/2
 if jensen:lower=exp_interval(E)[0]
 else:var,third=centered_moments(gram,linear,scale);lower=two_node_lower(E,var,third)
 return jacobian*lower/(2**n*sqrtf(det)[1])
def stellar(K,det,sp,m,b,Z,Q,R=16):
 n=len(K);s=0;RR=range(n);Pf=[[float(K[x][y])*sp[x]*sp[y]for y in RR]for x in RR];ot=[sum(a*(float(T)*c+d/1e4)for a,c,d in zip(r,sp,b))for r in Pf]
 for p in RR:
  for j in range(p+1,n):
   if m[j][p]:
    Q[0]+=1
    if Q[0] in Z:oo=[*range(p),j,p,*(k for k in range(p+1,n)if k!=j)];Gp=[[m[x][c]if c<=p else(r==c)*-(-7*m[x][x]//10)for c in RR]for r,x in enumerate(oo)];Gc=[*zip(*Gp)];PG=[*zip(*[[sumprod(r,c)for c in Gc]for r in([Pf[x][k]for k in oo]for x in oo)])];h0,mu=propose_triangle([[sumprod(x,y)/1e8 for y in PG]for x in Gc],[1]*n,[10000]*n,R,[sumprod(x,[ot[k]for k in oo])/1e4 for x in Gc]);mu=[*zip(*mu)];v=lower_shift([sp[x]for x in oo],[[sumprod(r,c)for c in mu]for r in Gp],[b[x]*10000+sumprod(r,h0)for r,x in zip(Gp,oo)],T,[[K[x][y]for y in oo]for x in oo],det,0,10**8);s+=v.numerator*10**35//v.denominator
 return s
ROUNDS=24;MR=32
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
   if not side:need(all(x[1]and y[0]for x,y in zip(e,e[1:])))
   d=[c+mbit(pin,c,sum(cbit(u,v,pin)))for pin,c,u,v in zip(pins,map(sum,e),rest[::2],rest[1::2])]
   for j,(u,v)in enumerate(zip(d,d[1:])):
    if n>3 and 0<j<n-2:need(u+v==5)
    elif side:need(u+v<=4)
   if side and n==3:need(9-d[0]-2*d[1]-d[2]>=1)
  return prod(b-a+1 for a,b in limits)
 if bridge=='matching':
  Zm=set();Qm=[-1];g=-1
  for c in b85decode('0|EpB0s#R50s{g90RaO60RaI42>}8D0RadH0RaI44FLfR0RaIH'):g+=c;c<255 and Zm.add(g)
  rows=[tuple(v.split())for v in('00 . 00 0','1 00 00 0','00 . 01 00','1 00 01 00','00 . 00 100','00 . 100 00')];seen=[];mass=0;old=[]
  for row in rows:
   words=('00','1','1','00')+tuple('' if x=='.' else x for x in row);need(all(any(not(x.startswith(y)or y.startswith(x))for x,y in zip(words,w))for w in seen));seen.append(words);a,b,c,d=words[4:];old.append(('11110',('00','','1','0',a,b,'','',c,d,'','')))
   for u,x,v,y,l,r,a,b in zip(*map(bounds,words)):A=cbit(out(u,1),x,1);B=cbit(out(v,1),y,1);C=cbit(u,out(x,1),1);D=cbit(v,out(y,1),1);need(A==(1,1)and B==(1,0)and C==(0,1)and D==(1,1)and mbit(1,2,1)==1 and mbit(1,1,sum(cbit(l,r,1)))==0 and mbit(1,2,sum(cbit(a,b,1)))==0)
   edges=[(0,1,0),(0,2,1)];n=3
   for word,anchor,tag in zip(words,(1,0,2,0,1,1,2,2),(0,0,1,1,2,2,3,3)):
    for _ in word:edges.append((anchor,n,tag));anchor=n;n+=1
   signs=[2*int(b)-1 for b in '111'+''.join(words)];K,det=inverse(marked_gram(n,edges));mass+=lower_motif(K,det,signs,[7000]*n,32,Zm,Qm)
  def images(c,p):
   for j,f,h in product((0,1),repeat=3):
    a=tuple((i^(f if i<2 else h))^(2*j)for i in range(4))
    for d in product((0,1),repeat=4):yield c[0]+''.join(c[1+i]for i in a),tuple(p[i]for i in a)+tuple(p[4+2*i+(x^v)]for i,x in zip(a,d)for v in(0,1))
  seen={}
  for c,p in old:
   for d,r in images(c,p):seen.setdefault(d,set()).add(masks(r))
  raw=inflate(b85decode('c-mc1%L>CV3`4e{7ax7wZ={q_(*8vM|63+IV}}*$Sc)G~F2Vx@Xut)!4v+&l%#q5K5|c1jmA;I9qwcB+!3oAcD3o!!rH%#P9xuk4zzdI-iZ0?9t~F4t!0Do_u>ReA6KADP+R}R#6(`cZdq$S(sD|hPV~wp<XIU!)ReDo-(~2{HejW)OvfoI1^dK!D6l7a|`X;Ru^kY=%5#6p-Wgia?46y'));gain=0;SM=set(b85decode('0RjUA1qKHQ2?`4g4Gs?w5fT#=6&4p5'))
  for k in range(0,len(raw),13):
   c,*p=[bin(x)[3:]for x in raw[k:k+13]];need(len(c)==5 and len(p)==12 and max(map(len,p))<=7);count=0
   for d,r in images(c,p):
    x,y=masks(r);a=seen.setdefault(d,set())
    if all(x&v or y&u for u,v in a):a.add((x,y));count+=1
   root,*pins=map(int,c);tr=[range(a,b+1)for a,b in map(bounds,p)];w=2
   for v in product(*tr[:4]):
    x=[out(a,b)for a,b in zip(v,pins)];e=cbit(*x[:2],root)+cbit(*x[2:],root);h,l=sum(e[:2]),sum(e[2:]);need(mbit(root,h,l));z=2-h-l
    for i in range(4):
     if not e[i]:continue
     b=pins[i];d=sum(cbit(out(x[i^1],root),v[i],b));a,f=(x.stop-1 for x in tr[4+2*i:6+2*i]);z+=int((h if i<2 else l)+1+d+mbit(b,d,sum(cbit(a,f,b)))<=4)
    w=min(w,z)
   need(w>=1)
   if k//13 in SM:continue
   edges=[(0,i+1,i//2)for i in range(4)];n=5
   for i,s in enumerate(p):
    a,tag=(i+1,i//2)if i<4 else((i-4)//2+1,2+(i-4)//2)
    for _ in s:edges.append((a,n,tag));a=n;n+=1
   K,det=inverse(marked_gram(n,edges));gain+=w*count*lower_motif(K,det,[2*int(x)-1 for x in c+''.join(p)],[7000]*n,32,Zm,Qm)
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
  seen=[];mass=0;Qb=[-1];Zb=set();g=-1
  for c in b85decode('3jqNE3IPED0SyEP0RsU63j_oO0RaI469g3w0Rj'):g+=c;c<255 and Zb.add(g)
  for line in rows.splitlines():
   core,*rays=line.split();rays=['' if w=='.' else w for w in rays];k=len(core);need(len(rays)==2+2*k)
   for old_core,old_rays in seen:need(core!=old_core or any(not(x.startswith(y)or y.startswith(x))for x,y in zip(rays,old_rays)))
   seen.append((core,rays));literal(core,rays);edges=[(i,i+1,0)for i in range(k-1)];parents=[0,k-1]+[j for j in range(k)for _ in range(2)]
   for i,(anchor,word)in enumerate(zip(parents,rays)):
    tag=0 if i<2 else anchor+1
    for _ in word:edges.append((anchor,k,tag));anchor=k;k+=1
   if len(seen)<8:signs=[2*int(b)-1 for b in core+''.join(rays)];K,det=inverse(marked_gram(k,edges));mass+=lower_motif(K,det,signs,[7000]*k,32,Zb,Qb)
  return F(mass,S)
 def coords(core,p):return list(range(3))+[3+i*L+j for i,w in enumerate(p)for j in range(len(w))],[2*int(b)-1 for b in core+''.join(p)]
 w=unpack_adjacent(';1wwbt6cyGflY9qok~<kThWBsq9||~I-QepDA&OvhK$vt;T|GKwOV-}8wX7pxgM$6ya`JBhs4)|le>FmBMwC4SxHBeyyKH&?&<mi?seR%O9@+?s<`PUquHh(oGRu3Y`abg&HDWpik0P;5&?PJ&DB{$)f$Y8gk`#4ccgt6aIx?rh!OYPXTSrL<cGuO$F1Z7TT{-OAA5QRq8oeCqmk*jq(<U2D6_3@IF9nb4rm<U32;RR!Z!_j(3sp>7=kOBD!_jtWi*E*l5g`fbgALEiThpOTz4O;MQ3V#`psrhn(%zR#t4Y2yBb#Usn5HoHcV&Yo-_U&17Mk1KEwckR`ttRG86V0Q=zJWAYhe*^gA2U(MQbYK)sY5B7)vN_=}Ol%YNDFAr%O>{}k6p=O3QN&S{n&1{)($Ny03`fT5N&Up=yVhvwM+(GwK$EnpepJw9MqBJ(M?jeq=TmYNGl9@#dq*ys7)3#oWpGo)bQm8gieGI&WEFn=>gptG0Z!=uPUX#&~`$5sixnIOvuCIq-WlsPc8j#18FDjyB1fmX<9pGyE$od12nh(`)J(}xavt|(rPA}WLxDmkq!#M$h}xcb#~T=Wjf(zfIo9#`ZsrKcE_F<p`B_n@!xlxgbGlS*M&cP$$_)$PI#PZz#kf%#rL%dg2-oq7Hv-O#1;j?T=+4-Y7Fm_s_3UM%d(@cFq-by}PBNC~|8&qmgf&u=)t?`pSL`OdX=gFLf>1mP%+?)hW!MRpJ-!g>zY%r>C{&?WOv<*Q;vP^9^=c31WcUp{v2^b5Iu?V=YOwp;TR74@hdu;GqIG?sQWwO{~2`xOm%n_rZ8NZ7Z%6VDmCHYR_ij@1>?PKG#GMly=Tsdi5|F03Lqr=WAiHJ#DDKf{cOX87*Q6ybn#<l*|!WY7Mo&g#^FB*%&uO_aQKZ#fW%wV`Ia0Sa4O8#s>mUX<M?Ab=$4a9<Hc4SR|^_~MVr$=<Vfh(5ghB;V8rn@nbpms~EL3q5$Mw<TB8wOG4j9b={yx#Er&a%s~suS2^-b`}WOwsN%Itr|Th`iu7~56v38hDO6+>F*p{N$`H>>LWpQ^|P}>BaQ2_?-i%ydN^IfZwlwvy>-vJ)G3LPyFK_)@IXIGX*?H1L>*~b3p4G~1Zy9BvKzCYgBe54Ht6G0Lsz{fcMIBEZ#b1W7+2U^<&WKOz8f!m`{Sp*ZKwm)_$0GS$HEZMkEO(HqmD<ueu_TJJ=wnmC_uP#>Mr{>z=Y87jejn$$wlCrmaDq*+r3_R4vbcUH?CUYS|vmqs)+Zfi15>?3&YA8hp-unt|)tZKPnC`BH)v!{bVUngr2t)d405((d&YS6^C*_;dTXwBDMa+3Hx(^W|q5e0@nE<EC#}n1e>#XE`AjghU}jGlY7@IHrp}<gZ21Dm~t4-|GoP;EoB`qc%A>N_pr~lergw|e_)p&va>*OMH#?nd)kb79<!ZVR2T7<|6oQq6d%Jll&B}dOb$LyBK>8ACetAo`r=zEE#f_7i^O?Wk~cj}mZuZsMj_K-7lp$bT7pdF>7Lt?p=t3TGmgsO^EF|PePFbQ8_2DPzk(IZr*u=C)J+9}(vkE#8aK9uF|VZuY4@SBRdI0q>+Ys1TcHx`7>h5?);}3tUnARj?+lb7znJ0;c!><c-FOahLP5lifcQATltS9762WDTaTlS(REY!ta6<```|=hYxxiC^4p-+T<cbdMHI%&#N})|yC%o=m?MvP1%t3Yak@RWmZ}-{tDg)fL7U(@-5Otg<s!l$&5vzo%tcN0u0*1xd(sSA5K=L*w+*M_p^}$e8T{OfgK0%4D@&J_$%75EAFQ~i;v3X1(a~iGjK;V0@VBsI?He=xPD?<=`th?Zq&y^gSs5;(*(!tOWDY597lYhHO7YzmY1N1<jXRPptlM^FNuw5hN;HR)O!)B^?yug-^fC+L-Xzk%d)E?VoGPY>GkmU!seOGgl=u7v{jNk{^;D=fvmIly3#R`%}3~$WV)SB*5{F}u<JI*n9qY9fLL&4Ea^CxbB#g=eLVeR2_HWH5x6A|WL-eJYkD!vxF1YXT#COD)9Lg$x3%%4YHuogGf6OxwX<EFMjJFZCUvY7Rw2ihfgm{hkwg`1c%x>o*Mp#l`Rc0yt(VZS@vdJ2aBeqO$K;>ra0hK0$DTmLsYf?SdO4aT^O6Y+o3UcfGYimNR%RPq1',250)
 raw=inflate(b85decode('c-m!CNpj^d2o(a2fb_dcyS_$_lKY>fA9kGT{4Bfy1aI;dVPV2oi<pnz5@nrR4hxZxN|{s>TlYNLW>Lv#ltx2y60ftfZRRYJv*hBbY8!nrnP3SvFm|^hK1W~JUDdV-%ETvbwx!)Er#Wn&yN>x<o_WDM<E9iMltocTnPUs#2s3|G1G%}jLwH4;O6w?7m1kJLhMUezX>{|=CxHLr15wT+%GP-SX~WSVh*C`4u8U|hRynibDikQ|o4;QIoOnP1SW0buOf_E~dZGRij9h~#`t#9IOg&c+p0?W9iTj2{R77n3JUm+qT0|*>6ozUUedFl0-=t`G=Y6g)?^EPKBbCd82J*uCFty4upz)SD5i%g3&wQUHTp2O14PZpGq*kG!LXgaJ+}dP2x~PrvE#?aM!@Xac=?PMhohzP`dFu<1!$7giKsUSy14-A0BLEIn-$VfZV`1XEYB+H$PQc!6VPgd`8OTULg*>U$dsUq9m@grl?k@%l4E)abiG06bxTFYQQeA#60wknR+imZ=@sQ$NNPkLn+4ylK^#8x@7TPR?UgjY&U=|Hxu^c(EF<;(Rp}w(=E07uzWFR^15B{x<*6VH|&uEyu-UYnwAb20|jrq5Qr4cUy0gkx#e-m09tp'))
 extra=0
 while raw:core,*prefixes=[bin(mask)[3:]for mask in raw[:9]];n=len(core)+sum(map(len,prefixes));need(len(core)==3 and len(prefixes)==8 and len(raw)>=9+n);w.append((core,prefixes,list(raw[9:9+n]),[0]*n,[(j,j,5000)for j in range(n)]));raw=raw[9+n:];extra+=1
 raw=inflate(b85decode('c-l=;L2lbH5ajGG!v<tb$ze{pG`{u{SiTh~&_6h@=qGwKkYj%#1IaxF@}Tq+ou!nt5^ODJXJ=;wU8%ML6w3*KSZN!(1x$cVOA2W~ZN^qpT&WsMvue#0YFbsr#4LL&vUR9l5GmEnR1!IMT*;JxlPk}#XgMd!TZZ~LZ8Ww_kHk>>rh}sTwD3SATW`_D!5vcB1ru^QcF)|^+-gGKWyNHpskBbkCQGrHZ%!sF!MYzB`?98JH?=h`a?iAp#PniK+Daeqxz?mi;kJtCQruv9EtbWWBCZ??r2bl<$M@~VslL7CeCy-UQ>=&=i7Cnwhk^)T1cXspk%TaX7-K-c@3t7=7i%3mH+<ZFM!djha$IBRD89%4I33|{=uh86MIEU%ez2EG8MiU&$i|&NF<iD7Au-g4Y5K)~Vwk3Xe&i?MO1rS%cMQAx_nl){cE;w;?oWfraJ>)s#1y9;!li#&!Q-AzTM>SNVW<yg^ZYXNdOOcg=hr{;^Vi=mPtT78f1KZlzs}$O0!^|mi2'))
 choices=raw[432:702];modes=raw[702:]
 for i in range(0,432,9):c,*p=[bin(x)[3:]for x in raw[i:i+9]];signs=c+''.join(p);n=len(signs);order=sorted(range(n),key=signs.__getitem__);w.append((c,p,order,[0]*n,[(j,j,5000)for j in range(n)]))
 need(extra==45 and len(w)==135);need(len(choices)==2*len(w)and len(modes)==(len(w)+3)//4);seen={};mult=[]
 for i,(c,p,*_)in enumerate(w):
  bits=int.from_bytes(choices[2*i:2*i+2],'little');mult.append(bits.bit_count())
  for j,(d,q)in enumerate(((c,p),(c[::-1],p[1::-1]+p[6:8]+p[4:6]+p[2:4]))):
   for f,g,h in product((0,1),repeat=3):
    if not bits>>(8*j+4*f+2*g+h)&1:continue
    v=q[:2]+[q[2+f],q[3-f],q[4+g],q[5-g],q[6+h],q[7-h]];x,y=masks(v);local=seen.setdefault(d,[]);need(all(x&b or y&a for a,b in local));local.append((x,y))
 C=source(L);N=[0,0];s=[0,0];Q=[-1];ZZ=int.from_bytes(b85decode('_W=O7|JS~~008`dyZxyB|NX!J=g)um|NP(IY?j&~+yDEA(0^3l-ay-S|9;l}2P`6BNGwQzhyG=K|4Y{l!$VNiA;tkfy=uD$005%+12q7E#=IE>0QiR>RwBS%MZo;V0RRA?001PwrvX9~IRFt!A|XgY3j_%Q03_r{Kph-JKtanoQ5XP#01*%Xf*pea0DwRM003wJ2mk<J0000000O`O2>lR&7GMwov;Y90003A4Sda#MfI^S}FaQ7m00sa60001h0000000000KmY(106+i$006K6KmY&$000000000W0000200000000000000002BZK00;m80000G002M$00000000000RR9}0R#X8'),'little');ZZ={i for i in range(2269)if ZZ>>i&1}
 for i,(core,p,perm,b,entries)in enumerate(w):
  part=int(i>=24);need(len(core)==3 and len(p)==8 and all(set(x)<=set('01')and len(x)<=L for x in[core]+p));cnt=literal(core,p)
  if not mult[i]:continue
  N[part]+=mult[i]*cnt;ii,ss=coords(core,p);n=len(ii);need(sorted(perm)==list(range(n)))
  ii=[ii[j]for j in perm];sp=[ss[j]for j in perm];cp=[[C[x][y]for y in ii]for x in ii];m=[[0]*n for _ in range(n)]
  for a,k,v in entries:need(0<=k<=a<n and type(v)is int and v>0 and m[a][k]==0);m[a][k]=v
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
  m=[[round(10000*v)for v in row]for row in L1];b=[round(10000*v)for v in b1];v=lower_shift(sp,m,b,T,K,det,0);s[part]+=mult[i]*(v.numerator*10**35//v.denominator)
  s[part]+=mult[i]*stellar(K,det,sp,m,b,ZZ,Q,ROUNDS)
 return(*map(lambda v:F(v,10**35),s),*N)

def semantic(part,cap_numerator):
 from bisect import bisect_left,bisect_right;from collections import defaultdict;from itertools import combinations,product;from math import lcm;S=1<<74
 def ceil(x,y):return-((-x)//y)
 Q=1<<80;X_DEN=1<<75
 def ln_interval(num,den):
  a,b=num-den,num+den;aa,bb=a*a,b*b;lo,hi=Q*a//b,ceil(Q*a,b);lower=upper=0
  for j in range(1,24,2):lower+=2*lo//j;upper+=ceil(2*hi,j);lo,hi=lo*aa//bb,ceil(hi*aa,bb)
  return lower,upper+ceil(2*hi*bb,25*(bb-aa))
 ln2_lo,ln2_hi=ln_interval(2,1);inv_ln2_lo=(Q*Q)//ln2_hi;inv_ln2_hi=ceil(Q*Q,ln2_lo)
 @lru_cache(maxsize=None)
 def phi_units(num):
  if num==0:return 0,0,0,0
  need(0<num<=X_DEN,'entropy ar');shift=num.bit_length()-1;tz=(num&-num).bit_length()-1;ln_lo,ln_hi=ln_interval(num>>tz,1<<(shift-tz));e=(shift-75)*Q;log_lo=e+(Q*ln_lo)//ln2_hi;log_hi=e+ceil(Q*ln_hi,ln2_lo)
  return(-S*num*log_hi//(Q*X_DEN),ceil(-S*num*log_lo,Q*X_DEN),S*(-log_hi-inv_ln2_hi)//Q,ceil(S*(-log_lo-inv_ln2_lo),Q))
 need(7**1024<2**(2048+827)and 7**1024>3**1024*2**1251,'short cove');need(part in(0,1),'entropy ph');PART_ZERO={(b,o)for b in range(3)for o in range(7)}-{(0,0)};split_pairs={};mark_cells={}
 @lru_cache(maxsize=None)
 def binary_units(num):a,b,c,d=phi_units(num);p,q,r,s=phi_units(X_DEN-num);return a+p,b+q,c-s,d-r
 @lru_cache(maxsize=None)
 def entropy_support(masses,paired):
  units=binary_units if paired else phi_units;lo,hi=min(masses),max(masses)
  if lo==hi:lower,upper,*_=units(2*lo);size=len(masses);return(upper,)*size
  origin=max(1,min(X_DEN-1,(lo+hi+2*sum(masses)//len(masses))//2+(1-2*(paired and lo+hi>X_DEN//2))*(hi-lo)//16));_,upper,neg,pos=units(origin);tangent=[]
  for x in masses:dx=2*x-origin;tangent.append(upper+ceil(dx*(pos if dx>=0 else neg),1<<75))
  return tuple(tangent)
 def clip_curve(entries):
  cuts,intercepts,slopes=[],[0],[sum(weight for _,weight in entries)]
  for cap,weight in sorted(entries):cuts.append(cap);intercepts.append(intercepts[-1]+weight*cap);slopes.append(slopes[-1]-weight)
  return tuple(cuts),tuple(intercepts),tuple(slopes)
 def grouped_clips(terms):
  groups=defaultdict(lambda:([],[]))
  for index,weight,cap in terms:groups[index][weight<0].append((cap,weight))
  return[(index,*map(clip_curve,entries))for index,entries in groups.items()]
 @lru_cache(maxsize=12000)
 def clip_value(masses,negative):
  whole=1<<74;center_twice=min(masses)+max(masses);folded_center=min(center_twice,2*whole-center_twice);cuts,intercepts,slopes=negative;j=bisect_left(cuts,(folded_center+1)//2);whole=whole if center_twice>whole else 0;c,k=intercepts[j]+slopes[j]*whole,slopes[j]*(1 if not whole else-1)
  return tuple(c+k*mass for mass in masses)
 def affine_blend(a,b):
  lo,ld,hi,hd=0,1,1,1
  for x,y in zip(a,b):
   if x<=0:
    if y<=0:return False
    d=y-x
    if-x*ld>lo*d:lo,ld=-x,d
   elif y<=0:
    d=x-y
    if x*hd<hi*d:hi,hd=x,d
  return lo*hd<hi*ld
 def clip_blend(vertices,lower,biases):
  for i,(cuts,ints,slopes)in biases:
   a=tuple(v[i]for v in vertices);low,high=min(a),max(a)
   if low+high>S:a=tuple(S-p for p in a);low,high=S-high,S-low
   j=bisect_left(cuts,(low+high+1)//2)
   for k in(j-1,j+1):
    if not 0<=k<=len(cuts)or not low<cuts[min(j,k)]<high:continue
    c,d=ints[k]-ints[j],slopes[k]-slopes[j];alt=tuple(v+c+d*x for v,x in zip(lower,a))
    if affine_blend(lower,alt):return True
  return False
 def prove_simplex(linear,constant,terms,biases=(),symmetric=False,region=-1,interval=(0,8),signed=(),credit=(0,False,F(0)),marked_rate=F(0),marked_sides=0,fixed=(),lanes=()):
  dim=len(linear);grouped=defaultdict(F)
  for key,weight,*cap in biases:grouped[min(key,tuple(4-x for x in key)),cap[0]if cap else 32]+=weight
  biases=[(key,weight,cap)for(key,cap),weight in grouped.items()if weight];bonus_count,deep_bonus,coupon=credit
  common=lcm(constant.denominator,coupon.denominator,marked_rate.denominator,*(x.denominator for x in linear),*(x.denominator for row in signed for x in row),*(x.denominator for x in terms.values()),*(x.denominator for _,x,_ in biases));c=S*int(constant*common);line=[int(x*common)for x in linear]
  keys=tuple(dict.fromkeys((*terms,*(k for k,_,_ in biases))));first=dim+1+len(signed);indices={k:first+i for i,k in enumerate(keys)};paired=[]
  for key in tuple(terms):
   other=tuple(4-x for x in key)
   if key<other and terms[key]*terms.get(other,0)>0:u,v=terms[key],terms[other];weight=min(u,v)if u>0 else max(u,v);terms[key]-=weight;terms[other]-=weight;paired.append((indices[key],int(weight*common),True))
  terms=paired+[(indices[k],int(v*common),False)for k,v in terms.items()if v];biases=grouped_clips((indices[k],int(v*common),cap<<68)for k,v,cap in biases);positive=[(i,k,binary_units if p else phi_units)for i,k,p in terms if k>0];terms=[(i,k,p)for i,k,p in terms if k<0];positive_clips=[(i,p)for i,p,n in biases if p[0]]
  biases=[(i,n)for i,p,n in biases if n[0]]
  def vertex_credit(v):
   a=sum(k*units(2*v[i])[0]for i,k,units in positive)
   for i,(cuts,cs,ks)in positive_clips:q=min(v[i],S-v[i]);j=bisect_right(cuts,q);a+=cs[j]+ks[j]*q
   return a
  n=1<<72;signed=[tuple(int(x*common)for x in row)for row in signed];vertices=tuple(tuple(n*int(i==j)for i in range(dim))+(n*line[j],)+tuple(n*row[j]for row in signed)+tuple(int(n*k[j])for k in keys)for j in range(dim));unit=int(common*coupon);munit=int(common*marked_rate)
  marks=mark_cells.setdefault((dim,symmetric,region,interval,fixed),{})if munit else None
  def linear_lower(v):
   signs=v[dim+1:first]
   if munit:
    x,y,z=v[1:4];(a,u),(b,beta),(f,h),(g,k)=deals;a=a*(x+z)+u*z;b=b*(x+z)+beta*x;f=f*(y+z)+h*z;g=g*(y+z)+k*y
    if marked_sides==1:a=b=0
    corr=(a+f,b+f,a+g,b+g);signs=tuple(s+munit*corr[i//(len(signs)//4)]for i,s in enumerate(signs))
   if fixed:signs=tuple(signs[i]for i in lanes)
   if bonus_count:z=v[3];sides=v[1:1+bonus_count];pos=unit*sum(min(z,2*x)for x in sides);neg=0 if deep_bonus else unit*sum(min(2*z,x)for x in sides);lower=min(min(signs[::2])+pos,min(signs[1::2])+neg)
   else:lower=min(signs)
   return c+((v[dim]+lower)<<2)
  if symmetric:mid=tuple((x+y)//2 for x,y in zip(vertices[1],vertices[2]));vertices=(vertices[0],mid,vertices[2],vertices[3])
  pairs=tuple(combinations(range(dim),2));splits=split_pairs.setdefault((dim,symmetric,region,interval,fixed),{});pending=[(vertices,int(symmetric),1)]
  if interval!=(0,8)and dim==2:ends=tuple(tuple((q*x+(8-q)*y)//8 for x,y in zip(*vertices))for q in interval);pending=[(ends,3,1)]
  if region>=0:
   def midpoint(i,j):return tuple((a+b)//2 for a,b in zip(vertices[i],vertices[j],strict=True))
   if region>=5:
    if region==5:base=(midpoint(0,1),midpoint(0,2),midpoint(1,2))
    else:corner=region-6;base=(vertices[corner],*(midpoint(corner,j)for j in range(3)if j!=corner))
    apex=vertices[3];low,high=interval
    if interval==(0,8):pending=[((*base,apex),1,1)]
    else:
     def slice_at(k):return tuple(tuple(((8-k)*x+k*y)//8 for x,y in zip(a,apex))for a in base)
     lo,hi=slice_at(low),slice_at(high);pending=[((lo[0],lo[1],lo[2],hi[2]),4,4)]
     if high!=8:pending.extend((((lo[0],lo[1],hi[1],hi[2]),4,5),((lo[0],hi[0],hi[1],hi[2]),4,6)))
   elif region:corner=region-1;part=(vertices[corner],*(midpoint(corner,j)for j in range(4)if j!=corner));pending=[(part,1,1)]
   else:left,right=midpoint(0,1),midpoint(2,3);cycle=[midpoint(i,j)for i,j in((0,2),(0,3),(1,3),(1,2))];pending=[((left,right,cycle[i],cycle[(i+1)%4]),1,4+i)for i in range(4)]
  if fixed:
   q=1+2*fixed[0];div=4
   if dim==2:rows=((q,4-q),)
   elif len(fixed)==1:rows=((4-q,q,0,0),(4-q,0,0,q),(0,q,4-q,0),(0,0,4-q,q))
   else:r=1+2*fixed[1];lo4,hi4=max(0,q+r-4),min(q,r);rows=tuple((4*(4-q-r+p),4*(q-p),4*(r-p),4*p)for p in(lo4,hi4));div=16
   vs=tuple(tuple(sum(w*a for w,a in zip(row,col))//div for col in zip(*vertices))for row in rows)
   if len(fixed)==1 and dim==4:a,b,d,e=vs;pending=[((a,b,e),2,2),((a,d,e),2,3)];pairs=((0,1),(0,2),(1,2))
   else:pending=[(vs,2,1)];pairs=tuple(combinations(range(len(vs)),2))
  def with_lower(v):p=vertex_credit(v);return(*v,[None,p,0]if munit else p+linear_lower(v))
  def cached_lower(v):
   x=v[-1]
   if x[0]!=deals:x[0],x[2]=deals,x[1]+linear_lower(v)
   return x[2]
  lower=cached_lower if munit else(lambda v:v[-1]);pending=[(tuple(map(with_lower,vs)),d,k)for vs,d,k in pending];checked=0
  while pending:
   vertices,depth,shape=pending.pop();checked+=1
   if munit:
    deals=marks.get(shape)
    if deals is None:x,y,z=map(sum,zip(*(v[1:4]for v in vertices)));deals=tuple(mark_choice(q,w)for q,w in((x+z,z),(x+z,x),(y+z,z),(y+z,y)));marks[shape]=deals
   if len(vertices)==4:
    a,b,d,e=vertices;w,x,y,z=map(lower,vertices)
    for i,k,paired in terms:support=entropy_support((a[i],b[i],d[i],e[i]),paired);h0,h1,h2,h3=support;w+=k*h0;x+=k*h1;y+=k*h2;z+=k*h3
    for i,neg in biases:h0,h1,h2,h3=clip_value((a[i],b[i],d[i],e[i]),neg);w+=h0;x+=h1;y+=h2;z+=h3
    if min(w,x,y,z)>0:continue
    if depth>=12 and clip_blend(vertices,(w,x,y,z),biases):continue
   else:
    v=list(map(lower,vertices))
    for i,k,paired in terms:support=entropy_support(tuple(p[i]for p in vertices),paired);v=[w+k*h for h,w in zip(support,v)]
    for i,neg in biases:v=[w+(h)for h,w in zip(clip_value(tuple(p[i]for p in vertices),neg),v)]
    if min(v)>0:continue
    if depth>=12 and clip_blend(vertices,v,biases):continue
   if depth>=70 or not pairs:raise ValueError('unproved entropy simplex')
   split=splits.get(shape)
   if split is None:
    def distance(pair):
     p,q=(vertices[i]for i in pair);x,y=p[0]-q[0],p[1]-q[1]
     if dim==2:return x*x+y*y
     z,w=p[2]-q[2],p[3]-q[3];return x*x+y*y+z*z+2*w*w+(y+w)**2+(z+w)**2
    split=max(pairs,key=distance);splits[shape]=split
   a,b=split;p,q=vertices[a],vertices[b];midpoint=with_lower(tuple((x+y)>>1 for x,y in zip(p[:-1],q[:-1])))
   for branch,j in enumerate((a,b)):part=list(vertices);part[j]=midpoint;pending.append((part,depth+1,2*shape+branch))
  return checked
 def add(terms,key,weight):terms[tuple(key)]+=weight
 def subset(mask,dim=4):return tuple(4*int(i in mask)for i in range(dim))
 def hb(terms,key,weight):add(terms,key,weight);add(terms,(4-i for i in key),weight)
 def case(eta,scores,b,o,j,t,branch,marked,region,interval,pair,fixed):
  beta,_,tn_,_,kappa,*tail=scores;xis,gammas=tail[:3],tail[3:6];deep_counts=(tail[8],tail[46]);deep_biases=(tail[9],tail[47]);marked_weight,marked_bias=scores[53:55];reserve=tail[-1];horizon=o-2 if o>=4 else int(o==2);oh_=min(horizon,3);deep_out=horizon>=4;deep_in=b==1 and j==1 and horizon>=3
  if o>=4:o=2
  in_horizon=min(oh_+1,3)if b==1 and j==1 else 0;a=(F(0),F(1),F(1),F(1,2))[o];kind=(0,1+int(j==1),3)[b];cz=1-eta[o];constant=-beta*j-reserve-scores[11]*(t-int(b==0 and o==3));constant-=sum(xi*(b*int(kind==i)-int(o==i))for i,xi in enumerate(xis,1));constant+=six_count*(deep_out-deep_in)
  if in_horizon>1:constant-=deep_counts[in_horizon-2]
  if oh_>1:constant+=deep_counts[oh_-2]
  eligible=b==2 and t;constant-=marked_weight*(eligible-marked)
  if fixed:constant-=len(fixed)*rank_rates[kind-1]
  if j==2 and o:constant+=rank_rates[o-1]
  terms=defaultdict(F);biases=[]
  if j==0:
   cu,cv=eta[kind]if b else F(1),eta[kind]if b==2 else F(1);constant+=cz+cu+cv;line=[F(0)]*4;az,au,av=subset([3]),subset([1,3]),subset([2,3]);L0,L=(F(1),(0,0,0,0)if o==0 else az)if b==0 else(F(0),au if o else subset([1]))if b==1 else(F(0),(0,0,0,0));wu,wv,wz=1+int(branch==0)-cu,1+int(branch==0)-cv,-cz-int(branch==1)
   for i in range(4):add(terms,subset([i]),-1-int(branch==0)+int(branch==1))
   if pair and oh_==1:constant-=kappa*F(827,1024);line[3]+=kappa*F(1251,2048);hb(terms,(0,0,0,2),-kappa)
   elif pair:slope=F(-19,64)if oh_==2 else-1;constant-=kappa;line[3]-=kappa*slope
   elif region>=0:
    fraction=kappa/2 if marked else kappa
    for i in range(4):add(terms,subset([i]),-fraction)
    if region>5:
     corner=region-6
     for mask,weight in(([corner],1),([i for i in range(3)if i!=corner],1),([0,1,2],-1)):add(terms,subset(mask),fraction*weight)
    elif region==5:constant+=fraction;line[3]-=fraction
    elif region:hb(terms,subset([region-1]),fraction)
    else:constant+=fraction
   if b:
    for mu,corner in((au,1),(av,2))[:b]:
     for mask,weight in((az,1),(subset([corner]),1),(mu,-1)):add(terms,mask,-kappa*a*weight/b)
     biases.append((mu,-gammas[kind-1]))
   for mask,weight in((au,wu),(av,wv),(az,wz)):hb(terms,mask,weight)
   if eligible:biases.extend((field,-marked_bias)for field in(au,av)[:t]);line[1]-=kappa/2*(t==2);line[2]-=kappa/2;line[3]-=kappa*t/2
  elif j==1:
   w=eta[kind]if b else F(1);az=(2,0);L0,L=(F(0),(4,0)if o else(2,0))if b else(F(1),(0,0)if o==0 else az);line=[F(0),F(0)];constant+=cz+w;h_weight=-w
   if b:
    line[0]+=-kappa*a+tn_/2+(kappa*((F(9,20)if deep_out else F(27,64))if oh_>=3 else F(3,10))if oh_>=2 else 0);constant-=tn_/2;biases.append(((4,0),-gammas[kind-1]))
    if o==2:chain=tn_*(1-F(1,2**oh_));constant+=chain/2;line[0]-=chain/2
   elif pair and oh_==1:constant-=kappa*F(827,1024);line[0]+=kappa*F(1251,4096);hb(terms,(1,0),-kappa)
   elif pair:constant-=kappa;line[0]-=kappa*(F(-19,128)if oh_==2 else F(-1,2))
   elif o in(1,2):weight=kappa;constant-=weight;h_weight-=kappa;add(terms,az,weight);add(terms,(0,4),weight);add(terms,(2,4),-weight)
   elif o:
    fraction=kappa/2;constant-=fraction;h_weight-=fraction
    for field,weight in((az,1),((0,4),1),((2,4),-1)):add(terms,field,weight*fraction)
   else:h_weight-=kappa
   hb(terms,az,-cz);hb(terms,(4,0),h_weight)
  else:
   az=(1,);L0,L=(F(1)if o==0 else F(5,4)),(0,);line=[F(0)];cost=F(5,8)if marked else F(5,4)if o in(1,2)else 1+a/2;constant+=cz-kappa*cost
   if o==2:constant+=kappa*(F(1,20),F(83,256),F(1,2))[oh_-1]
   hb(terms,az,-cz)
  if marked:biases.append((az,marked_bias))
  if o:biases.append((az,gammas[o-1]))
  if deep_in:biases.append(((4,0),-six_bias))
  if deep_out:biases.append((az,six_bias))
  if in_horizon>1:biases.append(((4,0),-deep_biases[in_horizon-2]))
  if oh_>1:biases.append((az,deep_biases[oh_-2]))
  for k,cap in enumerate((6,9,12,15,18,21,24,27,30)):
   credits=tail[10+4*k:14+4*k]
   for field in((au,av)[:b]if b and j==0 else((4,0),)*bool(b)):
    biases.append((field,-credits[kind-1],cap))
    if in_horizon>1:biases.append((field,-credits[3],cap))
   if o:biases.append((az,credits[o-1],cap))
   if oh_>1:biases.append((az,credits[3],cap))
  coeff=-tn_+(tn_/2 if o==2 else 0)
  if oh_>1:coeff+=tn_*(F(1,2)-F(1,2**oh_))
  constant+=tn_*j+coeff*L0
  for i,weight in enumerate(L):line[i]+=coeff*F(weight,4)
  signed=[];lanes=[];flag_fields=(au,av)[:b]if j==0 else((4,0),)*b;incoming=product((0,1),repeat=b)
  for flags in incoming:
   for sign in range(2 if o else 1):
    extra=[]
    for x in range(len(line)):
     z=F(az[x],4);v=F(0)
     for i,field in enumerate(flag_fields):e=flags[i];q=F(field[x],4);c,u,w=signed_rates[3*kind-3:3*kind];v-=c*e+u*q+w*(1-q if e else q)
     if o:c,u,w=signed_rates[3*o-3:3*o];v+=c*sign+u*(1-z if sign else z)+w*z
     if j==0 and b:
      chain=tn_*(1-F(1,2**oh_))
      if b==1:e,=flags;v+=tn_*(int(x in(0,1))if e else 2*int(x==1));v+=chain*(1+(x==3)+(x==(2 if e else 3))-int(x in(1,3)))
      else:e,f=flags;v+=tn_*(1+max(e,f),2-e,2-f,0)[x];v+=chain*(1+min(e,f),1+f,1+e,4-e-f)[x]
     if sign and not b and oh_>=2 and(pair or j==2):v+=kappa*(F(1,2)-F(83,64)*z if oh_==2 else F(4,5)-F(41,20)*z)
     if oh_>=3:
      if j==0 and b and not sign:v-=kappa*z*(F(9,20)if deep_out else F(3,10))
      elif not b and(pair or j==2):
       if deep_out:v-=kappa*(F(29,40)-5*z/8 if sign else 49*z/40-F(1,20))
       else:v-=kappa*(1-z if sign else z)*F(3,10)
     extra.append(v)
    if flags[:len(fixed)]==fixed:lanes.append(len(signed))
    signed.append(extra)
  count=b if j==0 and oh_>=2 else 0
  return prove_simplex(line,constant,terms,biases=biases,symmetric=j==0 and b!=1 and t!=1 and region<0 and not fixed,region=region,interval=interval,signed=signed,credit=(count,oh_>=3,kappa/(2*count)if count else F(0)),marked_rate=kappa/512 if eligible else F(0),marked_sides=eligible,fixed=fixed,lanes=lanes)
 def prove_combined(eta,scores):
  need(len(eta)==4 and eta[0]==0 and all(-2<=x<=2 for x in eta),'signed car');need(len(scores)==57 and min(scores[:5])>=0 and scores[-1]>0 and scores[1]==scores[3]==0 and scores[-2]==scores[4],'dual coeff');need(scores[11]>=0 and scores[12]==0,'dominated');total=0
  for b,o,j,t in product(range(3),range(7),range(3),range(3)):
   if not(j==0 or(j==1 and b<2)or(j==2 and b==0))or(b!=2 and t):continue
   if((b,o)in PART_ZERO)!=(part==0):continue
   for branch in range(2 if j==0 else 1):
    for marked in(int(b==0 and o==3),):
     regions=(-1,)
     if b==0 and j==0:
      if o==0:regions=range(5)
      elif o:regions=range(5,9)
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
        for fixed in product((0,1),repeat=r):total+=case(eta,scores,b,o,j,t,branch,marked,region,interval,pair,fixed)
  return total
 mrates=((82,-595),(56,-313),(29,-136),(0,0),(-33,114),(-68,217),(-107,312),(-150,405));need(all(F(16-i,12)**256>=F(2)**c and F(3*i,16-i)**256>=F(2)**s for i,(c,s)in enumerate(mrates,1)),'marked resolving incidence weights');edges=[(a-b,v-u)for(a,u),(b,v)in zip(mrates,mrates[1:])]
 need(all(a*d<b*c for(a,c),(b,d)in zip(edges,edges[1:])),'increasing')
 def mark_choice(q,w):
  lo,hi=0,len(edges)
  while lo<hi:
   m=(lo+hi)//2;a,b=edges[m]
   if w*b>q*a:lo=m+1
   else:hi=m
  return mrates[lo]
 d=100000000;eta=[F(x,d)for x in(0,73878689,39143918,10838803)];scores=[F(x,d)for x in(14490731,0,10689945,0,0,23656,11734,10562,-20690946,18688302,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,69627809,0,0,40009875,0,-18204325,0,0,0,5244739,14213888,-34232691,0,0,0,0,0,0,0,0,0,4762503,0,0,0,1)]
 signed_rates=[F(x,d)for x in(0,0,0,0,0,0,0,0,0)];rank_rates=[F(x,d)for x in(3776474,1354005,573306)];six_count,six_bias=F(-4594684,d),F(18378736,d);checks=prove_combined(eta,scores);saving=sum(scores[i]for i in(0,3,4));cap=F(cap_numerator,10**20);coefficient=1+1/(2*cap)+saving/3
 return{'checks':checks,'local_reserve':str(scores[-1]),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
