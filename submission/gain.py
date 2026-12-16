from fractions import Fraction as F
from itertools import product
from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
from base64 import b85decode
def need(c,m):
 if not c:raise ValueError(m)
def unpack_chart(payload):return decompress(b85decode(payload),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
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
def semantic(part,cap_numerator,bias_numerator):
 need(part in(0,1),"entropy ph")
 if not _SEM_CACHE:_SEM_CACHE.append(_semantic_verify())
 checks,saving,s0=_SEM_CACHE[0];cap=F(cap_numerator,10**20);bias=F(bias_numerator,10**20);need(0<cap and 0<=bias<F(1,2),"cut cap");coefficient=1+(F(1,2)-bias)/cap+saving/3
 return{'checks':sum(checks[part]),'local_reserve':str(s0-saving),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
