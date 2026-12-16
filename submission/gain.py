from fractions import Fraction as F
from itertools import product
from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
from base64 import b85decode
def need(c,m):
 if not c:raise ValueError(m)
def unpack_chart(payload):return decompress(b85decode(payload),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def _semantic_verify(part):
 from functools import cache
 from struct import iter_unpack,unpack_from
 D=10**10;SL=1<<42;QL=1<<62;RL=12480800;ONE=D*RL;RESERVE=1
 WEIGHTS={0:820021986,1:490593300,2:669768012,3:-261238784,4:2089782251,5:-25076816,6:-88868528,7:152734735,8:14428077,9:0,19:196934704,20:2946874569,21:-63660470,22:-1536730971,23:-222864402,24:74034608,25:0,35:-250295882,36:1928616601,37:25142912,38:-146714088,39:248400938,40:12092960,41:0,51:-513011831,52:-20011520,53:-769259789,54:232634230,66:67011052,67:-264318135,68:-97614600,69:2787731,70:-217040409,71:-1008845202,72:265164476,73:1213965469,74:177038986,75:-268237752,76:-390617618,77:295314779,78:-23577907,79:9076947,80:59402419}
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
   if not b:J=(RL if j==2 else 0)if not o else RL+(z*24727//31202 if out==2 else z)
   elif b==1:
    J=u if o else 0
    if kind==2 and o in(1,3)and tag:
     J+=(RL-u if flags[0]else u)*6475//31202
     if flags[0]:J-=u//2
    if kind==2 and o==2:J=RL
   else:J=sum((v,u)[:t])//2-3*sum((RL-v,RL-u)[t:])//8-sum((RL-v,RL-u)[2-tag//3:])//8 if tr else 0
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
 def att(o):return 2 if o==7 else 2**(o-3) if o>=4 else 1
 X,Y=19281731*SL//10**8,22565601*SL//10**8;P=(X,Y,Y,SL-X-2*Y)
 need(min(P)>0 and max(P)*2<=SL and max(P[:3])*2<=SL-P[3],"hull")
 def rank_positive(cf,data,W):
  A,(a,_,c),cu,cv,cz=data;b,j,o,*_=cf;u,_=fixed_margins(cf)
  if j==2:return int((A[0]*SL+c*psi(SL//4)-(0 if o else 68000000*RL*SL))*QL+cz*sum(x*y for x,y in zip(support(SL//4),(3*SL//4,SL//4)))>0)
  if not b and not o:cu+=RL*W[2]
  def extra(x):
   t=abs(2*x-SL);a=b0=0
   if not b:
    a=QL*max(0,min(34000000*SL,600000000*t-50100000*SL,201000000*SL-804000000*t))
    if o and o!=2:
     y=max(SL//2,min(m,2*SL//3))if o==7 else 59*SL//100;b0=W[2]*((SL-x)*(QL+loglo(SL-y))+x*(QL+loglo(y)))//att(o)
   if b and not o and cf[4]:
    p=SL-x if cf[5][0] else x;y=max(SL//8,2*(SL-m if cf[5][0] else m)//3);b0=W[2]*(SL*QL+p*24727*QL//31202+((2*SL-p)*loglo((4*SL-3*y)//7)+p*loglo(y))//2)
   return a*RL,b0*RL
  todo=[(0,SL//2),(SL//2,SL)]if u is None else[(u,u)];count=0
  while todo:
   l,r=todo.pop();m=(l+r)//2;p,q=support(m);f,g=support(m//2)
   def bound(x):z=x//2;return(A[0]*(SL-x)+A[1]*x+a*psi(x)+c*z)*QL+cu*(p*(SL-x)+q*x)+cz*(f*(SL-z)+g*z)
   cost=0 if o else min(68000000*SL,max(0,191000000*(SL-l)-51570000*SL,1608000000*r-1206000000*SL))
   if min(bound(l),bound(r))+sum(map(min,zip(extra(l),extra(r))))-cost*RL*QL>0:count+=1
   else:need(r-l>=8,"rank");todo.extend(((l,m),(m,r)))
  return count
 def prepare(cf,data,W):
  A,(a,b,c),cu,cv,cz=data;u,v=fixed_margins(cf);L=[x*QL for x in A]
  if not cf[0] and cf[2]!=2:
   for i,p in enumerate(P):L[i]+=W[2]*RL*(loglo(2*p)+(QL if cf[2] else 0))//att(cf[2])
  if u is None and v is not None:L[1],L[2]=L[2],L[1];u,v=v,None;a,b=b,a;cu,cv=cv,cu
  return L,(a,b,c),cu,cv,cz,u,v
 def flat(cf,data):
  L,*rest=data
  if not cf[2]:L=[x-68000000*RL*QL for x in L]
  return L,*rest
 def cases(cf,data):
  if cf[0]:
   yield flat(cf,data);return
  A=[(-650100000,549900000),(1005000000,-603000000),(34000000,34000000)]
  B=[(0,0)]
  if not cf[2]:B.extend([(139430000,-242570000),(-242570000,139430000),(-1206000000,2010000000)])
  L,*rest=data
  for i,x in enumerate(A):
   for y in A[i:]:
    for z in B:yield [w+RL*QL*(x[k&1]+y[k>>1]-z[k==3])for k,w in enumerate(L)],*rest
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
  if cf[0] and not cf[2]:
   need(cz==ONE,"discount");v0=max(0,min(68000000,(117800000*SL-1200000000*abs(2*p4-SL))//SL))*RL*QL;m0+=v0;m1+=v0;m2+=v0;m3+=v0
  if side:c=0
  d=2*ONE-cu-cv
  if v is None:
   m02=min(m0,m2)
   for x in(l,r)if l!=r else(l,):f=psi(x);need((SL-x)*m02+min(x*m1,x*m3+c*f)+d*entropy(x)+a*QL*f>0,"rectangle")
  else:
   w=d*entropy(u)+a*QL*psi(u)
   for z in(max(0,u+v-SL),min(u,v)):need(w+(SL-u-v+z)*m0+(u-z)*m1+(v-z)*m2+z*m3+c*psi(z)>0,"segment")
 def planes(blob):
  from itertools import accumulate
  raw=unpack_chart(blob);n,m=unpack_from("<HH",raw);off=4+n*2
  val=tuple(accumulate(v<<21 for(v,)in iter_unpack("<H",raw[4:off])))+unpack_from(f"<{m}Q",raw,off)
  need(all(0<=v<=SL for v in val),"table");i=0
  for d,l,r,k,*q in iter_unpack("<10H",raw[off+8*m:]):i+=d;yield i,val[l],val[r],k,tuple(val[j]for j in q)
 def coverage(data,group):
  _L,(_a,b,c),cu,cv,cz,u,_v=data;need(0<=cv<=ONE and 0<=cu<=ONE and cz>=0 and c>=0 and b<=0,"slopes");start,end=(0,SL)if u is None else(u,u);one=two=start;mask=0
  for l,r,side,t in group:
   need(start<=l<=r<=end and side in(0,1,2),"slab");need(data[1][0]>=0 or not l<SL//2<r,"kink")
   if side!=2:need(l==one,"first cover");one=r;mask|=1
   if side!=1:need(l==two,"second cover");two=r;mask|=2
   check_plane(data,l,r,side,t)
  need(mask==3 and one==two==end,"domain");return len(group)
 need(3**15601<2**24727,"pair");W=[WEIGHTS.get(i,0)for i in range(81)];need(min(W[:3])>=0 and RESERVE>0,"multipliers");need(all(0<=W[i]<=D for i in(9,25,41)),"transfer weights");need(RL==12480800 and SL==2**42 and QL==2**62,"scale");need(sum(1 for _ in configurations())==562,"cfg count")
 weights=[0]*8
 for mask in range(1,8):
  for x in range(8):weights[x]+=5*(((x^7)&mask).bit_count()%2)
  weights[7]+=1;weights[mask-1]+=1
 need(weights==[21]*7+[7],"incidence");from collections import defaultdict;groups=defaultdict(list)
 for i,l,r,side,t in planes(";d?1A)LQ^|fxH=U=l?iQ6pA2;odK4WUgP_Hkz>gkyVcJ#Vj^}*qG~Y~XR6XO477i|H1`^ph$rmPp%;Agiw2G1kqbhwO}p2R4MT)-KK<%r4T7rJ8tH>&@QuyK{=i<IvuLjUsk6w?`(4ki>FCVkNeT>8fP-b662zV=5KQ|${0^h74ew=*kQG^F?!A47qL&AEcYm`pU&?7FU$g)lgbyEjS+jM10zP}T#0~D|dfP?JMjy;V-4EaB&F8O3D@jNBr*CDVJH72H&TbGJrTM~X0KgYB<o(j}QJ|x(nuV%Ff&h()AomHtKQV7WY5B(QiG5B11zF>c4E=0yjtPJnE-yn)7JNe{|0Jo`!Bou{zt94+Mz~b4K(l-6mjXKHK`~aW5k4~odJo0GZTj3UBtLLWq&V&ev+kM6!biEBMJi&N;9DPQuvwARkhS~O0mLe{Bb^YJJ?tZcn_6hnFEz(`{@$0z0;472P_%3y?ferDRyU247lR2@b!gtaE9=tVfPxu48w5FVXJz~S`2$B=`5;miJVdO^UFwfq)q?j=xQ@B%`0SiI>;Z{+#!b`ez@~s39B)JJZ9vGk#LZTN41TPf*~}tkT1S*nWf>#iOabOY04i&n>nJR1*3ls#clu=Q(2S5*-5r+tWdqyKZJhUP3LjKPM5I5YIWsYP>xB2Eb1%n^{0O@Y=X9)ODHs}TLMdfW#wQ>V-%!tT0?`AG4~~i<I?3Zn8h<HcC(L#=oh2ZPiQ$;_(%iv{0dCg?P5+Qp(pIkq7rNN~y1At2Paec@i&!3$1p#MKgh{QLBg6>IQW!(x2;ZZ@YNaV(B_k+@vF61=#q(?{>`LQ|a&#74k17Q#+#66PR}{*QbLO4}V#O^3=!ka<u@g2nod&*aGq#Oui=qJdXqEb^joiL*5Y|Cx6Qj!q*A<@)==|&{afuP_Cdac)Q&J3ebGMG|yfm@19^0r7AQ-i`nt}{ozN8s6>b*k&KJ}=ZQ?~2B1H;ibvK}QNl5K|^hBk)?-DK3U4uv6PCtaMJtORTU95}8L!3|n@P_iRrsX)<UV0S{eAhZN>uCWhDC?aZk(x=_}L!IRI<>%J)S_4TA^aw`LM}cmZXQ}HH1Q5O+dD4(V32kLbrGV*G`*LL_;HWRcIWeBh3#b9D_|*^|xAabqWdS(iuk7YE#X62dx!jyQU@$KCS|6P5J9*_jFA7`Zm=JxMSP3`4&^ff8Idv~yM55iLuNpTP=c)I3qf?^KfHEvPoQGuQX{EAMFc$XX$Vfe)-fR`kAwiA`?0NiSl(d0al7cVeTArjTLAmTb9`46_twXTj3IGBrGXO3MML~-28K2+7*6n)yl6oc@pD)hnGC-KnYpOntZdo<?JDB5Q!0!jYn^II4O6xumKzhcV<2a@GfgqZ3BLDwMUGY?m^@z{cn3sH*F=`Z2kqg8@%B`Sys;rQCBDjEwFr+{5nDmawsgPa><hWa;q-y^2rJ>IfCxqDdIBUoNaULSOV`m_+_DIu{GP&1xB^N~s*Dgjy&i5}NFh)~Da@jL<jzO=K!$O@Dr?pq`eQ?rz(@Thy*pkgKE66@@H#ZklE8dZbQK~K#;Sl<s-Q`1PHbFT8!dZj1W!s;x0s|X3-UEG52XN77gjn5Hz;n9G{2X5o;XxNe3~HA<iPwZ7(ePm)ot_`Cb9({*S$))T|MJ4LVvQ13<*Ib6!jyd#2e6%cmw}Ug?X0twBO9TZ(aOb8T<-qozI(~hHji=W*0$EU7!tRI{F=BnHTJP@8{o8ach2D-9y{lgE{feIv25RwZl!8=ZklM>0J~Jxq^B<bs0^|hpN)1f{qWYZ|43aTGFfFq4@0hC++2H%z&32I&;vhk63r5lD$|pTme4QirjFQRPW(~(A}^W`f&hNCRr{Q2`YlwTnaBSgXp_kox#SJ67PLX6CG%mdY6cFK5c^$gjCB=9#~vkb><3HFcF`h3Pgp-Tmv%;ag2y-$x=#i$n*Z$;P3Y{xI+(KR69c2fpa;JToZPkERW?0l6SQ=>yV`Z^SBYV=mjg~y_AcFpTasOt2TYE@0l86@=`S;)b}IYd+ZPmR_PJVYn0h5S5AFA~JGI<mN<E<;<YsOM94|ohIvjh7t@wx-U@kkU^nvuaFAwr(WJie?rFm_A1ftm7*Oc7&>^E9RcP^;kPYXDo<NuX<E)Aq|-fTvng;D5AT!}0j9|b1<x2XL8-KU=*-q5YZ;P;Q1@YtP;sm0La1J!lfen>nL0IBWBub+_zi*v)4=7y3wD``QW4l0FW_ZwVVA}6-3R$sEvPL6R>g}*HQou4-lKwKY9e*{84AXyilC{<6ZS;;GL?;$b<PE>(Ew+3%Cr5>j76q188`P>KhqF_=wJB&+ee}v6ru@Ky)R}$N;>;+Uy7Xd_BNkVtvX&SerC<efoCeU`={B_o|`(2e^R`MIE!wco!zL3c|1dvF83pObiVJbd$7CJ41o5J$|RJD`elu^ra3=tXXk;ya0GbmoTh`3bz<cLTld=2j8BA5UyIN$zNKyp_f#*tnRKgprRnG9&uUdW>43&H~e_H(}uI#i>prf-33#!H|27l8G{UK>H?*w<dH&Gb*8(zJ@hy+z(uJ9NGlJ*ywStf!)ZKs)(8n1(dS3E&bUH}w^(*2u&ueS}#6K6>{o5R>-=hWW^y*2fG!*{_QTkJYDYBPR?1k3sP=p3%qEdb|OWKLec9B3{1e(gciKm*GbiyJG*`M@QPN=;1m_h*WH^V_nhJfB0hPgM9Z;26?BC$t3p~=nB<3yYbujY+uQQIjI2GJsi;{$-ohkGE|X7d?F3+rxx}=HA93<j=0|llM9QnCM{hF0^qFv;nPU(t;h-2aBin{G_?W(=9LIW>dPVQC1Hc2HPy_oxB%ovIk&#eEY4_`x8WY~6;p8E^^eT(2;e_s{JYR9VaW2hBjhzYz-;uSjbqVyI8~dBkMD<Es2Zh)#<u7V(eJ`?QRt4bn|osHB{IJGwUwp`L-3GTTF<SxClZi2^BV$zjO)cvq#oIwHYO*$Ft#4n@?%+^1-MwTUMssf5gjf1YgUvBIar>brVB>n-HHkEa-Vt_=q1Q%!Jc;O?DM64Os(Y_^jukwk*^?p{>1{iOrVrjS;}UNm2r$6|6P>Ltk#<|P5hWd_mZQfHN?Hu1V;NKX0e<Q3Y=x{+FZ4djwK=odbfk&-rNImXA10^;bw?yRz0%`)yfD?TykA0%QbJmgZKO2IelB;Fj+a~qkgSxWJNY?LCU(<^c$+y#`_qmGHVVKLr?9lo3OIN)3cYd3+VLA(aXU8Sg`lLTKFKu<fy{jfXVXT*?1GBH`4n=@G93j7^`>C9$+~$PN3icgiH<hT6n(rOEiJRz^C$b5Z)O#7)bs}{Bih7@Ph#s!rKp3C5JY0vpfD5HYXL8nR~U0Mi~+Xk((TE&eA9<CJ4JI#<r^Ar{o32<}6moiio7GWCKDNL3pj1NDBy=0)&GS4j3-$#*TDU+W;)4<%JsrU(mgei?EPgPG@2Ll>e-o8V-{jzY-MuI}&BNQLMGd&V;dRfd=9B$eyi{U^zw1XKF!TeG5JDHMr8)b^2*_@!e3_<d*q0?#4)^M!M7J;LA9yU@A|ot=nAq56CR{kH5z74a2=N-Sj#Lc6yzr_8cwp<;y802oPU`3PjwfOxUn#iP*UuaVzycs5S!Ian~x-$QFWF-DFjr7CW^IYdTHAbm7>u2&TRaV*-5HKk*^Dp??Mjfmn@zY3n?TP19Pf;A#qNY|(w{_kY&<XX^Z`(N&@<k|fOAFdn{5&5{NW{0ewS#6$+YXq!c4vTQofFqRkMgVIs~gmB#qqs+AT70+e9eXKdA2ecN(Eoi`FuMzMRy*a84ipnbX(~{Et8-U8I=c$bM_x*|l2+rY?luH%YcBoa!{XG0uYjj6-*i(%gusK_`VF7|E5ON%#d~i4dXds1f*G4E_;gMv8Krye?GKrZ<0P&(8nufDN%0Afj9r!i1Ra#LCf6z2P0D(-m8vNhm4&SR1lobvJeMjn}unY6pe};KMf_eqa`Km2t8&9d1Sm+0?aCHf9kJO&BWGKf}EQwm9pV;tryZ|IU4QNA%;nCrtIf4wIIx$36Ds6g#0sP)&W3C+nS9`uT%9h4MLC=dKveJN~nkX4=M;SCz!x3SDVJ-Rr$+6d>F00y+#gdV^CmS;9VI0$Ze&D}r7&<40fxb^c3)&1={-kAC1DRnG&&Bq^_>3&js3VPWjZ}!}V%?MY9q0pJvdCo&i@ZS~Gao~z#1EYYPKed&D)!p|U$lj&*w-S3|8{hLg66lO(bqb&R#}dm;W7O{?ob#*9e5#8%5ogVUgVyqzFu4~aFEY*s~bKk2b2;Gr|ONfD-YVabq*t=e%pf`#3aM#X~VFkS8E3JG%o9oa1(u`zIj^?h=s+GA>s;Xq87Lz<BO_CHOko&&_v>}9<>{N!T&FBA~H~Dm%E_fqC3zwFPTGJ(v&PetzIzOVxwu9GtkC(%A;X49x=?LAl<l5K{Qq78C+m;b>|LDb}x1xRIfY)9>*>5H4+Qe5q}G|OBNuL1xJ<Gc@$?;CDFKg=#hR&mF9jLq*V01xm-0!5$=HPSG|?{5Us6-`KslXL+iUUTpUi4sh|<u<oADKZC-1f%cPRM2{LB$hbesCUEf@2eu?Ecg$8hMvXt7<5nh89tbU&N&!9S+Pdd9VxKpB>+Zbo{iVcbx4iKr&|4nBX+`bOmG-O(4NHwLfB?Sauj3qsxf2uy6*-8ru|GEQ*UuLWhax6xN;Szw@_Iz?@E<^_+Fo3nWl)%NZ_~N~6iP0*27;!ExxYSB4o>q{CB1ul7qJ5D?t{^A$k4lfph7iq&JQS%FVO~us;_g5hh*WA+&=a4~Z~e=hCd2~3OAM;GR})1?uETaD-hWK{Vc-{nR>S9j1t~PPh0=j^aPceeYcl&{T#7|6zI!zFPtOW;3+19w{X~&joc#w(C>mj#L5o?z!K7nCBHq?XG<m_4O+~M*<31AvXU}DoU6CDvfyIDwLvlmLLC63ylEecDqG@<z4l_OLObpH7Bfa!9bk~}3dT*t?nNYQJ+}V|1wGq;6GpW8~M}l4J$utGVk56WkzQt1tvNSuRSyTQm98{_|C<2%m99#&DsPCMZ{Y#6k|2lmR#B*U>S6eeElEC6FG>bI6xZ|{{W`jMae0bNT7hV2Cv$0W(c>lOwmXPIdWs+8|cK}}B+H(s&@fler1Bd*%zvW_!Vbe1}*l^l6^5K@|(6;tt)m6DNl=okevd=9e7|YZ~@o7W+tW%yFMEgWF3Z6MGvZGs2p@JIPtDZ`%dZ}@V8H9e<c5@vYMlR$pd_2vn1Aswt??L0G%5f-0be3!D@se)$30K_H)KhwSm<etFfR}mq2=(Q3P8?xl+kl<bdljnJ_~x)T4D)6k`Q4H;+t7)`8L#l+nWYW&^8_i_oo!t^ak$;1l>~%)V3GPz$ojL5Y$5oC4)QHMd)z_M)_iM^H^1ZXgHjQNw0%}bap}mOeT}TAXOhKhmi<}c+2ZUZTcQ!YC6%N*?hccaOy-THMZgy8nZavu9K(H=*I}w=(Nl2EL!haZglF3*6WS8-5DuJeuCe3IV@0BG+YP8EHopBKN*Gc=`u`U`mrr0rR3NXLg>Ig)f)0)HpO=3v%w{^1;}(OWP{YS{QT%Q4#pKMMCK72^wR7X+1mWr?1jomZuDY8psY+_GMx=`L1)nf$SVdz=qtx*3F#$p!@AYk_;+Q1zC%Vd@trh|E1Q*n(^P>|)@Kn`7X+4n;uq^~YU^>w(W!2B}{DB0r7g3iW%|A8G4EOC1;j<5iaRl>lp#T4rPKi`NIIXlgNt$82`f3B4((Pz&N836IHbM7S18zVfjxW{LBso11ap&%OKoIJ@!kSYNRFi9kUUYJ<^s{*P7E+LXERG#TkEh+dN<`ZjE^Ux}nr>wu3wuw~+Z0%zlx9zzn*FEv9h~WY!v#iA^|VLYkpp8E$c+{dPH*Mw-_kNl{H*&cd#eF;Q`xeH<pP+WCq1;`2}W^sC?F~w;{q!C2jX6Wfg$2NAG7b77J(O)G5tggA+(X0YEGF|^YPU)#l$==g3~?VbJ+iQ33KVA*d)hFo<BcEW#X5Ks5YsLS2N>OkS$h3^Q6YzMlvEnOl2~Vz!&GK6t*=#i;En0{pUTy*l++iiiy5?vSC?&1p`EZq`lpx3$lZOaLLp$(vpX{kJ4TM2GMe1tP>qQ1dxh_?<cDj9W-XFJ~J17@~82b&a8VO*WZpsL%IiZ7F*k&nR6uW*0_;0*-Bw5;xfU<Q>O$31>e`}0#2$UF19fW_VbvRY<Ux@M-~ODkX6uNdTcA8b(0RBgu+ha1;Ua8<ObL6(QY>k94^^ijUzQS(C$Ak8(MU=$Pm22J(*#yI5V*bx_Ik^e7yv>-ceihtG=l0{vj=%y<2(YRn^4zf#*Pfwwm5z7|ftoK`I$c?<6OUH?|X@LHAGUzGMAsn7zwi#e_xJ$gVvacE88f?c=~n%xU@Jo9vMpdY2n-W1y>~51O`9NaH2Z5S5NVo)0Xz9=HBe%7252TG9J-kYiu<i7EHwQ8}B})AJgXCTx}E>YUIjO7I5slO{Y+ToGa7R&MvjM26P?;Ixpuf);p{sMj?6BMsz(TX#69Tk$n-!dj~tA|kYiMz3gxxW$gJ;epNZ%>P^(|7GakD}A;^3oV6e5~iFOhxcFI>M5LO@9ziX{~oB!z9HRo@W6VdeN>ZM6ItOVn;(1wjSSvdzZ43sor9G2F%eWS2ptpSnuj+!XMCBa<I;4Zysg8E0;DTs1{#=}HnAd@O99dbz+;}nd3ctUgqPNjPWQ+ihGQp%n{t}&e50OfD{;)D&P+In%RyHYs8wM;%~%qi3rL4{5kh|I`9A=q3KarqfX1v4Xqny!<}@+QL6WzNB!Bn_MX;<D(%hW_+ZEka7EH^_hYX#Wt!8W|0rX|XJxuIw<IO(EhG~zxV%x5{%lYAo0&U702acGTcHv7I3d_$-#GxKV>-B&s!-p4+Hp*UFS4YgKJj_{mNt)TcUO1$W={8(H@(lU0WlEJca+867*ms+5z>(!&s(Je;Wo!16zt85zNul}mN&t^{k_jbP_qB(Hmi0Qq-`4CabI79JAqq1{;xy3U;iPCa$Z~99*2KgHT4!VN=u+Rm$Dv)`^IiH|ox0S}T~42H6cbwe9D@lV&#?M_AEo+EVP0*`(*Hz)>Q6PZBiE~kxRbZ`z`sWYAp-DHcQQJqUS@r$dP?8HwsU&N36ay)>lt2@9wei0BS3N?m|ZOY*Yn+TLaOSen^Eez2v-Vskibc7#{zf>Wixd!X3s1_Wd`n{2TqG9rghCOUXRrS*5EbIt&oVWyeve;#vDo|#3d>JB$$vhV;J0VK=F*<ATG-aGtEHcR1^NNW4qMko-AWlrikKSW)G>%70mPTEq9@kM{{qq#L$!OS2mrP%lXg^K8)=@y%t6&nVycfP=Lrs#2p?|e_I3VCoV%A^Z=ug_6^(h*<vj>hm*?MPq2q`{P%hF90kTfPzwdk0?-(&Uz<UVbhKoltH&3_#>MJ3f0_a_rXjH3C_cY|!qCnktu9leVjEGfq*G;oegoxe4VuLvIDn$g{j#y1?Z!^tEjrQ7y!a@p!_6La59>T12%4THLX3Jz6?0O;%|F`9l)?u3nSf?=0z+Re6x~ee!9z;dc~z9pj2z4$JmTLC9QSx>A+*3Dz>FKnq7FwlMMQwnvNFBQNnMh|L>`q=609*ehvz-3YuLs5)K`9kh%Kg$#PtbodgDNiDaGjuTg7zHU7Vu@jt9A_hh+VR%vaJ3F=Z1kdtc{$VPMq@Q{0x7Gv`e`ukj*dfi&y9DR-m~tB_?vdw*bnryJ7tkxp(Qxl35rb@;@Q?}Aw1#0ZEIQN_+1WA+4Njdc#uI)HtUVw~>RlfR<JQY_-C0@FXCyVWZ_ECy*k3py<}_pF5ifh*7umERhU$<CTQq-P(N$CdSD35CM?(C!3OBk48Z-};Av;61$^);U6fhq07Aj<%D%*kt}42zMSDBx+&3v0|%kl&IBxMz=q>RJ;7i-ZJ82`DsP#Ce$ZsC&Cg}VISjN9)lwUM2HSSBGA@h#`GWix}Ip9;B{@3X5Sh5DuA0?bjE$Sb9Eu%RUm~EP$23YvHrOWtUAXqVM-J<)S}L14A+wIakSpm?uW%ed6$IxTW6zO2Jc+3_@4rxN6oxBx7&8ui2e2JBB#KNZV5<&w79O$Yt(Vb)gv~<m`NTI=B2X-KR73r`_tw(8ok10l&bZ6?oQ-I?A9p-TUfxKkqfG8Cg5^su|qamW{Jv|9#kl$3ow@zoS!B=@U(~)UpESLedJV_o$5Wjka^4T@TR($YOY(?tM1S3tlP#Mqe{*<)K&6>wUy@PTE#0`8^W&t?AdI}iU*>uwh*gyZuwuUZV8!VI$wX7u#*7-$1GW9k&0<p+%h>+*~i1iio$$>3ZAIH&-@<X!{;&LgA#{5(dIv#hDf=gOrNx#>I#)c5y&QVV`nV-!zv&kNvNzUD<|syl;SEa=BZl|(&`>?g>ry`GLfdEsJQmuw^nZ+VBp&O>dBq0`CGcFqxk`8fBcOne@yUu3FNA(lVm*HzJvqVv!0=Lo~1eMje|u_2Vly2tV7sl)lcuk(L#<<p%Nb2l^k_e5n*Z?;8oSGQjS7IZ7ECW_dLm<$=k2c-sE837qA}{&MfjS9o%Bi#t&}}IKb&REqmNOT)*es;LC^7>ezRR(BMd4$FBF>F<Gev{LEZq7;9qwTDGXJRBca|T$7eD(YE4$KK9H^>s!1Rpb&LrZ9b;!>=DstwBA7HxCZu0frHHH0|b#<8}?z*7kdDso?I7>3(wMK$k|4FjaGLs1$Ak?okbqXg#<vJtSkul3EKk<@)iOCXI^Y&pLz|rV_BH%4eB+UiTSWNyZ^at#nlikNcfWQ+K&<pIppGEpc1{sKPzamX`2za^;7c;Ufuhr4|Mdx?`nCnZqy^sV&L1%9|WnnSal;094b?io9~zVBSpI6F<fQVjn3ZDp4A9^Yiv&&*s}Q2dzU$+XWn?%PN<&>+hMkS^bnnYn-S*CmImpK6`xGBkt+XE!+zGLz_=6=1XR9^h7{#pZj@fB>T9`}9tde4HIJ8XMZi(3-4Sx5OuBM@X?=C0`WvvV90EjMsOvrs8`Z)M*_I|UYZAeo<2>5;+YDCiiQ8WRG>AY#d@OUUirSL16BHA9Ptvs2FNE%r3(dTya#yd^BIjuNY}Dj9m1V=whhDj+E1%1QG(^G1GEjuy4Qb0g67O+5PM#VHvjhuZH@6-(18=l|Opuy546)zL(@oCFHcLpCI|za$LQ;7B-TuOYty$*wG9onY1UDIXnPvegX=iN;A%o8T>>mx1q@JJrVZ&8XG~e+ecl^Akn&W_wv=hUNHA|X_zPev4ay2?OQH(|0+%<w3S3SnG7ElH#uq%TpSQP@00Q)zBm7mVSo&Wawg^t;yvKn<FiYOR3{m;OOfUlQ7Is^7-ANgcRrqf)@4ZJ7!<7os)MDKw{!^jkx#iLYH$BQbmTb(~i6J%N@%1X6FfrCW{*hPb4!a8~>2IM=sTWdn_pq1n8gOD=wOFv^_G1xPtvQG$$dfLm*vJ3HZ%=maSd!&_}kt{XB%;((6+h$HurTM_Y1rE^yZ0mt)eh8Jgs-r;LaInsl#c+-$c6?wSu(+e{$^m$E2KSo)$ErinL_**TU|Y{fgo1tR;z!2gWC452W)j$!7az{$NDi1Gen_~(yi#%`>{POy^5@M`qTO_ovv1R`^rp<lKVCz<l)C#}?>uBa*6$H=Ipo|zM^vbsj(ys{tjrkY4Gi>p@be=iJ{<l2A^byf@pab)ivQP37bvY?tXS)qliId>VVuK&p1C}Fl<|#dGNIsHnSWyblMMT=15>?Br(DT!e=_M>r|58jmy|srT;%lkU%(RmaNQx#7yK57CffITCcz)KweRc>A)#Ha$`&(YXgw~cL_21^)U>Ok-%_)umn2v6@!S~1?PQ;l5-4Mh?~ka4AE}%gBT84=VX1D9As9E3Gy79^`%GoE6TZS<anOyucrBo2wDVL}NYS)3q*k@o`JX@(Rf*^J;(xFsCOA4EVpS`5ih+@DA~8JgilB)=xjqr&l>}cd)~6(kM@H<{13Td)PQj?Am+h6k1G;ZZ0e3;r0y<2tdhhKsuFGMGoTQK{YRMX0bVp={VV-$bHJ*W>ho#Z2W88Yu7xHh!^9cv}XcN*6g=H7MTf(fFoGvQ2+^v}H{OLU(k!mKzeP5YfOD}-B#1O@v5%FA^n{;Y9cL-sCB=8w13!5cHOG2?gwrg+70d%w(HV6qY6I|=dU1Ph4@wC5|KRZjsL0Ok2He=}0X~1QsCR)F#8091-2pbk&1P1)nuv|PewX3Y5R1!4D$0!pm1&r5&ctD}BX_%1b&!AlwoA;3k20WHvVp3{ie4|k|TLYcby=4q)XRbyL<#)@3RgsDUX8zAbC^QlUopYA$W~Kl)G4RuV`+iji{Xv9)Js~6;_~3;-Xu_H18?~v{&R2?Qygk0N;=!_0%3iEDp=aobcQh-*zysZD`?XEzri)n997p}3lS?6k$=>Lh4*Q5jEbwH7@GG|BY84Zk)Zl;8n@={@T@hn~w`m(FC?v~43o_DtAOT<5<7zeUWyJ(d)eb{Q<P>M}K}3J;(5Wka;62?Mq9Z@tblK-psb1+z9{T9?23ktkkXF?&uK|P*!hZagZr8xM?%Nw0JD97JhVoz`naIE~ikh5@HDe;Oln5OB(!)EpSgg-PURPk=H7EqDU6)bN3VtzI9_Oq6{I6R2tJ=6Za&&t4=MHCx&5>>rJXB^?AOBgtpm`F;<wEnJUfM1hft3i_X>*E0BhvyZhjBQ_iE7Nil18l<2tPdfV8%<}@D1hUFc=O{Ee1$jW4H_3F*?sgIX#<O1)lf>O3le6Bz|W|-_DzJwUu|R+y6bHwhax{gZOlNv|y8w1-5<hixWIT_7Hw=^y<#o%aZ2KVjH#%g=1fC2iZMNk1P?98yRoQqr$7f?^p+;(lbJ3;_Qk250?gCQ$M@sg;DrJ4X!oig|Z6u^v)!Ag`aLj+sl7@Dy;dLBSk)WDjI;fyM`a1ZL}XZ4q`c77t#DTdyG@?Arxi|v%9DT(Ai#vO%1SlZ<}kEN`nTR+G%+;(uG3ei6=>r?R-=J-f<Yhwz`0yFb{@Sd_^Y#7v<P~`PmYw`;3e9>+NCcH($~bK8Q+W?W6oaGr7+kaD#VfI>K**mH91%gB6Az+`1tWltn?|vU<@od=wUDVuMoeq;V7pzz5g~L^3xZBxXYwNs5R*6BY9%Ay7CACF^~7J0r-li=G|~ophS#S3i(aZRsE#K%x~n9e!c%lIDp{477oaDJ)^f-qt^C3NGF?;*Xi-=Da4sRVCsf;{Z0@tu}v#Ir!RF-0UvTn>3tkj0fzC`zViapZYGdwdezS3@=BOVV6P}1bQu&!~H=^s{ebl>&SwW?{W)uP(q1g0DI5{ACkNk5aTOCB8io(x#y;2MudeON&3k)PXOjPXRlFX&bv=iW>~-HfmToWpf0PeOQ9jjp0W89`IM`4z&nfvH^c~A8Fl2{Nl0Wi%($q$JoyUs{(J~o+-K1bvb|4Ohu@vwnX72v3-&S|V(nsr716pLe()`dqPm^Y!<cNPP>l3yvlgFtl-c+h%AG+dUDrL``sLL^4^|=InRs~Gtj8N!#oBImR&>1Bz%KC`Oe5(8T-d6!Ajq}Vp0ZryL|X$c!1SDPQp|WHme#8^^Vv(d&cVMFlj-*Pq0{gLyqZNMl^4>ck-iih<fyEy7-eU@b0Gp%=*?Z?=hH>=;>IN&?A2Q$&}fnc`b{7MW|kL)e*ny|uAqAs(;xIFzrV*+XZ@K<ihALiA$g(%B|!X4bvU<^+OjAUX2-{ZuU`E<UI$N?v8x;FYHOHqdVz{xob{HHP>yS+=9_{Aaki+CtnpCUZa^-vym?IPAf&b?fUIzi1-fnotQECl{$qOl$*@5y(Qc?skj_)bCh7&t|21I7O1vPUcG(@r>#nt*>?lh5+GlM?q2v&ilMUS8(5p0Qzt$48hkBs%2a_<D;^GnUl5HcHBgm9JW`oSPC$fKJ#}qKO;rWlr=gH#kb3e>PC$b_WWC)=gfs<jgi*I2`ZbVS`IA9;H^-yq_sI5>>bM6|Vk3sbNuhrlz->|y?gId9*?`W}0B7T*xl%@n|IiBTg^1|TQbyh}e=Kup|Oz#L_=DB-R&0p}k2_u<}ZAgF`hT2rS_znc)PD46SCQS!WIv;UTNpLetZ@Rf?g9wH4ytfvAwA5V>((zD|J5#@vQ@H0&2XtBBabJ2;Gg>88BA9Jd-R_>Y>-Z$JW3*xSqyG*!r;%BFE?^C@H<C>$pE*(R@%5j!lt{xH;KVl8rkN*NG_0K5Q1#%zhU08wwa|)>LlypbNICm;A(v$A)RJ#L_Yz+V)*MR(zodbG^+Erqhzzd}ll?p<s$^k??o4TtwNMr^@f>s2^RbQ7LRFg*B{_>Oaz)8yr>&@3AlnjGgDXpM!jdU|6WWueXC0v)r(}U;6KjP0DzVKPNOZ9d`jb)yGA#PM;XNfHD_^yg?ZX8qsVwT=2%0M-s%z6_u)p&HYc)>(3$j40<%{C}F`If3xscf)6k(j`TL$vJZ?g(%1;HjV4flDFQJaBSAtT8Y-7bDMva|cAsC~QWeU85$(#*F*r;Q}^o<I9+H0lJKR!~HAUQf~-)O|8oO5$$Lj^ertoPf9*%eJM~>uY6fF7~X3m^&2Ik%rYFo*RHE?7*6i(AIe4?6HB>TcTI+khbc2hb9|O_qaTg5NoWdOb(kA=uIre(CTlmT*f$QJ*`W(eHToOFMs)^+!}g{Y7|kIaX`R_-${zFN0r-x3tbg+_(89x=X{~q?p-T~r@IgAfBit$d_Cdc73tn}^nfi?5aqELNrELU{pWNGnQ#;jtr|m>@z51>%o>LM?Y8xw>bH77rYsHIsEhka(>XE{)QkK4{p`x@#w)zMA9D<h+299%rWDH3E>C|wy0pDJskK3-Nm0G3i8xM=OVklx4eti0@PS{ur@G$5hK`#YmV&{%;!O8t?*D1p^dmBbws=NGqNMeoCw04(juXHLUs4KcEJ4CUGVke=@G8}E?xA7;UzhJKwp&O!p~73+7A=jD9_o>gxn<NcrtKRJHmxv6&L;U`WrO~jF~_fB1S}=x55%GEGoe*qwLnuV!K1)gc`_j2YEG8KHC@oH#l9~$qAs;L)|&5pK#~u#UEMCbt^2<p{y8sGVmx7h%|}Wo*hy$>{_B$Wl9o~*kk`VL0wip-?$<8+Nw>8zrw6UCjUuV|fnVl|2Rn@6mgcnHG|h6ikFrf?VThJkN$Be~RrQS@I1Z_iHC+!J5S(ctb*SJLY`&#CRg756e6r4t;*euhf%{bE3icnB!xr9{pPr{c1w=oKvXo#&NW*yqS(Te6_1)Te?ra#d{<>OpM+*gAO6|iyYnjnBAYW4kjy1fugcro~(uAu4=+RcUFg0l%?Xm8~>E4a*$O)5L;acWHorw5RV*rd#Mr--aPPT88S0Qg%dgV#t_rPA#-j2#7#VUzu>%YaK2<i&teKH-*k`40^#rNL<-X-Z-VCXC`8KnBxgMe~8$;6=Wb10RjjMbSUcvq*u-Q2KgbU>ND6Yp8<N>{G?IJn!3G2*<57qDCNh%hcc61eyCxGBLsHg<~ie!poqkvltUlZJGOn%uW_YK^C~^Cz1ox}-vHve`V8@eOu@Ys(}Ob(Tq;IcP93n)+Q<uu!@NcQ$>(i+5yAJf_y|Fw55>hQQujm_P<IgL{CZ3?$TxbL*srY7z!7`g6V9OHf6?A}~hRQw#7kL@=6w@G6g;{1stD8QAX=gW!`bjhskXa(&$NFK%5jF!7@%hH>D(^0qBnMsN?yHBYLxVw5?S%o6cOhEB98(XkPpE{kzF`t9vFgO0IckBdpioNw_|-Efrw<0mR=Dwqb*0RO&$#)%d@v7ExS>@h$t*#sqXuGOIq1PiW{U>Gs3d&<r^!|;<HV>3q`Dy;@}0QkL?MjO4%Ngm;nX=tL`&`(nQ@DBNSYpg$;Y~1_>u3%=VVs<>``^rhr46U{0hT&ak9D~-NvR+&6-wS@hX<#?sWx4S6pGT3~AtbBCZ$}txoT1_`=ef;zd5e*L99LhsY)Y#0#hzOppwNj+g5l#+YoTU*(H`s%7e=K^YOc8KI^`f9>P)ks&1(VorDsf3=Ky3|?D5Js(sDYBO~bPhZLb3zF5Lgbacfydud!KA3#a&=RU1^;WvF-V)r3}~4k#CO%#m-O&~>@PP-mTc69N-*pNsTHEjA69lJ=~^Jv-&o&=6J&O<d>tXp^h?_L>iP64j1U#476B4)$C!)kou{>u9@p;To=>Q3GZ4*|6z~V;`gs`mbydR?K?r+y7@xi=`G97>HNYYNYkYk$Kb~1XDBFuL53ZPyN@kp4-3@-{um<bQFQ7x;ScNX&aVsjPpW10xailW9atO=SsiiPJd?>fvqhvl<vf4{iDn_1S;Mku4Yvl{S#J6pA&H=Wef7HtFQU{CdvMGy%5UBL@1@y)Q|yJ6g_idfhlRQJtER(!@L1{kMDmMURT!zWN%f}a>aD+tkfBp9iPdOxFN?!S;54~1a+cU8yqDJMo`=qb5n#Q)kYxp@;1tOaP#n*xqnTLr57(GJdz&*2WuG%bPU{WGLQ?Y?1Jr-`$7xF=jcxiz-U?TOV3|z%}|)yng~Qcp6hy>bnZCkkLakkD|jWy&UW7`OKF1#-MDr3_`mQ^Z3|LuY*XTTIl=9~$&7cDU_HF)`=<`SAJ6e1YoqpsOGMw)T=UA`AH<NUUP|P;^QSPIFs2X~>5P(mbT~xTte)SGRU(^E5eq-5sGDc7X&jK-kRAW0Ah?YHCiWe`aC<j(oSMLKpwM*iIhFZUm%R;x9XpfF7A-LeEdV9g0#9`L8J>=9(d{9^>kH;}`9=J5XXnp*zph)N#9&8k(s1&HvWSC*S<q7jXY`+;L6w9D?heYw=n?ObA+*eD_rr=*9a|N2kZWe^<_cZSH$?@Epjz>dkIzJ2CB|O%OU4e{yXcg*%>3w90lMbb$igbV;mWsF@m?*jFPE7llV%z&=Jz^IC{lt$93pv~+V93LDtJxT{SfoNCvh8?Tp{oMt4p`uCQC8k6s0e^3WW-U{2BtU{No-Nb<*#3?{2T>`!SC7uQWLxPlbXmRKL)TKns(UyFX%3Z&cpAm$;;xG6n|$@n%?pzjdn0lRtHu8aQPin;N~csHdR&!q0MU-LhCMm16l}i^uWwf{fWs-k8#kx{{MsY9NlF;7X+rW-)XLZ4_e1pkQpK@o9&Q<PW7oB;eSV)feiEj{Wm26dFw+Wiai<<HpZT&^&}ndf3d@g>UX>u^f3}YPig9hq(AW+OdPH8}a~0YX6m&=|nMqmYDQx)NB5^E56_W"):groups[i].append((l,r,side,t))
 checks=[[0,0,0],[0,0,0]]
 for i,cf in enumerate(configurations()):
  b,j,out,t,_f,_s,_os=cf;p=int(b==0 and out==0)
  d=row(cf,W)
  if j:
   if p==part:n=rank_positive(cf,d,W);need(n,cf);checks[p][2]+=n
   continue
  z=prepare(cf,d,W)
  if p==part:checks[p][1]+=branch_one(cf,flat(cf,z))
  for a,u in enumerate(cases(cf,z)):
   g=groups.pop(32*i+a)
   if p==part:checks[p][0]+=coverage(u,g)
 need(not groups,"extra data");need(checks[part]==[[4582, 1535, 649],[68, 1, 17]][part],"cell counts");saving=F(W[0]+W[2],D);need(saving==F(1489789998,D),"saving");return checks,saving,saving+F(RESERVE,D)
def semantic(part,cap_numerator,bias_numerator=0):
 need(part in(0,1),"entropy ph")
 checks,saving,s0=_semantic_verify(part);cap=F(cap_numerator,10**20);bias=F(bias_numerator,10**20);coefficient=1+(F(1,2)-bias)/cap+saving/3
 return{'checks':sum(checks[part]),'local_reserve':str(s0-saving),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
