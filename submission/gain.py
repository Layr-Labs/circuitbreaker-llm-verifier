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
 WEIGHTS={0:853884104,1:528074751,2:643813816,3:-234909709,4:2101273526,5:-9784695,6:-133430363,7:112583577,8:20563641,9:0,19:268626581,20:2881245348,21:-81170701,22:-1583448506,23:-308098178,24:86981914,25:0,35:-145538040,36:1868599814,37:27016861,38:-264734876,39:209507780,40:11380067,41:0,51:-578683632,52:178709989,53:-817303571,54:66220848,66:92029616,67:-306414023,68:-167912274,69:62234861,70:-145223936,71:-1259251709,72:669287977,73:1460720494,74:132064299,75:-303760775,76:-296585538,77:339192452,78:857067799,79:-874667103,80:75472842}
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
  yield 1,0,0,0,2,(1,),0
 def row(cf,W):
  b,j,out,t,tag,flags,sign=cf;o=out if out<4 else 3 if out==7 else 2;kind=0 if not b else 1+j if b==1 else 3;horizon=out-2 if out in(4,5,6)else int(out==2);depth=min(horizon,3);hin=min(3,horizon+1)if kind==2 else 0;idx=16*kind-13;odx=16*o-13;cu=W[idx+6]if b else D;cv=cu if b==2 else D;cz=D-(W[odx+6]if o else 0);tagged=tag%3 if b==2 else int(tag==1);tr=b==2 and out==0;marked=not b and o==3;ranks=tagged*(W[idx+5]if b else 0)-(W[odx+5]if j==2 and o else 0)
  rhs=W[0]*j+RESERVE+ranks+W[66]*(t-int(marked))
  rhs+=7000000*(int(b and out==1 and sign)-int(kind==1 and not out and flags[0] and not tag))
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
    if kind==1 and not out and flags[0]and tag:J+=40*((v-z)*24727//15601+u-RL)//100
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
  if b==1 and f==2:f=0
  if f%3>=1 and not(b==1 and j==1 and f==2):u=SL//4*(1+2*s[0])
  if f%3==2 and b==2:v=SL//4*(1+2*s[1])
  if f>=3:v=5*SL//8
  if f==6:u=5*SL//8
  return u,v
 def psi(x):return x if x<=SL-x else SL-x
 def att(o):return 2 if o in (2,7) else 2**(o-3) if o>=4 else 1
 X,Y=19441801*SL//10**8,22663720*SL//10**8;P=(X,Y,Y,SL-X-2*Y)
 need(min(P)>0 and max(P)*2<=SL and max(P[:3])*2<=SL-P[3],"hull")
 def rank_positive(cf,data,W):
  A,(a,_,c),cu,cv,cz=data;b,j,o,*_=cf;u,_=fixed_margins(cf)
  if j==2:return int((A[0]*SL+c*psi(SL//4)-(0 if o else 41350000*RL*SL))*QL+cz*sum(x*y for x,y in zip(support(SL//4),(3*SL//4,SL//4)))>0)
  if not b and not o:cu+=RL*W[2]
  def extra(x):
   t=abs(2*x-SL);a=b0=0
   if not b:
    a=QL*max(0,min(41350000*SL,700000000*t-58100000*SL,215000000*SL-860000000*t))
    if o:
     y=max(SL//2,min(m,2*SL//3))if o==7 else max(SL//2,min(m,3*SL//5)) if o==2 else 59*SL//100;b0=W[2]*((SL-x)*(QL+loglo(SL-y))+x*(QL+loglo(y)))//att(o)
   if o==2:b0=max(b0,0)
   return a*RL,b0*RL
  todo=[(0,SL//2),(SL//2,SL)]if u is None else[(u,u)];count=0
  while todo:
   l,r=todo.pop();m=(l+r)//2;p,q=support(m);f,g=support(m//2)
   def bound(x):z=x//2;return(A[0]*(SL-x)+A[1]*x+a*psi(x)+c*z)*QL+cu*(p*(SL-x)+q*x)+cz*(f*(SL-z)+g*z)
   cost=0 if o else min(82700000*SL,max(0,min(41350000*SL,max(197500000*(SL-l)-53127500*SL,231600000*(SL-l)-63664400*SL)),1720000000*r-1290000000*SL))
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
  if not cf[2]:L=[x-82700000*RL*QL for x in L]
  return L,*rest
 def cases(cf,data):
  if cf[0]:
   yield flat(cf,data);return
  A=[(-758100000,641900000),(1075000000,-645000000),(41350000,41350000)]
  B=[(0,0)]
  if not cf[2]:B.extend([(144372500,-250627500),(167935600,-295264400),(-1290000000,2150000000)])
  L,*rest=data
  for i,x in enumerate(A):
   for y in A[i:]:
    V=L
    if not cf[2] and i==0 and y!=A[1]:
     q=[a*SL//1000 for a in ((212,227,227)if y==A[0] else (204,216,238))];q.append(SL-sum(q))
     V=[w+W[2]*RL*(loglo(2*v)-loglo(2*p))for w,v,p in zip(L,q,P)]
    for z in B:yield [w+RL*QL*(x[k&1]+y[k>>1]-z[k==3])for k,w in enumerate(V)],*rest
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
   need(cz==ONE,"discount");v0=max(0,min(82700000,(130300000*SL-1400000000*abs(2*p4-SL))//SL))*RL*QL;m0+=v0;m1+=v0;m2+=v0;m3+=v0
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
 need(3**15601<2**24727,"pair");W=[WEIGHTS.get(i,0)for i in range(81)];need(min(W[:3])>=0 and RESERVE>0,"multipliers");need(all(0<=W[i]<=D for i in(9,25,41)),"transfer weights");need(RL==12480800 and SL==2**42 and QL==2**62,"scale");need(sum(1 for _ in configurations())==563,"cfg count")
 weights=[0]*8
 for mask in range(1,8):
  for x in range(8):weights[x]+=5*(((x^7)&mask).bit_count()%2)
  weights[7]+=1;weights[mask-1]+=1
 need(weights==[21]*7+[7],"incidence");from collections import defaultdict;groups=defaultdict(list)
 for i,l,r,side,t in planes(";Y1l4U@ia@fPrrEBb_5d!k5Cgs?$KRrG?ysYA$KnMOAapjh#BbTyEa->KddUBV_@Ur;2!GHWQd(fn+!yqtlYq!*%tjZ%c<{DBLB2sMGJC`$QOD%M7`XRh^x}E#*8@2F7jy$5HNfhb<VgRnU&g3oh3dkGN-+dTOtRS$=UUNsA1{Qq$^-Wsg>dcLjWoa2A02W%a<7woe(nDud409mbg-Hk_Kd887o)<lnzxbR;XLW4YWID3lNwR-uNDEbp~(;u)(N;ns51w6V*%510}Z7k5?8vr{HCg-C!r8fQ>E`k<H(n;<`yteE$duAHs3Ln2I}JTIun9tWvUnUytV&&)Phe}S7pM1(u>R_;ocFM9KT(YJvh;V?M1&w(M6k!xvY2!8aAM<!SY+jMUSm}u8(xqDAsgFyX7qBtnjw*bLAg3OCW2s+#xHawXDBwh{P(kIo9vF%A+Df|8%tHQ0SR*OJt*(kzK&X?gVuaMbfgKl(wPzJxa%>K8w+=$c?XhUt%H!sg)$y!4DG^g_-RJ@F7hIPaAG@StTME^OqxZF<t(L&WQJLyT?0C$kSfJO;?bQf&BH@<)g0i=6;Q|INyp=Yu!NAD4z?A+U3VnCwss(9Ny-?9k9k_h!S3<s!XIg@A+E+!%BU`^9@t)D|SWCJ>(Q-{!q2pTk5Q5vfF^`7nkjeNpwZQvE<YGuQ4K;fm1jHu_}QyEI$$OsP6v-Td2oPlWEf=|<AiHV<o|H5S|A5%EGeT_LDx+w|<8lRl!Dm0@#0BY+~!qS9nh$|R(1114A&UF$B+U{6@Gn(>y+Y*7bU<@&cH0}62u@hrQtLFBvM_(JowP9)m_bAk||5?!#04Ks)@(tQVZ4<`&Y^sB*;0syK&JB&tlxvaW8M&FeU)ag))3tWMqyp!Zc?JPAy=1cICi}TI6K{>=6*kn8CX2eUEhPX`A~H?6OlU|9?G8qHKqs$})J*xBnQcqWQcWFVFdw+h6Kq#ifny00UDO+Jr7k<%T5zjwY;|fF0|LUwc{zdVZ`7P%zXFT65Jlp6C#CYz_q7^NR9zDmgzX$j#y^bFv6i#~r4T`8a8}{mCRJ$?42e+kN!9)Rc=Wu?{zLiEOh2)qGk<^mq&~#uxl1SM_<lMTB9erfVh5S4Zx1A+IJ66$(TRBZG@g2X!2&T-2Ea{4+bC?P>~yJ1D6lNN^MOy($99le0}_IC4}!nK@-WLOP1vej6CDxlXa6j%SrJgrYa*9Tz>PdW4YZF8IUBZ?nW!Y$^n&$+t-!>F1flZ?XKOO&t!UUi%aF{Y*2=pC$c^d`$DPo6`gV9{Rg-Yx*}KOCYC4w%cV@<%Z>a8zLausT^iEc3abs{i<X*iGIu`YKFgg*hkzDe?h#9B5=M1ic;Gbp;*^#`8T6u6?XG(1Rs?su#p(^N60eEFEAGi;RB$|CCvtu`u;Ipc)AKp%cJ_Z`Xx+$GLHE*-CurhO7Aa{{9q;whON%7{%B@geogCRYbw1TmbF}f!Nx$ghE2Ft(xU#G>fW+;QdNsd{r6llxThJ~C9)1BB9C-I{_pqIKAXe(H7Dg`cn_ZrS6?a!*66WX;>RWmWt{6%OFlVCYN!2k-KQcK1uu^Gjx$nx*96eRv;%B?`V+zpDa<v77QqX`M13}0RXOp5ycO3W&6*oTV873u+GH2~~KA3aM3-J4$7_JFd43LkvMT2zn}gP=Cw%c3*`y9J*p=3YT{zBQ)%AUg@xWLg(Vrd~}~u2f+xg>><(WjcWtp+9>>D&L&d>o1DeRmhI+_&LrWKt?J{QZh`K){+fGc2*a@sLQ>w0<vD@?ecw>cAurRZ!SuUk>r*z%5#BKZ(F-p^$L$YUvkRmdi&joW!(%##kG*gLK0{`Ig8<gdM1}gFPVS@nv~K{ZmoF$P4nFTBFSuqdU-(wwnCfFEi`HnNQe<D=eTMXS961M+OjMnW|SYh=gMb>l)49tl4Vs<%1S03PB%h0k!DIn6x}t4rJ5(*yt)CXB?XnmpY8~oMAVv9QN-kP<$uUiUJ{XdV%nz?Ka6NLMO$AfhIsDl2D=7)=Qk5<MR%lGwDjd9T4CEy=3p~n!*ayu4Xn77CH6FAn-w7IYwj+fD03aOF}<zfST2Gwe!HRS(S}f?LD?Z#*`2ntn+JJ1{of;Y3c;5d-F3f9OOX5oMkJ*sh`1xZ(;8XE^JI}6;O#uKr(iUOPuV&0NY=i(vq4*?!lq2BjI_ehApW+on0XTYoR(gx`nW~>-k=ot=rT3wM{PjtNY0-+(_01-lCyz0%xcHe;@h-=MSf@mTj?X;P}8NvtNItSh&pvqeWCOOw@A2#3;A#oUNJ+wsV}Z5;AFwh3QcUDKpP7Z5S$*BI~|J5JF;{;o*Gb&E$3u<Ob^;m<=M1@cq%g(B&jTn&B$Lg-aB7BwSLp1fn9p;Y=a--q@&thFQ8py*`J*Qs6(DogFISq?d^(?rxh&*fe?PFQ!WR#GMNrGla9?x!a3p54R;#HK?xi@dxO&$t9^Qd;9?7+1O3fBI5CzVfbtz5J`zi<Q&#Yf2b3sYf7%kEwZ>V}b3LBkBIv<o6^bA5T6gan>grfWF@e>F>icnl4EO8{=vRX~^P?XN<58cG4K{d*feK5z7$ZNAG40>KVX*AzshZGdLVm_X_uj6k(3>S&n)%?r*FgEIfq)51O=-JlM)vzvu2V%WOSUcm-8E~^zm2e3qJ{soPCW~ME68V2E0e6=#%5_5MNN@G)&(QV>bup!Ywt0JD&72j0@tbCsW_XdgRJ3AkE@O5s&<vEcB%azH%7V!zuF_-j9hmZ<X^7R48EO!!~nQ;vpa~3m%)!Jma(-Gs5Oe*zL`sH@yV*@q8$jcC_teL=GbxsH_B)BQ5At=T!wEb`_Pk+;dY)=O0Ig&?nVuGpvj%pq$y`M@Fp4tAki0WY<Fq%#U3M;<A$h%J(ID|Q(Vk5O^^}n&>YLD=5(X$#X+WClQyy4pJGfa0F;GKU(*Nb;p}~aqJ<9fAuj@HmdxTMX3T9ISM+9_mWxxWV)B6q^_A~Cdd3pgI4;F2iF9~Xm5nuuvI-31u$Gv;Sc>+3KoBA#(|I5TXg1>Lym91$cz2EN2VkB;=<$xtPXvFFz7xHEgEXr+sfU=^3m|sF75LCq2Z*Da1s?J#XrWJU?qip4S((o{l81pQe@W#YG_I%`f{bG_(m9uu=`l5?2NoguawMw{aj)c;DvR2YFD5mbCPrmu${qP3(&r3Ke&KOuQpLYv;DXc5mOJ56%KS424ftOiB{ThKIZYZ9&s^w|slCsn)OWO&7r<6NNjqKv+M?t7GMYUqn?nbcOUMs`6xXN)=)8WE5i(%*I@h_JLE7c`in6hSpmLcE$rEIQgzh_RD!Fd_IIr$R#Xb&hha0`yn|`cxGH8zUr@n|8c)y3WBfz~MY?%McW!taKnE{M(`+O>x8er*UZBD&vwO=J`k?_r`KDd}C`bSoYF@=#V#$Wcyv5J7*z}1_4nERC>4=(Ij0GqmZ*6k3@=VPo?i<Om@HXs1$tI`6c$V6_K@YFa_vicqm!5K6>_#sV#U?`>$l4@H_?O0~(7YqYIR7m8O>K!lQJQL`zb+CWCAxXPCt@n4Mj#>bibON5E7{^NR@JAwCcw0<Gu8UGiL9DPmN$20V$Q{Ziq|=Hp*b%A#McM2TL!ABL2vL8dX+X?e18kp0vx$<a;qO`Y=mW)L&4nMsYy@sitSh=W9gk3j<6*{;Rd4hpK1X$66(;6zJa^CpDLVogs)(eXlm4|*a17m@B<<Hkr0QH3l`_$e3}!T-_FTJC@Lw-txr4D<tlLGcqT#Yu1%p(@%s%P!kG?X1Y1%z0$*_0vBn-H2BZMXkPppDGnDpMol_3dMENRAWAAk?0b^Dh(bUkxA^%yN6_$-2%Oa?)pV6-HGmC?cmDSoG$Yac=meK8jEy)(LG;PWOx{ZYinPQ?NPIyb7mG!TY})Nm0r6yxMqMIsxTCDOw2pYmZ#tEd8Q-E5>it`Vp%HXQb~>+(sHyU+XuTy<744?^!s@b5;9B;9aS6q#!@4P}LCqX+*-k+3M@ulJZ~DFUxB*&Tb%FjBOArk<Vrryh2utiK0KoEW=x8j8@hmeWSR?YwWqj$?&D_&VSf)_mi63oHK;^Ckq^D<+B&vpGUC*7FQovF#6sMF%F}fmN11;xF)~y3Nql#7jCU@{u%y9R5}DD{0XJmwEB3`6J*io%1|2Ckw3du$_tgxnbC;miPONV^}Px1wgO!x!8d?f|>F@><=XudpD6!CMs#y-x6J(M{=QKmi=xPd=zqMAo*q{hiw5xeEESK|H;yjFHiB<2cE4Uo}Dxs-C7H^TgNDat5}PEObe(buE{eUTR`eYOU8AHZM!KNE2G#de)=+0y{msbTw#khEcdjI0K!?!^qIXI)Q1*V-KZH^n0s^|6c`p<?;QEFFR9%By17BCs9y@B-Rr$`q|&jJ!4N^!Te7h;Jq0%>ILn#J3ITKAP(J+?ONt<NH=CS>u5TTPk2x)lsViqh^FS8}fP6QbJ7bhognaH(g>J_hhc_1=aE+g{f~D(}XgS}`kwjRlntq||gaB27DG3*Pqa+#heXWL+pz<#8)JutExT9$y;Vv<6v-0#iOr|rRl`uQAfcsR5%g~F@3eIq%5m^`i8dysZo5==ZY=pO5E>D&_U7p&6zqFY9AALiul+&MVu<}BG{7rk_{t@4kVE&=^80O}1efPHBda;Ws5f3qV+2JxX?>l8CIKy7DK=6Jt+|0b2GP8eijxCqlMtEX6f(-F<Q;0mdP$CCbBfd(Tz>Zj!Q$mP=Lt_R%(|&2eY712E<NL%^($tWPwW(tW6FL!KhL>sF{<;x0IWD*!f(jxl-26&N1Kq+Z%PlGLKUTYYS;7Tvpfx1kv@l*bd$*+bD5Y<te&LAaSOJW&>M5RN?7~Yprz;xgy0K3;CYi$O&TBvQ>hoEE%ZzRJvOELngDh|vi(aHSOHbvmdmoi;Bpw1>`_M}c|Npw5LfJ}C?y)4P2FYRcc8b57>Z5NlV}n;9Ixx1&AM-$`?Zr1(jtlJ(=AAcUd+~ApuAEzZHWe~mBUcR1B&>iik{$PQI{`Pw2~Az)`9TjI0m)D%#5tMR8jC*ZG8*BBo`d@&(wG{i!xlBKkmzXOYjRBYruxw~#=rB}?RGTSf;ea0d&l_Hz*kw;wu}m_bxVjj`~#a!Bz>^ijI+b`=!YqPh=<Ta=6q3|j|75HP2AJt;&he*t_`L&aUeA5IHN^hT_Ff_cEm~CP$JbGuXUw#rgP`{aFrBcc$H&r=dDEvcAO^vM)OeQ@({h@U-WM3H8azn*-Z-1!X$P8KMN3M<#GZK9+~_OGe*%+<dde!0qWu4V&Pw2JJkvunKIv8vR!*7dTw;J2)PC4Ye_~37@bR^w!nO24sj510sxjc>^}D>1$=q%@|Jfgm^xhhLc|q7p{Q9R+78C@n*a)j(i@6tyZ`a;GiZzoY_UOo_50(Epsy$yFpW2*MMuQp_a?A_^5WrH`k2yN;MJ)Yd9{Qj51YlFjbxQ_0Hvz1c~16?TabAQ2@_AUY708Ubqe*w@hT|GRTCKEeRdFvO_rKNxwL<Dy@a@4t&J$m3{pMDNu{pp;YN6@z=1-@P0T27*&_3MlSDvy*nh?-Opsf61ETN~@rFRzNJ8o=N<nNfaM90_?v?g>HaBAJi$&ddTz6ptvzL;?#<pk@WZ`(aSFO#Mr|S)Ff@p(p57Vt9_OKK#0{xj?3PhOaF#w~%k$rYTaH5d*T%7+;nHf-3wku|Lm9C#<$f4#T9rSS$mPWoFmx#{9%Tvq&vk-0+ll@cf&W=QbfeGzovj(i4Q)O_)6GBh$<MfP6;KoK9+WFf0V{U)mh(k1FCr0gQQ~C4#59O23h3EHW>P$+i(v&J+C~NV#+A-_xifVU1;Y%BRr(o^U3C@Pw948hJbm?iO%^Ko#-I%bW0o=8rQWxU~)+K;OcO>UJ&H}49z$G!blWT)~TPE-S^-g$eV#~J$4U+k1-LLRs*Z{f!qICf(WY-Hs-ze>7o}7CSkL}yHBCW*RX}UClI~BC#rZkDF?%mWq;ozFX<%$1Stgo3oGrdzUNGD5{@v7+Ri8<TuT>aV-igucg)-|sh^1OwipAh8}$N>~)tUpdmzLM1&pOUi8*xJZ-4HmC*QW<k5u}%G5g|oS8W?HjuLVs<`VW&WO>B;|3y5Opxn6DJjY*70D1FvAq;Jr}A?sN4zn3x6NJ>KBO*~yApi-C^)Kiyqiz}-%>ScAzbqmxzENlhUu(lgx~CuK9(iXay(Be~~A4+dWOZS~r)rX+MnO`8$0jq)61B*1~&Z*Unak63ryhUup4PmWXLL)U?ICb?+P)fU$RlxRROkh1x66Al~Xk(HBx)#1QCXpl^@BtGH>F1SJ8)l$2LPw!oh?R%5!YG{%I)JHp#MC8;#Pz<hl&p=Xr#&0rF%ww(?aT9(pQxOf3xniI17l6A_hTs;33$#W9|CW9GY~G0LwEkTFpV=eE6{v4tQb|p@dmo!CHT;);;1oRX`mbsX=B{$bjs8iOzEli2l=Z1_O%5uyzJOkZ5{&2L3d*yZ%!vBB4=A&i!-)=~1IYvkJ5NU211*ylt3J4=8n?gdvJt}5GtW=5f8nv#U>5i_rM3ybt#Rofz5qRWSQ{*m6mYe&nDi<#C|bGoEzp>o*xzmr4I*P4-}$!{&%mhP)6MoV*g~pgxlA?-jBdy5BSI)?*lj*JM`_fMf8^jWD912Ia8iF?7a&NnXed8RF`k8yOKTZ{8b4o+ex?4k+0~k|w3O8~(GM}{yat63#?hIfG|iun+FIta=KBh_pwy;DW@}J%xF`l|X4=1;HWUJ?rHPPyDOgi8n?V7y{Oie_#9TxB5LTyZcKgf5jjAJ8<m#F77Fdz;oIn5zr^_Nb{>hY6(j0|dEe^Vbe&y%>m|H&6%R6M4NSJMttFDzG8#K66{eQn#my_$KvWtOxkYO(OLH93>WDW<2tSeiuX9Pp}J<|LfWK@=&nSqu**0qlFK|Y+WdqPxyv%+RS<TM};z^b~w(tM#mNujH$nDqwc!`jQ|=lc;HS?k)M<VBRiF%jQb{{3>|G`YITl%azVbI-sf3XF)e_e_}!&?q4+=hS@P=@yvwM%Qs^5~+bmx#UEMVC2`;7m?9I<?NqbCPbq}7UJns>cpZN@vV6Xv?BeW^GDm&YSV9=2+U$0`jK3397PAR?*N@neUf*^6-ojsy>nakyjVX_N+Kqk=KU6vbH7k~S;S_nZusZNhWY1qC&GPKCnej0hWKrT3Hb^^VRyffe}FDZ!Lql#Ob2~z!1q3em;>3KRi#{m=081=1@DDFbZ)+UUO#0!Nydh#wly34<9uf%&|laAalcW8dB9WDD89>vsV<Irh`j-)(c)Pd(XOu_Hs|iZeS6rwHsENk!X{APK{eV*uPsM>>=a+ATs|5JXV!R)1UX9yuvz>Fv|@gjbHj7<UIRBM2^XT4r1q?2_jxOJISHGAb?vj$kuCf4uuQ=DdA@ha-yQm$Zw?8O7{w8QB36WSaYc!-WqY{N8q3@MkwMk><2Vy7kxrMX%O!PAh-%SwkGX9h_~-Ma^-FGgoeqGH^i{l(s%~;Kj*@fg$lv1gF_x(pP-XprazZjQ+PcJ2I`CDM2>)S{EQ8#C)STa$x-r7Sg+$4&wU#P#c^`s0f9|L^hr^Z|G}uyrW{1&2;gK`F$NPgigIARF5WuEA{$7UL3<Mz|0Zf}kaJDB($Q$z1Mj68hO|^9g9kQudojT2ZTTHM>GTF2n1_6WIS3ad|t(Ck7?&(A2?pkxBD3Mz!Y}m#-fkWMXo*;N~$5t@~$OK+F>%xCTr%K0SrO-$uBfV_JhsJquYLo}STA#{cgu+~!d&iUcX$_DB0_m&0EMq)$BCQT9TD;TCm)^A<=L9$OvN2N`($z?yFpALxMDb~RM)9_D(BuyDnXatAyDsm-YPeIbVhwvG&d45J@P7OSF#w~fecA^b&v-{TA0p%^6gJI<)oQ)#NNQikI34qz_xlYtC5_>$)0{rEi@)2byj^Oky$Co2A%}-4{<%`x!Cv;)Lq*U2<U9ab6m3_Vq*0h=xA#e3!Q)d2m-%|z%X+wA>an$o=HEPP^TVit@={bl8>SS@8-N8nEGdEJUyE`QtQAN-S=aQ<R1}5k_G+Tky6{+llWd28G&#({4wWICMnc}aJ@T^W*=kv3J-avW@f-d36y{Y9goha8=VQrC8W$aqh}4TuZA|v54aDNh3iJhkepnuayC;cG9CL`&Y~43^hw@vX&v&%)0vXkke-S4OaGt7F(?nXBfROx!)mGs_f)W=6m}2c^fJwT_cWwrQ!_K7CW%T32P<TG#t;v4fjZ<dbyZ8sD9cMsRU_J#HKsx!l?i!NJ<Qb>p5R(xB#?(vFqVfvnoS-txOQdIgEuGvdaAHkLoLH9pcJGP=aXRla2}rkbS<U-=iZ4;U*x&#QsQm|zQh~8|Q37Ly_qpCBStWTZbl4M+h*D4y1K>o9rIw}8YSfjo)t~6y8IOa`76dz}uvFGRbh?b+N&^LS8B69U_36lWeBY6N70R7Pev^U9EN*K{Q5c0jS!Z`^^IIo>oZo#!(;v$r<LrL4llakv+WNS%`sSWB%>|Y_nA#30^s##&M4x9I^PmE~UI-*z?ljpLmZifyh}nrpeAGHWcN1$e?|st%"):groups[i].append((l,r,side,t))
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
 need(not groups,"extra data");need(checks[part]==[[4065, 1545, 1076],[24, 1, 43]][part],"cell counts");saving=F(W[0]+W[2],D);need(saving==F(1497697920,D),"saving");return checks,saving,saving+F(RESERVE,D)
def semantic(part,cap_numerator,bias_numerator=0):
 need(part in(0,1),"entropy ph")
 checks,saving,s0=_semantic_verify(part);cap=F(cap_numerator,10**20);bias=F(bias_numerator,10**20);coefficient=1+(F(1,2)-bias)/cap+saving/3
 return{'checks':sum(checks[part]),'local_reserve':str(s0-saving),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
