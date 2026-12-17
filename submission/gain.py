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
 WEIGHTS={0:809758818,1:478628462,2:676918861,3:-251984905,4:2083433560,5:-28912092,6:-91537881,7:144449235,8:12056020,19:111886137,20:2916011740,21:-38196954,22:-1476417744,23:-118042582,24:72001722,35:-247546632,36:1915454462,37:24589863,38:-146525411,39:250272747,40:-1839304,51:-537527344,53:-767269442,66:101910192,67:-321631009,68:-90671568,69:-5135950,70:-222279541,71:-220167572,72:-663988846,73:431307908,74:210029150,75:-281088880,76:-346230679,77:259292897,78:470000000,79:-470000000,80:57876839}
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
     if tag==2:J+=RL//100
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
 X,Y=19366064*SL//10**8,22630929*SL//10**8;P=(X,Y,Y,SL-X-2*Y)
 need(min(P)>0 and max(P)*2<=SL and max(P[:3])*2<=SL-P[3],"hull")
 def rank_positive(cf,data,W):
  A,(a,_,c),cu,cv,cz=data;b,j,o,*_=cf;u,_=fixed_margins(cf)
  if j==2:return int((A[0]*SL+c*psi(SL//4)-(0 if o else 64000000*RL*SL))*QL+cz*sum(x*y for x,y in zip(support(SL//4),(3*SL//4,SL//4)))>0)
  if not b and not o:cu+=RL*W[2]
  def extra(x):
   t=abs(2*x-SL);a=b0=0
   if not b:
    a=QL*max(0,min(32000000*SL,600000000*t-50100000*SL,800000000*(SL//4-t)))
    if o==2:
     p=QL+loglo(37*SL//84);q=QL+loglo(73*SL//126)
     b0=W[2]*min(QL*SL//100,(SL-x)*p+3*x*q//4)
    if o and o!=2:
     y=59*SL//100;b0=W[2]*((SL-x)*(QL+loglo(SL-y))+x*(QL+loglo(y)))//att(o)
   return a*RL,b0*RL
  todo=[(0,SL//2),(SL//2,SL)]if u is None else[(u,u)];count=0
  while todo:
   l,r=todo.pop();m=(l+r)//2;p,q=support(m);f,g=support(m//2)
   def bound(x):z=x//2;return(A[0]*(SL-x)+A[1]*x+a*psi(x)+c*z)*QL+cu*(p*(SL-x)+q*x)+cz*(f*(SL-z)+g*z)
   cost=0 if o else min(64000000*SL,max(0,222000000*(SL-l)-59940000*SL,1600000000*(r-3*SL//4)))
   if min(bound(l),bound(r))+sum(map(min,zip(extra(l),extra(r))))-cost*RL*QL>0:count+=1
   else:need(r-l>=8,"rank");todo.extend(((l,m),(m,r)))
  return count
 def prepare(cf,data,W):
  A,(a,b,c),cu,cv,cz=data;u,v=fixed_margins(cf);L=[x*QL for x in A]
  if not cf[0] and cf[2]!=2:
   x,y=193236*SL//10**6,226057*SL//10**6
   for i,p in enumerate(P if cf[2] else (x,y,y,SL-x-2*y)):L[i]+=W[2]*RL*(loglo(2*p)+(QL if cf[2] else 0))//att(cf[2])
  if u is None and v is not None:L[1],L[2]=L[2],L[1];u,v=v,None;a,b=b,a;cu,cv=cv,cu
  return L,(a,b,c),cu,cv,cz,u,v
 def flat(cf,data):
  L,*rest=data
  if not cf[2]:L=[x-64000000*RL*QL for x in L]
  return L,*rest
 def cases(cf,data):
  if cf[0]:
   yield flat(cf,data);return
  A=[(-650100000,549900000),(1000000000,-600000000),(32000000,32000000)]
  B=[(0,0)]
  if not cf[2]:B.extend([(162060000,-281940000),(-281940000,162060000),(-1200000000,2000000000)])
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
 def coverage(data,group,root):
  _L,(_a,b,c),cu,cv,cz,u,_v=data;need(0<=cv<=ONE and 0<=cu<=ONE and cz>=0 and c>=0 and b<=0,"slopes");start,end=(0,SL)if u is None else(u,u);one=two=start;mask=0
  for l,r,side,t in group:
   need(start<=l<=r<=end and side in(0,1,2),"slab");need(data[1][0]>=0 or not l<SL//2<r,"kink")
   if side!=2:need(l==one,"first cover");one=r;mask|=1
   if side!=1:need(l==two,"second cover");two=r;mask|=2
   L,*rest=data
   rebate=max(0,64000000*SL-max(0,1200000000*abs(2*t[4]-SL)-49800000*SL))*RL*QL//SL if root else 0
   check_plane(([x+rebate for x in L],*rest),l,r,side,t)
  need(mask==3 and one==two==end,"domain");return len(group)
 need(3**15601<2**24727,"pair");W=[WEIGHTS.get(i,0)for i in range(81)];need(min(W[:3])>=0 and RESERVE>0,"multipliers");need(all(0<=W[i]<=D for i in(9,25,41)),"transfer weights");need(RL==12480800 and SL==2**42 and QL==2**62,"scale");need(sum(1 for _ in configurations())==562,"cfg count")
 weights=[0]*8
 for mask in range(1,8):
  for x in range(8):weights[x]+=5*(((x^7)&mask).bit_count()%2)
  weights[7]+=1;weights[mask-1]+=1
 need(weights==[21]*7+[7],"incidence");from collections import defaultdict;groups=defaultdict(list)
 for i,l,r,side,t in planes(";lxijid_IDfqWY&c#)Z|x|Zbb*dWC0WF2{m(m<(%;WVb=Yo+Vpb4KKEzjD8ewM?&DDr0wTJ-6csbj`d3D+YxPs<bUZ6x0d#x{s19V{|SVn=WvVt*nnnxgaL(*wj6Z_{wtVNv^yL7aMKYjDEaVJyX%)D9pgsKs+7miO}tR;&9(Za>v8aOgCfAQy9>YO{(7nikYit;ngDjBrHNv${2hbC<qK%0~EUV5ddYz=qNYMfD{dfksNZ<N4Fz9On-@uzxqr&fVE=udhin024gF=1v+=g@Clai5^d;E{K%CaR=pi{JwYqpw`(yD0g!z<a(q@Sno4jS+FlkF^VCsBuiL_P_Ac||K3gSpF&4N@Goh@FKA^cniz#$21qmmLU}JZmbFnCEs~8~0y5C9y!ThLd2q&J<Kw@&vPHWqXjJH0FI);8IWUZ(B$d~!S-y|kmN@PsCb<z^}ql0faQM=~w%qSlz<{^0TkAMY@DT}5AySer0VYf3Ak#AsLhhr|dH)0@0oW)f7G{1&B;l4I2MVS5fgvG|6vyVe=Ep>(UOq3-hsO10<E6BaP6Nk%4i&%{XY^gAX3?oZa8g&%pK$4ham_;r!bR%;E^G~3mF(2az^)NWN9y)UhxAKNH<8)t&<V)n|TQ#wfH6<OyFl5%39mg*OLb_&)_2DVYf7n@+1kS`Q^%W8jJW3@oyMZ$$M5Mk4p`?jvzkZZj`@4FL6V9EoM9Pd)L^qYfBQmzrccOrRN<yWca;me%@>OJeHFp6BZZ$%8ZH%nMuB|k}khfK)zh@;}l9aIC^ybyT6frow)l6c7zUk5ejM>o=7-NT^n&QLDw|gcCD&=*!1WTwmrpS5Dv3q3qA}1~bK`@`0h*7uATZrYAx%FGvRV(kTp;i^qJU00#JI3UB6K*YLIGsW>7XaQP1@pm&b2(~47At!e-cwFY2U`g_s%miN)X828|0PuAfw}<rxN49>L$n#%g^l(hOTn2KSBLe~HRU|?bHm|iQ%G;@#3JywayK~6aR!2CiJbTMzx_)tI2~FmLoZ}sRUDqW;IzIvMrTOe2ngP$t~`bSE3xsD@h-vWK%AQ3w802h{a)73AjyPKE{ET$7|AUFZ`>34LFz7`;Sg=hQNybSe3n%3dM>2_yXPb31pkf(Zvr|sz%J>OJH3Y#e&;K`?klnW{0FiiLgQZ};dU-s(rl=&pH-`U4XwEHe_zog1k?XiT6l=(E2{j3xBzyYn_TZLF--Cq<$g|8G)?&lHbx(kHvFj&jtqISV%6XHs2kx!<E7Mr)kb#SP{{&~J{P17faQBdN`arw8z?15)$-)_ys;eT?soO)t^XTvx&e-b^Y;46J#Bu|D2(x0p@M=Q*8{aQxu_i#eu2je22}`-?(jN?a*}-|C@nx7oB}Qg^wWzSi{6uaD4`J@yI19V(oO;U!FIc~&TP~g!R|&f_GPvh^3dbAQ+$9dN?(j*`OjEQLifmGrmEkN$NOwkS-GBEB+!(u^Wb)@k9n@uO-k3*6jXAv<zY+~EtP!(wECb%%Rn<<4ll`yD_YQ>8;4CK)H)JyJN_N@K%-nP0mlO?P<X=JjC}9|i5oZtG<5=Y*J0e>nTO!{7MIQU<odNDuwt~QGQqA96?eoqNFct@NMZmGm-APl5VOy%W~*sBruIHu$)(v+nQiRWA)sqQ9O<BCV+}J2l<HU=Y(Wnj!Au)wm)qtXLQ|`hMm?j-UwIP{g3VR{5)}E?lZA7eOr)+a%d$m5!}C$GJ2nXbOF0-%1E}Ca_PV$vV&lD(o}OC>2#n7~@<d_c%VYIQAi^bi3L<)1Lq183rs^g{NVxvSIOt_aH(k^j?_<Y`|4Kd1v&0MZd}pUecH(S5D@fyKLzbBn7O=~Ft4SmYp@Tit$W~(bgO2>5nOknt>AT@^MRf_Lp^<?PkOOimkdB_dZNcnS`<?F3fsZWt&C4^4h?vqVp|%TfmfL9d|J63G*<;9Jov+9|u%M|c(X<i(JLTZLpVhxVxF*dxlH~b^22bkcOUcKRRuZZ<x^1lvAre&QYuU7!#?S3T+GqvTxOM4}9&6&T&=k)jq~eeqHu}Avgbn5NrcFamyGBNa#f}arrJgBoYv`~B{^yhxf|T}M6G^Txnu{bj$>+sUK=VV4*crm4G^q%mKO>-Z6SbT_5%joRN9g5o)d5wGuSjkjmX*NxM#JH1I1$IMNNePrhzydXdPzWV;nzYwxjQmy^^?~(uy&f~Ni8$VSbxa;-oYEa55tzM3o1%z(Ku$e6)+B-hw@a&z%1;;Hl)3)7Ip~x(N`^Pr=u)ra_`s`ypVn-^<xX%dxJ}wlo;(&dX1sVE~XshBJ6WI6l^xi%qNCHCQupo%mC0V3K1Z1GM_vgd+e2CICCH0Dzu4z8=3fWH4={rdDejm@T~ohL8$ZGOMC$8L$}GI7=o7hP$VGOfCP8zu{N%&wdy>P#{^W)_O!bXWlGahX&MX(ppe=u?C5y#=b1!|K$Y!8{244tTtBgDI<ZJQ!^6nYw~C$(+t+y%1T3XIY}((^xY5emC;M?PAk99^il41M#!a{+5cC7qKo!73=L>V=cyr6{hI7Ie*>_-cc3f4>BNMKdLz?jd==Ew^2i<_2^N3Ms>F<7eKb|a8^+8J+z4$fI*MQL-Kw?2{pT<rYZ@HQkW$*X93}*XqQDF>+D3Y-=O~N$31+MGPi0qG**_`Kj>>@L3^mWP2RfQkygiQ7dJJ#IY*tonE#dcxtg2+81NsySu1IT3zOhV#oT0ib$WUQ*#sTgW>53R=p4?Tp$nH@;;%8Bl`2Ng5MBKBC-E0PKxx1qi*N%+KFfg<lM&ad3371x65F$|IfXX9E%=qBKs{aW?A`{JEfpv~$3p{W*fW8DDAFJuPu!O#!9l*VR`Pk*CGj3|V1`Pt4*v^cRdCf;<S-X-zc>b0w}8b}^8krH7SRu_)*r3o1hyF?W{53=p0i6L{_m(Xrw1as`99be*Rv<R-MeCE&Dwspi&%l#;gQ!ALVt2wQGHvbfGMVrr~KYFMKYI^i&y>db<;}v!aT33*n1w-DJPv%1vYBTgCWdQn*s9s5qvp^_zw+>aQ&FPFhUAaIkqTq7(<$eq=F6yRH>A)udirP5@p$^c3BD9j?VSc1erDQPxG?ZVS$x__pe6ogs%i52;-pB%5W<dJh%*QA-#HqAXaB+QuLuUG-wSFmHS`@VXlmWRDna#ZQujle{J~PA(#yy-j%q~wp%=1!=@>a%OZ>synMJHM}|D-KTf>##c>h-2naJZL);GB}1%F&OoL!QzuQ)dG*@R#Ma4ob7VN!Gb}4h$D5Bimf$lLEl0Q<D(Y0P<-NyG&yyF%^Fm?AJg-EVZlm@ft5`Dxcejz;j%hJdLWM{gKf5a)9rt>@id~tKkM>YwCELiY9JceKjf8mC(}1DTg@}m7D@THd4sULu(__2_$~dwqs%!%e2HaTQ`HjQ!3Ee!DCyH{BIc~I0YzPyW#gR@63>%Pb$tFxmvR)<6yM>Fun*R9Zx+O>i6EEF80u?ed1sp#)M>rs4}SEHTRfsx+z73WHgDYob+;t2aFc06O*pe^*^VvL-RY$a8?Rh#4bJEk9twZ50W`Cc4RE+oPmjvJO}IuCN2|Pc=w{hO3LefBtQ}<IGG>a^MsPOL8H?h!{juXL~uj!;Od$IW$C7lAv~q2e!k?0V7#%zv|v?S+*`LnqpzM7Y$4`&FVZr*kj~9dbWdLOrG6;KQhJQLk>n~!xE4O}ZC&G6+e316?1sCKXMZGmko^MdrI7eq7F)8N=8~|p42Wj=zY-DuTa$T8BEsH9Du0O#NNpdwAg@p?0T;;u<+{oOHY>-a@Wu)9KZqLXYX?_zyNrfx3TzT?WMri{aiP0f?}dPrBqm-OpR=8Q;Ojo8k(TvoDRX#4{-<k+BLmm8*AYJcoLvC-pU#US76)oiCYr08HkO_!G$JBj)IRYsAzd0Sw)MeJO2{WNcB7h5K=}@)I=z`4^tu%{WERovYYAi?6>aBXrW}t4hAb3JK+|r`envaW1|1SX>GejJft(ut;(ovS(Zif^Bw9$*s4$lx%tz|#5A-d5vOvsZu3r&wuZGx}gmAq!Bf!oLiEl>tR{#vTz;z>l5uY{06gY>8Lo+e<Z^89p5flw5B6<X#CNrWyUKnyd{gkM8v1oEAZ>tLJhz)eQBPn4d>F7%>-6TPFKTAkXI1q;v*UB3YGDi%7^H$j&8b>T`Uq!4j;xDPy7MXF@Jjv_rPzt+G)j;eV!WOvXamtJ)wZ)lxJe@MoT#+vEW1(3_^zS3z*!5DD*T23$Za;y6NOB=8rdkztF=Z2_ToOI`*lo{XWvU-sbaK1&_eKQX6FEAyw7&;vM{omHx5a56siqq^jB7?uB^oFNe2d`^{3$4UZD(DW<Q+j<AyUMMoAqe`uSU^_HF_{xU8)$uu`mW6O|-rwHj;lCyuh&$ekl-|-FVu4kE|C9*|aJU%0`#~(x{soo#-=DZ}QD0mP-@P5T^NImvJsB$PNz$2P8|vKm#)N{{qx`fa?2?Kl6;G>&N;xN1D4&R8R*22qNE;no+$s4NJ?2If`i~Cb3PxhV`kGjc?dga7$+@{(k;tAIe{mwwfRp=rd>y_gQ|fW9`^q@Q8{!P+Sh`9^2yo-rRno!2rd6n;hFEJ~@2dTyTM2Q3l3ih@R3Y$GZ9)?>6W7OS2TyY-*=9rF6pL#Ntz~uC|+vQVGzl_+K={?oy3sS3AB3jq`d$(S4Du*M%T5J}@tH5B~%WvSL3sIm4>SfJ%R9ubL|lr`=Y2QpdR0qrg7QLq4Q2Wb!jteDAD-NwPy%_!IpuYe10Sh7RYsSg%KDhLmS)7RGSm(`mm4XNpGlN#GT^pPznFZ9JLT%{(Dr=YqImsc2+1^G{2b-7Ug=D*mWIZaUqz$NId;c4BdX%<mphTin!}S1G-DFIQUPsDZ&R^dFxZX;avwGEGb_u#n<Lfi<ZCnvNioAj_O^*D!1b&YQV=x4ro=k|rAa!||P*5Vow+7hfWt|D{q<dKSLRUw;r@b&q^eBiVvg4%pj>I91OP)(tE5`$@w$_!U5Ha)3rZgS8!g54J$U$Q`D1G?mhD(&HmRy!Che+3f@v%da)6HERjA3*$ZXeJx3BD-#%tZ%`_~(2g(P8OEH4_YMM7gb)%M;3Js;C34T3a2BjH28e>og4MsP@_N|c{0)T5BL{YvwhV@$m|C@-kst<Mtu??5P8qb^FRz4!$ZF+-8yh{<#@#ilmEJ=IuSQ#M_?sG74H*P=kNxfgtqEo$i)HNviA2A%y4!V#AtFC}`LE{;)Tlte7~yIW>fdGv=y$wwoAFl+#2qAD9>(O5Cm%QQ+60Vu6{HlgW4(1-socW8pH3=@ZwQ+j3?wI-w~R1H5<VAvL@gY6XuMh>&u_FQ3Ewu_$79W1CDsF;QPQ^kqUABJV93hPRLbV?!1|-n0tJ!l&PH$qM_jai6MPnAE_``_F;<)s;^o4mP$C-#B~EspWff)CUJ_s4uvuM>reD%A+SltOraXu@DwO24240I|90Gwy7BkL#v@VdKF>d%b+yXn1l=fRSmCr1YIV?dyCk9GAzgXCG$R)r=G*Wf4NSzTN<zlgIym6WJcZuZHnfI&s8$7yWLoLGprDUrvUOP#2whIdOo)V4Mtdd20NyxgbFsi>Cn$B=)z?n{|EC%79`y+Tl^QNexE;WADt5rT7Yz4(N-}K5OUup*5{Kz3)KukIs^psQP>q*7?!XR7l#;Ai3>_kn!%^i6;a{2d(9;U`i1`Gs5&_GafvGz<YvhdhdUAuxABN*q-H0kXVVE-(8o{?zv!=^-MDv&a4g4+(_Dpd-V^SF88azhm<q48p<7&bdAF4_ciDeXix=)rl#;{W2lw)4)DC|YQCyN)}zSIOBnbrHe~s2z?ng|nzfm1}4$KF&HUCGh>DfC>Pi8hRpmN_uyB7@f{pXYNGxY$7J9I%Iu96h`%6(54pkIf6zoCV-Pd4yhX0k!u(Fcz5?JAn3P?vu$U*kpnQ+)~~16-o?8rj8&t~@R;oCR~^3W-4=ycF4?cZCL!KVh}2$2>sex85m1`2F~+CHPeg8NjP~266U-vjc^U?YB3g+%>;$kkVW^Sve_YT0#(u$?Ie~!*h%qYWqX-gP=j#7YH<pCeGT-ZVGwwiGVBCuHO=uYTeN78?<cdf~^TG)+qz@->`+^@#a?;Ny3nB2A*ihmn@bE+~bt>4zIe+>ZZ7FScs!ci0GBMUOod0^qt*)v(J<1L%H8CQr(^UfIg8U#}Th0=9(SnF4Io;CU@!pDx7R1oFI-~z-gCTDU*m%C#hrk>C+V4+;=wJR{^qyi&TN*v6w@*Z)yD4o21U{Utw=^A@qKGYz7?o=KqrWu?gmzkVgKF$yB@jgNbGD0DgZn@)D2{-r+*$5>rbG*=2}~oWvsIP|Y%nMwceNT1SaoWh%?%l}oCDjTU=vy!yrNU3CL%O$)_Bk3kKxV@P|;*-X6|8-qSiomWpnFRe5-j6*hLc|y`7~xM;wLr!I6%M;0QL}b=YJPGtzXgE*M%~`s-gpk#Y5wSBPVuDUOGg%T!G8Dnz6Ifb>85D+NGRi=qX6UT?~EsY<FnblvU~S&97Xsx*I?{L_b|<2*LP*VN@(c;RbN=iFR<Uy;}%NKKL`x15Y^T0jY;)Xfu?&8p)HS%J$Lq_7KHfgpN>)uMMe{9jV#s1Exw>#}l|J*127v(rbbdok=66KX;B**k5*rGc8@K5i%}vjUh!LJ`4kImUb+E%ROt2`@CKU1$k8H0>$9YJfe?<_3ki*a%nc4R_^8e*KIQHqNyaG$PmxYK7=!p5y<@!R*V=28D~B;EtVymjuoJ&kiU6&k|2WR$<L+=gZ~$4!f|JYYn<kZb-jtR@{7;i64ZP4DyZ_KG_u3)(=;O(G3WQW&+Uv|5z&5wo)!-vgw$E$$HVC7jNE-Aoy>Mqo7A47FB>{?XuRGtCI3~7+?KR?z{lW^hVLQdLBc`Z{ywt04J`AseF*XD@GusZ2C<0#JIz3VU5GV$HUM7w$U!ulmbhVhjWCI95~R>vJ)JU&3cd2^YDmr3*)ftxlo6-N7`COtr*|<O?+E>hPd#TmL@0jNIhqAxdH*yH;a~vchGW#+tH=A-KyZIhh1jMx8s;TymggP!BS_)du9n;iJ{vHHVR?x6%~1M*~a!6yCJM5<?EL}yy4gcgF?j_MQ<nq0Id@-&g%3f^^_4x_S~)tsQD`87b#mIO6%<~Uoe^&&}DHA85hp%zfHDER6;0t2o<+=rgCqqB6j}56w3z+j98~RsPw}%A6Erq5Ds}!tT!kIApId%d!@%M|K%waqk6b!4EjNRP_i#>vc#JM_d!-@Qf5%hS_CS}Z0Vx{smxJP=KD$_x8`kDo}d4dW_1ptyy4L%AA=IM8OVzFO?4z57mWoTY6W&`3olMmIpc!7Pzz|JL-5M2b3fw;UL>H3(Yc6+u>Yd;X+_a%9Z%P-h*hOclG2}eIb+w=Q3NOD1yS2C4|92n<Zaj&6qjk~NPhH>U2=w4eeEVRf-E^ky;E|aNfmSvs8|@g1UC@02#jIP4dk77&Szpr>EhT+d0($8CFa{pS_ai4#3l=_qz_hdc&MCg)0^4P1+Al(yQruI`JCtz#pP#dSAGispZPpi@N^YlF*WCvH-pU+CRIk2(I!XQsEgIwS&C<Ni_2_D4-bCLz#-7-g39`-O=Mv3--E5W)1b)(GD|rN9*2-AqXlx6owiXP@}CM}vq8UyTBg7Ve-f^Ag|Xt7rml>~M+w8&#`Y{7U2eeWAzYs*$%wfmtEVIm>AdcPf#B8%Qh)k(+Fqj~3GQgp%^5e;Yc=gtb5}4FukaHT#>qKs2{FYu1l=aC3~rIjysq1=zhj<P5Lrl>!8Yp~(}JdVpE8hhU!p3Vx)Qe^r2A4Q_oRB-k+q4Zb}*}8@~#xznc1jCf?C;>XI<o%TYo1qT8aiig9Oj_mC$s~(itok;a>?45V}2iZL%(XF^El5+z!Q^r=|k3Wi+Z^j8Jvh2Ym;9taDDl{m4H;rx;Jv_9nINt2itwye(OVn?+lgZdSMb`IOUv4KSIv0n#Jm<67=Wn^_ZULPZLP3vU#&Jn3NQC6W=;>cXLJ%La=VisPRolyJO+!VMe@@mDp~I@dgUf?Z=CVdyX}l8k!f<T9LL&FXja$x(26-#e8$L^B;RDc3HXMzO$2Stf@F%|~K6D*;Y9wCo_)e$2Il!1u5`7$&gQy0#&Y5c6hem2=;iJ->}Q?kIE|n|^ckzzdo9kWrv|%w~aOk8-E695^7rE|}$D#grP@_XzIA!TYdvZ_E_p<`$<y+7hCNB(BR>QqPtl>#9yGy2a@;&%GG0z%zl<Z%1Bgavjoa-NU)q+GK}6TMghhBv$>;OuT#XW-%0qC^7rYvjgv5%P&HqFoj-5opfyDQSy5f1OoOOK`?NH*55As^&(gX<J{~qwWQ7WQhxhN6mAT3A9IVd78NLe@DDWuHgP|hTR$VqUt$?^D5}J%L~T?5$6X9v*Ah`ge$Z*3@{55(G)zDRBEs;c7FRWgR;o?WJ)3?=0=9rVF?MboG3%B1y-{75S~ppq?F8C!6Ld@l0v$yb4S&ylTU2Jd+lW;!BYi+XB|FnQ$!5{~yuI%&3PgC}LD-btOG}J&^Z|f)d`M(wmL_t*7Mxo5`AjFbMGV?hlV!`;Jar0WG(cl_c3u}5PsbHrQ88@>Vwdf`dx@h@aHb7vSnPIv!FmdVLOj2yh}4!(B9CXG<)51$j10#coavCOH3O1$_`(EJKYgdDc-`aY3^wR%%z&?wt(9K+qJNO6aL-n9bJ(UERB5Wh-u^gKHB$#-qm!L*0(wV-l|an|vcYSzL@qc<Xq7?~8ou&5T%MIPpZD^u3bAJ`h7K2=+VJPgDhsSf#B`%ihhIW?A=z@3-OO4u14=F${6@C47528@#dh~CZ@5Hf5J>KnADH{si2{TTAb0Cho#O}#)P6Khc>-nunu_TD7D#w)O-LmSwmBtx+An3&=sli@5qp$}+I>$Qx;(qH<M~oJ>`VTjvUYt3xws+wSl_qodBFj;@yK*((utX<V3Xi<Faq4iMNDXd7ol#LdbQE1*CwU#P&`FxSW}|NiHNapZK_)FSv;GBP81R_ekM|*W>M~+b|fI$?rpoldA!||jqYQCpKo|{%(JN&Du?)c0^r<abiAZtn5;lCp16Lfy!7D6jQD49Q5HGK89GbC8TA}y;ZwdTyPlvHY+Ga})smJ1y8*9jZ4$=G6{u~WtCU;Id2@CV=5*GKCQ51#@Ka22Rvamtb<2BUrod{3U8{P>huV+JR#yNgi)OwrlAYEUbphEg^nynq8<rpVL6VsE=L{oq%kpw{+iX^nNlPu4+w@1TeFmZ4f{y`q6k^zu>(2$Icv^F<j-rFqam-Z$qd4qvD&dhrc-KmK0a0k7h?REW?i8L0_7W>w8zCO~rCgV#u=5N|NS79S{PFMTKNjnTE;6P;?R1@-41Z?k@rokQn-`r<gTq_h*&$b#iX27M-n1ndfFHcKe)!D&Z(ao)79go$9c(l`uL8FSPBx<)>@Z>xT#Zr16_(lC9;OC8Ikv%p^^eR2-}r6J5le0zHH%-O>4(xjb0UtYMsqS-A%*zAH<Q;G478KiLv~Dr8GFX6u;D{_6`RCAC$~@^DXhoT=o#RI<m1=y5~abC<0)a2%a}a%y~FE5C60zJ(pJ>ub^(>fr&>u*yo|3(rLtu+<B)CA&{!4z&VMnA5Sbw_rkfWdA|#E=v97NuS^5<!{}28IVrTmA$byP662~J@6H^HHQO96ZZyq5926S~2dRvoR)K_Y6>;MR_*sb}}oqObE#fTlKr+_fqM1=U67r<=Pa}t!9F7Gy@?)30v@3Hq9!9`+?%1AmRRA`^gbR8?s3SQ_7{qsx}2A=X7x%5*!9Va(Rg?c+rSRG0zD!|K}*vs<RcCd`){;}LwfZQVzD(4betNvYP>v=6~HPzSWLJFCKXjS2R1NtDacA9P1iH+Pzq-e>y_Vx&Y&tF5au6L_o8!Ut?;-U3tkwpFUr3b$6`)JtIe#%B67fkV^Z1#sKL6u1%913z5@!7%_ylMOl<YaSvWZ8!t6OgB-(QY=~DRgOBgF&c~f<1vHI-Re}fR$LzY$CpxaP8cC6h`sF6?I$FP!ljyE#{^2O;4do(-{=YW;cTO;SGLR0<9`i8e$MuHb5|cXYBggfDNVXxhP!7q2NH1=U;jxMD=0?U?{+vZJnt6b+h);z-9?lkAQwEsjUkKLQd<WO8xt#u_D*U29Y5|W~I`_gDc=%P<e#FOh&S?TR2$S$-Lg=&}7r7FO=QH8&_~#)~60d_q8u<X0&T%)^aUM4yd~1HtqxCfR1s)DmXA3h~XIDnKzhAmATb1t&QFIf&RPb(zTOy)*Bvd>52ktSX~^hwNL}kJ9Jh>Hg!{d#LSZjN?{#NFBGDHl)36#u-FEW#c*)(De*(WP_$LT1mh2xY)(urJ6|Rt@GvOQIU}r*F#91P@SyG7QYUV7!Lz&DKiUh|ku*x!tN+2vo;E^!TxoA5ENg^wo_huUY{GP8JtnytJT3EO5;pWxG25_M^9I_CRRvGWi~J@bJg(qfw-C_rL=Yq%EEkj{!X)3l+{To)|4+_@VIOF?Vq26K7>aOBlKZbS<~ZX7JLR$|&jjWlHxgmdC8kus@K<{QHClUXDv0wXrN>K;-6>wN3exF&Qk+@HGsBFG$CDS7;qT<jcI~hw;B52`P)zE?U%E&ARx>DWt-=AFAu3r#AAKlbDo(gFBkxBo_|nCj6HxXFYE|dsabNU*oysu-U)82~CJUkxpF+1jNl+=O?o~DGL^?E6a3}N<U`SSa!2bcS+c__3$~h>6{D=iu=ig{PhiR~0Sx-Iq+6x-qk8630?3{R7l;H4+ej$=?9P+c>Q>b>q+XB|!{N<~J*$t<Ts(`Uk_My+YmJ*Oxi^E1D@NV%q><!%8ZX;Otsjv2weuxKn)Tx!{Ek@M-G(#92H8ISUL*%iO3Q)w)%74#+1A#ztA|kwHpR)j-O=tt4EhCq)I!Kr=U6p<QX6G`D@4o=4FwfJJE;{;Z`mQ8Nuh0KL5V9~`Cpv~)k#9U*0Qi6jog*b0=pSc7o;(L5gM?Uv_7$hxD362BCJ%&`_dO~5$i+ZVqn=7WqVB<#ol@koB~r6i4z9HKvjDwXjzsDK&L(qbFhScOLOepj_=nihD`!e!FWL<7FzEJMY7wX;t&Uc{^86y{ndf=tivffyYx3^1s+V^yIHMs>yYwemFGpz|P1alw8ArtRf=ul$@^}@H1I!b088~i9{&<U=)H;4+UgeFoV@?HrO)xi&&gg@5dWUXbNni3dem>|7bDG@U3CehNt!Jo}LCWo!SDk1C?{4reM^5_Fft)Ar1IUAXI=#oPOa&MDxYf!}?JSG??n^kdN@KU}$jm}u42XwZZx;*Bh}r>v7_2F;sxD5qPy57i>K{uGp6g>Upl%v@?92=j>R?$ddvoB8n5j|7uLeL^-%59PNdqx)Xya}VrX^phL&Nz;CzyAZU*D1HImu6n{<p@wlpG)iLhxLZMV{*pH_EGQZ{W0JMIaQAsrhLDG7twTv^BAzlJuI5__dFjo~tI<t%Zv6tVd4V2a*m;`WAfv3|=^*5~oDu8yl|>V(0xX)zORlOv)Pxz<0=hI*oQCc1X8K!B%rq<uTyOcDSaLGu@@+wdq$zbO7!#Q9v3<OClNXyqr5jyGqho!LTLr&I3GU#M{F%c)L+v-+XPsxQz)w+{+(HfG^!Pu7ePN#7_Ga*Y*~Bs#;=M2hyA`=v7VQ)g=BZ@=>Vo0JHoK2!<=Bd9n~@Qa$2nw(V93B$dImm$gUHBH$`Ib<E~MS0kzy3n?Zhu~*IAOxq;`AqWQdI$Q+0>s#TJX5VV>?G15P>BhT;?kuuk6AN5fK2dH*hmR#Hyxp&~<n5BK-JPM%tev-v9|e4<w@3dd1ws}xm~#X69S(5%98eD*occL6RvxMzzqwhkAL}~o+TZ#_=093l)|FUF_7asx%sWTfGqnwR(_j35v%wI9V$>lb_KBxZ)?2^p-M`OUJD;<1oYm-|Vb@2XpHH8<ugS`HlAHieR#Z+#pR?F>jjoN`Tfg++1<cBvYN={Hn&AE62Y#yJi~CSVGub2`0ZOp#&W%p{T(-j=U-BwkT!c<h-U2-SBV?e38Lrhkn_%jjy^WZiteLt4_#8^Hirj97#r+&~I_vq#fRb0(XW6MTLjIkf@g|uz6cK3>G{aPy=iCHZgt;nzz9SONpIr4bjClk6$*vI2Br8aa(!i&NEsfU<J`%j?`FvMaA`n`Q<Alxnrhf%c<Bq2&K0)&m_<D_Eo$8E@xE1p1vpFln))H%%?Ry@RpR|xSX-}yF(7Oa%&JZAfQ(zd*66D+p%HRol_F_J-?zU9;@DJ9Wd*7>qWCz$SCYeXdFWc{MyFx8d%UZ|Mg&<<HyAj^RYO1*VZgjj)^hj+Qtw`K2)3$AVK`SKoUafuDnW(1L3`&CKH|{uv;Msq(@AB_o`jNII^2Pkc+OvhfVuZ;GFhPsivk#}E5I@hmR1)h>BKqvzgh~m|pnbEX&ma4-J(#mk?#?#RN}VS9Jbc;E%uXI$EwZhSqeT^o-<IWI&sG1+-0QhSjg1la4=r(g?6SOTz(6X)jT(a=sH&3s9Dfr#x*<Mve_ENK#F#_CU#==>6SF@yhNn0Qn-9wr8A)~`QA!c3a?+@T))MhWRkaXk{Bu&9EISbL)oC}E|4<yNY~6E(!(|5!NcIr;RxIbCQ7~fwv+@kp;(x()PY$O;A-Jqn`UlqkP<`BG!eLP$m6X6fE*6ADR0B|n-E%ktZ2P!SNR+}uT2-1j^8;cv5_fNq1n7IxZf3XJ?ZE3G!Z-e-s!B9to$eg+>twdFG}dxDC>7DZ!3UoED;rwhWFwRR6o19dghUS(u(cRu{AL(`QXN<q&Rk6XiTD$@lZP?vFc0M{uE&7N3nSo`!&E~~ULQgL9u{J87){&Da4{bF$_pI2nt;7*WQH!n(9C+D?EJVFRmkMYILDNw+9mZW8|?uSzAfJRlKQ|SuOXIK0dBnTt?YPr8TM`$_M-g*QLYmcb_fZ|xP2=`2XvRUx0=50lIBhfcU5SGugX&c!&muo_<d;&nHQ0m1F5(_x&gw=$;-OAcbvpFM0&ZEu%XrEQ8kKLB3p<g+gd*p^6j3p_I)1wGG8<#XD$techC-lfZ@}k29f-){cIczzxee^rzNfw%OKAMtyAHxp%>jF;a(|yc$!eSw0>Z%p`?&Pto_?r^6rfx+Uaked5k6G?!*uv4nj}L0MbvLrw~U*#(T#T15NZ;nk=ZMRCDC^E{jD>ebb(ns9>czCiiJMQe%f2CY&7rYvZInIx?7nM)3G9coSO;mMDL`g=P!XjSkdsT=R!hjvG@2Oq{n@;b$Q?hH|Yfq^hqshJrHG86+XPU1MR1c!jj+O!AAIXGTU1AUTqSjGHK~7iow|W8W|^H_p44jHKRzd@ntR<HdsM);tl$TYF)vKIAKp1>dod30`uLHEDLd^yp~FUr*|lv1B>h7ob^#1-w~SuF@QXwDda%$)D$EAO_rdnP^O1$E>>0Vk<laPQ<70Y<+6bzF6ZAeCKE9C2rn*To-$9@9w27NrLiG{p5&g6^+%<<tw1Ute4#b@NJ}hUz&j!Z<r4^{jeP4Uo$MC=wP(m%jtn!gIZC^m=oE7njt|Q@-AvGhbhc3;R%|T<(6jKBf|?yjnOqk&W7)2sGX7AoQR~wn^`YqI?qprc874Lb)>^q@-9|jF?A#}aI{xpWRql_cF-ck88Hj6#*tjSihhv;p~o3NVLRewD6)_~D;M-9N6DzIDXJOX>AyI^Ym~8&Q8Uo#8fhLlBpJ~YbBbJwx;aHS)8)?iB`PvaV(MiI$KeMlQ7%&JEG>Jl+2wmT(ux<<-e0kE@{dOkBRR?~71bpL#c)CC%q=PKq;E_NP6S{ArZ>R7FGakGRve3VCo=GDe9V|TY$#*2rh*>%z8Q7UW($0ZMeb!+gZY%x3?&nSVF87VhCQG%vAz@1CleqmvNprAs2gNT9y8D<9YlEQ-1V=?iI(|?)1o$MF7}P!i^{5TBoVm1uOdx}<oPHVj13U~(XuC3GjhlCx)*7Q$OMdz&}-b!)FTAtkj64iPOy%t@YFzXz>JV+VSR&cyef5`j90)3@y5|<zQ%e~$GPmqi$>6X-GbF12c=0#4?-@I`Of@GB$<$eAq|d2MZA#2PcRES{g5j%7ja(m*yI9*kF@}br_h7O6O%~pAHpiX!-fKORCokhFfj=fcSRQ{7pO^z7^2Fim8c+RakR~N#S@xK_Dg0|CI+oE1HI@fL*vUb0y&?qPWK<@s6<q`&3U&(YJ%(Dw@puBzI?!%-{(@I3Oa^gna5hmXR^p!THi_SzqI5^W%033eM`6e_u?R{)&3RbFbbDe!eAi~efl45uC_h+du&non>hDfgD9PitzhVR`@DhK%q!fdtuxL(DOl4iG*mr7b@Su5fGZEFZHch?l<{$-T{p#|Bn6tfK=W*kBzaW_$`(9-RWbPZR4icp*pn&7f$U^{&s^L~_6|(c5mV^RnWv40<pJSEiYLw*UVo_ul@wVxKx*c&?O$c4<xwv&DPaWDQH>&DS4xGnbma*j`Omh|w6NM(v=OJo0eeZnggrSfIl-}J`c>Q;o0u>)vC-DR+$!(x3#eS@8CZ*roL*OSid%d#xTH74UfF`-Ujz^vT7^MBrzE`)5<Vsz+{QUB<>yFeL(>|^Dh6f)uz5T+;ydi(`&~?kR}eUN5FWA$J!{&Xrt^EMkR<^+0)-NK>{kM@0CG287AX|%q+s^_q&%VmKi$9$a)q>SEEzf^B>|>*T0P&Awo92Tw1Lwr*PKeQ0VoCP#mtaxk6XMAtU}*16-+w9QL1pEM0KbFo$?Tb+;nM`J>pVZiMviT35VpSCbuH_tUZIRu)DS@uLk1zF>hp8KeiVLQZPRd+%fB(YfE?~*U;N6_Y3^&H)M!;0RR(|Y!3A3*U%SMu}j5b55jR}2bHThccvU|XNJ^owpD#@=EUqtr*kbQTeZUkF46YbrYN=lu%b!}k2bn-BTsGg+9q@BOS@iU>5xt|tDfK!ZkvQoc~7Hko#*LoD=IN7?pB3jyXfl(>g(?!%rN%acaKQ&y1%HX`m@QRd0jS)CPP^FpR3w-MsI($!TVNfESZ!#D)UYtM~P%`c?@#}DRQ88bYyBAE+@%sbu&+gaHC_SH5smvUYvm;<6p2)j9qX7UrlAt(@yJ+V|unh5>j5IncoNfENJ;RU^dtdKecZ@C4c(Ysko|W*>>14__z=C$<W6$#O&zM2JKVSuL%r(7qcay{9Ck?Q+%$b3hnsRte*F7dl>k&&)1s(bLha#<37QJ9K@VxwQw^tfSVM)&sA)q1alU~8}RCH8tnPVd)maw*oPxV+9P3i$x0}7Y=@Q!s>|;QLpKCP&>okv2g1&hk6}m!9u!IXQG~FO%5juC!?~QX0%SzD>#Wm6NTGpN=UBFR!UjBEznB@gobyB<?3i}*qyyS?uAyxeBxOF@J-8{^yYxnc_T_{Uzan=b=2#zO0$9Wx&3e?qkP08fvE+?vchC7%shXXEkBVto_CrrzyaQu9!6aB{Nu}{{h(LwgVb@j^`4RAcUJ?D9;9ULT^Y*px{VU>=iZDL|kT;{meQKMnqnE@7xB=Fi8i3y3VTX+f8R<t*ewHq}<Yr3SAKO&gHp=&#Olz5OFBC9AyCnY9nV@?OGy53$7!Kq0njS$}_1((-x5@W)uRwZ}B6hs&lGzVN;{&+lN`Ueaas3z*RM?`hdNM<-=Rn-xq-Z1O2$OXJHH(3s)>77BC5O=c@bDly7mWoVlEZfOw9ABIE^F5*F(5nL88YMNH5}Q*Qun4hHn~-a-3pJgcO`H(wuB)p+p8t=kd>^urx9hjZaHTFprKLK!@r)`XV`e{1Q!$B+;m@7JN<p)cPFsPuF{HH^Lv`o<N1z7Rx&NvMICn9D9_?>xKlmtt!HfQS<$-bCy9X>o<aK)bZjuSn}y3G6=S^0eE;9k&>xAIMKiYD#u#V5<!^JRA64JZdq7t@EMAC4{tlE0OxJ3Kqf6Z;(5UcwwE_vmf*GW>9`vbuwqd?QRQw`IJ7OUFqQAnKRt4RX_7+{3uFn8IL09T}5NfO4Bufu*FO;<hKeXVyrQt2pZvrRXzR1s2;SLOEz`TZjhu5BdtO!~zKa760sv$x(ClXJ%VokqxhFII-k014fDm}(1M^R4cVVlwe`%QlA6U`PIwwS#Ys2XRit%+Bk;9ri>6Of@Lsw9<jc|$3~;+|}MekHtTkpd}v-GmPK@UQ0T&%CW-!}F_=R9c*!s_KxsiVxC<1#;+2DLXj${wcr`lPz9pCgz*$beP}C=;1Dm+U>k%!{nv5)as)k{FL!TpclbVAO2!AnpFM#JUe{Q{!%Q1wKR+EbPes8pg*^{TVkfaiY$%vrj{E7-39%~zc-Aav+&p&5*@@3Wy9{pS$#f9g6Vi;cWGeTsu^*T153%SK>wM&>mxMv80!#gY|!r)O1ou5wetP>W7<fZ<m0)bU!f0)o~N^<Ojgt(#-x%b^oN#YZ$wO*zJ0H0io(H}ak<{o4MyBQFp*{qB#d_?MjCT*F{H|Gz(yTPI7W#r+Mb|M5}Qtt+{ZQ(N);XCgz!5p?E>0p6+Lxb1z~uen&oFkLZcchrcXEN!f8qmOqMHT;n6vrfy_et9?|DN!Y9nYI@-ZyjMnjC+APbWl&8OI?kE#2^4Ry{wTv{q$ip@W{YiBa^Pi8+6~ER59|}tg4KcFl26+p6{7HV;wE29{=Jw?<9-rKRVvwU%ptFms`||rmf%#7aL?Il9Xb+4+sH92f7c&`uuV{Yem-bk0U<7tPh#(?yKhcuGr6odWUv_jj`w2#s8t?-@|7npW-5zj)x~6Y5ahf`jErSXk5UROf2?8b5w{Z}uA<YF=ySDO(Znzke@!my!9;)nWcD5O59ykVo;pKEv<U3C!sWMVIdM6l%{=EVc8%>Lv3&@hs>lKtK%>-}IaUXpfoEM@{!Wv_73i2&g@EeS@M&<<3E2<?6T+)DGKZiBz&E4Lt#wGzp`Y=V#+(KN-&FPK5_rU$iFM2vpKBl&fq9{y*`CPZ^#FLoo`uR~1b>hVcoj(;q9N874fVPInomq?zq1kE&GRVm9Bs`ybTh8H=S2J#HB$MwTSl{7iSVyH$N(0Y!5enhS9@{dT6o0>K#nBX0Q2a!)BvVf+Cw66@peVUIU%<lguyE*ll7lP34Hbn!?WFw!4Ds-7H={z5Lh|AAo7(0Qx(N&-63-)_HrOFV@_p;(g~={j<OL)Zv44?B@eR|KO7FypQi~;CqVb^b04g9?{c0pzs&4mM)M1X*Ql;9+va@V~+b>>lNPNZvC`+l&-JrKh#K3Alzxa(V$3G~_v31qbooJ&Vgc$V0IWdBQc}rC-EPJ#3ZSLtP--c?YzE&k0=Z;CT^rI6o{AuPbV9U|%%6%H3#~1z)RflibZxy$;9bbGO{m~2~BD(qM;MO3UeXPXKS)(S2A6^pJh)B`|HwFW3YI9VOVr-SUv?rnr#<haXrgyghQsc|_)<$0?O*$FT^FZwGT>uKejv{nK-HObMM^$IN&>Use(D)BTCLwxdZP6!^EkBc7STv!6?hl)w#)i~dT2uE=1<HV)zVDY{O=kPBQk6#`r*|Se{)-DjDIH@I$+(pL&lXMqJr{y&B9o65HQF&xu6c{)H`D5CA{q@;4o~z@V2`~Syyeur_#n=M*Bz6h5R}L4@jlttsmklUUr}LjZ$2L^S$BsLct?+@b;HeOFM67Tuxg!WR8g{($6Kk_E}j1WrTf%+4FV*VO1))!Q0!;nkopo-*k?1+4ZSOlvDa267(bqvqc1wu_IHeNm-G%^PT_g09R8-uP`8Lrhtg!d@qr=~M->I2lhfJ?2y&7z{2i>!`-UyCr{rbiFJme0&}q`Ob!VZoaw6s{|1^YkA6$a`yP=I*{jIBqmhmB_InKzFD*CsZB;zwt%C4QSE5~t*vImo?_nERh{EjGvl*SF-VuXv~r0zQG3yGRk&l`eO4M1b7@=S&BNhBC-V1CoiXw;<Kr8K3rTUIu4TTisG;;C_q1X5at98xc21=J(>Xvc<dQOQhfNY1TO5lzG6URbTF(C5x1zJu-<I}(yR1SKFTF?7do@m)RVYIdj#uh;)1KBGrL=&0&`k`5I%JuGqb+Qi`a5AEKPaW>IFB2>O?e{*joNupeHUyZ1Z000"):groups[i].append((l,r,side,t))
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
   if p==part:checks[p][0]+=coverage(u,g,b and not out)
 need(not groups,"extra data");need(checks[part]==[[4963,1596,522],[182,1,17]][part],"cell counts");saving=F(W[0]+W[2],D);need(saving==F(1486677679,D),"saving");return checks,saving,saving+F(RESERVE,D)
def semantic(part,cap_numerator,bias_numerator=0):
 need(part in(0,1),"entropy ph")
 checks,saving,s0=_semantic_verify(part);cap=F(cap_numerator,10**20);bias=F(bias_numerator,10**20);coefficient=1+(F(1,2)-bias)/cap+saving/3
 return{'checks':sum(checks[part]),'local_reserve':str(s0-saving),'saving':str(saving),'semantic_increment':str(saving/3),'coefficient':str(coefficient)}
