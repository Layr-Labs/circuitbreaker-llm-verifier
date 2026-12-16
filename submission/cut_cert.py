from base64 import b85decode;from fractions import Fraction as R;from hashlib import sha256;from math import isqrt,comb,factorial,sumprod;from functools import lru_cache;hX=lru_cache(None);from pathlib import Path;from struct import pack,unpack,Struct;import lzma,sys,json;from array import array;from bisect import bisect_left;GRID=12;D=1<<30;E=1<<80;ROOT=isqrt(2*E*E);T=R(-141987,400000);HASH='00e18ad839e4f9fad0fe15a683619ee852a17aa60156ffe7ee682183634b1c2c';ht=-(-(1500000000*GRID**2+40000000000)//GRID**6)+500;hu=-(-ht*283//100)
def aa(jY,jO):
 if not jY:raise ValueError(jO)
def am(bB):
 t=bB;b=0
 for d in range(40):b+=(-1)**d*((E<<10)//(t*(2*d+1)));t*=bB**2
 return b
PI=(16*am(5)-4*am(239)+512)>>10;GAM=isqrt(E**3//(2*PI))
def expneg(g):
 aa(0<=g<=32*E,'exp range');db=E<<48;j=db
 for d in range(24,0,-1):j=db-(j*g//(d<<10)>>80)
 for d in range(10):j=(j*j)>>128
 return(j+(1<<47))>>48
kk=(1048575,1048575,131071,131071);jK=324;kl=260;dW=104
def gD():
 for a in range(-80,jK):
  k=1 if-25<=a<72 else 2 if-48<=a<127 else 4
  if a%k:continue
  row=[]
  for ar,(eB,hf)in enumerate(((-80,0),(0,236))):
   if ar==1 and a>=208:hf=kl
   km=dW if a>=208 else 96;cB=[d for d in range(eB,hf,k)if abs(a-d)<=km and max(a,d)>=0];row.append(cB if len(cB)>=4 else[])
  yield a,row
def jt(eP):
 aa(sha256(eP).hexdigest()==HASH,'wrong witness');o=sum(map(len,(cB for a,row in gD()for cB in row)));fY=lzma.LZMADecompressor(memlimit=72<<20);dc=fY.decompress(b85decode(eP.rstrip()),max_length=o*16+1);aa(fY.eof and len(dc)==o*16 and not fY.unused_data,'length');g=bytearray(16*o)
 for e in range(16):g[e::16]=dc[e*o:(e+1)*o]
 from struct import iter_unpack;k6=iter_unpack('<4I',g);b={}
 for a,row in gD():
  for ar,cB in enumerate(row):
   if not cB:continue
   hw=[[0]*4 for bu in range(4)];t={}
   for d in cB:
    for n,j in zip(hw,next(k6)):n[0]+=(j>>1)^-(j&1);n[1]+=n[0];n[2]+=n[1];n[3]+=n[2]
    t[d]=tuple((n[3]*D)//j for n,j in zip(hw,kk))
   b[a,ar]=t
 return b
def dq(bw,g):
 g=32*g-GRID;dy=2*GRID;cu=(2*bw[0]-1)*GRID;cF=(2*bw[-1]+1)*GRID
 if g<cu:g=cu
 elif g>cF:g=cF
 e=bisect_left(bw,-(-g//dy))-2
 if e<0:e=0
 elif e>len(bw)-4:e=len(bw)-4
 b,c,h,k=bw[e:e+4];u=g-dy*b;j=g-dy*c;f=g-dy*h;m=g-dy*k
 if not u:return(b,),()
 if not j:return(c,),()
 if not f:return(h,),()
 if not m:return(k,),()
 r=D*u*j;y=D*f*m;return(b,c,h,k),(j*y//((j-u)*(f-u)*(m-u)),u*y//((u-j)*(f-j)*(m-j)),m*r//((u-f)*(j-f)*(m-f)),f*r//((u-m)*(j-m)*(f-m)))
def kn(j):
 if not any(j):return[0]*(len(j)+1)
 b,c,h,k,q=j[:5];bl=b-(35*b-104*c+114*h-56*k+11*q)//72;m=gQ(j[1:]);ad=bl+(m[0]*280965>>20)
 for e in range(18):ad=-(ad*280965>>20);m[e]+=ad
 return[6*b-4*bl-m[0],bl]+m
jZ=tuple(expneg(a<<76)for a in range(401));k0=tuple(expneg(a<<68)for a in range(256));gG=T.numerator*E//T.denominator;eQ=E//2;fZ=(E+eQ)//6;iM=(fZ*fZ//2+(E*E+eQ*eQ)//768)//E;k1=GRID**2*E;k2=GRID**4*E;iL=3*E//4;kt=12*E;ku=10*E
def gE(t):
 if abs(t)>=ku:return 0,0
 l=t*t>>82;v=E-fZ*(l-eQ)//k1;v+=iM*((l*l>>80)-3*l+iL)//k2;b=l>>68;i=l&((1<<68)-1);hz=i*i;m=E-i+((hz*(kt-(4*i)+(hz>>80)))//24>>160);f=(jZ[b>>8]*k0[b&255]*m)>>160;u=f*v+(1<<129)
 if((f+(1<<19))&((1<<50)-1))<(1<<20)or((u+(1<<100))&((1<<130)-1))<(1<<101):f=expneg(l);u=f*v+(1<<129)
 return u>>130,f>>50
def h1(a,d):
 i=ROOT*a if-1048576<=a<=1048576 else(1 if a>0 else-1)*isqrt(2*a*a*E*E);return gE((2*d*E-i)//(2*GRID)+gG)[0]
def hh(j,f,ce,ey):
 (b,c,h,k),(q,v,p,n),(a,d,e,w),(H,o,J,r)=j;g,l,m,t=f;return((g*b+l*q+m*a+t*H)*ce>>ey,(g*c+l*v+m*d+t*o)*ce>>ey,(g*h+l*p+m*e+t*J)*ce>>ey,(g*k+l*n+m*w+t*r)*ce>>ey)
def state(eP):
 bw=jt(eP);jV={a:tuple(l)for a,l in bw.items()}
 @lru_cache(6000)
 def dV(a,ar,d):
  t=bw[a,ar];cv,f=dq(jV[a,ar],d)
  if len(cv)==1:return t[cv[0]]
  b,c,h,k=cv;return hh((t[b],t[c],t[h],t[k]),f,1,30)
 bf=i9();bf.fine={5:None,3:None};I=-7*GRID-3;Q=22*GRID+4;k3=(8*GRID+3,27*GRID+3);kv=(0,0,0,0)
 for ar,fW in enumerate(k3):
  cG=2*ar-1;jU=sorted(a for a,c in bw if c==ar);ba=[];es=[]
  for a in range(I,Q):
   cv,jv=dq(jU,a);l=[kv]*fW;H=[h1(a,-cG)]+[0]*fW;kh=ROOT*a
   for e in range(fW):
    d=cG*e;g,f=gE(((d<<81)-kh)//(2*GRID)+gG);H[e+1]=g
    if g and(ar or a>=-3):
     if len(cv)==4:b,c,h,k=cv;l[e]=hh((dV(b,ar,d),dV(c,ar,d),dV(h,ar,d),dV(k,ar,d)),jv,f,60)
     else:l[e]=tuple(t*f>>30 for t in dV(cv[0],ar,d))
   es.append(H);ba.append([kn(g)for g in zip(*l)])
  for gU in zip(*ba):
   for d,j in enumerate(zip(*gU)):
    for t,b in zip(gQ(j),gU):b[d]=t
  for a,(H,(v,u,r,y))in enumerate(zip(es,ba),I):
   for d,g in enumerate(H):
    if g:aa(0<=g<=2*D,'mass');b=v[d];c=u[d];h=r[d];k=y[d];v[d]=b=0 if b<0 else g if b>g else b;u[d]=b if c<b else g if c>g else c;eo=(g+3999)//4000;r[d]=eo if h<eo else g if h>g else h;y[d]=eo if k<eo else g if k>g else k
    else:v[d]=u[d]=r[d]=y[d]=0
   bf[a,ar]=tuple(array("I",j)for j in(H,v,u,r,y))
 return bf
def gQ(h):
 j=0
 if not any(h):return[0]*len(h)
 i=[(j:=6*t-(j*280965>>20))for t in h];j=0
 for d in range(len(h)-1,-1,-1):j=((i[d]-j)*280965)>>20;i[d]=j
 return i
def gB(k):
 if k==3:return((0,0,0,6),(0,0,0,-24),(0,0,0,36),(0,0,0,-24),(0,0,0,6))
 b,c,h=int(k==0),int(k==1),int(k==2);return((b+4*c+h,3*(h-b),6*(b-2*c+h),6*(-b+3*c-3*h)),(0,0,0,6*(b-4*c+6*h)),(0,0,0,6*(c-4*h)),(0,0,0,6*h))[:k+2]
def ju(a,d):
 dP=[[0]*8 for bu in range(a+d+3)]
 for b,j in enumerate(gB(a)):
  for c,f in enumerate(gB(d)):
   for t,g in enumerate(j):
    for u,l in enumerate(f):dP[b+c][t+u+1]+=g*l
 k=[0]*8;bf=[]
 for kw in dP:k=[j+factorial(7-i)*d for i,(j,d)in enumerate(zip(k,kw))];bf.append(tuple(sum(comb(t,i)*k[i]for i in range(t+1))for t in range(8)));k=[sum(comb(7-i,n-i)*k[n]for n in range(i,8))for i in range(8)]
 if any(k):raise ValueError('support')
 return list(zip(*bf[:-1]))
G=96;ez=1<<G;kx=36*5040;cQ=16*GRID+6;hU=((1,23,23,1),(-3,-15,15,3),(3,-3,-3,3),(-1,3,-3,1))
def jL(a,d):
 c=ju(a,d);return[sum((-1)**(e-i)*comb(e,i)*comb(7,e)*j<<(w*G)for i in range(e+1)for w,j in enumerate(c[i]))//36 for e in range(8)]
ky=list(zip(*(jL(a,d)for a,d in((3,3),(0,3),(1,3),(2,3),(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))))
@lru_cache(256)
def kz(o):return((1<<(G*o))-1)//(ez-1)
def dp(j):
 c=bytearray(12*len(j));m=pack('<%dI'%len(j),*j)
 for e in range(4):c[e::12]=m[e::4]
 return int.from_bytes(c,'little')
def iZ(Y,a,iE):
 bf=[]
 for e,(j,u)in enumerate(zip(Y[a,0],Y[a,1])):
  dO=(e==0 or not iE)
  if dO:jh=[h1(a,d)for d in range(2-cQ,2-len(j))]if e==0 else[0]*(cQ-len(j));i=jh+list(j[::-1])+list(u[3:]);b,c,h=j[2::-1]
  else:b=c=h=0;i=[0]*cQ+list(u[3:])
  if e==0:aa(100*max(i)<=101*D,'support')
  bf.append((dp(i),u[0]-b,u[1]-c,u[2]-h))
 return bf
def jM(ba):return[[tuple(b*C+c*F+h*a5+k*ap for C,F,a5,ap in zip(*v))for b,c,h,k in hU]for v in zip(*ba)]
def a0(b,c):
 if not any(b)or not any(c):return(0,)*7
 m=b[0]|b[1]|b[2]|b[3];a=(m&-m).bit_length()-1;eR,g1,cH,ee=b[0]>>a,b[1]>>a,b[2]>>a,b[3]>>a;dr=eR+cH;ds=g1+ee;a2=eR+4*cH;a3=2*g1+8*ee;g=(eR,dr+ds,dr-ds,a2+a3,a2-a3,eR+3*g1+9*cH+27*ee,ee)
 if b is c:d=a;l=g
 else:m=c[0]|c[1]|c[2]|c[3];d=(m&-m).bit_length()-1;eS,g2,g4,ef=c[0]>>d,c[1]>>d,c[2]>>d,c[3]>>d;dr=eS+g4;ds=g2+ef;a2=eS+4*g4;a3=2*g2+8*ef;l=(eS,dr+ds,dr-ds,a2+a3,a2-a3,eS+3*g2+9*g4+27*ef,ef)
 i=g[0]*l[0];r=g[1]*l[1];y=g[2]*l[2];w=g[3]*l[3];H=g[4]*l[4];o=g[5]*l[5];f=g[6]*l[6];z=((r+y)>>1)-i-f;k=(((w+H-2*i)>>3)-16*f-z)//3;c=z-k;z=(r-y)>>1;t=(((w-H)>>2)-z)//3;q=(((o-i-9*c-81*k-729*f)//3)-z-8*t)//40;h=t-5*q;cA=a+d;return[i<<cA,(z-h-q)<<cA,c<<cA,h<<cA,k<<cA,q<<cA,f<<cA]
def kA(b,c,d7):
 if d7 is None:
  i=a0(b,c);m,g,h,k,q,v,p=i;return i,(sum(i),g+2*h+3*k+4*q+5*v+6*p,h+3*k+6*q+10*v+15*p)
 if not any(b)or not any(c):return(0,)*7,(0,0,0)
 def h5(b):
  r,y,i,z=b;m=r|y|i|z;a=(m&-m).bit_length()-1;r>>=a;y>>=a;i>>=a;z>>=a;return a,r,r+y+i+z,r-2*y+4*i-8*z,z
 a,g,l,m,f=h5(b);d,r,y,i,z=(a,g,l,m,f)if b is c else h5(c);a+=d;V,X,aD=d7;V>>=a;X>>=a;aD>>=a;ab=g*r;Q=l*y;I=m*i;d2=f*z;dD=((Q+V)>>1)-ab-d2;g5=(Q-V)>>1;T=((X-g5)>>1)+dD+3*d2;do=(aD-dD-15*d2+3*T)>>1;c7=T+do;en=(ab+4*dD+64*d2-2*g5-6*c7+12*do-I)//6;fq=do+2*en;bQ=dD-fq;ak=g5-c7-en;d7=(Q<<a,(X+4*(dD+fq+3*d2))<<a,(aD+6*c7+20*en)<<a);return[ab<<a,ak<<a,bQ<<a,c7<<a,fq<<a,en<<a,d2<<a],d7
def gy(b,c):
 if not any(b)or not any(c):return(0,)*7
 g,l,m,f=b;q,v,p,n=c;return(g*q,g*v+l*q,g*p+l*v+m*q,g*n+l*p+m*v+f*q,l*n+m*p+f*v,m*n+f*p,f*n)
def bM(b,c,ce=1):
 if ce==1:return[[g+l for g,l in zip(i,t)]for i,t in zip(b,c)]
 if ce==-1:return[[g-l for g,l in zip(i,t)]for i,t in zip(b,c)]
 return[[g+ce*l for g,l in zip(i,t)]for i,t in zip(b,c)]
def c4(b,c,av):
 cu,cF=b[0],c[0];dE,d7=kA(cu,cF,av.pop(0));av.append(d7);dE=[dE]
 if not any(u or j for i,t in zip(b[1:],c[1:])for u,j in zip(i,t)):return dE+[(0,)*7]*9
 for a,d in((0,1),(0,2),(0,3),(1,1),(2,2),(3,3),(1,2),(1,3),(2,3)):
  j=gy(b[a],c[d])
  if a!=d:j=[2*g for g in j]if b is c else[g+l for g,l in zip(j,gy(b[d],c[a]))]
  dE.append(j)
 return dE
def ea(l):return l-((4*l)<<G)+((6*l)<<(2*G))-((4*l)<<(3*G))+(l<<(4*G))
def fK(b,c,h,k):
 O=(b<<G)+k;ab=(O<<G)+h;ac=(ab<<G)+c;c,h,k=O,ab,ac;gM=b+k;gS=c+h;s=((b+60*c+129*h+20*k)<<G)+((60*b+933*c+1188*h+129*k)<<(2*G))+((129*b+1188*c+933*h+60*k)<<(3*G))+((20*b+129*c+60*h+k)<<(4*G));U=(((7*b+266*c+497*h+70*k)<<G)+((133*gM+1547*gS)<<(2*G))+((70*b+497*c+266*h+7*k)<<(3*G)));U=U-(U<<G);aT=((21*b+462*c+693*h+84*k)<<G)+((84*b+693*c+462*h+21*k)<<(2*G));aT=aT-((2*aT)<<G)+(aT<<(2*G));aJ=((35*gM+385*gS)<<G);aJ=aJ-((3*aJ)<<G)+((3*aJ)<<(2*G))-(aJ<<(3*G));kM=(c+k+4*h)*35;kN=(c-k)*21;kO=(c+k-2*h)*7;kP=b-k+3*(h-c);return s,U,aT,aJ,ea(kM),ea(kN),ea(kO),ea(kP)
@lru_cache(512)
def an(I,o):
 k7=I+2*cQ-8;q=G*k7;bU=(1<<((o+8)*G))-1;aO=(1<<(q-1));m=G*cQ;dz=(1<<(q-m-1))if q>m else 0;return q,bU,aO,m,dz
def jw(bv,I,o,e):
 q,bU,aO,m,dz=an(I,o);j=[]
 for eC in zip(*bv):
  b=((eC[0]+aO)>>q)&bU
  if any(eC[1:]):
   c,h,k=eC[1:4]
   if q>=m:c,h,k=((c+dz)>>(q-m))&bU,((h+dz)>>(q-m))&bU,((k+dz)>>(q-m))&bU
   else:c,h,k=(c<<(m-q))&bU,(h<<(m-q))&bU,(k<<(m-q))&bU
   if I<=7 and I+o>0:jE,jF,jG,jH,jI,jJ=eC[4:];jN=[(jE*r[4]+jF*r[5]+jG*r[6]+jH*r[7]+jI*r[8]+jJ*r[9])<<(2*m-q)for r in ky];j.extend((y+n)*e for y,n in zip(fK(b,c,h,k),jN))
   elif e==1:j.extend(fK(b,c,h,k))
   else:j.extend(y*2 for y in fK(b,c,h,k))
  else:b*=e;g=b<<G;l=g<<G;f=l<<G;t=f<<G;u=t<<G;i=u<<G;z=i<<G;C=g+z;F=l+i;a5=f+u;fi=g-z;fj=l-i;aC=f-u;j.extend((C+120*F+1191*a5+2416*t,7*fi+392*fj+1715*aC,21*C+504*F+315*a5-1680*t,35*fi+280*fj-665*aC,35*C-315*a5+560*t,21*fi-84*fj+105*aC,7*C-42*F+105*a5-140*t,b-7*g+21*l-35*f+35*t-21*u+7*i-z))
 return j
def k8(ba,I,o,av,dO):
 def ct(b,e=1):return jw(b,I,o,e)
 H,v,u,r,y=[list(zip(*i))for i in jM(ba)]
 if I+o<=0 and dO:
  if len(av)!=2:av[:]=[None]*2
  yield None;yield ct(c4(v,H,av),2);yield None;yield None;yield ct(c4(r,H,av),2);return
 if len(av)!=6:av[:]=[None]*6
 k=bM(u,v,-1);p=bM(H,u,-1);cS=c4(u,u,av);L=c4(k,k,av);yield ct(bM(cS,L,-1));yield ct(bM(cS,c4(v,p,av),2));yield ct(L);R=c4(bM(r,y),k,av);yield ct(bM(R,c4(y,bM(v,k,-1),av)),2);yield ct(bM(R,c4(r,bM(p,k,-1),av)),2)
eT=GRID*kx*(48*D)**2;aX=1<<40;kT=34
@lru_cache(128)
def iT(o):
 q=8*G;bW=kz(o);ae=bW<<(G-1);ap=ae-bW;c2=(ae<<q)+(1<<(q-1));fw=bW*((1<<G)-(1<<91));fm=(1<<(G*o))-1;g6=Struct('<'+'4xq'*o).unpack;fx=(1<<(q-1))+(bW<<(q+90));fz=bW*((1<<95)-(9<<90));return q,bW,ae,ap,c2,fw,fm,g6,fx,fz
def kB(m,I,o):
 if m is None:
  j=[(0,)*56]*o;return j,[(0,)*4]*o,None
 q,bW,ae,ap,c2,fw,fm,g6,fx,fz=iT(o)
 def jx(g):
  l=(g+fx)>>q
  if l&fw:raise ValueError('large raw')
  return g6((((9*l+fz)&fm)^ae).to_bytes(12*o,'little'))
 g3=list(zip(*map(jx,m)))
 def ed(b):
  z=0
  for g in b:l=(g+c2)>>q;i=((~l)&ae)>>(G-1);z+=((l&ap)^((i<<(G-1))-i))+i
  if not z:return[0]*o
  c=z.to_bytes(12*o,'little');bg=int.from_bytes;return[36*bg(c[a:a+12],'little')for a in range(0,12*o,12)]
 r,y,i,z=[m[d::8]for d in(4,5,6,7)];jp=ed(g-((g+5*l+15*u+35*j)<<G)for g,l,u,j in zip(r,y,i,z));jq=ed(l-((l+6*u+21*j)<<G)for l,u,j in zip(y,i,z));jr=ed(u-((u+7*j)<<G)for u,j in zip(i,z));js=ed(j-(j<<G)for j in z);cT=list(zip(jp,jq,jr,js))
 if 0<=-I<o:cu,cF=([((((g+(1<<((e-I+8)*G-1)))>>((e-I+8)*G))+ez//2)&(ez-1))-ez//2 for g in m]for e in(-1,0));cT[-I]=tuple(36*sum(abs(cF[i+d]-sum(cu[i+n]*comb(n,d)for n in range(d,8)))for i in range(0,56,8))for d in range(1,4))+cT[-I];f0=tuple(36*(cF[i+1]-sum(cu[i+n]*n for n in range(1,8)))for i in range(0,56,8))
 else:f0=None
 return g3,cT,f0
def jy(ba,a,kC,o,cache):
 I=gV(a,kC,1,0,0)//E-6;aa(I-8+2*cQ>0,'t mesh');av=cache.get(a-1,[None]*6)if a!=0 else[None]*6;cache.clear();cache[a]=av;return I,[kB(j,I,o+12)for j in k8(ba,I,o+12,av,a<0)]
def c3(g,l):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;C,F,a5,D,E,aV,M,ae,c1,L,bJ,ap,bt,cO,R,T=l;return b-C,c-F,h-a5,k-D,q-E,v-aV,p-M,n-ae,a-c1,d-L,e-bJ,w-ap,o-bt,J-cO,r-R,i+T
def hE(g,l):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;C,F,a5,D,E,aV,M,ae,c1,L,bJ,ap,bt,cO,R,T=l;return(10**9*b-999999999*C,10**9*c-999999999*F,10**9*h-999999999*a5,10**9*k-999999999*D,10**9*q-999999999*E,10**9*v-999999999*aV,10**9*p-999999999*M,10**9*n-999999999*ae,10**9*a-999999999*c1,10**9*d-999999999*L,10**9*e-999999999*bJ,10**9*w-999999999*ap,10**9*o-999999999*bt,10**9*J-999999999*cO,10**9*r-999999999*R,10**9*i+999999999*T)
def gK(g,l):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;C,F,a5,D,E,aV,M,ae,c1,L,bJ,ap,bt,cO,R,T=l;z=i+abs(e)+abs(w)+abs(o)+abs(J)+abs(r);hK=z+abs(p)+abs(n)+abs(a)+abs(d);j=hK+abs(k)+abs(q)+abs(v);f=j+abs(c)+abs(h);dd=(i*abs(C)+z*(abs(F)+abs(a5))+hK*(abs(D)+abs(E)+abs(aV))+j*(abs(M)+abs(ae)+abs(c1)+abs(L))+f*(abs(bJ)+abs(ap)+abs(bt)+abs(cO)+abs(R))+(f+abs(b))*T);return(b*C,b*F+c*C,b*a5+h*C,b*D+c*F+k*C,b*E+c*a5+h*F+q*C,b*aV+h*a5+v*C,b*M+c*D+k*F+p*C,b*ae+c*E+h*D+k*a5+q*F+n*C,b*c1+c*aV+h*E+q*a5+v*F+a*C,b*L+h*aV+v*a5+d*C,b*bJ+c*M+k*D+p*F+e*C,b*ap+c*ae+h*M+k*E+q*D+p*a5+n*F+w*C,b*bt+c*c1+h*ae+k*aV+q*E+v*D+n*a5+a*F+o*C,b*cO+c*L+h*c1+q*aV+v*E+a*a5+d*F+J*C,b*R+h*L+v*aV+d*a5+r*C,dd)
def cY(g,l):return-(-g//l)
def bL(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;t=i+abs(c)+abs(h)+abs(q)+abs(p)+abs(n)+abs(a)+abs(d)+abs(w)+abs(J);I=b-t;Q=b+t
 if k>0:Q+=k
 else:I+=k
 if v>0:Q+=v
 else:I+=v
 if e>0:Q+=e
 else:I+=e
 if o>0:Q+=o
 else:I+=o
 if r>0:Q+=r
 else:I+=r
 return I,Q
def cU(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;return(b+i+abs(c)+abs(h)+abs(q)+abs(p)+abs(n)+abs(a)+abs(d)+abs(w)+abs(J)+(k if k>0 else 0)+(v if v>0 else 0)+(e if e>0 else 0)+(o if o>0 else 0)+(r if r>0 else 0))
def hi(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;return(b-i-abs(c)-abs(h)-abs(q)-abs(p)-abs(n)-abs(a)-abs(d)-abs(w)-abs(J)+(k if k<0 else 0)+(v if v<0 else 0)+(e if e<0 else 0)+(o if o<0 else 0)+(r if r<0 else 0))
def gz(t,r,ae,fy,q,h,m,H=None):
 n=cU(ae);E=n+(0 if q<0 or not h else h if q>=m else-(-h*q//m))
 if E<=0:return 0,0
 if H is not None:t=c3(H,t);fy=dO(fy)
 b,c=bL(t)
 if c<=0:return 0,0
 a2=gK(ae,t);a3=gK(r,fy);bt=max(0,a2[0]+999999999*a3[0]+a2[15]+999999999*a3[15]+abs(a2[1]+999999999*a3[1])+abs(a2[2]+999999999*a3[2])+abs(a2[4]+999999999*a3[4])+abs(a2[6]+999999999*a3[6])+abs(a2[7]+999999999*a3[7])+abs(a2[8]+999999999*a3[8])+abs(a2[9]+999999999*a3[9])+abs(a2[11]+999999999*a3[11])+abs(a2[13]+999999999*a3[13])+((a2[3]+999999999*a3[3])if a2[3]+999999999*a3[3]>0 else 0)+((a2[5]+999999999*a3[5])if a2[5]+999999999*a3[5]>0 else 0)+((a2[10]+999999999*a3[10])if a2[10]+999999999*a3[10]>0 else 0)+((a2[12]+999999999*a3[12])if a2[12]+999999999*a3[12]>0 else 0)+((a2[14]+999999999*a3[14])if a2[14]+999999999*a3[14]>0 else 0))
 if q>=0 and h:bt+=h*c if m<=0 else-(-max(0,h*c-999999999*hi(r)*m)*q//m)
 au=b-min(0,q)
 if au>0:E=min(E,-(-bt//au))
 return E,min(bt,E*c)
def h8(b,f,z,t,g,l,E,K):
 kD=-(-g*E//(b+E))if E and b>0 else g if E else 0;k=b*t-f*z;kE=min(l,-(-K*t//k))if k>0 and t>0 else g;return kD,kE
def jz(H,v,u,r,y,cP,cR,q,p,kR,Q,b,b9):
 if Q<0 and b>0:h=k=m=0
 else:w,n=bL(c3(cR,cP));h=n*10**9 if n>0 and Q>=0 else 0;k=-w*10**9 if w<0 and b<=0 else 0;m=hi(kR)if h or k else 0
 h2,ki=gz(v,r,hE(cP,r),q,Q,h,m);h4,kj=gz(u,y,hE(cR,y),p,-b,k,m,H)
 if not(h2 or h4):return 0
 b,c=bL(r);b*=999999999;c*=999999999;j,f=bL(y);j*=999999999;f*=999999999;aV=cU(v);p=cU(c3(H,u));ap,cS=bL(u);D,T=bL(c3(H,v))
 def hQ(t):return(b9+3)//4 if 2*t>=b9 else cY(t*(b9-t),b9)
 g,l=hQ(min(aV,T)),hQ(min(cS,p));e,d=h8(b,f,aV,ap,max(g,l),g,h2,ki);a,J=h8(j,c,p,D,max(g,l),l,h4,kj);return min(max(e,a),e+J,a+d)
f6=cY(ht*aX,10**12)+100;ik=cY(hu*aX,10**12)+512;im=cY(2*hu*aX,10**12)+512;fL=144;kF=128;k9=Struct('<'+'5xq'*16).unpack
@lru_cache(4096)
def jk(n,aw,aN):
 k=2*n
 def dF(g):
  j=k-g;return((j**3,-3*j*j,3*j,-1),(4*k**3-6*k*g*g+3*g**3,9*g*g-12*k*g,9*g-6*k,3),(4*k**3-6*k*j*j+3*j**3,12*k*j-9*j*j,9*j-6*k,-3),(g**3,3*g*g,3*g,1))
 au=36*k**6*D;ka=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3),(3,1),(2,2),(1,3),(3,2),(2,3),(3,3));eJ=[[sum(((r[a]*y[d]*aX<<40)//au)<<(104*e)for e,(a,d)in enumerate(ka))for y in dF(aN+n)]for r in dF(aw+n)];return tuple(t for b in zip(*eJ)for t in b),tuple(t for b in eJ for t in b)
def h9(Y,g,l,eJ,o):
 row=Y.fine[o]
 if row is None or row[:2]!=(g,l):
  ar=l>=0
  if ar:dU=slice(l,l+4)
  else:dU=slice(2-l,-2-l if l<-1 else None,-1)
  cX=[tuple(b[dU]+c[dU]+h[dU]+k[dU])for b,c,h,k in zip(*(Y[a,ar][:o]for a in range(g-1,g+3)))];Y.fine[o]=g,l,cX
 else:cX=row[2]
 bf=[]
 for j in cX:r,y,p,n,a,d,e,w,H,u,t,f,m,C,F,a5=k9(sumprod(eJ,j).to_bytes(208,'little',signed=True));bf.append((r,y,p,n,a,d,e,w,H,u,0,t,f,m,0,f6+abs(C)+abs(F)+abs(a5)))
 return bf
from operator import itemgetter;hj=itemgetter(*(a for a in range(56)if a//8+a%8>5));gj=[tuple(kF*((5-o+c)*(6-o+c)//2+c)for c in range(o+1))for o in range(6)]
@lru_cache(256)
def kb(n,aw):
 b=[];c=[]
 for a in range(7):
  for e in range(8):
   k=E*eT*n**a*(2*n*E)**e;t=i=0
   for d in range(e+1):
    m=(GAM*aX<<107)*comb(e,d)*(2*ROOT)**(e-d)*(-E)**d
    for w in range(a+1):
     f=m*comb(a,w)*aw**(a-w)//k
     if w+e<=5:t+=f<<gj[w+e][d]
     else:i+=abs(f)+1
   b.append(t);c.append(i)
 return b,c
ep=sum(1<<(e*128+58)for e in range(21));jl=ep*2-(ep>>58)
@lru_cache(256)
def kc(t,n,aw,aN):
 if n==1:
  b=[];c=[];y=GAM*aX<<98;dF=[]
  for e in range(8):
   k=E*eT*(2*E)**e;j=[]
   for o in range(e+1):g=comb(e,o)*(2*t)**(e-o);j.append([y*g*comb(o,d)*(2*ROOT)**(o-d)*(-E)**d//k for d in range(o+1)])
   dF.append(j)
  for a in range(7):
   for j in dF:b.append(sum(g<<gj[a+o][d]for o,i in enumerate(j[:max(0,6-a)])for d,g in enumerate(i)));c.append(sum(sum(map(abs,i))+len(i)for i in j[max(0,6-a):]))
  return b[47::-1],hj(c)
 b,c=kb(n,aw);f=[[(comb(e,d)*t**(e-d)<<60)>>(80*(e-d))for d in range(e+1)]+[0]*(7-e)for e in range(8)];C=[];F=[]
 for a in range(0,56,8):
  r=b[a:a+8];y=c[a:a+8]
  for i in f:g=(sumprod(r,i)+(ep<<69))>>69;C.append((g&jl)-ep);F.append((sumprod(y,i)>>69)+2)
 return C,F
def gV(a,d,n,aw,aN):
 b=2*ROOT;return b*a-d*E+(b*(n+aw)-E*(n+aN))//(2*n)-(2*E-ROOT)*GRID*T.numerator//T.denominator
@lru_cache(1024)
def iF(ao,n):
 jQ=(E+2*ROOT+2)//(2*n)+2;m=[]
 for a in range(-3,5):
  g=jQ-abs(ao-a*E)
  if g>0:m.append((a,[1+(g**e*GAM*aX<<fL)//(E**(e+1)*eT)for e in range(1,8)]))
 return m
kd=Struct('<'+'8xq'*21).unpack
class i9(dict):row=None
def gL(b,c,h,k):return b+23*(c+h)+k,3*(5*(h-c)+k-b),3*(b-c-h+k),k-b+3*(c-h)
@lru_cache(128)
def iN(o):return Struct('<'+'6xq'*o).unpack,(1<<(112*o))-1
def eg(Y,a,w,i,eV):
 if eV and w<0<i:return eg(Y,a,w,0,eV)+eg(Y,a,0,i,eV)
 o=i-w
 if o<=0:return[]
 def dp(j):
  c=bytearray(14*(o+3));m=pack('<%dI'%(o+3),*j)
  for e in range(4):c[e::14]=m[e::4]
  return int.from_bytes(c,'little')
 if eV:
  cX=zip(*(Y[e,w>=0][:3]for e in range(a-1,a+3)))
  def gX(bv):
   if w>=0:return[dp(g[w:i+3])for g in bv]
   return[dp(g[-i:3-w][::-1])for g in bv]
 else:
  cX=zip(*(Y[e,a>=0]for e in range(w-1,i+2)))
  def gX(bv):
   z=range(a,a+4)if a>=0 else range(2-a,-2-a,-1);return[dp([g[e]for g in bv])for e in z]
 get,bW=iN(o)
 def jA(bv):
  m=[]
  for b in gL(*gX(bv)):
   for g in gL(b,(b+(1<<111))>>112,(b+(1<<223))>>224,(b+(1<<335))>>336):m.append(get(((g*((4<<48)//9))&bW).to_bytes(14*o,'little')))
  return[(b,c,q,h,v,a,k,p,d,H,0,n,e,u,0,f6+abs(j)+abs(f)+abs(t))for b,q,a,H,c,v,d,u,h,p,e,f,k,n,j,t in zip(*m)]
 return list(zip(*(jA(bv)for bv in cX)))
def iG(Y,a,d):
 row=Y.row
 if row is None or row[0]!=a or not row[1]<=d<row[2]:
  w,i=fA(a)
  if not w<=d<i:w,i=ha(a)
  row=Y.row=(a,w,i,eg(Y,a,w,i,False),eg(Y,a,w,i,True))
 e=d-row[1];return row[3][e],row[4][e]
kG=9<<58
@lru_cache(4096)
def kH(ao,n,m):
 hF=R((E+2*ROOT+2)//(2*n)+2,E);hL=R(ao,E);cG=1 if m>=1 else-1;ho,hc=sorted((cG*(hL-hF-m),cG*(hL+hF-m)))
 if hc<=0 or ho>=0:return 0,(0,0,0)
 ek,d0=-ho,hc;b9=max(ek,d0);D=d0*ek/(d0+ek);ke=[(d0,R(0),R(0),R(0)),(D/2,R(0),d0/(d0+ek),D/2),(b9/16,1/(2*b9),R(1,2),b9/16)];jf,C,F,a5=min(ke,key=lambda h:h[0]);bQ=C;ak=-2*C*m+F*cG;ab=C*m*m-F*cG*m+a5;dh=1+(jf*GAM*aX*(1<<fL)/(E*eT)).__floor__();return dh,(ab,ak,bQ)
g8={4:R(5,3072),5:R(13,12000),6:R(313,92160),7:R(11,10000)};gq={6:(R(-15,8),0,R(45,16),0,R(-15,32),0,R(1,64)),7:(0,R(105,16),0,R(-105,32),0,R(21,64),0,R(-1,128))};ij={4:(R(105,256),0,R(15,64),0,R(9,128),0,R(1,64),0,R(1,256)),5:(R(945,1024),0,R(525,1024),0,R(75,512),0,R(15,512),0,R(5,1024),0,R(1,1024)),6:(R(10395,4096),0,R(2835,2048),0,R(1575,4096),0,R(75,1024),0,R(45,4096),0,R(3,2048),0,R(1,4096)),7:(R(135135,16384),0,R(72765,16384),0,R(19845,16384),0,R(3675,16384),0,R(525,16384),0,R(63,16384),0,R(7,16384),0,R(1,16384))};fM=R(500,10**12)+R(24*105,10000*16*GRID**8);ia=-(-fM*aX//1)+100;il=-(-(R(2829,1000)*fM+R(1,10**12))*aX//1)+512;io=-(-2*(R(2829,1000)*fM+R(1,10**12))*aX//1)+512;from math import lcm
def fp(dq):
 au=lcm(*(j.denominator for j in dq));return au,tuple(int(j*au)for j in dq)
def hA(e):return e if e>=0 else-1-e
iO={e:[(a,int(h*(1<<(e+5*(e-a)))))for a,h in enumerate(gq[e])if h]for e in gq}
def gA(e,y,m):
 u=j=0
 for a,f in iO[e]:u+=f*(y if f>0 else m)**a;j+=f*(m if f>0 else y)**a
 return max(abs(u),abs(j))
kI,(iH,iI,iJ,iK)=fp([g8[d]/(GRID**d<<z)for d,z in zip((4,5,6,7),(24,30,36,42))])
@lru_cache(None)
def iU(y):
 m=y+1;b,c=y*y,m*m;dM=max(abs(b*b-12288*b+(3<<22)),abs(c*c-12288*c+(3<<22)))
 if b<=6144<=c:dM=max(dM,3<<23)
 fJ=max(abs(-b*b+20480*b-(15<<22)),abs(-c*c+20480*c-(15<<22)))
 if b<=10240<=c:fJ=max(fJ,5<<23)
 j=iH*dM+iI*m*fJ+iJ*gA(6,y,m)+iK*gA(7,y,m);return-(-(expneg(min(b<<68,32*E))+2)*j*aX//(E*kI))
def bV(e):return iU(hA(e))
gY=[]
for d in(4,5,6,7):k,f=fp(ij[d]);aa(k==(1<<(k.bit_length()-1)),"dyadic moment");gY.append(([(j<<(172*(d-a)))for a,j in enumerate(f[::2])],172*d+k.bit_length()-1-80))
kJ,(iP,iQ,iR,iS,kK)=fp([R(1013,2000000)/(GRID**4<<40),R(3,5000)/(GRID**5<<40),R(13,4000)/(GRID**6<<40),g8[7]/(GRID**7<<40),R(19,1474560)/(GRID**4<<344)])
@lru_cache(None)
def iD(y):
 b=(ROOT*y)**2;c=((ROOT+1)*(y+1))**2;f=[]
 for r,z in gY:
  j=r[-1]
  for g in r[-2::-1]:j=j*c+g
  f.append(isqrt(j>>z)+1)
 H=max(abs(b*b-(6*b<<172)+(3<<344)),abs(c*c-(6*c<<172)+(3<<344)))
 if b<=3<<172<=c:H=max(H,6<<344)
 j=iP*f[0]+iQ*f[1]+iR*f[2]+iS*f[3]+kK*H;return-(-2*(expneg(min(b>>93,32*E))+2)*j*aX//(E*kJ))
def jB(e):return iD(hA(e))
@lru_cache(None)
def gC(I,Q):
 hB=range(I,Q+1);bn=f6-ia-max(map(bV,hB));aa(bn>=0,'local eta');h3=max(map(jB,hB));return bn,min(ik,h3+il),min(im,2*h3+io)
eb=2*E*GRID*T.denominator
@lru_cache(None)
def gF(a):
 au=32*T.denominator;o=2*au*E*a+64*E*GRID*T.numerator;return o,o+2*au*E,au*(ROOT+(a+1>=0))*(a+1),au*(ROOT+(a<0))*a
@lru_cache(1)
def kf(a,d):
 b,c,h,k=gF(a);g,l,m,f=gF(d);bn,dS,bD=gC((b-m)//eb,(c-f)//eb);d5=gC((g-h)//eb,(l-k)//eb)[0];return bn,d5,dS,bD
def jR(Y,a,d,row,n,aw,aN):
 I,j7=row;e,ao=divmod(gV(a,d,n,aw,aN),E);e-=I;b,c=kc(ao,n,aw,aN);jC=iF(ao,n)
 if n==1:(H,v,u,r,y),(b1,aZ,cf)=iG(Y,a,d)
 else:b4,j9=jk(n,aw,aN);H,v,u,r,y=h9(Y,d,a,b4,5);b1,aZ,cf=h9(Y,a,d,j9,3)
 bn,d5,dS,bD=kf(a,d)
 if bn:H=H[:-1]+(H[15]-bn,);v=v[:-1]+(v[15]-bn,);u=u[:-1]+(u[15]-bn,);r=r[:-1]+(r[15]-bn,);y=y[:-1]+(y[15]-bn,)
 if d5:b1=b1[:-1]+(b1[15]-d5,);aZ=aZ[:-1]+(aZ[15]-d5,);cf=cf[:-1]+(cf[15]-d5,)
 dc=[];fG=None;hg=[]
 for m,f in jC:
  if e+m==-I:dh,bx=kH(ao,n,m);fG=(e+m,f,dh,[(a,h.numerator,h.denominator<<34)for a,h in enumerate(bx)if h])
  else:hg.append((e+m,*f[3:]))
 for(g3,cT,f0),q in zip(j7,(dS,dS,dS,bD,bD)):
  dd=0;j=g3[e]
  for fH,g,l,ko,f in hg:p=cT[fH];dd+=p[0]*g+p[1]*l+p[2]*ko+p[3]*f
  if fG is not None:
   fH,f,dh,bx=fG;p=cT[fH]
   if dh:
    j=list(j)
    for i,hT in enumerate(f0):
     if hT:
      for h,jW,au in bx:
       fN,eM=divmod(hT*jW,au)
       if 2*eM>au or(2*eM==au and fN&1):fN+=1
       j[8*i+h]+=fN
    aa(max(map(abs,j))<=kG,'kink digit');dd+=p[0]*dh+sumprod(p[1:],f[1:]);q+=1
   else:dd+=sumprod(p,f)
  q+=dd>>fL
  if not any(j):
   dc.append((0,)*15+(q,));continue
  if n==1:t=sumprod(b,j[47::-1]);gP=map(abs,hj(j))
  else:t=sumprod(b,j);gP=map(abs,j)
  z=kd(t.to_bytes(336,'little',signed=True));bb=abs(z[0])+abs(z[2])+abs(z[5])+abs(z[9])+abs(z[14])+abs(z[20]);eM=q-(-sumprod(c,gP)>>64)+bb;dc.append((z[15],z[10],z[16],z[6],z[11],z[17],z[3],z[7],z[12],z[18],z[1],z[4],z[8],z[13],z[19],eM))
 C,F,L,cP,cR=dc;return H,v,u,r,y,C,F,cP,cR,b1,aZ,cf,L
def eD(j):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,t=j;b,c,h=abs(b),abs(c),abs(h)
 if h>c:c,h=h,c
 if b>=c+h:z=180*b
 elif h:z=180*b+cY(15*((c+h-b)**3-max(0,c-h-b)**3),c*h)
 else:z=90*c+cY(90*b*b,c)
 return(z+180*t+60*(abs(k)+abs(v))+45*(abs(q)+abs(p)+abs(d))+30*(abs(n)+abs(a))+36*(abs(e)+abs(r))+23*(abs(w)+abs(J))+20*abs(o))
def dO(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;return-b,-c,-h,-k,-q,-v,-p,-n,-a,-d,-e,-w,-o,-J,-r,i
def ec(g):return sumprod((360,180,180,120,90,120,90,60,60,90,72,45,40,45,72,0),map(abs,g))
def gZ(g,l):return fB(h0(g),g[15],ec(g),l)
def h0(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;t=k+v;z=e+r;D=525*b+175*t+105*(o+z);bJ=315*b+105*t+63*z+75*o;ap=105*q+63*(w+J);return(1575*b+525*t+315*z+175*o,525*c+315*p+175*a,525*h+315*d+175*n,D+140*k+120*e,175*q+105*(w+J),D+140*v+120*r,315*c+225*p+105*a,175*h+105*(d+n),175*c+105*(p+a),315*h+225*d+105*n,bJ+120*k+112*e,ap+12*w,175*b+105*t+75*z+63*o,ap+12*J,bJ+120*v+112*r,0)
def fB(f,i,jg,l):
 T=l[15];return sumprod(f,l),1575*i*T-(-35*(T*jg+i*ec(l))//8)
def db(h):
 H,v,u,r,y,C,F,cP,cR,b1,aZ,cf,L=h;q,p=c3(v,C),c3(u,F);m=c3(F,C);I,Q=bL(q);b,c=bL(p);dN,b9=bL(H);R=jz(H,v,u,r,y,cP,cR,q,p,m,Q,b,b9);eW=ec(aZ);fl=h0(aZ)if eW else(0,)*16;j,t=fB(fl,aZ[15],eW,(u[0]-C[0]-L[0]+p[0],u[1]-C[1]-L[1]+p[1],u[2]-C[2]-L[2]+p[2],u[3]-C[3]-L[3]+p[3],u[4]-C[4]-L[4]+p[4],u[5]-C[5]-L[5]+p[5],u[6]-C[6]-L[6]+p[6],u[7]-C[7]-L[7]+p[7],u[8]-C[8]-L[8]+p[8],u[9]-C[9]-L[9]+p[9],u[10]-C[10]-L[10]+p[10],u[11]-C[11]-L[11]+p[11],u[12]-C[12]-L[12]+p[12],u[13]-C[13]-L[13]+p[13],u[14]-C[14]-L[14]+p[14],u[15]+C[15]+L[15]+p[15]));g,l=fB(fl,aZ[15],eW,(3*m[0]-L[0],3*m[1]-L[1],3*m[2]-L[2],3*m[3]-L[3],3*m[4]-L[4],3*m[5]-L[5],3*m[6]-L[6],3*m[7]-L[7],3*m[8]-L[8],3*m[9]-L[9],3*m[10]-L[10],3*m[11]-L[11],3*m[12]-L[12],3*m[13]-L[13],3*m[14]-L[14],3*m[15]+L[15]));f,i=gZ(C,cf);do=-(-12*(j+t)//35);eG=(4*(g+2*f))//35;eF=-(-4*(l+2*i)//35)+1;eZ=cU(b1)
 if I>=0 or Q<=0:iX=45*q[0]+15*(q[3]+q[5])+9*(q[10]+q[14])+5*q[12];eq=8*abs(iX)+360*q[15]
 else:eq=2*eD(q)
 if b>=0:d9=0
 else:gI=45*p[0]+15*(p[3]+p[5])+9*(p[10]+p[14])+5*p[12];d9=360*p[15]-8*gI if c<=0 else eD(p)-4*gI+180*p[15]
 gH=c3(cf,aZ);ak=eq*cU(gH)
 if I>=0 or Q<=0:ej,ei=gZ(gH,q);ak=min(ak,-(-8*(ej+ei if I>=0 else ei-ej)//35))
 bQ=2*d9*cU(aZ)if d9 else 0
 if c<=0 and d9:ej=sumprod(fl,p);ei=3150*aZ[15]*p[15]-(-35*(p[15]*eW+aZ[15]*ec(p))//4);bQ=min(bQ,-(-8*(ei-2*ej)//35))
 dN=max(1,dN);c7=-(-(eq*min(dN,max(Q,-I))+d9*min(dN,max(0,-b)))*eZ//dN)
 if R:aI=-(-(45*b1[0]+15*(b1[3]+b1[5])+9*(b1[10]+b1[14])+5*b1[12])//45)+b1[15];R*=min(eZ,aI)*360
 return do,eG,eF,eq*eZ,d9*eZ,R,ak,bQ,c7
kg=360*aX**2
def ha(a):return max(a-7*GRID,-7*GRID if a>=0 else 0),min(22*GRID,a+7*GRID+1)
def iV(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;V=4*k+e;X=8*c+2*p;O=8*c+6*p;aG=8*k+4*e;ac=4*k+6*e;b4=6*p;bp=2*e;af=e>>4;ab=2*n;ak=4*q+w;aO=4*q+3*w;bo=4*n;b5=3*w;c8=w>>3;ca=o>>2;cb=J>>1;i+=15;return((b+((V+X)>>4),(O+aG)>>4,h+((ab+ak)>>3),(ac+b4)>>4,(aO+bo)>>3,v+((o+2*a)>>2),(p+bp)>>3,(ab+b5)>>3,(a+o)>>1,d+(J>>1),af,c8,ca,cb,r,i),(b+((V-X)>>4),(O-aG)>>4,h+((ab-ak)>>3),(ac-b4)>>4,(aO-bo)>>3,v+((o-2*a)>>2),(p-bp)>>3,(ab-b5)>>3,(a-o)>>1,d+(-J>>1),af,c8,ca,cb,r,i))
def iW(g):
 b,h,c,v,q,k,d,a,n,p,r,J,o,w,e,i=g;V=4*k+e;X=8*c+2*p;O=8*c+6*p;aG=8*k+4*e;ac=4*k+6*e;b4=6*p;bp=2*e;af=e>>4;ab=2*n;ak=4*q+w;aO=4*q+3*w;bo=4*n;b5=3*w;c8=w>>3;ca=o>>2;cb=J>>1;i+=15;return((b+((V+X)>>4),h+((ab+ak)>>3),(O+aG)>>4,v+((o+2*a)>>2),(aO+bo)>>3,(ac+b4)>>4,d+(J>>1),(a+o)>>1,(ab+b5)>>3,(p+bp)>>3,r,cb,ca,c8,af,i),(b+((V-X)>>4),h+((ab-ak)>>3),(O-aG)>>4,v+((o-2*a)>>2),(aO-bo)>>3,(ac-b4)>>4,d+(-J>>1),(a-o)>>1,(ab-b5)>>3,(p-bp)>>3,r,cb,ca,c8,af,i))
def jS(h,kL):return list(zip(*map(iW if kL else iV,h)))
def iY(g):
 b,c,h,k,q,v,p,n,a,d,e,w,o,J,r,i=g;V=16*b+4*k+e;X=8*c+2*p;O=8*c+6*p;aG=8*k+4*e;ac=4*k+6*e;b4=6*p;h7=2*p;bp=4*e;ab=8*h+2*n;ak=4*q+w;aO=4*q+3*w;bo=4*n;hb=2*n;b5=3*w;dB=4*v+o;ex=2*a;dI=2*o;eB=2*d;i+=15;return((V+X,O+aG,ab+ak,ac+b4,aO+bo,dB+ex,h7+bp,hb+b5,ex+dI,eB+J,e,w,o,J,r,i),(V-X,O-aG,ab-ak,ac-b4,aO-bo,dB-ex,h7-bp,hb-b5,ex-dI,eB-J,e,w,o,J,r,i))
def gJ(g):
 b,h,c,v,q,k,d,a,n,p,r,J,o,w,e,i=g;V=b+k+e;X=c+p;O=c+3*p;aG=2*k+4*e;ac=k+6*e;b4=3*p;bp=4*e;af=e>>4;ab=h+n;ak=q+w;aO=q+3*w;bo=2*n;b5=3*w;c8=w>>4;dB=v+o;dI=2*o;ca=o>>4;cb=J>>4;hv=r>>4;return(((V+X)>>4,(ab+ak)>>4,(O+aG)>>4,(dB+a)>>4,(aO+bo)>>4,(ac+b4)>>4,(d+J)>>4,(a+dI)>>4,(n+b5)>>4,(p+bp)>>4,hv,cb,ca,c8,af,i),((V-X)>>4,(ab-ak)>>4,(O-aG)>>4,(dB-a)>>4,(aO-bo)>>4,(ac-b4)>>4,(d-J)>>4,(a-dI)>>4,(n-b5)>>4,(p-bp)>>4,hv,cb,ca,c8,af,i))
def jb(h):
 b,c=zip(*map(iY,h));return list(zip(*map(gJ,b)))+list(zip(*map(gJ,c)))
hC=4096;jc=';9DXVqFn$0Z~gt^Av1%rq>Z!1+9k>6cFHj-&yJaF8SLGu40Q%brrdWGNqDLD-Gih}6&ZQYUXzN8Ngd1a<-a_Gk->fN%@=^yijB}<sIFh@n6dIPpPSoR;@f&%iscOLdeelPbAn;XA(=?mxLSXh4;H`k!JO?=AhW0y@%+b&HiCDEt8DMuwMJ6P9Yhx#Kr2moiq=EByOml=5)4n#k%OFl84UmX+)*d8ark<xtN&BegZ(Q@nj%Eb$y}QBXGz(<f+-KObgbnB&E3$%#WB_s;qbYZ?Ic#`<Q(Tg#W9AHANap#-??-prpRJ6g=GhSna5cf@3j8$aE-Yi75tg33OOD|h%@oESUAzS;@TiIWL;`Z{?g=&TXS8fl@!J#yU@HuGoCR~3E;T?u-PE9eBo2-+#FF(ytTXXK;@*cK<~?)QcjH=7e&mOLt%ziHCeI@wRAaF0@(5FcvH`<<uX5G(!=voym&L$y{<Z-)$Q&bq8DgQrvl97Q&R))0xNm!oX;;xmhY)L8U?SmB$D)OY!r@N9)g2>)TP5-Sy5yO0vTp-q&hh>g%9lSN{W=<CE$2yBZ^ZA4lsAbP`{OO$G`{V=Bl63up!TXob~rBJ%Tt>`xJG--4g)L%^tuu<>gk#<)YEe&`5QG1>F|iXM`IhmEO4MBuV<h-eZ4mgI%|uYO!vAD6f^Z7kb^+#=y8&3yJ?(M~<a{umVyVj@QqNuUInAmv*jFVXm`Eq4o{su8}9s(b7ez*la3$B?iJDZlDJ()NM3r@%b>7PMimg73i-lPn&9MhvPwq+ad;rHMg-Uu!g3P{1WcnpNzlxQI_aUbzH{1FqC9GnSnpyj<9;t-7)j^su%D;j_X;@ChZ$n%8hlV|NOV^FW4asxr?5eT!1PN&l)z*;<LaKN;^ThS$xWEYoZtU6Drr<hskFEboD!L9{^A|<tD%$k&;dFh*m>j!Yns1F!dtJ^9ck62<W5L>PrFL<MM_|NtuS{DMdHUZBJA7-7bnsFXwz@30FRsa=~lEy}opoEmZ_G@P>7u{nQ&P2<u-I_1K{P;k=Z2uON4Pl9`GA3*w$r9;tLrg&&#J#U%y6@OBgTkSUom(e}|CDJyP*^I6mzHzeN&l7YxNkimt-!m5gFo8M7sA2+E8Td(lxjF2y_FCXpP9*OC2g)I3C<x4dKW7OTZs>he5NyL{;<}D?FnlL-tgK$oBzL07fghH$c%N0c=dmZ)!JF;TkU3?ZOdj)$0Fr%vMl;%C2YsdwZ|AB63krS+z=KdTLKQj2!kpAerRr*{d%jP;!Wl>^(kqSKrYWJ3#zVVgf+F0v`HQ&8Er4SBrL$!g}$Vie0$K)JrNVuoKMq%p)vl5Y_1@1m`JHA{Qej$G-LE@fKjB?FIN2l9)zEQ`N#`rV(6ulZUerEoXS55l+?~a+n@VD<4#1a|SOW`uYGdm(mHkt$wuVt^zFD9pR>ziZ;DU%|~D*yLX24)D`!6aEO0iaoO;Dq)9q$yGjhQp2Sx+l6u0K$x~!k!P%*N!1$Qg5ao4l3pe@8tn{=RGg~mk$vF_TTCgtc`<DT#fB*m2gWA%W{qJNOv!kn?}CnV@o-#)2>icO&{Dd<iDyD<Mu{G6d{~HW%I`f8PvDre;9ywL;ZFA?2+oiCf7MLpLo5nAUt+S8xcH=@gMzflKp~I^OAxgpN<1Q1lww%D_<RmsEHwi+y0oKK&aHrRwOw{N=&(OZwJduia6nq{&0%-Ow9to$vsP!tiJi<y?umr;j)RVI;*QwX>P^k;q;KqHqTR1!;mQ!ZH@NX7tGnUpj<pgw|!=z-Ry+vc3rP2a~+(xz8}8vBkCqe-qwN~>aj6OZa{p9#=o%Q9Tk~9l0C@qlG!K(SlKXcv8UX474rryA!(@kpTua|;-|4c>fgw%QpVA}ee=|eDd07$57z`IYRh#X-_d!xsz!kl;tC%-eA?$(M!)UK5LJy}Ujxy)XXn1>l+m@LoqYMGrJ9AG9hFNBW2pb(Ty99KJd3K+xQH3@9G9vU{BJ3kIK;*;y^DwGMZ>Q25Rp;wK{Q$uVSip1f+#sYLL(d{Ta7i&<GXnhjXeQ@8{JY=WJ#U;>vo@X69Uz{?th{wcTxvmJ-+sem3in|m9gqQN4MAN1u6f4v@7esZcPb-FM`kTBt!og|DPJ;n*&*s3{N!FY_t*ZMFxQt=X@|Q+)!g#1Jp)eqsFx<7qKHR5DNa>nN??Rd%5J4z)4k5{1kH|=y9|pBEe10)Jp_L<HK`!7F!MwM?{SO8mZDxCz4XfI;&-fzmeFG=UaI@*0#FttVA4%E{~H-&csD?N&XKN`IX#%Kn9u9iOT~O?dZ*604*@Fh{KNFjDx+L$s{m`B9)Si_DaED00<RJ%1F#1bX1Noj>X@^NS8HWNSn5A6xR(^-(fg9aUh&vIfw630SEw*n6B_{T&%FH=vX!lTuCm88f;}Y+5}Q1(Pm9l=}E}mFZ(+6Pd+z@nKAFdu&@D4$dOUk0or;1_|wdE{K(sBGhIkF;0(6NaI)vG`Y#K8l)s<?g};1yVp~k|mF3RDxR1Ek@5Jf$29`zg)<>kFj+@5gfv$e43@J3l(En$qy19PvykGm9yF-{s-WHV$4aGR64x&iP|GMcyFkC<tn1^V(%8VLU@x11@`66V93=r!rgU{ouu7J%h-U@io%q8wu^X`<hg$|I^!rU6SD2>@CSal`{t)(nsn}-fje7>RO<K%lZ;6KlwA|Tzj$&Z;!oDg@U4MaI*@xKrc+Z~)Po4v9u+zkHvwB8&NaEi^7kltl~a@mxuuUsWPS%|Gd)~%Ta+b<~<?63Dx9c|+zw+<}+>{oX%V0z^}Pt){=h|YX|93j<HSm{)vMB5{V%+!fM7}YRGv9bI{TgR=_qBlq)Ie2s6+@B_uvTc#LiKkB}?BZGCQJ_&+;pEU#wnLn>jDZ<z+%5N_-oJy(tcWD^(`9XkluU>Do+_Io(6eaYlEDQ!7?dzPu}uCB5^NE4Pgc+1$aJgG4t*9m*;b=mg+(AoNq!(b`&lF6uEc^PmWrcVonTpqI8_;*!aiSA)XFU<|AJZ2^?}*6|0wPr4+Gmrk{Q`%y&De$F&@`lA^zrtEVY=E@1yT;Fya$;eZAI$zG5fs<6Z{ZG&+VuGUez|Dj(JY_F9nGi;Y|D5?5YguE66g8)y^xDY_RJwrJ~05$k0`A*kEfkkJyo7Rp9Sk^hVVe?hGH$FhW7OMX%%UvH}%#AvqIT>Ihiw+aaXa^4UkXyjH@@?if%EEc;F4;4oO(*tq^>f@|d&4X6|E0igoCSK`AaEp0!=ka%iw0_9k+Ak+Kb{+#mI`QXqx2Utd=n2yTSqN&(-)kHLaAB;ScM^uGJ`->op1)x5@rMcMU`Zz|GY8@VPz{Lp`DYD6nGs>)mE}Ep7m#_9*IsTxTdcyqZ#7$150F!YfwnzfFb~t#&W;xHS#}rAPif)L-G!)rfDOEV4q_fFR*zthd<Gy{=FlRH-7yoocT-XI7ti)WM^?Fc0nNy&uT{6#NK>0hAz<K<qj_i1J=PaGQEkj<e>MC|oV}CRjNE#52}Bpdoh-)Oo=921%wyvuFDKFlzk!8+NpqeVL&Qu9f>;`bS4x*Nq*-P3P73B59E$M#Fi8A2I;TmT$w+a~fl27Nu*B)jqDdioY{9`tUmEfr_L+QAQ%t4{SQ*zR>)mk<e#>eNW8GFHB1Ba(mKZmy3o{7bOK()J3sP`)7jL9Xe2CAsf`W<D-_4!OD1S^=y%6cE2+xuvr))foT0Y5=cK7bKecm(u6cZv&%gsr-$#vixC0!@sokr>+MjMXJ=rK!wh5xSxgl%9HB5{7AlT#I@2>FyO{@c6-LtpJ>oSVK&nZ-1#dFqM%a$BWVgNcl*pJfY)Eg2quU`mZdT~)V$5#M-Kw_rVZS*hr8gYE#I7`L28&p>J@zz((aL?iI<)6;OQi%kUQvg_zx*)PUgT6=X?<wUfF`(>J|D@DO2WSDhmmf5I;l<L@UXFy4Nh&$&B`!j`L$fD(@H(zQ0@6NY0d9+}xD+PDQXsjj0VmvfUYKs{9+q4Pot?u#T?C^42Js@A~CJ(q9)l+j`$s{CoQ0AinW5FtcyVmD~iO0hdsZdJ6(kW>B?Qho(<NLB2D1#`Y<RKI0EEux+t_`uveVP%0aD+J5^s)IgW=gy34v!4<D(zv>E|nx4C*w_V-s^pUUlk=Mh33fOW@t4>F@c58jb)0ngXn;rA(0ZQ@I;hc>#V1pi<H>fK9l((kzVkE?vs=8UMf0%*@DDKn?l>vK#PF9WI=cP_=LX@evj*&py(SXZ_j_sfO=6(M%l-(F<}$+FdP5O%T?o$lJasb$-i_Fc>s!mpnj3fTJJLN#O$*7Z=)#IK(qZJBOe!kD_6(C<qzEqskL&tT2ys*Yo_hkz(dh{rq$iMcfGpfPw|go%<`Q*6&ZF=1+B5IOI!z)a7k)B76cZ$)R^3xtxx^s-4)*DADLjOy9eNG`A<>v+Q65Dz!_DcIpN8qeGj#$&9eTp+iP;zR3d3jPB{o`B}5aafTf+^3WOq{z(`jV5T56o2a2>zKiu0~+U8w+<Q_#QU>lR|?G&q()oc&k3<(VAz&KBcNE~-zuQ2!63jn_Di`Fwk@PV{<LT9^R@zds6q;ve+TzQ1)YoTQ?F{D51C1LYkQ(LAmZu6|HeySub{5y><6mrwBvx2k}9P%vkxup<ov#a@L?{HLS)^lu+W`h(77b_oSQILgWR_a3xoq~tAy83_nzQ`BIuEa^Gz&w?S<#Wox2$T6yfAHW5_R3+o&E4@AbXvWMySPI?TnsYA2A0pM8>9isqzSUCK|$^dTbIZFN;&>nRm%eV%NFp^gwj9p6AgSE5pMHl1qNmvdyZ>6qs>l9N*G7<9x&na?T$eEJ6R3WD+7DEFny_hPfu9BBc)ax{MQ$lAk^t@!Y+IXDtN)cJB7qj2LuaXqKQh3b`u99XF?hmu5(`q*CzXb92B~gRjc7`-M_QeQrtGeq9fsw%|yQ8EErV#J+2vCNo9Gt<>g4^Qr+?&-JTaQ?m^Y);ezH!HgPNxq6^Z){<F{CFu1k%lbNk?=Ry%}2cvthw(UWuFX=6Z9D51mzhP+Cs)i^wlAjj}?u?MPd>GaXr5+?c>IX7IV+!d`i~!k;nxwpP&U_#ki0lfRSfW6zG}ce~A~RFhngQG3*pHVcAErnU;tQ7D1;3YifdSTMRV^ZQqBJJ~&T&*VjwbI=ynX#PNk37gk}7rTd3lI|hZWUUA+w*7Lq(wD-|fP8fx@#xvUdc~<Xj0xN+BheBA6X|QsO2Z`LunFQ1^fkFKtG!*_o+4+2$-t8usF8%X1v(Q07T>!TbOsKC=E2uya6Nxd9ly;Zr2;gWSC^o<DyH{w65&YEEjG4g%Xvlq2>gYnjJ=ik6&nZL?Tj3hD9SCUKasJ6=j4%{?*Zd42|HI=<XIR_qcuO2UH+K6u|u!Pay58iTX-$kh3n6NdV|ew(d-**^W<Q8g}4Vw>)dGRj9p!@Zoi#nMLeHp~bK@<nEwVfP>ne)ZZxdswW3aCcT62&$Ko!4}~H$nhXm0=1-a^uJrOPvQOTu$e($vA(u&A4DZuLd~=@A$-K-h)wc3J~$mX3xymQcdTv4D40C)ygKCV4Za-N(4E!be@FXPiOHNd9zG2LQ`>9?^N5B18R99-27Mq@ZLia>(l_1w|3Oh&{2C-*D$Tua@*s&f??0aP-k+qC_igG>Dn01n5LMKPrzc~+z|8#lVoDAO;>CQh?-SIB!SndRDlMb=bmZZHGEJ@D_64rWQv2WY_Gp=QCW1KEE!%(O|E?Ktz>C1jP*hZ=R@BEz$)y<z%A`NrM`0<*Q-_xMPmaL2zJ7Y-zo!tuqTTo7G`UFg!rD?aLYF(;o>s~2eHH(4tVn{Fm_Gkdqq`4P!6Obxhcf5bUoM7~=R;SG2+Nq^oHrmd06aDCwIS4JJ0OlkhKsMr4R6eYEJ+(W>>exqAx*vOo_)zsg2|R}=3Z!_RWgzT4GIgWvKO0eZXx7KRm?2g;8+iV{V`vS$q8nq*tag1U_JrQs^daO={kdx3-1s8S}kc}BUG`T3|N%Q`#XNUz4I%Eb!Aq3?|f~?DgF@YI2t0des$jI1-~h+>H;k|;fl=c5%xcS$0XQr&&Cp}^XYktfgn@s`AgYU--2^RlY|!n5m4Pe$-<;FQ8c+X-oaHF_mm3YKy;_fU`?ntze@%iYMh6M{xH&c8P#3)M*lqLk6=obb$X?`$US-ukmyM{9(fK96o_gT;y}xz156ruu4%liE~Rc?ptCVfezYCER*YhNG+p&U*I%|x5**`ftS4n`&%_Zmy?nptS_8C6X_PRZ2baL&``{;O#MRH?C4~;Msf5vm!e}}u%np__b2!V265i3<Az45`xye|xW0c#;EYoi~+T5Ura5RA>7!RCSVYz4AiF>T<mI-^>V(S5XT1R!%(&;NeDI4!>Y?NGeXBMg43yzKKyEU@@S|7$s?nvg7O6U?^0hsqXXDjhz`lPNYjoTpVc1VmL5kIpJ4&)Z>zc<VAR+l)YEl@wlA#<o+>cOE|8X~|+o9r)(;Vq=3U7Xaug!M62)XiN(e~{^(IWtIQJGZ&e{(6>_tnwy|ZGARytoxAwL1nFy{5V$MvTGoQ<!ugT2&frYKR)E1ZqosC_ROFY<Vh_P)>?KA^eyWi6)GUukM2$qmL~t|U`8Q~E9-0UiW3gW6+7M6onBcVahT^|BNP>ouEoV*)((|jK(Y#*u0SQWN#Qp)iH_(DNXQp3vhSPx`FLw-ATIwBo~<h_#48(C$xg~A{b``bq6n0qi_7b{zyy0M7`1rmi}af%x2gc%YAqE`k=`L)PWyI$O6#DMEZ1*8`bcIOnIV8)ge7EZAeL@vq0_gPP&%iY>#-=9Jlssns^W8kbs+7Th{_zdU1xP?KNkexjK)h(@O(57n9^s$<{TQ_tEq$2zyc%kQ;dLGo!LNG$eSmrQfTjsbhd^mCkk)f?cP$Zl<ZvzXk-X~(=`I=uSKJgo+36*Vtr$`7Af*HU7;k!1Jl`2Lx8#3m4bB_WtXX@Ar5i{a^oOoTTe`8Ip<@=3EX?`h}QC(KFVx-+y{UVB!)x%Tl6_8CAyLJ6<HV!g;OT@MQqI>i4<{zw0~H_VPc`1s^Hs5HAdup2FuY<ZFtw_yG`;nkV}urc0T+zTp$U!?GQr94uB=AU(5OPh^-Cwz2wq1cQ0}n9<|2Ku<FOn*y+l58vTk+<R1^=APao>_hSVUVx=FqT{yX&P@*M{K)JkV-F8Bt$^JhWCJhW3TdgotE@;1vAp8DVJhI>V&oFi2>N>^Tlq=#gDbYqcWYs@4K4pYzhe~FN<JSo|I3~X=mV&Jeczk@kHh=x3s?K)me=DT6_A>&S`RDp&Zx*>%nAh51L4<{wMIdmFx>)Stz*KR$>~X>xF+6N67WLdRb6-Jk#!XQ$)nqiH0{{';bO=62216
@lru_cache(1)
def j2():
 from lzma import FORMAT_RAW,FILTER_LZMA2,decompress;from base64 import b85decode;em=decompress(b85decode(jc),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2)]);aa(len(em)==(3*bO+7)//8,'split bits');hD=[(em[(3*e)//8]>>((3*e)%8))&7 if(3*e)%8<=5 else((em[(3*e)//8]>>((3*e)%8))|(em[(3*e)//8+1]<<(8-(3*e)%8)))&7 for e in range(bO)];ba={};e=0
 def eh(N):
  nonlocal e;aa(e<bO,'split bits short');c=hD[e];e+=1;aa(c in(0,4,5),'piece symbol')
  if not c:return 0
  aa(N%2==0,'half weight');return(c,eh(N//2),eh(N//2))
 for a in range(-7*GRID,22*GRID):
  w,i=fA(a);e9=[];fC=[(d,1,0,0)for d in range(i-1,w-1,-1)]
  while fC:
   d,n,aw,aN=fC.pop();aa(e<bO,'split bits short');c=hD[e];e+=1;aa(c in(0,1,2,4,5),'split symbol');N=hC//(n*n)
   if c==1:
    aa(n<64,'depth')
    for b in(1,-1):
     for h in(1,-1):fC.append((d,n*2,aw*2+b,aN*2+h))
   elif c==2:aa(n<64,'depth');e9.append((d,n,aw,aN,N//4,2,0))
   elif c:aa(N%2==0,'half weight');e9.append((d,n,aw,aN,N,c,(c,eh(N//2),eh(N//2))))
   else:e9.append((d,n,aw,aN,N,0,0))
  ba[a]=e9
 aa(e==bO,'split bits length');return ba
def jd(Y,dQ,a):
 w,i=fA(a)
 if i<=w:return[0]*9
 b7=jy([dQ(b,a<0)for b in range(a-1,a+3)],a,i-1,i-w,dQ.cache);W=[0]*9
 def fk(h,d6,N):
  if not d6:
   l=db(h);W[0]+=l[0]*N;W[1]+=l[1]*N;W[2]+=l[2]*N;W[3]+=l[3]*N;W[4]+=l[4]*N;W[5]+=l[5]*N;W[6]+=l[6]*N;W[7]+=l[7]*N;W[8]+=l[8]*N;return
  b5,jo=jS(h,d6[0]-4);fk(b5,d6[1],N//2);fk(jo,d6[2],N//2)
 for d,n,aw,aN,N,hI,d6 in j2()[a]:
  h=jR(Y,a,d,b7,n,aw,aN)
  if hI==2:s,U,aT,aJ=[db(y)for y in jb(h)];W[0]+=(s[0]+U[0]+aT[0]+aJ[0])*N;W[1]+=(s[1]+U[1]+aT[1]+aJ[1])*N;W[2]+=(s[2]+U[2]+aT[2]+aJ[2])*N;W[3]+=(s[3]+U[3]+aT[3]+aJ[3])*N;W[4]+=(s[4]+U[4]+aT[4]+aJ[4])*N;W[5]+=(s[5]+U[5]+aT[5]+aJ[5])*N;W[6]+=(s[6]+U[6]+aT[6]+aJ[6])*N;W[7]+=(s[7]+U[7]+aT[7]+aJ[7])*N;W[8]+=(s[8]+U[8]+aT[8]+aJ[8])*N
  elif hI:fk(h,d6,N)
  else:l=db(h);W[0]+=l[0]*N;W[1]+=l[1]*N;W[2]+=l[2]*N;W[3]+=l[3]*N;W[4]+=l[4]*N;W[5]+=l[5]*N;W[6]+=l[6]*N;W[7]+=l[7]*N;W[8]+=l[8]*N
 return W
eX=597
@hX
def fA(a):
 w,i=ha(a);b=i;c=w
 for d in range(w,i):
  u=max(0,abs(292893*(a+d+1)-711600*GRID)-293893);j=1707106*max(0,abs(a-d)-1)
  if u*u+j*j<=(20000*eX*GRID)**2:
   if d<b:b=d
   c=d+1
 return(b,c)if b<c else(w,w)
def j3():
 aa(480<=eX<=597,'disk');return R(7*(expneg(eX*eX*E//20000)+2),12*E)
def closure_lb(Y=None):
 from operator import mul
 if Y is None:Y=state(Path(__file__).with_name('witness.b85').read_bytes())
 for j in Y.values():
  if min(j[0])<0 or min(j[1])<0 or min(j[2])<0:raise ValueError('neg')
 M=GRID;K=1<<30;ah=ROOT;ag=ROOT+1;ii=PI+4;i2=GAM-4;i1=GAM+4;gw=-T.numerator;e6=T.denominator;aU=E*K;R=range;B=lambda b,c:-(-b//c);at=(2*E-ag)*gw//(2*e6);aq=B((2*E-ah)*gw,2*e6);gs=B(2*E-ah,2);gt=(2*E-ag)//2;ih=B(2*E+ag,2);iv=(T.numerator*E)//e6;iu=B(T.numerator*E,e6);fv=lambda g:0 if g>=32*E else max(0,expneg(g)-16);je=lambda g:E if g<=0 else(expneg(32*E)+16 if g>=32*E else min(E,expneg(g)+16));aG=lambda b,c,h,k:(b+4*c+h,4*c+2*h,2*c+4*h,c+4*h+k);aC=lambda o,H,j=0:[[j]*H for bu in R(o)]
 def hG(b,c,h,k):r=b+c;y=c+h;i=h+k;u=r+y;j=y+i;H=u+j;return(8*b,4*r,2*u,H),(H,2*j,4*i,8*k)
 def az(b9):
  ap,cS=zip(*(hG(*i)for i in b9));J=[[0,0],[0,0]]
  for d,ae in enumerate((ap,cS)):h=[hG(ae[0][e],ae[1][e],ae[2][e],ae[3][e])for e in R(4)];J[0][d]=[[h[e][0][i]for e in R(4)]for i in R(4)];J[1][d]=[[h[e][1][i]for e in R(4)]for i in R(4)]
  return J
 def bC(H,v,hp=0):
  I=K;Q=0;c5=0
  for c9,ao in zip(H,v):
   for g,l in zip(c9,ao):
    if g>0:
     c5=1;y,i=divmod(l*K,g)
     if y<I:I=y
     ew=y+1 if i else y
     if ew>Q:Q=ew
    elif l>0:Q=K
  return(min(K,I)if c5 else 0,min(K,Q)if c5 else K)if hp==0 else(min(K,I)if c5 else 0)if hp==1 else(min(K,Q)if c5 else K)
 def dw(a,d,fT=1,ft=1):
  c9=[];ao=[]
  for ja in(-1,0,1,2):
   j=Y.get((a+ja,fT))
   if j is None:c9.append((0,0,0,0));ao.append((0,0,0,0))
   else:c5,j0=j[0],j[ft];hn=len(c5);c9.append(aG(*(c5[d+cw+1]if 0<=d+cw+1<hn else 0 for cw in(-1,0,1,2))));ao.append(aG(*(j0[d+cw+1]if 0<=d+cw+1<hn else 0 for cw in(-1,0,1,2))))
  bA=aC(4,4);bg=aC(4,4)
  for h in R(4):
   j6=aG(c9[0][h],c9[1][h],c9[2][h],c9[3][h]);j4=aG(ao[0][h],ao[1][h],ao[2][h],ao[3][h])
   for i in R(4):bA[i][h]=j6[i];bg[i][h]=j4[i]
  return bA,bg
 def bk(b,jP,ji=min):
  hS=[b];h=b
  for bu in R(jP):h=list(map(ji,h[:-1],h[1:]));hS.append(h)
  return hS
 aA=lambda b,H=7:(lambda f:(f,[g[::-1]for g in f]))(bk(b,H))
 def bx(G,c6,du,bq,s,b0,dJ):af=max(b0,-s,s-bq);aI=min(dJ,len(c6)-s,s);return sum(map(mul,G[af:aI],map(mul,c6[s+af:s+aI],du[bq-s+af:bq-s+aI])))if aI>af else 0
 def fs(G,c6,du,bq,bX,s,b0,dJ):af=max(b0,-s,s+bX-bq);aI=min(dJ,len(c6)-s,s+bX);return sum(map(mul,G[af:aI],map(mul,c6[s+af:s+aI],du[bq-s-bX+af:bq-s-bX+aI])))if aI>af else 0
 def d3(G,c6,eI,du,bq,bX,s,b0,dJ):af=max(b0,-s-eI,s+bX-bq);aI=min(dJ,len(c6)-s-eI,s+bX);return sum(map(mul,G[af:aI],map(mul,c6[s+eI+af:s+eI+aI],du[bq-s-bX+af:bq-s-bX+aI])))if aI>af else 0
 fX=lambda ay:[g for g in ay for bu in(0,1)];dW=lambda ay:[g for g in ay for bu in(0,1,2,3)];aW=16*M;x=8*M;a8=4*M;a6=2*M;gf=B(7*M,4);gh=4*M;cl=gf*8;go=gh*8;cj=aC(cl,go);cL=aC(cl,go,K);gk=aC(aW,2*aW);F=(0,1)
 for a in R(-gf,0):
  for d in R(gh):
   bA,bg=dw(a,d);cD,cy=az(bA),az(bg)
   for X in F:
    for aH in F:
     dL,dC=az(cD[X][aH]),az(cy[X][aH])
     if d<2*M:
      for aD in F:
       for b2 in F:
        eE,er=az(dL[aD][b2]),az(dC[aD][b2])
        for bN in F:
         ai=8*a+4*X+2*aD+bN+cl
         for bP in F:
          aj=8*d+4*aH+2*b2+bP;cj[ai][aj],cL[ai][aj]=bC(eE[bN][bP],er[bN][bP])
          if a>=-M:
           dM,es=az(eE[bN][bP]),az(er[bN][bP]);j1=2*(ai-cl+x);j5=2*aj
           for bO in F:
            for fo in F:gk[j1+bO][j5+fo]=bC(dM[bO][fo],es[bO][fo],1)
     else:
      for aD in F:
       ai=8*a+4*X+2*aD+cl
       for b2 in F:aj=8*d+4*aH+2*b2;da,ew=bC(dL[aD][b2],dC[aD][b2]);cj[ai][aj]=cj[ai][aj+1]=cj[ai+1][aj]=cj[ai+1][aj+1]=da;cL[ai][aj]=cL[ai][aj+1]=cL[ai+1][aj]=cL[ai+1][aj+1]=ew
 gg=6*M;gi=12*M;gn=gg*4;ic=gi*4;bK=aC(gn,ic);gl=aC(2*x,2*x)
 for a in R(gg):
  for d in R(gi):
   if abs(a-d)>8*M:continue
   bA,bg=dw(a,d)
   if d<4*M and a<4*M:
    cD,cy=az(bA),az(bg)
    for X in F:
     for aH in F:
      dL,dC=az(cD[X][aH]),az(cy[X][aH])
      for aD in F:
       ai=4*a+2*X+aD
       for b2 in F:
        aj=4*d+2*aH+b2
        if a<2*M and d<2*M:
         eE,er=az(dL[aD][b2]),az(dC[aD][b2]);fI=K
         for bN in F:
          for bP in F:
           cH=bC(eE[bN][bP],er[bN][bP],1);gl[2*ai+bN][2*aj+bP]=cH
           if cH<fI:fI=cH
         bK[ai][aj]=fI
        else:bK[ai][aj]=bC(dL[aD][b2],dC[aD][b2],1)
   elif a<5*M and d<6*M:
    cD,cy=az(bA),az(bg)
    for X in F:
     for aH in F:da=bC(cD[X][aH],cy[X][aH],1);ai=4*a+2*X;aj=4*d+2*aH;bK[ai][aj]=bK[ai][aj+1]=bK[ai+1][aj]=bK[ai+1][aj+1]=da
   else:
    da=bC(bA,bg,1)
    if da:
     for d4 in R(4):
      ay=bK[4*a+d4]
      for be in R(4):ay[4*d+be]=da
 def d1(fF,he,fT,ft):
  hJ=aC((he-fF)*2,6*a6,K)
  for a in R(fF,he):
   for d in R(6*M):
    bA,bg=dw(a,d,fT,ft);cD,cy=az(bA),az(bg)
    for X in F:
     for aH in F:hJ[2*(a-fF)+X][2*d+aH]=bC(cD[X][aH],cy[X][aH],2)
  return hJ
 i0=d1(-2*M,0,1,1);ix=d1(-2*M,0,1,2);hZ=[[bC(*dw(a,d,1,1),2)for d in R(6*M)]for a in R(-6*M,0)];iw=[[bC(*dw(a,d,1,2),2)for d in R(6*M)]for a in R(-6*M,0)];f9=3*a6;gb=d1(0,3*M,1,1);iB=d1(0,3*M,1,2);ga=d1(0,3*M,0,1);iA=d1(0,3*M,0,2);a7=6*x;g9=a7//2;cK=8*x;hY=4*aW;fe=[(2*i2*sum(fv(B((4*e+H)**2*E,2*cK*cK))for H in R(1,5)))//(cK*E)for e in R(2*a7)];aF=[fe[2*e]+fe[2*e+1]for e in R(a7)];iy=[B(2*i1*sum(je(((8*e+H)**2*E)//(2*cK*cK))for H in R(8)),cK*E)for e in R(a7)];gx=[aF[2*e]+aF[2*e+1]for e in R(g9)];ff=[gx[2*e]+gx[2*e+1]for e in R(g9//2)];ch=4*x;e7=6*ch;iz=10*ch;iC=10*ch;di=128*ii*x*x
 def hq(aE):
  J=[]
  for fU in R(-e7,iz):hH=fU+aE;kr=iv+((gs if fU<0 else gt)*fU)//(2*ch);kq=iu+B((gt if hH<0 else gs)*hH,2*ch);hO=max(abs(kr),abs(kq));J.append(fv(B(hO*hO,2*E)))
  return J
 hr=lambda k5:[fv(B(((ih*(k+k5)+2*ch-1)//(2*ch))**2,2*E))for k in R(iC)];br=hq(2);cI=hq(3);bs=hr(1);cJ=hr(2)
 def ev(V,O,aE):
  cc=4*V;cd=4*O;bE=cc+cd+e7;ac=cd-cc;bd=0
  if aE==1:
   for i in(0,1,2,3):aS=bE+i;aM=ac-i;bd+=br[aS]*bs[abs(aM)]+br[aS+1]*bs[abs(aM+1)]+br[aS+2]*bs[abs(aM+2)]+br[aS+3]*bs[abs(aM+3)]
   return bd//di
  for i in(0,2,4,6):aS=bE+i;aM=ac-i;bd+=cI[aS]*cJ[abs(aM)]+cI[aS+1]*cJ[abs(aM+1)]+cI[aS+2]*cJ[abs(aM+2)]+cI[aS+3]*cJ[abs(aM+3)]
  return(bd*2)//di
 def jn(V,aY,aE):
  cc=4*V;cd=2*aY;bE=cc+cd+e7;ac=cd-cc;bd=0
  if aE==1:
   for i in(0,1,2,3):aS=bE+i;aM=ac-i;bd+=br[aS]*bs[abs(aM)]+br[aS+1]*bs[abs(aM+1)]
   return bd//di
  for i in(0,2,4,6):aS=bE+i;aM=ac-i;bd+=cI[aS]*cJ[abs(aM)]+cI[aS+1]*cJ[abs(aM+1)]
  return(bd*2)//di
 def jm(dt,aY):cc=2*dt;cd=2*aY;bE=cc+cd+e7;ac=cd-cc;return(br[bE]*bs[abs(ac)]+br[bE+1]*bs[abs(ac+1)]+br[bE+1]*bs[abs(ac-1)]+br[bE+2]*bs[abs(ac)])//di
 S=7*x//2;aB=cl;bI=aC(S,aB);cg=aC(S,aB)
 for a1 in R(aB):
  aQ,cC=aA(cj[a1],5);bT=bk([0]*a7+cL[a1]+[K]*a7,5,max);fE=[f[::-1]for f in bT];jT=[len(f)for f in bT];O=a1-aB;bS=(ag*O)//x+at;bR=B(ah*(O+1),x)+aq
  for al in R(S):
   V=al-S;a4=bS+(-(V+1)*E)//(2*x);Z=bR+B(-V*E,2*x)
   if Z<=0:continue
   s=(a4*x)//E;U=B(Z*x,E);f=U-s
   if a4>0 and f<len(aQ):bI[al][a1]=bx(aF,aQ[f],cC[f],len(aQ[f]),s,0,min(a7,s))//aU
   if f<len(bT):
    hl=min(a7,U)
    if hl>0:cg[al][a1]=min(K,B(d3(iy,bT[f],a7,fE[f],jT[f],a7,s,0,hl),aU))
 aK=S//2;f1=aB//2;e1=[[max(cg[2*a][2*d],cg[2*a][2*d+1],cg[2*a+1][2*d],cg[2*a+1][2*d+1])for d in R(f1)]for a in R(aK)];fg={};fh={};e8={};i6=[aA(gk[i]+fX(cj[(i>>1)+cl-x][2*x:]),5)for i in R(aW)]
 for al in R(aB):
  V=al-aB;hx=al>=aB-x;bh=al>>1
  for a1 in R(S):
   O=a1-S
   if hx and a1>=S-(3*x)//2:
    for be in(0,1):
     aY=2*O+be;fn=0
     for d4 in(0,1):
      dt=2*V+d4;aQ,cC=i6[2*(al-aB+x)+d4];a4=(ag*dt)//aW+(-(aY+1)*E)//(2*aW)+at
      if a4<=0:continue
      Z=B(ah*(dt+1),aW)+B(-aY*E,2*aW)+aq;s=(a4*aW)//E;U=B(Z*aW,E);f=U-s
      if f<len(aQ):
       hd=bx(fe,aQ[f],cC[f],len(aQ[f]),s,0,min(hY,s))//aU
       if hd:fn+=jm(dt,aY)*hd
     if fn:fg[(al,2*a1+be)]=fn
   else:
    fD=bI[a1][al]
    if not fD:continue
    f=ev(V,O,1)
    if hx:fh[(al,a1)]=f*fD
    else:e=(bh,a1);e8[e]=e8.get(e,0)+f*fD
 e2=gn;ib=2*e2;f5=3*a8//2;i8=[aA(gl[bV]+fX(bK[bV>>1][2*a8:]))for bV in R(2*f5)];i7=[aA(fX(bK[d]))for d in R(e2)]
 def el(bj,bi):
  eN=[0]*ib
  for d in R(e2):
   if d<f5:
    for cw in(0,1):
     bV=2*d+cw;a4=(ah*bV)//x+bj+at
     if a4<=0:continue
     Z=B(ag*(bV+1),x)+bi+aq;s=(a4*x)//E;U=B(Z*x,E);f=U-s;aQ,cC=i8[bV]
     if f<len(aQ):eN[bV]=bx(aF,aQ[f],cC[f],len(aQ[f]),s,0,min(a7,s))//aU
   else:
    a4=(ah*d)//a8+bj+at
    if a4<=0:continue
    Z=B(ag*(d+1),a8)+bi+aq;s=(a4*x)//E;U=B(Z*x,E);f=U-s;aQ,cC=i7[d]
    if f<len(aQ):j=bx(aF,aQ[f],cC[f],len(aQ[f]),s,0,min(a7,s))//aU;eN[2*d]=eN[2*d+1]=j
  return eN
 cN=3*a6;e3=2*cN;cm=2*e3;f7=min(e3,7*a8//4);f8=2*f7;i3=aK-(3*a8)//4;f4=a8//2;dj=[None]*S;cM=[None]*cm;ci=[None]*S;dl=[None]*cm;dk=[None]*cm
 for bh in R(aK):
  if bh>=i3:
   for k in(0,1):a0=2*bh+k;A=a0-S;j=el((-(A+1)*E)//(2*x),B(-A*E,2*x));dj[a0]=j;ci[a0]=bk(j,7)
  else:j=el((-(bh-aK+1)*E)//(2*a8),B(-(bh-aK)*E,2*a8));f=bk(j,7);dj[2*bh]=dj[2*bh+1]=j;ci[2*bh]=ci[2*bh+1]=f
 for P in R(e3):
  if P<f4:
   for k in(0,1):ad=2*P+k;j=el((-(ad+1)*E)//(2*x),B(-ad*E,2*x));f,i=aA(j);cM[ad]=j;dl[ad]=f;dk[ad]=i
  else:j=el((-(P+1)*E)//(2*a8),B(-P*E,2*a8));f,i=aA(j);cM[2*P]=cM[2*P+1]=j;dl[2*P]=dl[2*P+1]=f;dk[2*P]=dk[2*P+1]=i
 gv={};gu={};f2={};g7={}
 for A in{c>>1 for bu,c in fg}|{c for bu,c in fh}|{c for bu,c in e8}:gv[A],gu[A]=aA([K]*a7+[K-e for e in cg[A]]);f2[A]=bk(bI[A],7);g7[A]=bk(cg[A],7,max)
 gN=0;bd=0;gm=(3*K)//4
 def hR():
  for(al,aY),bH in fg.items():V=al-aB;O=aY-2*S;yield(ag*O)//aW+(-(V+1)*E)//(2*x)+at,B(ah*(O+1),aW)+B(-V*E,2*x)+aq,aY>>1,bH
  for(al,A),bH in fh.items():V=al-aB;O=A-S;yield(ag*O)//x+(-(V+1)*E)//(2*x)+at,B(ah*(O+1),x)+B(-V*E,2*x)+aq,A,bH
  for(bh,A),bH in e8.items():V=bh-f1;O=A-S;yield(ag*O)//x+(-(V+1)*E)//(2*a8)+at,B(ah*(O+1),x)+B(-V*E,2*a8)+aq,A,bH
 for a4,Z,A,bH in hR():
  s=(a4*x)//E;U=B(Z*x,E);f=U-s;b0=max(0,-s,U)
  if f<len(ci[A])and b0<a7:gN+=(bH//K)*(fs(aF,ci[A][f],gu[A][f],len(gv[A][f]),a7+aB,s,b0,a7)//aU)
  if Z<0 and f<len(f2[A]):
   fr=f2[A][f];gW=g7[A][f];bz=min(a7,-U);dP=0;eH=len(fr)
   for e in R(bz):
    am=s+e+aB;bB=s-1-e+aB
    if am<0 and bB<0:continue
    eD=0 if am<0 or am>=eH else fr[am];hM=0 if am<0 else(K if am>=eH else gW[am]);jD=0 if bB<0 or bB>=eH else fr[bB];hN=0 if bB<0 else(K if bB>=eH else gW[bB])
    if hM<=gm and hN<=gm:
     j=(eD+jD)//2-B(2*hM*hN,3*K)
     if j>0:dP+=aF[e]*j
   bd+=(bH//K)*(dP//E)
 k4=3*(gN+bd);ck=aK//2;dZ=f1//2;i5=[[max(e1[2*a][2*d],e1[2*a][2*d+1],e1[2*a+1][2*d],e1[2*a+1][2*d+1])for d in R(dZ)]for a in R(ck)];bm=15*M;f3=len(ff);aL=f3+bm+32;gp=aL+dZ;ig=aL+6*a6;e4=(sum(ff)*K)//E
 def hs(et,kp):h6=bk(et,5,max);hP=bk(kp,5,max);dg=[[K-g for g in f]for f in h6];bF=[[K-g for g in f]for f in hP];return dg,[f[::-1]for f in dg],bF,[f[::-1]for f in bF],[[u-v for v,u in zip(b,c)]for b,c in zip(h6,hP)]
 e5=[None]*bm
 for a9 in R(bm):
  s=a9-bm;kS=(s*E//(2*a6)-aq)*a6//ah-1;fO=max(0,-kS-dZ);dK=[0]*(aL-fO)+([K]*fO if fO else[])+(i5[s+ck]if s>=-ck else[K]*dZ)
  if s>=-4*M:ao=i0[s+4*M]+[K]*aL;g0=ix[s+4*M]+[K]*aL
  elif(s//2)+6*M>=0:jj=hZ[(s//2)+6*M];ks=iw[(s//2)+6*M];ao=[jj[d>>1]for d in R(6*a6)]+[K]*aL;g0=[ks[d>>1]for d in R(6*a6)]+[K]*aL
  else:ao=[K]*(6*a6+aL);g0=[K]*(6*a6+aL)
  et=dK+ao;e5[a9]=hs(et,[max(b,c)for b,c in zip(et,dK+g0)])
 it=[hs([K]*aL+ga[a9][::-1]+gb[a9]+[K]*aL,[max(b,c)for b,c in zip([K]*aL+ga[a9][::-1]+gb[a9]+[K]*aL,[K]*aL+iA[a9][::-1]+iB[a9]+[K]*aL)])for a9 in R(f9)];dx=lambda b,c,r,i:sum(map(mul,ff,map(mul,b[r:r+f3],c[i:i+f3])));fc=aC(ck,bm)
 for a1 in R(ck):
  gT=a1-ck;bj=(-(gT+1)*E)//(2*a6);bi=B(-gT*E,2*a6)
  for a9 in R(bm):
   s=a9-bm;d8=(ag*s)//a6+bj+at;cx=B(ah*(s+1),a6)+bi+aq
   if cx<=-9*E:fc[a1][a9]=e4;continue
   bl=(d8*a6)//E;f=B(cx*a6,E)-bl;dg,dT=e5[a9][0],e5[a9][1]
   if f<len(dg):am=bl+gp;fc[a1][a9]=dx(dg[f],dT[f],am,len(dg[f])-am)//aU
 fd=aC(cN,bm);gr=aC(cN,f9)
 for P in R(cN):
  bj=(-(P+1)*E)//(2*a6);bi=B(-P*E,2*a6)
  for a9 in R(bm):
   s=a9-bm;d8=(ag*s)//a6+bj+at;cx=B(ah*(s+1),a6)+bi+aq
   if cx<=-9*E:fd[P][a9]=e4;continue
   bl=(d8*a6)//E;f=B(cx*a6,E)-bl;bu,dT,bF,fV,fu=e5[a9]
   if f<len(bF):am=bl+gp;bD=len(bF[f])-am;fd[P][a9]=(dx(bF[f],dT[f],am,bD)+dx(fu[f],fV[f],am,bD))//aU
  for a9 in R(f9):
   d8=(ah*a9)//a6+bj+at;cx=B(ag*(a9+1),a6)+bi+aq
   if d8>3*E:continue
   bl=(d8*a6)//E;f=B(cx*a6,E)-bl;bu,dT,bF,fV,fu=it[a9]
   if f<len(bF):am=bl+ig;bD=len(bF[f])-am;gr[P][a9]=(dx(bF[f],dT[f],am,bD)+dx(fu[f],fV[f],am,bD))//aU
 fb=a7+8;ie=bm*4;fa=fb+ie;ip=[aA([e4]*fb+dW(fc[a]))for a in R(ck)];ir=[aA([e4]*fb+dW(fd[a]))for a in R(cN)];iq=[aA(dW(gr[a]))for a in R(cN)];hV=[aA(bI[a])if any(bI[a])else None for a in R(S)];hW=[aA([min(bI[2*a][d],bI[2*a+1][d])for d in R(aB)])if any(bI[2*a])and any(bI[2*a+1])else None for a in R(aK)]
 def eL(a4,Z,bT,fE,ay,b7,df=None,eO=None):
  s=(a4*x)//E;U=B(Z*x,E);f=U-s
  if f>=len(bT):return 0
  b0=max(0,-s,U);gO=fs(aF,bT[f],b7[f],len(ay[f]),fa,s,b0,a7)if b0<a7 else 0
  if df is not None and s>0:dK=min(a7,s);gO+=bx(aF,bT[f],eO[f],len(df[f]),s,0,dK)+bx(aF,df[f],fE[f],len(bT[f]),s,0,dK)
  return gO//aU
 def hy(a4,Z,ay,b7,b3,j8):
  if Z>=0:return 0
  s=(a4*x)//E;U=B(Z*x,E);f=U-s
  if f>=len(b3):return 0
  bz=min(a7,-U);return(d3(aF,b3[f],aB,b7[f],len(ay[f]),fa,s,0,bz)+d3(aF,ay[f],fa,j8[f],len(b3[f]),aB,s,0,bz))//aU if bz>0 else 0
 e0=max(0,aK-2*a8);i4=aK-a8;ge=aK-(3*a8)//4;gc=[any(n)for n in dj];gd=[any(n)for n in cM]
 def eu(bj,bi,ax,bY,aR,eU):
  for P in R(aK):
   ay,b7=ip[P>>1]
   if P>=i4:
    for k in(0,1):
     ad=2*P+k;dH=gc[ad];b3=hV[ad]
     if not dH and b3 is None:continue
     dv=ad-S;a4=(ag*dv)//x+bj+at;Z=B(ah*(dv+1),x)+bi+aq;dY=eL(a4,Z,ci[ad],None,ay,b7)if dH else 0;dX=hy(a4,Z,ay,b7,b3[0],b3[1])if(b3 and Z<0)else 0
     if eU:ax[ad]=dX;bY[ad]=dY
     else:ax[ad]=dY+dX
   else:
    dH=gc[2*P];b3=hW[P]
    if not dH and b3 is None:continue
    dv=P-aK;a4=(ag*dv)//a8+bj+at;Z=B(ah*(dv+1),a8)+bi+aq;dY=eL(a4,Z,ci[2*P],None,ay,b7)if dH else 0;dX=hy(a4,Z,ay,b7,b3[0],b3[1])if(b3 and Z<0)else 0
    if eU:ax[2*P]=ax[2*P+1]=dX;bY[2*P]=bY[2*P+1]=dY
    else:ax[2*P]=ax[2*P+1]=dY+dX
  for P in R(e3):
   ay,b7=ir[P>>1];df,eO=iq[P>>1]
   if P<a8:
    for k in(0,1):
     ad=2*P+k
     if gd[ad]:aR[ad]=eL((ah*ad)//x+bj+at,B(ag*(ad+1),x)+bi+aq,dl[ad],dk[ad],ay,b7,df,eO)
   elif gd[2*P]:j=eL((ah*P)//a8+bj+at,B(ag*(P+1),a8)+bi+aq,dl[2*P],dk[2*P],ay,b7,df,eO);aR[2*P]=aR[2*P+1]=j
 cp=[None]*S;cr=[None]*S
 for a1 in R(e0,aK):
  if a1>=ge:
   for be in(0,1):a0=2*a1+be;A=a0-S;ax=[0]*S;aR=[0]*cm;eu((-(A+1)*E)//(2*x),B(-A*E,2*x),ax,None,aR,0);cp[a0]=ax;cr[a0]=aR
  else:O=a1-aK;ax=[0]*S;aR=[0]*cm;eu((-(O+1)*E)//(2*a8),B(-O*E,2*a8),ax,None,aR,0);cp[2*a1]=cp[2*a1+1]=ax;cr[2*a1]=cr[2*a1+1]=aR
 cq=[None]*f8;cs=[None]*f8;cn=[None]*f8
 for aP in R(f7):
  if aP<f4:
   for be in(0,1):A=2*aP+be;ax=[0]*S;bY=[0]*S;aR=[0]*cm;eu((-(A+1)*E)//(2*x),B(-A*E,2*x),ax,bY,aR,1);cq[A]=ax;cn[A]=bY;cs[A]=aR
  else:ax=[0]*S;bY=[0]*S;aR=[0]*cm;eu((-(aP+1)*E)//(2*a8),B(-aP*E,2*a8),ax,bY,aR,1);cq[2*aP]=cq[2*aP+1]=ax;cn[2*aP]=cn[2*aP+1]=bY;cs[2*aP]=cs[2*aP+1]=aR
 cZ=0;co=[None]*S;dm=[None]*S;dn=[None]*S
 for a1 in R(e0,aK):
  if a1>=ge:
   for be in(0,1):
    a0=2*a1+be
    if any(cp[a0]):co[a0],dm[a0]=aA(cp[a0])
    if any(cr[a0]):dn[a0]=bk(cr[a0],7)
  else:
   a0=2*a1
   if any(cp[a0]):f,i=aA(cp[a0]);co[a0]=co[a0+1]=f;dm[a0]=dm[a0+1]=i
   if any(cr[a0]):f=bk(cr[a0],7);dn[a0]=dn[a0+1]=f
 def eA(by):
  for al in R(e2):
   if al<f5:
    for d4 in(0,1):
     an=2*al+d4;b6=by[an]
     if b6:yield an,1,b6
   else:
    b6=min(by[2*al],by[2*al+1])
    if b6:yield 2*al,2,b6
 def dA(a4,Z,c0,de,bZ,eU=0,cE=None,dR=None):
  s=(a4*x)//E;U=B(Z*x,E);b8=U-s
  if b8>=len(c0):return 0
  eK=0
  if Z<0:
   bz=min(a7,-U)
   if bz>0:
    if not eU:eK+=d3(aF,c0[b8],S,de[b8],len(c0[b8]),S,s,0,bz)//aU
    elif cE is not None:eK+=(d3(aF,cE[b8],S,de[b8],len(c0[b8]),S,s,0,bz)+d3(aF,c0[b8],S,dR[b8],len(cE[b8]),S,s,0,bz))//aU
  if bZ is not None:
   b0=max(0,-s,U)
   if b0<a7:eK+=fs(aF,bZ[b8],de[b8],len(c0[b8]),S,s,b0,a7)//aU
  return eK
 for cz in R(2*e0,S):
  if co[cz]is None:continue
  by=dj[cz];c0=co[cz];de=dm[cz];bZ=dn[cz];A=cz-S
  if cz>=S-x//3:
   for be in F:
    aY=2*A+be;bS=(ag*aY)//aW+at;bR=B(ah*(aY+1),aW)+aq
    for an,aE,b6 in eA(by):
     f=jn(an,aY,aE)
     if f:cZ+=((f*b6)//K)*dA(bS+(-(an+aE)*E)//(2*x),bR+B(-an*E,2*x),c0,de,bZ)
  else:
   bS=(ag*A)//x+at;bR=B(ah*(A+1),x)+aq
   for an,aE,b6 in eA(by):
    f=ev(an,A,aE)
    if f:cZ+=((f*b6)//K)*dA(bS+(-(an+aE)*E)//(2*x),bR+B(-an*E,2*x),c0,de,bZ)
 for a4,Z,A,bH in hR():
  if A>=2*e0 and co[A]is not None:cZ+=(bH//K)*dA(a4,Z,co[A],dm[A],dn[A])
 for aP in R(f7):
  gR=(2*aP,2*aP+1)
  if aP>=f4:
   O=2*aP
   if not any(cq[O]):continue
   fS,fR=aA(cq[O]);bZ=bk(cs[O],7)if any(cs[O])else None;cE,dR=aA(cn[O])if any(cn[O])else(None,None);by=cM[O]
   for A in gR:
    bS=(ah*A)//x+at;bR=B(ag*(A+1),x)+aq
    for an,aE,b6 in eA(by):
     f=ev(an,A,aE)
     if f:cZ+=((f*b6)//K)*dA(bS+(-(an+aE)*E)//(2*x),bR+B(-an*E,2*x),fS,fR,bZ,1,cE,dR)
  else:
   for A in gR:
    if not any(cq[A]):continue
    fS,fR=aA(cq[A]);bZ=bk(cs[A],7)if any(cs[A])else None;cE,dR=aA(cn[A])if any(cn[A])else(None,None);by=cM[A];bS=(ah*A)//x+at;bR=B(ag*(A+1),x)+aq
    for an,aE,b6 in eA(by):
     f=ev(an,A,aE)
     if f:cZ+=((f*b6)//K)*dA(bS+(-(an+aE)*E)//(2*x),bR+B(-an*E,2*x),fS,fR,bZ,1,cE,dR)
 return k4,9*cZ
def finish(W,fQ=None):
 aa(len(W)==9 and all(type(g)is int for g in W),'totals');au=hC*kg*8*GRID**2
 def Q(g):return R(g*E,au*(PI-2 if g>=0 else PI+2))
 def bG(g,k=10**12):return R(-(-g.numerator*k//g.denominator),k)
 bb=bG(j3());j,eG,eF,q,p,i,ak,bQ,c7=W;bc=dict(V_up=bG(Q(j)+3*bb),mu_lo=-bG(Q(eF-eG)),mu_hi=bG(Q(eG+eF)+3*bb/2),abs_e_up=bG(Q(q)+bb),neg_g_up=bG(Q(p)+bb),R_up=bG(Q(i)+bb/2),tail_mass_up=bb,eD_up=bG(Q(ak)+bb),gF2_up=bG(Q(bQ)+2*bb),squares_up=bG(Q(c7)+3*bb));k=max(R(1,2)-bc['mu_lo'],bc['mu_hi']-R(1,2));dG=bc['V_up']+6*bc['R_up']+3*sum(bc[e]for e in('eD_up','gF2_up','squares_up'));dG-=R(153,8)*bb;kQ=max(dG+k,6*k)
 if fQ is None:fQ=closure_lb()
 A,fP=fQ;aa(type(A)is int and A>=0 and type(fP)is int and fP>=0,'closure');cV=R((R(A,E*(1<<30))*10**12).__floor__(),10**12);cW=R((R(fP,E*(1<<30))*10**12).__floor__(),10**12);hk=dG-cV-cW/3;hm=max(abs(bc['mu_lo']+cV+cW-R(1,2)),abs(bc['mu_hi']+cV+cW-R(1,2)));eY=R((hk*10**12).__floor__()+1,10**12);c2=R((hm*10**12).__floor__()+1,10**12);aa(0<=bc['mu_lo']<=bc['mu_hi']<=1 and min(bc.values())>=0,'integrals');aa(0<cV and 0<cW and cV+cW/3<dG and 0<hk<eY<=R(119600,1000000)and 0<=hm<c2<=R(1,1000)and eY+c2<R(1,2),'stationary cap');bc.update(T=T,d_mu=k,C_up=dG,fair_up=kQ,p_closure_lo=cV,p_bridge_lo=cW,c_cert=eY,b_cert=c2,L_plus_d=1+(R(1,2)-c2)/eY+R(37439821,750000000));return dict(sha256=HASH,**{e:str(j)for e,j in bc.items()})
def groups(jX):
 Y=state(Path(__file__).with_name('witness.b85').read_bytes())
 @lru_cache(6)
 def dQ(a,e):return iZ(Y,a,e)
 dQ.cache={}
 for I,Q in jX:yield list(map(sum,zip(*(jd(Y,dQ,a)for a in range(I,Q)),strict=True)))
