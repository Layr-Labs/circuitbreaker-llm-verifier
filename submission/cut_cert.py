from base64 import b85decode;from fractions import Fraction as R;from hashlib import sha256;from math import isqrt,comb,factorial,sumprod;from functools import lru_cache;ic=lru_cache(None);from pathlib import Path;from struct import pack,unpack,Struct;import lzma,sys,json;from array import array;from bisect import bisect_left;GRID=12;D=1<<30;E=1<<80;ROOT=isqrt(2*E*E);T=R(-4437,12500);HASH='7bb86b906762e173feb663c86fd83d85b453792bedc3ab47e6c956a0ff70ee04';hH=-(-(1500000000*GRID**2+40000000000)//GRID**6)+500;hI=-(-hH*283//100)
def a8(b,a):
 if not b:raise ValueError(a)
def aw(b):
 d=b;a=0
 for c in range(40):a+=(-1)**c*((E<<10)//(d*(2*c+1)));d*=b**2
 return a
PI=(16*aw(5)-4*aw(239)+512)>>10;GAM=isqrt(E**3//(2*PI))
def expneg(g,E=E):
 a8(0<=g<=32*E,'e13');b=E<<48;a=b
 for c in(24,23,22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1):a=b-((a*g//c)>>90)
 for c in range(10):a=(a*a)>>128
 return(a+(1<<47))>>48
kF=(1048575,1048575,131071,131071);k3=324;kG=260;kH=104
def gJ():
 for a in range(-80,k3):
  e=1 if-25<=a<72 else 2 if-48<=a<127 else 4
  if a%e:continue
  f=[]
  for g,(h,d)in enumerate(((-80,0),(0,236))):
   if g==1 and a>=208:d=kG
   i=kH if a>=208 else 96;c=[b for b in range(h,d,e)if abs(a-b)<=i and max(a,b)>=0];f.append(c if len(c)>=4 else[])
  yield a,f
gJ=tuple(gJ())
def jJ(k):
 a8(sha256(k).hexdigest()==HASH,'e5');b=sum(map(len,(c for h,g in gJ for c in g)));f=lzma.LZMADecompressor(memlimit=72<<20);j=f.decompress(b85decode(k.rstrip()),max_length=b*16+1);a8(f.eof and len(j)==b*16 and not f.unused_data,'e19');l=bytearray(16*b)
 for e in range(16):l[e::16]=j[e*b:(e+1)*b]
 from struct import iter_unpack;q=iter_unpack('<4I',l);i={}
 for h,g in gJ:
  for o,c in enumerate(g):
   if not c:continue
   n={};a0=a1=a2=a3=b0=b1=b2=b3=c0=c1=c2=c3=d0=d1=d2=d3=0
   for p in c:
    q0,q1,q2,q3=next(q);a0+=(q0>>1)^-(q0&1);a1+=a0;a2+=a1;a3+=a2;b0+=(q1>>1)^-(q1&1);b1+=b0;b2+=b1;b3+=b2;c0+=(q2>>1)^-(q2&1);c1+=c0;c2+=c1;c3+=c2;d0+=(q3>>1)^-(q3&1);d1+=d0;d2+=d1;d3+=d2;n[p]=((a3*D)//1048575,(b3*D)//1048575,(c3*D)//131071,(d3*D)//131071)
   i[h,o]=n
 return i
def dl(f,a):
 a=32*a-GRID;h=2*GRID;m=(2*f[0]-1)*GRID;n=(2*f[-1]+1)*GRID
 if a<m:a=m
 elif a>n:a=n
 g=bisect_left(f,-(-a//h))-2
 if g<0:g=0
 elif g>len(f)-4:g=len(f)-4
 i,j,k,l=f[g:g+4];e=a-h*i;b=a-h*j;d=a-h*k;c=a-h*l
 if not e:return(i,),()
 if not b:return(j,),()
 if not d:return(k,),()
 if not c:return(l,),()
 o=D*e*b;p=D*d*c;return(i,j,k,l),(b*p//((b-e)*(d-e)*(c-e)),e*p//((e-b)*(d-b)*(c-b)),c*o//((e-d)*(b-d)*(c-d)),d*o//((e-c)*(b-c)*(d-c)))
def kJ(a):
 if not any(a):return[0]*(len(a)+1)
 d,f,h,i,j=a[:5];e=d-(35*d-104*f+114*h-56*i+11*j)//72;b=gW(a[1:]);c=e+(b[0]*280965>>20)
 for g in range(18):c=-(c*280965>>20);b[g]+=c
 return[6*d-4*e-b[0],e]+b
ki=tuple(expneg(a<<76)for a in range(401));kj=tuple(expneg(a<<68)for a in range(256));gM=T.numerator*E//T.denominator;eJ=E//2;fU=(E+eJ)//6;iZ=(fU*fU//2+(E*E+eJ*eJ)//768)//E;kk=GRID**2*E;kl=GRID**4*E;iY=3*E//4;kP=12*E;kQ=10*E;gS=(2*E-8)//24
def gK(d):
 if abs(d)>=kQ:return 0,0
 a=d*d>>82;f=E-(a-eJ)//576;f+=(iZ*((a*a>>80)-3*a+iY)>>88)//81;g=a>>68;c=a&((1<<68)-1);h=c*c;i=E-c+(((h*(kP-(4*c)+(h>>80)))>>160)//24);b=(ki[g>>8]*kj[g&255]*i)>>160;e=b*f+(1<<129)
 if((b+(1<<19))&((1<<50)-1))<(1<<20)or((e+(1<<100))&((1<<130)-1))<(1<<101):b=expneg(a);e=b*f+(1<<129)
 return e>>130,b>>50
def h8(a,d):k=ROOT*a if-1048576<=a<=1048576 else(1 if a>0 else-1)*isqrt(2*a*a*E*E);return gK((2*d*E-k)//(2*GRID)+gM)[0]
def hw(n,v,a,b):(j,k,o,p),(t,w,s,r),(i,l,m,x),(g,q,h,u)=n;c,d,e,f=v;return((c*j+d*t+e*i+f*g)*a>>b,(c*k+d*w+e*l+f*q)*a>>b,(c*o+d*s+e*m+f*h)*a>>b,(c*p+d*r+e*x+f*u)*a>>b)
@lru_cache(1)
def state(eI):
 w=jJ(eI);J={c:tuple(m)for c,m in w.items()}
 @lru_cache(6000)
 def l(c,d,a):
  g=w[c,d];h,q=dl(J[c,d],a)
  if len(h)==1:return g[h[0]]
  e,f,i,j=h;return hw((g[e],g[f],g[i],g[j]),q,1,30)
 v=ir();v.fine={5:None,3:None};z=-7*GRID-3;E=22*GRID+4;K=(8*GRID+3,27*GRID+3);H=(0,0,0,0)
 for d,y in enumerate(K):
  A=2*d-1;inc=A*gS;drem=8*A;I=sorted(c for c,f in w if f==d);u=[];B=[]
  for c in range(z,E):
   h,F=dl(I,c);m=[H]*y;k=[h8(c,-A)]+[0]*y;G=ROOT*c;arg=(-G)//24+gM;rem=(-G)%24
   for n in range(y):
    a=A*n;b,q=gK(arg);k[n+1]=b;qq,rem=divmod(rem+drem,24);arg+=inc+qq
    if b and(d or c>=-3):
     if len(h)==4:e,f,i,j=h;m[n]=hw((l(e,d,a),l(f,d,a),l(i,d,a),l(j,d,a)),F,q,60)
     else:m[n]=tuple(g*q>>30 for g in l(h[0],d,a))
   B.append(k);u.append([kJ(b)for b in zip(*m)])
  for C in zip(*u):
   for a,x in enumerate(zip(*C)):
    for g,e in zip(gW(x),C):e[a]=g
  for c,(k,(s,r,p,t))in enumerate(zip(B,u),z):
   for a,b in enumerate(k):
    if b:
     if b<0 or b>2*D:raise ValueError('e22')
     e=s[a];f=r[a];i=p[a];j=t[a];s[a]=e=0 if e<0 else b if e>b else e;r[a]=e if f<e else b if f>b else f;o=(b+3999)//4000;p[a]=o if i<o else b if i>b else i;t[a]=o if j<o else b if j>b else j
    else:s[a]=r[a]=p[a]=t[a]=0
   v[c,d]=tuple(array("I",x)for x in(k,s,r,p,t))
 return v
def gW(h):
 f=0
 if not any(h):return[0]*len(h)
 k=[(f:=6*s-(f*280965>>20))for s in h];f=0;k=[(f:=((v-f)*280965)>>20)for v in reversed(k)];k.reverse();return k
def gH(j):
 if j==3:return((0,0,0,6),(0,0,0,-24),(0,0,0,36),(0,0,0,-24),(0,0,0,6))
 b,c,h=int(j==0),int(j==1),int(j==2);return((b+4*c+h,3*(h-b),6*(b-2*c+h),6*(-b+3*c-3*h)),(0,0,0,6*(b-4*c+6*h)),(0,0,0,6*(c-4*h)),(0,0,0,6*h))[:j+2]
def jK(f,c):
 h=[[0]*8 for q in range(f+c+3)]
 for j,e in enumerate(gH(f)):
  for k,o in enumerate(gH(c)):
   for d,l in enumerate(e):
    for p,m in enumerate(o):h[j+k][d+p+1]+=l*m
 b=[0]*8;g=[]
 for n in h:b=[e+factorial(7-a)*c for a,(e,c)in enumerate(zip(b,n))];g.append(tuple(sum(comb(d,a)*b[a]for a in range(d+1))for d in range(8)));b=[sum(comb(7-a,i-a)*b[i]for i in range(a,8))for a in range(8)]
 if any(b):raise ValueError('support')
 return list(zip(*g[:-1]))
C=96;ev=1<<C;kT=36*5040;cD=16*GRID+6;ib=((1,23,23,1),(-3,-15,15,3),(3,-3,-3,3),(-1,3,-3,1))
def k4(a,d):c=jK(a,d);return[sum((-1)**(e-k)*comb(e,k)*comb(7,e)*f<<(v*C)for k in range(e+1)for v,f in enumerate(c[k]))//36 for e in range(8)]
kU=list(zip(*(k4(a,d)for a,d in((3,3),(0,3),(1,3),(2,3),(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))))
@lru_cache(256)
def kV(m):return((1<<(C*m))-1)//(ev-1)
def dk(f):
 c=bytearray(12*len(f));l=pack('<%dI'%len(f),*f)
 for e in range(4):c[e::12]=l[e::4]
 return int.from_bytes(c,'little')
def jc(f,c,m):
 h=[]
 for d,(b,a)in enumerate(zip(f[c,0],f[c,1])):
  l=(d==0 or not m)
  if l:
   if d==0:
    num=2*(2-cD)*E-ROOT*c;arg=num//24+gM;rem=num%24;n=[]
    for k in range(2-cD,2-len(b)):n.append(gK(arg)[0]);qq,rem=divmod(rem+8,24);arg+=gS+qq
   else:n=[0]*(cD-len(b))
   e=n+list(b[::-1])+list(a[3:]);g,i,j=b[2::-1]
  else:g=i=j=0;e=[0]*cD+list(a[3:])
  if d==0:a8(100*max(e)<=101*D,'e14')
  h.append((dk(e),a[0]-g,a[1]-i,a[2]-j))
 return h
def k5(e):return[[tuple(d*a+f*j+g*b+h*c for a,j,b,c in zip(*i))for d,f,g,h in ib]for i in zip(*e)]
def aY(b,a):
 if not any(b)or not any(a):return(0,)*7
 m=b[0]|b[1]|b[2]|b[3];f=(m&-m).bit_length()-1;p,u,t,n=b[0]>>f,b[1]>>f,b[2]>>f,b[3]>>f;k=p+t;l=u+n;i=p+4*t;j=2*u+8*n;c=(p,k+l,k-l,i+j,i-j,p+3*u+9*t+27*n,n)
 if b is a:g=f;d=c
 else:m=a[0]|a[1]|a[2]|a[3];g=(m&-m).bit_length()-1;q,v,w,o=a[0]>>g,a[1]>>g,a[2]>>g,a[3]>>g;k=q+w;l=v+o;i=q+4*w;j=2*v+8*o;d=(q,k+l,k-l,i+j,i-j,q+3*v+9*w+27*o,o)
 r=c[0]*d[0];B=c[1]*d[1];E=c[2]*d[2];D=c[3]*d[3];z=c[4]*d[4];F=c[5]*d[5];s=c[6]*d[6];h=((B+E)>>1)-r-s;x=(((D+z-2*r)>>3)-16*s-h)//3;a=h-x;h=(B-E)>>1;C=(((D-z)>>2)-h)//3;y=(((F-r-9*a-81*x-729*s)//3)-h-8*C)//40;A=C-5*y;e=f+g;return[r<<e,(h-A-y)<<e,a<<e,A<<e,x<<e,y<<e,s<<e]
def kW(e,k,l):
 if l is None:b=aY(e,k);g,n,y,A,C,E,B=b;return b,(sum(b),n+2*y+3*A+4*C+5*E+6*B,y+3*A+6*C+10*E+15*B)
 if not any(e)or not any(k):return(0,)*7,(0,0,0)
 def x(e):c,h,b,d=e;g=c|h|b|d;a=(g&-g).bit_length()-1;c>>=a;h>>=a;b>>=a;d>>=a;return a,c,c+h+b+d,c-2*h+4*b-8*d,d
 a,n,z,g,D=x(e);I,c,h,b,d=(a,n,z,g,D)if e is k else x(k);a+=I;r,p,s=l;r>>=a;p>>=a;s>>=a;q=n*c;o=z*h;F=g*b;f=D*d;i=((o+r)>>1)-q-f;u=(o-r)>>1;w=((p-u)>>1)+i+3*f;t=(s-i-15*f+3*w)>>1;j=w+t;m=(q+4*i+64*f-2*u-6*j+12*t-F)//6;v=t+2*m;H=i-v;G=u-j-m;l=(o<<a,(p+4*(i+v+3*f))<<a,(s+6*j+20*m)<<a);return[q<<a,G<<a,H<<a,j<<a,v<<a,m<<a,f<<a],l
def gE(b,c):
 if not any(b)or not any(c):return(0,)*7
 g,i,l,r=b;p,u,o,n=c;return(g*p,g*u+i*p,g*o+i*u+l*p,g*n+i*o+l*u+r*p,i*n+l*o+r*u,l*n+r*o,r*n)
def bw(e,f,g=1):
 if g==1:return[[a+b for a,b in zip(c,d)]for c,d in zip(e,f)]
 if g==-1:return[[a-b for a,b in zip(c,d)]for c,d in zip(e,f)]
 if g==2:return[[a+b+b for a,b in zip(c,d)]for c,d in zip(e,f)]
 return[[a+g*b for a,b in zip(c,d)]for c,d in zip(e,f)]
def bM(b,c,h):
 j,k=b[0],c[0];d,i=kW(j,k,h.pop(0));h.append(i);d=[d]
 if not any(o or a for m,n in zip(b[1:],c[1:])for o,a in zip(m,n)):return d+[(0,)*7]*9
 for e,f in((0,1),(0,2),(0,3),(1,1),(2,2),(3,3),(1,2),(1,3),(2,3)):
  a=gE(b[e],c[f])
  if e!=f:a=[2*g for g in a]if b is c else[g+l for g,l in zip(a,gE(b[f],c[e]))]
  d.append(a)
 return d
def e4(i):return i-((4*i)<<C)+((6*i)<<(2*C))-((4*i)<<(3*C))+(i<<(4*C))
def fw(d,a,c,b):i=(d<<C)+b;h=(i<<C)+c;m=(h<<C)+a;a,c,b=i,h,m;j=d+b;k=a+c;l=((d+60*a+129*c+20*b)<<C)+((60*d+933*a+1188*c+129*b)<<(2*C))+((129*d+1188*a+933*c+60*b)<<(3*C))+((20*d+129*a+60*c+b)<<(4*C));g=(((7*d+266*a+497*c+70*b)<<C)+((133*j+1547*k)<<(2*C))+((70*d+497*a+266*c+7*b)<<(3*C)));g=g-(g<<C);f=((21*d+462*a+693*c+84*b)<<C)+((84*d+693*a+462*c+21*b)<<(2*C));f=f-((2*f)<<C)+(f<<(2*C));e=((35*j+385*k)<<C);e=e-((3*e)<<C)+((3*e)<<(2*C))-(e<<(3*C));n=(a+b+4*c)*35;o=(a-b)*21;p=(a+b-2*c)*7;q=d-b+3*(c-a);return l,g,f,e,e4(n),e4(o),e4(p),e4(q)
@lru_cache(512)
def bN(c,h):g=c+2*cD-8;a=C*g;e=(1<<((h+8)*C))-1;d=(1<<(a-1));b=C*cD;f=(1<<(a-b-1))if a>b else 0;return a,e,d,b,f
def jN(E,s,B,v):
 a,c,D,b,u=bN(s,B);j=[]
 for m in zip(*E):
  g=((m[0]+D)>>a)&c
  if any(m[1:]):
   d,e,f=m[1:4]
   if a>=b:d,e,f=((d+u)>>(a-b))&c,((e+u)>>(a-b))&c,((f+u)>>(a-b))&c
   else:d,e,f=(d<<(b-a))&c,(e<<(b-a))&c,(f<<(b-a))&c
   if s<=7 and s+B>0:F,G,H,I,J,K=m[4:];L=[(F*h[4]+G*h[5]+H*h[6]+I*h[7]+J*h[8]+K*h[9])<<(2*b-a)for h in kU];j.extend((z+M)*v for z,M in zip(fw(g,d,e,f),L))
   elif v==1:j.extend(fw(g,d,e,f))
   else:j.extend(z*2 for z in fw(g,d,e,f))
  else:g*=v;n=g<<C;o=n<<C;q=o<<C;i=q<<C;r=i<<C;p=r<<C;y=p<<C;k=n+y;A=o+p;l=q+r;w=n-y;x=o-p;t=q-r;j.extend((k+120*A+1191*l+2416*i,7*w+392*x+1715*t,21*k+504*A+315*l-1680*i,35*w+280*x-665*t,35*k-315*l+560*i,21*w-84*x+105*t,7*k-42*A+105*l-140*i,g-7*n+21*o-35*q+35*i-21*r+7*p-y))
 return j
def kr(p,h,l,a,q):
 def b(o,r=1):return jN(o,h,l,r)
 f,e,d,g,n=[list(zip(*s))for s in k5(p)]
 if h+l<=0 and q:
  if len(a)!=2:a[:]=[None]*2
  yield None;yield b(bM(e,f,a),2);yield None;yield None;yield b(bM(g,f,a),2);return
 if len(a)!=6:a[:]=[None]*6
 c=bw(d,e,-1);m=bw(f,d,-1);k=bM(d,d,a);i=bM(c,c,a);yield b(bw(k,i,-1));yield b(bw(k,bM(e,m,a),2));yield b(i);j=bM(bw(g,n),c,a);yield b(bw(j,bM(n,bw(e,c,-1),a)),2);yield b(bw(j,bM(g,bw(m,c,-1),a)),2)
eM=GRID*kT*(48*D)**2;aN=1<<40;le=34
@lru_cache(128)
def j6(d):b=8*C;a=kV(d);c=a<<(C-1);e=c-a;f=(c<<b)+(1<<(b-1));h=a*((1<<C)-(1<<91));g=(1<<(C*d))-1;k=Struct('<'+'4xq'*d).unpack;i=(1<<(b-1))+(a<<(b+90));j=a*((1<<95)-(9<<90));return b,a,c,e,f,h,g,k,i,j
def kX(l,h,e):
 if l is None:b=[(0,)*56]*e;return b,[(0,)*4]*e,None
 t,N,o,v,y,D,A,G,E,F=j6(e)
 def L(d):
  c=(d+E)>>t
  if c&D:raise ValueError('large raw')
  return G((((9*c+F)&A)^o).to_bytes(12*e,'little'))
 B=list(zip(*map(L,l)))
 def k(w):
  f=0
  for d in w:c=(d+y)>>t;a=((~c)&o)>>(C-1);f+=((c&v)^((a<<(C-1))-a))+a
  if not f:return[0]*e
  z=f.to_bytes(12*e,'little');x=int.from_bytes;return[36*x(z[n:n+12],'little')for n in range(0,12*e,12)]
 M,u,a,f=[l[i::8]for i in(4,5,6,7)];H=k(d-((d+5*c+15*g+35*b)<<C)for d,c,g,b in zip(M,u,a,f));I=k(c-((c+6*g+21*b)<<C)for c,g,b in zip(u,a,f));J=k(g-((g+7*b)<<C)for g,b in zip(a,f));K=k(b-(b<<C)for b in f);m=list(zip(H,I,J,K))
 if 0<=-h<e:
  B2=ev//2;p,q=[[((((d+A)>>S)+B2)&(ev-1))-B2 for d in l]for A,S in((1<<((7-h)*C-1),(7-h)*C),(1<<((8-h)*C-1),(8-h)*C))];m[-h]=tuple(36*sum(abs(q[a+i]-sumprod(p[a+i:a+8],w))for a in range(0,56,8))for i,w in((1,(1,2,3,4,5,6,7)),(2,(1,3,6,10,15,21)),(3,(1,4,10,20,35))))+m[-h];s=tuple(36*(q[a+1]-sumprod(p[a+1:a+8],(1,2,3,4,5,6,7)))for a in range(0,56,8))
 else:s=None
 return B,m,s
def jP(f,a,h,e,c):b=h0(a,h,1,0,0)//E-6;a8(b-8+2*cD>0,'e16');d=c.get(a-1,[None]*6)if a!=0 else[None]*6;c.clear();c[a]=d;return b,[None if g is None else kX(g,b,e+12)for g in kr(f,b,e+12,d,a<0)]
def bL(v,x):n,r,w,y,D,F,C,B,i,t,u,G,A,e,E,z=v;a,H,j,b,c,l,d,k,o,f,q,m,p,s,g,h=x;return n-a,r-H,w-j,y-b,D-c,F-l,C-d,B-k,i-o,t-f,u-q,G-m,A-p,e-s,E-g,z+h
def hV(v,x):n,r,w,y,D,F,C,B,i,t,u,G,A,e,E,z=v;a,H,j,b,c,l,d,k,o,f,q,m,p,s,g,h=x;return(10**9*(n-a)+a,10**9*(r-H)+H,10**9*(w-j)+j,10**9*(y-b)+b,10**9*(D-c)+c,10**9*(F-l)+l,10**9*(C-d)+d,10**9*(B-k)+k,10**9*(i-o)+o,10**9*(t-f)+f,10**9*(u-q)+q,10**9*(G-m)+m,10**9*(A-p)+p,10**9*(e-s)+s,10**9*(E-g)+g,10**9*(z+h)-h)
def gQ(L,M,abs=abs):b,d,e,j,k,l,t,s,o,r,A,H,E,u,F,D=L;a,f,c,g,h,i,m,p,q,n,y,w,x,z,v,J=M;I=D+abs(A)+abs(H)+abs(E)+abs(u)+abs(F);C=I+abs(t)+abs(s)+abs(o)+abs(r);B=C+abs(j)+abs(k)+abs(l);G=B+abs(d)+abs(e);K=(D*abs(a)+I*(abs(f)+abs(c))+C*(abs(g)+abs(h)+abs(i))+B*(abs(m)+abs(p)+abs(q)+abs(n))+G*(abs(y)+abs(w)+abs(x)+abs(z)+abs(v))+(G+abs(b))*J);return(b*a,b*f+d*a,b*c+e*a,b*g+d*f+j*a,b*h+d*c+e*f+k*a,b*i+e*c+l*a,b*m+d*g+j*f+t*a,b*p+d*h+e*g+j*c+k*f+s*a,b*q+d*i+e*h+k*c+l*f+o*a,b*n+e*i+l*c+r*a,b*y+d*m+j*g+t*f+A*a,b*w+d*p+e*m+j*h+k*g+t*c+s*f+H*a,b*x+d*q+e*p+j*i+k*h+l*g+s*c+o*f+E*a,b*z+d*n+e*q+k*i+l*h+o*c+r*f+u*a,b*v+e*n+l*i+r*c+F*a,K)
def cL(g,i):return-(-g//i)
def bv(g,abs=abs):
 b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;s=k+abs(c)+abs(h)+abs(p)+abs(o)+abs(n)+abs(a)+abs(d)+abs(v)+abs(K);J=b-s;N=b+s
 if j>0:N+=j
 else:J+=j
 if u>0:N+=u
 else:J+=u
 if e>0:N+=e
 else:J+=e
 if m>0:N+=m
 else:J+=m
 if q>0:N+=q
 else:J+=q
 return J,N
def cH(g,abs=abs):b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;return(b+k+abs(c)+abs(h)+abs(p)+abs(o)+abs(n)+abs(a)+abs(d)+abs(v)+abs(K)+(j if j>0 else 0)+(u if u>0 else 0)+(e if e>0 else 0)+(m if m>0 else 0)+(q if q>0 else 0))
def hx(g,abs=abs):b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;return(b-k-abs(c)-abs(h)-abs(p)-abs(o)-abs(n)-abs(a)-abs(d)-abs(v)-abs(K)+(j if j<0 else 0)+(u if u<0 else 0)+(e if e<0 else 0)+(m if m<0 else 0)+(q if q<0 else 0))
def bvz(g,abs=abs):
 b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;s=k+abs(c)+abs(h)+abs(p)+abs(o)+abs(n)+abs(a)+abs(d)+abs(v)+abs(K);J=b-s;N=b+s
 if j>0:N+=j
 else:J+=j
 if u>0:N+=u
 else:J+=u
 if m>0:N+=m
 else:J+=m
 return J,N
def cHz(g,abs=abs):b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;return(b+k+abs(c)+abs(h)+abs(p)+abs(o)+abs(n)+abs(a)+abs(d)+abs(v)+abs(K)+(j if j>0 else 0)+(u if u>0 else 0)+(m if m>0 else 0))
def hxz(g,abs=abs):b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;return(b-k-abs(c)-abs(h)-abs(p)-abs(o)-abs(n)-abs(a)-abs(d)-abs(v)-abs(K)+(j if j<0 else 0)+(u if u<0 else 0)+(m if m<0 else 0))
def gF(h,n,l,j,d,c,f,k=None,abs=abs,max=max,min=min):
 p=cH(l);e=p+(0 if d<0 or not c else c if d>=f else-(-c*d//f))
 if e<=0:return 0,0
 if k is not None:h=bL(k,h);j=dM(j)
 o,g=bvz(h)
 if g<=0:return 0,0
 a=gQ(l,h);b=gQ(n,j);t3=a[3]+999999999*b[3];t5=a[5]+999999999*b[5];t10=a[10]+999999999*b[10];t12=a[12]+999999999*b[12];t14=a[14]+999999999*b[14];i=max(0,a[0]+999999999*b[0]+a[15]+999999999*b[15]+abs(a[1]+999999999*b[1])+abs(a[2]+999999999*b[2])+abs(a[4]+999999999*b[4])+abs(a[6]+999999999*b[6])+abs(a[7]+999999999*b[7])+abs(a[8]+999999999*b[8])+abs(a[9]+999999999*b[9])+abs(a[11]+999999999*b[11])+abs(a[13]+999999999*b[13])+(t3 if t3>0 else 0)+(t5 if t5>0 else 0)+(t10 if t10>0 else 0)+(t12 if t12>0 else 0)+(t14 if t14>0 else 0))
 if d>=0 and c:i+=c*g if f<=0 else-(-max(0,c*g-999999999*hxz(n)*f)*d//f)
 m=o-min(0,d)
 if m>0:e=min(e,-(-i//m))
 return e,min(i,e*g)
def hh(b,j,k,d,c,g,a,f):h=-(-c*a//(b+a))if a and b>0 else c if a else 0;e=b*d-j*k;i=min(g,-(-f*d//e))if e>0 and d>0 else c;return h,i
def jQ(d,n,m,k,o,s,t,L,c,K,e,a,b,max=max,min=min):
 if e<0 and a>0:g=i=j=0
 else:B,z=bv(bL(t,s));g=z*10**9 if z>0 and e>=0 else 0;i=-B*10**9 if B<0 and a<=0 else 0;j=hx(K)if g or i else 0
 x,F=gF(n,k,hV(s,k),L,e,g,j);u,J=gF(m,o,hV(t,o),c,-a,i,j,d)
 if not(x or u):return 0
 a,r=bvz(k);a*=999999999;r*=999999999;w,A=bvz(o);w*=999999999;A*=999999999;q=cHz(n);c=cHz(bL(d,m));G,H=bvz(m);C,E=bvz(bL(d,n))
 def y(l):return(b+3)//4 if 2*l>=b else cL(l*(b-l),b)
 f,h=y(min(q,E)),y(min(H,c));v,I=hh(a,A,q,G,max(f,h),f,x,F);p,D=hh(w,r,c,C,max(f,h),h,u,J);return min(max(v,p),v+D,p+I)
eW=cL(hH*aN,10**12)+100;iC=cL(hI*aN,10**12)+512;iE=cL(2*hI*aN,10**12)+512;fy=144;l1=128;ks=Struct('<'+'5xq'*16).unpack
@lru_cache(4096)
def jB(e,l,j):
 c=2*e
 def h(a):b=c-a;return((b**3,-3*b*b,3*b,-1),(4*c**3-6*c*a*a+3*a**3,9*a*a-12*c*a,9*a-6*c,3),(4*c**3-6*c*b*b+3*b**3,12*c*b-9*b*b,9*b-6*c,-3),(a**3,3*a*a,3*a,1))
 k=36*c**6*D;o=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3),(3,1),(2,2),(1,3),(3,2),(2,3),(3,3));g=[[sum(((p[i]*q[m]*aN<<40)//k)<<(104*n)for n,(i,m)in enumerate(o))for q in h(j+e)]for p in h(l+e)];return tuple(f for d in zip(*g)for f in d),tuple(f for d in g for f in d)
def hi(e,c,a,q,g):
 h=e.fine[g]
 if h is None or h[:2]!=(c,a):
  i=a>=0
  if i:b=slice(a,a+4)
  else:b=slice(2-a,-2-a if a<-1 else None,-1)
  r0,r1,r2,r3=e[c-1,i],e[c,i],e[c+1,i],e[c+2,i];f=[tuple(r0[r][b]+r1[r][b]+r2[r][b]+r3[r][b])for r in range(g)];e.fine[g]=c,a,f
 else:f=h[2]
 j=[]
 for s in f:y,D,x,w,d,p,r,C,l,B,A,z,v,k,E,m=ks(sumprod(q,s).to_bytes(208,'little',signed=True));j.append([y,D,x,w,d,p,r,C,l,B,0,A,z,v,0,eW+abs(k)+abs(E)+abs(m)])
 return j
from operator import itemgetter;hy=itemgetter(*(a for a in range(56)if a//8+a%8>5));gd=[tuple(l1*((5-m+c)*(6-m+c)//2+c)for c in range(m+1))for m in range(6)]
@lru_cache(256)
def ku(h,k):
 e=[];f=[]
 for b in range(7):
  for a in range(8):
   l=E*eM*h**b*(2*h*E)**a;j=g=0
   for c in range(a+1):
    m=(GAM*aN<<107)*comb(a,c)*(2*ROOT)**(a-c)*(-E)**c
    for d in range(b+1):
     i=m*comb(b,d)*k**(b-d)//l
     if d+a<=5:j+=i<<gd[d+a][c]
     else:g+=abs(i)+1
   e.append(j);f.append(g)
 return e,f
em=sum(1<<(e*128+58)for e in range(21));jC=em*2-(em>>58)
cb=((1,),(1,1),(1,2,1),(1,3,3,1),(1,4,6,4,1),(1,5,10,10,5,1),(1,6,15,20,15,6,1),(1,7,21,35,35,21,7,1))
@lru_cache(256)
def kv(n,m,p,t):
 if m==1:
  h=[];i=[];j=GAM*aN<<98;l=[];pw=[1];q=E*eM
  for a in range(7):pw.append(pw[-1]*2*n)
  for a in range(8):
   f=[]
   for e in range(a+1):g=cb[a][e]*pw[a-e];f.append([j*g*cb[e][b]*(2*ROOT)**(e-b)*(-E)**b//q for b in range(e+1)])
   l.append(f);q*=2*E
  for c in range(7):
   for f in l:h.append(sum(g<<gd[c+e][b]for e,d in enumerate(f[:max(0,6-c)])for b,g in enumerate(d)));i.append(sum(sum(map(abs,d))+len(d)for d in f[max(0,6-c):]))
  return h[47::-1],hy(i)
 h,i=ku(m,p);pw=[1,n];k=[];o=[]
 for a in range(6):pw.append(pw[-1]*n)
 s=[[(cb[a][b]*pw[a-b]<<60)>>(80*(a-b))for b in range(a+1)]for a in range(8)]
 for c in range(0,56,8):
  for a,d in enumerate(s):g=(sumprod(h[c:c+a+1],d)+(em<<69))>>69;k.append((g&jC)-em);o.append((sumprod(i[c:c+a+1],d)>>69)+2)
 return k,o
def h0(c,f,a,e,d):b=2*ROOT;return b*c-f*E+(b*(a+e)-E*(a+d))//(2*a)-(2*E-ROOT)*GRID*T.numerator//T.denominator
@lru_cache(1024)
def iS(e,g,den=tuple(E**(b+1)*eM for b in range(1,8)),num=GAM*aN<<fy):
 f=(E+2*ROOT+2)//(2*g)+2;d=[]
 for a in range(-3,5):
  c=f-abs(e-a*E)
  if c>0:
   pw=c;r=[]
   for q in den:r.append(1+(pw*num)//q);pw*=c
   d.append((a,r))
 return d
kw=Struct('<'+'8xq'*21).unpack
class ir(dict):row=None
def gR(b,c,h,j):return b+23*(c+h)+j,3*(5*(h-c)+j-b),3*(b-c-h+j),j-b+3*(c-h)
@lru_cache(128)
def j0(m):return Struct('<'+'6xq'*m).unpack,(1<<(112*m))-1,Struct('<%dI'%(m+3)).pack
def ea(i,a,d,g,k):
 if k and d<0<g:return ea(i,a,d,0,k)+ea(i,a,0,g,k)
 h=g-d
 if h<=0:return[]
 def m(n):
  j=bytearray(14*(h+3));l=pk(*n)
  for b in range(4):j[b::14]=l[b::4]
  return int.from_bytes(j,'little')
 if k:
  o=zip(*(i[b,d>=0][:3]for b in range(a-1,a+3)))
  def p(c):
   if d>=0:return[m(e[d:g+3])for e in c]
   return[m(e[-g:3-d][::-1])for e in c]
 else:
  o=zip(*(i[b,a>=0]for b in range(d-1,g+2)))
  def p(c):E=range(a,a+4)if a>=0 else range(2-a,-2-a,-1);return[m([e[b]for e in c])for b in E]
 t,r,pk=j0(h)
 def w(c):
  l=[]
  for f in gR(*p(c)):
   for e in gR(f,(f+(1<<111))>>112,(f+(1<<223))>>224,(f+(1<<335))>>336):l.append(t(((e*((4<<48)//9))&r).to_bytes(14*h,'little')))
  return[(f,j,z,u,D,a,v,y,s,q,0,x,b,C,0,eW+abs(n)+abs(A)+abs(B))for f,z,a,q,j,D,s,C,u,y,b,A,v,x,n,B in zip(*l)]
 return list(zip(*(w(c)for c in o)))
def iT(d,a,e):
 row=d.row
 if row is None or row[0]!=a or not row[1]<=e<row[2]:
  c,b=fn(a)
  if not c<=e<b:c,b=hj(a)
  row=d.row=(a,c,b,ea(d,a,c,b,False),ea(d,a,c,b,True))
 f=e-row[1];return row[3][f],row[4][f]
l2=9<<58
@lru_cache(4096)
def d7(p,v,a):
 j=R((E+2*ROOT+2)//(2*v)+2,E);h=R(p,E);c=1 if a>=1 else-1;i,k=sorted((c*(h-j-a),c*(h+j-a)))
 if k<=0 or i>=0:return 0,(0,0,0)
 d,b=-i,k;f=max(d,b);g=b*d/(b+d);u=[(b,R(0),R(0),R(0)),(g/2,R(0),b/(b+d),g/2),(f/16,1/(2*f),R(1,2),f/16)];t,e,l,o=min(u,key=lambda s:s[0]);q=e;m=-2*e*a+l*c;n=e*a*a-l*c*a+o;r=1+(t*GAM*aN*(1<<fy)/(E*eM)).__floor__();return r,(n,m,q)
g2={4:R(5,3072),5:R(13,12000),6:R(313,92160),7:R(11,10000)};gn={6:(R(-15,8),0,R(45,16),0,R(-15,32),0,R(1,64)),7:(0,R(105,16),0,R(-105,32),0,R(21,64),0,R(-1,128))};iB={4:(R(105,256),0,R(15,64),0,R(9,128),0,R(1,64),0,R(1,256)),5:(R(945,1024),0,R(525,1024),0,R(75,512),0,R(15,512),0,R(5,1024),0,R(1,1024)),6:(R(10395,4096),0,R(2835,2048),0,R(1575,4096),0,R(75,1024),0,R(45,4096),0,R(3,2048),0,R(1,4096)),7:(R(135135,16384),0,R(72765,16384),0,R(19845,16384),0,R(3675,16384),0,R(525,16384),0,R(63,16384),0,R(7,16384),0,R(1,16384))};fz=R(500,10**12)+R(24*105,10000*16*GRID**8);it=-(-fz*aN//1)+100;iD=-(-(R(2829,1000)*fz+R(1,10**12))*aN//1)+512;iF=-(-2*(R(2829,1000)*fz+R(1,10**12))*aN//1)+512;from math import lcm
def fc(c):b=lcm(*(a.denominator for a in c));return b,tuple(int(a*b)for a in c)
def hS(e):return e if e>=0 else-1-e
j1={e:[(a,int(h*(1<<(e+5*(e-a)))))for a,h in enumerate(gn[e])if h]for e in gn}
def gG(e,x,l):
 t=f=0
 for a,r in j1[e]:t+=r*(x if r>0 else l)**a;f+=r*(l if r>0 else x)**a
 return max(abs(t),abs(f))
l3,(iU,iV,iW,iX)=fc([g2[d]/(GRID**d<<w)for d,w in zip((4,5,6,7),(24,30,36,42))])
@lru_cache(None)
def j7(d):
 c=d+1;a,b=d*d,c*c;e=max(abs(a*a-12288*a+(3<<22)),abs(b*b-12288*b+(3<<22)))
 if a<=6144<=b:e=max(e,3<<23)
 f=max(abs(-a*a+20480*a-(15<<22)),abs(-b*b+20480*b-(15<<22)))
 if a<=10240<=b:f=max(f,5<<23)
 g=iU*e+iV*c*f+iW*gG(6,d,c)+iX*gG(7,d,c);return-(-(expneg(min(a<<68,32*E))+2)*g*aN//(E*l3))
def jS(e):return j7(hS(e))
h4=[]
for d in(4,5,6,7):j,r=fc(iB[d]);a8(j==(1<<(j.bit_length()-1)),"e4");h4.append(([(f<<(172*(d-a)))for a,f in enumerate(r[::2])],172*d+j.bit_length()-1-80))
l4,(j2,j3,j4,j5,l5)=fc([R(1013,2000000)/(GRID**4<<40),R(3,5000)/(GRID**5<<40),R(13,4000)/(GRID**6<<40),g2[7]/(GRID**7<<40),R(19,1474560)/(GRID**4<<344)])
@lru_cache(None)
def iQ(x):
 b=(ROOT*x)**2;c=((ROOT+1)*(x+1))**2;r=[]
 for q,w in h4:
  f=q[-1]
  for g in q[-2::-1]:f=f*c+g
  r.append(isqrt(f>>w)+1)
 H=max(abs(b*b-(6*b<<172)+(3<<344)),abs(c*c-(6*c<<172)+(3<<344)))
 if b<=3<<172<=c:H=max(H,6<<344)
 f=j2*r[0]+j3*r[1]+j4*r[2]+j5*r[3]+l5*H;return-(-2*(expneg(min(b>>93,32*E))+2)*f*aN//(E*l4))
def jT(e):return iQ(hS(e))
@lru_cache(None)
def gI(d,e):b=range(d,e+1);a=eW-it-max(map(jS,b));a8(a>=0,'e12');c=max(map(jT,b));return a,min(iC,c+iD),min(iE,2*c+iF)
e5=2*E*GRID*T.denominator
@lru_cache(None)
def gL(a):b=32*T.denominator;c=2*b*E*a+64*E*GRID*T.numerator;return c,c+2*b*E,b*(ROOT+(a+1>=0))*(a+1),b*(ROOT+(a<0))*a
@lru_cache(1)
def kA(a,g):b,e,j,l=gL(a);i,k,m,n=gL(g);c,h,d=gI((b-m)//e5,(e-n)//e5);f=gI((i-j)//e5,(k-l)//e5)[0];return c,f,h,d
def k9(y,d,l,aa,e,C,z,divmod=divmod,sumprod=sumprod,abs=abs,max=max):
 K,a5=aa;m=h0(d,l,e,C,z);A=m&(E-1);m=(m>>80)-K;L,W=kv(A,e,C,z);a4=iS(A,e)
 if e==1:(h,q,p,o,r),(j,i,k)=iT(y,d,l)
 else:U,a0=jB(e,C,z);h,q,p,o,r=hi(y,l,d,U,5);j,i,k=hi(y,d,l,a0,3)
 g,s,G,M=kA(d,l)
 if g:
  if e==1:h=h[:-1]+(h[15]-g,);q=q[:-1]+(q[15]-g,);p=p[:-1]+(p[15]-g,);o=o[:-1]+(o[15]-g,);r=r[:-1]+(r[15]-g,)
  else:h[15]-=g;q[15]-=g;p[15]-=g;o[15]-=g;r[15]-=g
 if s:
  if e==1:j=j[:-1]+(j[15]-s,);i=i[:-1]+(i[15]-s,);k=k[:-1]+(k[15]-s,)
  else:j[15]-=s;i[15]-=s;k[15]-=s
 F=[];I=None;P=[]
 for w,f in a4:
  if m+w==-K:u,D=d7(A,e,w);I=(m+w,f,u,[(d,n.numerator,n.denominator<<34)for d,n in enumerate(D)if n])
  else:P.append((m+w,*f[3:]))
 for ent,x in zip(a5,(G,G,G,M,M)):
  if ent is None:F.append((0,)*15+(x+(1 if I and I[2] else 0),));continue
  a1,N,Z=ent;t=0;b=a1[m]
  for J,a2,a3,a7,f in P:c=N[J];t+=c[0]*a2+c[1]*a3+c[2]*a7+c[3]*f
  if I is not None:
   J,f,u,D=I;c=N[J]
   if u:
    b=list(b)
    for a6,Q in enumerate(Z):
     if Q:
      for n,a9,B in D:
       H,v=divmod(Q*a9,B)
       if 2*v>B or(2*v==B and H&1):H+=1
       b[8*a6+n]+=H
    a8(max(map(abs,b))<=l2,'e10');t+=c[0]*u+sumprod(c[1:],f[1:]);x+=1
   else:t+=sumprod(c,f)
  x+=t>>fy
  if not any(b):F.append((0,)*15+(x,));continue
  if e==1:R=sumprod(L,b[47::-1]);O=map(abs,hy(b))
  else:R=sumprod(L,b);O=map(abs,b)
  a=kw(R.to_bytes(336,'little',signed=True));V=abs(a[0])+abs(a[2])+abs(a[5])+abs(a[9])+abs(a[14])+abs(a[20]);v=x-(-sumprod(W,O)>>64)+V;F.append((a[15],a[10],a[16],a[6],a[11],a[17],a[3],a[7],a[12],a[18],a[1],a[4],a[8],a[13],a[19],v))
 S,ab,T,X,Y=F;return h,q,p,o,r,S,ab,X,Y,j,i,k,T
def ez(f,abs=abs,max=max):
 b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,s=f;b,c,h=abs(b),abs(c),abs(h)
 if h>c:c,h=h,c
 if b>=c+h:w=180*b
 elif h:w=180*b+cL(15*((c+h-b)**3-max(0,c-h-b)**3),c*h)
 else:w=90*c+cL(90*b*b,c)
 return(w+180*s+60*(abs(j)+abs(u))+45*(abs(p)+abs(o)+abs(d))+30*(abs(n)+abs(a))+36*(abs(e)+abs(q))+23*(abs(v)+abs(K))+20*abs(m))
def dM(g):b,c,h,j,p,u,o,n,a,d,e,v,m,K,q,k=g;return-b,-c,-h,-j,-p,-u,-o,-n,-a,-d,-e,-v,-m,-K,-q,k
def e6(g):return sumprod((360,180,180,120,90,120,90,60,60,90,72,45,40,45,72,0),map(abs,g))
def h6(u):a,g,j,k,t,o,m,l,f,h,i,p,b,e,n,v=u;c=k+o;d=i+n;q=525*a+175*c+105*(b+d);s=315*a+105*c+63*d+75*b;r=105*t+63*(p+e);return(1575*a+525*c+315*d+175*b,525*g+315*m+175*f,525*j+315*h+175*l,q+140*k+120*i,175*t+105*(p+e),q+140*o+120*n,315*g+225*m+105*f,175*j+105*(h+l),175*g+105*(m+f),315*j+225*h+105*l,s+120*k+112*i,r+12*p,175*a+105*c+75*d+63*b,r+12*e,s+120*o+112*n,0)
def h6z(u):a,g,j,k,t,o,m,l,f,h,i,p,b,e,n,v=u;c=k+o;q=525*a+175*c+105*b;s=315*a+105*c+75*b;r=105*t+63*(p+e);return(1575*a+525*c+175*b,525*g+315*m+175*f,525*j+315*h+175*l,q+140*k,175*t+105*(p+e),q+140*o,315*g+225*m+105*f,175*j+105*(h+l),175*g+105*(m+f),315*j+225*h+105*l,s+120*k,r+12*p,175*a+105*c+63*b,r+12*e,s+120*o,0)
def cZ(N,abs=abs,max=max,min=min,sumprod=sumprod):
 w,B,d,R,U,c,C,F,G,h,g,y,a=N;f,b=bL(B,c),bL(d,C);e=bL(C,c);k,l=bv(f);t,x=bv(b);j,D=bvz(w);s=jQ(w,B,d,R,U,F,G,f,b,e,l,t,D);m=e6(g);v=h6z(g)if m else(0,)*16;t1=(d[0]-c[0]-a[0]+b[0],d[1]-c[1]-a[1]+b[1],d[2]-c[2]-a[2]+b[2],d[3]-c[3]-a[3]+b[3],d[4]-c[4]-a[4]+b[4],d[5]-c[5]-a[5]+b[5],d[6]-c[6]-a[6]+b[6],d[7]-c[7]-a[7]+b[7],d[8]-c[8]-a[8]+b[8],d[9]-c[9]-a[9]+b[9],d[10]-c[10]-a[10]+b[10],d[11]-c[11]-a[11]+b[11],d[12]-c[12]-a[12]+b[12],d[13]-c[13]-a[13]+b[13],d[14]-c[14]-a[14]+b[14],d[15]+c[15]+a[15]+b[15]);L=sumprod(v,t1);T=1575*g[15]*t1[15]-(-35*(t1[15]*m+g[15]*e6(t1))//8);t2=(3*e[0]-a[0],3*e[1]-a[1],3*e[2]-a[2],3*e[3]-a[3],3*e[4]-a[4],3*e[5]-a[5],3*e[6]-a[6],3*e[7]-a[7],3*e[8]-a[8],3*e[9]-a[9],3*e[10]-a[10],3*e[11]-a[11],3*e[12]-a[12],3*e[13]-a[13],3*e[14]-a[14],3*e[15]+a[15]);M=sumprod(v,t2);O=1575*g[15]*t2[15]-(-35*(t2[15]*m+g[15]*e6(t2))//8);S=sumprod(h6(c),y);Q=1575*c[15]*y[15]-(-35*(y[15]*e6(c)+c[15]*e6(y))//8);I=-(-12*(L+T)//35);K=(4*(M+2*S))//35;J=-(-4*(O+2*Q)//35)+1;n=cHz(h)
 if k>=0 or l<=0:P=45*f[0]+15*(f[3]+f[5])+9*(f[10]+f[14])+5*f[12];q=8*abs(P)+360*f[15]
 else:q=2*ez(f)
 if t>=0:i=0
 else:A=45*b[0]+15*(b[3]+b[5])+9*(b[10]+b[14])+5*b[12];i=360*b[15]-8*A if x<=0 else ez(b)-4*A+180*b[15]
 z=bL(y,g);r=q*cHz(z)
 if k>=0 or l<=0:p=sumprod(h6z(z),f);o=1575*z[15]*f[15]-(-35*(f[15]*e6(z)+z[15]*e6(f))//8);r=min(r,-(-8*(p+o if k>=0 else o-p)//35))
 u=2*i*cHz(g)if i else 0
 if x<=0 and i:p=sumprod(v,b);o=3150*g[15]*b[15]-(-35*(b[15]*m+g[15]*e6(b))//4);u=min(u,-(-8*(o-2*p)//35))
 j=max(1,j);E=-(-(q*min(j,max(l,-k))+i*min(j,max(0,-t)))*n//j)
 if s:H=-(-(45*h[0]+15*(h[3]+h[5])+9*(h[10]+h[14])+5*h[12])//45)+h[15];s*=min(n,H)*360
 return I,K,J,q*n,i*n,s,r,u,E
kB=360*aN**2
def hj(a):return max(a-7*GRID,-7*GRID if a>=0 else 0),min(22*GRID,a+7*GRID+1)
def j8(G):t,y,B,h,D,F,c,C,e,A,a,f,b,g,E,i=G;l=4*h+a;k=8*y+2*c;m=8*y+6*c;n=8*h+4*a;s=4*h+6*a;p=6*c;x=2*a;r=a>>4;d=2*C;j=4*D+f;o=4*D+3*f;w=4*C;q=3*f;u=f>>3;v=b>>2;z=g>>1;i+=15;return((t+((l+k)>>4),(m+n)>>4,B+((d+j)>>3),(s+p)>>4,(o+w)>>3,F+((b+2*e)>>2),(c+x)>>3,(d+q)>>3,(e+b)>>1,A+(g>>1),r,u,v,z,E,i),(t+((l-k)>>4),(m-n)>>4,B+((d-j)>>3),(s-p)>>4,(o-w)>>3,F+((b-2*e)>>2),(c-x)>>3,(d-q)>>3,(e-b)>>1,A+(-g>>1),r,u,v,z,E,i))
def j9(G):t,B,y,F,D,h,A,e,C,c,E,g,b,f,a,i=G;l=4*h+a;k=8*y+2*c;m=8*y+6*c;n=8*h+4*a;s=4*h+6*a;p=6*c;x=2*a;r=a>>4;d=2*C;j=4*D+f;o=4*D+3*f;w=4*C;q=3*f;u=f>>3;v=b>>2;z=g>>1;i+=15;return((t+((l+k)>>4),B+((d+j)>>3),(m+n)>>4,F+((b+2*e)>>2),(o+w)>>3,(s+p)>>4,A+(g>>1),(e+b)>>1,(d+q)>>3,(c+x)>>3,E,z,v,u,r,i),(t+((l-k)>>4),B+((d-j)>>3),(m-n)>>4,F+((b-2*e)>>2),(o-w)>>3,(s-p)>>4,A+(-g>>1),(e-b)>>1,(d-q)>>3,(c-x)>>3,E,z,v,u,r,i))
def ka(a,b):return list(zip(*map(j9 if b else j8,a)))
def jb(G):E,v,H,g,B,I,f,i,D,F,a,b,e,c,C,h=G;m=16*E+4*g+a;k=8*v+2*f;n=8*v+6*f;o=8*g+4*a;s=4*g+6*a;q=6*f;z=2*f;u=4*a;l=8*H+2*i;j=4*B+b;p=4*B+3*b;t=4*i;A=2*i;r=3*b;w=4*I+e;d=2*D;x=2*e;y=2*F;h+=15;return((m+k,n+o,l+j,s+q,p+t,w+d,z+u,A+r,d+x,y+c,a,b,e,c,C,h),(m-k,n-o,l-j,s-q,p-t,w-d,z-u,A-r,d-x,y-c,a,b,e,c,C,h))
def gP(G):F,H,x,J,E,g,A,c,d,b,I,f,h,e,a,D=G;l=F+g+a;j=x+b;m=x+3*b;n=2*g+4*a;s=g+6*a;p=3*b;w=4*a;r=a>>4;k=H+d;i=E+e;o=E+3*e;v=2*d;q=3*e;t=e>>4;z=J+h;B=2*h;u=h>>4;y=f>>4;C=I>>4;return(((l+j)>>4,(k+i)>>4,(m+n)>>4,(z+c)>>4,(o+v)>>4,(s+p)>>4,(A+f)>>4,(c+B)>>4,(d+q)>>4,(b+w)>>4,C,y,u,t,r,D),((l-j)>>4,(k-i)>>4,(m-n)>>4,(z-c)>>4,(o-v)>>4,(s-p)>>4,(A-f)>>4,(c-B)>>4,(d-q)>>4,(b-w)>>4,C,y,u,t,r,D))
def jp(h):b,c=zip(*map(jb,h));return list(zip(*map(gP,b)))+list(zip(*map(gP,c)))
hU=4096;jq=';9DOSqg?<1Z~gt^Av1%rq>Z!1+9k>6cFHj-&yJaF8SLGu40Q%brrdWGNqDLD-Gih}6&ZQYUXzN8Ngd1a<-a_Gk->fN%@=^yijB}<sIFh@n6dIPpPSoR;@f&%iscOLdeelPbAn;XA(=?mxLSXh4;H`k!JO?=AhW0y@%+b&HiCDEt8DMuwMJ6P9Yhx#Kr2moiq=EByOml=5)4n#k%OFl84UmX+)*d8ark<xtN&BegZ(Q@nj%Eb$y}QBXGz(<f+-KObgbnB&E3$%#WB_s;qbYZ?Ic#`<Q(Tg#W9AHANap#-??-prpRJ6g=GhSna5cf@3j8$aE-Yi75tg33OOD|h%@oESUAzS;@TiIWL;`Z{?g=&TXS8fl@!J#yU@HuGoCR~3E;T?u-PE9eBo2-+#FF(ytTXXK;@*cK<~?)QcjH=7e&mOLt%ziHCeI@wRAaF0@(5FcvH`<<uX5G(!=voym&L$y{<Z-)$Q&bq8DgQrvl97Q&R))0xNm!oX;;xmhY)L8U?SmB$D)OY!r@N9)g2>)TP5-Sy5yO0vTp-q&hh>g%9lSN{W=<CE$2yBZ^ZA4lsAbP`{OO$G`{V=Bl63up!TXob~rBJ%Tt>`xJG--4g)L%^tuu<>gk#<)YEe&`5QG1>F|iXM`IhmEO4MBuV<h-eZ4mgI%|uYO!vAD6f^Z7kb^+#=y8&3yJ?(M~<a{umVyVj@QqNuUInAmv*jFVXm`Eq4o{su8}9s(b7ez*la3$B?iJDZlDJ()NM3r@%b>7PMimg73i-lPn&9MhvPwq+ad;rHMg-Uu!g3P{1WcnpNzlxQI_aUbzH{1FqC9GnSnpyj<9;t-7)j^su%D;j_X;@ChZ$n%8hlV|NOV^FW4asxr?5eT!1PN&l)z*;<LaKN;^ThS$xWEYoZtU6Drr<hskFEboD!L9{^A|<tD%$k&;dFh*m>j!Yns1F!dtJ^9ck62<W5L>PrFL<MM_|NtuS{DMdHUZBJA7-7bnsFXwz@30FRsa=~lEy}opoEmZ_G@P>7u{nQ&P2<u-I_1K{P;k=Z2uON4Pl9`GA3*w$r9;tLrg&&#J#U%y6@OBgTkSUom(e}|CDJyP*^I6mzHzeN&l7YxNkimt-!m5gFo8M7sA2+E8Td(lxjF2y_FCXpP9*OC2g)I3C<x4dKW7OTZs>he5NyL{;<}D?FnlL-tgK$oBzL07fghH$c%N0c=dmZ)!JF;TkU3?ZOdj)$0Fr%vMl;%C2YsdwZ|AB63krS+z=KdTLKQj2!kpAerRr*{d%jP;!Wl>^(kqSKrYWJ3#zVVgf+F0v`HQ&8Er4SBrL$!g}$Vie0$K)JrNVuoKMq%p)vl5Y_1@1m`JHA{Qej$G-LE@fKjB?FIN2l9)zEQ`N#`rV(6ulZUerEoXS55l+?~a+n@VD<4#1a|SOW`uYGdm(mHkt$wuVt^zFD9pR>ziZ;DU%|~D*yLX24)D`!6aEO0iaoO;Dq)9q$yGjhQp2Sx+l6u0K$x~!k!P%*N!1$Qg5ao4l3pe@8tn{=RGg~mk$vF_TTCgtc`<DT#fB*m2gWA%W{qJNOv!kn?}CnV@o-#)2>icO&{Dd<iDyD<Mu{G6d{~HW%I`f8PvDre;9ywL;ZFA?2+oiCf7MLpLo5nAUt+S8xcH=@gMzflKp~I^OAxgpN<1Q1lww%D_<RmsEHwi+y0oKK&aHrRwOw{N=&(OZwJduia6nq{&0%-Ow9to$vsP!tiJi<y?umr;j)RVI;*QwX>P^k;q;KqHqTR1!;mQ!ZH@NX7tGnUpj<pgw|!=z-Ry+vc3rP2a~+(xz8}8vBkCqe-qwN~>aj6OZa{p9#=o%Q9Tk~9l0C@qlG!K(SlKXcv8UX474rryA!(@kpTua|;-|4c>fgw%QpVA}ee=|eDd07$57z`IYRh#X-_d!xsz!kl;tC%-eA?$(M!)UK5LJy}Ujxy)XXn1>l+m@LoqYMGrJ9AG9hFNAdCq878fBzS3$rryIeJ>Sqw3Fe@auew^lIHKz)XqCKh?y7+9>lid&Yrl#w#FqNYp)1qKUk`j<r<UuCr(FOrG^HftdX$RZ;t1bULltq0fd2d|=3-GQ7AGrA=t2R5cexHAWH=h3*|ZL{E=(ypeZ1zuH>sJnQg1RdHghm*UB|CMtRWa^d^LnW9i$h^`7p)gYLIjy5~WmHvuESov!<n89y)^p<MM!O|NgN7=P%4}UW2lcWhv=Yo|eTxq)DYZc5jT$deC?Roc7d>b3Zkvq$|<}(cTs^MTUTX=B?C~+m~{k+tZD;{B=?;5K6hJk?G<%DyVQMJ~N)9rq+mTi5pHm(U?83GF8+A?y1Y;SjV%!Q=Wu$Q8^6EPgI|1D)5#3)7TVCMR2)gg8ooI1!rE7;#=1<TPXj<@DrL^aPja<y6<{-9+55d;sEde`@tM-zR2Ueqq?zXx9%n)`LXVJ-r%Hyz0<Km%x4Ke@ahArA{%`Z*bAibdGPYSFAWb45IdHsM0H<DFc-)9W{hT7Es*bE9UUL-R7Op#J-^zoNctEJ>>qk!cOoa{(4?T-2erSg?1)$rwkAg0)9@iJTzYM*#|hJy4$Pj?>mpN~6FHQ%ehV$G$^LiFh#oQCpx~2#BbAUKM>vDps337VVeAB6(i&PGASr%S-mX8G4p+29C$ten9c{TgJoJkIs!LR!j_Bpt$Ugf@=;D<L`wIy0?56mpm63WaHJNxV0q5d8otBH@<y&S&xY7UN3Aa9ts__oV43e{~vf%bxgXamc7LUn_<9uyvQ(*Uou*(LxeZJVad*Tts`efBW+7uFEfx?;xS*Lo}I3u(7aJa-XW?r^V*?On}Q{HSB-Ina>itxVLu&ty&4q1<Dxt|RQ1*9UNLixHJOhh*lR`e?%E3N?asd05osWCW9Sfd>{?Q01_d!KQ%FzM;Ha2`^W!7`c#Xp>K-Z*i8;w_U1PTy-tR5rpyhirsdi|M;A@kOyGFrHcC3l@<$^@ouxRxzJKE;7SMvLzEIC-)+76gouHQe6FyvNid>Uh+UrLaqqs3v&5(HN{v5i_wo8+D@z6&lSXl4^1eGuvi1DDbOrH8I9H^ujuG`I9uBkUbbbF6oG@r#KM(-bOaResGL&X&jYwd>wK-d}82nstoYFQly`}*CxVm+i!eYaJIeA@{~<>ES%>dVpVcb*LlWGpfx$wC0c0dcw#JV4Ex1OWbW2|J@rWfS@*XQS&=Zv1i?o`N53;`ZW`L*>`)8NUjM|}1ZR713`OnXL2bc-w3cyYyS5hndj0(3$V9O!YH04tWna;cHHrjz=e$ZWSoFQ}cZv#;N@Zu|vH)W(+@Mg)tl=u)7g;C2ZV>CiXUsjxJ(Sv-Gf7H^*c$o6bl6eeWo<n}o5={$<gKU<0LP~^&oU6+?}J_<oSQb^-^$=s-e0|!@?D*1rv^A$B@H6B9%}NXn2$H6RXWkh^K$jHLxPl!><=?5dyUx<dyF^?NS0|RHP%tu%LklnuQHGzCKT%jJ_N}oOhCx0NcB@R9Oln$GYdNI`lg;x_<b;*WYe`_LDq~fk=<gp&<9Tl|BF;;#pGO0AUc3=@U=J^jjrI_uoNvst;Dt%Db@7bxpIXUkwL6+OuZW`>FZbG1*8phQl$)H*J;FHuqS+O!-RRlRbR6gRyuQ%YuwPIJ=K4NCs(rziCI&7&@xhrt`n*WzW_+WeY`BUhookyHjBZ@s-N&OB$T@{mV4uMhN)mjrw$oSo{L=K%hsfPTGHWguW)-p%ux=;X%#Y(RG{JR_M||kAC{3@G-rx*R)sB$29d@O?-{NWc=W5+<io79KM+mJR?`J<n8@oU%ap<d3J2jT2L0cie3LsBSo>yKFcPJra6K^H%P6J|i2m{&mGZ2-g*UiTx)ki}I>fF1#aM4cX~J~REDbui5%|oW^g`iykW$zy^!a`~G_>IC0g9XRZ4NM722f)UOGJVXkmt-HJ0nzxS2s~ALsjQ0$C`*p+5q3#Ijv%LgW_SFZS-_edUd`==DdvU>;3uD>vp5gB7I2V$*YhwfV7UT#<)kYRO|hV@>Ts3UbOr!{n!Tx5ct=U%s%(9_cPZz>?`i`Huv>(t6=Gl&ZWLyV&Yw)k_VinIp1oWkqUbW-to9HDwM4SH!o|#13+Qm#wNNPZp8ScjDyI~=iR?vzM2WQhy*gi&L8Vk8c_jlNPqv#mg;1?`ml<7Zn(#|qgexj9AUw|F@@o}^4juy?1nHr(%f?i7b7)b<iS$__Ab_Pz9l#{T?bi_h3+5Qqzx7l!JfDay)dEbMGsAOuG}Dq9znjp3M=Il=Pa1wEO*8pN?1QN8@2*asmzA{nkN+u`(xkYSl@k&_!v_hoePQ6r3jB+*#xn7taP%_I*j3MZu<jjrMlK*iNvvv+qP2JL}|wW794LCHS`;kfT$4D9N^nHz13Gv6t4-vFVK5M!GH!O6Z&CbKqX!Qq#%H%A(=G3;s55Ul+GwSOh$s<h>mUPrbC*DC>Y0Zk5L;Oz@B;R-izL=r)LulLsFj?8+f_t*GziUo;e9SmrK&ndCxI4sa23QXw1JQX!||FP4troT#|I;J}z&t?=LL>B3C#t#O2Rt^qG<V3(7r@gr3dm+qKpia!(hOi&-+aK$Jz!QmH2U@h0L__MqmCdNAq!<l^i#yvV|<g|Gn0`tPN?{hI&_z=8{ZE*k1jX#^gnBO{=!kxgyiBf^p&hh<6Eu|nYRnGb>I(sLWzG-JvEEG<$tUqW7*%M(U@5+T@|IxD|^0v1;YX*En_6<qQ=PBTT6<!IE6hkEIL3Ci>J$U|kO@3PKf=|3Q`h?<;4+ZJ#2BZbRAtZ3OVj+(zo_|{LBF`1<P0O>UtMc$>tZg)X8B+y~=t@<UASAGB3FKDyFIU)XT=@&<cP^_YjgDAz!C=fQ8T5{k5BhK{*_8h6eGiEXdIeWAKKkFf~ER3tqyQF{eG22>6<KqbT?u4gy3=GjBxOtBS22D&DAo1LPN)hfJ?pmD=CYVi&l$KfyUmg69@Kt!u^@KVQY&O`DcQ*&F4r0A!Vrx8`pbX0A&T-F-Bdk?S8M(6MkI4;;F_%v=UliY{0jSs}%bPT|RMG*s=fVFUv8#Gszy3(#v_jQ30l2o>GJz)<_a4KdM2?pZRl==;_A}3IMqJXcuVmqm+4OW#2Vk)&=*G4mCvk-r<my;?+haPqVIbSq*pp0lK0Y(CsnAzL_AR`@CUolbr)oGCB5SDj@3Z7Pygck==97n4`G@F^4ez&;Uj$Si^L1VuAZ-v}2IsEGLbci!EKnr$dI13%1!ANG<PRFfv@s)<V**~;Sv;~S<qqPRUB?%{2(^HOn17VQ6$~Y#fX-a53YAGOm<TgZ$of&!1cAoKMsf4n^HFiyJ>_H;-VC8N2UhNMmV?j0b-gy7?!mp>?{&F6Vo8tw)q`~fDeuuN{gXP&tX&%BFbf14;#D(xMMwND)$mpCyo9BvE6`&1+Pk0t5GY#VTM^xPSYL9-)x~i!QS-+DhEiI-mouqU>1uPXm8F3PT|*E;u_ZU;yL?O?0!&=~I2#~^OiCYnDz;op3vVO#-5ip7fhne~q&?C<@}#&TKyPX&B>5^VVuQhRuo24!mANgZv)5G7MV527>2C5q2FFsi(eg^ih($z(cgjWGw^<QnqKss~AAE(CAbOu$K3!i(y6*}VON3~_6T&C+!fljr9yALU9b&Ye1=w!XGd2)sfNf5X1}uFA4P6p|*<MFO`5QF~$7Y9gBXfVhvoZquwdIT;YU4!=bi&Z!h}`-rjPPxiv>BXT!;oD~3je9PY8KcP$U7g?hLkjTsMY;)WW{M;o5puWrp2k^iRDrOuZDoCBuwy5K#H!jQwT9nFF6YZO_s~Sf6I+ev3+o{^2#)NWF!5N!QQGgvwt@E6+R#TH&D{bbVbQ7<bmUnj9%o308(yO?D#SLe1*jsWCPNmgbwg7*5!vE;c3#jrVWz#GGEwTV!5a4a?Q@q9T-9P<|Fdd7d0kwi5%{8G?3$68(JqOi07rfB(cl*Tx=xH>)DsWf>P_>acC2Be7Q;8HYX=p5F#|)Ys8%Ivt{z;cR+I2fogTUEWVO=%l~s%QSlgda#ybqUu<&;x9jUw0Jg!*Gz5T$82u^M<i`BY?n&7B0fEnyfmAy0AS*p9dCQ=DPqBi%pQVCGurkfCJ?zVC@ody6qd!cg6!qoJk$VcEi&brF*$fhy#RD#S*cW2-gygw?W%r{JAYS30ZkT4uXLpMaJp7)XRe0BPvGTe@r2D#Pr|MP^P|Nd+fZn*wXz4>XDm>gzlEH-^%VnoY*h}^r#CD&7IJVO|gTZc^Q|Bt)*|*5ybRaKpF=)g~&mCMq{>P<6XIVlPr1hp~M6QX|r~bq&)9t6Zy&-mJxjxPdtM}&{oW(YTeKMjZ3K|%;C$~AcKSdlFQ?=v9N8{av26Yv%jK8XgB(JP!>up=vFsGrp`+`X?`#rQ|_kh!$(U||nUS8y*G>whu=aWx2kAB5;bD|U{>|sCRppgbzT}jn0lCvPmhC*R>u{c9Dms>l-*)>e045FMkQRa3773E5YE>{bRO(gH>#1aDYT>)XShEP1=-9)V>=G6y_#m)%!eRIu>he+Cym@UORGV<7HuPfUMqCH=Ws$IQI32f2)#?n?X=<WlQ*_v#<c;tX^_OlWrrqnyHr%9y<hJ*xsW^8K)fD6?}KKQ)@+j<fTN|NCld2_mpL3CS&KWq7eX4j18y?PH(ZQ_y{%0fqxf?L;0a0BWw`rK?7XBr{<mAF2}P1#lkEqCSwa_oTO6gUWW3M?D{9GM`3_XEGTIH$oo#))_zd`R1En_{cop}v8n$CX?RZPzm))ZmxUP`+---mz{PI2Yn8;8}NrUj<)aa+v5+Z(jzo)He#p@>>`TX&R2}<>R*q5EZ+93}<w}KEdt0u^bbK!ganfHqC9<TsGmDwF)=*LLKDE&f}aM^#8c%r4(PgW~2L_#Ntb22uKs($zId*>HN_8f(L5O{*%hw=l!MVD*DYbn}Kwf1|lJK?Grg@)2nn}Jf49iD50G$i@u>y-5oAdGR+)5J&!eO9V4S1tw3$9Wybli<51N+l@?JBXFAQZQyPN`Vf^>`MadEY7+%&aDyKX0Dk_WDmpUm#<&nty-Mr*!;61{0z8M?U({)P7<{%57WCWcKeiV(bl=jJa4XDnLQNCVxu+7Yk_p4#$Iw36R&HzFOe+sqvEYeAtsV1{-L%#*oItJmMm{pVx-Uuf#{_ku3Coj)u`lyy`NZy0e_I*V8oC~gsDHPIDGX-K;xL-q{%p=1o8^R-<I?L@)#u<hA7*f=Q&LV3}UWIl00m5K+9-(kQsFRl~-9VuA@!gBY{Qmtwdl-|YA&yS^<^UJ)Paj|A)SR0fMz+XWaS<^uz_7_8T;5*k6P1gK<|==U!F)sn)3>%xO=mSR8Q%xhcwZIMez_BWwPjlyQEho}#!g&3<kA!P6aWA';by=62206
@lru_cache(1)
def jg():
 from lzma import FORMAT_RAW,FILTER_LZMA2,decompress;from base64 import b85decode;ef=decompress(b85decode(jq),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2)]);a8(len(ef)==(3*by+7)//8,'e9');c1=[];_c={};_o=c1.extend
 for _i in range(0,len(ef)-2,3):
  _k=ef[_i:_i+3];_v=_c.get(_k)
  if _v is None:_x=int.from_bytes(_k,'little');_v=tuple((_x>>(3*_j))&7 for _j in range(8));_c[_k]=_v
  _o(_v)
 c1=c1[:by];b2={};e=0
 def eb(M):
  nonlocal e;a8(e<by,'e2');c=c1[e];e+=1;a8(c in(0,4,5),'e7')
  if not c:return 0
  a8(M%2==0,'e8');return(c,eb(M//2),eb(M//2))
 for a in range(-7*GRID,22*GRID):
  v,k=fn(a);e3=[];fp=[(d,1,0,0)for d in range(k-1,v-1,-1)]
  while fp:
   d,n,au,aH=fp.pop();a8(e<by,'e2');c=c1[e];e+=1;a8(c in(0,1,2,4,5),'e6');M=hU//(n*n)
   if c==1:
    a8(n<64,'e20')
    for b in(1,-1):
     for h in(1,-1):fp.append((d,n*2,au*2+b,aH*2+h))
   elif c==2:a8(n<64,'e20');e3.append((d,n,au,aH,M//4,2,0))
   elif c:a8(M%2==0,'e8');e3.append((d,n,au,aH,M,c,(c,eb(M//2),eb(M//2))))
   else:e3.append((d,n,au,aH,M,0,0))
  b2[a]=e3
 a8(e==by,'e1');return b2
def jr(p,m,h):
 o,l=fn(h)
 if l<=o:return[0]*9
 w=jP([m(t,h<0)for t in range(h-1,h+3)],h,l-1,l-o,m.cache);b=[0]*9
 def k(j,i,a):
  if not i:c=cZ(j);b[0]+=c[0]*a;b[1]+=c[1]*a;b[2]+=c[2]*a;b[3]+=c[3]*a;b[4]+=c[4]*a;b[5]+=c[5]*a;b[6]+=c[6]*a;b[7]+=c[7]*a;b[8]+=c[8]*a;return
  r,v=ka(j,i[0]-4);k(r,i[1],a//2);k(v,i[2],a//2)
 for u,x,s,q,a,n,i in jg()[h]:
  j=k9(p,h,u,w,x,s,q)
  if n==2:d,e,g,f=[cZ(y)for y in jp(j)];b[0]+=(d[0]+e[0]+g[0]+f[0])*a;b[1]+=(d[1]+e[1]+g[1]+f[1])*a;b[2]+=(d[2]+e[2]+g[2]+f[2])*a;b[3]+=(d[3]+e[3]+g[3]+f[3])*a;b[4]+=(d[4]+e[4]+g[4]+f[4])*a;b[5]+=(d[5]+e[5]+g[5]+f[5])*a;b[6]+=(d[6]+e[6]+g[6]+f[6])*a;b[7]+=(d[7]+e[7]+g[7]+f[7])*a;b[8]+=(d[8]+e[8]+g[8]+f[8])*a
  elif n:k(j,i,a)
  else:c=cZ(j);b[0]+=c[0]*a;b[1]+=c[1]*a;b[2]+=c[2]*a;b[3]+=c[3]*a;b[4]+=c[4]*a;b[5]+=c[5]*a;b[6]+=c[6]*a;b[7]+=c[7]*a;b[8]+=c[8]*a
 return b
eQ=597
@ic
def fn(a):
 v,k=hj(a);b=k;c=v
 for d in range(v,k):
  t=max(0,abs(292893*(a+d+1)-709920*GRID)-293893);f=1707106*max(0,abs(a-d)-1)
  if t*t+f*f<=(20000*eQ*GRID)**2:
   if d<b:b=d
   c=d+1
 return(b,c)if b<c else(v,v)
def jh():a8(480<=eQ<=597,'e23');return R(57421*(expneg(eQ*eQ*E//20000)+2),100000*E)
def closure_lb(a0=None):
 def sup(a,len=len):
  lo=0;hi=len(a)
  while lo<hi and not a[lo]:lo+=1
  while hi>lo and not a[hi-1]:hi-=1
  return lo,hi
 from operator import mul
 if a0 is None:a0=state(Path(__file__).with_name('witness.b85').read_bytes())
 for j in a0.values():
  if min(j[0])<0 or min(j[1])<0 or min(j[2])<0:raise ValueError('neg')
 i=GRID;g=1<<30;J=ROOT;I=ROOT+1;ew=PI+4;eP=GAM-4;eO=GAM+4;dI=-T.numerator;cc=T.denominator;a8=E*g;a=range;o=(0,1);d=lambda C,P:-(-C//P);a5=(2*E-I)*dI//(2*cc);Y=d((2*E-J)*dI,2*cc);dG=d(2*E-J,2);dH=(2*E-I)//2;eX=d(2*E+I,2);ey=(T.numerator*E)//cc;ex=d(T.numerator*E,cc);cY=lambda a2,expneg=lru_cache(None)(expneg),E=E,max=max:0 if a2>=32*E else max(0,expneg(a2)-16);fb=lambda a2,expneg=cY.__defaults__[0],E=E,min=min:E if a2<=0 else(expneg(32*E)+16 if a2>=32*E else min(E,expneg(a2)+16));c0=lambda C,P,r,aP:(C+4*P+r,4*P+2*r,2*P+4*r,P+4*r+aP);z=lambda fs,a3,j=0:[[j]*a3 for _ in a(fs)]
 def dZ(C,P,r,aP):el=C+P;b6=P+r;y=r+aP;cs=el+b6;j=b6+y;a3=cs+j;return(8*C,4*el,2*cs,a3),(a3,2*j,4*y,8*aP)
 def B(e):
  C,P,r,aP=e[0],e[1],e[2],e[3];el=C+P;b6=P+r;y=r+aP;cs=el+b6;j=b6+y;a3=cs+j;em00=8*C;em01=4*el;em02=2*cs;em03=a3;ep00=a3;ep01=2*j;ep02=4*y;ep03=8*aP
  C,P,r,aP=e[4],e[5],e[6],e[7];el=C+P;b6=P+r;y=r+aP;cs=el+b6;j=b6+y;a3=cs+j;em10=8*C;em11=4*el;em12=2*cs;em13=a3;ep10=a3;ep11=2*j;ep12=4*y;ep13=8*aP
  C,P,r,aP=e[8],e[9],e[10],e[11];el=C+P;b6=P+r;y=r+aP;cs=el+b6;j=b6+y;a3=cs+j;em20=8*C;em21=4*el;em22=2*cs;em23=a3;ep20=a3;ep21=2*j;ep22=4*y;ep23=8*aP
  C,P,r,aP=e[12],e[13],e[14],e[15];el=C+P;b6=P+r;y=r+aP;cs=el+b6;j=b6+y;a3=cs+j;em30=8*C;em31=4*el;em32=2*cs;em33=a3;ep30=a3;ep31=2*j;ep32=4*y;ep33=8*aP
  C,P,q,aP=em00,em10,em20,em30;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;emq0_0=8*C;emq0_4=4*el;emq0_8=2*cs;emq0_12=a3;emq1_0=a3;emq1_4=2*j;emq1_8=4*y;emq1_12=8*aP
  C,P,q,aP=em01,em11,em21,em31;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;emq0_1=8*C;emq0_5=4*el;emq0_9=2*cs;emq0_13=a3;emq1_1=a3;emq1_5=2*j;emq1_9=4*y;emq1_13=8*aP
  C,P,q,aP=em02,em12,em22,em32;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;emq0_2=8*C;emq0_6=4*el;emq0_10=2*cs;emq0_14=a3;emq1_2=a3;emq1_6=2*j;emq1_10=4*y;emq1_14=8*aP
  C,P,q,aP=em03,em13,em23,em33;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;emq0_3=8*C;emq0_7=4*el;emq0_11=2*cs;emq0_15=a3;emq1_3=a3;emq1_7=2*j;emq1_11=4*y;emq1_15=8*aP
  C,P,q,aP=ep00,ep10,ep20,ep30;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;epq0_0=8*C;epq0_4=4*el;epq0_8=2*cs;epq0_12=a3;epq1_0=a3;epq1_4=2*j;epq1_8=4*y;epq1_12=8*aP
  C,P,q,aP=ep01,ep11,ep21,ep31;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;epq0_1=8*C;epq0_5=4*el;epq0_9=2*cs;epq0_13=a3;epq1_1=a3;epq1_5=2*j;epq1_9=4*y;epq1_13=8*aP
  C,P,q,aP=ep02,ep12,ep22,ep32;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;epq0_2=8*C;epq0_6=4*el;epq0_10=2*cs;epq0_14=a3;epq1_2=a3;epq1_6=2*j;epq1_10=4*y;epq1_14=8*aP
  C,P,q,aP=ep03,ep13,ep23,ep33;el=C+P;b6=P+q;y=q+aP;cs=el+b6;j=b6+y;a3=cs+j;epq0_3=8*C;epq0_7=4*el;epq0_11=2*cs;epq0_15=a3;epq1_3=a3;epq1_7=2*j;epq1_11=4*y;epq1_15=8*aP
  return (emq0_0,emq0_1,emq0_2,emq0_3,emq0_4,emq0_5,emq0_6,emq0_7,emq0_8,emq0_9,emq0_10,emq0_11,emq0_12,emq0_13,emq0_14,emq0_15),(epq0_0,epq0_1,epq0_2,epq0_3,epq0_4,epq0_5,epq0_6,epq0_7,epq0_8,epq0_9,epq0_10,epq0_11,epq0_12,epq0_13,epq0_14,epq0_15),(emq1_0,emq1_1,emq1_2,emq1_3,emq1_4,emq1_5,emq1_6,emq1_7,emq1_8,emq1_9,emq1_10,emq1_11,emq1_12,emq1_13,emq1_14,emq1_15),(epq1_0,epq1_1,epq1_2,epq1_3,epq1_4,epq1_5,epq1_6,epq1_7,epq1_8,epq1_9,epq1_10,epq1_11,epq1_12,epq1_13,epq1_14,epq1_15)
 def aj1(a3,d4,g=g):
  d=b=None
  for a2,e in zip(a3,d4):
   if a2>0 and(b is None or e*b<d*a2):d,b=e,a2
  if b is None:return 0
  return g if d>=b else(d<<30)//b
 def aj(a3,d4,g=g):
  d=b=c=a=None;h=0
  for a2,e in zip(a3,d4):
   if a2>0:
    if b is None or e*b<d*a2:d,b=e,a2
    if e and(a is None or e*a>c*a2):c,a=e,a2
   elif e>0:h=1
  if b is None:return 0,g
  return(g if d>=b else(d<<30)//b),(g if h or(a is not None and c>=a)else-(-(c<<30)//a)if a is not None else 0)
 _bUc={}
 def bU(f,b,cO=1,cW=1,a0=a0,c0=c0,len=len):
  _k=(f,b);_r=_bUc.get(_k)
  if _r is not None:return _r
  aM=[];a7=[]
  for f9 in(-1,0,1,2):
   j=a0.get((f+f9,cO))
   if j is None:aM.append((0,0,0,0));a7.append((0,0,0,0))
   else:
    aF,f3=j[0],j[cW];dN=len(aF)
    if 0<=b and b+3<dN:aM.append(c0(aF[b],aF[b+1],aF[b+2],aF[b+3]));a7.append(c0(f3[b],f3[b+1],f3[b+2],f3[b+3]))
    else:aM.append(c0(*(aF[b+bX+1]if 0<=b+bX+1<dN else 0 for bX in(-1,0,1,2))));a7.append(c0(*(f3[b+bX+1]if 0<=b+bX+1<dN else 0 for bX in(-1,0,1,2))))
  f6=[c0(aM[0][r],aM[1][r],aM[2][r],aM[3][r])for r in(0,1,2,3)];f5=[c0(a7[0][r],a7[1][r],a7[2][r],a7[3][r])for r in(0,1,2,3)]
  ao=tuple(f6[r][y]for y in(0,1,2,3)for r in(0,1,2,3));ak=tuple(f5[r][y]for y in(0,1,2,3)for r in(0,1,2,3))
  _bUc[_k]=(ao,ak);return ao,ak
 X=lambda C,min=min:list(map(min,C[:-1],C[1:]));c5=lambda C,max=max:list(map(max,C[:-1],C[1:]))
 def G(r,h,S,cp,a=a,g=g):
  get=r.get;key=(h,S);a3=get(key)
  if a3 is not None:return a3
  a3=g
  for e in a(h,S):
   j=get(e)
   if j is None:j=cp(e);r[e]=j
   if j<a3:
    a3=j
    if not a3:break
  r[key]=a3;return a3
 def aH(ar,bd,cf,bS,b3,bo,h,O,bz,sumprod=sumprod,mul=mul):return sumprod(ar[O:bz],map(mul,bd[h+cf+O:h+cf+bz],bS[b3-h-bo+O:b3-h-bo+bz]))if bz>O else 0
 bs=lambda ar,bd,bS,b3,h,O,bz,sumprod=sumprod,mul=mul:sumprod(ar[O:bz],map(mul,bd[h+O:h+bz],bS[b3-h+O:b3-h+bz]))if bz>O else 0;cm=lambda ar,bd,bS,b3,bo,h,O,bz,sumprod=sumprod,mul=mul:sumprod(ar[O:bz],map(mul,bd[h+O:h+bz],bS[b3-h-bo+O:b3-h-bo+bz]))if bz>O else 0;Z=lambda cN,o=o:[a2 for a2 in cN for _ in o];a9=16*i;c=8*i;p=4*i;q=2*i;dc=d(7*i,4);dm=4*i;aV=dc*8;du=dm*8;aU=z(aV,du);bk=z(aV,du,g);bm=z(a9,2*a9);ez=g//3200
 for f in a(-dc,0):
  for b in a(dm):
   ao,ak=bU(f,b);aL,aJ=B(ao),B(ak)
   for D in o:
    for F in o:
     b2,av=B(aL[D*2+F]),B(aJ[D*2+F])
     if b<4*i:
      for L in o:
       for M in o:
        cd,co=B(b2[L*2+M]),B(av[L*2+M])
        for aC in o:
         u=8*f+4*D+2*L+aC+aV
         for aD in o:
          v=8*b+4*F+2*M+aD;an,b0=aj(cd[aC*2+aD],co[aC*2+aD]);aU[u][v]=an;bk[u][v]=b0
          if f>=-i and b<2*i:
           bQ=2*(u-aV+c);bR=2*v
           if b0-an>ez:
            es,eu=B(cd[aC*2+aD]),B(co[aC*2+aD])
            for ct in o:
             for cU in o:bm[bQ+ct][bR+cU]=aj1(es[ct*2+cU],eu[ct*2+cU])
           else:bm[bQ][bR]=bm[bQ][bR+1]=bm[bQ+1][bR]=bm[bQ+1][bR+1]=an
     else:
      for L in o:
       u=8*f+4*D+2*L+aV
       for M in o:v=8*b+4*F+2*M;an,b0=aj(b2[L*2+M],av[L*2+M]);aU[u][v]=aU[u][v+1]=aU[u+1][v]=aU[u+1][v+1]=an;bk[u][v]=bk[u][v+1]=bk[u+1][v]=bk[u+1][v+1]=b0
 de=6*i;dn=12*i;dt=de*4;eS=dn*4;az=z(dt,eS);dq=z(288,480)
 for f in a(de):
  for b in a(dn):
   if abs(f-b)>8*i:continue
   ao,ak=bU(f,b)
   if b<8*i and f<6*i:
    aL,aJ=B(ao),B(ak)
    for D in o:
     for F in o:
      b2,av=B(aL[D*2+F]),B(aJ[D*2+F])
      for L in o:
       u=4*f+2*D+L
       for M in o:
        v=4*b+2*F+M
        if f<36 and b<5*i:
         cd,co=B(b2[L*2+M]),B(av[L*2+M]);d2=g
         for aC in o:
          for aD in o:
           cu=aj1(cd[aC*2+aD],co[aC*2+aD]);dq[2*u+aC][2*v+aD]=cu
           if cu<d2:d2=cu
         az[u][v]=d2
        else:az[u][v]=aj1(b2[L*2+M],av[L*2+M])
   elif f<5*i and b<12*i:
    aL,aJ=B(ao),B(ak)
    for D in o:
     for F in o:an=aj1(aL[D*2+F],aJ[D*2+F]);u=4*f+2*D;v=4*b+2*F;az[u][v]=az[u][v+1]=az[u+1][v]=az[u+1][v+1]=an
   else:
    an=aj1(ao,ak)
    if an:
     for aY in a(4):
      cN=az[4*f+aY]
      for aI in a(4):cN[4*b+aI]=an
 V=6*c;al=6*c;bi=V//2;bj=8*c;eH=4*a9;cC=[(2*eP*sum(cY(d((4*l+a3)**2*E,2*bj*bj))for a3 in a(1,5)))//(bj*E)for l in a(2*V)];W=[cC[2*l]+cC[2*l+1]for l in a(V)];eC=[d(2*eO*sum(fb(((8*l+a3)**2*E)//(2*bj*bj))for a3 in a(8)),bj*E)for l in a(V)];bO=[W[2*l]+W[2*l+1]for l in a(bi)];bN=[bO[2*l]+bO[2*l+1]for l in a(bi//2)];aS=4*c;cB=6*aS;eD=10*aS;eG=10*aS;db=128*ew*c*c
 def dP(aO):
  b7=[]
  for cQ in a(-cB,eD):eh=cQ+aO;fj=ey+((dG if cQ<0 else dH)*cQ)//(2*aS);fi=ex+d((dH if eh<0 else dG)*eh,2*aS);ej=max(abs(fj),abs(fi));b7.append(cY(d(ej*ej,2*E)))
  return b7
 dQ=lambda fo:[cY(d(((eX*(aP+fo)+2*aS-1)//(2*aS))**2,2*E))for aP in a(eG)];bv=dP(2);eI=dP(3);bH=dQ(1);eJ=dQ(2)
 bHm=bH[::-1]+bH[1:];eJm=eJ[::-1]+eJ[1:];eO=len(bH)-1
 @lru_cache(None)
 def e6(Q,R,aO,by=4):
  bp=4*Q+by*R+cB;b8=by*R-4*Q+eO
  if aO==1:
   a=bv[bp:bp+7];c=bHm[b8-3:b8+4]
   if by==4:return(a[0]*c[3]+a[1]*(c[2]+c[4])+a[2]*(c[1]+c[3]+c[5])+a[3]*(c[0]+c[2]+c[4]+c[6])+a[4]*(c[1]+c[3]+c[5])+a[5]*(c[2]+c[4])+a[6]*c[3])//db
   return(a[0]*c[3]+a[1]*(c[4]+c[2])+a[2]*(c[3]+c[1])+a[3]*(c[2]+c[0])+a[4]*c[1])//db
  a=eI[bp:bp+10];c=eJm[b8-6:b8+4]
  if by==4:return(2*(a[0]*c[6]+a[1]*c[7]+a[2]*(c[8]+c[4])+a[3]*(c[9]+c[5])+a[4]*(c[6]+c[2])+a[5]*(c[7]+c[3])+a[6]*(c[4]+c[0])+a[7]*(c[5]+c[1])+a[8]*c[2]+a[9]*c[3]))//db
  return(2*(a[0]*c[6]+a[1]*c[7]+a[2]*c[4]+a[3]*c[5]+a[4]*c[2]+a[5]*c[3]+a[6]*c[0]+a[7]*c[1]))//db
 def eZ(bP,aG):bp=2*bP+2*aG+cB;b8=2*aG-2*bP;return((bv[bp]+bv[bp+2])*bH[abs(b8)]+bv[bp+1]*(bH[abs(b8+1)]+bH[abs(b8-1)]))//db
 k=7*c//2;U=aV;c7=z(k,U);aR=z(k,U)
 for b in a(U):
  a6=X(aU[b]);ax=a6[::-1];ay=len(a6);K=c5([0]*V+bk[b]+[g]*V);bw=K[::-1];bC=len(K);R=b-U;x=(I*R)//c+a5;w=d(J*(R+1),c)+Y;ck={};dK={};lo,hi=sup(a6);klo,khi=sup(K);fe=lambda e,a6=a6,ax=ax,ay=ay,lo=lo,hi=hi:bs(W,a6,ax,ay,e,max(0,lo-e,e-hi),min(V,e,hi-e,e-lo))//a8 if e>0 else 0
  ph=pS=None;pv=pd=0
  for f in a(k):
   Q=f-k;s=x+(-(Q+1)*E)//(2*c);A=w-(Q*E//(2*c))
   if A<=0:continue
   h=(s*c)//E;S=-(-A*c//E)
   if h==ph and S==pS:
    if s>0:c7[f][b]=pv
    aR[f][b]=pd;continue
   ph,pS=h,S
   if s>0:pv=G(ck,h,S,fe);c7[f][b]=pv
   d3=0
   for e in a(h,S):
    j=dK.get(e)
    if j is None:ai=min(V,e+1);j=min(g,d(aH(eC,K,V,bw,bC,V,e,max(0,klo-e-V,e+V-khi),min(ai,khi-e-V,e+V-klo)),a8))if ai>0 else 0;dK[e]=j
    if j>d3:d3=j
   pd=d3;aR[f][b]=d3
 aA=k//2;bu=U//2;bI=[[max(aR[2*f][2*b],aR[2*f][2*b+1],aR[2*f+1][2*b],aR[2*f+1][2*b+1])for b in a(bu)]for f in a(aA)];dh={};di={};cD={};dp=[X(bm[y]+Z(aU[(y>>1)+aV-c][2*c:]))for y in a(a9)];eR=[b4[::-1]for b4 in dp];dps=[]
 for b4 in dp:lo,hi=sup(b4);dps.append((lo,hi))
 dpc=[(lambda a6,ax,ay,lo,hi:lambda e:bs(cC,a6,ax,ay,e,max(0,lo-e,e-hi),min(eH,e,hi-e,e-lo))//a8 if e>0 else 0)(dp[t],eR[t],len(dp[t]),dps[t][0],dps[t][1])for t in a(a9)]
 for f in a(U):
  Q=f-U;dT=f>=U-c;d0=f>>1;aE,a4={},{}
  for b in a(k):
   R=b-k
   if dT and b>=k-5*c//2:
    for aI in o:
     aG=2*R+aI;b5=0
     for aY in o:
      bP=2*Q+aY;dX=2*(f-U+c)+aY;s=(I*bP)//a9+(-(aG+1)*E)//(2*a9)+a5
      if s<=0:continue
      A=-(-J*(bP+1)//a9)-(aG*E//(2*a9))+Y;d5=G(a4 if aY else aE,(s*a9)//E,-(-A*a9//E),dpc[dX])
      if d5:b5+=eZ(bP,aG)*d5
     if b5:dh[(f,2*b+aI)]=b5
   else:
    j=c7[b][f]
    if not j:continue
    b4=e6(Q,R,1)
    if dT:di[(f,b)]=b4*j
    else:l=(d0,b);cD[l]=cD.get(l,0)+b4*j
 cw=dt;ds=2*cw;do=144;aT=z(k,ds)
 _e3c={}
 def e3(a6,x,w,aE,a4=None):
  ax=a6[::-1];ay=len(a6);_c=_e3c.get(tuple(a6))
  if _c is None:e1={};lo,hi=sup(a6);_e3c[tuple(a6)]=(e1,lo,hi)
  else:e1,lo,hi=_c
  cp=lambda e:bs(W,a6,ax,ay,e,max(0,lo-e,e-hi),min(al,e,hi-e,e-lo))//a8 if e>0 else 0;ph=pS=None;pv=0
  for ah in a(k):
   m=ah-k;s=x+(-(m+1)*E)//(2*c)
   if s>0:
    h=(s*c)//E;S=-(-(w-(m*E//(2*c)))*c//E)
    if h!=ph or S!=pS:ph,pS=h,S;pv=G(e1,h,S,cp)
    aT[ah][aE]=pv
    if a4 is not None:aT[ah][a4]=pv
 for b in a(cw):
  if b<do:
   for aP in o:bt=2*b+aP;e3(X(dq[bt]+Z(az[bt>>1][240:])),(J*bt)//c+a5,d(I*(bt+1),c)+Y,bt)
  else:e3(X(Z(az[b])),(J*b)//p+a5,d(I*(b+1),p)+Y,2*b,2*b+1)
 be={}
 for(aw,aG),ag in dh.items():Q=aw-U;R=aG-2*k;be.setdefault(aG>>1,[]).append(((I*R)//a9+(-(Q+1)*E)//(2*c)+a5,d(J*(R+1),a9)+d(-Q*E,2*c)+Y,ag))
 for(aw,m),ag in di.items():Q=aw-U;R=m-k;be.setdefault(m,[]).append(((I*R)//c+(-(Q+1)*E)//(2*c)+a5,d(J*(R+1),c)+d(-Q*E,2*c)+Y,ag))
 for(d0,m),ag in cD.items():Q=d0-bu;R=m-k;be.setdefault(m,[]).append(((I*R)//c+(-(Q+1)*E)//(2*p)+a5,d(J*(R+1),c)+d(-Q*E,2*p)+Y,ag))
 bn=aA//2;c6=bu//2;eQ=[[max(bI[2*f][2*b],bI[2*f][2*b+1],bI[2*f+1][2*b],bI[2*f+1][2*b+1])for b in a(c6)]for f in a(bn)];aW=15*i;c8=len(bN);aa=c8+aW+32;dw=aa+c6;cb=(sum(bN)*g)//E
 def ce(ac):ee=[g-a2 for a2 in c5(ac)];return ee,ee[::-1]
 dD=z(bn,aW)
 for n in a(aW):
  h=n-aW;fr=(h*E//(2*q)-Y)*q//J-1;cH=max(0,-fr-c6);ai=[0]*(aa-cH)+([g]*cH if cH else[])+(eQ[h+bn]if h>=-bn else[g]*c6);H=ce(ai+[g]*(6*q+aa));x=(I*h)//q+a5;w=d(J*(h+1),q)+Y;aE={};H0,H1=H;lh=len(H0);ph=pS=None;pv=0
  for bg in a(bn):
   bT=bg-bn;ab=x+(-(bT+1)*E)//(2*q);au=w-(bT*E//(2*q))
   if au<=-9*E:dD[bg][n]=cb;continue
   h2=(ab*q)//E;S2=-(-au*q//E)
   if h2!=ph or S2!=pS:ph,pS=h2,S2;pv=G(aE,h2,S2,lambda ad,H0=H0,H1=H1,lh=lh:sumprod(bN,map(mul,H0[ad+dw:ad+dw+c8],H1[lh-ad-dw:lh-ad-dw+c8]))//a8)
   dD[bg][n]=pv
 cx=V+8;eU=aW*4;ca=cx+eU;bM=aW*2;cy=[Z(dD[f>>1])for f in a(aA)];aB=bi+bM+32;dx=aB+bu;bb=6*i
 for n in a(-264,bb):
  h=n-bb;ai=[0]*aB+(bI[h+aA]if h>=-aA else[g]*bu);bq=ce(ai+[g]*(6*p+aB));x=(I*h)//p+a5;w=d(J*(h+1),p)+Y;aE={};H0,H1=bq;lh=len(H0);ph=pS=None;pv=0
  for bg in a(aA-3*p,aA):
   bT=bg-aA;ab=x+(-(bT+1)*E)//(2*p);au=w-(bT*E//(2*p));h2=(ab*p)//E;S2=-(-au*p//E)
   if h2!=ph or S2!=pS:ph,pS=h2,S2;pv=G(aE,h2,S2,lambda ad,H0=H0,H1=H1,lh=lh:sumprod(bO,map(mul,H0[ad+dx:ad+dx+bi],H1[lh-ad-dx:lh-ad-dx+bi]))//a8)
   j=pv
   if j>cy[bg][bM-bb+n]:cy[bg][bM-bb+n]=j
 dd=48;dR=[(ah,(-(ah-k+1)*E)//(2*c),d(-(ah-k)*E,2*c))for ah in a(dd,k)]
 _dzc={}
 def DZ(R0,wt):
  r=z(k,k)
  for t in R0:
   _c=_dzc.get(t)
   if _c is None:cq=any(aT[t]);dL=c7[t];aZ=any(dL);K=X(aT[t])if cq else None;bW=X(dL)if aZ else None;klo,khi=sup(K)if cq else(0,0);blo,bhi=sup(bW)if aZ else(0,0);_dzc[t]=(cq,K,aZ,bW,klo,khi,blo,bhi)
   else:cq,K,aZ,bW,klo,khi,blo,bhi=_c
   if not cq and not aZ:continue
   wv=wt(t)
   if type(wv) is tuple:aN,alo,ahi=wv
   else:aN=wv;alo,ahi=sup(aN)
   aq=aN[::-1];ap=len(aN);aqlo=ap-ahi;aqhi=ap-alo
   if aZ:cX=bW[::-1];cE=len(bW)
   dl=t-k;x=(I*dl)//c+a5;w=d(J*(dl+1),c)+Y;cg={};ck={};e4=lambda e,K=K,aq=aq,ap=ap,aqlo=aqlo,aqhi=aqhi,klo=klo if cq else 0,khi=khi if cq else 0:0 if(O:=max(0,-e,e+1,aqlo-ap+e+ca,klo-e))>=(bz:=min(al,aqhi-ap+e+ca,khi-e))else cm(W,K,aq,ap,ca,e,O,bz)//a8;e2=lambda e,bW=bW if aZ else None,cX=cX if aZ else None,cE=cE if aZ else 0,aN=aN,aq=aq,ap=ap,aqlo=aqlo,aqhi=aqhi,alo=alo,ahi=ahi,blo=blo if aZ else 0,bhi=bhi if aZ else 0:0 if(am:=min(al,-(e+1)))<=0 else(aH(W,bW,U,aq,ap,ca,e,max(0,blo-e-U,aqlo-ap+e+ca),min(am,bhi-e-U,aqhi-ap+e+ca))+aH(W,aN,ca,cX,cE,U,e,max(0,alo-e-ca,e+U-bhi),min(am,ahi-e-ca,e+U-blo)))//a8
   ph=pS=None;pv=pw=0;pwv=0
   for ah,bB,bA in dR:
    s=x+bB;A=w+bA;h=(s*c)//E;S=-(-A*c//E)
    if h!=ph or S!=pS:ph,pS=h,S;pv=G(cg,h,S,e4)if cq else 0;pwv=0
    if A<0 and aZ and not pwv:pw=G(ck,h,S,e2);pwv=1
    r[ah][t]=pv+(pw if A<0 and aZ else 0)
  return r
 dz=DZ(a(k),lambda t:X([cb]*cx+Z(cy[t>>1])));cT=0
 def f0(bx):
  for aw in a(cw):
   if aw<do:
    for aY in o:
     b9=2*aw+aY;b1=bx[b9]
     if b1:yield b9,1,b1
   else:
    b1=min(bx[2*aw],bx[2*aw+1])
    if b1:yield 2*aw,2,b1
 def dY(items,dV):
  if not any(dV):return 0
  ch=X(dV);cL=ch[::-1];cF=len(ch);a4={};lo,hi=sup(ch)
  def cZ(e):am=min(al,-(e+1));return aH(W,ch,k,cL,cF,k,e,max(0,lo-e-k,e+k-hi),min(am,hi-e-k,e+k-lo))//a8 if am>0 else 0
  ph=pS=None;pv=0;b5=0;_f0c={}
  for d1 in items:
   if d1[0]==0:
    _,bx,cV,by=d1;e8=c if by==4 else a9;x=(I*cV)//e8+a5;w=d(J*(cV+1),e8)+Y
    _fl=_f0c.get(id(bx))
    if _fl is None:_fl=list(f0(bx));_f0c[id(bx)]=_fl
    for b9,aO,b1 in _fl:
     b4=e6(b9,cV,aO,by)
     if b4:
      A=w-(b9*E//(2*c))
      if A<0:
       h=((x+(-(b9+aO)*E)//(2*c))*c)//E;S=-(-A*c//E)
       if h!=ph or S!=pS:ph,pS=h,S;pv=G(a4,h,S,cZ)
       b5+=((b4*b1)//g)*pv
   else:
    _,s,A,ag=d1
    if A<0:
     h=(s*c)//E;S=-(-A*c//E)
     if h!=ph or S!=pS:ph,pS=h,S;pv=G(a4,h,S,cZ)
     b5+=(ag//g)*pv
  return b5
 for aK in a(dd,k):
  m=aK-k;ec=[(0,aT[aK],2*m+aI,2)for aI in o]if aK>=k-2*c else[(0,aT[aK],m,4)]
  if aK in be:ec+=[(1,s,A,ag)for s,A,ag in be[aK]]
  cT+=dY(ec,dz[aK])
 E6=[]
 for _i,m in enumerate(a(dd-k,0)):E6.append([E6[_j][_i]if _j<_i else e6(m,l,1)for _j,l in enumerate(a(dd-k,0))])
 def S(A,B):
  BT=[list(c)for c in zip(*[r[dd:k]for r in B[dd:k]])]
  return sum(sumprod(E6[i],map(mul,A[dd+i][dd:k],BT[i]))for i in a(k-dd))
 cU=S(dz,dz);Qt=DZ(a(dd,k),lambda t:([0]*(ca-k)+dz[t],ca-k,ca));c4=S(Qt,Qt);T2=DZ(a(dd,k),lambda t:([0]*(ca-k)+Qt[t],ca-k,ca));return 3*cU//g,9*cT,6*c4//g,15*S(Qt,T2)//(2*g),9*S(T2,T2)//g
def finish(V,fH=None):
 a8(len(V)==9 and all(type(e)is int for e in V),'e17');u=hU*kB*8*GRID**2
 def d(e):return R(e*E,u*(PI-2 if e>=0 else PI+2))
 def c(e,h=10**15):return R(-(-e.numerator*h//e.denominator),h)
 b=c(jh());n,q,p,A,z,x,t,v,w=V;a=dict(V_up=c(d(n)+3*b),mu_lo=-c(d(p-q)),mu_hi=c(d(q+p)+3*b/2),abs_e_up=c(d(A)+b),neg_g_up=c(d(z)+b),R_up=c(d(x)+b/2),tail_mass_up=b,eD_up=c(d(t)+b),gF2_up=c(d(v)+2*b),squares_up=c(d(w)+3*b));h=max(R(1,2)-a['mu_lo'],a['mu_hi']-R(1,2));i=a['V_up']+6*a['R_up']+3*sum(a[m]for m in('eD_up','gF2_up','squares_up'));i-=R(153,8)*b;y=max(i+h,6*h)
 if fH is None:fH=closure_lb()
 l,o,Q,p5,p6=fH;a8(all(type(t)is int and t>=0 for t in fH),'e15');G=10**15;F=lambda t:R((R(t,E*(1<<30))*G).__floor__(),G);P,g,Q,p5,p6=map(F,(l,o,Q,p5,p6));f=R(87101811655,10**15);e=min(P,max(0,R(((R(1,2)-(a['mu_lo']+a['mu_hi'])/2-f-g-Q-p5-p6)*G).__floor__(),G)));s=i-f-g/3-Q/2-3*p5/5-2*p6/3;r=max(abs(a['mu_lo']+f+g+Q+p5+p6+e-R(1,2)),abs(a['mu_hi']+f+g+Q+p5+p6+e-R(1,2)));k=R((s*G).__floor__()+1,G);j=R((r*G).__floor__()+1,G);a8(0<=a['mu_lo']<=a['mu_hi']<=1 and min(a.values())>=0,'e11');a8(0<f and 0<g and f+g/3<i and 0<s<k<=R(299,2500)and 0<=r<j<=R(1,1000)and k+j<R(1,2),'e3');a.update(T=T,d_mu=h,C_up=i,fair_up=y,p_closure_lo=f,p_bridge_lo=g,p_pair_cert=P,p_pair_lo=e,p_four_lo=Q,p_five_lo=p5,p_six_lo=p6,c_cert=k,b_cert=j,L_plus_d=1+(R(1,2)-j)/k+R(1497742839,30000000000));return dict(sha256=HASH,**{m:str(n)for m,n in a.items()})
def groups(kf,b=None):
 if b is None:b=state(Path(__file__).with_name('witness.b85').read_bytes())
 @lru_cache(6)
 def c(a,f):return jc(b,a,f)
 c.cache={}
 for d,e in kf:yield list(map(sum,zip(*(jr(b,c,a)for a in range(d,e)),strict=True)))
def flip(law):
 n=768;N=4*n;a8(sys.byteorder=='little','e18')
 def vec(v,w):
  b=array('Q',v).tobytes();o=bytearray(w*len(v))
  for r in range(w):o[r::w]=b[r::8]
  return int.from_bytes(o,'little')
 def arr(t,l,w):
  b=t.to_bytes(w*l,'little');o=bytearray(8*l)
  for r in range(w):o[r::8]=b[r::w]
  return array('Q',o)
 A=[]
 for j in range(-13,39):
  v=law[j,1][1][:75]
  for _ in range(5):v=[q for a,b,c in zip(v,v[1:],v[2:])for q in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
  A.append([min(a+4*b+c,4*b+2*c,2*b+4*c,b+4*c+e)//6 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])])
 l=len(A[0]);a8(0<=min(map(min,A))and max(map(max,A))<1<<31,'e21');o=int.from_bytes(b'\1\0\0\0\0'*l,'little');v=[vec(r,5)for r in A];o39=o*(2**39-1);o37=o*(2**37-1);H39=o<<39
 for _ in range(5):
  w=[]
  for a,b,c in zip(v,v[1:],v[2:]):w+=(a+b)>>1&o39,(a+6*b+c)>>3&o37
  v=w+[(v[-2]+v[-1])>>1&o39]
 def mn(a,b,o,H,s):t=a-b+H;u=(t>>s)&o;m=(u<<s+1)-u;return a^((a^b)&m)
 def mk(u):
  R=[];p1=o*196050;p2=o*(2**24-1);p3=o*(2**21-1);p4=o*131071
  for a,b,c,e in zip(u,u[1:],u[2:],u[3:]):m=mn(mn(a+4*b+c,4*b+2*c,o,H39,39),mn(2*b+4*c,b+4*c+e,o,H39,39),o,H39,39);r=((m+p1)>>16&p2)*174763>>19&p3;R.append(r-((r+p4)>>17&o))
  return R
 w=[]
 for a,b,c in zip(v,v[1:],v[2:]):w+=(a+b)>>1&o39,(a+6*b+c)>>3&o37
 rv=mk(w);off=-(2*E-ROOT)*n*T.numerator//T.denominator;Rf=lambda j:(2*ROOT*j+off-10000)>>80;W=[(expneg(-(-E*j*j//(4*n*n)))-2)>>32 for j in range(11*n)];S=10025500;c=(E<<76)*3//(2*(ROOT+1)*S*(n<<15));oN=int.from_bytes(b'\1\0\0\0\0\0\0\0'*N,'little');HN=oN<<63;maskN=(1<<(64*N))-1;m32=oN*(2**32-1);m19=m32;o30=oN*(2**30-1);o22=oN*(2**22-1);mw39=(1<<61560)-1;mw40=(1<<61600)-1;MASK48=[(1<<48*a)-1 for a in range(769)];mN5=(1<<(64*(N+5)))-1;flat=array('I')
 def mn2(a,b,HN=HN,oN=oN):
  u=((a-b+HN)>>63)&oN;m=(u<<64)-u;return a^((a^b)&m)
 MC={};KB=int.from_bytes((b'\1'+b'\0'*15)*1544,'little');KB=(KB*((1<<127)-325161000001),KB<<127)
 def kwin(xx,h0,Wm,mw):
  def m(k):
   v=MC.get(k)
   if v is None:v=(1<<40*k)-1;MC[k]=v
   return v
  if h0<0:return((xx&m(max(Wm+h0,0)))**2<<-40*h0)&mw
  if h0>=1000:
   t=max(0,h0-(xx.bit_length()+39)//40+1);y=xx>>40*t;return(y*y>>40*(h0-2*t))&mw
  xl=xx&m(h0);xh=xx>>40*h0;return((xl*xl>>40*h0)+2*xl*(xh&mw)+((xh&m(Wm-h0))**2<<40*h0))&mw
 w=lambda t:t-1 if t>0 else 0;NM64={h:~((1<<48*h)-1)for h in range(769)};K2=(ROOT-E)*n*T.numerator//T.denominator-10000
 for r0 in range(3072):
  xx=rv[r0];xr=arr(xx,l,5);a8(sumprod(xr,xr)<376100000000,'norm');jj0=r0;jj1=r0+1;F0=Rf(jj0-n);h0=(F0-1)//2;h1=(Rf(jj1-n)+3+N)//2;Wm=h1-h0;kw=kwin(xx,h0,Wm,mw39 if Wm==1539 else mw40 if Wm==1540 else(1<<40*Wm)-1);b=kw.to_bytes(5*Wm,'little');oo=bytearray(16*Wm)
  for rr in range(5):oo[rr::16]=b[rr::5]
  Kx=int.from_bytes(oo,'little');a8((Kx+KB[0])&KB[1]==0,'Kmax');K=Kx+(Kx<<65)+(Kx<<128)
  for jj in range(jj0,jj1):
   j=jj-n;Y=2*ROOT*j+off;F=Rf(j);G=Rf(j+1);a8(2<=G-F<=3,'node');p=Y-F*E;q=Y+2*ROOT-G*E;d=G-F;V=K>>64*((F-1)&1);F1=V>>64;F2=F1>>64;G0=V>>64*d;G1v=G0>>64;wx,w1x,wu,w1u=w(p*S>>80),w((E-p)*S>>80),w(q*S>>80),w((E-q)*S>>80);U=w1x*V+wx*F1;Uq=w1u*G0+wu*G1v;SV=S*V;mnv=mn2(mn2(mn2(U,SV>>64),mn2(U>>64,Uq)),mn2(SV>>64*(d+1),Uq>>64));qs=w((E-p)**2*S>>161)*F1+(w((E*E-p*p)*S>>161)+(S>>1)*(d-2))*F2+((S>>1)*(d-2)+w(q*(2*E-q)*S>>161))*G0+w(q*q*S>>161)*G1v+mnv;cell=((((qs>>32)&m32)*c+(((qs&m32)*c>>32)&m19))>>33)&(o30);b=((cell>>8)&o22).to_bytes(8*N,'little');oo=bytearray(4*N)
   for rr in range(4):oo[rr::4]=b[rr::8]
   flat.frombytes(oo)
 total=0
 def vec6(cb,a,b):
  o=bytearray(6*(b-a))
  for r in range(4):o[r::6]=cb[4*a+r:4*b:4]
  return int.from_bytes(o,'little')
 for i in range(-4*n,0):
  bs=N-1-(i+4*n);col=flat[bs::N];cb=col.tobytes();s0=max(0,min(0,-(-(Rf(i+1)+2)//3))+n);ch=cb[4*s0:4*n];s0+=(len(ch)-len(ch.lstrip(b'\0')))//4
  if s0>=n:continue
  b1=(len(cb.rstrip(b'\0'))+3)//4
  l2=2-2*n-(3*ROOT*i//2+K2)//E
  a8(max(col[s0:b1])*sum(col[s0:n])<1<<47,'cc');B=vec6(cb,s0,b1);A=B&MASK48[n-s0];B+=(B&NM64[n-s0]);L=b1+n-2*s0;pb=(A*A+((A*(B>>48*(n-s0)))<<48*(n-s0))).to_bytes(6*L,'little');oo=bytearray(8*L)
  for r in range(6):oo[r::8]=pb[r::6]
  cc=array('Q',oo);kern,K0=W,2*s0+l2;st=max(0,-K0);en=min(len(cc),len(kern)-K0)
  if en>st:total+=sumprod(cc[st:en],kern[st+K0:en+K0])<<16
 return total,3*R(GAM-2,E)**3*total/(8*R(PI+2,E)*n**3*9*2**100)
