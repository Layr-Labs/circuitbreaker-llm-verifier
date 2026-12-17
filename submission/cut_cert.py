from base64 import b85decode;from fractions import Fraction as R;from hashlib import sha256;from math import isqrt,comb,factorial,sumprod;from functools import lru_cache;ij=lru_cache(None);from pathlib import Path;from struct import pack,unpack,Struct;import lzma,sys,json;from array import array;from bisect import bisect_left;GRID=12;D=1<<30;E=1<<80;ROOT=isqrt(2*E*E);T=R(-355043,1000000);HASH='b42f947b57de7a4e38a6cc5fcde55e6f74a12d8610d6c47c4f647a220990ffc5';hN=-(-(1500000000*GRID**2+40000000000)//GRID**6)+500;hO=-(-hN*283//100)
def a9(b,a):
 if not b:raise ValueError(a)
def aA(b):
 d=b;a=0
 for c in range(40):a+=(-1)**c*((E<<10)//(d*(2*c+1)));d*=b**2
 return a
PI=(16*aA(5)-4*aA(239)+512)>>10;GAM=isqrt(E**3//(2*PI))
def expneg(f):
 a9(0<=f<=32*E,'exp range');c=E<<48;a=c
 for b in range(24,0,-1):a=c-(a*f//(b<<10)>>80)
 for b in range(10):a=(a*a)>>128
 return(a+(1<<47))>>48
kL=(1048575,1048575,131071,131071);kc=324;kM=260;ea=104
def gZ():
 for a in range(-80,kc):
  e=1 if-25<=a<72 else 2 if-48<=a<127 else 4
  if a%e:continue
  f=[]
  for g,(h,d)in enumerate(((-80,0),(0,236))):
   if g==1 and a>=208:d=kM
   i=ea if a>=208 else 96;c=[b for b in range(h,d,e)if abs(a-b)<=i and max(a,b)>=0];f.append(c if len(c)>=4 else[])
  yield a,f
def jU(l):
 a9(sha256(l).hexdigest()==HASH,'wrong witness');b=sum(map(len,(c for h,g in gZ()for c in g)));f=lzma.LZMADecompressor(memlimit=72<<20);j=f.decompress(b85decode(l.rstrip()),max_length=b*16+1);a9(f.eof and len(j)==b*16 and not f.unused_data,'length');k=bytearray(16*b)
 for e in range(16):k[e::16]=j[e*b:(e+1)*b]
 from struct import iter_unpack;q=iter_unpack('<4I',k);i={}
 for h,g in gZ():
  for o,c in enumerate(g):
   if not c:continue
   m=[[0]*4 for r in range(4)];n={}
   for p in c:
    for a,d in zip(m,next(q)):a[0]+=(d>>1)^-(d&1);a[1]+=a[0];a[2]+=a[1];a[3]+=a[2]
    n[p]=tuple((a[3]*D)//d for a,d in zip(m,kL))
   i[h,o]=n
 return i
def dF(f,a):
 a=32*a-GRID;h=2*GRID;n=(2*f[0]-1)*GRID;m=(2*f[-1]+1)*GRID
 if a<n:a=n
 elif a>m:a=m
 g=bisect_left(f,-(-a//h))-2
 if g<0:g=0
 elif g>len(f)-4:g=len(f)-4
 i,j,k,l=f[g:g+4];e=a-h*i;b=a-h*j;c=a-h*k;d=a-h*l
 if not e:return(i,),()
 if not b:return(j,),()
 if not c:return(k,),()
 if not d:return(l,),()
 o=D*e*b;p=D*c*d;return(i,j,k,l),(b*p//((b-e)*(c-e)*(d-e)),e*p//((e-b)*(c-b)*(d-b)),d*o//((e-c)*(b-c)*(d-c)),c*o//((e-d)*(b-d)*(c-d)))
def kO(a):
 if not any(a):return[0]*(len(a)+1)
 d,f,h,i,j=a[:5];e=d-(35*d-104*f+114*h-56*i+11*j)//72;b=hc(a[1:]);c=e+(b[0]*280965>>20)
 for g in range(18):c=-(c*280965>>20);b[g]+=c
 return[6*d-4*e-b[0],e]+b
kr=tuple(expneg(a<<76)for a in range(401));ks=tuple(expneg(a<<68)for a in range(256));h2=T.numerator*E//T.denominator;f3=E//2;gh=(E+f3)//6;je=(gh*gh//2+(E*E+f3*f3)//768)//E;kt=GRID**2*E;ku=GRID**4*E;jd=3*E//4;kU=12*E;kV=10*E
def h0(d):
 if abs(d)>=kV:return 0,0
 a=d*d>>82;f=E-gh*(a-f3)//kt;f+=je*((a*a>>80)-3*a+jd)//ku;g=a>>68;c=a&((1<<68)-1);h=c*c;i=E-c+((h*(kU-(4*c)+(h>>80)))//24>>160);b=(kr[g>>8]*ks[g&255]*i)>>160;e=b*f+(1<<129)
 if((b+(1<<19))&((1<<50)-1))<(1<<20)or((e+(1<<100))&((1<<130)-1))<(1<<101):b=expneg(a);e=b*f+(1<<129)
 return e>>130,b>>50
def hl(a,d):
 k=ROOT*a if-1048576<=a<=1048576 else(1 if a>0 else-1)*isqrt(2*a*a*E*E);return h0((2*d*E-k)//(2*GRID)+h2)[0]
def hC(n,p,a,b):
 (j,k,o,q),(u,w,t,r),(i,l,m,x),(g,s,h,v)=n;c,d,e,f=p;return((c*j+d*u+e*i+f*g)*a>>b,(c*k+d*w+e*l+f*s)*a>>b,(c*o+d*t+e*m+f*h)*a>>b,(c*q+d*r+e*x+f*v)*a>>b)
def state(f2):
 w=jU(f2);J={c:tuple(m)for c,m in w.items()}
 @lru_cache(6000)
 def l(c,d,a):
  g=w[c,d];h,p=dF(J[c,d],a)
  if len(h)==1:return g[h[0]]
  e,f,i,j=h;return hC((g[e],g[f],g[i],g[j]),p,1,30)
 v=iB();v.fine={5:None,3:None};z=-7*GRID-3;E=22*GRID+4;K=(8*GRID+3,27*GRID+3);H=(0,0,0,0)
 for d,y in enumerate(K):
  A=2*d-1;I=sorted(c for c,f in w if f==d);u=[];B=[]
  for c in range(z,E):
   h,F=dF(I,c);m=[H]*y;k=[hl(c,-A)]+[0]*y;G=ROOT*c
   for n in range(y):
    a=A*n;b,p=h0(((a<<81)-G)//(2*GRID)+h2);k[n+1]=b
    if b and(d or c>=-3):
     if len(h)==4:e,f,i,j=h;m[n]=hC((l(e,d,a),l(f,d,a),l(i,d,a),l(j,d,a)),F,p,60)
     else:m[n]=tuple(g*p>>30 for g in l(h[0],d,a))
   B.append(k);u.append([kO(b)for b in zip(*m)])
  for C in zip(*u):
   for a,x in enumerate(zip(*C)):
    for g,e in zip(hc(x),C):e[a]=g
  for c,(k,(s,r,q,t))in enumerate(zip(B,u),z):
   for a,b in enumerate(k):
    if b:a9(0<=b<=2*D,'mass');e=s[a];f=r[a];i=q[a];j=t[a];s[a]=e=0 if e<0 else b if e>b else e;r[a]=e if f<e else b if f>b else f;o=(b+3999)//4000;q[a]=o if i<o else b if i>b else i;t[a]=o if j<o else b if j>b else j
    else:s[a]=r[a]=q[a]=t[a]=0
   v[c,d]=tuple(array("I",x)for x in(k,s,r,q,t))
 return v
def hc(h):
 g=0
 if not any(h):return[0]*len(h)
 k=[(g:=6*t-(g*280965>>20))for t in h];g=0
 for d in range(len(h)-1,-1,-1):g=((k[d]-g)*280965)>>20;k[d]=g
 return k
def gX(j):
 if j==3:return((0,0,0,6),(0,0,0,-24),(0,0,0,36),(0,0,0,-24),(0,0,0,6))
 b,c,h=int(j==0),int(j==1),int(j==2);return((b+4*c+h,3*(h-b),6*(b-2*c+h),6*(-b+3*c-3*h)),(0,0,0,6*(b-4*c+6*h)),(0,0,0,6*(c-4*h)),(0,0,0,6*h))[:j+2]
def jV(f,c):
 h=[[0]*8 for q in range(f+c+3)]
 for j,e in enumerate(gX(f)):
  for k,m in enumerate(gX(c)):
   for d,l in enumerate(e):
    for p,o in enumerate(m):h[j+k][d+p+1]+=l*o
 b=[0]*8;g=[]
 for n in h:b=[e+factorial(7-a)*c for a,(e,c)in enumerate(zip(b,n))];g.append(tuple(sum(comb(d,a)*b[a]for a in range(d+1))for d in range(8)));b=[sum(comb(7-a,i-a)*b[i]for i in range(a,8))for a in range(8)]
 if any(b):raise ValueError('support')
 return list(zip(*g[:-1]))
C=96;eL=1<<C;kY=36*5040;cQ=16*GRID+6;ig=((1,23,23,1),(-3,-15,15,3),(3,-3,-3,3),(-1,3,-3,1))
def kd(a,d):
 c=jV(a,d);return[sum((-1)**(e-k)*comb(e,k)*comb(7,e)*g<<(w*C)for k in range(e+1)for w,g in enumerate(c[k]))//36 for e in range(8)]
kZ=list(zip(*(kd(a,d)for a,d in((3,3),(0,3),(1,3),(2,3),(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))))
@lru_cache(256)
def l0(o):return((1<<(C*o))-1)//(eL-1)
def dE(g):
 c=bytearray(12*len(g));m=pack('<%dI'%len(g),*g)
 for e in range(4):c[e::12]=m[e::4]
 return int.from_bytes(c,'little')
def jr(f,c,m):
 h=[]
 for d,(b,a)in enumerate(zip(f[c,0],f[c,1])):
  l=(d==0 or not m)
  if l:n=[hl(c,k)for k in range(2-cQ,2-len(b))]if d==0 else[0]*(cQ-len(b));e=n+list(b[::-1])+list(a[3:]);g,i,j=b[2::-1]
  else:g=i=j=0;e=[0]*cQ+list(a[3:])
  if d==0:a9(100*max(e)<=101*D,'support')
  h.append((dE(e),a[0]-g,a[1]-i,a[2]-j))
 return h
def ke(e):return[[tuple(d*a+f*j+g*b+h*c for a,j,b,c in zip(*i))for d,f,g,h in ig]for i in zip(*e)]
def a3(b,a):
 if not any(b)or not any(a):return(0,)*7
 m=b[0]|b[1]|b[2]|b[3];f=(m&-m).bit_length()-1;p,u,t,n=b[0]>>f,b[1]>>f,b[2]>>f,b[3]>>f;k=p+t;l=u+n;i=p+4*t;j=2*u+8*n;c=(p,k+l,k-l,i+j,i-j,p+3*u+9*t+27*n,n)
 if b is a:g=f;d=c
 else:m=a[0]|a[1]|a[2]|a[3];g=(m&-m).bit_length()-1;q,v,w,o=a[0]>>g,a[1]>>g,a[2]>>g,a[3]>>g;k=q+w;l=v+o;i=q+4*w;j=2*v+8*o;d=(q,k+l,k-l,i+j,i-j,q+3*v+9*w+27*o,o)
 s=c[0]*d[0];B=c[1]*d[1];E=c[2]*d[2];D=c[3]*d[3];z=c[4]*d[4];F=c[5]*d[5];r=c[6]*d[6];h=((B+E)>>1)-s-r;x=(((D+z-2*s)>>3)-16*r-h)//3;a=h-x;h=(B-E)>>1;C=(((D-z)>>2)-h)//3;y=(((F-s-9*a-81*x-729*r)//3)-h-8*C)//40;A=C-5*y;e=f+g;return[s<<e,(h-A-y)<<e,a<<e,A<<e,x<<e,y<<e,r<<e]
def l1(e,j,l):
 if l is None:
  b=a3(e,j);g,n,y,A,D,E,C=b;return b,(sum(b),n+2*y+3*A+4*D+5*E+6*C,y+3*A+6*D+10*E+15*C)
 if not any(e)or not any(j):return(0,)*7,(0,0,0)
 def x(e):
  c,h,b,d=e;g=c|h|b|d;a=(g&-g).bit_length()-1;c>>=a;h>>=a;b>>=a;d>>=a;return a,c,c+h+b+d,c-2*h+4*b-8*d,d
 a,n,B,g,z=x(e);I,c,h,b,d=(a,n,B,g,z)if e is j else x(j);a+=I;q,p,s=l;q>>=a;p>>=a;s>>=a;r=n*c;o=B*h;F=g*b;f=z*d;i=((o+q)>>1)-r-f;v=(o-q)>>1;w=((p-v)>>1)+i+3*f;t=(s-i-15*f+3*w)>>1;k=w+t;m=(r+4*i+64*f-2*v-6*k+12*t-F)//6;u=t+2*m;H=i-u;G=v-k-m;l=(o<<a,(p+4*(i+u+3*f))<<a,(s+6*k+20*m)<<a);return[r<<a,G<<a,H<<a,k<<a,u<<a,m<<a,f<<a],l
def gU(b,c):
 if not any(b)or not any(c):return(0,)*7
 f,l,m,i=b;q,v,p,n=c;return(f*q,f*v+l*q,f*p+l*v+m*q,f*n+l*p+m*v+i*q,l*n+m*p+i*v,m*n+i*p,i*n)
def bG(e,f,g=1):
 if g==1:return[[a+c for a,c in zip(b,d)]for b,d in zip(e,f)]
 if g==-1:return[[a-c for a,c in zip(b,d)]for b,d in zip(e,f)]
 return[[a+g*c for a,c in zip(b,d)]for b,d in zip(e,f)]
def bY(b,c,h):
 j,i=b[0],c[0];d,k=l1(j,i,h.pop(0));h.append(k);d=[d]
 if not any(o or a for l,n in zip(b[1:],c[1:])for o,a in zip(l,n)):return d+[(0,)*7]*9
 for e,f in((0,1),(0,2),(0,3),(1,1),(2,2),(3,3),(1,2),(1,3),(2,3)):
  a=gU(b[e],c[f])
  if e!=f:a=[2*g for g in a]if b is c else[g+m for g,m in zip(a,gU(b[f],c[e]))]
  d.append(a)
 return d
def em(l):return l-((4*l)<<C)+((6*l)<<(2*C))-((4*l)<<(3*C))+(l<<(4*C))
def g3(d,a,c,b):
 h=(d<<C)+b;i=(h<<C)+c;l=(i<<C)+a;a,c,b=h,i,l;j=d+b;k=a+c;q=((d+60*a+129*c+20*b)<<C)+((60*d+933*a+1188*c+129*b)<<(2*C))+((129*d+1188*a+933*c+60*b)<<(3*C))+((20*d+129*a+60*c+b)<<(4*C));g=(((7*d+266*a+497*c+70*b)<<C)+((133*j+1547*k)<<(2*C))+((70*d+497*a+266*c+7*b)<<(3*C)));g=g-(g<<C);f=((21*d+462*a+693*c+84*b)<<C)+((84*d+693*a+462*c+21*b)<<(2*C));f=f-((2*f)<<C)+(f<<(2*C));e=((35*j+385*k)<<C);e=e-((3*e)<<C)+((3*e)<<(2*C))-(e<<(3*C));m=(a+b+4*c)*35;n=(a-b)*21;o=(a+b-2*c)*7;p=d-b+3*(c-a);return q,g,f,e,em(m),em(n),em(o),em(p)
@lru_cache(512)
def bZ(c,h):
 g=c+2*cQ-8;a=C*g;e=(1<<((h+8)*C))-1;d=(1<<(a-1));b=C*cQ;f=(1<<(a-b-1))if a>b else 0;return a,e,d,b,f
def jY(E,s,B,v):
 a,c,D,b,u=bZ(s,B);j=[]
 for m in zip(*E):
  g=((m[0]+D)>>a)&c
  if any(m[1:]):
   d,e,f=m[1:4]
   if a>=b:d,e,f=((d+u)>>(a-b))&c,((e+u)>>(a-b))&c,((f+u)>>(a-b))&c
   else:d,e,f=(d<<(b-a))&c,(e<<(b-a))&c,(f<<(b-a))&c
   if s<=7 and s+B>0:F,G,H,I,J,K=m[4:];L=[(F*h[4]+G*h[5]+H*h[6]+I*h[7]+J*h[8]+K*h[9])<<(2*b-a)for h in kZ];j.extend((A+M)*v for A,M in zip(g3(g,d,e,f),L))
   elif v==1:j.extend(g3(g,d,e,f))
   else:j.extend(A*2 for A in g3(g,d,e,f))
  else:g*=v;n=g<<C;q=n<<C;o=q<<C;i=o<<C;r=i<<C;p=r<<C;y=p<<C;k=n+y;z=q+p;l=o+r;w=n-y;x=q-p;t=o-r;j.extend((k+120*z+1191*l+2416*i,7*w+392*x+1715*t,21*k+504*z+315*l-1680*i,35*w+280*x-665*t,35*k-315*l+560*i,21*w-84*x+105*t,7*k-42*z+105*l-140*i,g-7*n+21*q-35*o+35*i-21*r+7*p-y))
 return j
def kA(p,h,l,a,r):
 def b(o,q=1):return jY(o,h,l,q)
 f,e,d,g,n=[list(zip(*s))for s in ke(p)]
 if h+l<=0 and r:
  if len(a)!=2:a[:]=[None]*2
  yield None;yield b(bY(e,f,a),2);yield None;yield None;yield b(bY(g,f,a),2);return
 if len(a)!=6:a[:]=[None]*6
 c=bG(d,e,-1);m=bG(f,d,-1);k=bY(d,d,a);i=bY(c,c,a);yield b(bG(k,i,-1));yield b(bG(k,bY(e,m,a),2));yield b(i);j=bY(bG(g,n),c,a);yield b(bG(j,bY(n,bG(e,c,-1),a)),2);yield b(bG(j,bY(g,bG(m,c,-1),a)),2)
f6=GRID*kY*(48*D)**2;aS=1<<40;lk=34
@lru_cache(128)
def jl(d):
 b=8*C;a=l0(d);c=a<<(C-1);e=c-a;f=(c<<b)+(1<<(b-1));h=a*((1<<C)-(1<<91));g=(1<<(C*d))-1;k=Struct('<'+'4xq'*d).unpack;i=(1<<(b-1))+(a<<(b+90));j=a*((1<<95)-(9<<90));return b,a,c,e,f,h,g,k,i,j
def l2(l,h,e):
 if l is None:
  b=[(0,)*56]*e;return b,[(0,)*4]*e,None
 t,N,o,v,x,B,A,G,D,E=jl(e)
 def L(d):
  c=(d+D)>>t
  if c&B:raise ValueError('large raw')
  return G((((9*c+E)&A)^o).to_bytes(12*e,'little'))
 F=list(zip(*map(L,l)))
 def k(w):
  f=0
  for d in w:c=(d+x)>>t;a=((~c)&o)>>(C-1);f+=((c&v)^((a<<(C-1))-a))+a
  if not f:return[0]*e
  z=f.to_bytes(12*e,'little');y=int.from_bytes;return[36*y(z[n:n+12],'little')for n in range(0,12*e,12)]
 M,u,a,f=[l[i::8]for i in(4,5,6,7)];H=k(d-((d+5*c+15*g+35*b)<<C)for d,c,g,b in zip(M,u,a,f));I=k(c-((c+6*g+21*b)<<C)for c,g,b in zip(u,a,f));J=k(g-((g+7*b)<<C)for g,b in zip(a,f));K=k(b-(b<<C)for b in f);m=list(zip(H,I,J,K))
 if 0<=-h<e:q,p=([((((d+(1<<((r-h+8)*C-1)))>>((r-h+8)*C))+eL//2)&(eL-1))-eL//2 for d in l]for r in(-1,0));m[-h]=tuple(36*sum(abs(p[a+i]-sum(q[a+j]*comb(j,i)for j in range(i,8)))for a in range(0,56,8))for i in range(1,4))+m[-h];s=tuple(36*(p[a+1]-sum(q[a+j]*j for j in range(1,8)))for a in range(0,56,8))
 else:s=None
 return F,m,s
def k0(f,a,h,e,c):
 b=hf(a,h,1,0,0)//E-6;a9(b-8+2*cQ>0,'t mesh');d=c.get(a-1,[None]*6)if a!=0 else[None]*6;c.clear();c[a]=d;return b,[l2(g,b,e+12)for g in kA(f,b,e+12,d,a<0)]
def bX(v,z):
 n,r,w,x,D,F,C,A,i,t,u,G,B,e,E,y=v;a,H,j,b,c,k,d,l,p,f,o,m,q,s,g,h=z;return n-a,r-H,w-j,x-b,D-c,F-k,C-d,A-l,i-p,t-f,u-o,G-m,B-q,e-s,E-g,y+h
def hZ(v,z):
 n,r,w,x,D,F,C,A,i,t,u,G,B,e,E,y=v;a,H,j,b,c,k,d,l,p,f,o,m,q,s,g,h=z;return(10**9*n-999999999*a,10**9*r-999999999*H,10**9*w-999999999*j,10**9*x-999999999*b,10**9*D-999999999*c,10**9*F-999999999*k,10**9*C-999999999*d,10**9*A-999999999*l,10**9*i-999999999*p,10**9*t-999999999*f,10**9*u-999999999*o,10**9*G-999999999*m,10**9*B-999999999*q,10**9*e-999999999*s,10**9*E-999999999*g,10**9*y+999999999*h)
def h6(L,M):
 b,d,e,j,k,l,t,s,o,r,A,H,F,u,G,E=L;a,f,c,g,h,i,m,p,q,n,x,w,y,z,v,J=M;I=E+abs(A)+abs(H)+abs(F)+abs(u)+abs(G);D=I+abs(t)+abs(s)+abs(o)+abs(r);B=D+abs(j)+abs(k)+abs(l);C=B+abs(d)+abs(e);K=(E*abs(a)+I*(abs(f)+abs(c))+D*(abs(g)+abs(h)+abs(i))+B*(abs(m)+abs(p)+abs(q)+abs(n))+C*(abs(x)+abs(w)+abs(y)+abs(z)+abs(v))+(C+abs(b))*J);return(b*a,b*f+d*a,b*c+e*a,b*g+d*f+j*a,b*h+d*c+e*f+k*a,b*i+e*c+l*a,b*m+d*g+j*f+t*a,b*p+d*h+e*g+j*c+k*f+s*a,b*q+d*i+e*h+k*c+l*f+o*a,b*n+e*i+l*c+r*a,b*x+d*m+j*g+t*f+A*a,b*w+d*p+e*m+j*h+k*g+t*c+s*f+H*a,b*y+d*q+e*p+j*i+k*h+l*g+s*c+o*f+F*a,b*z+d*n+e*q+k*i+l*h+o*c+r*f+u*a,b*v+e*n+l*i+r*c+G*a,K)
def d1(f,l):return-(-f//l)
def bF(f):
 b,c,h,j,q,v,p,n,a,d,e,w,o,M,r,k=f;t=k+abs(c)+abs(h)+abs(q)+abs(p)+abs(n)+abs(a)+abs(d)+abs(w)+abs(M);L=b-t;S=b+t
 if j>0:S+=j
 else:L+=j
 if v>0:S+=v
 else:L+=v
 if e>0:S+=e
 else:L+=e
 if o>0:S+=o
 else:L+=o
 if r>0:S+=r
 else:L+=r
 return L,S
def cX(f):
 b,c,h,j,q,v,p,n,a,d,e,w,o,M,r,k=f;return(b+k+abs(c)+abs(h)+abs(q)+abs(p)+abs(n)+abs(a)+abs(d)+abs(w)+abs(M)+(j if j>0 else 0)+(v if v>0 else 0)+(e if e>0 else 0)+(o if o>0 else 0)+(r if r>0 else 0))
def hD(f):
 b,c,h,j,q,v,p,n,a,d,e,w,o,M,r,k=f;return(b-k-abs(c)-abs(h)-abs(q)-abs(p)-abs(n)-abs(a)-abs(d)-abs(w)-abs(M)+(j if j<0 else 0)+(v if v<0 else 0)+(e if e<0 else 0)+(o if o<0 else 0)+(r if r<0 else 0))
def gV(h,n,l,j,d,c,f,k=None):
 p=cX(l);e=p+(0 if d<0 or not c else c if d>=f else-(-c*d//f))
 if e<=0:return 0,0
 if k is not None:h=bX(k,h);j=e1(j)
 o,g=bF(h)
 if g<=0:return 0,0
 a=h6(l,h);b=h6(n,j);i=max(0,a[0]+999999999*b[0]+a[15]+999999999*b[15]+abs(a[1]+999999999*b[1])+abs(a[2]+999999999*b[2])+abs(a[4]+999999999*b[4])+abs(a[6]+999999999*b[6])+abs(a[7]+999999999*b[7])+abs(a[8]+999999999*b[8])+abs(a[9]+999999999*b[9])+abs(a[11]+999999999*b[11])+abs(a[13]+999999999*b[13])+((a[3]+999999999*b[3])if a[3]+999999999*b[3]>0 else 0)+((a[5]+999999999*b[5])if a[5]+999999999*b[5]>0 else 0)+((a[10]+999999999*b[10])if a[10]+999999999*b[10]>0 else 0)+((a[12]+999999999*b[12])if a[12]+999999999*b[12]>0 else 0)+((a[14]+999999999*b[14])if a[14]+999999999*b[14]>0 else 0))
 if d>=0 and c:i+=c*g if f<=0 else-(-max(0,c*g-999999999*hD(n)*f)*d//f)
 m=o-min(0,d)
 if m>0:e=min(e,-(-i//m))
 return e,min(i,e*g)
def hr(b,g,k,d,c,h,a,f):
 i=-(-c*a//(b+a))if a and b>0 else c if a else 0;e=b*d-g*k;j=min(h,-(-f*d//e))if e>0 and d>0 else c;return i,j
def k1(d,n,m,k,o,s,t,L,c,K,e,a,b):
 if e<0 and a>0:g=h=j=0
 else:B,A=bF(bX(t,s));g=A*10**9 if A>0 and e>=0 else 0;h=-B*10**9 if B<0 and a<=0 else 0;j=hD(K)if g or h else 0
 x,G=gV(n,k,hZ(s,k),L,e,g,j);u,J=gV(m,o,hZ(t,o),c,-a,h,j,d)
 if not(x or u):return 0
 a,r=bF(k);a*=999999999;r*=999999999;w,y=bF(o);w*=999999999;y*=999999999;q=cX(n);c=cX(bX(d,m));F,H=bF(m);C,E=bF(bX(d,n))
 def z(l):return(b+3)//4 if 2*l>=b else d1(l*(b-l),b)
 f,i=z(min(q,E)),z(min(H,c));v,I=hr(a,y,q,F,max(f,i),f,x,G);p,D=hr(w,r,c,C,max(f,i),i,u,J);return min(max(v,p),v+D,p+I)
fj=d1(hN*aS,10**12)+100;iL=d1(hO*aS,10**12)+512;iN=d1(2*hO*aS,10**12)+512;g4=144;l6=128;kB=Struct('<'+'5xq'*16).unpack
@lru_cache(4096)
def jM(e,l,j):
 c=2*e
 def g(a):
  b=c-a;return((b**3,-3*b*b,3*b,-1),(4*c**3-6*c*a*a+3*a**3,9*a*a-12*c*a,9*a-6*c,3),(4*c**3-6*c*b*b+3*b**3,12*c*b-9*b*b,9*b-6*c,-3),(a**3,3*a*a,3*a,1))
 k=36*c**6*D;o=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3),(3,1),(2,2),(1,3),(3,2),(2,3),(3,3));h=[[sum(((p[i]*q[m]*aS<<40)//k)<<(104*n)for n,(i,m)in enumerate(o))for q in g(j+e)]for p in g(l+e)];return tuple(f for d in zip(*h)for f in d),tuple(f for d in h for f in d)
def hs(e,c,a,q,g):
 h=e.fine[g]
 if h is None or h[:2]!=(c,a):
  i=a>=0
  if i:b=slice(a,a+4)
  else:b=slice(2-a,-2-a if a<-1 else None,-1)
  f=[tuple(n[b]+o[b]+t[b]+v[b])for n,o,t,v in zip(*(e[d,i][:g]for d in range(c-1,c+3)))];e.fine[g]=c,a,f
 else:f=h[2]
 j=[]
 for s in f:z,E,y,x,d,p,r,C,l,B,A,u,w,k,D,m=kB(sumprod(q,s).to_bytes(208,'little',signed=True));j.append((z,E,y,x,d,p,r,C,l,B,0,A,u,w,0,fj+abs(k)+abs(D)+abs(m)))
 return j
from operator import itemgetter;hE=itemgetter(*(a for a in range(56)if a//8+a%8>5));gC=[tuple(l6*((5-o+c)*(6-o+c)//2+c)for c in range(o+1))for o in range(6)]
@lru_cache(256)
def kD(i,k):
 e=[];f=[]
 for b in range(7):
  for a in range(8):
   l=E*f6*i**b*(2*i*E)**a;j=h=0
   for c in range(a+1):
    m=(GAM*aS<<107)*comb(a,c)*(2*ROOT)**(a-c)*(-E)**c
    for d in range(b+1):
     g=m*comb(b,d)*k**(b-d)//l
     if d+a<=5:j+=g<<gC[d+a][c]
     else:h+=abs(g)+1
   e.append(j);f.append(h)
 return e,f
eC=sum(1<<(e*128+58)for e in range(21));jN=eC*2-(eC>>58)
@lru_cache(256)
def kE(n,m,p,t):
 if m==1:
  h=[];i=[];j=GAM*aS<<98;l=[]
  for a in range(8):
   r=E*f6*(2*E)**a;g=[]
   for e in range(a+1):f=comb(a,e)*(2*n)**(a-e);g.append([j*f*comb(e,b)*(2*ROOT)**(e-b)*(-E)**b//r for b in range(e+1)])
   l.append(g)
  for c in range(7):
   for g in l:h.append(sum(f<<gC[c+e][b]for e,d in enumerate(g[:max(0,6-c)])for b,f in enumerate(d)));i.append(sum(sum(map(abs,d))+len(d)for d in g[max(0,6-c):]))
  return h[47::-1],hE(i)
 h,i=kD(m,p);q=[[(comb(a,b)*n**(a-b)<<60)>>(80*(a-b))for b in range(a+1)]+[0]*(7-a)for a in range(8)];k=[];o=[]
 for c in range(0,56,8):
  s=h[c:c+8];j=i[c:c+8]
  for d in q:f=(sumprod(s,d)+(eC<<69))>>69;k.append((f&jN)-eC);o.append((sumprod(j,d)>>69)+2)
 return k,o
def hf(c,f,a,e,d):
 b=2*ROOT;return b*c-f*E+(b*(a+e)-E*(a+d))//(2*a)-(2*E-ROOT)*GRID*T.numerator//T.denominator
@lru_cache(1024)
def j7(e,g):
 f=(E+2*ROOT+2)//(2*g)+2;d=[]
 for a in range(-3,5):
  c=f-abs(e-a*E)
  if c>0:d.append((a,[1+(c**b*GAM*aS<<g4)//(E**(b+1)*f6)for b in range(1,8)]))
 return d
kF=Struct('<'+'8xq'*21).unpack
class iB(dict):row=None
def h7(b,c,h,j):return b+23*(c+h)+j,3*(5*(h-c)+j-b),3*(b-c-h+j),j-b+3*(c-h)
@lru_cache(128)
def jf(o):return Struct('<'+'6xq'*o).unpack,(1<<(112*o))-1
def es(i,a,d,g,k):
 if k and d<0<g:return es(i,a,d,0,k)+es(i,a,0,g,k)
 h=g-d
 if h<=0:return[]
 def m(n):
  j=bytearray(14*(h+3));l=pack('<%dI'%(h+3),*n)
  for b in range(4):j[b::14]=l[b::4]
  return int.from_bytes(j,'little')
 if k:
  o=zip(*(i[b,d>=0][:3]for b in range(a-1,a+3)))
  def p(c):
   if d>=0:return[m(e[d:g+3])for e in c]
   return[m(e[-g:3-d][::-1])for e in c]
 else:
  o=zip(*(i[b,a>=0]for b in range(d-1,g+2)))
  def p(c):
   E=range(a,a+4)if a>=0 else range(2-a,-2-a,-1);return[m([e[b]for e in c])for b in E]
 t,r=jf(h)
 def x(c):
  l=[]
  for f in h7(*p(c)):
   for e in h7(f,(f+(1<<111))>>112,(f+(1<<223))>>224,(f+(1<<335))>>336):l.append(t(((e*((4<<48)//9))&r).to_bytes(14*h,'little')))
  return[(f,j,A,u,D,a,w,z,s,q,0,y,b,C,0,fj+abs(n)+abs(v)+abs(B))for f,A,a,q,j,D,s,C,u,z,b,v,w,y,n,B in zip(*l)]
 return list(zip(*(x(c)for c in o)))
def j8(d,a,e):
 row=d.row
 if row is None or row[0]!=a or not row[1]<=e<row[2]:
  c,b=fU(a)
  if not c<=e<b:c,b=ht(a)
  row=d.row=(a,c,b,es(d,a,c,b,False),es(d,a,c,b,True))
 f=e-row[1];return row[3][f],row[4][f]
l7=9<<58
@lru_cache(4096)
def l8(o,v,a):
 k=R((E+2*ROOT+2)//(2*v)+2,E);h=R(o,E);c=1 if a>=1 else-1;i,j=sorted((c*(h-k-a),c*(h+k-a)))
 if j<=0 or i>=0:return 0,(0,0,0)
 d,b=-i,j;f=max(d,b);g=b*d/(b+d);u=[(b,R(0),R(0),R(0)),(g/2,R(0),b/(b+d),g/2),(f/16,1/(2*f),R(1,2),f/16)];t,e,l,m=min(u,key=lambda s:s[0]);q=e;p=-2*e*a+l*c;n=e*a*a-l*c*a+m;r=1+(t*GAM*aS*(1<<g4)/(E*f6)).__floor__();return r,(n,p,q)
gp={4:R(5,3072),5:R(13,12000),6:R(313,92160),7:R(11,10000)};gK={6:(R(-15,8),0,R(45,16),0,R(-15,32),0,R(1,64)),7:(0,R(105,16),0,R(-105,32),0,R(21,64),0,R(-1,128))};iK={4:(R(105,256),0,R(15,64),0,R(9,128),0,R(1,64),0,R(1,256)),5:(R(945,1024),0,R(525,1024),0,R(75,512),0,R(15,512),0,R(5,1024),0,R(1,1024)),6:(R(10395,4096),0,R(2835,2048),0,R(1575,4096),0,R(75,1024),0,R(45,4096),0,R(3,2048),0,R(1,4096)),7:(R(135135,16384),0,R(72765,16384),0,R(19845,16384),0,R(3675,16384),0,R(525,16384),0,R(63,16384),0,R(7,16384),0,R(1,16384))};g5=R(500,10**12)+R(24*105,10000*16*GRID**8);iC=-(-g5*aS//1)+100;iM=-(-(R(2829,1000)*g5+R(1,10**12))*aS//1)+512;iO=-(-2*(R(2829,1000)*g5+R(1,10**12))*aS//1)+512;from math import lcm
def fH(c):
 b=lcm(*(a.denominator for a in c));return b,tuple(int(a*b)for a in c)
def hV(e):return e if e>=0 else-1-e
jg={e:[(a,int(h*(1<<(e+5*(e-a)))))for a,h in enumerate(gK[e])if h]for e in gK}
def gW(e,z,m):
 u=g=0
 for a,i in jg[e]:u+=i*(z if i>0 else m)**a;g+=i*(m if i>0 else z)**a
 return max(abs(u),abs(g))
l9,(j9,ja,jb,jc)=fH([gp[d]/(GRID**d<<x)for d,x in zip((4,5,6,7),(24,30,36,42))])
@lru_cache(None)
def jm(d):
 c=d+1;a,b=d*d,c*c;e=max(abs(a*a-12288*a+(3<<22)),abs(b*b-12288*b+(3<<22)))
 if a<=6144<=b:e=max(e,3<<23)
 f=max(abs(-a*a+20480*a-(15<<22)),abs(-b*b+20480*b-(15<<22)))
 if a<=10240<=b:f=max(f,5<<23)
 g=j9*e+ja*c*f+jb*gW(6,d,c)+jc*gW(7,d,c);return-(-(expneg(min(a<<68,32*E))+2)*g*aS//(E*l9))
def bO(e):return jm(hV(e))
hi=[]
for d in(4,5,6,7):j,i=fH(iK[d]);a9(j==(1<<(j.bit_length()-1)),"dyadic moment");hi.append(([(g<<(172*(d-a)))for a,g in enumerate(i[::2])],172*d+j.bit_length()-1-80))
la,(jh,ji,jj,jk,lb)=fH([R(1013,2000000)/(GRID**4<<40),R(3,5000)/(GRID**5<<40),R(13,4000)/(GRID**6<<40),gp[7]/(GRID**7<<40),R(19,1474560)/(GRID**4<<344)])
@lru_cache(None)
def j5(z):
 b=(ROOT*z)**2;c=((ROOT+1)*(z+1))**2;i=[]
 for r,x in hi:
  g=r[-1]
  for f in r[-2::-1]:g=g*c+f
  i.append(isqrt(g>>x)+1)
 I=max(abs(b*b-(6*b<<172)+(3<<344)),abs(c*c-(6*c<<172)+(3<<344)))
 if b<=3<<172<=c:I=max(I,6<<344)
 g=jh*i[0]+ji*i[1]+jj*i[2]+jk*i[3]+lb*I;return-(-2*(expneg(min(b>>93,32*E))+2)*g*aS//(E*la))
def k3(e):return j5(hV(e))
@lru_cache(None)
def gY(d,e):
 b=range(d,e+1);a=fj-iC-max(map(bO,b));a9(a>=0,'local eta');c=max(map(k3,b));return a,min(iL,c+iM),min(iN,2*c+iO)
en=2*E*GRID*T.denominator
@lru_cache(None)
def h1(a):
 b=32*T.denominator;c=2*b*E*a+64*E*GRID*T.numerator;return c,c+2*b*E,b*(ROOT+(a+1>=0))*(a+1),b*(ROOT+(a<0))*a
@lru_cache(1)
def kH(a,f):
 b,e,j,l=h1(a);i,m,n,k=h1(f);c,h,d=gY((b-n)//en,(e-k)//en);g=gY((i-j)//en,(m-l)//en)[0];return c,g,h,d
def ki(y,d,l,aa,f,C,z):
 K,a3=aa;m,A=divmod(hf(d,l,f,C,z),E);m-=K;L,W=kE(A,f,C,z);a5=j7(A,f)
 if f==1:(h,q,p,o,r),(j,i,k)=j8(y,d,l)
 else:U,Z=jM(f,C,z);h,q,p,o,r=hs(y,l,d,U,5);j,i,k=hs(y,d,l,Z,3)
 g,s,G,M=kH(d,l)
 if g:h=h[:-1]+(h[15]-g,);q=q[:-1]+(q[15]-g,);p=p[:-1]+(p[15]-g,);o=o[:-1]+(o[15]-g,);r=r[:-1]+(r[15]-g,)
 if s:j=j[:-1]+(j[15]-s,);i=i[:-1]+(i[15]-s,);k=k[:-1]+(k[15]-s,)
 F=[];H=None;O=[]
 for w,e in a5:
  if m+w==-K:u,D=l8(A,f,w);H=(m+w,e,u,[(d,n.numerator,n.denominator<<34)for d,n in enumerate(D)if n])
  else:O.append((m+w,*e[3:]))
 for(a2,N,a1),x in zip(a3,(G,G,G,M,M)):
  t=0;b=a2[m]
  for I,a0,a8,a6,e in O:c=N[I];t+=c[0]*a0+c[1]*a8+c[2]*a6+c[3]*e
  if H is not None:
   I,e,u,D=H;c=N[I]
   if u:
    b=list(b)
    for a4,Q in enumerate(a1):
     if Q:
      for n,a7,B in D:
       J,v=divmod(Q*a7,B)
       if 2*v>B or(2*v==B and J&1):J+=1
       b[8*a4+n]+=J
    a9(max(map(abs,b))<=l7,'kink digit');t+=c[0]*u+sumprod(c[1:],e[1:]);x+=1
   else:t+=sumprod(c,e)
  x+=t>>g4
  if not any(b):
   F.append((0,)*15+(x,));continue
  if f==1:R=sumprod(L,b[47::-1]);P=map(abs,hE(b))
  else:R=sumprod(L,b);P=map(abs,b)
  a=kF(R.to_bytes(336,'little',signed=True));V=abs(a[0])+abs(a[2])+abs(a[5])+abs(a[9])+abs(a[14])+abs(a[20]);v=x-(-sumprod(W,P)>>64)+V;F.append((a[15],a[10],a[16],a[6],a[11],a[17],a[3],a[7],a[12],a[18],a[1],a[4],a[8],a[13],a[19],v))
 S,ab,T,X,Y=F;return h,q,p,o,r,S,ab,X,Y,j,i,k,T
def eP(g):
 b,c,h,j,q,v,p,n,a,d,e,w,o,M,r,t=g;b,c,h=abs(b),abs(c),abs(h)
 if h>c:c,h=h,c
 if b>=c+h:x=180*b
 elif h:x=180*b+d1(15*((c+h-b)**3-max(0,c-h-b)**3),c*h)
 else:x=90*c+d1(90*b*b,c)
 return(x+180*t+60*(abs(j)+abs(v))+45*(abs(q)+abs(p)+abs(d))+30*(abs(n)+abs(a))+36*(abs(e)+abs(r))+23*(abs(w)+abs(M))+20*abs(o))
def e1(f):
 b,c,h,j,q,v,p,n,a,d,e,w,o,M,r,k=f;return-b,-c,-h,-j,-q,-v,-p,-n,-a,-d,-e,-w,-o,-M,-r,k
def eo(f):return sumprod((360,180,180,120,90,120,90,60,60,90,72,45,40,45,72,0),map(abs,f))
def hj(f,l):return fV(hk(f),f[15],eo(f),l)
def hk(u):
 a,g,j,k,t,o,m,l,f,h,i,p,b,e,n,v=u;c=k+o;d=i+n;q=525*a+175*c+105*(b+d);s=315*a+105*c+63*d+75*b;r=105*t+63*(p+e);return(1575*a+525*c+315*d+175*b,525*g+315*m+175*f,525*j+315*h+175*l,q+140*k+120*i,175*t+105*(p+e),q+140*o+120*n,315*g+225*m+105*f,175*j+105*(h+l),175*g+105*(m+f),315*j+225*h+105*l,s+120*k+112*i,r+12*p,175*a+105*c+75*d+63*b,r+12*e,s+120*o+112*n,0)
def fV(d,c,e,a):
 b=a[15];return sumprod(d,a),1575*c*b-(-35*(b*e+c*eo(a))//8)
def df(N):
 w,B,d,S,U,c,C,F,G,h,g,y,a=N;f,b=bX(B,c),bX(d,C);e=bX(C,c);k,l=bF(f);t,x=bF(b);j,D=bF(w);r=k1(w,B,d,S,U,F,G,f,b,e,l,t,D);p=eo(g);v=hk(g)if p else(0,)*16;M,T=fV(v,g[15],p,(d[0]-c[0]-a[0]+b[0],d[1]-c[1]-a[1]+b[1],d[2]-c[2]-a[2]+b[2],d[3]-c[3]-a[3]+b[3],d[4]-c[4]-a[4]+b[4],d[5]-c[5]-a[5]+b[5],d[6]-c[6]-a[6]+b[6],d[7]-c[7]-a[7]+b[7],d[8]-c[8]-a[8]+b[8],d[9]-c[9]-a[9]+b[9],d[10]-c[10]-a[10]+b[10],d[11]-c[11]-a[11]+b[11],d[12]-c[12]-a[12]+b[12],d[13]-c[13]-a[13]+b[13],d[14]-c[14]-a[14]+b[14],d[15]+c[15]+a[15]+b[15]));L,R=fV(v,g[15],p,(3*e[0]-a[0],3*e[1]-a[1],3*e[2]-a[2],3*e[3]-a[3],3*e[4]-a[4],3*e[5]-a[5],3*e[6]-a[6],3*e[7]-a[7],3*e[8]-a[8],3*e[9]-a[9],3*e[10]-a[10],3*e[11]-a[11],3*e[12]-a[12],3*e[13]-a[13],3*e[14]-a[14],3*e[15]+a[15]));O,Q=hj(c,y);H=-(-12*(M+T)//35);K=(4*(L+2*O))//35;J=-(-4*(R+2*Q)//35)+1;q=cX(h)
 if k>=0 or l<=0:P=45*f[0]+15*(f[3]+f[5])+9*(f[10]+f[14])+5*f[12];m=8*abs(P)+360*f[15]
 else:m=2*eP(f)
 if t>=0:i=0
 else:A=45*b[0]+15*(b[3]+b[5])+9*(b[10]+b[14])+5*b[12];i=360*b[15]-8*A if x<=0 else eP(b)-4*A+180*b[15]
 z=bX(y,g);s=m*cX(z)
 if k>=0 or l<=0:o,n=hj(z,f);s=min(s,-(-8*(o+n if k>=0 else n-o)//35))
 u=2*i*cX(g)if i else 0
 if x<=0 and i:o=sumprod(v,b);n=3150*g[15]*b[15]-(-35*(b[15]*p+g[15]*eo(b))//4);u=min(u,-(-8*(n-2*o)//35))
 j=max(1,j);E=-(-(m*min(j,max(l,-k))+i*min(j,max(0,-t)))*q//j)
 if r:I=-(-(45*h[0]+15*(h[3]+h[5])+9*(h[10]+h[14])+5*h[12])//45)+h[15];r*=min(q,I)*360
 return H,K,J,m*q,i*q,r,s,u,E
kI=360*aS**2
def ht(a):return max(a-7*GRID,-7*GRID if a>=0 else 0),min(22*GRID,a+7*GRID+1)
def jn(G):
 q,w,B,h,D,F,c,C,d,A,a,f,b,g,E,i=G;l=4*h+a;j=8*w+2*c;k=8*w+6*c;m=8*h+4*a;p=4*h+6*a;r=6*c;v=2*a;t=a>>4;e=2*C;o=4*D+f;n=4*D+3*f;u=4*C;s=3*f;x=f>>3;y=b>>2;z=g>>1;i+=15;return((q+((l+j)>>4),(k+m)>>4,B+((e+o)>>3),(p+r)>>4,(n+u)>>3,F+((b+2*d)>>2),(c+v)>>3,(e+s)>>3,(d+b)>>1,A+(g>>1),t,x,y,z,E,i),(q+((l-j)>>4),(k-m)>>4,B+((e-o)>>3),(p-r)>>4,(n-u)>>3,F+((b-2*d)>>2),(c-v)>>3,(e-s)>>3,(d-b)>>1,A+(-g>>1),t,x,y,z,E,i))
def jo(G):
 q,B,w,F,D,h,A,d,C,c,E,g,b,f,a,i=G;l=4*h+a;j=8*w+2*c;k=8*w+6*c;m=8*h+4*a;p=4*h+6*a;r=6*c;v=2*a;t=a>>4;e=2*C;o=4*D+f;n=4*D+3*f;u=4*C;s=3*f;x=f>>3;y=b>>2;z=g>>1;i+=15;return((q+((l+j)>>4),B+((e+o)>>3),(k+m)>>4,F+((b+2*d)>>2),(n+u)>>3,(p+r)>>4,A+(g>>1),(d+b)>>1,(e+s)>>3,(c+v)>>3,E,z,y,x,t,i),(q+((l-j)>>4),B+((e-o)>>3),(k-m)>>4,F+((b-2*d)>>2),(n-u)>>3,(p-r)>>4,A+(-g>>1),(d-b)>>1,(e-s)>>3,(c-v)>>3,E,z,y,x,t,i))
def kj(a,b):return list(zip(*map(jo if b else jn,a)))
def jq(G):
 E,v,H,g,B,I,f,i,D,F,a,b,e,c,C,h=G;l=16*E+4*g+a;j=8*v+2*f;k=8*v+6*f;m=8*g+4*a;q=4*g+6*a;r=6*f;z=2*f;u=4*a;o=8*H+2*i;p=4*B+b;n=4*B+3*b;t=4*i;A=2*i;s=3*b;w=4*I+e;d=2*D;x=2*e;y=2*F;h+=15;return((l+j,k+m,o+p,q+r,n+t,w+d,z+u,A+s,d+x,y+c,a,b,e,c,C,h),(l-j,k-m,o-p,q-r,n-t,w-d,z-u,A-s,d-x,y-c,a,b,e,c,C,h))
def h5(G):
 F,H,v,J,E,g,A,c,d,b,I,f,h,e,a,D=G;k=F+g+a;i=v+b;j=v+3*b;l=2*g+4*a;p=g+6*a;q=3*b;u=4*a;s=a>>4;n=H+d;o=E+e;m=E+3*e;t=2*d;r=3*e;w=e>>4;z=J+h;B=2*h;x=h>>4;y=f>>4;C=I>>4;return(((k+i)>>4,(n+o)>>4,(j+l)>>4,(z+c)>>4,(m+t)>>4,(p+q)>>4,(A+f)>>4,(c+B)>>4,(d+r)>>4,(b+u)>>4,C,y,x,w,s,D),((k-i)>>4,(n-o)>>4,(j-l)>>4,(z-c)>>4,(m-t)>>4,(p-q)>>4,(A-f)>>4,(c-B)>>4,(d-r)>>4,(b-u)>>4,C,y,x,w,s,D))
def jD(h):
 b,c=zip(*map(jq,h));return list(zip(*map(h5,b)))+list(zip(*map(h5,c)))
hX=4096;jE=';9DXVqFn$0Z~gt^Av1%rq>Z!1+9k>6cFHj-&yJaF8SLGu40Q%brrdWGNqDLD-Gih}6&ZQYUXzN8Ngd1a<-a_Gk->fN%@=^yijB}<sIFh@n6dIPpPSoR;@f&%iscOLdeelPbAn;XA(=?mxLSXh4;H`k!JO?=AhW0y@%+b&HiCDEt8DMuwMJ6P9Yhx#Kr2moiq=EByOml=5)4n#k%OFl84UmX+)*d8ark<xtN&BegZ(Q@nj%Eb$y}QBXGz(<f+-KObgbnB&E3$%#WB_s;qbYZ?Ic#`<Q(Tg#W9AHANap#-??-prpRJ6g=GhSna5cf@3j8$aE-Yi75tg33OOD|h%@oESUAzS;@TiIWL;`Z{?g=&TXS8fl@!J#yU@HuGoCR~3E;T?u-PE9eBo2-+#FF(ytTXXK;@*cK<~?)QcjH=7e&mOLt%ziHCeI@wRAaF0@(5FcvH`<<uX5G(!=voym&L$y{<Z-)$Q&bq8DgQrvl97Q&R))0xNm!oX;;xmhY)L8U?SmB$D)OY!r@N9)g2>)TP5-Sy5yO0vTp-q&hh>g%9lSN{W=<CE$2yBZ^ZA4lsAbP`{OO$G`{V=Bl63up!TXob~rBJ%Tt>`xJG--4g)L%^tuu<>gk#<)YEe&`5QG1>F|iXM`IhmEO4MBuV<h-eZ4mgI%|uYO!vAD6f^Z7kb^+#=y8&3yJ?(M~<a{umVyVj@QqNuUInAmv*jFVXm`Eq4o{su8}9s(b7ez*la3$B?iJDZlDJ()NM3r@%b>7PMimg73i-lPn&9MhvPwq+ad;rHMg-Uu!g3P{1WcnpNzlxQI_aUbzH{1FqC9GnSnpyj<9;t-7)j^su%D;j_X;@ChZ$n%8hlV|NOV^FW4asxr?5eT!1PN&l)z*;<LaKN;^ThS$xWEYoZtU6Drr<hskFEboD!L9{^A|<tD%$k&;dFh*m>j!Yns1F!dtJ^9ck62<W5L>PrFL<MM_|NtuS{DMdHUZBJA7-7bnsFXwz@30FRsa=~lEy}opoEmZ_G@P>7u{nQ&P2<u-I_1K{P;k=Z2uON4Pl9`GA3*w$r9;tLrg&&#J#U%y6@OBgTkSUom(e}|CDJyP*^I6mzHzeN&l7YxNkimt-!m5gFo8M7sA2+E8Td(lxjF2y_FCXpP9*OC2g)I3C<x4dKW7OTZs>he5NyL{;<}D?FnlL-tgK$oBzL07fghH$c%N0c=dmZ)!JF;TkU3?ZOdj)$0Fr%vMl;%C2YsdwZ|AB63krS+z=KdTLKQj2!kpAerRr*{d%jP;!Wl>^(kqSKrYWJ3#zVVgf+F0v`HQ&8Er4SBrL$!g}$Vie0$K)JrNVuoKMq%p)vl5Y_1@1m`JHA{Qej$G-LE@fKjB?FIN2l9)zEQ`N#`rV(6ulZUerEoXS55l+?~a+n@VD<4#1a|SOW`uYGdm(mHkt$wuVt^zFD9pR>ziZ;DU%|~D*yLX24)D`!6aEO0iaoO;Dq)9q$yGjhQp2Sx+l6u0K$x~!k!P%*N!1$Qg5ao4l3pe@8tn{=RGg~mk$vF_TTCgtc`<DT#fB*m2gWA%W{qJNOv!kn?}CnV@o-#)2>icO&{Dd<iDyD<Mu{G6d{~HW%I`f8PvDre;9ywL;ZFA?2+oiCf7MLpLo5nAUt+S8xcH=@gMzflKp~I^OAxgpN<1Q1lww%D_<RmsEHwi+y0oKK&aHrRwOw{N=&(OZwJduia6nq{&0%-Ow9to$vsP!tiJi<y?umr;j)RVI;*QwX>P^k;q;KqHqTR1!;mQ!ZH@NX7tGnUpj<pgw|!=z-Ry+vc3rP2a~+(xz8}8vBkCqe-qwN~>aj6OZa{p9#=o%Q9Tk~9l0C@qlG!K(SlKXcv8UX474rryA!(@kpTua|;-|4c>fgw%QpVA}ee=|eDd07$57z`IYRh#X-_d!xsz!kl;tC%-eA?$(M!)UK5LJy}Ujxy)XXn1>l+m@LoqYMGrJ9AG9hFNBW2pb(Ty99KJd3K+xQH3@9G9vU{BJ3kIK;*;y^DwGMZ>Q25Rp;wK{Q$uVSip1f+#sYLL(d{Ta7i&<GXnhjXeQ@8{JY=WJ#U;>vo@X69Uz{?th{wcTxvmJ-+sem3in|m9gqQN4MAN1u6f4v@7esZcPb-FM`kTBt!og|DPJ;n*&*s3{N!FY_t*ZMFxQt=X@|Q+)!g#1Jp)eqsFx<7qKHR5DNa>nN??Rd%5J4z)4k5{1kH|=y9|pBEe10)Jp_L<HK`!7F!MwM?{SO8mZDxCz4XfI;&-fzmeFG=UaI@*0#FttVA4%E{~H-&csD?N&XKN`IX#%Kn9u9iOT~O?dZ*604*@Fh{KNFjDx+L$s{m`B9)Si_DaED00<RJ%1F#1bX1Noj>X@^NS8HWNSn5A6xR(^-(fg9aUh&vIfw630SEw*n6B_{T&%FH=vX!lTuCm88f;}Y+5}Q1(Pm9l=}E}mFZ(+6Pd+z@nKAFdu&@D4$dOUk0or;1_|wdE{K(sBGhIkF;0(6NaI)vG`Y#K8l)s<?g};1yVp~k|mF3RDxR1Ek@5Jf$29`zg)<>kFj+@5gfv$e43@J3l(En$qy19PvykGm9yF-{s-WHV$4aGR64x&iP|GMcyFkC<tn1^V(%8VLU@x11@`66V93=r!rgU{ouu7J%h-U@io%q8wu^X`<hg$|I^!rU6SD2>@CSal`{t)(nsn}-fje7>RO<K%lZ;6KlwA|Tzj$&Z;!oDg@U4MaI*@xKrc+Z~)Po4v9u+zkHvwB8&NaEi^7kltl~a@mxuuUsWPS%|Gd)~%Ta+b<~<?63Dx9c|+zw+<}+>{oX%V0z^}Pt){=h|YX|93j<HSm{)vMB5{V%+!fM7}YRGv9bI{TgR=_qBlq)Ie2s6+@B_uvTc#LiKkB}?BZGCQJ_&+;pEU#wnLn>jDZ<z+%5N_-oJy(tcWD^(`9XkluU>Do+_Io(6eaYlEDQ!7?dzPu}uCB5^NE4Pgc+1$aJgG4t*9m*;b=mg+(AoNq!(b`&lF6uEc^PmWrcVonTpqI8_;*!aiSA)XFU<|AJZ2^?}*6|0wPr4+Gmrk{Q`%y&De$F&@`lA^zrtEVY=E@1yT;Fya$;eZAI$zG5fs<6Z{ZG&+VuGUez|Dj(JY_F9nGi;Y|D5?5YguE66g8)y^xDY_RJwrJ~05$k0`A*kEfkkJyo7Rp9Sk^hVVe?hGH$FhW7OMX%%UvH}%#AvqIT>Ihiw+aaXa^4UkXyjH@@?if%EEc;F4;4oO(*tq^>f@|d&4X6|E0igoCSK`AaEp0!=ka%iw0_9k+Ak+Kb{+#mI`QXqx2Utd=n2yTSqN&(-)kHLaAB;ScM^uGJ`->op1)x5@rMcMU`Zz|GY8@VPz{Lp`DYD6nGs>)mE}Ep7m#_9*IsTxTdcyqZ#7$150F!YfwnzfFb~t#&W;xHS#}rAPif)L-G!)rfDOEV4q_fFR*zthd<Gy{=FlRH-7yoocT-XI7ti)WM^?Fc0nNy&uT{6#NK>0hAz<K<qj_i1J=PaGQEkj<e>MC|oV}CRjNE#52}Bpdoh-)Oo=921%wyvuFDKFlzk!8+NpqeVL&Qu9f>;`bS4x*Nq*-P3P73B59E$M#Fi8A2I;TmT$w+a~fl27Nu*B)jqDdioY{9`tUmEfr_L+QAQ%t4{SQ*zR>)mk<e#>eNW8GFHB1Ba(mKZmy3o{7bOK()J3sP`)7jL9Xe2CAsf`W<D-_4!OD1S^=y%6cE2+xuvr))foT0Y5=cK7bKecm(u6cZv&%gsr-$#vixC0!@sokr>+MjMXJ=rK!wh5xSxgl%9HB5{7AlT#I@2>FyO{@c6-LtpJ>oSVK&nZ-1#dFqM%a$BWVgNcl*pJfY)Eg2quU`mZdT~)V$5#M-Kw_rVZS*hr8gYE#I7`L28&p>J@zz((aL?iI<)6;OQi%kUQvg_zx*)PUgT6=X?<wUfF`(>J|D@DO2WSDhmmf5I;l<L@UXFy4Nh&$&B`!j`L$fD(@H(zQ0@6NY0d9+}xD+PDQXsjj0VmvfUYKs{9+q4Pot?u#T?C^42Js@A~CJ(q9)l+j`$s{CoQ0AinW5FtcyVmD~iO0hdsZdJ6(kW>B?Qho(<NLB2D1#`Y<RKI0EEux+t_`uveVP%0aD+J5^s)IgW=gy34v!4<D(zv>E|nx4C*w_V-s^pUUlk=Mh33fOW@t4>F@c58jb)0ngXn;rA(0ZQ@I;hc>#V1pi<H>fK9l((kzVkE?vs=8UMf0%*@DDKn?l>vK#PF9WI=cP_=LX@evj*&py(SXZ_j_sfO=6(M%l-(F<}$+FdP5O%T?o$lJasb$-i_Fc>s!mpnj3fTJJLN#O$*7Z=)#IK(qZJBOe!kD_6(C<qzEqskL&tT2ys*Yo_hkz(dh{rq$iMcfGpfPw|go%<`Q*6&ZF=1+B5IOI!z)a7k)B76cZ$)R^3xtxx^s-4)*DADLjOy9eNG`A<>v+Q65Dz!_DcIpN8qeGj#$&9eTp+iP;zR3d3jPB{o`B}5aafTf+^3WOq{z(`jV5T56o2a2>zKiu0~+U8w+<Q_#QU>lR|?G&q()oc&k3<(VAz&KBcNE~-zuQ2!63jn_Di`Fwk@PV{<LT9^R@zds6q;ve+TzQ1)YoTQ?F{D51C1LYkQ(LAmZu6|HeySub{5y><6mrwBvx2k}9P%vkxup<ov#a@L?{HLS)^lu+W`h(77b_oSQILgWR_a3xoq~tAy83_nzQ`BIuEa^Gz&w?S<#Wox2$T6yfAHW5_R3+o&E4@AbXvWMySPI?TnsYA2A0pM8>9isqzSUCK|$^dTbIZFN;&>nRm%eV%NFp^gwj9p6AgSE5pMHl1qNmvdyZ>6qs>l9N*G7<9x&na?T$eEJ6R3WD+7DEFny_hPfu9BBc)ax{MQ$lAk^t@!Y+IXDtN)cJB7qj2LuaXqKQh3b`u99XF?hmu5(`q*CzXb92B~gRjc7`-M_QeQrtGeq9fsw%|yQ8EErV#J+2vCNo9Gt<>g4^Qr+?&-JTaQ?m^Y);ezH!HgPNxq6^Z){<F{CFu1k%lbNk?=Ry%}2cvthw(UWuFX=6Z9D51mzhP+Cs)i^wlAjj}?u?MPd>GaXr5+?c>IX7IV+!d`i~!k;nxwpP&U_#ki0lfRSfW6zG}ce~A~RFhngQG3*pHVcAErnU;tQ7D1;3YifdSTMRV^ZQqBJJ~&T&*VjwbI=ynX#PNk37gk}7rTd3lI|hZWUUA+w*7Lq(wD-|fP8fx@#xvUdc~<Xj0xN+BheBA6X|QsO2Z`LunFQ1^fkFKtG!*_o+4+2$-t8usF8%X1v(Q07T>!TbOsKC=E2uya6Nxd9ly;Zr2;gWSC^o<DyH{w65&YEEjG4g%Xvlq2>gYnjJ=ik6&nZL?Tj3hD9SCUKasJ6=j4%{?*Zd42|HI=<XIR_qcuO2UH+K6u|u!Pay58iTX-$kh3n6NdV|ew(d-**^W<Q8g}4Vw>)dGRj9p!@Zoi#nMLeHp~bK@<nEwVfP>ne)ZZxdswW3aCcT62&$Ko!4}~H$nhXm0=1-a^uJrOPvQOTu$e($vA(u&A4DZuLd~=@A$-K-h)wc3J~$mX3xymQcdTv4D40C)ygKCV4Za-N(4E!be@FXPiOHNd9zG2LQ`>9?^N5B18R99-27Mq@ZLia>(l_1w|3Oh&{2C-*D$Tua@*s&f??0aP-k+qC_igG>Dn01n5LMKPrzc~+z|8#lVoDAO;>CQh?-SIB!SndRDlMb=bmZZHGEJ@D_64rWQv2WY_Gp=QCW1KEE!%(O|E?Ktz>C1jP*hZ=R@BEz$)y<z%A`NrM`0<*Q-_xMPmaL2zJ7Y-zo!tuqTTo7G`UFg!rD?aLYF(;o>s~2eHH(4tVn{Fm_Gkdqq`4P!6Obxhcf5bUoM7~=R;SG2+Nq^oHrmd06aDCwIS4JJ0OlkhKsMr4R6eYEJ+(W>>exqAx*vOo_)zsg2|R}=3Z!_RWgzT4GIgWvKO0eZXx7KRm?2g;8+iV{V`vS$q8nq*tag1U_JrQs^daO={kdx3-1s8S}kc}BUG`T3|N%Q`#XNUz4I%Eb!Aq3?|f~?DgF@YI2t0des$jI1-~h+>H;k|;fl=c5%xcS$0XQr&&Cp}^XYktfgn@s`AgYU--2^RlY|!n5m4Pe$-<;FQ8c+X-oaHF_mm3YKy;_fU`?ntze@%iYMh6M{xH&c8P#3)M*lqLk6=obb$X?`$US-ukmyM{9(fK96o_gT;y}xz156ruu4%liE~Rc?ptCVfezYCER*YhNG+p&U*I%|x5**`ftS4n`&%_Zmy?nptS_8C6X_PRZ2baL&``{;O#MRH?C4~;Msf5vm!e}}u%np__b2!V265i3<Az45`xye|xW0c#;EYoi~+T5Ura5RA>7!RCSVYz4AiF>T<mI-^>V(S5XT1R!%(&;NeDI4!>Y?NGeXBMg43yzKKyEU@@S|7$s?nvg7O6U?^0hsqXXDjhz`lPNYjoTpVc1VmL5kIpJ4&)Z>zc<VAR+l)YEl@wlA#<o+>cOE|8X~|+o9r)(;Vq=3U7Xaug!M62)XiN(e~{^(IWtIQJGZ&e{(6>_tnwy|ZGARytoxAwL1nFy{5V$MvTGoQ<!ugT2&frYKR)E1ZqosC_ROFY<Vh_P)>?KA^eyWi6)GUukM2$qmL~t|U`8Q~E9-0UiW3gW6+7M6onBcVahT^|BNP>ouEoV*)((|jK(Y#*u0SQWN#Qp)iH_(DNXQp3vhSPx`FLw-ATIwBo~<h_#48(C$xg~A{b``bq6n0qi_7b{zyy0M7`1rmi}af%x2gc%YAqE`k=`L)PWyI$O6#DMEZ1*8`bcIOnIV8)ge7EZAeL@vq0_gPP&%iY>#-=9Jlssns^W8kbs+7Th{_zdU1xP?KNkexjK)h(@O(57n9^s$<{TQ_tEq$2zyc%kQ;dLGo!LNG$eSmrQfTjsbhd^mCkk)f?cP$Zl<ZvzXk-X~(=`I=uSKJgo+36*Vtr$`7Af*HU7;k!1Jl`2Lx8#3m4bB_WtXX@Ar5i{a^oOoTTe`8Ip<@=3EX?`h}QC(KFVx-+y{UVB!)x%Tl6_8CAyLJ6<HV!g;OT@MQqI>i4<{zw0~H_VPc`1s^Hs5HAdup2FuY<ZFtw_yG`;nkV}urc0T+zTp$U!?GQr94uB=AU(5OPh^-Cwz2wq1cQ0}n9<|2Ku<FOn*y+l58vTk+<R1^=APao>_hSVUVx=FqT{yX&P@*M{K)JkV-F8Bt$^JhWCJhW3TdgotE@;1vAp8DVJhI>V&oFi2>N>^Tlq=#gDbYqcWYs@4K4pYzhe~FN<JSo|I3~X=mV&Jeczk@kHh=x3s?K)me=DT6_A>&S`RDp&Zx*>%nAh51L4<{wMIdmFx>)Stz*KR$>~X>xF+6N67WLdRb6-Jk#!XQ$)nqiH0{{';bI=62216
@lru_cache(1)
def ju():
 from lzma import FORMAT_RAW,FILTER_LZMA2,decompress;from base64 import b85decode;ey=decompress(b85decode(jE),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2)]);a9(len(ey)==(3*bI+7)//8,'split bits');hY=[(ey[(3*e)//8]>>((3*e)%8))&7 if(3*e)%8<=5 else((ey[(3*e)//8]>>((3*e)%8))|(ey[(3*e)//8+1]<<(8-(3*e)%8)))&7 for e in range(bI)];ba={};e=0
 def et(P):
  nonlocal e;a9(e<bI,'split bits short');c=hY[e];e+=1;a9(c in(0,4,5),'piece symbol')
  if not c:return 0
  a9(P%2==0,'half weight');return(c,et(P//2),et(P//2))
 for a in range(-7*GRID,22*GRID):
  w,k=fU(a);el=[];fW=[(d,1,0,0)for d in range(k-1,w-1,-1)]
  while fW:
   d,n,ay,aL=fW.pop();a9(e<bI,'split bits short');c=hY[e];e+=1;a9(c in(0,1,2,4,5),'split symbol');P=hX//(n*n)
   if c==1:
    a9(n<64,'depth')
    for b in(1,-1):
     for h in(1,-1):fW.append((d,n*2,ay*2+b,aL*2+h))
   elif c==2:a9(n<64,'depth');el.append((d,n,ay,aL,P//4,2,0))
   elif c:a9(P%2==0,'half weight');el.append((d,n,ay,aL,P,c,(c,et(P//2),et(P//2))))
   else:el.append((d,n,ay,aL,P,0,0))
  ba[a]=el
 a9(e==bI,'split bits length');return ba
def jF(p,m,h):
 o,l=fU(h)
 if l<=o:return[0]*9
 u=k0([m(s,h<0)for s in range(h-1,h+3)],h,l-1,l-o,m.cache);b=[0]*9
 def k(j,i,a):
  if not i:
   c=df(j);b[0]+=c[0]*a;b[1]+=c[1]*a;b[2]+=c[2]*a;b[3]+=c[3]*a;b[4]+=c[4]*a;b[5]+=c[5]*a;b[6]+=c[6]*a;b[7]+=c[7]*a;b[8]+=c[8]*a;return
  t,w=kj(j,i[0]-4);k(t,i[1],a//2);k(w,i[2],a//2)
 for v,x,r,q,a,n,i in ju()[h]:
  j=ki(p,h,v,u,x,r,q)
  if n==2:g,d,f,e=[df(y)for y in jD(j)];b[0]+=(g[0]+d[0]+f[0]+e[0])*a;b[1]+=(g[1]+d[1]+f[1]+e[1])*a;b[2]+=(g[2]+d[2]+f[2]+e[2])*a;b[3]+=(g[3]+d[3]+f[3]+e[3])*a;b[4]+=(g[4]+d[4]+f[4]+e[4])*a;b[5]+=(g[5]+d[5]+f[5]+e[5])*a;b[6]+=(g[6]+d[6]+f[6]+e[6])*a;b[7]+=(g[7]+d[7]+f[7]+e[7])*a;b[8]+=(g[8]+d[8]+f[8]+e[8])*a
  elif n:k(j,i,a)
  else:c=df(j);b[0]+=c[0]*a;b[1]+=c[1]*a;b[2]+=c[2]*a;b[3]+=c[3]*a;b[4]+=c[4]*a;b[5]+=c[5]*a;b[6]+=c[6]*a;b[7]+=c[7]*a;b[8]+=c[8]*a
 return b
fa=597
@ij
def fU(a):
 w,k=ht(a);b=k;c=w
 for d in range(w,k):
  u=max(0,abs(292893*(a+d+1)-711600*GRID)-293893);g=1707106*max(0,abs(a-d)-1)
  if u*u+g*g<=(20000*fa*GRID)**2:
   if d<b:b=d
   c=d+1
 return(b,c)if b<c else(w,w)
def jv():
 a9(480<=fa<=597,'disk');return R(7*(expneg(fa*fa*E//20000)+2),12*E)
def closure_lb(a1=None):
 from operator import mul
 if a1 is None:a1=state(Path(__file__).with_name('witness.b85').read_bytes())
 for n in a1.values():
  if min(n[0])<0 or min(n[1])<0 or min(n[2])<0:raise ValueError('neg')
 l=GRID;j=1<<30;C=ROOT;B=ROOT+1;eC=PI+4;eY=GAM-4;eX=GAM+4;dE=-T.numerator;cz=T.denominator;ad=E*j;c=range;p=(0,1);f=lambda H,y:-(-H//y);U=(2*E-B)*dE//(2*cz);M=f((2*E-C)*dE,2*cz);dA=f(2*E-C,2);dB=(2*E-B)//2;eB=f(2*E+B,2);eL=(T.numerator*E)//cz;eK=f(T.numerator*E,cz);cS=lambda P:0 if P>=32*E else max(0,expneg(P)-16);fb=lambda P:E if P<=0 else(expneg(32*E)+16 if P>=32*E else min(E,expneg(P)+16));cc=lambda H,y,w,ab:(H+4*y+w,4*y+2*w,2*y+4*w,y+4*w+ab);ac=lambda fw,aj,n=0:[[n]*aj for bk in c(fw)]
 def ea(H,y,w,ab):ek=H+y;bh=y+w;u=w+ab;cG=ek+bh;n=bh+u;aj=cG+n;return(8*H,4*ek,2*cG,aj),(aj,2*n,4*u,8*ab)
 def J(en):
  em,eo=zip(*(ea(*u)for u in en));bi=[[0,0],[0,0]]
  for g,cd in enumerate((em,eo)):w=[ea(cd[0][q],cd[1][q],cd[2][q],cd[3][q])for q in c(4)];bi[0][g]=[[w[q][0][u]for q in c(4)]for u in c(4)];bi[1][g]=[[w[q][1][u]for q in c(4)]for u in c(4)]
  return bi
 def ar(aj,dm,dX=0):
  cb=j;bG=0;aN=0
  for aS,aa in zip(aj,dm):
   for P,ej in zip(aS,aa):
    if P>0:
     aN=1;bh,u=divmod(ej*j,P)
     if bh<cb:cb=bh
     cl=bh+1 if u else bh
     if cl>bG:bG=cl
    elif ej>0:bG=j
  return(min(j,cb)if aN else 0,min(j,bG)if aN else j)if dX==0 else(min(j,cb)if aN else 0)if dX==1 else(min(j,bG)if aN else j)
 def bP(d,g,di=1,cP=1):
  aS=[];aa=[]
  for fa in(-1,0,1,2):
   n=a1.get((d+fa,di))
   if n is None:aS.append((0,0,0,0));aa.append((0,0,0,0))
   else:aN,fg=n[0],n[cP];dW=len(aN);aS.append(cc(*(aN[g+bd+1]if 0<=g+bd+1<dW else 0 for bd in(-1,0,1,2))));aa.append(cc(*(fg[g+bd+1]if 0<=g+bd+1<dW else 0 for bd in(-1,0,1,2))))
  az=ac(4,4);av=ac(4,4)
  for w in c(4):
   fl=cc(aS[0][w],aS[1][w],aS[2][w],aS[3][w]);fj=cc(aa[0][w],aa[1][w],aa[2][w],aa[3][w])
   for u in c(4):az[u][w]=fl[u];av[u][w]=fj[u]
  return az,av
 def at(H,cp=7,fc=min):
  ei=[H];w=H
  for bk in c(cp):w=list(map(fc,w[:-1],w[1:]));ei.append(w)
  return ei
 O=lambda H,aj=7:(lambda a:(a,[P[::-1]for P in a]))(at(H,aj))
 def aP(aA,bx,cr,bM,b0,bC,b,a9,bT):ce=max(a9,-b-cr,b+bC-b0);ch=min(bT,len(bx)-b-cr,b+bC);return sumprod(aA[ce:ch],map(mul,bx[b+cr+ce:b+cr+ch],bM[b0-b-bC+ce:b0-b-bC+ch]))if ch>ce else 0
 bn=lambda aA,bx,bM,b0,b,a9,bT:aP(aA,bx,0,bM,b0,0,b,a9,bT);cO=lambda aA,bx,bM,b0,bC,b,a9,bT:aP(aA,bx,0,bM,b0,bC,b,a9,bT);a7=lambda S:[P for P in S for bk in p];cJ=lambda S:[P for P in S for bk in(0,1,2,3)];ae=16*l;e=8*l;m=4*l;z=2*l;dQ=f(7*l,4);dq=4*l;b7=dQ*8;dw=dq*8;b5=ac(b7,dw);bq=ac(b7,dw,j);ds=ac(ae,2*ae)
 for d in c(-dQ,0):
  for g in c(dq):
   az,av=bP(d,g);aR,ax=J(az),J(av)
   for K in p:
    for N in p:
     aZ,bf=J(aR[K][N]),J(ax[K][N])
     if g<2*l:
      for a0 in p:
       for X in p:
        cn,cj=J(aZ[a0][X]),J(bf[a0][X])
        for aE in p:
         D=8*d+4*K+2*a0+aE+b7
         for aF in p:
          F=8*g+4*N+2*X+aF;b5[D][F],bq[D][F]=ar(cn[aE][aF],cj[aE][aF])
          if d>=-l:
           eq,es=J(cn[aE][aF]),J(cj[aE][aF]);fh=2*(D-b7+e);fk=2*F
           for cH in p:
            for cL in p:ds[fh+cH][fk+cL]=ar(eq[cH][cL],es[cH][cL],1)
     else:
      for a0 in p:
       D=8*d+4*K+2*a0+b7
       for X in p:F=8*g+4*N+2*X;bB,cl=ar(aZ[a0][X],bf[a0][X]);b5[D][F]=b5[D][F+1]=b5[D+1][F]=b5[D+1][F+1]=bB;bq[D][F]=bq[D][F+1]=bq[D+1][F]=bq[D+1][F+1]=cl
 dR=6*l;dr=12*l;dv=dR*4;ex=dr*4;aC=ac(dv,ex);dt=ac(2*e,2*e)
 for d in c(dR):
  for g in c(dr):
   if abs(d-g)>8*l:continue
   az,av=bP(d,g)
   if g<4*l and d<4*l:
    aR,ax=J(az),J(av)
    for K in p:
     for N in p:
      aZ,bf=J(aR[K][N]),J(ax[K][N])
      for a0 in p:
       D=4*d+2*K+a0
       for X in p:
        F=4*g+2*N+X
        if d<2*l and g<2*l:
         cn,cj=J(aZ[a0][X]),J(bf[a0][X]);de=j
         for aE in p:
          for aF in p:
           cI=ar(cn[aE][aF],cj[aE][aF],1);dt[2*D+aE][2*F+aF]=cI
           if cI<de:de=cI
         aC[D][F]=de
        else:aC[D][F]=ar(aZ[a0][X],bf[a0][X],1)
   elif d<5*l and g<6*l:
    aR,ax=J(az),J(av)
    for K in p:
     for N in p:bB=ar(aR[K][N],ax[K][N],1);D=4*d+2*K;F=4*g+2*N;aC[D][F]=aC[D][F+1]=aC[D+1][F]=aC[D+1][F+1]=bB
   else:
    bB=ar(az,av,1)
    if bB:
     for by in c(4):
      S=aC[4*d+by]
      for a8 in c(4):S[4*g+a8]=bB
 def am(cm,e9,dU,di,cP,dp=0):
  q=4 if dp else 2;dk=ac((e9-cm)*q,dU*q,j)
  for d in c(cm,e9):
   for g in c(dU):
    az,av=bP(d,g,di,cP);aR,ax=J(az),J(av)
    for K in p:
     for N in p:
      if dp:
       aZ,bf=J(aR[K][N]),J(ax[K][N])
       for a0 in p:
        for X in p:dk[4*(d-cm)+2*K+a0][4*g+2*N+X]=ar(aZ[a0][X],bf[a0][X],2)
      else:dk[2*(d-cm)+K][2*g+N]=ar(aR[K][N],ax[K][N],2)
  return dk
 dJ=am(-2*l,0,6*l,1,1);dF=am(-2*l,0,6*l,1,2);eT=[[ar(*bP(d,g,1,1),2)for g in c(6*l)]for d in c(-6*l,0)];eM=[[ar(*bP(d,g,1,2),2)for g in c(6*l)]for d in c(-6*l,0)];d0=3*z;dL=am(0,3*l,6*l,1,1);dH=am(0,3*l,6*l,1,2);dK=am(0,3*l,6*l,0,1);dG=am(0,3*l,6*l,0,2);bb=(3*l)//2;ak=4*l;eU=am(-bb,0,ak,1,1,1);eN=am(-bb,0,ak,1,2,1);eW=am(0,bb,ak,1,1,1);f7=am(0,bb,ak,1,2,1);eV=am(0,bb,ak,0,1,1);f6=am(0,bb,ak,0,2,1);x=6*e;bo=x//2;bp=8*e;eQ=4*ae;db=[(2*eY*sum(cS(f((4*q+aj)**2*E,2*bp*bp))for aj in c(1,5)))//(bp*E)for q in c(2*x)];a3=[db[2*q]+db[2*q+1]for q in c(x)];f4=[f(2*eX*sum(fb(((8*q+aj)**2*E)//(2*bp*bp))for aj in c(8)),bp*E)for q in c(x)];bJ=[a3[2*q]+a3[2*q+1]for q in c(bo)];bI=[bJ[2*q]+bJ[2*q+1]for q in c(bo//2)];b3=4*e;da=6*b3;f5=10*b3;f8=10*b3;dM=128*eC*e*e
 def dY(aV):
  bi=[]
  for dj in c(-da,f5):ed=dj+aV;fp=eL+((dA if dj<0 else dB)*dj)//(2*b3);fo=eK+f((dB if ed<0 else dA)*ed,2*b3);ef=max(abs(fp),abs(fo));bi.append(cS(f(ef*ef,2*E)))
  return bi
 dZ=lambda fu:[cS(f(((eB*(ab+fu)+2*b3-1)//(2*b3))**2,2*E))for ab in c(f8)];bV=dY(2);eR=dY(3);bW=dZ(1);eS=dZ(2)
 def e7(a2,L,aV,bS=4):
  c6=4*a2;c7=bS*L;bE=c6+c7+da;bj=c7-c6;bw=0;cf,cg=(bV,bW)if aV==1 else(eR,eS)
  for u in((0,1,2,3)if aV==1 else(0,2,4,6)):
   cE=bE+u;ci=bj-u;bw+=cf[cE]*cg[abs(ci)]+cf[cE+1]*cg[abs(ci+1)]
   if bS==4:bw+=cf[cE+2]*cg[abs(ci+2)]+cf[cE+3]*cg[abs(ci+3)]
  return(bw*aV)//dM
 def fe(bK,aO):c6=2*bK;c7=2*aO;bE=c6+c7+da;bj=c7-c6;return(bV[bE]*bW[abs(bj)]+bV[bE+1]*bW[abs(bj+1)]+bV[bE+1]*bW[abs(bj-1)]+bV[bE+2]*bW[abs(bj)])//dM
 o=7*e//2;W=b7;aB=ac(o,W);b2=ac(o,W)
 for r in c(W):
  a5,aY=O(b5[r],5);aH=at([0]*x+bq[r]+[j]*x,5,max);cU=[a[::-1]for a in aH];fr=[len(a)for a in aH];L=r-W;cR=(B*L)//e+U;cQ=f(C*(L+1),e)+M
  for G in c(o):
   a2=G-o;t=cR+(-(a2+1)*E)//(2*e);s=cQ+f(-a2*E,2*e)
   if s<=0:continue
   b=(t*e)//E;Q=f(s*e,E);a=Q-b
   if t>0 and a<len(a5):aB[G][r]=bn(a3,a5[a],aY[a],len(a5[a]),b,0,min(x,b))//ad
   if a<len(aH):
    dV=min(x,Q)
    if dV>0:b2[G][r]=min(j,f(aP(f4,aH[a],x,cU[a],fr[a],x,b,0,dV),ad))
 A=o//2;bU=W//2;c0=[[max(b2[2*d][2*g],b2[2*d][2*g+1],b2[2*d+1][2*g],b2[2*d+1][2*g+1])for g in c(bU)]for d in c(A)];dc={};dd={};cA={};f2=[O(ds[u]+a7(b5[(u>>1)+b7-e][2*e:]),5)for u in c(ae)]
 for G in c(W):
  a2=G-W;e0=G>=W-e;an=G>>1
  for r in c(o):
   L=r-o
   if e0 and r>=o-(3*e)//2:
    for a8 in p:
     aO=2*L+a8;cK=0
     for by in p:
      bK=2*a2+by;a5,aY=f2[2*(G-W+e)+by];t=(B*bK)//ae+(-(aO+1)*E)//(2*ae)+U
      if t<=0:continue
      s=f(C*(bK+1),ae)+f(-aO*E,2*ae)+M;b=(t*ae)//E;Q=f(s*ae,E);a=Q-b
      if a<len(a5):
       e8=bn(db,a5[a],aY[a],len(a5[a]),b,0,min(eQ,b))//ad
       if e8:cK+=fe(bK,aO)*e8
     if cK:dc[(G,2*r+a8)]=cK
   else:
    cT=aB[r][G]
    if not cT:continue
    a=e7(a2,L,1)
    if e0:dd[(G,r)]=a*cT
    else:q=(an,r);cA[q]=cA.get(q,0)+a*cT
 cy=dv;ew=2*cy;cX=3*m//2;ev=[O(dt[aW]+a7(aC[aW>>1][2*m:]))for aW in c(2*cX)];f3=[O(a7(aC[g]))for g in c(cy)]
 def cB(Z,Y):
  cC=[0]*ew
  for g in c(cy):
   if g<cX:
    for bd in p:
     aW=2*g+bd;t=(C*aW)//e+Z+U
     if t<=0:continue
     s=f(B*(aW+1),e)+Y+M;b=(t*e)//E;a=f(s*e,E)-b;a5,aY=ev[aW]
     if a<len(a5):cC[aW]=bn(a3,a5[a],aY[a],len(a5[a]),b,0,min(x,b))//ad
   else:
    t=(C*g)//m+Z+U
    if t<=0:continue
    s=f(B*(g+1),m)+Y+M;b=(t*e)//E;a=f(s*e,E)-b;a5,aY=f3[g]
    if a<len(a5):n=bn(a3,a5[a],aY[a],len(a5[a]),b,0,min(x,b))//ad;cC[2*g]=cC[2*g+1]=n
  return cC
 bs=3*z;aK=2*bs;b8=2*aK;cY=min(aK,7*m//4);cZ=2*cY;eZ=A-m;cw=(3*m)//4;br=[None]*o;bX=[None]*b8;b4=[None]*o;bZ=[None]*b8;bY=[None]*b8
 for an in c(A):
  if an>=eZ:
   for ab in p:v=2*an+ab;h=v-o;n=cB((-(h+1)*E)//(2*e),f(-h*E,2*e));br[v]=n;b4[v]=at(n)
  else:n=cB((-(an-A+1)*E)//(2*m),f(-(an-A)*E,2*m));a=at(n);br[2*an]=br[2*an+1]=n;b4[2*an]=b4[2*an+1]=a
 for i in c(aK):
  if i<cw:
   for ab in p:I=2*i+ab;n=cB((-(I+1)*E)//(2*e),f(-I*E,2*e));a,u=O(n);bX[I]=n;bZ[I]=a;bY[I]=u
  else:n=cB((-(i+1)*E)//(2*m),f(-i*E,2*m));a,u=O(n);bX[2*i]=bX[2*i+1]=n;bZ[2*i]=bZ[2*i+1]=a;bY[2*i]=bY[2*i+1]=u
 dD={};dC={};cV={};dI={}
 for h in{y>>1 for bk,y in dc}|{y for bk,y in dd}|{y for bk,y in cA}:dD[h],dC[h]=O([j]*x+[j-q for q in b2[h]]);cV[h]=at(aB[h]);dI[h]=at(b2[h],7,max)
 dT=0;bw=0;du=(3*j)//4
 def eh():
  for(G,aO),au in dc.items():a2=G-W;L=aO-2*o;yield(B*L)//ae+(-(a2+1)*E)//(2*e)+U,f(C*(L+1),ae)+f(-a2*E,2*e)+M,aO>>1,au
  for(G,h),au in dd.items():a2=G-W;L=h-o;yield(B*L)//e+(-(a2+1)*E)//(2*e)+U,f(C*(L+1),e)+f(-a2*E,2*e)+M,h,au
  for(an,h),au in cA.items():a2=an-bU;L=h-o;yield(B*L)//e+(-(a2+1)*E)//(2*m)+U,f(C*(L+1),e)+f(-a2*E,2*m)+M,h,au
 for t,s,h,au in eh():
  b=(t*e)//E;Q=f(s*e,E);a=Q-b;a9=max(0,-b,Q)
  if a<len(b4[h])and a9<x:dT+=(au//j)*(cO(a3,b4[h][a],dC[h][a],len(dD[h][a]),x+W,b,a9,x)//ad)
  if s<0 and a<len(cV[h]):
   cN=cV[h][a];e4=dI[h][a];ay=min(x,-Q);do=0;cq=len(cN)
   for q in c(ay):
    a4=b+q+W;aX=b-1-q+W
    if a4<0 and aX<0:continue
    et=0 if a4<0 or a4>=cq else cN[a4];cF=0 if a4<0 else(j if a4>=cq else e4[a4]);fm=0 if aX<0 or aX>=cq else cN[aX];ee=0 if aX<0 else(j if aX>=cq else e4[aX])
    if cF<=du and ee<=du:
     n=(et+fm)//2-f(2*cF*ee,3*j)
     if n>0:do+=a3[q]*n
   bw+=(au//j)*(do//E)
 ft=3*(dT+bw);b6=A//2;cu=bU//2;f1=[[max(c0[2*d][2*g],c0[2*d][2*g+1],c0[2*d+1][2*g],c0[2*d+1][2*g+1])for g in c(cu)]for d in c(b6)];al=15*l;cv=len(bI);af=cv+al+32;dx=af+cu;ez=af+6*z;bv=(sum(bI)*j)//E
 def co(ah,fn,cp=5):e6=at(ah,cp,max);eg=at(fn,cp,max);eb=[[j-P for P in a]for a in e6];ec=[[j-P for P in a]for a in eg];return eb,[a[::-1]for a in eb],ec,[a[::-1]for a in ec],[[cG-dm for dm,cG in zip(H,y)]for H,y in zip(e6,eg)]
 d8=[None]*al
 for k in c(al):
  b=k-al;fv=(b*E//(2*z)-M)*z//C-1;df=max(0,-fv-cu);aQ=[0]*(af-df)+([j]*df if df else[])+(f1[b+b6]if b>=-b6 else[j]*cu)
  if b>=-4*l:aa=dJ[b+4*l]+[j]*af;c8=dF[b+4*l]+[j]*af
  elif(b//2)+6*l>=0:fd=eT[(b//2)+6*l];fq=eM[(b//2)+6*l];aa=[fd[g>>1]for g in c(6*z)]+[j]*af;c8=[fq[g>>1]for g in c(6*z)]+[j]*af
  else:aa=[j]*(6*z+af);c8=[j]*(6*z+af)
  ah=aQ+aa;d8[k]=co(ah,[max(H,y)for H,y in zip(ah,aQ+c8)])
 eJ=[co(ah,[max(H,y)for H,y in zip(ah,[j]*af+dG[k][::-1]+dH[k]+[j]*af)])for k in c(d0)for ah in([j]*af+dK[k][::-1]+dL[k]+[j]*af,)]
 def bA(aA,bz,ap,be,bQ,aM,fs,er=0):
  dn=(ap*bQ)//E;a=f(be*bQ,E)-dn
  if a>=len(aM[0]):return 0
  a4=dn+fs;bm=len(aM[0][a])-a4
  if er:return(sumprod(aA,map(mul,aM[2][a][a4:a4+bz],aM[1][a][bm:bm+bz]))+sumprod(aA,map(mul,aM[4][a][a4:a4+bz],aM[3][a][bm:bm+bz])))//ad
  return sumprod(aA,map(mul,aM[0][a][a4:a4+bz],aM[1][a][bm:bm+bz]))//ad
 d2=ac(b6,al);d4=ac(bs,al);d7=ac(bs,d0)
 for r in c(b6):
  bO=r-b6;Z=(-(bO+1)*E)//(2*z);Y=f(-bO*E,2*z)
  for k in c(al):b=k-al;ap=(B*b)//z+Z+U;be=f(C*(b+1),z)+Y+M;d2[r][k]=bv if be<=-9*E else bA(bI,cv,ap,be,z,d8[k],dx)
 for i in c(bs):
  Z=(-(i+1)*E)//(2*z);Y=f(-i*E,2*z)
  for k in c(al):b=k-al;ap=(B*b)//z+Z+U;be=f(C*(b+1),z)+Y+M;d4[i][k]=bv if be<=-9*E else bA(bI,cv,ap,be,z,d8[k],dx,1)
  for k in c(d0):
   ap=(C*k)//z+Z+U
   if ap<=3*E:d7[i][k]=bA(bI,cv,ap,f(B*(k+1),z)+Y+M,z,eJ[k],ez,1)
 c2=x+8;ey=al*4;d1=c2+ey;c1=al*2;d3=[a7(d2[d>>1])for d in c(A)];d5=[a7(d4[d>>1])for d in c(aK)];d6=[a7(d7[d>>1])for d in c(aK)];aD=bo+c1+32;dy=aD+bU;eA=aD+6*m;aw=4*bb;d9=[];dz=[]
 for k in c(aw):b=k-aw;aQ=[0]*aD+(c0[b+A]if b>=-A else[j]*bU);aa=eU[k]+a7(dJ[4*l+(b//2)][2*ak:])+[j]*aD;c8=eN[k]+a7(dF[4*l+(b//2)][2*ak:])+[j]*aD;ah=aQ+aa;d9.append(co(ah,[max(H,y)for H,y in zip(ah,aQ+c8)],4));ep=a7(dK[k>>1][2*ak:])[::-1]+eV[k][::-1];ax=eW[k]+a7(dL[k>>1][2*ak:]);eu=a7(dG[k>>1][2*ak:])[::-1]+f6[k][::-1];cF=f7[k]+a7(dH[k>>1][2*ak:]);ah=[j]*aD+ep+ax+[j]*aD;dz.append(co(ah,[max(H,y)for H,y in zip(ah,[j]*aD+eu+cF+[j]*aD)],4))
 dS=A-m;cW=m
 for r in c(dS,A):
  bO=r-A;Z=(-(bO+1)*E)//(2*m);Y=f(-bO*E,2*m)
  for k in c(aw):
   b=k-aw;n=bA(bJ,bo,(B*b)//m+Z+U,f(C*(b+1),m)+Y+M,m,d9[k],dy)
   if n>d3[r][c1-aw+k]:d3[r][c1-aw+k]=n
 for i in c(cW):
  Z=(-(i+1)*E)//(2*m);Y=f(-i*E,2*m)
  for k in c(aw):
   b=k-aw;n=bA(bJ,bo,(B*b)//m+Z+U,f(C*(b+1),m)+Y+M,m,d9[k],dy,1)
   if n>d5[i][c1-aw+k]:d5[i][c1-aw+k]=n
   ap=(C*k)//m+Z+U
   if ap<=3*E:
    n=bA(bJ,bo,ap,f(B*(k+1),m)+Y+M,m,dz[k],eA,1)
    if n>d6[i][k]:d6[i][k]=n
 eE=[O([bv]*c2+cJ(d2[d]))for d in c(b6)];eI=[O([bv]*c2+cJ(d4[d]))for d in c(bs)];eG=[O(cJ(d7[d]))for d in c(bs)];eD=[O([bv]*c2+a7(d3[d]))if d>=dS else eE[d>>1]for d in c(A)];eH=[O([bv]*c2+a7(d5[d]))if d<cW else eI[d>>1]for d in c(aK)];eF=[O(a7(d6[d]))if d<cW else eG[d>>1]for d in c(aK)];eO=[O(aB[d])if any(aB[d])else None for d in c(o)];eP=[O([min(aB[2*d][g],aB[2*d+1][g])for g in c(W)])if any(aB[2*d])and any(aB[2*d+1])else None for d in c(A)]
 def ct(t,s,aH,cU,S,ao,bD=None,cD=None):
  b=(t*e)//E;Q=f(s*e,E);a=Q-b
  if a>=len(aH):return 0
  a9=max(0,-b,Q);e3=cO(a3,aH[a],ao[a],len(S[a]),d1,b,a9,x)if a9<x else 0
  if bD is not None and b>0:aQ=min(x,b);e3+=bn(a3,aH[a],cD[a],len(bD[a]),b,0,aQ)+bn(a3,bD[a],cU[a],len(aH[a]),b,0,aQ)
  return e3//ad
 def e2(t,s,S,ao,ag,f9):
  if s>=0:return 0
  b=(t*e)//E;Q=f(s*e,E);a=Q-b
  if a>=len(ag):return 0
  ay=min(x,-Q);return(aP(a3,ag[a],W,ao[a],len(S[a]),d1,b,0,ay)+aP(a3,S[a],d1,f9[a],len(ag[a]),W,b,0,ay))//ad if ay>0 else 0
 cx=max(0,A-2*m);f0=A-(3*m)//2;dP=A-m;dN=[any(dl)for dl in br];dO=[any(dl)for dl in bX]
 def ck(Z,Y,R,aI,a6,bF):
  for i in c(A):
   S,ao=eD[i]
   if i>=f0:
    for ab in p:
     I=2*i+ab;bR=dN[I];ag=eO[I]
     if not bR and ag is None:continue
     bN=I-o;t=(B*bN)//e+Z+U;s=f(C*(bN+1),e)+Y+M;ca=ct(t,s,b4[I],None,S,ao)if bR else 0;c9=e2(t,s,S,ao,ag[0],ag[1])if(ag and s<0)else 0
     if bF:R[I]=c9;aI[I]=ca
     else:R[I]=ca+c9
   else:
    bR=dN[2*i];ag=eP[i]
    if not bR and ag is None:continue
    bN=i-A;t=(B*bN)//m+Z+U;s=f(C*(bN+1),m)+Y+M;ca=ct(t,s,b4[2*i],None,S,ao)if bR else 0;c9=e2(t,s,S,ao,ag[0],ag[1])if(ag and s<0)else 0
    if bF:R[2*i]=R[2*i+1]=c9;aI[2*i]=aI[2*i+1]=ca
    else:R[2*i]=R[2*i+1]=ca+c9
  for i in c(aK):
   S,ao=eH[i];bD,cD=eF[i]
   if i<m:
    for ab in p:
     I=2*i+ab
     if dO[I]:a6[I]=ct((C*I)//e+Z+U,f(B*(I+1),e)+Y+M,bZ[I],bY[I],S,ao,bD,cD)
   elif dO[2*i]:n=ct((C*i)//m+Z+U,f(B*(i+1),m)+Y+M,bZ[2*i],bY[2*i],S,ao,bD,cD);a6[2*i]=a6[2*i+1]=n
 b9=[None]*o;ba=[None]*o
 for r in c(cx,A):
  if r>=dP:
   for a8 in p:v=2*r+a8;h=v-o;R=[0]*o;a6=[0]*b8;ck((-(h+1)*E)//(2*e),f(-h*E,2*e),R,None,a6,0);b9[v]=R;ba[v]=a6
  else:L=r-A;R=[0]*o;a6=[0]*b8;ck((-(L+1)*E)//(2*m),f(-L*E,2*m),R,None,a6,0);b9[2*r]=b9[2*r+1]=R;ba[2*r]=ba[2*r+1]=a6
 c4=[None]*cZ;bH=[None]*cZ;c3=[None]*cZ
 for V in c(cY):
  if V<cw:
   for a8 in p:h=2*V+a8;R=[0]*o;aI=[0]*o;a6=[0]*b8;ck((-(h+1)*E)//(2*e),f(-h*E,2*e),R,aI,a6,1);c4[h]=R;c3[h]=aI;bH[h]=a6
  else:R=[0]*o;aI=[0]*o;a6=[0]*b8;ck((-(V+1)*E)//(2*m),f(-V*E,2*m),R,aI,a6,1);c4[2*V]=c4[2*V+1]=R;c3[2*V]=c3[2*V+1]=aI;bH[2*V]=bH[2*V+1]=a6
 bc=0;aL=[None]*o;bt=[None]*o;bu=[None]*o
 for r in c(cx,A):
  if r>=dP:
   for a8 in p:
    v=2*r+a8
    if any(b9[v]):aL[v],bt[v]=O(b9[v])
    if any(ba[v]):bu[v]=at(ba[v])
  else:
   v=2*r
   if any(b9[v]):a,u=O(b9[v]);aL[v]=aL[v+1]=a;bt[v]=bt[v+1]=u
   if any(ba[v]):a=at(ba[v]);bu[v]=bu[v+1]=a
 def ff(aG):
  for G in c(cy):
   if G<cX:
    for by in p:
     bl=2*G+by;bg=aG[bl]
     if bg:yield bl,1,bg
   else:
    bg=min(aG[2*G],aG[2*G+1])
    if bg:yield 2*G,2,bg
 def e5(t,s,aU,c5,aT,bF=0,aJ=None,b1=None):
  b=(t*e)//E;Q=f(s*e,E);ai=Q-b
  if ai>=len(aU):return 0
  cs=0
  if s<0:
   ay=min(x,-Q)
   if ay>0:
    if not bF:cs+=aP(a3,aU[ai],o,c5[ai],len(aU[ai]),o,b,0,ay)//ad
    elif aJ is not None:cs+=(aP(a3,aJ[ai],o,c5[ai],len(aU[ai]),o,b,0,ay)+aP(a3,aU[ai],o,b1[ai],len(aJ[ai]),o,b,0,ay))//ad
  if aT is not None:
   a9=max(0,-b,Q)
   if a9<x:cs+=cO(a3,aT[ai],c5[ai],len(aU[ai]),o,b,a9,x)//ad
  return cs
 def bL(aG,cM,bS,e1,aU,c5,aT,bF=0,aJ=None,b1=None):
  bQ=e if bS==4 else ae;cR=((C if e1 else B)*cM)//bQ+U;cQ=f((B if e1 else C)*(cM+1),bQ)+M;el=0
  for bl,aV,bg in ff(aG):
   a=e7(bl,cM,aV,bS)
   if a:el+=((a*bg)//j)*e5(cR+(-(bl+aV)*E)//(2*e),cQ+f(-bl*E,2*e),aU,c5,aT,bF,aJ,b1)
  return el
 for aq in c(2*cx,o):
  if aL[aq]is None:continue
  h=aq-o
  if aq>=o-e:
   for a8 in p:bc+=bL(br[aq],2*h+a8,2,0,aL[aq],bt[aq],bu[aq])
  else:bc+=bL(br[aq],h,4,0,aL[aq],bt[aq],bu[aq])
 for t,s,h,au in eh():
  if h>=2*cx and aL[h]is not None:bc+=(au//j)*e5(t,s,aL[h],bt[h],bu[h])
 for V in c(cY):
  for h in((2*V,)if V>=cw else(2*V,2*V+1)):
   if not any(c4[h]):continue
   dh,dg=O(c4[h]);aT=at(bH[h])if any(bH[h])else None;aJ,b1=O(c3[h])if any(c3[h])else(None,None);aG=bX[h]
   if V>=cw:
    for fi in(2*V,2*V+1):bc+=bL(aG,fi,4,1,dh,dg,aT,1,aJ,b1)
   elif h<e//2:
    for a8 in p:bc+=bL(aG,2*h+a8,2,1,dh,dg,aT,1,aJ,b1)
   else:bc+=bL(aG,h,4,1,dh,dg,aT,1,aJ,b1)
 return ft,9*bc
def finish(Y,g9=None):
 a9(len(Y)==9 and all(type(e)is int for e in Y),'totals');u=hX*kI*8*GRID**2
 def d(e):return R(e*E,u*(PI-2 if e>=0 else PI+2))
 def c(e,h=10**12):return R(-(-e.numerator*h//e.denominator),h)
 b=c(jv());n,q,p,A,z,x,t,v,w=Y;a=dict(V_up=c(d(n)+3*b),mu_lo=-c(d(p-q)),mu_hi=c(d(q+p)+3*b/2),abs_e_up=c(d(A)+b),neg_g_up=c(d(z)+b),R_up=c(d(x)+b/2),tail_mass_up=b,eD_up=c(d(t)+b),gF2_up=c(d(v)+2*b),squares_up=c(d(w)+3*b));h=max(R(1,2)-a['mu_lo'],a['mu_hi']-R(1,2));i=a['V_up']+6*a['R_up']+3*sum(a[m]for m in('eD_up','gF2_up','squares_up'));i-=R(153,8)*b;y=max(i+h,6*h)
 if g9 is None:g9=closure_lb()
 l,o=g9;a9(type(l)is int and l>=0 and type(o)is int and o>=0,'closure');f=R((R(l,E*(1<<30))*10**12).__floor__(),10**12);g=R((R(o,E*(1<<30))*10**12).__floor__(),10**12);r=i-f-g/3;s=max(abs(a['mu_lo']+f+g-R(1,2)),abs(a['mu_hi']+f+g-R(1,2)));k=R((r*10**12).__floor__()+1,10**12);j=R((s*10**12).__floor__()+1,10**12);a9(0<=a['mu_lo']<=a['mu_hi']<=1 and min(a.values())>=0,'integrals');a9(0<f and 0<g and f+g/3<i and 0<r<k<=R(119600,1000000)and 0<=s<j<=R(1,1000)and k+j<R(1,2),'stationary cap');a.update(T=T,d_mu=h,C_up=i,fair_up=y,p_closure_lo=f,p_bridge_lo=g,c_cert=k,b_cert=j,L_plus_d=1+(R(1,2)-j)/k+R(37439821,750000000));return dict(sha256=HASH,**{m:str(n)for m,n in a.items()})
def groups(ko):
 b=state(Path(__file__).with_name('witness.b85').read_bytes())
 @lru_cache(6)
 def c(a,f):return jr(b,a,f)
 c.cache={}
 for d,e in ko:yield list(map(sum,zip(*(jF(b,c,a)for a in range(d,e)),strict=True)))
