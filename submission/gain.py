"""Lower sums for the four fair-closure tests in graph §3.1. No floating point."""
from array import array
from fractions import Fraction as R
from functools import cache as ic
from math import sumprod
import sys


def flip(law, cert):
 E,ROOT,T,PI,GAM,expneg,a8=(cert[k] for k in ('E','ROOT','T','PI','GAM','expneg','a8'))
 n=768;N=4*n;X=3*n//2;Nx=X+4*n;a8(sys.byteorder=='little','e18')
 def vec(v,w):
  if w==8:return int.from_bytes(array('Q',v).tobytes(),'little')
  b=array('Q',v).tobytes();o=bytearray(w*len(v))
  for r in range(w):o[r::w]=b[r::8]
  return int.from_bytes(o,'little')
 def arr(t,l,w):
  b=t.to_bytes(w*l,'little');o=bytearray(8*l)
  for r in range(w):o[r::8]=b[r::w]
  return array('Q',o)
 A=[]
 for j in range(-19,51):
  v=law[j,1][1][:75]
  for _ in range(5):v=[q for a,b,c in zip(v,v[1:],v[2:])for q in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
  A.append([min(a+4*b+c,4*b+2*c,2*b+4*c,b+4*c+e)//6 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])])
 l=len(A[0]);a8(0<=min(map(min,A))and max(map(max,A))<1<<31,'e21');o=int.from_bytes(b'\1\0\0\0\0'*l,'little');v=[vec(r,5)for r in A];o39=o*(2**39-1);o37=o*(2**37-1)
 for _ in range(5):
  w=[]
  for a,b,c in zip(v,v[1:],v[2:]):w+=(a+b)>>1&o39,(a+6*b+c)>>3&o37
  v=w+[(v[-2]+v[-1])>>1&o39]
 def mn(a,b,o,s):t=a-b;u=(t>>s)&o;m=(u<<s+1)-u;return b^((a^b)&m)
 # Stream x rows. One digit per t interval, scale 2^17/3 after mk.
 def mk(v):
  bias=o*146898; mask=o*(2**26-1); out=o*(2**18-1);nz=o*131071
  def halves():
   for a,b,c in zip(v,v[1:],v[2:]):
    yield (a+b)>>1&o39
    yield (a+6*b+c)>>3&o37
  it=halves();a,b,c=next(it),next(it),next(it)
  for e in it:
   m=mn(mn(a+4*b+c,4*b+2*c,o,39),mn(2*b+4*c,b+4*c+e,o,39),o,39)
   u=((m+bias)>>14&mask)*466034>>22&out
   yield u-((u+nz)>>17&o)
   a,b,c=b,c,e
 rv=mk(v);off=-(2*E-ROOT)*n*T.numerator//T.denominator;Rf=lambda j:(2*ROOT*j+off-10000)>>80;S=5639342;c=(E<<72)*27//(2*(ROOT+1)*S*(n<<15));oN=int.from_bytes(b'\1\0\0\0\0\0\0\0'*N,'little');m32=oN*(2**32-1);o30=oN*(2**30-1);o22=oN*(2**22-1);mw39=(1<<61560)-1;mw40=(1<<61600)-1;flat=array('I')
 def mn2(a,b,oN=oN):
  u=((a-b)>>63)&oN;m=(u<<64)-u;return b^((a^b)&m)
 MC={};KB=int.from_bytes((b'\1'+b'\0'*15)*1544,'little');KB=(KB*((1<<127)-578100000001),KB<<127)
 # Crop the square only outside the window of nonnegative contributions.
 def kwin(xx,h0,Wm,mw):
  def m(k):
   v=MC.get(k)
   if v is None:v=(1<<40*k)-1;MC[k]=v
   return v
  if h0<0:return((xx&m(max(Wm+h0,0)))**2<<-40*h0)&mw
  if h0>=1000:
   t=max(0,h0-(xx.bit_length()+39)//40+1);y=xx>>40*t;return(y*y>>40*(h0-2*t))&mw
  xl=xx&m(h0);xh=xx>>40*h0;return((xl*xl>>40*h0)+2*xl*(xh&mw)+((xh&m(Wm-h0))**2<<40*h0))&mw
 w=lambda t:t-1 if t>0 else 0;K2=(ROOT-E)*n*T.numerator//T.denominator-10000
 del A
 for r0 in range(Nx):
  xx=next(rv);xr=arr(xx,l,5);a8(max(xr)<1<<15 and sumprod(xr,xr)<1<<40,'norm');jj0=r0;jj1=r0+1;F0=Rf(jj0-X);h0=(F0-1)//2;h1=(Rf(jj1-X)+3+N)//2;Wm=h1-h0;kw=kwin(xx,h0,Wm,mw39 if Wm==1539 else mw40 if Wm==1540 else(1<<40*Wm)-1);b=kw.to_bytes(5*Wm,'little');oo=bytearray(16*Wm)
  for rr in range(5):oo[rr::16]=b[rr::5]
  Kx=int.from_bytes(oo,'little');a8(Wm<=1544 and (Kx+KB[0])&KB[1]==0,'Kmax');K=Kx+(Kx<<65)+(Kx<<128)
  for jj in range(jj0,jj1):
   j=jj-X;Y=2*ROOT*j+off;F=Rf(j);G=Rf(j+1);a8(2<=G-F<=3,'node');p=Y-F*E;q=Y+2*ROOT-G*E;d=G-F;V=K>>64*((F-1)&1);F1=V>>64;F2=F1>>64;G0=V>>64*d;G1v=G0>>64;wx,w1x,wu,w1u=w(p*S>>80),w((E-p)*S>>80),w(q*S>>80),w((E-q)*S>>80);U=w1x*V+wx*F1;Uq=w1u*G0+wu*G1v;SV=S*V;mnv=mn2(mn2(mn2(U,SV>>64),mn2(U>>64,Uq)),mn2(SV>>64*(d+1),Uq>>64));qs=w((E-p)**2*S>>161)*F1+(w((E*E-p*p)*S>>161)+(S>>1)*(d-2))*F2+((S>>1)*(d-2)+w(q*(2*E-q)*S>>161))*G0+w(q*q*S>>161)*G1v+mnv;cell=((((qs>>32)&m32)*c+(((qs&m32)*c>>32)&m32))>>33)&(o30);b=((cell>>8)&o22).to_bytes(8*N,'little');oo=bytearray(4*N)
   for rr in range(4):oo[rr::4]=b[rr::8]
   flat.frombytes(oo)
 del rv,MC,v
 # Coordinates below measured in mesh units; H rows store integrals over x-cells.
 from operator import add
 Q=3<<18; gamma=R(GAM-2,E); pi=R(PI+2,E)
 P=1<<24; scale=1<<24; d=4; h=2; B=2*n; H=7*n//2; D=[]
 a8(B%d==d%h==H%h==n%d==0,'tiling')
 a8(all(Rf(i)==(2*ROOT*i+off+10000)>>80 for i in range(-N,4*n+1)),'floors')
 W=[max(0,(expneg(-(-E*j*j//(4*n*n)))-2)>>56) for j in range(11*n)]+[0]*(10*n)
 @ic
 def weights(k,width,rem):
  return [W[max(t+2*k,-t+width)]for t in range(-8*n+rem,14*n+rem,k)]
 def kernel(i,k,width,j):
  v=(3*ROOT*i//2+K2)//E
  high=(3*ROOT*(i+width)//2+K2+20000)//E+1
  u=j-v
  return weights(k,high-v,u%k),(u+8*n)//k
 def column(i):
  c=flat[-1-i::N].tolist();return list(map(add,c[::2],c[1::2]))
 def sq(row):
  a8(max(row)*sum(row)<1<<64,'square')
  return int.from_bytes(array('Q',row).tobytes(),'little')**2
 def buf(x,m):return array('Q',x.to_bytes(8*m,'little')).tolist()
 def group(c):return list(map(add,c[::2],c[1::2]))
 gain=2*gamma**2*P/(n*Q*scale);top,bot=gain.as_integer_ratio()
 for i in range(-H,0,h):
  r=list(map(min,*(group(column(j)) for j in range(i,i+h))))
  L=len(r);row=[];K,o=kernel(i,d,h,-B-X);t=Rf(i+h)+1+B;u=X//d
  # For x>=0 the eligibility cutoff and kernel both depend on j+k.
  width=B//d; positive=r[u:];length=len(positive);shift=max(0,-(-t//d))
  vecK=[0]*shift+K[o+u+shift:o+L+width-1]
  a8(max(vecK)*sum(positive)<1<<64,'band')
  conv=buf((vec(positive[::-1],8)*vec(vecK,8)>>64*(length-1))&((1<<64*width)-1),width)
  for k in range(width):
   p=max(0,u-(-t//(2*d)))
   y=conv[k]+(sumprod(r[p:u],K[o+p:o+u]) if p<u else 0)
   row.append(y*top//bot)
   t-=d;o+=1
  D.append(row)
 # An oriented edge whose two endpoints qualify.
 J=[list(map(min,*D[i:i+d//h]))for i in range((H-B)//h,H//h,d//h)]
 pair=sum(sumprod(row,col)for row,col in zip(J,zip(*J)))*R(d*d,n*n*P*P)/(8*pi)
 # Two supported branches: T(parent,b) at a bare vertex b
 fork=[]; squares=[]; Rn=H//h
 top1,bot1=(gamma*h/(n*P)).as_integer_ratio()
 for i in range(-B,0,d):
  row=[u[(i+B)//d]for u in D];M=buf(sq(row),2*Rn)
  squares.append(array("Q",M))
  e=(Rf(i)-d+B)//h+2*Rn-1
  f=-(-(Rf(i+d)+1+B)//h)+2*Rn-1
  fork.append([min(M[e-j:f-j+1])*top1//bot1 if 0<=e-j and f-j<len(M) else 0 for j in range(0,B//h,d//h)])
 A=C=extra=0
 # Disjoint pair counts, then D*D and D*fork against the same B columns.
 for i in range(-N,0):
  r=column(i);m=X//2;left=r[:m];right=r[m:]
  a8(2*max(r)*sum(left)<1<<64,'pairs')
  L=int.from_bytes(array('Q',left).tobytes(),'little');U=int.from_bytes(array('Q',right).tobytes(),'little')
  k=max(0,-(-(Rf(i+1)+1+X)//2));cross=2*L*U
  z=buf(L*L+((cross>>(64*k))<<(64*(k+m))),m+Nx//2)
  K,o=kernel(i,2,1,-2*X);A+=sumprod(z,K[o:o+len(z)])
  if i>=-B:
   if i%d==0:
    row=[u[(i+B)//d]for u in D];M=squares[(i+B)//d].tolist()
    leg=[v for u in fork for v in [u[(i+B)//d]]*2]
    a8(sum(leg)*max(row)<1<<64,'fork')
    Tm=buf(vec(row,8)*vec(leg,8),len(leg)+len(row))
    aa=list(map(min,Tm,Tm[1:],Tm[2:],Tm[3:]))+[0]*n
    bb=list(map(min,aa,aa[1:]))
    a=list(map(min,M,M[1:],M[2:],M[3:]))+[0]*n
    b=list(map(min,a,a[1:]))
   minima=a if (Rf(i+1)+2)//2-Rf(i)//2<=2 else b
   end=(Rf(i)+X-2)//2+len(M);a8(0<end<=len(minima),'range')
   l=min(end,Nx//2);C+=sumprod(r[:l],minima[end-l:end][::-1])
   mm=aa if minima is a else bb
   e=end-Rn+len(leg);l=min(e,Nx//2);a8(0<e<=len(mm),'fork range')
   extra+=sumprod(r[:l],mm[e-l:e][::-1])
 return [A,C,extra], [3*gamma**3*A/(8*pi*n**3*Q**2*scale),
                     3*gamma**2*C*h/(8*pi*n**3*Q*P**2),
                     6*gamma**2*extra*h/(8*pi*n**3*Q*P**2), pair]
