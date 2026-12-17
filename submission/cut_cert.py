"""Grid 12 certificate for the Tree theorem in graph.md.
"""
from base64 import b85decode
from fractions import Fraction as Rat
from hashlib import sha256
from math import isqrt, comb, factorial, sumprod
from functools import lru_cache
from pathlib import Path
from struct import pack, unpack, Struct
import lzma, sys, json
from array import array
from bisect import bisect_left

GRID=12
D=1<<30
E=1<<80
ROOT=isqrt(2*E*E)
T=Rat(-7116061,20000000)
HASH='29e5633f54c9bcb92483a4d10f424d3fe3cdf13cdb02175adc79a17695b742c0'
MERR=-(-(1500000000*GRID**2+40000000000)//GRID**6)+500
RERR=-(-MERR*283//100)

def require(ok,msg):
  if not ok: raise ValueError(msg)
def atan(invd):
  t=invd
  a=0
  for j in range(40):
    a+=(-1)**j*((E<<10)//(t*(2*j+1)))
    t*=invd**2
  return a
PI=(16*atan(5)-4*atan(239)+512)>>10
GAM=isqrt(E**3//(2*PI))
def expneg(x):
  require(0<=x<=32*E,'exp range')
  one=E<<48
  v=one
  for j in range(24,0,-1):
    v=one-(v*x//(j<<10)>>80)
  for j in range(10): v=(v*v)>>128
  return (v+(1<<47))>>48

DENS=(1048575,1048575,131071,131071)
ROWEND=324
JEND=260
BAND=104
def selection():
 for i in range(-80,ROWEND):
  d=1 if -25<=i<72 else 2 if -48<=i<127 else 4
  if i%d:continue
  row=[]
  for side,(j0,j1) in enumerate(((-80,0),(0,236))):
   if side==1 and i>=208:j1=JEND
   band=BAND if i>=208 else 96
   js=[j for j in range(j0,j1,d) if abs(i-j)<=band and max(i,j)>=0]
   row.append(js if len(js)>=4 else [])
  yield i,row
def witness(src):
  require(sha256(src).hexdigest()==HASH,'wrong witness')
  n=sum(map(len,(js for i,row in selection() for js in row)))
  dec=lzma.LZMADecompressor(memlimit=72<<20)
  raw=dec.decompress(b85decode(src.rstrip()),max_length=n*16+1)
  require(dec.eof and len(raw)==n*16 and not dec.unused_data,'length')
  x=bytearray(16*n)
  for k in range(16): x[k::16]=raw[k*n:(k+1)*n]
  from struct import iter_unpack
  pts=iter_unpack('<4I',x)
  a={}
  for i,row in selection():
    for side,js in enumerate(row):
      if not js:continue
      hist=[[0]*4 for _ in range(4)]
      t={}
      for j in js:
        for h,v in zip(hist,next(pts)):
          h[0]+=(v>>1)^-(v&1)
          h[1]+=h[0];h[2]+=h[1];h[3]+=h[2]
        t[j]=tuple((h[3]*D)//v for h,v in zip(hist,DENS))
      a[i,side]=t
  return a

def weights(knots,x):
  x=32*x-GRID
  step=2*GRID
  left=(2*knots[0]-1)*GRID; right=(2*knots[-1]+1)*GRID
  if x<left:x=left
  elif x>right:x=right
  k=bisect_left(knots,-(-x//step))-2
  if k<0:k=0
  elif k>len(knots)-4:k=len(knots)-4
  a,b,c,d=knots[k:k+4]
  u=x-step*a; v=x-step*b; w=x-step*c; z=x-step*d
  if not u:return (a,),()
  if not v:return (b,),()
  if not w:return (c,),()
  if not z:return (d,),()
  p=D*u*v; q=D*w*z
  return (a,b,c,d),(v*q//((v-u)*(w-u)*(z-u)), u*q//((u-v)*(w-v)*(z-v)),
           z*p//((u-w)*(v-w)*(z-w)), w*p//((u-z)*(v-z)*(w-z)))

def filt(v):
  if not any(v):return [0]*(len(v)+1)
  a,b,c,d,e=v[:5]
  z0=a-(35*a-104*b+114*c-56*d+11*e)//72
  z=inverse(v[1:])
  adj=z0+(z[0]*280965>>20)
  for k in range(18):
    adj=-(adj*280965>>20)
    z[k]+=adj
  return [6*a-4*z0-z[0],z0]+z
_AEXP=tuple(expneg(i<<76) for i in range(401))
_BEXP=tuple(expneg(i<<68) for i in range(256))
_T0=T.numerator*E//T.denominator
_C2=E//2
_MA=(E+_C2)//6
_MB=(_MA*_MA//2+(E*E+_C2*_C2)//768)//E
_DEN2=GRID**2*E
_DEN4=GRID**4*E
_C3=3*E//4
_C12=12*E
_C10=10*E
def mass_pair(t):
  if abs(t)>=_C10:return 0,0
  y=t*t>>82
  f=E-_MA*(y-_C2)//_DEN2
  f+=_MB*((y*y>>80)-3*y+_C3)//_DEN4
  a=y>>68
  r=y&((1<<68)-1)
  r2=r*r
  z=E-r+((r2*(_C12-(4*r)+(r2>>80)))//24>>160)
  w=(_AEXP[a>>8]*_BEXP[a&255]*z)>>160
  u=w*f+(1<<129)
  if ((w+(1<<19))&((1<<50)-1))<(1<<20) or ((u+(1<<100))&((1<<130)-1))<(1<<101):
    w=expneg(y)
    u=w*f+(1<<129)
  return u>>130,w>>50

def m_ctrl(i,j):
  r=ROOT*i if -1048576<=i<=1048576 else (1 if i>0 else -1)*isqrt(2*i*i*E*E)
  return mass_pair((2*j*E-r)//(2*GRID)+_T0)[0]

def blend(v,w,scale,bits):
  (a,b,c,d),(e,f,g,h),(i,j,k,l),(m,n,o,p)=v
  x,y,z,t=w
  return ((x*a+y*e+z*i+t*m)*scale>>bits,(x*b+y*f+z*j+t*n)*scale>>bits,
      (x*c+y*g+z*k+t*o)*scale>>bits,(x*d+y*h+z*l+t*p)*scale>>bits)

def state(src):
  knots=witness(src)
  nr={i:tuple(y) for i,y in knots.items()}
  @lru_cache(6000)
  def sw(i,side,j):
    t=knots[i,side]
    keys,w=weights(nr[i,side],j)
    if len(keys)==1:return t[keys[0]]
    a,b,c,d=keys
    return blend((t[a],t[b],t[c],t[d]),w,1,30)
  out=Law()
  out.fine={5:None,3:None}
  lo=-7*GRID-3
  hi=22*GRID+4
  sizes=(8*GRID+3,27*GRID+3)
  zero=(0,0,0,0)
  for side,sz in enumerate(sizes):
    sg=2*side-1
    nn=sorted(i for i,b in knots if b==side)
    rows=[]
    masses=[]
    for i in range(lo,hi):
      keys,iw=weights(nn,i)
      y=[zero]*sz
      m=[m_ctrl(i,-sg)]+[0]*sz
      ri=ROOT*i
      for k in range(sz):
        j=sg*k
        x,w=mass_pair(((j<<81)-ri)//(2*GRID)+_T0)
        m[k+1]=x
        if x and (side or i>=-3):
          if len(keys)==4:
            a,b,c,d=keys
            y[k]=blend((sw(a,side,j),sw(b,side,j),sw(c,side,j),sw(d,side,j)),iw,w,60)
          else:
            y[k]=tuple(t*w>>30 for t in sw(keys[0],side,j))
      masses.append(m)
      rows.append([filt(x) for x in zip(*y)])
    for channel in zip(*rows):
      for j,v in enumerate(zip(*channel)):
        for t,a in zip(inverse(v),channel):a[j]=t
    for i,(m,(f,u,p,q)) in enumerate(zip(masses,rows),lo):
      for j,x in enumerate(m):
        if x:
          require(0<=x<=2*D,'mass')
          a=f[j];b=u[j];c=p[j];d=q[j]
          f[j]=a=0 if a<0 else x if a>x else a
          u[j]=a if b<a else x if b>x else b
          floor=(x+3999)//4000
          p[j]=floor if c<floor else x if c>x else c
          q[j]=floor if d<floor else x if d>x else d
        else:f[j]=u[j]=p[j]=q[j]=0
      out[i,side]=tuple(array("I",v) for v in (m,f,u,p,q))
  return out

def inverse(c):
  v=0
  if not any(c):return [0]*len(c)
  r=[(v:=6*t-(v*280965>>20)) for t in c]
  v=0
  for j in range(len(c)-1,-1,-1):
    v=((r[j]-v)*280965)>>20
    r[j]=v
  return r

def trunc_jumps(d):
  if d==3:
    return ((0,0,0,6), (0,0,0,-24), (0,0,0,36), (0,0,0,-24), (0,0,0,6))
  a,b,c = int(d==0), int(d==1), int(d==2)
  return ((a+4*b+c,3*(c-a),6*(a-2*b+c),6*(-a+3*b-3*c)),
      (0,0,0,6*(a-4*b+6*c)),(0,0,0,6*(b-4*c)),(0,0,0,6*c))[:d+2]

def profile(i,j):
  """Columns in normalized degree-7 Bernstein basis over consecutive cells."""
  pc = [[0]*8 for _ in range(i+j+3)]
  for a,v in enumerate(trunc_jumps(i)):
    for b,w in enumerate(trunc_jumps(j)):
      for t,x in enumerate(v):
        for u,y in enumerate(w):
          pc[a+b][t+u+1]+=x*y
  d=[0]*8
  out=[]
  for jump in pc:
    d=[v+factorial(7-r)*j for r,(v,j) in enumerate(zip(d,jump))]
    out.append(tuple(sum(comb(t,r)*d[r] for r in range(t+1)) for t in range(8)))
    d=[sum(comb(7-r,h-r)*d[h] for h in range(r,8)) for r in range(8)]
  if any(d): raise ValueError('support')
  return list(zip(*out[:-1]))

W=96
LANE=1<<W
FACT=36*5040
P0=16*GRID+6
CF=((1,23,23,1),(-3,-15,15,3),(3,-3,-3,3),(-1,3,-3,1))
def powers(i,j):
  b=profile(i,j)
  return [sum((-1)**(k-r)*comb(k,r)*comb(7,k)*v << (l*W)
        for r in range(k+1) for l,v in enumerate(b[r]))//36 for k in range(8)]
PROF=list(zip(*(powers(i,j) for i,j in ((3,3),(0,3),(1,3),(2,3),
    (0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))))
@lru_cache(256)
def ones(n):
  return ((1<<(W*n))-1)//(LANE-1)
def packet(v):
  b=bytearray(12*len(v))
  z=pack('<%dI'%len(v),*v)
  for k in range(4): b[k::12]=z[k::4]
  return int.from_bytes(b,'little')

def packed_row(law,i,closed_left):
  out=[]
  for k,(v,u) in enumerate(zip(law[i,0],law[i,1])):
    neg=(k==0 or not closed_left)
    if neg:
      ext=[m_ctrl(i,j) for j in range(2-P0,2-len(v))] if k==0 else [0]*(P0-len(v))
      r=ext+list(v[::-1])+list(u[3:])
      a,b,c=v[2::-1]
    else:
      a=b=c=0
      r=[0]*P0+list(u[3:])
    if k==0:
      require(100*max(r)<=101*D,'support')
    out.append((packet(r),u[0]-a,u[1]-b,u[2]-c))
  return out

def series(rows):
  return [[tuple(a*A+b*B+c*C+d*L for A,B,C,L in zip(*f))
      for a,b,c,d in CF] for f in zip(*rows)]

def fullmul(a,b):
  if not any(a) or not any(b):
    return (0,)*7
  z=a[0]|a[1]|a[2]|a[3]
  i=(z&-z).bit_length()-1
  _a0,_a1,_a2,_a3=a[0]>>i,a[1]>>i,a[2]>>i,a[3]>>i
  _p=_a0+_a2;_q=_a1+_a3;_x=_a0+4*_a2;_y=2*_a1+8*_a3
  x=(_a0,_p+_q,_p-_q,_x+_y,_x-_y,_a0+3*_a1+9*_a2+27*_a3,_a3)
  if a is b:
    j=i; y=x
  else:
    z=b[0]|b[1]|b[2]|b[3]
    j=(z&-z).bit_length()-1
    _b0,_b1,_b2,_b3=b[0]>>j,b[1]>>j,b[2]>>j,b[3]>>j
    _p=_b0+_b2;_q=_b1+_b3;_x=_b0+4*_b2;_y=2*_b1+8*_b3
    y=(_b0,_p+_q,_p-_q,_x+_y,_x-_y,_b0+3*_b1+9*_b2+27*_b3,_b3)
  r=x[0]*y[0];p=x[1]*y[1];q=x[2]*y[2];l=x[3]*y[3];m=x[4]*y[4];n=x[5]*y[5];w=x[6]*y[6]
  s=((p+q)>>1)-r-w
  d=(((l+m-2*r)>>3)-16*w-s)//3
  b=s-d
  s=(p-q)>>1
  t=(((l-m)>>2)-s)//3
  e=(((n-r-9*b-81*d-729*w)//3)-s-8*t)//40
  c=t-5*e
  ij=i+j
  return [r<<ij,(s-c-e)<<ij,b<<ij,c<<ij,d<<ij,e<<ij,w<<ij]

def tmul(a,b,edge):
  if edge is None:
    r=fullmul(a,b)
    z,x,c,d,e,f,g=r
    return r,(sum(r),x+2*c+3*d+4*e+5*f+6*g,c+3*d+6*e+10*f+15*g)
  if not any(a) or not any(b):
    return (0,)*7,(0,0,0)
  def ev(a):
    p,q,r,s=a
    z=p|q|r|s
    i=(z&-z).bit_length()-1
    p>>=i;q>>=i;r>>=i;s>>=i
    return i,p,p+q+r+s,p-2*q+4*r-8*s,s
  i,x,y,z,w=ev(a)
  j,p,q,r,s=(i,x,y,z,w) if a is b else ev(b)
  i+=j
  a0,a1,a2=edge
  a0>>=i;a1>>=i;a2>>=i
  c0=x*p; hi=y*q; lo=z*r; c6=w*s
  even=((hi+a0)>>1)-c0-c6
  odd=(hi-a0)>>1
  T=((a1-odd)>>1)+even+3*c6
  V=(a2-even-15*c6+3*T)>>1
  c3=T+V
  c5=(c0+4*even+64*c6-2*odd-6*c3+12*V-lo)//6
  c4=V+2*c5
  c2=even-c4
  c1=odd-c3-c5
  edge=(hi<<i,(a1+4*(even+c4+3*c6))<<i,(a2+6*c3+20*c5)<<i)
  return [c0<<i,c1<<i,c2<<i,c3<<i,c4<<i,c5<<i,c6<<i],edge

def shortmul(a,b):
  if not any(a) or not any(b):
    return (0,)*7
  x,y,z,w=a; e,f,g,h=b
  return (x*e,x*f+y*e,x*g+y*f+z*e,x*h+y*g+z*f+w*e,y*h+z*g+w*f,z*h+w*g,w*h)

def add_cols(a,b,scale=1):
  if scale==1:return [[x+y for x,y in zip(r,t)] for r,t in zip(a,b)]
  if scale==-1:return [[x-y for x,y in zip(r,t)] for r,t in zip(a,b)]
  return [[x+scale*y for x,y in zip(r,t)] for r,t in zip(a,b)]
def colsprod(a,b,edges):
  left,right=a[0],b[0]
  main,edge=tmul(left,right,edges.pop(0))
  edges.append(edge)
  main=[main]
  if not any(u or v for r,t in zip(a[1:],b[1:]) for u,v in zip(r,t)):
    return main+[(0,)*7]*9
  for i,j in ((0,1),(0,2),(0,3),(1,1),(2,2),(3,3),(1,2),(1,3),(2,3)):
    v=shortmul(a[i],b[j])
    if i!=j:
      v=[2*x for x in v] if a is b else [x+y for x,y in zip(v,shortmul(a[j],b[i]))]
    main.append(v)
  return main

def _fourth(y):
  return y-((4*y)<<W)+((6*y)<<(2*W))-((4*y)<<(3*W))+(y<<(4*W))
def poly(a,b,c,d):
  b0=(a<<W)+d
  c0=(b0<<W)+c
  d0=(c0<<W)+b
  b,c,d=b0,c0,d0
  ad=a+d
  bc=b+c
  y0=((a+60*b+129*c+20*d)<<W)+((60*a+933*b+1188*c+129*d)<<(2*W))+((129*a+1188*b+933*c+60*d)<<(3*W))+((20*a+129*b+60*c+d)<<(4*W))
  y1=(((7*a+266*b+497*c+70*d)<<W)+((133*ad+1547*bc)<<(2*W))+((70*a+497*b+266*c+7*d)<<(3*W)))
  y1=y1-(y1<<W)
  y2=((21*a+462*b+693*c+84*d)<<W)+((84*a+693*b+462*c+21*d)<<(2*W))
  y2=y2-((2*y2)<<W)+(y2<<(2*W))
  y3=((35*ad+385*bc)<<W)
  y3=y3-((3*y3)<<W)+((3*y3)<<(2*W))-(y3<<(3*W))
  y4=(b+d+4*c)*35
  y5=(b-d)*21
  y6=(b+d-2*c)*7
  y7=a-d+3*(c-b)
  return y0,y1,y2,y3,_fourth(y4),_fourth(y5),_fourth(y6),_fourth(y7)
@lru_cache(512)
def _pp_consts(lo,n):
  start=lo+2*P0-8
  e=W*start
  cut=(1<<((n+8)*W))-1
  e0=(1<<(e-1))
  z=W*P0
  ed=(1<<(e-z-1)) if e>z else 0
  return e,cut,e0,z,ed
def pp_fast(cols,lo,n,k):
  e,cut,e0,z,ed=_pp_consts(lo,n)
  v=[]
  for line in zip(*cols):
    a=((line[0]+e0)>>e)&cut
    if any(line[1:]):
      b,c,d=line[1:4]
      if e>=z:
        b,c,d=((b+ed)>>(e-z))&cut,((c+ed)>>(e-z))&cut,((d+ed)>>(e-z))&cut
      else:
        b,c,d=(b<<(z-e))&cut,(c<<(z-e))&cut,(d<<(z-e))&cut
      if lo<=7 and lo+n>0:
        l4,l5,l6,l7,l8,l9=line[4:]
        center=[(l4*p[4]+l5*p[5]+l6*p[6]+l7*p[7]+l8*p[8]+l9*p[9])<<(2*z-e) for p in PROF]
        v.extend((q+h)*k for q,h in zip(poly(a,b,c,d),center))
      elif k==1:v.extend(poly(a,b,c,d))
      else:v.extend(q*2 for q in poly(a,b,c,d))
    else:
      a*=k
      x=a<<W
      y=x<<W
      w=y<<W
      t=w<<W
      u=t<<W
      r=u<<W
      s=r<<W
      A=x+s; B=y+r; C=w+u
      X=x-s; Y=y-r; Z=w-u
      v.extend((A+120*B+1191*C+2416*t,7*X+392*Y+1715*Z,21*A+504*B+315*C-1680*t,35*X+280*Y-665*Z,
           35*A-315*C+560*t,21*X-84*Y+105*Z,7*A-42*B+105*C-140*t,a-7*x+21*y-35*w+35*t-21*u+7*r-s))
  return v
def raw56(rows,lo,n,edges,neg):
  def panel(a,k=1):return pp_fast(a,lo,n,k)
  m,f,u,p,q=[list(zip(*r)) for r in series(rows)]
  if lo+n<=0 and neg:
    if len(edges)!=2:edges[:]=[None]*2
    yield None
    yield panel(colsprod(f,m,edges),2)
    yield None
    yield None
    yield panel(colsprod(p,m,edges),2)
    return
  if len(edges)!=6:edges[:]=[None]*6
  d=add_cols(u,f,-1)
  g=add_cols(m,u,-1)
  U=colsprod(u,u,edges)
  J=colsprod(d,d,edges)
  yield panel(add_cols(U,J,-1))
  yield panel(add_cols(U,colsprod(f,g,edges),2))
  yield panel(J)
  R=colsprod(add_cols(p,q),d,edges)
  yield panel(add_cols(R,colsprod(q,add_cols(f,d,-1),edges)),2)
  yield panel(add_cols(R,colsprod(p,add_cols(g,d,-1),edges)),2)
RAW=GRID*FACT*(48*D)**2
UNIT=1<<40
RSHIFT=34
@lru_cache(128)
def _jets_consts(n):
  e=8*W
  mask=ones(n)
  H=mask<<(W-1)
  L=H-mask
  bias=(H<<e)+(1<<(e-1))
  check=mask*((1<<W)-(1<<91))
  bottom=(1<<(W*n))-1
  fmt=Struct('<'+'4xq'*n).unpack
  bias2=(1<<(e-1))+(mask<<(e+90))
  fix=mask*((1<<95)-(9<<90))
  return e,mask,H,L,bias,check,bottom,fmt,bias2,fix
def jets(z,lo,n):
  if z is None:
    v=[(0,)*56]*n
    return v,[(0,)*4]*n,None
  e,mask,H,L,bias,check,bottom,fmt,bias2,fix=_jets_consts(n)
  def extract(x):
    y=(x+bias2)>>e
    if y&check: raise ValueError('large raw')
    return fmt((((9*y+fix)&bottom)^H).to_bytes(12*n,'little'))
  vs=list(zip(*map(extract,z)))
  def column(a):
    s=0
    for x in a:
      y=(x+bias)>>e
      r=((~y)&H)>>(W-1)
      s+=((y&L)^((r<<(W-1))-r))+r
    if not s:return [0]*n
    b=s.to_bytes(12*n,'little')
    fb=int.from_bytes
    return [36*fb(b[i:i+12],'little') for i in range(0,12*n,12)]
  p,q,r,s=[z[j::8] for j in (4,5,6,7)]
  h4=column(x-((x+5*y+15*u+35*v)<<W) for x,y,u,v in zip(p,q,r,s))
  h5=column(y-((y+6*u+21*v)<<W) for y,u,v in zip(q,r,s))
  h6=column(u-((u+7*v)<<W) for u,v in zip(r,s))
  h7=column(v-(v<<W) for v in s)
  jumps=list(zip(h4,h5,h6,h7))
  if 0<=-lo<n:
    left,right=([((((x+(1<<((k-lo+8)*W-1)))>>((k-lo+8)*W))+LANE//2)&(LANE-1))-LANE//2 for x in z] for k in (-1,0))
    jumps[-lo]=tuple(36*sum(abs(right[r+j]-sum(left[r+h]*comb(h,j)
               for h in range(j,8))) for r in range(0,56,8))
              for j in range(1,4))+jumps[-lo]
    zs=tuple(36*(right[r+1]-sum(left[r+h]*h for h in range(1,8))) for r in range(0,56,8))
  else:zs=None
  return vs,jumps,zs
def rowdata(rows,i,jend,n,cache):
  lo=nominal(i,jend,1,0,0)//E-6
  require(lo-8+2*P0>0,'t mesh')
  edges=cache.get(i-1,[None]*6) if i!=0 else [None]*6
  cache.clear()
  cache[i]=edges
  return lo,[jets(v,lo,n+12) for v in raw56(rows,lo,n+12,edges,i<0)]

def r_sub(x,y):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
  return a-A,b-B,c-C,d-D,e-E,f-F,g-G,h-H,i-I,j-J,k-K,l-L,n-N,o-O,p-R,r+T

def r_h(x,y):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
  return (1000000000*a-999999999*A,1000000000*b-999999999*B,1000000000*c-999999999*C,
      1000000000*d-999999999*D,1000000000*e-999999999*E,1000000000*f-999999999*F,
      1000000000*g-999999999*G,1000000000*h-999999999*H,1000000000*i-999999999*I,
      1000000000*j-999999999*J,1000000000*k-999999999*K,1000000000*l-999999999*L,
      1000000000*n-999999999*N,1000000000*o-999999999*O,1000000000*p-999999999*R,
      1000000000*r+999999999*T)

def _prod_coeffs(x,y):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
  s=r+abs(k)+abs(l)+abs(n)+abs(o)+abs(p)
  tt=s+abs(g)+abs(h)+abs(i)+abs(j)
  v=tt+abs(d)+abs(e)+abs(f)
  w=v+abs(b)+abs(c)
  err=(r*abs(A)+s*(abs(B)+abs(C))+tt*(abs(D)+abs(E)+abs(F))
    +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(K)+abs(L)+abs(N)+abs(O)+abs(R))
    +(w+abs(a))*T)
  return (a*A,a*B+b*A,a*C+c*A,a*D+b*B+d*A,a*E+b*C+c*B+e*A,a*F+c*C+f*A,
      a*G+b*D+d*B+g*A,a*H+b*E+c*D+d*C+e*B+h*A,
      a*I+b*F+c*E+e*C+f*B+i*A,a*J+c*F+f*C+j*A,
      a*K+b*G+d*D+g*B+k*A,a*L+b*H+c*G+d*E+e*D+g*C+h*B+l*A,
      a*N+b*I+c*H+d*F+e*E+f*D+h*C+i*B+n*A,
      a*O+b*J+c*I+e*F+f*E+i*C+j*B+o*A,a*R+c*J+f*F+j*C+p*A,err)
def r_ceil(x,y):
  return -(-x//y)

def span(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  t=r+abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
  lo=a-t;hi=a+t
  if d>0:hi+=d
  else:lo+=d
  if f>0:hi+=f
  else:lo+=f
  if k>0:hi+=k
  else:lo+=k
  if n>0:hi+=n
  else:lo+=n
  if p>0:hi+=p
  else:lo+=p
  return lo,hi

def upper(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  return (a+r+abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
     +(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0))

def lower(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  return (a-r-abs(b)-abs(c)-abs(e)-abs(g)-abs(h)-abs(i)-abs(j)-abs(l)-abs(o)
     +(d if d<0 else 0)+(f if f<0 else 0)+(k if k<0 else 0)+(n if n<0 else 0)+(p if p<0 else 0))

def r_excess(t,p,H,delta,e,c,z,m=None):
  h=upper(H)
  E=h+(0 if e<0 or not c else c if e>=z else -(-c*e//z))
  if E<=0:
    return 0,0
  if m is not None:
    t=r_sub(m,t)
    delta=neg(delta)
  a,b=span(t)
  if b<=0:
    return 0,0
  _x=_prod_coeffs(H,t);_y=_prod_coeffs(p,delta)
  N=max(0,_x[0]+999999999*_y[0]+_x[15]+999999999*_y[15]
    +abs(_x[1]+999999999*_y[1])+abs(_x[2]+999999999*_y[2])
    +abs(_x[4]+999999999*_y[4])+abs(_x[6]+999999999*_y[6])
    +abs(_x[7]+999999999*_y[7])+abs(_x[8]+999999999*_y[8])
    +abs(_x[9]+999999999*_y[9])+abs(_x[11]+999999999*_y[11])+abs(_x[13]+999999999*_y[13])
    +((_x[3]+999999999*_y[3]) if _x[3]+999999999*_y[3]>0 else 0)
    +((_x[5]+999999999*_y[5]) if _x[5]+999999999*_y[5]>0 else 0)
    +((_x[10]+999999999*_y[10]) if _x[10]+999999999*_y[10]>0 else 0)
    +((_x[12]+999999999*_y[12]) if _x[12]+999999999*_y[12]>0 else 0)
    +((_x[14]+999999999*_y[14]) if _x[14]+999999999*_y[14]>0 else 0))
  if e>=0 and c:
    N+=c*b if z<=0 else -(-max(0,c*b-999999999*lower(p)*z)*e//z)
  den=a-min(0,e)
  if den>0:
    E=min(E,-(-N//den))
  return E,min(N,E*b)

def r_cost(a,w,s,t,x,y,E,S):
  full=-(-x*E//(a+E)) if E and a>0 else x if E else 0
  d=a*t-w*s
  part=min(y,-(-S*t//d)) if d>0 and t>0 else x
  return full,part

def refresh(m,f,u,p,q,P,Q,e,g,zAB,hi,a,M):
  if hi<0 and a>0:
    c=d=z=0
  else:
    l,h=span(r_sub(Q,P))
    c=h*1000000000 if h>0 and hi>=0 else 0
    d=-l*1000000000 if l<0 and a<=0 else 0
    z=lower(zAB) if c or d else 0
  ef,sf=r_excess(f,p,r_h(P,p),e,hi,c,z)
  eu,su=r_excess(u,q,r_h(Q,q),g,-a,d,z,m)
  if not (ef or eu):
    return 0
  a,b=span(p); a*=999999999; b*=999999999
  v,w=span(q); v*=999999999; w*=999999999
  F=upper(f)
  g=upper(r_sub(m,u))
  L,U=span(u)
  D,T=span(r_sub(m,f))
  def var(t):
    return (M+3)//4 if 2*t>=M else r_ceil(t*(M-t),M)
  x,y=var(min(F,T)),var(min(U,g))
  k,j=r_cost(a,w,F,L,max(x,y),x,ef,sf)
  i,o=r_cost(v,b,g,D,max(x,y),y,eu,su)
  return min(max(k,i),k+o,i+j)
M0=r_ceil(MERR*UNIT,10**12)+100
R0=r_ceil(RERR*UNIT,10**12)+512
R1=r_ceil(2*RERR*UNIT,10**12)+512
HBIT=144
NBIT=128
DREAD=Struct('<'+'5xq'*16).unpack
@lru_cache(4096)
def directop(h,dx,dy):
  d=2*h
  def base(x):
    v=d-x
    return ((v**3,-3*v*v,3*v,-1),
        (4*d**3-6*d*x*x+3*x**3,9*x*x-12*d*x,9*x-6*d,3),
        (4*d**3-6*d*v*v+3*v**3,12*d*v-9*v*v,9*v-6*d,-3),
        (x**3,3*x*x,3*x,1))
  den=36*d**6*D
  order=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),
               (1,2),(0,3),(3,1),(2,2),(1,3),(3,2),(2,3),(3,3))
  op=[[sum(((p[i]*q[j]*UNIT<<40)//den)<<(104*k) for k,(i,j) in enumerate(order))
    for q in base(dy+h)] for p in base(dx+h)]
  return tuple(t for a in zip(*op) for t in a),tuple(t for a in op for t in a)
def direct(law,x,y,op,n):
  row=law.fine[n]
  if row is None or row[:2]!=(x,y):
    side=y>=0
    if side:sl=slice(y,y+4)
    else:sl=slice(2-y,-2-y if y<-1 else None,-1)
    controls=[tuple(a[sl]+b[sl]+c[sl]+d[sl])
         for a,b,c,d in zip(*(law[i,side][:n] for i in range(x-1,x+3)))]
    law.fine[n]=x,y,controls
  else:controls=row[2]
  out=[]
  for v in controls:
    p,q,g,h,i,j,k,l,m,u,t,w,z,A,B,C=DREAD(sumprod(op,v).to_bytes(208,'little',signed=True))
    out.append((p,q,g,h,i,j,k,l,m,u,0,t,w,z,0,M0+abs(A)+abs(B)+abs(C)))
  return out

from operator import itemgetter
_TAIL=itemgetter(*(i for i in range(56) if i//8+i%8>5))
JX=[tuple(NBIT*((5-n+b)*(6-n+b)//2+b) for b in range(n+1)) for n in range(6)]

@lru_cache(256)
def basis(h,dx):
  a=[];b=[]
  for i in range(7):
    for k in range(8):
      d=E*RAW*h**i*(2*h*E)**k
      t=r=0
      for j in range(k+1):
        z=(GAM*UNIT<<107)*comb(k,j)*(2*ROOT)**(k-j)*(-E)**j
        for l in range(i+1):
          w=z*comb(i,l)*dx**(i-l)//d
          if l+k<=5:t+=w<<JX[l+k][j]
          else:r+=abs(w)+1
      a.append(t);b.append(r)
  return a,b
B_RAW=sum(1<<(k*128+58) for k in range(21))
MASK_RAW=B_RAW*2-(B_RAW>>58)
@lru_cache(256)
def rawop(t,h,dx,dy):
  if h==1:
    a=[];b=[]
    q=GAM*UNIT<<98
    base=[]
    for k in range(8):
      d=E*RAW*(2*E)**k
      v=[]
      for n in range(k+1):
        x=comb(k,n)*(2*t)**(k-n)
        v.append([q*x*comb(n,j)*(2*ROOT)**(n-j)*(-E)**j//d for j in range(n+1)])
      base.append(v)
    for i in range(7):
      for v in base:
        a.append(sum(x<<JX[i+n][j] for n,r in enumerate(v[:max(0,6-i)]) for j,x in enumerate(r)))
        b.append(sum(sum(map(abs,r))+len(r) for r in v[max(0,6-i):]))
    return a[47::-1],_TAIL(b)
  a,b=basis(h,dx)
  w=[[(comb(k,j)*t**(k-j)<<60)>>(80*(k-j)) for j in range(k+1)]+[0]*(7-k) for k in range(8)]
  A=[];B=[]
  for i in range(0,56,8):
    p=a[i:i+8];q=b[i:i+8]
    for r in w:
      x=(sumprod(p,r)+(B_RAW<<69))>>69
      A.append((x&MASK_RAW)-B_RAW)
      B.append((sumprod(q,r)>>69)+2)
  return A,B
def nominal(i,j,h,dx,dy):
  a=2*ROOT
  return a*i-j*E+(a*(h+dx)-E*(h+dy))//(2*h)-(2*E-ROOT)*GRID*T.numerator//T.denominator

@lru_cache(1024)
def jumpweights(fr,h):
  radius=(E+2*ROOT+2)//(2*h)+2
  z=[]
  for i in range(-3,5):
    x=radius-abs(fr-i*E)
    if x>0:
      z.append((i,[1+(x**k*GAM*UNIT<<HBIT)//(E**(k+1)*RAW) for k in range(1,8)]))
  return z

RREAD=Struct('<'+'8xq'*21).unpack
class Law(dict):
  row=None

def cubic_powers(a,b,c,d):
  return a+23*(b+c)+d, 3*(5*(c-b)+d-a), 3*(a-b-c+d), d-a+3*(b-c)

@lru_cache(128)
def _strip_consts(n):
  return Struct('<'+'6xq'*n).unpack,(1<<(112*n))-1
def direct_strip(law,i,l,r,rev):
  if rev and l<0<r:
    return direct_strip(law,i,l,0,rev)+direct_strip(law,i,0,r,rev)
  n=r-l
  if n<=0:return []
  def packet(v):
    b=bytearray(14*(n+3))
    z=pack('<%dI'%(n+3),*v)
    for k in range(4):b[k::14]=z[k::4]
    return int.from_bytes(b,'little')
  if rev:
    controls=zip(*(law[k,l>=0][:3] for k in range(i-1,i+3)))
    def vectors(cols):
      if l>=0:return [packet(x[l:r+3]) for x in cols]
      return [packet(x[-r:3-l][::-1]) for x in cols]
  else:
    controls=zip(*(law[k,i>=0] for k in range(l-1,r+2)))
    def vectors(cols):
      s=range(i,i+4) if i>=0 else range(2-i,-2-i,-1)
      return [packet([x[k] for x in cols]) for k in s]
  get,mask=_strip_consts(n)
  def samples(cols):
    z=[]
    for a in cubic_powers(*vectors(cols)):
      for x in cubic_powers(a,(a+(1<<111))>>112,(a+(1<<223))>>224,(a+(1<<335))>>336):
        z.append(get(((x*((4<<48)//9))&mask).to_bytes(14*n,'little')))
    return [(a,b,e,c,f,i,d,g,j,m,0,h,k,u,0,M0+abs(v)+abs(w)+abs(t))
        for a,e,i,m,b,f,j,u,c,g,k,w,d,h,v,t in zip(*z)]
  return list(zip(*(samples(cols) for cols in controls)))

def base_direct(law,i,j):
  row=law.row
  if row is None or row[0]!=i or not row[1]<=j<row[2]:
    l,r=inner(i)
    if not l<=j<r:l,r=bounds(i)  # Also support full-domain audits.
    row=law.row=(i,l,r,direct_strip(law,i,l,r,False),direct_strip(law,i,l,r,True))
  k=j-row[1]
  return row[3][k],row[4][k]

VMAX=9<<58
@lru_cache(4096)
def kink(fr,h,z):
  rho=Rat((E+2*ROOT+2)//(2*h)+2,E)
  u0=Rat(fr,E)
  sg=1 if z>=1 else -1
  lo_,hi_=sorted((sg*(u0-rho-z),sg*(u0+rho-z)))
  if hi_<=0 or lo_>=0:return 0,(0,0,0)
  al,be=-lo_,hi_
  M=max(al,be)
  D=be*al/(be+al)
  cands=[(be,Rat(0),Rat(0),Rat(0)),
     (D/2,Rat(0),be/(be+al),D/2),
     (M/16,1/(2*M),Rat(1,2),M/16)]
  eps,A,B,C=min(cands,key=lambda c:c[0])
  c2=A; c1=-2*A*z+B*sg; c0=A*z*z-B*sg*z+C
  wt=1+(eps*GAM*UNIT*(1<<HBIT)/(E*RAW)).__floor__()
  return wt,(c0,c1,c2)
CK={4:Rat(5,3072),5:Rat(13,12000),6:Rat(313,92160),7:Rat(11,10000)}
PK={6:(Rat(-15,8),0,Rat(45,16),0,Rat(-15,32),0,Rat(1,64)),
  7:(0,Rat(105,16),0,Rat(-105,32),0,Rat(21,64),0,Rat(-1,128))}
QK={4:(Rat(105,256),0,Rat(15,64),0,Rat(9,128),0,Rat(1,64),0,Rat(1,256)),
  5:(Rat(945,1024),0,Rat(525,1024),0,Rat(75,512),0,Rat(15,512),0,Rat(5,1024),0,Rat(1,1024)),
  6:(Rat(10395,4096),0,Rat(2835,2048),0,Rat(1575,4096),0,Rat(75,1024),0,Rat(45,4096),0,Rat(3,2048),0,Rat(1,4096)),
  7:(Rat(135135,16384),0,Rat(72765,16384),0,Rat(19845,16384),0,Rat(3675,16384),0,Rat(525,16384),0,Rat(63,16384),0,Rat(7,16384),0,Rat(1,16384))}
EPS0=Rat(500,10**12)+Rat(24*105,10000*16*GRID**8)
M0B=-(-EPS0*UNIT//1)+100
R0B=-(-(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
R1B=-(-2*(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
from math import lcm

def scaled(weights):
  den=lcm(*(v.denominator for v in weights))
  return den,tuple(int(v*den) for v in weights)
# The endpoints in absolute value are q/32, (q+1)/32.
def bink(k):
  return k if k>=0 else -1-k
# Clear the polynomial denominators by 2**(6*j), j=4,...,7.
_PK={k:[(i,int(c*(1<<(k+5*(k-i))))) for i,c in enumerate(PK[k]) if c] for k in PK}
def eta_poly(k,q,z):
  u=v=0
  for i,w in _PK[k]:
    u+=w*(q if w>0 else z)**i
    v+=w*(z if w>0 else q)**i
  return max(abs(u),abs(v))
_ETA,(_A4,_A5,_A6,_A7)=scaled([CK[j]/(GRID**j<<s) for j,s in zip((4,5,6,7),(24,30,36,42))])
@lru_cache(None)
def eta_positive(q):
  z=q+1
  a,b=q*q,z*z
  m4=max(abs(a*a-12288*a+(3<<22)),abs(b*b-12288*b+(3<<22)))
  if a<=6144<=b:m4=max(m4,3<<23)
  m5=max(abs(-a*a+20480*a-(15<<22)),abs(-b*b+20480*b-(15<<22)))
  if a<=10240<=b:m5=max(m5,5<<23)
  v=_A4*m4+_A5*z*m5+_A6*eta_poly(6,q,z)+_A7*eta_poly(7,q,z)
  return -(-(expneg(min(a<<68,32*E))+2)*v*UNIT//(E*_ETA))
def eta_bin(k):
  return eta_positive(bink(k))
# x has denominator 2**86. Horner in x**2 uses denominator 2**172.
_QTABLE=[]
for j in (4,5,6,7):
  d,w=scaled(QK[j])
  require(d==(1<<(d.bit_length()-1)), "dyadic moment")
  _QTABLE.append(([(v<<(172*(j-i))) for i,v in enumerate(w[::2])],172*j+d.bit_length()-1-80))
_RHO,(_R4,_R5,_R6,_R7,_RP4)=scaled([Rat(1013,2000000)/(GRID**4<<40),Rat(3,5000)/(GRID**5<<40),Rat(13,4000)/(GRID**6<<40),CK[7]/(GRID**7<<40),Rat(19,1474560)/(GRID**4<<344)])
@lru_cache(None)
def rho_positive(q):
  a=(ROOT*q)**2
  b=((ROOT+1)*(q+1))**2
  w=[]
  for p,s in _QTABLE:
    v=p[-1]
    for x in p[-2::-1]:v=v*b+x
    w.append(isqrt(v>>s)+1)
  m=max(abs(a*a-(6*a<<172)+(3<<344)),abs(b*b-(6*b<<172)+(3<<344)))
  if a<=3<<172<=b:m=max(m,6<<344)
  v=_R4*w[0]+_R5*w[1]+_R6*w[2]+_R7*w[3]+_RP4*m
  return -(-2*(expneg(min(a>>93,32*E))+2)*v*UNIT//(E*_RHO))
def rho_bin(k):
  return rho_positive(bink(k))
@lru_cache(None)
def _allowances(lo,hi):
  bins=range(lo,hi+1)
  dm=M0-M0B-max(map(eta_bin,bins))
  require(dm>=0,'local eta')
  er=max(map(rho_bin,bins))
  return dm,min(R0,er+R0B),min(R1,2*er+R1B)
_TB_DEN=2*E*GRID*T.denominator
@lru_cache(None)
def _tb_terms(i):
  den=32*T.denominator
  n=2*den*E*i+64*E*GRID*T.numerator
  return n,n+2*den*E,den*(ROOT+(i+1>=0))*(i+1),den*(ROOT+(i<0))*i
@lru_cache(1)
def local(i,j):
  a,b,c,d=_tb_terms(i)
  x,y,z,w=_tb_terms(j)
  dm,r0,r1=_allowances((a-z)//_TB_DEN,(b-w)//_TB_DEN)
  dt=_allowances((x-c)//_TB_DEN,(y-d)//_TB_DEN)[0]
  return dm,dt,r0,r1

def approx(law,i,j,row,h,dx,dy):
  lo,coeff=row
  k,fr=divmod(nominal(i,j,h,dx,dy),E)
  k-=lo
  a,b=rawop(fr,h,dx,dy)
  jw=jumpweights(fr,h)
  if h==1:
    (m,f,u,p,q),(mt,ft,ut)=base_direct(law,i,j)
  else:
    d1,d2=directop(h,dx,dy)
    m,f,u,p,q=direct(law,j,i,d1,5)
    mt,ft,ut=direct(law,i,j,d2,3)

  dm,dt,r0,r1=local(i,j)
  if dm:
    m=m[:-1]+(m[15]-dm,);f=f[:-1]+(f[15]-dm,);u=u[:-1]+(u[15]-dm,);p=p[:-1]+(p[15]-dm,);q=q[:-1]+(q[15]-dm,)
  if dt:
    mt=mt[:-1]+(mt[15]-dt,);ft=ft[:-1]+(ft[15]-dt,);ut=ut[:-1]+(ut[15]-dt,)
  raw=[]
  kw=None
  jw4=[]
  for z,w in jw:
    if k+z==-lo:
      wt,cs=kink(fr,h,z)
      kw=(k+z,w,wt,[(i,c.numerator,c.denominator<<34) for i,c in enumerate(cs) if c])
    else:jw4.append((k+z,*w[3:]))
  for (vs,jumps,zs),e in zip(coeff,(r0,r0,r0,r1,r1)):
    err=0
    v=vs[k]
    for kz,x,y,u_,w in jw4:
      g=jumps[kz]
      err+=g[0]*x+g[1]*y+g[2]*u_+g[3]*w
    if kw is not None:
      kz,w,wt,cs=kw
      g=jumps[kz]
      if wt:
        v=list(v)
        for r,zr in enumerate(zs):
          if zr:
            for c,num,den in cs:
              quot,rem=divmod(zr*num,den)
              if 2*rem>den or (2*rem==den and quot&1):quot+=1
              v[8*r+c]+=quot
        require(max(map(abs,v))<=VMAX,'kink digit')
        err+=g[0]*wt+sumprod(g[1:],w[1:])
        e+=1
      else:err+=sumprod(g,w)
    e+=err>>HBIT
    if not any(v):
      raw.append((0,)*15+(e,))
      continue
    if h==1:
      t=sumprod(a,v[47::-1])
      av=map(abs,_TAIL(v))
    else:
      t=sumprod(a,v)
      av=map(abs,v)
    s=RREAD(t.to_bytes(336,'little',signed=True))
    tail=abs(s[0])+abs(s[2])+abs(s[5])+abs(s[9])+abs(s[14])+abs(s[20])
    rem=e-(-sumprod(b,av)>>64)+tail
    raw.append((s[15],s[10],s[16],s[6],s[11],s[17],s[3],s[7],s[12],s[18],
          s[1],s[4],s[8],s[13],s[19],rem))
  A,B,J,P,Q=raw
  return m,f,u,p,q,A,B,P,Q,mt,ft,ut,J

def l1(v):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=v
  a,b,c=abs(a),abs(b),abs(c)
  if c>b:b,c=c,b
  if a>=b+c:s=180*a
  elif c:
    s=180*a+r_ceil(15*((b+c-a)**3-max(0,b-c-a)**3),b*c)
  else:s=90*b+r_ceil(90*a*a,b)
  return (s+180*t+60*(abs(d)+abs(f))
     +45*(abs(e)+abs(g)+abs(j))+30*(abs(h)+abs(i))
     +36*(abs(k)+abs(p))+23*(abs(l)+abs(o))+20*abs(n))

def neg(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  return -a,-b,-c,-d,-e,-f,-g,-h,-i,-j,-k,-l,-n,-o,-p,r

def _exnorm(x):
  return sumprod((360,180,180,120,90,120,90,60,60,90,72,45,40,45,72,0),map(abs,x))

def avgprod(x,y):
  return avgft(moments(x),x[15],_exnorm(x),y)

def moments(x):
  # 1575 times the mean of x times each monomial in slot order.
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  t=d+f;s=k+p
  D=525*a+175*t+105*(n+s)
  K=315*a+105*t+63*s+75*n
  L=105*e+63*(l+o)
  return (1575*a+525*t+315*s+175*n,
      525*b+315*g+175*i,525*c+315*j+175*h,
      D+140*d+120*k,175*e+105*(l+o),D+140*f+120*p,
      315*b+225*g+105*i,175*c+105*(j+h),175*b+105*(g+i),315*c+225*j+105*h,
      K+120*d+112*k,L+12*l,175*a+105*t+75*s+63*n,L+12*o,K+120*f+112*p,0)
def avgft(w,r,ex,y):
  T=y[15]
  return sumprod(w,y),1575*r*T-(-35*(T*ex+r*_exnorm(y))//8)

def one(c):
  m,f,u,p,q,A,B,P,Q,mt,ft,ut,J=c
  e,g=r_sub(f,A),r_sub(u,B)
  z=r_sub(B,A)
  lo,hi=span(e)
  a,b=span(g)
  mn,M=span(m)
  R=refresh(m,f,u,p,q,P,Q,e,g,z,hi,a,M)
  _ex=_exnorm(ft)
  _w=moments(ft) if _ex else (0,)*16
  v,t=avgft(_w,ft[15],_ex,(u[0]-A[0]-J[0]+g[0],u[1]-A[1]-J[1]+g[1],u[2]-A[2]-J[2]+g[2],u[3]-A[3]-J[3]+g[3],u[4]-A[4]-J[4]+g[4],u[5]-A[5]-J[5]+g[5],u[6]-A[6]-J[6]+g[6],u[7]-A[7]-J[7]+g[7],u[8]-A[8]-J[8]+g[8],u[9]-A[9]-J[9]+g[9],u[10]-A[10]-J[10]+g[10],u[11]-A[11]-J[11]+g[11],u[12]-A[12]-J[12]+g[12],u[13]-A[13]-J[13]+g[13],u[14]-A[14]-J[14]+g[14],u[15]+A[15]+J[15]+g[15]))
  x,y=avgft(_w,ft[15],_ex,(3*z[0]-J[0],3*z[1]-J[1],3*z[2]-J[2],3*z[3]-J[3],3*z[4]-J[4],3*z[5]-J[5],3*z[6]-J[6],3*z[7]-J[7],3*z[8]-J[8],3*z[9]-J[9],3*z[10]-J[10],3*z[11]-J[11],3*z[12]-J[12],3*z[13]-J[13],3*z[14]-J[14],3*z[15]+J[15]))
  w,r=avgprod(A,ut)
  V=-(-12*(v+t)//35)
  mu=(4*(x+2*w))//35
  me=-(-4*(y+2*r)//35)+1

  tm=upper(mt)
  if lo>=0 or hi<=0:
    _me=45*e[0]+15*(e[3]+e[5])+9*(e[10]+e[14])+5*e[12]
    ea=8*abs(_me)+360*e[15]
  else:
    ea=2*l1(e)
  if a>=0:
    ga=0
  else:
    _mg=45*g[0]+15*(g[3]+g[5])+9*(g[10]+g[14])+5*g[12]
    ga=360*g[15]-8*_mg if b<=0 else l1(g)-4*_mg+180*g[15]
  _d=r_sub(ut,ft)
  c1=ea*upper(_d)
  if lo>=0 or hi<=0:
    _v,_t=avgprod(_d,e)
    c1=min(c1,-(-8*(_v+_t if lo>=0 else _t-_v)//35))
  c2=2*ga*upper(ft) if ga else 0
  if b<=0 and ga:
    _v=sumprod(_w,g)
    _t=3150*ft[15]*g[15]-(-35*(g[15]*_ex+ft[15]*_exnorm(g))//4)
    c2=min(c2,-(-8*(_t-2*_v)//35))
  mn=max(1,mn)
  c3=-(-(ea*min(mn,max(hi,-lo))+ga*min(mn,max(0,-a)))*tm//mn)
  if R:
    tm_mean=-(-(45*mt[0]+15*(mt[3]+mt[5])+9*(mt[10]+mt[14])+5*mt[12])//45)+mt[15]
    R*=min(tm,tm_mean)*360
  return V,mu,me,ea*tm,ga*tm,R,c1,c2,c3
SCALE=360*UNIT**2
def bounds(i):
  return max(i-7*GRID,-7*GRID if i>=0 else 0),min(22*GRID,i+7*GRID+1)

def _h0(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  a0=4*d+k;a1=8*b+2*g;b0=8*b+6*g;b1=8*d+4*k
  d0=4*d+6*k;d1=6*g;g1=2*k;k0=k>>4
  c0=2*h;c1=4*e+l;e0=4*e+3*l;e1=4*h;h1=3*l;l0=l>>3
  n0=n>>2;o0=o>>1;r+=15
  return ((a+((a0+a1)>>4),(b0+b1)>>4,c+((c0+c1)>>3),(d0+d1)>>4,(e0+e1)>>3,f+((n+2*i)>>2),(g+g1)>>3,(c0+h1)>>3,(i+n)>>1,j+(o>>1),k0,l0,n0,o0,p,r),
      (a+((a0-a1)>>4),(b0-b1)>>4,c+((c0-c1)>>3),(d0-d1)>>4,(e0-e1)>>3,f+((n-2*i)>>2),(g-g1)>>3,(c0-h1)>>3,(i-n)>>1,j+(-o>>1),k0,l0,n0,o0,p,r))
def _h1(x):
  a,c,b,f,e,d,j,i,h,g,p,o,n,l,k,r=x
  a0=4*d+k;a1=8*b+2*g;b0=8*b+6*g;b1=8*d+4*k
  d0=4*d+6*k;d1=6*g;g1=2*k;k0=k>>4
  c0=2*h;c1=4*e+l;e0=4*e+3*l;e1=4*h;h1=3*l;l0=l>>3
  n0=n>>2;o0=o>>1;r+=15
  return ((a+((a0+a1)>>4),c+((c0+c1)>>3),(b0+b1)>>4,f+((n+2*i)>>2),(e0+e1)>>3,(d0+d1)>>4,j+(o>>1),(i+n)>>1,(c0+h1)>>3,(g+g1)>>3,p,o0,n0,l0,k0,r),
      (a+((a0-a1)>>4),c+((c0-c1)>>3),(b0-b1)>>4,f+((n-2*i)>>2),(e0-e1)>>3,(d0-d1)>>4,j+(-o>>1),(i-n)>>1,(c0-h1)>>3,(g-g1)>>3,p,o0,n0,l0,k0,r))
def halves(c,axis):
  return list(zip(*map(_h1 if axis else _h0,c)))
def _q0(x):
  a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
  a0=16*a+4*d+k;a1=8*b+2*g;b0=8*b+6*g;b1=8*d+4*k
  d0=4*d+6*k;d1=6*g;g0=2*g;g1=4*k
  c0=8*c+2*h;c1=4*e+l;e0=4*e+3*l;e1=4*h;h0=2*h;h1=3*l
  f0=4*f+n;i0=2*i;i1=2*n;j0=2*j;r+=15
  return ((a0+a1,b0+b1,c0+c1,d0+d1,e0+e1,f0+i0,g0+g1,h0+h1,i0+i1,j0+o,k,l,n,o,p,r),
      (a0-a1,b0-b1,c0-c1,d0-d1,e0-e1,f0-i0,g0-g1,h0-h1,i0-i1,j0-o,k,l,n,o,p,r))
def _q1(x):
  a,c,b,f,e,d,j,i,h,g,p,o,n,l,k,r=x
  a0=a+d+k;a1=b+g;b0=b+3*g;b1=2*d+4*k;d0=d+6*k;d1=3*g;g1=4*k;k0=k>>4
  c0=c+h;c1=e+l;e0=e+3*l;e1=2*h;h1=3*l;l0=l>>4
  f0=f+n;i1=2*n;n0=n>>4;o0=o>>4;p0=p>>4
  return (((a0+a1)>>4,(c0+c1)>>4,(b0+b1)>>4,(f0+i)>>4,(e0+e1)>>4,(d0+d1)>>4,(j+o)>>4,(i+i1)>>4,(h+h1)>>4,(g+g1)>>4,p0,o0,n0,l0,k0,r),
      ((a0-a1)>>4,(c0-c1)>>4,(b0-b1)>>4,(f0-i)>>4,(e0-e1)>>4,(d0-d1)>>4,(j-o)>>4,(i-i1)>>4,(h-h1)>>4,(g-g1)>>4,p0,o0,n0,l0,k0,r))
def quadrants(c):
  a,b=zip(*map(_q0,c))
  return list(zip(*map(_q1,a)))+list(zip(*map(_q1,b)))
AREA=4096
SPLITBITS=';A3qU?Ogx>Z~gs0(n2>(gr*sGVLoJ$Ew8rli}hL9Lcs|;X>j2!wp#0)3lt=TN~KgWvp!NCJ!pNeDJ?BP)H<2aY-aJ9SLznVj+_tZ(BToC^Y&dT7epdX%`#GJlWDJnU}bx;r<^T%6HAgkLt$xhg5b9Oiz%I8JZLPwE}PfMexl9!&MGPPB^oQIHh<aTK;7NE*sep3m>sD@6#{S-2qCIztfZ6o+{O-6rcIk#J-H`MOFkunM5I0muUF-u;PJqRU-=E)=%Z`>llv>9^Tu+xb{^@+YwYAh(~=Bpz^<3F_W*&ZQZacIh{{U{=t%;^P`+yM9JLw;!Q{Qqp~yi)`2195ZommB!j(bT)|mvi#!7J&^SynS5$aB0-9BAqxnw+8Nk9P`z*+la0s-*9W6UcU6c<k_Fce$=HBN<neo28!Fmv#VP7jebNO85tY@+hVn)<Rp$lkUj{pum`qr5?BcP*Xg>ES~<%fY}67+32>adj0pYX0?kikxt+_!<}Dk?qb#kf=bbLUdgoS_;ou$D}Q)HKib0tYysxG##LR+DZi+8zVL?gq59_AtN8snV}AK8^&=>Pf`=lk)ZMMtBhuX0F*|G?C$8PyKQHR$0nchkQg~?l=@12V%>gGN><}57i{j1*M_$nvXli~`F$t1Mo{S3uBKq%bsh0(1k_Tv+YVNbh6m^{S!E%GRF(b()g>4@Wf9`nh7UW5XeXeDNd~;ZhOut^LeMwmHUCOtS)~*>-_>E8DzMWCbR!KpM1YrP(9dQ>ha&~+V^#DEejY~B0os8^e|Q&3YEUo-UX%BBPHs!e-I$HcvT*dUMn+48IU;+!Dp$1IHDn#jvK!!EbrdFs$fIE)9rd!Z@!9xKN!EkfE9kmS$NC`Le1<qfyKXXI`xoTT3?3@eO20?X%Z(DyY=F9Fsej8MSw0Y`fVVoflJ)ffOyjVfc9u<r@MI4U=#C7#65*iE<NZN*!-tP|$u$K5$16t?EvK0utT+hx=m*_VWNZYV_kJ7jZu$}+l9Vq#$e<xM;3QE8yiuoOA+niJA2Kw#g>rsyE)SZO7JalDt}py%LVXWq(Si0k&e(QL+X($6nB08NL&)tCht+m4PL;%Q$O|be!r5`z7Y1LXeGdo3z+<8$lrJ%OBOCnk!x|H?(xOdBB=NJx*d|>|kD{`W`q!frZ}aaSt9?QrxdY-8`{Z`cMMrOi`6Yy5oI)M1jVnt$5C@@;sy43YALiu?O_~RE+@D(b;w{YX3ab)@`0twda~#Evcku=~OYU>T6?|c8d$6t7G^Rm7ksOpcXe6>VIoa20XW2@pSbDW;Oa7!n#<4e*$NQ(P=O+VbKHrs@%Aj{|VL#f8kUNH=fBa&uBIqc8dahL3qZ)3YKKg7qd7nxzjpyD(=&Z0*&eDwI`~V7*e5!2KY1_}_IW;UNUM^6ydeCr6+KF>b)#i3cxU}fX_tsWteLB6GSDY5Hn0pES%zZrbh6eA6!IBj0nxO4E8nWE%86CoWnLY}FGcCs-H?Ra{Dt<vE5A?l74ZBcLPbTj<NuC@U*16b9F}Ug77SCB_#y+}rH%IZG7A$4#;o}|XXJT=EtX}8y^&UZ}u~z=09kw36@n>vXb#pSfn0MIzhTPw^?U8bjVY5{e7Ia`nSDnGm3XYxAZ%U7{=V&)hEMgAz6#CFV+yu`_v&YLXbCCAthuslFr<K9^glLl*prc%okI)li6)b)XTZrw(IZg_LQB!{c9iZR2q9Dcy6ON70oN#2F@#?VMK)CdT;tg<ONV_u(hK>I~%PEil+vNi2-$u>Fz4>KHr<MAT%m;i%_c&{PXOIi0KD6|l>q#0nQlMaCJR$Kf%Mj;>JV#`TAufNtR6T!r1xpQO1U2TX^iChW{F{lvHv^aIVEIOY;QDIhhx@R}Mz@qfb+JhlwX2d>c@!rU;Q5(}VBK>>s$F4GoUZNkdnYuXu;0Gj=RvfCzoTXa<QKBU5O&0CR|J<AU)S8Z@CY$OG--2rkJ)h`$Vl_(duT9G(7i&f1`lD2*#6?&+}Fix{UBF*om$GC!fsdSP9b}(TK?r^Lg?srYpGtR?A!lCFOWUTism=W3cTYMNRPy-#NT1{16c6oUx!*Che=f^ZOfm7PA1gh)$38*t-P!ZBT2%6`e(^O$Ty0inIRD-&Sg~lZ(qNw@7PLIhgi($!1aV#{25&&)B}tN;?;5SPt?9QQ#H$&_39xJgeEL|;Ttz4`+m{^(~bXLmUYJ%kyRA03hr?GlanL=jx~vKKH62thwsQT7ozsKuhRAi*AU@LB%P5Vo$(o5OO;BLd?3cVY!`-H^Tm7|a?+3C%ZZyb3c3k6?okinP_tg%5q@&FG~>W5W27JHp<xqQPX3+c;5$hpW>Xv%XqsM~*ryG>X-!$R3xI3m7{q4`d`>`-*vlKTq)RJ^jQ^Y{WE^UJT|mz(ql@Fgz7nf^ld`A_!O2M+5a<?%Jfpdbx*x%Xr4g$a?hl{~<2imO{mfubS9qN~0vNpmiLjmf?}x*jCE88gt8YRRT=7#h>Uto+B`Hv1%=0y@5`=Gq_rR?w@R-TS5yycHhah-wHM4STRKBlru70$a#QOC)5IS#j1Ktjxx$r4$M%HY=rI6Un0qR^N_oZkW{S<txyEW>n4NiZ*U#*tMkLJ{=qy?6rd4LKvdpD3DDL6yPOQm5o!?=Yf{qH#CA5qE_NEX8C-|EJ-gKBrf%2NsAEN|Ghi+P3?nz7bP^x`rPeaWd$O>if(Iz!kt1cSj1>p_p-Vjzck^}i@cCdlHf9s~+mQ*>U%ECb;W;kpw0(}Goz?4*by(@$G86nF7p3x$tGRRJ0bP{<g;zrE>Kuyds1N5BVj=?M0ZFw2zuq1mZV@nLFSnqDe1=d}WwL2#b@q-_WbjzZ2?{=vRq2mDTI&s)P`-kP<878pAdKG`p4!Rsy~f~Ph4JBzAaFGjqDGK4l~<E1RjA2=+>AExf$H#3+>BNd6ZltS8V5~ZKz#-*Olqshox;2xz2ah;90?eCv(#d%d>G=&N$uB?r5wdJh8GJerCoqPOOL@~4M!f5hog-G8(*<+fJa6Vf>-;<Lozq?tsO~=Xju~{;@bz3oK83Tuj+>^1@Lb!_yRvMSkCpxbp6bHt^FJ7g-DJdCC9{PWlN`KD7mwxq=+C4HiQn|So`D+9d4}VCfc#`<69s%0qX4acgzfjHG*ttwc4cZMvfQvMCPuf5h&odK|ZpoXT75NyvZvc9?xH-mT*&Y?4M6!o6;{$$~JeF#+oujxj9zyuN#TL1lM=>)8ua%6+<*2?<sUN^#Mmwv1co7>3V_3}Br*kHCRTF^DZa@sEB)E1oe#=x`lcY3cHQP}VyDoezt#^~%4u~KOM~_nz3hbwrr>G=JXYdrz!GdjjBtUC@C7u}9<Ro&JwTcCod2m$PZ*-T!Chi8bg&o?ug!gv}K?r=crX}0*M{M1Gxy|Y~ipH|mL}kYvE!27f*p!NqMaf1e`6>N;H0MoQKR=ueVejo4)*jWQn1i{b#%iaYE7E=yJ&ED9qw+KJ<ZCsrL+7E2?~FQnc+A}PaSJY+`E82=`4`Rk`W)@y#NS_GiPtNT>8|4$6GBmMT#*`twG<0&C<2F*wTK4+9z)57RJR$(55I>4@U*2Ng@U(05avXJdt8W{=71oiZJSKk{oA-nXHsd&D5o9hO9Ry$+W8p=*3ty|1B6}T7Aklbkcl6i1>~g<@{NMP_czNzW0zS#117G4k5nm{*WN;6vi=#TSQhuanjn_fM_wiL-;Sbw<5Ky<_Us!xXt3cluZRGO;`)|PdphKOtZzk=Qi3)|ZNHMt-+<z$Y8_v4x~@q_`rn$?x1xU;T~SFnldQ#Ux8+!Pgo!xaTedjHyq-O5aZQ!gNj~oC@R(r~O)-f~Z|3n?3JPB~L|BxESUl~UTHGT1iOTl#wm>`Jb<Xe)d3<E|vW-S3h%zy4DJ$l}O)}d3Yn3^I>cAla)GU;FX}ayn<uQ^yslUrew0gvF1kCNa1^eOrqtnx-05RvMGw!o3??cwZOz<UGX8$J(iVs;q6R?JPaDAgmaWVIx_zdx6(MKvGv2<QRd_{Rei$!IFdalVPF*O3~ZYBxTk4~Coo@fSL1}^i!cUn?H+pw}{*uh-?H7L2cz&KD^kU5UH-4UN{3<@RP4~hT?-lGWfkGVzI4(>;v<jaFI>nk7C_0roJ(&fp0to)V{`PC-Azcsq6S1#1EWLZVVhQoljqK`7br@gl<>iqIB13#rb{tW+FkTW#C^p@$m7Zntg<$K)nUPluLULpbF+LrtVMYt{#TGyzvLP$`^p&aT3;Cm;+8-(oE)gI~?NNS%}<e1m{w86Hm;SqjV#QBPeu4Cz4_141m7I#!+$ZG@!!0}j!r*ccV>>$2YnHo?2nJT>QZA2(Y(-o^%yz<LWOIv;0P@+`g=q}41wzk$w0-ZkSOU}IGENY-5+#>3fT@F|a7wiT{7CEix^HD1;!TLEIP4Vn5y0VD4gzrCwuV~~Q2z)f21|(^N)*FxIlL|^!iAT#!(Z@llB6~D5py>IcVZ7C4Tu!acmr_0C4fJuJIOerJViH!e4qP=+%y&ud<=L-xXRr<fQ8<*;F`z`Ws3*0oxih$=hC<MQeTEIPacMsZoaIatUFdM&l#751_gF}55$Pp-cN?Z05%I;s*1dg5`${|mD<**rD9t(}DZ-fVm(%vO>YKntyZAJ(yARysq>h4eF|gsqKkQQ^>zAZ_B92Q*(0+S9-mG;$=zoyC_ZH18(32gyHPKKj^kv^&4PgSaz8ip0NsgmQ#mE<o#+&jr4x}9B2yxKVY6(~BM)Dq##gLO;e~LP=rDgLtAu-~aR{DxoqPNX?)=yS~?A-;A`zEUV8wR*qeJ$QvH$+5v5c@qRu#KS0^0E}*<PDli0B?WpT2mhlgSSM05SfQ4Na)Ed2j@r(CT<NzIHqSBhTzl4oB#iZ8VLU}l*SIBQ3YizBFS}?;TI|Qy`>ff%N`H~&K7>ZR2Pr8$HyYH_VpZ=s}X+x{<^{3g6;mSe>FnwBEZq4b;xr8E@(~0j9B@XParF6US$ky+&rJ<cXNpv>Ryr?5La_(3R!{fo|-)dO^H%g)T+O{m=(#o2Bnvota@Bpmk%jWlS>ao@ZQ>S*uF~QHcCfhFDwx{Km`zInKI1ER}cf=9h3}d7}vOD=VdM73I>4JX3)y5v-U=<2FR&!dNJp8ltHmGCB8uPZuYwA8P5Lkkq2UyTRsi|0391H<;{Ju=pO}bp(~MQq84NI4mABiccX>?b0hl{gw01g{`>S1%dmrM{&yp>v!_BbzQ>TNHdZ@WWjZeetlR8(`XM0KL#<TcwPeF|FZ3NT*fKd<25T=`@ZV2teCd4!HJcOnFsXkBc{Mwm`n!54jwD_UcDxv#S;zHJlm9YfVbT>ehsZv)>Qv9wK*l|YQB3C|vemXyZ#H{#(K$x(;*?NKX67xE<aXcdKi+W~i#7>9?EV#3w6=<Ewtar5&AKs-z<I}gdqpCzcC3$sws0(8RCfrrz&^SKYQZqBT9;~Hudy9Wtfs|H-?kyd1O+km)g8fLrWbV7F{AR|eS!53>~&fMt^Sa=bnP^jC}UR3PM=W`4kNQc31y~}VLBAF<3TiIzD9*hjfsHbmh(1gLRY3v`tbUY4wM&=>ocn|mYt$ip_tXv^4@6E(pkVr@v4`!XjPq@!3pV<2>%Lc{-8sxQ88w>_1~)B3hY1voxbN5;14%^FyB>$ZsSWKBt*(ZbXaNY$Nv1<phMdhZ)u)h>$mQbBQPKb@g^}&BS3_Jn4k4w2ooX68GrFi26OKBB4o9HpgC$?qr-cjpV;rI`)B3pzrbH_yyEvU=V8QAR)1Kk<5+J-?LgMJt$`3GB8vx^&%YPDbrYhnT3^Gr(PKa#Wm_9?!B}5lQ6n#R{#q#=0cJCvUv5Ir&KGSlj2)|sm+<j|$mkQ_#mbAaa!l248dy$-gOU-b>kI6)kT|X-JLmQ0T8%??pPWt?O5`n7bfj;t6SVg`e*<*5YBj*^0|ys<>arEss{H$r_hAN~)SBKjxIEY5r!^S>Mp4R~zLuC&VQ9LaxY`uDOPQE#>?EYia;RU(SY-#dh_rK;&6@OJ1HbpGX&9)Qx{RCQCQAkyCKg2zKi#)eb}C(Tw2w8TVYa_S=`lz3_70*#E0aCjzp-%29Gw<%>$8@E5Rb?MbULR%2q6UMaSzC<xy5dXnZc)dt8<+wQ8{+Gn8XocbZ?W?D-Pnr83Wpy0!cskcKX+v*<oBI&aVIY0vSiorzw+qzidOaKat*91U4sG9@Co%>-~28x?$kLbfnt-Aif<@LK%vDo)#lTM>dDrg4Vf(6?|{9Jlt!DTb!F7qy%4#0SZZ(a~l?UTWSe{AO)1Z=0Z+pfW$>y4OWEdt9<a|=J!XG0k8M;^b8iw_(!kM`>rn)y#Si-35cv(fw7IgiX(8u5LoX5&U$vYg6C>}Glk!=_}7}d$!~MKV3aZI`=qrq(Eh#De0!46lYH<*+UemAS)uf@%@!z`eXTa=m}HUioJ4x|F=|9s*kN4HLkkQnzIu82Voqge+jj@+Qe-?#iI@td7R>T0*ggFwXFjif)CJ~TH5D?jfQ>U|CDN2U@qAY;C}Jg{;TJVl%vS+9^?fp|VkmPeR{L`De5oYAPS*`hfphLif0p?PRoms9JIJJeW3`JLf2NMVKc?npRRkwri&6E-*VdtXr!v5Q0edxrY8MiXrD~&@LPMc`?!gQ-B>RtnS1Eg9>X0%E1i=fn)(gDFV`U@fKMX5|EO@*-WW|MfTnq826k)v#^IoxA?EM^R+?&dwb!Uaw@q@=9!ooTabqmWDu<vcP^(#snz77!MZ>=-Qv^V!mC9~g=9$e}kIA2GM6(I;SB0TB<vmn>qY}(%uh%9V2{@|=(<(3fRU=F^2JW$fD$-c^3GcsEO-yHR_{=8b#<PMj{tE0a@gT%Q=k4|ZAjQUzEFFA4=hlmZ{q_BJ+-R}$fI2FKbh(EYuHxHsI?sl+h2Q$2;lXWGA9Db(XQoS(rNk3+m+tz%Iy!5&^`}_Jxorgv|kTM!8o(Psq#4~aX?y5^4F63#u@R;l#4=}iZ+AKqazy02LFRsFA(;GcCma1TzTNbatjBy^ShQEsH+mu6xhhU?++!mBYv%N_0`Nkc^g~DkfAlfN{DXGdgS}ZUfP%^4%DMS4n$AB&DWA*nv$-1`_cru&(y!r*8A(OJR4O17fbE!6k_IYNHg*N?BGW=~<v~iDJk^%K_uapu$a2EA+GB@@juu_soau*(vTlr{Ae8-G#<?<(S&R7H_l2ADn={Q1}&26HQET~`iG2nAL+fU97tb4^CEI4oPY{Lw(gZBEI7XAF@RJyV+!g1xb0`PdzhinExy`kozBIxuu8Q&<jEqIps?|iEGZ4Z2a&N<*SP!lXixEKnKk*W>&eWJx&EH%UZYi88-BE6Ixta##g5HijRD38iqku*}B6I+(eT1;o$wdB5Y!s*Sqa37#IpU8Y_naVkt8jAjXwX?4rS<h;t?61G#53?%-OK06FNf`5l=tI&=lm|XMFz9#S#-8!)G9fo{frZO(xO(p!0=pb*_bYlf?;See{veQbhUo@sN#3nO=vz6gujfd}Vfti;G+h1Cb*$He|Kq5%>NL`ym!}xSB?&1$7Zy3(=`lQl;N6?lY_!)T2GgoajvThMNK`@MuC=(*Kck)_q#1xr@L$}MxnB}8BSS_89IJUGNr7^h-1qqL-3;g$L-+Lwiu**Hy9QOnW=x3@o9pVKQH3sOiUyYer~Z1ig3YktEBhLJTq1mdnbW-dkDpwN+UxLUyXs<zU3G{yX^YX7h65g)7W%v{e6kG(qE&NZlClMrJF2%+FT(8IXuRcN@VU^CeES-2Kb|#IjxW3b00'
NBITS=67876
@lru_cache(1)
def split_bits():
  from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
  from base64 import b85decode
  by=decompress(b85decode(SPLITBITS),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2)])
  require(len(by)==(3*NBITS+7)//8,'split bits')
  syms=[(by[(3*k)//8]>>((3*k)%8))&7 if (3*k)%8<=5 else
     ((by[(3*k)//8]>>((3*k)%8))|(by[(3*k)//8+1]<<(8-(3*k)%8)))&7
     for k in range(NBITS)]
  rows={};k=0
  def read_piece(area):
    nonlocal k
    require(k<NBITS,'split bits short')
    b=syms[k];k+=1
    require(b in (0,4,5),'piece symbol')
    if not b:return 0
    require(area%2==0,'half weight')
    return (b,read_piece(area//2),read_piece(area//2))
  for i in range(-7*GRID,22*GRID):
    l,r=inner(i)
    leaves=[]
    stack=[(j,1,0,0) for j in range(r-1,l-1,-1)]
    while stack:
      j,h,dx,dy=stack.pop()
      require(k<NBITS,'split bits short')
      b=syms[k];k+=1
      require(b in (0,1,2,4,5),'split symbol')
      area=AREA//(h*h)
      if b==1:
        require(h<64,'depth')
        for a in (1,-1):
          for c in (1,-1):stack.append((j,h*2,dx*2+a,dy*2+c))
      elif b==2:
        require(h<64,'depth')
        leaves.append((j,h,dx,dy,area//4,2,0))
      elif b:
        require(area%2==0,'half weight')
        leaves.append((j,h,dx,dy,area,b,(b,read_piece(area//2),read_piece(area//2))))
      else:
        leaves.append((j,h,dx,dy,area,0,0))
    rows[i]=leaves
  require(k==NBITS,'split bits length')
  return rows

def integrate(law,pr,i):
  l,r=inner(i)
  if r<=l:return [0]*9
  rr=rowdata([pr(a,i<0) for a in range(i-1,i+3)],i,r-1,r-l,pr.cache)
  sums=[0]*9
  def charge_piece(c,tree,area):
    if not tree:
      y=one(c)
      sums[0]+=y[0]*area;sums[1]+=y[1]*area;sums[2]+=y[2]*area
      sums[3]+=y[3]*area;sums[4]+=y[4]*area;sums[5]+=y[5]*area
      sums[6]+=y[6]*area;sums[7]+=y[7]*area;sums[8]+=y[8]*area
      return
    h1,h2=halves(c,tree[0]-4)
    charge_piece(h1,tree[1],area//2)
    charge_piece(h2,tree[2],area//2)
  for j,h,dx,dy,area,sym,tree in split_bits()[i]:
    c=approx(law,i,j,rr,h,dx,dy)
    if sym==2:
      y0,y1,y2,y3=[one(q) for q in quadrants(c)]
      sums[0]+=(y0[0]+y1[0]+y2[0]+y3[0])*area;sums[1]+=(y0[1]+y1[1]+y2[1]+y3[1])*area
      sums[2]+=(y0[2]+y1[2]+y2[2]+y3[2])*area;sums[3]+=(y0[3]+y1[3]+y2[3]+y3[3])*area
      sums[4]+=(y0[4]+y1[4]+y2[4]+y3[4])*area;sums[5]+=(y0[5]+y1[5]+y2[5]+y3[5])*area
      sums[6]+=(y0[6]+y1[6]+y2[6]+y3[6])*area;sums[7]+=(y0[7]+y1[7]+y2[7]+y3[7])*area
      sums[8]+=(y0[8]+y1[8]+y2[8]+y3[8])*area
    elif sym:
      charge_piece(c,tree,area)
    else:
      y=one(c)
      sums[0]+=y[0]*area;sums[1]+=y[1]*area;sums[2]+=y[2]*area
      sums[3]+=y[3]*area;sums[4]+=y[4]*area;sums[5]+=y[5]*area
      sums[6]+=y[6]*area;sums[7]+=y[7]*area;sums[8]+=y[8]*area
  return sums

RAD=597
@lru_cache(maxsize=None)
def inner(i):
  l,r=bounds(i)
  a=r
  b=l
  for j in range(l,r):
    u=max(0,abs(292893*(i+j+1)-711600*GRID)-293893)
    v=1707106*max(0,abs(i-j)-1)
    if u*u+v*v<=(20000*RAD*GRID)**2:
      if j<a:a=j
      b=j+1
  return (a,b) if a<b else (l,l)

def tail_bound():
  require(480<=RAD<=597,'disk')
  return Rat(7*(expneg(RAD*RAD*E//20000)+2),12*E)

def finish(sums):
  require(len(sums)==9 and all(type(x) is int for x in sums),'totals')
  den=AREA*SCALE*8*GRID**2
  def hi(x):
    return Rat(x*E,den*(PI-2 if x>=0 else PI+2))
  def up(x,d=10**12):
    return Rat(-(-x.numerator*d//x.denominator),d)
  tail=up(tail_bound())
  v,mu,me,e,g,r,c1,c2,c3=sums
  vals=dict(V_up=up(hi(v)+3*tail),mu_lo=-up(hi(me-mu)),
       mu_hi=up(hi(mu+me)+3*tail/2),
       abs_e_up=up(hi(e)+tail),neg_g_up=up(hi(g)+tail),
       R_up=up(hi(r)+tail/2),tail_mass_up=tail,
       eD_up=up(hi(c1)+tail),gF2_up=up(hi(c2)+2*tail),
       squares_up=up(hi(c3)+3*tail))
  d=max(Rat(1,2)-vals['mu_lo'],vals['mu_hi']-Rat(1,2))
  cost=vals['V_up']+6*vals['R_up']+3*sum(vals[k] for k in ('eD_up','gF2_up','squares_up'))
  cost-=Rat(153,8)*tail
  fair=max(cost+d,6*d)
  cap=Rat((cost*10**12).__floor__()+1,10**12)
  bias=Rat((d*10**12).__floor__()+1,10**12)
  require(0<=vals['mu_lo']<=vals['mu_hi']<=1 and min(vals.values())>=0,'integrals')
  require(0<cost<cap<=Rat(119600,1000000) and 0<=d<bias<=Rat(1,1000),'stationary cap')
  vals.update(T=T,d_mu=d,C_up=cost,fair_up=fair,c_cert=cap,b_cert=bias,
        L_plus_d=1+(Rat(1,2)-bias)/cap+Rat(1483896385,30000000000))
  return dict(sha256=HASH,**{k:str(v) for k,v in vals.items()})

def groups(ranges):
  law=state(Path(__file__).with_name('witness.b85').read_bytes())
  @lru_cache(6)
  def pr(i,k):return packed_row(law,i,k)
  pr.cache={}
  for lo,hi in ranges:
    yield list(map(sum,zip(*(integrate(law,pr,i) for i in range(lo,hi)),strict=True)))
