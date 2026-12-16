"""Grid 12 certificate for the Tree theorem in graph.md.
Run with --phase all to recompute all 348 rows from the witness.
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
T=Rat(-3558029,10000000)
HASH='f9bbc4bdea80a50d5a8993275e603523f7045a9a598089c45c7c6fb0d07bd806'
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
    raw=dec.decompress(b85decode(src),max_length=n*16+1)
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
    x=max((2*knots[0]-1)*GRID,min((2*knots[-1]+1)*GRID,x))
    k=max(0,min(len(knots)-4,bisect_left(knots,-(-x//(2*GRID)))-2))
    nodes=knots[k:k+4]
    out=[]
    for a in nodes:
        if a*(2*GRID)==x:return [(a,D)]
        p,q=D,1
        for b in nodes:
            if b!=a:
                p*=x-b*(2*GRID)
                q*=(a-b)*(2*GRID)
        out.append((a,p//q))
    return out

def filt(v):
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
def mass_pair(t):
    if abs(t)>=10*E:return 0,0
    y=t*t>>82
    f=E-_MA*(y-_C2)//(GRID**2*E)
    f+=_MB*((y*y>>80)-3*y+3*E//4)//(GRID**4*E)
    a=y>>68
    r=y&((1<<68)-1)
    z=E-r+((r*r*((12*E)-(4*r)+(r*r>>80)))//24>>160)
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
        keys,w=zip(*weights(nr[i,side],j))
        if len(keys)==1:return t[keys[0]]
        a,b,c,d=keys
        return blend((t[a],t[b],t[c],t[d]),w,1,30)
    out=Law()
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
            keys,iw=zip(*weights(nn,i))
            y=[zero]*sz
            m=[m_ctrl(i,-sg)]+[0]*sz
            for k in range(sz):
                j=sg*k
                x,w=mass_pair((2*j*E-ROOT*i)//(2*GRID)+_T0)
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
                    f[j]=min(x,max(0,f[j]))
                    u[j]=min(x,max(f[j],u[j]))
                    floor=(x+3999)//4000
                    p[j]=min(x,max(floor,p[j]))
                    q[j]=min(x,max(floor,q[j]))
                else:f[j]=u[j]=p[j]=q[j]=0
            out[i,side]=tuple(array("I",v) for v in (m,f,u,p,q))
    return out

def inverse(c):
    v=0
    r=[]
    for t in c:
        v=6*t-(v*280965>>20)
        r.append(v)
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

def evaluate4(v):
    a,b,c,d=v
    p=a+c; q=b+d; x=a+4*c; y=2*b+8*d
    return (a,p+q,p-q,x+y,x-y,a+3*b+9*c+27*d,d)

def tmul(a,b):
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

def shortmul(a,b):
    if not any(a) or not any(b):
        return (0,)*7
    x,y,z,w=a; e,f,g,h=b
    return (x*e,x*f+y*e,x*g+y*f+z*e,x*h+y*g+z*f+w*e,y*h+z*g+w*f,z*h+w*g,w*h)

def add_cols(a,b,scale=1):
    if scale==1:return [[x+y for x,y in zip(r,t)] for r,t in zip(a,b)]
    if scale==-1:return [[x-y for x,y in zip(r,t)] for r,t in zip(a,b)]
    return [[x+scale*y for x,y in zip(r,t)] for r,t in zip(a,b)]
def colsprod(a,b):
    left,right=a[0],b[0]
    main=[tmul(left,right)]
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
def raw56(rows,lo,n):
    def panel(a,k=1):return pp_fast(a,lo,n,k)
    m,f,u,p,q=[list(zip(*r)) for r in series(rows)]
    d=add_cols(u,f,-1)
    g=add_cols(m,u,-1)
    U=colsprod(u,u)
    J=colsprod(d,d)
    yield panel(add_cols(U,J,-1))
    yield panel(add_cols(U,colsprod(f,g),2))
    yield panel(J)
    R=colsprod(add_cols(p,q),d)
    yield panel(add_cols(R,colsprod(q,add_cols(f,d,-1))),2)
    yield panel(add_cols(R,colsprod(p,add_cols(g,d,-1))),2)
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
def rowdata(rows,i,jend,n):
    lo=nominal(i,jend,1,0,0)//E-6
    require(lo-8+2*P0>0,'t mesh')
    return lo,[jets(v,lo,n+12) for v in raw56(rows,lo,n+12)]

def r_bounds(z):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    t+=abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    x=(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0)
    return a-t+d+f+k+n+p-x,a+t+x

def r_hi(z):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    return (a+t+abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
            +(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)
            +(n if n>0 else 0)+(p if p>0 else 0))
def r_lo(z):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    return (a-t-abs(b)-abs(c)-abs(e)-abs(g)-abs(h)-abs(i)-abs(j)-abs(l)-abs(o)
            +(d if d<0 else 0)+(f if f<0 else 0)+(k if k<0 else 0)
            +(n if n<0 else 0)+(p if p<0 else 0))
def r_sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2],x[3]-y[3],x[4]-y[4],x[5]-y[5],
            x[6]-y[6],x[7]-y[7],x[8]-y[8],x[9]-y[9],x[10]-y[10],x[11]-y[11],
            x[12]-y[12],x[13]-y[13],x[14]-y[14],x[15]+y[15])

def r_h(x,y):
    return (1000000000*x[0]-999999999*y[0],1000000000*x[1]-999999999*y[1],1000000000*x[2]-999999999*y[2],
            1000000000*x[3]-999999999*y[3],1000000000*x[4]-999999999*y[4],1000000000*x[5]-999999999*y[5],
            1000000000*x[6]-999999999*y[6],1000000000*x[7]-999999999*y[7],1000000000*x[8]-999999999*y[8],
            1000000000*x[9]-999999999*y[9],1000000000*x[10]-999999999*y[10],1000000000*x[11]-999999999*y[11],
            1000000000*x[12]-999999999*y[12],1000000000*x[13]-999999999*y[13],1000000000*x[14]-999999999*y[14],
            1000000000*x[15]+999999999*y[15])

def r_scale(x,k):
    return [v*k for v in x]

def r_prod(x,y):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
    s=r+abs(k)+abs(l)+abs(n)+abs(o)+abs(p)
    t=s+abs(g)+abs(h)+abs(i)+abs(j)
    v=t+abs(d)+abs(e)+abs(f)
    w=v+abs(b)+abs(c)
    err=(r*abs(A)+s*(abs(B)+abs(C))+t*(abs(D)+abs(E)+abs(F))
         +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(K)+abs(L)+abs(N)+abs(O)+abs(R))
         +(w+abs(a))*T)
    return (a*A,a*B+b*A,a*C+c*A,a*D+b*B+d*A,a*E+b*C+c*B+e*A,a*F+c*C+f*A,
            a*G+b*D+d*B+g*A,a*H+b*E+c*D+d*C+e*B+h*A,
            a*I+b*F+c*E+e*C+f*B+i*A,a*J+c*F+f*C+j*A,
            a*K+b*G+d*D+g*B+k*A,a*L+b*H+c*G+d*E+e*D+g*C+h*B+l*A,
            a*N+b*I+c*H+d*F+e*E+f*D+h*C+i*B+n*A,
            a*O+b*J+c*I+e*F+f*E+i*C+j*B+o*A,a*R+c*J+f*F+j*C+p*A,err)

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

def r_excess(t,p,H,delta,c,z):
    e=(delta[0]+delta[15]+abs(delta[1])+abs(delta[2])+abs(delta[4])+abs(delta[6])+abs(delta[7])+abs(delta[8])+abs(delta[9])+abs(delta[11])+abs(delta[13])+(delta[3] if delta[3]>0 else 0)+(delta[5] if delta[5]>0 else 0)+(delta[10] if delta[10]>0 else 0)+(delta[12] if delta[12]>0 else 0)+(delta[14] if delta[14]>0 else 0))
    h=(H[0]+H[15]+abs(H[1])+abs(H[2])+abs(H[4])+abs(H[6])+abs(H[7])+abs(H[8])+abs(H[9])+abs(H[11])+abs(H[13])+(H[3] if H[3]>0 else 0)+(H[5] if H[5]>0 else 0)+(H[10] if H[10]>0 else 0)+(H[12] if H[12]>0 else 0)+(H[14] if H[14]>0 else 0))
    E=max(0,h+(0 if e<0 else c if e>=z else -(-c*e//z)))
    if not E:
        return 0,0
    _bt=t[15]+abs(t[1])+abs(t[2])+abs(t[4])+abs(t[6])+abs(t[7])+abs(t[8])+abs(t[9])+abs(t[11])+abs(t[13]);_bx=(t[3] if t[3]>0 else 0)+(t[5] if t[5]>0 else 0)+(t[10] if t[10]>0 else 0)+(t[12] if t[12]>0 else 0)+(t[14] if t[14]>0 else 0);a=t[0]-_bt+t[3]+t[5]+t[10]+t[12]+t[14]-_bx;b=t[0]+_bt+_bx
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
        N+=c*b if z<=0 else -(-max(0,c*b-999999999*(p[0]-p[15]-abs(p[1])-abs(p[2])-abs(p[4])-abs(p[6])-abs(p[7])-abs(p[8])-abs(p[9])-abs(p[11])-abs(p[13])+(p[3] if p[3]<0 else 0)+(p[5] if p[5]<0 else 0)+(p[10] if p[10]<0 else 0)+(p[12] if p[12]<0 else 0)+(p[14] if p[14]<0 else 0))*z)*e//z)
    den=a-min(0,e)
    if den>0:
        E=min(E,-(-N//den))
    return E,min(N,E*b)

def r_cost(a,w,s,t,x,y,E,S):
    full=-(-x*E//(a+E)) if E and a>0 else x if E else 0
    d=a*t-w*s
    part=min(y,-(-S*t//d)) if d>0 and t>0 else x
    return full,part

def refresh(m,f,u,p,q,A,B,P,Q,e,zAB):
    z=(zAB[0]-zAB[15]-abs(zAB[1])-abs(zAB[2])-abs(zAB[4])-abs(zAB[6])-abs(zAB[7])-abs(zAB[8])-abs(zAB[9])-abs(zAB[11])-abs(zAB[13])+(zAB[3] if zAB[3]<0 else 0)+(zAB[5] if zAB[5]<0 else 0)+(zAB[10] if zAB[10]<0 else 0)+(zAB[12] if zAB[12]<0 else 0)+(zAB[14] if zAB[14]<0 else 0))
    _qp=r_sub(Q,P);_bt=_qp[15]+abs(_qp[1])+abs(_qp[2])+abs(_qp[4])+abs(_qp[6])+abs(_qp[7])+abs(_qp[8])+abs(_qp[9])+abs(_qp[11])+abs(_qp[13]);_bx=(_qp[3] if _qp[3]>0 else 0)+(_qp[5] if _qp[5]>0 else 0)+(_qp[10] if _qp[10]>0 else 0)+(_qp[12] if _qp[12]>0 else 0)+(_qp[14] if _qp[14]>0 else 0);l=_qp[0]-_bt+_qp[3]+_qp[5]+_qp[10]+_qp[12]+_qp[14]-_bx;h=_qp[0]+_bt+_bx
    G=r_sub(m,u)
    ef,sf=r_excess(f,p,r_h(P,p),e,max(0,h)*1000000000,z)
    eu,su=r_excess(G,q,r_h(Q,q),r_sub(B,u),max(0,-l)*1000000000,z)
    if not (ef or eu):
        return 0
    M=(m[0]+m[15]+abs(m[1])+abs(m[2])+abs(m[4])+abs(m[6])+abs(m[7])+abs(m[8])+abs(m[9])+abs(m[11])+abs(m[13])+(m[3] if m[3]>0 else 0)+(m[5] if m[5]>0 else 0)+(m[10] if m[10]>0 else 0)+(m[12] if m[12]>0 else 0)+(m[14] if m[14]>0 else 0))
    _bt=p[15]+abs(p[1])+abs(p[2])+abs(p[4])+abs(p[6])+abs(p[7])+abs(p[8])+abs(p[9])+abs(p[11])+abs(p[13]);_bx=(p[3] if p[3]>0 else 0)+(p[5] if p[5]>0 else 0)+(p[10] if p[10]>0 else 0)+(p[12] if p[12]>0 else 0)+(p[14] if p[14]>0 else 0);a=p[0]-_bt+p[3]+p[5]+p[10]+p[12]+p[14]-_bx;b=p[0]+_bt+_bx; a*=999999999; b*=999999999
    _bt=q[15]+abs(q[1])+abs(q[2])+abs(q[4])+abs(q[6])+abs(q[7])+abs(q[8])+abs(q[9])+abs(q[11])+abs(q[13]);_bx=(q[3] if q[3]>0 else 0)+(q[5] if q[5]>0 else 0)+(q[10] if q[10]>0 else 0)+(q[12] if q[12]>0 else 0)+(q[14] if q[14]>0 else 0);v=q[0]-_bt+q[3]+q[5]+q[10]+q[12]+q[14]-_bx;w=q[0]+_bt+_bx; v*=999999999; w*=999999999
    F=(f[0]+f[15]+abs(f[1])+abs(f[2])+abs(f[4])+abs(f[6])+abs(f[7])+abs(f[8])+abs(f[9])+abs(f[11])+abs(f[13])+(f[3] if f[3]>0 else 0)+(f[5] if f[5]>0 else 0)+(f[10] if f[10]>0 else 0)+(f[12] if f[12]>0 else 0)+(f[14] if f[14]>0 else 0))
    g=(G[0]+G[15]+abs(G[1])+abs(G[2])+abs(G[4])+abs(G[6])+abs(G[7])+abs(G[8])+abs(G[9])+abs(G[11])+abs(G[13])+(G[3] if G[3]>0 else 0)+(G[5] if G[5]>0 else 0)+(G[10] if G[10]>0 else 0)+(G[12] if G[12]>0 else 0)+(G[14] if G[14]>0 else 0))
    _bt=u[15]+abs(u[1])+abs(u[2])+abs(u[4])+abs(u[6])+abs(u[7])+abs(u[8])+abs(u[9])+abs(u[11])+abs(u[13]);_bx=(u[3] if u[3]>0 else 0)+(u[5] if u[5]>0 else 0)+(u[10] if u[10]>0 else 0)+(u[12] if u[12]>0 else 0)+(u[14] if u[14]>0 else 0);L=u[0]-_bt+u[3]+u[5]+u[10]+u[12]+u[14]-_bx;U=u[0]+_bt+_bx
    _mf=r_sub(m,f);_bt=_mf[15]+abs(_mf[1])+abs(_mf[2])+abs(_mf[4])+abs(_mf[6])+abs(_mf[7])+abs(_mf[8])+abs(_mf[9])+abs(_mf[11])+abs(_mf[13]);_bx=(_mf[3] if _mf[3]>0 else 0)+(_mf[5] if _mf[5]>0 else 0)+(_mf[10] if _mf[10]>0 else 0)+(_mf[12] if _mf[12]>0 else 0)+(_mf[14] if _mf[14]>0 else 0);D=_mf[0]-_bt+_mf[3]+_mf[5]+_mf[10]+_mf[12]+_mf[14]-_bx;T=_mf[0]+_bt+_bx
    def var(t):
        return (M+3)//4 if 2*t>=M else r_ceil(t*(M-t),M)
    x,y=var(min(F,T)),var(min(U,g))
    k,j=r_cost(a,w,F,L,x+y,x,ef,sf)
    i,o=r_cost(v,b,g,D,x+y,y,eu,su)
    return min(max(k,i),k+o,i+j)
def idx(a,b):return (a+b)*(a+b+1)//2+b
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
    side=y>=0
    if side:r=y;s=y+4
    else:
        r=2-y;s=r-4 if r>3 else None
    out=[]
    if side:
        for a,b,c,d in zip(law[x-1,side],law[x,side],law[x+1,side],law[x+2,side]):
            v=a[r:s]+b[r:s]+c[r:s]+d[r:s]
            p,q,g,h,i,j,k,l,m,u,t,w,z,A,B,C=DREAD(sumprod(op,v).to_bytes(208,'little',signed=True))
            out.append((p,q,g,h,i,j,k,l,m,u,0,t,w,z,0,M0+abs(A)+abs(B)+abs(C)))
            if len(out)==n:return out
    else:
        for a,b,c,d in zip(law[x-1,side],law[x,side],law[x+1,side],law[x+2,side]):
            v=a[r:s:-1]+b[r:s:-1]+c[r:s:-1]+d[r:s:-1]
            p,q,g,h,i,j,k,l,m,u,t,w,z,A,B,C=DREAD(sumprod(op,v).to_bytes(208,'little',signed=True))
            out.append((p,q,g,h,i,j,k,l,m,u,0,t,w,z,0,M0+abs(A)+abs(B)+abs(C)))
            if len(out)==n:return out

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
        return a,b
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
CK={4:Rat(5,3072),5:Rat(13,12000),6:Rat(111,10000),7:Rat(11,10000)}
PK={6:(Rat(-15,8),0,Rat(45,16),0,Rat(-15,32),0,Rat(1,64)),
    7:(0,Rat(105,16),0,Rat(-105,32),0,Rat(21,64),0,Rat(-1,128))}
QK={4:(Rat(105,256),0,Rat(15,64),0,Rat(9,128),0,Rat(1,64),0,Rat(1,256)),
    5:(Rat(945,1024),0,Rat(525,1024),0,Rat(75,512),0,Rat(15,512),0,Rat(5,1024),0,Rat(1,1024)),
    6:(Rat(10395,4096),0,Rat(2835,2048),0,Rat(1575,4096),0,Rat(75,1024),0,Rat(45,4096),0,Rat(3,2048),0,Rat(1,4096)),
    7:(Rat(135135,16384),0,Rat(72765,16384),0,Rat(19845,16384),0,Rat(3675,16384),0,Rat(525,16384),0,Rat(63,16384),0,Rat(7,16384),0,Rat(1,16384))}
EPS0=Rat(500,10**12)+Rat(24*105,10000*16*GRID**8)
R_LO=Rat(ROOT,2*E); R_HI=Rat(ROOT+1,2*E)
def expup(v):
    y=min((v*E).__floor__(),32*E)
    return Rat(expneg(y)+2,E)
def sqrtup(q):
    return Rat(isqrt((q*(1<<80)).__floor__())+1,1<<40)
def absmax(f,s0,s1,vx):
    c=[abs(f(s0)),abs(f(s1))]
    if s0<=vx<=s1:c.append(abs(f(vx)))
    return max(c)
def poly_up(c,a):
    return sum(abs(x)*a**i for i,x in enumerate(c))
def tbin(k):
    t0,t1=Rat(k,32),Rat(k+1,32)
    a0=Rat(0) if t0<=0<=t1 else min(abs(t0),abs(t1))
    a1=max(abs(t0),abs(t1))
    return a0,a1
@lru_cache(None)
def eta_bin(k):
    a0,a1=tbin(k)
    s0,s1=a0*a0/4,a1*a1/4
    p4=absmax(lambda s:Rat(3,4)-3*s+s*s,s0,s1,Rat(3,2))
    p5=a1/2*absmax(lambda s:Rat(-15,4)+5*s-s*s,s0,s1,Rat(5,2))
    v=CK[4]*p4/GRID**4+CK[5]*p5/GRID**5
    v+=CK[6]*poly_up(PK[6],a1)/GRID**6+CK[7]*poly_up(PK[7],a1)/GRID**7
    return -(-expup(s0)*v*UNIT//1)
@lru_cache(None)
def rho_bin(k):
    a0,a1=tbin(k)
    x0,x1=R_LO*a0,R_HI*a1
    v=sum(CK[j]*sqrtup(poly_up(QK[j],x1))/GRID**j for j in (4,5,6,7))
    return -(-2*expup(x0*x0/2)*v*UNIT//1)
M0B=-(-EPS0*UNIT//1)+100
R0B=-(-(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
R1B=-(-2*(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
def tbins(i,j):
    den=2*E*GRID*T.denominator
    tn=64*E*GRID*T.numerator
    lo=(32*T.denominator*(2*E*i-(ROOT+(j+1>=0))*(j+1))+tn)//den
    hi=(32*T.denominator*(2*E*(i+1)-(ROOT+(j<0))*j)+tn)//den
    return range(lo,hi+1)
@lru_cache(maxsize=None)
def local(i,j):
    ks=tbins(i,j); kt=tbins(j,i)
    em=max(map(eta_bin,ks)); et=max(map(eta_bin,kt)); er=max(map(rho_bin,ks))
    dm=M0-(em+M0B); dt=M0-(et+M0B)
    require(dm>=0 and dt>=0,'local eta')
    r0=min(R0,er+R0B); r1=min(R1,2*er+R1B)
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
    for z,w in jw:
        if k+z==-lo:
            wt,cs=kink(fr,h,z)
            kw=(z,w,wt,cs)
            break
    jw4=[(k+z,w[-4:],z) for z,w in jw]
    for (vs,jumps,zs),e in zip(coeff,(r0,r0,r0,r1,r1)):
        err=0
        v=vs[k]
        if kw is None or zs is None:
            for kz,w4,z in jw4:
                g=jumps[kz]
                err+=g[0]*w4[0]+g[1]*w4[1]+g[2]*w4[2]+g[3]*w4[3]
            s=RREAD(sumprod(a,v).to_bytes(336,'little',signed=True))
            tail=(abs(s[0])+abs(s[2])+abs(s[5])+abs(s[9])+abs(s[14])+abs(s[20]))
            rem=e+(err>>HBIT)-(-sumprod(b,tuple(map(abs,v)))>>64)+tail
            raw.append((s[15],s[10],s[16],s[6],s[11],s[17],s[3],s[7],s[12],s[18],
                        s[1],s[4],s[8],s[13],s[19],rem))
            continue
        for kz,w4,z in jw4:
            g=jumps[kz]
            if z==kw[0]:
                w,wt,cs=kw[1],kw[2],kw[3]
                if not wt:
                    err+=sumprod(g,w)
                    continue
                v=list(v)
                for r in range(7):
                    zr=zs[r]
                    for c,cq in enumerate(cs):
                        if cq:
                            _num=zr*cq.numerator; _den=cq.denominator<<34
                            _q,_rem=divmod(_num,_den)
                            if 2*_rem>_den or (2*_rem==_den and _q&1): _q+=1
                            v[8*r+c]+=_q
                require(max(map(abs,v))<=VMAX,'kink digit')
                err+=g[0]*wt+sumprod(g[1:],w[1:])
                e+=1
                continue
            err+=g[0]*w4[0]+g[1]*w4[1]+g[2]*w4[2]+g[3]*w4[3]
        s=RREAD(sumprod(a,v).to_bytes(336,'little',signed=True))
        tail=(abs(s[0])+abs(s[2])+abs(s[5])+abs(s[9])+abs(s[14])+abs(s[20]))
        rem=e+(err>>HBIT)-(-sumprod(b,tuple(map(abs,v)))>>64)+tail
        raw.append((s[15],s[10],s[16],s[6],s[11],s[17],s[3],s[7],s[12],s[18],
                    s[1],s[4],s[8],s[13],s[19],rem))
    A,B,J,P,Q=raw
    return m,f,u,p,q,A,B,P,Q,mt,ft,ut,J

def mean(v):
    return 45*v[0]+15*(v[3]+v[5])+9*(v[10]+v[14])+5*v[12]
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

def _exnorm(x):
    return (360*abs(x[0])+180*abs(x[1])+180*abs(x[2])+120*abs(x[3])+90*abs(x[4])+120*abs(x[5])
        +90*abs(x[6])+60*abs(x[7])+60*abs(x[8])+90*abs(x[9])+72*abs(x[10])+45*abs(x[11])
        +40*abs(x[12])+45*abs(x[13])+72*abs(x[14]))
def avgprod(x,y,ex=None,ey=None):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
    v=(a*(45*A+15*(D+F)+9*(K+R)+5*N)+A*(15*(d+f)+9*(k+p)+5*n)
        +15*(b*B+c*C)+9*(b*G+c*J+g*B+j*C+d*D+f*F)
        +5*(b*I+c*H+d*F+e*E+f*D+h*C+i*B))
    hd=(225*(d*K+g*G+k*D)
        +105*(d*N+e*L+f*K+g*I+h*H+i*G+k*F+l*E+n*D)
        +105*(d*R+e*O+f*N+h*J+i*I+j*H+n*F+o*E+p*D)
        +225*(f*R+j*J+p*F)
        +175*(k*K)
        +75*(k*N+l*L+n*K)
        +63*(k*R+l*O+n*N+o*L+p*K)
        +75*(n*R+o*O+p*N)
        +175*(p*R))
    if ex is None:
        ex=(360*abs(a)+180*abs(b)+180*abs(c)+120*abs(d)+90*abs(e)+120*abs(f)
            +90*abs(g)+60*abs(h)+60*abs(i)+90*abs(j)+72*abs(k)+45*abs(l)
            +40*abs(n)+45*abs(o)+72*abs(p))
    if ey is None:
        ey=(360*abs(A)+180*abs(B)+180*abs(C)+120*abs(D)+90*abs(E)+120*abs(F)
            +90*abs(G)+60*abs(H)+60*abs(I)+90*abs(J)+72*abs(K)+45*abs(L)
            +40*abs(N)+45*abs(O)+72*abs(R))
    err=1575*r*T-(-35*(T*ex+r*ey)//8)
    return 35*v+hd,err
def _avgprod_pre(x,y,ex):
    return avgprod(x,y,ex=ex)
def one(c):
    m,f,u,p,q,A,B,P,Q,mt,ft,ut,J=c
    e,g=r_sub(f,A),r_sub(u,B)
    z=r_sub(B,A)
    R=refresh(m,f,u,p,q,A,B,P,Q,e,z)
    _a,_b,_c,_d,_e,_f,_g,_h,_i,_j,_k,_l,_n,_o,_p,_r=ft
    _ab,_ac,_ad,_ae,_af,_ag,_ah,_ai,_aj,_ak,_al,_an,_ao,_ap=(abs(_b),abs(_c),abs(_d),abs(_e),abs(_f),abs(_g),abs(_h),abs(_i),abs(_j),abs(_k),abs(_l),abs(_n),abs(_o),abs(_p))
    _ex=(360*abs(_a)+180*_ab+180*_ac+120*_ad+90*_ae+120*_af
        +90*_ag+60*_ah+60*_ai+90*_aj+72*_ak+45*_al
        +40*_an+45*_ao+72*_ap)
    _hi_ft=(_a+_r+_ab+_ac+_ae+_ag+_ah+_ai+_aj+_al+_ao
        +(_d if _d>0 else 0)+(_f if _f>0 else 0)+(_k if _k>0 else 0)
        +(_n if _n>0 else 0)+(_p if _p>0 else 0))
    v,t=avgprod(ft,(u[0]-A[0]-J[0]+g[0],u[1]-A[1]-J[1]+g[1],u[2]-A[2]-J[2]+g[2],u[3]-A[3]-J[3]+g[3],u[4]-A[4]-J[4]+g[4],u[5]-A[5]-J[5]+g[5],u[6]-A[6]-J[6]+g[6],u[7]-A[7]-J[7]+g[7],u[8]-A[8]-J[8]+g[8],u[9]-A[9]-J[9]+g[9],u[10]-A[10]-J[10]+g[10],u[11]-A[11]-J[11]+g[11],u[12]-A[12]-J[12]+g[12],u[13]-A[13]-J[13]+g[13],u[14]-A[14]-J[14]+g[14],u[15]+A[15]+J[15]+g[15]),ex=_ex)
    x,y=avgprod(ft,(3*z[0]-J[0],3*z[1]-J[1],3*z[2]-J[2],3*z[3]-J[3],3*z[4]-J[4],3*z[5]-J[5],3*z[6]-J[6],3*z[7]-J[7],3*z[8]-J[8],3*z[9]-J[9],3*z[10]-J[10],3*z[11]-J[11],3*z[12]-J[12],3*z[13]-J[13],3*z[14]-J[14],3*z[15]+J[15]),ex=_ex)
    w,r=avgprod(A,ut,ex=_exnorm(A),ey=_exnorm(ut))
    V=-(-12*(v+t)//35)
    mu=(4*(x+2*w))//35
    me=-(-4*(y+2*r)//35)+1

    tm=(mt[0]+mt[15]+abs(mt[1])+abs(mt[2])+abs(mt[4])+abs(mt[6])+abs(mt[7])+abs(mt[8])+abs(mt[9])+abs(mt[11])+abs(mt[13])+(mt[3] if mt[3]>0 else 0)+(mt[5] if mt[5]>0 else 0)+(mt[10] if mt[10]>0 else 0)+(mt[12] if mt[12]>0 else 0)+(mt[14] if mt[14]>0 else 0))
    _bt=e[15]+abs(e[1])+abs(e[2])+abs(e[4])+abs(e[6])+abs(e[7])+abs(e[8])+abs(e[9])+abs(e[11])+abs(e[13]);_bx=(e[3] if e[3]>0 else 0)+(e[5] if e[5]>0 else 0)+(e[10] if e[10]>0 else 0)+(e[12] if e[12]>0 else 0)+(e[14] if e[14]>0 else 0);lo=e[0]-_bt+e[3]+e[5]+e[10]+e[12]+e[14]-_bx;hi=e[0]+_bt+_bx
    _bt=g[15]+abs(g[1])+abs(g[2])+abs(g[4])+abs(g[6])+abs(g[7])+abs(g[8])+abs(g[9])+abs(g[11])+abs(g[13]);_bx=(g[3] if g[3]>0 else 0)+(g[5] if g[5]>0 else 0)+(g[10] if g[10]>0 else 0)+(g[12] if g[12]>0 else 0)+(g[14] if g[14]>0 else 0);a=g[0]-_bt+g[3]+g[5]+g[10]+g[12]+g[14]-_bx;b=g[0]+_bt+_bx
    _me=45*e[0]+15*(e[3]+e[5])+9*(e[10]+e[14])+5*e[12]
    ea=8*abs(_me)+360*e[15] if lo>=0 or hi<=0 else 2*l1(e)
    _mg=45*g[0]+15*(g[3]+g[5])+9*(g[10]+g[14])+5*g[12]
    ga=0 if a>=0 else (360*g[15]-8*_mg if b<=0 else l1(g)-4*_mg+180*g[15])
    _d=r_sub(ut,ft)
    c1=ea*(_d[0]+_d[15]+abs(_d[1])+abs(_d[2])+abs(_d[4])+abs(_d[6])+abs(_d[7])+abs(_d[8])+abs(_d[9])+abs(_d[11])+abs(_d[13])+(_d[3] if _d[3]>0 else 0)+(_d[5] if _d[5]>0 else 0)+(_d[10] if _d[10]>0 else 0)+(_d[12] if _d[12]>0 else 0)+(_d[14] if _d[14]>0 else 0))
    if lo>=0:
        _v,_t=avgprod(_d,e,ex=_exnorm(_d),ey=_exnorm(e));c1=min(c1,-(-8*(_v+_t)//35))
    elif hi<=0:
        _v,_t=avgprod(_d,(-e[0],-e[1],-e[2],-e[3],-e[4],-e[5],-e[6],-e[7],-e[8],-e[9],-e[10],-e[11],-e[12],-e[13],-e[14],e[15]),ex=_exnorm(_d),ey=_exnorm(e));c1=min(c1,-(-8*(_v+_t)//35))
    c2=2*ga*_hi_ft
    if b<=0 and ga:
        _v,_t=avgprod(ft,(-2*g[0],-2*g[1],-2*g[2],-2*g[3],-2*g[4],-2*g[5],-2*g[6],-2*g[7],-2*g[8],-2*g[9],-2*g[10],-2*g[11],-2*g[12],-2*g[13],-2*g[14],2*g[15]),ex=_ex,ey=2*_exnorm(g));c2=min(c2,-(-8*(_v+_t)//35))
    mn=max(1,(m[0]-m[15]-abs(m[1])-abs(m[2])-abs(m[4])-abs(m[6])-abs(m[7])-abs(m[8])-abs(m[9])-abs(m[11])-abs(m[13])+(m[3] if m[3]<0 else 0)+(m[5] if m[5]<0 else 0)+(m[10] if m[10]<0 else 0)+(m[12] if m[12]<0 else 0)+(m[14] if m[14]<0 else 0)))
    c3=-(-(2*ea*min(mn,max(hi,-lo))+ga*min(mn,max(0,-a)))*tm//mn)
    tm_mean=-(-(45*mt[0]+15*(mt[3]+mt[5])+9*(mt[10]+mt[14])+5*mt[12])//45)+mt[15]
    return V,mu,me,ea*tm,ga*tm,R*min(tm,tm_mean)*360,c1,c2,c3
SCALE=360*UNIT**2
def bounds(i):
    return max(i-7*GRID,-7*GRID if i>=0 else 0),min(22*GRID,i+7*GRID+1)

from struct import Struct as _Struct
_QPACK=_Struct('<13Q').pack
_QUNPACK=_Struct('<13Q').unpack
_QLANES=sum(1<<(64*e) for e in range(13))
def quadrants(c):
    cols=list(zip(*c))
    col=cols[0]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p0=16*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[1]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p1=8*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[2]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p2=8*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[3]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p3=4*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[4]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p4=4*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[5]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p5=4*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[6]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p6=2*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[7]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p7=2*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[8]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p8=2*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[9]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p9=2*int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[10]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p10=int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[11]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p11=int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[12]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p12=int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[13]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p13=int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    col=cols[14]; require(-4398046511104<=min(col) and max(col)<4398046511104,'quadrant range')
    p14=int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little')
    out=[]
    x0_0=p0+p1+p3+p6+p10
    x0_1=p2+p4+p7+p11
    x0_2=p5+p8+p12
    x0_3=p9+p13
    x0_4=p14
    x1_0=p1+2*p3+3*p6+4*p10
    x1_1=p4+2*p7+3*p11
    x1_2=p8+2*p12
    x1_3=p13
    x2_0=p3+3*p6+6*p10
    x2_1=p7+3*p11
    x2_2=p12
    x3_0=p6+4*p10
    x3_1=p11
    x4_0=p10
    vals=[]
    vals.append(_QUNPACK(((x0_0+x0_1+x0_2+x0_3+x0_4+1970324836974592*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_0+x1_1+x1_2+x1_3+6192449487634432*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_1+2*x0_2+3*x0_3+4*x0_4+6192449487634432*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_0+x2_1+x2_2+11821949021847552*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_1+2*x1_2+3*x1_3+11821949021847552*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_2+3*x0_3+6*x0_4+11821949021847552*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_0+x3_1+16044073672507392*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_1+2*x2_2+16044073672507392*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_2+3*x1_3+16044073672507392*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_3+4*x0_4+16044073672507392*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x4_0+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_1+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_2+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_3+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_4+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    out.append(tuple(tuple((v&1152921504606846975)-1125899906842624 for v in enc)+(c[e][15]+15,) for e,enc in enumerate(zip(*vals))))
    vals=[]
    vals.append(_QUNPACK(((x0_0-x0_1+x0_2-x0_3+x0_4+12103423998558208*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_0-x1_1+x1_2-x1_3+12947848928690176*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_1-2*x0_2+3*x0_3-4*x0_4+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_0-x2_1+x2_2+14636698788954112*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_1-2*x1_2+3*x1_3+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_2-3*x0_3+6*x0_4+16888498602639360*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_0-x3_1+16607023625928704*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_1-2*x2_2+17169973579350016*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_2-3*x1_3+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_3-4*x0_4+18295873486192640*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x4_0+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_1+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_2+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_3+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_4+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    out.append(tuple(tuple((v&1152921504606846975)-1125899906842624 for v in enc)+(c[e][15]+15,) for e,enc in enumerate(zip(*vals))))
    x0_0=p0-p1+p3-p6+p10
    x0_1=p2-p4+p7-p11
    x0_2=p5-p8+p12
    x0_3=p9-p13
    x0_4=p14
    x1_0=p1-2*p3+3*p6-4*p10
    x1_1=p4-2*p7+3*p11
    x1_2=p8-2*p12
    x1_3=p13
    x2_0=p3-3*p6+6*p10
    x2_1=p7-3*p11
    x2_2=p12
    x3_0=p6-4*p10
    x3_1=p11
    x4_0=p10
    vals=[]
    vals.append(_QUNPACK(((x0_0+x0_1+x0_2+x0_3+x0_4+12103423998558208*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_0+x1_1+x1_2+x1_3+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_1+2*x0_2+3*x0_3+4*x0_4+12947848928690176*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_0+x2_1+x2_2+16888498602639360*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_1+2*x1_2+3*x1_3+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_2+3*x0_3+6*x0_4+14636698788954112*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_0+x3_1+18295873486192640*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_1+2*x2_2+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_2+3*x1_3+17169973579350016*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_3+4*x0_4+16607023625928704*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x4_0+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_1+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_2+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_3+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_4+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    out.append(tuple(tuple((v&1152921504606846975)-1125899906842624 for v in enc)+(c[e][15]+15,) for e,enc in enumerate(zip(*vals))))
    vals=[]
    vals.append(_QUNPACK(((x0_0-x0_1+x0_2-x0_3+x0_4+15481123719086080*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_0-x1_1+x1_2-x1_3+18577348462903296*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_1-2*x0_2+3*x0_3-4*x0_4+18577348462903296*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_0-x2_1+x2_2+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_1-2*x1_2+3*x1_3+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_2-3*x0_3+6*x0_4+16325548649218048*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_0-x3_1+18858823439613952*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_1-2*x2_2+18858823439613952*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_2-3*x1_3+18858823439613952*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_3-4*x0_4+18858823439613952*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x4_0+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x3_1+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x2_2+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x1_3+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    vals.append(_QUNPACK(((x0_4+17732923532771328*_QLANES)>>4).to_bytes(104,'little')))
    out.append(tuple(tuple((v&1152921504606846975)-1125899906842624 for v in enc)+(c[e][15]+15,) for e,enc in enumerate(zip(*vals))))
    return out

_MON=[(a,b) for d in range(5) for b in range(d+1) for a in [d-b]]
def _halfrows(axis,s):
    rows=[]
    for ap,bp in _MON:
        row=tuple((m,comb(a,ap)*(s**(a-ap))*(1<<(4-a))) if axis==0 else
                  (m,comb(b,bp)*(s**(b-bp))*(1<<(4-b)))
                  for m,(a,b) in enumerate(_MON)
                  if ((b==bp and a>=ap) if axis==0 else (a==ap and b>=bp)))
        rows.append((row,(64-sum(w for _,w in row))*281474976710656))
    return rows
_HALFROWS=[[_halfrows(axis,s) for s in (1,-1)] for axis in (0,1)]
def halves(c,axis):
    cols=list(zip(*c));q=[]
    require(-4398046511104<=min(map(min,cols[:15])) and max(map(max,cols[:15]))<4398046511104,'half range')
    for col in cols[:15]:
        q.append(int.from_bytes(_QPACK(*map(281474976710656 .__add__,col)),'little'))
    out=[]
    for rows in _HALFROWS[axis]:
        vals=[]
        for row,corr in rows:
            tot=corr*_QLANES
            for m,w in row:tot+=w*q[m]
            vals.append(_QUNPACK((tot>>4).to_bytes(104,'little')))
        out.append(tuple(tuple((v&1152921504606846975)-1125899906842624 for v in enc)+(c[e][15]+15,) for e,enc in enumerate(zip(*vals))))
    return out
AREA=4096
SPLITBITS=';9DXVqFn$0Z~gt^Av1%rq>Z!1+9k>6cFHj-&yJaF8SLGu40Q%brrdWGNqDLD-Gih}6&ZQYUXzN8Ngd1a<-a_Gk->fN%@=^yijB}<sIFh@n6dIPpPSoR;@f&%iscOLdeelPbAn;XA(=?mxLSXh4;H`k!JO?=AhW0y@%+b&HiCDEt8DMuwMJ6P9Yhx#Kr2moiq=EByOml=5)4n#k%OFl84UmX+)*d8ark<xtN&BegZ(Q@nj%Eb$y}QBXGz(<f+-KObgbnB&E3$%#WB_s;qbYZ?Ic#`<Q(Tg#W9AHANap#-??-prpRJ6g=GhSna5cf@3j8$aE-Yi75tg33OOD|h%@oESUAzS;@TiIWL;`Z{?g=&TXS8fl@!J#yU@HuGoCR~3E;T?u-PE9eBo2-+#FF(ytTXXK;@*cK<~?)QcjH=7e&mOLt%ziHCeI@wRAaF0@(5FcvH`<<uX5G(!=voym&L$y{<Z-)$Q&bq8DgQrvl97Q&R))0xNm!oX;;xmhY)L8U?SmB$D)OY!r@N9)g2>)TP5-Sy5yO0vTp-q&hh>g%9lSN{W=<CE$2yBZ^ZA4lsAbP`{OO$G`{V=Bl63up!TXob~rBJ%Tt>`xJG--4g)L%^tuu<>gk#<)YEe&`5QG1>F|iXM`IhmEO4MBuV<h-eZ4mgI%|uYO!vAD6f^Z7kb^+#=y8&3yJ?(M~<a{umVyVj@QqNuUInAmv*jFVXm`Eq4o{su8}9s(b7ez*la3$B?iJDZlDJ()NM3r@%b>7PMimg73i-lPn&9MhvPwq+ad;rHMg-Uu!g3P{1WcnpNzlxQI_aUbzH{1FqC9GnSnpyj<9;t-7)j^su%D;j_X;@ChZ$n%8hlV|NOV^FW4asxr?5eT!1PN&l)z*;<LaKN;^ThS$xWEYoZtU6Drr<hskFEboD!L9{^A|<tD%$k&;dFh*m>j!Yns1F!dtJ^9ck62<W5L>PrFL<MM_|NtuS{DMdHUZBJA7-7bnsFXwz@30FRsa=~lEy}opoEmZ_G@P>7u{nQ&P2<u-I_1K{P;k=Z2uON4Pl9`GA3*w$r9;tLrg&&#J#U%y6@OBgTkSUom(e}|CDJyP*^I6mzHzeN&l7YxNkimt-!m5gFo8M7sA2+E8Td(lxjF2y_FCXpP9*OC2g)I3C<x4dKW7OTZs>he5NyL{;<}D?FnlL-tgK$oBzL07fghH$c%N0c=dmZ)!JF;TkU3?ZOdj)$0Fr%vMl;%C2YsdwZ|AB63krS+z=KdTLKQj2!kpAerRr*{d%jP;!Wl>^(kqSKrYWJ3#zVVgf+F0v`HQ&8Er4SBrL$!g}$Vie0$K)JrNVuoKMq%p)vl5Y_1@1m`JHA{Qej$G-LE@fKjB?FIN2l9)zEQ`N#`rV(6ulZUerEoXS55l+?~a+n@VD<4#1a|SOW`uYGdm(mHkt$wuVt^zFD9pR>ziZ;DU%|~D*yLX24)D`!6aEO0iaoO;Dq)9q$yGjhQp2Sx+l6u0K$x~!k!P%*N!1$Qg5ao4l3pe@8tn{=RGg~mk$vF_TTCgtc`<DT#fB*m2gWA%W{qJNOv!kn?}CnV@o-#)2>icO&{Dd<iDyD<Mu{G6d{~HW%I`f8PvDre;9ywL;ZFA?2+oiCf7MLpLo5nAUt+S8xcH=@gMzflKp~I^OAxgpN<1Q1lww%D_<RmsEHwi+y0oKK&aHrRwOw{N=&(OZwJduia6nq{&0%-Ow9to$vsP!tiJi<y?umr;j)RVI;*QwX>P^k;q;KqHqTR1!;mQ!ZH@NX7tGnUpj<pgw|!=z-Ry+vc3rP2a~+(xz8}8vBkCqe-qwN~>aj6OZa{p9#=o%Q9Tk~9l0C@qlG!K(SlKXcv8UX474rryA!(@kpTua|;-|4c>fgw%QpVA}ee=|eDd07$57z`IYRh#X-_d!xsz!kl;tC%-eA?$(M!)UK5LJy}Ujxy)XXn1>l+m@LoqYMGrJ9AG9hFNBW2pb(Ty99KJd3K+xQH3@9G9vU{BJ3kIK;*;y^DwGMZ>Q25Rp;wK{Q$uVSip1f+#sYLL(d{Ta7i&<GXnhjXeQ@8{JY=WJ#U;>vo@X69Uz{?th{wcTxvmJ-+sem3in|m9gqQN4MAN1u6f4v@7esZcPb-FM`kTBt!og|DPJ;n*&*s3{N!FY_t*ZMFxQt=X@|Q+)!g#1Jp)eqsFx<7qKHR5DNa>nN??Rd%5J4z)4k5{1kH|=y9|pBEe10)Jp_L<HK`!7F!MwM?{SO8mZDxCz4XfI;&-fzmeFG=UaI@*0#FttVA4%E{~H-&csD?N&XKN`IX#%Kn9u9iOT~O?dZ*604*@Fh{KNFjDx+L$s{m`B9)Si_DaED00<RJ%1F#1bX1Noj>X@^NS8HWNSn5A6xR(^-(fg9aUh&vIfw630SEw*n6B_{T&%FH=vX!lTuCm88f;}Y+5}Q1(Pm9l=}E}mFZ(+6Pd+z@nKAFdu&@D4$dOUk0or;1_|wdE{K(sBGhIkF;0(6NaI)vG`Y#K8l)s<?g};1yVp~k|mF3RDxR1Ek@5Jf$29`zg)<>kFj+@5gfv$e43@J3l(En$qy19PvykGm9yF-{s-WHV$4aGR64x&iP|GMcyFkC<tn1^V(%8VLU@x11@`66V93=r!rgU{ouu7J%h-U@io%q8wu^X`<hg$|I^!rU6SD2>@CSal`{t)(nsn}-fje7>RO<K%lZ;6KlwA|Tzj$&Z;!oDg@U4MaI*@xKrc+Z~)Po4v9u+zkHvwB8&NaEi^7kltl~a@mxuuUsWPS%|Gd)~%Ta+b<~<?63Dx9c|+zw+<}+>{oX%V0z^}Pt){=h|YX|93j<HSm{)vMB5{V%+!fM7}YRGv9bI{TgR=_qBlq)Ie2s6+@B_uvTc#LiKkB}?BZGCQJ_&+;pEU#wnLn>jDZ<z+%5N_-oJy(tcWD^(`9XkluU>Do+_Io(6eaYlEDQ!7?dzPu}uCB5^NE4Pgc+1$aJgG4t*9m*;b=mg+(AoNq!(b`&lF6uEc^PmWrcVonTpqI8_;*!aiSA)XFU<|AJZ2^?}*6|0wPr4+Gmrk{Q`%y&De$F&@`lA^zrtEVY=E@1yT;Fya$;eZAI$zG5fs<6Z{ZG&+VuGUez|Dj(JY_F9nGi;Y|D5?5YguE66g8)y^xDY_RJwrJ~05$k0`A*kEfkkJyo7Rp9Sk^hVVe?hGH$FhW7OMX%%UvH}%#AvqIT>Ihiw+aaXa^4UkXyjH@@?if%EEc;F4;4oO(*tq^>f@|d&4X6|E0igoCSK`AaEp0!=ka%iw0_9k+Ak+Kb{+#mI`QXqx2Utd=n2yTSqN&(-)kHLaAB;ScM^uGJ`->op1)x5@rMcMU`Zz|GY8@VPz{Lp`DYD6nGs>)mE}Ep7m#_9*IsTxTdcyqZ#7$150F!YfwnzfFb~t#&W;xHS#}rAPif)L-G!)rfDOEV4q_fFR*zthd<Gy{=FlRH-7yoocT-XI7ti)WM^?Fc0nNy&uT{6#NK>0hAz<K<qj_i1J=PaGQEkj<e>MC|oV}CRjNE#52}Bpdoh-)Oo=921%wyvuFDKFlzk!8+NpqeVL&Qu9f>;`bS4x*Nq*-P3P73B59E$M#Fi8A2I;TmT$w+a~fl27Nu*B)jqDdioY{9`tUmEfr_L+QAQ%t4{SQ*zR>)mk<e#>eNW8GFHB1Ba(mKZmy3o{7bOK()J3sP`)7jL9Xe2CAsf`W<D-_4!OD1S^=y%6cE2+xuvr))foT0Y5=cK7bKecm(u6cZv&%gsr-$#vixC0!@sokr>+MjMXJ=rK!wh5xSxgl%9HB5{7AlT#I@2>FyO{@c6-LtpJ>oSVK&nZ-1#dFqM%a$BWVgNcl*pJfY)Eg2quU`mZdT~)V$5#M-Kw_rVZS*hr8gYE#I7`L28&p>J@zz((aL?iI<)6;OQi%kUQvg_zx*)PUgT6=X?<wUfF`(>J|D@DO2WSDhmmf5I;l<L@UXFy4Nh&$&B`!j`L$fD(@H(zQ0@6NY0d9+}xD+PDQXsjj0VmvfUYKs{9+q4Pot?u#T?C^42Js@A~CJ(q9)l+j`$s{CoQ0AinW5FtcyVmD~iO0hdsZdJ6(kW>B?Qho(<NLB2D1#`Y<RKI0EEux+t_`uveVP%0aD+J5^s)IgW=gy34v!4<D(zv>E|nx4C*w_V-s^pUUlk=Mh33fOW@t4>F@c58jb)0ngXn;rA(0ZQ@I;hc>#V1pi<H>fK9l((kzVkE?vs=8UMf0%*@DDKn?l>vK#PF9WI=cP_=LX@evj*&py(SXZ_j_sfO=6(M%l-(F<}$+FdP5O%T?o$lJasb$-i_Fc>s!mpnj3fTJJLN#O$*7Z=)#IK(qZJBOe!kD_6(C<qzEqskL&tT2ys*Yo_hkz(dh{rq$iMcfGpfPw|go%<`Q*6&ZF=1+B5IOI!z)a7k)B76cZ$)R^3xtxx^s-4)*DADLjOy9eNG`A<>v+Q65Dz!_DcIpN8qeGj#$&9eTp+iP;zR3d3jPB{o`B}5aafTf+^3WOq{z(`jV5T56o2a2>zKiu0~+U8w+<Q_#QU>lR|?G&q()oc&k3<(VAz&KBcNE~-zuQ2!63jn_Di`Fwk@PV{<LT9^R@zds6q;ve+TzQ1)YoTQ?F{D51C1LYkQ(LAmZu6|HeySub{5y><6mrwBvx2k}9P%vkxup<ov#a@L?{HLS)^lu+W`h(77b_oSQILgWR_a3xoq~tAy83_nzQ`BIuEa^Gz&w?S<#Wox2$T6yfAHW5_R3+o&E4@AbXvWMySPI?TnsYA2A0pM8>9isqzSUCK|$^dTbIZFN;&>nRm%eV%NFp^gwj9p6AgSE5pMHl1qNmvdyZ>6qs>l9N*G7<9x&na?T$eEJ6R3WD+7DEFny_hPfu9BBc)ax{MQ$lAk^t@!Y+IXDtN)cJB7qj2LuaXqKQh3b`u99XF?hmu5(`q*CzXb92B~gRjc7`-M_QeQrtGeq9fsw%|yQ8EErV#J+2vCNo9Gt<>g4^Qr+?&-JTaQ?m^Y);ezH!HgPNxq6^Z){<F{CFu1k%lbNk?=Ry%}2cvthw(UWuFX=6Z9D51mzhP+Cs)i^wlAjj}?u?MPd>GaXr5+?c>IX7IV+!d`i~!k;nxwpP&U_#ki0lfRSfW6zG}ce~A~RFhngQG3*pHVcAErnU;tQ7D1;3YifdSTMRV^ZQqBJJ~&T&*VjwbI=ynX#PNk37gk}7rTd3lI|hZWUUA+w*7Lq(wD-|fP8fx@#xvUdc~<Xj0xN+BheBA6X|QsO2Z`LunFQ1^fkFKtG!*_o+4+2$-t8usF8%X1v(Q07T>!TbOsKC=E2uya6Nxd9ly;Zr2;gWSC^o<DyH{w65&YEEjG4g%Xvlq2>gYnjJ=ik6&nZL?Tj3hD9SCUKasJ6=j4%{?*Zd42|HI=<XIR_qcuO2UH+K6u|u!Pay58iTX-$kh3n6NdV|ew(d-**^W<Q8g}4Vw>)dGRj9p!@Zoi#nMLeHp~bK@<nEwVfP>ne)ZZxdswW3aCcT62&$Ko!4}~H$nhXm0=1-a^uJrOPvQOTu$e($vA(u&A4DZuLd~=@A$-K-h)wc3J~$mX3xymQcdTv4D40C)ygKCV4Za-N(4E!be@FXPiOHNd9zG2LQ`>9?^N5B18R99-27Mq@ZLia>(l_1w|3Oh&{2C-*D$Tua@*s&f??0aP-k+qC_igG>Dn01n5LMKPrzc~+z|8#lVoDAO;>CQh?-SIB!SndRDlMb=bmZZHGEJ@D_64rWQv2WY_Gp=QCW1KEE!%(O|E?Ktz>C1jP*hZ=R@BEz$)y<z%A`NrM`0<*Q-_xMPmaL2zJ7Y-zo!tuqTTo7G`UFg!rD?aLYF(;o>s~2eHH(4tVn{Fm_Gkdqq`4P!6Obxhcf5bUoM7~=R;SG2+Nq^oHrmd06aDCwIS4JJ0OlkhKsMr4R6eYEJ+(W>>exqAx*vOo_)zsg2|R}=3Z!_RWgzT4GIgWvKO0eZXx7KRm?2g;8+iV{V`vS$q8nq*tag1U_JrQs^daO={kdx3-1s8S}kc}BUG`T3|N%Q`#XNUz4I%Eb!Aq3?|f~?DgF@YI2t0des$jI1-~h+>H;k|;fl=c5%xcS$0XQr&&Cp}^XYktfgn@s`AgYU--2^RlY|!n5m4Pe$-<;FQ8c+X-oaHF_mm3YKy;_fU`?ntze@%iYMh6M{xH&c8P#3)M*lqLk6=obb$X?`$US-ukmyM{9(fK96o_gT;y}xz156ruu4%liE~Rc?ptCVfezYCER*YhNG+p&U*I%|x5**`ftS4n`&%_Zmy?nptS_8C6X_PRZ2baL&``{;O#MRH?C4~;Msf5vm!e}}u%np__b2!V265i3<Az45`xye|xW0c#;EYoi~+T5Ura5RA>7!RCSVYz4AiF>T<mI-^>V(S5XT1R!%(&;NeDI4!>Y?NGeXBMg43yzKKyEU@@S|7$s?nvg7O6U?^0hsqXXDjhz`lPNYjoTpVc1VmL5kIpJ4&)Z>zc<VAR+l)YEl@wlA#<o+>cOE|8X~|+o9r)(;Vq=3U7Xaug!M62)XiN(e~{^(IWtIQJGZ&e{(6>_tnwy|ZGARytoxAwL1nFy{5V$MvTGoQ<!ugT2&frYKR)E1ZqosC_ROFY<Vh_P)>?KA^eyWi6)GUukM2$qmL~t|U`8Q~E9-0UiW3gW6+7M6onBcVahT^|BNP>ouEoV*)((|jK(Y#*u0SQWN#Qp)iH_(DNXQp3vhSPx`FLw-ATIwBo~<h_#48(C$xg~A{b``bq6n0qi_7b{zyy0M7`1rmi}af%x2gc%YAqE`k=`L)PWyI$O6#DMEZ1*8`bcIOnIV8)ge7EZAeL@vq0_gPP&%iY>#-=9Jlssns^W8kbs+7Th{_zdU1xP?KNkexjK)h(@O(57n9^s$<{TQ_tEq$2zyc%kQ;dLGo!LNG$eSmrQfTjsbhd^mCkk)f?cP$Zl<ZvzXk-X~(=`I=uSKJgo+36*Vtr$`7Af*HU7;k!1Jl`2Lx8#3m4bB_WtXX@Ar5i{a^oOoTTe`8Ip<@=3EX?`h}QC(KFVx-+y{UVB!)x%Tl6_8CAyLJ6<HV!g;OT@MQqI>i4<{zw0~H_VPc`1s^Hs5HAdup2FuY<ZFtw_yG`;nkV}urc0T+zTp$U!?GQr94uB=AU(5OPh^-Cwz2wq1cQ0}n9<|2Ku<FOn*y+l58vTk+<R1^=APao>_hSVUVx=FqT{yX&P@*M{K)JkV-F8Bt$^JhWCJhW3TdgotE@;1vAp8DVJhI>V&oFi2>N>^Tlq=#gDbYqcWYs@4K4pYzhe~FN<JSo|I3~X=mV&Jeczk@kHh=x3s?K)me=DT6_A>&S`RDp&Zx*>%nAh51L4<{wMIdmFx>)Stz*KR$>~X>xF+6N67WLdRb6-Jk#!XQ$)nqiH0{{'
NBITS=62216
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
    rr=rowdata([pr(a,i<0) for a in range(i-1,i+3)],i,r-1,r-l)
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
                L_plus_d=1+(Rat(1,2)-bias)/cap+Rat(483556923,10**10))
    return dict(phase='all',sha256=HASH,**{k:str(v) for k,v in vals.items()})

def run(params):
    require(type(params) is dict and params=={'phase':'all'},'phase')
    data=Path(__file__).with_name('witness.b85').read_bytes()
    require(0<len(data)<=64000,'witness size')
    law=state(data)
    @lru_cache(6)
    def pr(i,k):return packed_row(law,i,k)
    ans=[0]*9
    for i in range(-7*GRID,22*GRID):
        term=integrate(law,pr,i)
        require(len(term)==9,'row')
        ans=list(map(int.__add__,ans,term))
    return finish(ans)

if __name__=='__main__':
    require(sys.argv[1:]==['--phase','all'],'usage: --phase all')
    print(json.dumps(run({'phase':'all'}),sort_keys=True))
