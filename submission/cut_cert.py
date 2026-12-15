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

GRID=12
D=1<<30
E=1<<80
ROOT=isqrt(2*E*E)
T=Rat(-3557999,10000000)
HASH='40b8502401fc350dc4664c547c04c63514fafd22f4fa39f166284b100ccc4c59'
MERR=-(-(1500000000*GRID**2+40000000000)//GRID**6)+500
RERR=-(-MERR*283//100)

def require(ok,msg):
    if not ok: raise ValueError(msg)
def atan(invd):
    # fixed, even number of terms and a bound on all divisions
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
    # small argument Taylor with guard digits
    one=E<<48
    v=one
    for j in range(24,0,-1):
        v=one-(v*x//(j<<10)>>80)
    for j in range(10): v=(v*v)>>128
    return (v+(1<<47))>>48

DENS=(1048575,1048575,131071,131071)
def selection():
 for i in range(-80,208):
  d=1 if -25<=i<72 else 2 if -48<=i<127 else 4
  if i%d:continue
  row=[]
  for j0,j1 in ((-80,0),(0,236)):
   js=[j for j in range(j0,j1,d) if abs(i-j)<=96 and max(i,j)>=0]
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
    from bisect import bisect_left
    # source centers (k+1/2)/16, target x/GRID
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
# Use two tables and a Taylor residual only when both final integer
# roundings are unambiguous. Fall back to expneg near either boundary.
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
    # Approximate prefilter. These operations DEFINE the state.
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


# B-splines on the half line. Exact derivative jumps of 6 times each
# truncated basis and the full translated basis (index 3).
def trunc_jumps(d):
    # Six times jumps of B_3(x+3-d) 1_{x>=0}, d=0,1,2,3; d=3 is full spline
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
    # propagate derivatives r as (7-r)! times r-th derivative just left of cell.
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
@lru_cache(12)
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
        # Centers -P0+2 ... 1 from negative columns, then +2, +3, ...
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

# Exact fast products of scalar (packed-lane) cubic polynomials in b.
# Toom evaluation at 0,±1,±2,3,∞. Remove only common low zero limbs.
def evaluate4(v):
    a,b,c,d=v
    p=a+c; q=b+d; x=a+4*c; y=2*b+8*d
    return (a,p+q,p-q,x+y,x-y,a+3*b+9*c+27*d,d)

def tmul(a,b):
    if not any(a) or not any(b):
        return (0,)*7
    # strip trailing zero bits shared by all packed values
    z=a[0]|a[1]|a[2]|a[3]
    i=(z&-z).bit_length()-1
    x=evaluate4([v>>i for v in a])
    if a is b:
        j=i; y=x
    else:
        z=b[0]|b[1]|b[2]|b[3]
        j=(z&-z).bit_length()-1
        y=evaluate4([v>>j for v in b])
    r,p,q,l,m,n,w=(u*v for u,v in zip(x,y))
    s=((p+q)>>1)-r-w
    d=(((l+m-2*r)>>3)-16*w-s)//3
    b=s-d
    s=(p-q)>>1
    t=(((l-m)>>2)-s)//3
    e=(((n-r-9*b-81*d-729*w)//3)-s-8*t)//40
    c=t-5*e
    return [v<<(i+j) for v in (r,s-c-e,b,c,d,e,w)]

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

# Apply the four profile columns involving at least one full spline.
# The other six have support only near the trace at zero.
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
    def fourth(y):
        return y-((4*y)<<W)+((6*y)<<(2*W))-((4*y)<<(3*W))+(y<<(4*W))
    return y0,y1,y2,y3,fourth(y4),fourth(y5),fourth(y6),fourth(y7)
def pp_fast(cols,lo,n,k):
    # Keep full exact product for lanes lo-1 through lo+n-1.
    start=lo+2*P0-8
    e=W*start
    cut=(1<<((n+8)*W))-1
    e0=(1<<(e-1))
    z=W*P0
    ed=(1<<(e-z-1)) if e>z else 0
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
                center=[sum(x*r for x,r in zip(line[4:],p[4:]))<<(2*z-e) for p in PROF]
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
# Signed lane extraction by bias, restoring the factor 36 before scaling.
RAW=GRID*FACT*(48*D)**2
UNIT=1<<40
RSHIFT=34
def jets(z,lo,n):
    e=8*W
    mask=ones(n)
    H=mask<<(W-1)
    L=H-mask
    bias=(H<<e)+(1<<(e-1))
    # Encode the reduced-scale input z as 9z mod 2**96.
    check=mask*((1<<W)-(1<<91))
    bottom=(1<<(W*n))-1
    fmt='<'+'4xq'*n
    bias2=(1<<(e-1))+(mask<<(e+90))
    fix=mask*((1<<95)-(9<<90))
    def extract(x):
        y=(x+bias2)>>e
        require(not(y&check),'large raw')
        return unpack(fmt,(((9*y+fix)&bottom)^H).to_bytes(12*n,'little'))
    vs=list(zip(*map(extract,z)))
    def column(a):
        s=0
        for x in a:
            y=(x+bias)>>e
            r=((~y)&H)>>(W-1)
            s+=((y&L)^((r<<(W-1))-r))+r
        b=s.to_bytes(12*n,'little')
        return [36*int.from_bytes(b[i:i+12],'little') for i in range(0,12*n,12)]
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
        # Signed first-order jumps at zero, one per first-coordinate power.
        zs=tuple(36*(right[r+1]-sum(left[r+h]*h for h in range(1,8))) for r in range(0,56,8))
    else:zs=None
    return vs,jumps,zs
def rowdata(rows,i,jend,n):
    # jend maximum j, n cells
    lo=nominal(i,jend,1,0,0)//E-6
    require(lo-8+2*P0>0,'t mesh')
    return lo,[jets(v,lo,n+12) for v in raw56(rows,lo,n+12)]

def r_bounds(z):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    t+=abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    x=(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0)
    return a-t+d+f+k+n+p-x,a+t+x

def r_hi(z):
    # Upper half of r_bounds.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    return (a+t+abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
            +(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0))
def r_lo(z):
    # Lower half of r_bounds.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    return (a-t-abs(b)-abs(c)-abs(e)-abs(g)-abs(h)-abs(i)-abs(j)-abs(l)-abs(o)
            +(d if d<0 else 0)+(f if f<0 else 0)+(k if k<0 else 0)+(n if n<0 else 0)+(p if p<0 else 0))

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
    # Retain quartic terms, charging all higher products by absolute sums.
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

def r_ceil(x,y):
    return -(-x//y)

def r_excess(t,p,H,delta,c,z):
    # Bound 10^9 times both (j-r*p)_+ and t*(j-r*p)_+.
    e=r_hi(delta)
    h=r_hi(H)
    E=max(0,h+(0 if e<0 else c if e>=z else r_ceil(c*e,z)))
    if not E:
        return 0,0
    a,b=r_bounds(t)
    if b<=0:
        return 0,0
    p=r_scale(p,999999999)
    # N = H*t + (999999999*p)*delta. Signed cancellation across the cell.
    N=max(0,r_hi(tuple(map(int.__add__,r_prod(H,t),r_prod(p,delta)))))
    if e>=0 and c:
        N+=c*b if z<=0 else r_ceil(max(0,c*b-r_lo(p)*z)*e,z)
    den=a-min(0,e)
    if den>0:
        E=min(E,r_ceil(N,den))
    return E,min(N,E*b)

def r_cost(a,w,s,t,x,y,E,S):
    # a lower bound on own budget, w upper on other, s own tail upper,
    # t other conditioning probability lower, x total and y own variance.
    full=r_ceil(x*E,a+E) if E and a>0 else x if E else 0
    d=a*t-w*s
    part=min(y,r_ceil(S*t,d)) if d>0 and t>0 else x
    return full,part

def refresh(m,f,u,p,q,A,B,P,Q):
    z=r_lo(r_sub(B,A))
    l,h=r_bounds(r_sub(Q,P))
    G=r_sub(m,u)
    ef,sf=r_excess(f,p,r_h(P,p),r_sub(f,A),max(0,h)*1000000000,z)
    eu,su=r_excess(G,q,r_h(Q,q),r_sub(B,u),max(0,-l)*1000000000,z)
    if not (ef or eu):
        return 0
    M=r_hi(m)
    a,b=r_bounds(p)
    a*=999999999;b*=999999999
    v,w=r_bounds(q)
    v*=999999999;w*=999999999
    F=r_hi(f)
    g=r_hi(G)
    L,U=r_bounds(u)
    D,T=r_bounds(r_sub(m,f))
    def var(t):
        return (M+3)//4 if 2*t>=M else r_ceil(t*(M-t),M)
    x,y=var(min(F,T)),var(min(U,g))
    k,j=r_cost(a,w,F,L,x+y,x,ef,sf)
    i,o=r_cost(v,b,g,D,x+y,y,eu,su)
    return min(max(k,i),k+o,i+j)
# Taylor linear maps. Coefficients in x,y ordered by total degree then y.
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

# 21 signed 128-bit lanes grouped by decreasing x exponent.
JX=[tuple(NBIT*((5-n+b)*(6-n+b)//2+b) for b in range(n+1)) for n in range(6)]

@lru_cache(256)
def basis(h,dx):
    # X^i Y^k, prior to translation by the fractional panel center.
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
    # Translate in Y by t/E. Nine extra guard bits plus sixty for w.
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

def direct_strip(law,i,l,r,rev):
    # Packed along j. Slices never straddle the trace at zero.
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
    get=Struct('<'+'6xq'*n).unpack
    mask=(1<<(112*n))-1
    # 4/9 = UNIT / (48**2 * D), encoded with 48 guard bits.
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
    # Zero knot z panels from the center panel, argument u=fr/E+Y with
    # |Y|<=rho. The first-order term there is J1*w_+, w=s*(u-z), s=+1 when
    # the knot lies right of the center (z>=1), else -1. Replace w_+ on
    # [-al,be] by q(w) with |w_+ - q|<=eps: zero (be), the secant shifted
    # down by D/2 (D=al*be/(al+be)), or w^2/(2M)+w/2+M/16 (M/16).
    # Return the rounded-up weight for eps and q as a polynomial in u.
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
# Local mass error (graph.md, local eta). Bins of width 1/32 in t.
# Orders k=4..7 of the expansion, |alpha_k|<=CK[k]; M^(k)=e^{-t^2/4}P_k(t).
CK={4:Rat(5,3072),5:Rat(13,12000),6:Rat(111,10000),7:Rat(11,10000)}
PK={6:(Rat(-15,8),0,Rat(45,16),0,Rat(-15,32),0,Rat(1,64)),
    7:(0,Rat(105,16),0,Rat(-105,32),0,Rat(21,64),0,Rat(-1,128))}
QK={4:(Rat(105,256),0,Rat(15,64),0,Rat(9,128),0,Rat(1,64),0,Rat(1,256)),
    5:(Rat(945,1024),0,Rat(525,1024),0,Rat(75,512),0,Rat(15,512),0,Rat(5,1024),0,Rat(1,1024)),
    6:(Rat(10395,4096),0,Rat(2835,2048),0,Rat(1575,4096),0,Rat(75,1024),0,Rat(45,4096),0,Rat(3,2048),0,Rat(1,4096)),
    7:(Rat(135135,16384),0,Rat(72765,16384),0,Rat(19845,16384),0,Rat(3675,16384),0,Rat(525,16384),0,Rat(63,16384),0,Rat(7,16384),0,Rat(1,16384))}
# Remainder ||M^(8)||<=105/16 times .0024, plus rounding and truncation.
EPS0=Rat(500,10**12)+Rat(24*105,10000*16*GRID**8)
R_LO=Rat(ROOT,2*E); R_HI=Rat(ROOT+1,2*E)
def expup(v):
    # e^{-v} <= (expneg(y)+2)/E for y=floor(vE) <= vE, monotone beyond 32.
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
    # sup over the bin of sum_k CK|M^(k)|/n^k, in units of UNIT (ceiling).
    a0,a1=tbin(k)
    s0,s1=a0*a0/4,a1*a1/4
    p4=absmax(lambda s:Rat(3,4)-3*s+s*s,s0,s1,Rat(3,2))
    p5=a1/2*absmax(lambda s:Rat(-15,4)+5*s-s*s,s0,s1,Rat(5,2))
    v=CK[4]*p4/GRID**4+CK[5]*p5/GRID**5
    v+=CK[6]*poly_up(PK[6],a1)/GRID**6+CK[7]*poly_up(PK[7],a1)/GRID**7
    return -(-expup(s0)*v*UNIT//1)
@lru_cache(None)
def rho_bin(k):
    # sup over parent t in the bin of 2 e^{-x^2/2} sum_k CK sqrt(QK(x))/n^k, x=rt.
    a0,a1=tbin(k)
    x0,x1=R_LO*a0,R_HI*a1
    v=sum(CK[j]*sqrtup(poly_up(QK[j],x1))/GRID**j for j in (4,5,6,7))
    return -(-2*expup(x0*x0/2)*v*UNIT//1)
M0B=-(-EPS0*UNIT//1)+100
R0B=-(-(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
R1B=-(-2*(Rat(2829,1000)*EPS0+Rat(1,10**12))*UNIT//1)+512
def tbins(i,j):
    # bins covering t=b-ra+T on the base cell nb in [i,i+1], na in [j,j+1];
    # r lies in [ROOT,ROOT+1]/(2E). Exact floors of 32t at both ends.
    den=2*E*GRID*T.denominator
    tn=64*E*GRID*T.numerator
    lo=(32*T.denominator*(2*E*i-(ROOT+(j+1>=0))*(j+1))+tn)//den
    hi=(32*T.denominator*(2*E*(i+1)-(ROOT+(j<0))*j)+tn)//den
    return range(lo,hi+1)
@lru_cache(4096)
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
    if dm:m,f,u,p,q=[x[:-1]+(x[-1]-dm,) for x in (m,f,u,p,q)]
    if dt:mt,ft,ut=[x[:-1]+(x[-1]-dt,) for x in (mt,ft,ut)]
    raw=[]
    for (vs,jumps,zs),e in zip(coeff,(r0,r0,r0,r1,r1)):
        err=0
        v=vs[k]
        for z,w in jw:
            g=jumps[k+z]
            if zs is not None and k+z==-lo:
                wt,cs=kink(fr,h,z)
                if wt:
                    # Absorb J1*q(u) into the center panel, rounding each
                    # changed digit (one output unit), and charge J1*eps
                    # instead of the first-order crossing weight.
                    v=list(v)
                    for c,cq in enumerate(cs):
                        if cq:
                            # round(zs[r]*cq/2^34), ties to even, in integers
                            kn,kd=cq.numerator,cq.denominator<<34
                            for r in range(7):
                                kq,km=divmod(zs[r]*kn,kd)
                                if 2*km>kd or (2*km==kd and kq&1):kq+=1
                                v[8*r+c]+=kq
                    require(max(map(abs,v))<=VMAX,'kink digit')
                    err+=g[0]*wt+sumprod(g[1:],w[1:])
                    e+=1
                    continue
            err+=sumprod(g,w[-len(g):])
        s=RREAD(sumprod(a,v).to_bytes(336,'little',signed=True))
        # Signed high words for degrees 0..4. Charge the six quintics,
        # the remaining high-degree products, and all crossed jumps.
        tail=(abs(s[0])+abs(s[2])+abs(s[5])+abs(s[9])+abs(s[14])+abs(s[20]))
        rem=e+(err>>HBIT)-(-sumprod(b,map(abs,v))>>64)+tail
        raw.append((s[15],s[10],s[16],s[6],s[11],s[17],s[3],s[7],s[12],s[18],
                    s[1],s[4],s[8],s[13],s[19],rem))
    A,B,J,P,Q=raw
    return m,f,u,p,q,A,B,P,Q,mt,ft,ut,J

def mean(v):
    # 45 times average
    return 45*v[0]+15*(v[3]+v[5])+9*(v[10]+v[14])+5*v[12]
def l1(v):
    # Integrate the absolute affine part exactly, rounding up at scale 180.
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


# Uniform square means: E[x^i y^j]=1/((i+1)(j+1)) for even-even powers,
# zero otherwise, and E|x^i y^j|=1/((i+1)(j+1)) always. _W360 holds 360
# times the latter for the fifteen quartic monomials.
_W360=(360, 180, 180, 120, 90, 120, 90, 60, 60, 90, 72, 45, 40, 45, 72)
def _hd_forms(x):
    # 1575 times the mean of the degree 5..8 part of x*y equals the dot
    # product of these forms with y's coefficients of degree two to four.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    return (225*k+105*(n+p),
        105*(l+o),
        225*p+105*(k+n),
        225*g+105*i,
        105*(h+j),
        105*(g+i),
        225*j+105*h,
        225*d+175*k+105*f+75*n+63*p,
        105*e+75*l+63*o,
        105*(d+f)+75*(k+p)+63*n,
        105*e+75*o+63*l,
        225*f+175*p+105*d+75*n+63*k)

def avgprod(x,y):
    # 45 times the mean through degree four, and the (unscaled) error:
    # |mean| of the degree 5..8 products (exact, scale 1575) plus each
    # remainder times the other's mean absolute value (scale 360), one
    # ceiling at scale 12600, plus the remainder product.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
    hd=sumprod(_hd_forms(x),y[3:15])
    sx=sumprod(_W360,map(abs,x[:15]))
    sy=sumprod(_W360,map(abs,y[:15]))
    return (a*(45*A+15*(D+F)+9*(K+R)+5*N)+A*(15*(d+f)+9*(k+p)+5*n)+15*(b*B+c*C)+9*(b*G+c*J+g*B+j*C+d*D+f*F)+5*(b*I+c*H+d*F+e*E+f*D+h*C+i*B)),-(-(8*abs(hd)+35*(r*sy+T*sx))//12600)+r*T

def avgprod2(x,y1,y2):
    # avgprod(x,y1), avgprod(x,y2) sharing the forms and sums of x.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    fx=_hd_forms(x)
    sx=sumprod(_W360,map(abs,x[:15]))
    out=[]
    for y in (y1,y2):
        A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
        hd=sumprod(fx,y[3:15])
        sy=sumprod(_W360,map(abs,y[:15]))
        out.append(((a*(45*A+15*(D+F)+9*(K+R)+5*N)+A*(15*(d+f)+9*(k+p)+5*n)+15*(b*B+c*C)+9*(b*G+c*J+g*B+j*C+d*D+f*F)+5*(b*I+c*H+d*F+e*E+f*D+h*C+i*B)),-(-(8*abs(hd)+35*(r*sy+T*sx))//12600)+r*T))
    return out

def one(c):
    # returns nine integers scaled by 360*UNIT^2.
    m,f,u,p,q,A,B,P,Q,mt,ft,ut,J=c
    R=refresh(m,f,u,p,q,A,B,P,Q)
    e,g=r_sub(f,A),r_sub(u,B)
    z=r_sub(B,A)
    # 2g - J + Z = (u-A) - (J-g), with B appearing once.
    (v,t),(x,y)=avgprod2(ft,r_sub(r_sub(u,A),r_sub(J,g)),r_sub(r_scale(z,3),J))
    w,r=avgprod(A,ut)
    V=12*(v+45*t)
    mu=4*(x+2*w)
    me=180*(y+2*r)

    tm=r_hi(mt)
    lo,hi=r_bounds(e)
    a,b=r_bounds(g)
    ea=8*abs(mean(e))+360*e[-1] if lo>=0 or hi<=0 else 2*l1(e)
    ga=0 if a>=0 else (360*g[-1]-8*mean(g) if b<=0 else l1(g)-4*mean(g)+180*g[-1])
    c1=ea*r_hi(r_sub(ut,ft))
    if lo>=0 or hi<=0:
        # e has one sign on the cell: 360E[(u'-f')|e|] = 8|45E[(u'-f')e]|.
        v1,r1=avgprod(e,r_sub(ut,ft))
        c1=min(c1,max(0,8*((v1 if lo>=0 else -v1)+45*r1)))
    c2=2*ga*r_hi(ft)
    if b<=0:
        # g<=0 on the cell: 360E[2f'g_-] = -16*45E[f'g].
        v2,r2=avgprod(g,ft)
        c2=min(c2,max(0,16*(45*r2-v2)))
    mn=max(1,r_lo(m))
    c3=r_ceil((2*ea*min(mn,max(hi,-lo))+ga*min(mn,max(0,-a)))*tm,mn)
    # R bounds the weighted refresh at every point of the cell and W'>0,
    # so the cell mean of W' (mean plus remainder) may replace its sup.
    return V,mu,me,ea*tm,ga*tm,R*min(360*tm,8*(mean(mt)+45*mt[-1])),c1,c2,c3
SCALE=360*UNIT**2
def bounds(i):
    return max(i-7*GRID,-7*GRID if i>=0 else 0),min(22*GRID,i+7*GRID+1)

AREA=4096
# Fixed visit pattern: one byte symbol per visit in row order and
# depth-first order (see split_bits); 1 = replace the cell by its four
# children without evaluating it, 4/5 = charge it through its halves
# (graph.md "Exact replay" allows any pattern; only charged pieces enter
# the sums).
SPLITBITS=';Pc@R2weaGZ~g!OqqqM-xfFdgB|J(-g|75Cb7=CxNUQ&(;G7)Fp5Qu2q17@0_7%nca|pH?yv$Xp#G;=rWwPq4@1_^By=}&!@BvptdzT25#Gw-`06<$s7yQd9Yo%0Ht5NMF7p%aGcOy6^+%{|4X~*BHWBo-|P+>b+SfML4%qK_Jf;ZPtjE5V%l`U)dF*rfHiTqAj-m?H{ECDC_rtxz`LhZTw(cCb<3Z0IxKS?j8B1jugk1Q~YZiq{Rw@^F``&NFUYIi7)p96X!;7+DlK5n2vpPBt}96C+R0%ZI>rLjA49hKF;Ypd(qDs-4kk+L(Z7{}b;wkn4@ZvcDv=m|RDFAoF@9?Uwt>Rn|MoE*zq<K4*tpO=BSJu9-EP|4%E50;bOcJv2pT1hX2uNCr!>F85dCVFJnGvL){b+ihD2Zz7kKpMy3b!e=e+#i3}-lkF$Y3c;!J(l<-#${#nHcfAUNJedLIlvB&V-rizSzUn|CAQWO-$Yl4>^M&OJI&wOmIryMrX)R$eh|PxcMwsKw5&ddnGK9Oi|5v&XBa4{Q6Ph{oBM4q^y){33oE@!#G=omlB&p#=hla_Cx@{NUrzK~k0xqm3HI72cc%-4czO{M@t1eu?k`C=`l&%<KXMik4gMuwQq=PTdCM~bvR<_k3MXp^^=C@)0jV)Qfqcdm3O5*Fd2WWqAlzMxNULX%@!j8M51}|%%7Ji?uXX+Apc8Q0&RG?1?<P^hFd)~wNL}25D5j~a#^8$J)Nmob_HwLgM<uqRA5?G*iQ)?av+B5mq?jOO*C}3LD7@4QoQ=p5Tm^GD(|*TByWLnsJoOH^WK!a>Txv2#NB6_H-~Z$ulfEk0$Z`Nlbg>$REj_lSe8bcT4MW506`g|$hj7}kn}_R;e}DcoF3VgcI$Trn;gshq)ZOG2$|7dOfH8vWzZ>)yI5p97J_?dEF`AY$Wz~e%S}*0G@ma1vi20#cyWt)V!-q)TSTgxeQm^BOznL|Wy$X7kJ)?+S{-k{Q%tnn8?RHaojUSIb@~xu&v<3H1Q7sYDs4?jERVAhvpHS6|;ZKK_Z$3Q-L$m&~BA3JacYM*agij!+{G`@bf*x+wL4qJ&fLSq7)$U3(wGgOK{dv1`!1$0ka&T_diAZ_lV&{0ULVCt6*%;j1pYDY7gS3CDa3Czz@&H|e+^qyw1UIdezkMw7g4<p4!ou)=yjD*9+y@2u5f}4mXWg|hUM?KwQS~C7T;pf9XHy^9{mruY&5IJ-ZhjrQl9={GHGP=FdFf{&<D!7Ft%?F?VUiUt;v%<tb3|`*&g9<J_(}+Dv647n*6RHEfQQ8^+2mM(l$I%UP?bcG8%(Ku2}EG4KH7z#Xh-QI(x7)^uS)laC#rCWIpXs<czj@Y+-R|jyXu3cQc~*XJ;zjpv2nD(kBrLNh_E=t;|)#jJ9;fZUwvTC!?M*7X%Pldl_0TntE}S=xSX@_tuK6$T&J<?zF?A<y<kXzVi9%H^Oh)cEJWHRaO|Boxe{s^<lERzRIZa0q5Owy#AULCRmVos?IeLxUq+QRNy}AI>~D2bf=G9%_I+8gY>seFpsb?ST-*KdaQH>irbb#w8QMD~47_)miLn)jan>&5p6Z+5$f@-a$X)-fBWfz6L+iwPCA~ahq9C;{h$|1^OTh|hEVVFEEsCQ1{{d!A1<*}EcwkCKC7;U&3J#@NW5Xh!1X7l9f%5I~+hubmn-_RP+aXlrJSW)sui|c*L62TIeR}{GAH|My%#`Z2ZR%qNi8B`lm;YLdC=@r^lM?2x`}XkY#Y(0Z>J^Fv&#rCA7I@gnf>+iJ(V7%Eta-u9L*%IwEcw8p%&H;DHM18TY)p0E7g&bGw;ZU`5QV{>W1)<9eHp84H*p$l@g8Ip=<`c%fkNv>b=)%coCbqGb3<7v@l1#zdvNW8F}yy+deov|T&7g~Z&}kxOb=C&@bERmfnZg=eft!=ZjOtDGaW85SMC7eZ|G|HoGDfB{y*J`c1`M4&xvDqDu)iC56+qm<Jm{>mBDQhi88d_zxd|9i<B^}lKyQ&6bI{qRZcpag@b1FIO}4)@NGScq+i)5t>~YtM>1J&U=EC*3Gtuz5R#2BNp#GM>{~>X4d!g0->RY-ok^iB@Ng_Gkh|fyzIp<2cp>8JIkY;VwJtP_N^x;an=KP<AWl&&Y=X=3gQM8%KPYmytH-&jvkC5nI7lZ}8&f7OPjA48N#$Z63@4<ZO=PS};~v(-cN?F>*0s0Z=e9gkA5r@aTASe}fCqe@RfrY%LDWnHOw{Av3+3$zLD7yfylcKQJxnl-dO=T%S7MTscBG?D)!19mrf{1!|Fl-Dxd9g)_GW~G*q7Ke$}>E&&a6w!-Q1WEHZ(MBaZ8S6KPuw<$_B)>aOIQGCf7MS@0_}b5uVp}ka9}KOQ1&tbvVTCK`8eZhvwFAZ|(=H<n|^zA0J&(0MG(NpgfVuxn<<lE|W;_uF)WOx=L(a<A6a~wmTk7rfYWr$GhL$np>A@oLxd&O5BA6sda3UPNpgUH#u}44ogZJ40=eSgml(~I|H5qKQeyi4@{?$pqX0}Jy(uQSaQ+S&lk5&@?<P14bLYR6YU{#Z3L``(#Zj7jxd-slc(M5kf(z7aOM~b$lt?{7X@RoaMa6tM)LpAp$Uv>e|aNkYN06V(r=Fs_Iu%Z=SU<J_3>}5+9Ug{Qr!BsW$|BX1QUxk#7dYpjG4)~X5noK?|gff{-%5KdCTu}>7-qud03wAi`l3&!HD?>?&R5LiVpD|tx~#ailbhoWb4PTH661Y7rcav&~TU7fjQ$+wX`Y3wYc8E1J9w<xRT-0Kf4&2U2PjOtKha7*^z@^O?(TsQqxA!y&5qmXbDEUAWc_8Y_2JZC041HbQ#0irmSRI{yP@GLNW@ns-y0|c44qn;lc^{fS~e<0|V$qO*;P?buL|B@w-aUea>6eQvT&5oZnptijTdyE`|2;0>UoXBE^aT04)o9tUz1C6C_I&UInFiEVg?p=LF(3Lp3fJo}wbIEM-_M9QQvs-7iBkON|S@GRV4+@bpCtVR990W>Gz`=|X2?cgb=3xVc2j%9WYTxLmFm#&ts-Q!iMb-XaOdd`~!lw5jr`D~6pN5s2NPybYW)Rxc4&$ON9)nHJ#F<)~;^x%T%1O!wE{|Jy&hH<aw7xr_g_Z37aKvCC*6`9i`fgjmhW#}<jLgP5;>I}yxrVpC;4j&3q4_FsthY8{J2m?V9RH$-&SjS|C$Fg`4>_(bK!RG0QqcjCoA3yn%2pkb|XTx2RYmIuCH!tl?<E3_R0qG=2P={jVl`pmC{9r9{LS8)Hxdbe(XH5zCAhKl=ZJ|;7VA9Dej0AXRv9Cba12ldTu70qYiS>o888ezNoMN@M89&V0S{J!pkZvdl}fIAFrUhVZdjNZ9KT66Dltd?~78a8Azo{fHsD_HJ2rX6<8d?xsDHoBbQON?FXQSzRg#*#E|YJtD#asevYs`xm*Dy_`RKMO9;u*7<r#1`umRxh^lG>LH%L<(MEwk}VR<nwHMn(g0PFL&50Vew<W%FH%Wcpu3^ZXY*dq!j>dJZ6;o%qzDqxPwP6N^OC*C6)N+ti&tv;4uODg8;XaM2kRIiWw<&ZPCT?fgiRx+2o4Y`p<~(o&lwfin_DIsTG1$br$MknGO7Tppo(5$E6AGFSWEd1&mACaZTRvXLt;N&fA8FL07&MOCFMhD0PGvmQMWXB(4X2vX*FJng!<=<W{w<>_cS-Tqn_K6htkc#j;pPV8`cld>Q>_;Qu3<ZJ{SHsGA|)`V+J$G1%eB!N#XfR+jJ8&H4g3#Xv$(&$>JFNUNB*x3pvnmhWCtUIJ|&Wf;HY&dREac|e>eN_6&8xx-5M&vQt=r-=BA^wP$g(f6wf$YtV*PRxPF|M^q-_9HpQTioKBmYxe%pJRVmh*kmY`&~4a+}jBl_F@nAD3FM=*!m-$FeQKw8f=Mue<rWYZ)p~URP)f-hRApchL&z=4R((jTce}Zn*`qM@&q45e)3NQVqQj)Ub9^BCpl%s#7BwjTDdtIUa1rB=;&lh5J53WA!bCx^PG1~<Q0?0l-gFIPaIpI0sE~sPb`jjaWn5Ru!B(B-OFK(n295%{;W2C$Btbfcg*K(r*!y%os5zD+fMjx{tgk7Tsk5iF}!s2JWL(tU1+J4`cB76(>bvxuRdRnEnVmnV|)m0BK*avKkmPc17cD1;WT&3znS_pFQOrle58yUWzqOv2g@)kE^@keA}(bQdpUKxn}j9DnYOe=M+L}t=K1pCK=SUoO6aUL45qs5ff7~2j?Xmk2oCe+Au3TkSyif$NbF}b?O*V{=vvWPG5+rQ!gJC2H?g1P{Xz9NTF5THqD3Mw5c+2~z?EfLBW$wX^%X{*<1n?-&#IpY*Ht428m{#EHL-IyUYqG=yzQ-u1DA_YxAPwpO;ck9pVjnC6BWL40}YPcw+<+XiySGv_K}<*S5Id?6OXBDlLmU%D-r^JihsxZaITrfK7ylcZ|+!AP46m2pf_{7VrFE{2Vk_{4l#^A>uriC+15>6ZL>1oV3&=}4Ju^#YW^F>#q=<QW-+2QOGfh>AunHA<1+vM10yyLc7z6pg1;DKg{)bi*1{#2;>hzXxI-`Ovc|jBJm7;dcgy(cb#UyNQ^?kb(2n!f(1J93<4lRG5+MMe6dx!S6Mdd*di>Ffc=?OO)k2!296WzOZR7uW)p)@<;f`5@u_^9tP=uvK^Bg5Opk&8;<XAcg(4y$`Do2jqYA&pK*VjNUe>CP1Xb#43*!G2{NE{q}H$D!MU+*!1-PyI|6rrCm_O>$iN)d4KKcZEiyJapjsxIb_3mpmMpjC;1z#J1LFj?97!ylwELG{+>Z&7E7Fk6(UMi?b`J3CqscWu%W_YxxEF)=h#^T=OBo51z|uFByzy~Cd8l%$7T@mSUt&H803)(+)SO3(lR'
NBITS=62434
@lru_cache(1)
def split_bits():
    from lzma import FORMAT_RAW,FILTER_LZMA2,decompress
    from base64 import b85decode
    bits=decompress(b85decode(SPLITBITS),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2)])
    # One byte per visit, in row order and depth-first order. At a cell:
    # 0 charge it, 1 replace it by its four children, 4/5 charge it through
    # its two halves in x/y. At a half (recursively): 0 charge it, 4/5
    # halve it again. Splits are not allowed below a halving.
    require(len(bits)==NBITS,'split bits')
    off={};k=0
    for i in range(-7*GRID,22*GRID):
        off[i]=k
        l,r=inner(i)
        stack=[1]*max(0,r-l)
        while stack:
            require(k<NBITS,'split bits short')
            cell=stack.pop();b=bits[k];k+=1
            if b==1:
                require(cell,'split below halving')
                stack+=[1]*4
            elif b==4 or b==5:
                stack+=[0]*2
            else:
                require(b==0,'split symbol')
    require(k==NBITS,'split bits length')
    return bits,off

# Exact restriction of a quartic to the two halves of its square.
# With X=(x+s)/2 (s=+-1, axis x; likewise for y) the coefficient of
# x^i y^j of P(X,y) is 2^-4 times an integer: scale c_ij by 2^(4-i), then
# apply the Taylor shift by s along x (additions only). Take floors and
# add 15 to the uniform remainder (15 monomials, each of sup norm one,
# each coefficient moved by less than one).
_MON=[(i-j,j) for i in range(5) for j in range(i+1)]
def _shift_ops(axis):
    # Taylor shift v -> v+1 along one axis as in-place steps a[k]+=a[k'],
    # k' holding the next power along that axis (synthetic division).
    ops=[]
    for o in range(5):
        idx=[_MON.index((p,o) if axis==0 else (o,p)) for p in range(5-o)]
        d=len(idx)-1
        for r in range(d):
            for k in range(d-1,r-1,-1): ops.append((idx[k],idx[k+1]))
    return tuple(ops)
_XOPS,_YOPS=_shift_ops(0),_shift_ops(1)
# Lane packing of the 13 polynomials: after the range check |v|<2^52 each
# shifted, scaled coefficient is a signed sum of input coefficients with
# absolute weights summing to at most 31, so every lane stays below 2^57;
# adding 2^120 per lane, one shift by 4 and reading the low 64 bits of
# each lane gives every floor exactly.
_NP=13
_LANES=Struct('<'+'q8x'*_NP)
_ONES=sum(1<<(128*p) for p in range(_NP))
_BIAS=_ONES<<52
_LOW=_ONES*((1<<64)-1)
_HIGH=_ONES*((1<<64)-(1<<53))
_OFF=_ONES<<120
_HSC=(tuple(4-i for i,j in _MON),tuple(4-j for i,j in _MON))
def halves(c,axis):
    # Restriction to the halves s*x>=0 (axis 0) or s*y>=0 (axis 1): scale
    # the coefficient of x^i y^j by 2^(4-i) (resp. 2^(4-j)) and shift along
    # that axis only; floors and +15 as described above.
    require(len(c)==_NP and all(len(p)==16 for p in c),'half arity')
    cols=list(zip(*c))
    L=[]
    for col,e in zip(cols,_HSC[axis]):
        x=(int.from_bytes(_LANES.pack(*col),'little')+_BIAS)&_LOW
        require(not x&_HIGH,'half range')
        L.append((x-_BIAS)<<e)
    ops=_YOPS if axis else _XOPS
    tt=tuple(t+15 for t in cols[15])
    out=[]
    for s in (-1,1):
        X=L[:]
        if s>0:
            for k,m in ops: X[k]+=X[m]
        else:
            for k,m in ops: X[k]-=X[m]
        new=[_LANES.unpack(((v+_OFF)>>4).to_bytes(16*_NP,'little')) for v in X]
        out.append(tuple(p+(u,) for p,u in zip(zip(*new),tt)))
    return out

def integrate(law,pr,i):
    l,r=inner(i)
    if r<=l:return [0]*9
    bits,off=split_bits()
    pos=off[i]
    rr=rowdata([pr(a,i<0) for a in range(i-1,i+3)],i,r-1,r-l)
    sums=[0]*9
    def charge(c,wt):
        nonlocal pos
        b=bits[pos];pos+=1
        if b:
            # 4/5: halves in x/y, each with half the weight (exact: even wt).
            require(wt%2==0,'halving weight')
            for q in halves(c,b-4):charge(q,wt//2)
            return
        for k,w in enumerate(one(c)):sums[k]+=w*wt
    def sample(j,h,dx,dy):
        nonlocal pos
        if bits[pos]==1:
            pos+=1
            require(h<64,'depth')
            for a in (-1,1):
                for c in (-1,1):sample(j,h*2,dx*2+a,dy*2+c)
            return
        charge(approx(law,i,j,rr,h,dx,dy),AREA//(h*h))
    for j in range(l,r):sample(j,1,0,0)
    return sums

RAD=597
def inner(i):
    # Enclose every cell intersecting the radial disk. All others use
    # the joint analytic exterior allowance in finish.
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
    # The diagnostic terms above include 24*tail in total. On the
    # symmetric complement charge 39*tail/8 jointly (graph.md).
    cost-=Rat(153,8)*tail
    # No fairness correction: keep the bias and pay it on the circuit side.
    cap=Rat((cost*10**12).__floor__()+1,10**12)
    bias=Rat((d*10**12).__floor__()+1,10**12)
    require(0<=vals['mu_lo']<=vals['mu_hi']<=1 and min(vals.values())>=0,'integrals')
    require(0<cost<cap<=Rat(119600,1000000) and 0<=d<bias<=Rat(1,1000),'stationary cap')
    vals.update(T=T,d_mu=d,C_up=cost,c_cert=cap,b_cert=bias,
                L_plus_d=1+(Rat(1,2)-bias)/cap+Rat(483556923,10**10))
    return dict(phase='all',sha256=HASH,**{k:str(v) for k,v in vals.items()})

def run(params):
    require(type(params) is dict and params=={'phase':'all'},'phase')
    data=Path(__file__).with_name('witness.b85').read_bytes()
    require(0<len(data)<=58000,'witness size')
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
