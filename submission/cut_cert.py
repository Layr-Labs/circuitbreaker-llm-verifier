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
T=Rat(-35580021,100000000)
HASH='8eda2a86f609d64e16fcdc3c854b4958e0a03e8b67fd2db3ad9638a04abaf5ac'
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
                    for r in range(7):
                        for c,cq in enumerate(cs):
                            if cq:v[8*r+c]+=round(zs[r]*cq/(1<<34))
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


def avgprod(x,y):
    # 45 times mean through degree four, and (unscaled) uniform remainder.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
    s=r+abs(k)+abs(l)+abs(n)+abs(o)+abs(p)
    t=s+abs(g)+abs(h)+abs(i)+abs(j)
    v=t+abs(d)+abs(e)+abs(f)
    w=v+abs(b)+abs(c)
    err=(r*abs(A)+s*(abs(B)+abs(C))+t*(abs(D)+abs(E)+abs(F))
         +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(K)+abs(L)+abs(N)+abs(O)+abs(R))
         +(w+abs(a))*T)
    return (a*(45*A+15*(D+F)+9*(K+R)+5*N)+A*(15*(d+f)+9*(k+p)+5*n)
        +15*(b*B+c*C)+9*(b*G+c*J+g*B+j*C+d*D+f*F)
        +5*(b*I+c*H+d*F+e*E+f*D+h*C+i*B)),err

def avgprod2(x,y1,y2):
    # avgprod(x,y1), avgprod(x,y2) sharing the absolute sums of x.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    s=r+abs(k)+abs(l)+abs(n)+abs(o)+abs(p)
    t=s+abs(g)+abs(h)+abs(i)+abs(j)
    v=t+abs(d)+abs(e)+abs(f)
    w=v+abs(b)+abs(c)
    wa=w+abs(a)
    out=[]
    for y in (y1,y2):
        A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
        err=(r*abs(A)+s*(abs(B)+abs(C))+t*(abs(D)+abs(E)+abs(F))
             +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(K)+abs(L)+abs(N)+abs(O)+abs(R))
             +wa*T)
        out.append((a*(45*A+15*(D+F)+9*(K+R)+5*N)+A*(15*(d+f)+9*(k+p)+5*n)
            +15*(b*B+c*C)+9*(b*G+c*J+g*B+j*C+d*D+f*F)
            +5*(b*I+c*H+d*F+e*E+f*D+h*C+i*B),err))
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
    c2=2*ga*r_hi(ft)
    mn=max(1,r_lo(m))
    c3=r_ceil((2*ea*min(mn,max(hi,-lo))+ga*min(mn,max(0,-a)))*tm,mn)
    return V,mu,me,ea*tm,ga*tm,R*tm*360,c1,c2,c3
SCALE=360*UNIT**2
def bounds(i):
    return max(i-7*GRID,-7*GRID if i>=0 else 0),min(22*GRID,i+7*GRID+1)

AREA=4096
# Fixed visit pattern: one byte symbol per visit in row order and
# depth-first order (see split_bits); 1 = replace the cell by its four
# children without evaluating it, 4/5 = charge it through its halves
# (graph.md "Exact replay" allows any pattern; only charged pieces enter
# the sums).
SPLITBITS=';TW+Js9gX6Z~g!OqqqM-xfFdgB|J(-g|75Cb7=CxNUQ&(;G7)Q|0C^0{qHjPG;6oFV2#Y@*j7Y01(L9t1Yo_AFJ&8_`7Bwu++H|Hp4I}5@_}bbZ!pDkWd%YRooL>A`OO(9RC#0o%-~L?j#VCtVBSLTg=@rBNjdzxtn{c&T(E2{!8jXo=Y`bIP(`?fHqhyfVQ7I)`XyeSS4pCor1rpp1bM3@^djV@3uCJVuj~pGp-UU(`Zs|BoXpq4OvP@W6_`#Tus5Hy`sQ*2_~$(B`v|h*PxOruY$2)*)Qf<X%7`;3Ja0k5cDs<B#2|z@bY1U)K>B^hDOJt7F_Ai>LyCL`q#jNgjEHa{p^t;dXx|(jncp?KbB!0p>vfN9T$L}j4hw=#vLo-oOCH5f%NPnyGA|9fLtV_#l(Xtzp03+J{g#zDW0tqd2B|#19Uuk=d!yJ3irnQ9MronQNSC$PSrfP2OdN^B39sC*fGdx?5%U@I=A22fmJMyW(peUnb>(>uLlT=Ra*oM2K}mC*+|(CTY1?NOQ}XHMP=BLrsETW!+i%>oAjyRp|4GXRV#@2F$9uQ8g9U8+G8d+qBdKlA&+4Iy#<*Cmc!to>N~eX7o7PJQ+H8`e0^$_u47i?}u!2WKrc`I<e47atPp}v(n)g~}6zD9CBz5>4hs5=y$^upAlvLeosG-xtbX!)<<0cIOlta|%A4<!u+pjj8N4gk(EGg8U&+25S*k8b6!X(wmQKMo-vn{58pQL;%T{T;c#m#g)1hNsIMD6mfX;T#6lS`92ZR<4Wp9C#o_VCK|93GufCEx#mv_<{ay&;f6u_z4PYtoNNFJcZ$bb9dBMKL%nt%fgf9<bZR!FyBtYyLH-Z|Gs`M)OW+8<H8M_E~&V6(6cR)PcKb79*`iFC7i3hs!DgQ(D6)<MJd)Pb+0I#;1Z(T$S>ziZ-Mm!9R`9A$$q_phd~D-%#k2)h%FgM-V)6lw}+GS;=o`qEi&gJ0Q(<Aks(rB#tsSpZZFAj-AMeb#xDT<pv@PWx=|V23mH?+&PpXqI4EhG6>=HJP2nctbDsXlwQ}==Pqo$=y=3Y@ZS{j;kOE^0z5a(u;E-V;3N{w_u?ZKa;nFhXvv<6!i1K8*6t-b<K)42^=nPMf0F2hdJVGhh4~FECbsk57$ZbW0@w92RYeJO)gP;wUR~;<`?NpI-`quJXG?KO4E%kjye8+ytO^>m;9VND+@n<(@o~s*kWN=)>2)^RgJVop{AP(ot!#R1(*ld90XGCl?Sp|U^k2U;*KTN?BNMp*P2*Oe;giW)VK7LpRpndvJnuDilH_rXwdMU^=4&B7{6N#1mbcxAHc1AKNDn^&XRcGKnQmf~g1l%&kL|_vhAQxk1CL(5l&%H_c|vf_UFT&f6Kg;6`e~>K%6vk+*or%*bjKsvhF1is=VvxytsMtwEJ_MD%`@QTF@|Fc5re7Pg~w`y{bJOjJFtmzfD}2e6-tvMKtNrOV&6mKa^&2Y1|1yVA3#{BivL#-uI`ru9K-0G56WyP9k9GOS;k?FgeFd!iM}CDHC8a~k1ad&90#2S$6@~~-*xL9UlA&5{7N3G$w7ZT4GY8CQE8DO!QJb|fvqw>bB%@f#2rXGe<i;VT|5ghZ2O+uZNbq4N~2qMZVenPAZw}JHLST66Cf+Gc4#sn1bHs}MZ3HaOqlWs`WUL_Aa(H@UZk{-mTPET@U#y4&3RxC?zQP+_6b71Q#3qSKF2_M7#(Jym)w8mHnh+lZuq75>})ipH*X_^M;K_kf_;L)v>&70p<n_I0i?N+>gY8&eSZ<y4ef<wUsi5lQAlfFWm>T**)Rar1fnC1JkD<_+UaN02@yu-KS3lxs#ZW$=D|wcisXi+-Pb|HRkDRm7lp>+N-DjUlOR1$GdYWNfenG>GMTvgxPo>iA5;wFJU`8|1Frty58m7SOiQt7DG^c9w|~r=u(!TQEJPR5$J?*?uIPgFT?v7UMe=;}QE-j2ZUgg@EKcOf)_l##8EQB{e2eWBI)(SAT$M10V$FD@r3QUIIgeu%=8vmBIMJ15)}@Cdw1-HD^tpAO;GkP1RO@(OaS19bTFF>r=T9Y}5L|lP4x+HF{fa(DCnt-|X=~t&d3JeU%??l&JY_C;Vmbhzl~JFNZwWJ6a^eU4I1(9FDdHbarH^eQYMPaomdC-ijBK$c*bQ#d`orvy%IJ;IfeIlZ&7MUIUwK#UM_jM*bHEb?wso8;4{GZmH`Fx<;7Pvn>1Ka)h(;<c>(ejfD>a~LCZ7^0QdE<Z1<e~I-YgVM@O(SX2QFT=o0HE4NNivoE333%r`+B2-;Dt#+E(<Oq!pa_31!mLlk>z&@+;<NXgBKECw-ZNRie_~Qf+rG$M+pb$DM8x*I9Jacf@Y$uBc!OQ?0Nv$sE+J5XaFS_6Y_V6XHpkxBp~0xzortlXRwq-IV-|f2YcAMoY);fR!RQ9XH9A-RZekM7znw`T5bIefaFvy{~XvQVjBD=z4DS0|{zMGCC(meSM^p#!mBNx8eXG)b&*~WY4sVg`bbp;u=`4KQb!-PVb2C(bd_`OA0*zC!E;=!13aB8+2LF1cGfju<SB|XzY1RI_SKK_N<u-saNFS%@&2e-l+AR-E>upJf!@2U(y)~GTOVSTIHIbw`VX|VokMsA283zI@krJ$xUxFOxXdYneoEYpsMpH7_!R%&j^75&t*z!TbAox`tR9Zhl@f1<g<kiK1coyVuI<hooi9#?)kgS)gAZezEX;cF2z9p8GPj_baH?@6%dd^3nJc&dIsO+WMnIJ9G=Axi(eH<F9f~bnf9<2n5(@TQ)Oq}WdNR83y?>&z<o<r+aO}MIlJW497*!*J-{of;2@fCn@ISwN>8+m&jbUAYC*pMcczofcZDw+(vz0mLj7gao1n4w#$tZ8A~4q)A;07zF;b;i(MIJz)G4i3;dfRlOcW00tHXKw-4G0#@#mLb*Sl5_4d!9Xdrou95~DdeEt2|Q{ht@-1?1i&g+e&C$IQU*1mO(;mZ$Vz!U8y`95cPmI7i-tO%VI}XQ6Taf@Le1wBPB!bMk+j<THro)A`!Hupmy^%nL(mt|LTUx$?ftv1f`s(cOF%E%Q#rea&~Cs79T~>T7Zv_gYHxz3KmV3JAiaz*_$<1wta5`uIxe&(G3mX(P?MZrNoIv6M519~r+%$H>61@3NvyNwFB*`w58}{ofUce%yz+yk_8BMbZ(Q!`3FQH;BI2m~1!JMk<>nL4hzud9~f`sm2)U=~^c8QOVbNZKskH7|ey#!<$UHm*VZc)o(YcU;M;L?uTgpIi<tQ3NqEI+J=xCV%cTEDgZB<yz_>=<a>ghT%k)VJTc>_E&DB=PtK7P14n<#>)UwK58~N<rS4ZUTPCAza*1n6O*fnzu-&vWH<NCtJurR{QR>vk4Frecv`PF|%I2gPYtUm)MDyqQ&__~nf_{W$iFyBFu&<YP9h=3>DV=vDTH`qhJHSDzo%}X3*j9}toe%AJ@*lXU+}hmR)kYTIethVVxQsX_$|p@B9KE6qby@Q0H`#9zyYpDx|FlbXqRUoImaGDW6fA!B?9%Jgmm-Gj>lyrY89xo|^dieOGg7bKimXn^n+3Hsh#DCKQR3zc)UiU6d5?VT*6$2^;wBK1cyVN(Z~o7dxnO*I`}#lV&pA8CK)t|zT)cmK*X=*0#-XHWo0`7HO@5!ru6BgLD*YVA_eC?)x~Y;GlYt@k_xnX2##Xv?EaX9gf&HAtR&ca5p-rur5O%+{__TW9r_u+6j-fm}o|fBy51IG?T6q?N9`G^b0%qf^#^<SllkJr4NA003x;DXK${Er6twFL{BLMXs4JVZQtjFDWi#>13zaeT?ZTB~IMfF=2fO^PNWc8UgcunY@Lesta(U$%Ok*CN&G1O)m?-_)ow*CB#E2$E3_^YFhr2c?Ppj-g^;rM`+5)BX4mNcT0=1&&{hFV{}<!xbn4rHy?+MPLkiAUQ~V7Xv|VC-Fg^W^nfP8Im7VY~;xM(Fva^s<?o4-z6Y@b+~bPft$9N;ynLJWK!-AY&~CJSd1D$Qun8Fb)-%Ju`r2KA*Pa;c@M2jS7qF{2xFGv6suq`k?pNLQAT~5X4h+p5PG(4b=Z_cO_tV2~|1qkfg6%FxAM36Y-i-$N|<Drxuzg_UPte>McX$o_(8>C3%U2t}S2haIoBB-xt>zu&`nn1JiEEnDT^a&K4#6d0c6Qu)#43ByGu@%FlfufZJ(^Vo&&`F)n)Er~h_87(IstBJq1o{q*^Nc*Q+#<wZbdII{{)Ffy6BGM_-q)DT#h;jG#PAXPR0KA@p<P+&&fO?)jG^os?zK2shseV1S(6jtN2N1Ad9Dd&6#a2AgrO~l^!W&&qUHAF`45CxG+;#Tegl{SWWF900$oW|}?#-)^ir6iU8m!_p3siec=;jhDQ;=TS21jZwwu;cd?;IfGZ#=MGm%ikJpno|P7b0g0W*?dQ18zVmR+dE{b#Zv@Lr(SUB$mDi6u&P>!Sbul<5=h+`V;N%ItDQ;3w^Api1Y*aH#(M7g>8VXeMuidP>^0S-<oF6_qq=6>*MOq)Ry73FbOmQJzUR&@>B*sb80p2dPBPPhOYH;&b0du|Thl5`Y)))|G@-1@BO>AD^VoEKW&G^$%5nxXy{xc6!FWU8W&CQYffs6*))JKOY#Ey-|I-Um=ex$bVJ)Y3kb=~E=!eA;b~vqQE>3ODvzj2<$42xq?Sy=cS9&^)1@4ytE+i+wQ6+2Y!d|P1Q>6;Zrwv^6ic1xw%=C*N7j!dC;eb6M(g@!OzQi9}1MvZp$HX2VLa9P`gy<cMl@j*w%`q%g7ZhLfTh;8Z4JMRyS^_5aWsCT%)U<dXjx?t}FDIZg2M?peq6@CTOt<`gh2q3prwgq~xV@rgqebgCV{AY9>L8M{(A0jIghNmPYehnJ0%yF;SF=1MCdN9$m2yqkx<chtzF-Ku=DYnS^W`(lUlrsFNkIeg0HqPpS)l(_3xHm;%hhtS2?X+F5b@B{JdT<&Cwk#%Zcflj9wBy#^^3)RsPkFq3med&OdnsB!w(&oKSOw6?^UV>AxqeLq!PYi{MP1vRJw2lhQUP($<Ap{%DgV)=xsWGNW-Jr;JfA%Z(?Y3u_~Ja0l)DM0hi}V81VmZ26AcDxCD<Hb{tCPwA(SO$cx1*8lH2|W6qTfdqj{0?qVr2f3-?D-EJK8C)-PFn;nBD<;zw~!t?J)r(5t&7o8#mR|B+%G0331FQy1Y%ybc;_3yxdA~3;gtn67D_Z!}O3I;xW4P0BdJ-ZDnLlHPXbF(HBfmm`7%S!yTua~cT7^$UR3ZNRciw-o086&P9r&Fi-eYwh=9mR)DPEKRtc~5mt?`MZ(v~n;OGjx#Z9;(;@l|QN<{$WPgq(l)!bY}t2p+Q=#vN7-igq+Vv{lQ!Z4>RNFzgJ)p#CdHQ9(s!wayM?alo?j&eVn@Vf3(82zmIt1b^F5z49O?MfZ6irqbD};T_EqIg7avyh2{?nlu--kCoLqb=y@p3>(yde7TV$>m86$j&*nD1<A4dD9LGCt3GQvFw81}SU);xeN}8mS9&$x{ah+tL+9bu{5L83<1iqoDd#ADrhGM8+Qj@9JCwg2a?AloO&fm*+UEMQk!{tpLdQ)^%U?7Jey5rg?8c~Fg?UU;2X(1PxwsML#5oKCYJweAmi-%3lGn6{<HOvq`8E5CB&AW`S#L8uv?nKy=@Qk21pQ`=^^Zx|j3j{g(#!ZW<w#v+)CF}4qTJ<Gu8@0(3gA$*%gd_+3X7zI;3R@^bA~qy>ZhO+HJ47$77UT>$2Wcjfu~}s0<F4sj+7FV`2h(7dwKb(~z>Z^;v-)a=+YQhH`%O;9BAG9|eYSV9)|9YkqP*^$8@HLg#I(ZZSm5yaq{@qfwr_`eL6oU#RiAgMCPw&3++N;?)4($ZWxun7^QF~Us9HmM1`+{*`*cle7<WkFYs%KQl!VkHGpI-|_Vi3xD^`PX{}BL#|HJn_^be)I7_M3RN2r?+eStj?I9Mcck4My5D2Aa}qxsGnCT@cW>H&hf<{EIz9rDlNeoen-{EWR=QX(uhd6b5AWAlP%oE)c=Pa;Tm6c4*+^dkTUq^INiS`%eOPmQ8j-YDMEM*si-'
NBITS=71858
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
    fair=max(cost+d,6*d)
    cap=Rat((fair*10**12).__floor__()+1,10**12)
    require(0<=vals['mu_lo']<=vals['mu_hi']<=1 and min(vals.values())>=0,'integrals')
    require(0<fair<cap<=Rat(119600,1000000),'stationary cap')
    vals.update(T=T,d_mu=d,C_up=cost,fair_up=fair,c_cert=cap,
                L_plus_d=1+1/(2*cap)+Rat(483556923,10**10))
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
