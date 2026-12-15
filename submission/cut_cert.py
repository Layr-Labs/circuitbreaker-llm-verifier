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
T=Rat(-1779,5000)
HASH='3ae68b667b1c063f75683ead9c794bfa9f0a52a255f2cc78ccc58407de723dde'
MERR=-(-(1226000000*GRID**2+21500000000)//GRID**6)+500
RERR=-(-MERR*2829//1000)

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
_G2E=GRID**2*E
_C129=1<<129
_C19=1<<19
_M50=(1<<50)-1
_C20=1<<20
_C100=1<<100
_M130=(1<<130)-1
_C101=1<<101
_G4E=GRID**4*E
def mass_pair(t):
    if abs(t)>=10*E:return 0,0
    y=t*t>>82
    f=E-_MA*(y-_C2)//_G2E
    f+=_MB*((y*y>>80)-3*y+3*E//4)//_G4E
    a=y>>68
    r=y&((1<<68)-1)
    z=E-r+((r*r*((12*E)-(4*r)+(r*r>>80)))//24>>160)
    w=(_AEXP[a>>8]*_BEXP[a&255]*z)>>160
    u=w*f+_C129
    if ((w+_C19)&_M50)<_C20 or ((u+_C100)&_M130)<_C101:
        w=expneg(y)
        u=w*f+_C129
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
                    fj=f[j];fj=0 if fj<0 else x if fj>x else fj;f[j]=fj
                    uj=u[j];u[j]=fj if uj<fj else x if uj>x else uj
                    floor=(x+3999)//4000
                    pj=p[j];p[j]=floor if pj<floor else x if pj>x else pj
                    qj=q[j];q[j]=floor if qj<floor else x if qj>x else qj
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
    r,p,q,l,m,n,w=x[0]*y[0],x[1]*y[1],x[2]*y[2],x[3]*y[3],x[4]*y[4],x[5]*y[5],x[6]*y[6]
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
    if not (any(a[1]) or any(a[2]) or any(a[3]) or any(b[1]) or any(b[2]) or any(b[3])):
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
PROF4=tuple(p[4:] for p in PROF)
@lru_cache(64)
def _cut(n):return (1<<((n+8)*W))-1
def pp_fast(cols,lo,n,k):
    # Keep full exact product for lanes lo-1 through lo+n-1.
    start=lo+2*P0-8
    e=W*start
    cut=_cut(n)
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
                center=[sumprod(line[4:],p)<<(2*z-e) for p in PROF4]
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
@lru_cache(64)
def _jets_const(n):
    e=8*W
    mask=ones(n)
    H=mask<<(W-1)
    L=H-mask
    bias=(H<<e)+(1<<(e-1))
    check=mask*((1<<W)-(1<<91))
    bottom=(1<<(W*n))-1
    fmt='<'+'4xq'*n
    bias2=(1<<(e-1))+(mask<<(e+90))
    fix=mask*((1<<95)-(9<<90))
    return e,mask,H,L,bias,check,bottom,fmt,bias2,fix
def jets(z,lo,n):
    # Encode the reduced-scale input z as 9z mod 2**96 (see _jets_const).
    e,mask,H,L,bias,check,bottom,fmt,bias2,fix=_jets_const(n)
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
    return vs,jumps
def rowdata(rows,i,jend,n):
    # jend maximum j, n cells
    lo=nominal(i,jend,1,0,0)//E-6
    require(lo-8+2*P0>0,'t mesh')
    return lo,[(vs,jumps,e) for (vs,jumps),e in zip((jets(v,lo,n+12) for v in raw56(rows,lo,n+12)),(R0,R0,R0,R1,R1))]

def r_bounds(z,abs=abs):
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    t+=abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    x=(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0)
    return a-t+d+f+k+n+p-x,a+t+x

def r_hi(z,abs=abs):
    # Upper endpoint of r_bounds(z) only.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    t+=abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    return a+t+(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0)
def r_lo(z,abs=abs):
    # Lower endpoint of r_bounds(z) only.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,t=z
    t+=abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    return a-t+(d if d<0 else 0)+(f if f<0 else 0)+(k if k<0 else 0)+(n if n<0 else 0)+(p if p<0 else 0)
def r_diff_bounds(x,y,abs=abs):
    # r_bounds(r_sub(x,y)) without forming the difference tuple.
    a=x[0]-y[0];b=x[1]-y[1];c=x[2]-y[2];d=x[3]-y[3];e=x[4]-y[4];f=x[5]-y[5]
    g=x[6]-y[6];h=x[7]-y[7];i=x[8]-y[8];j=x[9]-y[9];k=x[10]-y[10];l=x[11]-y[11]
    n=x[12]-y[12];o=x[13]-y[13];p=x[14]-y[14]
    t=x[15]+y[15]+abs(b)+abs(c)+abs(e)+abs(g)+abs(h)+abs(i)+abs(j)+abs(l)+abs(o)
    pos=(d if d>0 else 0)+(f if f>0 else 0)+(k if k>0 else 0)+(n if n>0 else 0)+(p if p>0 else 0)
    neg=(d if d<0 else 0)+(f if f<0 else 0)+(k if k<0 else 0)+(n if n<0 else 0)+(p if p<0 else 0)
    return a-t+neg,a+t+pos
def r_sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2],x[3]-y[3],x[4]-y[4],x[5]-y[5],
            x[6]-y[6],x[7]-y[7],x[8]-y[8],x[9]-y[9],x[10]-y[10],x[11]-y[11],
            x[12]-y[12],x[13]-y[13],x[14]-y[14],x[15]+y[15])

def r_h(x,y):
    return (1000000000000*x[0]-999999999999*y[0],1000000000000*x[1]-999999999999*y[1],1000000000000*x[2]-999999999999*y[2],
            1000000000000*x[3]-999999999999*y[3],1000000000000*x[4]-999999999999*y[4],1000000000000*x[5]-999999999999*y[5],
            1000000000000*x[6]-999999999999*y[6],1000000000000*x[7]-999999999999*y[7],1000000000000*x[8]-999999999999*y[8],
            1000000000000*x[9]-999999999999*y[9],1000000000000*x[10]-999999999999*y[10],1000000000000*x[11]-999999999999*y[11],
            1000000000000*x[12]-999999999999*y[12],1000000000000*x[13]-999999999999*y[13],1000000000000*x[14]-999999999999*y[14],
            1000000000000*x[15]+999999999999*y[15])

def r_scale(x,k):
    return [v*k for v in x]

def r_prod(x,y):
    # Retain quartic terms, charging all higher products by absolute sums.
    # Direct-map inputs have zero coefficients at indices 10,14; the two
    # branches are the same formula with those terms omitted.
    a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,r=x
    A,B,C,D,E,F,G,H,I,J,K,L,N,O,R,T=y
    if K==0 and R==0:
        s=r+abs(k)+abs(l)+abs(n)+abs(o)+abs(p)
        t=s+abs(g)+abs(h)+abs(i)+abs(j)
        v=t+abs(d)+abs(e)+abs(f)
        w=v+abs(b)+abs(c)
        err=(r*abs(A)+s*(abs(B)+abs(C))+t*(abs(D)+abs(E)+abs(F))
             +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(L)+abs(N)+abs(O))
             +(w+abs(a))*T)
        return (a*A,a*B+b*A,a*C+c*A,a*D+b*B+d*A,a*E+b*C+c*B+e*A,a*F+c*C+f*A,
                a*G+b*D+d*B+g*A,a*H+b*E+c*D+d*C+e*B+h*A,
                a*I+b*F+c*E+e*C+f*B+i*A,a*J+c*F+f*C+j*A,
                b*G+d*D+g*B+k*A,a*L+b*H+c*G+d*E+e*D+g*C+h*B+l*A,
                a*N+b*I+c*H+d*F+e*E+f*D+h*C+i*B+n*A,
                a*O+b*J+c*I+e*F+f*E+i*C+j*B+o*A,c*J+f*F+j*C+p*A,err)
    if k==0 and p==0:
        s=r+abs(l)+abs(n)+abs(o)
        t=s+abs(g)+abs(h)+abs(i)+abs(j)
        v=t+abs(d)+abs(e)+abs(f)
        w=v+abs(b)+abs(c)
        err=(r*abs(A)+s*(abs(B)+abs(C))+t*(abs(D)+abs(E)+abs(F))
             +v*(abs(G)+abs(H)+abs(I)+abs(J))+w*(abs(K)+abs(L)+abs(N)+abs(O)+abs(R))
             +(w+abs(a))*T)
        return (a*A,a*B+b*A,a*C+c*A,a*D+b*B+d*A,a*E+b*C+c*B+e*A,a*F+c*C+f*A,
                a*G+b*D+d*B+g*A,a*H+b*E+c*D+d*C+e*B+h*A,
                a*I+b*F+c*E+e*C+f*B+i*A,a*J+c*F+f*C+j*A,
                a*K+b*G+d*D+g*B,a*L+b*H+c*G+d*E+e*D+g*C+h*B+l*A,
                a*N+b*I+c*H+d*F+e*E+f*D+h*C+i*B+n*A,
                a*O+b*J+c*I+e*F+f*E+i*C+j*B+o*A,a*R+c*J+f*F+j*C,err)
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

def r_excess(t,p,H,delta,c,z,delta_hi=None):
    # Bound 1000000000000 times both (j-r*p)_+ and t*(j-r*p)_+.
    e=r_hi(delta) if delta_hi is None else delta_hi
    h=r_hi(H)
    E=max(0,h+(0 if e<0 else c if e>=z else r_ceil(c*e,z)))
    if not E:
        return 0,0
    a,b=r_bounds(t)
    if b<=0:
        return 0,0
    p0=p
    p=r_scale(p,999999999999)
    # N = H*t + (999999999999*p)*delta. Signed cancellation across the cell.
    N=max(0,r_bounds(tuple(map(int.__add__,r_prod(H,t),r_prod(p,delta))))[1])
    if e>=0 and c:
        N+=c*b if z<=0 else r_ceil(max(0,c*b-999999999999*r_lo(p0)*z)*e,z)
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

def refresh(m,f,u,p,q,A,B,P,Q,m_hi=None,e=None,g=None,z=None,e_hi=None,g_lo=None,g_allow=None):
    # e=f-A, g=u-B, z=B-A when supplied by one(); otherwise formed here.
    if e is None:e=r_sub(f,A)
    if g is None:g=r_sub(u,B)
    if z is None:z=r_sub(B,A)
    zz=r_lo(z)
    l,h=r_diff_bounds(Q,P)
    G=(0,)*15+(g_allow,) if g_allow is not None else r_sub(m,u)
    ef,sf=r_excess(f,p,r_h(P,p),e,max(0,h)*1000000000000,zz,e_hi)
    neg_g=tuple(map(int.__neg__,g[:15]))+(g[15],)
    eu,su=r_excess(G,q,r_h(Q,q),neg_g,max(0,-l)*1000000000000,zz,
                   None if g_lo is None else -g_lo)
    if not (ef or eu):
        return 0
    M=r_hi(m) if m_hi is None else m_hi
    a,b=(999999999999*t for t in r_bounds(p))
    v,w=(999999999999*t for t in r_bounds(q))
    F=r_hi(f)
    gg=r_hi(G)
    L,U=r_bounds(u)
    D,T=r_diff_bounds(m,f)
    def var(t):
        return (M+3)//4 if 2*t>=M else r_ceil(t*(M-t),M)
    x,y=var(min(F,T)),var(min(U,gg))
    k,j=r_cost(a,w,F,L,x+y,x,ef,sf)
    i,o=r_cost(v,b,gg,D,x+y,y,eu,su)
    return min(max(k,i),k+o,i+j)
# Taylor linear maps. Coefficients in x,y ordered by total degree then y.
def idx(a,b):return (a+b)*(a+b+1)//2+b
M0=r_ceil(MERR*UNIT,10**12)+100
R0=r_ceil(RERR*UNIT,10**12)+512
R1=r_ceil(2*RERR*UNIT,10**12)+512
# Local mass-error allowance. On a subcell, |S-W| is bounded by the
# section-5 Taylor terms evaluated locally: alpha4,alpha5 range over the
# fractional-offset intervals determined by (h,dx,dy), and M^(4),M^(5)
# over the cell's t-interval (bucketed by quarters). The uniform rest
# .0215/n^6 and the 500-trillionth rounding allowance are retained.
def _zrange(d,h):
    lo=Rat(h+d-1,2*h);hi=Rat(h+d+1,2*h)
    zlo=min(lo*(1-lo),hi*(1-hi))
    zhi=Rat(1,4) if lo<=Rat(1,2)<=hi else max(lo*(1-lo),hi*(1-hi))
    return lo,hi,zlo,zhi
@lru_cache(None)
def _alpha(h,dx,dy):
    sblo,sbhi,zblo,zbhi=_zrange(dx,h)
    salo,sahi,zalo,zahi=_zrange(dy,h)
    a4lo=(1-32*zbhi*zbhi+(1-32*zahi*zahi)/4)/768
    a4hi=(1-32*zblo*zblo+(1-32*zalo*zalo)/4)/768
    def m5b(lo,hi,zhi):
        return Rat(2,3)*zhi*max(abs(1-2*lo),abs(1-2*hi))*(1+3*zhi)
    a5=(m5b(sblo,sbhi,zbhi)+Rat(221,1250)*m5b(salo,sahi,zahi))/120
    return max(abs(a4lo),abs(a4hi)),a5
def _quad_range(a,b,c,ylo,yhi):
    vals=[a*ylo*ylo+b*ylo+c,a*yhi*yhi+b*yhi+c]
    if a:
        yv=-b/(2*a)
        if ylo<=yv<=yhi:vals.append(a*yv*yv+b*yv+c)
    return max(abs(v) for v in vals)
@lru_cache(None)
def _eta_cached(h,dx,dy,blo,bhi):
    lo,hi=Rat(blo,4),Rat(bhi,4)
    ylo,yhi=lo*lo,hi*hi
    expb=Rat(expneg(int(ylo*E//4))+2,E)
    p4=_quad_range(Rat(1,16),Rat(-3,4),Rat(3,4),ylo,yhi)
    p5=hi*_quad_range(Rat(-1,32),Rat(5,8),Rat(-15,8),ylo,yhi)
    a4,a5=_alpha(h,dx,dy)
    eta=(a4*expb*p4+a5*expb*p5/GRID)/GRID**4+Rat(215,10000)/GRID**6+Rat(500,10**12)
    return min(M0,100+r_ceil(UNIT*eta.numerator,eta.denominator))
def _eta_allow(i,j,h,dx,dy,swap):
    if swap:i,j,dx,dy=j,i,dy,dx
    # t interval scaled by 2400000*h, using 7071/10000<r<7072/10000 and
    # |(x-r*y)/(24*h)|<=(1+r)/(24*h) for the in-cell variation.
    base=100000*h*(2*i+1)+100000*dx-853920*h
    coef=10*h*(2*j+1)+10*dy
    lo=base-(7072*coef if coef>0 else 7071*coef)-170720
    hi=base-(7071*coef if coef>0 else 7072*coef)+170720
    scale=2400000*h
    alo=0 if lo<=0<=hi else min(abs(lo),abs(hi))
    ahi=max(abs(lo),abs(hi))
    return _eta_cached(h,dx,dy,alo*4//scale,-(-ahi*4//scale))
HBIT=144
NBIT=128
DREAD=Struct('<'+'5xq'*16).unpack
@lru_cache(128)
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
def direct(law,x,y,op,n,allow):
    side=y>=0
    if side:r=y;s=y+4
    else:
        r=2-y;s=r-4 if r>3 else None
    out=[];append=out.append;sp=sumprod;read=DREAD;flags=[];vecs=[]
    if side:
        for a,b,c,d in zip(law[x-1,side],law[x,side],law[x+1,side],law[x+2,side]):
            v=a[r:s]+b[r:s]+c[r:s]+d[r:s]
            p,q,g,h,i,j,k,l,m,u,t,w,z,A,B,C=read(sp(op,v).to_bytes(208,'little',signed=True))
            zf=not any(v);flags.append(zf);vecs.append(v)
            append((p,q,g,h,i,j,k,l,m,u,0,t,w,z,0,0 if zf else allow+abs(A)+abs(B)+abs(C)))
            if len(out)==n:return out,flags,vecs
    else:
        for a,b,c,d in zip(law[x-1,side],law[x,side],law[x+1,side],law[x+2,side]):
            v=a[r:s:-1]+b[r:s:-1]+c[r:s:-1]+d[r:s:-1]
            p,q,g,h,i,j,k,l,m,u,t,w,z,A,B,C=read(sp(op,v).to_bytes(208,'little',signed=True))
            zf=not any(v);flags.append(zf);vecs.append(v)
            append((p,q,g,h,i,j,k,l,m,u,0,t,w,z,0,0 if zf else allow+abs(A)+abs(B)+abs(C)))
            if len(out)==n:return out,flags,vecs

# 21 signed 128-bit lanes grouped by decreasing x exponent.
JX=[tuple(NBIT*((5-n+b)*(6-n+b)//2+b) for b in range(n+1)) for n in range(6)]

@lru_cache(16)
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
_COMB=tuple(tuple(comb(k,j) for j in range(k+1)) for k in range(8))
@lru_cache(512)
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
        return a,b,*_bnz(b)
    a,b=basis(h,dx)
    # Translate in Y by t/E. Nine extra guard bits plus sixty for w.
    tp=[1,t,t*t,t**3,t**4,t**5,t**6,t**7]
    w=[[(_COMB[k][j]*tp[k-j]<<60)>>(80*(k-j)) for j in range(k+1)]+[0]*(7-k) for k in range(8)]
    A=[];B=[]
    for i in range(0,56,8):
        p=a[i:i+8];q=b[i:i+8]
        for r in w:
            x=(sumprod(p,r)+(B_RAW<<69))>>69
            A.append((x&MASK_RAW)-B_RAW)
            B.append((sumprod(q,r)>>69)+2)
    return A,B,*_bnz(B)
def _bnz(b):
    bi=tuple(t for t,x in enumerate(b) if x)
    return (tuple(b[t] for t in bi),bi) if len(bi)<len(b) else (None,None)
_ROOT2=2*ROOT
_NOMC=(2*E-ROOT)*GRID*T.numerator//T.denominator
def nominal(i,j,h,dx,dy):
    return _ROOT2*i-j*E+(_ROOT2*(h+dx)-E*(h+dy))//(2*h)-_NOMC

_JWDEN=tuple(E**(k+1)*RAW for k in range(1,8))
@lru_cache(1024)
def jumpweights(fr,h):
    radius=(E+2*ROOT+2)//(2*h)+2
    z=[]
    for i in range(-3,5):
        x=radius-abs(fr-i*E)
        if x>0:
            w=[];xp=x
            for k in range(7):
                w.append(1+(xp*GAM*UNIT<<HBIT)//_JWDEN[k]);xp*=x
            z.append((i,tuple(w[-4:]),tuple(w)))
    return z

RREAD=Struct('<'+'8xq'*21).unpack
class Law(dict):
    row=None

def cubic_powers(a,b,c,d):
    return a+23*(b+c)+d, 3*(5*(c-b)+d-a), 3*(a-b-c+d), d-a+3*(b-c)

def direct_strip(law,i,l,r,rev):
    # Packed along j. Slices never straddle the trace at zero.
    if rev and l<0<r:
        a=direct_strip(law,i,l,0,rev);b=direct_strip(law,i,0,r,rev)
        return (a[0]+b[0],[x+y for x,y in zip(a[1],b[1])],a[2]+b[2])
    n=r-l
    if n<=0:return [],[],[]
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
    def samples(vecs):
        z=[]
        for a in cubic_powers(*vecs):
            for x in cubic_powers(a,(a+(1<<111))>>112,(a+(1<<223))>>224,(a+(1<<335))>>336):
                z.append(get(((x*((4<<48)//9))&mask).to_bytes(14*n,'little')))
        return [(a,b,e,c,f,i,d,g,j,m,0,h,k,u,0,M0+abs(v)+abs(w)+abs(t))
                for a,e,i,m,b,f,j,u,c,g,k,w,d,h,v,t in zip(*z)]
    vecs=[vectors(cols) for cols in controls]
    def lanezero(z):
        zb=(z&((1<<(112*n))-1)).to_bytes(14*n,'little')
        return [int.from_bytes(zb[14*t:14*t+4],'little')==0 for t in range(n)]
    flags=[]
    for vs in vecs:
        z=0
        for v in vs:z|=v|(v>>112)|(v>>224)|(v>>336)
        flags.append(lanezero(z))
    if len(vecs)>=3:
        z=0
        for a,b in zip(vecs[0],vecs[2]):
            w=a^b;z|=w|(w>>112)|(w>>224)|(w>>336)
        eq=lanezero(z)
    else:eq=[False]*n
    return list(zip(*(samples(vs) for vs in vecs))),flags,eq

def base_direct(law,i,j):
    row=law.row
    if row is None or row[0]!=i or not row[1]<=j<row[2]:
        l,r=inner(i)
        if not l<=j<r:l,r=bounds(i)  # Also support full-domain audits.
        row=law.row=(i,l,r,direct_strip(law,i,l,r,False),direct_strip(law,i,l,r,True))
    k=j-row[1]
    d,rv=row[3],row[4]
    return (d[0][k],rv[0][k],[f[k] for f in d[1]],[f[k] for f in rv[1]],d[2][k])

def approx(law,i,j,row,h,dx,dy,err_limit=None):
    # With err_limit set, return None as soon as the first two raw panels
    # show the subdivision error threshold is exceeded; the remaining
    # panels and the caller's one() evaluation are then unnecessary.
    # All values returned otherwise are exactly as without the limit.
    lo,coeff=row
    nom=nominal(i,j,h,dx,dy)
    k=(nom>>80)-lo
    fr=nom&((1<<80)-1)
    a,b,bnz,bi=rawop(fr,h,dx,dy)
    jw=jumpweights(fr,h)
    allow=_eta_allow(i,j,h,dx,dy,False)
    allow_rev=_eta_allow(i,j,h,dx,dy,True)
    if h==1:
        (m,f,u,p,q),(mt,ft,ut),zf,zfr,eq=base_direct(law,i,j)
        def adj(cells,flags,al):
            return [c[:15]+(0 if z else c[15]-(M0-al),) for c,z in zip(cells,flags)]
        m,f,u,p,q=adj((m,f,u,p,q),zf,allow)
        mt,ft,ut=adj((mt,ft,ut),zfr,allow_rev)
    else:
        d1,d2=directop(h,dx,dy)
        (m,f,u,p,q),zf,vecs=direct(law,j,i,d1,5,allow)
        (mt,ft,ut),zfr,_=direct(law,i,j,d2,3,allow_rev)
        eq=vecs[0]==vecs[2]
    raw=[];sp=sumprod;read=RREAD
    for idx,(vs,jumps,e) in enumerate(coeff):
        err=0
        for z,w4,w7 in jw:
            g=jumps[k+z]
            if len(g)>4:err+=sp(g,w7)
            else:err+=g[0]*w4[0]+g[1]*w4[1]+g[2]*w4[2]+g[3]*w4[3]
        v=vs[k]
        s=read(sp(a,v).to_bytes(336,'little',signed=True))
        # Signed high words for degrees 0..4. Charge the six quintics,
        # the remaining high-degree products, and all crossed jumps.
        tail=(abs(s[0])+abs(s[2])+abs(s[5])+abs(s[9])+abs(s[14])+abs(s[20]))
        if bnz is None:
            rem=e+(err>>HBIT)-(-sp(b,map(abs,v))>>64)+tail
        else:
            rem=e+(err>>HBIT)-(-sp(bnz,map(abs,[v[t] for t in bi]))>>64)+tail
        raw.append((s[15],s[10],s[16],s[6],s[11],s[17],s[3],s[7],s[12],s[18],
                    s[1],s[4],s[8],s[13],s[19],rem))
        if idx==1 and err_limit is not None and f[-1]+u[-1]+raw[0][-1]+rem>err_limit:
            return None
    A,B,J,P,Q=raw
    return m,f,u,p,q,A,B,P,Q,mt,ft,ut,J,eq,allow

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


def avgprod(x,y,mx=None,my=None):
    # 45 times exact mean of quartic product (all degrees; exact mean
    # numerator over 1575, floored at scale 45), and uniform remainder.
    # The branches are the same sum with identically zero coefficients
    # (indices 10,14 of a direct map) omitted, or, for x is y, with the
    # symmetric coefficient matrix folded. mx,my optionally supply
    # ceil(abs(mean)/45) for x,y when the caller already computed it.
    X0,X1,X2,X3,X4,X5,X6,X7,X8,X9,X10,X11,X12,X13,X14=x[:15]
    if x is y:
        Y0,Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8,Y9,Y10,Y11,Y12,Y13,Y14=X0,X1,X2,X3,X4,X5,X6,X7,X8,X9,X10,X11,X12,X13,X14
        S=X0*(1575*X0+1050*X3+1050*X5+630*X10+350*X12+630*X14)+X1*(525*X1+630*X6+350*X8)+X2*(525*X2+350*X7+630*X9)+X3*(315*X3+350*X5+450*X10+210*X12+210*X14)+X4*(175*X4+210*X11+210*X13)+X5*(315*X5+210*X10+210*X12+450*X14)+X6*(225*X6+210*X8)+X7*(105*X7+210*X9)+X8*(105*X8)+X9*(225*X9)+X10*(175*X10+150*X12+126*X14)+X11*(75*X11+126*X13)+X12*(63*X12+150*X14)+X13*(75*X13)+X14*(175*X14)
    elif X10==0 and X14==0:
        Y0,Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8,Y9,Y10,Y11,Y12,Y13,Y14=y[:15]
        S=X0*(1575*Y0+525*Y3+525*Y5+315*Y10+175*Y12+315*Y14)+X1*(525*Y1+315*Y6+175*Y8)+X2*(525*Y2+175*Y7+315*Y9)+X3*(525*Y0+315*Y3+175*Y5+225*Y10+105*Y12+105*Y14)+X4*(175*Y4+105*Y11+105*Y13)+X5*(525*Y0+175*Y3+315*Y5+105*Y10+105*Y12+225*Y14)+X6*(315*Y1+225*Y6+105*Y8)+X7*(175*Y2+105*Y7+105*Y9)+X8*(175*Y1+105*Y6+105*Y8)+X9*(315*Y2+105*Y7+225*Y9)+X11*(105*Y4+75*Y11+63*Y13)+X12*(175*Y0+105*Y3+105*Y5+75*Y10+63*Y12+75*Y14)+X13*(105*Y4+63*Y11+75*Y13)
    else:
        Y0,Y1,Y2,Y3,Y4,Y5,Y6,Y7,Y8,Y9,Y10,Y11,Y12,Y13,Y14=y[:15]
        if Y10==0 and Y14==0:
            S=X0*(1575*Y0+525*Y3+525*Y5+175*Y12)+X1*(525*Y1+315*Y6+175*Y8)+X2*(525*Y2+175*Y7+315*Y9)+X3*(525*Y0+315*Y3+175*Y5+105*Y12)+X4*(175*Y4+105*Y11+105*Y13)+X5*(525*Y0+175*Y3+315*Y5+105*Y12)+X6*(315*Y1+225*Y6+105*Y8)+X7*(175*Y2+105*Y7+105*Y9)+X8*(175*Y1+105*Y6+105*Y8)+X9*(315*Y2+105*Y7+225*Y9)+X10*(315*Y0+225*Y3+105*Y5+75*Y12)+X11*(105*Y4+75*Y11+63*Y13)+X12*(175*Y0+105*Y3+105*Y5+63*Y12)+X13*(105*Y4+63*Y11+75*Y13)+X14*(315*Y0+105*Y3+225*Y5+75*Y12)
        else:
            S=X0*(1575*Y0+525*Y3+525*Y5+315*Y10+175*Y12+315*Y14)+X1*(525*Y1+315*Y6+175*Y8)+X2*(525*Y2+175*Y7+315*Y9)+X3*(525*Y0+315*Y3+175*Y5+225*Y10+105*Y12+105*Y14)+X4*(175*Y4+105*Y11+105*Y13)+X5*(525*Y0+175*Y3+315*Y5+105*Y10+105*Y12+225*Y14)+X6*(315*Y1+225*Y6+105*Y8)+X7*(175*Y2+105*Y7+105*Y9)+X8*(175*Y1+105*Y6+105*Y8)+X9*(315*Y2+105*Y7+225*Y9)+X10*(315*Y0+225*Y3+105*Y5+175*Y10+75*Y12+63*Y14)+X11*(105*Y4+75*Y11+63*Y13)+X12*(175*Y0+105*Y3+105*Y5+75*Y10+63*Y12+75*Y14)+X13*(105*Y4+63*Y11+75*Y13)+X14*(315*Y0+105*Y3+225*Y5+63*Y10+75*Y12+175*Y14)
    v=S//35
    if mx is None:mx=-(-abs(mean(x))//45)
    if my is None:my=-(-abs(mean(y))//45)
    err=mx*y[15]+my*x[15]+x[15]*y[15]+(1 if S-35*v else 0)
    return v,err

def one(c):
    # returns nine integers scaled by 360*UNIT^2.
    m,f,u,p,q,A,B,P,Q,mt,ft,ut,J,eq,allow=c
    m_lo,m_hi=r_bounds(m)
    e,g=r_sub(f,A),r_sub(u,B)
    z=r_sub(B,A)
    lo,hi=r_bounds(e)
    a,b=r_bounds(g)
    R=refresh(m,f,u,p,q,A,B,P,Q,m_hi,e,g,z,hi,a,allow if eq else None)
    # 2g - J + Z = (u-A) - (J-g), with B appearing once. The two
    # avgprod arguments below are that difference and 3Z-J, formed
    # directly (error components add, as in r_sub/r_scale).
    mean_ft=mean(ft);mean_ut=mean(ut)
    mx_ft=-(-abs(mean_ft)//45);mx_ut=-(-abs(mean_ut)//45)
    v,t=avgprod(ft,(u[0]-A[0]-J[0]+g[0],u[1]-A[1]-J[1]+g[1],u[2]-A[2]-J[2]+g[2],u[3]-A[3]-J[3]+g[3],u[4]-A[4]-J[4]+g[4],u[5]-A[5]-J[5]+g[5],u[6]-A[6]-J[6]+g[6],u[7]-A[7]-J[7]+g[7],u[8]-A[8]-J[8]+g[8],u[9]-A[9]-J[9]+g[9],u[10]-A[10]-J[10]+g[10],u[11]-A[11]-J[11]+g[11],u[12]-A[12]-J[12]+g[12],u[13]-A[13]-J[13]+g[13],u[14]-A[14]-J[14]+g[14],u[15]+A[15]+J[15]+g[15]),mx_ft)
    x,y=avgprod(ft,(3*z[0]-J[0],3*z[1]-J[1],3*z[2]-J[2],3*z[3]-J[3],3*z[4]-J[4],3*z[5]-J[5],3*z[6]-J[6],3*z[7]-J[7],3*z[8]-J[8],3*z[9]-J[9],3*z[10]-J[10],3*z[11]-J[11],3*z[12]-J[12],3*z[13]-J[13],3*z[14]-J[14],3*z[15]+J[15]),mx_ft)
    w,r=avgprod(A,ut,None,mx_ut)
    V=12*(v+45*t)
    mu=4*(x+2*w)
    me=180*(y+2*r)

    tm=r_hi(mt)
    mean_e=mean(e);mean_g=mean(g)
    ea=8*abs(mean_e)+360*e[-1] if lo>=0 or hi<=0 else 2*l1(e)
    ga=0 if a>=0 else (360*g[-1]-8*mean_g if b<=0 else l1(g)-4*mean_g+180*g[-1])
    diff=r_sub(ut,ft)
    c1=ea*r_hi(diff)
    c2=2*ga*r_hi(ft)
    if lo>=0 or hi<=0:
        ep=e if lo>=0 else tuple(map(int.__neg__,e[:15]))+(e[15],)
        pv,pe=avgprod(ep,diff,-(-abs(mean_e)//45),-(-abs(mean_ut-mean_ft)//45))
        c1=min(c1,8*(pv+45*pe))
    if b<=0:
        gp=tuple(map(int.__neg__,g[:15]))+(g[15],)
        pv,pe=avgprod(gp,ft,-(-abs(mean_g)//45),mx_ft)
        c2=min(c2,16*(pv+45*pe))
    elif a>=0:
        c2=0
    mn=max(1,m_lo)
    c3=r_ceil((2*ea*min(mn,max(hi,-lo))+ga*min(mn,max(0,-a)))*tm,mn)
    pv,pe=avgprod(e,e,-(-abs(mean_e)//45),-(-abs(mean_e)//45))
    qv,qe=avgprod(g,g,-(-abs(mean_g)//45),-(-abs(mean_g)//45))
    sq=16*(pv+45*pe)+8*(qv+45*qe)
    c3=min(c3,r_ceil(sq*tm,mn*mn))
    return V,mu,me,ea*tm,ga*tm,R*tm*360,c1,c2,c3
SCALE=360*UNIT**2
def bounds(i):
    return max(i-7*GRID,-7*GRID if i>=0 else 0),min(22*GRID,i+7*GRID+1)

# Subdivision thresholds by cell level h=1,2,4,8,16: (error limit, refresh
# limit, area weight). Any thresholds are sound; these spend the
# replay budget where the enclosure error concentrates.
_LIM={1:(UNIT//1497600,SCALE//3000000,256),2:(UNIT//224640,SCALE//300000,64),
      4:(UNIT//224640,SCALE//120000,16),8:(UNIT//224640,SCALE//20000,4),16:(None,None,1)}
def integrate(law,pr,i):
    l,r=inner(i)
    if r<=l:return [0]*9
    rr=rowdata([pr(a,i<0) for a in range(i-1,i+3)],i,r-1,r-l)
    sums=[0]*9
    def sample(j,h,dx,dy,elim,ylim,area):
        c=approx(law,i,j,rr,h,dx,dy,elim)
        if c is not None:
            y=one(c)
            if ylim is None or y[5]<=ylim:
                sums[0]+=y[0]*area;sums[1]+=y[1]*area;sums[2]+=y[2]*area
                sums[3]+=y[3]*area;sums[4]+=y[4]*area;sums[5]+=y[5]*area
                sums[6]+=y[6]*area;sums[7]+=y[7]*area;sums[8]+=y[8]*area
                return
        elim,ylim,area=_LIM[h*2]
        for a in (-1,1):
            for b in (-1,1):sample(j,h*2,dx*2+a,dy*2+b,elim,ylim,area)
    elim,ylim,area=_LIM[1]
    for j in range(l,r):sample(j,1,0,0,elim,ylim,area)
    return sums

RAD=555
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
    require(480<=RAD<=585,'disk')
    return Rat(7*(expneg(RAD*RAD*E//20000)+2),12*E)

def finish(sums):
    require(len(sums)==9 and all(type(x) is int for x in sums),'totals')
    den=256*SCALE*8*GRID**2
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
