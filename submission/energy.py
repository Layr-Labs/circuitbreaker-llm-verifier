"""Directed energy."""
from fractions import Fraction as F
from itertools import combinations
from functools import cache
from math import comb,factorial,isqrt,prod
THRESHOLD=F(-293,800)
def ck(q,m):
 if not q:raise ValueError(m)
@cache
def half_moments():
 m=[1,1]
 for j in range(2,16):m.append((j-1)*m[j-2])
 w,p=[1],[0]
 for k in range(1,65536):
  w.append(w[k>>4]*m[k&15])
  p.append(p[k>>4]+(k&1))
 return w,p
def odd_orthant(K,det,signs,scales,threshold,pi,nodes,hermite):
 scale=1<<44
 size=len(signs)
 degree=2*len(nodes)-1
 if (size,degree) not in ((6,7),(8,5),(8,7)) or len(scales)!=size or min(scales)<=0:
  raise ArithmeticError('orthant chart')
 v=[F(s*sign,10000)for s,sign in zip(scales,signs)]
 sums=[sum(row)for row in K]
 def floor_scaled(x):
  return x.numerator*scale//x.denominator
 def sqrt_floor(x):
  return F(isqrt(x.numerator*scale**2//x.denominator),scale)
 units=[1<<(4*i)for i in range(size)]
 p0=floor_scaled(-threshold**2*sum(sums)/2)
 first_terms=[[]for _ in range(size+1)]
 for i,u in enumerate(units):
  first_terms[i].append((u,floor_scaled(-threshold*v[i]*sums[i])))
  first_terms[i].append((2*u,2*floor_scaled((1-v[i]**2*K[i][i])/2)))
  for j in range(i):
   first_terms[j].append((u+units[j],floor_scaled(-v[i]*v[j]*K[i][j])))
 weight,odd=half_moments()
 mu_lo=sqrt_floor(2/pi[1])
 mu_hi=sqrt_floor(2/pi[0])+F(1,scale)
 powers_lo=[mu_lo**j for j in range(size+1)]
 powers_hi=[mu_hi**j for j in range(size+1)]
 for i in range(size):
  first_terms[i+1]=first_terms[i]+first_terms[i+1]
 powers={0:1}
 moments=[(F(1),F(1))]
 for k in range(1,degree+1):
  expanded={}
  for monomial,coefficient in powers.items():
   for code,value in first_terms[((monomial&-monomial).bit_length()-1)//4 if monomial else size]:
    key=monomial+code
    expanded[key]=expanded.get(key,0)+coefficient*value
  sums_by_odd_degree=[p0**k]+[0]*size
  powers={0:p0**k}
  for code,numerator in expanded.items():
   i=((code&-code).bit_length()-1)//4
   coefficient=k*numerator//((code>>(4*i))&15)
   powers[code]=coefficient
   lo,hi=code&65535,code>>16
   sums_by_odd_degree[odd[lo]+odd[hi]]+=coefficient*weight[lo]*weight[hi]
  lower=sum(c*(powers_lo[j]if c>=0 else powers_hi[j])
  for j,c in enumerate(sums_by_odd_degree))
  upper=sum(c*(powers_hi[j]if c>=0 else powers_lo[j])for j,c in enumerate(sums_by_odd_degree))
  moments.append((lower/scale**k,upper/scale**k))
 expectation=hermite(nodes,moments)
 if expectation<=0:raise ArithmeticError('positive orthant minorant')
 return(prod(abs(x)for x in v)*expectation/
 (2**size*(sqrt_floor(det)+F(1,scale))))
def energy(rr,uu,M,G,pair):
 def ck(x,m):
  if not x:raise ValueError(m)
 rows={''.join(map(str,k)):(F(l,M['S']),F(h,M['S']))for k,(l,h)in rr.items()}
 U5=F(uu[1],M['S']);t,a=F(41,57),F(28,57);u=-THRESHOLD
 @cache
 def r(k):
  k=abs(k)
  return F(1)if not k else a*t**(k-1)+t**k/2+(F(k-1,2)*a*a*t**(k-2)if k>=2 else 0)
 @cache
 def gram(n):return[[r(i-j)for j in range(n)]for i in range(n)]
 invdet=G['inverse']
 def cone(n):
  K,_=invdet(gram(n));s=[(-1)**i for i in range(n)];D=sum(map(sum,K))
  A=[[s[i]*s[j]*K[i][j]for j in range(n)]for i in range(n)];b=[s[i]*sum(K[i])for i in range(n)]
  best=F(0);count=0
  for k in range(1,n+1):
   for face in combinations(range(n),k):
    C=[[A[i][j]for j in face]for i in face]
    J,_=invdet(C)
    v=[b[i]for i in face]
    z=[sum(J[i][j]*v[j]for j in range(k))for i in range(k)]
    count+=2
    if min(z)<0<max(z):continue
    q=sum(x*y for x,y in zip(z,v))
    ck(q==sum(z[i]*C[i][j]*z[j]for i in range(k)for j in range(k)),'face')
    best=max(best,q)
  ck(0<best<=D,'cone bound');return D,best,count
 @cache
 def alt(n):
  lo=hi=F(0)
  for k in range(0,n+1,2):
   for S in combinations(range(n),k):
    sign=(-1)**sum(S);g=''.join(str(j-i)for i,j in zip(S,S[1:]));g=min(g,g[::-1]);l,h=rows[g]if g else(F(1),F(1));lo+=l if sign>0 else-h;hi+=h if sign>0 else-l
  return lo/2**(n-1),hi/2**(n-1)
 def ep(z,k):return sum((-z)**j/factorial(j)for j in range(k+1))
 def arct(x):
  p=sum((-1)**k*x**(2*k+1)/(2*k+1)for k in range(24));return p,p+x**49/49
 p,q=arct(F(1,5));x,y=arct(F(1,239));pi=(16*p-4*y,16*q-4*x)
 Q=10**24
 def down(x):return F(x.numerator*Q//x.denominator,Q)
 def up(x):return-down(-x)
 def iv(x):return(down(x),up(x))
 def add(x,y):return down(x[0]+y[0]),up(x[1]+y[1])
 def mul(x,y):
  a=[v*w for v in x for w in y];return down(min(a)),up(max(a))
 def scale(x,s):return mul(x,iv(s))
 def div(x,y):ck(y[0]>0,'positive denominator');return mul(x,(down(1/y[1]),up(1/y[0])))
 def sqrt(x):
  ck(x>=0,'sqrt domain');k=isqrt(x.numerator*Q**2//x.denominator);l,h=F(k,Q),F(k+1,Q);ck(l*l<=x<h*h,'sqrt bracket');return l,h
 def pinned_orthant(C,sg):
  n=len(C)
  block=[[M['ONE']for _ in sg]for _ in sg]
  prob=M['ONE']
  for i,j in combinations(range(n),2):
   rho=M['div'](M['rat'](C[i][j]),M['root'](M['rat'](C[i][i]*C[j][j])))
   block[i][j]=block[j][i]=rho
   pair=M['moment']([[M['ONE'],rho],[rho,M['ONE']]])
   prob=M['add'](prob,M['scale'](pair,sg[i]*sg[j]))
  if n==4:
   prob=M['add'](prob,M['scale'](M['moment'](block),prod(sg)))
  prob=tuple(F(x,M['S'])for x in M['intdiv'](prob,2**n))
  ck(0<prob[0]<=prob[1]<=1,'orthant')
  return prob
 def line_moments(n,D,beta,degree):
  C=gram(n)
  s=[(-1)**i for i in range(n)]
  @cache
  def block(pins):
   keep=[i for i in range(n)if i not in pins]
   Kp,det=invdet([[C[i][j]for j in pins]for i in pins])
   weights=[sum(row)for row in Kp]
   v=[1-sum(C[i][j]*w for j,w in zip(pins,weights))for i in keep]
   d=D-sum(weights)
   return keep,Kp,det,v,d
  @cache
  def base(pins):
   if not pins:
    prob=scale(alt(n),F(1,2))
    return prob,prob
   ck(len(pins)%2==0,'even face base')
   keep,Kp,det,_,_=block(pins)
   cond=[[C[i][j]-sum(
   C[i][a]*Kp[g][h]*C[b][j]
   for g,a in enumerate(pins)for h,b in enumerate(pins)
   )for j in keep]for i in keep]
   prob=pinned_orthant(cond,[s[i]for i in keep])
   norm=sqrt(det)
   for _ in range(len(pins)//2):
    norm=mul(norm,scale(pi,2))
   return div(prob,norm),prob
  @cache
  def moment(pins,k):
   if k==0:
    return base(pins)[0]
   keep,_,_,v,d=block(pins)
   result=scale(moment(pins,k-2),(k-1)*d)if k>=2 else iv(F(0))
   for j,w in zip(keep,v):
    result=add(result,scale(moment(tuple(sorted((*pins,j))),k-1),s[j]*w))
   return result
  out=[scale(moment((),k),2)for k in range(2,degree+1,2)]
  deriv=iv(F(0))
  for i,j in combinations(range(n),2):
   c=C[i][j]
   prob=base((i,j))[1]
   deriv=add(deriv,scale(mul(div(sqrt((1-c)/(1+c)),pi),prob),2*s[i]*s[j]))
  old=add(deriv,scale(alt(n),D))
  ck(max(out[0][0],old[0])<=min(out[0][1],old[1]),'second moment regression')
  ck(0<out[0][0]<=out[0][1]<alt(n)[1]*n*beta,'face moment')
  ck(all(0<lo<=hi for lo,hi in out),'positive moments')
  return out,n*(n-1)
 tails=[]
 witnesses=[
 ((4750,3131,3354,3376,3408,2928,4745,6634),625,(4398,3215,3330,3406,3380,3016,4635,6201),424),
 ((4762,3107,3374,3352,3312,3361,3411,2921,4741,6630),832,(4400,3192,3340,3388,3290,3396,3375,3008,4627,6188),668),
 ((4766,3100,3378,3335,3334,3342,3322,3349,3411,2923,4743,6634),908,(4397,3183,3341,3371,3303,3382,3290,3386,3371,3007,4624,6183),808),
 ((4765,3095,3376,3329,3337,3324,3342,3330,3323,3344,3406,2926,4740,6633),1025,(4391,3174,3336,3363,3302,3364,3302,3371,3287,3378,3364,3005,4614,6170),1028),
 ]
 for _ in range(3):
  p,z,q,w=witnesses[-1]
  j=len(p)//2
  witnesses.append((p[:j]+p[j-2:j]+p[j:],z+175,q[:j]+q[j-2:j]+q[j:],w+215))
 for i,(sp,zp,sm,zm)in enumerate(witnesses):
  n=len(sp);K,det=invdet(gram(n));sg=[(-1)**j for j in range(n-1)]+[1]
  if i==0:
   H=G['hermite_expectation']
   x,y=(tuple(F(v,1024)for v in ns)for ns in ((-2657, -497, 471, 2427), (-1572, -276, 1074)))
   w=odd_orthant(K,det,sg,sp,THRESHOLD,pi,x,H)+odd_orthant(K,det,[-j for j in sg],sm,THRESHOLD,pi,y,H)
   ck(w>F(37311636,10**11),'eight-site lower bound')
   tails.append(down(w))
  else:
   q=G['lower_signed'](K,det,sg,sp,zp)+G['lower_signed'](K,det,[-j for j in sg],sm,zm)
   tails.append(F(q,G['S']))
 k2=(1-r(2))/(1+r(2));klo=sqrt(k2)[0]
 sint=sum((-1)**j*sum(F(comb(j,l),2*l+1)*k2**l for l in range(j+1))*u**(2*j+2)/(2**j*factorial(j)*(2*j+2))for j in range(6));ck(sint>0,'bivariate lower');sdrop=down(klo/pi[1]*sint)
 D4,b4,n4=cone(4);D5,b5,n5=cone(5);D6,b6,n6=cone(6)
 degree=6
 M4,f4=line_moments(4,D4,b4,degree)
 M5,f5=line_moments(5,D5,b5,degree)
 M6,f6=line_moments(6,D6,b6,degree)
 def upper_delta(n,precision_sum,beta,moments):
  total=sum(h*u**(2*k)/factorial(2*k)for k,(_,h)in enumerate(moments,1))
  k=len(moments)
  term=moments[-1][1]*u**(2*k)/factorial(2*k)
  ratio=u*u*beta*(n+2*k)/((2*k+1)*(2*k+2))
  ck(0<ratio<1,'remainder')
  total+=term*ratio/(1-ratio)
  exp_bound=ep(precision_sum*u*u/2,6)
  ck(0<exp_bound<1,'exp upper')
  return up((exp_bound-1)*alt(n)[0]+exp_bound*total)
 A3_delta=upper_delta(4,D4,b4,M4)
 e5=ep(D5*u*u/2,5)
 ck(0<e5<1,'exp lower')
 P5=alt(5)[1]
 cosh5=sum(l*u**(2*k)/factorial(2*k)for k,(l,_)in enumerate(M5,1))
 A4_drop=up(P5*(1-e5)-e5*cosh5)
 A5_delta=upper_delta(6,D6,b6,M6)
 c1=U5-sdrop+A3_delta+A4_drop+A5_delta-sum(tails)
 G0=G['compute'](odd_orthant);gain=F(G0['gain_lower'],G0['scale'])
 motif=G['edge_motif_gain']();bonus=F(motif['gain_lower'],motif['scale']);cost=c1-gain-bonus-pair
 ck(U5<=F(73670242301,2**39)and gain>0 and bonus>0 and pair>=F(47991230402,10**15)and bonus+pair<F(23,100000)and 0<cost<F(12230705755484651169,10**20),'active energy bound')
 ck(f4+f5+f6==62 and n4+n5+n6==218,'face accounting')
 return{'energy_upper_1e20':-(-cost.numerator*10**20//cost.denominator),'eight_site_discount_lower_1e12':int(tails[0]*10**12),'first_pass_upper_1e12':-(-c1.numerator*10**12//c1.denominator),'gain_lower_1e12':gain.numerator*10**12//gain.denominator,'motif_gain_lower_1e12':bonus.numerator*10**12//bonus.denominator,'pair_gain_conditional_1e15':pair.numerator*10**15//pair.denominator,'motif_oriented_lower_1e12':motif['oriented_lower']*10**12//motif['scale'],'motif_cases':motif['cases'],'U5_upper_1e12':-(-U5.numerator*10**12//U5.denominator)}
S=1<<50;H=1024
def up(p,q):return-((-p)//q)
def ppi():
 def tan(x):
  a=sum((-1)**i*x**(1+2*i)/(1+2*i)for i in range(20));return a,a+x**41/41
 a,b=tan(F(1,5));c,d=tan(F(1,239));return 16*a-4*d,16*b-4*c
pi0,pi1=ppi()
def sqrt(z):
 v=isqrt(z.numerator*S*S//z.denominator);return v,v+1
phi0=sqrt(1/(2*pi1))[0];phi1=sqrt(1/(2*pi0))[1]
def ex(x):
 u,v=x
 lo=hi=S;n=m=S;prev=(S,S)
 for j in range(1,10):
  n=n*u//(S*j);m=up(m*v,S*j);prev=(lo,hi)
  if j&1:lo-=m;hi-=n
  else:lo+=n;hi+=m
 hi=prev[1]
 for k in range(12):
  lo=lo*lo//S;hi=up(hi*hi,S)
 return lo,hi
P=[(S//2,S//2)]
for k in range(5*H):
 r=(2*k+1)**2*S;den=8*H**2*4096
 l,u=ex((r//den,up(r,den)));a,b=P[-1]
 P.append((a+phi0*l//(S*H),b+up(phi1*u,S*H)))
ERR=up(5*S,24*H**2)
tail=up(S,2500000)
r=(5*H*2)**2*S;den=8*H**2*4096
_,erp=ex((r//den,up(r,den)))
if phi1*erp>5*tail*S:raise ValueError('tail bound')
C=[(max(0,l-ERR),min(S,h+ERR))for l,h in P]
def cdf(i):
 if i<0:
  l,u=cdf(-i);return S-u,S-l
 if i>=5*H:return S-tail,S
 return C[i]
def Fcdf(x):
 n=x.numerator*H;d=x.denominator
 return cdf(n//d)[0],cdf(up(n,d))[1]
def pm(F0,F1):
 return max(0,Fcdf(F1)[1]-Fcdf(F0)[0])
def bound(T,r0):
 a=F(28,57);r=F(97,114);cv=1-r*r;rho=(r0-r*r)/cv
 z=sqrt(cv*(1+rho)/2)[1];bb=sqrt((1-rho)/(1+rho))[0]
 STEP=64
 weights=[2*pm(F(i,STEP),F(i+1,STEP))for i in range(5*STEP)]
 negative_upper=[C[0][1]]+[S-v[0]for v in C[1:-1]]
 suffix=[0]*(len(weights)+1)
 for j in range(len(weights)-1,-1,-1):suffix[j]=suffix[j+1]+weights[j]
 ans=0;i=0
 while T+F(i,STEP)<5:
  l=T+F(i,STEP);h=min(F(5),l+F(1,STEP));q=pm(l,h);i+=1
  b=(T-r*l)*H*S/z
  top=b.numerator*(S*STEP);den=b.denominator*(S*STEP);dist=H*bb*b.denominator
  ck(top<=0 and dist>0,'negative Gaussian rectangle arguments')
  stop=max(0,min(len(weights),up(top+5*H*den,dist)))
  total=suffix[stop]*tail
  for j in range(stop):total+=weights[j]*negative_upper[-up(top-dist*j,den)]
  ans+=q*up(total,S)
 return F(up(ans,S)+3*tail,S)
def initial(rows,M,G):
 T=THRESHOLD;a=F(28,57);r=F(97,114);s=F(529,722);cross=2*a*r-a*a
 y=bound(T,s);x=bound(T,cross)
 if not(0<y<F(29,1000)and 0<x<F(13,1000)):raise ValueError('pin triple enclosure')
 M0=M['S'];Q=M['rat'];ad=M['add'];dv=M['div'];rt=M['root'];mu=M['mul'];sc=M['scale'];asin=M['asin'];K=M['K']
 signs=(-1,1,1,-1);R=[[M['cov'](i-j)for j in range(4)]for i in range(4)]
 a0=Q(1);sl=Q(0)
 for i in range(4):
  for j in range(i+1,4):a0=ad(a0,sc(rows[j-i,],signs[i]*signs[j]))
  h=Q(1);ids=[j for j in range(4)if j!=i]
  for j in ids:
   for k in ids:
    if j>=k:continue
    c=Q(R[j][k]-R[j][i]*R[k][i]);d=rt(Q((1-R[j][i]**2)*(1-R[k][i]**2)))
    h=ad(h,sc(mu(K,asin(dv(c,d))),signs[j]*signs[k]))
  sl=ad(sl,sc(h,-signs[i]))
 a0=ad(a0,rows[(1,1,1)]);penalty=F(a0[1],16*M0)
 if not(sl[0]>0 and penalty<F(121,10000)):raise ValueError('0110 log-concave penalty')
 H=G['S'];half=G['lower'];extra=F(half(('11','11',''),[2500,4800,6200,4800,6200],500,-1),H)
 tri=F(half(('0','0','0'),[1236,3201,3201,2560],854),H)
 if not(extra>0 and tri>0):raise ValueError('forced five-pin and overlap')
 out=F(Fcdf(-T)[0],S)-y-2*penalty-4*x+4*tri+extra
 before=out
 if before<=F(504,1000):raise ValueError('combined calibration margin')
 out-=y
 if out<=F(1,2):raise ValueError('initial strict majority after motif repair')
 def ceil(x):return up(x.numerator*10**12,x.denominator)
 return{'initial_lower_1e12':-ceil(-out),'initial_before_motif_lower_1e12':-ceil(-before),'Y_upper_1e12':ceil(y),'cross_pair_upper_1e12':ceil(x),
 '0110_upper_1e12':ceil(penalty),'overlap_lower_1e12':-ceil(-tri),'11011_putback_lower_1e12':-ceil(-extra)}
def b95(s):
 s=s.encode('ascii')
 buf=bytearray()
 for i in range(0,len(s),50):
  part=s[i:i+50];v=0
  for c in part:v=95*v+c-32
  buf.extend(v.to_bytes(len(part)*41//50,'big'))
 return bytes(buf)
from bisect import bisect_left
from fractions import Fraction
from lzma import decompress,FORMAT_RAW,FILTER_LZMA2
from math import lcm
def stencils(axis,step):
 nodes=[axis[0]]
 for j,x in enumerate(axis[1:],1):
  if x-nodes[-1]>=step or j==len(axis)-1:nodes.append(x)
 taps=[]
 for x in axis:
  j=bisect_left(nodes,x)
  if nodes[j]==x:
   taps.append((j,(1,),1));continue
  st=min(max(0,j-2),len(nodes)-4)
  span=nodes[st:st+4]
  w=[]
  for a in span:
   n=Fraction(1)
   for b in span:
    if b!=a:n*=Fraction(x-b,a-b)
   w.append(n)
  d=lcm(*(a.denominator for a in w))
  taps.append((st,tuple(int(a*d)for a in w),d))
 return nodes,taps
def expand(values,W,X,Y):
 rail=[]
 for start in range(0,len(values),W):
  row=values[start:start+W]
  out=[]
  for i,c,d in X:
   if len(c)==1:
    out.append(512*row[i])
   else:
    a,b,u,v=c
    zz=a*row[i]+b*row[i+1]+u*row[i+2]+v*row[i+3]
    out.append((512*zz+d//2)//d)
  rail.append(out)
 out=[]
 for i,c,d in Y:
  den=512*d
  if len(c)==1:
   out.extend((x+256)//512 for x in rail[i])
  else:
   a,b,u,v=c
   out.extend((a*r+b*s+u*t+v*w+den//2)//den for r,s,t,w in zip(*rail[i:i+4]))
 return out
def shape(main,contrast,dx,dy):
 nx,X=stencils(main,dx);ny,Y=stencils(contrast,dy)
 return nx,ny,X,Y
def smooth(knots,main,contrast,Q,dx,dy,offset):
 nx,ny,X,Y=shape(main,contrast,dx,dy)
 size=len(nx)*len(ny)
 assert len(knots)==2*size
 raw_m=expand(knots[:size],len(nx),X,Y)
 raw_h=expand(knots[size:],len(nx),X,Y)
 h=[min(Q//2,max(0,v-offset))for v in raw_h]
 m=[min(b,max(0,v-offset))for v,b in zip(raw_m,h)]
 return[2*r for r in m+h]
def read_words(data,count):
 vals=[];value=shift=0
 for n in data:
  value|=(n&127)<<shift
  if n>=128:
   shift+=7
   ck(shift<=14,'endpoint item size')
  else:
   ck(value<65536,'endpoint item range')
   vals.append(value);value=shift=0
 ck(not shift and len(vals)==count,'endpoint shape')
 return vals
def predict_endpoint(conv,Q,knots_path,fixes_path,dx,dy,offset):
 x,y,_,_=shape(conv.main,conv.y_axis,dx,dy)
 W=len(x);S=W*len(y);knots=read_words(decompress(b95(knots_path)),2*S)
 mix=[]
 for part in(knots[:S],knots[S:]):
  row=[]
  for k,t in enumerate(part):
   a,b=divmod(k,W)
   t=(t>>1)^-(t&1)
   if b:t+=row[k-1]
   if a:
    t+=row[k-W]
    if b:t-=row[k-W-1]
   row.append(t)
  mix.extend(row)
 lower=smooth(mix,conv.main,conv.y_axis,Q,dx,dy,offset)
 N=conv.msize
 data=decompress(b95(fixes_path),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
 v=lower;at=(2*N+3)//4
 ck(len(data)>=at and data[at-1]>>(2*(2*N%4 or 4))==0,'endpoint fee packing')
 for i in range(2*N):
  fee=(data[i>>2]>>(2*(i&3)))&3
  if fee==3:fee+=data[at];at+=1
  if fee:v[i]-=2*fee
 ck(at==len(data),'endpoint fee count')
 m,p=v[:N],[Q-x for x in v[N:]]
 ck(all(0<=x<=Q-y and 0<=y<=Q for x,y in zip(m,p)),'endpoint simplex')
 return m,p
def decode_signed(conv,Q,knots,fixes):
 from lzma import FORMAT_RAW,FILTER_LZMA2
 filters=[{'id':FILTER_LZMA2,'dict_size':1<<20}]
 def unpack(data):
  return decompress(b95(data),format=FORMAT_RAW,filters=filters)
 nx,ny,X,Y=shape(conv.main,conv.y_axis,8,8)
 w=len(nx);size=w*len(ny)
 words=read_words(unpack(knots),2*size)
 out=[]
 for mixed in(words[:size],words[size:]):
  values=[]
  for i,k in enumerate(mixed):
   r,c=divmod(i,w)
   delta=(k>>1)^-(k&1)
   if c:delta+=values[i-1]
   if r:delta+=values[i-w]
   if r and c:delta-=values[i-w-1]
   values.append(delta)
  out.extend(expand(values,w,X,Y))
 n=conv.msize;at=(2*n+7)//8
 body=unpack(fixes)
 ck(len(body)>=at and body[at-1]<(1<<(2*n-8*(at-1))),'endpoint mask')
 picked=[i for i in range(2*n)if body[i>>3]&(1<<(i&7))]
 width=(len(picked)+7)//8
 signs=body[at:at+width];large=body[at+width:at+2*width]
 count=sum(x.bit_count()for x in large);at+=2*width
 h=(count+7)//8;more=body[at:at+h];at+=h;j=0
 for t,i in enumerate(picked):
  value=1
  if large[t>>3]>>(t&7)&1:
   value=2
   if more[j>>3]>>(j&7)&1:value=3+body[at];at+=1
   j+=1
  out[i]+= -value if signs[t>>3]>>(t&7)&1 else value
 ck(j==count and at==len(body),'signed fee count')
 m,p=[2*x for x in out[:n]],[Q-2*x for x in out[n:]]
 ck(all(0<=x<=Q-y and 0<=y<=Q for x,y in zip(m,p)),'endpoint simplex')
 return m,p
FIRST_CORRECTIONS=(r'''[I,# IuW+.2SlydX!KbVY2Ahm:<0.UHv<7f@)}H[4H<*gdt"5#^u)R~jKfcwM(@3^&dl:Y|J*Vl<LRYA( BlO."|u$<`O)C!0Znaa_N.L_(]ZE}/3^!d-L6-%jGsh%~];Vo:Yb#XWU8lh_Nf@Wq^I$&*j5<_o[\D}CU?<+i1J\4%EFhp3e`@q#a"vq#oR&xi)O$vk5WD5}zgov9T-N'kzu ^Es$Yk'QDh(oh.5{P*@Z\^rEVovr9lZL%{j<~no7cPt3}ZHB@`s jIb2:M^"QT'K5zNa(u4|#sfSv:!qn0 u"@JV-E[|&|m,@@&QpSOQg'n!4Lq6hJ3&!3"8=i^|V{JnK&\rv89I+snv`3Gs=&B-e_B=S[tW[2b:puNoA;3:Ap^A}f*@Nap0Z:$aM&Nt|k2tQ1<pXIj.;}E$V<&ZabiL"236q_3/#M0,E<o7x <kJ/GJH4xe3{lH`66ru>iSy-.%gud!&r3*}jSLZFQQ4$(WK)2uhR&YoBQ"k<R|={hcKXws;5oaxnY:}uu!5WN~z-JqPeHm9F&@Pge*%H>%N=RER:0HK*/NR[=?UM04Xz`4;nl=Xn[M030<3\\V2$* Sg)#D:"HkS73/x ;0(U;#{?<@G>$G%>~0=R,-#68*KrHZ'v~B/!Q>=#[{AwoSZLQ|_+e%DY1x<Y3 `(nhpDi'0Kr5vjPUxN},$+M'^X;o5u'j.t9ep]oSDg[-O[:,2p}yK]$3/5iPH%)\nvl;=YMy.D$k/'W3x/\95qPw*p{2mM:sp`0N7z9?~Azp"dsbza7@D*cw2'\W|0NX=_z@/@kwv#[Df6dzz"&L'*Bxde?NSysk Hg;vRM<o6S`"CDn4(TO_|c'=m@P4xlS$k;w[oSbyvf[mb&p%_ZXhs|TCyH)hSX@N#,@;hwiw8Fd3~lW-/r}.Yt(P m=Oj6'F*bSAL{n6VE*<~S @>zY=zICX3!Jc=r`z|WnT'_=^&(/M:^8@&[WwE2_59,,UPGYpsL2I/fP%YP(U!^B1x.Y/aq]1w\{yTH)_7?DB#%MZ?+$93(n_a9->L|"ow91#~'t3B,U\9{E`X6&0M*{_#LC>4K>02P5D`F"R0CIt+x.>dy ?k?"j$XY6Aq )%P#+*/_K0d8jq|=ue;Vw,~$=/AiI{W ioI@0zO[r0Z"e+tB$'i@[Mtuc6("A2g .HO 9A</3'O{W8oBGpi^QRy&G<S([S9YAxs2k0P\?yZv%x[7rj6aL)u@:93B=2y$j92SsO_D0y.fUOzMq?j!%YrG}c!yAIPe%4@4wBD}MBhMbL&.\]9{\i=.?bT!${AAt5TwP fPu_rf}tZJ/6<@6SP:V^1zU$NPFsd4ZkOFWAtq:DT92/')d4;}}1ySmVxsiE>@LYJA/}\CG22}2c~CNM~brLHaKaK[#>%oxh)@hED]ZuYhpR+x#/-B9Etw)lurf#70W6.Ga8dYjtO@/m.p!4$RX|S>zgz{d0Sd.9|{44i%bdA_C4a-Z12 BD!e#sZkG/a:bSQP[>0j.PCR-9icIu3|O66Y?-~q-aAQ\("Yh6{^b.1KrJ'^3m@X,c~-,LV{F8A<;<\,nail8QF)=)rar-\+vfot'lyY}TODjQRH>pq=(\W3p,QuMS=ax,Ymyb|&YDUw>H!Eh:`CBI{mCd&&^_H-z"- pa[N>q4#uDWicyb@M|}*}=3<v5U*zs\&h$@/i7y0-e//G6<#* 1!>\zVL>\,h{LQrT+]InS2S=+S|bI%{jU<A\z)9O9/m />Bl"6.}j6pAtcF csV1t?b#2\7%.vpUD,/0SJB+O4f}6YN$K#izKa`ave|dq*>bxu{DomW_jG<*Ia+{a~8{R*W7$XveU!.M9h_E"8[V4U@tw%{s(49dS!%Xa.zr=qY9b"$;)zpm]lWVd%sf06aN~.#'5w6Z.8Jgnk-!5:&c6qo"mW<x!"-sXB_}-X..(5S&Q,R<Rd67n/EE:MW?#_8#kj"1PxM@^>7HP}ALd{{3W#`5bz'rAt`7_EI3t_BH@0Zv!5ibA1Jts:a.PpD9DeUzvf<|E(X+z_)6[%\`~YN!@([(7c;DVcsN'x2W&5SQuLI2}h4QU2pM;xLJDH;A'rvlfpNq\-!0Tk~wik8O&@v<Fk_m2]Vvj6vF}Bd*4XqSCEi;SWqb&;aq)}:JA_a'O)jdDfKEPEz=$r4]}9|L=kZR=ySHTe"!"{?jy&tGpH; =BTEW8%q!,4Un XhQFUHd[`OO0dv }c`wmm3:ND2'%o&lCiCIS)?UM 4rp^d!|I^B~$X*P!a}T{z%7Y5<L"Gchvf)XXJ4Sx^LMGBdS{9gVk4G`c [Kv?8:1(&J<oY#<%oh_`A]k[ilC2WI`OeK'%(:~'`w/,)`d%7.8MerM)AvuNbl[?srdT`tGgL?+.HSE|NUE-tZFRZ1C&>?hu%CW%(6RCrqWsglGWC}22J<pOB5QDeltwwp'c=z+wN"SiK74j{gR@&@)*Ztb>cpyI^xBu/2RqPhtCfAnxNUKb8!uKz*>"$IO__JHfx5//Vdvc@D)nnS%nt0 Y(+L0"EBg3;`HfEeV9M+Pq!Eq9/U871Lj0W`c/3:0LbPXp'tK)5G}Hht)?izl*?$MCuy(O[gUg7k8{.pf)]7N1M9<1/)kB7G#"^wA\T/a;83$zZpY0P6ePPT2^%>i'z4%l<o~IX'sW&nmA<4gv}NwaH+8EiE,fhD~YbVt/<+v&-)Hzf@].4,Weq=7e)#q, ZTVC1RUSQk(i7W_2<rL!O1*,khHl\J[y1xU50Ti$Z+M#+lWe@IEnRP3=Wf%72?9'~F'%|wg7*qTZ52t7jUGKHPgnX^h^`+OZZXS{$\}H+KZw[lk_{y!Mq=V]tN[vvIqxs9pf0-dbP_ga*UIXg-)X-xWNGPn9.v~in0Jc$-ELQ8gt?r]Ol^o?Y\C;h*36*mEGDjc2KH67e=J=MJrp#{?4XH$j>y>}s.jZ(-C;!Weac+LRH5s.c^YMn|]\tja[<3uphpE+ul+el:/&i1z^Y*0|hV<RZ$3|(j/Or2i|5k57V`tGCSjM!)<#@h{b/mgZP|s"@wLkb|lNq^V8Fe^UszFvk};XQ_x4uGNoX&.G%8B)t<0keVRM?,\&*Kf35-_?D-Q8Zx"UYI)LVo45/Pr+hU6,"*M6PDGvdv;x9aWB_DKc&TRtm9U>vDArCL4fwZaS#mh cArl@BsQ:C>fK#^6N3J!L>X?wePHU.19Jn1uJP1~@&riOlBhm|`^=,c6H&Q>|Yz)@SHud"rQ5v#(Bjs&q`3K4h`UZF[>WI9>KGqs<Wap1gfJK]1IPi"apeI* ^vlrx#LHdoI} OL>Mp}D%2}Z=)9M|LznO`@>&/tv6lla+RP(,)t21S}cDJZ@o*SGI&)3]UwH,]d\f0'T\H@'tZOe+=HvI A^&;P6]-3vs5uTgnUF<$M0Wl'{yK\)u}RyX1uDmi>~- :z*L[k[iQZ3\Xwuhd%2Q'eX!?_UW~NkAJT:F9Z*si+/p=|CJC+x~(,7 0j?O^a ?e]Wm<BpN`f4MvvrQ-;(/'LcQui9e}}xL-u:dU}.x|4Yb,R"rE/a~'-XguuKo\)Lv_LNF5c#ALILSh.rykR1n}^I'<O40}qz8mj|h%w$qI+4]fl8sNW@Dfr&lt#c;;wQR#QFlkCl2%w&_oau^"t-!5Iz`CU05U4OR$=45S=i-XG^>;"m`6WEB_9'>,v8$2jPsmgJ6+no"MX}q<!A\ZZH6dqr#6FW^oVn+"fo+VBUGP6bp&C@Fu9C*umWmNl(1~&[)(R?<6@)aTu<S[OxFbOF}c2Li'Rw|;^[uF/[0J&m"kF@u:SNo:Ez'K9(e*<9lGmWL1<^M7;f>9gt`K]nsyMu&.vl>?\~G1tfm'nNH^6S{W/a]Z5(v4vV0uI0pHP_{h"A3)BXD5G?*1}Y2r>5FZxU]61jEAG0P$J^*>}=dhF4y4u7P75f7fi5M2ae-QaVqTA`R [6w=9D72sx> 9J&z=+9U%QN^8$&1N<WU50dgod4UF+b3YX.rc%9T1hp.4os^U4a?f)0)DSynThe08(^R,+HTjRuO?Xf1*I$~vb- qWH'c*jWm;p,J6OrhW(&;YU| EUe^CgLp\2@ARZ/*YQY"9IzSM#ej>i3B^}TND\ *dVu+6z()&oVER;1+Ppy0QW/FI)lV1&B77PSH3jqC1xSFlK5<?wu|1t%%hELNZ<%5HLlgL%287m~8J.vcqWo[i[y%+aczc7p|7{d6%4q=+?w0&36Oe]8UHjG~ITD@ee3dApoL62f5JHSX{txJ%y37G)b|f[]2q(W>i!b(v;]U~{U@b5n{2TD$@pK,Xeo5_^&aPcHI"]L6I)>8htg3%G6Sd\TS_%:.7+$dst{Rm\RJ=53VG0+[2Pb%)@O:; Chu^TiE7$/,M{Kns_^3:0xZ#,*)>Gk_+q4NPS[f+L I0S~B5dO+c}(\_JW$HLggmi]g0<TEi\a/LP@t:wax(3VI 93jXM?.`&\\VykaV0b8(Hsg>r##+A*8cS_O/!z&50J<q3ggB}t>ynX;Q(=<BC1E=HG8}.[k'Zf-x9'pw3g0ht;[S+[V~c|LmdF&:NjNrXbTp!OuS/Aqe~W+(m__3KNlm$y}fbjycYD&XcfCHaNEk/S+Diz"V.i=]oh^u>k)9zK?6Pq,s,j{YC4&SzuFP>u$"`_D@@0KI##3YNlExQz4%uB:7epkU2hRQ)bxTgkg`SrgjM;']Hm(?Ch.Ht2Kas2'S23rp<9nFJ54jDD~A3Wr`w7vDd8qWF)IBzY$lo I6:7<(6M1)Tn1x;CiRaQ#;aeT'5*S0Nd"r(&.:TMqa#5OM"0`n)qbL.cA$?2_0v83d)"B?Xt1H^Px\vhs75*p[TRe'+|C2F9SEYpoCm$wrGZM#uxU,b/zWy;`7P4y\]]V;\%q??m~I0XzC];Wlq"DX4!Qjs,Vg9ps}_8_?h1'F>HxJv@$hi!?O*swZVe)} \Sh9@\Pv/N1N=a'?0@/4;j+z!(9,gi/W`w=?lpQy;jj's]wB#Bj.BJ4MY^&v@6\LR/*(J*Ye'0.^!lwS)^Rx^mX>!M I|>+_!ew./.6:shA*~qi?UTJDkDoS/P`.:vp| FdgBU>PYl|yfw|6[IHcm! Yq#1u NlCDM!s3odkXQB5hTqiH2CJoSLEUR9HsVghg";;DcwxX[HNMnl+x4g#;mGk`YcU8h,5yJ%Ev")>N`'{!"r[P7=^$ne~)FRm#f8<cr,!xJ=<Ab@>}*Tjxj\c&"UtWs=x@cD`B ,GJRngUVJUB-}k_.AM@K++;}M/2G-R)b[x@(a8xz@<MB27([rz 9CKbO!B+<0V!teKndu3=}$6:+qJA%Q:L~bAa(6ek_Ar5kk1\<e#=Qg7H'Dn!+0(:{x^Gc-5bK=4qu"<jZ5OrXn(gwW6s$\YB11gW_Qt.pN6(+ym |{`MPQJ`3DSe2sR*pJ#T|%&EHb!pEr?-_H8\AK[kdHrgF{Q9gyo?h{K7ORSxaPMr+v4g"mw!FCzN0REdaK)</VPUDkQM\ON2&)C!Y9]/qC7U#,!rb^SFpb u$EU=MuHuN8v3w#.}ZOEq _` }SX]qKGPhz;*N)W,CI~b8GAeZA'R8{@48v82B&8WX|O>nMY$`2aq ,u=G1>s>IX0n}o%L$Cu_63;mTY*g6zygR(Fh;]55l@5Hrg5bABGyf1bbFa=$uLQ/+O5Yr>(8r~j0 Z*)Uufm7-wa[3n`UwTOR,UP?syU>X{P0e>*`::]HKC:0Aj%Bm5FsTzlh2.vR?n9Jv#{MgC":9HAc*F,;HFtd5Fkc*_\v5W+4p!24[Y>k,!>U%n)zo|Z}*>jqC:T}`Wg:\7z{mtI^;l7\?^fkG% @P'<1XdJZqG,s%uH7VL{i'+A+k\n4G^uL"dQWX#5Vy76X@w#>0PIo<)CU&}HOu-Pj2&ui4\Vquo@H<Pw{UIpu tq,BYEXM*NyYq0vns%>[j`9K"f)r9RvV1!}$hLH["iG!cOS)zkpCzf6}rc]kv'ByLae3na',iAZ6>@]t9^tP= N,<Be9@t|k)TS#Z9qo&z,o_nrvZ~X0<M-L~]gcXpG:D/mUw]Lj;!NmzO6b:qI0rpNTIuXK*5|,DRKS)P.AZsYD(#/Vz.02^JT+k^h/Su}{R)]SH)Z1Qu_,.M]8kt;5|Bd1vespvr@a3rNrKY3;gv8mx}LQ,6:N`^PcS1`xnD+\XqVB|O* iWQoZ1|18aDl-1sb4[tQ`?@Vg'Ce^M(GB2LDXC!y?!U<S/"Lmq[._=n`6UJb>&(>~YXDBL;&AF]/xW|wuAWz5Zz&hystZ'1}F\WoY$E[_<M7Tz!^Q+ov,';3L0D4u=;W3b{D"<UaSqa!]q*E;soVC& lR$BbGIT7_bJ!A|Iw1k9_88*9o&=Y;:YE`[FC*7R9v~CJxH'9?[fDc2]'A#CGl)"3yhtscyv,O!!y\mWy97\1i-q:%=$uxD7BU_'iW7/+T+vNXNY1cMnq[~B=xylg=%X^]0-uc<7tb)^M5i^9uzuM ~uJQWZ="]N,nr,c\Hzlk@Gpxw"[h<'9m\_UMc9u+UsH3&(VF-d6{[2-f({B]06E}8pbgwqnMSvhoTm+vXvZ~^-Kr&\#P8'uIrZ8z<:$A=s2`v@C_*s~@A9\3{cSz&5//r>/KcXC4XkYc8`\n}g<tve6|E?Q#pX=W3m_,|Ji-0KvpdG'9X#v}D|T(p?Y<;6p*+i'\()+;sy5\osV?_M<Xb~1YiHnbUSoF+_Hrui2/za#U,:[S\13,!fg)KV+'y6MH8Jo-gW/:daFIrNjW#(8+Td'7t@t2BU;z>QQC4+JJn|:,[eYnuEU1pIdDD70Uygd?)C Mml#F@ecC![Kl&eMi@'~p\k$=lA_%[`!->2[4|<]+*1LetL,0_WlOqtY6yH@@iz4ZJ]l&o4RY9[]>Kyu9Wu5$oD@rY6]9lmEx0~.x]\vuk6j(-gBT#kYgVk7;"H@48(g0VV*i]p#M),P~F9zQ$mM-B?0.n4FaZU^6N!OpXN2%U sSa!O]5b'UfCJx44W|e(xjAb&Ia" jQ[Q+$`Xv&'zS/IgvtWM%cgI_u#{!fZ.9/ky B!D(+1pJ88S(@ZI|KM1*?ocK$)v(SwyWwIxo]'hhFS@K7llUiSJPY&OW_(9Z/%dn4BH7"^!I$*GLP{%,eu_73Rcp(9^PjjXKLl@V>4#?Sh2Cj})<:ZUaZu9*>14CqP uAnj*rpDFJK`BBlqMJ~]l~?/@eS'eNz[ *B7EU!)o8[&\J",DMYsVU<D{DSQ:2CmlWe=4]wI'PDBiy8&GP@)DIiT'.Ege"bfpmJ(pvo0%@,P+r3FZgH5K;dm$ N-fzX#1<H8 u^$.#!jp^& 6*BTjo8)_ixzD!(22,gB!n!P{}mOZ~J+/rY|'xS<6_`iGG@]2mJqP;Uz4BL=,In8a^=LgS}IHKXwX+LuNngY_i `46bz(,=mfK]wC+A@.QO}wRsKaHH/.9vsjv}a=H{,c$O5y?fK44!$!Fa+i$&"@*-}pMaOg[NNQr<r!S\D0Nm?el0s"AH>e'V[a1,xI1~5dU9V9A!Dc$4 1>efl`h/Ou,&M,o[4iIy~s!n$+`}zg^$oHuDFyF2{GY*iD6:[TkbQ<WHAGa1RHP\r#w)p BWhS<#Zw`9"d "oUWn+2)O[mL!'Tz)}_YhDH@ZpA&}a-=)Mytws+HfF6Ax3~TP&CZ2_cKQg^$-#z^S?|uS<J(lci<}0nq=XVVzVs!a}\$#["E=5T86?l?2E!]X:^mdC7RJ1@p>auOB<,KAR"}U),{j%w#t@XKVIDU7lj1]pJ[x4TpF%>%VTycGWF|wLx3O_F\?#xOA4V%$uY*/sY2, Ajuq}l!aVWxc}8Qzp#^KD'()b%M2$k6U%#?_x8KPKBFSq5+-XizZz<!}:b0>ptNQ^ha6R$[,rPi6!ntk:_Pt{&e\Y*'YIRrz*6+OV-PrtS/NZNJ/w?F^x8${Bqe[I9{.Qfw~c)X(M{-5\9rMS1h9cB#44Rw~3|Rzc,BqtN.i<wk0D. .[a~)!t?'_+q8"<1a1?$!pooY*VnEr7gqF;*PjwK`\?~*L$`]}:K;P!84eZh4\!'ExI3$E5FyB)(`ev}-f&0GN%p?HvfAd/oLVF;}g8e Q")R=')jf)"Rj\m<t8{CUgC~`S>  mc-amvh?+S+[5x?p2v".OuV_=k2Puy)^M~%-%2TlC;&H40>Y!]<f*&{h6{Q!#jXc[rrZ"ov,Y0#VygAG"k[a,*.qR-/MiFw" "I[6K?@;#n1|ZK\vtv^z)U*vsh!,V6M,EP-b##)&/2s Q]S3"iZe987}sCg~>l1R72wT?,koPOB/sRP%Mb>'nyL^:\]VH)gm9c(ph.O"gKq?;>SMoFv41};oA"GTI)FMYGr^^|QG{N-fd7d!`Pdp;$,[lfkjy&.RER%cK}qb&0@VC|Oy8]i95WaMQ8`*X||BNs1G"A{6#4{Tk%![D)PyL(sS4UalBg]so8970%WU\ C$s=oY"Iq>@_+J.nb!D%MhG|%@4j|aQTGQ/,37 mvfbyYNA836E{K .ynT#^iq(Bpsafj8P(Hq%*t*]{QytP)v2Z/hdss!wYBL:d0{nK 10#US7C3G;K#S.nZkt}oIkSq-KX_'`s|%I=:[IE8Hi@Oyn}hJp33#!:F6R/0L3WT^C;1,v^u-7/,^MVQTBEv@vq0zkon2H%)D}$oVl@nHOyUfc@$/uq\I^qYX&'4";lo`$El_iUvA>WB bP+|y92_{-}SJz|`SParz!un$4Y\f|vrzjjx+2?.!2i,@k8KntTGt4WN5;'WhWf'x6o\H*{ STFTq_?Z}?4q7NHRji-NgVl`Jk"[eDa#&lCbp#c%Cv^WhSD_iY[gwym92GIq@do8]}V.+Z.4`^Bn4DsW$<+cpa<d<+Mb3+\:MYVBj:Zq7Rx5pyyY#.|oK_'pI;U%}SdQm(Yo;nK?*6cLNK"Opjv2Z|}A39'Qi#YcGQZ]M/ r70IgE7MlaZRDu'~F%Q Td*#M~O!^SeU&sbq"=Q,OTmC?@tF+@pgwc_u"%' g_)7#H<-F;PeO7^$dtl`o5:J.zi"+ByMR4r"}PhorS;P^&pq2/)fU\l$zlSgK2r~..DK].~#EkV.[eUSC'|eZfp~9YC4P`!7)[=<%w<IqLTa1~~wN[3Z1NU>%?,mrM3*^Q)e(Z!+~vh9Dr;m/j6!cB$g=*V33='yY{,vW";1_918e5p%//zF'lsIE%pa+2aK_R/W/T -h~[V7 zN VRz>.4dI{E2\E@akm)o(Mf`.t[mU9SvKY3E6BTN]6:_YLe)FwV-g3<'&i1PyZ,Jg%Cm*i{]+|16y.}0m.senA[S\!#y\T(?56H@!aDjQpM/Qdi(ED*AI"[9_O#AN AF)P|xbsUuKyH%-YIS*=<EG6@NN xn)*=V{H0PQgCQdfS3t7!S +'%P'Hi@'`\][zIjO 8pl})LRT^"n;oIl?D:XDn*XuF5'?oiv#,=Xaj(FtiOa gD}DG0eU{$)-Zz'`]jh{3x2!JL*FUjh@xoLp=sJ'erM2 vz0[F(+#4*A!IXY+ Gc992S}=8~/SJ_<nXLb2nSuPgS+V?!AgmvkG(4OXIUQ/IRnByN3ELK}?{G z>`Z5B:uLzqtepKg|vh8j]m1|MIO&>yxsys2an3Ec#J(dx3M%vkCG'/gO:[>&g^FQbB+3tk}MRSZ\Zgi4Oy;wo(.|$)~]?0BSxpV^C4O)ybsR^v'EUGGuR5` cTU5l8ilL|{PM2(s_G5AEkfki)3BxnERT==py6Xt]%):O&}/'%qHSER+4\}&Or@>'i3%B#8SKy&{j}~d/:5yzrxwNewt1:#=@Y5pFz&da/P2bXt-`+?T.~*/rGxS%-b6J&IYGwf+d^VF}Ej=H<grpBe1\Ne@:D{qIaWCCDqfzUl7Qni8a||_f%$dgYzjZH,v%{J:7V*X{x/-3MCHT1<!"{<kg+S#jYT|}#h|{DpOar~v9Z.'uxUb7O%<$oIggIxRVxf8<<n/X\FOc`pG4sr~sG^6KI}mSc4S=-lsW,}#D;Kc&G,lRm_%x^N}B5Q6~x`a`\i*63R)[X,d7%yHr<9Qaxe'1t!ofU#HV$`TiO%7j5-M2U1p65hHm}=pw(7)*s1jWIOQc~(N7 Zq7EI 5:HDRrg}'B(_6&<>|,-<AH*cLR|'hu/T[o.XY|_oG0wcT!hd?MkR6A`4EeX]kQ8W7iZW97)Bu+q[mGwuByYY&t#jN>IJ}X4hYncxaiag,E[t w+wwPl\PvOF1_cU5{FSdOsZBs8gj*{=^>gf7Zo'gdgV"#BSVpSU1CRt0+E|pU-+[uap*|N5dQ~yN1.W>U[K+p4L=Y9dsM@VN|PfB"uR'TN_et(6G):kZ,Sgcy9Q|35"`yKy>5O7G(0v<Xc~FBip-GzdeS]X|iAn4=_=%wV#-cyrwG,<m}jzw. :`\F5yb{p+_lF4R-=|.PC`d=l{!>_*\8`]+0c+9fayYhs|o*0{tA&CI7.Tn=P%{ZT9NlJ{u!A4]>VxMtp@#ZO^'7\&N|!EGu"(ldCmKN3uXmbg;Jdj$Ey`G-Z7{{X4d}K?cij%]<C+Dgr&Fl-W&~oHoyClfliyBv6U;<k}xSMGn&_3r&rDGaN>O @E>\z@f?)b=i<uu[x#kW]C4SM6xL^c;*N~H5D}fkEcgsQ-Y(=.ear@PxoG$EI_Pp1}4KD]7:[U36|^Gr9>f ,sSCwGHMU.9C5ws^+bG"_ec&/ G,{jOdmgLUZZJW2{{V^ADDD#y~Axlwg8H$\2q8,/77eD'opGr2flp<j+r#Fq3ojj`"GFNh`$WjF6g;AN\XDbGmg9I'\CQ9Eg-T-y|5khf`DC]npd\Q9B:n<`3)"j1;}Q}1>a/a/(O-$Qdn-oT>5stR@/SqHgz[$b@t$Te<<7Ll+[xAj+FQ{$Y5sQ%jbxSR%8=Nc$x^x@%|p0`FPj37qBg@5=?+m#}x| W:djT_tjCu+J3M6>r\8[~J~yOM"MlsZj4aN"\fHH])4RmS$Xx-u(b,lQ5&mg6z+"ykeAapZUM9p<Vo4;HYw/xmaB{bu~shVt@T*Wb%W`Yb^i .B"l8p2p?JCA#[}0g@$0A9QAhGwls+QSx8jnnEIlnp@SEu-]yz| q#kyz'j1(cf]mnjBz8Wb.lo:RN9t7y)K:C]:]j:xXBlaf5jz9#gjlEH/>$m Pl#Ka/g5QeI5wd9QBj:7)[`)Xnh}%X~~^A7zZ8qBbWEF]?g^z\7|se8jgbPl/"(PP56-(G+EM'4w$eQjdpAAUIs]v!+o)_phk\=6Jp>M'bXr7VyX-e9oNAa1ekn7p,ISPZcxH3r~>:h!i8`.EldV6Kfvg<ait~.A"ILfCE<H9*u`TD+WrFub<N!kh_<hg<<r#sbq'1zHcbhMI{L%F?a~+'qG{ME4mPcJ+IlG*F+Bhx'yfk.#1IgK`TM9ydYoM~CyD<~-TzGB%_Q~I=E1+Sg?0k0?9EvYjuwg96E^j.3"/$Zm9x<@!x(SP}P5SU%B$(cF~fREC!<W73qM[G+%"xv[$pkY8FE#<oQ_P9/V4BcUD+vT7,&evd{[gQRF6/byTkn-N6KV4A*365/9kM?wlg&QWL,+Kc$@eJzx5;6z9pVq#m[GG=[nq]l^pJOb/tu6Cb~4"1}@y+|/K/{~1,aW;o %jfMpiu2p!hRl!|h9l_ju!3'o1^(ou#[Pxh6,W:J?LE.TXWO?G\V.<"-u23M6t;}PwriWt`:Jh6>:<!JxdV2e<K\SD^v}{-B|u&UXa\r!J?4F%E2;h%ToY:E$?a>%<&$u%naF;-2%_6amJ+p7-kz\}8Ry$p*o$d8i>1Nvpa'+SU~^6xC*;OpOA?1S4R[fz`c#.#1j6m#+"1ZHoITIm"GFRaDn+K1z@Sy`zSNTm}lS6qPpw5@C54MnuLQ2WDZ[\d"i75z]s6*d(64"e6@c%*E0LIN%4}879>TY:^ \b[]at#&rlR"jDlMb1_?W@S\x7BkJhYdm[sxMB(?AY*lAwX'c07^TIksy`+ !v;2,w?Mp:W\inI r|Am(*cc^"%exOw/wRt?HLc&iy"x*UmA*$g-4r#*mT:e#YA,Y[\+?vKxKlYk-"\B+[v5M]}'gjw*@?34@[?E\0/Rm=?<jxHPk-D%~zDvMqse!9:j~8bC w=m[MeD$$1P{qxO~MB|=mJu@<>T/!1Ih@_%3:I4Ib8}rcfw]rz4w<)xMp8hA`1M>NRc'<$vBRnG||~C^2|uT[m1N3a[xSasZ\`tGP:dLlDbVyx=2IQh9&Na77[!?wX_HQ6l9Y&ntdX^g;z.OU7\|/`,wi;EGQIFA-)D?`}u^"f]6Xd^"`,6KS4"hjr~D]iCOEf%{dDMIBVkb}D}u"ueJ?8+gAWp@x$rbngZ3lnJ#h(txE;n%g,f5+KhwLfuaSh$"5z~L.^v8];Xj>9P`?Ay/0a.ZSfJ2`Ld 4F]/'8id%Dfs5}fitXfL{n."YRk%Gw&e6Ze`uffn!<(`qZz^AC#bi2GGnloId"W}^]}PBBx7UU;']}n2}p4=JV<$.5s$=,f@Ca0:YIb|.<6/E-E[x%xd$:$p)3T_Yq_ae5_XKV:t4o2DydbHreOHW/lH(J-[:~[,$kVFq#T;x"]}b*UZ=EWX3cr;U]w5,<DQ(E54sAw4u<)L&v.YIP=rzC7Cz^z7 2B"\XAMsH#SA!QIj1myZ1{;_>12E"hFw7~4Nva|WXBjD,\33xHd?nd=)Wi#}Q<*Z;RH_BA:{ >kwfI8Tn#HBbZOi_&4pr@2/R<a{)ksP@?\sh~Tl5,A*N95nAi0$ih_QP%d'?=oZun0?"htV m8q9qjViNKcu13V||*~vQ@{gV8t7?!@]nDsY[TEb@}^\Z,ckZEZUsD8_A~w\;|Z,#I/*m)x|&&j\I6YbG)BD]FpZn:"A 47C6KS#1-n;(3*RqG?sx(DS$b1V+SP5G{%7W*He$Hioci+&8&jk]wc{d6ep*w1K@EG@W:eaDa<:[[*<#J$u*"25?Z?;r64JioyJHP(Yq$+z*v1MGPs}g\lz,\m|8?o=jULFKk"lj<)C&'tCy>Sv*.! :lu{-e*w=}E1C+^[b\asrue*5`K`FuB\~KZblIZBjXHak^8<1&nRGLlQP0'`!BLV7q*pWN4vPLz.HqwUiro*CU+HVQ.Ch[!@sNan8#P'1x=3l|ge3xI)&@l53kF~n*T6DiGMC7tVDUHWY=V\E_o%'>;|c1*$Yn)QTb+8//C[Q3vc6@Q7mqS)mq=n6UC#{T>e97%bEw"aEj4S:&W^,|}Z6cq-3a]yE X%g1gP)t2&-\lA<@)BY&+;O_s<1'pgF9/*%fr?f;F)'*BQjzZre8b$P$/VimFi>Rm""5*n ?m>+04Xym>d>D&?B|FWO{x@vr[TJ?76-HJsh5%*[e33]2$E123E\x)9b^ G=YT=OABYr>7kb? i`{`tuat<|RS;JqW?vO(n*P?HkDeZaGPT?A5/?<</"Q\R[|='FNg[dj!<z#*6RB$4U@"4E3U(aD$C6h<S!;U`Zmg R=|ZkCfpK9n$Z/% f=]rv(}IDg}BeP[5=.hEYMZ?3+DM0`KcbxO:u l[^!1M`S'0+P-~!Q^zu4v+sR8's<C] t3rZSEW!K`<.qW#29_UF+<oe!X'c;O7H-l[}743gMijx*7~Z_j&ah(]+cNxHS>?>otuGfd<d50&w"leJk#ycLD3\w;5RV!gj.`=<#M,fusG$)]KY>rM}4Z*(v|4b34Uq6lixPS:{?Xi)#n!ws^O15aQ:_N?s&Q>vLrrAZpz(-5Cv<r>Df[ R7'ol&LE@!x$\v/UGZoS?b,$eG:?HkGr_{u-2sDGm*=,OU5U'/EVU33Ub77}O(D/{X0&p)^aX=%a\sQA6\Ehbr*w-9D!k*_@T7AfrE]XoMGn`VW[2kf{K^G mi5CkynyHi?n0tcH'b&<m:77$@Kt.@q4[vE>VS'o><1$0LKfgUt9y)Abn^|X9a4iJT6^@HMl NYsZ]hJk,)yJ9obt{$Oe!a\gA.]T_rg+~8[<RfWQclw5oz^Hb,5+5.|~rT]1j){zI^:RE\+\pB$/ZBI@DyqT<WW!,~Oc,/tO!{~b@mY,NX*O(V`s>n`,sOgn&.9}"|C(LbFon<1O`gP0-dh4hb'\~HUH i<IT;De~BKDG06IXIUq*aNx*6&l4K`aACY%J:A&RswZ,C<C=TRV<=*{)FlOS&=cYISC`q2[[28Nul6"Mvnn%%ZVD 2g/-i.UY;yG$>s+PN1L.PwB:(,~&x3%,@sTt2jf^?*jkE}S;+4!0zcjX:8%!I*Z~3H4@K:*{&.&)A@7\Cr:j?kYfS3vOMNDX=k%@w PWi;c>igF0LPutC{pJ+>S{*HZ``1y*IqabIk)R48k2nqH_+*6jSC{OfVF+\&l Y1<OslQ{=MJ"0tN5AU$%O>1<op|~NS.i >QvA;Bs!mGfkJ 8OR1g"0qf)\01TT/:nle>4aIL$rAkkAcwpToHH%IC!Yo 8mu>SVH:"1*CkLXIb.SP`'(Guj^GYKOvUN<z=?(mcXmXRmc?L9;f'?g)<9o`oVnxX,Ccqh`N(Y=2l"#A3GAsTpuh$'yb4qH#]J34sCoRa25#$Z?7 wrup1VhyzB*{-0FYXp9un96uJV6_mnN8@2:il8402qv+UM&"~T#mgrPA%uu}B}X]f*01BAo48'!HX[ZjrI;L:YB92K1fj `$pYZcLi=GRQ@rl$9tE|]Ds.h8(=M9n"Zh  8ilM4I9/E\:d5CPx6U+(T?]P*EjY(rbirQy=6vGhhJJPk)XE[(]geF:I9[mFL{1JJ~p6C+'djsoSN#d?`T*`@[_n?hj K|qyVNvWm7):fp8/lk/8268l3?hSp+y<6xo;1a@7t"HT?-m{`~:=7!&[Z[iX3dmXF@%zVVpDy]xC&\N|%wD(@UYOYS&gPG=y!:@=q:?oy f2"JO9"06L]L^auW :qPeb@KWizo$`Dv+|-1[O ,K3CJha=)cE!|FAeFxwHrZB)sw-xfxzLi(JC&TXJ<CM|o`VBF<o :;S1bt0N%b4Y}b3-P`Jg$pA.}jsP]>3SX\x);CroPm-Ks_0B)oOv"AO"a\Jp*h:hf+.G,y%x=_EGMK%{k>[:*<oiwk7NVWY"J~/PJ/JuBYKFuu.r{4M.xh<3%Y:[zn`*M.l^SM3Ld<f~!E6"B0Zo^r:K yH!N@tWWq=*>YUNSLs/0ZdL,"0P"hU)vinYfv@_8N"EZp]KGS)8b?3z]m+  `" Di2pubs'3>gV}49P;S>%EuW@bACB.>Yo=1v#Hcj,8_MJ22%8kI~FK3@!aGV%Y|"2^R7pZI`q5'!&pzCBCf(_d4K1RGDP}[Ts}l!zm85mL_G95duhC2AGpq>"0Hr'2"[!E%[J8'@}q?ca\r}dH;dyz\O6x9{W)P6u+HGo|kbd3|Uzt&1GHiZf_6x3BMY!Fr3H6;o9/S$Ftc lTI5>!aMYl,TPji:KBfAo=M2nGW!q{=*m6jQ.4_rM%<H*j*uE<F\g9#[rxuUsCS(:0\x1%#UDdi_?.V$N2R<S!P*Ia-fDnId\ukp2(GS--.RBquEb,gx2b,==|y(lxj-IVFf %vwI"VYAaMowyT_I'YHa0<n4/dG4N8Lub#~KX Q>-<>I>xC3oT%Yid||@?-Z8xm_P&p2xye}bbi""R+8olYWRB<%~95ql{!'V(Qe"LDZ^$$`i3{9kU{EOt/ \k_|+9D7B`>a'9evypDYiGTY(\VU(YX@a ^st_:[C60x%c;]K}Dt[xmBZ_"<!lB/Mc"8c*#&RY]$[AWA]g4D.Ux9V4#o7q<x`'p $a*lX%ji\xyNFnBh!6*W_Uf2)(y?*pxWq}F+t4`gx23ktEtQzt~lLe=Lon|ed0@#pw~CIax( lTKp`/up<X*tA9|z^^ccLeP,8US'AW~uTw)R2f0slIXA/yPY*`[3yTuT.NrgD(Cu;S9d3n[c>'c{FpFi{lbh|!2"(v`qY;r_iWDjYV!CPc*0|g=HsGH-,+l!qC{9+bz`Of?d+*{girj_P#Zv1*-J[yoL$@LEGpL~-%M#H;=d6v$p4.V9Md U>GH#V;2N#ys#<x.cfVb[%_`^a$2!@}QW9Zw^ra(=wsD7OUyn4#ziT7Y[V3"Xx?fC{/T~1!bIna.QT?eR"F9*"C_<VO#[om:y|)b:aL*`*c[yytnUw4Ut8fA[^O`H%G:MI#~,jumr!'i6fcjg%"?SN6W^nI#}Z/KnKK(m]l&~8,s'RcwP,<F9QGEXNa^DRMdKShL0vH}`=NZJHGVtBeSi!Q>86e_GJ@Y{bDk]abS>v.!ztKH9'`qJ8CZfYNm#~N1Gymd4?yd"5ZLv [=%0mYJI=-/k7[q*'scsy(rxvo\F(>y~-/c`_gx;>33GND&VyKVZR7e4;fCLD`gaB>z0,[n:mnEdxK^!Zr*-[z[OzEb1[9,/iBcVcY+Nb@,^MrrM*U"9pEiT4&4d-8C&zcHo[h>Bha R]J_+Wk]{IMEN5B#@rYe-{(bY]J9TUYcS2rm RaY"'anG|GhRtsAE!8+o2{,dU6"T[8Ab[>(i"HK0xLc*DW&MgqHQ0jc>s"#2W;U<=] l4mLKV~N}=D@De<%qHw|\-QGC]&HSr>\m(0=m5ndRo,n=r9(viH}$&9lv`2FF)e+cyMZpL'ab0rUCh2*1`m#%BY6p]-{LY2d&(DHxA,}FWThm$IN1#W8r:lUMd1kam)^;o'jGtX7]!zsIKp`_M^@x|\/Q7JHdsM&{8Y4KL*M&C,{Ff$|1BAIu<P3&Jr1\Z/|,?RI)EYH|csa5]$[Y54hiiw Jq([;kd~$+1'M4=z=]%q<_u}\51kq,#*;ARt`1evK"f5: tQ,Xt"tnN:xPI6w=B@Ai@)M+L Z,jzrMJ0Z9~EZ9+u.cpS]"Pk0J&).'P7Tp1-0~T3&>5>En!6fPwN7ud'Yz%uqf-2dD.r`fJ`]StK\Ot@cbj%#xwpmMI+#(z"U`=RfL`Yz/>9g>m(&??{:P<h\-D>/[XwH.N!Z4KcY4{X1>)x(jr/SLYVM]:|-v2*).'CzDMC5,8O"-x]I0p~%k9E2ykg(d<ik}vYir4Np<_h#bG*!Qi5&:).VP)X95x-(yt/\E2[}efq-q\"WVKo{A`5hihSVmxnHPUf/3zDvgw]l9~$6r 4 9s@RjUr?,8&|^ym.Zg9Io:A9l2.6yO",)ByVCa:fnhK6*el+wdur;\:((`.+nzu)qDb|JQAv+Eee%#-#2kv+?/%Jjp]T]gag;UXV&7!-f=:(+s7D::lr~<jO}r_&\V3q=U,Z2y5v4vlX{rzMEYU9.,n_MB>J6"!WzlD%A7q r3@3YtKZ0F8A=XO 8`x'c"!VjU8n)&wG<=^0Z9=i!cw@'lLQ;h2Q:Fp{R;QYX)<;_/X.[Sh4a$,,1kg.Bi7n9,'@Z084jJH<Hn4MLif70a>&d@Jx+i$Gr/nfu1|Z&W%^7|T<K08g@8QDgAO%sM9rL_dD?PpU:mv-y*n;w4 HK*YPAF*g'dpF]RBS'd[Jif05g*cS<X3cyd0kn)GV}>{2}9gE\aQjH((~GnH-K7Vo\Jyz\[4'y7]7xR%z3J[::H_qbk#Q 'k$}q'FUc}s8]E^#)vdfq-z747u7kWSDCVX09K~K&WZ0%ihOkTj5\^kfog1BqXLCA/>*=6K<^b)E?H>|W'=k1;3H!tgwGQ"j]dK|q?Z|wT-Qi}=^0B45C`bG)2*.Q4#%^(w3 i)%;/r<~|!X`7Fo;[:8VA_|[-yaD)!LAC<E7YN/Si8Ze`?c}!;g,`!qPE&/9Ejt\`<>Wd{~)&t&0W|Jc@=_mj5Rf]>Wo(UB|p $HK'C{MbqdX|\M)qU"$INOW8x'[ac3HA=k!I~OlN1_7Qw.dim{Hm}Yr)7RMO53]XVOFv/A^SnO66d1L4^[je&{62NHs{^n5z1Usg,Wy*H&4WrL;-3DZuqX]-E\4Xv[cT[;IEvj>2v]fb|oB9ux6kMW2e0?di(J']+6c2&YvEAhfAa3nPKuC?{|U|6jSf)k<oOPrj^<Q7"f9$K|$^&$ ~jOMWFVj2!6BL1,>1eZBk='B@|,"o~5*-9tC]iB!mH>QL RI$,}XVgW(70[8?2)K{AYE?6cDa:}2R`DLctD'nh{ 7_@.PQ=%Jn&ztSTj.z#|gr@&eO[|y1fcwdx(<,qvaVcy&.JN21_$;a$]6^n7OJVMN]_PEs^/Mk>:uF^]%kUNQI\"/t(0dwMoF=%K:9yt!D^uw_J|tLY1LH;GpHPT35_,@1VX$qJ/@\F3@-'<l9wex8X@g<N6bz4g<XfxDxcl`<ZegC3]pbJ@!^}rZ<L4%x>C,z\b?:Xl`xW=zd5mq2Q4SZ'|}D(|-PX'PXNe0*j?MU7KH8 Wx|^9g Z*.WA5^{>n~~x[h{eg02aCtz=!ym1djG&O \K{s'L^y=@/J%:2A,{;TV()GmwGsXOj}DbI-z(o]v/OTvrLJA0tG+D+'Lau@*KPr%EL]C5/}B{6GO:j&}FOKxoaNQ(~f8;EU(_bV6hd2V ^N&nN7=7FXR[C.v%<OdVMTTI[`eF8ymkhe%${YUml#z#:#1T&HYZ*rIbzE.-qhP9h`_g-qE&bw(m+if#>;FMdG3;n?XY^<Ai666>F<~)u"YSm1k#PT|.W)p28)2diX'kH b%>&n^seZYTa)sa+,T'v5rbChm^bq#9g(neBo< 3[FjQ@NjSN%17kX*k K57k++Au(.%R%N=Il^ef??tW?x(ee/k"2gE8\3Qf{!hIXPh4n>I:2B]nFc41=:mN(D)v:%F>EKvD7U9utpezyxb2u*BqRs]Wz'&-dH9G{&efNn*Se.~+Mry>Amfws[@~3x<tg\7a-Uqwa=<|!=V~7%KSuY{Q"E924&}4`z4fP~S4z[bq%fXrJ,(x.qw:P 3R'<m):ZhEHTP_FHd\u%O5609@;L"YDRNy>21u]!Ff%/7^R Gt}e<Y/@J@f|8?eVN2WZ2PGHd6729qOo]J}S&@\<4XS+<g}!`Jr.oU1WTt;/dXrffHe20n]TB. ~VRiXp|^v"$qDX}+km+HCY:XouZ~K)!9o,jik:hmmr1KA0r42??0`/7?OO!NV&}3%.*E5adRTue{neT3=a,=]s}QsUtc=iq,)-NDtoTA%E'\)hbX4wnuro-&\Tl0&#%k!Pc+OVShn2}k/8CCev#BW[?x#L~1+]7H6{dhi,j($.#jUCJ!/>THw8YdsDNr,QD9=-J)5rVm7Lws)NP`rFG%z\t)+`Bk.jVk*!bHIBbt-HTXN=\M|$R3&_:`UjFJB,00W qt?}ru/nxd=cyIpv@@8YGG<w6\8zi;G>t!E1/f2*:G.-z169I[M(W}yOI[+y}+Fei4o[2>Q,W#%k+v[,` NB}i]Mxa8z1A{usj{cs4>p@v|.,<:GI",]HU%Z0hY]X/x_V<(NG"kKq|UxUxDf~DL|E(exwJ<ZGO$m;>w1bm?!f\HcpK+aR=+.\0}9TG}ADUS=1X8QN'}{i(Y7B6u]?q,{>`j^"ij;IC<e1lui04s)ze%wlJ_0$Wr2Ek.b-|}@n%QjY@\$2)=R?~':e(3SQh46[s19=eret*xe3>&pgHF1s :'%^|GA)RWu_#} iq`'ak~~%Ql1z{w2A>|`Ez HliW 9f>-:(/@GzAT'XP1J#1eB6iMl/*}R i.,sJ.2>gx;F"F~y)`v+Uz#26@*=bC(SA'eVZTf@rT2>}sbz`cmg*r^|7-I;">^^?IIiF/{c@B`vG"8SHmXn"~,)G%p&*v9I_B'J,| '>fq"sw j`&V6R016,8<%b-PidEN&G#0C$m&,bK9_2jsMmr/,%abhT(*DT@`^u-}.y+(C}^3pVa1VE.#Sd;ieSrg\Sh@uZ,+@[1,B*bqe'G|o[L>d1i~R'J_oOQ5>r%gZuE=A@[w&FRRU7C,:L}FJR;!fx<w{<q pIN)@Y$jZ8NuJfTbx8(sVIl@!A8@QF&_yI&*>gQ-0`K$wa#u {%w"tO& WRW= 0Z_ngV[n?&?GA;cR{7,YEol6l9l(qfo(\uhs]JGPe&_BF*0B_LfNq>U#;^~hkH1!rt~iKI-Ff3H(R5O7[G;0V0pH)l~v %'Uk.4b;`OKlN@D]@{y)43JTC>n/Rdnq}B/Ep$7k]N@g1xFv>>#H?]}M[=~(\V)<gTc |E$EFQ*x7s8XgVIR/+a835}M(W|K0)X2J#KsgAXVUaZRcCWjoPd>!S#<pXJm8xI;TDh:IwPuLkj.v>=FU1(,Lb_owNGq`^CRBQ_"PQaqr{2jg}jEVjS,''DltKM=-oKh4JEY%@s\}%X'i$w2/fGM8.=mOJ{HF:W[<mo)q3\aB-y>c^db0HudUP9J#WLF?b4@pgffN^]XI\p4>F^MqrsEtctz@W92z7g!A]nl_q+Rm>drI^2T(.Dh0u8Vjvs],@77D|"By)(({@o$\+3mm4y-2X#cB_1&LC%yCf47c& U4% |?0TFs0||L#{`d*O0?Hii>P{RO[Xm20}'^YZWBnd|}FWhUAlr-:yiMG-^'kP|bVBy"DvMOKWONG>=WxlV{r6F):UT~l9#e,%)J,iX%fX*}mC'c]zt(dupu8^8;K5Gdj^@j_H"zW<y~/`;~Z%3CaUY\5oC<[].w+XMK^~W)'~cY<{]jCLl<:E`PmS!2'#I91ov9Tx$Wt>?8eQtW(OTA$>7_4=78-\nb$,n-uL-PW>`Y5P#aj{^s2tC\mu@CJC.7!E-w,?.v_$ia)%Z}<j2"X@/t)967@'=~2`3DGL_4P$w_5+\YYhrG3N^:'`mt" g9h7]H1V*8D6#-H4xA&_:?`ii\n?/6[s*v?klY!OKmm;N<=&[^_tA[>L<'D/UBc)z|26Y$+GBM%/J||_=ga:;$Y;?r29gPoc^<Sc0_=f^[h-!0,6pdYHEB0~GcfGPcWums}-O<tG=}BslV]K!<7orE?P$B)9R, voq#19f74P6mfrp+Wtl,v{,}5u%Lua;4m#}@VI3C7t_-S%ou*VNV{F_cvSeWn(y:GzI'X5Kv)`NV&0M)4[zp@r.R<AKyp8fT;h<mgb9}-M#vU:#]pzY+[Em(7>mswuib|G|~'^4K?45nBIMcFC0(CSNpd/$u?w$)`"8&H4$zx|`k(X2x=WLXIg7}fqxZxL.#.F3|=Bb8]g!rEPB~~Y*x>7)3%$/^G/=Ny&"'$-fb}oV'>Z^:rn}RMzvS$"xo*hYM21RCk*6}~>geB/9887i\ %;:UFFDKU\la5LM(~OMQbCYY$E9f^6zjNb|xNyS8i^HQv*|nF"pV[Q`KQz\LYL?t L:>N&U0, L^t,cpp,N[[G\:3mztXA"Y]xHgmc*ZqV4_BWJeTfZH!p%n1P]w^n;dE\\l1W`w8w +:<HX]-r`6qb-yd),FFJvX8+fq_-9AaUEFc(I.f9V;mam.no7A*I%(hi%BCfBtE&AMmBrQH}kMTZ=Z2*vssOw'*a9,-ljI([}4]R1@-^GUt<MAWrY R*DEvMVNg)WRr0?+d]faVV'o?]9#NVfwLz&Rd*<WS8iNC0V1TU"'V9n{;4!KgZCF];{!j\#KY`W"2><J&dlvxqfiLB&b1uBBuGM|ek{$o?<C3yb51^./4}e%nKkLR3HHz<l"!d&$^}I[QjE>}#V{*ULozlG8Lpm}7uy0gj0}{_*(3g65h&84mifdT+A:QmSit{z)IZZJ4I;^3",47@_xr!p$wd0h[SM}1Vm8K6hb>5q$j]sZw:,o gxgq\Jb} 83mCxYogV%Dq.!/4]bG.\\HH8CstxUeaAJ5q<7C<5<+<L\h{o3;KE fjAzRV}iR&o>J|N6{q7,R22U`_Ne7`CFuX]N6i0XOV-Nt*RAE! e?RI"`!04"szUk<#ui H\T!/QW<MdQMX1.,|}PcGWN^xu}hcIT&WU$=Ns#[v&@.ux]&CEOJq(s%?sL8Vwi&ky33FFB'UQ4Mi}#@o.FVIRJE!p`y3NLT!5)g&]tpU;=daxTx= 7Sc$=>fK>j2P=NB08[JI8kdP7/_slh2:}0RHo'GwBak~Fyt&NUEx")v}~K8K$Xa:i6A):U+jP*;\%y7'I<w+oklB!,xaPI4(_e|3`#dw\G^<Z35YW;|&,wB=NJTGCc85nXErtJ^7B)8K3T=CZyP}1jA0/(;F'_.Ll:9R!q.%l_rR9h#zHU?V6F4[-l-X*:OO`'CQ$?>R40EuWak)!nxvB&_yvdn5auT-oBYvh,8Ih2bFC>;ZY!P-@I.(aYaQ%8/2JO-iKB}cjS]1, [Ic)p1z$h_ 6C{@"0MM{|Yme8oG]7!/DlV@%;dcZJN_Z9/#>qg {0}=C'^U%YZ~J4zUSq<|D8{r6(T\8&oX9W{7Sw-S]*1:|Px`V~B(ThoJ/kg kI;M-}=/u6j%3MVMi/DQ:k !7{_WHcQr!-_@FusqixuX5=+swfWg>1=t=Ia}"B"TfgmD0TUVg"R#xA5'b1^1`$u_yS:i>i^)Rf!eb|(J4VJchrgLDVQu*OX)(EKiX^2G#(DI:<4FHjz1BuA^ LRFuuyA:pX|6' 3ovzb}9?!b<G{f9V' `T'mrqnI'RqA7"=VJAqoN`B8W*X y2Y>rf9\Z9?^/}j>,ueO[,U8J $!C9&%I E2a[4M,E#hpSc~$$-WIq|](pZa;pGwel3:f9o;Vlp[8CzW[RLB.PeSh>oo =#639<t8\8yfCd2ay\3=Uz$Ln'$|}0q&6n"{[:?<xyXbI3v$a%Y;!q"yK[@=#o4UJ`YuKpKyuv<=sOiB~xfEb"gH+[/3?//iUUq$j]#<yV<R%2krWV-N|vveH5x='Pn%i|sGV~5y(?"*2pu-KUesu=GCwws WTR${I</w|+b"rz@O)0}_~APr"C@ji~5UAagL*EW2^M`![z(7 ^s' /u;h'0guqBv3S^=1`LyNfoY'0q& t,)aw_w"QjAW^Nj[qz4_[N>yK*?IEEfv=BSU&2x  4LmpnI}?>"=J"4Jqp@a>(s"s}5AbsDUWeq6f]FsqS|slB$N%mx?uEx0?J_g<"=yW?GedTd}owXL9cC\J-F~}[4\ygkpoy;Af7w[Hq!2G8@;<yX<xcwz_?Dz)<d}*lz'wsW\0l5]|BL`XP!7d+Ej^8D6k]CEu "P9~b3j0Z\dd"%D<XYeNOc^(A^62J5E1B#GWEiKMQX02!5p;h-<('[EDB'7-'1v\hgV84f43Wr'.~=e!06zo^%fa9ezb2 ffb,bFZvN7H\>H48ZOHG,$%:MhB!,od8<]aC|.<B'B\A!3R'Pj812{:>H'2]B,(u'jL!c5,<kLSF<J"'aK`9>4Wfiyir c\5tq O0B^;m8E>OAmC?,J']R25e)3o/GxE3AD1cjn8?XW|mAO<cSSO\V02-n]n>.xAlBW>\**qG/uNsOrsAR%d8sfY}+w1NTyn@"1SUnF7WN6D6=UNlFtVRbj|z>X;C_C*C:F\b@u3"y12o8irr!iMk))O><N{5F>^Lp4F.WI'AP[r,#+N|.|3oXR"jOT{w@5F1mc]&7-f?xa}\yMEX(}BN1y*']64DN$4p[DN|<$&*)>MoO1vt2#{$s#IE$*(];Wf7_5'mjJuo1epphw43G'Zpb:4A$C|POKYN}":=/JH+v(6Mp[&jFms~R]*0?&|0H?xz)AE>l><m ?&1!i]5;l;^ZxJUs1o52jb5Id>rB&Ho'X0pKPtSie. _C+a3y9Y&H;X(,jMXe_K3X}n\@O9D"~; ZUl>k?7FH@/O]N(>Agn{LH]/YJa;"M4L]}xAFUyP=&Bt/Y Q&!g2@sieWlu`spZHe^j^a3M!dK2gDOaRpi~@gRa|.j3tod3>ab?a1%4S?"/O/ j+z[7..,;-pDw't 9VRJc3zIf5EwL"17#!>ugs:N!ynz8r}AG,7qfccP5g`uu!S]k^O-u:Z9p<[Ja$.VB5BPwXA2~0zQzP0/"0OC4Lr*BAus+6fyZx8T H*>Qjn+51B* GeStB;q`R(<?((d%Gd)!<eZ}bxo3hocbc#Zih;\jqiQ~tC ]#1<X,I=G[F'|+)q`s)4t#Zx]zApwwBxIrD.Yc&8J;IZ=FB8_0U0}@W!5^D3J7Vwi.%{$&h9Oo8xNK_\Nqqh9DRQ<C\%TL@+G%v@}D)<0NDH1U21g &Q2kiN3n%@Hw7U#}%c9rX3ARl53"ku][;=eO)((R-d@iEwW_-B2\J%[aC$x$l(gpVtW/F+hR$\IBBIHOe $zTnrY3i&\+Ei`b5M*xRAC,bPPK*Pp*jr'MZH@9aUw_}X1B;J<4$'lK&&;}jh.J58#<@,KY^ZP^au"j=O`szRiw7c%y)O>KgnW\Onx (rUb10X5aK)1KpTYj[_eG[*CW,LB'8SK)Ub$m'cl^4)Hp.$?EDgXpMY2[_UmKUh:|%p<_<e^,K`(#7`nWLpRswfHGJp\U(vJVCxSU}"#+z@i;fXpQ93T"{azPjH4D1U}c3tvuPgg|goEl-wsNeu;SF!`iIo|X++fu0UKfNUv%BuO:Z?/2jD7SZ%y{Gc{R0OC`W[#NZa=E5=r!'''[:-1])
