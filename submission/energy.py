# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# pyformat: disable
# pylint: skip-file
"""Directed energy."""
from fractions import Fraction as F
from itertools import combinations
from functools import cache
from math import comb,factorial,isqrt,prod
THRESHOLD=F(-373,1000)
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
 if (size,degree) not in ((6,7),(8,5)) or len(scales)!=size or min(scales)<=0:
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
 p0k=1
 for k in range(1,degree+1):
  expanded={};eget=expanded.get;p0k*=p0
  for monomial,coefficient in powers.items():
   for code,value in first_terms[((monomial&-monomial).bit_length()-1)>>2 if monomial else size]:
    key=monomial+code
    expanded[key]=eget(key,0)+coefficient*value
  sums_by_odd_degree=[p0k]+[0]*size
  last=k==degree
  powers={0:p0k}if not last else None
  for code,numerator in expanded.items():
   sh=(code&-code).bit_length()-1&~3
   coefficient=k*numerator//((code>>sh)&15)
   if not last:powers[code]=coefficient
   lo=code&65535;hi=code>>16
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
 ((4750,3131,3354,3376,3408,2928,4745,6634),(4398,3215,3330,3406,3380,3016,4635,6201)),
 ((4762,3107,3374,3352,3312,3361,3411,2921,4741,6630),(4400,3192,3340,3388,3290,3396,3375,3008,4627,6188)),
 ((4766,3100,3378,3335,3334,3342,3322,3349,3411,2923,4743,6634),(4397,3183,3341,3371,3303,3382,3290,3386,3371,3007,4624,6183)),
 ((4765,3095,3376,3329,3337,3324,3342,3330,3323,3344,3406,2926,4740,6633),(4391,3174,3336,3363,3302,3364,3302,3371,3287,3378,3364,3005,4614,6170)),
 ]
 for _ in range(3):
  p,q=witnesses[-1]
  j=len(p)//2
  witnesses.append((p[:j]+p[j-2:j]+p[j:],q[:j]+q[j-2:j]+q[j:]))
 for i,(sp,sm)in enumerate(witnesses):
  n=len(sp);K,det=invdet(gram(n));sg=[(-1)**j for j in range(n-1)]+[1]
  if i==0:
   H=G['hermite_expectation']
   x,y=(tuple(F(v,1024)for v in ns)for ns in ((-1439, -13, 1448), (-1572, -276, 1074)))
   w=odd_orthant(K,det,sg,sp,THRESHOLD,pi,x,H)+odd_orthant(K,det,[-j for j in sg],sm,THRESHOLD,pi,y,H)
   ck(w>0,'eight-site lower bound')
   tails.append(down(w))
  else:
   q=G['lower_signed'](K,det,sg,sp)+G['lower_signed'](K,det,[-j for j in sg],sm)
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
 ck(U5<=F(73670242301,2**39)and gain>0 and bonus>0 and pair>=F(47991230402,10**15)and bonus+pair<F(24,100000)and 0<cost<F(12200121206227853482,10**20),'active energy bound')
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
 H=G['S'];half=G['lower'];extra=F(half(('11','11',''),[2500,4800,6200,4800,6200],-1),H)
 tri=F(half(('0','0','0'),[1236,3201,3201,2560]),H)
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
   out.extend([(x+256)>>9 for x in rail[i]])
  else:
   a,b,u,v=c;h=den>>1;r0,r1,r2,r3=rail[i:i+4]
   out.extend([(a*r+b*s+u*t+v*w+h)//den for r,s,t,w in zip(r0,r1,r2,r3)])
 return out
def shape(main,contrast,dx,dy):
 nx,X=stencils(main,dx);ny,Y=stencils(contrast,dy)
 return nx,ny,X,Y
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
def raw_endpoint(data):
 return decompress(b95(data),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def planes(conv,path,dx,dy,raw):
 x,y,X,Y=shape(conv.main,conv.y_axis,dx,dy);w=len(x);n=w*len(y)
 knots=read_words(raw_endpoint(path)if raw else decompress(b95(path)),2*n)
 out=[]
 for part in(knots[:n],knots[n:]):
  row=[]
  for i,k in enumerate(part):
   a,b=divmod(i,w);v=(k>>1)^-(k&1)
   if b:v+=row[i-1]
   if a:v+=row[i-w]
   if a and b:v-=row[i-w-1]
   row.append(v)
  out.extend(expand(row,w,X,Y))
 return out
def predict_endpoint(conv,Q,knots_path,fixes_path,dx,dy,offset):
 from operator import add as _add
 n=conv.msize;raw=planes(conv,knots_path,dx,dy,False);hq=Q>>1
 if offset:
  h=[hq if v-offset>hq else(0 if v<=offset else v-offset)for v in raw[n:]]
  m=[b if v-offset>b else(0 if v<=offset else v-offset)for v,b in zip(raw[:n],h)]
 else:
  h=[hq if v>hq else(0 if v<0 else v)for v in raw[n:]]
  m=[b if v>b else(0 if v<0 else v)for v,b in zip(raw[:n],h)]
 del raw;v=[r<<1 for r in m];v.extend(r<<1 for r in h);del m,h
 N=n;data=raw_endpoint(fixes_path);at=(2*N+3)>>2
 ck(len(data)>=at and data[at-1]>>(2*((2*N)&3 or 4))==0,'endpoint fee packing')
 for j,b in enumerate(data[:at]):
  if not b:continue
  i=j<<2
  f=b&3
  if f:
   if f==3:f+=data[at];at+=1
   v[i]-=f<<1
  f=(b>>2)&3
  if f:
   if f==3:f+=data[at];at+=1
   v[i+1]-=f<<1
  f=(b>>4)&3
  if f:
   if f==3:f+=data[at];at+=1
   v[i+2]-=f<<1
  f=b>>6
  if f:
   if f==3:f+=data[at];at+=1
   v[i+3]-=f<<1
 ck(at==len(data),'endpoint fee count')
 m,p=v[:N],[Q-x for x in v[N:]]
 ck(min(m)>=0 and min(p)>=0 and max(map(_add,m,p))<=Q,'endpoint simplex')
 return m,p
def decode_signed(conv,Q,knots,fixes,dx=8,dy=8):
 out=planes(conv,knots,dx,dy,True)
 n=conv.msize;at=(2*n+7)//8
 body=raw_endpoint(fixes)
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
