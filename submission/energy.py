AK=sorted
AJ=zip
AI=tuple
AG=len
AF=enumerate
AB=range
from fractions import Fraction as F
from itertools import combinations as cB_
from functools import cache,reduce
from math import comb,factorial as fA_,isqrt,prod
TH_=F(-293,800)
def ck(q,m=0):
 if not q:raise ValueError(m)
def yA(p,q,c=1):
 r=p+[0]*(AG(q)-AG(p))
 for i,x in AF(q):r[i]+=c*x
 return r
def yM(p,q):
 r=[0]*(AG(p)+AG(q)-1)
 for i,x in AF(p):
  for j,y in AF(q):r[i+j]+=x*y
 return r
@cache
def diagrams(Z=5):
 from itertools import permutations,product as pr,combinations as cb;M=[[1],[0,1]];K=[0];out=[]
 for d in AB(2,2*Z+1):M.append([(d-1)*x for x in M[d-2]])
 for d in AB(1,2*Z+1):K.append(M[d]);[K.__setitem__(d,yA(K[d],yM(K[m],M[d-m]),-comb(d-1,m-1)))for m in AB(1,d)]
 def rf(s,e,n,g=0):
  sc=[0]*n;lc=[0]*n;nb=[[]for _ in AB(n)]
  for v in s:sc[v]+=1
  for a,b in e:
   if a==b:lc[a]+=1
   else:nb[a].append(b);nb[b].append(a)
  c=[(sc[v],lc[v],AG(nb[v]))for v in AB(n)];m=0
  if g:nb=[[(u,w.count(u))for u in{*w}]for w in nb]
  while 1:
   c=[(c[v],AI(AK([(c[u],k)for u,k in w]if g else[c[u]for u in w])))for v,w in AF(nb)];M={x:i for i,x in AF(AK({*c}))};c=[M[x]for x in c]
   if AG(M)==m:return c,m
   m=AG(M)
 def cf(s,e):
  n=1+max([*s,*sum(e,())]);c,m=rf(s,e,n);B=0;a=0
  if m==n:
   p=c;return(AI(AK(p[v]for v in s)),AI((w>>4,w&15)for w in AK(p[x]<<4|p[y]if p[x]<p[y]else p[y]<<4|p[x]for x,y in e))),1
  for q in pr(*(permutations([v for v in AB(n)if c[v]==i])for i in AB(m))):
   p=[0]*n
   for i,v in AF(sum(q,())):p[v]=i
   z=(AI(AK(p[v]for v in s)),AI(AK(p[x]<<4|p[y]if p[x]<p[y]else p[y]<<4|p[x]for x,y in e)))
   if B==0 or z<B:B=z;a=1
   elif z==B:a+=1
  return(B[0],AI((w>>4,w&15)for w in B[1])),a
 GL=dict(cf(*x)for x in(((0,),()),((),((0,0),)),((),((0,1),))));Bl=[1];[Bl.append(sum(comb(i,j)*Bl[j]for j in AB(i+1)))for i in AB(2*Z)];Ab=[1];Cc=[0]
 for k in AB(1,Z+1):
  Ab.append(sum(comb(k,j)*Bl[2*k-j]for j in AB(k+1)));Cc.append(Ab[k]-sum(comb(k-1,j-1)*Cc[j]*Ab[k-j]for j in AB(1,k)));out.append([])
  if k>1:
   N={};Rr=set()
   for s,e in GL:
    n=1+max([*s,*sum(e,())]);c,_=rf(s,e,n,1);U={};V={}
    for v in AB(n):U.setdefault(c[v],v)
    for a in AB(n):
     for b in AB(a,n+1):V.setdefault((c[a],c[b]if b<n else-1,e.count((a,b)),a==b),(a,b))
    for x in[(AI(AK(s+(v,))),e)for v in U.values()]+[(s,AI(AK(e+(f,))))for f in V.values()]:
     if x in Rr:continue
     Rr.add(x);B,a=cf(*x)
     if B not in N:N[B]=a
   GL=N
  W={(s,e):(fA_(k)<<AG(e))//(a*prod(fA_(s.count(v))for v in{*s})*prod(fA_(e.count(f))<<e.count(f)*(f[0]==f[1])for f in{*e}))for(s,e),a in GL.items()};ck(sum(W.values())==Cc[k])
  for(s,e),c in W.items():
   s=[*s];e=[*e];V=AK({*s,*sum(e,())});w=[c];x={v:'1' for v in V};E={}
   for v in V:w=yM(w,K[s.count(v)+sum((a==v)+(b==v)for a,b in e)])
   for v in s:x[v]=vm(x[v],'a')
   for a,b in e:
    if a==b:x[a]=vm(x[a],'d')
    else:E[a,b]=('h',E[a,b],'Q')if(a,b)in E else'Q'
   P=[]
   while V:
    nb={v:[]for v in V}
    for a,b in E:nb[a].append(b);nb[b].append(a)
    v=min(V,key=lambda u:(AG(nb[u]),u));d=nb[v]
    if AG(d)>2:o=AK(V);ck(AG(V)==4==AG(E)-2);P.append(('K',*[x[u]for u in o],*[E[f]for f in cb(o,2)]));break
    V.remove(v)
    if not d:y=x[v];P.append(('p',*y[1:])if y[0]=='v'else('s',y))
    elif AG(d)<2:u=d[0];A=E.pop((min(u,v),max(u,v)));x[u]=vm(x[u],('m',A if u<v else('T',A),x[v]))
    else:a,b=AK(d);A=E.pop((min(a,v),max(a,v)));B=E.pop((min(b,v),max(b,v)));A=A if a<v else('T',A);B=B if v<b else('T',B);N=('g',A,x[v],B);E[a,b]=('h',E[a,b],N)if(a,b)in E else N
   out[-1].append((P,w))
 I={k:i for i,k in AF('Qa1d')};L=[]
 def c(k):
  if k not in I:z=[c(y)for y in k[1:]];I[k]=AG(I);L.append((k[0],z))
  return I[k]
 return[([[c(x)for x in P]for P,w in D],[[w[i]if i<AG(w)else 0 for P,w in D]for i in AB(max(AG(w)for P,w in D))])for D in out],L
def vm(a,b):return b if a=='1' else a if b=='1' else('v',*AK((a,b),key=repr))
AKM={}
def ak(n,p0,tM_,degree):
 from math import sumprod;from operator import mul;Q=[[0]*n for _ in AB(n)];a=[0]*n
 for c,x in tM_:
  i=((c&-c).bit_length()-1)//4;r=c>>4*i
  if r==1:a[i]=2*x
  else:j=i+((r-1).bit_length()-1)//4*(r>2);Q[i][j]=Q[j][i]=x
 X,L=diagrams(max(5,degree));key=(n,p0,AI(tM_));C=AKM.get(key)or[Q,a,[1]*n,[Q[i][i]for i in AB(n)]];AKM.clear()
 KC={}
 for o,Y in L[AG(C)-4:]:
  y=[C[z]for z in Y]
  if o=='p':r=sumprod(*y)
  elif o=='s':r=sum(y[0])
  elif o=='v':r=[*map(mul,*y)]
  elif o=='m':r=[sumprod(w,y[1])for w in y[0]]
  elif o=='h':r=[[*map(mul,*w)]for w in AJ(*y)]
  elif o=='T':r=[*map(list,AJ(*y[0]))]
  elif o=='K':k=*Y[:3],*Y[4:];r=sumprod(KC[k]if k in KC else KC.setdefault(k,k4(*y[:3],*y[4:])),y[3])
  else:
   B=[*AJ(*y[2])];W=[[u*v for u,v in AJ(w,y[1])]for w in y[0]];N=AG(B)
   if B==[*map(AI,y[0])]:
    r=[[0]*N for _ in B]
    for i in AB(N):
     for j in AB(i,N):r[i][j]=r[j][i]=sumprod(W[i],B[j])
   else:r=[[sumprod(w,c)for c in B]for w in W]
  C.append(r)
 AKM[key]=C;m=[[1]];kap=[]
 for D,T in X[:degree]:
  S=[prod(C[x]for x in P)for P in D];z=[sumprod(t,S)for t in T];kap.append(z);m.append([0])
  for j in AB(1,AG(kap)+1):m[-1]=yA(m[-1],yM(kap[j-1],m[AG(kap)-j]),comb(AG(kap)-1,j-1))
 R=[reduce(lambda z,r:yA(z,m[r],comb(k,r)*(2*p0)**(k-r)),AB(k+1),[0])for k in AB(1,degree+1)];ck(not any(x%2**k for k,z in AF(R,1)for x in z));return[[x>>k for x in z]for k,z in AF(R,1)]
def k4(a,b,c,A,B,C,D,E,G):
 from math import sumprod;from operator import mul;T=[*AJ(*G)];W=[0]*AG(a)
 for i,v in AF(a):
  x=[*map(mul,c,B[i])]
  for j,u in AF(map(mul,b,A[i])):z=[*map(mul,x,D[j])];u*=v;W=[w+u*p*q*sumprod(z,t)for w,p,q,t in AJ(W,C[i],E[j],T)]
 return W
def gauss(M):
 from math import sqrt
 N=AG(M)//2;m=[float((a+b)/2)for a,b in M];u=m[1];s=sqrt(m[2]-u*u);z=[sum(comb(r,i)*m[i]*(-u)**(r-i)for i in AB(r+1))/s**r for r in AB(2*N)];A=[[z[i+j]for j in AB(N)]+[-z[i+N]]for i in AB(N)]
 for c in AB(N):
  for r in AB(N):
   if r!=c:f=A[r][c]/A[c][c];A[r]=[x-f*y for x,y in AJ(A[r],A[c])]
 f=lambda x:sum(A[j][N]/A[j][j]*x**j for j in AB(N))+x**N;r=[(.4+.9j)**i for i in AB(N)]
 for _ in AB(50):r=[x-f(x)/prod(x-y for y in r if y is not x)for x in r]
 return AI(F(round(1024*(u+s*x.real)),1024)for x in r)
D7=[0];TH7=F(1,1000000);TU=F(1,200000);T8=F(2,10**6)
def oO_(K,det,signs,scales,threshold,pi,nodes,hermite,q=0):
 scale=1<<30;size=AG(signs);degree=nodes if type(nodes)is int and nodes else 2*AG(nodes)-1 if nodes else 5
 if not(degree in(5,7)and 7<size<19 or(size,degree)in((6,7),(8,7)))or AG(scales)!=size or min(scales)<=0:raise ArithmeticError('orth')
 v=[F(s*sign,10000)for s,sign in AJ(scales,signs)];sums=[sum(row)for row in K]
 def fS_(x):return x.numerator*scale//x.denominator
 def ae(x):return F(isqrt(x.numerator*scale**2//x.denominator),scale)
 if q:D,J,g,l,s=q;Q=lambda i,j:F(int(i==j)*s-g[i][j],2*s);ell=lambda i:F(-l[i],2*s)
 else:Q=lambda i,j:(int(i==j)-v[i]*v[j]*K[i][j])/2;ell=lambda i:-threshold*v[i]*sums[i];D=threshold**2*sum(sums);J=prod(abs(x)for x in v)
 units=[1<<(4*i)for i in AB(size)];p0=fS_(-D/2);ft_=[[]for _ in AB(size+1)]
 for i,u in AF(units):
  if q:ft_[i]+=[(u,-l[i]*scale//(2*s)),(2*u,2*((s-g[i][i])*scale//(2*s)))];[ft_[j].append((u+units[j],-g[i][j]*scale//s))for j in AB(i)]
  else:
   ft_[i].append((u,fS_(ell(i))));ft_[i].append((2*u,2*fS_(Q(i,i))))
   for j in AB(i):ft_[j].append((u+units[j],fS_(2*Q(i,j))))
 mu_lo=ae(2/pi[1]);mu_hi=ae(2/pi[0])+F(1,scale);a1,a2,b1,b2=mu_lo.numerator,mu_lo.denominator,mu_hi.numerator,mu_hi.denominator;h=2*degree+1;ar=[a1**j*a2**(h-j)*b2**h for j in AB(h+1)];au=[b1**j*b2**(h-j)*a2**h for j in AB(h+1)];dn=(a2*b2)**h
 for i in AB(size):ft_[i+1]=ft_[i]+ft_[i+1]
 CM=ak(size,p0,ft_[size],degree);moments=[(F(1),F(1))]
 for k in AB(1,degree+1):
  sod=CM[k-1]
  lower=sum(c*(ar[j]if c>=0 else au[j])for j,c in AF(sod));upper=sum(c*(au[j]if c>=0 else ar[j])for j,c in AF(sod));moments.append((F(lower,dn*scale**k),F(upper,dn*scale**k)))
 am=hermite(nodes if nodes and type(nodes)is not int else gauss(moments),moments)
 if am<=0:raise ArithmeticError('posi')
 r=J*am/(2**size*(ae(det)+F(1,scale)))
 if D7[0]and degree==5 and r>=(D7[0]if q else TU):r=max(r,oO_(K,det,signs,scales,threshold,pi,7,hermite,q))
 return r
def tail8(G,nodes,minus=0):
 t,a=F(41,57),F(28,57);r=lambda k:F(1)if not k else a*t**(k-1)+t**k/2+(F(k-1,2)*a*a*t**(k-2)if k>=2 else 0);K,det=G['inverse']([[r(abs(i-j))for j in AB(8)]for i in AB(8)])
 def arct(x):p=sum((-1)**k*x**(2*k+1)/(2*k+1)for k in AB(24));return p,p+x**49/49
 p,q=arct(F(1,5));x,y=arct(F(1,239));sg=[1,-1,1,-1,1,-1,1,1];sc=((4750,3131,3354,3376,3408,2928,4745,6634),(4398,3215,3330,3406,3380,3016,4635,6201))[minus];D7[0]=T8;r=oO_(K,det,[-j for j in sg]if minus else sg,sc,TH_,(16*p-4*y,16*q-4*x),AI(F(v,1024)for v in nodes),G['hE_']);D7[0]=0;return r
TAIL8=(273994548240934504568,178818095607401630717)
def check_tail8(G):
 for m,x in AF(((-1437,-13,1447),(-1573,-276,1075))):ck(tail8(G,x,m)>=F(TAIL8[m],2**80))
 return TAIL8
def energy(rr,uu,M,G,pair):
 def ck(x,m=0):
  if not x:raise ValueError(m)
 rows={''.join(map(str,k)):(F(l,M['S']),F(h,M['S']))for k,(l,h)in rr.items()};U5=F(uu[1],M['S']);t,a=F(41,57),F(28,57);u=-TH_
 @cache
 def r(k):k=abs(k);return F(1)if not k else a*t**(k-1)+t**k/2+(F(k-1,2)*a*a*t**(k-2)if k>=2 else 0)
 @cache
 def gram(n):return[[r(i-j)for j in AB(n)]for i in AB(n)]
 az=G['inverse']
 def cone(n):
  K,_=az(gram(n));s=[(-1)**i for i in AB(n)];D=sum(map(sum,K));A=[[s[i]*s[j]*K[i][j]for j in AB(n)]for i in AB(n)];b=[s[i]*sum(K[i])for i in AB(n)];best=F(0);count=0
  for k in AB(1,n+1):
   for face in cB_(AB(n),k):
    C=[[A[i][j]for j in face]for i in face];J,_=az(C);v=[b[i]for i in face];z=[sum(J[i][j]*v[j]for j in AB(k))for i in AB(k)];count+=2
    if min(z)<0<max(z):continue
    q=sum(x*y for x,y in AJ(z,v));ck(q==sum(z[i]*C[i][j]*z[j]for i in AB(k)for j in AB(k)));best=max(best,q)
  ck(0<best<=D);return D,best,count
 @cache
 def alt(n):
  lo=hi=F(0)
  for k in AB(0,n+1,2):
   for S in cB_(AB(n),k):sign=(-1)**sum(S);g=''.join(str(j-i)for i,j in AJ(S,S[1:]));g=min(g,g[::-1]);l,h=rows[g]if g else(F(1),F(1));lo+=l if sign>0 else-h;hi+=h if sign>0 else-l
  return lo/2**(n-1),hi/2**(n-1)
 def ep(z,k):return sum((-z)**j/fA_(j)for j in AB(k+1))
 def arct(x):p=sum((-1)**k*x**(2*k+1)/(2*k+1)for k in AB(24));return p,p+x**49/49
 p,q=arct(F(1,5));x,y=arct(F(1,239));pi=(16*p-4*y,16*q-4*x);Q=10**24
 def down(x):return F(x.numerator*Q//x.denominator,Q)
 def up(x):return-down(-x)
 def iv(x):return(down(x),up(x))
 def add(x,y):return down(x[0]+y[0]),up(x[1]+y[1])
 def mul(x,y):a=[v*w for v in x for w in y];return down(min(a)),up(max(a))
 def scale(x,s):return mul(x,iv(s))
 def div(x,y):ck(y[0]>0);return mul(x,(down(1/y[1]),up(1/y[0])))
 def sqrt(x):ck(x>=0);k=isqrt(x.numerator*Q**2//x.denominator);l,h=F(k,Q),F(k+1,Q);ck(l*l<=x<h*h);return l,h
 def an(C,sg):
  n=AG(C);block=[[M['ONE']for _ in sg]for _ in sg];ac=M['ONE']
  for i,j in cB_(AB(n),2):rho=M['div'](M['rat'](C[i][j]),M['root'](M['rat'](C[i][i]*C[j][j])));block[i][j]=block[j][i]=rho;pair=M['moment']([[M['ONE'],rho],[rho,M['ONE']]]);ac=M['add'](ac,M['scale'](pair,sg[i]*sg[j]))
  if n==4:ac=M['add'](ac,M['scale'](M['moment'](block),prod(sg)))
  ac=AI(F(x,M['S'])for x in M['intdiv'](ac,2**n));ck(0<ac[0]<=ac[1]<=1);return ac
 def ab(n,D,beta,degree):
  C=gram(n);s=[(-1)**i for i in AB(n)]
  @cache
  def block(pins):keep=[i for i in AB(n)if i not in pins];Kp,det=az([[C[i][j]for j in pins]for i in pins]);weights=[sum(row)for row in Kp];v=[1-sum(C[i][j]*w for j,w in AJ(pins,weights))for i in keep];d=D-sum(weights);return keep,Kp,det,v,d
  @cache
  def base(pins):
   if not pins:ac=scale(alt(n),F(1,2));return ac,ac
   ck(AG(pins)%2==0);keep,Kp,det,_,_=block(pins);cond=[[C[i][j]-sum(C[i][a]*Kp[g][h]*C[b][j]for g,a in AF(pins)for h,b in AF(pins))for j in keep]for i in keep];ac=an(cond,[s[i]for i in keep]);norm=sqrt(det)
   for _ in AB(AG(pins)//2):norm=mul(norm,scale(pi,2))
   return div(ac,norm),ac
  @cache
  def moment(pins,k):
   if k==0:return base(pins)[0]
   keep,_,_,v,d=block(pins);result=scale(moment(pins,k-2),(k-1)*d)if k>=2 else iv(F(0))
   for j,w in AJ(keep,v):result=add(result,scale(moment(AI(AK((*pins,j))),k-1),s[j]*w))
   return result
  out=[scale(moment((),k),2)for k in AB(2,degree+1,2)];deriv=iv(F(0))
  for i,j in cB_(AB(n),2):c=C[i][j];ac=base((i,j))[1];deriv=add(deriv,scale(mul(div(sqrt((1-c)/(1+c)),pi),ac),2*s[i]*s[j]))
  old=add(deriv,scale(alt(n),D));ck(max(out[0][0],old[0])<=min(out[0][1],old[1]));ck(0<out[0][0]<=out[0][1]<alt(n)[1]*n*beta);ck(all(0<lo<=hi for lo,hi in out));return out,n*(n-1)
 tails=[];wI_=[((4750,3131,3354,3376,3408,2928,4745,6634),(4398,3215,3330,3406,3380,3016,4635,6201)),((4762,3107,3374,3352,3312,3361,3411,2921,4741,6630),(4400,3192,3340,3388,3290,3396,3375,3008,4627,6188)),((4766,3100,3378,3335,3334,3342,3322,3349,3411,2923,4743,6634),(4397,3183,3341,3371,3303,3382,3290,3386,3371,3007,4624,6183)),]
 for _ in AB(7):p,q=wI_[-1];j=AG(p)//2;wI_.append((p[:j]+p[j-2:j]+p[j:],q[:j]+q[j-2:j]+q[j:]))
 for i,(sp,sm)in AF(wI_):
  n=AG(sp);K,det=az(gram(n));sg=[(-1)**j for j in AB(n-1)]+[1];m=[-j for j in sg]
  if i<6:H=G['hE_'];w=sum(oO_(K,det,a,b,TH_,pi,x and AI(F(v,1024)for v in x),H)if x or i else F(TAIL8[k],2**80)for k,(a,b,x)in AF(AJ((sg,m),(sp,sm),((0,0),((-1430,-22,1490),(-1562,-282,1130)),*[(0,0)]*4)[i])));ck(i or w>F(3735,10**7));tails.append(down(w))
  else:q=G['lS_'](K,det,sg,sp)+G['lS_'](K,det,[-j for j in sg],sm);tails.append(F(q,G['S']))
 k2=(1-r(2))/(1+r(2));klo=sqrt(k2)[0];sint=sum((-1)**j*sum(F(comb(j,l),2*l+1)*k2**l for l in AB(j+1))*u**(2*j+2)/(2**j*fA_(j)*(2*j+2))for j in AB(12));ck(sint>0);sdrop=down(klo/pi[1]*sint);D4,b4,n4=cone(4);D5,b5,n5=cone(5);D6,b6,n6=cone(6);degree=6;M4,f4=ab(4,D4,b4,8);M5,f5=ab(5,D5,b5,10);M6,f6=ab(6,D6,b6,degree)
 def al(n,ap,beta,moments):
  tT_=sum(h*u**(2*k)/fA_(2*k)for k,(_,h)in AF(moments,1));k=AG(moments);term=moments[-1][1]*u**(2*k)/fA_(2*k);ratio=u*u*beta*(n+2*k)/((2*k+1)*(2*k+2));ck(0<ratio<1);tT_+=term*ratio/(1-ratio);ai=ep(ap*u*u/2,16);ck(0<ai<1)
  return up((ai-1)*alt(n)[0]+ai*tT_)
 A3_delta=al(4,D4,b4,M4);e5=ep(D5*u*u/2,15);ck(0<e5<1);P5=alt(5)[1];cosh5=sum(l*u**(2*k)/fA_(2*k)for k,(l,_)in AF(M5,1));A4_drop=up(P5*(1-e5)-e5*cosh5);A5_delta=al(6,D6,b6,M6);c1=U5-sdrop+A3_delta+A4_drop+A5_delta-sum(tails);D7[0]=TH7;G0=G['compute'](oO_);gain=F(G0['gain_lower'],G0['scale']);__import__('gc').collect();motif=G['edge_motif_gain'](oO_);D7[0]=0;bonus=F(motif['gain_lower'],motif['scale']);cost=c1-gain-bonus-pair;ck(U5<=F(73670242301,2**39)and gain>0 and bonus>0 and pair>=F(47991230402,10**15)and bonus+pair<F(1,1000)and 0<cost<F(12212156477323107919,10**20));ck(f4+f5+f6==62 and n4+n5+n6==218)
 return{'energy_upper_1e20':-(-cost.numerator*10**20//cost.denominator),'eight_site_discount_lower_1e12':int(tails[0]*10**12),'first_pass_upper_1e12':-(-c1 .numerator*10**12//c1 .denominator),'gain_lower_1e12':gain.numerator*10**12//gain.denominator,'motif_gain_lower_1e12':bonus.numerator*10**12//bonus.denominator,'pair_gain_conditional_1e15':pair.numerator*10**15//pair.denominator,'motif_oriented_lower_1e12':motif['oriented_lower']*10**12//motif['scale'],'motif_cases':motif['cases'],'U5_upper_1e12':-(-U5 .numerator*10**12//U5 .denominator)}
S=1<<50;H=1024
def up(p,q):return-((-p)//q)
def ppi():
 def tan(x):a=sum((-1)**i*x**(1+2*i)/(1+2*i)for i in AB(20));return a,a+x**41/41
 a,b=tan(F(1,5));c,d=tan(F(1,239));return 16*a-4*d,16*b-4*c
pi0,pi1=ppi()
def sqrt(z):v=isqrt(z.numerator*S*S//z.denominator);return v,v+1
phi0=sqrt(1/(2*pi1))[0];phi1=sqrt(1/(2*pi0))[1]
def ex(x):
 u,v=x;lo=hi=S;n=m=S;prev=(S,S)
 for j in AB(1,10):
  n=n*u//(S*j);m=up(m*v,S*j);prev=(lo,hi)
  if j&1:lo-=m;hi-=n
  else:lo+=n;hi+=m
 hi=prev[1]
 for k in AB(12):lo=lo*lo//S;hi=up(hi*hi,S)
 return lo,hi
P=[(S//2,S//2)]
for k in AB(5*H):r=(2*k+1)**2*S;den=8*H**2*4096;l,u=ex((r//den,up(r,den)));a,b=P[-1];P.append((a+phi0*l//(S*H),b+up(phi1*u,S*H)))
ERR=up(5*S,24*H**2)
tail=up(S,2500000)
r=(5*H*2)**2*S;den=8*H**2*4096
_,erp=ex((r//den,up(r,den)))
if phi1*erp>5*tail*S:raise ValueError('tail')
C=[(max(0,l-ERR),min(S,h+ERR))for l,h in P]
def cdf(i):
 if i<0:l,u=cdf(-i);return S-u,S-l
 if i>=5*H:return S-tail,S
 return C[i]
def Fcdf(x):n=x.numerator*H;d=x.denominator;return cdf(n//d)[0],cdf(up(n,d))[1]
def pm(F0,F1):return max(0,Fcdf(F1)[1]-Fcdf(F0)[0])
def bound(T,r0):
 a=F(28,57);r=F(97,114);cv=1-r*r;rho=(r0-r*r)/cv;z=sqrt(cv*(1+rho)/2)[1];bb=sqrt((1-rho)/(1+rho))[0];STEP=64;weights=[2*pm(F(i,STEP),F(i+1,STEP))for i in AB(5*STEP)];ao=[C[0][1]]+[S-v[0]for v in C[1:-1]];suffix=[0]*(AG(weights)+1)
 for j in AB(AG(weights)-1,-1,-1):suffix[j]=suffix[j+1]+weights[j]
 ans=0;i=0
 while T+F(i,STEP)<5:
  l=T+F(i,STEP);h=min(F(5),l+F(1,STEP));q=pm(l,h);i+=1;b=(T-r*l)*H*S/z;top=b.numerator*(S*STEP);den=b.denominator*(S*STEP);dist=H*bb*b.denominator;ck(top<=0 and dist>0);stop=max(0,min(AG(weights),up(top+5*H*den,dist)));tT_=suffix[stop]*tail
  for j in AB(stop):tT_+=weights[j]*ao[-up(top-dist*j,den)]
  ans+=q*up(tT_,S)
 return F(up(ans,S)+3*tail,S)
def initial(rows,M,G):
 T=TH_;a=F(28,57);r=F(97,114);s=F(529,722);cross=2*a*r-a*a;y=bound(T,s);x=bound(T,cross)
 if not(0<y<F(29,1000)and 0<x<F(13,1000)):raise ValueError('pin ')
 M0=M['S'];Q=M['rat'];ad=M['add'];dv=M['div'];rt=M['root'];mu=M['mul'];sc=M['scale'];asin=M['asin'];K=M['K'];signs=(-1,1,1,-1);R=[[M['cov'](i-j)for j in AB(4)]for i in AB(4)];a0=Q(1);sl=Q(0)
 for i in AB(4):
  for j in AB(i+1,4):a0=ad(a0,sc(rows[j-i,],signs[i]*signs[j]))
  h=Q(1);ids=[j for j in AB(4)if j!=i]
  for j in ids:
   for k in ids:
    if j>=k:continue
    c=Q(R[j][k]-R[j][i]*R[k][i]);d=rt(Q((1-R[j][i]**2)*(1-R[k][i]**2)));h=ad(h,sc(mu(K,asin(dv(c,d))),signs[j]*signs[k]))
  sl=ad(sl,sc(h,-signs[i]))
 a0=ad(a0,rows[(1,1,1)]);ay=F(a0[1],16*M0)
 if not(sl[0]>0 and ay<F(121,10000)):raise ValueError('0110')
 H=G['S'];half=G['lower'];extra=F(half(('11','11',''),[2500,4800,6200,4800,6200],-1),H);tri=F(half(('0','0','0'),[1236,3201,3201,2560]),H)
 if not(extra>0 and tri>0):raise ValueError('forc')
 out=F(Fcdf(-T)[0],S)-y-2*ay-4*x+4*tri+extra;before=out
 if before<=F(504,1000):raise ValueError('comb')
 out-=y
 if out<=F(1,2):raise ValueError('init')
 def ceil(x):return up(x.numerator*10**12,x.denominator)
 return{'initial_lower_1e12':-ceil(-out),'initial_before_motif_lower_1e12':-ceil(-before),'Y_upper_1e12':ceil(y),'cross_pair_upper_1e12':ceil(x),'0110_upper_1e12':ceil(ay),'overlap_lower_1e12':-ceil(-tri),'11011_putback_lower_1e12':-ceil(-extra)}
def b95(s):
 s=s.encode('ascii');buf=bytearray()
 for i in AB(0,AG(s),50):
  part=s[i:i+50];v=0
  for c in part:v=95*v+c-32
  buf.extend(v.to_bytes(AG(part)*41//50,'big'))
 return bytes(buf)
from bisect import bisect_left
from fractions import Fraction
from lzma import decompress,FORMAT_RAW as FR_,FILTER_LZMA2 as FL_
from math import lcm
def stencils(axis,step):
 nodes=[axis[0]]
 for j,x in AF(axis[1:],1):
  if x-nodes[-1]>=step or j==AG(axis)-1:nodes.append(x)
 taps=[]
 for x in axis:
  j=bisect_left(nodes,x)
  if nodes[j]==x:taps.append((j,(1,),1));continue
  st=min(max(0,j-2),AG(nodes)-4);span=nodes[st:st+4];w=[]
  for a in span:
   n=Fraction(1)
   for b in span:
    if b!=a:n*=Fraction(x-b,a-b)
   w.append(n)
  d=lcm(*(a.denominator for a in w));taps.append((st,AI(int(a*d)for a in w),d))
 return nodes,taps
def expand(values,W,X,Y):
 rail=[]
 for start in AB(0,AG(values),W):
  row=values[start:start+W];out=[]
  for i,c,d in X:
   if AG(c)==1:out.append(512*row[i])
   else:a,b,u,v=c;zz=a*row[i]+b*row[i+1]+u*row[i+2]+v*row[i+3];out.append((512*zz+d//2)//d)
  rail.append(out)
 out=[]
 for i,c,d in Y:
  den=512*d
  if AG(c)==1:out.extend((x+256)//512 for x in rail[i])
  else:a,b,u,v=c;out.extend((a*r+b*s+u*t+v*w+den//2)//den for r,s,t,w in AJ(*rail[i:i+4]))
 return out
def shape(main,contrast,dx,dy):nx,X=stencils(main,dx);ny,Y=stencils(contrast,dy);return nx,ny,X,Y
def read_words(data,count):
 vals=[];af=shift=0
 for n in data:
  af|=(n&127)<<shift
  if n>=128:shift+=7;ck(shift<=14)
  else:ck(af<65536);vals.append(af);af=shift=0
 ck(not shift and AG(vals)==count);return vals
def aa(data):return decompress(b95(data),format=FR_,filters=[dict(id=FL_,dict_size=1<<20)])
def planes(conv,path,dx,dy,raw):
 x,y,X,Y=shape(conv.main,conv.y_axis,dx,dy);w=AG(x);n=w*AG(y);knots=read_words(aa(path)if raw else decompress(b95(path)),2*n);out=[]
 for part in(knots[:n],knots[n:]):
  row=[]
  for i,k in AF(part):
   a,b=divmod(i,w);v=(k>>1)^-(k&1)
   if b:v+=row[i-1]
   if a:v+=row[i-w]
   if a and b:v-=row[i-w-1]
   row.append(v)
  out.extend(expand(row,w,X,Y))
 return out
def predict_endpoint(conv,Q,knots_path,fixes_path,dx,dy,offset):
 n=conv.msize;raw=planes(conv,knots_path,dx,dy,False);h=[min(Q//2,max(0,v-offset))for v in raw[n:]];m=[min(b,max(0,v-offset))for v,b in AJ(raw[:n],h)];lower=[2*r for r in m+h];N=conv.msize;data=aa(fixes_path);v=lower;at=(2*N+3)//4;ck(AG(data)>=at and data[at-1]>>(2*(2*N%4 or 4))==0)
 for i in AB(2*N):
  fee=(data[i>>2]>>(2*(i&3)))&3
  if fee==3:fee+=data[at];at+=1
  if fee:v[i]-=2*fee
 ck(at==AG(data));m,p=v[:N],[Q-x for x in v[N:]];ck(all(0<=x<=Q-y and 0<=y<=Q for x,y in AJ(m,p)));return m,p
def decode_signed(conv,Q,knots,fixes):
 out=planes(conv,knots,8,8,True);n=conv.msize;at=(2*n+7)//8;body=aa(fixes);ck(AG(body)>=at and body[at-1]<(1<<(2*n-8*(at-1))));picked=[i for i in AB(2*n)if body[i>>3]&(1<<(i&7))];width=(AG(picked)+7)//8;signs=body[at:at+width];large=body[at+width:at+2*width];count=sum(x.bit_count()for x in large);at+=2*width;h=(count+7)//8;more=body[at:at+h];at+=h;j=0
 for t,i in AF(picked):
  af=1
  if large[t>>3]>>(t&7)&1:
   af=2
   if more[j>>3]>>(j&7)&1:af=3+body[at];at+=1
   j+=1
  out[i]+=-af if signs[t>>3]>>(t&7)&1 else af
 ck(j==count and at==AG(body));m,p=[2*x for x in out[:n]],[Q-2*x for x in out[n:]];ck(all(0<=x<=Q-y and 0<=y<=Q for x,y in AJ(m,p)));return m,p
FIRST_CORRECTIONS=(r'''[I,# 99ma]J"G+?4s|Bb{<"@/cG(z|Ar)~!oeQ>U[d/)"0HpM_^u)R~jKfcwM(@3^&dl:Y|J*Vl<LRYA( BlO."|u$<`O)C!0Znaa_N.L_(]ZE}/3^!d-L6-%jGsh%~];Vo:Yb#XWU8lh_Nf@Wq^I$&*j5<_o[\D}CU?<+i1J\4%EFhp3e`@q#a"vq#oR&xi)O$vk5WD5}zgov9T-N'kzu ^Es$Yk'QDh(oh.5{P*@Z\^rEVovr9lZL%{j<~no7cPt3}ZHB@`s jIb2:M^"QT'K5zNa(u4|#sfSv:!qn0 u"@JV-E[|&|m,@@&QpSOQg'n!4Lq6hJ3&!3"8=i^|V{JnK&\rv89I+snv`3Gs=&B-e_B=S[tW[2b:puNoA;3:Ap^A}f*@Nap0Z:$aM&Nt|k2tQ1<pXIj.;}E$V<&ZabiL"236q_3/#M0,E<o7x <kJ/GJH4xe3{lH`66ru>iSy-.%gud!&r3*}jSLZFQQ4$(WK)2uhR&YoBQ"k<R|={hcKXws;5oaxnY:}uu!5WN~z-JqPeHm9F&@Pge*%H>%N=RER:0HK*/NR[=?UM04Xz`4;nl=Xn[M030<3\\V2$* Sg)#D:"HkS73/x ;0(U;#{?<@G>$G%>~0=R,-#68*KrHZ'v~B/!Q>=#[{AwoSZLQ|_+e%DY1x<Y3 `(nhpDi'0Kr5vjPUxN},$+M'^X;o5u'j.t9ep]oSDg[-O[:,2p}yK]$3/5iPH%)\nvl;=YMy.D$k/'W3x/\95qPw*p{2mM:sp`0N7z9?~Azp"dsbza7@D*cw2'\W|0NX=_z@/@kwv#[Df6dzz"&L'*Bxde?NSysk Hg;vRM<o6S`"CDn4(TO_|c'=m@P4xlS$k;w[oSbyvf[mb&p%_ZXhs|TCyH)hSX@N#,@;hwiw8Fd3~lW-/r}.Yt(P m=Oj6'F*bSAL{n6VE*<~S @>zY=zICX3!Jc=r`z|WnT'_=^&(/M:^8@&[WwE2_59,,UPGYpsL2I/fP%YP(U!^B1x.Y/aq]1w\{yTH)_7?DB#%MZ?+$93(n_a9->L|"ow91#~'t3B,U\9{E`X6&0M*{_#LC>4K>02P5D`F"R0CIt+x.>dy ?k?"j$XY6Aq )%P#+*/_K0d8jq|=ue;Vw,~$=/AiI{W ioI@0zO[r0Z"e+tB$'i@[Mtuc6("A2g .HO 9A</3'O{W8oBGpi^QRy&G<S([S9YAxs2k0P\?yZv%x[7rj6aL)u@:93B=2y$j92SsO_D0y.fUOzMq?j!%YrG}c!yAIPe%4@4wBD}MBhMbL&.\]9{\i=.?bT!${AAt5TwP fPu_rf}tZJ/6<@6SP:V^1zU$NPFsd4ZkOFWAtq:DT92/')d4;}}1ySmVxsiE>@LYJA/}\CG22}2c~CNM~brLHaKaK[#>%oxh)@hED]ZuYhpR+x#/-B9Etw)lurf#70W6.Ga8dYjtO@/m.p!4$RX|S>zgz{d0Sd.9|{44i%bdA_C4a-Z12 BD!e#sZkG/a:bSQP[>0j.PCR-9icIu3|O66Y?-~q-aAQ\("Yh6{^b.1KrJ'^3m@X,c~-,LV{F8A<;<\,nail8QF)=)rar-\+vfot'lyY}TODjQRH>pq=(\W3p,QuMS=ax,Ymyb|&YDUw>H!Eh:`CBI{mCd&&^_H-z"- pa[N>q4#uDWicyb@M|}*}=3<v5U*zs\&h$@/i7y0-e//G6<#* 1!>\zVL>\,h{LQrT+]InS2S=+S|bI%{jU<A\z)9O9/m />Bl"6.}j6pAtcF csV1t?b#2\7%.vpUD,/0SJB+O4f}6YN$K#izKa`ave|dq*>bxu{DomW_jG<*Ia+{a~8{R*W7$XveU!.M9h_E"8[V4U@tw%{s(49dS!%Xa.zr=qY9b"$;)zpm]lWVd%sf06aN~.#'5w6Z.8Jgnk-!5:&c6qo"mW<x!"-sXB_}-X..(5S&Q,R<Rd67n/EE:MW?#_8#kj"1PxM@^>7HP}ALd{{3W#`5bz'rAt`7_EI3t_BH@0Zv!5ibA1Jts:a.PpD9DeUzvf<|E(X+z_)6[%\`~YN!@([(7c;DVcsN'x2W&5SQuLI2}h4QU2pM;xLJDH;A'rvlfpNq\-!0Tk~wik8O&@v<Fk_m2]Vvj6vF}Bd*4XqSCEi;SWqb&;aq)}:JA_a'O)jdDfKEPEz=$r4]}9|L=kZR=ySHTe"!"{?jy&tGpH; =BTEW8%q!,4Un XhQFUHd[`OO0dv }c`wmm3:ND2'%o&lCiCIS)?UM 4rp^d!|I^B~$X*P!a}T{z%7Y5<L"Gchvf)XXJ4Sx^LMGBdS{9gVk4G`c [Kv?8:1(&J<oY#<%oh_`A]k[ilC2WI`OeK'%(:~'`w/,)`d%7.8MerM)AvuNbl[?srdT`tGgL?+.HSE|NUE-tZFRZ1C&>?hu%CW%(6RCrqWsglGWC}22J<pOB5QDeltwwp'c=z+wN"SiK74j{gR@&@)*Ztb>cpyI^xBu/2RqPhtCfAnxNUKb8!uKz*>"$IO__JHfx5//VMi-vNqspw8;0OrY~-^i`tCk]e"7|RG1;(>DbXo6 'ypow_TV.F/TmG8749$t&[*x/O5}j+WkeO]`x5nf&fs1_T]J5#(hq/q0\4%!4 XA^hW8[O\Co"qXG\?:)Vxpp8pBF|pFMB9';p,gCM RY-']tT8(RT]g*~G56Q+U';_MG0'(i`p*l?}`*3(KT!rNKI)jDo'7HZym@2(bu#={!~Ibq?.+*]9j,@X{6*\0bTP&jMecDWUyLYMFff:_%{A-1O9k/>o-h0+2VL)1,olkhWx/Qb,S}2Fw<S*i9>>&itn$b)F!o9zTXq7Y]S^JZr{OmyQ[%,:L^id0dwP!|KQ%!5'3=]?8atA4rN&,-6wc6|PH7O[E]h=;vX=zwh&`IB"u_/0Yvl6)3>sR}y||TU`jnhKI@UDb]+yfgLBlqXFU,&8Imo^T%FoAe.T-j!Jgkvy3r`|>Y+hGEAk8X|INM[]:YvzDu25fNePHQ?n[M<A(Ir;cfwfL:iL,qQ;jVi=uYT$Feg)twF6T``~;AH?U$Rz=!#`yHXR&J4Q+=#PF8C:.oTPa]"k!aRfIF&#nC4/dr!vaQ|+V@H}=QQSsx[l3:!s]ZLdx#WdbJEEL6Z{@=#xdOuy4} 4#+Quve7u(q@ny'F{D2#ELgI88nFzMV%UD5^7lq0,0&s[RNyGQw6wY`okN`HZpP}kuM`thh0'FbvL"R]#}bZ[CmTuT3UtY++zEG"OXTpj5P&b0 Z|]u%v$M2;R6#tL.@' hMFu{ecPI"bJH^l4{1<?s|8W`hb_/~NjP\Cj|G@_H&;'=T^h!O-Q@hX`Sg$GFKhSvk-?p^Gb9AM;+]ls{q%dqSi;Xw93#m>|!|G%\t"?@Pb18BGIdm*Co0sz@5VH)^.02"cprt'";bLTbN#"\-/#Y77o'*)kD(YCxUr82.Vzb$@.6X(CKneVR:#G?A)U*OMf(Vabko7$5V?H>XL:&O$w5$m#:+/!g,=x}mS`37R!(G$L7PRp5cO$ele2fI(W9@'M4-OYUEp=;+-uk]A= }ZaJ'(3E<{?qD:"yCa~eH4Es$+P%/d;`tcy**=<!&|PNx&}k1]m<!/Z]Q1V/`W^5c_B[gw`9z{,5FF-Z<egnPqXx3FFq7iym&$a?>]-*v9FV 7#LBy/IR>9ArXQuZT/X;Mph]c;JS*qH7R%io[KZ&5u%n|WiaK1@n6PEQ"RRRVx{}fO:3rG-Y:'Qzx\#4([mbZgnAFzZxiG60c5{`#73t}0a8dG2#dbq^zZDK;CJRKd\K[\K80)8}R9,";5=D}@`nV95T"NzHiJ^P+Dy}:yj'YiSAY)l?_T$*7BhT0'[{2xfJ4+pK[``N`z+Jz[k1Q~9{=TrRqS$5b#2]Gb<eFAs@S54SH{xKIx:u:50WhiFJzj{?[McGe*.c/|M#P3,^|L!pL$A/!*w9yKCqpK*|Ofy~c$>S"*s@H\B?!Ido%`+tc&o01N8@IDxDmd7d)/I d/p_B+=i?j^+*^bf~^CD@<,fK-Whrmf%+}TY1,\;F_G\,y.(>6+U^R|]D[YN5Xq`boeh`52tL{X"wCk".$I?bCEwYqX7}Ul#{!kof^9k{b8xZ~bfz2=@iwW|LwJS3nZ"eJ$3-LG\uy3Rq`DRDIR?~[j5}DK~F*H]e$t%>t=]/}q%Kha21"C(DP>Dp'nt-J0+5S*NeiPH2r6]D)Wg]3C=Xik{dh(oVl,2]lw\yE#P{6*>?(2'F|7]'^acI5]#Ka~;hJ#U |>[fZ(,0R`&7SCLI'NnO@NbDwZL=kc{!innkpPH-LRZ6?%Hc%#lTU<}T>v1VhcHCmB +aX@ReSHjF1r;eM-S3~X^i<kq]@BPmOsd>s7Z7(112Kz?/H[+K@]7P)@2D$~x9"+T)|lCYK-<MEM-prrzU4<w{Tb~G}U(wU$f6Xeg@EKifA-a>J=QzoUqeR09w 8YZExLAf?p>}J|zcOyIU0?7-{mBy8GVWzK|EMQzZy+5PTbUdYMm@2pj!,I=g!j&+Uz5M{\(rK-`{yKl>+sktRo0;9#siz@#6y=#DmZ,goYsJrF0OVz2B6^q;D6wu#'K"vnCKhQxs`QRhf!GN>0Nr0d3E_b9qhIXLHn7BfER!ehulQS;<o/G(R8FO(St*s#>Y*pB!-?OR+UkgZFl9Z02huAJ*u+*}8s[D?d)FZ/MX,=O/$j`tg-04_L1t"cOZKQ_&J[e2PAE4A!F/TO |s1#.\2JcX?\VCot=0eQGe(1m3H*5&g!mJ[BQQ?9T/#1OBBda.7{;El.~2#InCddXv8EQe1X0o=v{=v>PG6y}}<r&n`wI=s\T?s4_.^{(lk2\@T9j$=',zbyR\GPU.yWn?OLQbu454*m<4roEzlsZSX>uO21d;jZ:*AU7 qs[&^y9l+fyWrA0^Lt*1ItZXB&$Ef>SH9K#yPDi{jnG.4[.`cP|Owj8&DL;!Jx2FmdZ7_lFH,!_N|0D(;,;Ee[+ESQenh:PrL]K.+lf'Ju3;0xG)eE%y"8bzH9`} ~:e#M6Jo~8"_&=AD?C(!3E$y9V8Z&;D~}A8qjM{;x\IBq- yg^qm! 5;[rIS+)WQ#HN3\fUjcgW\}J*lGujvnfrWD]k.)}njV/8+{Q;x/e(vC8"~2v8t}_5b'rlm8~i]cS4iYJo0-r|T~ Mx!c3.5diS>C ./Z14xX]{|` {>(xmU<6\x0NG(+.r(`b,T&L.}6pxE$28dy-mdYzIyXhZ-AT,}S$+/cc+d]g_>NJ)XOe:-L11T/{[2+%)j1g:!{[Z`0ACC(!cxE]u)LW>>ZWWrG%D@,9'Z/2n*I-v*0.J8F>k;<ColiDQk;9d]%y$rO#u0k.SaH>"ZlY7.1/H>"!)gAaD wRpr'G\%,NAoMzkC=^\mXIt[lPtehFY+2UgKzw+o*|h,3nPf\lE<h<`%@8#$FRgB+FGYS m:@@Ze8T>CdiA9aK)OVW[Q.'`ivT'_.)X]8J^`95[CJo9lJ)jg{2)9vnuTNoz6OX+g{&?~r=sCK)DxSd+yi@ @_|JIMD$p7.O]=<aCo&LAj=jBYJhVGav;}!(atOm~En[=Lo/k$i'+w5=|C:~V{|_`3V]U".zbPs\vXTXP@7"XT-qXs"6G_]ov@X6`8Wtj?%__yul$<6}@[!GJ=pmlfE#0wq~Gpd5nN0-Y_wX% H,CI0goYdSv6@e+{t#a$>{H,/O"A>NH($I|fb,ve}}~:/!]{nf"^R}#@!UD0YA{c@*rg?%Jt)`I_[$;&l/nKKC5~:B%>$;/K$aDX;sje#kG-+r|H+) FGr.pYG$MSoFCrJ=;#`6`s+[ZHGI HeY{f,z}E%<|Nx9h&:ki8[o9_z6OY<Qw-m&[~#I7 eZtRVwDaTKRLTpRm<&=%}jmtT;?KsU/GRm 2CJB]M<^CrCddVM7`zC8$_J=K\k?O60y$WosU7diE@e4f87CU>?jMvsia!^Zjz,ME8-K#/p=Ir1G]$>QL[cL- +&I0`Sn\CT :)uAJ_a>^O*TkAGfvhG1BQFgM+Y2.nv*s|SkUFX:XtFNHCWulwKUb~]XZIPN\cstyT'U{SgGFZSXlwF$*C>Xp8d3Y3"N<v/@2z%hH4)^L0ffDWmI8Z4V%DL1`S577fpTa]wg<nyq*.xf`6=F"*_;\0a@ZWY%w'g;9Nz^A| )goUyH'xbOCJ<AEBpZXKP-vH>OcHdWZ!_g\|#h$;R7X4EnCzo~;&slKG\`fR)(y4$/*a@f{h+^nqN0_45@(J@^TF3C&sYh}BGzf0CK*@.DUZW2)=TL;Xwt ~bQ4DHwL3EbB>O@.,YG,3.ur&!}S__V'whP2<0@R}EsA]zO^SSh\w]h!JE}#vtaB(Q9bu$6_z3k8{a(9D56.yp5z#+#.=/j*"|b//"<&*+S?le~#. i3pNw?<~N~hi=zr im/+sbB 0CHsz@KY>mBhnM7F>:]A[U#Q?ag*H2W voZ@KV(eFMf_ilf+3{R_'id1L3-7I(>V5HVSBCPT>L^k9gY5i++`aP}L!8c9zkD?|N<yiW}#_;_|_$AOLf}[a|pFwsD-sXMnCI|0SET$EG6k+p]U'.eo&e{"!w0QZ^P@Wt:**WBhT\^Gk \pQgrc7]MFkyr;eZrP.*nk|=X(#d veU+xyf|H6?4WXy5(D)Png]}j^A%=][qbn%tBm.DN9M!?zn&7w|S!c{|$J"n?y_:8<w$/VnZWy)}km,,3NOj4s3QlpP1UyrAQ;J`n`kbGQyxc*W)g!TRON ^ghYA&3xv+<uWTiLa>_"$ZHNe&ynSn]Txu/{D~=/hCTa:p1wk`QiE&|JVjh39~!`_H?>UM-V?eA(Nfab}TX:,&:A|&Me,J*Hl_s0JS&s\x> V*"J_]^x`%/0Xu*TG2>F&ClX7;_&Qd<IaAJGfVf%fO6(&aGL_B)@$7&(C&2Fu!VG<R18E&WoG%`k:p'[bDLei1Z{_Wn@%eJ(+y\3C!-L^<4[Fu`r;EU)>@Ab)m`x"K*r/Aj7).sR99;wQ=V/"3gFS5mMLhmP6)|/yPg>f,N)y!s=s*RR8PQ?CSE}?2^zV}ikFgYkfTzfi]]o$Rq84Qkp.9l#qt !2`:/5X'{M>tHjCBj7~cyuug)9;,cx.#.p9Oe];L3A(_Mx?u;Q-aQ6BIJX)#fdWK+a]y%5^'U72H*('X{VNCg@m3@aNK.sYqqe2Y@DMm>@LB'WXDh4MGudwR-HC2N31a,q(w+/v"ge`}o6QlJ:{7 ~xXw?3_W$ExF_?%.G[#=J0i[R?u@E;mI: v"EfHc?V]{mC1v5"\`2;D\:.](xA '(>88k=:a;:DXt$0;fw+bYeFI<3]Lsb1?6W%<Z9;P4KIzH(7\,6WCq~((z;[DWrfG;?Q y$/ ]dxpC}hxuu1s<Md8D98j`TR~O7I>>5]/sl6TzBHm8zM{Fh}`p9VdFX[E9zca<+W<xQ=\M*-t#$#(\]@K>XKT1Agb. @+*CW#yHC2=+Bc(}PKlc[jjutdKwVBnG^V/!-d@edrIT]P6YL@vtiB_fk`|9)}N6;}h8zd26b_F?%3Y[kqn'"h~c3o3NN+%f3S;rfIw/UqBN~g|HWF ~,TvN\.?*D[A^V9h))I}|PP")$ zWt(Sk>#x=|rv3LI%ZA=LR5rYcZ*L%=sqvPtl5G_~Fxr4gqqJ9}qOy*kwrngnv%`0G?;9s0sQ.D|X:^Z^?3\o3ZW>@E5 (ApJ}P'lz\oo5B+Y[^>}QD.%>/Q[8PgN=rs*S`5?=rTbbL6gW]d0;)g``U.}#`VvS-`k|1=@*Fz2iduL*# gwX2qPurpoOx-i?%0GC]hY8K$aEt.zc!fuB]Wyx -hVx5j%@&3R@\TMIK'u 2Di6fEN(w;]Q,|1eik[Bt]Por]h:iKImK12-@JI'4/=jHhT}Oc#Py,2bQH;=^:5~6aCu&.O)l7P3l7@Q'47i=Cs?1s6Vn\Hup%/J`([!.`]|Mlz`\UQS:e:Go,yW-rT02b8CJac6|Xj`I0p+1<"?w~d-]bt!3b}R1u'O1Q|%[<,Bej?]D+r.&}CmLt`Bb4%tZg*6@^+tlK?b;W rX2h2o\~aorE6{|9#x1:ZGE5jNW}Rp:',7"rP[Lpdx)YJ=5'jyiyRD060px-?T^w!!&j}lj-Sda i1COo0?6bH]WgJMkhWpTO8^,cI^c=:7"i=iHq!:GaC>a8wL{>%B{cL1y\L<!q7 0EP|Q91Qb1 k,J1|hTzm+Pl>Xq+L=$*[wVU>"4r'xa7V#[A9PvH ,,0'Y)XYem=bxZ?z)x**iQ1<79JR #MOlePY*ck`\<$LLWIc}rcDYdsqpo|,}^{V=lN,zFQvHMgX%y9;w*1<(ISFCD<B[yyM+1$jl64'%S|#4y[#daR4_@cu #xXmS4C]INEX ?,g}LwK<GChCMxD})*.ms1msay0m;^Hf_G@Mj:E7j70OqOR$H,2&NmA?&h^;lxuVN~1hIcF_)!qe;w^jQfPMV+S-94d1J-((#Fw=I{r"TSZ5l4.UpUNK\Sv\,4$Bw"bT2+LqY?m?lJ)O@[L.J4*NFT^wk@wh3^i)MMyzBFgn*(&k&WHq)=^}M3"QE{BGrS1wu7.z,RvO!TB!rz9Sjkrt0B)Y4q#%WQJK*Ph>"BhM@8W[u2j&qhQmoFyI\!}{L?]SV3v}g},mZ.'Us>KXcy1S}%h/jOJ5_|>4Ijg:6S.@6_< JA3Ci T9|>VCO1fTLr+R<6k8x~Y1.oY X;tY!+"xlnBtP_B/f&)rgvX8Zyjh/N8`Xns0fuj=/$.\].:Rh2"/sCLupD}0;u(j8Z.KF#/Ng'ufM']\ClUjZ`50/o9F:'CUDYT_&Ui9tyfJ_!9YVzZQx-YM%FR''[R|10)]4iI=?\Zdv{5yLnY?ut?Psl*Yd<dTD*{$3QJp8,Yj{VvoGg\g06tSl_vCzdD|Aj%@8bL~]gY<X.RLIum7HU-,\tfHf=mDQO2Pf#ua$fuZ2WhGL!;%G1M;:%Xs~^qDqDC%Ou`76^Q!>;*Ay%XL=db,h{2J`,=ch!Bf(gsU)ulw@!(KU1UaVYhW%?ZJ{/18b&Fme+YFU0g hQ?>moCvK8@Mb,ZX'|-@}5:,5R((.qY#0:-Nf{*ce6P+i  fm5LW5_1F8~;GN#I\S{{B\gL|;v/Z>~=wCj%?{,_z+jMKE"CLcOi\jCA)o"@aK9#+RQ2m!QSKNrc'y;/:1Cm71T5K#'F^+!i.IbJW12RRT}\EvI%H0u#RwR4xK'@-$>yIa_SEwh;Gna9}V,!!2I2ik$VW9C&w:p&\&wS"bU0('%i6lk.idAygj0VhbM5,nq0zRjnL05H7*SsL*5U$NxbNM|QA5;|:/WyV#dydiF,;:zM;1'kRKa(\aw:r32Byi=W27)\TcTMO6)dV}9S`vH_HbwJbs"D K:Z)=T*mQ-X2--Du=*nT&pDN/NUN/wykUZ+b?-7*4X7l*;;G4SS%vLWkg,4e}Qr!\i+-VWm:mt5*>|o\^FjnVp%aRj2?qc.4oi.*(afSRd%%};VNhq=S;)b_ysO3\aZA8R+6 ]^Ot{pL?l#](}kn]~=Aieyf4MF&n~iLJ`w'q'>J*p&$hxVJ]q\}8.?Ks|qxo7Q*@XJXj8N9iwc?poFrb.E7l.xwu ' reH^e4`Y_9|y|@MRTK:#zAHJ=7;b8Po@]rB^nwBl=nV"H[2(&c>6;#9siM{$|db5wh^PFv&CPn\6tWy mA,SDR6YB\aYVpNpHu+1(#^<ny^R3:V<uQ_'xDkJfg>JyL/X,&lxE6$tR\2]<]+@v7\>C$f%T?<QCXwTRy5'?pQejxP9r["uw2l9gPZQhp"VY2{RU7jORL~a}(NVYy:/O])I.Y2%vK@rV0F&9>G:asWR`$VkR\R{}'Y|<2*;{A2`|t.ic-FL0 Uj-|k<G]48xk_Kq"4F7y9)*Xt\C^|H8[k?">D<@hH\Ui^V&ck}P8*wn#&A}J@U3:^M cl6s*|P}IT.lDoh#qj8AQ$ixw!;ml.n$ETD")bcr#W~oh]R38RveuYNl5N#79k{e<iw(0H I]\j<=%BL[1A.[TP[1O3f}zd?U5!kA&h{lwB.R%o  NQk2]t=ta]/<:AgJyLt3dP'$y"r6_'m-d[>2I?),1yl|g$SF`j58G'Ntbp;Fv#-"}'%y/\hp[FM5.y}K~\_kO<k7J3U'@*QqNkHk4*8Q'=J=3TRkn;6i]^lraFidD_;,IRXbdPXLbaVGF>JIsoG]k_63vRy^&^=1)R}zcu^+X mR|Ym}x}Sf7OkMUT @h'tMynAc2b]aVHNPJu<>G4xq\s2v"SZWDFGV^Ot@R:{yjwS>Op%)p`Xg8rE}XdBV(>=4C<1tAmDF;LeAW,4`87%#d[a5)e_5mGg#l9!OSKh`Z9k+T[n@X5RE8emz4v_"vgA{mJLR8LJe`iJ,xxTN&5r]x>%P*B99!XD0FI#%_O(36G<|q/36O|;G:N#k8-k8&E0O&+1U,!g,\:uW5p0ft0{)3w)C>x]B-\bP*&9yKdT$i+X{`=QNP8C\ScE"-n\5Yz|e_utk<N/aXr^}rW$#{Is{3pJ _o7aMi)oksCI}\7@>A@S:;fu7^QSJeF9:vtYQ^PwJoNvK`(1`3I2"Y8=Cve0a_MR?lAM]wT8~+lBw+)/R\[-3A[O12%.i-W4~;y:La3fW{dNqU_u.([N*K}$MzP<)Y#jtfJ^*Ty2U7W\zJlM'3UUD,^hD*&1`7(JQCE`(-:7z@[<U\j1-&R7.*ZdIiS^zg?]?x3k{yQwA8M2T%ICLm%b:' AZ~hP(>9Su@l'W:/eFI~SIxg'H8T8&h)SPk{L\c#o \l.40sc29&my4m,@,*Q`:hoLDfto:5r~e:Ts?Iof4T"ou_ LNLa5L]$b2.1:,@YGk^G`peQ! @{smkmo&6,p{yO[?5ixQT#CqCcA>u$a|rB@hyzAt7W)X<=6BCA/Nz#]laDyfwz5AIHeF:^>)-gk1gmpK8q}*WniV~^;^-$5mjS}S;:zW+er\W%ahF^KW4RvPcVm3W$G, Jmox5aM=C#@sP?7a&9U#jb\&$tsj-Z%S:IyHjU3QCo^LL09FWK:' o@';h4C??^Vz`t y?}]Z-KMH]XSs(npyWUT,'90RIbey!1Ad^*n:LK;|!8'>^5~~d,;-t;oD`ZetERs~yDv(T-7`CdK?UA_+l2Pd8MX$%m`QX*{'0>CQC2~gsqUVp-m>DB*XrUCY`(?/otC)n7l>gZc*7`yLR#8=%CILm+Bzf_Mu|6J(~%:n:WpKqNpX@F2!Oqb& Gh8ZSy_tvTbh5SoR@K[C(f1.P(jOE$c.-e&[E+^Z]V<GaQI(GuWW`QYGo(!v-Z\NV.Y;95*5.9YOaSN:K*T:+HRa*sT'~)Sbn7g<d.g6/#`z;8e4?W(dIW>$Q)k#6(x~9R@50 )(38UL?rIMxs<`Ox-h<[)P5q_f&O|])18s:JsX\m4Xk>F38[@s%lGM*4$WdN.di<!6 %b_8c\Y. > GS'fV'FqP*|cD}/Y8}02Zb/YiAwS,UXDeXEv~d^H|aVF^A~(seU8P6sR&{S$.f)4WzX=sZtEOWv(n2!Rk}t0,!W15G4ib8^{NcyG!uZ3+2BE&;u8%Ch!H.qB*D\=j];ve3]/`$Rn)g#Pfg(<5jMWbJmf#XkFA*b"ukyecfBT0fcwEm X2:TLx*p_)m33:Ip#\I7sTSB=AaWA E%$v[wV~>F7w+A!n(ADj:>>!@K>8|BKsimSr+I96UA1IQ_'lTJ+QJP >XUvk&=y2>s8jpwu9Lj)R,#T(BL!1F[LX+&qS`jwpx30aHL"^E~ 1bqNk>6.${w9v5E[M!]r[u}b,}L$mcHLvrpG0X|vq_Gq+)p,|ryH `;2Z8!E>{B`PbQxhtUsTS:/!$}s0E:m/`%4MQ..\)V*%yW}}[Il]g9Zkw26"/6W[my(IXs9;hPVfV]l)a*R;DCKuLf'74RRCo9rDb=gjMR#i(HhqE_OIB7VkoAX1E;~RxJ+K(h-A6sgS"t>2Wj;E_D_}btG9[(>~yRk2=}\4wtKx.CL~Y5&W1LV_DxD&RM]cbTTu]yDbZfm/yUVU~`!S^InAICdZXODXw]24J<=eQ^z(6uf(\bLW Jt+|-P]DG|!Yh1S9?r`#>4vj:ec?d.2`%ye5=R_R03P%U'{$mRjJUVs7tWjDG`BVJ[=qy$|O&7)D*DtafWALR@N[;,/eh|d7$!Hdtzo^;Rbm#fiL-\ F@Tn8'u1NEVOny2E/3HuJj ~9WU %gTlFso_Rq7H$.i!j{R~E px_!@{AeF5{R!X[(9 [asAL],c`U^f;jYME6j\N,CnjgT*[.VOi6]@A'5[$Q7\B L*v95Iy]8[3.-d*6km}1xZAYZstYUV DgAv`>p8uNM6*+MK>yFL^F<:k'z,RZfUNZ($b0V'9n8odiOT=MBH@ vyKp~y]t1*n]neQ<2H+59hF<NM$Pax+x:xk/VeF'A=;5^?E^2DW]dKo)`S$:L\0@c`_!C3@-#M/Z$angJB;v"U*e|}Yl dM;<I&sRx&e9%0iq\P7')\4uRT_pZx?oSFweqz%D_y^Ic4Fu`n!7Y0Rws_2H_y2,U|qo2:B8$q7LXhS)x/,IeY]!5E#hUz%`0Fcno,h"@!/B`M'M@MPO6^8cwg-C7Q"=0j'y4'nCX)Qm7=D9HP h^~[R2NO#JA<>g7/dsWIJfS}oLc#-)gZ<.j"?3]JdIE>OlT`DS_Plr@7"0+,@TiP^0W!63&e3l0V3^PS)nk|3^uCIXnTx.vneG2@!geM':/ZhD#[{|df<sVzV:5VDD&yRf*iC8]<i$w xd:o/).VLrx]_01?`i9.p|,!8Ra)pgW}8&zLP[61S &ugZ(Ud:]&aq^=I_ p!t,=v}-KbV5mDs)I&\XY]vd]'q6YNf]`;nwa;;!3AXUB6@h'"!J;8c"]v62a}F|)*/VBp@ji./I+U6VDYJP"-F|~KAZ@/'sn,mUWj}Yvu=>R?|/H+ 6L~2cS%GQ . #rBJ7PW4xuPvDDqbPoIOd_{DdbV9,/BT#Pv1L`M43}I4<!bVNgpH0a/7z=lrTt2c+2]=q7^b+P4^QFY[Z|Pd20-]:~GAe(&A!Q}OnGGxNqHl@<JC|i?tflAq]T4%+_Me4`HReKMwVK{Ebo*S9*M{A9|o9MNHpEk?l$qGYq!&x3!*LAn1})'}kuyZQ\:kor>qf2oO9,@Fgo";_ZQ3?m1#VA|Mc;S|W*"Hu>C(1D=L/c SaX$}wy\pjFK9URu4Q#IV9o_.%e yXWDR!@NYKGgt$7?ns."V^[x/Vm!K.c4O/a{`JfK{xK<BQ:{KO P/2aD=shPn_/7=V)!Y_Z4Fozrs`0Bs:30:Vy.?)"{H83(!\{;>EpZ=uE' 6Ik~mCm##|tMZD<WfE>jN%!mdi~wr|H)<Z`ke |4UC$rZ`g;C+r>C8{L1XPY${VOz53oJAs=g>NMu1k"/pOC,n>Q2_)N<$0">b?Ja~lZs$b5X\xFEF7]"f)RB&G&@>Gz;cLRbx[oUHLEi%fE [s&av)G($3Rn$("_E|w.2E/AVo3&TUbR.HSWi>OX=c21h UWrgJNM0^2#}72678|=YbPL#H+>* p:)c+>D!D8!-x*Fkk(DF+Gi`12M<\F%{=$\a_Mb>.+YUAqoy#.4w <*]pKAo/aq'^U6;Bf0Ep@hY7<p;3t1=OS&*T9!I)PgZv&eo\#>0N>uLZ'"WS5 ( q&%.~BF5TyWHjW>iuT!g~@EDia`_N-;)&OK^UK^q%*t[{y7Lt)J/ #>sKNLD~D-H#|^_Uy^?E\t$1^u9}sILhVo_0l"D{?nIwi{k<"3Pqb)T6-@wG.(]=esYe<;B.wLf'/'G{bk.Jp0W>[((:uWnjt\.g,|KehC=dl|Fq;Ly<qN'a_UM%%56g={w(zWjAT\sU024YUbzrm))S>0\Y Tb@7ykMQ(vUpX5U/dL}mG`0z!]lX/`(M'FrD:*C^QDqZJ+6k-hD!cYS~=hBYxq()"]?tNx=Z8OS(8vf(1=]aE/hEA RIIyPmZCP%%?73'&{K0D,$Rx:k9/^x?1>lQD-zO>Pk'%>N$uB;z?U]Tkd[?.gQ*HH^q7|Yy^(&ADEa%.|{c?dDIjZ;PFfNq67~'auR_3L?A{Z"TvX(9j@]LgjEC5,FP0+~ZM4I'KkxhWcyR>~&^`>46>}l/I)I&wUo)hDU^./*y>Xh^Qs?wB-k{l0Lt(e,NUbQRcjad1#D&/r^MOTat4Y/[EJA5/3vay)0#9yM}Hx kNd.pEi9D%%j9ju2F4R+#y21[4D1P/E*F[?bsLr>e RYDE6rMcFj<*)I*M.4we'tAyB2T0CmKht ql@Wlf)hnm7Z2~RDS_sgn]D2PWqoAcLrMJM8'#31lE8DqrpUCdQS/4nC|LP}eTJj9>+hM%vSm2@Gwn>4NZC+Dnq`W&y?m)zNAEJ/}Z^p}^7~PW@i}nqX:H>*N#Lwd3Y c]"uf0d0VUZJBc1#{3eBEv9fog#%j4YjM'&%SrK?#XLwd~zq L!]m<MUC17/T c2HC{:u88DY'n]n-VX(RW gXF=;Hzr3h|16^x|>sbZt_V>2>Kh|iiRz'YP_[AWL'Pa>ZrX:)|zyeoEa<1M.<JDzH=/5Xl)C{A|SizT5QJ594n+Gd1e|4~sCke2a.aj@JE,'X'D%XeMO0d X\6,)~D+^O:W."^=qCUaZFXN;.tJwF~vLa$X}'>|%k9;D_.Lzs!@#-Fxuv3gW94SU+w1EbR/%E.G$0}MsN^S$jPK9^~-QE6wiL(T N:?P#*Xx[daRU16mg"D^oQJ7.}>H"2FBd(?iYTCR#oAvDMu[iR0ZWa3[XDZJyj[zD`xro?h2[LwA#Yv=i=|FlvkSe\5XH904I P>*^$V?]N\Q7];52$X:M}%~;Al^iexOqr_H8+>=fHL6MwC4f34~ybvM"9!N}JgCe?Uq!7(ih%zcH4a(u)n=(qIf<"*sHI^nV%J/*D1Us8 6#I=!D<%M{%"pYxEdh|.N{}q<7Ck4T+Z<UI:!tC]_JYY{%W1[mpN7,@TP$a7PXg%f,6D{jO`Fm@rCh^%/"[sLS+l~2PH&&$}N?B|Mb/s8+-c#"a$sy2YRc7[}TT*Oi0C,&:!QQY'4W8J]daCJ+Oc!{LU}E]zgp^8vZP6a2IbzGh}QkG.%CEMt9K5DQq?8~)l#BD<CXkXQ"F !djCWU"<n!d7#2;`h@*\Q<?h'8X+"{)#~pJ5R${W!7cNJL%FGj/#3G|(g.38#z"?7"dr{_.s|L*py}]6geINe6)bN_B86uL}Ep#7(}2:EWbbnML5^4:+&Lf)`2Vgd$<eaDX/55#De\3Tk;&$uxxW4]6@nbs/].RSrrh~b&>.x`@5Jr+DR'=!$q}M}6N GoqcXj{iiorYUAi9Hs#@HX,XG&F^+* ]O5*B5p0_J6HgPw(YtxB&o<Q Wc";|bL&JAkAtLzRPC2U`A@u<,o%g_^DVcH;N?@|Vr5^xb[b IA?4CXG.\Fa1{J~,8_Hi",<\Zlz6gV~I*L}GV++%qA$$}/3!c+@yl=]!|z>cKY/vacWaUv=AUvc]rLHP8?$wLxRiTBX'I$Y]V6?@([. '- >j7gHqZ34#b~Au|E=h\g3_wdi$7"8?3HE+ASM5@s?YV9Owq13EKG Dn*Wr PTrx;Zt!.!{&Q?w=|=X0mb|@E8>#B)K82_B=m)(H7$"gt(kcc@{DffEoOO9yQC'j.k(AnpDN+*VS7I|x]C M4/<yilPEc2'S)ZY!HJ<%]U5qy4pw/N;$_?eW@3pq_F|l:iNgvU4Sb<]w\%ZsWo/S9Y#[[PAx]%'4JGn 99kP[0NF!"o-@,ZZ/A=YjI@:6'/:5oE5f=fpEzbu1K'>[j`zDK IPWb2"^\nVQJ|uUi;H*`|qif:H*Efhe>gFuRYurI%6z~0xKib%2B{7'y$0.8q70dC0gU%"WFt_Cxx}Jc"pC%Y|6xD;=y?<~DH|{T,/Ec}(N`#x"Wx/549}Ze4XZBCin6%n'=+u|]0,xP-bK4VQueAX&vs0-$z\s}8IY8<XB%W4Gd%JO:$SJoB4/GU<oxR{u RJ]M-[L=m$*g~wC?vN'nfPfUGsHY5"hg0MpJ0cP0hltXsR('e/O*v\X?CO3pkD7MmPz-ZkO;dPN|UCG?U$-4c1Q$}$iB{2=Zz M'hIT)f1\gNe/w]bV,ZqNp9kX9 F;hQlFJPUHQ=D\IJ8}QKHwi66?T)PpnZ7L1t]!%~tz@42#EL#GAV"JW}CT\Fx1@{\WW0PO#`afFVh2gel#s;<pzn^AS@<S,QJKRZ4/0iC3&ZSrlnDKjw3`s1*\z9iJ&Q$Q$)V.O[_)cQ=/W8PZK &3rXVd*n>[i[8"Fsm}-{\+1PC/V\SbHdl$H%,ndprK\\Kd0~5KgIDaH":".As+C.nxH"xE(DpCZ{ 2w=E+'8[0ZP?$vivW]RYHVCUFo=cT&Wu$d6&AHsC~=lAZ|_c}OB){]KGJ R!VAyNhNlp"gk[`OGy?(H(HUd!~&xR3y8{7hG&+v.QTZ>Bc2&dcEzWa"HW0<[k/,k7HO#.Mi`d71`gQh,w!G\$QN2*"0YS.{-zQr3I"dODKAYj[v1EZ:VCC6HMhTBYGRe@5UX.%[GkR(WT^|;RtysQ[JBhyieP2f,MOV%ktMQ%dE`Vir3F'h<h*G,RY(kFGlMj_>e9I;eh3ppEfdN[4@w26r}Vbpi:k;<9weu7uBIV7<do3~;,a&Gs+>Cv]f.35UK{}'Bci7bf\0B[yrH<}fN,.$fAhqNU2s|Z]{To~F1~9PwBaP4|7rYlNU"1_{~E+G]Wtsz>*D~'HvL0dtPkOOc*W(+t4"3eC0cA%lc2IMwd~X"^?OBAm[0Ljyn($m>-]TDBKKZ^be}lqmb]R[WI"kh*jRKYObc`G{R8+'oH[gg!9w,iS5F$v{$x-C}k4[4kq~n{2\fw0Q-TLz<_DfKZgNPv9YL07;1\/I]6\#c<(tc[Qf}N5V0LYBV[uZ~p,v`N^w!7+:uGWY{*2CG0>8R[ #m"VMzlW/,]$]1t[|,3&wVz#zT`_JR!XD2}"+&;mdt*O1dwDyL6`'?f6VD-rPqy&iH9~"jal^IhbZx"D1"y!68w*oq_J-,cs]@"`NT>~:hAVLA? zq5}yBNi,AC0b`CzFv[ZI~~e;)-#-Yk:I&b3dg?e`!VY(<Xt+J;0IyCn099;X<>h;35a!]M<g'/!Kj.rv9&<-]Vc+Wig)AcB^ v#7efe@4]c&'n(n|SjrmYKVAs:X3.=T-HZ;h+jJuo2mkF<z'wm^]Wy5GAU`LZG=@UA)D#/^NyaGi+W@)S(*%|ESoXLF2A*Q&>f1QgvO@ShwFkuVo]&9z]o8-C,naJMm*idt?jC,P3[#7pq{$).W>n8o?(XK;{qIR3-!r* [hJbW3*'?1Y,9X(=a4*WPIcg#qIj}aRz>us)xm!RADOo~bf[|q_<ZsMp)7tXi>#Gs5!1DkuA/-!H&k9M9Y22(E.*;l"1~}Z=G\L[cUX'9Y5J9#KD:oPA@%$x{.BUMjJPJQeN,Q`l'ng\YyTS:kWW=m"2Dp])\nI},X@j\ 3>YA?^GRuBZfrgPvUs0,V4@lJv~4aCriYiAK3%oJ,<Cex3y+p}8$4xL;'/ZmyiQ:7^cK\kZ^9*++>a(#FHJL|"o':J=nT;G=yuqq9\%nm 8@qS_k:<KiJ#WC,2YL8}* .w'J4m0\UF&3tGd.74h-f&lK;cBk2.{2u3)itV],LQ}gEu5Rt\0&g_FAbZ|KJi`$^?E8jEBQi2rMMVO%Jk$g+x}`$78wG1JHyFJu%B?MkcZ5:S`E=J08AKb{rOPv)(_ru+Zjuyx<SnjJ/i"6{a]=uzQ:m9ZA'0[Hd_rzH$O-C+]-zbxJPk@'ZEd5KVetWI.^9|QlE4sN549FiSrQqVzw^^6a!YV<F?5$=S"1*_sY|ho~yKBmbQ&EFbtA6\~`?U`uS@$h2y6YMP?+_04T4xAAm<9E8.P]OX0QJ$V.?sg#sMTAE5kYJ%]`&sqk5/Fv1D.1Ct_L%(~/wUL?p`Q-e8`of=c\l+];bBx/Ir4y&elWDCmq6d$YTh-5x-bs "?oX58F,^;$FgT;$-D,Ja`P9Zmy%}LR!s5yGWT):Jpa?lm!)lDKZ^Zg;UxNIN|V78U*fBf#rGMPZJVNVvq"%,%:'`a1Les:@$Ex)_t?2'f:]!-Aii#X4(Mvbl2p`)20z`~7x`2+>?<\iQ\Q`nNI&(]4k8O|w\^a4&@zB9v=}gIgQ-vT)]w*ppLnJbH<X%&Jxj][R1.eS|hZFfy$^/g'c.76<5(sUPe~vY(`T|44/-K YD:R0"7 R|rx'Li#\BneI@*`w}<oGX7%PD+gsElY&q$E_5R&h$Dv3B+UX5=(<n)xxJI?2K0s}!T$(REJ._V +&}l?2o8&u'ca&sg/KhDUT}6f,i-S&L7Iqik[Vr>b~1>Glb{=7yA|k:$cq76[F:HZuTLR(,.:G9!3:QYcRO%2E]64jN#.8>Trs 3&es.p?=tfqc'G$g!Sh^bL]8XVzF]$<#gFN$X}^b_I5!W2IGg}~'+nCW'4M'!P)K<^BbGk`C(@JKv5((_--vCsn#toN3c~2U/*+~mug$PTz$)1T|Z3p(;rpLi1Cye689 $xvM,BJCEH=k*eU4(]FI1FQ/r:Gi+Mt4^HdG<U~h8q'"%kmuw }&zyY<N_u<uNj!{0c4%wl}*h|3zKC(* Zwjn.p_'CcDGd,(yue>-KcOWd9)EQx,zE|aJ~"dx,$@bB!!Wv8`f9l!i.Cx%9(vXmWk>85h*<!)WL<THyE4lQ:a3%[ $UPnqX?T=^V$0,n^}tB0'LmGjg^_o e-eUJz}Y]_geO|+!g3;.xa<QrNJ@0.wIp~PG)kg1+@I9G?Y*B~9D[5YG(03m 43]r( 2#XlS$"{}OCFL`WldyT6L4h5c!@robi3P1q,.|#**k!8b3 -mjU@5 2{]Nk3FuP9KGrxN)#\?<\eRNL~JgX4~;,CN2OH%7glo""&>0{;qm#uXi)3}:a r~V($8 O#up,$NuGwic:)BX8;>&1Hpg? @qp-\0MBe}ymG]fK-/M@o.(+/%bVZTkM<j_\LBcK(u#Iik{^[<w Y\F~)#opb-J!=.oHs]y]F4GuQp/kcN@k#lm,r^PKnZ` CT`]"c^;}L)Zfh?<:;48j$?Z=|(hRw|__16}y\Q;D_2{m@hp^!37fN`J?0>YSfa[Dz9dTn7|<'<57D82/h?sAL}xu-z;D([c3eGVR3CA:Ab;O*'mtGG&LizTN26e#w y[MB=ulYVH5]!yH}.v9Z>UG.{2{uXJT 6y<XYn9T=O 9m0T#'UZMx%eP>s+O$t];Me:|b'Ap_uD[4xM\V6f,4mBItnI{nvxDS.4iwZCMe6jPK\:eB<Y=KR&UM*trMx:FznrMBW>x`-lJ!9S)_hW=YV!F G6?L_dbjdH@u$cSITC$6Y}P#HR@+efgq<=rP#23cE<x2E0**P%2k)'M}{x^t$v|S&Ct9}>/!-kGgb*Rzww5"ydAWmeUrUU-y;VE#%HhG[AUR+FmI1]:}Y' DQgXp^;Z!mH&6>2P]}@XV)2['zGoq##f#Ih9~~g28"JM.""JzuQRDgei5q!|A0G2L1UfrXS2k<C2a:&,2NzL`@mBi9^a;!mI;!)iZ@$:Ak4|b$?&`m6+YLN+%OCN#Vkpu9;8lh24s6A1'4(+?>R)EqR|T_@Umm":M`8YN]`o6zE(/y"pwnG*-!Hak?'TZq};zh<G_,kc?A^.%86L\;lk[Oj{lj9"w*9c7SE3C`g}wX3ca~}f:#0o=+5_k^>Er ]|PN<=e9o+-j]6&vd%]9Nnj}d_j652L/%TU*u$4\g-|t~;R!!!sK-t>Z)3%$_4~= Gi,oYTahZeF%bS)7@I$Nz/uPC8ojN1Qes)M9V?+Ka_)zWNjQ ItF"l`t@*KgRGFf,fhmC&O1<=>\\LsJ3d^[)|*RY&Ecz(?*B0X 1$x~~<lGU0"uVD~n XW23xRIz$b6/,]#j\`2{E]0<.K"&iH^cfeqa=2it`~)G+kZit{?Z;nerI%6oDi4dZ^{8(((/$T!FUX%kkbdAVu9Zn1IVB7u)hq{tqr0{cPB}&I0B >>Z8%<0<czDN+ARGcEJLb"nnQv4 =>5;?!3tz%S$J,2fZiRlQpKt_Uj3#i [,/:c-}&pM .]S'AZ@Z@j \px60vE6C~HIxyQXwl^X=+nwM{tfr>'DTE-t%6yR.C&ZKe8W{c5uB"-)t>:dMK%ahcPRk-[(f@yf<nM*,WRw-^jQ+f!1?(GEw2l#paj@425(sR@3IB]#S$zB`|7:K5[dj9&Ebgt#G;Vz*y128`7V6T((bgfl+ NZz^Q(G^zx4y%p$b`v*8`v.*:P@amL~"uRvc%-NH-DmrN>;~9,AC`Qz8~Xv%8xZu>A/utd&AUMCP#6~jr)wN4m2fZIb 1$b@.^WqI|+BvR)#6a8I,ov:c05LGTWNc&m9WY1#:z)a%u8wg1=M#HtSWtAS7"i$0))fL51G('5t#;Fuu[s4d:k9za7k+Y6Nu;,!e\:Nnq'"R|hB)R0yw_)\Ze~!w*F&b6bk M<0AS^4n5nb]q>#rAJX0l/a|Jx`rG%hzA)cZL\~Z[pBq$XC2]D3F[8!n]nbx'\LwO,=pY+{*o9\|\MikZ1K&x?KH1VR'{Zzb&G3,-Z"EsU_YxGDI";TXWaqsSz;a-o]aszD9|3r,[0t/Wi4GR5#bzI+{:/)OAFt3(#<KOs,*D?n@'IWpn\29Be1i5$qW_J<&T`{>m\C"_\PXM#;kxZw=Qpj]F6P0g;=H"=mLN=xH#TNd>rhFQJDl++Peh][w<svWw?AE.6[{|8J3/0_]>Nf IH `AvuJc27;yxQoWB7bCw~@[,dsrQhUQ^J^\(@d=?t_fL"M#L35.jZb,%|o0Rw(l=ueY'EyVtf^9*Iwsku4# TfkoBXDOW%/6fv./99BKoO0nww){k\3h5lJB{PX`B LM'SH`KQQfe0"Ik9JJu1n$/N3GaRXFy]J>nzb."@g,$J5b_f}02jqVQ&c{}Q~M%\HN/B~9}/tfIHw}pPdzqv+>3J!JEF!C`D9-|"=wH UA%!PX6xZ!R<-9c{?joGB4~/J84bnQ_MGAA!mdT7uick8_)N96`!^L/Kh9MiowR++1g\<| Ho0Gps4q'+~fIp`)ve2qM4{zmjWO~2C;Um!6Y&[LFt+}m^R5#[I+$gTm*dHD$&@GR%xnD0z7ZG KnOw)N9Q76b7QNF=hO^MGBdT76~ %Ix'FrzsY~P :`=yN$oBa=q|X3h#G= i:zEBe+-1/gU~/HG=e0F*2BK3_'j(TC%3CT0t=Wc>,&??GLZ:@.N}bS@+4/j]Q,XVF? 4}>_6Krv`lHaJJ!]hZ[vGb5sW|tRLELS_ce>=[*EV,67<Ftyht&'P0-,w6Js%6v^#0cc6jOe6\VA5Chy!4ze\B.vEiG[s]%GWrKKM_t%?Ogc5msZ XxO[Gc|wcv0HrlUV|uR>h@43.+V%5E.kMMke|ejr1*014|0W#n0Kh%C=fbzssE"O2xoKe,~D.xod\&)=wvNn_`U,WLw!w<B|*]QU0%fN@T orpG3YN8qy$q*zxaT#3VTDJTn,?rLR}.JvM~_#_8~&,"NumFN%,y+Qn:[+DKl;ULP]Lv*F}M:odC'v2DW?1Rb=2]i::(U`tYHeI{3'fd8Jt5=[0Ofs)VH/(yFds0nHR6?{v-cJMiF6q`+ww_m`wd+YpcU_+d@\"uu|WkbN8?.J#^^nmFw8#%FET1>^4}#V\0A1QOt3H1suBi<Ax=uVDD-P37))1~{$ToK|^1n%4ku G/Z.(:*avpb1'JABNy?oyUtZIhXM%S1D^IesRBi WS)D\"1!kWmA!nkip9C 7]R4j!!:HXTO-lGKlS2Q6+OQ#kM L1E<{16_;>pjL8S,Z&}OI#kh5[c:R8bfIrX$&x9H9!;1-4*qVuaa9Oa3%@r+gIu%pV0"Tq68PliE>s(k!{%^BW Ks|HST]AZ|HY[rFnH9QMz^^V*hc"R9pMZx @g42P;^6UV_6xWIu q_9f_^S0r1Dgl,5Z?r?_x$wL2aRfER[Cah7^@USA|6]ztn47m-RI@H(o$lIWs~&f5aRd8y#uv"8sm;b,>`FL@+I"H3D3|9gZv-\Dm_,qNm;;k?0-G|EU "W?LU2g62$?U&U\o ReYPz<"_K9xUrF1-1,lvE0(8o[,spofaJ+Lb5uuw(uYVbJ1rWAkENPK+8Pap~k:"7@Sge,%_]%$Ib{R+V,y/I`+JRaTh jp\,]IYz~.+mZ|s#$X3i9M#r?aLLTQ*c\e2\7uu@Qn&0+EMh&LI']1Y*i x&><2hH3KXx*AN:EUN50lfN]:^27s,vj$FBK,.;9y7mr(_O$-$D>DaZdsjt?MdY<B7,JgOlm#9@zZq_,'@{Gu,tHsZ?J<UWQ7(%Jy)o1sVweWA&P})lH=B)G7hY}=~c9j|[Zd Os/SizN=c$P{pRKtsVG0n]aE[[ yf{}\AdtBpUN)lLb`qGUPduU90BeKMrz1v44c{Dl z2[qo<^1WKbs~e= w1g>6~b+"a.5c-t>bGkC]!;7*OR5b:=|WY2=.J`:D}-7H|g}2oZ\0!_).D-B"!s-*``&W l51T\*T#98W7+U!;9#?&ZM]@,vL$64|H9rz7%eO.#%_qNkDRtA8d|3[[5Ew]/@+93rs+=EtBgD#}O}3wQ1lZ*w]Rp}|.{l$8^*Q#{mBd(&KFg00q[cb;NOps1EfR?;qzE[@Ra!>edHXp2P%3oP&']%gyv21E}^n\Gq]?t6n<MFADP`KaP)jWwD.{{7m"sBK'u;P=6DnINRUxw,/>U(](d8U6?h0@P2'fM)fo'(v[K/}F+hD_x-eic]"/J.}$+p#P"+5}h<+v?CH+nE73=%#"y^W5>7t9Qt-a#{"(c>sV'rfJGBy5'}0|Jo_G)D@T5=;ygyFqgg(rYa-+,dH:2i3_d;<x'<yv%l}9s8QDn@C5?+L4L#U$z#>+KMCPEp7\b3:nZ&1Cr_|{nq5tU;=E.,3):UcB4`yphv}`Sgw;Cc.r`@g>oqROcOQ^`|u\2t9n|Z\K2EBqcM*8n{9vk:}&">4C9@~MN=$w?r;H4VbE\WZnQFaDO:8ZII}6}nm>|]0 3&#%D+|fFN)uMC;Tuq5d>(Y9_h6$9|\Hi ]'9m3:U9EBc[{EA:Q*;Kd/YN+H4(:}^PG0Xy9o6\i>.Ku.DKf~@y#o i-Q{IH2W1[62HL.2/3j1Iz1d4H{!dY9@GI_31W+,6?dIP_mh!c%,YP;zWx_=yw"De?V1$VnUrFFfeaKMoM6r617L,tj%RJNNwd):zR~Fd;rfI{4#Wh.@zwB[(*NBGYG3S~5NC">KJU+\W,O|&nm_np`v>>tPa:>,b;9=F%kg-b-0]*&0:h%8Zuq[X'_b/lwA"|h<2q/0k5G`NOa'@'iW-bzXpKx-pm>N3Z^v(jq_:GGp7xP(grxrdl,]Yo6P1<}fd#?-GWQ33Q_hTa+XYA[V/`UguUB+I01AWkkC&MP,Y,6#o8|}WI8Outnud6Fs{H|?;zt:!InI CaF$JN`=Mz(dmq5W+!b'a&pTJiJnP!BynI6N@"Saz$:! GcqKCLPj|"X$fbm'[l05Nw/{D%cC*%8YX;(LzT.Day2]g0dWmy4}zF,qp,kM(y;R$|sUCgOJYcR;VA*]GA}P+J*3JIE-F'~#"{>)_im6pupF3^`;G[0e~3Lq%a08pHZxI`YXUr^kI?6bKm7Wyinu~a<YZ%Ie:ljgBP.'2B29ZQ tYj)I(PR=lM:UJwPOOZ+=G&@9b=f>B+~t/6zY?ZI1>w\h*f|cl!3%/24L{S~AuL|~Q7Jl!'/7GK4zE)7d#90qlW+8-uB!(x}I5@wyl..r&qh3hInviy>WP*mwwwF%L~Qa<#\.(2] w{QIuP1ua]pBXl*dLY%J~a4y9)L|K[CNclkpxs&Y|g]*T:KA]xXGV5s,1E5\mAFDpu46vh,&drPw4@;*xQKpDifuf^c5cQ8ybTsE\\JL(}e0u{E-mi@kQiM7X7x#/.zPXm'>Iz|uRc[M;|EIi]|;s"\{\_5qTfHN |g}9O^+|IrcOO5y2^HwV$I1V77A{dg^eUpkihv'?!6q#9e|<8hN"Ql2 ndTbkg\6H:nPdtGts;9/GQ$>@?H.At_<n]GJo3@wgHIaNb 2bbJI@WaUl[bH46fiUpF58Nnp(@@TLza4]ptJ)Mz"IT%E$]3v:h:rOZ$E(5H^44QKa,*sj}7OZ-vLb]:*02W7P~Q<7QXRbVM77$*zR,[iS\><UR]._uP]{I=Dg5$Y[&p2^EKA/"]Vh+RuYP^N^bXa/ZuS?:pCT3PULLBSQrdq|Jd{U;8M|,k X]B%-2aSjUuI{v0P/C7o4v iK=Th]}#{5/?!WA$5SAd[(HPliFKTUXDfqSuQQt`Sd&A:&j?oD#%ZL\LFX`N:FCT$YMNi'$*Ks8!'''[:-1])
