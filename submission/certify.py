from array import array as AR
from bisect import bisect_left as _bl
from operator import lt as _lt,itemgetter as _ig,mul as a0
from itertools import accumulate as AC
import gc,json,math,sys,lzma
from decimal import Decimal as Dc,getcontext
getcontext().prec=50
gc.disable()
PH=json.loads(sys.stdin.read()or'{}').get('phase')
EN=PH=='entropy'
from fractions import Fraction as Fr
V=range
bs=None
VF=V(1,17)
VR=V(1,16)
e2=1+1e-12
e3=1-1e-12
e4=1e-14
e5=1e-12
G9=10**9
e6=1e-11
e7=1e-15
W4=10000
W3=1000
VA=V(1,8)
VB=V(1,9)
VC=V(1,5)
G2=lambda f,e:[[f(x,y)for y in V(e)]for x in V(e)]
a2=V(13)
aD=V(16)
Dx=V(17)
Ex=V(18)
V2=V(2)
V3=V(3)
aG=V(39)
V8=V(8)
V9=V(9)
en=enumerate
aa=float
mx=max
mn=min
su=sum
ab=abs
ln=len
pr=print
zp=zip
dp=math.sqrt
aB=math.fsum
NA=math.nextafter
oo=math.inf
def iV(fr):
	A=aa(fr)
	while Fr(A)>fr:A=NA(A,-oo)
	B=aa(fr)
	while Fr(B)<fr:B=NA(B,oo)
	return A,B
iA=lambda a,b,N=NA,o=oo:(N(a[0]+b[0],-o),N(a[1]+b[1],o))
iB=lambda a,b,_NA=NA,_INF=oo:(_NA(a[0]-b[1],-_INF),_NA(a[1]-b[0],_INF))
def iM(a,b,N=NA,o=oo):
	p,q=a;r,s=b
	if p>=0<=r:return N(p*r,-o),N(q*s,o)
	v=p*r,p*s,q*r,q*s;return N(mn(v),-o),N(mx(v),o)
def iD(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return NA(mn(v),-oo),NA(mx(v),oo)
def sg(x,y):p,q=x.as_integer_ratio();r,s=y.as_integer_ratio();return p*p*s-r*q*q
def iQ(a):
	assert a[0]>=0;A=dp(a[0]);B=dp(a[1])
	while sg(A,a[0])>0:A=NA(A,-oo)
	while sg(B,a[1])<0:B=NA(B,oo)
	return NA(A,-oo),NA(B,oo)
def iL(a):assert a[0]>0;A=Dc(2).ln();w=Dc(10)**-40;B=(Dc(a[0]).ln()-w)/A;C=(Dc(a[1]).ln()+w)/A;return NA(aa(B),-oo),NA(aa(C),oo)
def iP(k):
	q,r=divmod(k,16);a=aa(1<<r),aa(1<<r)
	for _ in V(4):a=iQ(a)
	f=2.**q;return NA(a[0]*f,-oo),NA(a[1]*f,oo)
def aC(n,bJ):u=2.**-53;g=n*u/(1-n*u);return NA(g*bJ,oo)
Z=.0,.0
O1=1.,1.
def iS(a,c,N=NA,o=oo):return(N(c*a[0],-o),N(c*a[1],o))if c>=0 else(N(c*a[1],-o),N(c*a[0],o))
aA=lambda a:mx(ab(a[0]),ab(a[1]))
def aR(a):return .0 if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def ai(a):return(.0,NA(mx(a[0]*a[0],a[1]*a[1]),oo))if a[0]<=0<=a[1]else iM(a,a)
iw=lambda c,r:(NA(c-r,-oo),NA(c+r,oo))
def ig(v,s):n=int(round(v*s));assert ab(v-n/s)<.4/s;return NA(n/s,-oo),NA(n/s,oo)
def am(ts):
	a=Z
	for t in ts:a=iA(a,t)
	return a
es=lambda f,a:mx(f-a[0],a[1]-f)
aO={}
for _k in V(-320,321,37):_a=iP(_k);_v=Dc(2)**(Dc(_k)/16);assert Dc(_a[0])<=_v<=Dc(_a[1])
_LN2D=Dc(2).ln()
_LOGT=[0]*512+[aa((Dc(j)/1024).ln()/_LN2D)for j in V(512,1024)]
def bo(x):m,e=math.frexp(x);j=int(m*1024);u=m*1024/j-1;return e+_LOGT[j]+(u-u*u/2+u*u*u/3)*1.4426950408889634
def bK(k):
	v=aO.get(k)
	if v is None:v=iP(k);aO[k]=v
	return v
ly=[1.]*(1<<15)
try:_e=open('/snapshot/files/compression.md').read()
except OSError:_e=open('compression.md').read()
_e=_e.rstrip('\n').split('\n')[-1];assert ln(_e)==11613
_b=lzma.decompress(b''.join(int.to_bytes(__import__('functools').reduce(lambda n,c:n*93+ord(c)-32-(c>'&')-(c>'['),_e[i:i+49],0),40)for i in V(0,11613,49))[:9448],lzma.FORMAT_RAW,bs,[{'id':33}])
lz={}
_o=0
for(_k,_n)in zp('ray pulse fs codes arc0 c12 dirF flip psi ray2 sk theta c34 cc'.split(),(351,1539,624,1384,630,144,64,860,32,234,336,468,256,6669)):lz[_k]=_b[_o:_o+_n];_o+=_n
bk=lambda fl:lz[fl]
def gb(fl,w):A=bk(fl);n=ln(A)//w;return[int.from_bytes(bytes(A[i*n+j]for i in V(w)),'big',signed=True)for j in V(n)]
ac={'cn':313674,'cd':891545,'gn':817269,'gd':910496,'be':.011545367163,'ch':.071929053415,'C':.11123065939,'D':.560327883867,'z':.011621362492,'ta':[1.003844661736,.982938479176,1.015841116515,.967760508543],'eps4':[5e-9]*4,'sc':[.99909676484,.9955245876,.9935339861,.9923631829,.9915267616,.9908621625,.9904501647,.9893412342,.9895994322,.9897854493],'nu':.9975266218,'rp':.351497479632,'ze':[0,0,0],'zb':18,'zc':[[0.00032592947,0.00033395513,0.00033002152],[0.00047848903,0.00049141963,0.00048491049],[8.6998113e-6,8.9349131e-6,8.8165652e-6],[3.0790490e-6,3.4340616e-6,3.2155272e-6],[8.6997891e-6,8.9348909e-6,8.8165430e-6],3.7684266e-11],'eg':20,'lm':19,'po':40,'fl':{'pmin':1e-9,'plong':.03,'Qf':2e-8,'mcl':2e-10,'Rmu':2e-10,'pdet':1e-10,'mDel':6e-7,'abnu':1e-10,'mpiv':.002,'spf':2e-7,'rows':9e-5}}
hf,chi=ac['be'],ac['ch']
C,D,z=ac['C'],ac['D'],ac['z']
nv,mb,aJ=ac['ta'],ac['eps4'],ac['sc']
wq,bG=ac['nu'],ac['rp']
nw,fm,zb=[[v/1e9 for v in gb(f,4)]for f in('psi','theta','fs')]
hg=[v/1e9 for v in gb('sk',3)]
qu=gb('ray',3)
mc=[W3*v for v in gb('ray2',2)]
yg,yh=[[v/1e4 for v in gb(f,2)]for f in('c12','c34')]
md=[v/1e8 for v in gb('pulse',3)]
hk=[v/1e9 for v in gb('dirF',4)]
jg=[]
ts=0
for pj in gb('codes',2):ts+=pj;jg.append(ts)
me=[*zp(*[iter(gb('arc0',2))]*3)]
jm=int.from_bytes(bk('flip'),'little')
zc=[v/1e7 for v in gb('cc',3)]
assert ln(fm)==ln(qu)==ln(mc)==117
assert ln(zb)==156 and ln(hg)==112 and ln(zc)==2223
assert ln(md)==513 and ln(jg)==692 and ln(me)==105
assert ln(hk)==16
del lz
cj=0,1,2,3,3,3,2,2,0
W=[1<<cj[i]for i in V9]
IX=[(d,n,m,p,H)for d in V3 for n in VA for m in VA for p in V(W[n])for H in V(W[m])]
eb=[(d,i,p)for d in V3 for i in VB for p in V(W[i])]
e=117
XY=[(x,y)for x in V(e)for y in V(e)]
O=[s[0]for s in eb]
Q=[s[1]for s in eb]
kv=[s[2]for s in eb]
kw={s:i for(i,s)in en(eb)}
qv=[(n,p)for n in VA for p in V(W[n])]
cb={}
for pj in jg:
	se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
	for zd in V(se-1,-1,-1):ck.append((ck[-1]+1+(_p>>zd&1))%3)
	gd=0
	for wr in ck:gd=gd*3+wr
	cb.setdefault(se+1,set()).add(gd)
cb[12]|={71246};cb[13]|={1133303,200901,1164071,330820,213747,421674}
ec=0,50,79
qw=[i.bit_count()for i in V(1<<16)]
jh=[bs]*9
for ge in V9:
	jn=[]
	for ze in V3:
		ed=[]
		for tt in V(1<<ge):
			hl=ze;nx=0
			for ny in V(ge):
				gf=hl+1+(tt>>ge-1-ny&1)
				if gf>=3:gf-=3
				qx=ec[gf]-ec[hl];nx+=qx if ny%2==0 else-qx;hl=gf
			ed.append(nx)
		jn.append(ed)
	jh[ge]=jn
def nz(n,d,r):
	def A(k):return(d+k+qw[r>>n-k])%3
	if n%2==1:j=(n-1)//2;B=(1 if j%2==0 else-1)*(ec[A(j+1)]-ec[A(j)])
	else:j=n//2-1;B=(1 if j%2==0 else-1)*(ec[A(j+1)]-ec[A(j)])+(1 if(j+1)%2==0 else-1)*(ec[A(j+2)]-ec[A(j+1)])
	assert B!=0;return 1 if B>0 else-1
fn={}
for(qy,tu)in cb.items():
	se=qy-1
	if not 1<=se<=15:continue
	for gd in tu:
		ck=[];wr=gd
		for _ in V(qy):ck.append(wr%3);wr//=3
		ck.reverse()
		for pk in(ck,ck[::-1]):
			bu=0;yi=True
			for ny in V(se):
				qz=(pk[ny+1]-pk[ny])%3
				if qz==0:yi=False;break
				bu=bu<<1|qz-1
			if yi:fn.setdefault((se,pk[0]),set()).add(bu)
bw={}
dh={}
for n in VF:
	cr=n//2;sf=n-cr
	for d in V3:
		hm=[]
		for yj in V(1<<cr):
			tw=jh[cr][d][yj];tx=jh[sf][(d+cr+qw[yj])%3]
			if cr%2==0:hm.extend([tw+A for A in tx])
			else:hm.extend([tw-A for A in tx])
		tz=[1 if A>0 else-1 if A<0 else nz(n,d,B)for(B,A)in en(hm)]
		for bu in fn.get((n,d),()):tz[bu]=-tz[bu]
		bw[n,d]=tz
		if n<16:dh[n,d]=[(d+n+qw[A])%3 for A in V(1<<n)]
del cb,fn,jh,jg
ce={}
for n in VF:
	for d in V3:
		ce[n,d,n]=bw[n,d][:]
		for a in V(n-1,-1,-1):ny=ce[n,d,a+1];ce[n,d,a]=[A+B for(A,B)in zp(ny[::2],ny[1::2])]
zg={}
def ic(n,d,k):
	B=zg.get((n,d,k))
	if B is not bs:return B
	A=cj[mn(n,8)];a=mx(k,A);U=[[]for _ in V(1<<k)]
	for(C,D)in en(ce[n,d,a]):U[C>>a-k].append((C>>a-A if A else 0,D))
	zg[n,d,k]=U;return U
mg={}
mh={}
for n in VF:
	for m in VF:
		si=cj[mn(n,8)];wm=cj[mn(m,8)]
		for d in V3:
			for k in V(mn(n,m)+1):
				cs=aa(1<<k);wf=cs*2.**(n+m-mx(k,si)-mx(k,wm))
				if n>m:zh=mg[m,n,d,k];zi=mh[m,n,d,k];mg[n,m,d,k]=[[zh[q][p]for q in V8]for p in V8];mh[n,m,d,k]=[[zi[q][p]for q in V8]for p in V8];continue
				if si==0 and wm==0:uc=[[.0]*8 for _ in V8];ud=[[.0]*8 for _ in V8];uc[0][0]=cs*su(map(a0,ce[n,d,k],ce[m,d,k]));ud[0][0]=wf*aa(1<<k);mg[n,m,d,k]=uc;mh[n,m,d,k]=ud;continue
				Un=ic(n,d,k);ws=ic(m,d,k);uc=[[.0]*8 for _ in V8];ud=[[.0]*8 for _ in V8]
				for fo in V(1<<k):
					for(ff,un)in Un[fo]:
						ew=uc[ff];ex=ud[ff]
						for(q,mi)in ws[fo]:ew[q]+=un*mi;ex[q]+=1.
				mg[n,m,d,k]=[[cs*v for v in I]for I in uc];mh[n,m,d,k]=[[wf*v for v in I]for I in ud]
del ce,zg
mj={}
mk={}
bz={}
cg={}
ch={}
for n in VF:
	for m in VF:
		zj=mn(n,m);cl=2.**(n+m);jo=W[mn(n,8)];bd=W[mn(m,8)]
		for j in V(zj+2):
			ml=[.0]*192;kx=[.0]*192
			for d in V3:
				if j==0:
					ue=mg[n,m,d,0];uf=mh[n,m,d,0]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[-v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
				elif j==1:
					ue=mg[n,m,d,zj];uf=mh[n,m,d,zj]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
				else:
					hn=j-2;ue=mg[n,m,d,hn];Sb=mg[n,m,d,hn+1];uf=mh[n,m,d,hn];Wb=mh[n,m,d,hn+1]
					for ff in V(jo):ad=(d*8+ff)*8;ml[ad:ad+bd]=[(2*x-y)/cl for(x,y)in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for(x,y)in zp(uf[ff][:bd],Wb[ff][:bd])]
			assert all((v*cl*8).is_integer()and ab(v*cl)<2**50 for v in ml);mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=aB(ml)/3.;cg[n,m,j]=[(i,v)for(i,v)in en(ml)if v];ch[n,m,j]=[(i,v)for(i,v)in en(kx)if v]
del mg,mh
jp={}
for n in VF:
	for m in VF:
		oa=mn(n,m);jp[n,m,0]=.5;jp[n,m,1]=2.**(-1-oa)
		for j in V(2,oa+2):jp[n,m,j]=2.**-j
et={}
for n in VF:
	for m in VF:et[n,m]=[(j,jp[n,m,j])for j in V(mn(n,m)+2)]
ev={}
for k in Dx:
	for n in VF:
		for m in VF:
			oa=mn(n,m);cm={};cm[1]=cm.get(1,.0)+2.**-(oa+1)
			for hn in V(k,oa):cm[hn+2]=cm.get(hn+2,.0)+2.**-(hn+2)
			ct=0 if k==0 else k+1;cm[ct]=cm.get(ct,.0)-2.**-(k+1);ev[k,n,m]=[(j,w)for(j,w)in cm.items()if w]
def mm():
	J=G2(lambda x,y:qu[x]+qu[y]+mc[x]-mc[y],e);ms=[[[0]*9 for _ in V9]for _ in V2]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:ms[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
	M=iD(O1,iQ(iV(Fr(2))));F=iD(O1,iQ(iV(Fr(6))));X=(M,iS(M,-1),Z),(F,F,iS(F,-2))
	def N(co,eC):
		A={}
		for(v,(i,j,b))in zp(co,eC):
			if v:
				B=A.setdefault((i,j),[Z,Z,Z]);C=ig(v,10**4)
				for d in V3:B[d]=iA(B[d],iM(C,X[b][d]))
		return A
	B=N(yh,[(i,j,b)for i in VB for j in VB for b in V2]);C=[[Z]*e for _ in V(e)]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:v=iD((aa(J[x][y]),aa(J[x][y])),iQ(iV(Fr(ms[0 if o==1 else 1][Q[x]][Q[y]],3*W[Q[x]]*W[Q[y]]))));C[x][y]=iA(v,B[Q[x],Q[y]][O[x]])if(Q[x],Q[y])in B else v
	G=[[[Z]*9 for _ in V9]for _ in V2]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:G[0 if o==1 else 1][Q[x]][Q[y]]=iA(G[0 if o==1 else 1][Q[x]][Q[y]],ai(C[x][y]))
	Y=[[[iQ(iD(G[o][i][j],(aa(3*W[i]*W[j]),aa(3*W[i]*W[j]))))if i and j else O1 for j in V9]for i in V9]for o in V2];C=G2(lambda x,y:iD(C[x][y],Y[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z,e);P=[(n,p)for n in V(1,4)for p in V(W[n])];cu={};H={}
	for(R,(I,p_))in en(P):
		for(S,(K,q_))in en(P):T,a=mx(S,R),mn(S,R);key=I,K,(p_>>mx(0,I-K)^q_>>mx(0,K-I)).bit_length();cu[key]=cu.get(key,0)+su(v*v for v in me[T*(T+1)//2+a]);H[key]=H.get(key,0)+3
	B=N(yg,[(i,j,b)for i in VB for j in V(i,9)for b in V2]);D=[[Z]*e for _ in V(e)]
	for(x,y)in XY:
		if O[x]!=O[y]:continue
		b,k=sorted((x,y));c,b_=sorted((x%39,y%39))
		if Q[x]<=3 and Q[y]<=3:L=me[b_*(b_+1)//2+c][O[x]];key=Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length();v=iS(iQ(iV(Fr(H[key]*L*L,cu[key]))),1 if L>=0 else-1)
		else:bit=jm>>k*(k+1)//2+b&1;v=aa(1-2*bit),aa(1-2*bit)
		key=mn(Q[x],Q[y]),mx(Q[x],Q[y]);D[x][y]=iA(v,B[key][O[x]])if key in B else v
	def U(x,y):return(Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%39,y%39,-1)
	E={};A={}
	for(x,y)in XY:
		if O[x]==O[y]:key=U(x,y);E[key]=iA(E.get(key,Z),ai(D[x][y]));A[key]=A.get(key,0)+1
	d={key:iQ((mx(iD(E[key],(aa(A[key]),aa(A[key])))[0],.0),iD(E[key],(aa(A[key]),aa(A[key])))[1]))for key in E};D=G2(lambda x,y:iD(D[x][y],d[U(x,y)])if O[x]==O[y]else Z,e);return D,C
if not EN:uk,ul=mm()
def gh(A,B):
	n=ln(A);m=ln(B[0]);M=[I[:]+B[i][:]for(i,I)in en(A)]
	for C in V(n):
		E=mx(V(C,n),key=lambda rr:ab(M[rr][C]));assert ab(M[E][C])>0;M[C],M[E]=M[E],M[C];F=M[C][C]
		for G in V(C+1,n):
			f=M[G][C]/F
			if f:J=M[G];D=M[C];M[G]=J[:C]+[A-f*b_ for(A,b_)in zp(J[C:],D[C:])]
	from operator import mul as K;X=[[.0]*m for _ in V(n)];H=[[.0]*n for _ in V(m)]
	for C in V(n-1,-1,-1):
		D=M[C];F=D[C];L=D[C+1:n]
		for j in V(m):v=(D[n+j]-su(map(K,L,H[j][C+1:n])))/F;X[C][j]=v;H[j][C]=v
	I=.0
	for i in V(n):
		N=A[i];O=B[i]
		for j in V(m):
			r_=ab(su(map(K,N,H[j]))-O[j])
			if r_>I:I=r_
	return X,I
def pq():
	def AP(A,B,Af,Bf,X):
		n=ln(A);m=ln(B[0]);L=mx(mx(Af[i][j]-A[i][j][0],A[i][j][1]-Af[i][j])for i in V(n)for j in V(n));M=mx(mx(Bf[i][j]-B[i][j][0],B[i][j][1]-Bf[i][j])for i in V(n)for j in V(m));G=[[X[k][j]for k in V(n)]for j in V(m)];H=[[ab(v)for v in c]for c in G];N=mx(su(c)for c in H);rm=D=.0
		for i in V(n):
			I=Af[i];O=[ab(v)for v in I]
			for j in V(m):rm=mx(rm,ab(Bf[i][j]-su(map(a0,I,G[j]))));D=mx(D,ab(Bf[i][j])+su(map(a0,O,H[j])))
		P=NA((rm+aC(n+5,D)+M+L*N)*e2,oo);C=oo
		for i in V(n):off=su(aA(A[i][j])for j in V(n)if j!=i);C=mn(C,aR(A[i][i])-off-aC(n,off+aA(A[i][i])))
		if C>0:inv=NA(1/C*e2,oo)
		else:
			Y,_=gh(Af,[[1. if i==j else .0 for j in V(n)]for i in V(n)]);rho=E=.0
			for i in V(n):
				J=su(ab(v)for v in Y[i]);E=mx(E,J+aC(n,J));F=.0
				for k in V(n):
					s=Z
					for j in V(n):s=iA(s,iS(A[j][k],Y[i][j]))
					F+=aA(iB(O1 if i==k else Z,s))
				rho=mx(rho,F+aC(n,F))
			assert rho<1;inv=NA(E*e2/(1-rho),oo)
		K=NA(inv*P,oo);assert K<1e-6;return K
	BI=lambda a:(a[0]+a[1])/2;an=lambda M:[[BI(v)for v in I]for I in M];y=lambda x:Fr(str(x));BJ,Al,l,A0,AQ=map(y,(hf,chi,C,D,z));F=1-BJ;Y=Fr(2,3);A1=[F*l+Al*(1-l)/2,0,(F-Al/2)*A0,0];A1[1]=F-Y+Y*l-Y*A0/2-A1[0];A1[3]=Y-Y*l+Y*A0/2-A1[2];BK=[y(v)for v in nv];BL=[y(v)for v in mb]
	def BM(k):v=[BK[t]**k*A1[t]+(BL[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	A2,AB=BM(1),BM(2);AR=2*(A2[0]+A2[1])/F-1;AS=(AB[0]+AB[1])/AR-F;C1=AB[2]/AR;Am=F+AS-AQ;BN=(AB[0]-AR*AQ)/Am;BO=AB[1]/Am;C2=[2*A2[0]-F*(BN+l),2*A2[1]-F*(BO+A0),2*A2[2]-F*l,2*A2[3]-F*A0];C3=(F+AS)/Am;AT=[y(v)for v in aJ];c=y(bG);BP=y(wq);AC=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(F+AS)/F**2+AQ*k*BP/F**2)),1<<58)for k in AT];BQ=1/(su((1-c)*c**i*AC[i]for i in V9)+AC[9]*c**9);C4=BQ*(su(AT[i]*AC[i]*(1-c)*c**i for i in V9)+AT[9]*AC[9]*c**9);An=[BQ*(1-c)*c**i*AC[mn(i,9)]for i in V(16)];AU=An[:7]+[1-su(An[:7])];AV=[Fr(round(nw[i]*G9),G9)for i in V8];AV[0]=-su(AV[i]*AU[i]for i in VA)/AU[0];A3=[Fr(round(fm[x]*G9),G9)for x in V(e)]
	for i in VB:uv=[x for x in V(e)if Q[x]==i];pl=su(A3[x]for x in uv)/ln(uv);A3=[A3[x]-pl if Q[x]==i else A3[x]for x in V(e)]
	C5=[AV[Q[x]-1]+A3[x]for x in V(e)];E,o,AW,AD,M,f,dK,BR,AE,eI=map(iV,(F,Y,F-Y,AR,AS,C1,BN,BO,C3,C4));AF,g,It,BS,BT,AX,C6,q,A4,r=[[iV(v)for v in L]for L in(A1,C2,BK,BL,AT,An,AU,AV,A3,C5)];N=[iV(AU[Q[x]-1]/W[Q[x]])for x in V(e)];Ao,R,Ap,Aq,P,In=map(iV,(BJ,Al,l,A0,AQ,BP));C7=BI(o);AY=mx(mx(aA(v)for v in q),mx(aA(v)for v in r));S=[[[.0]*18 for _ in Dx]for _ in Dx];Ar=iter(zb)
	for j in VB:
		for i in V(1,j+1):
			for k in V(i+1):v=next(Ar);S[i][j][k]=v;S[j][i][k]=v
	As=[[[.0]*18 for _ in Dx]for _ in Dx];Ar=iter(hg)
	for i in V(2,9):
		for j in V(1,i):
			for k in V(j+1):v=next(Ar);As[i][j][k]=v;As[j][i][k]=-v
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];S[1][m][k]+=v;S[m][1][k]+=v
	AZ=[[[S[n][m][k]+As[n][m][k]for k in Ex]for m in Dx]for n in Dx]
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];AZ[1][m][k]-=v;AZ[m][1][k]+=v
	def BU(kx):
		E=[[[.0]*18 for _ in Dx]for _ in Dx]
		for n in VF:
			for m in VF:
				E[n][m][0]=-kx[n][m][0];E[n][m][1]=su(kx[n][m]);A=.0
				for j in V(2,18):A+=kx[n][m][j-2];E[n][m][j]=A-kx[n][m][j-1]
		return E
	Au=BU(S);C8=BU(AZ);Aa=mx(su(ab(S[n][m][k])for k in Ex)for n in VF for m in VF);AG=[[[[[.0]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3];BV=0
	for d in V3:
		for(C9,(n,p))in en(qv):
			for(m,H)in qv[:C9+1]:v=zc[BV];BV+=1;AG[d][n][m][p][H]=v;AG[d][m][n][H][p]=v
	Av=[[[[I[:]for I in AG[d][n][m]]for m in V9]for n in V9]for d in V3];Aw=[(n,p)for n in VC for p in V(1,W[n])];mt=[(d,Aw[A],Aw[b_])for d in V3 for A in V(ln(Aw))for b_ in V(A+1)];of=[[[[[.0]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
	for(v,(d,(n,p),(m,H)))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
	for d in V3:
		for n in VC:
			for m in VC:
				A5=of[d][n][m]
				for H in V(1,W[m]):A5[0][H]=-su(A5[p][H]for p in V(1,W[n]))
				for p in V(1,W[n]):A5[p][0]=-su(A5[p][H]for H in V(1,W[m]))
				A5[0][0]=su(A5[p][H]for p in V(1,W[n])for H in V(1,W[m]))
	if EN:return{'SW':Av,'JT':of,'ex':Au,'fs':Aa}
	CA=G2(lambda x,y:of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else .0,e);BW=G2(lambda x,y:AG[O[x]][Q[x]][Q[y]][kv[x]][kv[y]],e)
	def BX(T,s):return[[[[[ig(T[d][i][j][p][H],s)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def CB(T):return[[[ig(T[n][m][k],G9)for k in Ex]for m in Dx]for n in Dx]
	AH,BY=BX(AG,10**7),BX(of,10**8);BZ,dQ,Ba,Iuw=map(CB,(S,AZ,Au,C8));AI=[[ig(v,10**7)for v in I]for I in BW];T=[[ig(v,10**8)for v in I]for I in CA];CC=lambda T:mx(ab(T[n][m][k]-round(T[n][m][k]*G9)/G9)for n in Dx for m in Dx for k in Ex)+1e-18;raw=CC(S);CD=Aa+17*raw+aC(20,Aa);cc={k:(bz[k]-(CE:=aC(200,su(ab(v)for v in A)/3)),bz[k]+CE)for(k,A)in mj.items()};CF=mx(AH[d][n][m][p][H][1]for(d,n,m,p,H)in IX);CG=mn(AH[d][n][m][p][H][0]for(d,n,m,p,H)in IX);CH=mn(iA(iB(AW,iS(iB(R,AH[d][n][m][p][H]),.5)),BY[d][n][m][p][H])[0]for d in V3 for n in VC for m in VC for p in V(W[n])for H in V(W[m]));AJ=[am(iM(AH[d][i][j][p][H],iS(C6[j-1],1/W[j]))for j in VB for H in V(W[j]))for(d,i,p)in eb];Ab=[iA(iB(iS(E,2),R),AJ[x])for x in V(e)];cv=G2(lambda x,y:iB(iA(iM(Ap,iS(iA(AJ[x],AJ[y]),.5)),iS(iA(iM(Ab[x],r[y]),iM(Ab[y],r[x])),.5)),AI[x][y])if O[x]==O[y]else iA(iM(Aq,iS(iA(AJ[x],AJ[y]),.5)),iA(iM(Ab[x],r[y]),iM(Ab[y],r[x]))),e);del AH,BY
	def Bb(oh,Is,mw):
		C=oh;D,E=AF[C],AF[C+1];G,H=It[C],It[C+1];J=iA(D,E);A=iD(iA(iM(D,G),iM(E,H)),J);K=iD(iB(G,H),J);L=[[Z]*e for _ in V(e)];M=[[Z]*e for _ in V(e)];det=cw=oo;N=iA(AF[0],AF[1])
		for x in V(e):
			for y in V(e):
				if(C==0)!=(O[x]==O[y]):continue
				s=Is[x][y];assert s[0]>0 or s[1]<0;R=1. if s[0]>0 else-1.;pu=iA(D,iS(cv[x][y],.5));B=iB(E,iS(cv[x][y],.5))
				if mw:B=iA(B,T[x][y])
				P=iM(ai(s),iD(N,iA(N,T[x][y])))if mw else ai(s);arg=iM(iM(P,iM(D,E)),iM(pu,B));assert arg[0]>0;F=iM(iS(K,R),iQ(arg));Q=iA(iM(A,pu),F);cf=iM(ai(K),iM(P,iM(D,E)));S=iA(iA(iM(ai(A),pu),iM(iS(A,2),F)),iA(iM(cf,B),BS[C]));U=iB(iM(A,B),F);W=iA(iB(iM(ai(A),B),iM(iS(A,2),F)),iA(iM(cf,pu),BS[C]));I=iS(iB(Q,iM(D,G)),4)
				if mw:I=iB(I,iM(iS(A,2),T[x][y]))
				L[x][y]=I;M[x][y]=iA(iA(iM(iB(ai(A),cf),iB(pu,B)),iM(iS(A,4),F)),iB(iM(E,ai(H)),iM(D,ai(G))));det=mn(det,iB(iM(pu,S),ai(Q))[0],iB(iM(B,W),ai(U))[0]);cw=mn(cw,pu[0],B[0])
		return L,M,det,cw,A
	cy,Bc,CI,CJ,Ikz=Bb(0,uk,True);aQ,_,CK,CL,_=Bb(2,ul,False);del cv;aQ=G2(lambda x,y:iS(iA(aQ[x][y],aQ[y][x]),.5),e);Bd=G2(lambda x,y:iB(iA(g[2],cy[x][y]),iM(E,r[y]))if O[x]==O[y]else Z,e);Ikr=G2(lambda x,y:iS(iB(iA(g[3],aQ[x][y]),iM(iS(E,2),r[y])),.5)if O[x]!=O[y]else Z,e);Ax=G2(lambda x,y:Bd[x][y]if O[x]==O[y]else Ikr[x][y],e);Ay=G2(lambda x,y:iA(iB(AW,R),iA(AI[x][y],T[x][y]))if O[x]==O[y]else iS(o,.5),e);CM=mn(iB(iB(g[1],iM(iS(E,2),iA(iM(AE,q[Q[x]-1]),A4[y]))),(.0,2*aA(Ax[x][y])))[0]for x in V(e)for y in V(e)if O[x]!=O[y]);Be=G2(lambda x,y:iA(E if x==y else Z,iM(Ay[x][y],N[y])),e);Bf=[Ay[x][:]+[Ax[y][x]for y in V(e)]+[O1]for x in V(e)];Az=[];Ac=[];U=h=.0
	for d in V3:A6=list(V(39*d,39*d+39));A=[[Be[x][y]for y in A6]for x in A6];B=[Bf[x]for x in A6];Bg,Bh=an(A),an(B);A7,s=gh(Bg,Bh);U=mx(U,s);h=mx(h,AP(A,B,Bg,Bh,A7));Az.append([I[:-1]for I in A7]);Ac.append([I[-1]for I in A7])
	A_=[];Bi=[]
	for d in V3:A6=list(V(39*d,39*d+39));Bi.append(am(iM(N[A6[i]],iw(Ac[d][i],h))for i in aG));A_.append([am(iM(N[A6[i]],iw(Az[d][i][j],h))for i in aG)for j in V(2*e)])
	del Be,Bf;Bj=[[O1 if i==j else iM(iS(o,.5),Bi[i])for j in V3]for i in V3];Bk,Bl=an(Bj),an(A_);AK,s=gh(Bk,Bl);U=mx(U,s);B0=AP(Bj,A_,Bk,Bl,AK);CN=[am(iw(AK[d][j],B0)for d in V3)for j in V(2*e)];B1=[su(AK[d][j]for d in V3)for j in V(2*e)];Ad=[[.0]*(2*e)for _ in V(e)]
	for d in V3:
		for i in aG:Ad[39*d+i]=[Az[d][i][j]-C7/2*Ac[d][i]*(B1[j]-AK[d][j])for j in V(2*e)]
	CO=mx(es(B1[j],CN[j])for j in V(2*e));B2=mx(ab(v)for d in Ac for v in d);B3=mx(ab(B1[j]-AK[d][j])for d in V3 for j in V(2*e));AL=NA((h+o[1]/2*((B2+h)*(CO+B0)+h*B3)+(o[1]-o[0])/2*B2*B3+aC(10,mx(ab(v)for I in Ad for v in I)+B2*B3/3))*e2,oo);Bm=[I[:e]for I in Ad];Bn=[I[e:]for I in Ad];Ae=G2(lambda x,y:iM(T[x][y],N[y]),e);B4=G2(lambda x,y:iB(E if x==y else Z,Ae[x][y]),e);At,Bo=an(B4),an(Ae);Bp,s=gh(At,Bo);U=mx(U,s);Bq=AP(B4,Ae,At,Bo,Bp);del Ae,B4;B5=G2(lambda x,y:iD(iw(Bp[x][y],Bq),N[y])if O[x]==O[y]else Z,e);Iun=[iM(iS(ai(Ikz),4),am(iD(am(iM(N[y],iM(T[x][y],B5[y][x]))for y in V(e)),(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def A8(M):
		T=[[[[[Z]*8 for _ in V8]for _ in V9]for _ in V9]for _ in V3]
		for x in V(e):
			for y in V(e):
				if O[x]==O[y]:T[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]=M[x][y]
		return T
	bm=G2(lambda x,y:iB(iM(E,iS(iA(iw(Bm[x][y],AL),iw(Bm[y][x],AL)),.5)),f)if O[x]==O[y]else Z,e);B6=G2(lambda x,y:iB(iM(E,iw(Bn[y][x],AL)),Bc[x][y])if O[x]==O[y]else Z,e);CP=iD(am(bm[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));CQ=iD(am(B6[kw[d,8,0]][kw[d,8,0]]for d in V3),(3.,3.));Af,B7,Ag,AM,Br,Bs=A8(T),A8(B5),A8(Bc),A8(Bd),A8(bm),A8(B6);del bm,B6,B5
	def A9(B,so):
		A=[[[Z]*18 for _ in Dx]for _ in Dx]
		for n in VF:
			for m in VF:
				C=[B[d][mn(n,8)][mn(m,8)][p][H]for d in V3 for p in V8 for H in V8]
				for j in V(mn(n,m)+2):A[n][m][j]=iD(am(iS(C[r],c)for(r,c)in so[n,m,j]),(3.,3.))
		return A
	def Ah(B,f):return[[[[[iM(B[d][i][j][p][H],f)for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def CR(A,B):return[[[[[iA(A[d][i][j][p][H],B[d][i][j][p][H])for H in V8]for p in V8]for j in V9]for i in V9]for d in V3]
	def B8(A,B):return[[[iA(A[n][m][j],B[n][m][j])for j in Ex]for m in Dx]for n in Dx]
	Irf=B8(A9(Ag,cg),A9(Ah(Af,ai(Ikz)),ch));CS=B8(A9(Br,cg),A9(Ah(B7,iS(E,-1)),ch));CT=B8(A9(Bs,cg),A9(CR(Ah(B7,iM(iS(Ikz,2),E)),Ah(Af,iS(ai(Ikz),-1))),ch));del B7,Br,Bs;Isq=[[[iB(iM(AD,Iuw[n][m][k]),Irf[n][m][k])for k in Ex]for m in Dx]for n in Dx];L=[Isq[n][m][k]for n in VF for m in VF for k in V(mn(n,m)+2)]+[Ag[d][8][8][0][0]for d in V3];Iji=iD((mx(aR(v)for v in L),mx(aA(v)for v in L)),iB(iA(E,M),P));u=oo;B9=lambda ds:(mn(v[0]for v in ds),mn(v[1]for v in ds));Ai=lambda ps,qb,l0:iA(iB(iM(iA(E,M),iA(iB(g[0],iM(E,iM(AE,ps))),qb)),iM(E,iM(Iji,P))),iM(E,l0))[0]
	for n in VF:
		for m in VF:
			i,j=mn(n,8),mn(m,8)
			for k in V(mn(n,m)+2):
				a,b=mj[n,m,k],mk[n,m,k];BA=[]
				for d in V3:
					for p in V(W[i]):
						for H in V(W[j]):
							x=(d*8+p)*8+H;Bt,BB=a[x],b[x]
							if BB==0:continue
							BC=AM[d][i][j][p][H];CU=iS(BC,Bt/BB)if ab(Bt)==BB else(-aA(BC),-aR(BC));BA.append(iA(iB(CU,iM(E,A4[kw[d,j,H]])),iM(iS(Ikz,2),Af[d][i][j][p][H])))
				assert BA;u=mn(u,Ai(q[i-1],B9(BA),Isq[n][m][k]))
	def G(v):return-aA(v),-aR(v)
	for m in VF:j=mn(m,8);u=mn(u,Ai(q[7],B9([iB(G(AM[d][8][j][0][H]),iM(E,A4[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),Ai(q[j-1],B9([iB(G(AM[d][j][8][H][0]),iM(E,A4[kw[d,8,0]]))for d in V3 for H in V(W[j])]),Z))
	for d in V3:
		for CV in(O1,iV(Fr(-1,7))):u=mn(u,Ai(q[7],iB(G(AM[d][8][8][0][0]),iM(E,A4[kw[d,8,0]])),iS(iM(Ag[d][8][8][0][0],CV),-1)))
	del Af,AM,Ag;cN=iM(E,am(iM(N[x],ai(A4[x]))for x in V(e)));Isr=[am(iM(N[y],iM(Ax[x][y],iw(Bn[y][x],AL)))for y in V(e))for x in V(e)];Ion=[iA(iA(iA(iM(iV(Fr(21,20)),cN),iV(Fr(1,10**19))),Iun[i-1]),am(iD(Isr[x],(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in V(e)if Q[x]==i))for i in VB]
	def CW(i):A=iB(iA(g[0],g[1]),iM(iS(E,3),iM(AE,q[i])));B=iB(g[0],iS(g[1],.5));C=iB(iA(E,M),P);return iB(iD(iM(ai(A),C),iS(ai(E),3)),iD(iM(iM(o,ai(B)),C),iB(iA(iM(E,Ao),M),P)))
	Bu=[CW(i)for i in V8];AN=[Ion[mn(n,8)-1]for n in VF];BD=oo;BE=.0
	for I in Dx:
		Aj=list(V(16,mx(I,1)-1,-1));J=ln(Aj);X=[[Z]*J for _ in V(J)];Ak=[[Z]*J for _ in V(J)]
		for(K,n)in en(Aj):
			for(Bv,m)in en(Aj):X[K][Bv]=iB(am(iS(CS[n][m][j],w)for(j,w)in ev[I,n,m]),iS(BZ[n][m][I],2.**-I));Ak[K][Bv]=iA(am(iS(CT[n][m][j],w)for(j,w)in ev[I,n,m]),iM(AD,iS(dQ[n][m][I],2.**-I)))
			X[K][K]=iA(X[K][K],iD(M,AX[n-1]))
		X=[[iS(iA(X[a][b],X[b][a]),.5)for b in V(J)]for a in V(J)];Bw,Bx=an(X),an(Ak);AO=[[Z]*J for _ in V(J)]
		for a in V(J):
			for b in V(a+1):
				AA=X[a][b]
				for t in V(b):AA=iB(AA,iM(AO[a][t],AO[b][t]))
				if a==b:assert AA[0]>.0023;BD=mn(BD,AA[0]);AO[a][b]=iQ(AA)
				else:AO[a][b]=iD(AA,AO[b][b])
		A7,s=gh(Bw,[[Bx[j][i]for j in V(J)]for i in V(J)]);U=mx(U,s);By=AP(X,[[Ak[j][i]for j in V(J)]for i in V(J)],Bw,[[Bx[j][i]for j in V(J)]for i in V(J)],A7);BE=mx(BE,By)
		for(K,n)in en(Aj):AN[n-1]=iA(AN[n-1],iS(am(iM(Ak[K][j],iw(A7[j][K],By))for j in V(J)),2.**I))
		w=list(V(mx(I,1),8));Bz=[[iM(AX[m-1],iD(iB(am(iS(Irf[n][m][j],w)for(j,w)in ev[I,n,m]),iM(AD,iS(dQ[n][m][I],2.**-I))),iA(E,M)))for m in w]for n in w];CX=[[iA(iA(iM(f,am(iS(cc[n,m,j],w)for(j,w)in ev[I,n,m])),iS(BZ[n][m][I],2.**-I)),iD(iA(E,M),AX[n-1])if n==m else Z)for m in w]for n in w]
		for(K,n)in en(w):AN[n-1]=iB(AN[n-1],iS(am(iM(iM(Bz[K][A],CX[A][B]),Bz[K][B])for A in V(ln(w))for B in V(ln(w))),2.**I))
	B_=[iB(Bu[mn(n,8)-1],AN[n-1])for n in VF];C0=iV((1-su(An))/7);C0j=iA(M,iM(CP,C0));assert mn(C0[0],C0j[0])>0;CY=iB(iB(Bu[7],Ion[7]),iD(iM(ai(CQ),C0),C0j));CZ=mn(iA(iA(P,iM(f,cc[n,m,j])),Ba[n][m][j])[0]for n in VF for m in VF for j in V(mn(n,m)+2));Ca=[[[iD(iA(iA(P,iM(f,cc[n,m,j])),Ba[n][m][j]),ai(E))if n and m and j<mn(n,m)+2 else Z for j in Ex]for m in Dx]for n in Dx];Cb=iD(P,ai(E));BF=oo
	for n in V(18):
		for m in V(18):
			for j in Ex:
				if j==1 and n==m or j>=2 and j>=mn(n,m)+2:continue
				Cc=Ca[n][m][j]if 0<n<17>m>0 else Cb;BF=mn(BF,iA(R if mx(n,m)>7 else Z,iM(iM(BT[mn(mx(n-1,0),9)],BT[mn(mx(m-1,0),9)]),Cc))[0])
	Cd=[su(aA(T[x][y])*N[y][1]for y in V(e))for x in V(e)];Ce=(Fr(str(chi))-Fr(mx(int(round(Av[d][n][m][p][H]*G9))for(d,n,m,p,H)in IX),G9))/2;BG=[int(round(BW[x][y]*10**7))for x in V(e)for y in V(e)];Cf=mn(Fr(1,10)-Fr(mx(ab(v)for v in BG),10**7),Fr(str(chi))-Fr(mx(BG),10**7),Fr(mn(BG),10**7)+Fr(1,10));BH={'pmin':mn(v[0]for v in B_),'plong':CY[0],'Qf':u,'q1':CM,'mcl':CZ,'Rmu':BF,'pdet':mn(CI,CK),'pU':mn(CJ,CL),'mDel':mn(iV(Fr(1,10))[0]-mx(aA(v)for I in AI for v in I),R[0]-mx(v[1]for I in AI for v in I),mn(v[0]for I in AI for v in I)+iV(Fr(1,10))[0]),'abnu':eI[0]-In[1],'mpiv':BD,'spf':(R[0]-CF)/2,'spa0':iV(Fr(1,3))[0]-Ao[1]-(R[1]-CG)/2,'rows':E[0]-iV(Fr(1,W4))[1]-mx(am(iM(Ay[x][y],N[y])for y in V(e))[1]for x in V(e)),'pmax':iV(Fr(7,100))[0]-mx(aA(v)for I in T for v in I),'prow':iD(E,(21.,21.))[0]-mx(v+aC(120,v)for v in Cd),'chi_a2':mn(AW[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-R[1]),'chi_a':AW[0]-R[1],'ds1':mn(dK[0]-Iji[1],BR[0]/2)-(1+AE[1])*AY,'ds2':AD[0]-(aA(iB(dK,iS(BR,.5)))+Iji[1]+3*(1+AE[1])*AY),'cup':mn(E[0]+M[0],3*f[0])-(P[1]+f[1]+CD),'z_h7':P[0]-iD(f,(7.,7.))[1],'rbez':iB(iA(iM(E,Ao),M),P)[0],'CD3':1-(Ap[1]+Aq[1]+3*AY),'pm_CD':mn(Ap[0],Aq[0]/2)-AY,'u_min':mn(v[0]for v in AF),'pcoef':CH,'tau_min':mn(v[0]for v in It),'epar':M[0],'s0':AD[0],'hgeom':f[0]};BH={k:v-aC(20,ab(v)+1)for(k,v)in BH.items()};return{'mg':BH,'rs':U,'SW':Av,'JT':of,'ex':Au,'fs':Aa,'pole':[v[0]for v in B_],'iradii':(h,B0,Bq,AL,BE),'es':Ce,'em':Cf}
bb=pq()
del mj,mk,cg,ch,jp,et,ev
if EN:del bw[16,0],bw[16,1],bw[16,2]
if not EN:del uk,ul
del nw,fm,zb,hg,qu,mc
del yg,yh,md,hk,me,jm,zc
ft=[]
for _k in aD:
	ed=[]
	for zf in V(1<<_k):
		ua=0
		for zd in V(_k):ua=ua<<1|1-(zf>>zd&1)
		ed.append(ua)
	ft.append(ed)
def hs():return[[[[[],[],{},bs],[[],[],{},bs]]for _ in V3]for _ in V3]
KT={}
def _kt(k):
	K=KT.get(k)
	if K is None:K=KT[k]=[(x>>k&1)<<k|ft[k][x&((1<<k)-1)]for x in V(1<<k+1)]
	return K
def qg(I,k):
	B=k+1;la,E=I[0],I[1];K=_kt(k);M=(1<<B)-1
	if 1<<B>2*ln(la):A={};go=A.get
	else:A=[bs]*(1<<B);go=A.__getitem__
	for(x,cu)in zp(la,E):
		key=K[x&M];g=go(key)
		if g is bs:g=A[key]=AR('I'),[]
		g[0].append(x>>B);g[1].append(cu)
	I[2][k]=A;return A
JYC=[{},0]
def jy(I,l,k,av):
	C=l-k;E=C-1;A,F=I[0],ly if av else I[1];n=ln(A);B={}if 1<<k+1>2*n else[bs]*(1<<k+1);assert n<=ln(F);i=0;G=1<<E
	while i<n:y=A[i];p=y>>C;b=y>>E&1;D=_bl(A,(p<<C)+(b+1)*G,i,n);B[b<<k|p]=A[i:D],F[i:D],(p<<C)+(2*b-1)*G;i=D
	_c=JYC[0].get((id(I),l,k))if not av else bs;_t=iter(_c[1])if _c else bs
	J=[(key,*g,1. if av else next(_t)if _t else 1/mx(g[1]))for(key,g)in(B.items()if type(B)is dict else en(B))if g is not bs];H=J,B;I[2][k]=H
	if not av and _c is bs and n>=4000 and JYC[1]<4000000:JYC[0][id(I),l,k]=I,[g[4]for g in J];JYC[1]+=n
	return H
def ei(I,av):
	A=I[4]
	if A is not bs:return A
	A=dict.fromkeys(I[0],1.)if av else dict(zp(I[0],I[1]));I[4]=A;return A
gp={}
def ej(A,a):
	C=[]
	for d in V3:
		for i in V3:
			for B in V2:
				I=A[d][i][B]
				if I[0]:D=1 if B else-1;E=D if a%2 else-D;C.append((d,i,B,0 if E==1 else 1,I))
	return C
FP={}
FS=[('f',),0]
EP={}
TQ=[4e-15]*22 if EN else[2e-13]+[2e-12]*12+[2e-13]*9
def nb(rj,B,a,l,bx,cz,apr=True,av=False,tL=0):
	P=[2]*9;n=[.0,.0,.0];W=gp.get((a,l,bx))
	if W is None:N=[(a+l-2*k-1,k,l-k)for k in V(mn(a,l))if a+l-2*k-1<=bx];W=a+l<=bx,N;gp[a,l,bx]=W
	sz,N=W;O=[[],[],[]];T=TQ[tL]
	if tL:sz=sz and a+l==tL;N=[m for m in N if m[0]==tL]
	for q in rj:O[q[0]].append(q)
	if sz:
		for d in V3:
			if not O[d]:continue
			kb={}
			for(ze,i,J,H,A)in O[d]:
				C=B[d][H]
				if not C[0]:continue
				I=kb.get(H)
				if I is None:
					if ln(A[0])<2:I=zp(C[0],ly if av else C[1]),0
					else:q_=list(zp(C[0],ly if av else C[1]));I=kb[H]=q_,TQ[tL]/max(map(_ig(1),q_))if tL else 0
				I,th=I;F=cz[a+l][i][J];P[2*i+J]+=1
				for(x,cu)in zp(A[0],A[1]):
					if cu<th:continue
					Q=x<<l
					if av:
						for y in C[0]:F[Q+y]+=cu
					else:
						for(y,E)in I:F[Q+y]+=cu*E
	for(L,k,X)in N:
		for d in V3:
			if not O[d]:continue
			s={}
			for(ze,i,J,H,A)in O[d]:
				C=B[d][1-H]
				if not C[0]:continue
				F=cz[L][i][J]
				if apr:
					R=s.get(H)
					if R is None:
						G=C[2].get(k)
						if G is None:G=jy(C,l,k,av)
						R=G[0];s[H]=R
					S=A[2].get(k)
					if S is None:S=qg(A,k)
					w=S.get if type(S)is dict else S.__getitem__;P[2*i+J]+=ln(R)
					for(key,M,Y,b,th)in R:
						th*=T;K=w(key)
						if K is None:continue
						if ln(M)<3:
							o=M[0]-b;E=Y[0]
							if ln(M)<2:
								for(r,cu)in zp(K[0],K[1]):
									if cu>=th:F[(r<<X)+o]+=cu*E
							else:
								p=M[1]-b;z=Y[1]
								for(r,cu)in zp(K[0],K[1]):
									if cu>=th:r<<=X;F[r+o]+=cu*E;F[r+p]+=cu*z
							continue
						A0=zp(M,Y)if ln(K[0])<2 else[*zp(M,Y)]
						for(A2,cu)in zp(K[0],K[1]):
							if cu<th:continue
							Q=(A2<<X)-b
							for(c,E)in A0:F[Q+c]+=cu*E
				else:
					G=C[2].get(k)
					if G is None:G=jy(C,l,k,av)
					P[2*i+J]+=mn(2<<k,ln(A[0]));e=G[1];A5=e.get if type(e)is dict else e.__getitem__;_T=_kt(k);_M=(1<<k+1)-1
					for(x,cu)in zp(A[0],A[1]):
						key=_T[x&_M];I=A5(key)
						if I is None:continue
						Q=(x>>k+1<<X)-I[2]
						for c in I[0]:F[Q+c]+=cu
	for(d,i,J,H,A)in rj:
		C=B[d][1-H]
		if not C[0]:continue
		if a<l:
			L=l-a
			if L<=bx and(not tL or L==tL):
				rm=1 if 1-H else-1;t=(1 if rm==1 else 0)if a%2==0 else 0 if rm==1 else 1;F=cz[L][i][t];U=A[3]
				if U is None:
					U=[.0]*(1<<a);f=ft[a]
					for(x,cu)in zp(A[0],A[1]):U[f[x]]+=cu
					A[3]=U
				P[2*i+t]+=ln(A[0])+ln(C[0]);g=C[0];A1=ly if av else C[1];Z=0
				for(h,cu)in en(U):
					if cu:
						j=h<<L;m=_bl(g,j,Z);Z=_bl(g,j+(1<<L),m)
						for(y,E)in zp(g[m:Z],A1[m:Z]):F[y-j]+=cu*E
		elif a>l:
			L=a-l
			if L<=bx and(not tL or L==tL):
				F=cz[L][i][J];u=(1<<l)-1;P[2*i+J]+=mn(1<<l,ln(A[0]));G=ei(C,av);D=G.get(-1)
				if D is None:A6=ft[l];D=G[-1]=[G.get(A6[r])or 0 for r in V(u+1)]
				for(x,cu)in zp(A[0],A[1]):
					E=D[x&u]
					if E:F[x>>l]+=cu*E
		elif tL<2:
			go=ei(C,av).get;f=ft[a];bj=.0;P[6+i]+=ln(A[0])
			for(x,cu)in zp(A[0],A[1]):
				E=go(f[x])
				if E:bj+=cu*E
			n[i]+=bj
	v=FS[0],tL;FP[v]=FP.get(v,0)+mx(P);FS[1]+=1;return n
def gr(ey):return{L:[[[.0]*(1<<L)for _ in V2]for _ in V3]for L in ey}
db=lambda x,cl:Fr(int(round(x*cl)),cl)
def gs():
	A={}
	for(k,v)in(('be',hf),('ch',chi),('C',C),('D',D),('z',z),('nu',wq),('r',bG)):A[k]=db(v,10**12)
	for(k,v)in(('ta',nv),('eps4',mb),('sc',aJ)):A[k]=[db(w,10**12)for w in v]
	b_,K,L,D_,z_=A['be'],A['ch'],A['C'],A['D'],A['z'];E=1-b_;X=E-Fr(2,3);u=[E*L+K*(1-L)/2,bs,(E-K/2)*D_,bs];u[1]=X+Fr(2,3)*L-Fr(1,3)*D_-u[0];u[3]=Fr(2,3)-Fr(2,3)*L+Fr(1,3)*D_-u[2]
	def Y(k):v=[A['ta'][t]**k*u[t]+(A['eps4'][t]if k==2 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	mq,Q=Y(1),Y(2);Z=2*(mq[0]+mq[1])/E-1;A6=(Q[0]+Q[1])/Z-E;A7=Q[2]/Z;w=[]
	for F in A['sc']:a=2*F-F*F*(E+A6)/E**2+z_*F*A['nu']/E**2;assert a>0;w.append(Fr(math.ceil(Fr(2**58,1)/a),2**58))
	B=A['r'];be=1/(su((1-B)*B**i*w[i]for i in V9)+w[9]*B**9);G=[Fr(0)]+[be*(1-B)*B**(n-1)*w[mn(n,10)-1]for n in V(1,81)];A8=be*(su(A['sc'][i]*w[i]*(1-B)*B**i for i in V9)+A['sc'][9]*w[9]*B**9);ps=81*B/((1+B)*(2+B)**2);A9=bb['SW'];M=7;mt=su(G[1:M+1]);b=K*(1-mt**2);N=[];c={}
	for i in V3:
		bj=Fr(0)
		for n in V(1,M+1):
			d=[]
			for r in V(1<<n):
				AA=dh[n,i][r];H=0
				for k in V(cj[n]):H=2*H+1-(r>>k&1)
				d.append(K-db(A9[AA][n][n][H][H],G9))
			e=G[n]**2*su(d)/2**(2*n+1);c[i,n]=e;bj+=e
		N.append(bj)
	S=su(N)/3;AB=[S-N[i]for i in V3];AC=bb['ex'];f=bb['fs'];g=[aa(v)for v in G]+[.0]*20;F=[.0]+[aa(A['sc'][mn(n,10)-1])for n in V(1,100)];h,T,l,o=aa(K),aa(z_),aa(A7),aa(E);AD=mx(ab(v)for v in bz.values());AE=h+(T+l*AD+f)/o**2;R=[.0]*81;U=[.0]*81;p=[];W=.0;R=[[]for _ in V(81)];q={}
	for n in VF:
		for m in VF:
			for j in Ex:x=AC[n][m][j]*G9;k=round(x);assert ab(x-k)<.001;q[n,m,j]=k/G9
	for n in V(1,61):
		for m in V(1,61):
			ja=.0 if n<=M and m<=M else h;s=mn(n,m);t=[(.5,n+m,0),(2.**(-1-s),ab(n-m),1)];t+=[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(s)];y=g[n]*g[m];A0=F[n]*F[m]/o**2
			for(prob,J,j)in t:
				A1=l*bz.get((n,m,j),.0);A2=q[n,m,j]if mx(n,m)<17 else .0;A3=y*prob*(ja+A0*(T+A1+A2));mu=y*prob*(ja+A0*(T+ab(A1)+ab(A2)))
				if J<=80:R[J].append(A3);U[J]+=mu
				if J>=1:p.append(A3);W+=mu
	R=[aB(L)for L in R];AF=aa(be*w[9]*B**60)*e2;gu=AE*2*AF;AG=[R[j]-(U[j]*2e-13+gu+1e-18)for j in V(81)];AH=[R[j]+(U[j]*2e-13+gu+1e-18)for j in V(81)];A4=aB(p);AI=A4-(W*2e-13+gu);AJ=A4+(W*2e-13+gu);A5=aa(1-b_-b-S)+AI;vs=aa(1-b_-b-S)+AJ;assert A5>0;I=NA(1/vs,-oo)*e3;hv=NA(1/A5,oo)*e2;AK=.5*(I+hv);O=[];kh=[]
	for i in V3:P=aa(AB[i]);O.append(NA((1+(I if P>=0 else hv)*P)/3,-oo)*e3);kh.append(NA((1+(hv if P>=0 else I)*P)/3,oo)*e2)
	AL=[NA((1-O[i])*O[i]+2*I/9,-oo)*e3 for i in V3];AM=[NA((1-kh[i])*kh[i]+2*hv/9,oo)*e2 for i in V3];AN=aa(be*ps);do=NA(I*AN,-oo)*e3;return{'ex':A,'a':X,'ab':A8,'Di':N,'db':c,'Rm':R,'Rl':AG,'Rh':AH,'tl':I,'th':hv,'tm':AK,'B_lo':O,'B_hi':kh,'Wl':AL,'Wh':AM,'Gl':do,'pl':[NA(aa(v),-oo)*e3 for v in G],'ph':[NA(aa(v),oo)*e2 for v in G],'pm':[aa(v)for v in G],'fs':f}
K=gs()
Kt=K['tl']
Kh=K['th']
Kp=K['pl']
Pm=K['pm']
Ka=K['a']
del bz
def vt(n,r):A=cj[n];return r>>n-A if A else 0
def td(n,r):
	H=0
	for k in V(cj[n]):H=2*H+1-(r>>k&1)
	return H
def fw():
	F=3*K['tm'];A8=bb['SW'];of=bb['JT'];v,A9=chi,aa(Ka);Y={a:[[Pm[a]/(3*2**a)]*(1<<a)for _ in V3]for a in VR};M={a:[[.0]*(1<<a)for _ in V3]for a in VR};X={a:[[.0]*(1<<a)for _ in V3]for a in VR};Q=[.0]*3;AA=[.0]*3;C=(Kh-Kt)/(2*K['tm']);R=oo;S=oo;T=[None]+[[[[[[]for _ in V2]for _ in V(W[n]if n<=8 else 1)]for _ in V3]for _ in V3]for n in VR];U=[None]+[[[[[]for _ in V2]for _ in V(W[m]if m<=8 else 1)]for _ in V3]for m in VR];AB=[None]+[[td(n,r)for r in V(1<<n)]if n<=8 else None for n in VR];AC=[None]+[[vt(m,r)for r in V(1<<m)]if m<=8 else None for m in VR]
	for n in VR:
		tb=AB[n];w=W[n]if n<=8 else 1
		for i in V3:
			B=bw[n,i];x=dh[n,i];D=[T[n][i][d][p][A].append for d in V3 for p in V(w)for A in V2]
			if tb is not None:
				for r in V(1<<n):D[(x[r]*w+tb[r])*2+(B[r]>0)](r)
			else:
				for r in V(1<<n):D[x[r]*2+(B[r]>0)](r)
	for m in VR:
		to=AC[m];sk=W[m]if m<=8 else 1
		for d in V3:
			B=bw[m,d];D=[U[m][d][q][A].append for q in V(sk)for A in V2]
			if to is not None:
				for r in V(1<<m):D[to[r]*2+(B[r]>0)](r)
			else:
				for r in V(1<<m):D[B[r]>0](r)
	y={}
	def z(m,dr,ca):
		key=m,dr,ca;C=y.get(key)
		if C is not bs:return C
		qk=Pm[m]/(3*2**m);B=[]
		for d in V3:
			D=[]
			for E in V2:
				F=1-E if ca==2 else E
				if dr is bs:
					A=[]
					for q in V(W[m]if m<=8 else 1):A.extend(U[m][d][q][F])
				else:A=U[m][d][dr][F]
				D.append([A,bs,{},qk*ln(A),bs])
			B.append(D)
		y[key]=B;return B
	Z={};a={};A0=gr(VR);b={};c={};A1={};AD=Fr(str(chi));AE=Fr(Ka);A2=3*Fr(K['tm'])
	def A3(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<e7;return q
	for n in VR:
		for m in V(1,mn(16,20-n)):
			FS[0]='f',n,m;e=n<=7 and m<=7;AF=e;ja=.0 if e else v;AG=[L for L in V(ab(n-m),mn(n+m,15)+1)if L>=1 and(L==ab(n-m)or(n+m-L)%2==1 or L==n+m)];G=A0 if n+m<16 else b.get(n+m)or b.setdefault(n+m,gr(V(1,mn(n+m,18))if EN<1 else VR))
			if AF:
				J,O=W[n],W[m];assert ja==0;g=[[[(AD-A3(A8[d][n][m][p][H],7))/2 for H in V(O)]for p in V(J)]for d in V3];A4=[[[A2*(AE-g[d][p][H])+(A2*A3(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0)for H in V(O)]for p in V(J)]for d in V3];f=[[[float(v)for v in I]for I in J]for J in g];nh=[[[float(v)for v in I]for I in J]for J in A4];R=mn(R,mn(v for J in g for I in J for v in I));S=mn(S,mn(v for J in A4 for I in J for v in I));assert R>=0 and S>=0
				for d in V3:
					for p in V(J):
						for H in V(O):
							for(E,AH)in((nh[d][p][H],nh[d][p][H]*3e-16),(F*f[d][p][H]/2,F*f[d][p][H]*3e-16)):
								if E>0:C=mx(C,AH/E)
				qk=Pm[n]/(3*2**n)*Pm[m]/(3*2**m)
				for h in V3:
					for l in V(O):
						A=hs()
						for d in V3:
							for i in V3:
								for p in V(J):
									E=nh[d][p][l]if h==0 else F*f[d][p][l]/2
									if E==0:continue
									vh=qk*E
									for o in V2:
										la=T[n][i][d][p][o]
										if not la:continue
										AI=1-o if h==1 else o;I=A[d][i][AI];I[0].extend(la);I[1].extend([vh]*ln(la))
						P=nb(ej(A,n),z(m,l,h),n,m,15,G,apr=False,av=True)
						for i in V3:
							if e:AA[i]+=P[i]
							else:Q[i]+=P[i]
			else:
				A5=F*(A9-v);assert A5>=0;qk=Pm[n]/(3*2**n)*A5*Pm[m]/(3*2**m);A=hs()
				for d in V3:
					for i in V3:
						for p in V(W[n]if n<=8 else 1):
							for s in V2:
								la=T[n][i][d][p][s]
								if not la:continue
								I=A[d][i][s];I[0].extend(la);I[1].extend([qk]*ln(la))
				P=nb(ej(A,n),z(m,None,0),n,m,mx(G),G,apr=False,av=True)
				for i in V3:Q[i]+=P[i]
			if n+m>15:N=n+m;c[N]=mn(c.get(N,9.),Kt*Kp[n]*Kp[m]*aa(Ka-Fr(chi))/(3*2**N)*e3/qk);A1.setdefault(N,set()).update(AG+[*G][15:])
	for L in VR:
		for i in V3:M[L][i]=[x+y for(x,y)in zp(*A0[L][i])]
	for(N,G)in b.items():
		A6=c[N]
		for L in sorted(A1[N]):
			for i in V3:
				q,t=G[L][i];k=i,N,L;Z[k]=A6*(aB(q)+aB(t))
				if L>15:a[k]=Z[k];continue
				B=bw[L,i];X[L][i]=[A+(y if B>0 else x)for(A,x,y,B)in zp(X[L][i],q,t,B)];a[k]=A6*aB([x if A>0 else y for(x,y,A)in zp(q,t,B)])
	OX={}
	for j in VR:
		if K['Rm'][j]==0:continue
		assert K['Rl'][j]>0;C=mx(C,(K['Rh'][j]-K['Rl'][j])/(2*K['Rm'][j]));add=K['tm']*K['Rm'][j]/(3*2**j)
		for i in V3:M[j][i]=[A+add for A in M[j][i]]
	u=2.**-53*1.01;AJ=su(v for(k,v)in FP.items()if'f'==k[0][0])+FS[1]+260;EF=AJ*u;A7=40*u;assert EF<1e-10>A7
	for k in OX:OX[k]*=1-A7
	for k in Z:OX[k]=Z[k]*(1-EF-e4);a[k]*=1-EF-e4
	FP.clear();FS[0]=0;assert C+EF+e4<6.4e-11;return{'Y':Y,'M':{a:[[u+v for(u,v)in zp(p,q)]for(p,q)in zp(M[a],X[a])]for a in M},'M0':M,'OE':a,'delta':6.4e-11,'er':Q,'OX':OX}
at=fw()
del ly
ni=0,7,11
oy=[bs]*11
oy[0]=[[[0],[0]]for _ in V3]
for ge in V(1,11):
	jn=[]
	for hl in V3:
		ro=[]
		for _s in V2:
			c0=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<ge-1
			for vw in V2:
				gf=hl+1+vw
				if gf>=3:gf-=3
				te=c0*(ni[gf]-ni[hl]);c1=oy[ge-1][gf][1-_s];xz=vw*xy
				for(bu,pj)in en(c1):ed[xz+bu]=te+pj
			ro.append(ed)
		jn.append(ro)
	oy[ge]=jn
def ds(L,i,dz):A=L//2;B=L-A;C=1 if dz>0 else 0;D=C^A&1;return oy[A][i][C],[oy[B][c][D]for c in V3],[(i+A+qw[B])%3 for B in V(1<<A)],B,(1<<B)-1
def ld():
	d=at['delta'];H=[];I=[];S=[Fr(0)]*17
	for n in VF:
		bj=0
		for i in V3:
			B=bw[n,i]
			for J in(-1,1):C,D,E,A,F=ds(n,i,J);bj+=su(C[r>>A]+D[E[r>>A]][r&F]for r in V(1<<n)if B[r]==J)
		S[n]=Fr(bj,3*2**n);assert S[n]>0
	for a in VR:
		for i in V3:
			R={A:ds(a,i,A)for A in(-1,1)};B=bw[a,i];T=at['M0'][a][i]
			for r in V(1<<a):C,D,E,A,F=R[B[r]];K=r>>A;G=C[K]+D[E[K]][r&F];L=T[r];H.append(L*G*(1-d if G>0 else 1+d));I.append(L*ab(G))
	ya=aB(I);rp=aB(H)-ya*e5;M=aB(Kp[n]*aa(S[n])for n in VF);N,U=chi,aa(Ka);W=mn(bb['SW'][d][n][m][p][H]for(d,n,m,p,H)in IX);tf=mx(.0,(N-W)/2);O=[]
	for n in V(1,41):
		for m in V(1,41):
			if n+m<=15:continue
			ja=.0 if n<=7 and m<=7 else N;X=tf if n<=7 and m<=7 else .0;P=U-ja-X
			if P<=0:continue
			Y=aa(S[n])if n<=16 else .0;Z=aa(S[m])if m<=16 else .0;O.append(P*Kp[n]*Kp[m]*(Y+Z))
	Q=aB(O)*Kt;b=rp+4*Kt/3*M+Q;return b,rp,M,Q
SP=20.146044101,[8.8174671e-5,8.9985183e-5,8.9740115e-5],[2.7160984e-5,2.6307225e-5,2.6909728e-5]
if EN:
	Pz={(d,0):1 for d in(0,7,11)};S6=0;Ep=[0];P=Kp;Fc=[0]
	for j in V(1,31):
		Uz={}
		for((c,s),w)in Pz.items():
			for e in{0,7,11}-{c}:k=e,c-e-s;Uz[k]=Uz.get(k,0)+w
		Pz=Uz;F=[[0]*400 for _ in V3]
		for((c,s),w)in Pz.items():F[c%3][ab(s)]+=w/(1<<j)
		F=[y for f in F for y in AC(f)];Fc+=F,;Ep+=400-su(F)/3,;S6+=(j>15)*mx(0,K['Rl'][j])*Ep[j]
	S6+=2*mx(0,aa(Ka)-chi)*su(P[n]*P[m]*(400-su(map(a0,Fc[n],Fc[m]))/3-Ep[n])for n in VF for m in V(17,31))
rs=SP[0]+Kt*S6*e3 if EN else ld()[0]
del bb['SW'],bb['JT']
def oz(jd):
	def A(ye):
		A=[]
		for a in VR:
			for i in V3:
				dd={};I=ye[a][i];C=bw[a,i];D=dh[a,i]
				for(r,B)in en(I):
					if B:E=1 if C[r]>0 else 0;key=(D[r]*2+E)*256+((r<<15-a>>11)<<4)+(r&15);dd[key]=dd.get(key,.0)+B*jd
				for(key,F)in dd.items():A.append((i,key>>9,a*512+key%512,F))
		return A
	return A(at['M']),A(at['Y'])
def gz():
	D,E=chi,aa(Ka);A={};B={};C={}
	for N in V(16,61):
		bj=.0
		for n in V(1,N):m=N-n;ja=.0 if n<=7 and m<=7 else D;bj+=(E-ja)*K['ph'][n]*K['ph'][m]
		A[N]=Kh/3*bj;B[N]=Kh*mx(K['Rh'][N],.0)/3;C[N]=K['ph'][N]/3
	return A,B,C
def je():
	X,tY=[[[t for t in e if t[0]==i]for i in V3]for e in oz(1+at['delta'])];g,h,k=gz();J=[1-K['B_lo'][j]for j in V3];l=[at['er'][i]*(1+at['delta'])for i in V3];m=[()];a2=V(61)
	for j in V(4):m+=[t+(v,)for t in m if ln(t)==j for v in V(4)if not t or(t[-1]^v)&2]
	F=list(map(ln,m));mI={t:i for i,t in en(m)}
	def o(u,b):
		A=list(m[u]);n=b>>9
		for k in V(n):
			s=(b>>8^k)&1;C=(b>>(7-k if k<4 else n-k-1)&1)+1
			if A and A[-1]//2==s:
				D=(A.pop()%2+1+C)%3
				if D:A.append(s*2+D-1)
			else:A.append(s*2+C-1)
		B=A[-4:];return ln(A)-ln(B),mI[tuple(B)]
	o=__import__('functools').lru_cache(None)(o)
	A1=[[256*(lambda c,s:c+F[s])(*o(u,2048+x*16))for x in V(32)]for u in a2];ST=[[o(0,2048+p*256+q*16)[1]for q in V(16)]for p in V2]
	def Y(tt):
		out=[]
		for i in V3:
			per=[];lg=[(b>>4&31,(j<<16)+((b>>9)-8<<8)+ST[(b>>8^b>>9)&1][b&15],A)for(B,j,b,A)in tt[i]if b>>12]
			for u in a2:
				d={};a=A1[u]
				for(s,k,A)in lg:k+=a[s];d[k]=d.get(k,.0)+A
				for(B,j,b,A)in tt[i]:
					if b<4096:q=o(u,b);k=(j<<16)+(q[0]<<8)+q[1];d[k]=d.get(k,.0)+A
				per.append([(k>>16,k>>8&255,k&255,A)for(k,A)in d.items()])
			out.append(per)
		return out
	Z=Y(X);L=Y(tY);G=[[[.0]*20 for _ in a2]for _ in V3];Zh=[[[.0]*20 for u in a2]for i in V3];b={};Zp=[[[(A,F[D],B,J[j]*B,j*61+D,G[j][D])for(j,A,D,B)in Z[i][u]]for u in a2]for i in V3]
	for i in V3:
		for u in a2:
			for(j,A,D,B)in L[i][u]:Zh[i][u][A+F[D]]+=B
	M=.0;O=2*Kh/3;OX=at['OX'];P=[[(N,g[N]+h[N]-su(v for((j,A,L),v)in OX.items()if j==i and A==N),k[N])for N in V(16,61)]+[(L,v,.0)for((j,A,L),v)in at['OE'].items()if j==i]for i in V3];nT=mx(3*ln(Z[i][u])+2*ln(L[i][u])+3*ln(P[i])+9 for i in V3 for u in a2)+mx(ln(t)for t in X+tY);assert(nT+8)*2.**-53<e6;Q=[0]*20;p_=1+2e-10
	for H in V(20):
		R=[[.0]*183 for _ in V(183)];S=[.0]*183
		for i in V3:
			for u in a2:
				T=i*61+u;pu=F[u];C=.0;row=R[T];hs=Zh[i][u]
				for(A,eq,B,JB,x,g)in Zp[i][u]:
					E=H-A if A<H else 0;C+=B*(A-H if A>H else 0)+JB*(eq-E if eq>E else 0)
					if E==H:row[x]+=B
					else:C+=B*g[E]
				B=l[i]
				if B:C+=B*J[i]*(pu-H if pu>H else 0);row[T]+=B
				for v in V(H+1,20):C+=O*hs[v]*(v-H)
				for(N,B,U)in P[i]:
					A=N+pu
					if B>0:
						C+=B*(A-H if A>H else 0)
						if H==0:
							for j in V3:row[j*61]+=B
						else:C+=B*Q[H-A if A<H else 0]
					v=A-H
					if v>0:C+=O*U*v
				S[T]=C
		qs=S;Rx=[[b for b,v in en(I)if v]for I in R];Rv=[[v for v in I if v]for I in R];y=lambda q:[v+su(map(a0,t,map(q.__getitem__,x)))for v,t,x in zp(S,Rv,Rx)]
		for _ in Ex:qs=y(qs)
		W=mx(map(su,Rv))*p_;M=mx(M,W);assert W<.5;d=mx(Fr(v*p_)-Fr(w)for v,w in zp(y(qs),qs))
		if d>0:qs=[iV(Fr(v)+d/(1-Fr(W)))[1]for v in qs]
		for i in V3:
			for u in a2:G[i][u][H]=qs[i*61+u]*(1+1e-9)+e7
		Q=[mx(G[j][0][d]for j in V3)for d in V(20)]
		if H in(16,17,19):
			for i in V3:
				bj=.0
				for(j,A,D,B)in L[i][0]:E=H-A if A<H else 0;eq=F[D];bj+=B*((A-H if A>H else 0)+J[j]*(eq-E if eq>E else 0)+G[j][D][E])
				for(N,B,U)in P[i]:bj+=U*((N-H if N>H else 0)+Q[H-N if N<H else 0])
				b[i,H]=bj*(1+1e-9)+e7
	q=[su(t*(((1-K['B_lo'][i])*G[i][0][H]+O*b[i,H])/K['Wl'][i])*(1+1e-9)for(t,H)in((23,16),(5,17),(6,19)))/16+3e-14 for i in V3];return q,M
ir=SP[1]if EN else je()[0]
iu=2.**-(ac['po']+(3 if EN else -1))
cq=ac['lm']
bn=ac['eg']if EN else 19
def pb(pc):
	A={}
	for a in pc:
		B=hs()
		for i in V3:
			I=pc[a][i];C=bw[a,i];D=dh[a,i];E=[(B[d][i][A][0].append,B[d][i][A][1].append)for d in V3 for A in V2]
			for(r,v)in en(I):
				if v:d=D[r];F,G=E[d*2+(C[r]>0)];F(r);G(v)
		A[a]=ej(B,a)
	return A
def tk(AL=1,BE=1,GA=1,DE=1,VR=VR):
	global TQ;X=iu;O=Kt;Y=at['delta'];D={a:[[v*(1-Y)for v in at['M'][a][i]]for i in V3]for a in VR};P={a:[[v*(1-Y)for v in at['Y'][a][i]]for i in V3]for a in VR};km=[1-K['B_hi'][j]for j in V3];AM=pb(D);J={}
	for a in VR:
		J[a]=[]
		for i in V3:cs=1.5*km[i];J[a].append([GA*cs*A+DE*O*qk for(A,qk)in zp(D[a][i],P[a][i])])
	S=pb(J)
	if AL*BE*GA*DE:del at['M'],at['Y']
	F=[None]*(bn+1);Q=[None]*(bn+1)
	for g in V(1,bn+1):
		FS[0]=g;bx=(17 if g<20 else 16)if g>18 else g;c=[.0]*3;e={}
		for L in V(1,bx+1):
			M={L:[[[.0]*(1<<L)for _ in V2]for _ in V3]}
			if g<=15 and g==L:
				T=2*O/3
				for i in V3:
					E=bw[g,i];C=dh[g,i];G=M[g][i];N=D[g][i];nm=P[g][i]
					for r in V(1<<g):s=1 if E[r]>0 else 0;G[s][r]+=BE*T*nm[r]+AL*N[r]*km[C[r]]
			for a in V(1,mn(g,15)+1):
				b=g-a
				if b<1 or F[b]is None or g>19 and L>12>b or g==19 and L>16 and b<6 or g>20 and a>5:continue
				if a==L and any(Q[b]):
					for i in V3:
						E=bw[a,i];C=dh[a,i];G=M[a][i];N=D[a][i];u=Q[b]
						for r in V(1<<a):s=1 if E[r]>0 else 0;G[s][r]+=N[r]*u[C[r]]
				for(l,by)in F[b].items():
					U=nb(AM[a],by,a,l,bx,M,tL=L)
					if L==1:
						for i in V3:c[i]+=U[i]
			by=[[None,None]for _ in V3];f=False
			for i in V3:
				for s in V2:
					I=M[L][i][s];A=AR('I',[r for r in V(ln(I))if I[r]>=X]);B=AR('d',map(I.__getitem__,A));by[i][s]=[A,B,{},su(B),None]
					if A:f=True
			if f:e[L]=by
			del M
			for w in F[1:g]:[t[2].clear()for by in w.values()for r in by for t in r]
		F[g]=e;Q[g]=c
	del AM;W=[.0]*3;R={}
	for g in V(1,bn+1):
		for i in V3:W[i]+=Q[g][i]
	for L in V(1,cq+1):
		H=None
		for g in V(1,bn+1):
			by=F[g].pop(L,None)
			if by is None:continue
			if H is None:H=[[AR('d',bytes(8<<L))for _ in V2]for _ in V3]
			for d in V3:
				for s in V2:
					I=by[d][s];y=H[d][s]
					for(r,v)in zp(I[0],I[1]):y[r]+=v
		if H is None:continue
		by=[[None,None]for _ in V3]
		for d in V3:
			for s in V2:I=H[d][s];A=AR('I',[r for(r,v)in en(I)if v>=X]);B=AR('d',map(I.__getitem__,A));by[d][s]=[A,B,{},su(B),None]
		R[L]=by;del H
	del F;h=[.0]*3;cs=[2/(3*K['Wh'][i])*(1-e4)for i in V3];j={};bc={};k=[.0]*3;FS[0]='Z'
	if not EN:TQ=[5e-14]*22
	for L in ZL:
		m=13+(EN<1);n=8*(L==18)*(EN<1);Z={L:[[[.0]*(1<<L)for _ in V2]for _ in V3]};o=set()
		for a in VR:
			T=2*O/3
			if a==L:
				for i in CI(L):
					E=bw[a,i];C=dh[a,i];G=Z[a][i];N=D[a][i];nm=P[a][i];z=km[i]
					for r in V(1<<a):s=1 if E[r]>0 else 0;G[s][r]+=GA*1.5*z*(AL*N[r]*km[C[r]]+BE*T*nm[r])+DE*AL*O*nm[r]*km[C[r]]
					if any(W):
						A0=J[a][i]
						for r in V(1<<a):s=1 if E[r]>0 else 0;G[s][r]+=A0[r]*W[C[r]]
			for(l,by)in R.items():
				if l in o:continue
				if a+l>19+(a<m)+(a<n)+(L<18):continue
				U=nb(S[a]if L-ZB else[t for t in S[a]if t[1]in CI(L)],by,a,l,cq,Z,tL=L)
				if L==1:
					for i in V3:h[i]+=U[i]
			no=19-a+(a<m)+(a<n)+(L<18)
			if no in R:o.add(no)
		for i in CI(L):
			tol=1e-16/cs[i]
			for p in V2:I=Z[L][i][p];A=AR('I',[r for r in V(ln(I))if I[r]>=tol]);B=AR('d',map(I.__getitem__,A));j[L,i,p]=A,B;q=aB(I);qt=(q*(1+e7)-aB(B))*cs[i];bc[i,L]=bc.get((i,L),.0)+qt;k[i]+=q*cs[i]
		del Z
	t=(su(16+mx([v for(k,v)in FP.items()if k[0]==g]or[0])for g in V(1,bn+1))+bn+40+mx(v for(k,v)in FP.items()if k[0]=='Z'))*2.**-53*1.01;assert t<1e-9;EP['t']=t;del D,P,J,S,R;A1=[h[i]*cs[i]for i in V3];return A1,cs,j,bc,k
ZB=ac['zb']
ZL=V(1,ZB+1)if EN else V(ZB,cq+1)
CI=lambda L:[i for i in V3 if L-ZB or ac['ze'][i]==EN]
def AX():
	global bn,ZL;b,Z=bn,ZL;bn,ZL=8,V(1,7);R=[]
	for m in((1,0,1,1),(0,1,1,1),(1,1,1,0),(1,1,0,1)):FP.clear();o=tk(*m,VR=VB);R.append((o[2],1-EP['t']-e4))
	bn,ZL=b,Z;FP.clear();return R
def SC(R):
	E=1-EP['t']-e4;F,B,G,O=K['B_lo'],K['B_hi'],K['Wl'],K['Wh'];S=.0;A=[[(1-F[j])*F[j]/O[j]*e3,(1-B[j])*B[j]/G[j]*e2]for j in V3];N=[[2*Kt/9/O[j]*e3,2*Kh/9/G[j]*e2]for j in V3];mu=[1-E*(bg[j]+tq[j]-su(v for(k,v)in pg.items()if k[0]==j))+e5 for j in V3];Q=[mn(A[j][0],N[j][0])for j in V3]
	def C(E,i,L,d,q,c,f):I=E.get((L,i,d))or((),());return f*e1[i]*aB(v for(r,v)in zp(*I)if(c<0 or(i+L+qw[r])%3==c)and q in(-1,r))*e3
	CL=[(L,d,r)for L in V(1,7)for d in V2 for r in(V(1<<L)if L<5 else(-1,))];P=[{f:C(kq,j,*f,-1,E)for f in CL}for j in V3];X=[[{f:C(R[k][0],j,*f,-1,R[k][1])/(A,N)[k-2][j][1]*e3 for f in CL}for j in V3]for k in(2,3)];Y=[{f:X[0][j][f]-X[1][j][f]for f in CL}for j in V3];Ga=[(mu[j]+mx(.0,su(P[j][f]-A[j][0]*X[0][j][f]-N[j][0]*X[1][j][f]for f in CL))+1e-13)/Q[j]*e2 for j in V3]
	for(i,(L,d,q),c)in((i,f,c)for i in V3 for f in CL for c in V3):
		I=C(kq,i,L,d,q,c,E)
		if I<1e-9:continue
		U=(I+mu[i])*e2;pl=C(R[0][0],i,L,d,q,c,R[0][1])/U*e3;pu=1-C(R[1][0],i,L,d,q,c,R[1][1])/U*e3+1e-15
		if pl>pu:continue
		H=(pl+pu)/2;J=[j for j in V3 if j-c];T=[(F[j]/(1-F[c])*e3,B[j]/(1-B[c])*e2)for j in J];M=[H*su(t)/2+(1-H)/2 for t in T];Z=su(M);D=[]
		for(n,j)in en(J):a=su(A[j])/2;t=su(T[n])/2;w=M[n];x={f:mx(-.0025,mn(.012,(H*t*(1-a)-(1-H)*a/2)/w*Y[j][f]/P[j][f]))if P[j][f]>0 else .0 for f in CL};s=su(P[j][f]*x[f]for f in CL)+mu[j]*mx(.0,*x.values());s/=su(P[j].values())+mu[j]*(s<0);l={f:math.log2(1+v-s-1e-10)for(f,v)in x.items()};assert mx(map(ab,l.values()))<.05;u={f:(y:=v*.6931471805599453)+y*y/2+y**3/6+y**4/23 for(f,v)in l.items()};assert su(P[j][f]*u[f]for f in CL)+mu[j]*mx(.0,*u.values())+1e-15<0;D.append(l)
		la=[aa(Dc(w/Z/((B[c]*B[j]+Kh/9)/G[c]*e2)).ln()/_LN2D)-e6 for(w,j)in zp(M,J)];mt=mn(.0,*(la[n]+mn(.0,*D[n].values())for n in V(2)))
		def W(p):
			s=.0
			for(n,j)in en(J):t,T_=T[n];w=p*t+(1-p)/2,p*T_+(1-p)/2;l=D[n];lE=mt-la[n];h=su(P[j][f]*l[f]for f in CL)+(bg[j]*E+mu[j])*lE-e7;y=su(Y[j][f]*l[f]for f in CL);r=mx(map(ab,l.values()))*Ga[j]-lE*(bg[j]+mu[j])/Q[j]+e7;s+=mn(w[0]*la[n],w[1]*la[n])+mn(w[0]*h,w[1]*h)+mn((p*z*(1-a)-(1-p)*a/2)*v for z in(t,T_)for a in A[j]for v in(y-r,y+r))
			return s
		g=mn(W(pl),W(pu))
		if g>0:S+=G[i]*I*g
	return S/2*(1-1e-9)-1e-12
RX=AX()if EN else 0
bg,e1,kq,pg,tq=tk()
del bw,dh,ft
ZC=ac['zc']
tR=tq[:]
if EN:tq=[tq[i]+ZC[4][i]for i in V3]
fn=lambda L:23*mx(L-16,0)+5*mx(L-17,0)+6*mx(L-19,0)
def le(i,Lc=90):
	G=22*Lc+1;A=11*Lc;H=[bK(-612)[1]];O=[bK(k)[1]for k in V(-4400,1)];from operator import mul as P
	for J in(1,-1):
		C=[[.0]*G for _ in V3];C[i][A]=1.
		for L in V(1,Lc+1):
			Q=J if(L-1)%2==0 else-J;K=[[.0]*G for _ in V3];B=A-11*(L-1);D=A+11*(L-1)+1
			for c in V3:
				I=C[c];E=I[B:D]
				if not any(E):continue
				for R in(1,2):M=(c+R)%3;S=Q*(ni[M]-ni[c]);we=K[M];F=B+S;we[F:F+ln(E)]=[x+y for(x,y)in zp(we[F:F+ln(E)],E)]
			C=K;N=-fn(L)-612;B=A-11*L;D=A+11*L+1;T=O[B-A+N+4400:D-A+N+4400]
			for c in V3:H.append(su(map(P,C[c][B:D],T)))
	U=bK(16*(1+(Lc+1))+(11*(Lc+1)-fn(Lc+1)-612))[1];W=U*4;return(aB(H)+W)*e2+1e-18
def wg():
	R=math.frexp;bh=[.0]*3;jk=[.0]*3;sq=[.0]*3;D={};dx=[.0]*3;he=[bg[i]+tq[i]for i in V3];S=[bK(v-612)[0]for v in V(-320,201)]
	for L in ZL:
		G=fn(L);D[L]=11*L-G
		for i in CI(L):
			cs=e1[i]
			for(T,U)in en((-1,1)):
				W,X,Y,Z,a=ds(L,i,U);E=kq[L,i,T];H=[];B=.0;B0=.0;I=.0;J=-1;M=0;N=None
				for(r,b)in zp(E[0],E[1]):
					p=b*cs;C=r>>Z
					if C!=J:J=C;M=W[C];N=X[Y[C]]
					v=M+N[r&a]-G;b_=S[v+320]
					if p>b_:m,e=R(p);j=int(m*1024);u=m*1024/j-1;H.append(p*(e6-(e+_LOGT[j]+(u-u*u/2+u*u*u/3)*1.4426950408889634)+v/16));I+=p-b_;B+=p
					else:B0+=p
				rf=1+2.3e-16*ln(E[0]);H.append(B0*rf*(612/16));B=(B+B0)*rf;bh[i]+=aB(H);jk[i]+=55.*B;sq[i]+=B;dx[i]+=I*rf
	O=iL(iV(Fr(1,10**16)))[0]
	for((i,L),qt)in pg.items():bh[i]+=qt*(-O+D[L]/16);jk[i]+=qt*(ab(O)+ab(D[L])/16);dx[i]+=qt
	P=bK(-612)[0]
	for i in V3:c=mx(bg[i],P);A=e6-bo(c);bh[i]+=bg[i]*A;jk[i]+=ab(bg[i]*A);dx[i]+=mx(bg[i]-P,.0)
	if not EN:d=aC(W3,su(jk)+su(map(ab,bh))+su(sq)+su(dx)+su(tR)+1e1)+e6;return{'p':(bh,jk,sq,dx,tR),'eB':d,'ET':EP['t']}
	for i in V3:bh[i]+=ZC[0][i];jk[i]+=ZC[1][i];sq[i]+=ZC[2][i];dx[i]+=ZC[3][i]
	assert 11*cq+fn(cq)<=320>=11*cq+100;Q=mx(EP['t'],ZC[5]);jf=[bh[i]+jk[i]*e5+20*Q*sq[i]+1e-13 for i in V3];nq=[1-he[i]*(1-Q-e4)+e5 for i in V3];assert all(0<v<.1 for v in nq);F=[]
	for i in V3:F.append(SP[2][i]+dx[i]*e2+e7)
	assert rs>20 and mx(F)<1+6e-6;ku=[1+jf[i]+612*nq[i]/16+ir[i]+(bo(F[i])+e6)+e5 for i in V3];assert all(v>0 for v in ku);h=.5*(su(K['Wh'][i]*ku[i]for i in V3)-rs/16)+e5;f=aC(W3,su(jk)+su(ab(v)for v in ku)+1e1)+e6;return{'h':h,'eh':f}
CH=wg()
SS=SC(RX)if EN else 0
def main():
	assert PH in('entropy','geometry');do=K['Gl'];B=Fr(ac['gn'],ac['gd']);C=Fr(ac['cn'],ac['cd']);assert K['ab']-K['ex']['nu']>Fr(1,10**10);assert at['delta']<4.3e-9;assert Fr(do)>Fr(3877119,1000000);assert 9*C*C*B<1;T=10**12;A=lambda x:int(Fr(x)*T);R={'phase':PH,'all_passed':True,'c':str(C),'gamma':str(B),'G_e12':A(do)}
	if EN:b=332668073,334379675,332952251;E=G9;assert Fr(499000,501**2)**W3>2**991 and 952**W3*2**23320<10**W4 and 342**W3*2**31440<10**12000 and 2414**W3*2**21980<10**W4;assert su(Fr(b[i]**2*(ab(b[i-1]-b[i-2])-1)**2)/Fr(K['Wh'][i])for i in V3)>124739274*10**22;U=10**4;Q=4989,4997,4987;assert 2**9971*501**W4<10**30000 and 16*4095**W4>4096**W4 and all((U-q)*(E-b[i]-1)>=U*(mx(b[i-1],b[i-2])+1)and U*mn(b[i-1],b[i-2])>=q*(E-b[i])for(i,q)in en(Q))and Fr(mn(K['Wl']))*su(p*(q*(10*t+9967)+U*(q-2787))for(q,p,t)in zp(Q,(95200,342,241400),(24311,32431,22971)))>18676*10**10;assert all(b[i]/E<K['B_lo'][i]<=K['B_hi'][i]<(b[i]+1)/E for i in V3)and 1.0179<Kt<=Kh<1.018 and bg[0]>9.52e-8 and bg[1]>3.42e-10 and bg[2]>2.414e-7 and mn(tq)*(1-EP['t']-e4)>.9999942;h=CH['h'];sd=Fr(CH['eh']).limit_denominator(10**12)+Fr(1,10**11);nt=Fr(h)+sd;assert sd<1e-7 and nt<Fr(34801987838,10**10);nt-=Fr(13831,10**10)+Fr(SS);assert nt<B*Fr(do);R.update(ctx_e12=int(SS*T),net_e12=int(-(-nt*T//1)),epsh_e12=int(-(-sd*T//1)),gmarg_e12=A(B*Fr(do)-nt))
	else:
		assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in V3);m=bb['mg'];D=ac['fl']
		for k in m:assert m[k]>D.get(k,.0)
		P=CH['p'];e=CH['eB'];assert CH['ET']<=ZC[5]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3);assert bb['es']>Fr(1,5000000);assert bb['em']>Fr(3,5000000);assert bb['rs']<e6;R.update(pole_e12=A(m['pmin']),piv_e12=A(m['mpiv']),long_e12=A(m['plong']),qf_e12=A(m['Qf']),pdet_e12=A(m['pdet']))
	pr(json.dumps(R))
main()