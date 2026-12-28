from array import array as E
from bisect import bisect_left as oB
from operator import lt as oL,le as oE,itemgetter as oI,mul as a0,add as oA,rshift as _c
from itertools import chain,repeat as oR,compress as oC,accumulate as AC
from math import sumprod as oS;from functools import cache,reduce
from decimal import Decimal as Dc,getcontext
from fractions import Fraction as Fr
import gc,json,math,sys,lzma,os as _os,struct as _st
getcontext().prec=50;gc.disable();PH=json.loads(sys.stdin.read()or'{}').get('phase');EN=PH=='entropy';zD=lambda L:E('d',[0.])*(1<<L);dG=lambda d:d.get if type(d)is dict else d.__getitem__;_d=lambda f:[[f()for _ in U]for _ in V3];V=range;mp=map;it=int;t=None;g=V(1,17);J=V(1,16);e2=1+1e-12;e3=1-1e-12;e4=1e-14;e5=1e-12;G9=10**9;e6=1e-11;e7=1e-15;W4=10000;W3=1000;VA=V(1,8);VB=V(1,16);VC=V(1,5);G2=lambda f,e:[[f(x,y)for y in V(e)]for x in V(e)];aD=V(16);Dx=V(17);Ex=V(18);U=V(2);V3=V(3);aG=V(58);V8=V(8);V9=V(9);en=enumerate;b=float;Y=max;X=min;S=sum;ab=abs;ln=len;pr=print;zp=zip;dp=math.sqrt;N=math.fsum;M=math.nextafter;u=math.inf
def iV(g):
	A=B=b(g)
	while Fr(A)>g:A=M(A,-u)
	while Fr(B)<g:B=M(B,u)
	return A,B
l=lambda a,b,N=M,o=u:(N(a[0]+b[0],-o),N(a[1]+b[1],o));o=lambda a,b,d=M,c=u:(d(a[0]-b[1],-c),d(a[1]-b[0],c))
def G(a,b,N=M,o=u):
	p,q=a;r,s=b
	if p>=0:return N((p if r>=0 else q)*r,-o),N((q if s>=0 else p)*s,o)
	if q<=0:return N((q if s<=0 else p)*s,-o),N((p if r<=0 else q)*r,o)
	v=p*r,p*s,q*r,q*s;return N(X(v),-o),N(Y(v),o)
def R(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return M(X(v),-u),M(Y(v),u)
def iQ(a,N=M,o=u):
	assert a[0]>=0;A=0. if a[0]==0 else N(dp(a[0]),-o);B=0. if a[1]==0 else N(dp(a[1]),o)
	while A>0 and N(A*A,o)>a[0]:A=N(A,-o)
	while a[1]>0 and N(B*B,-o)<a[1]:B=N(B,o)
	return A,B
def iL(a):assert a[0]>0;A=Dc(2).ln();w=Dc(10)**-40;B=(Dc(a[0]).ln()-w)/A;C=(Dc(a[1]).ln()+w)/A;return M(b(B),-u),M(b(C),u)
def iP(k):
	q,r=divmod(k,16);a=b(1<<r),b(1<<r)
	for _ in V(4):a=iQ(a)
	f=2.**q;return M(a[0]*f,-u),M(a[1]*f,u)
def aC(n,h):a=2.**-53;g=n*a/(1-n*a);return M(g*h,u)
Z=.0,.0;O1=1.,1.
def L(a,c,N=M,o=u):return(N(c*a[0],-o),N(c*a[1],o))if c>=0 else(N(c*a[1],-o),N(c*a[0],o))
aA=lambda a:Y(ab(a[0]),ab(a[1]))
def aR(a):return.0 if a[0]<=0<=a[1]else X(ab(a[0]),ab(a[1]))
def ai(a):return(.0,M(Y(a[0]*a[0],a[1]*a[1]),u))if a[0]<=0<=a[1]else G(a,a)
iw=lambda c,r:(M(c-r,-u),M(c+r,u))
def ig(v,s):n=it(round(v*s));assert ab(v-n/s)<.4/s;return M(n/s,-u),M(n/s,u)
def h(b):
	a=Z
	for t in b:a=l(a,t)
	return a
es=lambda f,a:Y(f-a[0],a[1]-f);iP=cache(iP)
@cache
def _f(k):
	q,r=divmod(k,64);o,l=divmod(r,4);h=iP(16*q+o)
	if l:
		g=b(1<<l),b(1<<l)
		for _ in V(6):g=iQ(g)
		h=G(h,g)
	return h
for _k in V(-3000,1000,197):_a=_f(_k);assert Dc(_a[0])<=Dc(2)**(Dc(_k)/64)<=Dc(_a[1])
for _k in V(-320,321,37):_a=iP(_k);assert Dc(_a[0])<=Dc(2)**(Dc(_k)/16)<=Dc(_a[1])
LD=Dc(2).ln();_LN2H=b(LD)*e2;assert sys.byteorder=='little'and memoryview(E('d',[1.5])).cast('B').cast('H')[3]==((1023<<4)|8);_l=[Dc(64+m).ln()/LD-Dc(6)for m in V(65)];_q=[_l[m+1]-_l[m]for m in V(64)];_r=[_l[m]-_q[m]*(64+m)-Dc('1e-11')for m in V(64)];_t=[b(_q[m]*64)for m in V(64)];_C0={};_C1={}
for _e in V(-105,3):
	_p2=2.**-_e;_de=Dc(_e)
	for _m in V(64):_ix=((_e+1023)<<6)|_m;_C0[_ix]=b(_de+_r[_m]);_C1[_ix]=_t[_m]*_p2
LT=[0]*512+[b((Dc(j)/1024).ln()/LD)for j in V(512,1024)];IL=1.4426950408889634
def bo(x,a=math.frexp,LT=LT,IL=IL,it=it):m,e=a(x);j=it(m*1024);u=m*1024/j-1;return e+LT[j]+(u-u*u/2+u*u*u/3)*IL
ly=[1.]*(1<<15);_D=_os.path.dirname(_os.path.abspath(__file__));_F=_os.path.join(_D,'files')
if _os.path.isfile(_os.path.join(_F,'compression.md')):_D=_F
_e=open(_os.path.join(_D,'compression.md')).read();_e=_e.rstrip('\n').split('\n')[-1];assert ln(_e)==14161;_b=lzma.decompress(b''.join(it.to_bytes(reduce(lambda n,c:n*93+ord(c)-32-(c>'&')-(c>'['),_e[i:i+49],0),40)for i in V(0,14161,49))[:11531],lzma.FORMAT_RAW,t,[{'id':33}]);lz={};_o=0
for(_k,_n)in zp('ray pulse fs codes arc0 c12 dirF flip psi ray2 sk theta c34 fshi skhi cc cc6 cc8'.split(),(522,1539,624,1384,630,144,64,642,60,348,336,696,256,96,112,4185,3696,2004)):lz[_k]=_b[_o:_o+_n];_o+=_n
bk=lambda a:lz[a]
def gb(g,w):A=bk(g);n=ln(A)//w;return[it.from_bytes(bytes(A[i*n+j]for i in V(w)),'big',signed=True)for j in V(n)]
ac={'cn':439806358181363,'cd':1250000000000000,'gn':560963400135047,'gd':625000000000000,'be':.01157350293,'ch':.07192891653,'C':.1112421738,'D':.56039009474,'z':.01164884364,'ta':[1.00384478625,.9829385006,1.01584079069,.96776072225],'eps4':[5e-11,5e-11,5e-11,5e-11],'sc':[.99907417269,.9956067054,.99351334571,.99231272951,.99151458185,.99091644298,.99045447579,.98939853928,.98959785246,.98977214828],'nu':.99752697991,'rp':.35162827684,'ze':[0,0,0],'zb':18,'zc':[[.00028829980881,.00029534356856,.00029305734135],[.00042620876632,.00043776568502,.00043375332031],[7.7492612044e-6,7.959386999e-6,7.8864349134e-6],[2.3559547651e-6,2.5565888815e-6,2.4710940864e-6],[7.7492389828e-6,7.9593647773e-6,7.8864126917e-6],5.6066262744e-11],'lm':19,'fl':{'pmin':1e-09,'plong':0.0001,'Qf':2e-08,'mcl':2e-10,'Rmu':2e-10,'pdet':1e-12,'mDel':6e-07,'abnu':1e-10,'mpiv':0.002,'spf':2e-07,'rows':9e-05}};hf,chi=ac['be'],ac['ch'];C,D,z=ac['C'],ac['D'],ac['z'];nv,mb,aJ=ac['ta'],ac['eps4'],ac['sc'];wq,bG=ac['nu'],ac['rp'];nw,fm,zb=[[v/1e9 for v in gb(f,4)]for f in('psi','theta','fs')];hg=[v/1e9 for v in gb('sk',3)];qu=gb('ray',3);mc=[W3*v for v in gb('ray2',2)];yg,yh=[[v/1e4 for v in gb(f,2)]for f in('c12','c34')];md=[v/1e8 for v in gb('pulse',3)];hk=[v/1e9 for v in gb('dirF',4)];jg=[];ts=0
for pj in gb('codes',2):ts+=pj;jg+=ts,
me=[*zp(*[iter(gb('arc0',2))]*3)];jm=it.from_bytes(bk('flip'),'little');zH=[v/1e7 for v in gb('cc',3)];zL=[v/2e5 for v in gb('cc6',2)];z8=[v/1e5 for v in gb('cc8',2)];_u=[v/1e8 for v in gb('fshi',2)];_v=[v/1e8 for v in gb('skhi',2)];assert ln(fm)==ln(qu)==ln(mc)==174;assert ln(nw)==15 and ln(zb)==156 and ln(hg)==112 and ln(zH)==1395 and ln(zL)==1848 and ln(z8)==1002 and ln(_u)==48 and ln(_v)==56;assert ln(md)==513 and ln(jg)==692 and ln(me)==105;assert ln(hk)==16;del lz;cj=0,1,2,3,3,3,3,3,2,1,0,0,0,0,0,0;W=[1<<cj[i]for i in V(16)];IX=[(d,n,m,p,H)for d in V3 for n in V(1,15)for m in V(1,16-n)for p in V(W[n])for H in V(W[m])];eb=[(d,i,p)for d in V3 for i in VB for p in V(W[i])];e=174;XY=[(x,y)for x in V(e)for y in V(e)];O=[s[0]for s in eb];Q=[s[1]for s in eb];kv=[s[2]for s in eb];kw={s:i for(i,s)in en(eb)};qv=[(n,p)for n in VA for p in V(W[n])];cb={}
for pj in jg:
	se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
	for zd in V(se-1,-1,-1):ck+=[(ck[-1]+1+(_p>>zd&1))%3]
	gd=0
	for wr in ck:gd=gd*3+wr
	cb.setdefault(se+1,set()).add(gd)
cb[12]|={71246};cb[13]|={1133303,200901,1164071,330820,213747,421674};ec=0,50,79;qw=[i.bit_count()for i in V(1<<16)];jh=[t]*9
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
			ed+=nx,
		jn+=ed,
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
		for _ in V(qy):ck+=[wr%3];wr//=3
		ck.reverse()
		for pk in(ck,ck[::-1]):
			bu=0;yi=True
			for ny in V(se):
				qz=(pk[ny+1]-pk[ny])%3
				if qz==0:yi=False;break
				bu=bu<<1|qz-1
			if yi:fn.setdefault((se,pk[0]),set()).add(bu)
bw={};dh={}
for n in g:
	cr=n//2;sf=n-cr
	for d in V3:
		hm=[]
		for yj in V(1<<cr):
			tw=jh[cr][d][yj];tx=jh[sf][(d+cr+qw[yj])%3]
			if cr%2==0:hm+=[tw+A for A in tx]
			else:hm+=[tw-A for A in tx]
		tz=[1 if A>0 else-1 if A<0 else nz(n,d,B)for(B,A)in en(hm)]
		for bu in fn.get((n,d),()):tz[bu]=-tz[bu]
		bw[n,d]=E('b',tz);dh[n,d]=E('b',[(d+n+qw[A])%3 for A in V(1<<n)])
del cb,fn,jh,jg,hm,tz;mj={};mk={};bz={};cg={};ch={};ev={};ce={}
for n in g:
	for d in V3:
		ce[n,d,n]=bw[n,d][:]
		for a in V(n-1,-1,-1):ny=ce[n,d,a+1];ce[n,d,a]=[A+B for A,B in zp(ny[::2],ny[1::2])]
if EN:
	for n in g:
		for m in V(n,17):
			cl=3.*2.**(n+m);T=[(1<<k)*S(oS(ce[n,d,k],ce[m,d,k])for d in V3)for k in V(n+1)];bz[n,m,0]=bz[m,n,0]=-T[0]/cl;bz[n,m,1]=bz[m,n,1]=T[n]/cl
			for j in V(2,n+2):v=(2*T[j-2]-T[j-1])/cl;bz[n,m,j]=bz[m,n,j]=v
	del ce;gc.collect()
else:
	zg={}
	def ic(n,d,k):
		if(B:=zg.get((n,d,k)))is not t:return B
		A=cj[X(n,15)];a=Y(k,A);U=[[]for _ in V(1<<k)]
		for b,c in en(ce[n,d,a]):U[b>>a-k].append((b>>a-A if A else 0,c))
		zg[n,d,k]=U;return U
	mg={};mh={}
	for n in g:
		for m in g:
			si,wm=cj[X(n,15)],cj[X(m,15)]
			for d in V3:
				for k in V(X(n,m)+1):
					cs=b(1<<k);wf=cs*2.**(n+m-Y(k,si)-Y(k,wm))
					if n>m:zh,zi=mg[m,n,d,k],mh[m,n,d,k];mg[n,m,d,k]=[[zh[q][p]for q in V8]for p in V8];mh[n,m,d,k]=[[zi[q][p]for q in V8]for p in V8];continue
					uc,ud=[[.0]*8 for _ in V8],[[.0]*8 for _ in V8]
					if si==0 and wm==0:uc[0][0]=cs*oS(ce[n,d,k],ce[m,d,k]);ud[0][0]=wf*cs
					else:
						Un,ws=ic(n,d,k),ic(m,d,k)
						for fo in V(1<<k):
							for ff,un in Un[fo]:
								ew,ex=uc[ff],ud[ff]
								for q,mi in ws[fo]:ew[q]+=un*mi;ex[q]+=1.
						uc=[[cs*v for v in I]for I in uc];ud=[[wf*v for v in I]for I in ud]
					mg[n,m,d,k],mh[n,m,d,k]=uc,ud
	del ce,zg
	for n in g:
		for m in g:
			zj=X(n,m);cl=2.**(n+m);jo,bd=W[X(n,15)],W[X(m,15)]
			for j in V(zj+2):
				ml,kx=[.0]*192,[.0]*192
				for d in V3:
					if j<2:ue,uf=mg[n,m,d,zj if j else 0],mh[n,m,d,zj if j else 0];_sg=-1 if j==0 else 1
					else:hn=j-2;ue,Sb,uf,Wb=mg[n,m,d,hn],mg[n,m,d,hn+1],mh[n,m,d,hn],mh[n,m,d,hn+1]
					for ff in V(jo):
						ad=(d*8+ff)*8
						if j<2:ml[ad:ad+bd]=[_sg*v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
						else:ml[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uf[ff][:bd],Wb[ff][:bd])]
				assert all((v*cl*8).is_integer()and ab(v*cl)<2**50 for v in ml);mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=N(ml)/3.;cg[n,m,j]=[(i,v)for i,v in en(ml)if v];ch[n,m,j]=[(i,v)for i,v in en(kx)if v]
	del mg,mh
	for k in Dx:
		for n in g:
			for m in g:
				oa=X(n,m);cm={1:2.**-(oa+1)}
				for hn in V(k,oa):cm[hn+2]=cm.get(hn+2,.0)+2.**-(hn+2)
				ct=k+1 if k else 0;cm[ct]=cm.get(ct,.0)-2.**-(k+1);ev[k,n,m]=[(j,w)for j,w in cm.items()if w]
def rP():
	y=lambda x:Fr(str(x));d,M,l,h,G=mp(y,(hf,chi,C,D,z));F=1-d;Y=Fr(2,3);g=[F*l+M*(1-l)/2,0,(F-M/2)*h,0];g[1]=F-Y+Y*l-Y*h/2-g[0];g[3]=Y-Y*l+Y*h/2-g[2];N=[y(v)for v in nv];R=[y(v)for v in mb]
	def BM(k):v=[N[t]**k*g[t]+(R[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	o,r=BM(1),BM(2);b=2*(o[0]+o[1])/F-1;u=(r[0]+r[1])/b-F;f=r[2]/b;J=F+u-G;q=(r[0]-b*G)/J;s=r[1]/J;j=[2*o[0]-F*(q+l),2*o[1]-F*(s+h),2*o[2]-F*l,2*o[3]-F*h];m=(F+u)/J;E=[y(v)for v in aJ];c=y(bG);e=y(wq);a=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(F+u)/F**2+G*k*e/F**2)),1<<58)for k in E];L=1/(S((1-c)*c**i*a[i]for i in V9)+a[9]*c**9);n=L*(S(E[i]*a[i]*(1-c)*c**i for i in V9)+E[9]*a[9]*c**9);p=[L*(1-c)*c**i*a[X(i,9)]for i in aD];return d,M,l,h,G,F,Y,g,N,R,b,u,f,q,s,j,m,E,c,e,a,L,n,p
def mm():
	J=G2(lambda x,y:qu[x]+qu[y]+mc[x]-mc[y],e);r=[[[0]*16 for _ in V(16)]for _ in U]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:r[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
	M=R(O1,iQ(iV(Fr(2))));F=R(O1,iQ(iV(Fr(6))));X_=(M,L(M,-1),Z),(F,F,L(F,-2))
	def N(g,m):
		A={}
		for(v,(i,j,b))in zp(g,m):
			if v:
				B=A.setdefault((i,j),[Z,Z,Z]);C=ig(v,10**4)
				for d in V3:B[d]=l(B[d],G(C,X_[b][d]))
		return A
	B=N(yh,[(i,j,b)for i in V(1,9)for j in V(1,9)for b in U]);C=[[Z]*e for _ in V(e)]
	def scale(a,i,j):return iQ(iV(Fr(r[a][i][j],3*W[i]*W[j])))
	s=[[[scale(o,i,j)if i and j else t for j in aD]for i in aD]for o in U]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:v=R((b(J[x][y]),b(J[x][y])),s[o-1][Q[x]][Q[y]]);t_=(X(Q[x],8),X(Q[y],8));C[x][y]=l(v,B[t_][O[x]])if t_ in B else v
	G_=[[[Z]*16 for _ in V(16)]for _ in U]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:G_[0 if o==1 else 1][Q[x]][Q[y]]=l(G_[0 if o==1 else 1][Q[x]][Q[y]],ai(C[x][y]))
	Y_=[[[iQ(R(G_[o][i][j],(b(3*W[i]*W[j]),b(3*W[i]*W[j]))))if i and j else O1 for j in V(16)]for i in V(16)]for o in U];C=G2(lambda x,y:R(C[x][y],Y_[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z,e);P=[(n,p)for n in V(1,4)for p in V(W[n])];h={};H={}
	for(R_,(I,u))in en(P):
		for(S_,(K,q))in en(P):T,a=Y(S_,R_),X(S_,R_);f=I,K,(u>>Y(0,I-K)^q>>Y(0,K-I)).bit_length();h[f]=h.get(f,0)+S(v*v for v in me[T*(T+1)//2+a]);H[f]=H.get(f,0)+3
	B=N(yg,[(i,j,b)for i in V(1,9)for j in V(i,9)for b in U]);D=[[Z]*e for _ in V(e)]
	for(x,y)in XY:
		if O[x]!=O[y]:continue
		b_,k=sorted((x,y));c,w=sorted((x%58,y%58))
		if Q[x]<=3 and Q[y]<=3:z=me[w*(w+1)//2+c][O[x]];f=Q[x],Q[y],(kv[x]>>Y(0,Q[x]-Q[y])^kv[y]>>Y(0,Q[y]-Q[x])).bit_length();v=L(iQ(iV(Fr(H[f]*z*z,h[f]))),1 if z>=0 else-1)
		else:g=jm>>(O[x]*1711+c*(115-c)//2+w)&1;v=b(1-2*g),b(1-2*g)
		f=X(X(Q[x],8),X(Q[y],8)),Y(X(Q[x],8),X(Q[y],8));D[x][y]=l(v,B[f][O[x]])if f in B else v
	def U_(x,y):return(Q[x],Q[y],(kv[x]>>Y(0,Q[x]-Q[y])^kv[y]>>Y(0,Q[y]-Q[x])).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%58,y%58,-1)
	E={};A={}
	for(x,y)in XY:
		if O[x]==O[y]:f=U_(x,y);E[f]=l(E.get(f,Z),ai(D[x][y]));A[f]=A.get(f,0)+1
	d={f:iQ((Y(R(E[f],(b(A[f]),b(A[f])))[0],.0),R(E[f],(b(A[f]),b(A[f])))[1]))for f in E};D=G2(lambda x,y:R(D[x][y],d[U_(x,y)])if O[x]==O[y]else Z,e);return D,C
if not EN:uk,ul=mm()
def gh(A,B):
	n,m=ln(A),ln(B[0]);A=[I[:]for I in A];B=[I[:]for I in B];M=[I[:]for I in A];N=[I[:]for I in B]
	for k in V(n):
		p=Y(V(k,n),key=lambda i:ab(A[i][k]));A[k],A[p]=A[p],A[k];B[k],B[p]=B[p],B[k];h=A[k][k];assert ab(h)>1e-14;g=A[k][k:];a=B[k]
		for i in V(k+1,n):
			if(f:=-A[i][k]/h):A[i][k:]=mp(oA,A[i][k:],mp(a0,oR(f),g));B[i]=list(mp(oA,B[i],mp(a0,oR(f),a)))
	l=[[.0]*n for _ in V(m)]
	for k in V(n-1,-1,-1):
		g,b,a,c=A[k][k+1:],1./A[k][k],B[k],k+1
		for j in V(m):r=l[j];r[k]=(a[j]-oS(g,r[c:]))*b
	X=[[l[j][k]for j in V(m)]for k in V(n)];return X,Y(ab(oS(M[i],l[j])-N[i][j])for i in V(n)for j in V(m))
def pq():
	z=V(e);z3=lambda v:[[[v]*18 for _ in Dx]for _ in Dx]
	def _ch(M,h):
		L=[[Z]*ln(M)for _ in M];g=u
		for a in V(ln(M)):
			for b in V(a+1):
				v=M[a][b]
				for t in V(b):v=o(v,G(L[a][t],L[b][t]))
				if a==b:assert v[0]>h;g=X(g,v[0]);L[a][b]=iQ(v)
				else:L[a][b]=R(v,L[b][b])
		return g
	tr=lambda M:[[M[j][i]for j in V(ln(M))]for i in V(ln(M[0]))];_5=lambda f:[[[[[f(d,i,j,p,H)for H in V8]for p in V8]for j in aD]for i in aD]for d in V3]
	def AP(A,B,o,t,q):
		n=ln(A);m=ln(B[0]);L=Y(Y(o[i][j]-A[i][j][0],A[i][j][1]-o[i][j])for i in V(n)for j in V(n));d=Y(Y(t[i][j]-B[i][j][0],B[i][j][1]-t[i][j])for i in V(n)for j in V(m));G=[[q[k][j]for k in V(n)]for j in V(m)];H=[[ab(v)for v in c]for c in G];N=Y(S(c)for c in H);R=D=.0
		for i in V(n):
			I=o[i];O=[ab(v)for v in I]
			for j in V(m):R=Y(R,ab(t[i][j]-oS(I,G[j])));D=Y(D,ab(t[i][j])+oS(O,H[j]))
		P=M((R+aC(n+5,D)+d+L*N)*e2,u);C=u
		for i in V(n):h=S(aA(A[i][j])for j in V(n)if j!=i);C=X(C,aR(A[i][i])-h-aC(n,h+aA(A[i][i])))
		if C>0:l=M(1/C*e2,u)
		else:
			f,_=gh(o,[[1. if i==j else.0 for j in V(n)]for i in V(n)]);a=[[.5*(A[j][k][0]+A[j][k][1])for j in V(n)]for k in V(n)];e=[[M(Y(A[j][k][1]-a[k][j],a[k][j]-A[j][k][0]),u)for j in V(n)]for k in V(n)];p=[[ab(v)for v in c]for c in a];g=E=.0
			for i in V(n):
				w=f[i];b=[ab(v)for v in w];J=S(b);E=Y(E,J+aC(n,J));F=.0
				for k in V(n):v=oS(w,a[k]);r=aC(n+2,oS(b,p[k]))+M(oS(b,e[k])*e2,u);F+=M(ab((1. if i==k else.0)-v)+r,u)*e2+e7
				g=Y(g,F+aC(n,F))
			assert g<1;l=M(E*e2/(1-g),u)
		K=M(l*P,u);assert K<1e-6;return K
	BI=lambda a:(a[0]+a[1])/2;an=lambda M:[[BI(v)for v in I]for I in M];BJ,Al,l_,A0,AQ,F,Y_,A1,BK,BL,AR,AS,C1,BN,BO,C2,C3,AT,c,BP,AC,BQ,C4,An=rP();AU=An[:14]+[1-S(An[:14])];AV=[Fr(round(nw[i]*G9),G9)for i in V(15)];AV[0]=-S(AV[i]*AU[i]for i in V(1,15))/AU[0];A3=[Fr(round(fm[x]*G9),G9)for x in z]
	for i in VB:uv=[x for x in z if Q[x]==i];pl=S(A3[x]for x in uv)/ln(uv);A3=[A3[x]-pl if Q[x]==i else A3[x]for x in z]
	C5=[AV[Q[x]-1]+A3[x]for x in z];E,o_,AW,AD,M_,f,dK,BR,AE,eI=mp(iV,(F,Y_,F-Y_,AR,AS,C1,BN,BO,C3,C4));AF,g_,It,BS,BT,AX,C6,q,A4,r=[[iV(v)for v in L]for L in(A1,C2,BK,BL,AT,An,AU,AV,A3,C5)];N=[iV(AU[Q[x]-1]/W[Q[x]])for x in z];Ao,R_,Ap,Aq,P,In=mp(iV,(BJ,Al,l_,A0,AQ,BP));C7=BI(o_);AY=Y(Y(aA(v)for v in q),Y(aA(v)for v in r));S_=z3(.0);Ar=iter(zb)
	for j in V(1,9):
		for i in V(1,j+1):
			for k in V(i+1):v=next(Ar);S_[i][j][k]=v;S_[j][i][k]=v
	As=z3(.0);Ar=iter(hg)
	for i in V(2,9):
		for j in V(1,i):
			for k in V(j+1):v=next(Ar);As[i][j][k]=v;As[j][i][k]=-v
	Ar=iter(_u)
	for i in V(9,13):
		for j in V(2,5):
			for k in V(j+1):v=next(Ar);S_[i][j][k]=v;S_[j][i][k]=v
	Ar=iter(_v)
	for i in V(9,13):
		for j in V(1,5):
			for k in V(j+1):v=next(Ar);As[i][j][k]=v;As[j][i][k]=-v
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];S_[1][m][k]+=v;S_[m][1][k]+=v
	AZ=[[[S_[n][m][k]+As[n][m][k]for k in Ex]for m in Dx]for n in Dx]
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];AZ[1][m][k]-=v;AZ[m][1][k]+=v
	def BU(t):
		E=z3(.0)
		for n in g:
			for m in g:
				E[n][m][0]=-t[n][m][0];E[n][m][1]=S(t[n][m]);A=.0
				for j in V(2,18):A+=t[n][m][j-2];E[n][m][j]=A-t[n][m][j-1]
		return E
	Au=BU(S_);C8=BU(AZ);Aa=Y(S(ab(S_[n][m][k])for k in Ex)for n in g for m in g);AG=_5(lambda*a:.0);B1=B2=0
	for d in V3:
		for(C9,(n,p))in en(qv):
			for(m,H)in qv[:C9+1]:
				if Y(n,m)<=5:v=zH[B1];B1+=1
				else:v=zL[B2];B2+=1
				AG[d][n][m][p][H]=v;AG[d][m][n][H][p]=v
	BV=0
	for d in V3:
		for n in V(8,15):
			for m in V(1,16-n):
				for p in V(W[n]):
					for H in V(W[m]):v=z8[BV];BV+=1;AG[d][n][m][p][H]=v;AG[d][m][n][H][p]=v
	Av=[[[[I[:]for I in AG[d][n][m]]for m in aD]for n in aD]for d in V3];Aw=[(n,p)for n in VC for p in V(1,W[n])];mt=[(d,Aw[A],Aw[b_])for d in V3 for A in V(ln(Aw))for b_ in V(A+1)];of=_5(lambda*a:.0)
	for(v,(d,(n,p),(m,H)))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
	for d in V3:
		for n in VC:
			for m in VC:
				A5=of[d][n][m]
				for H in V(1,W[m]):A5[0][H]=-S(A5[p][H]for p in V(1,W[n]))
				for p in V(1,W[n]):A5[p][0]=-S(A5[p][H]for H in V(1,W[m]))
				A5[0][0]=S(A5[p][H]for p in V(1,W[n])for H in V(1,W[m]))
	if EN:return{'SW':Av,'JT':of,'ex':Au,'fs':Aa}
	CA=G2(lambda x,y:of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else.0,e);BW=G2(lambda x,y:AG[O[x]][Q[x]][Q[y]][kv[x]][kv[y]],e);BX=lambda T,s:_5(lambda d,i,j,p,H:ig(T[d][i][j][p][H],s))
	def CB(T):return[[[ig(T[n][m][k],G9)for k in Ex]for m in Dx]for n in Dx]
	AH,BY=BX(AG,10**7),BX(of,10**8);BZ,dQ,Ba,aZ=mp(CB,(S_,AZ,Au,C8));AI=[[ig(v,10**7)for v in I]for I in BW];T=[[ig(v,10**8)for v in I]for I in CA];CC=lambda T:Y(ab(T[n][m][k]-round(T[n][m][k]*G9)/G9)for n in Dx for m in Dx for k in Ex)+1e-18;aM=CC(S_);CD=Aa+17*aM+aC(20,Aa);cc={k:(bz[k]-(CE:=aC(200,S(ab(v)for v in A)/3)),bz[k]+CE)for(k,A)in mj.items()};CF=Y(AH[d][n][m][p][H][1]for(d,n,m,p,H)in IX);CG=X(AH[d][n][m][p][H][0]for(d,n,m,p,H)in IX);CH=X(l(o(AW,L(o(R_,AH[d][n][m][p][H]),.5)),BY[d][n][m][p][H])[0]for d in V3 for n in VC for m in VC for p in V(W[n])for H in V(W[m]));AJ=[h(G(AH[d][i][j][p][H],L(C6[j-1],1/W[j]))for j in VB for H in V(W[j]))for(d,i,p)in eb];Ab=[l(o(L(E,2),R_),AJ[x])for x in z];cv=G2(lambda x,y:o(l(G(Ap,L(l(AJ[x],AJ[y]),.5)),L(l(G(Ab[x],r[y]),G(Ab[y],r[x])),.5)),AI[x][y])if O[x]==O[y]else l(G(Aq,L(l(AJ[x],AJ[y]),.5)),l(G(Ab[x],r[y]),G(Ab[y],r[x]))),e);del AH,BY
	def Bb(C,Is,i):
		D,E=AF[C],AF[C+1];d,H=It[C],It[C+1];J=l(D,E);A=R(l(G(D,d),G(E,H)),J);K=R(o(d,H),J);w,p,DE,DG,n,q,v=ai(A),ai(K),G(D,E),G(D,d),L(A,2),L(A,4),o(G(E,ai(H)),G(D,ai(d)));a=[[Z]*e for _ in z];M=[[Z]*e for _ in z]if i else t;g=j=u;N=l(AF[0],AF[1]);Y=BS[C]
		for x in z:
			for y in V(x if i else 0,e):
				if(C==0)!=(O[x]==O[y]):continue
				s=Is[x][y];assert s[0]>0 or s[1]<0;k=L(cv[x][y],.5);b=l(D,k);B=o(E,k)
				if i:h=T[x][y];B=l(B,h);P=G(ai(s),R(N,l(N,h)))
				else:P=ai(s)
				m=G(P,DE);c=G(m,G(b,B));assert c[0]>0;F=G(L(K,1. if s[0]>0 else-1.),iQ(c));Q=l(G(A,b),F);f=G(p,m);r=G(n,F);S=l(l(G(w,b),r),l(G(f,B),Y));U=o(G(A,B),F);W=l(o(G(w,B),r),l(G(f,b),Y));I=L(o(Q,DG),4)
				if i:I=o(I,G(n,h));X_=l(l(G(o(w,f),o(b,B)),G(q,F)),v);a[x][y]=a[y][x]=I;M[x][y]=M[y][x]=X_
				else:a[x][y]=I
				g=X(g,o(G(b,S),ai(Q))[0],o(G(B,W),ai(U))[0]);j=X(j,b[0],B[0])
		return a,M,g,j,A
	cy,Bc,CI,CJ,ah=Bb(0,uk,True);aQ,_,CK,CL,_=Bb(2,ul,False);del cv;Er=[G(E,r[y])for y in z];a0=[G(L(E,2),r[y])for y in z];a1=o(AW,R_);o5=L(o_,.5);a2=[G(o5,N[y])for y in z];g2,g3=g_[2],g_[3];Ax=[[Z]*e for _ in z];Ay=[[o5]*e for _ in z];Be=[[a2[y]for y in z]for _ in z];ad=[[Z]*e for _ in z];rD=[V(58*d,58*d+58)for d in V3]
	for d0 in V3:
		r0=rD[d0]
		for x in r0:
			a3=cy[x];a4=AI[x];Tx=T[x];ac=Ax[x];a5=Ay[x];a6=Be[x]
			for y in r0:ac[y]=o(l(g2,a3[y]),Er[y]);at=l(a1,l(a4[y],Tx[y]));a5[y]=at;a6[y]=l(E if x==y else Z,G(at,N[y]))
		for d1 in V3:
			if d0==d1:continue
			r1=rD[d1]
			for x in r0:
				a7=aQ[x];aJ=ad[x];ac=Ax[x]
				for y in r1:av=L(l(a7[y],aQ[y][x]),.5);aJ[y]=av;ac[y]=L(o(l(g3,av),a0[y]),.5)
	aQ=ad;Bd=Ax;a8=[G(AE,q[Q[x]-1])for x in z];E2=L(E,2);CM=X(o(o(g_[1],G(E2,l(a8[x],A4[y]))),(.0,2*aA(Ax[x][y])))[0]for t in V3 for w in V3 if t!=w for x in rD[t]for y in rD[w]);Bf=[Ay[x][:]+[Ax[y][x]for y in z]+[O1]for x in z];Az=[];Ac=[];U=h_=.0
	for d in V3:A6=list(rD[d]);A=[[Be[x][y]for y in A6]for x in A6];B=[Bf[x]for x in A6];Bg,Bh=an(A),an(B);A7,s=gh(Bg,Bh);U=Y(U,s);h_=Y(h_,AP(A,B,Bg,Bh,A7));Az+=[[I[:-1]for I in A7]];Ac+=[I[-1]for I in A7],
	A_=[];Bi=[]
	for d in V3:A6=list(rD[d]);Bi+=[h(G(N[A6[i]],iw(Ac[d][i],h_))for i in aG)];A_+=[[h(G(N[A6[i]],iw(Az[d][i][j],h_))for i in aG)for j in V(2*e)]]
	del Be,Bf;Bj=[[O1 if i==j else G(L(o_,.5),Bi[i])for j in V3]for i in V3];Bk,Bl=an(Bj),an(A_);AK,s=gh(Bk,Bl);U=Y(U,s);B0=AP(Bj,A_,Bk,Bl,AK);CN=[h(iw(AK[d][j],B0)for d in V3)for j in V(2*e)];B1=[S(AK[d][j]for d in V3)for j in V(2*e)];Ad=[[.0]*(2*e)for _ in z]
	for d in V3:
		for i in aG:Ad[58*d+i]=[Az[d][i][j]-C7/2*Ac[d][i]*(B1[j]-AK[d][j])for j in V(2*e)]
	CO=Y(es(B1[j],CN[j])for j in V(2*e));B2=Y(ab(v)for d in Ac for v in d);B3=Y(ab(B1[j]-AK[d][j])for d in V3 for j in V(2*e));AL=M((h_+o_[1]/2*((B2+h_)*(CO+B0)+h_*B3)+(o_[1]-o_[0])/2*B2*B3+aC(10,Y(ab(v)for I in Ad for v in I)+B2*B3/3))*e2,u);Bm=[I[:e]for I in Ad];Bn=[I[e:]for I in Ad];B5=[[Z]*e for _ in z]
	for d in V3:
		ae=[x for x in rD[d]if Q[x]<=4];Ae=[[G(T[x][y],N[y])for y in ae]for x in ae];B4=[[o(E if x==y else Z,Ae[a][b])for(b,y)in en(ae)]for(a,x)in en(ae)];At,Bo=an(B4),an(Ae);Bp,s=gh(At,Bo);U=Y(U,s);Bq=AP(B4,Ae,At,Bo,Bp)
		for(a,x)in en(ae):
			for(b0,y)in en(ae):B5[x][y]=R(iw(Bp[a][b0],Bq),N[y])
	aP=[G(L(ai(ah),4),h(R(h(G(N[y],G(T[x][y],B5[y][x]))for y in z),(b(3*W[Q[x]]),b(3*W[Q[x]])))for x in z if Q[x]==i))for i in VB]
	def A8(M):
		T=_5(lambda*a:Z)
		for d in V3:
			w=T[d]
			for x in rD[d]:
				t=w[Q[x]];C=kv[x];D=M[x]
				for y in rD[d]:t[Q[y]][C][kv[y]]=D[y]
		return T
	Br=_5(lambda*a:Z);Bs=_5(lambda*a:Z)
	for d in V3:
		a9,a_=Br[d],Bs[d]
		for x in rD[d]:
			aN,aO=a9[Q[x]],a_[Q[x]];kx=kv[x];ba=Bm[x];bb=Bc[x]
			for y in rD[d]:ky=Q[y];aB=kv[y];aN[ky][kx][aB]=o(G(E,L(l(iw(ba[y],AL),iw(Bm[y][x],AL)),.5)),f);aO[ky][kx][aB]=o(G(E,iw(Bn[y][x],AL)),bb[y])
	CP=R(h(Br[d][15][15][0][0]for d in V3),(3.,3.));CQ=R(h(Bs[d][15][15][0][0]for d in V3),(3.,3.));Af,B7,Ag,AM=A8(T),A8(B5),A8(Bc),A8(Bd)
	def A9(B,b):
		A=z3(Z);F=[[t]*16 for _ in V(16)]
		for n in V(1,16):
			for m in V(1,16):F[n][m]=[B[d][n][m][p][H]for d in V3 for p in V8 for H in V8]
		for n in g:
			a=F[X(n,15)]
			for m in g:
				C=a[X(m,15)]
				for j in V(X(n,m)+2):A[n][m][j]=R(h(L(C[r],c)for(r,c)in b[n,m,j]),(3.,3.))
		return A
	Ah=lambda B,f:_5(lambda d,i,j,p,H:G(v,f)if(v:=B[d][i][j][p][H])!=Z else Z);CR=lambda A,B:_5(lambda d,i,j,p,H:l(t,w)if((t:=A[d][i][j][p][H])!=Z)|((w:=B[d][i][j][p][H])!=Z)else Z)
	def B8(A,B):return[[[l(A[n][m][j],B[n][m][j])for j in Ex]for m in Dx]for n in Dx]
	aS=B8(A9(Ag,cg),A9(Ah(Af,ai(ah)),ch));CS=B8(A9(Br,cg),A9(Ah(B7,L(E,-1)),ch));CT=B8(A9(Bs,cg),A9(CR(Ah(B7,G(L(ah,2),E)),Ah(Af,L(ai(ah),-1))),ch));del B7,Br,Bs;ag=e//3;ax=[h(G(N[x],A4[x])for x in z if O[x]==d)for d in V3];ap=[o(A4[x],ax[O[x]])for x in z];aT=h(ai(m)for m in ax);aU=h(G(N[x],ai(ap[x]))for x in z);ay=h(G(G(N[x],ap[x]),h(G(N[y],G(B5[x][y],ap[y]))for y in V(ag*O[x],ag*O[x]+ag)))for x in z);Tx=l(G(ai(E),aT),G(E,l(aU,ay)));del B5;aV=[h(G(N[y],G(Ax[x][y],iw(Bn[y][x],AL)))for y in z)for x in z];az=[l(l(l(Tx,iV(Fr(1,10**19))),aP[i-1]),h(R(aV[x],(b(3*W[Q[x]]),b(3*W[Q[x]])))for x in z if Q[x]==i))for i in VB]
	def CW(i):A=o(l(g_[0],g_[1]),G(L(E,3),G(AE,q[i])));B=o(g_[0],L(g_[1],.5));C=o(l(E,M_),P);return o(R(G(ai(A),C),L(ai(E),3)),R(G(G(o_,ai(B)),C),o(l(G(E,Ao),M_),P)))
	Bu=[CW(i)for i in V(15)];AN=[az[X(n,15)-1]for n in g];BD=u;BE=.0;Uc=z3(Z);Ut=l(E,M_)
	for I in Dx:
		Aj=list(V(16,Y(I,1)-1,-1));J=ln(Aj);X_=[[Z]*J for _ in V(J)];Ak=[[Z]*J for _ in V(J)]
		for(K,n)in en(Aj):
			for(Bv,m)in en(Aj):X_[K][Bv]=o(h(L(CS[n][m][j],w)for(j,w)in ev[I,n,m]),L(BZ[n][m][I],2.**-I));Ak[K][Bv]=l(h(L(CT[n][m][j],w)for(j,w)in ev[I,n,m]),G(AD,L(dQ[n][m][I],2.**-I)))
			X_[K][K]=l(X_[K][K],R(M_,AX[n-1]))
		X_=[[L(l(X_[a][b],X_[b][a]),.5)for b in V(J)]for a in V(J)];Bw,Bx=an(X_),an(Ak);BD=X(BD,_ch(X_,.002));A7,s=gh(Bw,tr(Bx));U=Y(U,s);By=AP(X_,tr(Ak),Bw,tr(Bx),A7);BE=Y(BE,By)
		for(K,n)in en(Aj):AN[n-1]=l(AN[n-1],L(h(G(Ak[K][j],iw(A7[j][K],By))for j in V(J)),2.**I))
		af=[[o(o(R(Ut,AX[n-1])if n==m else Z,G(f,h(L(cc[n,m,j],w)for(j,w)in ev[I,n,m]))),L(BZ[n][m][I],2.**-I))for m in Aj]for n in Aj];af=[[L(l(af[a][b],af[b][a]),.5)for b in V(J)]for a in V(J)];ar=[[o(h(L(aS[n][m][j],w)for(j,w)in ev[I,n,m]),G(AD,L(dQ[n][m][I],2.**-I)))for m in Aj]for n in Aj];_ch(af,.1);aI=[[G(af[a][b],AX[Aj[b]-1])for b in V(J)]for a in V(J)];al,ao=an(aI),an(ar);au,s=gh(al,tr(ao));U=Y(U,s);aK=AP(aI,tr(ar),al,tr(ao),au);BE=Y(BE,aK)
		for(K,n)in en(Aj):
			aw=[au[j][K]*BI(AX[Aj[j]-1])for j in V(J)];aY=h(L(ar[K][j],aw[j])for j in V(J));aL=h(L(h(L(af[p][q],aw[q])for q in V(J)),aw[p])for p in V(J));AN[n-1]=o(AN[n-1],L(o(L(aY,2.),aL),2.**I))
			for(Bv,m)in en(Aj):Uc[n][m][I]=L(iw(au[Bv][K],aK),2.**I)
	Uv=z3(Z)
	for n in g:
		for m in g:
			Uv[n][m][0]=L(Uc[n][m][0],-1.);Uv[n][m][1]=h(Uc[n][m][k]for k in V(X(n,m)+1));aj=Z
			for j in V(2,X(n,m)+2):aj=l(aj,Uc[n][m][j-2]);Uv[n][m][j]=o(aj,Uc[n][m][j-1])
	aW=iV(1-S(An));aE=R(h(Ag[d][15][15][0][0]for d in V3),(3.,3.));aq=o(Ut,G(f,R(aW,(7.,7.))));assert aq[0]>0;Us=R(aE,aq);Ud=R(G(aE,iV(Fr(-1,7))),aq);Lu=[Uv[n][m][k]for n in g for m in g for k in V(X(n,m)+2)]+[Us,Ud];aF=(Y(aR(v)for v in Lu),Y(aA(v)for v in Lu));u_=u;B9=lambda t:(X(v[0]for v in t),X(v[1]for v in t));ak=lambda t,w,C:G(Ut,o(l(o(g_[0],G(E,G(AE,t))),w),G(E,C)))[0]
	for n in g:
		for m in g:
			i,j=X(n,15),X(m,15)
			for k in V(X(n,m)+2):
				a,b0=mj[n,m,k],mk[n,m,k];BA=[]
				for d in V3:
					for p in V(W[i]):
						for H in V(W[j]):
							x=(d*8+p)*8+H;Bt,BB=a[x],b0[x]
							if BB==0:continue
							BC=AM[d][i][j][p][H];CU=L(BC,Bt/BB)if ab(Bt)==BB else(-aA(BC),-aR(BC));BA+=[l(o(CU,G(E,A4[kw[d,j,H]])),G(L(ah,2),Af[d][i][j][p][H]))]
				assert BA;u_=X(u_,ak(q[i-1],B9(BA),Uv[n][m][k]))
	def G_(v):return-aA(v),-aR(v)
	for m in g:j=X(m,15);u_=X(u_,ak(q[14],B9([o(G_(AM[d][15][j][0][H]),G(E,A4[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),ak(q[j-1],B9([o(G_(AM[d][j][15][H][0]),G(E,A4[kw[d,15,0]]))for d in V3 for H in V(W[j])]),Z))
	for d in V3:
		for aX in(Us,Ud):u_=X(u_,ak(q[14],o(G_(AM[d][15][15][0][0]),G(E,A4[kw[d,15,0]])),aX))
	del Af,AM,Ag;B_=[o(Bu[X(n,15)-1],AN[n-1])for n in g];C0=iV((1-S(An))/7);aH=l(M_,G(CP,C0));assert X(C0[0],aH[0])>0;CY=o(o(Bu[14],az[14]),R(G(ai(CQ),C0),aH));CZ=X(l(l(P,G(f,cc[n,m,j])),Ba[n][m][j])[0]for n in g for m in g for j in V(X(n,m)+2));Ca=[[[R(l(l(P,G(f,cc[n,m,j])),Ba[n][m][j]),ai(E))if n and m and j<X(n,m)+2 else Z for j in Ex]for m in Dx]for n in Dx];Cb=R(P,ai(E));BF=u
	for n in V(18):
		for m in V(18):
			for j in Ex:
				if j==1 and n==m or j>=2 and j>=X(n,m)+2:continue
				Cc=Ca[n][m][j]if 0<n<17>m>0 else Cb;BF=X(BF,l(R_ if not(0<n and 0<m and n+m<=15)else Z,G(G(BT[X(Y(n-1,0),9)],BT[X(Y(m-1,0),9)]),Cc))[0])
	Cd=[S(aA(T[x][y])*N[y][1]for y in z)for x in z];Ce=(Fr(str(chi))-Fr(Y(it(round(Av[d][n][m][p][H]*G9))for(d,n,m,p,H)in IX),G9))/2;BG=[it(round(BW[x][y]*10**7))for x in z for y in z];Cf=X(Fr(1,10)-Fr(Y(ab(v)for v in BG),10**7),Fr(str(chi))-Fr(Y(BG),10**7),Fr(X(BG),10**7)+Fr(1,10));BH={'pmin':X(v[0]for v in B_),'plong':CY[0],'Qf':u_,'q1':CM,'mcl':CZ,'Rmu':BF,'pdet':X(CI,CK),'pU':X(CJ,CL),'mDel':X(iV(Fr(1,10))[0]-Y(aA(v)for I in AI for v in I),R_[0]-Y(v[1]for I in AI for v in I),X(v[0]for I in AI for v in I)+iV(Fr(1,10))[0]),'abnu':eI[0]-In[1],'mpiv':BD,'spf':(R_[0]-CF)/2,'spa0':iV(Fr(1,3))[0]-Ao[1]-(R_[1]-CG)/2,'rows':E[0]-iV(Fr(1,W4))[1]-Y(h(G(Ay[x][y],N[y])for y in z)[1]for x in z),'pmax':iV(Fr(7,100))[0]-Y(aA(v)for I in T for v in I),'prow':R(E,(21.,21.))[0]-Y(v+aC(120,v)for v in Cd),'chi_a2':X(AW[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-R_[1]),'chi_a':AW[0]-R_[1],'ds1':X(dK[0]-aF[1],BR[0]/2)-(1+AE[1])*AY,'ds2':AD[0]-(aA(o(dK,L(BR,.5)))+aF[1]+3*(1+AE[1])*AY),'cup':X(E[0]+M_[0],3*f[0])-(P[1]+f[1]+CD),'z_h7':P[0]-R(f,(7.,7.))[1],'rbez':o(l(G(E,Ao),M_),P)[0],'CD3':1-(Ap[1]+Aq[1]+3*AY),'pm_CD':X(Ap[0],Aq[0]/2)-AY,'u_min':X(v[0]for v in AF),'pcoef':CH,'tau_min':X(v[0]for v in It),'epar':M_[0],'s0':AD[0],'hgeom':f[0]};BH={k:v-aC(20,ab(v)+1)for(k,v)in BH.items()};return{'mg':BH,'rs':U,'SW':Av,'JT':of,'ex':Au,'fs':Aa,'pole':[v[0]for v in B_],'iradii':(h_,B0,Bq,AL,BE),'es':Ce,'em':Cf}
bb=pq();del mj,mk,cg,ch,ev,XY,IX,kw
if not EN:del uk,ul;gc.collect()
del nw,fm,zb,hg,qu,mc,_u,_v;del yg,yh,md,hk,me,jm,zH,zL,z8;ft=[[0]]
for k in V(15):ft+=[[w for v in ft[-1]for w in(v+(1<<k),v)]]
def hs():return[[[[E('I'),E('d'),{},t],[E('I'),E('d'),{},t]]for _ in V3]for _ in V3]
KT={}
def kT(k):
	if(K:=KT.get(k))is t:K=KT[k]=[(x>>k&1)<<k|ft[k][x&((1<<k)-1)]for x in V(1<<k+1)]
	return K
def qg(I,k,i=E,zp=zp,ln=ln,f=t):
	B=k+1;b,E=I[0],I[1];K=kT(k);a=1<<B;M=a-1
	if E is f:
		if a<=ln(b)>>1:
			A=[i('I')for _ in V(a)];e=[A[K[m]].append for m in V(a)]
			for x in b:e[x&M](x>>B)
			A=[(g,f)if g else f for g in A]
		else:
			A={}if a>2*ln(b)else[f]*a;h=dG(A)
			for x in b:
				c=K[x&M];g=h(c)
				if g is f:g=A[c]=i('I'),f
				g[0].append(x>>B)
	elif a<=ln(b)>>1:
		A=[([],[])for _ in V(a)];e=[A[m]for m in K]
		for x,d in zp(b,E):p,q=e[x&M];p.append(x>>B);q.append(d)
		A=[g if g[0]else f for g in A]
	else:
		A={}if a>2*ln(b)else[f]*a;h=dG(A)
		for x,d in zp(b,E):
			c=K[x&M];g=h(c)
			if g is f:g=A[c]=i('I'),i('d')
			g[0].append(x>>B);g[1].append(d)
	I[2][k]=A;return A
def jy(I,l,k,av,oB=oB,e=Y,en=en,d=t,ln=ln):
	C=l-k;E=C-1;A,F=I[0],ly if av else I[1];n=ln(A);B={}if 1<<k+1>2*n else[d]*(1<<k+1);i=0
	while i<n:y=A[i];p=y>>C;b=y>>E&1;D=oB(A,(2*p+b+1)<<E,i,n);a=d if av else F[i:D];B[b<<k|p]=A[i:D],a,(2*p+2*b-1)<<E,1. if av else 1/e(a);i=D
	H=[(c,*g)for c,g in(B.items()if type(B)is dict else en(B))if g is not d],B;I[2][k]=H;return H
def ei(I,av):
	if(A:=I[4])is t:A=I[4]=dict.fromkeys(I[0],1.)if av else dict(zp(I[0],I[1]))
	return A
gp={}
def ej(A,a):
	C=[]
	for d in V3:
		for i in V3:
			for B in U:
				if(I:=A[d][i][B])[0]:I[0]=[*I[0]];I[1]=[*I[1]];I.append(Y(I[1]));C+=[(d,i,B,0 if(B if a&1 else 1-B)else 1,I)]
	return C
_MG=S(15<<(128*i+124)for i in V(128));_L1=1<<124;_L14=14<<124;_z=[2.**k for k in V(160)];_g=[2.**-k for k in V(160)];_ML=[(1<<(128<<k))-1 for k in V(8)];_h=_st.Struct('<'+'Q8x'*128).pack;_Z1=(0,)*128;_hi=_st.Struct('<'+'8xQ'*128).unpack
def _cu(u,i,s,F,g):
	assert g<_L1;v=u[i][s]+g
	if v>=_L14:
		m=_MG
		for b in F:assert(b&m)==0
		v=_L1+g
	u[i][s]=v
def _fq(A,B,L):
	if not A:return t
	e=_z[62+L];n=1<<L;m=[0.]*(n>>4);u=bytearray(16<<Y(L,7));b=memoryview(u).cast('Q')[::2]
	for r,v in zp(A,B):
		b[r]=it(v*e);c=r>>4
		if v>m[c]:m[c]=v
	return[it.from_bytes(u[j<<8:j+8<<8],'little')if any(m[j:j+8])else 0 for j in V(0,n>>4,8)],m,Y(m)
def _fd(F,g,L,h,c=E,mp=mp,a0=a0,oA=oA,oR=oR,_g=_g,_MG=_MG,_Z1=_Z1):
	if not g:return
	assert h<(1<<128);s=_g[60+L]*(1.-2.**-51);m=_MG;a=type(F)is c;f=oR(s);n=ln(g);l=any(F);r=_Z1
	for j in V(0,n,32):
		e=g[j:j+32];g[j:j+32]=[0]*ln(e)
		if not any(e):continue
		for b in e:
			if b:assert(b&m)==0
		v=mp(a0,f,chain.from_iterable(_hi(b.to_bytes(2048,'little'))if b else r for b in e));o=j<<7;p=F[o:o+4096]if l else();w=list(mp(oA,p,v)if any(p)else v);F[o:o+4096]=c('d',w)if a else w
def terms(G):return S(2<<X(a,l)for a in V(1,G)for l in V(1,G+1-a))
DEPTH=500000
assert ac['lm']==19 and 3*(2*S(mp(terms,V(1,15)))+3*terms(21)+2*terms(19))+100000<DEPTH
EP={};TQ=[3.125e-17]*13+[1.5625e-17]*12 if EN else[1.4e-10]*13+[2e-12]*12
def nb(rj,B,a,l,bx,cz,apr=True,av=False,tL=0,czb=t,cub=t,pL=False,zp=zp,ln=ln,mx=Y,mn=X,it=it,en=en,V=V,V2=U,V3=V3,v=t,TQ=TQ,_z=_z,kT=kT,qg=qg,jy=jy,ei=ei,dG=dG,_cu=_cu,ft=ft,oB=oB):
	n=[.0]*3
	if(W:=gp.get((a,l,bx)))is v:W=gp[a,l,bx]=a+l<=bx,[(a+l-2*k-1,k,l-k)for k in V(mn(a,l))if a+l-2*k-1<=bx]
	sz,N=W;O=[[],[],[]];T=TQ[tL]if apr else.0
	if tL:sz=sz and a+l==tL;N=[m for m in N if m[0]==tL]
	for q in rj:O[q[0]].append(q)
	if sz:
		al=a+l;Ts=(TQ[al]if(tL or pL)else 0)if apr else 0;uw=czb is not v and al>=7 and l>=4
		for d in V3:
			if not O[d]:continue
			kb={}
			for _,i,J,H,A in O[d]:
				if not(C:=B[d][H])[0]or(Ts and not av and A[4]*C[3]<Ts):continue
				if uw and ln(C)>5 and C[5]is not v:
					if(I:=kb.get(H))is v:Fq,_,mE=C[5];I=[(j,y)for j,y in en(Fq)if y],(Ts/mE if Ts else 0),mE;kb[H]=I
					Yc,Z,mE=I;K=czb[al][i][J];sc=_z[62+al-(0 if av else l)];_cu(cub[al],i,J,K,it(A[4]*sc)*((1<<62)if av else it(mE*_z[62+l])))
					if av:
						ci=it(A[4]*sc)
						if l<7:
							c_=(ci*Yc[0][1]);aa=7-l;mk=(1<<aa)-1;ab=l+7
							for x in A[0]:K[x>>aa]+=c_<<((x&mk)<<ab)
						else:
							sh=l-7;af=[(j,ci*yc)for j,yc in Yc]
							for x in A[0]:
								o=x<<sh
								for j,cy in af:K[o+j]+=cy
					elif l<7:
						yc=Yc[0][1];aa=7-l;mk=(1<<aa)-1;ab=l+7
						for x,e in zp(A[0],A[1]):
							if e>=Z:K[x>>aa]+=(it(e*sc)*yc)<<((x&mk)<<ab)
					else:
						sh=l-7
						for x,e in zp(A[0],A[1]):
							if e>=Z:
								ci=it(e*sc);o=x<<sh
								for j,yc in Yc:K[o+j]+=ci*yc
					continue
				F=cz[al][i][J]
				if av:
					for x,e in zp(A[0],oR(A[4])if A[1]is v else A[1]):
						if e>=Ts:
							Q=x<<l
							for y in C[0]:F[Q+y]+=e
				else:
					if(I:=kb.get(H))is v:q=[*zp(C[0],C[1])];I=q,(Ts/C[3]if Ts else 0);kb[H]=I
					I,Z=I;nI=ln(I)
					if nI==1:
						y0,E0=I[0]
						for x,e in zp(A[0],A[1]):
							if e>=Z:F[(x<<l)+y0]+=e*E0
					elif nI==2:
						(y0,E0),(y1,E1)=I
						for x,e in zp(A[0],A[1]):
							if e>=Z:Q=x<<l;F[Q+y0]+=e*E0;F[Q+y1]+=e*E1
					else:
						for x,e in zp(A[0],A[1]):
							if e>=Z:
								Q=x<<l
								for y,E in I:F[Q+y]+=e*E
	for L,k,X in N:
		TL=(TQ[L]if pL else T)if apr else.0
		for d in V3:
			if not O[d]:continue
			s={}
			for _,i,J,H,A in O[d]:
				if not(C:=B[d][1-H])[0]or(TL and not av and A[4]*C[3]<TL):continue
				F=cz[L][i][J]
				if czb is not v and X>=5 and L>=7 and ln(C)>5 and C[5]is not v:
					if(RR:=C[2].get(k+32))is v:
						Fq,Fm,mE=C[5];R=[];Rm=[v]*(2<<k)if k<=9 else{}
						if X<=8:
							ad=X-1;ms=mn(7,l)-ad;mm=(1<<ms)-1;ab=ad+7;ml=_ML[ad];nm=1<<(ad-4)
							for p in V(1<<k):
								for b in V2:
									hb=(p<<1)|b;sm=hb*nm;mv=mx(Fm[sm:sm+nm])if nm>1 else Fm[sm]
									if mv:yb=Fq[hb>>ms];yb=(yb>>((hb&mm)<<ab))&ml if ms else yb;z=(yb,1/mv,1-b);ky=b<<k|p;R+=[(ky,*z)];Rm[ky]=z
						else:
							nc=1<<(X-8);nm=nc<<3
							for p in V(1<<k):
								for b in V2:
									sb=(p<<1|b)*nc;sm=(p<<1|b)*nm;mv=mx(Fm[sm:sm+nm])
									if mv:z=([(j,y)for j,y in en(Fq[sb:sb+nc])if y],1/mv,(1-b)*nc);ky=b<<k|p;R+=[(ky,*z)];Rm[ky]=z
						RR=C[2][k+32]=R,Rm,mE
					R,Rm,mE=RR;sp=ln(A[0])*2<ln(R);K=czb[L][i][J];sc=_z[62+L-(0 if av else l)];_cu(cub[L],i,J,K,mn(1<<k,ln(A[0]))*it(A[4]*sc)*((1<<62)if av else it(mE*_z[62+l])))
					if sp:
						_T=kT(k);_M=(1<<k+1)-1;rg=dG(Rm);row=zp(A[0],oR(A[4])if av else A[1])
						if X<=8:
							aa=8-X;mk=(1<<aa)-1;ab=X+6
							for x,e in row:
								if(z:=rg(_T[x&_M]))is not v and e>=z[1]*TL:
									hb=((x>>k+1)<<1)|z[2]
									if aa:K[hb>>aa]+=(it(e*sc)*z[0])<<((hb&mk)<<ab)
									else:K[hb]+=it(e*sc)*z[0]
						else:
							sh=X-7
							for x,e in row:
								if(z:=rg(_T[x&_M]))is not v and e>=z[1]*TL:
									ci=it(e*sc);o=((x>>k+1)<<sh)+z[2]
									for j,yc in z[0]:K[o+j]+=ci*yc
					else:
						S=A[2].get(k)or qg(A,k);w=dG(S)
						if av:
							ci=it(A[4]*sc)
							if X<=8:
								aa=8-X;mk=(1<<aa)-1;ab=X+6
								for ky,yb,Z,ae in R:
									if(P:=w(ky))is v:continue
									c_=ci*yb
									for A2 in P[0]:hb=(A2<<1)|ae;K[hb>>aa]+=c_<<((hb&mk)<<ab)if aa else c_
							else:
								sh=X-7
								for ky,Yc,Z,ob in R:
									if(P:=w(ky))is v:continue
									af=[(ob+j,ci*yc)for j,yc in Yc]
									for A2 in P[0]:
										o=A2<<sh
										for jo,cy in af:K[o+jo]+=cy
						elif X<=8:
							aa=8-X;mk=(1<<aa)-1;ab=X+6;ac=A[4]
							for ky,yb,Z,ae in R:
								Z*=TL
								if ac<Z or(P:=w(ky))is v:continue
								if aa:
									for A2,e in zp(P[0],P[1]):
										if e>=Z:hb=(A2<<1)|ae;K[hb>>aa]+=(it(e*sc)*yb)<<((hb&mk)<<ab)
								else:
									for A2,e in zp(P[0],P[1]):
										if e>=Z:K[(A2<<1)|ae]+=it(e*sc)*yb
						else:
							sh=X-7;ac=A[4]
							for ky,Yc,Z,ob in R:
								Z*=TL
								if ac<Z or(P:=w(ky))is v:continue
								for A2,e in zp(P[0],P[1]):
									if e>=Z:
										ci=it(e*sc);o=(A2<<sh)+ob
										for j,yc in Yc:K[o+j]+=ci*yc
					continue
				if apr:
					if(GR:=s.get(H))is v:GR=s[H]=C[2].get(k)or jy(C,l,k,av)
					R,Bm=GR
					if ln(A[0])*2<ln(R):
						_T=kT(k);_M=(1<<k+1)-1;A5=dG(Bm)
						for x,e in zp(A[0],A[1]):
							if(I:=A5(_T[x&_M]))is not v and e>=I[3]*TL:
								Q=((x>>k+1)<<X)-I[2]
								for c,E in zp(I[0],I[1]):F[Q+c]+=e*E
					else:
						S=A[2].get(k)or qg(A,k);w=dG(S);ac=A[4]
						for ky,M,Y,b,Z in R:
							Z*=TL
							if ac<Z or(P:=w(ky))is v:continue
							nm=ln(M)
							if nm==1:
								c0,E0=M[0]-b,Y[0]
								for A2,e in zp(P[0],P[1]):
									if e>=Z:F[(A2<<X)+c0]+=e*E0
							elif nm==2:
								c0,c1,E0,E1=M[0]-b,M[1]-b,Y[0],Y[1]
								for A2,e in zp(P[0],P[1]):
									if e>=Z:Q=A2<<X;F[Q+c0]+=e*E0;F[Q+c1]+=e*E1
							else:
								A0=[*zp(mp(oA,M,oR(-b)),Y)]
								for A2,e in zp(P[0],P[1]):
									if e>=Z:
										Q=A2<<X
										for c,E in A0:F[Q+c]+=e*E
				else:
					G=C[2].get(k)or jy(C,l,k,av);A5=dG(G[1]);_T=kT(k);_M=(1<<k+1)-1
					for x,e in zp(A[0],oR(A[4])if A[1]is v else A[1]):
						if(I:=A5(_T[x&_M]))is not v:
							Q=(x>>k+1<<X)-I[2]
							for c in I[0]:F[Q+c]+=e
	assert l>0
	for d,i,J,H,A in rj:
		if not(C:=B[d][1-H])[0]:continue
		if a<l:
			L=l-a
			if L<=bx and(not tL or L==tL):
				assert A[1]is not v;t=(1-H)^(a&1);F=cz[L][i][t]
				if(U:=A[3])is v:
					U=[.0]*(1<<a);f=ft[a]
					for x,e in zp(A[0],A[1]):U[f[x]]+=e
					A[3]=U
				if czb is not v and not av and L>=7 and ln(C)>5 and C[5]is not v:
					K=czb[L][i][t];Fq,_,mE=C[5];sc=_z[62-a];nc=1<<(L-7);_cu(cub[L],i,t,K,ln(U)*it(mx(U)*sc)*it(mE*_z[62+l]))
					for h,e in en(U):
						if e:
							ci=it(e*sc);sb=h*nc
							for j in V(nc):
								if(yc:=Fq[sb+j]):K[j]+=ci*yc
					continue
				g=C[0];A1=ly if av else C[1];Z_=0
				for h,e in en(U):
					if e:
						j=h<<L;m=oB(g,j,Z_);Z_=oB(g,j+(1<<L),m)
						for y,E in zp(g[m:Z_],A1[m:Z_]):F[y-j]+=e*E
		elif a>l:
			L=a-l
			if L<=bx and(not tL or L==tL):
				assert A[1]is not v;F=cz[L][i][J];u=(1<<l)-1;G=ei(C,av)
				if(D:=G.get(-1))is v:A6=ft[l];D=G[-1]=[G.get(A6[r])or 0 for r in V(u+1)]
				S=A[2].get(l-1)or qg(A,l-1);w=dG(S);K=kT(l-1)
				for r,E in en(D):
					if E and(P:=w(K[r]))is not v:
						for A2,e in zp(P[0],P[1]):F[A2]+=e*E
		elif tL<2:
			assert A[1]is not v;go=ei(C,av).get;f=ft[a];bj=.0
			for x,e in zp(A[0],A[1]):
				if(E:=go(f[x])):bj+=e*E
			n[i]+=bj
	return n
def gr(g):return{L:[[[.0]*(1<<L)for _ in U]for _ in V3]for L in g}
db=lambda x,a:Fr(str(x))
def gs():
	z,K,L,D_,Q,E,_,u_,BK,BL,Z,A6,A7,_,_,_,_,W,B,BP,w,C,A8,_=rP();A={'be':z,'ch':K,'C':L,'D':D_,'z':Q,'nu':BP,'r':B,'ta':BK,'eps4':BL,'sc':W};X_=E-Fr(2,3);G=[Fr(0)]+[C*(1-B)*B**(n-1)*w[X(n,10)-1]for n in V(1,81)];_j=Fr(30970477,5000000000);_a=Fr(323,1000);_l=1-Fr(3582433,5000000000);_s=B*_l;_b=(_a-_j)*(1-B)/(1-_s);_g_=lambda r:81*r/((1+r)*(2+r)**2);ps=_g_(B)+(_b*_g_(_s)-_a*_g_(B))/(2*C);A9=bb['SW'];b_=K*(1-S(G[n]*S(G[1:16-n])for n in V(1,15)));N_=[];c={}
	for i in V3:
		bj=Fr(0)
		for n in VA:
			d=[]
			for r in V(1<<n):
				AA=dh[n,i][r];H=0
				for k in V(cj[n]):H=2*H+1-(r>>k&1)
				d+=K-db(A9[AA][n][n][H][H],G9),
			e_=G[n]**2*S(d)/2**(2*n+1);c[i,n]=e_;bj+=e_
		N_+=bj,
	S_=S(N_)/3;AB=[S_-N_[i]for i in V3];ae=bb['ex'];f=bb['fs'];g_=[b(v)for v in G]+[.0]*20;F=[.0]+[b(W[X(n,10)-1])for n in V(1,100)];h,T,l,o=b(K),b(Q),b(A7),b(E);AE=h+(T+l*Y(ab(v)for v in bz.values())+f)/o**2;xi=[[]for _ in V(18)];U=[.0]*81;p=[];D=.0;R=[[]for _ in V(81)];q={}
	for n in g:
		for m in g:
			for j in Ex:x=ae[n][m][j]*G9;k=round(x);assert ab(x-k)<.001;q[n,m,j]=k/G9
	for n in V(1,61):
		for m in V(1,61):
			ja=.0 if n+m<=15 else h;s=X(n,m);t=[(.5,n+m,0),(2.**(-1-s),ab(n-m),1)]+[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(s)];y=g_[n]*g_[m];A0=F[n]*F[m]/o**2
			for M_,J,j in t:
				A1=l*bz.get((n,m,j),.0);A2=q[n,m,j]if Y(n,m)<17 else.0;A3=y*M_*(ja+A0*(T+A1+A2));mu=y*M_*(ja+A0*(T+ab(A1)+ab(A2)))
				if J<=17:xi[J].append(y*M_*ja)
				if J<=80:R[J].append(A3);U[J]+=mu
				if J>=1:p+=[A3];D+=mu
	assert C>Fr(99,100)and all(C*u>Fr(99,100)for u in w)
	for j in V(1,81):ct=b((1-B)*B**(j-1)*(_a-(_a-_j)*_l**(j-1)));R[j].append(-ct);U[j]+=ct
	p+=[b(_b-_a)];D+=b(_a-_b);R=[N(L)for L in R];a=AE*2*b(C*w[9]*B**60)*e2;AG=[R[j]-(U[j]*2e-13+a+1e-18)for j in V(81)];AH=[R[j]+(U[j]*2e-13+a+1e-18)for j in V(81)];A4=N(p);A5=b(1-z-b_-S_)+A4-(D*2e-13+a);vs=b(1-z-b_-S_)+A4+(D*2e-13+a);assert A5>0;I=M(1/vs,-u)*e3;Y_=M(1/A5,u)*e2;O=[];e=[];assert all(AG[j]>N(xi[j])*e2+a+1e-15 for j in V(1,18))
	for i in V3:P=b(AB[i]);O+=[M((1+(I if P>=0 else Y_)*P)/3,-u)*e3];e+=[M((1+(Y_ if P>=0 else I)*P)/3,u)*e2]
	return{'ex':A,'a':X_,'ab':A8,'Di':N_,'db':c,'Rm':R,'Rl':AG,'Rh':AH,'tl':I,'th':Y_,'tm':.5*(I+Y_),'B_lo':O,'B_hi':e,'Wl':[M((1-O[i])*O[i]+2*I/9,-u)*e3 for i in V3],'Wh':[M((1-e[i])*e[i]+2*Y_/9,u)*e2 for i in V3],'Gl':M(I*b(C*ps),-u)*e3,'pl':[M(b(v),-u)*e3 for v in G],'ph':[M(b(v),u)*e2 for v in G],'pm':[b(v)for v in G],'fs':f}
K=gs();Kt=K['tl'];Kh=K['th'];Kp=K['pl'];Pm=K['pm'];Ka=K['a'];del bz
def td(n,r):k=cj[n];return ft[k][r&((1<<k)-1)]
_j=[[td(k,r)for r in V8]for k in V(4)]
def fw():
	F=3*K['tm'];A8,of=bb['SW'],bb['JT'];v,A9=chi,b(Ka);Y_={a:[[Pm[a]/(3<<a)]*(1<<a)for _ in V3]for a in J};M={a:[[.0]*(1<<a)for _ in V3]for a in J};X_={a:[[.0]*(1<<a)for _ in V3]for a in J};T0=Fr(K['tm']);T1=C=Y(Fr(Kh)/T0,T0/Fr(Kt));R=S=u;T=[t]+[[[[[[]for _ in U]for _ in V(W[n])]for _ in V3]for _ in V3]for n in J];U_=[t]+[[[[[]for _ in U]for _ in V(W[m])]for _ in V3]for m in J]
	for n in J:
		tb=_j[cj[n]];w=W[n]
		for i in V3:
			B,x=bw[n,i],dh[n,i];D=[T[n][i][d][p][A].append for d in V3 for p in V(w)for A in U]
			for r in V(1<<n):D[(x[r]*w+tb[r&7])*2+(B[r]>0)](r)
	for m in J:
		Q=cj[m];sk=W[m];e=V(1<<m)
		if Q==0:
			for d in V3:B=bw[m,d];U_[m][d][0][1]=[*oC(e,mp(oL,oR(0),B))];U_[m][d][0][0]=[*oC(e,mp(oL,B,oR(0)))]
		else:
			sh=m-Q
			for d in V3:
				B=bw[m,d];D=[U_[m][d][q][A].append for q in V(sk)for A in U]
				for r in e:D[(r>>sh)*2+(B[r]>0)](r)
	y={}
	def z(m,g):
		if(h:=y.get((m,g)))is not t:return h
		b=Pm[m]/(3<<m);B=[]
		for d in V3:
			D=[]
			for E in U:
				if g is t:
					A=[]
					for q in V(W[m]):A.extend(U_[m][d][q][E])
				else:A=U_[m][d][g][E]
				D+=[A,t,{},b*ln(A),t],
			B+=D,
		y[m,g]=B;return B
	Z,G=gr(J),gr(J);AD,AE,A2=Fr(str(chi)),Fr(Ka),3*Fr(K['tm']);grid=math.lcm(AD.denominator,AE.denominator,10**8);den=2*grid;cost=den*A2 .denominator;AD=it(AD*grid);AE=it(AE*den)
	def A3(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<e7;return q.numerator*(grid//q.denominator)
	for n in J:
		for m in V(1,X(16,20-n)):
			if n+m<=15:
				J_,O=W[n],W[m];g=[[[AD-A3(A8[d][n][m][p][H],7)for H in V(O)]for p in V(J_)]for d in V3];A4=[[[A2 .numerator*(AE-g[d][p][H]+(2*A3(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0))for H in V(O)]for p in V(J_)]for d in V3];f=[[[c/den for c in I]for I in P]for P in g];nh=[[[c/cost for c in I]for I in P]for P in A4];R=X(R,X(k for b in g for I in b for k in I));S=X(S,X(k for b in A4 for I in b for k in I));assert R>=0 and S>=0
				if n>m:continue
				N=Pm[n]/(3<<n)*Pm[m]/(3<<m)/(1+(n==m))
				for l in V(O):
					A=hs()
					for d in V3:
						for i in V3:
							for p in V(J_):
								v0,v1=N*nh[d][p][l],N*F*f[d][p][l]
								for o in U:
									if(h:=T[n][i][d][p][o]):
										if v0:I=A[d][i][o];I[0].extend(h);I[1].extend(oR(v0,ln(h)))
										if v1:I=A[d][i][1-o];I[0].extend(h);I[1].extend(oR(v1,ln(h)))
					nb(ej(A,n),z(m,l),n,m,15,Z,apr=False,av=True)
			else:
				if n>m:continue
				A5=F*(A9-v);assert A5>=0;N=Pm[n]/(3<<n)*A5*Pm[m]/(3<<m)/(1+(n==m));A=hs()
				for d in V3:
					for i in V3:
						for p in V(W[n]):
							for s in U:
								if(h:=T[n][i][d][p][s]):I=A[d][i][s];I[0].extend(h);I[1].extend(oR(N,ln(h)))
				nb(ej(A,n),z(m,t),n,m,15,G,apr=False,av=True)
	for L in J:
		for i in V3:M[L][i]=[x+y for x,y in zp(*Z[L][i])];q,t_=G[L][i];X_[L][i]=[y if B>0 else x for x,y,B in zp(q,t_,bw[L,i])]
	for L in J:
		for A in(M,X_):Lx=A[L];A[L]=[[w+Lx[d][u]for w,d,u in zp(Lx[i],dh[L,i],ft[L])]for i in V3]
	for j in J:
		U0=Fr(K['Rm'][j]);lo=Fr(K['Rl'][j]);hi=Fr(K['Rh'][j]);assert 0<lo<=U0<=hi;ae=K['tm']*K['Rm'][j]/(3<<j)
		for i in V3:M[j][i]=[A+ae for A in M[j][i]]
		hm=Fr(X(mp(X,M[j])));assert hm>0;wr=T0*Y(hi-U0,U0-lo)*Fr(10**9+1,10**9)/((3<<j)*hm);assert 0<=wr<1;C=Y(C,T1/(1-wr))
	EF=Fr(101*DEPTH,100<<53);assert EF<1e-10;assert C*(1+EF)*(1+Fr(1,10**14))<1+Fr(6.5e-11);return{'Y':Y_,'M':{a:[[u_+c for u_,c in zp(p,q)]for p,q in zp(M[a],X_[a])]for a in M},'M0':M,'delta':6.5e-11}
at=fw();ni=0,7,11;oy=[t]*11;oy[0]=[[[0],[0]]for _ in V3]
for ge in V(1,11):
	jn=[]
	for hl in V3:
		ro=[]
		for _s in U:
			c0=1 if _s else-1;ed=[0]*(1<<ge);xy=1<<ge-1
			for vw in U:
				gf=hl+1+vw
				if gf>=3:gf-=3
				te=c0*(ni[gf]-ni[hl]);c1=oy[ge-1][gf][1-_s];xz=vw*xy
				for(bu,pj)in en(c1):ed[xz+bu]=te+pj
			ro+=ed,
		jn+=ro,
	oy[ge]=jn
def ds(L,i,g):A=L//2;B=L-A;C=1 if g>0 else 0;D=C^A&1;return oy[A][i][C],[oy[B][c][D]for c in V3],[(i+A+qw[B])%3 for B in V(1<<A)],B,(1<<B)-1
def ld():
	d=at['delta'];H=[];I=[];c=[Fr(0)]*17
	for n in g:
		h=0
		for i in V3:B=bw[n,i];C,D,E,A,F=ds(n,i,1);h+=S(B[r]*(C[r>>A]+D[E[r>>A]][r&F])for r in V(1<<n))
		c[n]=Fr(h,3*2**n);assert c[n]>0
	for a in J:
		for i in V3:
			C,D,E,A,F=ds(a,i,1);B=bw[a,i];T=at['M0'][a][i]
			for r in V(1<<a):K=r>>A;G=B[r]*(C[K]+D[E[K]][r&F]);L=T[r];H+=[L*G*(1-d if G>0 else 1+d)];I+=L*ab(G),
	l=N(I);e=N(H)-l*e5;M=N(Kp[n]*b(c[n])for n in g);f,U=chi,b(Ka);O=[]
	for n in V(1,41):
		for m in V(1,41):
			if n+m<=15:continue
			P=U-f
			if P<=0:continue
			Y=b(c[n])if n<=16 else.0;Z=b(c[m])if m<=16 else.0;O+=P*Kp[n]*Kp[m]*(Y+Z),
	Q=N(O)*Kt;j=e+4*Kt/3*M+Q;return j,e,M,Q
SP=20.21156650064,[.00011271186319,.0001149294859,.00011451477902],[2.7423350503e-5,2.7437775295e-5,2.7464339932e-5]
if EN:
	Pz={(d,0):1 for d in(0,7,11)};S6=0;Ep=[0];P=Kp;Fc=[0]
	for j in V(1,31):
		Uz={}
		for((c,s),w)in Pz.items():
			for e in{0,7,11}-{c}:k=e,c-e-s;Uz[k]=Uz.get(k,0)+w
		Pz=Uz;F=[[0]*400 for _ in V3]
		for((c,s),w)in Pz.items():F[c%3][ab(s)]+=w/(1<<j)
		F=[y for f in F for y in AC(f)];Fc+=F,;Ep+=400-S(F)/3,;S6+=(j>15)*Y(0,K['Rl'][j])*Ep[j]
	S6+=2*Y(0,b(Ka)-chi)*S(P[n]*P[m]*(400-S(mp(a0,Fc[n],Fc[m]))/3-Ep[n])for n in g for m in V(17,31))
rs=SP[0]+Kt*S6*e3 if EN else ld()[0];del bb['SW'],bb['JT']
gc.collect();sys.path.insert(0,_D)
import walks_cert as _W
if __name__=='__main__':_W.run(globals())
