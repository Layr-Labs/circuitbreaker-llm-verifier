from array import array as AR
from bisect import bisect_left as oB
from operator import lt as oL,le as oE,itemgetter as oI,mul as a0,add as oA,rshift as _c
from itertools import repeat as oR,compress as oC,accumulate as AC
from math import sumprod as oS
from decimal import Decimal as Dc,getcontext
from fractions import Fraction as Fr
import gc,json,math,sys,lzma,os as _os,struct as _st
getcontext().prec=50;gc.disable();PH=json.loads(sys.stdin.read()or'{}').get('phase');EN=PH=='entropy';zD=lambda L:AR('d',[0.])*(1<<L);dG=lambda d:d.get if type(d)is dict else d.__getitem__;_d=lambda f:[[f()for _ in V2]for _ in V3];V=range;mp=map;it=int;bs=None;VF=V(1,17);VR=V(1,16);e2=1+1e-12;e3=1-1e-12;e4=1e-14;e5=1e-12;G9=10**9;e6=1e-11;e7=1e-15;W4=10000;W3=1000;VA=V(1,8);VB=V(1,16);VC=V(1,5);G2=lambda f,e:[[f(x,y)for y in V(e)]for x in V(e)];a2=V(13);aD=V(16);Dx=V(17);Ex=V(18);V2=V(2);V3=V(3);aG=V(58);V8=V(8);V9=V(9);en=enumerate;aa=float;mx=max;mn=min;su=sum;ab=abs;ln=len;pr=print;zp=zip;dp=math.sqrt;aB=math.fsum;NA=math.nextafter;oo=math.inf
def iV(g):
	A=aa(g)
	while Fr(A)>g:A=NA(A,-oo)
	B=aa(g)
	while Fr(B)<g:B=NA(B,oo)
	return A,B
iA=lambda a,b,N=NA,o=oo:(N(a[0]+b[0],-o),N(a[1]+b[1],o));iB=lambda a,b,d=NA,c=oo:(d(a[0]-b[1],-c),d(a[1]-b[0],c))
def iM(a,b,N=NA,o=oo):
	p,q=a;r,s=b
	if p>=0<=r:return N(p*r,-o),N(q*s,o)
	v=p*r,p*s,q*r,q*s;return N(mn(v),-o),N(mx(v),o)
def iD(a,b):assert b[0]>0 or b[1]<0;v=[a[0]/b[0],a[0]/b[1],a[1]/b[0],a[1]/b[1]];return NA(mn(v),-oo),NA(mx(v),oo)
def iQ(a,N=NA,o=oo):
	assert a[0]>=0;A=0. if a[0]==0 else N(dp(a[0]),-o);B=0. if a[1]==0 else N(dp(a[1]),o)
	while A>0 and N(A*A,o)>a[0]:A=N(A,-o)
	while a[1]>0 and N(B*B,-o)<a[1]:B=N(B,o)
	return A,B
def iL(a):assert a[0]>0;A=Dc(2).ln();w=Dc(10)**-40;B=(Dc(a[0]).ln()-w)/A;C=(Dc(a[1]).ln()+w)/A;return NA(aa(B),-oo),NA(aa(C),oo)
def iP(k):
	q,r=divmod(k,16);a=aa(1<<r),aa(1<<r)
	for _ in V(4):a=iQ(a)
	f=2.**q;return NA(a[0]*f,-oo),NA(a[1]*f,oo)
def aC(n,h):u=2.**-53;g=n*u/(1-n*u);return NA(g*h,oo)
Z=.0,.0;O1=1.,1.
def iS(a,c,N=NA,o=oo):return(N(c*a[0],-o),N(c*a[1],o))if c>=0 else(N(c*a[1],-o),N(c*a[0],o))
aA=lambda a:mx(ab(a[0]),ab(a[1]))
def aR(a):return.0 if a[0]<=0<=a[1]else mn(ab(a[0]),ab(a[1]))
def ai(a):return(.0,NA(mx(a[0]*a[0],a[1]*a[1]),oo))if a[0]<=0<=a[1]else iM(a,a)
iw=lambda c,r:(NA(c-r,-oo),NA(c+r,oo))
def ig(v,s):n=it(round(v*s));assert ab(v-n/s)<.4/s;return NA(n/s,-oo),NA(n/s,oo)
def am(b):
	a=Z
	for t in b:a=iA(a,t)
	return a
es=lambda f,a:mx(f-a[0],a[1]-f);aO={};P4={}
def _f(k):
	if(v:=P4.get(k))is not bs:return v
	q,r=divmod(k,64);o,l=divmod(r,4);h=iP(16*q+o)
	if l:
		g=aa(1<<l),aa(1<<l)
		for _ in V(6):g=iQ(g)
		h=iM(h,g)
	P4[k]=h;return h
for _k in V(-3000,1000,197):_a=_f(_k);assert Dc(_a[0])<=Dc(2)**(Dc(_k)/64)<=Dc(_a[1])
for _k in V(-320,321,37):_a=iP(_k);assert Dc(_a[0])<=Dc(2)**(Dc(_k)/16)<=Dc(_a[1])
LD=Dc(2).ln();_LN2H=aa(LD)*e2;assert sys.byteorder=='little'and memoryview(AR('d',[1.5])).cast('B').cast('H')[3]==((1023<<4)|8);_l=[Dc(64+m).ln()/LD-Dc(6)for m in V(65)];_q=[_l[m+1]-_l[m]for m in V(64)];_r=[_l[m]-_q[m]*(64+m)-Dc('1e-11')for m in V(64)];_t=[aa(_q[m]*64)for m in V(64)];_C0={};_C1={}
for _e in V(-105,3):
	_p2=2.**-_e;_de=Dc(_e)
	for _m in V(64):_ix=((_e+1023)<<6)|_m;_C0[_ix]=aa(_de+_r[_m]);_C1[_ix]=_t[_m]*_p2
LT=[0]*512+[aa((Dc(j)/1024).ln()/LD)for j in V(512,1024)];IL=1.4426950408889634
def bo(x,rf=math.frexp,LT=LT,IL=IL,it=it):m,e=rf(x);j=it(m*1024);u=m*1024/j-1;return e+LT[j]+(u-u*u/2+u*u*u/3)*IL
ly=[1.]*(1<<15);_D=_os.path.dirname(_os.path.abspath(__file__));_F=_os.path.join(_D,'files')
if _os.path.isfile(_os.path.join(_F,'compression.md')):_D=_F
_e=open(_os.path.join(_D,'compression.md')).read();_e=_e.rstrip('\n').split('\n')[-1];assert ln(_e)==8624;_b=lzma.decompress(b''.join(it.to_bytes(__import__('functools').reduce(lambda n,c:n*93+ord(c)-32-(c>'&')-(c>'['),_e[i:i+49],0),40)for i in V(0,8624,49))[:7011],lzma.FORMAT_RAW,bs,[{'id':33}]);lz={};_o=0
for(_k,_n)in zp('ray pulse fs codes arc0 c12 dirF flip psi ray2 sk theta c34 fshi skhi cc cc6 cc8'.split(),(348,1026,624,1384,630,144,64,642,45,348,224,522,256,96,112,2790,3696,1002)):lz[_k]=_b[_o:_o+_n];_o+=_n
bk=lambda a:lz[a]
def gb(g,w):A=bk(g);n=ln(A)//w;return[it.from_bytes(bytes(A[i*n+j]for i in V(w)),'big',signed=True)for j in V(n)]
ac={'cn':335890,'cd':954653,'gn':677299,'gd':754616,'be':0.01175849751,'ch':0.07134063,'C':0.1114795286,'D':0.56044304879,'z':0.01183045729,'ta':[1.00417054741,0.98286425535,1.01575924446,0.96744247126],'eps4':[5e-11,5e-11,5e-11,5e-11],'sc':[0.9991059313,0.99556455962,0.99343583217,0.9922214629,0.99145634879,0.99087722535,0.99042931967,0.98939872116,0.98959254898,0.98976609048],'nu':0.99752900831,'rp':0.35152693181,'ze':[0,0,0],'zb':18,'zc':[[3.02291011952e-4,3.09254680642e-4,3.06074924518e-4],[4.58459964318e-4,4.70216136175e-4,4.64698220527e-4],[8.33564663081e-6,8.54939521001e-6,8.44906947096e-6],[2.74820152465e-6,3.00212283245e-6,2.8482924416e-6],[8.33562438917e-6,8.54937296835e-6,8.44904722931e-6],2.31829713196e-11,8.01959263606],'eg':[20,18],'lm':19,'fl':{'pmin':1e-09,'plong':0.0001,'Qf':2e-08,'mcl':2e-10,'Rmu':2e-10,'pdet':1e-12,'mDel':6e-07,'abnu':1e-10,'mpiv':0.002,'spf':2e-07,'rows':9e-05},'A_cut':0.3253111,'d_cut':0.0063150761,'eta_cut':0.000735219};hf,chi=ac['be'],ac['ch'];C,D,z=ac['C'],ac['D'],ac['z'];nv,mb,aJ=ac['ta'],ac['eps4'],ac['sc'];wq,bG=ac['nu'],ac['rp'];nw=[v/1e8 for v in gb('psi',3)];fm=[v/5e7 for v in gb('theta',3)];zb=[v/1e9 for v in gb('fs',4)];hg=[v/2e6 for v in gb('sk',2)];qu=[50*v for v in gb('ray',2)];mc=[W3*v for v in gb('ray2',2)];yg,yh=[[v/1e3 for v in gb(f,2)]for f in('c12','c34')];md=[v/1e5 for v in gb('pulse',2)];hk=[v/1e9 for v in gb('dirF',4)];jg=[];ts=0
for pj in gb('codes',2):ts+=pj;jg+=ts,
me=[*zp(*[iter([20*v for v in gb('arc0',2)])]*3)];jm=it.from_bytes(bk('flip'),'little');zH=[v/5e4 for v in gb('cc',2)];zL=[v/2e3 for v in gb('cc6',2)];z8=[v/1e3 for v in gb('cc8',1)];_u=[v/1e8 for v in gb('fshi',2)];_v=[v/1e8 for v in gb('skhi',2)];assert ln(fm)==ln(qu)==ln(mc)==174;assert ln(nw)==15 and ln(zb)==156 and ln(hg)==112 and ln(zH)==1395 and ln(zL)==1848 and ln(z8)==1002 and ln(_u)==48 and ln(_v)==56;assert ln(md)==513 and ln(jg)==692 and ln(me)==105;assert ln(hk)==16;del lz;cj=0,1,2,3,3,3,3,3,2,1,0,0,0,0,0,0;W=[1<<cj[i]for i in V(16)];IX=[(d,n,m,p,H)for d in V3 for n in V(1,15)for m in V(1,16-n)for p in V(W[n])for H in V(W[m])];eb=[(d,i,p)for d in V3 for i in VB for p in V(W[i])];e=174;XY=[(x,y)for x in V(e)for y in V(e)];O=[s[0]for s in eb];Q=[s[1]for s in eb];kv=[s[2]for s in eb];kw={s:i for(i,s)in en(eb)};qv=[(n,p)for n in VA for p in V(W[n])];cb={}
for pj in jg:
	se=(pj//3).bit_length()-1;ck=[pj%3];_p=pj//3
	for zd in V(se-1,-1,-1):ck.append((ck[-1]+1+(_p>>zd&1))%3)
	gd=0
	for wr in ck:gd=gd*3+wr
	cb.setdefault(se+1,set()).add(gd)
cb[12]|={71246};cb[13]|={1133303,200901,1164071,330820,213747,421674};ec=0,50,79;qw=[i.bit_count()for i in V(1<<16)];jh=[bs]*9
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
		for _ in V(qy):ck.append(wr%3);wr//=3
		ck.reverse()
		for pk in(ck,ck[::-1]):
			bu=0;yi=True
			for ny in V(se):
				qz=(pk[ny+1]-pk[ny])%3
				if qz==0:yi=False;break
				bu=bu<<1|qz-1
			if yi:fn.setdefault((se,pk[0]),set()).add(bu)
bw={};dh={}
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
		bw[n,d]=AR('b',tz);dh[n,d]=AR('b',[(d+n+qw[A])%3 for A in V(1<<n)])
del cb,fn,jh,jg,hm,tz;mj={};mk={};bz={};cg={};ch={};ev={};ce={}
for n in VF:
	for d in V3:
		ce[n,d,n]=bw[n,d][:]
		for a in V(n-1,-1,-1):ny=ce[n,d,a+1];ce[n,d,a]=[A+B for A,B in zp(ny[::2],ny[1::2])]
if EN:
	for n in VF:
		for m in V(n,17):
			cl=3.*2.**(n+m);T=[(1<<k)*su(oS(ce[n,d,k],ce[m,d,k])for d in V3)for k in V(n+1)];bz[n,m,0]=bz[m,n,0]=-T[0]/cl;bz[n,m,1]=bz[m,n,1]=T[n]/cl
			for j in V(2,n+2):v=(2*T[j-2]-T[j-1])/cl;bz[n,m,j]=bz[m,n,j]=v
	del ce;gc.collect()
else:
	zg={}
	def ic(n,d,k):
		if(B:=zg.get((n,d,k)))is not bs:return B
		A=cj[mn(n,15)];a=mx(k,A);U=[[]for _ in V(1<<k)]
		for b,c in en(ce[n,d,a]):U[b>>a-k].append((b>>a-A if A else 0,c))
		zg[n,d,k]=U;return U
	mg={};mh={}
	for n in VF:
		for m in VF:
			si,wm=cj[mn(n,15)],cj[mn(m,15)]
			for d in V3:
				for k in V(mn(n,m)+1):
					cs=aa(1<<k);wf=cs*2.**(n+m-mx(k,si)-mx(k,wm))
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
	for n in VF:
		for m in VF:
			zj=mn(n,m);cl=2.**(n+m);jo,bd=W[mn(n,15)],W[mn(m,15)]
			for j in V(zj+2):
				ml,kx=[.0]*192,[.0]*192
				for d in V3:
					if j<2:ue,uf=mg[n,m,d,zj if j else 0],mh[n,m,d,zj if j else 0];_sg=-1 if j==0 else 1
					else:hn=j-2;ue,Sb,uf,Wb=mg[n,m,d,hn],mg[n,m,d,hn+1],mh[n,m,d,hn],mh[n,m,d,hn+1]
					for ff in V(jo):
						ad=(d*8+ff)*8
						if j<2:ml[ad:ad+bd]=[_sg*v/cl for v in ue[ff][:bd]];kx[ad:ad+bd]=[v/cl for v in uf[ff][:bd]]
						else:ml[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(ue[ff][:bd],Sb[ff][:bd])];kx[ad:ad+bd]=[(2*x-y)/cl for x,y in zp(uf[ff][:bd],Wb[ff][:bd])]
				assert all((v*cl*8).is_integer()and ab(v*cl)<2**50 for v in ml);mj[n,m,j]=ml;mk[n,m,j]=kx;bz[n,m,j]=aB(ml)/3.;cg[n,m,j]=[(i,v)for i,v in en(ml)if v];ch[n,m,j]=[(i,v)for i,v in en(kx)if v]
	del mg,mh
	for k in Dx:
		for n in VF:
			for m in VF:
				oa=mn(n,m);cm={1:2.**-(oa+1)}
				for hn in V(k,oa):cm[hn+2]=cm.get(hn+2,.0)+2.**-(hn+2)
				ct=k+1 if k else 0;cm[ct]=cm.get(ct,.0)-2.**-(k+1);ev[k,n,m]=[(j,w)for j,w in cm.items()if w]
def rP():
	y=lambda x:Fr(str(x));d,M,l,h,G=mp(y,(hf,chi,C,D,z));F=1-d;Y=Fr(2,3);g=[F*l+M*(1-l)/2,0,(F-M/2)*h,0];g[1]=F-Y+Y*l-Y*h/2-g[0];g[3]=Y-Y*l+Y*h/2-g[2];N=[y(v)for v in nv];R=[y(v)for v in mb]
	def U(k):v=[N[t]**k*g[t]+(R[t]if k>1 else 0)for t in V(4)];return[v[0]+v[1],v[2]+v[3],v[0]-v[1],v[2]-v[3]]
	o,r=U(1),U(2);b=2*(o[0]+o[1])/F-1;u=(r[0]+r[1])/b-F;f=r[2]/b;J=F+u-G;S=(r[0]-b*G)/J;X=r[1]/J;j=[2*o[0]-F*(S+l),2*o[1]-F*(X+h),2*o[2]-F*l,2*o[3]-F*h];m=(F+u)/J;E=[y(v)for v in aJ];c=y(bG);e=y(wq);a=[Fr(math.ceil(Fr(1<<58,1)/(2*k-k*k*(F+u)/F**2+G*k*e/F**2)),1<<58)for k in E];L=1/(su((1-c)*c**i*a[i]for i in V9)+a[9]*c**9);n=L*(su(E[i]*a[i]*(1-c)*c**i for i in V9)+E[9]*a[9]*c**9);p=[L*(1-c)*c**i*a[mn(i,9)]for i in aD];return d,M,l,h,G,F,Y,g,N,R,b,u,f,S,X,j,m,E,c,e,a,L,n,p
def mm():
	J=G2(lambda x,y:qu[x]+qu[y]+mc[x]-mc[y],e);r=[[[0]*16 for _ in V(16)]for _ in V2]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:r[0 if o==1 else 1][Q[x]][Q[y]]+=J[x][y]**2
	M=iD(O1,iQ(iV(Fr(2))));F=iD(O1,iQ(iV(Fr(6))));X=(M,iS(M,-1),Z),(F,F,iS(F,-2))
	def N(g,m):
		A={}
		for(v,(i,j,b))in zp(g,m):
			if v:
				B=A.setdefault((i,j),[Z,Z,Z]);C=ig(v,10**4)
				for d in V3:B[d]=iA(B[d],iM(C,X[b][d]))
		return A
	B=N(yh,[(i,j,b)for i in V(1,9)for j in V(1,9)for b in V2]);C=[[Z]*e for _ in V(e)]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:v=iD((aa(J[x][y]),aa(J[x][y])),iQ(iV(Fr(r[0 if o==1 else 1][Q[x]][Q[y]],3*W[Q[x]]*W[Q[y]]))));t=(mn(Q[x],8),mn(Q[y],8));C[x][y]=iA(v,B[t][O[x]])if t in B else v
	G=[[[Z]*16 for _ in V(16)]for _ in V2]
	for(x,y)in XY:
		o=(O[y]-O[x])%3
		if o:G[0 if o==1 else 1][Q[x]][Q[y]]=iA(G[0 if o==1 else 1][Q[x]][Q[y]],ai(C[x][y]))
	Y=[[[iQ(iD(G[o][i][j],(aa(3*W[i]*W[j]),aa(3*W[i]*W[j]))))if i and j else O1 for j in V(16)]for i in V(16)]for o in V2];C=G2(lambda x,y:iD(C[x][y],Y[0 if(O[y]-O[x])%3==1 else 1][Q[x]][Q[y]])if O[x]!=O[y]else Z,e);P=[(n,p)for n in V(1,4)for p in V(W[n])];h={};H={}
	for(R,(I,u))in en(P):
		for(S,(K,q))in en(P):T,a=mx(S,R),mn(S,R);f=I,K,(u>>mx(0,I-K)^q>>mx(0,K-I)).bit_length();h[f]=h.get(f,0)+su(v*v for v in me[T*(T+1)//2+a]);H[f]=H.get(f,0)+3
	B=N(yg,[(i,j,b)for i in V(1,9)for j in V(i,9)for b in V2]);D=[[Z]*e for _ in V(e)]
	for(x,y)in XY:
		if O[x]!=O[y]:continue
		b,k=sorted((x,y));c,l=sorted((x%58,y%58))
		if Q[x]<=3 and Q[y]<=3:L=me[l*(l+1)//2+c][O[x]];f=Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length();v=iS(iQ(iV(Fr(H[f]*L*L,h[f]))),1 if L>=0 else-1)
		else:g=jm>>(O[x]*1711+c*(115-c)//2+l)&1;v=aa(1-2*g),aa(1-2*g)
		f=mn(mn(Q[x],8),mn(Q[y],8)),mx(mn(Q[x],8),mn(Q[y],8));D[x][y]=iA(v,B[f][O[x]])if f in B else v
	def U(x,y):return(Q[x],Q[y],(kv[x]>>mx(0,Q[x]-Q[y])^kv[y]>>mx(0,Q[y]-Q[x])).bit_length())if Q[x]<=3 and Q[y]<=3 else(x%58,y%58,-1)
	E={};A={}
	for(x,y)in XY:
		if O[x]==O[y]:f=U(x,y);E[f]=iA(E.get(f,Z),ai(D[x][y]));A[f]=A.get(f,0)+1
	d={f:iQ((mx(iD(E[f],(aa(A[f]),aa(A[f])))[0],.0),iD(E[f],(aa(A[f]),aa(A[f])))[1]))for f in E};D=G2(lambda x,y:iD(D[x][y],d[U(x,y)])if O[x]==O[y]else Z,e);return D,C
if not EN:uk,ul=mm()
def gh(A,B):
	n,m=ln(A),ln(B[0]);A=[I[:]for I in A];B=[I[:]for I in B];M=[I[:]for I in A];N=[I[:]for I in B]
	for k in V(n):
		p=mx(V(k,n),key=lambda i:ab(A[i][k]));A[k],A[p]=A[p],A[k];B[k],B[p]=B[p],B[k];h=A[k][k];assert ab(h)>1e-14;g=A[k][k:];a=B[k]
		for i in V(k+1,n):
			if(f:=-A[i][k]/h):A[i][k:]=mp(oA,A[i][k:],mp(a0,oR(f),g));B[i]=list(mp(oA,B[i],mp(a0,oR(f),a)))
	l=[[.0]*n for _ in V(m)]
	for k in V(n-1,-1,-1):
		g,b,a,c=A[k][k+1:],1./A[k][k],B[k],k+1
		for j in V(m):r=l[j];r[k]=(a[j]-oS(g,r[c:]))*b
	X=[[l[j][k]for j in V(m)]for k in V(n)];return X,mx(ab(oS(M[i],l[j])-N[i][j])for i in V(n)for j in V(m))
def pq():
	z=V(e);z3=lambda v:[[[v]*18 for _ in Dx]for _ in Dx]
	def _ch(M,h):
		L=[[Z]*ln(M)for _ in M];g=oo
		for a in V(ln(M)):
			for b in V(a+1):
				v=M[a][b]
				for t in V(b):v=iB(v,iM(L[a][t],L[b][t]))
				if a==b:assert v[0]>h;g=mn(g,v[0]);L[a][b]=iQ(v)
				else:L[a][b]=iD(v,L[b][b])
		return g
	tr=lambda M:[[M[j][i]for j in V(ln(M))]for i in V(ln(M[0]))];_5=lambda f:[[[[[f(d,i,j,p,H)for H in V8]for p in V8]for j in aD]for i in aD]for d in V3]
	def AP(A,B,o,t,X):
		n=ln(A);m=ln(B[0]);L=mx(mx(o[i][j]-A[i][j][0],A[i][j][1]-o[i][j])for i in V(n)for j in V(n));M=mx(mx(t[i][j]-B[i][j][0],B[i][j][1]-t[i][j])for i in V(n)for j in V(m));G=[[X[k][j]for k in V(n)]for j in V(m)];H=[[ab(v)for v in c]for c in G];N=mx(su(c)for c in H);R=D=.0
		for i in V(n):
			I=o[i];O=[ab(v)for v in I]
			for j in V(m):R=mx(R,ab(t[i][j]-oS(I,G[j])));D=mx(D,ab(t[i][j])+oS(O,H[j]))
		P=NA((R+aC(n+5,D)+M+L*N)*e2,oo);C=oo
		for i in V(n):h=su(aA(A[i][j])for j in V(n)if j!=i);C=mn(C,aR(A[i][i])-h-aC(n,h+aA(A[i][i])))
		if C>0:l=NA(1/C*e2,oo)
		else:
			Y,_=gh(o,[[1. if i==j else.0 for j in V(n)]for i in V(n)]);u=[[.5*(A[j][k][0]+A[j][k][1])for j in V(n)]for k in V(n)];Ar=[[NA(mx(A[j][k][1]-u[k][j],u[k][j]-A[j][k][0]),oo)for j in V(n)]for k in V(n)];Aa=[[ab(v)for v in c]for c in u];g=E=.0
			for i in V(n):
				w=Y[i];S=[ab(v)for v in w];J=su(S);E=mx(E,J+aC(n,J));F=.0
				for k in V(n):v=oS(w,u[k]);r=aC(n+2,oS(S,Aa[k]))+NA(oS(S,Ar[k])*e2,oo);F+=NA(ab((1. if i==k else.0)-v)+r,oo)*e2+e7
				g=mx(g,F+aC(n,F))
			assert g<1;l=NA(E*e2/(1-g),oo)
		K=NA(l*P,oo);assert K<1e-6;return K
	BI=lambda a:(a[0]+a[1])/2;an=lambda M:[[BI(v)for v in I]for I in M];BJ,Al,l,A0,AQ,F,Y,A1,BK,BL,AR,AS,C1,BN,BO,C2,C3,AT,c,BP,AC,BQ,C4,An=rP();AU=An[:14]+[1-su(An[:14])];AV=[Fr(round(nw[i]*G9),G9)for i in V(15)];AV[0]=-su(AV[i]*AU[i]for i in V(1,15))/AU[0];A3=[Fr(round(fm[x]*G9),G9)for x in z]
	for i in VB:uv=[x for x in z if Q[x]==i];pl=su(A3[x]for x in uv)/ln(uv);A3=[A3[x]-pl if Q[x]==i else A3[x]for x in z]
	C5=[AV[Q[x]-1]+A3[x]for x in z];E,o,AW,AD,M,f,dK,BR,AE,eI=mp(iV,(F,Y,F-Y,AR,AS,C1,BN,BO,C3,C4));AF,g,It,BS,BT,AX,C6,q,A4,r=[[iV(v)for v in L]for L in(A1,C2,BK,BL,AT,An,AU,AV,A3,C5)];N=[iV(AU[Q[x]-1]/W[Q[x]])for x in z];Ao,R,Ap,Aq,P,In=mp(iV,(BJ,Al,l,A0,AQ,BP));C7=BI(o);AY=mx(mx(aA(v)for v in q),mx(aA(v)for v in r));S=z3(.0);Ar=iter(zb)
	for j in V(1,9):
		for i in V(1,j+1):
			for k in V(i+1):v=next(Ar);S[i][j][k]=v;S[j][i][k]=v
	As=z3(.0);Ar=iter(hg)
	for i in V(2,9):
		for j in V(1,i):
			for k in V(j+1):v=next(Ar);As[i][j][k]=v;As[j][i][k]=-v
	Ar=iter(_u)
	for i in V(9,13):
		for j in V(2,5):
			for k in V(j+1):v=next(Ar);S[i][j][k]=v;S[j][i][k]=v
	Ar=iter(_v)
	for i in V(9,13):
		for j in V(1,5):
			for k in V(j+1):v=next(Ar);As[i][j][k]=v;As[j][i][k]=-v
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];S[1][m][k]+=v;S[m][1][k]+=v
	AZ=[[[S[n][m][k]+As[n][m][k]for k in Ex]for m in Dx]for n in Dx]
	for m in V(8,16):
		for k in(0,1):v=hk[m-8+8*k];AZ[1][m][k]-=v;AZ[m][1][k]+=v
	def BU(t):
		E=z3(.0)
		for n in VF:
			for m in VF:
				E[n][m][0]=-t[n][m][0];E[n][m][1]=su(t[n][m]);A=.0
				for j in V(2,18):A+=t[n][m][j-2];E[n][m][j]=A-t[n][m][j-1]
		return E
	Au=BU(S);C8=BU(AZ);Aa=mx(su(ab(S[n][m][k])for k in Ex)for n in VF for m in VF);AG=_5(lambda *a:.0);B1=B2=0
	for d in V3:
		for(C9,(n,p))in en(qv):
			for(m,H)in qv[:C9+1]:
				if mx(n,m)<=5:v=zH[B1];B1+=1
				else:v=zL[B2];B2+=1
				AG[d][n][m][p][H]=v;AG[d][m][n][H][p]=v
	BV=0
	for d in V3:
		for n in V(8,15):
			for m in V(1,16-n):
				for p in V(W[n]):
					for H in V(W[m]):v=z8[BV];BV+=1;AG[d][n][m][p][H]=v;AG[d][m][n][H][p]=v
	Av=[[[[I[:]for I in AG[d][n][m]]for m in aD]for n in aD]for d in V3];Aw=[(n,p)for n in VC for p in V(1,W[n])];mt=[(d,Aw[A],Aw[b_])for d in V3 for A in V(ln(Aw))for b_ in V(A+1)];of=_5(lambda *a:.0)
	for(v,(d,(n,p),(m,H)))in zp(md,mt):of[d][n][m][p][H]=v;of[d][m][n][H][p]=v
	for d in V3:
		for n in VC:
			for m in VC:
				A5=of[d][n][m]
				for H in V(1,W[m]):A5[0][H]=-su(A5[p][H]for p in V(1,W[n]))
				for p in V(1,W[n]):A5[p][0]=-su(A5[p][H]for H in V(1,W[m]))
				A5[0][0]=su(A5[p][H]for p in V(1,W[n])for H in V(1,W[m]))
	if EN:return{'SW':Av,'JT':of,'ex':Au,'fs':Aa}
	CA=G2(lambda x,y:of[O[x]][Q[x]][Q[y]][kv[x]][kv[y]]if O[x]==O[y]else.0,e);BW=G2(lambda x,y:AG[O[x]][Q[x]][Q[y]][kv[x]][kv[y]],e);BX=lambda T,s:_5(lambda d,i,j,p,H:ig(T[d][i][j][p][H],s))
	def CB(T):return[[[ig(T[n][m][k],G9)for k in Ex]for m in Dx]for n in Dx]
	AH,BY=BX(AG,10**7),BX(of,10**8);BZ,dQ,Ba,aZ=mp(CB,(S,AZ,Au,C8));AI=[[ig(v,10**7)for v in I]for I in BW];T=[[ig(v,10**8)for v in I]for I in CA];CC=lambda T:mx(ab(T[n][m][k]-round(T[n][m][k]*G9)/G9)for n in Dx for m in Dx for k in Ex)+1e-18;aM=CC(S);CD=Aa+17*aM+aC(20,Aa);cc={k:(bz[k]-(CE:=aC(200,su(ab(v)for v in A)/3)),bz[k]+CE)for(k,A)in mj.items()};CF=mx(AH[d][n][m][p][H][1]for(d,n,m,p,H)in IX);CG=mn(AH[d][n][m][p][H][0]for(d,n,m,p,H)in IX);CH=mn(iA(iB(AW,iS(iB(R,AH[d][n][m][p][H]),.5)),BY[d][n][m][p][H])[0]for d in V3 for n in VC for m in VC for p in V(W[n])for H in V(W[m]));AJ=[am(iM(AH[d][i][j][p][H],iS(C6[j-1],1/W[j]))for j in VB for H in V(W[j]))for(d,i,p)in eb];Ab=[iA(iB(iS(E,2),R),AJ[x])for x in z];cv=G2(lambda x,y:iB(iA(iM(Ap,iS(iA(AJ[x],AJ[y]),.5)),iS(iA(iM(Ab[x],r[y]),iM(Ab[y],r[x])),.5)),AI[x][y])if O[x]==O[y]else iA(iM(Aq,iS(iA(AJ[x],AJ[y]),.5)),iA(iM(Ab[x],r[y]),iM(Ab[y],r[x]))),e);del AH,BY
	def Bb(C,Is,t):
		D,E=AF[C],AF[C+1];G,H=It[C],It[C+1];J=iA(D,E);A=iD(iA(iM(D,G),iM(E,H)),J);K=iD(iB(G,H),J);w,k2,DE,DG,A2,A4,R=ai(A),ai(K),iM(D,E),iM(D,G),iS(A,2),iS(A,4),iB(iM(E,ai(H)),iM(D,ai(G)));L=[[Z]*e for _ in z];M=[[Z]*e for _ in z]if t else bs;g=u=oo;N=iA(AF[0],AF[1]);Y=BS[C]
		for x in z:
			for y in V(x if t else 0,e):
				if(C==0)!=(O[x]==O[y]):continue
				s=Is[x][y];assert s[0]>0 or s[1]<0;l=iS(cv[x][y],.5);b=iA(D,l);B=iB(E,l)
				if t:h=T[x][y];B=iA(B,h);P=iM(ai(s),iD(N,iA(N,h)))
				else:P=ai(s)
				o=iM(P,DE);c=iM(o,iM(b,B));assert c[0]>0;F=iM(iS(K,1. if s[0]>0 else-1.),iQ(c));Q=iA(iM(A,b),F);f=iM(k2,o);r=iM(A2,F);S=iA(iA(iM(w,b),r),iA(iM(f,B),Y));U=iB(iM(A,B),F);W=iA(iB(iM(w,B),r),iA(iM(f,b),Y));I=iS(iB(Q,DG),4)
				if t:I=iB(I,iM(A2,h));X=iA(iA(iM(iB(w,f),iB(b,B)),iM(A4,F)),R);L[x][y]=L[y][x]=I;M[x][y]=M[y][x]=X
				else:L[x][y]=I
				g=mn(g,iB(iM(b,S),ai(Q))[0],iB(iM(B,W),ai(U))[0]);u=mn(u,b[0],B[0])
		return L,M,g,u,A
	cy,Bc,CI,CJ,ah=Bb(0,uk,True);aQ,_,CK,CL,_=Bb(2,ul,False);del cv;Er=[iM(E,r[y])for y in z];a0=[iM(iS(E,2),r[y])for y in z];a1=iB(AW,R);o5=iS(o,.5);a2=[iM(o5,N[y])for y in z];g2,g3=g[2],g[3];Ax=[[Z]*e for _ in z];Ay=[[o5]*e for _ in z];Be=[[a2[y]for y in z]for _ in z];ad=[[Z]*e for _ in z];rD=[V(58*d,58*d+58)for d in V3]
	for d0 in V3:
		r0=rD[d0]
		for x in r0:
			a3=cy[x];a4=AI[x];Tx=T[x];ac=Ax[x];a5=Ay[x];a6=Be[x]
			for y in r0:ac[y]=iB(iA(g2,a3[y]),Er[y]);at=iA(a1,iA(a4[y],Tx[y]));a5[y]=at;a6[y]=iA(E if x==y else Z,iM(at,N[y]))
		for d1 in V3:
			if d0==d1:continue
			r1=rD[d1]
			for x in r0:
				a7=aQ[x];aJ=ad[x];ac=Ax[x]
				for y in r1:av=iS(iA(a7[y],aQ[y][x]),.5);aJ[y]=av;ac[y]=iS(iB(iA(g3,av),a0[y]),.5)
	aQ=ad;Bd=Ax;a8=[iM(AE,q[Q[x]-1])for x in z];E2=iS(E,2);CM=mn(iB(iB(g[1],iM(E2,iA(a8[x],A4[y]))),(.0,2*aA(Ax[x][y])))[0]for t in V3 for w in V3 if t!=w for x in rD[t]for y in rD[w]);Bf=[Ay[x][:]+[Ax[y][x]for y in z]+[O1]for x in z];Az=[];Ac=[];U=h=.0
	for d in V3:A6=list(rD[d]);A=[[Be[x][y]for y in A6]for x in A6];B=[Bf[x]for x in A6];Bg,Bh=an(A),an(B);A7,s=gh(Bg,Bh);U=mx(U,s);h=mx(h,AP(A,B,Bg,Bh,A7));Az.append([I[:-1]for I in A7]);Ac+=[I[-1]for I in A7],
	A_=[];Bi=[]
	for d in V3:A6=list(rD[d]);Bi.append(am(iM(N[A6[i]],iw(Ac[d][i],h))for i in aG));A_.append([am(iM(N[A6[i]],iw(Az[d][i][j],h))for i in aG)for j in V(2*e)])
	del Be,Bf;Bj=[[O1 if i==j else iM(iS(o,.5),Bi[i])for j in V3]for i in V3];Bk,Bl=an(Bj),an(A_);AK,s=gh(Bk,Bl);U=mx(U,s);B0=AP(Bj,A_,Bk,Bl,AK);CN=[am(iw(AK[d][j],B0)for d in V3)for j in V(2*e)];B1=[su(AK[d][j]for d in V3)for j in V(2*e)];Ad=[[.0]*(2*e)for _ in z]
	for d in V3:
		for i in aG:Ad[58*d+i]=[Az[d][i][j]-C7/2*Ac[d][i]*(B1[j]-AK[d][j])for j in V(2*e)]
	CO=mx(es(B1[j],CN[j])for j in V(2*e));B2=mx(ab(v)for d in Ac for v in d);B3=mx(ab(B1[j]-AK[d][j])for d in V3 for j in V(2*e));AL=NA((h+o[1]/2*((B2+h)*(CO+B0)+h*B3)+(o[1]-o[0])/2*B2*B3+aC(10,mx(ab(v)for I in Ad for v in I)+B2*B3/3))*e2,oo);Bm=[I[:e]for I in Ad];Bn=[I[e:]for I in Ad];B5=[[Z]*e for _ in z]
	for d in V3:
		ae=[x for x in rD[d]if Q[x]<=4];Ae=[[iM(T[x][y],N[y])for y in ae]for x in ae];B4=[[iB(E if x==y else Z,Ae[a][b])for(b,y)in en(ae)]for(a,x)in en(ae)];At,Bo=an(B4),an(Ae);Bp,s=gh(At,Bo);U=mx(U,s);Bq=AP(B4,Ae,At,Bo,Bp)
		for(a,x)in en(ae):
			for(b,y)in en(ae):B5[x][y]=iD(iw(Bp[a][b],Bq),N[y])
	aP=[iM(iS(ai(ah),4),am(iD(am(iM(N[y],iM(T[x][y],B5[y][x]))for y in z),(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in z if Q[x]==i))for i in VB]
	def A8(M):
		T=_5(lambda *a:Z)
		for d in V3:
			w=T[d]
			for x in rD[d]:
				t=w[Q[x]];C=kv[x];D=M[x]
				for y in rD[d]:t[Q[y]][C][kv[y]]=D[y]
		return T
	Br=_5(lambda *a:Z);Bs=_5(lambda *a:Z)
	for d in V3:
		a9,a_=Br[d],Bs[d]
		for x in rD[d]:
			aN,aO=a9[Q[x]],a_[Q[x]];kx=kv[x];ba=Bm[x];bb=Bc[x]
			for y in rD[d]:ky=Q[y];aB=kv[y];aN[ky][kx][aB]=iB(iM(E,iS(iA(iw(ba[y],AL),iw(Bm[y][x],AL)),.5)),f);aO[ky][kx][aB]=iB(iM(E,iw(Bn[y][x],AL)),bb[y])
	CP=iD(am(Br[d][15][15][0][0]for d in V3),(3.,3.));CQ=iD(am(Bs[d][15][15][0][0]for d in V3),(3.,3.));Af,B7,Ag,AM=A8(T),A8(B5),A8(Bc),A8(Bd)
	def A9(B,g):
		A=z3(Z);F=[[bs]*16 for _ in V(16)]
		for n in V(1,16):
			for m in V(1,16):F[n][m]=[B[d][n][m][p][H]for d in V3 for p in V8 for H in V8]
		for n in VF:
			t=F[mn(n,15)]
			for m in VF:
				C=t[mn(m,15)]
				for j in V(mn(n,m)+2):A[n][m][j]=iD(am(iS(C[r],c)for(r,c)in g[n,m,j]),(3.,3.))
		return A
	Ah=lambda B,f:_5(lambda d,i,j,p,H:iM(v,f)if(v:=B[d][i][j][p][H])!=Z else Z);CR=lambda A,B:_5(lambda d,i,j,p,H:iA(t,w)if((t:=A[d][i][j][p][H])!=Z)|((w:=B[d][i][j][p][H])!=Z)else Z)
	def B8(A,B):return[[[iA(A[n][m][j],B[n][m][j])for j in Ex]for m in Dx]for n in Dx]
	aS=B8(A9(Ag,cg),A9(Ah(Af,ai(ah)),ch));CS=B8(A9(Br,cg),A9(Ah(B7,iS(E,-1)),ch));CT=B8(A9(Bs,cg),A9(CR(Ah(B7,iM(iS(ah,2),E)),Ah(Af,iS(ai(ah),-1))),ch));del B7,Br,Bs;ag=e//3;ax=[am(iM(N[x],A4[x])for x in z if O[x]==d)for d in V3];ap=[iB(A4[x],ax[O[x]])for x in z];aT=am(ai(m)for m in ax);aU=am(iM(N[x],ai(ap[x]))for x in z);ay=am(iM(iM(N[x],ap[x]),am(iM(N[y],iM(B5[x][y],ap[y]))for y in V(ag*O[x],ag*O[x]+ag)))for x in z);Tx=iA(iM(ai(E),aT),iM(E,iA(aU,ay)));del B5;aV=[am(iM(N[y],iM(Ax[x][y],iw(Bn[y][x],AL)))for y in z)for x in z];az=[iA(iA(iA(Tx,iV(Fr(1,10**19))),aP[i-1]),am(iD(aV[x],(aa(3*W[Q[x]]),aa(3*W[Q[x]])))for x in z if Q[x]==i))for i in VB]
	def CW(i):A=iB(iA(g[0],g[1]),iM(iS(E,3),iM(AE,q[i])));B=iB(g[0],iS(g[1],.5));C=iB(iA(E,M),P);return iB(iD(iM(ai(A),C),iS(ai(E),3)),iD(iM(iM(o,ai(B)),C),iB(iA(iM(E,Ao),M),P)))
	Bu=[CW(i)for i in V(15)];AN=[az[mn(n,15)-1]for n in VF];BD=oo;BE=.0;Uc=z3(Z);Ut=iA(E,M)
	for I in Dx:
		Aj=list(V(16,mx(I,1)-1,-1));J=ln(Aj);X=[[Z]*J for _ in V(J)];Ak=[[Z]*J for _ in V(J)]
		for(K,n)in en(Aj):
			for(Bv,m)in en(Aj):X[K][Bv]=iB(am(iS(CS[n][m][j],w)for(j,w)in ev[I,n,m]),iS(BZ[n][m][I],2.**-I));Ak[K][Bv]=iA(am(iS(CT[n][m][j],w)for(j,w)in ev[I,n,m]),iM(AD,iS(dQ[n][m][I],2.**-I)))
			X[K][K]=iA(X[K][K],iD(M,AX[n-1]))
		X=[[iS(iA(X[a][b],X[b][a]),.5)for b in V(J)]for a in V(J)];Bw,Bx=an(X),an(Ak);BD=mn(BD,_ch(X,.002));A7,s=gh(Bw,tr(Bx));U=mx(U,s);By=AP(X,tr(Ak),Bw,tr(Bx),A7);BE=mx(BE,By)
		for(K,n)in en(Aj):AN[n-1]=iA(AN[n-1],iS(am(iM(Ak[K][j],iw(A7[j][K],By))for j in V(J)),2.**I))
		af=[[iB(iB(iD(Ut,AX[n-1])if n==m else Z,iM(f,am(iS(cc[n,m,j],w)for(j,w)in ev[I,n,m]))),iS(BZ[n][m][I],2.**-I))for m in Aj]for n in Aj];af=[[iS(iA(af[a][b],af[b][a]),.5)for b in V(J)]for a in V(J)];ar=[[iB(am(iS(aS[n][m][j],w)for(j,w)in ev[I,n,m]),iM(AD,iS(dQ[n][m][I],2.**-I)))for m in Aj]for n in Aj];_ch(af,.1);aI=[[iM(af[a][b],AX[Aj[b]-1])for b in V(J)]for a in V(J)];al,ao=an(aI),an(ar);au,s=gh(al,tr(ao));U=mx(U,s);aK=AP(aI,tr(ar),al,tr(ao),au);BE=mx(BE,aK)
		for(K,n)in en(Aj):
			aw=[au[j][K]*BI(AX[Aj[j]-1])for j in V(J)];aY=am(iS(ar[K][j],aw[j])for j in V(J));aL=am(iS(am(iS(af[p][q],aw[q])for q in V(J)),aw[p])for p in V(J));AN[n-1]=iB(AN[n-1],iS(iB(iS(aY,2.),aL),2.**I))
			for(Bv,m)in en(Aj):Uc[n][m][I]=iS(iw(au[Bv][K],aK),2.**I)
	Uv=z3(Z)
	for n in VF:
		for m in VF:
			Uv[n][m][0]=iS(Uc[n][m][0],-1.);Uv[n][m][1]=am(Uc[n][m][k]for k in V(mn(n,m)+1));aj=Z
			for j in V(2,mn(n,m)+2):aj=iA(aj,Uc[n][m][j-2]);Uv[n][m][j]=iB(aj,Uc[n][m][j-1])
	aW=iV(1-su(An));aE=iD(am(Ag[d][15][15][0][0]for d in V3),(3.,3.));aq=iB(Ut,iM(f,iD(aW,(7.,7.))));assert aq[0]>0;Us=iD(aE,aq);Ud=iD(iM(aE,iV(Fr(-1,7))),aq);Lu=[Uv[n][m][k]for n in VF for m in VF for k in V(mn(n,m)+2)]+[Us,Ud];aF=(mx(aR(v)for v in Lu),mx(aA(v)for v in Lu));u=oo;B9=lambda t:(mn(v[0]for v in t),mn(v[1]for v in t));ak=lambda t,w,C:iM(Ut,iB(iA(iB(g[0],iM(E,iM(AE,t))),w),iM(E,C)))[0]
	for n in VF:
		for m in VF:
			i,j=mn(n,15),mn(m,15)
			for k in V(mn(n,m)+2):
				a,b=mj[n,m,k],mk[n,m,k];BA=[]
				for d in V3:
					for p in V(W[i]):
						for H in V(W[j]):
							x=(d*8+p)*8+H;Bt,BB=a[x],b[x]
							if BB==0:continue
							BC=AM[d][i][j][p][H];CU=iS(BC,Bt/BB)if ab(Bt)==BB else(-aA(BC),-aR(BC));BA.append(iA(iB(CU,iM(E,A4[kw[d,j,H]])),iM(iS(ah,2),Af[d][i][j][p][H])))
				assert BA;u=mn(u,ak(q[i-1],B9(BA),Uv[n][m][k]))
	def G(v):return-aA(v),-aR(v)
	for m in VF:j=mn(m,15);u=mn(u,ak(q[14],B9([iB(G(AM[d][15][j][0][H]),iM(E,A4[kw[d,j,H]]))for d in V3 for H in V(W[j])]),Z),ak(q[j-1],B9([iB(G(AM[d][j][15][H][0]),iM(E,A4[kw[d,15,0]]))for d in V3 for H in V(W[j])]),Z))
	for d in V3:
		for aX in(Us,Ud):u=mn(u,ak(q[14],iB(G(AM[d][15][15][0][0]),iM(E,A4[kw[d,15,0]])),aX))
	del Af,AM,Ag;B_=[iB(Bu[mn(n,15)-1],AN[n-1])for n in VF];C0=iV((1-su(An))/7);aH=iA(M,iM(CP,C0));assert mn(C0[0],aH[0])>0;CY=iB(iB(Bu[14],az[14]),iD(iM(ai(CQ),C0),aH));CZ=mn(iA(iA(P,iM(f,cc[n,m,j])),Ba[n][m][j])[0]for n in VF for m in VF for j in V(mn(n,m)+2));Ca=[[[iD(iA(iA(P,iM(f,cc[n,m,j])),Ba[n][m][j]),ai(E))if n and m and j<mn(n,m)+2 else Z for j in Ex]for m in Dx]for n in Dx];Cb=iD(P,ai(E));BF=oo
	for n in V(18):
		for m in V(18):
			for j in Ex:
				if j==1 and n==m or j>=2 and j>=mn(n,m)+2:continue
				Cc=Ca[n][m][j]if 0<n<17>m>0 else Cb;BF=mn(BF,iA(R if not(0<n and 0<m and n+m<=15)else Z,iM(iM(BT[mn(mx(n-1,0),9)],BT[mn(mx(m-1,0),9)]),Cc))[0])
	Cd=[su(aA(T[x][y])*N[y][1]for y in z)for x in z];Ce=(Fr(str(chi))-Fr(mx(it(round(Av[d][n][m][p][H]*G9))for(d,n,m,p,H)in IX),G9))/2;BG=[it(round(BW[x][y]*10**7))for x in z for y in z];Cf=mn(Fr(1,10)-Fr(mx(ab(v)for v in BG),10**7),Fr(str(chi))-Fr(mx(BG),10**7),Fr(mn(BG),10**7)+Fr(1,10));BH={'pmin':mn(v[0]for v in B_),'plong':CY[0],'Qf':u,'q1':CM,'mcl':CZ,'Rmu':BF,'pdet':mn(CI,CK),'pU':mn(CJ,CL),'mDel':mn(iV(Fr(1,10))[0]-mx(aA(v)for I in AI for v in I),R[0]-mx(v[1]for I in AI for v in I),mn(v[0]for I in AI for v in I)+iV(Fr(1,10))[0]),'abnu':eI[0]-In[1],'mpiv':BD,'spf':(R[0]-CF)/2,'spa0':iV(Fr(1,3))[0]-Ao[1]-(R[1]-CG)/2,'rows':E[0]-iV(Fr(1,W4))[1]-mx(am(iM(Ay[x][y],N[y])for y in z)[1]for x in z),'pmax':iV(Fr(7,100))[0]-mx(aA(v)for I in T for v in I),'prow':iD(E,(21.,21.))[0]-mx(v+aC(120,v)for v in Cd),'chi_a2':mn(AW[0]-iV(Fr(27,100))[1],iV(Fr(1,10))[0]-R[1]),'chi_a':AW[0]-R[1],'ds1':mn(dK[0]-aF[1],BR[0]/2)-(1+AE[1])*AY,'ds2':AD[0]-(aA(iB(dK,iS(BR,.5)))+aF[1]+3*(1+AE[1])*AY),'cup':mn(E[0]+M[0],3*f[0])-(P[1]+f[1]+CD),'z_h7':P[0]-iD(f,(7.,7.))[1],'rbez':iB(iA(iM(E,Ao),M),P)[0],'CD3':1-(Ap[1]+Aq[1]+3*AY),'pm_CD':mn(Ap[0],Aq[0]/2)-AY,'u_min':mn(v[0]for v in AF),'pcoef':CH,'tau_min':mn(v[0]for v in It),'epar':M[0],'s0':AD[0],'hgeom':f[0]};BH={k:v-aC(20,ab(v)+1)for(k,v)in BH.items()};return{'mg':BH,'rs':U,'SW':Av,'JT':of,'ex':Au,'fs':Aa,'pole':[v[0]for v in B_],'iradii':(h,B0,Bq,AL,BE),'es':Ce,'em':Cf}
bb=pq();del mj,mk,cg,ch,ev,XY,IX,kw
if not EN:del uk,ul;gc.collect()
del nw,fm,zb,hg,qu,mc,_u,_v;del yg,yh,md,hk,me,jm,zH,zL,z8;ft=[]
for _k in aD:
	ed=[]
	for zf in V(1<<_k):
		ua=0
		for zd in V(_k):ua=ua<<1|1-(zf>>zd&1)
		ed+=ua,
	ft+=ed,
def hs():return[[[[AR('I'),AR('d'),{},bs],[AR('I'),AR('d'),{},bs]]for _ in V3]for _ in V3]
KT={}
def kT(k):
	if(K:=KT.get(k))is bs:K=KT[k]=[(x>>k&1)<<k|ft[k][x&((1<<k)-1)]for x in V(1<<k+1)]
	return K
def qg(I,k,AR=AR,zp=zp,ln=ln,bs=bs):
	B=k+1;b,E=I[0],I[1];K=kT(k);a=1<<B;M=a-1
	if E is bs:
		if a<=ln(b)>>1:
			A=[AR('I')for _ in V(a)];e=[A[K[m]].append for m in V(a)]
			for x in b:e[x&M](x>>B)
			A=[(g,bs)if g else bs for g in A]
		else:
			A={}if a>2*ln(b)else[bs]*a;h=dG(A)
			for x in b:
				c=K[x&M];g=h(c)
				if g is bs:g=A[c]=AR('I'),bs
				g[0].append(x>>B)
	elif a<=ln(b)>>1:
		A=[(AR('I'),AR('d'))for _ in V(a)];e=[A[K[m]][0].append for m in V(a)];f=[A[K[m]][1].append for m in V(a)]
		for x,d in zp(b,E):m=x&M;e[m](x>>B);f[m](d)
		A=[g if g[0]else bs for g in A]
	else:
		A={}if a>2*ln(b)else[bs]*a;h=dG(A)
		for x,d in zp(b,E):
			c=K[x&M];g=h(c)
			if g is bs:g=A[c]=AR('I'),AR('d')
			g[0].append(x>>B);g[1].append(d)
	I[2][k]=A;return A
def jy(I,l,k,av,oB=oB,mx=mx,en=en,bs=bs,ln=ln):
	C=l-k;E=C-1;A,F=I[0],ly if av else I[1];n=ln(A);B={}if 1<<k+1>2*n else[bs]*(1<<k+1);i=0
	while i<n:y=A[i];p=y>>C;b=y>>E&1;D=oB(A,(2*p+b+1)<<E,i,n);a=bs if av else F[i:D];B[b<<k|p]=A[i:D],a,(2*p+2*b-1)<<E,1. if av else 1/mx(a);i=D
	H=[(c,*g)for c,g in(B.items()if type(B)is dict else en(B))if g is not bs],B;I[2][k]=H;return H
def ei(I,av):
	if(A:=I[4])is bs:A=I[4]=dict.fromkeys(I[0],1.)if av else dict(zp(I[0],I[1]))
	return A
gp={}
def ej(A,a):
	C=[]
	for d in V3:
		for i in V3:
			for B in V2:
				if(I:=A[d][i][B])[0]:I[0]=[*I[0]];I[1]=[*I[1]];I.append(mx(I[1]));C.append((d,i,B,0 if(B if a&1 else 1-B)else 1,I))
	return C
_MG=su(15<<(128*i+124)for i in V(64));_L1=1<<124;_L14=14<<124;_z=[2.**k for k in V(160)];_g=[2.**-k for k in V(160)];_ML=[(1<<(128<<k))-1 for k in V(7)];_h=_st.Struct('<'+'Q8x'*64).pack;_Z1=bytes(1024)
def _cu(u,i,s,F,g):
	assert g<_L1;v=u[i][s]+g
	if v>=_L14:
		m=_MG
		for b in F:assert(b&m)==0
		v=_L1+g
	u[i][s]=v
def _fq(A,B,I,X,L,AR=AR,mx=mx,zp=zp,it=it,_z=_z):
	if not A:return bs
	e=_z[62+L];n=1<<L;m=AR('d',bytes(n>>1));u=bytearray(16<<mx(L,6));b=memoryview(u).cast('Q');h=bytearray(mx(1,n>>6));cc=hh=-1;mv=0.
	for r,v in zp(A,B):
		b[r<<1]=it(v*e);g=r>>6
		if g!=hh:h[g]=1;hh=g
		c=r>>4
		if c!=cc:
			if cc>=0:m[cc]=mv
			cc=c;mv=v
		elif v>mv:mv=v
	m[cc]=mv
	return[it.from_bytes(u[j<<10:j+1<<10],'little')if w else 0 for j,w in en(h)],m,mx(m)
def _fd(F,g,L,h,AR=AR,mp=mp,a0=a0,oA=oA,oR=oR,_g=_g,_MG=_MG,_Z1=_Z1):
	if not g:return
	assert h<(1<<128);s=_g[60+L]*(1.-2.**-51);m=_MG;a=type(F)is AR;f=oR(s);n=ln(g)
	if n>=4:
		c=mn(n,32);d=c<<6;l=any(F);r=_Z1
		for j in V(0,n,c):
			e=g[j:j+c]
			if not any(e):continue
			for b in e:
				if b:assert(b&m)==0
			v=mp(a0,f,memoryview(b''.join(b.to_bytes(1024,'little')if b else r for b in e)).cast('Q')[1::2]);o=j<<6;w=mp(oA,F[o:o+d],v)if(l and any(F[o:o+d]))else v;F[o:o+d]=AR('d',w)if a else w
	else:
		for j,b in en(g):
			if not b:continue
			assert(b&m)==0;o=j<<6;v=mp(a0,f,memoryview(b.to_bytes(1024,'little')).cast('Q')[1::2]);F[o:o+64]=AR('d',mp(oA,F[o:o+64],v))if a else mp(oA,F[o:o+64],v)
FP={};FS=[('f',),0];EP={};TQ=[4e-14]*11+[3e-15]*14 if EN else[5e-12]*13+[1e-12]*12
def nb(rj,B,a,l,bx,cz,apr=True,av=False,tL=0,czb=bs,cub=bs,pL=False,zp=zp,ln=ln,mx=mx,mn=mn,it=it,en=en,V=V,V2=V2,V3=V3,bs=bs,TQ=TQ,_z=_z,kT=kT,qg=qg,jy=jy,ei=ei,dG=dG,_cu=_cu,ft=ft,oB=oB):
	P=[2]*9;PL={}if pL else bs;n=[.0]*3
	if(W:=gp.get((a,l,bx)))is bs:W=gp[a,l,bx]=a+l<=bx,[(a+l-2*k-1,k,l-k)for k in V(mn(a,l))if a+l-2*k-1<=bx]
	sz,N=W;O=[[],[],[]];T=TQ[tL]if apr else.0
	if tL:sz=sz and a+l==tL;N=[m for m in N if m[0]==tL]
	for q in rj:O[q[0]].append(q)
	if sz:
		al=a+l;Ts=(TQ[al]if(tL or pL)else 0)if apr else 0;uw=czb is not bs and al>=6 and l>=4;Ps=PL.setdefault(al,[2]*9)if pL else P
		for d in V3:
			if not O[d]:continue
			kb={}
			for _,i,J,H,A in O[d]:
				if not(C:=B[d][H])[0]or(Ts and not av and A[4]*C[3]<Ts):continue
				Ps[2*i+J]+=1
				if uw and ln(C)>5 and C[5]is not bs:
					if(I:=kb.get(H))is bs:Fq,_,mE=C[5];I=[(j,y)for j,y in en(Fq)if y],(Ts/mE if Ts else 0),mE;kb[H]=I
					Yc,Z,mE=I;K=czb[al][i][J];sc=_z[62+al-(0 if av else l)];_cu(cub[al],i,J,K,it(A[4]*sc)*((1<<62)if av else it(mE*_z[62+l])))
					if av:
						ci=it(A[4]*sc)
						if l<6:
							c_=(ci*Yc[0][1]);aa=6-l;mk=(1<<aa)-1;ab=l+7
							for x in A[0]:K[x>>aa]+=c_<<((x&mk)<<ab)
						else:
							sh=l-6;af=[(j,ci*yc)for j,yc in Yc]
							for x in A[0]:
								o=x<<sh
								for j,cy in af:K[o+j]+=cy
					elif l<6:
						yc=Yc[0][1];aa=6-l;mk=(1<<aa)-1;ab=l+7
						for x,e in zp(A[0],A[1]):
							if e>=Z:K[x>>aa]+=(it(e*sc)*yc)<<((x&mk)<<ab)
					else:
						sh=l-6
						for x,e in zp(A[0],A[1]):
							if e>=Z:
								ci=it(e*sc);o=x<<sh
								for j,yc in Yc:K[o+j]+=ci*yc
					continue
				F=cz[al][i][J]
				if av:
					if A[1]is bs:
						e_=A[4]
						for x in A[0]:
							Q=x<<l
							for y in C[0]:F[Q+y]+=e_
					else:
						for x,e in zp(A[0],A[1]):
							if e>=Ts:
								Q=x<<l
								for y in C[0]:F[Q+y]+=e
				else:
					if(I:=kb.get(H))is bs:q=[*zp(C[0],C[1])];I=q,(Ts/C[3]if Ts else 0);kb[H]=I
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
		TL=(TQ[L]if pL else T)if apr else.0;PN=PL.setdefault(L,[2]*9)if pL else P
		for d in V3:
			if not O[d]:continue
			s={}
			for _,i,J,H,A in O[d]:
				if not(C:=B[d][1-H])[0]or(TL and not av and A[4]*C[3]<TL):continue
				F=cz[L][i][J]
				if czb is not bs and X>=5 and L>=6 and ln(C)>5 and C[5]is not bs:
					if(RR:=C[2].get(k+32))is bs:
						Fq,Fm,mE=C[5];R=[];Rm=[bs]*(2<<k)if k<=9 else{}
						if X<=7:
							ad=X-1;ms=mn(6,l)-ad;mm=(1<<ms)-1;ab=ad+7;ml=_ML[ad];nm=1<<(ad-4)
							for p in V(1<<k):
								for b in V2:
									hb=(p<<1)|b;sm=hb*nm;mv=mx(Fm[sm:sm+nm])if nm>1 else Fm[sm]
									if mv:yb=Fq[hb>>ms];yb=(yb>>((hb&mm)<<ab))&ml if ms else yb;z=(yb,1/mv,1-b);ky=b<<k|p;R.append((ky,*z));Rm[ky]=z
						else:
							nc=1<<(X-7);nm=nc<<2
							for p in V(1<<k):
								for b in V2:
									sb=(p<<1|b)*nc;sm=(p<<1|b)*nm;mv=mx(Fm[sm:sm+nm])
									if mv:z=([(j,y)for j,y in en(Fq[sb:sb+nc])if y],1/mv,(1-b)*nc);ky=b<<k|p;R.append((ky,*z));Rm[ky]=z
						RR=C[2][k+32]=R,Rm,mE
					R,Rm,mE=RR;sp=ln(A[0])*2<ln(R);PN[2*i+J]+=mn(ln(R),ln(A[0]))if sp else ln(R);K=czb[L][i][J];sc=_z[62+L-(0 if av else l)];_cu(cub[L],i,J,K,mn(1<<k,ln(A[0]))*it(A[4]*sc)*((1<<62)if av else it(mE*_z[62+l])))
					if sp:
						_T=kT(k);_M=(1<<k+1)-1;rg=dG(Rm)
						if av:
							ci=it(A[4]*sc)
							if X<7:
								aa=7-X;mk=(1<<aa)-1;ab=X+6
								for x in A[0]:
									if(z:=rg(_T[x&_M]))is not bs:hb=((x>>k+1)<<1)|z[2];K[hb>>aa]+=(ci*z[0])<<((hb&mk)<<ab)
							elif X==7:
								for x in A[0]:
									if(z:=rg(_T[x&_M]))is not bs:K[((x>>k+1)<<1)|z[2]]+=ci*z[0]
							else:
								sh=X-6
								for x in A[0]:
									if(z:=rg(_T[x&_M]))is not bs:
										o=((x>>k+1)<<sh)+z[2]
										for j,yc in z[0]:K[o+j]+=ci*yc
						elif X<=7:
							aa=7-X;mk=(1<<aa)-1;ab=X+6
							for x,e in zp(A[0],A[1]):
								if(z:=rg(_T[x&_M]))is not bs and e>=z[1]*TL:
									hb=((x>>k+1)<<1)|z[2]
									if aa:K[hb>>aa]+=(it(e*sc)*z[0])<<((hb&mk)<<ab)
									else:K[hb]+=it(e*sc)*z[0]
						else:
							sh=X-6
							for x,e in zp(A[0],A[1]):
								if(z:=rg(_T[x&_M]))is not bs and e>=z[1]*TL:
									ci=it(e*sc);o=((x>>k+1)<<sh)+z[2]
									for j,yc in z[0]:K[o+j]+=ci*yc
					else:
						S=A[2].get(k)or qg(A,k);w=dG(S)
						if av:
							ci=it(A[4]*sc)
							if X<=7:
								aa=7-X;mk=(1<<aa)-1;ab=X+6
								for ky,yb,Z,ae in R:
									if(K_:=w(ky))is bs:continue
									c_=ci*yb
									for A2 in K_[0]:hb=(A2<<1)|ae;K[hb>>aa]+=c_<<((hb&mk)<<ab)if aa else c_
							else:
								sh=X-6
								for ky,Yc,Z,ob in R:
									if(K_:=w(ky))is bs:continue
									af=[(ob+j,ci*yc)for j,yc in Yc]
									for A2 in K_[0]:
										o=A2<<sh
										for jo,cy in af:K[o+jo]+=cy
						elif X<=7:
							aa=7-X;mk=(1<<aa)-1;ab=X+6;ac=A[4]
							for ky,yb,Z,ae in R:
								Z*=TL
								if ac<Z or(K_:=w(ky))is bs:continue
								if aa:
									for A2,e in zp(K_[0],K_[1]):
										if e>=Z:hb=(A2<<1)|ae;K[hb>>aa]+=(it(e*sc)*yb)<<((hb&mk)<<ab)
								else:
									for A2,e in zp(K_[0],K_[1]):
										if e>=Z:K[(A2<<1)|ae]+=it(e*sc)*yb
						else:
							sh=X-6;ac=A[4]
							for ky,Yc,Z,ob in R:
								Z*=TL
								if ac<Z or(K_:=w(ky))is bs:continue
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:
										ci=it(e*sc);o=(A2<<sh)+ob
										for j,yc in Yc:K[o+j]+=ci*yc
					continue
				if apr:
					if(GR:=s.get(H))is bs:GR=s[H]=C[2].get(k)or jy(C,l,k,av)
					R,Bm=GR
					if ln(A[0])*2<ln(R):
						PN[2*i+J]+=ln(A[0]);_T=kT(k);_M=(1<<k+1)-1;A5=dG(Bm)
						for x,e in zp(A[0],A[1]):
							if(I:=A5(_T[x&_M]))is not bs and e>=I[3]*TL:
								Q=((x>>k+1)<<X)-I[2]
								for c,E in zp(I[0],I[1]):F[Q+c]+=e*E
					else:
						S=A[2].get(k)or qg(A,k);w=dG(S);PN[2*i+J]+=ln(R);ac=A[4]
						for ky,M,Y,b,Z in R:
							Z*=TL
							if ac<Z or(K_:=w(ky))is bs:continue
							nm=ln(M)
							if nm==1:
								c0,E0=M[0]-b,Y[0]
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:F[(A2<<X)+c0]+=e*E0
							elif nm==2:
								c0,c1,E0,E1=M[0]-b,M[1]-b,Y[0],Y[1]
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:Q=A2<<X;F[Q+c0]+=e*E0;F[Q+c1]+=e*E1
							elif nm==4:
								c0,c1,c2,c3=[m-b for m in M];E0,E1,E2,E3=Y
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:Q=A2<<X;F[Q+c0]+=e*E0;F[Q+c1]+=e*E1;F[Q+c2]+=e*E2;F[Q+c3]+=e*E3
							elif nm==8:
								c0,c1,c2,c3,c4,c5,c6,c7=[m-b for m in M];E0,E1,E2,E3,E4,E5,E6,E7=Y
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:Q=A2<<X;F[Q+c0]+=e*E0;F[Q+c1]+=e*E1;F[Q+c2]+=e*E2;F[Q+c3]+=e*E3;F[Q+c4]+=e*E4;F[Q+c5]+=e*E5;F[Q+c6]+=e*E6;F[Q+c7]+=e*E7
							else:
								A0=[*zp(M,Y)]
								for A2,e in zp(K_[0],K_[1]):
									if e>=Z:
										Q=(A2<<X)-b
										for c,E in A0:F[Q+c]+=e*E
				else:
					G=C[2].get(k)or jy(C,l,k,av);PN[2*i+J]+=mn(2<<k,ln(A[0]));A5=dG(G[1]);_T=kT(k);_M=(1<<k+1)-1
					if A[1]is bs:
						e_=A[4]
						for x in A[0]:
							if(I:=A5(_T[x&_M]))is not bs:
								Q=(x>>k+1<<X)-I[2]
								for c in I[0]:F[Q+c]+=e_
					else:
						for x,e in zp(A[0],A[1]):
							if(I:=A5(_T[x&_M]))is not bs:
								Q=(x>>k+1<<X)-I[2]
								for c in I[0]:F[Q+c]+=e
	for d,i,J,H,A in rj:
		if not(C:=B[d][1-H])[0]:continue
		if a<l:
			L=l-a
			if L<=bx and(not tL or L==tL):
				t=(1-H)^(a&1);F=cz[L][i][t]
				if(U:=A[3])is bs:
					U=[.0]*(1<<a);f=ft[a]
					if A[1]is bs:
						e_=A[4]
						for x in A[0]:U[f[x]]+=e_
					else:
						for x,e in zp(A[0],A[1]):U[f[x]]+=e
					A[3]=U
				(PL.setdefault(L,[2]*9)if pL else P)[2*i+t]+=ln(A[0])+ln(C[0])
				if czb is not bs and not av and L>=6 and ln(C)>5 and C[5]is not bs:
					K=czb[L][i][t];Fq,_,mE=C[5];sc=_z[62-a];nc=1<<(L-6);_cu(cub[L],i,t,K,ln(U)*it(mx(U)*sc)*it(mE*_z[62+l]))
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
				F=cz[L][i][J];u=(1<<l)-1;(PL.setdefault(L,[2]*9)if pL else P)[2*i+J]+=mn(1<<l,ln(A[0]));G=ei(C,av)
				if(D:=G.get(-1))is bs:A6=ft[l];D=G[-1]=[G.get(A6[r])or 0 for r in V(u+1)]
				if l:
					S=A[2].get(l-1)or qg(A,l-1);w=dG(S);K=kT(l-1)
					for r,E in en(D):
						if E and(K_:=w(K[r]))is not bs:
							if A[1]is bs:
								for A2 in K_[0]:F[A2]+=A[4]*E
							else:
								for A2,e in zp(K_[0],K_[1]):F[A2]+=e*E
				elif A[1]is bs:
					e_=A[4]
					for x in A[0]:
						if(E:=D[x&u]):F[x>>l]+=e_*E
				else:
					for x,e in zp(A[0],A[1]):
						if(E:=D[x&u]):F[x>>l]+=e*E
		elif tL<2:
			go=ei(C,av).get;f=ft[a];bj=.0;(PL.setdefault(1,[2]*9)if pL else P)[6+i]+=ln(A[0])
			if A[1]is bs:
				e_=A[4]
				for x in A[0]:
					if(E:=go(f[x])):bj+=e_*E
			else:
				for x,e in zp(A[0],A[1]):
					if(E:=go(f[x])):bj+=e*E
			n[i]+=bj
	if pL:
		for L_,P_ in PL.items():v=FS[0],L_;FP[v]=FP.get(v,0)+mx(P_)
	else:v=FS[0],tL;FP[v]=FP.get(v,0)+mx(P)
	FS[1]+=1;return n
def gr(g):return{L:[[[.0]*(1<<L)for _ in V2]for _ in V3]for L in g}
db=lambda x,a:Fr(str(x))
def gs():
	z,K,L,D_,Q,E,_,u,BK,BL,Z,A6,A7,_,_,_,_,W,B,BP,w,C,A8,_=rP();A={'be':z,'ch':K,'C':L,'D':D_,'z':Q,'nu':BP,'r':B,'ta':BK,'eps4':BL,'sc':W};X=E-Fr(2,3);G=[Fr(0)]+[C*(1-B)*B**(n-1)*w[mn(n,10)-1]for n in V(1,81)];Ac=Fr(str(ac['A_cut']));dc=Fr(str(ac['d_cut']));et_=Fr(str(ac['eta_cut']));Bp=B*(1-et_);Bc=(Ac-dc)*(1-B)/(1-Bp);u0=Fr(100,511);h0=(2+B)/3;assert 0<dc<Ac and 0<et_<1 and 0<z<1 and 4*h0*u0<=(1-u0)*(2*h0-1+u0)and 2*C>Fr(611,100)*Ac;gR=81*B/((1+B)*(2+B)**2);gP=81*Bp/((1+Bp)*(2+Bp)**2);Gc_=(C-Ac/2)*gR+(Bc/2)*gP;A9=bb['SW'];b=K*(1-su(G[n]*su(G[1:16-n])for n in V(1,15)));N=[];c={}
	for i in V3:
		bj=Fr(0)
		for n in VA:
			d=[]
			for r in V(1<<n):
				AA=dh[n,i][r];H=0
				for k in V(cj[n]):H=2*H+1-(r>>k&1)
				d+=K-db(A9[AA][n][n][H][H],G9),
			e_=G[n]**2*su(d)/2**(2*n+1);c[i,n]=e_;bj+=e_
		N+=bj,
	S=su(N)/3;AB=[S-N[i]for i in V3];ae=bb['ex'];f=bb['fs'];g=[aa(v)for v in G]+[.0]*20;F=[.0]+[aa(W[mn(n,10)-1])for n in V(1,100)];h,T,l,o=aa(K),aa(Q),aa(A7),aa(E);AE=h+(T+l*mx(ab(v)for v in bz.values())+f)/o**2;xi=[[]for _ in V(18)];U=[.0]*81;p=[];D=.0;R=[[]for _ in V(81)];q={}
	for n in VF:
		for m in VF:
			for j in Ex:x=ae[n][m][j]*G9;k=round(x);assert ab(x-k)<.001;q[n,m,j]=k/G9
	for n in V(1,61):
		for m in V(1,61):
			ja=.0 if n+m<=15 else h;s=mn(n,m);t=[(.5,n+m,0),(2.**(-1-s),ab(n-m),1)]+[(2.**(-2-k),n+m-1-2*k,k+2)for k in V(s)];y=g[n]*g[m];A0=F[n]*F[m]/o**2
			for M,J,j in t:
				A1=l*bz.get((n,m,j),.0);A2=q[n,m,j]if mx(n,m)<17 else.0;A3=y*M*(ja+A0*(T+A1+A2));mu=y*M*(ja+A0*(T+ab(A1)+ab(A2)))
				if J<=17:xi[J].append(y*M*ja)
				if J<=80:R[J].append(A3);U[J]+=mu
				if J>=1:p.append(A3);D+=mu
	assert C>Fr(99,100)and all(C*u>Fr(99,100)for u in w)and all(v>Fr(98,100)for v in W);m18=Fr(1,2)*Fr(99,100)**2*Fr(98,100)**2*Q*(1-B)/B;assert dc+17*(Ac-dc)*et_<2*m18 and(Ac-dc)*et_<m18
	for j in V(1,81):
		cut=aa(Ac*(1-B)*B**(j-1)-Bc*(1-Bp)*Bp**(j-1));R[j].append(-cut);U[j]+=ab(cut)
	p.append(-aa(Ac-Bc));D+=ab(aa(Ac-Bc))
	R=[aB(L)for L in R];a=AE*2*aa(C*w[9]*B**60)*e2;AG=[R[j]-(U[j]*2e-13+a+1e-18)for j in V(81)];AH=[R[j]+(U[j]*2e-13+a+1e-18)for j in V(81)];A4=aB(p);A5=aa(1-z-b-S)+A4-(D*2e-13+a);vs=aa(1-z-b-S)+A4+(D*2e-13+a);assert A5>0;I=NA(1/vs,-oo)*e3;Y=NA(1/A5,oo)*e2;O=[];e=[]
	for i in V3:P=aa(AB[i]);O.append(NA((1+(I if P>=0 else Y)*P)/3,-oo)*e3);e.append(NA((1+(Y if P>=0 else I)*P)/3,oo)*e2)
	assert all(AG[j]>aB(xi[j])*e2+a+1e-15 for j in V(1,18))
	return{'ex':A,'a':X,'ab':A8,'Di':N,'db':c,'Rm':R,'Rl':AG,'Rh':AH,'tl':I,'th':Y,'tm':.5*(I+Y),'B_lo':O,'B_hi':e,'Wl':[NA((1-O[i])*O[i]+2*I/9,-oo)*e3 for i in V3],'Wh':[NA((1-e[i])*e[i]+2*Y/9,oo)*e2 for i in V3],'Gl':NA(I*iV(Gc_)[0],-oo)*e3,'pl':[NA(aa(v),-oo)*e3 for v in G],'ph':[NA(aa(v),oo)*e2 for v in G],'pm':[aa(v)for v in G],'fs':f}
K=gs();Kt=K['tl'];Kh=K['th'];Kp=K['pl'];Pm=K['pm'];Ka=K['a'];del bz
def td(n,r):
	H=0
	for k in V(cj[n]):H=2*H+1-(r>>k&1)
	return H
_j=[[0]*8,[1-(r&1)for r in V8],[2*(1-(r&1))+(1-(r>>1&1))for r in V8],[4*(1-(r&1))+2*(1-(r>>1&1))+(1-(r>>2&1))for r in V8]]
def fw():
	F=3*K['tm'];A8,of=bb['SW'],bb['JT'];v,A9=chi,aa(Ka);Y={a:[[Pm[a]/(3<<a)]*(1<<a)for _ in V3]for a in VR};M={a:[[.0]*(1<<a)for _ in V3]for a in VR};U2={a:[[.0]*(1<<a)for _ in V3]for a in VR};X={a:[[.0]*(1<<a)for _ in V3]for a in VR};C=(Kh-Kt)/(2*K['tm']);R=S=oo;T=[bs]+[[[[[[]for _ in V2]for _ in V(W[n])]for _ in V3]for _ in V3]for n in VR];U=[bs]+[[[[[]for _ in V2]for _ in V(W[m])]for _ in V3]for m in VR]
	for n in VR:
		tb=_j[cj[n]];w=W[n]
		for i in V3:
			B,x=bw[n,i],dh[n,i];D=[T[n][i][d][p][A].append for d in V3 for p in V(w)for A in V2]
			for r in V(1<<n):D[(x[r]*w+tb[r&7])*2+(B[r]>0)](r)
	for m in VR:
		Q=cj[m];sk=W[m];e=V(1<<m)
		if Q==0:
			for d in V3:B=bw[m,d];U[m][d][0][1]=[*oC(e,mp(oL,oR(0),B))];U[m][d][0][0]=[*oC(e,mp(oL,B,oR(0)))]
		else:
			sh=m-Q
			for d in V3:
				B=bw[m,d];D=[U[m][d][q][A].append for q in V(sk)for A in V2]
				for r in e:D[(r>>sh)*2+(B[r]>0)](r)
	y={}
	def z(m,g):
		if(h:=y.get((m,g)))is not bs:return h
		b=Pm[m]/(3<<m);B=[]
		for d in V3:
			D=[]
			for E in V2:
				if g is bs:
					A=[]
					for q in V(W[m]):A.extend(U[m][d][q][E])
				else:A=U[m][d][g][E]
				D+=[A,bs,{},b*ln(A),bs],
			B+=D,
		y[m,g]=B;return B
	Z,G=gr(VR),gr(VR);AD,AE,A2=Fr(str(chi)),Fr(Ka),3*Fr(K['tm'])
	def A3(x,k):q=Fr(round(x*10**k),10**k);assert ab(x-q)<e7;return q
	for n in VR:
		for m in V(1,mn(16,20-n)):
			FS[0]='f',n,m
			if n+m<=15:
				J,O=W[n],W[m];g=[[[(AD-A3(A8[d][n][m][p][H],7))/2 for H in V(O)]for p in V(J)]for d in V3];A4=[[[A2*(AE-g[d][p][H])+(A2*A3(of[d][n][m][p][H],8)if n<=4 and m<=4 else 0)for H in V(O)]for p in V(J)]for d in V3];f=[[[aa(c)for c in I]for I in P]for P in g];nh=[[[aa(c)for c in I]for I in P]for P in A4];R=mn(R,mn(k for b in g for I in b for k in I));S=mn(S,mn(k for b in A4 for I in b for k in I));assert R>=0 and S>=0
				if any(nh[d][p][H]>0 or F*f[d][p][H]>0 for d in V3 for p in V(J)for H in V(O)):C=mx(C,3e-16)
				N=Pm[n]/(3<<n)*Pm[m]/(3<<m)
				for l in V(O):
					A=hs()
					for d in V3:
						for i in V3:
							for p in V(J):
								v0,v1=N*nh[d][p][l],N*F*f[d][p][l]
								for o in V2:
									if(h:=T[n][i][d][p][o]):
										if v0:I=A[d][i][o];I[0].extend(h);I[1].extend(oR(v0,ln(h)))
										if v1:I=A[d][i][1-o];I[0].extend(h);I[1].extend(oR(v1,ln(h)))
					nb(ej(A,n),z(m,l),n,m,15,Z,apr=False,av=True)
			else:
				A5=F*(A9-v);assert A5>=0;N=Pm[n]/(3<<n)*A5*Pm[m]/(3<<m);A=hs()
				for d in V3:
					for i in V3:
						for p in V(W[n]):
							for s in V2:
								if(h:=T[n][i][d][p][s]):I=A[d][i][s];I[0].extend(h);I[1].extend(oR(N,ln(h)))
				nb(ej(A,n),z(m,bs),n,m,15,G,apr=False,av=True)
	for L in VR:
		for i in V3:M[L][i]=[x+y for x,y in zp(*Z[L][i])];q,t=G[L][i];X[L][i]=[y if B>0 else x for x,y,B in zp(q,t,bw[L,i])];U2[L][i]=[x if B>0 else y for x,y,B in zp(q,t,bw[L,i])]
	for j in VR:
		if K['Rm'][j]==0:continue
		assert K['Rl'][j]>0;ae=K['tm']*K['Rm'][j]/(3<<j)
		for i in V3:M[j][i]=[A+ae for A in M[j][i]]
		mmj=mn(mp(mn,M[j]));assert mmj>0;C=mx(C,1.01*Kh*(K['Rh'][j]-K['Rl'][j])/(2*(3<<j)*mmj))
	u=2.**-53*1.01;EF=(su(b for k,b in FP.items()if'f'==k[0][0])+FS[1]+260)*u;assert EF<1e-10;FP.clear();FS[0]=0;assert C+(Kh-Kt)/(2*K['tm'])+EF+e4<2e-10;return{'Y':Y,'M':{a:[[u_+c for u_,c in zp(p,q)]for p,q in zp(M[a],X[a])]for a in M},'U2':U2,'M0':M,'delta':2e-10}
at=fw();ni=0,7,11;oy=[bs]*11;oy[0]=[[[0],[0]]for _ in V3]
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
			ro+=ed,
		jn+=ro,
	oy[ge]=jn
def ds(L,i,g):A=L//2;B=L-A;C=1 if g>0 else 0;D=C^A&1;return oy[A][i][C],[oy[B][c][D]for c in V3],[(i+A+qw[B])%3 for B in V(1<<A)],B,(1<<B)-1
def ld():
	d=at['delta'];H=[];I=[];S=[Fr(0)]*17
	for n in VF:
		h=0
		for i in V3:
			B=bw[n,i]
			for J in(-1,1):C,D,E,A,F=ds(n,i,J);h+=su(C[r>>A]+D[E[r>>A]][r&F]for r in V(1<<n)if B[r]==J)
		S[n]=Fr(h,3*2**n);assert S[n]>0
	for a in VR:
		for i in V3:
			R={A:ds(a,i,A)for A in(-1,1)};B=bw[a,i];T=at['M0'][a][i]
			for r in V(1<<a):C,D,E,A,F=R[B[r]];K=r>>A;G=C[K]+D[E[K]][r&F];L=T[r];H.append(L*G*(1-d if G>0 else 1+d));I+=L*ab(G),
	l=aB(I);g=aB(H)-l*e5;M=aB(Kp[n]*aa(S[n])for n in VF);N,U=chi,aa(Ka);O=[]
	for n in V(1,41):
		for m in V(1,41):
			if n+m<=15:continue
			P=U-N
			if P<=0:continue
			Y=aa(S[n])if n<=16 else.0;Z=aa(S[m])if m<=16 else.0;O+=P*Kp[n]*Kp[m]*(Y+Z),
	Q=aB(O)*Kt;b=g+4*Kt/3*M+Q;return b,g,M,Q
SP=[20.21158795175,[5.5136165199e-4,5.61699320627e-4,5.59264041706e-4],[2.9020243987e-5,2.8720964567e-5,2.90608003945e-5],[.692241514267,.707924316602,.699467346545]]
if EN:
	Pz={(d,0):1 for d in(0,7,11)};S6=0;Ep=[0];P=Kp;Fc=[0]
	for j in V(1,31):
		Uz={}
		for((c,s),w)in Pz.items():
			for e in{0,7,11}-{c}:k=e,c-e-s;Uz[k]=Uz.get(k,0)+w
		Pz=Uz;F=[[0]*400 for _ in V3]
		for((c,s),w)in Pz.items():F[c%3][ab(s)]+=w/(1<<j)
		F=[y for f in F for y in AC(f)];Fc+=F,;Ep+=400-su(F)/3,;S6+=(j>15)*mx(0,K['Rl'][j])*Ep[j]
	S6+=2*mx(0,aa(Ka)-chi)*su(P[n]*P[m]*(400-su(mp(a0,Fc[n],Fc[m]))/3-Ep[n])for n in VF for m in V(17,31))
rs=SP[0]+Kt*S6*e3 if EN else ld()[0];del bb['SW'],bb['JT']
if not EN:del at['U2']
gc.collect();sys.path.insert(0,_D)
import walks_cert as _W
if __name__=='__main__':_W.run(globals())
