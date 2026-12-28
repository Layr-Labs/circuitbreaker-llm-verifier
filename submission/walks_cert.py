mp=map
def je(ab=23):
	O,Bl,Wl=K['ph'],K['B_lo'],qL;W=[()]
	for j in V(4):W+=[t+(v,)for t in W if B(t)==j for v in V(4)if not t or(t[-1]^v)&2]
	G=B(W);aV=3*G;fl=[B(t)for t in W];sI={t:i for i,t in en(W)}
	def y(d,k,v):d[k]=gD(d,k,.0)+v
	@ca
	def aQ(u,E,n,a,b):
		A=lS(W[u])
		for k in V(n):
			s=(E^k)&1;C=((a>>(3-k)if k<4 else b>>n-1-k)&1)+1
			if A and A[-1]//2==s:
				if(D:=(A.pop()%2+1+C)%3):A+=[s*2+D-1]
			else:A+=[s*2+C-1]
		c=A[-4:];return B(A)-B(c),sI[tuple(c)]
	p4=[[(lambda c,s:c+fl[s])(*aQ(u,x>>4,4,x&15,x&15))for x in V(32)]for u in V(G)];e4=[[aQ(0,s,4,k,k)[1]for k in aD]for s in U];Xs,Ys=[{}for _ in A],[{}for _ in A];o,Yl=[[t]*45 for _ in A],[[t]*45 for _ in A]
	def gl(a,i,L):
		if a[i][L]is t:a[i][L]=[.0]*1536
		return a[i][L]
	jd=1.+at['delta']
	for ye,sd,ld in(at['M0'],Xs,o),(at['Y'],Ys,Yl):
		for a in J:
			sh=a-4
			for i in A:
				af,a2,D=ye[a][i],bw[a,i],dh[a,i]
				if a<8:
					g_=sd[i]
					for r,R in en(af):
						if R:y(g_,(D[r],a2[r]>0,a,r<<15-a>>11,r&15),R*jd)
				else:
					_=gl(ld,i,a)
					for r,R in en(af):
						if R:_[((a2[r]>0)<<4|r>>sh)*48+(D[r]<<4)+(r&15)]+=R*jd
	F,oY=[{}for _ in A],[{}for _ in A];aA=O[16]/(3<<16)*e2
	for i in A:
		R,D,_=bw[16,i],dh[16,i],gl(Yl,i,16)
		for r in V(1<<16):_[((R[r]>0)<<4|r>>12)*48+(D[r]<<4)+(r&15)]+=aA
	T=[1,0,0]
	for a3 in V(8):T=[T[0]+T[2],T[1]+T[0],T[2]+T[1]]
	for L in V(17,29):
		T=[T[0]+T[2],T[1]+T[0],T[2]+T[1]];wu=O[L]/(6<<L)*e2
		for i in A:
			_=gl(Yl,i,L)
			for Q in aD:
				for P in aD:
					for c in A:z=((i+L+qw[Q]+qw[P]+c)%3<<4)+P;mv=wu*T[c];_[Q*48+z]+=mv;_[(16+Q)*48+z]+=mv
	def a4(g):
		R={}
		for d in A:
			for b in aD:
				c,e,a=d,0,g
				for k in V(4):f=(c+1+(b>>3-k&1))%3;e+=a*(ni[f]-ni[c]);c=f;a=-a
				R[d,b]=c,e
		return R
	pp,pn=a4(1),a4(-1);aI=[[[{0:1}if a==b else{}for b in A]for a in A]]
	for m in V(1,19):
		aO=1 if m&1 else-1;pv=aI[-1];cu=[[{}for _ in A]for _ in A]
		for c0 in A:
			for c1 in A:
				for sc,ct in dI(pv[c0][c1]):
					for ic in(1,2):Y_=(c1+ic)%3;d_=cu[c0][Y_];s2=sc+aO*(ni[Y_]-ni[c1]);d_[s2]=gD(d_,s2,0)+ct
		aI+=[cu]
	an=b(Ka)-ci;a5=[.0]*27
	for n in V(1,60):
		for m in V(1,61-n):
			if Y(n,m)<=16:continue
			N=n+m;w=an*O[n]*O[m];a=X(n,m)
			for L,p in[(N,.5),(I(n-m),2.**(-1-a))]+[(N-2*k-1,2.**(-2-k))for k in V(a)]:
				if 16<=L<=26:a5[L]+=w*p
				else:
					for i in A:y(F[i],L,Kh*w*p/3*e2)
	for L in V(16,27):
		if(mt:=Kh*(Y(.0,K['Rh'][L])+a5[L])/3.*e2)<=0:continue
		wu=mt/(1<<L);ml=L-8;pe=pp if ml%2==0 else pn;bd=[[lS(AC(gD(A,k,0)for k in V(-198,199)))for A in I]for I in aI[ml]]
		for i in A:
			_=gl(o,i,L);tc=0
			for Q in aD:
				c4,s4=pp[i,Q]
				for c in A:
					mi=bd[c4][c]
					for P in aD:
						aj,se=pe[c,P];q=198-s4-se;cn=mi[q-1];cp=mi[-1]-mi[q];tc+=mi[q]-cn;z=(aj<<4)+P
						if cp:_[(16+Q)*48+z]+=cp*wu
						if cn:_[Q*48+z]+=cn*wu
			if tc:y(F[i],L,tc*wu)
	del aI,pp,pn;T={};ex=[1<<(16*k)for k in V(48)]
	for n in g:
		h=X(6,n)
		for d in A:
			a=[[0]*(1<<h)for _ in U];D=dh[n,d]
			for x,Z in en(bw[n,d]):a[Z>0][x>>n-h]+=ex[(D[x]<<4)+(x&15)]
			for s in U:
				m=a[s]
				for k in V(h,-1,-1):T[n,d,s,k]=m;m=[*mp(oA,m[::2],m[1::2])]
	un=sT('<48H').unpack;pa=sT('<'+'H94x'*48).pack;ua=sT('<2304H').unpack;aW=lambda x: un(tB(x,96,'little'))
	@ca
	def a6(x,w,z):
		a=aW(x)
		if not w:return fB(pa(*a),'little')
		return S(v<<768*((r&48)+(r&(16>>w)-1)+(z<<4-w))for r,v in en(a)if v)
	xy=[dM(k,48)for k in V(2304)];ra=[(k>>4,ft[4][k&15]*48)for k in V(48)]
	for n in g:
		for m in V(Y(n,16-n),17):
			aR=Kh*an*O[n]*O[m]/(3*(1+(n==m)))*e2;N=n+m
			if N>24:
				for i in A:y(F[i],N,2*aR)
				continue
			aR/=1<<N
			for s in U:
				for Z in V(-1,X(n,3)+1):
					if Z<0 and n>=3:
						L=N-6-(n>3)
						for d in A:
							for x,z in zp(T[n,d,s,3],T[m,d,1-s,3]):
								if x and z:
									p,q=aW(x),aW(z)
									for a,r in(p,S(q)),(q,S(p)):
										for i in A:y(F[i],L,aR*S(a[16*i:16*i+16])*r)
						continue
					u=n if Z<0 else Z;w=Y(0,4+u-n);v=Y(0,w-(Z>0));L=N-2*u+(Z>0);E=s^n&1^(Z<0);aa=0
					for d in A:
						p=T[n,d,s,u]
						for yr,r in en(T[m,d,s^(Z!=0),u+v]):
							if not r:continue
							x=yr>>v^(Z>0)
							if a:=p[x]:aa+=a6(a,w,ft[w][(yr&(1<<v)-1)+(((x&1)<<v)if Z>0 and w else 0)])*r
					l=[gl(o,i,L)for i in A];aS=768*E;ad=768*(E^L&1)
					for k,a in en(ua(tB(aa,4608,'little'))):
						if a:x,yr=xy[k];i,j=ra[x];d,r=ra[yr];a*=aR;l[i][aS+j+yr]+=a;l[d][ad+r+x]+=a
	a6.cache_clear();del T
	for i in A:
		for N in V(27,61):
			y(F[i],N,Kh*Y(K['Rh'][N],.0)/3)
			if N>28:y(oY[i],N,O[N]/3)
	q=f(9,25);assert qE['r']<q and Kh<2 and qE['ch']+qE['z']/(1-qE['be'])**2<1 and qA(f(O[n])<2*q**n for n in V(1,11))
	for i in A:y(F[i],70,2.**-80);y(oY[i],70,2.**-80)
	Zh=[[[.0]*45 for _ in V(G)]for _ in A];L0=[[]for _ in A]
	for i in A:
		sl=[*dI(Ys[i])];d0={}
		for u in V(G):
			hu=Zh[i][u]
			for(j,E,L,Q,P),v in sl:
				e,s_=aQ(u,E,L,Q,P);hu[e+fl[s_]]+=v
				if u==0:y(d0,(j<<16)+(e<<8)+s_,v)
		for L,M in en(Yl[i]):
			if M is t:continue
			L4,L8,ep=L-4,L-8,L&1;aT=[S(M[k*48:(k+1)*48])for k in V(32)]
			for u in V(G):
				hu,p_=Zh[i][u],p4[u]
				for k,sv in en(aT):
					if sv:hu[p_[k]+L4]+=sv
			p0=p4[0]
			for ix,v in en(M):
				if v:S_,z=dM(ix,48);y(d0,(z>>4<<16)+(L8+p0[S_]<<8)+e4[S_>>4^ep][z&15],v)
		L0[i]=[(l>>16,l>>8&255,l&255,v)for l,v in dI(d0)]
	del Ys,Yl;ud=[[t,t]for _ in V(G)]
	def aX(b,f,c,d,o):
		if qA(b[x]==b[c]for x in V(c+1,d)):o+=[(f,b[c])]
		else:a=c+d>>1;aX(b,f*2,c,a,o);aX(b,f*2+1,a,d,o)
	for u in V(G):
		for E in U:aS=[];aX(p4[u][E*16:(E+1)*16],1,0,16,aS);ud[u][E]=aS
	a1=[sO({a for u in V(G)for a,_ in ud[u][E]})for E in U];ac=[set(s)for s in a1]
	for E in U:
		for C in V(1,16):
			if C in ac[E]:ac[E].add(C*2);ac[E].add(C*2+1)
	a7=[sO((x for x in ac[E]if x<16),reverse=True)for E in U];Js=[(1.-Bl[j])*1.000000001 for j in A];aY=2*Kh/3;Pm=[[(Y(1,N),gD(F[i],N,.0),gD(oY[i],N,.0))for N in sO(set(F[i])|set(oY[i]))]for i in A];R0,R1=[[[.0]*aV for _ in V(aV)]for _ in U];a8=[];mN=0
	for i in A:
		nl=[[[]for _ in V(32)]for _ in U]
		for L,M in en(o[i]):
			if M is t:continue
			L8,ep=L-8,L&1
			for E in U:
				sm=e4[E^ep];tr=[t]*32;aq=E*16;ne=ac[E]
				for Q in aD:
					if 16+Q in ne:tr[16+Q]=M[(aq+Q)*48:(aq+Q+1)*48]
				for C in a7[E]:tr[C]=[*mp(oA,tr[C*2],tr[C*2+1])]
				for C in a1[E]:
					if qN(t_:=tr[C]):
						d_=nl[E][C]
						for z,v in en(t_):
							if v:d_+=[((z>>4<<16)+(L8<<8)+sm[z&15],v)]
		o[i]=t;sl=[*dI(Xs[i])];Xs[i]=t
		for u in V(G):
			h=i*G+u;d={};dg=d.get
			for E in U:
				for C,pv in ud[u][E]:
					aE=pv<<8
					for kb,v in nl[E][C]:k_=kb+aE;d[k_]=dg(k_,.0)+v
			for(j,E,L,Q,P),v in sl:e,s_=aQ(u,E,L,Q,P);k_=(j<<16)+(e<<8)+s_;d[k_]=dg(k_,.0)+v
			mN=Y(mN,B(d)+B(Pm[i])+45);aa=[{}for _ in V(44)]
			for l,v in dI(d):
				k=(l>>16)*G+(l&255);e=l>>8&255;R0[h][k]+=v
				if not e:R1[h][k]+=v
				else:y(aa[e],k,v)
			a8+=[[(e,S(dV(t)),oI(*t,0),[*dV(t),.0])for e,t in en(aa)if t]]
			for N,aU,a3 in Pm[i]:
				for j in A:R0[h][j*G]+=aU
	del o,Xs,ud;assert(mN+25008)*2.**-53<e6;Gc,Qv,a9,av=[],[],[],[[.0]*ab for _ in A];D=1<<88;up=lambda x:cE(D*(x*1.000000001001+1.001e-14))
	for H in V(ab):
		if H<2:aZ=R1 if H else R0;T=[[*mp(up,a)]for a in aZ];w=D-Y(mp(S,T));assert w>D//2
		ba=[Js[i]*Y(0,l-H)for i in A for l in fl];Sr=[]
		for h in V(aV):
			i,u=dM(h,G);v=oS(aZ[h],ba);v+=aY*S(a*(l-H)for l,a in en(Zh[i][u])if l>H)
			for N,aU,Y_ in Pm[i]:
				a=N+fl[u];v+=(aU+aY*Y_)*Y(0,a-H)
				if H:v+=aU*Qv[Y(0,H-a)]
			for e,m,k,r in a8[h]:
				v+=m*Y(0,e-H)
				if H:v+=oS(r,k(a9[Y(0,H-e)]))
			Sr+=[v]
		p=Sr
		for a3 in V(18 if H==0 else 6):p=[v+oS(a,p)for v,a in zp(Sr,aZ)]
		q=[cE(v*D)for v in p];r=Y((up(s)-v)*D+oS(a,q)for s,v,a in zp(Sr,q,T));z=Y(0,-(-r//w));GH=[(v+z)/D*(1+e9)+e7 for v in q];Gc+=[GH];Qv+=[Y(GH[::G])];a9+=[[*mp(oA,ba,GH)]]
		if qA(q!=H for q,c in FT):continue
		for i in A:bj=S(v*(Y(0,e-H)+Js[j]*Y(0,fl[w]-Y(0,H-e))+Gc[Y(0,H-e)][j*G+w])for j,e,w,v in L0[i])+S(w*(Y(0,N-H)+Qv[Y(0,H-N)])for N,_,w in Pm[i]);av[i][H]=((1-Bl[i])*1.000000001*GH[i*G]+aY*(bj*(1+e9)+e7))/Wl[i]*(1+e9)+1e-14
	return[S(c*av[i][q]for q,c in FT)/16.+3e-14 for i in A]
def pb(x):
	l=globals();c,V,f,h,m,e,g=[l[k]for k in'A V iu ej hs bw dh'.split()];A={}
	for a,B in dI(x):
		C=m()
		for i in c:
			E,F,b=e[a,i],g[a,i],B[i];j=[((C[d][i][0][0].append,C[d][i][0][1].append),(C[d][i][1][0].append,C[d][i][1][1].append))for d in c]
			for r in V(1<<a):
				if(v:=b[r])>=f:x,y=j[F[r]][E[r]>0];x(r);y(v)
		A[a]=h(C,a)
	return A
_x={}
def p6(i):
	if(o:=gD(_x,i))is not t:return o
	d,e,f,a,_=ds(16,i,1);o=bytearray(1<<16);l=[X(x)for x in e];m=[Y(x)for x in e];j=b'\x01'*(1<<a)
	for C in V(1<<16-a):
		k=f[C];g=d[C];c=C<<a
		if g+l[k]>0:o[c:c+(1<<a)]=j
		elif g+m[k]>=0:
			h=e[k]
			for b in V(1<<a):
				if(s:=g+h[b])>0 or(s==0 and nz(16,i,c|b)>0):o[c|b]=1
	_x[i]=o;return o
_w={}
def mH(L,r,y,Z=None,x=1.):
	o,e=y;p=3*K['tm']*(b(Ka)-ci);j=b(Ka-f(sR(ci)));a=1.
	if Z:q,z,g=Z
	else:q={L:[[zD(L)if c in r else t for _ in U]for c in A]};z=zB([L],r);g=zU([L])
	if not _w:
		for k in J:
			for l in A:_w[k,l]=[(u,l,d,0 if(d if k&1 else 1-d)else 1,[o[k][l][u][d],t,{},t,0.])for u in A for d in U if o[k][l][u][d]]
	for m in J:
		for n in J:
			N=n+m
			if N<L or N>19 or(L!=N and(N-L)%2==0):continue
			v=Kt*Kp[n]*Kp[m]*j/(3<<N)*e3;h=v*x if Z else Pm[n]/(3<<n)*p*Pm[m]/(3<<m);a=X(a,v/h);w=[]
			for i in r:
				for v in _w[n,i]:v[4][3]=t;v[4][4]=h;w+=[v]
			nb(w,e[m],n,m,19,q,bD=False,W=True,f=L,p=z,bI=g)
	if Z:return
	for i in r:
		for s in U:_fd(q[L][i][s],z[L][i][s],L,g[L][i][s])
	return q[L],a*(1.-DE*2.**-53*1.01-e4)
def eX(I,b,c,X,L,a):
	if b:_fd(I,b,L,c)
	A=[i for i,v in en(I)if v>=X];B=[I[i]for i in A];q=_fq(A,B,L)if a and A else t;return[E('I',A),E('d',B),{},q[2]if q else(Y(B)if B else.0),t,q]
def sC(L,i,p,A,F,x):
	l,n,o,q,s=ds(L,i,1 if p else-1);E,S,w=fn(L),S6[i],K64[i]/64.;H=[];f=c=g=.0;J=-1;M=0;D=t;y=9e9
	for r,b in zp(A,F):
		a=b*x;C=r>>q
		if C!=J:J=C;M=l[C];D=n[o[C]]
		v=M+D[r&s]-E;h=S[v+400]
		if a>h:m,e=rf(a);j=iT(m*k1);u=m*k1/j-1.;z=e6-(e+LT[j]+(u-u*u/2+u*u*u/3)*IL)+v/16;H+=[a*z];y=z if z<y else y;g+=a-h;f+=a
		else:c+=a
	d=1+2.3e-16*B(A);H+=[c*d*w];k=(f+c)*d;NEG[0]=X(NEG[0],y-2e-11);WG[0][i]+=N(H);WG[1][i]+=55.*k;WG[2][i]+=k;WG[3][i]+=g*d
def tk():
	X0,O,Y0=iu,Kt,at['delta'];Q=[1-qB[j]for j in A];bh=2*O/3;D={a:[E('d',mp(a0,at['M'][a][i],oR(1-Y0)))for i in A]for a in J};P={a:[E('d',mp(a0,at['Y'][a][i],oR(1-Y0)))for i in A]for a in J};T=pb(D);del at['M'],at['Y'];RX=0
	def bl(M,g,j,a,f=False):
		for i in j:
			E,C,(c,d),b=bw[g,i],dh[g,i],M[g][i],D[g][i]
			if not f:
				for r in V(1<<g):
					if E[r]>0:d[r]+=b[r]*a[C[r]]
					else:c[r]+=b[r]*a[C[r]]
			else:
				e=P[g][i]
				for r in V(1<<g):
					v=b[r]*a[C[r]]+e[r]*bh
					if E[r]>0:d[r]+=v
					else:c[r]+=v
	def bv(L,a):
		if B(a)==1:return a[0]
		c=_d(lambda:t)
		for i in A:
			for s in U:
				b=[.0]*(1<<L)
				for v in a:
					for r,z in zp(v[i][s][0],v[i][s][1]):b[r]+=z
				c[i][s]=eX(b,t,0,X0,L,L>=4)
		return c
	def bi(n,m,g,b=False,w=20):
		assert g<=17 and w<=21;h,j=zB(V(7,g+1)),zU(V(7,g+1));M=gr(V(1,g+1));c=[.0]*3
		for a in m:bl(M,a,A,bx if b else Q,not b)
		for a,u,f,z in n:
			if a<=g and qN(z):
				if u is T[a]:bl(M,a,A,z)
				else:
					for d,i,s,_,v in u:
						p=M[a][i][s]
						for r,y in zp(v[0],v[1]):p[r]+=y*z[d]
			for l,o in dI(f):
				if a+l>w:continue
				q=nb(u,o,a,l,g,M,f=0,p=h,bI=j,pL=True)
				for i in A:c[i]+=q[i]
				if l>6:cL(o)
		e={}
		for L in V(g,0,-1):
			k=[[eX(M[L][i][s],h[L][i][s]if L>=7 else t,j[L][i][s]if L>=7 else 0,X0,L,L>=4)for s in U]for i in A]
			if qN(t[0]for r in k for t in r):e[L]=k
			del M[L]
		return e,c
	def be(F,a):
		e={};b=[.0]*3
		for g,(q,c)in en(F):
			if g<a:continue
			for i in A:b[i]+=c[i]
			for l,h in dI(q):sD(e,l,[]).append(h)
		return{l:bv(l,h)for l,h in dI(e)},b
	bx=[1.]*3
	def bn(c,b):
		F=[({},[.0]*3)]
		for g in V(1,c+1):F+=[bi(((a,T[a],*F[g-a])for a in V(1,g)),[g],g,b)]
		return F
	K0,B0=14,7;assert K0<=14 and B0<=14;F=bn(K0,False);R,W=be(F,1)
	def bz():
		for a in J:
			k=K0+1-a
			if k<=1:yield a,T[a],R,W;continue
			b,Q=be([({l:t for l,t in dI(q)if l<k},c)for q,c in F],k);b.update((l,t)for l,t in dI(R)if l>=k);yield a,T[a],b,Q
	yy,cc=bi(bz(),V(K0+1,16),17,w=21 if H else 19);del F;F,v=be(bn(B0,True),1);qq={}
	for a,k in dI(F):
		v=hs()
		for i in A:
			for s in U:
				for r,bA in zp(k[i][s][0],k[i][s][1]):d=dh[a,i][r];bp=v[d][i][s];bp[0].append(r);bp[1].append(bA)
		qq[a]=ej(v,a)
	xz=bi(((a,v,yy,cc)for a,v in dI(qq)),[],16,w=20 if H else 19);del qq,T,F;R,W=be([(R,W),(yy,cc),xz],0);del xz,yy;F=t
	if H:
		bB=Y(qB[i]-N(N(r[i][p][1])for r in dV(R)for p in U)for i in A);assert bB<5.9e-6;RX=[[(0,0,0,Q[i]*(1.-e8),i)]for i in A]
		for L in V(1,12):
			for i in A:
				for p in U:bq=R[L][i][p];RX[i]+=((L,1-p,r,m*(1.-e8),dh[L,i][r])for r,m in zp(bq[0],bq[1]))
	del F;gC();J_={a:[E('d',[1.5*Q[i]*A+O*a for A,a in zp(D[a][i],P[a][i])])for i in A]for a in J};S=pb(J_)
	if not H:D=P=J_=t
	br=[.0]*3;cs=[2/(3*qH[i])*(1-e4)for i in A];bk,j,k={},{},[.0]*3;TQ[:]=[1.05e-13]*25 if not H else[7.32421875e-19]*25
	def bs(L,I,ad,uv,i,p,rf=rf,LT=LT,IL=IL,e6=e6,v=X,ab=I,X=NEG,it=it):
		e=cs[i];b=1e-16/e;_=X[0]
		if ad:_fd(I,ad,L,uv)
		if H and L>=15:bk[L,i,p]=E('d',I)
		if L>=15:
			q=N(I);ak,al,Y_,C,a_=ds(L,i,1 if p else-1);aB=fn(L);O=F=G=z=g=aN=.0;o=0;U,J,Ki,M=S6[i],400-aB,K64[i]/64.,1<<C;lr,rt=V(M),oR(b);W=[[U[v+J]*(1.-1e-11)for v in al[c]]for c in A];mN=[v(W[c])for c in A];aP={n:e/(iP(n)[0]*(1.-1e-11))for n in set(ak)};Th={};SX=[(v-400)*.0625 for v in V(661)]
			for P in V(1<<L-C):
				Y0=P<<C;d=I[Y0:Y0+M];md=Y(d)
				if md<b:continue
				n,Z=ak[P],Y_[P];N_=al[Z];ag=v(d)>=b;D=aP[n]
				if md*D>mN[Z]:
					if L>=17:
						if(th:=gD(Th,(n,Z)))is t:th=Th[n,Z]=[v/D*(1.-1e-13)for v in W[Z]]
						h=[*oC(lr,mp(oL,th,d))]
					else:h=[*oC(lr,mp(oL,W[Z],mp(a0,oR(D),d)))]
				else:h=()
				r=0
				if h:
					if L>=18:
						a,s,t_,u=[],[],[],[];NJ=n+J
						for l in h:
							w=d[l]
							if not ag and w<b:continue
							f=w*e;xJ=NJ+N_[l];y=U[xJ]
							if f>y:a+=[f];s+=[SX[xJ]];t_+=[y];u+=[w];d[l]=.0
						if a:r=B(a);assert v(a)>=2.**-100 and Y(a)<2.;h3=[*mp(_c,mV(E('d',a)).cast('B').cast('I')[1::2],oR(14))];m=N(a);o+=r;z+=N(u);O+=m;G+=m-N(t_);g+=oS(a,s)-oS(a,mp(_0.__getitem__,h3))-oS(mp(a0,a,a),mp(_C.__getitem__,h3))+(r+8)*2.3e-16*160.*m
					else:
						for l in h:
							if(w:=d[l])<b:continue
							f=w*e;x=n+N_[l];y=U[x+J]
							if f>y:m_,e_=rf(f);j_=it(m_*k1);Q=m_*k1/j_-1.;K=e6-(e_+LT[j_]+Q*(1.+Q*(-.5+Q*.3333333333333333))*IL)+(x-aB)*.0625;tm=f*K;K-=2e-11;_=K if K<_ else _;g+=tm;aN+=ab(tm);G+=f-y;O+=f;z+=w;o+=1;r+=1;d[l]=.0
				if ag:R=N(d);o+=M-r
				else:kp=[*oC(d,mp(oE,rt,d))];R=N(kp);o+=B(kp)
				z+=R;F+=R*e
			S=2.3e-16*o;T=1.+S;Bt=(O+F)*T;WG[0][i]+=g+aN*S+F*T*Ki;WG[1][i]+=55.*Bt;WG[2][i]+=Bt;WG[3][i]+=G*T;j[i,L]=gD(j,(i,L),.0)+(q*(1+e7)-z*(1.-S))*e;k[i]+=q*e;X[0]=_
		else:c=[i for i,v in en(I)if v>=b];ac=E('d',[I[i]for i in c]);c=E('I',c);bk[L,i,p]=c,ac;q=N(I);j[i,L]=gD(j,(i,L),.0)+(q*(1+e7)-N(ac))*e;k[i]+=q*e
	def bt(Z,a,f):
		for i in f:
			E,C,e,N,b,z=bw[a,i],dh[a,i],Z[a][i],D[a][i],P[a][i],Q[i];c=J_[a][i]if qN(W)else t
			for r in V(1<<a):d=Q[C[r]];e[E[r]>0][r]+=1.5*z*(N[r]*d+bh*b[r])+O*b[r]*d+(c[r]*W[C[r]]if c else.0)
	bC=V(15,18)if H else V(18,20)
	if H:
		C=14;Z,x,G=gr(V(1,C+1)),zB(V(7,C+1)),zU(V(7,C+1))
		for a in J:
			if a<=C:bt(Z,a,A)
			for l,by in dI(R):
				if a+l<=21:
					U0=nb(S[a],by,a,l,C,Z,f=0,p=x,bI=G,pL=True);cL(by)
					for i in A:br[i]+=U0[i]
		for L in V(1,C+1):
			for i in A:
				for p in U:bs(L,Z[L][i][p],x[L][i][p]if L>=7 else t,G[L][i][p]if L>=7 else 0,i,p)
		del Z,x,G
		for sa in dV(S):
			for e in sa:e[4][2].clear()
	T_=[t]+[[_d(lambda:E('I'))for _ in A]for _ in J];U_=[t]+[_d(lambda:E('I'))for _ in J];am=oR(0);aC=oR(1<<62)
	for n in J:
		rn=V(1<<n)
		for i in A:
			M,f=bw[n,i],dh[n,i];ap=[T_[n][i][d][s].append for d in A for s in U];U_[n][i][1]=E('I',oC(rn,mp(oL,am,M)));U_[n][i][0]=E('I',oC(rn,mp(oL,M,am)))
			for r,d_,b_ in zp(rn,f,M):ap[d_*2+(b_>0)](r)
	Uz=[t]+[[[[U_[m][d][s],t,{},.0,t,t]for s in U]for d in A]for m in J]
	for m in V(4,16):
		for d in A:
			M=bw[m,d]
			for s in U:
				if m<7:
					bm=[0]
					for r in U_[m][d][s]:bm[0]|=1<<(r<<7)+62
				else:bm=[fB(_h(*mp(a0,aC,mp(oL,am,M[j:j+128])if s else mp(oL,M[j:j+128],am))),'little')for j in V(0,1<<m,128)]
				Uz[m][d][s][5]=bm,[1.]*(1<<Y(0,m-4)),1.
	bf=T_,Uz;y,ae=mH(16,[0,1,2],bf);F6=_d(lambda:t);_=hs();z=Kp[16]/(3<<16);q=O*Y(.0,K['Rl'][16])/(3<<16);aD=bh*z;ao=O*z;aE=[q*Q[c]for c in A];aF=[ae*Q[c]for c in A]
	for i in A:
		B_,f,ps,g,fa,(m0,m1)=bw[16,i],dh[16,i],p6(i),Q[i],[zD(16),zD(16)],y[i];aG,aH=fa;ar=1.5*g;au=ar*q;aI=[(_[c][i][0][0].append,_[c][i][0][1].append,_[c][i][1][0].append,_[c][i][1][1].append)for c in A]
		for r,c_,b_,af,av,aw in zp(V(1<<16),f,B_,ps,m0,m1):
			sy=b_>0;v0,v1=av*ae,aw*ae;fa[sy][r]+=aD;fa[af][r]+=aE[c_];ax=aF[c_];aG[r]+=av*ax;aH[r]+=aw*ax;aJ,aK,aL,aM=aI[c_];j0=ar*v0+(0.if sy else ao)+(0.if af else au)
			if j0>=1e-17:aJ(r);aK(j0)
			j1=ar*v1+(ao if sy else 0.)+(au if af else 0.)
			if j1>=1e-17:aL(r);aM(j1)
		for s in U:F6[i][s]=eX(fa[s],t,0,1e-17,16,not H)
	J6=ej(_,16);del _
	if not H:y=t
	for L in bC:
		for ci,b in en([[0],[1],[2]]if L>=17 else[A]):
			Z={L:[[[.0]*(1<<L)for _ in U]if c in b else t for c in A]};x,G=zB([L],b),zU([L])
			for a in J:
				if a==L:bt(Z,a,b)
				Sa=S[a]if B(b)==3 else[t for t in S[a]if t[1]in b]
				for l,by in dI(R):
					if a+l<=(21 if H else 20)and a+l>=L>=I(a-l)and(a+l==L or I(a-l)==L or(a+l-L)&1):nb(Sa,by,a,l,cq,Z,f=L,p=x,bI=G)
			if L>=16:
				for a in V(1,5):
					if a+16>=L>=I(a-16)and(a+16==L or I(a-16)==L or(a+16-L)&1):nb(S[a]if B(b)==3 else[t for t in S[a]if t[1]in b],F6,a,16,cq,Z,f=L,p=x,bI=G)
				Ja=J6 if B(b)==3 else[t for t in J6 if t[1]in b]
				for l in V(1,5):
					if l in R and 16+l>=L>=I(16-l)and(16+l==L or I(16-l)==L or(16+l-L)&1):nb(Ja,R[l],16,l,cq,Z,f=L,p=x,bI=G)
				if L>=17:mH(L,b,bf,(Z,x,G),1.5*X(Q)*X(Q)*e3)
				if x is not t:
					for i in b:
						for p in U:_fd(Z[L][i][p],x[L][i][p],L,G[L][i][p])
					x=G=t
				mL,sL=y,ae;z=Kp[L]/(3<<L);q=O*Y(.0,K['Rl'][L])/(3<<L)
				for i in b:
					h=Z[L][i];g=Q[i];g0,g1=h
					if L==16:
						B_,f,ps,(m0,m1)=bw[16,i],dh[16,i],p6(i),mL[i]
						for r in V(1<<16):kc=Q[f[r]];h[B_[r]>0][r]+=O*(g+kc)*z;h[ps[r]][r]+=1.5*g*kc*q;ah=1.5*g*kc*sL;g0[r]+=ah*m0[r];g1[r]+=ah*m1[r]
					else:
						hw=.5*z;W_,X_,Y_,Zs,bD=ds(L,i,1);cz=1<<Zs;kt=Q[(i+L)%3],Q[(i+L+1)%3],Q[(i+L+2)%3];kL=[[kt[(c+qw[a])%3]for a in V(cz)]for c in A];yv=[[O*(g+k)*hw for k in kL[c]]for c in A];sv=[[1.5*g*k*q for k in kL[c]]for c in A];ys=[lS(mp(oA,yv[c],sv[c]))for c in A];n0,n1=[X(X_[c])for c in A],[Y(X_[c])for c in A];Nq=[{}for _ in A]
						for bu in A:
							for c,v in en(X_[bu]):sD(Nq[bu],v,[]).append(c)
						ay={}
						for C_ in V(1<<L-Zs):
							u,yc,w,o=W_[C_],Y_[C_],qw[C_]%3,C_<<Zs;b1=o+cz;y_=yv[w]
							if u>-n0[yc]:d0,d1=y_,ys[w]
							elif u<-n1[yc]:d0,d1=ys[w],y_
							else:
								az=yc,w,u
								if(aA:=gD(ay,az))is t:N_,s_,rm=X_[yc],sv[w],oR(-u);aA=ay[az]=lS(mp(oA,y_,mp(a0,s_,mp(oL,N_,rm)))),lS(mp(oA,y_,mp(a0,s_,mp(oL,rm,N_))))
								d0,d1=aA
								for c in gD(Nq[yc],-u,()):h[nz(L,i,o|c)>0][o|c]+=sv[w][c]
							g0[o:b1]=lS(mp(oA,g0[o:b1],d0));g1[o:b1]=lS(mp(oA,g1[o:b1],d1))
				del mL,h,g0,g1
				if L==16:del m0,m1
			for i in b:
				for p in U:bs(L,Z[L][i][p],x[L][i][p]if x else t,G[L][i][p]if G else 0,i,p)
			del Z,x,G
			for sa in dV(S):
				for e in sa:
					if e[1]in b:e[4][2].clear()
		for an in dV(R):cL(an)
		cL(F6)
		if L==16:
			y=t
			for _i in A:bw.pop((16,_i),0);dh.pop((16,_i),0)
		if L==19:
			bf=t;_w.clear()
			for _k in V(1,5):R.pop(_k,t)
			gC()
	e=DE*2.**-53*1.01;assert e<e9;EP['t']=e;del D,P,J_,S,R,bf,F6,J6,y;gC();return[br[i]*cs[i]for i in A],cs,bk,j,k,RX
def le(i,k=72):
	d,m,a=22*k+1,11*k,K64[i];H=[_f(-a)[1]];e=fn(k+2)-fn(k+1);assert 27-e<0;f=iP(27-e)[1];assert f<.85;C=[[.0]*d for _ in A];C[i][m]=1.
	for L in V(1,k+1):
		Q=1 if(L-1)%2==0 else-1;g=[[.0]*d for _ in A];n,D=m-11*(L-1),m+11*(L-1)+1
		for c in A:
			E=C[c][n:D]
			if not qN(E):continue
			for j in(1,2):M=(c+j)%3;h=g[M];b=n+Q*(ni[M]-ni[c]);h[b:b+B(E)]=mp(oA,h[b:b+B(E)],E)
		C=g;l=-4*fn(L)-a;n,D=m-11*L,m+11*L+1;T=[_f(4*(x-m)+l)[1]for x in V(n,D)];S=[x+y+z for x,y,z in zp(C[0][n:D],C[1][n:D],C[2][n:D])];H+=[oS(mp(oA,S,S[::-1]),T)]
		if L==7:assert N(H)*e2<6e-9
	return(N(H)+_f(64*(k+2)+4*(11*(k+1)-fn(k+1))-a)[1]/(1.-f)*e2)*e2+1e-18
def wg():
	O=iL(iV(f(1,10**16)))[0];D={}
	for L in ZL:
		D[L]=11*L-fn(L);assert-O+D[L]/16.>Y(K64)/64.
		if L<15:
			for i in A:
				for p in U:sC(L,i,p,*kq[L,i,p],e1[i])
	b,a,d,c=[v[:]for v in WG];j=[bg[i]+tq[i]for i in A]
	for(i,L),e in dI(pg):b[i]+=e*(-O+D[L]/16);a[i]+=e*(I(O)+I(D[L])/16);c[i]+=e
	for i in A:P=_f(-K64[i])[0];l=e6-bo(Y(bg[i],P));b[i]+=bg[i]*l;a[i]+=I(bg[i]*l);c[i]+=Y(bg[i]-P,.0)
	if not H:return{'p':(b,a,d,c,tR),'eB':aC(W3,S(a)+S(mp(I,b))+S(d)+S(c)+S(tR)+1e1)+e6,'ET':EP['t']}
	for i in A:b[i]+=ZC[0][i];a[i]+=ZC[1][i];d[i]+=ZC[2][i];c[i]+=ZC[3][i]
	g=cE((11*cq+fn(cq))/16.)+1;assert-400<=-11*cq-fn(cq)and 11*cq<=260 and Y(K64)/64.<50>g;Q=Y(EP['t'],ZC[5]);assert NEG[0]>.01;k=[b[i]+a[i]*e5+g*Q*ZC[2][i]+1e-13 for i in A];h=[1-j[i]*(1-Q-e4)+e5 for i in A];assert qA(0<v<6e-6 for v in h);F=[SP[2][i]+c[i]*e2+e7 for i in A];assert rs>20 and Y(F)<1+6e-6;m=[1+k[i]+K64[i]/64.*h[i]+ir[i]+bo(F[i])+e6+e5 for i in A];assert qA(v>0 for v in m);return{'h':.5*(S(qH[i]*m[i]for i in A)-rs/16)+e5,'eh':aC(W3,S(a)+S(I(v)for v in m)+1e1)+e6,'Q':Q}
def eC(O,G,W,F):
	def q(a,b):
		n,s,x=a;m,t,y=b
		if not m:return a
		if not n:return b
		if s^n-1&1^t:return n+m,s,x<<m|y
		v=(x^ft[m][y])&(1<<X(n,m))-1
		if v:k=bL(v&-v)-1;return n+m-2*k-1,s,(x>>k^1)<<m-k-1|y&(1<<m-k-1)-1
		if n==m:return bG
		return(n-m,s,x>>m)if n>m else(m-n,t^n&1,y&(1<<m-n)-1)
	bG=0,0,0;g=[];T=[]
	for i in A:
		K0=K64[i]/64;z=[[[X(K0,-bo(W[i]))if W[i]else K0]]]
		for L in V(1,15):
			bH=[]
			for p in(1,0):
				U_,bZ,Y_,C,J=ds(L,i,1 if p else-1);Z=[K0-(U_[r>>C]+bZ[Y_[r>>C]][r&J])/16 for r in V(1<<L)]
				for r,v in zp(*G[L,i,p]):Z[r]=X(Z[r],-bo(v*F[i]))
				bH+=[Z]
			z+=[bH]
		g+=[z]
	Q=K['B_lo'];H=qB;z={};bI=at.pop('M0')
	for a in V(1,11):
		for i in A:
			for r,p in en(bI[a][i]):
				c=dh[a,i][r];u=a,iT(bw[a,i][r]<0),r
				for b in V(1,11+1-a):
					for t,w in en(bI[b][c]):
						n,s,x=q(u,(b,iT(bw[b,c][t]<0),t))
						if 0<n<=8 and s!=(bw[n,i][x]<0):sD(z,(i,(n,s,x),dh[n,i][x]),[]).append(p*w)
	R={k:N(v)for k,v in dI(z)if N(v)>8e-9}
	for i,(n,s,x),j in R:assert(j,(n,s^n&1,ft[n][x]),i)in R
	assert N(dV(R))*1.00000002<1e-5 and X(dV(R))>0 and Y(H)<.335;b2={(d,c,p):ds(d,c,1 if p==0 else-1)for d in V(15,18)for c in A for p in U}
	@ca
	def bJ(c,d,e,w):h,u,j,f,g=b2[d,c,e];J=w>>f;p=K64[c]/64.+(fn(d)-h[J]-u[j[J]][w&g])/16;q=G[d,c,1-e][w];return X(p,-bo(q*F[c]))if q else p
	assert Y(K64)<38*64 and Y(qH)<1-Y(H);cQ=S(Q[i]**2*Y(.0,Q[(i+1)%3]-H[(i+2)%3],Q[(i+2)%3]-H[(i+1)%3])**2/(4*qH[i]*_L)*e3 for i in A);assert X(Q)>.332658 and Y(H)<.334389 and X(qL)>.449 and.22<2*Kt/9<.23 and Y(W)*(1+e9)<2.411e-7 and Kt>1.024 and Kp[1]>.648 and Y(qH)<.452 and Y(Kh-Kt,*[H[i]-Q[i]for i in A],*[qH[i]-qL[i]for i in A])<9e-10 and Y(N(p for k,p in dI(R)if k[0]==i)for i in A)*1.0000001<7.09e-6 and Y(ZC[2])<8.1e-6 and oS(W,qL)>1.49216048e-7 and X((Q[i]*Q[j]+Kt/9)/qH[i]for i in A for j in A if j!=i)>.49935 and Y((H[i]*H[j]+Kh/9)/qL[i]for i in A for j in A if j!=i)<.50065;DD=[];ZZ=[];T+=[[N(dV(R)),Y(N(p for k,p in dI(R)if k[0]==i)for i in A),Y(W),oS(W,qL)]]
	for i in A:
		bK={(m,s,r):v for m,s,r,v,c in O[i]};wt=N(dV(bK));u=[];bE=.0;h=[]
		for m in V(1,13):
			for p in U:
				w,f=G[m,i,p];bE+=N(f)*F[i]
				if m<12:
					for r,z in zp(w,f):a=m,1-p,r;v=gD(bK,a,.0);E=v/H[i];ad=Y(.0,(qL[i]*z*F[i]*(1.-e8)-(1-Q[i])*v)*4.5/Kh);u+=[(Y(E,ad),a,E,ad)];h+=[(m,r,z*F[i],E,ad,1-p)]
		M=[(Y(-.79,X(.79,(e-f)/p)),p,e,f,n,r,g)for n,r,p,e,f,g in h if p>=e9];m0=N(x*p for x,p,*_ in M)/N(a[1]for a in M);_=[(x-m0,p,e,f,n,r,g)for x,p,e,f,n,r,g in M];DD+=[{(a[4],a[5],a[6]):a[0]for a in _}];ZZ+=[h];assert Y(I(a[0])for a in _)<.8 and Y(I(a[0])for a in _ if a[4]==1)<.062 and I(N(a[0]*a[1]for a in _))<e5 and N(x*x*p*(.5+.04*I(x))for x,p,*_ in _)<.999*(2261,1208,1759)[i]*1e-6-e8 and Y(N(a[3+k]for a in h if a[0]==1)for k in U)<.481
		for k in U:
			assert I((1-2*k)*N(a[0]*a[2+k]for a in _)*1e6-(2417,2357,1237,1209,1783,1740)[2*i+k])<(3.5,3.78)[k]and N(a[0]**2*a[2+k]for a in _)*1e6+26.01<(4467,2448,3529)[i]
			for x in U:j=(i+1+x)%3;bM=[a[3+k]for a in h if a[:2]==(1,x)];assert B(bM)==2 and N(bM)+.000042<((2329,2479),(2202,2424),(2314,2287),(2211,2165),(2477,2296),(2425,2160))[2*i+k][j-(j>i)]*1e-4
		u.sort(reverse=True);p1=N(t[2]for t in u);p2=N(t[3]for t in u);g0=g1=g2=g3=.0;k=0
		for x,(m,s,r),e,bN in u:
			if x<1e-7:break
			P=g[dh[m,i][r]];a=m,s^m&1,ft[m][r];w=P[m][a[1]][a[2]]+27.79-e8
			for f,b,bO,bP in u:
				if x*f<1e-7:break
				l,t,v=b
				if l+m>11:continue
				d,j,z=q(a,b)
				if d:o=X(40.,Y(.0,w+g[i][l][t][v]-P[d][j][z]));g0+=e*bO*o;g1+=e*bP*o;g2+=bN*bO*o;g3+=bN*bP*o;k+=1
		assert wt>.9997605 and bE>.999625 and X(p1,p2)>.9992605 and Y(p1,p2)<1.00099 and k<200000 and X(g0,g1,g2,g3)>28.17125;T+=[[wt,bE,p1,p2,g0,g1,g2,g3,k]];g[i][0][0][0]-=23.428369
	for c in A:
		for k in U:assert(t:=Y(N((f if k else e)*I(DD[dh[m,c][r]].get((m,ft[m][r],g^m&1),0))for m,r,p,e,f,g in ZZ[c]),N((f if k else e)*I(DD[c].get((m,r,g),0))for m,r,p,e,f,g in ZZ[c])))<.05468;T+=[[t]]
	bQ=[fn(k)/16 for k in V(39)];ac=[]
	for a in O:a.sort(key=lambda y:-y[3]);d=[N(v for m,_,_,v,_ in a if m==k)for k in V(12)];ac+=[lS(en(d))+[(15,Y(.0,1+e5-N(d)))]]
	b3=[[[r for r in a if r[0]<=q]for q in V(12)]for a in O];bR=.0
	for(i,x,j),bS in dI(R):
		assert 1<=x[0]<=8;n,s,r=x;b4=n,1-s,r;bT=X(17-n,11);U_,B_,Y0,C,J=ds(n,i,1 if s==0 else-1);bU=40+(U_[r>>C]+B_[Y0[r>>C]][r&J])/8;bV=1.6e-7*X(6.,Y(.48,y.sqrt(4e-7/bS)));bF=[];b5=bF.append
		for m,b,k,v,c in O[i]:
			if v<bV:break
			if m>bT:continue
			bW=(m,b^m&1,ft[m][k])if m else bG;b6=q(bW,x);b7=q(bW,b4);P=g[c];b8=bV/v
			for l,t,f,z,b9 in b3[j][bT-m]:
				if z<b8:break
				bX=l,t,f;d,e,w=q(b6,bX);D,E,X_=q(b7,bX);b5(v*z*(bU+bQ[n+m+l]+(P[d][e][w]if d<15 else bJ(c,d,e,w))-(P[D][E][X_]if D<15 else bJ(c,D,E,X_))-e9))
		bY=N(bF)-bU-N(p*q*bQ[n+d+e]for d,p in ac[i]for e,q in ac[j])-4*(ir[i]+ir[j])-.0033-1e-6;assert 0<bY<100 and B(bF)<500000;bR+=bY*bS
	return cQ,bR*(1.-2e-8)/4-e4,1.848845e-6,T
def run(G):
	a=globals();a.update(G);a['qL']=K['Wl'];a['qH']=K['Wh'];a['qE']=K['ex'];a['qB']=K['B_hi'];a['FT']=[(15,9),(16,13),(17,3),(18,6),(20,4),(22,1)];a['K64']=[2423,2420,2422];a['ir']=SP[1]if H else je();a['iu']=2.**-(53 if H else 38);a['cq']=i['lm'];a['fn']=lambda L:S(c*Y(L-q,0)for q,c in FT);a['S6']=[[_f(4*v-K64[i])[0]for v in V(-400,261)]for i in A];a['rf']=y.frexp;a['WG']=[[.0]*3 for _ in V(4)];a['zB']=lambda e,k=[0,1,2]:{L:[[[0]*(1<<L-7)for _ in U]if c in k else t for c in A]for L in e};a['zU']=lambda e:{L:[[0,0]for _ in A]for L in e};a['cL']=lambda c:[[t[2].clear()for t in r if t[2]]for r in c];a['ZL']=V(1,19)if H else V(18,20);a['NEG']=[9e9];a['bg'],a['e1'],a['kq'],a['pg'],a['tq'],l=tk();G.pop('bw',0);G.pop('ft',0);a['ZC']=i['zc'];a['tR']=tq[:]
	if H:a['tq']=[tq[i]+ZC[4][i]for i in A]
	n=wg();o=eC(l,kq,bg,e1)if H else 0;assert PH in('entropy','geometry');d=K['Gl'];B=f(i['gn'],i['gd']);C=f(i['cn'],i['cd']);assert K['ab']-qE['nu']>f(1,10**10)and at['delta']<4.3e-9 and f(d)>f(3877189,10**6)and 9*C*C*B<1;T=10**12;p=lambda x:iT(f(x)*T);R={'phase':PH,'all_passed':True,'c':sR(C),'gamma':sR(B),'G_e12':p(d)}
	if H:h,b,j,D=o;g=f(n['eh']).limit_denominator(T)+f(1,10**18);assert f(n['eh'])<g;s=f(n['h'])+g-f(h)-f(b)-f(j)-f(5195561,10**13);assert g<1e-7 and s<B*f(d);R.update(cQ_e12=iT(h*T),macro_e12=iT(b*T),empty_e12=iT(j*T),predict_e12=519556,net_e12=iT(-(-s*T//1)),epsh_e12=iT(-(-g*T//1)),gmarg_e12=p(B*f(d)-s),diag=D)
	else:M,m=bb['mg'],i['fl'];assert bb['rs']<e5 and bb['es']>f(2,10**7)and bb['em']>f(6,10**7)and qA(M[k]>v for k,v in dI(m))and qA(M[k]>0 for k in'q1 pU spa0 pmax prow chi_a2 chi_a ds1 ds2 cup z_h7 rbez CD3 pm_CD u_min pcoef tau_min epar s0 hgeom'.split())and rs>=SP[0]and qA(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in A);P,e=n['p'],n['eB'];assert n['ET']<=ZC[5]and qA(P[k][i]+e<=ZC[k][i]for k in V(4)for i in A)and qA(P[4][i]-e>=ZC[4][i]for i in A);R.update(pole_e12=p(M['pmin']),piv_e12=p(M['mpiv']),long_e12=p(M['plong']),qf_e12=p(M['Qf']),pdet_e12=p(M['pdet']))
	pr(json.dumps(R,sort_keys=True))