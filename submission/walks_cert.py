mp=map
def je(y=23):
	Ph,Bl,Wl=K['ph'],K['B_lo'],K['Wl'];st=[()]
	for j in V(4):st+=[t+(v,)for t in st if ln(t)==j for v in V(4)if not t or(t[-1]^v)&2]
	G=ln(st);P=3*G;fl=[ln(t)for t in st];sI={t:i for i,t in en(st)}
	def dA(d,k,v):d[k]=d.get(k,.0)+v
	@cache
	def psh(u,E,n,a,b):
		A=list(st[u])
		for k in V(n):
			s=(E^k)&1;C=((a>>(3-k)if k<4 else b>>(n-1-k))&1)+1
			if A and A[-1]//2==s:
				if(D:=(A.pop()%2+1+C)%3):A+=[s*2+D-1]
			else:A+=[s*2+C-1]
		B=A[-4:];return ln(A)-ln(B),sI[tuple(B)]
	p4=[[(lambda c,s:c+fl[s])(*psh(u,x>>4,4,x&15,x&15))for x in V(32)]for u in V(G)];e4=[[psh(0,s,4,k,k)[1]for k in aD]for s in U];Xs,Ys=[{}for _ in V3],[{}for _ in V3];Xl,Yl=[[t]*45 for _ in V3],[[t]*45 for _ in V3]
	def gl(a,i,L):
		if a[i][L]is t:a[i][L]=[.0]*1536
		return a[i][L]
	jd=1.+at['delta']
	for ye,sd,ld in((at['M0'],Xs,Xl),(at['Y'],Ys,Yl)):
		for a in J:
			sh=a-4
			for i in V3:
				I,C,D=ye[a][i],bw[a,i],dh[a,i]
				if a<8:
					g_=sd[i]
					for r,B in en(I):
						if B:dA(g_,(D[r],C[r]>0,a,(r<<(15-a))>>11,r&15),B*jd)
				else:
					a_=gl(ld,i,a)
					for r,B in en(I):
						if B:a_[(((C[r]>0)<<4)|(r>>sh))*48+(D[r]<<4)+(r&15)]+=B*jd
	F,oY=[{}for _ in V3],[{}for _ in V3];aA=Ph[16]/(3<<16)*e2
	for i in V3:
		B,D,a_=bw[16,i],dh[16,i],gl(Yl,i,16)
		for r in V(1<<16):a_[(((B[r]>0)<<4)|(r>>12))*48+(D[r]<<4)+(r&15)]+=aA
	T=[1,0,0]
	for _ in V(8):T=[T[0]+T[2],T[1]+T[0],T[2]+T[1]]
	for L in V(17,29):
		T=[T[0]+T[2],T[1]+T[0],T[2]+T[1]];wu=Ph[L]/(6<<L)*e2
		for i in V3:
			a_=gl(Yl,i,L)
			for Q in aD:
				for lk in aD:
					for c in V3:z=(((i+L+qw[Q]+qw[lk]+c)%3)<<4)+lk;mv=wu*T[c];a_[Q*48+z]+=mv;a_[(16+Q)*48+z]+=mv
	def p4f(g):
		R={}
		for d in V3:
			for b in aD:
				c,e,a=d,0,g
				for k in V(4):f=(c+1+((b>>(3-k))&1))%3;e+=a*(ni[f]-ni[c]);c=f;a=-a
				R[d,b]=c,e
		return R
	pp,pn=p4f(1),p4f(-1);aI=[[[{0:1}if a==b else{}for b in V3]for a in V3]]
	for m in V(1,19):
		aO=1 if m&1 else-1;pv=aI[-1];cu=[[{}for _ in V3]for _ in V3]
		for c0 in V3:
			for c1 in V3:
				for sc,ct in pv[c0][c1].items():
					for ic in(1,2):Y_=(c1+ic)%3;d_=cu[c0][Y_];s2=sc+aO*(ni[Y_]-ni[c1]);d_[s2]=d_.get(s2,0)+ct
		aI+=[cu]
	an=b(Ka)-chi;pool=[.0]*27
	for n in V(1,60):
		for m in V(1,61-n):
			if Y(n,m)<=16:continue
			N=n+m;w=an*Ph[n]*Ph[m];a=X(n,m)
			for L,p in[(N,.5),(ab(n-m),2.**(-1-a))]+[(N-2*k-1,2.**(-2-k))for k in V(a)]:
				if 16<=L<=26:pool[L]+=w*p
				else:
					for i in V3:dA(F[i],L,Kh*w*p/3*e2)
	for L in V(16,27):
		if(mt:=Kh*(Y(.0,K['Rh'][L])+pool[L])/3.*e2)<=0:continue
		wu=mt/(1<<L);ml=L-8;pe=pp if ml%2==0 else pn;Cdf=[[list(AC(A.get(k,0)for k in V(-198,199)))for A in I]for I in aI[ml]]
		for i in V3:
			a_=gl(Xl,i,L);tc=0
			for Q in aD:
				c4,s4=pp[i,Q]
				for c in V3:
					mi=Cdf[c4][c]
					for lk in aD:
						aj,se=pe[c,lk];q=198-s4-se;cn=mi[q-1];cp=mi[-1]-mi[q];tc+=mi[q]-cn;z=(aj<<4)+lk
						if cp:a_[(16+Q)*48+z]+=cp*wu
						if cn:a_[Q*48+z]+=cn*wu
			if tc:dA(F[i],L,tc*wu)
	del aI,pp,pn;T={};ex=[1<<(16*k)for k in V(48)]
	for n in g:
		h=X(6,n)
		for d in V3:
			a=[[0]*(1<<h)for _ in U];D=dh[n,d]
			for x,Z in en(bw[n,d]):a[Z>0][x>>(n-h)]+=ex[(D[x]<<4)+(x&15)]
			for s in U:
				m=a[s]
				for k in V(h,-1,-1):T[n,d,s,k]=m;m=[*mp(oA,m[::2],m[1::2])]
	un=_st.Struct('<48H').unpack;pa=_st.Struct('<'+'H94x'*48).pack;ua=_st.Struct('<2304H').unpack
	def get(x):return un(x.to_bytes(96,'little'))
	@cache
	def spr(x,w,z):
		a=get(x)
		if not w:return int.from_bytes(pa(*a),'little')
		return S(v<<(768*((r&48)+(r&((16>>w)-1))+(z<<(4-w))))for r,v in en(a)if v)
	xy=[divmod(k,48)for k in V(2304)];ra=[(k>>4,ft[4][k&15]*48)for k in V(48)]
	for n in g:
		for m in V(Y(n,16-n),17):
			W=Kh*an*Ph[n]*Ph[m]/(3*(1+(n==m)))*e2;N=n+m
			if N>24:
				for i in V3:dA(F[i],N,2*W)
				continue
			W/=1<<N
			for s in U:
				for Z in V(-1,X(n,3)+1):
					if Z<0 and n>=3:
						L=N-6-(n>3)
						for d in V3:
							for x,z in zp(T[n,d,s,3],T[m,d,1-s,3]):
								if x and z:
									p,q=get(x),get(z)
									for a,r in((p,S(q)),(q,S(p))):
										for i in V3:dA(F[i],L,W*S(a[16*i:16*i+16])*r)
						continue
					u=n if Z<0 else Z;w=Y(0,4+u-n);v=Y(0,w-(Z>0));L=N-2*u+(Z>0);E=s^(n&1)^(Z<0);A=0
					for d in V3:
						p=T[n,d,s,u]
						for yr,r in en(T[m,d,s^(Z!=0),u+v]):
							if not r:continue
							x=(yr>>v)^(Z>0)
							if a:=p[x]:A+=spr(a,w,ft[w][(yr&((1<<v)-1))+(((x&1)<<v)if Z>0 and w else 0)])*r
					l=[gl(Xl,i,L)for i in V3];o=768*E;f=768*(E^(L&1))
					for k,a in en(ua(A.to_bytes(4608,'little'))):
						if a:x,yr=xy[k];i,j=ra[x];d,r=ra[yr];a*=W;l[i][o+j+yr]+=a;l[d][f+r+x]+=a
	spr.cache_clear();del T
	for i in V3:
		for N in V(27,61):
			dA(F[i],N,Kh*Y(K['Rh'][N],.0)/3)
			if N>28:dA(oY[i],N,Ph[N]/3)
	q=Fr(9,25);assert K['ex']['r']<q and Kh<2 and K['ex']['ch']+K['ex']['z']/(1-K['ex']['be'])**2<1 and all(Fr(Ph[n])<2*q**n for n in V(1,11))
	for i in V3:dA(F[i],70,2.**-80);dA(oY[i],70,2.**-80)
	Zh=[[[.0]*45 for _ in V(G)]for _ in V3];L0=[[]for _ in V3]
	for i in V3:
		sl=[*Ys[i].items()];d0={}
		for u in V(G):
			hu=Zh[i][u]
			for(j,E,L,Q,lk),v in sl:
				e,s_=psh(u,E,L,Q,lk);hu[e+fl[s_]]+=v
				if u==0:dA(d0,(j<<16)+(e<<8)+s_,v)
		for L,ar in en(Yl[i]):
			if ar is t:continue
			L4,L8,ep=L-4,L-8,L&1;aT=[S(ar[k*48:(k+1)*48])for k in V(32)]
			for u in V(G):
				hu,p_=Zh[i][u],p4[u]
				for k,sv in en(aT):
					if sv:hu[p_[k]+L4]+=sv
			p0=p4[0]
			for ix,v in en(ar):
				if v:S_,z=divmod(ix,48);dA(d0,((z>>4)<<16)+((L8+p0[S_])<<8)+e4[(S_>>4)^ep][z&15],v)
		L0[i]=[(l>>16,(l>>8)&255,l&255,v)for l,v in d0 .items()]
	del Ys,Yl;ud=[[t,t]for _ in V(G)]
	def dc_(b,f,c,d,o):
		if all(b[x]==b[c]for x in V(c+1,d)):o.append((f,b[c]))
		else:a=(c+d)>>1;dc_(b,f*2,c,a,o);dc_(b,f*2+1,a,d,o)
	for u in V(G):
		for E in U:o=[];dc_(p4[u][E*16:(E+1)*16],1,0,16,o);ud[u][E]=o
	a1=[sorted({nd for u in V(G)for nd,_ in ud[u][E]})for E in U];ac=[set(s)for s in a1]
	for E in U:
		for nd in V(1,16):
			if nd in ac[E]:ac[E].add(nd*2);ac[E].add(nd*2+1)
	a7=[sorted((x for x in ac[E]if x<16),reverse=True)for E in U];Js=[(1.-Bl[j])*1.000000001 for j in V3];O=2*Kh/3;Pm=[[(Y(1,N),F[i].get(N,.0),oY[i].get(N,.0))for N in sorted(set(F[i])|set(oY[i]))]for i in V3];R0,R1=[[[.0]*P for _ in V(P)]for _ in U];rows=[];mN=0
	for i in V3:
		nl=[[[]for _ in V(32)]for _ in U]
		for L,ar in en(Xl[i]):
			if ar is t:continue
			L8,ep=L-8,L&1
			for E in U:
				sm=e4[E^ep];tr=[t]*32;aq=E*16;ne=ac[E]
				for Q in aD:
					if 16+Q in ne:tr[16+Q]=ar[(aq+Q)*48:(aq+Q+1)*48]
				for nd in a7[E]:tr[nd]=[*mp(oA,tr[nd*2],tr[nd*2+1])]
				for nd in a1[E]:
					if any(t_:=tr[nd]):
						d_=nl[E][nd]
						for z,v in en(t_):
							if v:d_.append((((z>>4)<<16)+(L8<<8)+sm[z&15],v))
		Xl[i]=t;sl=[*Xs[i].items()];Xs[i]=t
		for u in V(G):
			h=i*G+u;d={};dg=d.get
			for E in U:
				for nd,pv in ud[u][E]:
					aE=pv<<8
					for kb,v in nl[E][nd]:k_=kb+aE;d[k_]=dg(k_,.0)+v
			for(j,E,L,Q,lk),v in sl:e,s_=psh(u,E,L,Q,lk);k_=(j<<16)+(e<<8)+s_;d[k_]=dg(k_,.0)+v
			mN=Y(mN,ln(d)+ln(Pm[i])+45);A=[{}for _ in V(44)]
			for l,v in d.items():
				k=(l>>16)*G+(l&255);e=(l>>8)&255;R0[h][k]+=v
				if not e:R1[h][k]+=v
				else:dA(A[e],k,v)
			rows+=[[(e,S(t.values()),oI(*t,0),[*t.values(),.0])for e,t in en(A)if t]]
			for N,M,_ in Pm[i]:
				for j in V3:R0[h][j*G]+=M
	del Xl,Xs,ud;assert(mN+25008)*2.**-53<1e-11;Gc,Qv,adv,av=[],[],[],[[.0]*y for _ in V3];D=1<<88;up=lambda x:math.ceil(D*(x*1.000000001001+1.001e-14))
	for H in V(y):
		if H<2:R=R1 if H else R0;T=[[*mp(up,row)]for row in R];w=D-Y(mp(S,T));assert w>D//2
		stop=[Js[i]*Y(0,l-H)for i in V3 for l in fl];Sr=[]
		for h in V(P):
			i,u=divmod(h,G);v=oS(R[h],stop);v+=O*S(a*(l-H)for l,a in en(Zh[i][u])if l>H)
			for N,M,Y_ in Pm[i]:
				a=N+fl[u];v+=(M+O*Y_)*Y(0,a-H)
				if H:v+=M*Qv[Y(0,H-a)]
			for e,m,k,r in rows[h]:
				v+=m*Y(0,e-H)
				if H:v+=oS(r,k(adv[Y(0,H-e)]))
			Sr+=[v]
		p=Sr
		for _ in V(18 if H==0 else 6):p=[v+oS(row,p)for v,row in zp(Sr,R)]
		q=[math.ceil(v*D)for v in p];r=Y((up(s)-v)*D+oS(row,q)for s,v,row in zp(Sr,q,T));z=Y(0,-(-r//w));GH=[(v+z)/D*(1+1e-9)+e7 for v in q];Gc+=[GH];Qv+=[Y(GH[::G])];adv+=[[*mp(oA,stop,GH)]]
		if all(q!=H for q,c in FT):continue
		for i in V3:bj=S(v*(Y(0,e-H)+Js[j]*Y(0,fl[w]-Y(0,H-e))+Gc[Y(0,H-e)][j*G+w])for j,e,w,v in L0[i])+S(w*(Y(0,N-H)+Qv[Y(0,H-N)])for N,_,w in Pm[i]);av[i][H]=(((1-Bl[i])*1.000000001*GH[i*G]+O*(bj*(1+1e-9)+e7))/Wl[i])*(1+1e-9)+1e-14
	return[S(c*av[i][q]for q,c in FT)/16.+3e-14 for i in V3]
def pb(x):
	l=globals();c,V,f,h,m,e,g=[l[k]for k in'V3 V iu ej hs bw dh'.split()];A={}
	for a,B in x.items():
		C=m()
		for i in c:
			E,F,b=e[a,i],g[a,i],B[i];j=[((C[d][i][0][0].append,C[d][i][0][1].append),(C[d][i][1][0].append,C[d][i][1][1].append))for d in c]
			for r in V(1<<a):
				if(v:=b[r])>=f:x,y=j[F[r]][E[r]>0];x(r);y(v)
		A[a]=h(C,a)
	return A
_x={}
def p6(i):
	if(o:=_x.get(i))is not t:return o
	d,e,f,a,_=ds(16,i,1);o=bytearray(1<<16);l=[X(x)for x in e];m=[Y(x)for x in e];j=b'\x01'*(1<<a)
	for C in V(1<<(16-a)):
		k=f[C];g=d[C];c=C<<a
		if g+l[k]>0:o[c:c+(1<<a)]=j
		elif g+m[k]>=0:
			h=e[k]
			for b in V(1<<a):
				if(s:=g+h[b])>0 or(s==0 and nz(16,i,c|b)>0):o[c|b]=1
	_x[i]=o;return o
_w={}
def mH(L,r,y,Z=None,x=1.):
	o,e=y;p=3*K['tm']*(b(Ka)-chi);j=b(Ka-Fr(str(chi)));a=1.
	if Z:q,f,g=Z
	else:q={L:[[zD(L)if c in r else t for _ in U]for c in V3]};f=zB([L],r);g=zU([L])
	if not _w:
		for k in J:
			for l in V3:_w[k,l]=[(u,l,d,0 if(d if k&1 else 1-d)else 1,[o[k][l][u][d],t,{},t,0.])for u in V3 for d in U if o[k][l][u][d]]
	for m in J:
		for n in J:
			N=n+m
			if N<L or N>19 or(L!=N and(N-L)%2==0):continue
			v=Kt*Kp[n]*Kp[m]*j/(3<<N)*e3;h=v*x if Z else Pm[n]/(3<<n)*p*Pm[m]/(3<<m);a=X(a,v/h);w=[]
			for i in r:
				for v in _w[n,i]:v[4][3]=t;v[4][4]=h;w+=[v]
			nb(w,e[m],n,m,19,q,apr=False,av=True,tL=L,czb=f,cub=g)
	if Z:return
	for i in r:
		for s in U:_fd(q[L][i][s],f[L][i][s],L,g[L][i][s])
	return q[L],a*(1.-DEPTH*2.**-53*1.01-e4)
def eX(I,b,c,X,L,a):
	if b:_fd(I,b,L,c)
	A=[i for i,v in en(I)if v>=X];B=[I[i]for i in A];q=_fq(A,B,L)if a and A else t;return[E('I',A),E('d',B),{},(q[2]if q else(Y(B)if B else.0)),t,q]
def sC(L,i,p,A,B,x):
	l,n,o,q,s=ds(L,i,1 if p else-1);E,S,w=fn(L),S6[i],K64[i]/64.;H=[];f=c=g=.0;J=-1;M=0;D=t;y=9e9
	for r,b in zp(A,B):
		a=b*x;C=r>>q
		if C!=J:J=C;M=l[C];D=n[o[C]]
		v=M+D[r&s]-E;h=S[v+400]
		if a>h:m,e=rf(a);j=int(m*1024);u=m*1024/j-1.;z=e6-(e+LT[j]+(u-u*u/2+u*u*u/3)*IL)+v/16;H+=[a*z];y=z if z<y else y;g+=a-h;f+=a
		else:c+=a
	d=1+2.3e-16*ln(A);H+=[c*d*w];k=(f+c)*d;NEG[0]=X(NEG[0],y-2e-11);WG[0][i]+=N(H);WG[1][i]+=55.*k;WG[2][i]+=k;WG[3][i]+=g*d
def tk():
	X0,O,Y0=iu,Kt,at['delta'];km=[1-K['B_hi'][j]for j in V3];T=2*O/3;D={a:[E('d',mp(a0,at['M'][a][i],oR(1-Y0)))for i in V3]for a in J};P={a:[E('d',mp(a0,at['Y'][a][i],oR(1-Y0)))for i in V3]for a in J};AM=pb(D);del at['M'],at['Y'];RX=0
	def _sd(M,g,j,a,f=False):
		for i in j:
			E,C,(c,d),b=bw[g,i],dh[g,i],M[g][i],D[g][i]
			if not f:
				for r in V(1<<g):
					if E[r]>0:d[r]+=b[r]*a[C[r]]
					else:c[r]+=b[r]*a[C[r]]
			else:
				e=P[g][i]
				for r in V(1<<g):
					v=b[r]*a[C[r]]+e[r]*T
					if E[r]>0:d[r]+=v
					else:c[r]+=v
	def pool(L,a):
		if ln(a)==1:return a[0]
		c=_d(lambda:t)
		for i in V3:
			for s in U:
				b=[.0]*(1<<L)
				for v in a:
					for r,z in zp(v[i][s][0],v[i][s][1]):b[r]+=z
				c[i][s]=eX(b,t,0,X0,L,L>=4)
		return c
	def join(n,m,g,b=False,limit=20):
		assert g<=17 and limit<=21;h,j=zB(V(7,g+1)),zU(V(7,g+1));M=gr(V(1,g+1));c=[.0]*3
		for a in m:_sd(M,a,V3,One if b else km,not b)
		for a,A,f,z in n:
			if a<=g and any(z):
				if A is AM[a]:_sd(M,a,V3,z)
				else:
					for d,i,s,_,v in A:
						p=M[a][i][s]
						for r,y in zp(v[0],v[1]):p[r]+=y*z[d]
			for l,o in f.items():
				if a+l>limit:continue
				q=nb(A,o,a,l,g,M,tL=0,czb=h,cub=j,pL=True)
				for i in V3:c[i]+=q[i]
				if l>6:cL(o)
		e={}
		for L in V(g,0,-1):
			k=[[eX(M[L][i][s],h[L][i][s]if L>=7 else t,j[L][i][s]if L>=7 else 0,X0,L,L>=4)for s in U]for i in V3]
			if any(t[0]for r in k for t in r):e[L]=k
			del M[L]
		return e,c
	def lump(F,a):
		e={};b=[.0]*3
		for g,(q,c)in en(F):
			if g<a:continue
			for i in V3:b[i]+=c[i]
			for l,h in q.items():e.setdefault(l,[]).append(h)
		return{l:pool(l,h)for l,h in e.items()},b
	One=[1.]*3
	def short(c,b):
		F=[({},[.0]*3)]
		for g in V(1,c+1):F+=[join(((a,AM[a],*F[g-a])for a in V(1,g)),[g],g,b)]
		return F
	K0,B0=14,7;assert K0<=14 and B0<=14;F=short(K0,False);R,W=lump(F,1)
	def cross():
		for a in J:
			k=K0+1-a
			if k<=1:yield a,AM[a],R,W;continue
			b,Q=lump([({l:t for l,t in q.items()if l<k},c)for q,c in F],k);b.update((l,t)for l,t in R.items()if l>=k);yield a,AM[a],b,Q
	yy,cc=join(cross(),V(K0+1,16),17,limit=21 if EN else 19);del F;F,v=lump(short(B0,True),1);qq={}
	for a,k in F.items():
		v=hs()
		for i in V3:
			for s in U:
				for r,w in zp(k[i][s][0],k[i][s][1]):d=dh[a,i][r];z=v[d][i][s];z[0].append(r);z[1].append(w)
		qq[a]=ej(v,a)
	xz=join(((a,v,yy,cc)for a,v in qq.items()),[],16,limit=20 if EN else 19);del qq,AM,F;R,W=lump([(R,W),(yy,cc),xz],0);del xz,yy;F=t
	if EN:
		gap=Y(K['B_hi'][i]-N(N(r[i][p][1])for r in R.values()for p in U)for i in V3);assert gap<5.9e-6;RX=[[(0,0,0,km[i]*(1.-1e-8),i)]for i in V3]
		for L in V(1,12):
			for i in V3:
				for p in U:q=R[L][i][p];RX[i].extend((L,1-p,r,m*(1.-1e-8),dh[L,i][r])for r,m in zp(q[0],q[1]))
	del F;gc.collect();J_={a:[E('d',[1.5*km[i]*A+O*qk for A,qk in zp(D[a][i],P[a][i])])for i in V3]for a in J};S=pb(J_)
	if not EN:D=P=J_=t
	h=[.0]*3;cs=[2/(3*K['Wh'][i])*(1-e4)for i in V3];j,bc,k={},{},[.0]*3;TQ[:]=[1.05e-13]*25 if not EN else([1.171875e-17]*25)
	def _zx(L,I,ad,uv,i,p,rf=rf,LT=LT,IL=IL,e6=e6,mn=X,ab=ab,NEG=NEG,it=it):
		e=cs[i];b=1e-16/e;_=NEG[0]
		if ad:_fd(I,ad,L,uv)
		if EN and L>=15:j[L,i,p]=E('d',I)
		if L>=15:
			q=N(I);U,W,Y_,C,a_=ds(L,i,1 if p else-1);D=fn(L);E_=F=G=z=g=X=.0;o=0;H,J,Ki,M=S6[i],400-D,K64[i]/64.,1<<C;lr,rt=V(M),oR(b);N0=[[H[v+J]*(1.-1e-11)for v in W[c]]for c in V3];mN=[mn(N0[c])for c in V3];O={n:e/(iP(n)[0]*(1.-1e-11))for n in set(U)};Th={};SX=[(v-400)*.0625 for v in V(661)]
			for P in V(1<<(L-C)):
				Y0=P<<C;d=I[Y0:Y0+M];md=Y(d)
				if md<b:continue
				n,Z=U[P],Y_[P];N_=W[Z];ag=mn(d)>=b;on=O[n]
				if md*on>mN[Z]:
					if L>=17:
						if(th:=Th.get((n,Z)))is t:th=Th[n,Z]=[v/on*(1.-1e-13)for v in N0[Z]]
						h=[*oC(lr,mp(oL,th,d))]
					else:h=[*oC(lr,mp(oL,N0[Z],mp(a0,oR(on),d)))]
				else:h=()
				r=0
				if h:
					if L>=18:
						a,s,t_,u=[],[],[],[];NJ=n+J
						for l in h:
							w=d[l]
							if not ag and w<b:continue
							f=w*e;xJ=NJ+N_[l];y=H[xJ]
							if f>y:a+=[f];s+=[SX[xJ]];t_+=[y];u+=[w];d[l]=.0
						if a:r=ln(a);assert mn(a)>=2.**-100 and Y(a)<2.;h3=[*mp(_c,memoryview(E('d',a)).cast('B').cast('I')[1::2],oR(14))];m=N(a);o+=r;z+=N(u);E_+=m;G+=m-N(t_);g+=oS(a,s)-oS(a,mp(_C0 .__getitem__,h3))-oS(mp(a0,a,a),mp(_C1 .__getitem__,h3))+(r+8)*2.3e-16*160.*m
					else:
						for l in h:
							if(w:=d[l])<b:continue
							f=w*e;x=n+N_[l];y=H[x+J]
							if f>y:m_,e_=rf(f);j_=it(m_*1024);Q=m_*1024/j_-1.;K=e6-(e_+LT[j_]+Q*(1.+Q*(-.5+Q*.3333333333333333))*IL)+(x-D)*.0625;tm=f*K;K-=2e-11;_=K if K<_ else _;g+=tm;X+=ab(tm);G+=f-y;E_+=f;z+=w;o+=1;r+=1;d[l]=.0
				if ag:R=N(d);o+=M-r
				else:kp=[*oC(d,mp(oE,rt,d))];R=N(kp);o+=ln(kp)
				z+=R;F+=R*e
			S=2.3e-16*o;T=1.+S;Bt=(E_+F)*T;WG[0][i]+=g+X*S+F*T*Ki;WG[1][i]+=55.*Bt;WG[2][i]+=Bt;WG[3][i]+=G*T;bc[i,L]=bc.get((i,L),.0)+(q*(1+e7)-z*(1.-S))*e;k[i]+=q*e;NEG[0]=_
		else:A=[i for i,v in en(I)if v>=b];B=E('d',[I[i]for i in A]);A=E('I',A);j[L,i,p]=A,B;q=N(I);bc[i,L]=bc.get((i,L),.0)+(q*(1+e7)-N(B))*e;k[i]+=q*e
	def _sz(Z,a,f):
		for i in f:
			E,C,e,N,b,z=bw[a,i],dh[a,i],Z[a][i],D[a][i],P[a][i],km[i];c=J_[a][i]if any(W)else t
			for r in V(1<<a):d=km[C[r]];e[E[r]>0][r]+=1.5*z*(N[r]*d+T*b[r])+O*b[r]*d+(c[r]*W[C[r]]if c else.0)
	f=V(15,18)if EN else V(18,20)
	if EN:
		z1=14;Z,x,G=gr(V(1,z1+1)),zB(V(7,z1+1)),zU(V(7,z1+1))
		for a in J:
			if a<=z1:_sz(Z,a,V3)
			for l,by in R.items():
				if a+l<=21:
					U0=nb(S[a],by,a,l,z1,Z,tL=0,czb=x,cub=G,pL=True);cL(by)
					for i in V3:h[i]+=U0[i]
		for L in V(1,z1+1):
			for i in V3:
				for p in U:_zx(L,Z[L][i][p],x[L][i][p]if L>=7 else t,G[L][i][p]if L>=7 else 0,i,p)
		del Z,x,G
		for sa in S.values():
			for t_ in sa:t_[4][2].clear()
	T_=[t]+[[_d(lambda:E('I'))for _ in V3]for _ in J];U_=[t]+[_d(lambda:E('I'))for _ in J];am=oR(0);aC=oR(1<<62)
	for n in J:
		rn=V(1<<n)
		for i in V3:
			B,D_=bw[n,i],dh[n,i];ap=[T_[n][i][d][s].append for d in V3 for s in U];U_[n][i][1]=E('I',oC(rn,mp(oL,am,B)));U_[n][i][0]=E('I',oC(rn,mp(oL,B,am)))
			for r,d_,b_ in zp(rn,D_,B):ap[d_*2+(b_>0)](r)
	Uz=[t]+[[[[U_[m][d][s],t,{},.0,t,t]for s in U]for d in V3]for m in J]
	for m in V(4,16):
		for d in V3:
			B=bw[m,d]
			for s in U:
				if m<7:
					bm=[0]
					for r in U_[m][d][s]:bm[0]|=1<<((r<<7)+62)
				else:bm=[int.from_bytes(_h(*mp(a0,aC,mp(oL,am,B[j:j+128])if s else mp(oL,B[j:j+128],am))),'little')for j in V(0,1<<m,128)]
				Uz[m][d][s][5]=bm,[1.]*(1<<Y(0,m-4)),1.
	u=T_,Uz;y,ae=mH(16,[0,1,2],u);F6=_d(lambda:t);JB=hs();yw=Kp[16]/(3<<16);sw=O*Y(.0,K['Rl'][16])/(3<<16);aD=T*yw;ao=O*yw;aE=[sw*km[c]for c in V3];aF=[ae*km[c]for c in V3]
	for i in V3:
		B_,D_,ps,zi,fa,(m0,m1)=bw[16,i],dh[16,i],p6(i),km[i],[zD(16),zD(16)],y[i];aG,aH=fa;ar=1.5*zi;au=ar*sw;aI=[(JB[c][i][0][0].append,JB[c][i][0][1].append,JB[c][i][1][0].append,JB[c][i][1][1].append)for c in V3]
		for r,c_,b_,af,av,aw in zp(V(1<<16),D_,B_,ps,m0,m1):
			sy=b_>0;v0,v1=av*ae,aw*ae;fa[sy][r]+=aD;fa[af][r]+=aE[c_];ax=aF[c_];aG[r]+=av*ax;aH[r]+=aw*ax;aJ,aK,aL,aM=aI[c_];j0=ar*v0+(0. if sy else ao)+(0. if af else au)
			if j0>=1e-17:aJ(r);aK(j0)
			j1=ar*v1+(ao if sy else 0.)+(au if af else 0.)
			if j1>=1e-17:aL(r);aM(j1)
		for s in U:F6[i][s]=eX(fa[s],t,0,1e-17,16,not EN)
	J6=ej(JB,16);del JB
	if not EN:y=t
	for L in f:
		for ci,ac in en([[0],[1],[2]]if L>=17 else[V3]):
			Z={L:[[[.0]*(1<<L)for _ in U]if c in ac else t for c in V3]};x,G=zB([L],ac),zU([L])
			for a in J:
				if a==L:_sz(Z,a,ac)
				Sa=S[a]if ln(ac)==3 else[t for t in S[a]if t[1]in ac]
				for l,by in R.items():
					if a+l<=(21 if EN else 20)and a+l>=L>=ab(a-l)and(a+l==L or ab(a-l)==L or(a+l-L)&1):nb(Sa,by,a,l,cq,Z,tL=L,czb=x,cub=G)
			if L>=16:
				for a in V(1,5):
					if a+16>=L>=ab(a-16)and(a+16==L or ab(a-16)==L or(a+16-L)&1):nb(S[a]if ln(ac)==3 else[t for t in S[a]if t[1]in ac],F6,a,16,cq,Z,tL=L,czb=x,cub=G)
				Ja=J6 if ln(ac)==3 else[t for t in J6 if t[1]in ac]
				for l in V(1,5):
					if l in R and 16+l>=L>=ab(16-l)and(16+l==L or ab(16-l)==L or(16+l-L)&1):nb(Ja,R[l],16,l,cq,Z,tL=L,czb=x,cub=G)
				if L>=17:mH(L,ac,u,(Z,x,G),1.5*X(km)*X(km)*e3)
				if x is not t:
					for i in ac:
						for p in U:_fd(Z[L][i][p],x[L][i][p],L,G[L][i][p])
					x=G=t
				mL,sL=y,ae;yw=Kp[L]/(3<<L);sw=O*Y(.0,K['Rl'][L])/(3<<L)
				for i in ac:
					G_=Z[L][i];zi=km[i];g0,g1=G_
					if L==16:
						B_,D_,ps,(m0,m1)=bw[16,i],dh[16,i],p6(i),mL[i]
						for r in V(1<<16):kc=km[D_[r]];G_[B_[r]>0][r]+=O*(zi+kc)*yw;G_[ps[r]][r]+=1.5*zi*kc*sw;ah=1.5*zi*kc*sL;g0[r]+=ah*m0[r];g1[r]+=ah*m1[r]
					else:
						hw=.5*yw;W_,X_,Y_,Zs,_=ds(L,i,1);cz=1<<Zs;kt=(km[(i+L)%3],km[(i+L+1)%3],km[(i+L+2)%3]);kL=[[kt[(c+qw[lo])%3]for lo in V(cz)]for c in V3];yv=[[O*(zi+k)*hw for k in kL[c]]for c in V3];sv=[[1.5*zi*k*sw for k in kL[c]]for c in V3];ys=[list(mp(oA,yv[c],sv[c]))for c in V3];n0,n1=[X(X_[c])for c in V3],[Y(X_[c])for c in V3];Nq=[{}for _ in V3]
						for c in V3:
							for lo,v in en(X_[c]):Nq[c].setdefault(v,[]).append(lo)
						ay={}
						for C_ in V(1<<(L-Zs)):
							M_,yc,ad,b0=W_[C_],Y_[C_],qw[C_]%3,C_<<Zs;b1=b0+cz;y_=yv[ad]
							if M_>-n0[yc]:d0,d1=y_,ys[ad]
							elif M_<-n1[yc]:d0,d1=ys[ad],y_
							else:
								az=(yc,ad,M_)
								if(aA:=ay.get(az))is t:N_,s_,rm=X_[yc],sv[ad],oR(-M_);aA=ay[az]=list(mp(oA,y_,mp(a0,s_,mp(oL,N_,rm)))),list(mp(oA,y_,mp(a0,s_,mp(oL,rm,N_))))
								d0,d1=aA
								for lo in Nq[yc].get(-M_,()):G_[nz(L,i,b0|lo)>0][b0|lo]+=sv[ad][lo]
							g0[b0:b1]=list(mp(oA,g0[b0:b1],d0));g1[b0:b1]=list(mp(oA,g1[b0:b1],d1))
				del mL,G_,g0,g1
				if L==16:del m0,m1
			for i in ac:
				for p in U:_zx(L,Z[L][i][p],x[L][i][p]if x else t,G[L][i][p]if G else 0,i,p)
			del Z,x,G
			for sa in S.values():
				for t_ in sa:
					if t_[1]in ac:t_[4][2].clear()
		for an in R.values():cL(an)
		cL(F6)
		if L==16:
			y=t
			for _i in V3:bw.pop((16,_i),0);dh.pop((16,_i),0)
		if L==19:
			u=t;_w.clear()
			for _k in V(1,5):R.pop(_k,t)
			gc.collect()
	t_=DEPTH*2.**-53*1.01;assert t_<1e-9;EP['t']=t_;del D,P,J_,S,R,u,F6,J6,y;gc.collect();return[h[i]*cs[i]for i in V3],cs,j,bc,k,RX
def le(i,k=72):
	d,A,a=22*k+1,11*k,K64[i];H=[_f(-a)[1]];e=fn(k+2)-fn(k+1);assert 27-e<0;f=iP(27-e)[1];assert f<.85;C=[[.0]*d for _ in V3];C[i][A]=1.
	for L in V(1,k+1):
		Q=1 if(L-1)%2==0 else-1;g=[[.0]*d for _ in V3];B,D=A-11*(L-1),A+11*(L-1)+1
		for c in V3:
			E=C[c][B:D]
			if not any(E):continue
			for j in(1,2):M=(c+j)%3;h=g[M];b=B+Q*(ni[M]-ni[c]);h[b:b+ln(E)]=mp(oA,h[b:b+ln(E)],E)
		C=g;l=-4*fn(L)-a;B,D=A-11*L,A+11*L+1;T=[_f(4*(x-A)+l)[1]for x in V(B,D)];S=[x+y+z for x,y,z in zp(C[0][B:D],C[1][B:D],C[2][B:D])];H+=[oS(mp(oA,S,S[::-1]),T)]
		if L==7:assert N(H)*e2<6e-9
	return(N(H)+_f(64*(k+2)+4*(11*(k+1)-fn(k+1))-a)[1]/(1.-f)*e2)*e2+1e-18
def wg():
	O=iL(iV(Fr(1,10**16)))[0];D={}
	for L in ZL:
		D[L]=11*L-fn(L);assert-O+D[L]/16.>Y(K64)/64.
		if L<15:
			for i in V3:
				for p in U:sC(L,i,p,*kq[L,i,p],e1[i])
	b,a,d,c=[v[:]for v in WG];j=[bg[i]+tq[i]for i in V3]
	for(i,L),e in pg.items():b[i]+=e*(-O+D[L]/16);a[i]+=e*(ab(O)+ab(D[L])/16);c[i]+=e
	for i in V3:P=_f(-K64[i])[0];A=e6-bo(Y(bg[i],P));b[i]+=bg[i]*A;a[i]+=ab(bg[i]*A);c[i]+=Y(bg[i]-P,.0)
	if not EN:return{'p':(b,a,d,c,tR),'eB':aC(W3,S(a)+S(mp(ab,b))+S(d)+S(c)+S(tR)+1e1)+e6,'ET':EP['t']}
	for i in V3:b[i]+=ZC[0][i];a[i]+=ZC[1][i];d[i]+=ZC[2][i];c[i]+=ZC[3][i]
	g=math.ceil((11*cq+fn(cq))/16.)+1;assert-400<=-11*cq-fn(cq)and 11*cq<=260 and Y(K64)/64.<50>g;Q=Y(EP['t'],ZC[5]);assert NEG[0]>0.01;k=[b[i]+a[i]*e5+g*Q*ZC[2][i]+1e-13 for i in V3];h=[1-j[i]*(1-Q-e4)+e5 for i in V3];assert all(0<v<6e-6 for v in h);F=[SP[2][i]+c[i]*e2+e7 for i in V3];assert rs>20 and Y(F)<1+6e-6;f=[1+k[i]+(K64[i]/64.)*h[i]+ir[i]+bo(F[i])+e6+e5 for i in V3];assert all(v>0 for v in f);return{'h':.5*(S(K['Wh'][i]*f[i]for i in V3)-rs/16)+e5,'eh':aC(W3,S(a)+S(ab(v)for v in f)+1e1)+e6,'Q':Q}
def eC(ext,kd,bg,cs):
	def mul(a,b):
		n,s,x=a;m,t,y=b
		if not m:return a
		if not n:return b
		if s^((n-1)&1)^t:return n+m,s,(x<<m)|y
		v=(x^ft[m][y])&((1<<X(n,m))-1)
		if v:k=(v&-v).bit_length()-1;return n+m-2*k-1,s,(((x>>k)^1)<<(m-k-1))|(y&((1<<(m-k-1))-1))
		if n==m:return nil
		return(n-m,s,x>>m)if n>m else(m-n,t^(n&1),y&((1<<(m-n))-1))
	nil=0,0,0;A=[]
	for i in V3:
		K0=K64[i]/64;z=[[[X(K0,-bo(bg[i]))if bg[i]else K0]]]
		for L in V(1,15):
			row=[]
			for p in(1,0):
				U_,W,Y_,C,J=ds(L,i,1 if p else-1);vec=[K0-(U_[r>>C]+W[Y_[r>>C]][r&J])/16 for r in V(1<<L)]
				for r,v in zp(*kd[L,i,p]):vec[r]=X(vec[r],-bo(v*cs[i]))
				row+=[vec]
			z.append(row)
		A+=[z]
	Q=K['B_lo'];H=K['B_hi'];z={};tab=at.pop('M0')
	for a in V(1,11):
		for i in V3:
			for r,p in en(tab[a][i]):
				c=dh[a,i][r];u=a,int(bw[a,i][r]<0),r
				for b in V(1,11+1-a):
					for t,w in en(tab[b][c]):
						n,s,x=mul(u,(b,int(bw[b,c][t]<0),t))
						if 0<n<=8 and s!=(bw[n,i][x]<0):z.setdefault((i,(n,s,x),dh[n,i][x]),[]).append(p*w)
	R={k:N(v)for k,v in z.items()if N(v)>8e-09}
	for i,(n,s,x),j in R:assert(j,(n,s^(n&1),ft[n][x]),i)in R
	assert N(R.values())*1.0000001<1e-5 and X(R.values())>0 and Y(H)<.335;late={(d,c,p):ds(d,c,1 if p==0 else-1)for d in V(15,18)for c in V3 for p in U}
	@cache
	def cost(c,d,e,w):h,u,j,f,g=late[d,c,e];J=w>>f;p=(K64[c]/64.)+(fn(d)-h[J]-u[j[J]][w&g])/16;q=kd[d,c,1-e][w];return X(p,-bo(q*cs[c]))if q else p
	assert Y(K64)<38*64 and Y(K['Wh'])<1-Y(H);cQ=S(Q[i]**2*Y(.0,Q[(i+1)%3]-H[(i+2)%3],Q[(i+2)%3]-H[(i+1)%3])**2/(4*K['Wh'][i]*_LN2H)*e3 for i in V3);assert X(Q)>.3326 and Y(H)<.3344 and X(K['Wl'])>.449 and.22<2*Kt/9<.23;assert Y(bg)<2.411e-7 and Kt>1.024 and Kp[1]>.648 and Y(K['Wh'])<.452;assert Y(Kh-Kt,*[H[i]-Q[i]for i in V3],*[K['Wh'][i]-K['Wl'][i]for i in V3])<9e-10;assert Y(N(p for k,p in R.items()if k[0]==i)for i in V3)<7.09e-6;assert Y(ZC[2])<8.1e-6 and oS(bg,K['Wl'])>1.4920e-7;assert X((Q[i]*Q[j]+Kt/9)/K['Wh'][i]for i in V3 for j in V3 if j!=i)>.4993 and Y((H[i]*H[j]+Kh/9)/K['Wl'][i]for i in V3 for j in V3 if j!=i)<.5007
	for i in V3:
		q={(m,s,r):v for m,s,r,v,c in ext[i]};wt=N(q.values());u=[];Z=.0;za_=[]
		for m in V(1,13):
			for p in U:
				w,y=kd[m,i,p];Z+=N(y)*cs[i]
				if m<12:
					for r,z in zp(w,y):a=m,1-p,r;v=q.get(a,.0);E=v/H[i];I=Y(.0,(K['Wl'][i]*z*cs[i]*(1.-1e-8)-(1-Q[i])*v)*4.5/Kh);u+=[(Y(E,I),a,E,I)];za_+=[(m,r,z*cs[i],E,I)]
		a0_=[(Y(-.79,X(.79,(e-f)/p)),p,e,f,n)for n,_,p,e,f in za_ if p>=1e-9];m0=N(x*p for x,p,*_ in a0_)/N(a[1]for a in a0_);d0=[(x-m0,p,e,f,n)for x,p,e,f,n in a0_];assert Y(ab(a[0])for a in d0)<.8 and Y(ab(a[0])for a in d0 if a[4]==1)<.062;assert ab(N(a[0]*a[1]for a in d0))<1e-12;assert N(x*x*p*(.5+.04*ab(x))for x,p,*_ in d0)<.999*(2261,1208,1759)[i]*1e-6-1e-8;assert Y(N(a[3+k]for a in za_ if a[0]==1)for k in U)<.481
		for k in U:
			assert ab((1-2*k)*N(a[0]*a[2+k]for a in d0)*1e6-(2417,2357,1237,1209,1783,1740)[2*i+k])<3.98;assert N(a[0]**2*a[2+k]for a in d0)*1e6+26.01<(4467,2448,3529)[i]
			for x in U:j=(i+1+x)%3;bn_=[a[3+k]for a in za_ if a[:2]==(1,x)];assert ln(bn_)==2 and N(bn_)+.000042<((2329,2479),(2202,2424),(2314,2287),(2211,2165),(2477,2296),(2425,2160))[2*i+k][j-(j>i)]*1e-4
		u.sort(reverse=True);p1=N(t[2]for t in u);p2=N(t[3]for t in u);g0=g1=g2=g3=.0;k=0
		for x,(m,s,r),e,f in u:
			if x<1e-7:break
			P=A[dh[m,i][r]];a=m,s^(m&1),ft[m][r];w=P[m][a[1]][a[2]]+27.79-1e-8
			for y,b,g,h in u:
				if x*y<1e-7:break
				l,t,v=b
				if l+m>11:continue
				d,j,z=mul(a,b)
				if d:o=X(40.,Y(.0,w+A[i][l][t][v]-P[d][j][z]));g0+=e*g*o;g1+=e*h*o;g2+=f*g*o;g3+=f*h*o;k+=1
		assert wt>.99976 and Z>.99962 and X(p1,p2)>.99926 and Y(p1,p2)<1.001;assert k<200000 and X(g0,g1,g2,g3)>28.1712;A[i][0][0][0]-=23.4178
	F=[fn(k)/16 for k in V(39)];B=[]
	for a in ext:a.sort(key=lambda y:-y[3]);d=[N(v for m,_,_,v,_ in a if m==k)for k in V(12)];B+=[list(en(d))+[(15,Y(.0,1+1e-12-N(d)))]]
	rights=[[[r for r in a if r[0]<=q]for q in V(12)]for a in ext];O=.0
	for(i,x,j),pair in R.items():
		assert 1<=x[0]<=8;n,s,r=x;other=n,1-s,r;cap=X(17-n,11);U_,B_,Y0,C,J=ds(n,i,1 if s==0 else-1);T=40+(U_[r>>C]+B_[Y0[r>>C]][r&J])/8;thr=1.6e-07*X(6.,Y(.48,math.sqrt(4e-7/pair)));M=[];add=M.append
		for m,b,k,v,c in ext[i]:
			if v<thr:break
			if m>cap:continue
			left=(m,b^(m&1),ft[m][k])if m else nil;normal=mul(left,x);flip=mul(left,other);P=A[c];bound=thr/v
			for l,t,y,z,_ in rights[j][cap-m]:
				if z<bound:break
				right=l,t,y;d,e,w=mul(normal,right);D,E,X_=mul(flip,right);add(v*z*(T+F[n+m+l]+(P[d][e][w]if d<15 else cost(c,d,e,w))-(P[D][E][X_]if D<15 else cost(c,D,E,X_))-1e-9))
		G=N(M)-T-N(p*q*F[n+d+e]for d,p in B[i]for e,q in B[j])-4*(ir[i]+ir[j])-.0033-1e-6;assert 0<G<100 and ln(M)<500000;O+=G*pair
	return cQ,O*(1.-1e-7)/4-1e-13,1.8477e-6
def run(G):
	a=globals();a.update(G);a['FT']=[(15,9),(16,13),(17,3),(18,6),(20,4),(22,1)];a['K64']=[2423,2420,2422];a['ir']=SP[1]if EN else je();a['iu']=2.**-(49 if EN else 38);a['cq']=ac['lm'];a['fn']=lambda L:S(c*Y(L-q,0)for q,c in FT);a['S6']=[[_f(4*v-K64[i])[0]for v in V(-400,261)]for i in V3];a['rf']=math.frexp;a['WG']=[[.0]*3 for _ in V(4)];a['zB']=lambda e,k=[0,1,2]:{L:[[[0]*(1<<(L-7))for _ in U]if c in k else t for c in V3]for L in e};a['zU']=lambda e:{L:[[0,0]for _ in V3]for L in e};a['cL']=lambda c:[[t[2].clear()for t in r if t[2]]for r in c];a['ZL']=V(1,19)if EN else V(18,20);a['NEG']=[9e9];a['bg'],a['e1'],a['kq'],a['pg'],a['tq'],l=tk();G.pop('bw',0);G.pop('ft',0);a['ZC']=ac['zc'];a['tR']=tq[:]
	if EN:a['tq']=[tq[i]+ZC[4][i]for i in V3]
	n=wg();o=eC(l,kq,bg,e1)if EN else 0;assert PH in('entropy','geometry');d=K['Gl'];B=Fr(ac['gn'],ac['gd']);C=Fr(ac['cn'],ac['cd']);assert K['ab']-K['ex']['nu']>Fr(1,10**10)and at['delta']<4.3e-9 and Fr(d)>Fr(3877189,10**6)and 9*C*C*B<1;T=10**12;A=lambda x:int(Fr(x)*T);R={'phase':PH,'all_passed':True,'c':str(C),'gamma':str(B),'G_e12':A(d)}
	if EN:h,b,j=o;g=Fr(n['eh']).limit_denominator(T)+Fr(1,10**12);assert Fr(n['eh'])<g;f=Fr(n['h'])+g-Fr(h)-Fr(b)-Fr(j)-Fr(517600,10**12);assert g<1e-7 and f<B*Fr(d);R.update(cQ_e12=int(h*T),macro_e12=int(b*T),empty_e12=int(j*T),predict_e12=517600,net_e12=int(-(-f*T//1)),epsh_e12=int(-(-g*T//1)),gmarg_e12=A(B*Fr(d)-f))
	else:M,m=bb['mg'],ac['fl'];assert bb['rs']<1e-12 and bb['es']>Fr(2,10**7)and bb['em']>Fr(6,10**7)and all(M[k]>v for k,v in m.items())and all(M[k]>0 for k in'q1 pU spa0 pmax prow chi_a2 chi_a ds1 ds2 cup z_h7 rbez CD3 pm_CD u_min pcoef tau_min epar s0 hgeom'.split());assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]for i in V3);P,e=n['p'],n['eB'];assert n['ET']<=ZC[5]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3);R.update(pole_e12=A(M['pmin']),piv_e12=A(M['mpiv']),long_e12=A(M['plong']),qf_e12=A(M['Qf']),pdet_e12=A(M['pdet']))
	pr(json.dumps(R,sort_keys=True))
