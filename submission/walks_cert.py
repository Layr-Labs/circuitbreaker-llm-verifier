mp=map
def je(y=23):
	lc=__import__('functools').lru_cache;Ph,Bl,Wl=K['ph'],K['B_lo'],K['Wl'];st=[()]
	for j in V(4):st+=[t+(v,)for t in st if ln(t)==j for v in V(4)if not t or(t[-1]^v)&2]
	J=ln(st);P=3*J;fl=[ln(t)for t in st];sI={t:i for i,t in en(st)}
	def dA(d,k,v):d[k]=d.get(k,.0)+v
	def mA(a,S,w,Y):o=S*48;a[o:o+48]=mp(oA,a[o:o+48],mp(a0,oR(w),Y))
	@lc(None)
	def psh(u,E,n,a,b):
		A=list(st[u])
		for k in V(n):
			s=(E^k)&1;C=((a>>(3-k)if k<4 else b>>(n-1-k))&1)+1
			if A and A[-1]//2==s:
				if(D:=(A.pop()%2+1+C)%3):A.append(s*2+D-1)
			else:A.append(s*2+C-1)
		B=A[-4:];return ln(A)-ln(B),sI[tuple(B)]
	p4=[[(lambda c,s:c+fl[s])(*psh(u,x>>4,4,x&15,x&15))for x in V(32)]for u in V(J)];e4=[[psh(0,s,4,k,k)[1]for k in aD]for s in V2];Xs,Ys=[{}for _ in V3],[{}for _ in V3];Xl,Yl=[[bs]*45 for _ in V3],[[bs]*45 for _ in V3]
	def gl(a,i,L):
		if a[i][L]is bs:a[i][L]=[.0]*1536
		return a[i][L]
	jd=1.+at['delta']
	for ye,sd,ld in((at['M0'],Xs,Xl),(at['Y'],Ys,Yl)):
		for a in VR:
			sh=a-4
			for i in V3:
				I,C,D=ye[a][i],bw[a,i],dh[a,i]
				if a<8:
					g=sd[i]
					for r,B in en(I):
						if B:dA(g,(D[r],C[r]>0,a,(r<<(15-a))>>11,r&15),B*jd)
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
			for fk in aD:
				for lk in aD:
					for c in V3:z=(((i+L+qw[fk]+qw[lk]+c)%3)<<4)+lk;mv=wu*T[c];a_[fk*48+z]+=mv;a_[(16+fk)*48+z]+=mv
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
					for ic in(1,2):Y=(c1+ic)%3;d_=cu[c0][Y];s2=sc+aO*(ni[Y]-ni[c1]);d_[s2]=d_.get(s2,0)+ct
		aI.append(cu)
	for L in V(16,27):
		if(mt:=Kh*mx(.0,K['Rh'][L])/3.*e2)<=0:continue
		wu=mt/(1<<L);ml=L-8;pe=pp if ml%2==0 else pn
		for i in V3:
			a_=gl(Xl,i,L);tc=0
			for fk in aD:
				c4,s4=pp[i,fk]
				for c in V3:
					if not(aW:=aI[ml][c4][c]):continue
					mi=[*aW.items()]
					for lk in aD:
						aj,se=pe[c,lk];so=s4+se;cp=cn=0
						for sm,ct in mi:
							ts=so+sm
							if ts>0:cp+=ct
							elif ts<0:cn+=ct
							else:tc+=ct
						z=(aj<<4)+lk
						if cp:a_[(16+fk)*48+z]+=cp*wu
						if cn:a_[fk*48+z]+=cn*wu
			if tc:dA(F[i],L,tc*wu)
	del aI,pp,pn;ak,ae,af,ag,ah,ai,al,am,aK,aM={},{},{},{},{},{},{},{},{},{}
	for n in VF:
		iv=1./(1<<n)
		if n<=7:
			s1,s2=_d(list),_d(list)
			for i in V3:
				B,D=bw[n,i],dh[n,i]
				for r in V(1<<n):E=B[r]>0;s1[D[r]][E^((n-1)&1)].append((i,E,r,iv));s2[i][E].append((D[r],r,iv))
			ak[n],ae[n]=s1,s2
		else:
			g1=_d(lambda:[[.0]*96 for _ in V(32)]);g2=_d(lambda:[[.0]*48 for _ in V(32)]);s5=n-5;pa=(n-1)&1
			for i in V3:
				B,D,aB=bw[n,i],dh[n,i],i*32
				for hi in V(32):
					x0=aB+(hi>>1);x1=x0+16;aU,aV=g2[i][0][hi],g2[i][1][hi]
					for r in V(hi<<s5,(hi+1)<<s5):E=B[r]>0;d=D[r];g1[d][E^pa][r&31][x1 if E else x0]+=iv;(aV if E else aU)[(d<<4)+(r&15)]+=iv
			af[n]=[[[(x>>5,x&31,v)for x,v in en([su(g1[d][s][q][x]for q in V(32))for x in V(96)])if v]for s in V2]for d in V3];ag[n]=[[[su(g2[i][s][q][z]for q in V(32))for z in V(48)]for s in V2]for i in V3];ah[n]=[[[[(x>>5,x&31,v)for x,v in en(g1[d][s][q])if v]for q in V(32)]for s in V2]for d in V3];ai[n]=[[[[(x,v)for x,v in en(g2[d][s][q])if v]for q in V(32)]for s in V2]for d in V3];U=mn(5,n-4);b1,b2=_d(lambda:[bs]*U),_d(lambda:[bs]*U);aP,aQ=_d(dict),_d(dict)
			for d in V3:
				for s in V2:
					for k in V(U):
						t1,Z={},{}
						for q in V(32):
							p1=p2=0
							for t in V(k):p1=(p1<<1)|((q>>t)&1);p2=(p2<<1)|(1-((q>>(4-t))&1))
							d1,d2=t1.setdefault((p1<<1)|((q>>k)&1),[.0]*96),Z.setdefault((p2<<1)|((q>>(4-k))&1),[.0]*48)
							for x,v in en(g1[d][s][q]):
								if v:d1[x]+=v
							for x,v in en(g2[d][s][q]):
								if v:d2[x]+=v
						b1[d][s][k]={p:[(x>>5,x&31,v)for x,v in en(a)if v]for p,a in t1.items()if any(a)};b2[d][s][k]={p:a for p,a in Z.items()if any(a)}
					for U_ in((4,)if U==4 else(4,5)):
						t1,Z={},{}
						for q in V(32):
							p1=p2=0
							for t in V(U_):p1=(p1<<1)|((q>>t)&1);p2=(p2<<1)|(1-((q>>(4-t))&1))
							d1=t1.setdefault(p1,[.0]*3);a=g1[d][s][q]
							for f in V3:d1[f]+=su(a[f*32:(f+1)*32])
							dA(Z,p2,su(g2[d][s][q]))
						aP[d][s][U_],aQ[d][s][U_]=t1,Z
			al[n],am[n],aK[n],aM[n]=b1,b2,aP,aQ
	@lc(None)
	def rj(i,m,n,f,g,h,l):
		A=[((m^k)&1,((n>>(i-1-k))&1)+1)for k in V(i)];b=0;a=False
		for k in V(f):
			s=(g^k)&1;c=((h>>(f-1-k))&1)+1
			if A and A[-1][0]==s:
				if(d:=(A.pop()[1]+c)%3):A.append((s,d));A.extend(((g^j)&1,((h>>(f-1-j))&1)+1)for j in V(k+1,f));a=True;break
				b+=1
				if not A:break
			else:A.append((s,c));A.extend(((g^j)&1,((h>>(f-1-j))&1)+1)for j in V(k+1,f));a=True;break
		if a and ln(A)>=4:
			v=0
			for _,x in(A[:4]if l else A[-4:]):v=(v<<1)|(x-1)
			return True,ln(A)-5,((A[0][0]<<4)|v)if l else v
		return False,-2*b-(1 if a else 0),0
	an=aa(Ka)-chi;aR={};aX={};aY={};aZ={}
	for n in V(1,8):
		for d in V3:
			for G in V2:
				d1=ak[n][d][G]
				if n>=4:
					b1={}
					for f,E1,r1,M in d1:dA(b1,(f,(E1<<4)|(r1>>(n-4))),M)
					aR[n,d,G]=[*b1.items()]
				for sq in((G,)if n>=4 else V2):
					az=[]
					for f5 in V(32):
						Q,ow={},{}
						for f,E1,r1,M in d1:
							ok,oL,S=rj(n,E1,r1,5,sq,f5,1)
							if ok:dA(Q,(f,oL,S),M)
							else:dA(ow,(f,oL),M)
						az.append(([*Q.items()],[*ow.items()]))
					aX[n,d,G,sq]=az
	for m in V(1,8):
		for d in V3:
			for G in V2:
				d2=ae[m][d][G]
				if m>=4:
					b2={}
					for j_,r2,v2 in ae[m][d][1-G]:dA(b2,(j_<<4)|(r2&15),v2)
					aY[m,d,G]=[*b2.items()]
				for sq in((G,)if m>=4 else V2):
					a6=ae[m][d][sq];aC=[]
					for l5 in V(32):
						Q,ow={},{}
						for j_,r2,v2 in a6:
							ok,oL,lk=rj(5,G,l5,m,sq,r2,0)
							if ok:dA(Q,(oL,(j_<<4)|lk),v2)
							else:dA(ow,oL,v2)
						bL={}
						for(oL,z),w2 in Q.items():bL.setdefault(oL,[]).append((z,w2))
						aC.append(([*bL.items()],[*ow.items()]))
					aZ[m,d,G,sq]=aC
	for n in VF:
		for m in VF:
			N=n+m
			if not 16<=N<=19:continue
			W=Kh*an*Ph[n]*Ph[m]/3.*e2;aN=[gl(Xl,i,N)for i in V3]
			for d in V3:
				if n>=8 and m>=8:
					U=mn(5,n-4,m-4)
					for G in V2:
						Y=ag[m][d][1-G]
						for f,S,M in af[n][d][G]:mA(aN[f],S,W*M,Y)
						b1,b2=al[n][d][G],am[m][d][G]
						for k in V(U):
							aL=[gl(Xl,i,N-2*k-1)for i in V3]
							for X,m1 in b1[k].items():
								if not(m2:=b2[k].get(X)):continue
								for f,S,M in m1:o=S*48;aS=aL[f];aS[o:o+48]=mp(oA,aS[o:o+48],mp(a0,oR(W*M),m2))
						Lu=mx(0,N-2*U-1);t1,Z=aK[n][d][G][U],aM[m][d][G][U]
						for X,m1 in t1.items():
							if not(s2:=Z.get(X)):continue
							for f in V3:
								if m1[f]:dA(F[f],Lu,W*m1[f]*s2)
				elif n<=7:
					for G in V2:
						if n>=4:
							Y=ag[m][d][1-G]
							for(f,S),M in aR[n,d,G]:mA(aN[f],S,W*M,Y)
						for sq in((G,)if n>=4 else V2):
							g2=ai[m][d][sq];az=aX[n,d,G,sq]
							for f5 in V(32):
								if not(gf:=g2[f5]):continue
								ql,ol=az[f5]
								if ol:
									Wa=W*su(v for _,v in gf)
									for(f,oL),M in ol:dA(F[f],mx(0,N+oL),Wa*M)
								for(f,oL,S),M in ql:
									ad=gl(Xl,f,m+oL);o=S*48;w1=W*M
									for z,v2 in gf:ad[o+z]+=w1*v2
				else:
					for G in V2:
						g1=ah[n][d][G]
						if m>=4:
							Y=aY[m,d,G]
							for f,S,M in af[n][d][G]:
								w1,ad,o=W*M,aN[f],S*48
								for z,v2 in Y:ad[o+z]+=w1*v2
						for sq in((G,)if m>=4 else V2):
							aC=aZ[m,d,G,sq]
							for l5 in V(32):
								if not(ap:=g1[l5]):continue
								bL,ol=aC[l5]
								for oL,ls in bL:
									aL=[gl(Xl,ii,n+oL)for ii in V3]
									for f,S,M in ap:
										ad,o=aL[f],S*48;wM=W*M
										for z,w2 in ls:ad[o+z]+=wM*w2
								if ol:
									s1=[.0]*3
									for f,_,M in ap:s1[f]+=M
									for oL,w2 in ol:
										Lu=mx(0,N+oL);Ww=W*w2
										for f in V3:
											if s1[f]:dA(F[f],Lu,s1[f]*Ww)
	del ak,ae,af,ag,ah,ai,al,am,aK,aM
	for n in V(1,60):
		for m in V(1,61-n):
			N=n+m
			if N<16 or(n<=16 and m<=16 and N<=19):continue
			W=Kh*an*Ph[n]*Ph[m]/3.*e2
			if mx(n,m)>16:
				s=mn(n,m)
				for i in V3:
					dA(F[i],N,.5*W);dA(F[i],ab(n-m),(2.**(-1-s))*W)
					for k in V(s):dA(F[i],N-1-2*k,(2.**(-2-k))*W)
			else:
				for i in V3:dA(F[i],N,W)
	for i in V3:
		for N in V(27,61):
			dA(F[i],N,Kh*mx(K['Rh'][N],.0)/3)
			if N>28:dA(oY[i],N,Ph[N]/3)
	rf=aa(K['ex']['r']);ao=rf**61;om=1.-rf;Cp=mx(Ph[n]/(rf**n)for n in V(1,61))*e2;s0=ao/om;s1=ao*(61./om+rf/(om*om));s2=ao*(3721./om+123.*rf/(om*om)+2.*rf*rf/(om**3));sm=chi+aa(K['ex']['z'])/(1.-aa(K['ex']['be']))**2;assert sm<1.;mY=(Cp/3.)*mx(s0,s1/(70.-y))*1.000000001;mM=(Kh*(an+sm)*Cp*Cp/3.)*mx(s1,s2/(70.-y))*1.000000001
	for i in V3:dA(F[i],70,mM);dA(oY[i],70,mY)
	Zh=[[[.0]*45 for _ in V(J)]for _ in V3];L0=[[]for _ in V3]
	for i in V3:
		sl=[*Ys[i].items()];d0={}
		for u in V(J):
			hu=Zh[i][u]
			for(j,E,L,fk,lk),v in sl:
				e,s_=psh(u,E,L,fk,lk);hu[e+fl[s_]]+=v
				if u==0:dA(d0,(j<<16)+(e<<8)+s_,v)
		for L,ar in en(Yl[i]):
			if ar is bs:continue
			L4,L8,ep=L-4,L-8,L&1;aT=[su(ar[k*48:(k+1)*48])for k in V(32)]
			for u in V(J):
				hu,p_=Zh[i][u],p4[u]
				for k,sv in en(aT):
					if sv:hu[p_[k]+L4]+=sv
			p0=p4[0]
			for ix,v in en(ar):
				if v:S,z=divmod(ix,48);dA(d0,((z>>4)<<16)+((L8+p0[S])<<8)+e4[(S>>4)^ep][z&15],v)
		L0[i]=[(l>>16,(l>>8)&255,l&255,v)for l,v in d0.items()]
	del Ys,Yl;ud=[[bs,bs]for _ in V(J)]
	def dc_(b,f,c,d,o):
		if all(b[x]==b[c]for x in V(c+1,d)):o.append((f,b[c]))
		else:a=(c+d)>>1;dc_(b,f*2,c,a,o);dc_(b,f*2+1,a,d,o)
	for u in V(J):
		for E in V2:o=[];dc_(p4[u][E*16:(E+1)*16],1,0,16,o);ud[u][E]=o
	a1=[sorted({nd for u in V(J)for nd,_ in ud[u][E]})for E in V2];ac=[set(s)for s in a1]
	for E in V2:
		for nd in V(1,16):
			if nd in ac[E]:ac[E].add(nd*2);ac[E].add(nd*2+1)
	a7=[sorted((x for x in ac[E]if x<16),reverse=True)for E in V2];Js=[(1.-Bl[j])*1.000000001 for j in V3];O=2*Kh/3;Pm=[[(mx(1,N),F[i].get(N,.0),oY[i].get(N,.0))for N in sorted(set(F[i])|set(oY[i]))]for i in V3];R0,R1=[[.0]*P for _ in V(P)],[[.0]*P for _ in V(P)];S0,c0=[.0]*P,[[.0]*4 for _ in V(P)];dx,de,sv,sj=[[bs]*y for _ in V(P)],[[bs]*y for _ in V(P)],[[.0]*y for _ in V(P)],[[.0]*y for _ in V(P)];hv,hd,hj,hx=[.0]*P,[.0]*P,[.0]*P,[bs]*P;mN=0
	for i in V3:
		nl=[[[]for _ in V(32)]for _ in V2]
		for L,ar in en(Xl[i]):
			if ar is bs:continue
			L8,ep=L-8,L&1
			for E in V2:
				sm=e4[E^ep];tr=[bs]*32;aq=E*16;ne=ac[E]
				for fk in aD:
					if 16+fk in ne:tr[16+fk]=ar[(aq+fk)*48:(aq+fk+1)*48]
				for nd in a7[E]:tr[nd]=[*mp(oA,tr[nd*2],tr[nd*2+1])]
				for nd in a1[E]:
					if any(t_:=tr[nd]):
						d_=nl[E][nd]
						for z,v in en(t_):
							if v:d_.append((((z>>4)<<16)+(L8<<8)+sm[z&15],v))
		Xl[i]=bs;sl=[*Xs[i].items()];Xs[i]=bs
		for u in V(J):
			h=i*J+u;d={};dg=d.get
			for E in V2:
				for nd,pv in ud[u][E]:
					aE=pv<<8
					for kb,v in nl[E][nd]:k_=kb+aE;d[k_]=dg(k_,.0)+v
			for(j,E,L,fk,lk),v in sl:e,s_=psh(u,E,L,fk,lk);k_=(j<<16)+(e<<8)+s_;d[k_]=dg(k_,.0)+v
			mN=mx(mN,ln(d)+ln(Pm[i])+45);r0,r1,aj,au,bm,hm=R0[h],R1[h],c0[h],.0,[bs]*y,{}
			for l,v in d.items():
				j=l>>16;e=(l>>8)&255;s_=l&255;x=j*J+s_;eq=fl[s_];Jv=Js[j]*v;r0[x]+=v;au+=v*e+Jv*eq
				if e==0:
					r1[x]+=v
					for e_ in V(eq):aj[e_]+=Jv*(eq-e_)
				elif e<y:
					sv[h][e]+=v;sj[h][e]+=Jv*eq
					if bm[e]is bs:bm[e]={};de[h][e]=[.0]*4
					a2=bm[e];a2[x]=a2.get(x,.0)+v;dq=de[h][e]
					for e_ in V(eq):dq[e_]+=Jv*(eq-e_)
				else:hv[h]+=v;hd[h]+=v*e;hj[h]+=Jv*eq;hm[x]=hm.get(x,.0)+v
			S0[h]=au
			for e in V(1,y):
				if bm[e]is not bs:dx[h][e]=([*bm[e]],[*bm[e].values()])
			if hm:hx[h]=([*hm],[*hm.values()])
		del nl,sl
	del Xl,Xs,ud;assert(mN+25008)*2.**-53<1e-11;Gc,Qv,av=[bs]*y,[.0]*y,[[.0]*y for _ in V3]
	for i in V3:
		for u in V(J):
			h=i*J+u;pu=fl[u];C_=S0[h]+O*su(Zh[i][u][t]*t for t in V(1,45));r0=R0[h]
			for N,Bm,Um in Pm[i]:
				A_=N+pu;C_+=O*Um*A_
				if Bm>0:
					C_+=Bm*A_
					for j in V3:r0[j*J]+=Bm
			S0[h]=C_
	def _dy(M):
		R=[[v.as_integer_ratio()for v in I]for I in M]
		for I in R:
			for _,d in I:assert d>0 and(d&(d-1))==0
		S=mx((d.bit_length()-1 for I in R for _,d in I),default=0);return[[n<<(S-(d.bit_length()-1))for n,d in I]for I in R],S
	def _mk(M):a=[[c for c,v in en(I)if v]for I in M];w=[[v for v in I if v]for I in M];d,s=_dy(w);W=mx(Fr(1000000001*su(I),10**9<<s)+Fr(ln(I),10**14)for I in d);assert W<.5;return a,w,W,d,s
	aF,aw,W0,a8,a9=_mk(R0);aG,ax,W1,ba,bb=_mk(R1);del R0,R1;ay=hg=bs
	for H in V(y):
		if H==0:Sr,Rx,Rv,Ri,aH,W_=S0,aF,aw,a8,a9,W0
		else:
			Rx,Rv,Ri,aH,W_=aG,ax,ba,bb,W1;Sr=[.0]*P;G0=Gc[0]
			if H==1:
				ay=[[oS(dx[h][e][1],mp(G0.__getitem__,dx[h][e][0]))if dx[h][e]is not bs else.0 for e in V(y)]for h in V(P)];hg=[oS(hx[h][1],mp(G0.__getitem__,hx[h][0]))if hx[h]is not bs else.0 for h in V(P)];del hx;a3=[[(e,dx[h][e],de[h][e])for e in V(1,y)if dx[h][e]is not bs]for h in V(P)];a4=[[(e,sv[h][e],sj[h][e]+ay[h][e])for e in V(1,y)if sv[h][e]]for h in V(P)];a5=[[[(t,Zh[i][u][t])for t in V(1,45)if Zh[i][u][t]]for u in V(J)]for i in V3]
			for i in V3:
				Pi=Pm[i];bc=a5[i]
				for u in V(J):
					h=i*J+u;pu=fl[u];C_=hd[h]-hv[h]*H+1e-9*(hd[h]+hv[h]*H)+hj[h]+hg[h]+(c0[h][H]if H<4 else.0)
					for e,bd,be in a4[h]:
						if e>H:C_+=bd*(e-H)+be
					for e,pr,bf in a3[h]:
						if e>H:break
						E_=H-e;C_+=(bf[E_]if E_<4 else.0)+oS(pr[1],mp(Gc[E_].__getitem__,pr[0]))
					C_+=O*su(w*(t-H)for t,w in bc[u]if t>H)
					for N,Bm,Um in Pi:
						A_=N+pu;assert 0<=mx(0,H-A_)<H
						if Bm>0:C_+=(Bm*(A_-H)if A_>H else.0)+Bm*Qv[H-A_ if A_<H else 0]
						if A_>H:C_+=O*Um*(A_-H)
					Sr[h]=C_
		qs=Sr;sf=lambda q:[v+oS(w,mp(q.__getitem__,A))for v,w,A in zp(Sr,Rv,Rx)]
		for _ in V(18 if H==0 else 6):qs=sf(qs)
		qr=[v.as_integer_ratio()for v in qs];sr=[v.as_integer_ratio()for v in Sr]
		for _,d in qr:assert d>0 and(d&(d-1))==0
		for _,d in sr:assert d>0 and(d&(d-1))==0
		qk=[d.bit_length()-1 for _,d in qr];sk=[d.bit_length()-1 for _,d in sr];aJ=mx(qk);_K=mx(aH+aJ,mx(sk));qi=[n<<(aJ-k)for(n,_),k in zp(qr,qk)];bg=_K-aH-aJ;dr=Fr(mx(100000000100000*((w<<(_K-A))+(oS(Ri[h],mp(qi.__getitem__,Rx[h]))<<bg))+(1<<_K)+(su(qi)<<(_K-aJ))-100000000000000*(R<<(_K-k2))for h,((w,_),A,(R,_),k2)in en(zp(sr,sk,qr,qk))),100000000000000<<_K)
		if dr>0:qs=[iV(Fr(v)+dr/(1-Fr(W_)))[1]for v in qs]
		GH=[v*(1+1e-9)+e7 for v in qs];Gc[H]=GH;Qv[H]=mx(GH[j*J]for j in V3)
		for i in V3:bj=su(v*(mx(0,e-H)+Js[j]*mx(0,fl[w]-mx(0,H-e))+Gc[mx(0,H-e)][j*J+w])for j,e,w,v in L0[i])+su(w*(mx(0,N-H)+Qv[mx(0,H-N)])for N,_,w in Pm[i]);av[i][H]=(((1-Bl[i])*1.000000001*GH[i*J]+O*(bj*(1+1e-9)+e7))/Wl[i])*(1+1e-9)+1e-14
	return[su(c*av[i][q]for q,c in FT)/16.+3e-14 for i in V3],W1,[Gc[0][i*J]for i in V3]
def pb(x):
	G_=globals();V3,V,iu,ej,hs,bw,dh=[G_[k]for k in'V3 V iu ej hs bw dh'.split()];A={}
	for a,B in x.items():
		C=hs()
		for i in V3:
			E,F,b=bw[a,i],dh[a,i],B[i];ap=[((C[d][i][0][0].append,C[d][i][0][1].append),(C[d][i][1][0].append,C[d][i][1][1].append))for d in V3]
			for r in V(1<<a):
				if(v:=b[r])>=iu:x,y=ap[F[r]][E[r]>0];x(r);y(v)
		A[a]=ej(C,a)
	return A
_x={}
def p6(i):
	if(o:=_x.get(i))is not bs:return o
	d,e,f,a,_=ds(16,i,1);o=bytearray(1<<16);l=[mn(x)for x in e];m=[mx(x)for x in e];j=b'\x01'*(1<<a)
	for C in V(1<<(16-a)):
		k=f[C];g=d[C];c=C<<a
		if g+l[k]>0:o[c:c+(1<<a)]=j
		elif g+m[k]>=0:
			h=e[k]
			for b in V(1<<a):
				if(s:=g+h[b])>0 or(s==0 and nz(16,i,c|b)>0):o[c|b]=1
	_x[i]=o;return o
_w={}
def mH(L,r,t):
	o,e=t;p=3*K['tm']*(aa(Ka)-chi);j=aa(Ka-Fr(str(chi)));b={L:[[zD(L)if c in r else bs for _ in V2]for c in V3]};f=zB([L],r);g=zU([L]);a=1.;q=FS[0];FS[0]=('mh',L)
	if not _w:
		for k in VR:
			for l in V3:_w[k,l]=[(u,l,d,0 if(d if k&1 else 1-d)else 1,[o[k][l][u][d],bs,{},bs,0.])for u in V3 for d in V2 if o[k][l][u][d]]
	for m in VR:
		for n in VR:
			N=n+m
			if N<L or N>19 or(L!=N and(N-L)%2==0):continue
			h=Pm[n]/(3<<n)*p*Pm[m]/(3<<m);a=mn(a,Kt*Kp[n]*Kp[m]*j/(3<<N)*e3/h);w=[]
			for i in r:
				for v in _w[n,i]:v[4][3]=bs;v[4][4]=h;w.append(v)
			nb(w,e[m],n,m,19,b,apr=False,av=True,tL=L,czb=f,cub=g)
	FS[0]=q
	for i in r:
		for s in V2:_fd(b[L][i][s],f[L][i][s],L,g[L][i][s])
	return b[L],a*(1.-(FP.pop((('mh',L),L),0)+300)*2.**-53*1.01-e4)
def eX(I,b,c,X,L,a):
	if b:_fd(I,b,L,c)
	A=[i for i,v in en(I)if v>=X];B=AR('d',[I[i]for i in A]);A=AR('I',A);q=_fq(A,B,I,X,L)if(a and A)else bs;return[A,B,{},(q[2]if q else(mx(B)if B else.0)),bs,q]
def sC(L,i,p,A,B,x):
	l,n,o,q,s=ds(L,i,1 if p else-1);t,S,w=fn(L),S6[i],K64[i]/64.;H=[];f=c=g=.0;J=-1;M=0;N=bs;mc=9e9
	for r,b in zp(A,B):
		a=b*x;C=r>>q
		if C!=J:J=C;M=l[C];N=n[o[C]]
		v=M+N[r&s]-t;h=S[v+400]
		if a>h:m,e=rf(a);j=int(m*1024);u=m*1024/j-1.;cw=e6-(e+LT[j]+(u-u*u/2+u*u*u/3)*IL)+v/16;H.append(a*cw);mc=cw if cw<mc else mc;g+=a-h;f+=a
		else:c+=a
	d=1+2.3e-16*ln(A);H.append(c*d*w);k=(f+c)*d;NEG[0]=mn(NEG[0],mc-2e-11);WG[0][i]+=aB(H);WG[1][i]+=55.*k;WG[2][i]+=k;WG[3][i]+=g*d
def tk():
	X,O,Y=iu,Kt,at['delta'];km=[1-K['B_hi'][j]for j in V3];T=2*O/3;D={a:[AR('d',mp(a0,at['M'][a][i],oR(1-Y)))for i in V3]for a in VR};P={a:[AR('d',mp(a0,at['Y'][a][i],oR(1-Y)))for i in V3]for a in VR};AM=pb(D);M0_=at.pop('M0',bs);M0={a:M0_[a]for a in V(1,14)}if(EN and M0_ is not bs)else bs;del at['M'],at['Y'],M0_;RX=0
	def _sd(M,g,j,l,h,f,k):
		a=f if type(f)is list else[f]*3
		for i in j:
			E,C,(c,d),b=bw[g,i],dh[g,i],M[g][i],l[g][i]
			if h is bs:
				for r in V(1<<g):
					if E[r]>0:d[r]+=b[r]*a[C[r]]
					else:c[r]+=b[r]*a[C[r]]
			else:
				e=h[g][i]
				for r in V(1<<g):
					v=b[r]*a[C[r]]+e[r]*k
					if E[r]>0:d[r]+=v
					else:c[r]+=v
	def _y(F,Q,g,u,B,H,m,y,v,x,E,A,G):
		c,e=[.0]*3,{};FS[0]=(g,0)if v is bs else(v,g);M,h,j=gr(V(1,u+1)),zB(V(6,u+1)),zU(V(6,u+1))
		if g<=u:_sd(M,g,V3,x,E,A,G)
		for a in V(1,mn(g,H)+1):
			b=g-a
			if b<1 or F[b]is bs:continue
			if a<=u and any(Q[b]):_sd(M,a,V3,D,bs,Q[b],0)
			for l,f in F[b].items():
				U=nb(AM[a],f,a,l,u,M,tL=0,czb=h,cub=j,pL=True);cL(f)
				for i in V3:c[i]+=U[i]
		for L in V(1,u+1):
			k=[[eX(M[L][i][s],h[L][i][s]if L>=6 else bs,j[L][i][s]if L>=6 else 0,y,L,m and 4<=L<=m)for s in V2]for i in V3]
			if any(t[0]for r in k for t in r):e[L]=k
		del M,h,j
		for L in V(u+1,B+1):
			k=_d(lambda:bs);n=False
			for o,d in en([[0],[1],[2]]if L>=17 else[[0,1,2]]):
				FS[0]=(g,o);M={L:[[zD(L)if L>=16 else[.0]*(1<<L)for _ in V2]if q in d else bs for q in V3]};h,j=zB([L],d),zU([L])
				if g<=15 and g==L:_sd(M,g,d,x,E,A,G)
				for a in V(1,mn(g,H)+1):
					b=g-a
					if b<1 or F[b]is bs:continue
					if a==L and any(Q[b]):_sd(M,a,d,D,bs,Q[b],0)
					p=AM[a]if ln(d)==3 else[t for t in AM[a]if t[1]in d]
					for l,f in F[b].items():
						if a+l>=L>=ab(a-l)and(a+l==L or ab(a-l)==L or(a+l-L)&1):nb(p,f,a,l,B,M,tL=L,czb=h,cub=j)
				for i in d:
					for s in V2:
						k[i][s]=eX(M[L][i][s],h[L][i][s],j[L][i][s],y,L,m and 4<=L<=m)
						if k[i][s][0]:n=True
				del M,h,j
			if n:e[L]=k
		for w in F[1:g]:
			for f in w.values():cL(f)
		return e,c
	if EN:
		Yp=pb({a:P[a]for a in V(1,15)});oT=TQ[:];TQ[:]=[1e-13]*25;FP.clear();FS[1]=0
		def rF(f,h):
			F,Q=[bs]*13,[bs]*13
			for g in V(1,13):b=mn(g,21-g,9);F[g],Q[g]=_y(F,Q,g,b,b,12,9,1e-13,h,D if f else P,bs,km if f else T,0)
			c={}
			for L in V(1,10):
				H=_d(lambda:[.0]*(1<<L));d=False
				for g in V(1,13):
					if(a:=F[g].get(L))is not bs:
						for i in V3:
							for s in V2:
								for r,v in zp(a[i][s][0],a[i][s][1]):H[i][s][r]+=v;d=True
				if d:c[L]=H
			return c,[su(Q[g][i]for g in V(1,13))for i in V3]
		def bR(g,f,h,j):
			FS[0]=(j,'R1');e={L:[[eX(H[i][s],bs,0,1e-13,L,4<=L<=9)for s in V2]for i in V3]for L,H in g.items()};o,c,d=gr(V(1,10)),zB(V(6,10)),zU(V(6,10))
			if h:
				for L in V(1,10):_sd(o,L,V3,P,bs,km,0)
			for a in V(1,15):
				if a<=9 and any(f):_sd(o,a,V3,P,bs,f,0)
				for l,b in e.items():
					if a+l<=15:nb(Yp[a],b,a,l,9,o,tL=0,czb=c,cub=d,pL=True);cL(b)
			for L in V(6,10):
				for i in V3:
					for s in V2:_fd(o[L][i][s],c[L][i][s],L,d[L][i][s])
			return o
		Fe,ai=rF(1,'fe');Fi,aj=rF(0,'fi');ak,al=bR(Fe,ai,1,'r1e'),bR(Fi,aj,0,'r1i');ea=(su(16+mx([v for k,v in FP.items()if k[0]==(b,g)]or[0])for b in('fe','fi')for g in V(1,13))+74+mx(v for k,v in FP.items()if k[0][1]=='R1'))*2.**-53*1.01;assert ea<1e-10;TQ[:]=oT;FP.clear();FS[1]=0;del Yp;RX=Fe,Fi,ak,al,ea
	F,Q=[bs]*(bn+1),[bs]*(bn+1)
	for g in V(1,bn+1):
		bx=(13 if g>=21 else(15 if g==20 else(16 if g==19 else mn(g,17))))if EN else(12 if g>=19 else mn(g,18));F[g],Q[g]=_y(F,Q,g,mn(bx,14),bx,15,15 if g<=bn-2 else 0,X,bs,D,P,km,T)
		if g>=16:
			for an in F[g-15].values():
				for r in an:
					for t in r:t[5]=t[4]=bs
	del AM;gc.collect();W=[su(Q[g][i]for g in V(1,bn+1))for i in V3]
	for g in V(1,bn+1):
		for an in F[g].values():
			for r in an:
				for t in r:t[5]=bs
	R={}
	for L in V(cq,0,-1):
		aa=[an for g in V(1,bn+1)if(an:=F[g].pop(L,bs))is not bs]
		if not aa:continue
		nf=4<=L<=18
		if ln(aa)==1:
			by=aa[0]
			if nf:
				for d in V3:
					for s in V2:
						if(t_:=by[d][s])[0]:t_[5]=_fq(t_[0],t_[1],bs,X,L)
			R[L]=by;continue
		by=_d(lambda:bs)
		for d in V3:
			for s in V2:
				I_=[.0]*(1<<L)if L<=17 else zD(L)
				for an in aa:
					for r,v in zp(an[d][s][0],an[d][s][1]):I_[r]+=v
				by[d][s]=eX(I_,bs,0,X,L,nf);del I_
		del aa;R[L]=by
	del F;gc.collect();J={a:[AR('d',[1.5*km[i]*A+O*qk for A,qk in zp(D[a][i],P[a][i])])for i in V3]for a in VR};S=pb(J)
	if not EN:D=P=J=bs
	h=[.0]*3;cs=[2/(3*K['Wh'][i])*(1-e4)for i in V3];j,bc,k={},{},[.0]*3;TQ[:]=[1.05e-13]*25 if not EN else([0.055e-14]*11+[0]*14);MUB=[.0]*20;P13={}
	def _zx(L,I,ad,uv,i,p,rf=rf,LT=LT,IL=IL,e6=e6,mn=mn,ab=ab,NEG=NEG,it=it):
		e=cs[i];b=1e-16/e;ng=NEG[0]
		if ad:_fd(I,ad,L,uv)
		if L>=13:
			q=aB(I);U,W,Y_,C,a_=ds(L,i,1 if p else-1);D=fn(L);E=F=G=z=g=X=.0;o=0;H,J,Ki,M=S6[i],400-D,K64[i]/64.,1<<C;lr,rt=V(M),oR(b);N=[AR('d',[H[v+J]*(1.-1e-11)for v in W[c]])for c in V3];mN=[mn(N[c])for c in V3];O={n:e/(iP(n)[0]*(1.-1e-11))for n in set(U)};aq=mn(I)>=b;Th={};SX=[(v-400)*.0625 for v in V(661)];mb_=MUB[L];sv_=EN and L<=15
			for P in V(1<<(L-C)):
				Y=P<<C;d=I[Y:Y+M];md=mx(d)
				if not aq and md<b:continue
				n,Z=U[P],Y_[P];N_=W[Z];ag=aq or mn(d)>=b;on=O[n]
				if md*on>mN[Z]:
					if L>=17:
						if(th:=Th.get((n,Z)))is bs:th=Th[n,Z]=AR('d',[v/on*(1.-1e-13)for v in N[Z]])
						h=[*oC(lr,mp(oL,th,d))]
					else:h=[*oC(lr,mp(oL,N[Z],mp(a0,oR(on),d)))]
				else:h=()
				r=0
				if h:
					if L>=18:
						a,s,t,u=AR('d'),[],[],[];NJ=n+J
						for l in h:
							w=d[l]
							if not aq and w<b:continue
							f=w*e;xJ=NJ+N_[l];y=H[xJ]
							if f>y:a.append(f);s.append(SX[xJ]);t.append(y);u.append(w);d[l]=.0
						if a:r=ln(a);assert mn(a)>=2.**-100 and mx(a)<2.;h3=[*mp(_c,memoryview(a).cast('B').cast('I')[1::2],oR(14))];m=aB(a);o+=r;z+=aB(u);E+=m;G+=m-aB(t);g+=oS(a,s)-oS(a,mp(_C0.__getitem__,h3))-oS(mp(a0,a,a),mp(_C1.__getitem__,h3))+(r+8)*2.3e-16*160.*m;mb_=mx(mb_,mx(_C0[hh]+_C1[hh]*av+5e-5-(sv-Ki)for av,sv,hh in zp(a,s,h3)))
						if EN:ng=mn(ng,mn(sv-_C0[hh]-_C1[hh]*av for av,sv,hh in zp(a,s,h3))-5e-5)
					else:
						for l in h:
							if(w:=d[l])<b:continue
							f=w*e;x=n+N_[l];y=H[x+J]
							if f>y:
								m_,e_=rf(f);j_=it(m_*1024);Q=m_*1024/j_-1.;lf=e_+LT[j_]+Q*(1.+Q*(-.5+Q*.3333333333333333))*IL;cw=e6-lf+(x-D)*.0625;mb_=mx(mb_,lf+e6-((x-D)*.0625-Ki))
								if sv_:P13[i,L,p,Y|l]=f
								tm=f*cw;cw-=2e-11;ng=cw if cw<ng else ng;g+=tm;X+=ab(tm);G+=f-y;E+=f;z+=w;o+=1;r+=1;d[l]=.0
				if ag:R=aB(d);o+=M-r
				else:kp=[*oC(d,mp(oE,rt,d))];R=aB(kp);o+=ln(kp)
				z+=R;F+=R*e
			MUB[L]=mb_;S=2.3e-16*o;T=1.+S;Bt=(E+F)*T;WG[0][i]+=g+X*S+F*T*Ki;WG[1][i]+=55.*Bt;WG[2][i]+=Bt;WG[3][i]+=G*T;bc[i,L]=bc.get((i,L),.0)+(q*(1+e7)-z*(1.-S))*e;k[i]+=q*e;NEG[0]=ng
		else:A=[i for i,v in en(I)if v>=b];B=AR('d',[I[i]for i in A]);A=AR('I',A);j[L,i,p]=A,B;q=aB(I);bc[i,L]=bc.get((i,L),.0)+(q*(1+e7)-aB(B))*e;k[i]+=q*e
	def _sz(Z,a,f):
		for i in f:
			E,C,e,N,b,z=bw[a,i],dh[a,i],Z[a][i],D[a][i],P[a][i],km[i];c=J[a][i]if any(W)else bs
			for r,m in en(at['U2'][a][i]):d=km[C[r]];e[E[r]<0][r]+=1.5*z*m*(1.-Y)*d;e[E[r]>0][r]+=1.5*z*(N[r]*d+T*b[r])+O*b[r]*d+(c[r]*W[C[r]]if c else.0)
	f=[*ZL]
	if EN and f[0]==1:
		z1=mn(14,f[-1]);f=[L for L in f if L>z1];FS[0]=('Z',0);Z,x,G=gr(V(1,z1+1)),zB(V(6,z1+1)),zU(V(6,z1+1))
		for a in VR:
			if a<=z1:_sz(Z,a,V3)
			for l,by in R.items():
				if a+l<=21:
					U=nb(S[a],by,a,l,z1,Z,tL=0,czb=x,cub=G,pL=True);cL(by)
					for i in V3:h[i]+=U[i]
		for L in V(1,z1+1):
			for i in V3:
				for p in V2:_zx(L,Z[L][i][p],x[L][i][p]if L>=6 else bs,G[L][i][p]if L>=6 else 0,i,p)
		del Z,x,G
		for sa in S.values():
			for t in sa:t[4][2].clear()
	u=F6=J6=y=bs;ae=.0
	if any(L>=16 for L in f):
		T_=[bs]+[[_d(lambda:AR('I'))for _ in V3]for _ in VR];U_=[bs]+[_d(lambda:AR('I'))for _ in VR];am=oR(0);aC=oR(1<<62)
		for n in VR:
			rn=V(1<<n)
			for i in V3:
				B,D_=bw[n,i],dh[n,i];ap=[T_[n][i][d][s].append for d in V3 for s in V2];U_[n][i][1]=AR('I',oC(rn,mp(oL,am,B)));U_[n][i][0]=AR('I',oC(rn,mp(oL,B,am)))
				for r,d_,b_ in zp(rn,D_,B):ap[d_*2+(b_>0)](r)
		Uz=[bs]+[[[[U_[m][d][s],bs,{},.0,bs,bs]for s in V2]for d in V3]for m in VR]
		for m in V(4,16):
			for d in V3:
				B=bw[m,d]
				for s in V2:
					if m<6:
						bm=[0]
						for r in U_[m][d][s]:bm[0]|=1<<((r<<7)+62)
					else:bm=[int.from_bytes(_h(*mp(a0,aC,mp(oL,am,B[j:j+64])if s else mp(oL,B[j:j+64],am))),'little')for j in V(0,1<<m,64)]
					Uz[m][d][s][5]=bm,[1.]*(1<<mx(0,m-4)),1.
		u=T_,Uz;y,ae=mH(16,[0,1,2],u);F6=_d(lambda:bs);JB=hs();yw=Kp[16]/(3<<16);sw=O*mx(.0,K['Rl'][16])/(3<<16);aD=T*yw;ao=O*yw;aE=[sw*km[c]for c in V3];aF=[ae*km[c]for c in V3]
		for i in V3:
			B_,D_,ps,zi,fa,(m0,m1)=bw[16,i],dh[16,i],p6(i),km[i],[zD(16),zD(16)],y[i];aG,aH=fa;ar=1.5*zi;au=ar*sw;aI=[(JB[c][i][0][0].append,JB[c][i][0][1].append,JB[c][i][1][0].append,JB[c][i][1][1].append)for c in V3]
			for r,c_,b_,af,av,aw in zp(V(1<<16),D_,B_,ps,m0,m1):
				sy=b_>0;v0,v1=av*ae,aw*ae;fa[sy][r]+=aD;fa[af][r]+=aE[c_];ax=aF[c_];aG[r]+=av*ax;aH[r]+=aw*ax;aJ,aK,aL,aM=aI[c_];j0=ar*v0+(0. if sy else ao)+(0. if af else au)
				if j0>=1e-17:aJ(r);aK(j0)
				j1=ar*v1+(ao if sy else 0.)+(au if af else 0.)
				if j1>=1e-17:aL(r);aM(j1)
			for s in V2:F6[i][s]=eX(fa[s],bs,0,1e-17,16,not EN)
		J6=ej(JB,16);del JB
		if 16 not in f:y=bs
	for L in f:
		for ci,ac in en([[c]for c in CI(L)]if L>=17 else[CI(L)]):
			FS[0]=('Z',ci);Z={L:[[zD(L)if L>=18 else[.0]*(1<<L)for _ in V2]if c in ac else bs for c in V3]};x,G=(zB([L],ac),zU([L]))if L>=6 else(bs,bs)
			for a in VR:
				if a==L:_sz(Z,a,ac)
				Sa=S[a]if ln(ac)==3 else[t for t in S[a]if t[1]in ac]
				for l,by in R.items():
					if a+l<=(21 if EN else 20)and(L<2 or(a+l>=L>=ab(a-l)and(a+l==L or ab(a-l)==L or(a+l-L)&1))):
						U=nb(Sa,by,a,l,cq,Z,tL=L,czb=x,cub=G)
						if L==1:
							for i in ac:h[i]+=U[i]
			if L>=16 and(u is not bs or L>=20):
				for a in V(1,mn(6,cq-14)):
					if a+16>=L>=ab(a-16)and(a+16==L or ab(a-16)==L or(a+16-L)&1):nb(S[a]if ln(ac)==3 else[t for t in S[a]if t[1]in ac],F6,a,16,cq,Z,tL=L,czb=x,cub=G)
				Ja=J6 if ln(ac)==3 else[t for t in J6 if t[1]in ac]
				for l in V(1,mn(6,cq-14)):
					if l in R and 16+l>=L>=ab(16-l)and(16+l==L or ab(16-l)==L or(16+l-L)&1):nb(Ja,R[l],16,l,cq,Z,tL=L,czb=x,cub=G)
				if x is not bs:
					for i in ac:
						for p in V2:_fd(Z[L][i][p],x[L][i][p],L,G[L][i][p])
					x=G=bs
				mL,sL=(y,ae)if L==16 else(mH(L,ac,u)if(L<=19 and u is not bs)else(bs,.0));yw=Kp[L]/(3<<L);sw=O*mx(.0,K['Rl'][L])/(3<<L)
				for i in ac:
					G_=Z[L][i];zi=km[i];g0,g1=G_
					if L==16:
						B_,D_,ps,(m0,m1)=bw[16,i],dh[16,i],p6(i),mL[i]
						for r in V(1<<16):kc=km[D_[r]];G_[B_[r]>0][r]+=O*(zi+kc)*yw;G_[ps[r]][r]+=1.5*zi*kc*sw;ah=1.5*zi*kc*sL;g0[r]+=ah*m0[r];g1[r]+=ah*m1[r]
					else:
						hw=.5*yw;W_,X_,Y_,Zs,_=ds(L,i,1);cz=1<<Zs;kt=(km[(i+L)%3],km[(i+L+1)%3],km[(i+L+2)%3]);kL=[[kt[(c+qw[lo])%3]for lo in V(cz)]for c in V3];yv=[AR('d',[O*(zi+k)*hw for k in kL[c]])for c in V3];sv=[AR('d',[1.5*zi*k*sw for k in kL[c]])for c in V3];ys=[AR('d',mp(oA,yv[c],sv[c]))for c in V3];m0,m1=mL[i]if mL else(bs,bs);mc=[AR('d',[1.5*zi*k*sL for k in kL[c]])for c in V3]if m0 is not bs else bs;n0,n1=[mn(X_[c])for c in V3],[mx(X_[c])for c in V3];Nq=[{}for _ in V3]
						for c in V3:
							for lo,v in en(X_[c]):Nq[c].setdefault(v,[]).append(lo)
						ay={}
						for C_ in V(1<<(L-Zs)):
							M_,yc,ad,b0=W_[C_],Y_[C_],qw[C_]%3,C_<<Zs;b1=b0+cz;y_=yv[ad]
							if M_>-n0[yc]:d0,d1=y_,ys[ad]
							elif M_<-n1[yc]:d0,d1=ys[ad],y_
							else:
								az=(yc,ad,M_)
								if(aA:=ay.get(az))is bs:N_,s_,rm=X_[yc],sv[ad],oR(-M_);aA=ay[az]=AR('d',mp(oA,y_,mp(a0,s_,mp(oL,N_,rm)))),AR('d',mp(oA,y_,mp(a0,s_,mp(oL,rm,N_))))
								d0,d1=aA
								for lo in Nq[yc].get(-M_,()):G_[nz(L,i,b0|lo)>0][b0|lo]+=sv[ad][lo]
							if m0 is not bs:
								m_=mc[ad]
								if any(s0:=m0[b0:b1]):d0=mp(oA,d0,mp(a0,m_,s0))
								if any(s1:=m1[b0:b1]):d1=mp(oA,d1,mp(a0,m_,s1))
							g0[b0:b1]=AR('d',mp(oA,g0[b0:b1],d0));g1[b0:b1]=AR('d',mp(oA,g1[b0:b1],d1))
				del mL
			for i in ac:
				for p in V2:_zx(L,Z[L][i][p],x[L][i][p]if x else bs,G[L][i][p]if G else 0,i,p)
			del Z,x,G
			for sa in S.values():
				for t in sa:
					if t[1]in ac:t[4][2].clear()
		for an in R.values():cL(an)
		if F6 is not bs:cL(F6)
		if L==16:
			y=bs
			for _i in V3:bw.pop((16,_i),0);dh.pop((16,_i),0)
		if L==19:
			u=bs;_w.clear()
			for _k in V(1,5):R.pop(_k,bs)
			gc.collect()
	t=(su(16+mx([v for b,v in FP.items()if type(b[0])is tuple and b[0][0]==g]or[0])for g in V(1,bn+1))+bn+40+mx(v for b,v in FP.items()if type(b[0])is tuple and b[0][0]=='Z'))*2.**-53*1.01;assert t<1e-9;EP['t']=t;del D,P,J,S,R,u,F6,J6,y;gc.collect();return[h[i]*cs[i]for i in V3],cs,j,bc,k,RX,M0,MUB,P13
def le(i,k=72):
	d,A,a=22*k+1,11*k,K64[i];H=[_f(-a)[1]];e=fn(k+2)-fn(k+1);assert 27-e<0;f=iP(27-e)[1];assert f<.85;C=[[.0]*d for _ in V3];C[i][A]=1.
	for L in V(1,k+1):
		Q=1 if(L-1)%2==0 else-1;g=[[.0]*d for _ in V3];B,D=A-11*(L-1),A+11*(L-1)+1
		for c in V3:
			E=C[c][B:D]
			if not any(E):continue
			for j in(1,2):M=(c+j)%3;h=g[M];b=B+Q*(ni[M]-ni[c]);h[b:b+ln(E)]=mp(oA,h[b:b+ln(E)],E)
		C=g;N=-4*fn(L)-a;B,D=A-11*L,A+11*L+1;T=[_f(4*(x-A)+N)[1]for x in V(B,D)];S=[x+y+z for x,y,z in zp(C[0][B:D],C[1][B:D],C[2][B:D])];H.append(oS(mp(oA,S,S[::-1]),T))
	return(aB(H)+_f(64*(k+2)+4*(11*(k+1)-fn(k+1))-a)[1]/(1.-f)*e2)*e2+1e-18
def wg():
	O=iL(iV(Fr(1,10**16)))[0];D={}
	for L in ZL:
		D[L]=11*L-fn(L);assert-O+D[L]/16.>mx(K64)/64.
		if L<13:
			for i in CI(L):
				for p in V2:sC(L,i,p,*kq[L,i,p],e1[i])
	b,a,d,c=[v[:]for v in WG];j=[bg[i]+tq[i]for i in V3]
	for(i,L),e in pg.items():b[i]+=e*(-O+D[L]/16);a[i]+=e*(ab(O)+ab(D[L])/16);c[i]+=e
	for i in V3:P=_f(-K64[i])[0];A=e6-bo(mx(bg[i],P));b[i]+=bg[i]*A;a[i]+=ab(bg[i]*A);c[i]+=mx(bg[i]-P,.0)
	if not EN:return{'p':(b,a,d,c,tR),'eB':aC(W3,su(a)+su(mp(ab,b))+su(d)+su(c)+su(tR)+1e1)+e6,'ET':EP['t'],'M18':mx(MUB[18],MUB[19])}
	for i in V3:b[i]+=ZC[0][i];a[i]+=ZC[1][i];d[i]+=ZC[2][i];c[i]+=ZC[3][i]
	g=math.ceil((11*cq+fn(cq))/16.)+1;assert-400<=-11*cq-fn(cq)and 11*cq<=260 and mx(K64)/64.<50>g;Q=mx(EP['t'],ZC[5]);assert NEG[0]>0.01;k=[b[i]+a[i]*e5+g*Q*ZC[2][i]+1e-13 for i in V3];h=[1-j[i]*(1-Q-e4)+e5 for i in V3];assert all(0<v<.1 for v in h);F=[SP[2][i]+c[i]*e2+e7 for i in V3];assert rs>20 and mx(F)<1+6e-6;f=[1+k[i]+(K64[i]/64.)*h[i]+ir[i]+bo(F[i])+e6+e5 for i in V3];assert all(v>0 for v in f);return{'h':.5*(su(K['Wh'][i]*f[i]for i in V3)-rs/16)+e5,'eh':aC(W3,su(a)+su(ab(v)for v in f)+1e1)+e6,'Q':Q,'FZ':F}
def eC(RX,kd,bg,tq,pg,et,FZ,M0,MUB,P13):
	Fe,Fi,Re,Ri,ea=RX;Wh,Wl,Y,X=K['Wh'],K['Wl'],K['B_lo'],K['B_hi'];cQ=su(Y[i]**2*mx(.0,Y[(i+1)%3]-X[(i+2)%3],Y[(i+2)%3]-X[(i+1)%3])**2/(4*Wh[i]*_LN2H)*e3 for i in V3);Ef,e=1.-et-e4,1.-ea-e4;cv=[2./(3.*Wh[i])*(1-e4)for i in V3];mu=[1.-Ef*e3*(bg[j]+tq[j]-su(v for k,v in pg.items()if k[0]==j))+e5 for j in V3];al,ah,nl,nh=[(1-X[i])*Y[i]/Wh[i]*e3 for i in V3],[(1-Y[i])*X[i]/Wl[i]*e2 for i in V3],[2*Kt/9/Wh[i]*e3 for i in V3],[2*Kh/9/Wl[i]*e2 for i in V3];Qm=[mn(al[j],nl[j])for j in V3];assert all(X[t]<.5 for t in V3)and 1+2*mx(Wh)/mn(Wl)<3.2;CL=[(L,s,r)for L in V(1,7)for s in V2 for r in(V(1<<L)if L<5 else(-1,))];mq=[mu[j]+su(_f(4*(c0[r>>sh]+c1[cc[r>>sh]][r&mk]-fn(L))-K64[j])[1]for L in V(1,7)for s in V2 for c0,c1,cc,sh,mk in(ds(L,j,1 if s else-1),)for r in V(1<<L))*e2 for j in V3]
	def gk(i,f,c=-1,zp=zp,dh=dh,aB=aB):L,s,q=f;A,B=kd.get((L,i,s),((),()));return Ef*cv[i]*aB(v for r,v in zp(A,B)if(c<0 or dh[L,i][r]==c)and q in(-1,r))*e3
	Pf=[{f:gk(j,f)for f in CL}for j in V3];Ml,Mh,h={},{},_d(dict)
	for i in V3:
		for f in CL:
			L,s,q=f;m=[[.0]*4 for _ in V3]
			for r in((q,)if q>=0 else V(1<<L)):c_=dh[L,i][r];m[c_][0]+=Fe[L][i][s][r];m[c_][1]+=Fi[L][i][s][r];m[c_][2]+=Re[L][i][s][r];m[c_][3]+=Ri[L][i][s][r]
			te=ti=.0
			for c_ in V3:
				v0,v1,v2,v3=m[c_]
				if v0+v1+v2+v3==0:continue
				D,E,F,G=v0*e/X[i]*e3,v1*e/X[i]*e3,3.*v2*e*e3,3.*v3*e*e3;Ml[i,f,c_]=(D,E,F,G);H=mx(.0,gk(i,f,c_)*(1+e5)+mu[i]-(al[i]*(D+E)+nl[i]*(F+G)));Mh[i,f,c_]=((D+H/al[i])*e2,(E+H/al[i])*e2,(F+H/nl[i])*e2,(G+H/nl[i])*e2);te+=D+E;ti+=F+G
			h[i][0][f],h[i][1][f]=te,ti
	Ug=[{f:mx(.0,Pf[j][f]*(1+e5)-al[j]*h[j][0][f]-nl[j]*h[j][1][f])/Qm[j]*e2 for f in CL}for j in V3];Yd=[{f:h[j][0][f]-h[j][1][f]for f in CL}for j in V3];mQ=[mu[j]/Qm[j]*e2 for j in V3];ak=[[]for _ in V3]
	for k_,P in Ml.items():
		if su(P)>1e-8:ak[k_[2]]+=k_,
	Tl=[[Y[j]/(1-Y[c])*e3 if j!=c else.0 for j in V3]for c in V3];Th=[[X[j]/(1-X[c])*e2 if j!=c else.0 for j in V3]for c in V3];an=lambda M,l,p,A,f:((M[0]*l*A[0]+M[1]*p*A[2])*f,(M[0]*l*A[1]+M[1]*p*A[3])*f,(M[2]*l*A[0]+M[3]*p*A[2])*f,(M[2]*l*A[1]+M[3]*p*A[3])*f);ao={};ap=lambda v:(y:=v*.6931471805599453)+y*y/2+y**3/6+y**4/23
	def mkc(G,H):
		J=[j for j in V3 if j!=G];e_=[(Tl[G][j],Th[G][j])for j in J];g=[H*su(t)/2+(1-H)/2 for t in e_];q=su(g);b=[aa(Dc(w/q/((X[G]*X[j]+Kh/9)/Wl[G]*e2)).ln()/LD)-e6 for w,j in zp(g,J)];r=[aa(Dc(w/q/((Y[G]*Y[j]+Kt/9)/Wh[G]*e3)).ln()/LD)+e6 for w,j in zp(g,J)];h=[]
		def ev_(j,l,c,su=su,mx=mx,ab=ab,mp=mp):b=Pf[j];a=su(b[f]*l[f]for f in CL);return a+(bg[j]*Ef+mu[j])*c-e7,a+mu[j]*mx(.0,*l.values())+e7,su(Yd[j][f]*l[f]for f in CL),su(Ug[j][f]*ab(l[f])for f in CL)+mx(mp(ab,l.values()))*mQ[j]-c*(bg[j]+mu[j])/Qm[j]+e7
		for k,j in en(J):
			S=Pf[j];c=(al[j]+ah[j])/2;D=(H*su(e_[k])/2*(1-c)-(1-H)*c/2)/g[k];m=su(S.values());s=-1e9;i={f:-1e-11 for f in CL}
			for n in(.0,.002,.005,.01,.016,.024,.032):
				if n==0:l={f:-1e-11 for f in CL}
				else:
					x={f:mx(-n,mn(n,D*Yd[j][f]/S[f]))if S[f]>1e-10 else.0 for f in CL};u=su(S[f]*x[f]for f in CL);o=(u+mq[j]*mx(.0,*x.values()))/(m+mq[j])+1e-11
					if o<0:o=u/m+1e-11
					l={f:bo((1.+v)/(1.+o))for f,v in x.items()}
					if mx(mp(ab,l.values()))>=.05:continue
					d={f:ap(v)for f,v in l.items()};y=su(S[f]*d[f]for f in CL)+mq[j]*mx(.0,*d.values())
					if y>=-1e-14:E=mx(1e-10,y/m*2.);l={f:v-E for f,v in l.items()}
				if mx(mp(ab,l.values()))>=.05:continue
				A,_,yv,rv=ev_(j,l,mn(.0,b[k]+mn(.0,*l.values()))-b[k]);t,T_=e_[k];B=mn((H*t+(1-H)/2)*A,(H*T_+(1-H)/2)*A)+mn((H*z*(1-a)-(1-H)*a/2)*v for z in(t,T_)for a in(al[j],ah[j])for v in(yv-rv,yv+rv))
				if B>s:s=B;i=l
			assert mx(mp(ab,i.values()))<.05;d={f:ap(v)for f,v in i.items()};assert su(S[f]*d[f]for f in CL)+mq[j]*mx(.0,*d.values())+1e-15<0;h+=i,
		C=mn(.0,*(b[k]+mn(.0,*h[k].values())for k in V2));F=mx(mx(ab(b[k]),ab(r[k]))+mx(ab(C-b[k]),mx(mp(ab,h[k].values())))for k in V2);C0=C1=H0=H1=.0;ps=[]
		for k,j in en(J):(t,U),Z,G=e_[k],b[k],r[k];d_,e__,g_,h_=ev_(j,h[k],C-Z);C0+=.5*(Z+d_);C1+=Z*((t if Z>=0 else U)-.5)+d_*((t if d_>=0 else U)-.5);H0+=.5*(G+e__);H1+=G*((U if G>=0 else t)-.5)+e__*((U if e__>=0 else t)-.5);I,L=-.5*ah[j],t*(1-ah[j])+.5*ah[j];M,N=-.5*al[j],U*(1-al[j])+.5*al[j];P,R=g_-h_,g_+h_;ps+=[(P*(I if P>=0 else M),P*(L if P>=0 else N),R*(I if R>=0 else M),R*(L if R>=0 else N),P*(M if P>=0 else I),P*(N if P>=0 else L),R*(M if R>=0 else I),R*(N if R>=0 else L))]
		(u0,u1,w0,w1,U0,U1,W0,W1),(x0,x1,y0,y1,X0,X1,Y0,Y1)=ps;Wf=lambda p:C0+p*C1+mn(u0+p*u1,w0+p*w1)+mn(x0+p*x1,y0+p*y1);T=lambda p:H0+p*H1+mx(U0+p*U1,W0+p*W1)+mx(X0+p*X1,Y0+p*Y1);return Wf,F,Wf(.0),T(.0),Wf(1.),T(1.)
	def evl(m,k,l,n,o,mn=mn,mx=mx):
		if k+l<1e-10 or(c:=k/(k+o)*e3)>(d:=mn(1.,n/(n+l)*e2+1e-15)):return(.0,)*6
		b=m,int(round(.5*(c+d)*200));e_,f,g,h,i,j=ao.get(b)or ao.setdefault(b,mkc(m,b[1]/200.));a=mn(e_(c),e_(d));return(.5*(k+l)*a,f,mn(.0,g),mx(.0,h),mn(.0,i),mx(.0,j))if a>0 else(.0,)*6
	def slv(A,w,B,x,y,E,mx=mx,mn=mn):
		e_,f=Wl[w]*al[w],Wl[w]*nl[w];n,o=(e_*x[0]+f*x[2])*e3,(e_*x[1]+f*x[3])*e3;e_,f=Wh[w]*ah[w],Wh[w]*nh[w];h=evl(B,n,o,(e_*y[0]+f*y[2])*e2,(e_*y[1]+f*y[3])*e2)
		if A>=5 or E>(2 if A==1 else 1)or n+o<1e-4:return h
		i=b=j=k=l=m=.0;p=6 if A==1 else 4
		for c in V3:
			if c==w:continue
			for d,g,_ in ak[c]:
				if g[0]>p:continue
				a=an(Ml[d,g,c],Tl[c][w],.5,x,1.-1e-13)
				if(Wl[d]*(al[d]*(a[0]+a[1])+nl[d]*(a[2]+a[3])))*e3<2e-6:continue
				q,r,s,t,u,v=slv(A+1,d,B,a,an(Mh[d,g,c],Th[c][w],.5,y,1.+1e-13),g[0]);i+=q;b=mx(b,r);j=mn(j,s);k=mx(k,t);l=mn(l,u);m=mx(m,v)
		return(i,b,j,k,l,m)if i>h[0]else h
	I=N=Q=R=S=g=.0
	for(i,f,c_),P in Ml.items():r0,r1,r2,r3,r4,r5=slv(1,i,c_,P,Mh[i,f,c_],f[0]);I+=r0;N=mx(N,r1);Q=mn(Q,r2);R=mx(R,r3);S=mn(S,r4);g=mx(g,r5)
	I=I*(1-1e-9)-1e-12;dW=mx(R-Q,g-S)*e2;Zl=[(bg[i]+tq[i]-su(v for k_,v in pg.items()if k_[0]==i))*e3 for i in V3];Zh=FZ[:];assert all(Zl[i]>.99 and Zh[i]<1+6e-6 and bg[i]>_f(-K64[i])[1]for i in V3);eL,eH,M12=[bs],[bs],.0
	for L in V(1,13):
		fL=fn(L);tL,tH=_d(lambda:bs),_d(lambda:bs)
		for i in V3:
			Ki=K64[i]/64.
			for s in V2:
				c0,c1,cc,sh,mk=ds(L,i,1 if s else-1);pm={r:v*cv[i]for r,v in zp(*kd[L,i,s])};aL,aH=[.0]*(1<<L),[.0]*(1<<L)
				for r in V(1<<L):
					ph=c0[r>>sh]+c1[cc[r>>sh]][r&mk];bl,bh=_f(4*(ph-fL)-K64[i]);pv=pm.get(r,.0);aL[r]=-bo(mx(pv,bh))-e6;aH[r]=-bo(mx(pv,bl))+e6
					if pv>bl:M12=mx(M12,bo(mx(pv,bh))+e6+(fL-ph)*.0625+Ki)
				tL[i][s],tH[i][s]=aL,aH
		eL+=tL,;eH+=tH,
	def rf_(d,f,g,c,i,h,mn=mn):
		if(f^((d-1)&1))!=i:return d+c,f,(g<<c)|h
		for k in V(mn(d,c)):
			a=(g>>k)&1
			if a==((h>>(c-1-k))&1):b=c-k-1;return d+c-2*k-1,f,(((g>>(k+1))<<1)|(1-a))<<b|(h&((1<<b)-1))
		return(0,0,0)if d==c else((d-c,f,g>>c)if d>c else(c-d,i^(d&1),h&((1<<(c-d))-1)))
	Qh=[[(X[a]*X[b]+Kh/9)/Wl[a]*e2 if a!=b else.0 for b in V3]for a in V3];Ql=[[(Y[a]*Y[b]+Kt/9)/Wh[a]*e3 if a!=b else.0 for b in V3]for a in V3];aE=bo(mn(Ql[a][b]for a in V3 for b in V3 if a!=b)/mx(Qh[a][b]for a in V3 for b in V3 if a!=b)**2*e3)-e6;T=[bg[i]*Ef*e3 for i in V3];d=[bg[i]*(1+1e-10)+mu[i]for i in V3];ag=mx(d);af=mx(mx(su(Wh[j]*d[j]/(1-X[j])for j in V3 if j!=i)/(1-X[i])for i in V3),mx(9./(4.*Kt)*su(Wh[j]*d[j]for j in V3 if j!=i)for i in V3),mx(Wh[j]*d[j]/mn((1-Y[j])*Y[j],2.*Kt/9.)for j in V3))*e2;assert af<2e-5 and ag<.01 and mn(-bo(Qh[a][b])-e6 for a in V3 for b in V3 if a!=b)>.9971;lq=[-bo(bg[i]/Zl[i])-e6 for i in V3];U=-(mn(-bo(Qh[t][i]*Qh[i][t]*e2)-e6 for t in V3 for i in V3 if t!=i)+mn(lq)-.9967)+.1;n=[[[]for _ in V(10)]for _ in V3];o=[[[]for _ in V(10)]for _ in V3];W=[[(1-Y[t])*X[t]*e2 for t in V3],[2*Kh/9*e2 for t in V3]]
	for L in V(1,10):
		for O in V3:
			for s1 in V2:
				e0,e9=eL[L][O][s1],eH[L][O][s1]
				for r1 in V(1<<L):
					t=dh[L,O][r1];fe,fi,re,ri=Fe[L][O][s1][r1],Fi[L][O][s1][r1],Re[L][O][s1][r1],Ri[L][O][s1][r1];u0,u1=((1-X[O])*fe+2*Kt/3*re)*e*e3,((1-X[O])*fi+2*Kt/3*ri)*e*e3;v0,v1=(fe+fi)*e*e3/X[O],3.*(re+ri)*e*e3
					if u0 or u1:n[t][L]+=(O,s1,r1,u0/W[0][t],u1/W[1][t],-e0[r1],-e9[r1]),
					if v0 or v1:o[O][L]+=(s1,r1,v0,v1,-e0[r1],-e9[r1]),
	bt={};mM=.0
	for t in V3:
		p0=aq=ar=p3=d0=d1=d2=d3=.0;lz,lZ=bo(Zl[t])-e6,bo(Zh[t])+e6
		for L1 in V(1,10):
			for L2 in V(1,mn(10,13-L1)):
				for O,s1,r1,aw,ax,Z1,z1 in n[t][L1]:
					for s2,r2,ay,az,Z2,z2 in o[t][L2]:
						Lm,sm,rm=rf_(L1,s1,r1,L2,s2,r2)
						if 1<=Lm<=12:
							vL,vH=-eH[Lm][O][sm][rm]+lz-Z1-Z2,-eL[Lm][O][sm][rm]+lZ-z1-z2
							if vL>U and vH<=8.:mM=mx(mM,vH);q0,q1,q2,q3=aw*ay,aw*az,ax*ay,ax*az;p0+=q0;aq+=q1;ar+=q2;p3+=q3;d0+=q0*vL;d1+=q1*vL;d2+=q2*vL;d3+=q3*vL
		bt[t]=[(p0*e3,d0),(aq*e3,d1),(ar*e3,d2),(p3*e3,d3)]
	Ke=mx(1.1,mx(-bo(Ql[t][i]*Ql[i][t]*e3)+e6 for t in V3 for i in V3 if t!=i)+mM);p1,p2,C=N+4*dW,2.*N+5*dW,.0;rC=[.0]*3
	for i in V3:
		au,aj=mn(.5,mn(Tl[i][t]for t in V3 if t!=i)),mx(.5,mx(Th[i][t]for t in V3 if t!=i));g_=(1.-3.*af)*(aE+lq[i])-p1;b_=999.;c_=1.
		for t in V3:
			if t==i:continue
			h_=-bo(Qh[t][i]*Qh[i][t]*e2)-e6
			for a_,d_ in bt[t]:b_=mn(b_,(1.-3.*af)*.9967+(1.-af)*(a_*(h_+lq[i]-.9967)+d_)-p2);c_=mn(c_,a_)
		rr=1. if bg[i]<1e-8 else 3.*af+aj*(1.-(1.-af)*c_);assert 0<rr<=1;rC[i]=rr;sl=mn((1-au)*g_+au*b_,(1-aj)*g_+aj*b_)-36.*af+rr*(bo(rr)-e6);assert sl>0;C+=Wl[i]*(bg[i]/Zh[i]*e3*(1.-rr)/_LN2H*(1.-3.2*ag)+T[i]*sl)/2.
	assert mx(T)<3e-7;c123=C*(1-1e-9)-1e-12
	def rv(L,i,r):
		c=i;cl=[c]
		for k in V(L):c=(c+((r>>(L-1-k))&1)+1)%3;cl+=c,
		cl.reverse();rr=0
		for k in V(L):rr=(rr<<1)|(((cl[k+1]-cl[k])%3)-1)
		return cl[0],rr
	pW=lambda L,i,s,r:(lambda c0,c1,cc,sh,mk:c0[r>>sh]+c1[cc[r>>sh]][r&mk])(*ds(L,i,1 if s else-1));Mb=mx(M12,*MUB[13:18],ZC[6]);M6=mx(MUB[16],MUB[17],ZC[6]);qL={k_:-bo(v)-e6 for k_,v in P13.items()};qH={k_:-bo(v)+e6 for k_,v in P13.items()};Yr=[{(0,0,0):1.-X[j]}for j in V3]
	for j in V3:
		for L in V(1,10):
			for s in V2:
				fe,fi=Fe[L][j][s],Fi[L][j][s]
				for r in V(1<<L):
					if(v:=(fe[r]+fi[r])*e*e3)>1e-10:Yr[j][L,s,r]=v
	Xl=[{(i,0,0,0):1.-X[i]}for i in V3]
	for i in V3:
		for(L,s,r),v in Yr[i].items():
			if L:i0,rr=rv(L,i,r);Xl[i][i0,L,s^(L&1),rr]=v
	Xs=[sorted([(k_,v,pW(k_[1],k_[0],k_[2],k_[3])if k_[1]else 0)for k_,v in Xl[i].items()],key=lambda z:-z[1])for i in V3];Ys=[sorted([(k_,v,pW(k_[0],j,k_[1],k_[2])if k_[0]else 0)for k_,v in Yr[j].items()],key=lambda z:-z[1])for j in V3];Me=[[[]for _ in V3]for _ in V(14)];Ms=[[[]for _ in V3]for _ in V(14)]
	for a_ in V(1,14):
		for i in V3:
			bw_,dh_,m_=bw[a_,i],dh[a_,i],M0[a_][i]
			for r in V(1<<a_):
				if(v:=m_[r])>1e-13:s=1 if bw_[r]>0 else 0;Me[a_][dh_[r]]+=(i,s,r,v),;Ms[a_][i]+=(s,r,v),
	gp={}
	for a_ in V(1,13):
		for b_ in V(1,14-a_):
			for d_ in V3:
				for i,s1,r1,v1 in Me[a_][d_]:
					for s2,r2,v2 in Ms[b_][d_]:
						Lm,sm,rm=rf_(a_,s1,r1,b_,s2,r2)
						if 1<=Lm<=10 and sm!=(1 if bw[Lm,i][rm]>0 else 0):k_=i,Lm,rm;gp[k_]=gp.get(k_,.0)+v1*v2
	del Me,Ms;vs=set();ob=[];dl=at['delta'];dL,dH=(1.-dl)**2*e3,(1.+dl)**2*e2
	for(i,Lm,rm),mv in gp.items():
		if(i,Lm,rm)in vs:continue
		j,rr=rv(Lm,i,rm);cp=j,Lm,rr;vs|={(i,Lm,rm),cp};tm=mv+(gp.get(cp,.0)if cp!=(i,Lm,rm)else.0)
		if tm>1e-9:ob+=(tm,(i,Lm,rm),cp),
	ob.sort(reverse=True);lH=[-bo(rC[i]*bg[i])+e6+12.01+4.*N for i in V3];mK=mx(K64)/64.;l0=[-Ke-bo(Zh[i])-e6-4.*N for i in V3];qLg,qHg=qL.get,qH.get
	def evG(i,Lm,rm,th):
		j=dh[Lm,i][rm];sp=1 if bw[Lm,i][rm]>0 else 0;sm=1-sp;pp=pW(Lm,i,sp,rm);Wm=mx(Mb+4.5*Lm-pp*.125,Ke+1e-4+mK+2.25*Lm-pp*.125+4.*N,mx(lH));XL,YL=Xs[i],Ys[j];pc=ec=lc=.0;y0=YL[0][1]
		for(i0,Lx,sx,rx),vx,px in XL:
			if vx*y0<th:break
			Ki=K64[i0]/64.;Lo1,so1,ro1=(Lm,sm,rm)if Lx==0 else rf_(Lx,sx,rx,Lm,sm,rm);Ln1,sn1,rn1=(Lm,sp,rm)if Lx==0 else rf_(Lx,sx,rx,Lm,sp,rm)
			for(Ly,sy,ry),vy,py in YL:
				if(p:=vx*vy)<th:break
				Lo,so,ro=(Lo1,so1,ro1)if Ly==0 else((Ly,sy,ry)if Lo1==0 else rf_(Lo1,so1,ro1,Ly,sy,ry));Ln,sn,rn=(Ln1,sn1,rn1)if Ly==0 else((Ly,sy,ry)if Ln1==0 else rf_(Ln1,sn1,rn1,Ly,sy,ry));pc+=p;lc+=p*(Lx+Ly);bo_=Ki+(fn(Lo)-(px-pp+py))*.0625;bn_=Ki+(fn(Ln)-(px+pp+py))*.0625
				eo=l0[i0]if Lo==0 else(eL[Lo][i0][so][ro]if Lo<=12 else(mn(bo_,qLg((i0,Lo,so,ro),bo_))if Lo<=15 else bo_-(M6 if Lo<=19 else.0)))
				en_=lH[i0]if Ln==0 else(eH[Ln][i0][sn][rn]if Ln<=12 else(mn(bn_,qHg((i0,Ln,sn,rn),bn_))if Ln<=15 else bn_))
				ec+=p*(eo-en_)
		return ec-(1.-pc)*Wm-2.25*mx(.0,eR[i]+eR[j]-lc)-(.1+5.*dW)
	cd=[]
	for ix,(_,g1,g2) in en(ob[:110]):
		th=2e-7 if ix<15 else(8e-7 if ix<50 else 2.5e-6);m1=gp.get(g1,.0);n1=evG(*g1,th);m2,n2=(gp.get(g2,.0),evG(*g2,th))if g2!=g1 else(.0,.0)
		if(m1*n1+m2*n2)>.1*(m1+m2):cd+=(g1,g2,m1,m2,n1,n2),
	ps=su((m1+m2)*dH for _,_,m1,m2,_,_ in cd);Mm=mx(X[c]-2.*Kt/9. for c in V3)*e2;assert Mm<.15;oB,oM=1./(1.-mx(X)),1./(1.-Mm*Mm);Pb=(7.*af+ps*oM*(1.+(1.+Mm*Mm+4.*Kh/9.*Mm)*oM))*e2;mR=mx(eR);bL=ps*(oM*(mR+10.)+2.*mR*oB*Mm*oM*oM);lr=mx(-bo(rC[i]*bg[i]/Zh[i])+e6 for i in V3);ef=lambda g:(mK+2.*Ke+2.*lr+24.02+Mb+4.5*g[1]+16.*N)*Pb+2.25*((7.*af+ps*oM*oB)*(eR[g[0]]+eR[dh[g[1],g[0]][g[2]]])+bL+eR[dh[g[1],g[0]][g[2]]]*ps*oM);cM=su(mx(.0,.25*(m1*dL*(n1-ef(g1))+(m2*dL*(n2-ef(g2))if g2!=g1 else.0)))for g1,g2,m1,m2,n1,n2 in cd);return cQ,c123,I,cM*(1.-1e-9)-1e-12
def run(G):
	a=globals();a.update(G);a['FT']=[[9,1],[11,1],[15,12],[16,6],[17,6],[18,5],[20,4],[22,1]];a['K64']=[2367,2365,2366]
	if EN:a['ir'],a['eR']=SP[1],SP[3]
	else:a['ir'],_,a['eR']=je()
	a['iu']=2.**-(42. if EN else 39.);a['cq']=ac['lm'];a['bn']=ac['eg'][0]if EN else ac['eg'][1];a['fn']=lambda L:su(c*mx(L-q,0)for q,c in FT);a['S6']=[[_f(4*v-K64[i])[0]for v in V(-400,261)]for i in V3];a['rf']=math.frexp;a['WG']=[[.0]*3 for _ in V(4)];a['zB']=lambda e,k=[0,1,2]:{L:[[[0]*(1<<(L-6))for _ in V2]if c in k else bs for c in V3]for L in e};a['zU']=lambda e:{L:[[0,0]for _ in V3]for L in e};a['cL']=lambda c:[[t[2].clear()for t in r if t[2]]for r in c];a['ZB']=ac['zb'];a['ZL']=V(1,ZB+1)if EN else V(ZB,cq+1);a['CI']=lambda L:[i for i in V3 if L-ZB or ac['ze'][i]==EN];a['NEG']=[9e9];a['bg'],a['e1'],a['kq'],a['pg'],a['tq'],l,M0,a['MUB'],P13=tk();G.pop('ft',0);a.pop('ft',0);a['ZC']=ac['zc'];a['tR']=tq[:]
	if EN:a['tq']=[tq[i]+ZC[4][i]for i in V3]
	n=wg();o=eC(l,kq,bg,tq,pg,n['Q'],n['FZ'],M0,MUB,P13)if EN else 0;G.pop('bw',0);a.pop('bw',0);assert PH in('entropy','geometry');d=K['Gl'];B=Fr(ac['gn'],ac['gd']);C=Fr(ac['cn'],ac['cd']);assert K['ab']-K['ex']['nu']>Fr(1,10**10)and at['delta']<4.3e-9 and Fr(d)>Fr(3877189,10**6)and 9*C*C*B<1;T=10**12;A=lambda x:int(Fr(x)*T);R={'phase':PH,'all_passed':True,'c':str(C),'gamma':str(B),'G_e12':A(d)}
	if EN:h,b,j,cm=o;g=Fr(n['eh']).limit_denominator(T)+Fr(1,10**12);assert Fr(n['eh'])<g;f=Fr(n['h'])+g-Fr(h)-Fr(b)-Fr(j)-Fr(cm);assert g<1e-7 and f<B*Fr(d);R.update(cQ_e12=int(h*T),c123_e12=int(b*T),c4_e12=int(j*T),cM_e12=int(cm*T),net_e12=int(-(-f*T//1)),epsh_e12=int(-(-g*T//1)),gmarg_e12=A(B*Fr(d)-f))
	else:
		M,m=bb['mg'],ac['fl'];assert bb['rs']<1e-12 and bb['es']>Fr(2,10**7)and bb['em']>Fr(6,10**7)and all(M[k]>v for k,v in m.items())and all(M[k]>0 for k in'q1 pU spa0 pmax prow chi_a2 chi_a ds1 ds2 cup z_h7 rbez CD3 pm_CD u_min pcoef tau_min epar s0 hgeom'.split());assert rs>=SP[0]and all(ir[i]<=SP[1][i]and le(i)<=SP[2][i]and eR[i]<=SP[3][i]for i in V3);P,e=n['p'],n['eB'];assert n['ET']<=ZC[5]and n['M18']<=ZC[6]and all(P[k][i]+e<=ZC[k][i]for k in V(4)for i in V3)and all(P[4][i]-e>=ZC[4][i]for i in V3);R.update(pole_e12=A(M['pmin']),piv_e12=A(M['mpiv']),long_e12=A(M['plong']),qf_e12=A(M['Qf']),pdet_e12=A(M['pdet']))
	pr(json.dumps(R,sort_keys=True))
