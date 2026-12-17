import base64,json,runpy,sys,zlib;from fractions import Fraction as F;from hashlib import sha256;from pathlib import Path;k=Path('/snapshot/files')
if not k.is_dir():k=Path(__file__).resolve().parent
SHA='d0aa36032db1cb4fded4ad502a8baa32b05de3dc4422e1519ce6cac521e74646';LOCK='eb68ab8dc47bacbae862d034aebad96261d4a15c4254c26952e0af6ebf8fc16f';KEYS='T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up p_closure_lo p_bridge_lo p_pair_cert p_pair_lo c_cert b_cert L_plus_d'.split();VALUES='-88753/250000 11954057667/100000000000 24980549191/50000000000 19984475229/40000000000 9839011/1000000000000 34107/50000000000 191839/1000000000000 1329/125000000000 70823/25000000000 384009/1000000000000 9613/250000000000 19450809/50000000000 11955129051/100000000000 11994030669/100000000000 86174107599/1000000000000000 100604569/500000000000 3285849673/1000000000000 101184481/1000000000000 11939804669/100000000000 224227/500000000000 46901844017282324249/8954853501750000000'.split();PA=4265276734924304234484439828068;PB=261184394631723572134898476911;FS=181220418977008472918
def c(a,b):
 if not a:raise ValueError(b)
EDGES=[-84,-10,2,9,17,25,35,45,57,70,84,101,120,139,155,174,194,254,264];EXPECTED=[[int(t,36)for t in h.split()]for h in zlib.decompress(base64 .b85decode('c-kFSSF-CM4Bd*C02mBRRzr0GT&Omyf83X^OeScgqf?})jB}D~ZRGQx%jf{>q?SW{2o(qJK09A5HrK?%HMjdo?R{Y?=xWm}9&+WB%c{2MNNN-G-x}A2BWkXLNx7~QRBPDK{vGRmzI$t63TWrH@4IIvWIE#sKF>nHu6ecgQ|w{ul))wee`3E8au@hvK|7UzvUS7H*)Dpz#wYyNS<mn6q+}cJfmFPM=~G%?OxiBCgSd@s6Jm3vz1`WKwmpo!v`h*g`SgeG7Siqctd-MD`RSO5poPVtKnj?eh*{q@1Wmg@G0<xw2-8==Ltfo`2+g}rI9b*VL3JSL&vNu1scnmy!1&d~0H$S;PnyIYx~oh6J`P1sot)9B38JF#3l;{#`N<0;JavzNZpu`O@C%*qc+yD_ncJL0N;V&DAgkRRl?BR!bg(ypNjRJ#R4DcFZ($T*6TG15`RU0n<PO)E@dVe35<A;doL+zI?(EiSE&bffyb!Xk-A#uf#}}Qm`&QX&Twdy}ro2<Al)J2s%LCq5O$YRwGDm?IyMcXo1}2isE9Jg?w$^n86O8kd6?$yZQncBDX`$cp9kUiv!1FR+9vHmHp1dsEF6|fCw0d6UR${t0nbP{>(iQ{Bhb^4Xhm=g@pyVwBhgl;meBgTwJH3w4`-QL6gD1GAv!G>E1LoZis}p#HyoHf&@{f!7h8KyNytqwOH-8kus@yxYqe<Km^V-Ticum|I?lhr`)+EO(%q#+J;`d?uvO}6aTip5+M^=}h_&m9Gm*<<<FEI7v<wkvw*cj~&^tUc!z>LveB+e_Efqs>^ri~q81LoNA5pV3wKn1;9k2t23$$7RDPvm;IiKfVWvG7+Mi?Q2U4c1&R)LuPErg-^e*dMD^8ASxgW__&=C2hImAMIAJVy-6)#zfH1;~D*QaQ1qAFjzKJ2g2P?#HO^(DnNBV*4$lOvzwIfMET{zy9d%nWbwpv%ZGLtUEdwy5bx4I=xBp!b;}Sun2^zR?ru8{Cue=Yf%hr^Bl)B9J?K7)EVK0hbE1V#6s$kePOa_!WaQVSR%aIs(*%KWso0gR$Wj1={;U|wd{6jg#J}Y43hXmhB`9P&Mifc-*d?hy9>RQoq#VA-A|Hf?7LF*&ZII5@EpqG}8YARlcTBB!xUU0oBqMl+Ysek-dJo2v(F0fFutf>6u-^=?v3}NiZ9UkOa5+vl<*4Tm^GK5<!Kiz~We^5pb8eB;$MyytUq%mfL&wf&D+fx@Kg)mu@oEl+<IIqLEdAJYI*p^fF~wtL_YnFMJxSDUE1M%IKBwtipw&J;Z#AHjWzeZ*5gyfSKN*|d4^p$AHa(|6;!}hL12;8!P>2M?FXJ<O+1UII3Ag@-ov!X2)5e9TiQ#>1Ofr^8?&KrGNwDf1Qdi5%*Mom;jOVT^KH(OqA-h2ZCM8@brt7Em$Wb2f&5n8nyB_9@G=gF{lvr^F!RU9tD)#E9{k3sgXyW3_uLnB%H0&=ZGUOpt<h%8CaC#)r9Ukl#jn%6x?SDo>YdehVinBr-d-Fho`kPC68hgif_IVV07hLUCp*uYp#lb{TF73^^_*!|s3Y!GZWqeJ=k>^;$AX#X`*_w37eRd1i59yEAu()}+IpIE2H<-St4nMho3%&f>>N>YNe9HQbE|jnEk7{MFW5=&am+!96=00)?1HG}N+dT1P1@O@SJEuyk9hf(&JJidNJK~#vF6B0F?p4ik#KL@nfaGRE?|kWHjN6uVw$ES4lo_!f3ryeJF2Gfn4#;KxC<a-2ob#zk^LaHxGGj0?TZgtGQ=XED;eZZ;t%4{^IOntPosX3g^XdKA9Pmfov88T8&$5||`x|TAdm0IU-q58P9iM$JCkD&85qa>YF)tkI_t5_=q3}`T9QeDc_2&!gY1MQS=Y0bV29}$@4$?qI_>kZdTiwTg=QiGL%I0LA;9l1z<l@X_DtbSU8}e_zCKP~sM$nH?SgQG>-8QVfSU%2(WUofYup%$-`YImT^Qd$DfIX*OmToLqd-!_<A8f)QY^Oys{9M18cE&*eNR45$HSTO8?AS-*`h_@-@q5xbR)C(BER1ZFkog@c?I!-}jnt~2rAC+2NLbiZavy01J67Gbjd)oNtT!%1I3QsC3(D29a~wRDfYIcLwpnHkQdL`4dRB_HDQxOEu@YqgajfS@Mf#r@yJByo&*1I1?9r$vVjI_QISQlW;;QJYGKO<0SW)>mJr2X<%L&>DhVwuB2viP*y#f5yb1;5fcUm2~#A7dEzuj0gM(lx0=VD|eMsaWfC^KSV8~|uP4Evjt-_N5tfI^_N74}2m+~##r`}wkw+kYYUzEXAaZl|yUmK&&bLL;c>!t~blFsr{@gY?eQrA1Iahy=$;1c&}Q&2LOa+PM!Z4sXt%2!p-t?tbL`1n-fZyx|Re3V<{UD;3%)t6Pyg#^gi%13DH`m>DhNt?nlnT;ytp12ujQGaq)PXT#TM(%z9IX;St>(39{K9*5CQOQay$p2roHPC3#nBzWJ!7K^sO>w;(>7A%&$82+c@eeKWnKGCdg(tLlgf^$IEQHIrub-UEKXx6)!*8TyqB?TM')).decode().split(';')];N=len(EXPECTED);SP=10;CUT=['cut%02d'%a for a in range(N)];LED=['ledger0','ledger1']
def l(b,u):c(json.dumps(b,sort_keys=True)==json.dumps(u,sort_keys=True),'checkpoint')
def J(a,g):return dict(phase=CUT[a],rows=EDGES[a:a+2],sums=list(map(str,g)))
def replay(d,e=None):
 Q='bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85';A=[sha256((k/a0).read_bytes()).digest()for a0 in Q.split()];c(A[-1].hex()==SHA and sha256(b''.join(A)).hexdigest()==LOCK,'files');c(len(EDGES)==N+1 and EDGES[0]==-84 and EDGES[-1]==264 and all(U<T for U,T in zip(EDGES,EDGES[1:])),'partition');c(d in CUT+LED+['closure','first','second','combine'],'phase');s=runpy.run_path(str(k/'cut_cert.py'));i=[J(a,g)for a,g in enumerate(EXPECTED)]
 if d in CUT:a=CUT.index(d);b=range(a,a+1)
 elif d=='first':b=range(SP)
 elif d=='second':b=range(SP,N)
 else:b=[]
 if b:
  for a,g in zip(b,s['groups'](EDGES[a:a+2]for a in b),strict=True):l(g,EXPECTED[a]);i[a]=J(a,g)
  if d in CUT:return i[a]
 t=lambda f:[sum(map(int,h))for h in zip(*(X['sums']for X in f),strict=True)];v=dict(phase='closure',pP_num=str(PA),pB_num=str(PB))
 if d in('closure','second'):
  c(s['closure_lb']()==(PA,PB),'closure')
  if d=='closure':return v
 if e is not None:c(type(e)is list and len(e)==N+3,'count');l(e[:N],i);i=e[:N];l(e[N+2],v)
 P=dict(zip(KEYS,VALUES,strict=True),sha256=SHA);p,o,r=map(F,VALUES[-3:]);Z=json.loads((k/'bound.json').read_bytes(),object_pairs_hook=unique);Y=dict(numerator=str(r.numerator),denominator=str(r.denominator));K=dict(numerator='0',denominator='1');C=dict(coefficient=Y,exponent=dict(numerator='1',denominator='1'));V=dict(kind='polynomial_log',log_exponent=K,loglog_exponent=K,**C);c(Z==dict(version='circuitbreaker-expression-v2',convention='uniform-np-full-b2-actual-length-all-lengths-v1',family='The fixed total norm-one predicate in proof.md §A.',theorem='The fixed family satisfies the eventual full-B2 bound.',projection=dict(kind='finite',**C),guarantee=dict(kind='eventual_lower_bound',leading=V,remainder=dict(kind='explicit',terms=[]))),'bound');W=runpy.run_path(str(k/'gain.py'))['semantic']
 def u(a):
  f=W(a,p*10**20,o*10**20);l(f,dict(checks=(8717,274)[a],saving='37439821/250000000',local_reserve='1/10000000000',semantic_increment='37439821/750000000',coefficient=str(r)));return dict(phase=LED[a],**f)
 if d in LED:return u(LED.index(d))
 q=[u(0),u(1)]
 if e is not None:l(e[N:N+2],q);q=e[N:N+2]
 for f in q:c(r==1+(F(1,2)-o)/p+F(f['saving'])/3,'joint')
 n=dict(phase=d,semantic=q,integrated=[CUT[a]for a in b])
 if b:D=[i[a]for a in b];n.update(ranges=D,subtotal=list(map(str,t(D))))
 if d=='first':u,q=s['flip'](s['state']((k/'witness.b85').read_bytes()));c(u==FS and q>F(86174107599,10**15),'flip');n.update(verified_rows=[-84,EDGES[SP]],remaining={'phase':'second'},flip_sum=str(u))
 else:
  E=t(i);B=s['finish'](E,(PA,PB));l(B,P);a1,g,y,x,O,S,L,G,M,H,I,w,h,R,j,m,Q,q=map(F,VALUES[:-3]);c(0<=y<=x<=1 and 0<=g<=3 and 0<=2*L<=1 and all(0<=f<=1 for f in(O,S,G,M,H/2,I/3)),'ranges');c(h==g+3*(M+H+I)+6*L-F(153,8)*G,'exterior');c(w==max(F(1,2)-y,x-F(1,2))and R==max(h+w,6*w),'bias');c(0<j and 0<m and j+m/3<h and h-j-m/3<p==F((h-j-m/3)*10**12//1+1,10**12),'cap');c(0<=q<=Q==F(PA*10**12//(s['E']<<30),10**12),'pair');z=max(abs(y+j+m+q-F(1,2)),abs(x+j+m+q-F(1,2)));c(0<=z<o==F(z*10**12//1+1,10**12)and p+o<F(1,2),'bias cap');n.update(cut=B,closure=v,combined_sums=list(map(str,E)),from_outputs=e is not None)
  if d=='second':n.update(verified_rows=[EDGES[SP],264],requires='first',requires_subtotal=list(map(str,t(i[:SP]))))
  elif e is None:n.update(requires='all cut checkpoints')
 return n
def unique(B):c(len(B)==len(dict(B)),'duplicate');return dict(B)
if __name__=='__main__':
 b=sys.argv[1:]
 if not b:C=json.load(sys.stdin,object_pairs_hook=unique);c(type(C)is dict and C.keys()=={'phase'},'request');h=replay(C['phase'])
 elif b==['--collect']:h=replay('combine',json.load(sys.stdin,object_pairs_hook=unique))
 else:c(len(b)==2 and b[0]=='--phase','usage');h=replay(b[1])
 print(json.dumps(h,sort_keys=True,separators=(',',':')))
