import base64,json,runpy,sys,zlib;from fractions import Fraction as F;from hashlib import sha256;from pathlib import Path;k=Path('/snapshot/files')
if not k.is_dir():k=Path(__file__).resolve().parent
SHA='7bb86b906762e173feb663c86fd83d85b453792bedc3ab47e6c956a0ff70ee04';LOCK='7a0ccbb42f0e6e6b9ff230b92d420c3a5ee00448af8b5973a3d10d39aef73fad';KEYS='T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up p_closure_lo p_bridge_lo p_pair_cert p_pair_lo p_four_lo p_five_lo p_six_lo c_cert b_cert L_plus_d'.split();VALUES='-4437/12500 119541718869563/1000000000000000 3903050999173/7812500000000 499591419265889/1000000000000000 2960150141/500000000000000 304396867/1000000000000000 106228061/1000000000000000 10465237/1000000000000000 432862153/250000000000000 231072349/1000000000000000 35576241/1000000000000000 3199000827/7812500000000 956385203055019/8000000000000000 959660979901867/8000000000000000 87102802641/1000000000000000 40397932029/200000000000000 1839045725563/500000000000000 115834462943/1000000000000000 126994741/31250000000000 7100827/200000000000000 158407/1000000000000000 5969583218429/50000000000000 222842937/500000000000000 312675909513758535859977/59695832184290000000000'.split();PA=4774435671772585412978899578790;PB=262197569457053672385422533455;P4=5275155158724059761389406439;P5=46087002920746319755012461;P6=205624323711740714985308;FS=232009788046087714941437358686466169
def c(a,b):
 if not a:raise ValueError(b)
EDGES=[-84,54,264];EXPECTED=[[int(t,36)for t in h.split()]for h in zlib.decompress(base64.b85decode('c$^K+3%ack7y!_z7y=RP?~W#ZQhAGF^yjV-EMnT-IyZ4ooCZ~nJ0~g;Gi<^PO=4#5zPH@Vkt$kWf7Y%<mFp%7lp)aaLB7tXxN?0)#Ago!twC<%8S6{pkxZhFA!3T2X^PEiugy=~7!hKO<dBx{xeV{NtQk=dpT!Ht-O(%aqc=pcF?|}L4rt#DAN*UJVI<*`F6l_{wUvTZX!*?_)uC&*IE7D7n5^_hbnNx#A5JDcJl*#ZQHf(7trQ0~ahnvzXbd}+`U+`T^eWnl8h!iqNaFOV8M)v8Um0qHu`-+?L&#@D1em+j`DpiYw+GKR1ow4j>s5d%t%Ldpv`T%8')).decode().split(';')];N=len(EXPECTED);SP=1;CUT=['cut%02d'%a for a in range(N)];LED=['ledger0','ledger1']
def l(b,u):c(json.dumps(b,sort_keys=True)==json.dumps(u,sort_keys=True),'checkpoint')
def J(a,g):return dict(phase=CUT[a],rows=EDGES[a:a+2],sums=list(map(str,g)))
def replay(d):
 Q='bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85';A=[sha256((k/a0).read_bytes()).digest()for a0 in Q.split()];c(A[-1].hex()==SHA and sha256(b''.join(A)).hexdigest()==LOCK,'files');c(len(EDGES)==N+1 and EDGES[0]==-84 and EDGES[-1]==264 and all(U<T for U,T in zip(EDGES,EDGES[1:])),'partition');c(d in('first','second'),'phase');s=runpy.run_path(str(k/'cut_cert.py'));i=[J(a,g)for a,g in enumerate(EXPECTED)]
 b=range(SP)if d=='first'else range(SP,N)
 for a,g in zip(b,s['groups'](EDGES[a:a+2]for a in b),strict=True):l(g,EXPECTED[a]);i[a]=J(a,g)
 t=lambda f:[sum(map(int,h))for h in zip(*(X['sums']for X in f),strict=True)];v=dict(phase='closure',pP_num=str(PA),pB_num=str(PB),p4_num=str(P4),p5_num=str(P5),p6_num=str(P6))
 if d=='second':c(s['closure_lb']()==(PA,PB,P4,P5,P6),'closure')
 P=dict(zip(KEYS,VALUES,strict=True),sha256=SHA);p,o,r=map(F,VALUES[-3:]);Z=json.loads((k/'bound.json').read_bytes(),object_pairs_hook=unique);Y=dict(numerator=str(r.numerator),denominator=str(r.denominator));K=dict(numerator='0',denominator='1');C=dict(coefficient=Y,exponent=dict(numerator='1',denominator='1'));V=dict(kind='polynomial_log',log_exponent=K,loglog_exponent=K,**C);c(Z==dict(version='circuitbreaker-expression-v2',convention='uniform-np-full-b2-actual-length-all-lengths-v1',family='The fixed total norm-one predicate in proof.md §A.',theorem='The fixed family satisfies the eventual full-B2 bound.',projection=dict(kind='finite',**C),guarantee=dict(kind='eventual_lower_bound',leading=V,remainder=dict(kind='explicit',terms=[]))),'bound');W=runpy.run_path(str(k/'gain.py'))['semantic']
 def u(a):
  f=W(a,p*10**20,o*10**20);l(f,dict(checks=(8825,274)[a],saving='1497742839/10000000000',local_reserve='1/10000000000',semantic_increment='499247613/10000000000',coefficient=str(r)));return dict(phase=LED[a],**f)
 q=[u(0),u(1)]
 for f in q:c(r==1+(F(1,2)-o)/p+F(f['saving'])/3,'joint')
 D=[i[a]for a in b];n=dict(phase=d,semantic=q,integrated=[CUT[a]for a in b],ranges=D,subtotal=list(map(str,t(D))))
 if d=='first':u,q=s['flip'](s['state']((k/'witness.b85').read_bytes()));c(u==FS and q>F(87102802641,10**15),'flip');n.update(verified_rows=[-84,EDGES[SP]],remaining={'phase':'second'},flip_sum=str(u))
 else:
  E=t(i);B=s['finish'](E,(PA,PB,P4,P5,P6));l(B,P);a1,g,y,x,O,S,L,G,M,H,I,w,h,R,j,m,Q,q,Z4,U5,U6=map(F,VALUES[:-3]);c(0<=y<=x<=1 and 0<=g<=3 and 0<=2*L<=1 and all(0<=f<=1 for f in(O,S,G,M,H/2,I/3)),'ranges');c(h==g+3*(M+H+I)+6*L-F(153,8)*G,'exterior');c(w==max(F(1,2)-y,x-F(1,2))and R==max(h+w,6*w),'bias');c(0<j and 0<m and j+m/3<h and h-j-m/3-Z4/2-3*U5/5-2*U6/3<p==F((h-j-m/3-Z4/2-3*U5/5-2*U6/3)*10**15//1+1,10**15),'cap');c(0<=q<=Q==F(PA*10**15//(s['E']<<30),10**15)and Z4==F(P4*10**15//(s['E']<<30),10**15)and U5==F(P5*10**15//(s['E']<<30),10**15)and U6==F(P6*10**15//(s['E']<<30),10**15),'pair');z=max(abs(y+j+m+q+Z4+U5+U6-F(1,2)),abs(x+j+m+q+Z4+U5+U6-F(1,2)));c(0<=z<o==F(z*10**15//1+1,10**15)and p+o<F(1,2),'bias cap');n.update(cut=B,closure=v,combined_sums=list(map(str,E)),verified_rows=[EDGES[SP],264],requires='first',requires_subtotal=list(map(str,t(i[:SP]))))
 return n
def unique(B):c(len(B)==len(dict(B)),'duplicate');return dict(B)
if __name__=='__main__':
 b=sys.argv[1:]
 if not b:C=json.load(sys.stdin,object_pairs_hook=unique);c(type(C)is dict and C.keys()=={'phase'},'request');h=replay(C['phase'])
 else:c(len(b)==2 and b[0]=='--phase','usage');h=replay(b[1])
 print(json.dumps(h,sort_keys=True,separators=(',',':')))
