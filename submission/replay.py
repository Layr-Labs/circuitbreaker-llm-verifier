import base64,json,runpy,sys,zlib;from fractions import Fraction as F;from hashlib import sha256;from pathlib import Path;k=Path('/snapshot/files')
if not k.is_dir():k=Path(__file__).resolve().parent
SHA='7bb86b906762e173feb663c86fd83d85b453792bedc3ab47e6c956a0ff70ee04';LOCK='1cff7849f2c4a86772c74d3b3f537682b858ad37e64b6b208b55c08b2805419e';KEYS='T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up p_closure_lo p_bridge_lo p_pair_cert p_pair_lo p_four_lo p_five_lo p_six_lo c_cert b_cert L_plus_d'.split();VALUES='-4437/12500 119541718869461/1000000000000000 3903050999173/7812500000000 249795709632919/500000000000000 740037531/125000000000000 304396833/1000000000000000 26557011/250000000000000 10465203/1000000000000000 865724289/500000000000000 231072281/1000000000000000 35576139/1000000000000000 3199000827/7812500000000 956385203053693/8000000000000000 959660979900541/8000000000000000 87102869703/1000000000000000 50497414799/250000000000000 182993206497/50000000000000 14479299607/125000000000000 126994741/31250000000000 7100827/200000000000000 158407/1000000000000000 119391664301669/1000000000000000 55710731/125000000000000 6253518189572915560166097/1193916643016690000000000'.split();PA=4750775256138412183619500689395;PB=262197568226226933555111840114;P4=5275155158724059761389406439;P5=46087002920746319755012461;P6=205624323711740714985308;FS=59394551468657144428607594038271539671
def c(a,b):
 if not a:raise ValueError(b)
EDGES=[-84,51,264];EXPECTED=[[int(t,36)for t in h.split()]for h in zlib.decompress(base64.b85decode('c$^i_$(4j46hP5b2m$cRa5@?q6tF-*WYFlldii$uk<AT<4UK8!MTJW0W!_%|OnP>(+exg8YDI>u?Lcc%wSvYYui_|F<qOf_ONQf-)E*aI3e5$rC&6*su*fk@%=I%6*~@NUceRy;d)`!FM2K1h$;L=Iv3IU#g%-md0WDY~L1PZ=K?~kjMHxSvxLQoc{BXXw;mwgca}=hSGzE>QZ$)(&LbJp^Pw|@>+I~->SLW6;ELK6N98f);yF&nFyV3Mp0==RrZ%8}+aHQ>kQG>B5RrVSE6I}WC+PA+{w))X^yUy?eB4#D85J8-Kx^a9uAoFQ(mPn-UTl>uV2Z!f)_5')).decode().split(';')];N=len(EXPECTED);SP=1;CUT=['cut%02d'%a for a in range(N)];LED=['ledger0','ledger1']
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
 if d=='first':u,q=s['flip'](s['state']((k/'witness.b85').read_bytes()));c(u==FS and q>F(87102869703,10**15),'flip');n.update(verified_rows=[-84,EDGES[SP]],remaining={'phase':'second'},flip_sum=str(u))
 else:
  E=t(i);B=s['finish'](E,(PA,PB,P4,P5,P6));l(B,P);a1,g,y,x,O,S,L,G,M,H,I,w,h,R,j,m,Q,q,Z4,U5,U6=map(F,VALUES[:-3]);c(0<=y<=x<=1 and 0<=g<=3 and 0<=2*L<=1 and all(0<=f<=1 for f in(O,S,G,M,H/2,I/3)),'ranges');c(h==g+3*(M+H+I)+6*L-F(153,8)*G,'exterior');c(w==max(F(1,2)-y,x-F(1,2))and R==max(h+w,6*w),'bias');c(0<j and 0<m and j+m/3<h and h-j-m/3-Z4/2-3*U5/5-2*U6/3<p==F((h-j-m/3-Z4/2-3*U5/5-2*U6/3)*10**15//1+1,10**15),'cap');c(0<=q<=Q==F(PA*10**15//(s['E']<<30),10**15)and Z4==F(P4*10**15//(s['E']<<30),10**15)and U5==F(P5*10**15//(s['E']<<30),10**15)and U6==F(P6*10**15//(s['E']<<30),10**15),'pair');z=max(abs(y+j+m+q+Z4+U5+U6-F(1,2)),abs(x+j+m+q+Z4+U5+U6-F(1,2)));c(0<=z<o==F(z*10**15//1+1,10**15)and p+o<F(1,2),'bias cap');n.update(cut=B,closure=v,combined_sums=list(map(str,E)),verified_rows=[EDGES[SP],264],requires='first',requires_subtotal=list(map(str,t(i[:SP]))))
 return n
def unique(B):c(len(B)==len(dict(B)),'duplicate');return dict(B)
if __name__=='__main__':
 b=sys.argv[1:]
 if not b:C=json.load(sys.stdin,object_pairs_hook=unique);c(type(C)is dict and C.keys()=={'phase'},'request');h=replay(C['phase'])
 else:c(len(b)==2 and b[0]=='--phase','usage');h=replay(b[1])
 print(json.dumps(h,sort_keys=True,separators=(',',':')))
