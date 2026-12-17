import base64,json,runpy,sys,zlib;from fractions import Fraction as F;from hashlib import sha256;from pathlib import Path;k=Path('/snapshot/files')
if not k.is_dir():k=Path(__file__).resolve().parent
SHA='b42f947b57de7a4e38a6cc5fcde55e6f74a12d8610d6c47c4f647a220990ffc5';LOCK='d261e9b2f2cb514954877dd8e6f471df50cd7d99d5d86b7aec8faaaaf2ddabe1';KEYS='T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up p_closure_lo p_bridge_lo c_cert b_cert L_plus_d'.split();VALUES='-355043/1000000 119539943971/1000000000000 249815709123/500000000000 249816155561/500000000000 7294781/1000000000000 13951/20000000000 94453/500000000000 1329/125000000000 2158421/1000000000000 97543/250000000000 9591/250000000000 184290877/500000000000 119548634941/1000000000000 23983443339/200000000000 19202377/250000000000 18216999/62500000000 59687334053/500000000000 118523/200000000000 234499961412036524513/44765500539750000000'.split();PA=99704442074249803605227542947;PB=378352267796509316366396876775
def c(a,b):
 if not a:raise ValueError(b)
EDGES=[-84,-10,2,9,17,25,35,45,57,70,84,101,120,139,155,174,194,254,264];EXPECTED=[[int(t,36)for t in h.split()]for h in zlib.decompress(base64.b85decode('c-kG7XU?u55QVqm5@;giTMb1)0Raoe)nDHG%fv*dJ?G4*MKWrR?KF748}K0YI4SBx;LY&s^hUX_?Ep+X)HlrA+!<7FfrU(1WKKTcSzySAm$C_ldd(Zmbjv&ww%0mA*56C%i>734Z8w+#vTH+yZCnNWjTi8WDX=v6+0P^>slfE)ufcMf^|)kd>W_%!6-l0#D(bU<+0+j)kya8m(8qXJF0gZRRC;QKey90(uVR_oyoCu7)SjoGD+-FV-dAlVrI*e>vvp!UEWLR)VS2$0#~9~!C2Lp(Q-Rgiov%$_N#+ybI?a^Gg+g6|4xiF2lZj-54%yZeyFOi#;BPKfIG_1e@*IRk{9Qjbi9JG`-lxX<v!=A`Thl#3w69>pSgPHs<Dr|Ix_-R8l{B5qY_;XClR0Pn)~DvZpM42?oXE(XdwQ~3-gp}@3AmZFp}2*jwQX;>r!A22lu5(OCT1qAV@4Fv>;C%uK=#Md2l5T~Ek#3d<q<hnr(>n%#gC`Ejb-lNw=#H74=C_07UE-9d^dxM1>!s!^=>)rhhoLw(|m`>Lcu*5Bhf%&Iqw98na>NO6O1&Wr#g^CR=hule74g~umf-3JDA-qFvMxD^rA*whid}^_s8Xy%u}|C^cW>Arht=7g9qb7)e-TdNAfNxn_uqn+})ncEW-#n8ce_pNFm>iwObf!R!v?!LgB6{5cn8b`^=mS%3a-CQb%QwD%F&4JG)zA<l<^VdB^*y%LQk9jfp@mKJ~oqL)&E!@+Xc*>bslt@y#9xoclaV`Ht?7DwOSfA-l9QJ;~r3r@#~UCi*9jo|}Qys9rI|7GdikT*L`A&qXyym-iVD2c|im-@JHLw$1bBryLzx!BNr>kgst^aS|S{_knCr;dBd`pb4Ahwj&rFsNiq;wk<y8c*#(Z0@XM%n)ZRj7C_IZ^XeZ3>y@ROZuQz{K7^6iUYAP_$@^O9u|sF17MnOmTL#)`wT<fi{+|4(X#r#8^J}asGu|1Psspz57hU@m<nqhgWP(z9ER{p7qxi?h<7+t9{c4&0&GodKG>Gk4Jy=QofdM51Yhb#1@LcZ_>KR6rW0dWrR-#%~U5kCnd{4MHodD2jhIiokJ_ca$O@WjiJoM!JA%>5LdcHPle@-!^-heR*n;cwNl9-=+LW&#24ZfCh#~7Fi&HCOKEqx9I_4tQjtlDj2_SwUmyT%)-({rtda-j%)pZlc-yWjX0lI`;|s$V0959~3SX41E+xv!aR-}mq#e8daOQfe?n>6(w@yFr_Bcg-y-9)F@cLE2Zku{Lb^bKo}9$(l{UJ)2NZ`33W4p|PDO;kqKq{@}8@V-?L*CByyA8V`IX56Y_Y(R8+hOVL)cR5R6Y+XvN(KQuL5I-6LN)GktO_6~{DUu%fo_x%E0F;bGd-=T9`o^9*+t5=E-93HNe$zo-3eqMQ^{973A+c?L*FXwry^6SbL2FrSwZYICq{Ar(9bwe_0=@>s}8`V#vk;>;%-m$2>tyir-W>dIQq5IFT3;tBB6Z1Za!!2|VA=|_G0i%D?_0p{xnb-PmWNL2_HfUYmZtVRtF>{Je>#`9Q4j_ISn#oOE5o#AYq;&x5+Xwlz_ytn>DDa1LUx9jY^~k?y1pob+s&D+@QI}i#175P4ZH?2&IF<EaOvTfR5ZHu1;}ii>3?j47N#7I0tBav`up9>*dv^3w1w0Ea#q->nj6??;m!5f8jxyMCdbqj9O0*=j0-EgeJ=D(7a$Vn@>&Q*n`;P@q&M*31z!e-Z`$0Z}90Wt-wdxz2DCIWx$Hcagq$JCj3!>kDV!<iZVpY06{&6aPCbbs#=;3&{!u5Oxo+v}&DxABk0~|iaex_%H(_qKGiC=AeT|yzLnck>$BoFP$MakVBc~F!u_vc>;`8YfrK30bKGS-ImInR&Eu6(mu`u^T+2)n|v1~rzbr`*GXOvqjQ3D62&M}q756KMe2T{Mq5BloGH?BNQG)2llA$i;>@Hs$RSQ$y<e$7C7di06iVStTvrbNlZ$nY<?>cn7i2<mw+@zSXV!Is7C(54vYH&CIdAl;(7BlG}TzX|#7717<1Wq0VjR2saH^DA<))B!=c7KU1!Hjg375$g{O=cos4wee=9OsITjQ1Wa_}DM=`(T8;gNFtM!T2ALsfXvUol-3NCZ3ut9fva5FgEu!+4FLEa>Ye|_+okn`lQ@W#rEtoz~nP9<S$wyx*{g9`FcS6z<He=4^+Ein|>Sy#I3r;?iV75AzKlGuDYAE7Z@Q)1L5cIB=J~kn^gm>&&1XkVrdJ&SrJ68EXNMIR}(s{nzxUJkD0#S+?b3y$KJ_yyg;rhaF58&e6d%Y})ArK*hmn-s1vPT><99Km4&BT^ayD$CFINm%G@8$y#p>fFk90>3QoZ6xjrcQoN2~&Oby9+!6HBPg!!qxK5GUg}gOARf>X`!?azuv*<DVcv;Twbg#0Ww-_`9=QpbCGKdeg?h%4h*&Rx7&UBTsZK!0|p(?uuF^d<elHsC@mak&nK7GjWs^Yn!oMcD7=RWf@!B%l-p)M{9aSuuA&TH1NsR}nB3M3;m~l{<3HI}4wV')).decode().split(';')];N=len(EXPECTED);SP=17;CUT=['cut%02d'%a for a in range(N)];LED=['ledger0','ledger1']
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
 t=lambda f:[sum(map(int,h))for h in zip(*(X['sums']for X in f),strict=True)];v=dict(phase='closure',pA_num=str(PA),pB_num=str(PB))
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
 if d=='first':n.update(verified_rows=[-84,EDGES[SP]],remaining={'phase':'second'})
 else:
  E=t(i);B=s['finish'](E,(PA,PB));l(B,P);a1,g,y,x,O,S,L,G,M,H,I,w,h,R,j,m=map(F,VALUES[:-3]);c(0<=y<=x<=1 and 0<=g<=3 and 0<=2*L<=1 and all(0<=f<=1 for f in(O,S,G,M,H/2,I/3)),'ranges');c(h==g+3*(M+H+I)+6*L-F(153,8)*G,'exterior');c(w==max(F(1,2)-y,x-F(1,2))and R==max(h+w,6*w),'bias');c(0<j and 0<m and j+m/3<h and h-j-m/3<p==F((h-j-m/3)*10**12//1+1,10**12),'cap');z=max(abs(y+j+m-F(1,2)),abs(x+j+m-F(1,2)));c(0<=z<o==F(z*10**12//1+1,10**12)and p+o<F(1,2),'bias cap');n.update(cut=B,closure=v,combined_sums=list(map(str,E)),from_outputs=e is not None)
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
