import base64,json,runpy,sys,zlib
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
k=Path('/snapshot/files')
if not k.is_dir():k=Path(__file__).resolve().parent
SHA='00e18ad839e4f9fad0fe15a683619ee852a17aa60156ffe7ee682183634b1c2c';LOCK='f26521062807ab1fb17c681c356c0b9b11ee6c7b88d34068ce9a31da878c7c05';KEYS='T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up p_closure_lo p_bridge_lo c_cert b_cert L_plus_d'.split();VALUES='-141987/400000 14942739957/125000000000 124910085591/250000000000 49964126821/100000000000 5262881/125000000000 375533/500000000000 18387/100000000000 1329/125000000000 10265003/1000000000000 83449/200000000000 653/15625000000 89914409/250000000000 119574991659/1000000000000 23986929859/200000000000 15360563/200000000000 70598403/250000000000 119404057641/1000000000000 232319/500000000000 52113684588555858029/9950338136750000000'.split();PA=99695753908252207829798574138;PB=366567867082475349768893793834
def c(a1,z):
 if not a1:raise ValueError(z)
EDGES=[-84,-10,2,9,17,25,35,45,57,70,84,101,120,139,155,174,194,254,264];EXPECTED=[[int(t,36)for t in h.split()]for h in zlib.decompress(base64.b85decode('c-kG7S+b-c6hyb;5||W-S`8u~lPH2Ht8ZTaRup)L%#%ne_r2^I&Wq_O%`5g`l1oe%Ol^;`5@46_a%AFZLGJROriXdh7vzM+1+HLEkG373=Sn764yznK=H3!M(v`qupuG~)>E4l$Zd@MGn%zZaesSp5k4*@HH9013ZliYlP1^M6$9=7VKAXiE^CN;SYceO&{1AfH-CW2{<bAJjw)#2A4uC>9%jKr8oc7`J!@7}Vj42a*;;huIu-x1HYRI;G+OXW_`^E}C(l5%KW<t*v?XydOkWNaPQT%;8@>AWpT=p3P3HvnfI=pzrChqsGHW~Fq5+XH5eO!dRO!e<KKkbIi!xw)waB(o=l$?aU5%7oVH3h@{&h}lj38D_GeCJ9U?%`Sknb6fQ{(?CzjLlt$kja!$pFhZSfn@<SCo^HQeb-0DaXnu@#$<b+n>qt$h6KNbZ*Ak0v>mT~!Mpd^Pm<jvmde%u<Q*gXv9tSwjzM29Ea#DH6rfF`+6BSmFk2I`R;rf_%v9W0VD0)j-0AK+wF!s)+*s^!$>j?98#hjKy;0A}_M^mfo9VW=C~MN`^yyOr6BLP{E3J142gjBke;R;XZNYJ!mw1d%sc`M})mV{$SkV5*S3~v<y}D+9hFxv+8+D#*_R-HWyxiNPq$sv>PwqQ0kNbwdvw?Q`F{&UnSWGjQWu)hJK7I=AAzaQ<!Xu$CO)%dq5Cd0v_`(brg%Zpb^)!l=qgh7+?`c#307`n-Qbh(P<+6O1%XA+~TR{5>SL|KRTmwku<_p-wc~9L#Mx9L%b|gtIRGflM4`quEaa#{#$hn?!A~)BqMxtF4KuPNjn9#=_CL=Zunr#jDg!?-;X%Ab~uKs%p;`2~L{UJeeY-9W?O)EcdBwZ1>oPVd1n|U>AOwr$)q~u4tUgrwzEgvmf3Bmt0*uf}7?~j-rHN5(i+R#nIY*;A!H_*7W7n6ywiy(W0Pm5P%5RFI^e>PjV4*PbM?-(_}pzZiScDJm@J$9eqn$)sDO^)Q~5+s-`c!jg(=42iIBGa*Swicei)+!F${hQlCO)223guC!CSSXhh1j;YZs-Fk%G4S~e5^dvWxHP0>_ty2tmRk*NwM>F=*LKiuySUS+v=jFE(Gv+g*X?2xRH#G@RMTB&%f|M_M^1KhqPAC(gwIhbEN_H(O9xN}9AjNlC-6LIRV%?33iiV=op?bzvd#}TK1{sBsU@$bRp&%!q|QRV_MS(n^On(inwTu!_DII6q4g2m@AoZrKDiR-k|wn3)}M=OHPhEDtxd?1J!FnHiY>~1)Qa_CoD|^p_p@wqjC#5PdEjG7e8Ib~)KBxQ#HO!3+c*o1*bh>rzawj^>ULz#1L6aW0o*#7x*q-dfGCZGkC^FQzb0y4Khj@1n^9^!1Iih_weh!0H&{Or{R~@PW;3ybmA|9KQVY8{pyvVuT8C0U)L;1QWBXAZ4e_DobE~<mUsyrDh@0;TMt^X1Sj>e@c;J5vhaow9gUP&@=Q_do+IIU!0o{{dvr@se!7D$V_i(OZhYX6pk^45$m!t34d!Q1NzHdWfH1eUF0Rc)Y$lxH;x8B#cs>Qp9c{$n>go@p~&(K&}$coq`mNimdvsT+Dw&wh#1_$jGH*=L4we~~XhXb7R6JNha0G+OBTI9zxBc7&rEG@G;hJmQzk$TKwF+mwhHaNnRX4)L}hzpVUOve`))}_a?E#K+mb&g)3!isJj%(!YDmXT1Hc=%~_TuUz@J!A13&Ik7lR*d#4*?v!q8a9&6#s+op?Z+aXEz}FM*ojo1G<rdh?Rxl%M|#otiqohfC#I`9t4$!5izWQG8$wGi!vk|r<j<a9nhh4vRtJ|2ZY7!_(3rvM%HiLed|w&@ErT2($F<y<dN<;X8&!>8?~zN}GHB{YoQ>f;e6Z;faey?Go>wN>(qmif_6>^eA#AzZ9i)e9O$jG|8PuRFZ_{$cnbR`Jj{GH-U7C~KoaTV-U_b=3sVx-i+>qqpoYnBO??6J7oE$3|D{stH#=}cj)8{d562>}cvFoq{M|xZXFSN|xQ2B7?hHUy_hWpqDI+tDX;L||m%&Y-neaE32a60}qLJ(d0nPWL;a&5Tuag~6~dwP(YnkPSga0))(6}rGaQPKK4MuJRtvph+)(yu2O{9Lv{;F7abXe9jT6|aK0azZ<kcVqJ)SycRJ=|y+fdb|pLR6wW7Q(v-)kn)h^w}@^^)t5#!?4SQT1s|01qkP^+02Vh2BxK`jk;}C+Z9e;q*WE0lrt7!kJ9dSJ`e3LYwk%&Vf{nW|M1o>n!hx6E27^beB2e6O&Ar^qRX`mN1jvVntg7{*o8DvkA#gmowGOj3Yx>J(@-}Ee>^R5R-UnbgL?zZ8kLl$y9-{J3osd=~cl_<p<3bx7{-Aexm;-}rcQwOVBPRCyQ_J3msM`7mE_i0XzsFgDSB?M4Mbgbs+9e{-Nuo^?otZi@APT^kYLP#&3Q*VeXmD|3s1xk+Oo`wDpV`_O{v|=P33>KdJRc*Tma}DZghR!Ck9W|t1lNtF7U4ZCgL*R`?&Gx#V(>CdWcim4oB1DCHi}}|IlQ;e{dFaDyM5j5D>g98f84YZfB')).decode().split(';')];N=len(EXPECTED);SP=17;CUT=['cut%02d'%a for a in range(N)];LED=['ledger0','ledger1']
def l(b,u):c(json.dumps(b,sort_keys=True)==json.dumps(u,sort_keys=True),'checkpoint')
def J(a,g):return dict(phase=CUT[a],rows=EDGES[a:a+2],sums=list(map(str,g)))
def replay(d,e=None):
 U='bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85';H=[sha256((k/z).read_bytes()).digest()for z in U.split()];c(H[-1].hex()==SHA and sha256(b''.join(H)).hexdigest()==LOCK,'files');c(len(EDGES)==N+1 and EDGES[0]==-84 and EDGES[-1]==264 and all(Y<X for Y,X in zip(EDGES,EDGES[1:])),'partition');c(d in CUT+LED+['closure','first','second','combine'],'phase');A=runpy.run_path(str(k/'cut_cert.py'));j=[J(a,g)for a,g in enumerate(EXPECTED)]
 if d in CUT:a=CUT.index(d);f=range(a,a+1)
 elif d=='first':f=range(SP)
 elif d=='second':f=range(SP,N)
 else:f=[]
 if f:
  for a,g in zip(f,A['groups'](EDGES[a:a+2]for a in f),strict=True):l(g,EXPECTED[a]);j[a]=J(a,g)
  if d in CUT:return j[a]
 D=lambda b:[sum(map(int,i))for i in zip(*(a2['sums']for a2 in b),strict=True)];v=dict(phase='closure',pA_num=str(PA),pB_num=str(PB))
 if d in('closure','second'):
  c(A['closure_lb']()==(PA,PB),'closure')
  if d=='closure':return v
 if e is not None:c(type(e)is list and len(e)==N+3,'count');l(e[:N],j);j=e[:N];l(e[N+2],v)
 T=dict(zip(KEYS,VALUES,strict=True),sha256=SHA);q,p,s=map(F,VALUES[-3:]);u=json.loads((k/'bound.json').read_bytes(),object_pairs_hook=unique);a3=dict(numerator=str(s.numerator),denominator=str(s.denominator));R=dict(numerator='0',denominator='1');K=dict(coefficient=a3,exponent=dict(numerator='1',denominator='1'));Z=dict(kind='polynomial_log',log_exponent=R,loglog_exponent=R,**K);c(u==dict(version='circuitbreaker-expression-v2',convention='uniform-np-full-b2-actual-length-all-lengths-v1',family='The fixed total norm-one predicate in proof.md §A.',theorem='The fixed family satisfies the eventual full-B2 bound.',projection=dict(kind='finite',**K),guarantee=dict(kind='eventual_lower_bound',leading=Z,remainder=dict(kind='explicit',terms=[]))),'bound');a0=runpy.run_path(str(k/'gain.py'))['semantic']
 def E(a):
  b=a0(a,q*10**20,p*10**20);l(b,dict(checks=(8717,274)[a],saving='37439821/250000000',local_reserve='1/10000000000',semantic_increment='37439821/750000000',coefficient=str(s)));return dict(phase=LED[a],**b)
 if d in LED:return E(LED.index(d))
 r=[E(0),E(1)]
 if e is not None:l(e[N:N+2],r);r=e[N:N+2]
 for b in r:c(s==1+(F(1,2)-p)/q+F(b['saving'])/3,'joint')
 o=dict(phase=d,semantic=r,integrated=[CUT[a]for a in f])
 if f:L=[j[a]for a in f];o.update(ranges=L,subtotal=list(map(str,D(L))))
 if d=='first':o.update(verified_rows=[-84,EDGES[SP]],remaining={'phase':'second'})
 else:
  M=D(j);I=A['finish'](M,(PA,PB));l(I,T);a4,g,y,x,S,W,h,O,t,P,Q,w,i,V,m,n=map(F,VALUES[:-3]);c(0<=y<=x<=1 and 0<=g<=3 and 0<=2*h<=1 and all(0<=b<=1 for b in(S,W,O,t,P/2,Q/3)),'ranges');c(i==g+3*(t+P+Q)+6*h-F(153,8)*O,'exterior');c(w==max(F(1,2)-y,x-F(1,2))and V==max(i+w,6*w),'bias');c(0<m and 0<n and m+n/3<i and i-m-n/3<q==F((i-m-n/3)*10**12//1+1,10**12),'cap');G=max(abs(y+m+n-F(1,2)),abs(x+m+n-F(1,2)));c(0<=G<p==F(G*10**12//1+1,10**12)and q+p<F(1,2),'bias cap');o.update(cut=I,closure=v,combined_sums=list(map(str,M)),from_outputs=e is not None)
  if d=='second':o.update(verified_rows=[EDGES[SP],264],requires='first',requires_subtotal=list(map(str,D(j[:SP]))))
  elif e is None:o.update(requires='all cut checkpoints')
 return o
def unique(B):c(len(B)==len(dict(B)),'duplicate');return dict(B)
if __name__=='__main__':
 b=sys.argv[1:]
 if not b:C=json.load(sys.stdin,object_pairs_hook=unique);c(type(C)is dict and C.keys()=={'phase'},'request');h=replay(C['phase'])
 elif b==['--collect']:h=replay('combine',json.load(sys.stdin,object_pairs_hook=unique))
 else:c(len(b)==2 and b[0]=='--phase','usage');h=replay(b[1])
 print(json.dumps(h,sort_keys=True,separators=(',',':')))
