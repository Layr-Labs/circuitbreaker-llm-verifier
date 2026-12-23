from fractions import Fraction as F;from itertools import product;from lzma import FORMAT_RAW,FILTER_LZMA2,decompress;from base64 import b85decode
def n(t,s):
 if not t:raise ValueError(s)
def cx(a):return decompress(b85decode(a),format=FORMAT_RAW,filters=[dict(id=FILTER_LZMA2,dict_size=1<<20)])
def bQ(ae):
 from functools import cache;from struct import iter_unpack,unpack_from;P=10**10;a=1<<42;m=1<<62;g=12480800;a9=P*g;aR=1;bO={0:856206600,1:540015294,2:641536239,3:-482983113,4:2500000000,5:-113512033,6:227024065,7:24188649,8:17283209,19:-1146270480,20:5838409221,21:-38652942,22:-123651872,23:-2045647625,24:74973644,35:-402547607,36:2106955659,37:-84557143,38:424614126,39:-123567473,40:22650303,51:-781943623,52:982045576,53:-1089553368,54:1368442582,66:0,67:0,68:-329334586,69:393044341,70:7799541,71:10660842,72:-327769564,73:306447879,74:-52745061,75:-41630548,76:-322959568,77:-215445078,78:4395176,79:-23927152,80:-23546274}
 def b3(e,C):
  h,b=e-C,e+C;aV,aH=h*h,b*b;i=m*h//b;Q=-(-m*h//b);bC=bw=0
  for q in range(1,24,2):bC+=2*i//q;bw-=(-2*Q)//q;i=i*aV//aH;Q=-(-Q*aV//aH)
  return bC,bw-(-2*Q*aH//(25*(aH-aV)))
 bL,aS=b3(2,1);bM=[b3(o,128)[0]for o in range(128,256)]
 @cache
 def aB(e):n(0<e<=a,"log range");V=e.bit_length()-1;h=e<<7;q=h>>V;b=q<<V;u,E=h-b,h+b;k=(m*u)//E;C=(k*u*u)//(E*E);i=bM[q-128]+2*(k+C//3+(C*u*u)//(5*E*E));return(V-42)*m+i*m//aS
 @cache
 def ay(e):
  def v(j):
   if not j:return 0,0
   aW=j.bit_length();C=1<<(aW-1);i,Q=b3(j,C);return j*((43-aW)*m-(-(-Q*m)//bL)),j*((43-aW)*m-(i*m)//aS)
  z,J=v(e);aG,bS=v(a-e);return z+aG,J+bS
 @cache
 def ab(e):return ay(e)[0]
 @cache
 def a3(e):return aB(a-e),aB(e)
 @cache
 def ac(j):return max(0,min(1070000000*j-85600000*a,380000000*j-2800000*a,114000000*a-350000000*j,174000000*a-650000000*j,234000000*a-900000000*j))
 @cache
 def b1(j):return max(0,min(51500000*a,180000000*j-36800000*a,115000000*j-14700000*a,70000000*j+7800000*a))
 @cache
 def bt(j):return max(2*ac(j),b1(j))
 ba=16*a//100
 @cache
 def bm(h,b):return 58000000*a if h<=ba<b else max(ac(h),ac(b))
 @cache
 def br(h,b):return max(2*bm(h,b),b1(b))
 @cache
 def bs(i,k):ct=0 if i<=a//2<=k else min(abs(2*i-a),abs(2*k-a));cu=max(abs(2*i-a),abs(2*k-a));return br(ct,cu)
 @cache
 def bu(h,b):return max(2*min(ac(h),ac(b)),b1(h))
 if ae==0:
  a4=[(0,a)]
  while a4:
   h,b=a4 .pop()
   if br(h,b)*m<=P*(a*m-ay((a+h)//2)[1]):continue
   n(b-h>1,"g<=Dp");s=(h+b)//2;a4 .extend(((h,s),(s,b)))
  aF=32;aQ=12;aO=[w*a//aF for w in range(aF+1)];b9=8*a//100;bN=26*a//100;bG=[b9+w*(bN-b9)//aQ for w in range(aQ+1)];a4=[(aO[aA],aO[aA+1],aO[bA],aO[bA+1],bG[bz],bG[bz+1])for aA in range(aF)for bA in range(aA,aF)for bz in range(aQ)]
  while a4:
   a5,X,a6,Y,z,J=a4 .pop();aZ=bm(z,J)
   if not aZ:continue
   bv=bu(a5,X)+bu(a6,Y)
   if aZ<=bv:continue
   bi=max(0,z-(-(-(X*Y)//a)),(a5*a6)//a-J);cw=(P*bi*bi*m)//(a*aS);c5=(P*(ay((a+X)//2)[0]+ay((a+Y)//2)[0]-ay((a+z)//2)[1]))//m
   if aZ<=bv+min(cw,max(0,c5)):continue
   aX=X-a5;aY=Y-a6;bj=(J-z)*4;n(max(aX,aY,J-z)>100,"xor")
   if bj>=aX and bj>=aY:s=(z+J)//2;a4 .extend(((a5,X,a6,Y,z,s),(a5,X,a6,Y,s,J)))
   elif aX>=aY:s=(a5+X)//2;a4 .extend(((a5,s,a6,Y,z,J),(s,X,a6,Y,z,J)))
   else:s=(a6+Y)//2;a4 .extend(((a5,X,a6,s,z,J),(a5,X,s,Y,z,J)))
 bc=((0,826204451728,51500020,51500020),(826204451728,1099511627776,77800020,-62199980),(1099511627776,1451355348665,100300021,-129699980),(1451355348665,1638411504074,143003592,-216401170),(1638411504074,1671257674220,-1331999979,2268000020),(1671257674220,1759218604442,-951999979,1648000020),(1759218604442,1847179534664,-471999979,928000020),(1847179534664,1935140464886,754400021,-765599980),(1935140464886,2023101395108,1968800020,-2311199979),(2023101395108,2199023255552,20,20));aa=bc+tuple((a-b,a-h,T,S)for h,b,S,T in reversed(bc));aP=((-1155600000,984400000),(-382800000,377200000),(464000000,-236000000),(824000000,-476000000),(1134000000,-666000000));n(aa[0][0]==0 and aa[-1][1]==a and all(aa[w][1]==aa[w+1][0]for w in range(len(aa)-1)),"zp cover");bP=[0,a//2,a]+[w*a//200 for w in(100-8,100-12,100-16,100-20,100-24,100-26,100-34,100-50,100+8,100+12,100+16,100+20,100+24,100+26,100+34,100+50)]+[a*(225-46)//450,a*(225+46)//450,a*(2475-631)//4950,a*(2475+631)//4950,a*(700-437)//1400,a*(700+437)//1400]
 for O,G,S,T in aa:
  n(0<=O<G<=a and not(O<a//2<G),"zp half")
  for f in[O,G]+[bf for bf in bP if O<bf<G]:n(S*(a-f)+T*f>=bt(abs(2*f-a)),"zp ub")
 for c in[0,a//2,a]+[w*a//200 for w in(100+8,100+12,100+16,100+20,100+24,100+26)]:n(min(z*(a-c)+J*c for z,J in aP)<=ac(abs(2*c-a)),"av lb")
 def bh():
  for b in range(3):
   for q in range(3-b):
    for y in range(8):
     for j in range(3 if b==2 else 1):
      for I in product((0,1),repeat=b):
       for a2 in range(2 if y else 1):
        cv=range(3)if b==1 and q==1 else range(1+(j if b==2 else b))
        for R in cv:
         yield b,q,y,j,R,I,a2
         if b==2 and y==0 and j<2 and I[1]:
          yield b,q,y,j,R+3,I,a2
          if not j and I[0]:yield b,q,y,j,6,I,a2
 def cq(r,d):
  b,q,y,j,R,I,a2=r;p=y if y<4 else 3 if y==7 else 2;U=0 if not b else 1+q if b==1 else 3;aK=y-2 if y in(4,5,6)else int(y==2);aw=min(aK,3);aJ=min(3,aK+1)if U==2 else 0;ag=16*U-13;ak=16*p-13;B=d[ag+6]if b else P;A=B if b==2 else P;H=P-(d[ak+6]if p else 0);b7=R%3 if b==2 else int(R==1);aM=b==2 and y==0;b4=not b and p==3;cp=b7*(d[ag+5]if b else 0)-(d[ak+5]if q==2 and p else 0);a1=d[0]*q+aR+cp+d[66]*(j-int(b4))
  if b:a1+=b*d[ag]
  if p:a1-=d[ak]
  if aJ>1:a1+=d[51+2*(aJ-2)]
  if aw>1:a1-=d[51+2*(aw-2)]
  if aM:a1+=2*d[68]+j*d[75]+b7*d[78]+sum(I[:b7])*d[79]+(R//3)*d[80]
  if y==7:
   a1-=d[68]+(d[75]if not b else 0)
   if q==2:a1-=d[78]+a2*d[79]
   if U==2 and R==1 and I[0]and a2:a1-=d[80]
  bT=H+(B+A if not q else B if q==1 else 0)-a1;Z=[0,0,0]
  for o in range(b):
   Z[o]=-d[ag+1]-(d[67]if o<j else 0)
   if aM:Z[o]-=d[69]+(d[76]if o<j else 0)
   if U==2 and R:Z[o]-=d[72]
   if aJ>1:Z[o]-=d[52+2*(aJ-2)]
  if p:Z[2]=d[ak+1]+(d[67]if b4 else 0)
  if y==7:Z[2]+=d[69]+(d[76]if b4 else 0)
  if not b and p==2:Z[2]+=d[72]
  if aw>1:Z[2]+=d[52+2*(aw-2)]
  def bR(o):
   if not q:c,l,f=g*(o&1),g*(o>>1),g*(o==3)
   else:c=g*o if q==1 else g//2;l,f=g//2,c//2
   E=g-f if a2 else f;ah=bT*g
   for s,N in enumerate(I):u=(c,l)[s];ah-=d[ag+2]*g*N+d[ag+3]*u+d[ag+4]*(g-u if N else u)
   if p:ah+=d[ak+2]*g*a2+d[ak+3]*E+d[ak+4]*f
   if aM:ah-=d[70]*(c+l)+d[77]*sum((c,l)[:j])
   if y==7:ah+=d[70]*E+(d[77]*E if not b else 0)
   if not b and p==2:ah+=d[71]*g+d[73]*E+d[74]*a2*g
   if U==2 and R:ah-=d[71]*g+d[73]*c+d[74]*I[0]*g
   x=g+(f if p else 0)if not b else(c if p else c-f)if b==1 else 0;aE,at=0,g+f
   if U==1:aE=g-l if I[0]else 2*(c-f);at=g+f+(l-f if I[0]else f)
   elif U==2:aE=(c-g)//2;at=(g+c)//2
   elif U==3:N,v=I;aE=g*(1+max(N,v),2-N,2-v,0)[o];at=g*(1+min(N,v),1+v,1+N,4-N-v)[o]
   bJ=x-q*g-aE-at+(at>>aw)
   if not b:a8=(g if q==2 else 0)if not p else g+(f*24727//31202 if y==2 else f)
   elif b==1:
    a8=c if p else 0
    if U==2 and p in(1,3)and R:
     a8+=(g-c if I[0]else c)*6475//31202
     if I[0]:a8-=c//2
    if U==2 and p==2:a8=g
   else:a8=sum((l,c)[:j])//2-3*sum((g-l,g-c)[j:])//8-sum((g-l,g-c)[2-R//3:])//8 if aM else 0
   if y==7:a8//=2
   if aK>=2:a8>>=aK-1
   return ah-d[1]*bJ-d[2]*a8
  return tuple(bR(o)for o in range((4,2,1)[q])),tuple(e*g for e in Z),B*g,A*g,H*g
 def bn(r):
  b,q,p,j,v,bE,cE=r;c=l=None
  if v%3>=1 and not(b==1 and q==1 and v==2):c=a//4*(1+2*bE[0])
  if v%3==2 and b==2:l=a//4*(1+2*bE[1])
  if v>=3:l=5*a//8
  if v==6:c=5*a//8
  return c,l
 @cache
 def D(e):return e if e<=a-e else a-e
 @cache
 def be(p):return 2 if p==7 else 2**(p-3)if p>=4 else 1
 bb,aT=19366064*a//10**8,22630929*a//10**8;au=(bb,aT,aT,a-bb-2*aT);n(min(au)>0 and max(au)*2<=a and max(au[:3])*2<=a-au[3],"hull")
 def co(r,L,d):
  ar,(h,aU,t),B,A,H=L;b,q,p,*aU=r;c,aU=bn(r)
  if q==2:return int((ar[0]*a+t*D(a//4)-(0 if p else g*bt(a//2)))*m+H*sum(e*C for e,C in zip(a3(a//4),(3*a//4,a//4)))>0)
  if not b and not p:B+=g*d[2]
  def bl(e):
   z=aG=0
   if not b:
    z=m*ac(abs(2*e-a))
    if p and p!=2:C=59*a//100;aG=d[2]*((a-e)*(m+aB(a-C))+e*(m+aB(C)))//be(p)
   return z*g,aG*g
  al=[(0,a//2),(a//2,a)]if c is None else[(c,c)];av=0
  while al:
   i,k=al.pop();s=(i+k)//2;u,E=a3(s);v,ad=a3(s//2)
   def bg(e):f=e//2;return(ar[0]*(a-e)+ar[1]*e+h*D(e)+t*f)*m+B*(u*(a-e)+E*e)+H*(v*(a-f)+ad*f)
   c3=0 if p else bs(i//2,k//2)
   if min(bg(i),bg(k))+sum(map(min,zip(bl(i),bl(k))))-c3*g*m>0:av+=1
   else:n(k-i>=8,"rank");al.extend(((i,s),(s,k)))
  return av
 def cn(r,L,d):
  ar,(h,b,t),B,A,H=L;c,l=bn(r);x=[e*m for e in ar]
  if not r[0]and r[2]!=2:
   for o,u in enumerate(au):x[o]+=d[2]*g*(aB(2*u)+(m if r[2]else 0))//be(r[2])
  if c is None and l is not None:x[1],x[2]=x[2],x[1];c,l=l,None;h,b=b,h;B,A=A,B
  return x,(h,b,t),B,A,H,c,l
 bK=frozenset((48,196,198,199,200,204,208,209,210,211,212,213,217,220,221,223,224));bH=frozenset((0,1,2,4,5,6,13,14));bI=frozenset((0,1,7,8,9,10,11,12,13,14,15,16,17,18,19))
 def c0(o,r,L):
  x,*aC=L
  if r[0]:
   if o in bK:
    for O,G,S,T in aa:yield[M-g*m*(T if w==3 else S)for w,M in enumerate(x)],*aC,O,G
    return
   c9=116000000 if not r[2]else 0;yield[M-g*m*c9 for M in x],*aC,0,a;return
  if o not in bH:yield x,*aC,0,a;return
  cy=aa if not r[2]else((0,a,0,0),)
  for ce,(O,G,S,T)in enumerate(cy):
   if not r[2]and ce in bI:yield[M-g*m*(T if w==3 else S)for w,M in enumerate(x)],*aC,O,G;continue
   for aA,e in enumerate(aP):
    for C in aP[aA:]:yield[M+g*m*(e[w&1]+C[w>>1]-(T if w==3 else S))for w,M in enumerate(x)],*aC,O,G
 def bX(r,L):
  x,(h,b,t),B,A,H,c,l=L;p=r[2];aL,az=a9-B+min(h,0)//2,a9-A+min(b,0)//2;n(min(aL,az)>=0,"coeff");h,b=max(h,0),max(b,0);n(min(h,b,t)>=0,"clip");i,k=0,a
  if c is not None:k=c
  if l is not None:i,k=max(0,c+l-a),min(c,l)
  t*=m;an,ai,ao,aj=x
  if c is None:
   def ax(f):by,bx=ab(f),m*D(f);v=aL*by+h*bx;ad=az*by+b*bx;M=a-f;return aj*f+t*D(f)+min(an*M+v+ad,ai*M+ad,ao*M+v)
  elif l is None:
   K=aL*ab(c)+m*h*D(c)
   def ax(f):C=a-c+f;return K+(c-f)*ai+f*aj+t*D(f)+min((a-c)*an+az*ab(f)+m*b*D(f),(a-c)*ao+az*ab(C)+m*b*D(C))
  else:
   K=aL*ab(c)+az*ab(l)+m*(h*D(c)+b*D(l))
   def ax(f):return K+(a-c-l+f)*an+(c-f)*ai+(l-f)*ao+f*aj+t*D(f)
  al=[(i,k,ax(i),ax(k))];av=0
  while al:
   i,k,bo,bq=al.pop();s=(i+k)//2;u,E=a3(max(1,min(a-1,s)));u*=a9+H;E*=a9+H;c8=0 if p else bs(i,k)*g*m
   if min(bo+u*(a-i)+E*i,bq+u*(a-k)+E*k)-c8>0:av+=1
   else:n(k-i>1,"branch1");bp=ax(s);al.extend(((i,s,bo,bp),(s,k,bp,bq)))
  return av
 def c1(L,i,k,W,j):
  x,(h,b,t),B,A,H,c,l,a7,aq=L;cg,ch,ci,cj,ck,w=j;ca,cb=a3(cg);cc,cd=a3(ch);S,c6=a3(ci);T,c7=a3(cj);a0,N=a3(ck);Q=2*a9-A;t*=m;aD=H*a0+(t if W==2 else 0);cr=H*N+(t if W==1 else 0);b2=b*w*(m//a);bB=b*m-b2;an=x[0]+Q*ca+A*S+aD+b2;ai=x[1]+Q*cb+A*T+aD+b2;ao=x[2]+Q*cc+A*c6+aD+bB;aj=x[3]+Q*cd+A*c7+cr+bB
  if W:t=0
  a0=2*a9-B-A
  if l is None:
   cf=min(an,ao)
   for e in(i,k)if i!=k else(i,):n(e>=a7,"zdom");G=e if e<aq else aq;v=D(e);n((a-e)*cf+min((e-a7)*ai+a7*aj+t*D(a7),(e-G)*ai+G*aj+t*D(G))+a0*ab(e)+h*m*v>0,"rectangle")
  else:
   O,G=max(a7,c+l-a),min(aq,c,l)
   if O<=G:
    M=a0*ab(c)+h*m*D(c)
    for f in(O,G):n(M+(a-c-l+f)*an+(c-f)*ai+(l-f)*ao+f*aj+t*D(f)>0,"segment")
 def cm(bW):
  b6=cx(bW);V,s=unpack_from("<II",b6);bD=8+6*V;K=[];bd=0
  for w in range(V):bd+=sum(b6[8+b*V+w]<<(8*b)for b in range(6));K.append(bd)
  n(all(0<=l<=a for l in K),"table");o=0
  for ad,i,k,cs,h,b,t,a0,N,v in iter_unpack("<HHHBHHHHHH",b6[bD:bD+19*s]):o+=ad;yield o,K[i],K[k],cs,(K[h],K[b],K[t],K[a0],K[N],K[v])
 def c4(L,aI):
  cz,(cA,b,t),B,A,H,c,l,a7,aq=L;n(0<=A<=a9 and 0<=B<=a9 and H>=0 and t>=0 and b<=0,"slopes")
  if l is not None and max(a7,c+l-a)>min(aq,c,l):n(not aI,"empty seg");return 0
  if c is not None and c<a7:n(not aI,"empty pt");return 0
  bF,bk=(a7,a)if c is None else(c,c);b5=b8=bF;ap=0
  for i,k,W,j in aI:
   n(bF<=i<=k<=bk and W in(0,1,2),"slab");n(L[1][0]>=0 or not i<a//2<k,"kink");n(not(i<aq<k),"zsplit")
   if W!=2:n(i==b5,"first cover");b5=k;ap|=1
   if W!=1:n(i==b8,"second cover");b8=k;ap|=2
   c1(L,i,k,W,j)
  n(ap==3 and b5==b8==bk,"domain");return len(aI)
 n(3**15601<2**24727,"pair");d=[bO.get(o,0)for o in range(81)];n(min(d[:3])>=0 and aR>0,"multipliers");n(all(0<=d[o]<=P for o in(9,25,41)),"transfer weights");n(g==12480800 and a==2**42 and m==2**62,"scale");n(sum(1 for aU in bh())==562,"cfg count");aN=[0]*8
 for ap in range(1,8):
  for e in range(8):aN[e]+=5*(((e^7)&ap).bit_count()%2)
  aN[7]+=1;aN[ap-1]+=1
 n(aN==[21]*7+[7],"incidence");from collections import defaultdict;b0=defaultdict(list)
 for o,i,k,W,j in cm(";oJZ*!7c!1fczM~ObA}4{BD4=ag)ExIjZzo=nZtS+>)iOsRFU=``q!b8Yem2_pP(a{@!29Vp9-q{q^cD+6!Ju7OpT8nE&zC=;NX;<caz7bqV%&btD}Y*JAf}-i+C}^SS`!;Q)nT)S!ijBn?DZD)|Hm&`9)l*H|tK(Q<YY<@*j;ZoIEq$EL2{Z*eXs)A){RkSs>Mtw@Mxy=uf6nx;u(-&JT@k#NbJlA>x4zvVGCWE5b9wJ{)f+ev`soTZxA4|w+%bh5=NDchGrxFl~^m@J+MAFs(LtpI{A_)!Zsnb?ZyFHbh#lmF-9_+AN`Hdv}RoS~pw!tQ9x?`ByO59@8(vPp}NBO-7YZb4_skL8pnOv;Hz&xUZjFG^378K*GV({0x}Tx(Qmsbu>6m?d*kB22NQFR|FriFZwJ<KeigR=NFODi*W}(ycXYAciwpMU#;{?@e9zl$XaqV^WB)Zpw&hwx$_XT{*YI&U7FvDc<CM76<8y1<DWgWN6kfo6~2smW)i**l`_)*X3R10}flM$z+b?+m7l_iebo!H01VRuc{zvArXU`W<XcrA#>Nf++?4Cc~$H3c?Pdw*PFP~#DnlmarQ8U8_I9NfQEQP68Kh@mrvM>B<Ac>4HTtz#*RQ$ial@-QwTTAhq%_!^b^Xptbf36o%e_9O|q9DI4RfbQ%~4oiQR=*8ie#}lD<g0N}o}PneYkD%wT-PEW2pq9SA}9PyIy&=8B9G>ggXCDF5`=#Z{DQRb)erzv!X%IYJo=BzfL`GUFz2_Bxx{nXX1w!U>$`81PXy00L7=;}6|`oiBAhbQ}@#t&me_qHBYD0^c<=ni<7ksH363Y5dbR8Hb_{g~m5J`j8XGSZT9B#udfXTmNyk#E*{D`8lL_!4iB`R@cH$+&<;7eSdnvy}4AQu}_YcOynjsjFd>Fm@4ZB6dk>45wl)OG>py-MSZX2p!9aHUKUPk*q#1Xl7dI3qv$!}IfHvx1)Cm`zFmb`WKn;;KP(+iHS1|9EO$4A`o9FF*N?;v4VJIovw%+jsU0x1?rISH#1Ato+KRGp3LmiGO#Y<q&oQ#DGIu#efnwDZ0Ni~ta*Tx!1WK5PqzCyFV4>W=TF&*6Npsh<-Drgrq7t314TGgqBxfeu@3G{fNYrOSF0amcmIRFb^^r3*%}1O*LTE@7K+V^v%5_N7r#))pN%X%qOttEVyU}_F4cbf<I3Pb^0@5eqQtQDW<!p%8;WG+Tcott6e0cKAlGD>kOwFK&j;3FWhd}Z{DkmostH=l<Z-t9koIbhVi~wUesy{_6a=24#CyN=l^hzpr=eSabyW6BVo8&M=AUxdPSBILflp<-dM%0645Z19py57NlVc-e96e?Z^1);02;vcKF7AMPl0j=X$H)SypJcwF|n@(I;Z7H{0GkNrT#=V?Q|1)GSNd)u+)sHISV#)slx*|Pwo8#vQrnTPsp#Fhj)T_&oV-(*siiv+(Y5rUL0g>QK5oy~Fh!e&~$*V*W^Vf>PEFew+<FG=ZTdAqXiK>zi&XM|DT_;Lz)r}N65M4VV6FQJCyKQOA?xRH;w%q(Zh~uaK&?P$c>7D7wsQ0+XzRFzYYhy5AwMXNV(QSzu&VK!d`^;nQqU*#Q=?r4JmkCxdA0~gp*r5ru(Xogq44S4Mt0!Km4-*Q;)h-bTnDv|=9BAiWp8LrfN;}-3-EVuaRd_kgFMCG%wwkmjR@)&<X&_~>Z+*uYHDt_JXpBods)%vjm83EQEU=-Ndk*X)#ytRg7(w~O^+9eRKp(lVVnOL@w=0ORMm?ja2`!la88)j*)iRZo&?Afv5SZuYnhOf*Rgfk`y7#Cuhr3SeGI4V3RB$XQjB5I+7t!FVl{HDa)HdyACqP-aQDUh#`XDstc^c6dyI`B0jc%5C(=e1tBH>l~vHf89NI>j?g|dtp9rbHy@g8qm{oDDcD|cdaJB?lo!GeKHo5zaY3#RLoCz41Nr=Op;Ytee4{{C$49Lju30{fY4g{=oJGos!1(_zj0W)9I)`nA&~ENL2KLgi1;{9e$IbX<^Fx95I^i74DdqAD7<7xmtKXc^d>GPMO<Lu-kEcYJ}xVX5c|AKX;C>{DCqLXJNi(Pdmb4D>5Y@2<d?k+`eM{miyRE5KxacG`^b9c5-&g&=M$HDSl}e4Y^9ZC^_gFq({h{`}0@F6r}$zjMi@V=F`2n62_*NR_vUm(|t_B=EKiIMm<??xmyB1;_Zig_r;|l)0ng)wT799S3~-Q(0oYrgzmLm}|<U(~>C5c20Kh65hJ=W@dWj&1Jv;UU8Hn0%bIHO&bHcF)r>D&7^&i6oaSo9@|qNlHFCT9$ute<N%iaao?Zyb`tM7JBxYhw>Qs0=Qe@pE2HW}Ra-n2nBmr=0hjb_bAbVYP>Yzxe6`o?NhO%v$q6|GTJ;nUbFf=O-2;Oo9*L#)en4`HSv;K-C+1j?zC7MMy?p)4_kj5H+z>+Z4W$3@l}guWR8VB}wd-E=Mo_kK>lnX=tQrm&ezGpvTX61(rl!h>^k_l--xR_x^?Q1aJ_p=~VSFY+CMqqrcg~uXu|pikzXds6-U%F|E&f;_h$)ePxOIA}Ljb8=e5CM6*im8Lz=q0}HE)1hKV;iJr-1ueot7Ic!o3_A*ih%NXV0#?h=^J2M}(5iKuedL6e`$3OaOcB(~iH99XruJz?S1fI6>vC_bo!jL**u5V#<NqFlt|gD>b`?c?C|}LHv<X4=%lv#mFeDfQ*x5I1NeAGufcEeuZL6CE){+ANKu^{;M0lRf>NzsIEnxSm1><-7_{wRkF!4T$=K!EDV+p7Sube8@CZ5{IwgYb)BgmrkuZnLarTq?3^heTxG^I5&(qowzWlwn`_SSOV!|Hej=qd7|Me?z_V+}a=j9@2}>6}DU2i18z&K;e~KF(fHu;S#s>U?E)yw0YqmSC->=t%?+jDn#4QE%Htg@h$&X7UH~aWkyZPn&foo)B9FX0kRx?LR=%!rzl-g!(MN+NXDCU;(4+K$WB65|zC%`|#*7uE`?95p{UZV_EFviLMq<!sRXve2Vi$~?>3k*P84pvq?9^=~=@*JyBH*&N9RNj?+Tl#q^s>Uut=VHkXwhixJ-8(pq$UoRP?6iCCM5yt=<fu%dD947F5&D$A89_?XZDhh7T0sOUg#~dTtno4K4ig5?C*bgL)eq8mJw&s*g6s}Y^u|*;x8Y7Pa|>-%b2c(!<q=Ivj~*huD*%@RWXI!JK!T4)wc`=NYj)A>-U-v84z*)<J9Rie2iTCMFI%AvnD$bruf{PmK=Lfa{OdzR3UKg^6qfsMhvv&wqXy=nt!l~FF}+1uM?!+GwLwWsMe%1*$kR}CF+w5%--gC6tNu>$70EDUPQGY{)a{>|+QllYA4Cs4=PGj=v0Gs-uBHpV<i@V2mux=~J1F4ENi`e-+5F=1+}(NEA)UQ*2E8-=J;o9CZ<6R;2W9CA=r-0gbUSa=A7cYa-jId!vGkeTs`sZO%D&F1zdmhsZ;FrSe&a-11P-q5P}C9I3i+1Rm=F&kcFde@<b=F7R&DXPQ0SinL)Vg`j~+drarg_%ipCfdx9)&J-O7qg6}cd@Lew?^sZo(1KQ$T`9P>a6X5l}SAl!@YkN9Zkc_g8LMDL@!>GFI+qb;HNOT4mCyddWzru(~@RvJ5M-(SR3{9AT%ft;D795Z<;YawlZr_eOO2QojSr=gmNxKMtLaANn_oiz_j8J>g`5ToCP*hx3;lHcPGsa}C!5xY&YUH%~aW<`;@XdG}&gtH&y3Dsr3vn^zx{<tG4%<5deYU0Lr?{Pdpu^29Y=_ho60ik~826I0JZoj^m@<AlWxBKEtk`>#B6dLBXyM#u(d3OV()G{v=C%8!^Gr9sREZ=m;(`XC9oi9na<to&@Q|N=s1H$<WUSN4I`R<xZ{cYg_^_d@B%SLzNx)lC?4lBt#!D_X<%ev*(;75S#$D)|w-Osv}HJH$4W(g@<$Crfg8{G`ni`9o^F6cs`{EdB}m?DIkxd5v@Q&N;A^*2dX)oHB)&%!@ysx>@8q9OhC@l11x5km=xhI*&f?apVIE62Wt0e-pU4~D_emKOt!vPq@vYi2~^GRqNFHTPID2`AgE!52GPLkB3ttsp;7VWi=8&WHAzrb=?t2|YU1AWaGMUQdRc!P^mue(2m~$?c8dfDoW57RNQ4&h98NEz~yOQ%=d}Af$n+dPT^KN)h-#<CGw%p)J3qOW1|SoDG<!a8FGeY%ab-<~}L_APJ}{uuGeuYECp#P<qLO=Dx+Q#p*ve_^;4&dLI>xb8FV(CYO71%*dlcMtzROd?C6ZA3kkmger!Ds^e4Y(3o>EfniI3T9xOKL`^9wFz1meoczlo?2}VeG3L4tO{eLD3`v{Kq^no!BXi2l(K^9oKw-SNRL_JFfhoesb6UmMtKr2?RMeahDL8hbsMeTaeLv_36KIPE2799<!+r!rjs`_cs^?{V3%&|CU=5=Z>%s{k5+9_9{!_kZ27l|9JVtT9w;MRH!~ezx<b)Wh2tPGo)A!z7xq8AvV_8>}rh+m{wgA8*V~XKyc!h!(-(~n+dcTzS`l+4BF@l;tgCt3!A_)Z}R!zt3m$A#K@Kd=c`tLX&$%k^@^m5G!5S%i%k%CWHFk4Ot%0)2cEkU7);;11El#US$yJgdY4=oFKAV3)MHzxyL@9jdz$if7ntf+zQFcZ9mWLS%qd<t3ZIUfW<DWQFTEEM*e7A_JU+ozYWNOgrHK~{`EWGASt2LeTUNr_Tkbk62y{Zj<WD?lwwJEpV0{hiN}AnBEHQ)yQ4<qdd$wq1n#NtzyDHXe$av?E@UYitP(p)00fT$V?Z6WHAkf8VE9Gzg(PF)_43PH8)?PLBCC{sLQ*rxjefjV+eqj&3528Tw@_*xPUj4_S5=L{vuwyQr_Jr(R*H|I?2M|EZ4oZ9TU-_#eaVQdTg?Hu&T3GFw?fB;wbgBZf2eD=ngG2JwnE2;7R!U|6gWo}E%<lFF8-6_r6>o;4`TG_ucsGPHY4zlRq%`w8t7dCP9tH2F^Av;f<G<iaK_$6p!G5cV<TYtmgW%P-@#i3CF_c&__-EJ};_lL^?+s7Mv08mz*B*R%fzSFxJU6KBf@b@-RtV3Naj=-c|-&r#0g&BQK}Z%|#3qs!f!8L`4m9MmjtPT#onvjLOAEOo}ad;>eHMQ6vBg2BH)DeU~*Dhj!HypB$9y$QO}T+9-J%mgM4e;W)`SXieeoP1@!fpPB{U#sSJD8FN%(QSMq+9qoV@g49WN1^e0Lu(;Jl1ac#+5ii==Iu9J`m-#IL|~31eSROpvL*$Df=G95&1nj#a4(CH!IQdAWPvk@YqxCbrmV#E*aWu==bJx08J%A=PL*#0j9>ri2LKToc{K>;zeSb5ARZ3I{Y{8#q(g;E4+6rbs4eYj(?lcJoN@>7=xUd)nNBpg;O?{jz=M~JlXLZYTb30G<XQ{#p-@mAENbf{BD-5b33vvm%Kp{sBH<Egv(xPPIlAlL_9dgK-`|&v*kGbP4fM)b2IL-&r|7_R{zW9j@TT`NCPGCzexc2;XX)-)isIajRP-`04Y~W_#iJpPrtwdsU*q>$Zi0a>SOin#p#?9l8s*6h1*bQNa!XKIx5{<mGfcYn#4vpMS3!U*hr>fhs})T400pWKtG*)B^6fu*d%>=O)ivhk!0eRtUeZUWbVewz#=F|uhhv^o`kgHX2M&3fR`g{8z^+U^FaVRGk!E=9)mO7xF!H3&d_A_RW6gKI&6;K`PrABmypJ3{eAAQ{P(@V1r5+O8%_$v^aCFXe!tTJ0=L9CH_=*vs>5y+UR7`IZU0y0PM=3fzvvjZ0LoR%~64~x`h7nCCXCRS^e?%gW31o17UW|mrCR9x~j(yP~eAprc)n?90OJXw91V+1u&hG`kIaXC(`6#MKt_fr@$n_W3ZkN|QbN}r9DJ$1+b!4+?#VEf!D1^N7zJSOlVvz4~s)(dYouN{w08278XGabxu<3uW)Afvzpew8~%Nx;~5L^T3u}#I96?ymOCg7y4;Poq_P|{YZj0Mf(I{S-+EZ>85^FUvKMK8k-ny$OEcEH(Hk1g|&<G&oL$XM(e6hHLohH{F^hkIg(W-Oz&SW{BfLBVRXkBrSd;sP;yWq=)@v-|%2u91a*MZ56khmB)QFzPyp1(oIgf2kmgZ(WI{b;*Y6h=bPULc}Tx9>qNhMia#{a)LD=NPdFd6QYzsuiU+yTI7)jc8@-dt>$;2MLW8|nu~7yZ@Bo@>e2K^8Q4cDB-_GI`_rd=|82bE@)zHYZ6&)Xql}BO5qD9by?=C_My$-OBGy&eg<{SY(f3ys&QqDWlL#3MzQxdPduMqjEv#haE4QpW5yYtUj71Br63Cc)J}k6p!{Ha2b0(x(+3CR_lb<0>bqT1dGDN-Klxkhv-WayKINd9lW;B*O?AiGxY5xGG(?ZfU+68!G$h87-r0=+O=&}&YMb2i{L{u(29$*1O{;9F2@ZC9&IhMq(daqoj5@VsY1^Oq|&WW~i+tiJ?77eCebCIOR?u~*^rU%TI-V8vWOU95s9E*)$(Tv0<Xl+MtZax}R`))b(q2<hnrj3E&kq*knV>TD_R5HzB@ls;2w_qYnIw^69<%dr^Gvxl^^seA<U)CN*h5`g?`3YL2E$3;|w3bYK;d8_c_t)eErS{fKOw2DwjzbxmjEw$YqSr;WIQzDm;d##yxp<jl{)8Qb$8h9ZW77FPLW97o^?t+G@pP<}{nzr8OZtOCeFeZG_%y@45dKKj_r6j|U<+D_p52s{OIP>!w9da@$5<gd0^+v_RV7QwaOsPxSz0;4C@n}SSX&mOSO<bTDL6c-4!&m|;dp=I?5#FFlRIZ12c{Ej9b&$JO%vCh-D+7_4#zS`(+Wp5s@-IjCpU0hWeK#nxTIjwYCv#y4m?y{Bj7cXY{}pz{+Q-i9&6S?2RXo_oKY*iH<2~aMz+D2gxh6v%rrdxIRLqa$pxxwC$&T~5ni{2f6H|O(tML#kORQi5RmyG(w9Gpj1!LC)cyDv@I?Gm3;%nVQKv{{MSTfB4sMeO#uYei_oFw+#A+-Wf{?mkrq)A+(3(D&aHP!~=igWt`JzIP<G4M3ojr_7W?16%C0cL*K~FWmk*$gktj{o=oz%ic2t{-egfnL3JmkqO;YAUl+94F6vv%v(FzS8tR#BXWkD51cd5Y4_bVg5-$<GKRV4P8SdnK07bi8=kWMCFHp2XK9!s6~r&Qy|6988vKEXKA;DK#;&L4-Yr_pSzc7lbww29?nB+|@Uk4%nvT_09hDb0UVlIc`JkFb#1m#E@ck8aa&J8S0K?m72J^E)H9jT4gtg%EBKantgSzEXc68p5eQB!kVK&mMbW2n-7&XJE5GHG~*tcnpkmTC{rmuAPwlD%ZBPmVa3!%mD;AOBW_GB8ncvY$494gez-t@@MZR!S%5a>zk90QmzR$D8&yIx<105j3DP0gnrss&0?!;_D!|uRfH_=2k0Z;FQF04`6<uOzJf1%t@4ok`feBgnAY%KG$Os@U?#nl&GS`Wp|BRj(gAzIfZa9p^LQdBJA{<`RSbj9IoE@YQ0jwpU+s#ibG58}mwh94mVLM}EFo2|SkC|{O?Q?8yKRTHzw9H#Z({O1Y+Cph5Xh8i%%g*qH_jt`%y>MxObC=;pYi97RO^iAVI3`ARv~hIiUj8iGu#d^m7HVnk{Kr%k$L#4>jE?=W4I#|V!wbEN-zzuRN}_ZhJQuP*W**q7yPSBfN1HuqWkv|tT$zfa&J6OFn}-)cA32RiiY2pbfh??k=P6LEt-nJq;_!UqYx9y2Q<xOAuW*cF*oVWH<fQWf5RB9npWb8V8TAVuey#DUBt|j$V{W&CdTZ<b%`LdjY@Qt}K3|nD;7y*MM;^eq&+a;Qv2V_H`8>Y}eGqlf+xZgMXN<tz`5u9>bIIBkMEH0vL!P(%v98YyUY9=q!?U~uV-<q3FiGo+(o~F|_VsYHmDcDH5#x*}PQUL#yF|XmlQSF~doDlhG5L2x9y5~@uM+1D<o1UNFS*MUP{M?Sd4ccqTo413+l?3mGLoYSJKh$6@QD~eYwRc%9K6^ZPet!sfK?H@4<S>iCGv9h_NSU_3(w3BZgoZWvZsa?>|+dPqlC1zbgD*E!Px*lh`%_&mr%%neQ`PKGS9JBs6<d?N-&&5x!#1HI<9H8Cz?JV-xsPjbIVdey;>5IJSfbEeJZ!5;Dauvp(3%f!v&dJRgLSeFihOwvF~mR0iY`^w^UZ`Qhn~OKVqIZ!h6hlI?T3Zu&4@c!+%c^=~7ZoipKt5yyUGyYU>(f>Ca4<{&-vO0f1RF?fquQ83{zu-cb?I-J5KD2_hyMKc!i{JnW$cU~(uzSA{FpvBX#k#=ucd!DF#vUpRYi?^n)0#}?hEkK)n4M+EhO39lcf+rp00Nk0ivdwSNY;6gH*_>+ZebI9*x4i7~wk-F~t#=W;r-qi-49I9g-gVaCMZ6yGCl`fjJMWkmLPJKnDVe5H6QXPd^yNysho%l+vI+IO30MUt)MloyO&%dHlp55IFCCUU_1_UW6m%@MUG;I(dq;W;*kHbO-9e*lc@Qmo^t+p>SNc&J_%Q*ppKO7~uo(*-F({it8S;JFMnE{EnF1g>a@wZh^{1lh5OzI-!^HTxWJL=@^f9D^ZRFL)`WPwxba1-q!;SXV&WD-QezvIXvcR>|WjkEJel0SGK*FRd@f<kOgeNa|1{Ie`uV=y%=6RfOi!*~KU6rk3cTwf@oG|v@My@(*+&1W&a<O%dW@o!&S!4{p`6RQ)1w&fNf^{nO}^%CGF#J``ll}aBD0YmP0DsP-)+6~E4@t*ArNYnur%gN{Rn2ka$uxa97Y13yc@*=8aA;2*FV~+L!XW2xYhcW3)<he2{I8nLYiH_mFIbLUXHwBICspwx{7DKS2)k%p5ZER!8CO|J10>GLEUYwkiEsw-M?L@cE1K%)rO=Tlf%>JiGAMa$jW<K%>BjmRwX&Ob2&9d?Qj(=pL2IB0))L;>{j9c!-@)~}`A|Y%WV40t}L)(0b2H5_oCY~RzLVjm@t%|Ur?~gIUIZBO2(CRUY>YTZ?GhwA);hT(2-^N{&4utkP6nfg02=r1BA}?HhHqyd*(&9kNfA1hO<hE9XHy{aN_YAL~eyNUh`Sl^IKqAjMzeYF+qm^k4vM&u>GG0N}pRGAUje{bxJpi9wHWcCz|MOMe8n)E(gXO6RDW!k)lf|q(9Zr!`G2UnEJuFL+)+^o%s5V%|pY_8PgKd!9nJSD(GGt|T4M8NcC3^`ngj(Yoh1h?352=I+f{73-V~xy-6bpwmqCKK2RAbV0UF-7z<OGGU8@I>)r|K>0?e1Q2sE%^vV1JBqMdw*&wCaKE@MKGxzbeY9xQv0RqNn>Vl9?{JFbmQf{?jTzZRhD9@n0%_AYKchb{k$gxP6pgDC=l9d?+~!<o}$B`JfMe{3(8#b@OwCHrWt#%4dPfqf9KxWtWnfxf`95W)n5E(O$h%cNjmGBTjaoHa--mp-$GftlbYn*uwHI{-?QXkQTNF|5&lD;wS!{<-dsEVanjc*k8U{5m5VUk^I-C3bskeTFGTqp7r|(0`z86SQOVk?>Ha?I}<_uvw!Fs8vIbP)g&L2glFP?XV>MnDIwtRAI6z#GC6(_V6>u^`dGxO;5b{R61#OTe!rC|+9UZBS$*yh!t=~IQsLzeM>hWx>%wu$Hb_&LZ5MNLq9r28>;mX=hZTl3Ola0dS4+CUM`r;x*rO^MaphTV<p#v#UV+XX2xYjbY5N6g<|IAkBx_(bRO3-(B9dep{442g(A$54$U=xMNOg;Y<yxce?v<n*!|qE``R5^mcSmAt8D}02J`TQ&tu%|9lPw1zp6&*bNZCjz1DIP3iUUZh>NXR0EdjiIcl{i}-RU4FPVWfSWq<(FnyM8qxPh5tlT3few}HUYuzLyxo7oHgKm6mhII*-Tr!42S{)pBg=MXW3dt{b`7L`Yw^cEsPX5ghT3hIkvl5h(ShIiodiRb;dn~oeAsqTU<&D|4&SC@9UZ9JEfo!{t|D9+Uf2z26Pi0GWZRp>u-Q&e6io>lA!6(*0H#F7FrV#PyacOvlnDru92m$f*oSP_V^xe1vt6G=M-!u8v&v6trTCFsw|Qt|lHp1W{};XJpKplQN|yzFWf589DXRY!b&!>mf@&f{JF-2WlIssv%c3o^SDP&ILo9*gZ3y1VA9l@7OXAt1Cdfc(;3?fE51BNzjV=TbdlpfDsWFYd%~fg7zpUW@B7Smk`yJpXJ-t&O%|=i=O&bhQ#KAy0IALwETikq|VmZTrkv3z2>N<1?}@l0;PZ>zEcCeh&jJTHVZ%mYw)z0_Wmf7suu5HUDpkwU^1G4ZvWmt6sILP+5)MGK5@a{=HW&HD?T=B=31hIHDn4nnm=jGAEcT8C@zbA*qyAxg5I?_rbO6|8OYX4q{StdHjQAr6E;BWT!8q%&A2Jq5HuS;(+|#?$EeA3a+e{S2cx6oK6Z|ZM|Bt*Pmq*?1D`Oi6}If(m9yC=1dWdQzN6mn1{s@7UEmk)8sv;m>r!D`OM0A&NkDd6dUSpdfY{z4p7HnMSj>C)i-$(Z*N+nYTox+9t|40=%V1>LjY;r;?2-|$fz)egS=p@&sDpJ^IbpRffvs%AmDL?qx$+pp+TBi4n1JE4Q6M`J2SiH_qV>sFp>ud288+Gz15%VF2v2T(tjxvNg;@01xWVPSn|9{2DE&L32i~#2mq?^BeyP4;&(%_%N!Y2XU_g^+F8>1rD>fg1xlY#54J-S>vB}z(o>a5XCO$m|94rHL;<)vy<Z$}z3)zY0pAA*vmKTsd1f0#TGrF!$N+|DyW&rY)M`JnTds$9p-+Yx-gYd^wQOagBMr>7=xgL*G33XmG-la_l}nUM368!IHI*tM7TZbkzdl^4p-3w7|4FK%WK*=3sJzcrVi)>Es>M3R6bGW?e6jdVnC#Ln<HLD9$7A?U#q<r_+Q4DUuOSEMx0?0kyY%A%iRmd7sT-&yRkAc1D+zEZG({&~YOA*+gk0{bG|MVS8CJzzM^JtJ;>Tq|+lkX7RzP4}(p^~EQCq4K7>}?725>lnH|~waK4?8~`^Inq;K+WxTrQ6kco?WPCB2c{`3~&*WXI;To$z}gRqz6F&p;!0G&z8mTrM74%2OC&_EZE`Zni3+n!tZ)0>^{o&nKYQ3pVX1_eEGM32a0VeU|7_q~!g9i~4F}yB<jd&1mQ6m-rtrN32HcTFha*B5M-~tMEd;jmTN<K@3~TI!vI$7IhA`u0;Kg^-{1bcif+<$SX@@u&Y)h%rfmo64(6-y+p$8yzE&mRiNU-roCH_5rmpP`<aS<>Pls`@9VXeUR&xl=3eFhuuIu;^Z8wox;S`dt(2|=T(!u`0kadDGco3Y&MIgZa!S$hV7n+sF<&JKrs(8@Jayr^HnI94y?(r2d2%!8ppf4vEXJ6G&=z{@4kr5QF{Vv)Gb6Fv%a77@qTQPf(!I=`S_)?OonCYD8*y^$z4@`Oek0GYUfzIZ9t8$d(fb`rL!3lKJnBzAF@nmDljCO&hk{zpLgl(V(K-EAN08!tWdLe#h;#>Qp-}4agRvqHsvouD1vJn1Tnv{S-p1cIFhH%4d}Ef16fUXL8C8(-0W_pRep7e!mTU`kyZ7%JlP$efiEAmLdUcFi=<5H#gE1k*3uJna`K_pRiRuM3dn<~W?LnKFk7kfiB6N8!KA7OtpO{7kM(k){3?`aq&fU!?Y0e}!kP&~<k<Lo&3YvFbbzZ=0PlD450pRt(_rk$lgJ$7WE<E;?7)t_MhU4jzP2pW#L75gZ@g0-rT7c|@{_-IK!XBTQD`W_qikHfg*fw`a3hK+YVOj1MV-ZGm^mPNREbdWRy`gGauDaZ4A0i8w`j+PO*puTWm-&Fzy`zuigs7}{IqSlk${yoKbzyV48&gc5xypVc<Iytbs;z=(6_Oc-aE~0(PSL)BVKinYBR}xi7NS-T0c#y7s>Odm=4$+eCtB1HLlX*tm*?p^2@;iDP;TOL#YdN2wIOM{<89K}Wng7q-?zmqRAVt9w=Jv4BVFJ#Xirepl%PeYJ2EcaUF$7b)}1<bI%n-|FssSlELOT3h0q}Y=FZy*-BJ7>H<gzZz{c~vRPreV25v2d1_2{Kf(~yL5)~Z1c(Yswq=+cTEjdOYPeVriy06AxDpF=jkj~feZ&>uo((p!fGAQO*%ynz@^D6GSq02FQnw0;gZYQqO?a7aG3UX2E$q|X}x9{{K%fK}5NGAzq80CMI;8;h*PnGP*V6fbtYmZyeGe^jqHXvqk4avF_Uslt>!BLBE*KT*Q0j{33)G}in9Ew)VaQ5AVzr~W@r5yVXjEqab#CObx(*hJ7m}WNILRd@G{0&>sc>N9?G;w(Q^5R?Kb<U8*2LS9=DHQxJY>GO3;B-2q<&F$IGCS-HNXhJ-lHlINGf`*keEaiML6cHsnAid1mj+3;B0s&;p%0N6E6$2$cOq!k0$$o)d&7i;l82RaWV`>X%ZTjg1a^xr*PPF|AvGHopMx!Q%wRsPEY58<$^qGvOY8}rhq(Y_0k#sDn|(*bbP`<9B%dc8RsB?MKyk8k6jRY#WfPEEQ;&}?wG4A`lPyVQC)nVwIBxR0MCtq#&OTkzCQ-i-gP&EJCsxZYXBmSDY$aAld;@CmkMXoVrd=sAowsAP3}04ODm$7vGm{a)ywrIicy!AYV68s5bNLS-weqdkJ>tijP9%B9rY3-Sv1BO*U2m<}P|PdqWOEK>d~*VzlV@|{SxK9D12X<`+&5*}1pY4dZ6fBM=%F-YLh|xja^UyEX2C$N`A%Z!>;q+c9(*+{!vNsLI}`ihvRGtr?DYFoYCxO#5-gQd0m-%Dcp|HSuf!{ns0`|ljGigVDMA+(z~<W`1J(p|-GCJH1AFwz056PTa)B!s^!o}V`(X&jj_SdL<J{`@8wfQ1?dAyq{b~!?V$!^f6@p}_6fa1}wQY)+igXx4w8q-+FNdC}>Y@GLGi&bok}`ZDoL*8LtsjpHbMMIWl5+Lg89<8tpfnoa2?Z0OX{8*oovKx<Ng0G~M=~a051HKvLLcw)IZ7ZMADn`WQa?yXt4L<O2TCAASX^mZfn*oxwKPP~1mrg`=%urEw3f$>xBrG1J3_W749XEH#!{YzuijgLpkieC7pT4e@@=gW9wi;;|DCJmBD@^#O^}mLZNHF%@h?HiD~6e>E0}$$wKVsL`b3>XZjS-4&+OIr@C?ww;~Z;ag)I7_@d)Va`&Fef41u*E$`Glg?vu!#`X?QI*phj5(qc}V=-;HCEi`LSs8L)h&F3#esKG8%a^f>oiaC&=o$4E#U)DB~$VO6>zM%0Mr66+hJHLmDW9D~0v_xtHYigK?c!5ZhEo0W(zby~GA>N1<P^g*a@W}_;9C(YZFvpb(>h&XhfQSNr9~vzUmUYM!btpALOpIk75&zYV9Q`+D?c7TH-=4?9x(xb!*>|&%&QIMC_=vKU@M=<=a0C+ZbpVJCA$I{~K=(#Ja(%btYcpS~H6!sX;gmWXP=J>DM!%-V`iZmLS~4a^W(Zo`$=LvG%wfFPE%rv0<Sg`(G*oR@6MhM@r61c)BoG*t4a*Z&pp>t-^>OJLzavymrFi{t7{4M`y8gQ8-rvs8mhtgpe}h>A_9m2%f*3{DSIhvTZ_-8aixHegQurXV+ZhW~np6zogtYjuDIM49myt-u&2B8o8+E{0uhWpD)ZPqBQakfM49+XeLU#g09z_GjLK)?B9Lp_J95jF`CmU#UZTopaq@m5;hz_pf$cBjl-MByCUkudq%)aN=nS**s6-bgUrp1jRC3}<b*fJ>7%Z26SQ1L>lD&dcV(Tjl7B`T{B6zdc~ema`n6}D~>uM!gxq8s&<IFun0AmOQRIm(cTLF)NyCvN^6wP3nwSshd|1!eSgnDBXj6@%z=xx*C@wxpPSx4Cxo9)`=a0)icz34cM*SftqzTKm+n-4tvR)PoC=lHV$Wf=^Sr03)}$M_c*cwHd9U^UcnZ^!`)@lhKsZI^G;WETyJe-+t5W8GjIsRp3?cmJn4&GmR(wEC%5bx{yk`=08PROcZX*Z)y=LON}L->^k-hsouisGOrT=Ep>=R^zc#r`pj&f8so~VqGu3;YgTn9Pq}oRI<Zq{kN`_1X4s9(@5I)|jww&b*dWQRp~q&YNb&a#&w{nj)7W5ZxzT5LM4FZwY!ZK%e{$%&Q~+HeqmCn?F?dUvPY^E=1p_$%XuQ*Ms<sst;6BIl-)BlV?3e7cUE?9mYekflCy(^7rS`z%N`xKXp7s8ZMS|!9cJ1^Q{Q9BpliVLXl;eN#kV1X4H%#^5c2RpIVW*U=*DdCAcM#{hKB%81iE<G29U(tO@1B*I1#cu^_$73C$YjNupH4oE(BfFw_0!_00({g5HdQ_>65he<9zNopm#7km*EtmTzv$E>Bfi)fX5j-Ve!~a`3IPUJATo4L#49~-iqUA#*~uqnc{XkJ*{@p*aXT#sq^hk}9)K$3iGFM{kw-_DP^TC80{^$PQO?+0?f9P$LmM)$qWtXRX)E^}#Pn|NjW&Npmw`)7_UFl6xJLXZ@+)`<KaP|&dd(Mjj@Hae(+b$=*+gR2W%^f$(@y68B@Ur*{ACn(Nh8mG9-~i^F3mL(A7i#@Cp}QyAVA0Q7SZY92+c{l5f?EBfgDLb5q@=at>;a)GZxsA`V7ej1E7BhMP?1`y-DszQ%SXsl`hF_Cvc&qs!ZE{xatln-IqgI`Hh@C3r$-AP06X`W$iHr!!}Nb-Ao(=r<3#ujz-Le<U-Njj*Z!gsiO@<qT-3erF!v=NzT_Y&w}*7c|l^W8pi3|1@+=th6FC?^O=5;?m^HvdqMf(HJjv%?ldUmG**@BT})5jK00#jXoQk}IM*>tLWi2sWmOrPftc9&@kyHE<a{E#JS85k`Yhfo&{SkC1|g<hw7Pjo8oR_3-x_C=-dPT3$zSK__@t?(-|Y&JB{SXF@mK*H^D~a_qce^S6%|VcDieI=?&scu^5u;@MLGfG6~0Wiw3Y#fWbx3}jupO?Wc@`TNJcVmAR5!l-qoF7jE3zM#5)cO9+grEG)73C#naJBAzrmDk;dz~zLA8Q{UptH7QVg>{WU}{o<Sx~a$8C)Sh~?E+B|T<MdhsYK>oU@5(_r48rA^2O0D2dgL*D{Ol~A=DwU#?0jn7Uu3H*|ZEmF#rNL!`QKeLm4#`?t8$PF#*7omPqBjHC0ym;ct%;HEL}&=;(zMs!0DjhAydc@YjU{}Rw_H565yXp>yj~V5$o!_fp7*o|T|p*Y!?!A5DK;x7_hveJ6#5mlTm+S?44+K}e%T)o^wp)JC3Qi~<6||%%nWhD%Rpi$D>G#0^Xqz($bS_A*MxIuhk)vp#M0}sNfkv&fUG)rqLHXddpO|6xOa7j-asUVfz#ycIzr=Cg^u;-<Y#=B3%v`LBjeE!ETH1s0okfFTsXwIg3cUJD&TlfbxO%JA{LXZ0|nzU9A0kpCid?Ipm8o(4{Z+K6OCfne2QNtVZ&|Gjoy%!_@&?XL0`hD!ETt?Z&u~h`PfqMVDeNp;!qxc&=80>v@OrPPu}9LZpq??kHbZ6&6PGOLk{&mv5yhvjQ~RKX@DnEPV$}&!XSyWaR5iSeHfV&cGtXnNc7ZmpvuReQNP%VlxMVshf|ob;>J%_#iR7Gk+QGS<RD#_y$cr3+K2&K+F9WzMV>&LsG}SZ{F$R}f`7w6_&d_pOGXEp!lqJoA)FmdT9AsHzXYFn(s%w(Ffu=o^)PzO>(#1G<_l_@y`JpDhLj_{i_fULP#2)WAnjVD7oX9DAb0Zcsp6#*VoYUUEPl_qd%6+_I*zxb+}HRTB<jPJk3Gh$8B)*bY<J*7g?d%j(a&L3^Pp$T3W?1XN~y6C;}3C$|6X;Gu(%D5ixN4L865Xm{&;9NFZc=O(Gocl8Fjx!6wZJo`0B6_HJJELi1?Ao^Db!}QjQi#4%RG8RFgjgjWprZsofC#IZV3_emSO?=0D97_)%;<@(bpl#C*uwqF;hM6TJetSLQpv((DGc`<fR8O{=oFfPHMf!f=NnmLSlvGg`&^mr|U$9W3cR5K04<fRyKqHD^d>-#-%{3~Mz=(q_pzCE07yO3cS$zZu^L^s_oE&#~Y^ZmbM3En;t*CsaMJ2jiOYtG-Sg9TPUQ%nst(Sdt@;zoCqY&Vv6{Ix?tgXVeSrN#Iv`W``<ZF+m*uWiKx;o9Av)2?=L}AwPdS^8=tM(B@WOzsC*SIH~ht;dEejk0K_$gy$D)LL(b2Y2p!&l}#(nSXhO=eE0}8E(vP@00"):b0[o].append((i,k,W,j))
 am=[[0,0,0],[0,0,0]]
 for o,r in enumerate(bh()):
  b,q,y,j,cB,cD,cC=r;u=int(b==0 and y==0);a0=cq(r,d)
  if q:
   if u==ae:V=co(r,a0,d);n(V,r);am[u][2]+=V
   continue
  f=cn(r,a0,d)
  if u==ae:am[u][1]+=bX(r,f)
  for h,c in enumerate(c0(o,r,f)):
   ad=b0 .pop(512*o+h,[])
   if u==ae:am[u][0]+=c4(c,ad)
 n(not b0,"extra data");af=F(d[0]+d[2],P);n(af==F(1497742839,P),"saving");return am,af,af+F(aR,P)
def semantic(ae,bZ,bV=0):n(ae in(0,1),"entropy ph");c,a,b=bQ(ae);e=F(bZ,10**20);d=F(bV,10**20);f=1+(F(1,2)-d)/e+a/3;return{'checks':sum(c[ae]),'local_reserve':str(b-a),'saving':str(a),'semantic_increment':str(a/3),'coefficient':str(f)}
