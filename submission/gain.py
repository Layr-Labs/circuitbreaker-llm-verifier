"""Open-edge suppl., proof A.4.
On edge (a,b), 0<a<1, -2<b<0, need at b witnessed child and a
neg supp. on other br. (D for tier 3; D or J2 from 7).
Use §10's I with this substitution and pos parent a. At a
need wit. at x and neg incoming trit from z, x>z, or swap,
z=s(a)-b-x. As in A.4 latter prob times W(b,a) is
  2 gamma^2 int._{x>z} B(a,x) [W(1-U)](a,z) dx.
Use only pos arguments in B's convolution for lower bounds.
Given edge modes halves are indep. at depth L. Both
raw sends across edge are nonpos by minus on each side. If
updated sends stay nonpos, both bits with these sends are zero,
so a is eligible; insist on actual zeros (replacing updates: o(1), §2). This gives open single at b with unique one and unique pos-coord supp., disjoint from closed singles.
Three choices of a; integrate prod. of wtd. tests in da db over
8 pi (sums baseop,opened with factor `of`, before failure charge).
arm computes latter int. at scale P like D, using d-blocks and
2mx_left >= Rf(i+d)+1-mb_left for block i of a. With j=m(b_left+x_left),
mz lies between Rf(i)-2d-j and Rf(i+d)+1-j. The win est uses zero across zero
or beyond stored neg range; else take min. mass minus
U control (difference before min.) over all possible four-by-four
stencils in §5, subtract 93, clip and floor to scale P. This
bounds W(1-U) by convexity and same unif. error as §9.
For a=low-j, b=high-j we have a <= mz < b+1. On neg
side include every bin from (-b-1)//(n//12) to (1-a)//(n//12); on the
pos side include a//(n//12) to (b+1)//(n//12). Each span uses
four consecutive controls; d=2 divides w=m/12 on first axis.
The tight est bounds same difference on width-(m/96) spans. Refine
three times by §9 in second coord (first 100 controls
from ctr -1), taking floored Bernstein minima, then similarly on
the four first-coord rows. This gives 8 subspans per orig. span.
Put w=m/12. For each d-block minimize pointwise over all refined rows
floor(8i/w) to floor((8(i+d)-1)/w), exactly those meeting [i,i+d].
For mz use inclusive bins floor(8(-b-1)/w) to floor(-8a/w) on the
neg trace or floor(8a/w) to floor(8(b+1)/w) on pos,
with same error and scale. Use only full slices. Both ests are pointwise, hence take their max.
The first-axis refinement in tiled packs unsigned 40-bit lanes:
inputs <=2^31 by clipping, so numerators <2^35 and shifted cross-lane
bits are masked away. For mn sign bit detects strict neg
difference up to incoming borrow (a tie may select either), as in
§9. No cell-mean approximation is used for this spare trit.
A tbl lower bound V on W times event prob (scale P)
permits thinning to prob V/(PW) given edge modes: use an
indep. coin with needd ratio, within that half. This is
only for estimating probs. Clipping caps tbls by rational multiples
of lower W: v bounds m|second-r first+T| by endpoint monotonicity
(10000 guard as in kernel). Cap arm at 4262423/20000000 and I here at 105471693/10000000000.
For raw nonpos becoming pos failure bound is e_+ + R
(signed increase plus downward bound, §3). Let N,S bound its
int.s in edge measure from b to a and a to b on this rectangle.
In cut_cert.py charge 4 (one-based) now integrates this rise bound:
`jr` selects exactly these grid cells (-24..-1 against 0..11 or reversed),
all retained since |u|<1, |v|<3 by §1. No tail is needed. In `cZ`
use 0 or absolute bound q when e has known sign, else use
2e_+=|e|+e, i.e. halve q (even) and add half signed mean upper
bound at scale 360, including 180 times remainder. As in §8
multiply by opposite mass upper bound n, add refresh charge s.
`loss` divides respective subtotals as in §8, without rounding down.
Brdgs (§10). Two prelim. twigs have neg brdg
parent c. At each b need wit. x and either neg supp.
(D at cost tier 5; D or J2 at 13), or pos arm above. Signs
and wit. identify roles: arm has neg side trit, a
supp. is zero. Thus in I add arm term as well, using its thinned
tbl. band uses H for negs, zero offset for arm, repeating
width-two rows twice. Sum before flooring, cap I at 53672113/625000000 and thin
(thin,wide tbls; baseG,brdg sums). The brdg side conditions and
thinning need only br. randomness given incident modes.
Closed twigs are zero by two closed edges. For pos arms impose
successful sends and actual zeros as for open singles (c gives the
closed edge). Each twig has d=1. Include both twigs with brdg
and each twig's supp. at costs <=1+2(1+1)=5 or 1+2(1+5)=13.
A brdg c cannot serve as neg supp. to either twig,
once a-to-b sends are nonpos (charge all failures of this
direction first, including o(1) depth discrepancies on fixed window). Its children
are other twig and unused w. Neither is witnessed: w is zero;
a twig receives nonpos trit from its arm or closed supp.
Hence c fails D. Also w has two neg zero children, excluding
D and J1' by w<-5/4. The other twig has witnessed child, excluding
J1. Thus c fails J2. Consequently successful twig payments are unique: their
one is unique, their other supp. cannot be brdg to them,
and they cannot be singles. A successful brdg has unique unused
br. (no one child). Count each successful test only once.
Charge spoiled twig incidences at b by reversing c--b. For each
b--a, failure b-to-a costs at most (4262423/20000000)N over singles and brdgs
together. Indeed thinned arm is indep. given modes. The two
b-side br.es must be wit. and neg supp. or brdg.
After first failure charge c cannot be supp. as above,
so roles and brdg, if any, are unique (x one, c zero, unused w
has no witnessed child). This holds even if both b-to-a sends fail;
charge both incidences. For failure a-to-b charge 316415079S/10000000000 for singles by thinning I. For brdgs
charge 53672113S/312500000. Indeed x>c: else x<0 and wit.ing forces s(x)>b,
whereas s(c)=b+w+(other twig coord)<b. Given edge modes expose
b and c splits: c is determined as smaller, and either choice of its
other twig needs that thinned test with prob <=53672113/625000000,
indep. of failing half given these splits. Drop all other
needments. Thus deduct R=12787269N/20000000+316415079S/10000000000 for tier 3, and R+T with
T=161016339S/312500000 at higher tiers (three choices of b--a).
Pos singles (extension to A.4). At 0<b<1 need one witnessed
neighbor and two supps, latter at coords in (-2,1).
For neg supp. use D's br. test unchanged with this pos
parent. Split it into L (wit. coord neg) and R (pos).
In L both children are neg, hence closed to this supp. Also
allow K at neg supp.: both children have D with neg
parent (the DD part of J1), so again both edges closed. K is disjoint
from L,R: neither child is one. At pos supp. use strict
arm test above (unclipped), denoted O here. Write V=R+O.
Use LL or LV in either order for cost 3; from 5 K(L+V) in either
order. Call one L or K strong (K if present), other supp. weak;
for LL fix roles by keys. Need actual depth-L trits: strong sends
minus to ctr, weak sends nonpos to ctr and gets nonpos
back. Strong is zero by closed edges; weak has minus from its spare,
so is zero too. Ctr is zero, d=1, its wit. unique. Include both
supps, each in U* except K which includes its two D children.
Thus inclusion costs and d=0 condition of §3.1 hold. These tests
are disjoint by signs, wit. and br. types, with LL counted once;
neg singles and brdgs have neg ctr. For fixed b and
neighbor coords tests before send checks use disjoint
halves, so prods of their given probs apply. The
factor three is for unique one after requiring success; charge
failures separately inside each of these three alternatives. On shells retain
these local conditions, including actual zeros and child signs.
Before send checks use depth-L side trits. Strong raw is minus;
weak raw nonpos. For their updates §3 bounds upward
failure masses by g_+ + R and e_+ + R resp. (R refresh, not
br. R). Given raw minus first failure is hence
at most (g_+ + R)/(1-B); given either nonpos raw the
second is at most (e_+ + R)/Z: update depends only on raw and
modes with indep. marks, is monotone in raw by interval order
and resampling rules, and raw zero has mass Z. In wtd. units
`cZ` checks these ratios <=13042890878535267499/500000000000000000000 for
strong direction and <=5777254175772505719/1000000000000000000000 for both weak directions on every leaf of relevant rectangles
(sender rows -24..-1 against 0..11 for strong; reversed and
0..11 square for weak). They lie inside retained radius by §1.
In k9 row h is sender coord b. The tests use upper
residuals x,l and refresh s before multiplying by the
other mass; hx gives pos lower denominators W(1-B), WZ via
w-C and C-c. For upward bound, add signed change to the
corresponding downward bound in §3. Given failure given
br. tests uses these same raw-specific probs: at fixed
modes update uses side inputs only through raw.
The br. tests don't inspect two outgoing update marks. By
§2 switch updated sends back to actual at total o(1) cost. With
strong actual minus, ctr raw to weak is nonpos; its update
also uses indep. marks (no test used ctr marks), then switch
back likewise. Thus retain >=1-13042890878535267499/500000000000000000000
-2*5777254175772505719/1000000000000000000000 = 240589927472846113391/250000000000000000000 of prelim.
mass up to o(1). These are prob ests only.
Use A.4's single int. with those prods. Extend D and
arm columns to pos parents same formulas: D now
denotes geometric and wit. test, not automatic zero.
Keep arm unclipped there. The strong,
weak arrays separate x<0 and x>=0 terms of D before flooring.
`plus` takes floor1 of DD alone with parent offset B..B+Z-d for K.
For these final prods use supp. origins -B (O appended at zero;
repeat d-blocks as before). Use dot as below, origin -2B: cheap uses L squared plus
2LV, factor cf; bright uses K times (full D plus arm), factor 2cf.
The pair certificate uses only neg square.
Mesh derivation, proof A.4.3 notation. Indices: mesh units.
`single` stores lower bounds on unpaired x-cell means from §9, `column` reads
the paired sums. b-cells run down columns in reverse.
Pairs. Use b in [-7/2,0), with neg x and a, or one neg and
one nonneg. In mixed case keep only j>=Rf(i+1)+1 so z<0,
where j is sum of left indices, i b index. Trim `first` leading
zero entries from X neg blocks. Then square starts at sum
-2X+2 first, mixed prod. at -X+first. Double latter for both
orders, discard k=max(0,Rf(i+1)+1+X-first) terms and align by offset
X-first=len(left). Alignment/truncation: whole lanes.
At fixed positions in two unit blocks, W as fn of mb uses
argument (Y(mb)-ma-mx)/m, of slope 3r/m. The Gaussian M(t)=exp(-t^2/4)
has M''=(t^2/4-1/2)M<=exp(-3/2) by differentiation (max at t^2=6).
Thus W lies above its chord in this b-cell minus exp(-3/2)(3r/m)^2/8.
  At m=384, P times this error is 64exp(-3/2)<3570082562374877263/250000000000000000
  since e>6613313319248080001/2432902008176640000 (series to k=20) gives
  e^3>(16000000000000000000/3570082562374877263)^2. The concave correction permits
  deducting 3570082562374877263/(250000000000000000P) per endpoint
  (ceil(3570082562374877263 sum(z)/125000000000000000) total in `A`, rounding up).
   `kernel(t,1,0,...)` at t=i,i+1 bounds each endpoint from below unif.ly
in both blocks. Interpolate those bounds and subtract 3570082562374877263/(250000000000000000P). At fixed b,
a and x are indep. integration axes; B is nonneg. Multiply this
lower bound by prod. of two `single` bounds, unif. in b
(valid where chord bound is neg since true prod. is
nonneg). Integration uses mean of two endpoint bounds
minus 3570082562374877263/(250000000000000000P). A applies
ceil(3570082562374877263/125000000000000000)-unit deduction; factor
3 gamma^3/(16 pi m^3 Q^2 P).
Closed arms D. Rows h=1 for second argument b in [-7/2,0), columns d=2
for first argument in [-2,0). At row i use paired x sums directly.
For t0=Rf(i+h)+1-left(ma) keep blocks starting at or above max(t0,t0/2).
For x<0 need 2mx_left>=t0 (`p` clips past leading zeros); for
x>=0 need mx_left>=t0. For column k and nonneg block j (from 0)
this last test is d(j+k)>=Rf(i+h)+1+2m. The unif. kernel depends
only on j+k. Zero its prefix (`shift`) and multiply by reversed
nonneg-side block polynomial. Coefficient length-1+k is needd
dot prod.. Add neg-side dot prod.. Scale by 2 gamma^2 P/(m Q P)
rounding down: pointwise scale-P tbl. `J` (not fork fn)
takes minima over consecutive pairs of D rows on common square,
giving d by d blocks. Dot with transpose and multiply by d^2/(8 pi m^2 P^2)
for P* certificate.
Nested supps. loose uses win and tight ests with W(1-F) instead of
W(1-U), without clipping, for O. At fixed parent block, in prods
repeat width-two rows twice. If row origins are -R,-R', then by
triangle overlaps convolution at mesh node y is coeff.
y+R+R'-1 divided by m P^2, interpolating linearly with zero extension.
add aligns prods by origins; drop overflow terms (nonneg).
For J1 use origin -2H, adding 2DO; free keeps only that term at
i<-5*n//4. J2 adds 2D free and 2O J1 to J1. For fork block i with parent
block -B+j, B=2m, use all bracketing nodes from Rf(i)-d+B-j to
Rf(i+d)+1+B-j. floor1 takes min. or zero outside, times gamma/(m P), rounded down. For singles use D squared (C), D J1
(small), and 2D J2 plus J1 squared (extra) aligned to -H-B.
dot(r,M,p,span) sums r[k] times min. in M at
p-k to p-k+span-1 inclusive. Lower/upper-exclusive limits
j,l keep entire range in bounds; other terms dropped. The
simultaneous minima: packed sliding minima, reversed.
For ctr cell i use D column (i+B)//d and unit x blocks starting at
-X+k. The integer nodes from Rf(i)+X-1-k to Rf(i+1)+1+X-k bracket
ms(b)-mx. Use span=Rf(i+1)-Rf(i)+3 and p=Rf(i)+X-1+R+R'-1 with
the unpaired B bounds. Factors are cf=3 gamma^2/(8 pi m^3 Q P^2)
for C and extra, twice cf for small.
For supp.ed pair bonus on -2m<=i<0, z[k] in code is pair
convolution coeff. at left sum j=-2X+2 first+k. The remaining mesh
coord ms(b)-ma-mx lies in [Rf(i)-j-2,Rf(i+1)+1-j). Thus D(b,z)
in same column has possible row indices from Rf(i)-j-2+H to
Rf(i+1)-j+H inclusive: same span. Multiply each coeff by this min.. Add twice sum to A because its scale includes two endpoints,
whereas this min. holds across whole row. Both terms use
P for their remaining weight. §10: supp./brdg, with
unit D rows (successive supp. offsets in D differ by d/h=2).
"""
from functools import lru_cache as cache,cache as ic;from array import array;from fractions import Fraction as R;from math import sumprod,isqrt;from itertools import chain;import sys
def flip(law,cert):
 E,ROOT,T,PI,GAM,expneg,a8=(cert[k]for k in('E','ROOT','T','PI','GAM','expneg','a8'));n=384;Z=n;N=7*n//2+Z;X=3*n//2;Nx=X+7*n//2;a8(sys.byteorder=='little','x')
 def vec(v,w):
  if w==8:return int.from_bytes(array('Q',v).tobytes(),'little')
  b=array('Q',v).tobytes();o=bytearray(w*len(v))
  for r in range(w):o[r::w]=b[r::8]
  return int.from_bytes(o,'little')
 def arr(t,l,w):
  b=t.to_bytes(w*l,'little');o=bytearray(8*l)
  for r in range(w):o[r::8]=b[r::w]
  return array('Q',o)
 A=[]
 for j in range(-19,45):
  v=law[j,1][1][:75];dif=[abs(x-y)for x,y in zip(v,v[1:])];a8(192*max(dif)<=10*(1<<30)and v[0]+sum(dif)+v[-1]<=3<<29,'x')
  for _ in range(4):v=[q for a,b,c in zip(v,v[1:],v[2:])for q in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
  A.append([(a+11*b+11*c+e)//24 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])])
 l=len(A[0]);a8(0<=min(map(min,A))and max(map(max,A))<1<<31,'x');o=int.from_bytes(b'\1\0\0\0\0'*l,'little');v=[vec(r,5)for r in A];o39=o*(2**39-1);o37=o*(2**37-1)
 for _ in range(4):
  w=[]
  for a,b,c in zip(v,v[1:],v[2:]):w+=(a+b)>>1&o39,(a+6*b+c)>>3&o37
  v=w+[(v[-2]+v[-1])>>1&o39]
 def mn(a,b,o,s):t=a-b;u=(t>>s)&o;m=(u<<s+1)-u;return b^((a^b)&m)
 def mk(v):
  bias=o*(131072-558);mask=o*131071;nz=mask
  def halves():
   for a,b,c in zip(v,v[1:],v[2:]):yield(a+b)>>1&o39;yield(a+6*b+c)>>3&o37
  it=halves();a,b,c=next(it),next(it),next(it)
  for e in it:m=mn(mn(a+4*b+c,4*b+2*c,o,39),mn(2*b+4*c,b+4*c+e,o,39),o,39);u=(m+bias)>>17&mask;yield u-((u+nz)>>17&o);a,b,c=b,c,e
 rv=mk(v);off=-(2*E-ROOT)*n*T.numerator//T.denominator;Rf=lambda j:(2*ROOT*j+off-10000)>>80;S=4400000;c=(E<<72)//(2*(ROOT+1)*S*n*1536);oN=int.from_bytes(b'\1\0\0\0\0\0\0\0'*N,'little');m32=oN*(2**32-1);o30=oN*(2**30-1);o22=oN*(2**22-1);flat=array('I');single=array('I')
 def mn2(a,b,oN=oN):u=((a-b)>>63)&oN;m=(u<<64)-u;return b^((a^b)&m)
 KB=int.from_bytes((b'\1'+b'\0'*15)*1000,'little');KB=(KB*((1<<127)-740000000001),KB<<127)
 def kwin(xx,h0,Wm,mw):
  if h0<0:return((xx&((1<<40*max(Wm+h0,0))-1))**2<<-40*h0)&mw
  t=max(0,h0-(xx.bit_length()+39)//40+1);y=xx>>40*t;return(y*y>>(40*(h0-2*t)))&mw
 w=lambda t:t-1 if t>0 else 0;K2=(ROOT-E)*n*T.numerator//T.denominator-10000
 for r0 in range(Nx):
  xx=next(rv);xr=arr(xx,l,5);a8(max(xr)<1<<16 and sumprod(xr,xr)<1<<40,'x');j=r0-X;F=Rf(j);G=Rf(j+1);h0=(F-1-Z)//2;h1=(G+3+N-Z)//2;Wm=h1-h0;kw=kwin(xx,h0,Wm,(1<<40*Wm)-1);b=kw.to_bytes(5*Wm,'little');oo=bytearray(16*Wm)
  for rr in range(5):oo[rr::16]=b[rr::5]
  Kx=int.from_bytes(oo,'little');a8(Wm<=1000 and(Kx+KB[0])&KB[1]==0,'x');K=Kx+(Kx<<65)+(Kx<<128);Y=2*ROOT*j+off;a8(2<=G-F<=3,'x');p=Y-F*E;q=Y+2*ROOT-G*E;d=G-F;V=K>>64*((F-1)&1);F1=V>>64;F2=F1>>64;G0=V>>64*d;G1v=G0>>64;wx,w1x,wu,w1u=w(p*S>>80),w((E-p)*S>>80),w(q*S>>80),w((E-q)*S>>80);U=w1x*V+wx*F1;Uq=w1u*G0+wu*G1v;SV=S*V;mnv=mn2(mn2(mn2(U,SV>>64),mn2(U>>64,Uq)),mn2(SV>>64*(d+1),Uq>>64));qs=w((E-p)**2*S>>161)*F1+(w((E*E-p*p)*S>>161)+(S>>1)*(d-2))*F2+((S>>1)*(d-2)+w(q*(2*E-q)*S>>161))*G0+w(q*q*S>>161)*G1v+mnv;cell=((((qs>>32)&m32)*c+(((qs&m32)*c>>32)&m32))>>33)&(o30);yy=(cell>>8)&o22;yy-=mn2(yy,5*oN);b=yy.to_bytes(8*N,'little');oo=bytearray(4*N)
  for rr in range(4):oo[rr::4]=b[rr::8]
  single.frombytes(oo)
  if not r0%2:prev=int.from_bytes(oo,'little')
  else:flat.frombytes((prev+int.from_bytes(oo,'little')).to_bytes(4*N,'little'))
 del rv,v;Q=3<<18;gamma=R(GAM-2,E);pi=R(PI+2,E);P=1<<24;d=2;B=2*n;H=7*n//2;D=[];strong=[];weak=[];a8(B%d==n%d==0,'x');a8(all(Rf(i)==(2*ROOT*i+off+10000)>>80 for i in range(-N,4*n+1)),'x');W=[max(0,(expneg(-(-E*j*j//(4*n*n*64)))-2)>>56)for j in range(11*8*n)]+[0]*(80*n)
 @ic
 def weights(k,wd,rem):return[W[max(t+2*k,-t+wd)]for t in range(-64*n+rem,112*n+rem,k)]
 def kernel(i,k,wd,j):v=8*(3*ROOT*i//2+K2)//E;high=8*(3*ROOT*(i+wd)//2+K2+20000)//E+1;u=8*j-v;k*=8;return weights(k,high-v,u%k),(u+64*n)//k
 def column(i):return flat[Z-1-i::N].tolist()
 def buf(x,m,w=8):
  if w==8:return array('Q',x.to_bytes(8*m,'little')).tolist()
  b=x.to_bytes(w*m,'little');o=bytearray(8*m)
  for r in range(w):o[r::8]=b[r::w]
  return array('Q',o).tolist()
 #Packed convolution, w-byte lanes: coeff bound <2**(8w) stops
 #inter-lane carries (inputs fit a lane unless other factor 0);
 #trimming zero low lanes only shifts coeff list.
 def lane(bd):return 6 if bd<1<<48 else 7 if bd<1<<56 else 8
 def trim(x,w):return((x&-x).bit_length()-1)//(8*w)if x else 0
 def seg(p,start,m,w):
  if start>=0:p>>=8*w*start
  else:p<<=-8*w*start
  return buf(p&((1<<8*w*m)-1),m,w)
 def pmul(vx,vy,lw):
  tx=trim(vx,lw);ty=trim(vy,lw);return(vx>>8*lw*tx)*(vy>>8*lw*ty),tx+ty
 def corr(a,b,wd):
  #c[k]=sum_s a[s]b[k+s], k<wd, packed convolution.
  bd=min(sum(a)*max(b),sum(b)*max(a));a8(bd<1<<64,'c');lw=lane(bd);q,t=pmul(vec(a[::-1],lw),vec(b,lw),lw);return seg(q,len(a)-1-t,wd,lw)
 ones={}
 def omask(L):
  o=ones.get(L)
  if o is None:o=ones[L]=int.from_bytes(b'\1\0\0\0\0\0\0\0'*L,'little')
  return o
 def smin(M,sp):
  #Sliding minima, 64-bit lanes: entries sq/prod coeffs or sums
  #of <=4; bounds <2**60 => entries <2**63, mn borrow exact.
  L=len(M);o=omask(L);a=vec(M,8);sz=[];s=sp
  while s>1:sz.append(s);s=(s+1)//2
  #Length-s window: two length-half windows offset s-half.
  for s in reversed(sz):
   b=a>>64*(s-(s+1)//2);t=a-b;u=(t>>63)&o;a=b^((a^b)&((u<<64)-u))
  return buf(a,L-sp+1)
 def pmin(x,y):
  #Packed min.; entries <2**63, mn exact.
  L=len(x);return buf(mn(vec(x,8),vec(y,8),omask(L),63),L)
 def cmin(i):return pmin(column(i),column(i+1))
 def sq(row):
  bd=max(row)*sum(row);a8(bd<1<<60,'s');w=lane(bd);x=vec(row,w);s=trim(x,w);p=(x>>8*w*s)**2;m=(p.bit_length()+8*w-1)//(8*w);return[0]*(2*s)+buf(p,m,w)+[0]*(2*len(row)-2*s-m)
 gain=2*gamma**2*P/(n*Q*P);top,bot=gain.as_integer_ratio()
 #Exact scaling: (y*MAG)>>384==y*top//bot, 0<=y<2**201, since
 #MAG=ceil(top*2**384/bot), bot<2**183, error <1/bot; scaled
 #coeffs <2**75 (table bounds/a8).
 a8(bot<1<<183,'gain P');MAG=-(-(top<<384)//bot)
 for i in range(-H,0):
  r=column(i);row=[];K,o=kernel(i,d,1,-B-X);t=Rf(i+1)+1+B;u=288;wd=576;pos=r[u:];ln=len(pos);shift=max(0,-(-t//d));vk=[0]*shift+K[o+u+shift:o+959+wd];bd=max(vk)*sum(pos);a8(bd<1<<64,'x');lw=lane(bd);vx=vec(pos[::-1],lw);vy=vec(vk,lw);q,tt=pmul(vx,vy,lw);conv=seg(q,ln-1-tt,wd,lw);lo=next((j for j,z in enumerate(r[:u])if z),u);left=[];right=[];p=max(lo,u-(-t//4))
  #Full corr. on [lo,u)+prefix subtraction beats per-k sumprod
  #when initial cutoff p is low.
  c=corr(r[lo:u],K[o+lo:o+lo+wd+u-lo-1],wd)if p<=350 else None
  for k,y in enumerate(conv):
   if p>=u:neg=0
   elif c is not None and p-lo<u-p:neg=c[k]-(sumprod(r[lo:p],K[o+k+lo:o+k+p])if p>lo else 0)
   else:neg=sumprod(r[p:u],K[o+k+p:o+k+u])
   if k>=384:left.append(neg*MAG>>384);right.append(y*MAG>>384)
   row.append((y+neg)*MAG>>384)
   if t%4 in(1,2)and p>lo:p-=1
   t-=2
  D.append(row);strong.append(left);weak.append(right)
 opened=0;ofs=n*E*T.numerator//T.denominator
 #Clip cap (even a in [-1536,382], b in [-768,382], d=2):
 #v=(max(E*b-(ROOT*a)//2+ofs+2E,ROOT-(E*b-(ROOT*a)//2+ofs))
 #+E+10000)>>80 = max(b+3+pa,1-b+qa), E=2**80, floor of max =
 #max of floors. Caps W[8*v]*mul//div precomputed over v range
 #(vlo: v>=(4+pa+qa)/2); >=0, so min(table,cap) covers table 0.
 pa=[(ofs-(ROOT*a)//2+10000)//E for a in range(-1536,384,2)];qa=[(ROOT+(ROOT*a)//2-ofs+10000)//E for a in range(-1536,384,2)];vlo=(4+min(p+q for p,q in zip(pa,qa)))//2;vmax=max(385+max(pa),769+max(qa));a8(0<=vlo and 8*vmax<len(W),'x')
 def capr(b,lo,hi,caps):
  return[caps[max(b+3+p,1-b+q)-vlo]for p,q in zip(pa[lo:hi],qa[lo:hi])]
 ca,cb,co=[[W[8*v]*m//dv for v in range(vlo,vmax+1)]for m,dv in((4262423,20000000),(53672113,625000000),(105471693,10000000000))];arm=[];loose=[]
 @ic
 def knots(g,ch=2):
  gs=[]
  for side in range(2):
   raw=[]
   for v0 in range(g-1,g+3):L=law[v0,side];raw.append([x-y for x,y in zip(L[0],L[ch])])
   u=list(map(min,*raw));gs.append([max(0,(min(u[j:j+4])-93)>>6)for j in range(len(u)-3)])
  return gs
 @cache(2)
 def tiled(g,w0=2):
  def split(v):
   for _ in range(3):v=[r for a,b,c in zip(v,v[1:],v[2:])for r in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
   return v
  def lower(v):return[min(a+4*b+c,4*b+2*c,2*b+4*c,b+4*c+e)//6 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])]
  def side(q):
   v=[law[j,q]for j in range(g-1,g+3)];u=[lower(split([a-b for a,b in zip(w[0][:100],w[w0][:100])]))for w in v];l=len(u[0]);o=int.from_bytes(b'\1\0\0\0\0'*l,'little');mask=o*(2**35-1);u=[vec(x,5)for x in u]
   for _ in range(3):u=[r&mask for a,b,c in zip(u,u[1:],u[2:])for r in((a+b)>>1,(a+6*b+c)>>3)]+[((u[-2]+u[-1])>>1)&mask]
   return[[x//6 for x in arr(mn(mn(a+4*b+c,4*b+2*c,o,39),mn(2*b+4*c,b+4*c+e,o,39),o,39),l,5)]for a,b,c,e in zip(u,u[1:],u[2:],u[3:])]
  return side(0),side(1)
 def tight(gs,vv,low,high,ct):
  #Win/tight at j=-B-X+2t, t<ct, a=low-j, b=high-j.
  gs0,gs1=gs;vv0,vv1=vv;dlt=high-low;G=[]
  for t in range(ct):
   a=low+B+X-2*t;b=a+dlt
   if b<0:
    w=min(gs0[(-b-1)>>5:((1-a)>>5)+1]or[0])if 1-a<len(gs0)*16 else 0;l=(-b-1)>>2;u=((-a)>>2)+1;row=vv0
   elif a>=0:
    w=min(gs1[a>>5:((b+1)>>5)+1]);l=a>>2;u=((b+1)>>2)+1;row=vv1
   else:G.append(0);continue
   G.append(max(w,(min(row[l:u])-93)>>6)if u<=len(row)else w)
  return G
 for i in range(0,Z,d):
  gs=knots(i//32);low=Rf(i)-2*d;high=Rf(i+d);r=cmin(i);tt=tiled(i//32);u=8*i//32;v=(8*(i+d)-1)//32;a8(u==v,'x');vv=[r[u%8]for r in tt];e=Rf(i+d)+1+B;G=tight(gs,vv,low,high,1536);row=[];p=288-(-e//4);s0=288-(-(e-2*(576-1))//4);c=corr(r[s0:],G[s0:1536-1],576)
  for k in range(576):
   y=c[k]-(sumprod(r[s0:p],G[s0+k:p+k])if p>s0 else 0);row.append(y*MAG>>384)
   if e%4 in(1,2):p-=1
   e-=2
  gs=knots(i//32,1);tt=tiled(i//32,1);vv=[r[u%8]for r in tt];G=tight(gs,vv,low,high,1344);e=Rf(i+d)+1+B;more=[];p=288-(-e//4);s0=288-(-(e-2*(384-1))//4);c=corr(r[s0:],G[s0:1344-1],384)
  for k in range(384):
   y=c[k]-(sumprod(r[s0:p],G[s0+k:p+k])if p>s0 else 0);more.append(y*MAG>>384)
   if e%4 in(1,2):p-=1
   e-=2
  loose.append(more);arm.append([min(x,c)for x,c in zip(row,capr(i,384,768,ca))]+row[384:])
 J=[pmin(x,y)for x,y in zip(D[576::2],D[576+1::2])];pair=sum(sumprod(row[:384],col)for row,col in zip(J,zip(*J)))*R(d*d,n*n*P*P)/(8*pi);top1,bot1=(gamma/(n*P)).as_integer_ratio();a8(bot1<1<<183,'floor P');MAG1=-(-(top1<<384)//bot1);J1=[];free=[];J2=[];sqD=[];plus=[]
 def add(x,y,k,t=2):
  n=min(len(y),len(x)-k);x[k:k+n]=[a+t*b for a,b in zip(x[k:k+n],y)]
 def prod(x,y):
  bd=min(sum(x)*max(y),sum(y)*max(x));a8(bd<1<<60,'f');lw=lane(bd);p,t=pmul(vec(x,lw),vec(y,lw),lw);m=(p.bit_length()+8*lw-1)//(8*lw);return[0]*t+buf(p,m,lw)+[0]*(len(x)+len(y)-t-m)
 #Columns transposed once/reused; cols repeats entries twice
 # (width-two rows); tuples unmutated.
 def cols(tab):return[tuple(chain.from_iterable(zip(c,c)))for c in zip(*tab)]
 dc=list(zip(*D));lc=cols(loose);amc=cols(arm);sc=list(zip(*strong[-B:]));wc=list(zip(*weak[-B:]))
 for depth in range(2):
  if depth:fc=cols(free);j1c=cols(J1)
  for i in range(-B,0,d):
   k=(i+B)//d;row=dc[k];O=lc[k];e=Rf(i)-d+B+2688-1;f=Rf(i+d)+1+B+2688-1
   def floor1(M,L=0,R=B):
    sp=f-e+1;lo=max(e-R+d,0);hi=min(e-L,len(M)-sp)
    if lo>hi:return array('I',[0]*((R-L)//d))
    sm=smin(M[lo:hi+sp],sp);return array('I',[sm[s-lo]*MAG1>>384 if lo<=s<=hi else 0 for s in range(e-L,e-R,-d)])
   if not depth:
    M=sq(row);sqD.append(array('Q',M));plus.append(floor1(M,B,B+Z));Y=[0]*(2688);add(Y,prod(row,O),H);add(M,Y,0,1);J1.append(floor1(M));free.append(floor1(Y)if i<-1920//4 else J1[-1])
   else:
    M=[0]*(2688);add(M,prod(row,fc[k]),576);add(M,prod(O,j1c[k]),1920);J2.append(array('I',[a+b for a,b in zip(J1[k],floor1(M))]))
 Fd=4*n;thin=[];wide=[];baseop=0;j2c=cols(J2);plc=cols(plus)
 for i in range(-B,0,d):
  r=cmin(i);rsum=sum(r);vs={};e=Rf(i)+Fd+X-2*d;f=Rf(i+d)+Fd+X
  def band(row,ofs,wd):
   lo=e+ofs;hi=f+ofs
   #y[t] nonzero only t0<=t<=t1; outside slice out of bounds.
   t0=max(0,(hi-len(row))//2+1);t1=min(958+wd,lo//2)
   if t1<t0:return[0]*wd
   y=[min(row[lo-2*t:hi-2*t+1])for t in range(t0,t1+1)];bd=max(y)*rsum;a8(bd<1<<64,'x');lw=lane(bd)
   if lw not in vs:vs[lw]=vec(r[::-1],lw)
   vx=vs[lw];vy=vec(y,lw);tx=trim(vx,lw);ty=trim(vy,lw);return seg((vx>>8*lw*tx)*(vy>>8*lw*ty),959-t0-tx-ty,wd,lw)
  k=(i+B)//d;D0=dc[k];extra=band(amc[k],0,768);caps=capr(i,0,768,cb);co2=capr(i,768,960,co)
  for q,tab in enumerate((thin,wide)):
   row=list(D0)
   if q:add(row,j2c[k],576,1)
   conv=band(row,H,960);tab.append(array('I',[min((x+y)*MAG>>384,c)for x,y,c in zip(conv,extra,caps)]));t=sumprod([min(x*MAG>>384,c)for x,c in zip(conv[768:],co2)],amc[k][::2])
   if q:opened+=t
   else:baseop+=t
 prob=[0];t1,t2=(2*gamma/(1048576*n)).as_integer_ratio();S=1048576;Kk=20
 bnd=[0]+[isqrt((t*t*S*S-1)//128)+1 for t in range(1,27856)];sm=0;ti=0;prev=1
 for j in range(1,2462+1):
  L=S*j
  while bnd[ti+1]<=L:sm+=(bnd[ti+1]-max(bnd[ti],prev))*W[ti+1];ti+=1
  sm+=(L+1-max(bnd[ti],prev))*W[ti+1];prev=L+1;prob.append((sm<<Kk)*t1//t2)
 a8((PI-2)*439359242**2*1340302594158866108252160**2>1043752574781564144932429**2*10**18*E,'x')
 bridge=baseG=0;tc=list(zip(*thin));wdc=list(zip(*wide));tp=[(439359242*prob[j]+560640758*prob[j+158])//1000000000 for j in range(2304+1)]
 for i in range(-Fd,0,d):
  K,o=kernel(i,d,d,-1536);z=Rf(i+d)+1+1536;wd=(2*E*i+2*n*E*T.numerator//T.denominator-3*ROOT*z-40000)//(4*E);k0=min(B,max(0,-(-(z+1920//4)//d)));Wk=[0]*k0+[(tp[min(2304,j)]*K[o+k]>>44 if j>=0 else 0)for k in range(k0,B)for j in((wd*E+3*ROOT*k//2)>>80,)]
  def term(cols):return sumprod(Wk,sq(cols[(i+Fd)//d]))
  bridge+=term(wdc);baseG+=term(tc)
 def dot(r,M,p,sp):
  l=min(p+1,len(r));j=max(0,p+sp-len(M))
  if l<=j:return 0
  x=p-l+1;y=p-j+1;return sumprod(r[j:l],reversed(smin(M[x:y+sp-1],sp)))
 A=C=extra=small=0
 for i in range(-7*n//2,0):
  r=single[Z-1-i::N].tolist();m=X;left=r[:m];right=r[m:];first=next((k for k,x in enumerate(left)if x),m);left=left[first:];bd=2*max(r)*sum(left);a8(bd<1<<64,'x');lw=lane(bd);L=vec(left,lw);U=vec(right,lw);k=max(0,Rf(i+1)+1+X-first);cross=(L*U)<<1;z=buf(L*L+((cross>>(8*lw*k))<<(8*lw*(k+len(left)))),2*len(left)+len(right),lw);A-=(28560660498999018104*sum(z)+999999999999999999)//1000000000000000000
  for t in(i,i+1):K,o=kernel(t,1,0,-1152+first*2);A+=sumprod(z,K[o:o+len(z)])
  if i>=-B:
   if i%d==0:
    k=(i+B)//d;row=dc[k];M=sqD[k].tolist();old=prod(row,j1c[k]);Tm=prod(row,j2c[k]);Tm=[2*x for x in Tm];add(Tm,sq(j1c[k]),576,1)
   start=Rf(i)+X-1;sp=Rf(i+1)-Rf(i)+3;C+=dot(r,M,start+2688-1,sp);extra+=dot(r,Tm,start+2112-1,sp);small+=dot(r,old,start+2112-1,sp);A+=2*dot(z,row,Rf(i)+1152-2*first-2+H,sp)
 bright=cheap=0
 for i in range(0,Z,d):
  k=(B+i)//d;t=i//d;row=dc[k][576:]+amc[k];M=prod(plc[t],row);L=sc[t];V=wc[t]+amc[k];Y=sq(L)+[0]*Z;add(Y,prod(L,V),0)
  for j in(i,i+1):
   r=single[Z-1-j::N].tolist();p=Rf(j)+X+1536-2;l=Rf(j+1)-Rf(j)+3;bright+=dot(r,M,p,l);cheap+=dot(r,Y,p,l)
 cf=3*gamma**2/(8*pi*n**3*Q*P**2);of=3*d*d/(8*pi*n*n*P**2);gf=3*d**3*gamma/(8*pi*n**3*P**3);return[A,C,small,extra,baseG,bridge,baseop,opened,bright,cheap],[3*gamma**3*A/(16*pi*n**3*Q**2*P),cf*C,2*cf*small,cf*extra,gf*baseG,gf*bridge,of*baseop,of*opened,pair,2*cf*bright,cf*cheap]