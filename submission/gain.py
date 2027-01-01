"""Open-edge supplement to proof A.4.
On edge (a,b), 0<a<1, -2<b<0, require at b a witnessed child and a
negative support on the other branch (D for tier 3; D or J2 from 7).
Use graph §10's I with this substitution and positive parent a. At a
require a witness at x and negative incoming trit from z, x>z, or swap,
z=s(a)-b-x. As in A.4 the latter probability times W(b,a) is
  2 gamma^2 integral_{x>z} B(a,x) [W(1-U)](a,z) dx.
Use only positive arguments in B's convolution for lower bounds.
Conditional on edge modes the halves are independent at depth L. Both
raw sends across the edge are nonpositive by a minus on each side. If
updated sends stay nonpositive, both bits with these sends are zero,
so a is eligible; insist on actual zeros too (replacing updates costs
o(1) by graph §2). This gives an open single at b with a unique one
and unique positive-coordinate support, disjoint from closed singles.
Three choices of a; integrate product of weighted tests in da db over
8 pi (sums baseop,opened with factor `of`, before failure charge).
arm computes the latter integral at scale P like D, using d-blocks and
2mx_left >= Rf(i+d)+1-mb_left for block i of a. With j=m(b_left+x_left),
mz lies between Rf(i)-2d-j and Rf(i+d)+1-j. win uses zero across zero
or beyond stored negative range; otherwise take the minimum mass minus
U control (difference before minimum) over all possible four-by-four
stencils in graph §5, subtract 93, clip and floor to scale P. This
bounds W(1-U) by convexity and the same uniform error as §9.
For a=low-j, b=high-j we have a <= mz < b+1. On the negative
side include every bin from (-b-1)//(n//12) through (1-a)//(n//12); on the
positive side include a//(n//12) through (b+1)//(n//12). Each span uses
four consecutive controls; d=2 divides w=m/12 on the first axis.
`tight` also bounds the same difference on width-(m/96) spans. Refine
three times by graph §9 in the second coordinate (first 100 controls
from centre -1), taking floored Bernstein minima, then similarly on
the four first-coordinate rows. This gives 8 subspans per original span.
Put w=m/12. For each d-block minimize pointwise over all refined rows
floor(8i/w) through floor((8(i+d)-1)/w), exactly those meeting [i,i+d].
For mz use inclusive bins floor(8(-b-1)/w) through floor(-8a/w) on the
negative trace or floor(8a/w) through floor(8(b+1)/w) on the positive,
with the same error and scale. Use only complete slices. Both estimates are pointwise, hence take their max.
The first-axis refinement in tiled packs unsigned 40-bit lanes:
inputs <=2^31 by clipping, so numerators <2^35 and shifted cross-lane
bits are masked away. For mn the sign bit detects a strict negative
difference up to an incoming borrow (a tie may select either), as in
§9. No cell-mean approximation is used for this spare trit.
A table lower bound V on W times an event probability (scale P)
permits thinning to probability V/(PW) given edge modes: use an
independent coin with the required ratio, within that half. This is
only for estimating probabilities. clip caps tables by rational multiples
of a lower W: v bounds m|second-r first+T| by endpoint monotonicity
(10000 guard as in kernel). Cap arm at 532000/2500000 and I here at 53000/5000000.
For raw nonpositive becoming positive the failure bound is e_+ + R
(signed increase plus downward bound, graph §3). Let N,S bound its
integrals in edge measure from b to a and a to b on this rectangle.
In cut_cert.py charge 4 (one-based) now integrates just this rise bound:
`jr` selects exactly these grid cells (-24..-1 against 0..11 or reversed),
all retained since |u|<1, |v|<3 by graph §1. No tail is needed. In `cZ`
use 0 or the absolute bound q when e has known sign, otherwise use
2e_+=|e|+e, i.e. halve q (even) and add half the signed mean upper
bound at scale 360, including 180 times the remainder. As in graph §8
multiply by the opposite mass upper bound n, add the refresh charge s.
`loss` divides the respective subtotals as in §8, without rounding down.
Bridges (graph §10). Two preliminary twigs have negative bridge
parent c. At each b require a witness x and either negative support
(D at cost tier 5; D or J2 at 13), or the positive arm a above. Signs
and the witness identify roles: the arm has a negative side trit, a
support is zero. Thus in I add the arm term as well, using its thinned
table. band uses H for negatives, zero offset for arm, repeating
width-two rows twice. Sum before flooring, cap I at 204027/2500000 and thin
(thin,wide tables; baseG,bridge sums). The bridge side conditions and
thinning need only branch randomness conditional on incident modes.
Closed twigs are zero by two closed edges. For positive arms impose
successful sends and actual zeros as for open singles (c gives the
closed edge). Each twig has d=1. Include both twigs with the bridge
and each twig's support at costs <=1+2(1+1)=5 or 1+2(1+5)=13.
A bridge c cannot serve as negative support towards either twig,
once a to b sends are nonpositive (charge all failures of this
direction first, including o(1) depth discrepancies on the fixed window). Its children
are the other twig and unused w. Neither is witnessed: w is zero;
a twig receives a nonpositive trit from its arm or closed support.
Hence c fails D. Also w has two negative zero children, excluding
D and J1' by w<-5/4. The other twig has a witnessed child, excluding
J1. Thus c fails J2. Consequently successful twig payments are unique: their
one is unique, their other support cannot also be a bridge to them,
and they cannot be singles. A successful bridge has a unique unused
branch (no one child). Count each successful test only once.
Charge spoiled twig incidences at b by reversing c--b. For each
b--a, failure b to a costs at most (532000/2500000)N over singles and bridges
together. Indeed the thinned arm is independent given modes. The two
b-side branches must be a witness and a negative support or bridge.
After the first failure charge c cannot be a support as above,
so roles and bridge, if any, are unique (x one, c zero, unused w
has no witnessed child). This holds even if both b to a sends fail;
charge both incidences. For failure a to b charge 159000S/5000000 for singles by thinning I. For bridges
charge 204027S/1250000. Indeed x>c: otherwise x<0 and witnessing forces s(x)>b,
whereas s(c)=b+w+(other twig coordinate)<b. Given edge modes expose
b and c splits: c is determined as smaller, and either choice of its
other twig requires that thinned test with probability <=204027/2500000,
independent of the failing half given these splits. Drop all other
requirements. Thus deduct R=1596000N/2500000+159000S/5000000 for tier 3, and R+T with
T=612081S/1250000 at higher tiers (three choices of b--a).
Positive singles (extension to A.4). At 0<b<1 require one witnessed
neighbour and two supports, the latter at coordinates in (-2,1).
For a negative support use D's branch test unchanged with this positive
parent. Split it into L (witness coordinate negative) and R (positive).
In L both children are negative, hence closed to this support. Also
allow K at a negative support: both children have D with negative
parent (the DD part of J1), so again both edges closed. K is disjoint
from L,R: neither child is a one. At positive support use the strict
arm test above (unclipped), denoted O here. Write V=R+O.
Use LL or LV in either order for cost 3; from 5 also K(L+V) in either
order. Call one L or K strong (K if present), the other support weak;
for LL fix roles by keys. Require actual depth-L trits: strong sends
minus to centre, weak sends nonpositive to centre and gets nonpositive
back. Strong is zero by closed edges; weak has a minus from its spare,
so is zero too. Centre is zero, d=1, its witness unique. Include both
supports, each in U* except K which also includes its two D children.
Thus inclusion costs and d=0 condition of graph 3.1 hold. These tests
are disjoint by signs, witness and branch types, with LL counted once;
negative singles and bridges have negative centre. For fixed b and
neighbour coordinates the tests before checking sends use disjoint
halves, so products of their conditional probabilities apply. The
factor three is for the unique one after requiring success; charge
failures separately inside each of these three alternatives. On shells retain
these local conditions, including actual zeros and child signs.
Before checking sends use depth-L side trits. Strong raw is minus;
weak raw nonpositive. For their updates graph 3 bounds the upward
failure masses by g_+ + R and e_+ + R respectively (R refresh, not
branch R). Conditional on raw minus the first failure is therefore
at most (g_+ + R)/(1-B); conditional on either nonpositive raw the
second is at most (e_+ + R)/Z: the update depends only on raw and
modes with independent marks, is monotone in raw by interval order
and the resampling rules, and raw zero has mass Z. In weighted units
`cZ` checks these ratios <=1/38 for the strong direction and <=1/172
for both weak directions on every leaf of the relevant rectangles
(sender rows -24..-1 against 0..11 for strong; also reversed and
0..11 square for weak). They lie inside the retained radius by graph 1.
In k9 row h is the sender coordinate b. The tests use upper
residuals x,l and refresh s before multiplying by the
other mass; hx gives positive lower denominators W(1-B), WZ via
w-C and C-c. For the upward bound, add the signed change to the
corresponding downward bound in graph 3. Conditional failure given
branch tests uses these same raw-specific probabilities: at fixed
modes the update uses the side inputs only through raw.
The branch tests don't inspect the two outgoing update marks. By
graph 2 switch updated sends back to actual at total o(1) cost. With
strong actual minus, centre raw to weak is nonpositive; its update
also uses independent marks (no test used centre marks), then switch
back likewise. Thus retain >=1-1/38-2/172 = 786/817 of preliminary
mass up to o(1). These are probability estimates only.
Use A.4's single integral with the indicated products. Extend D and
arm columns to positive parents using the same formulas: D now
denotes just the geometric and witness test, not an automatic zero.
Keep arm unclipped there. The strong,
weak arrays separate the x<0 and x>=0 terms of D before flooring.
`plus` takes floor1 of DD alone with parent offset B..B+Z-d for K.
For these final products use support origins -B (O appended at zero;
repeat d-blocks as before). Use dot as below, origin -2B: cheap uses L squared plus
2LV, factor cf; bright uses K times (full D plus arm), factor 2cf.
The pair certificate still uses only the negative square.
Mesh derivation for proof A.4.3 (notation there). Indices are mesh units.
Resampling (m=288): span entries are Bernstein minima in both
coordinates (pointwise on 1/384 by 1/192 spans); each cell entry
is the minimum over covering spans (cover), a pointwise bound
on the 1/288 by 2/288 cell. No stretching.
`single` stores lower bounds on the unpaired x-cell means from graph §9, `column` reads
the paired sums. In all cases b-cells run down the columns in reverse.
Pairs. Use b in [-7/2,0), with negative x and a, or one negative and
one nonnegative. In the mixed case keep only j>=Rf(i+1)+1 so z<0,
where j is the sum of left indices, i the b index. Trim `first` leading
zero entries from the X negative blocks. Then the square starts at sum
-2X+2 first, the mixed product at -X+first. Double the latter for both
orders, discard k=max(0,Rf(i+1)+1+X-first) terms and align by the offset
X-first=len(left). Alignment and truncation use whole lanes.
At fixed positions in the two unit blocks, W as a function of mb uses
argument (Y(mb)-ma-mx)/m, of slope 3r/m. The Gaussian M(t)=exp(-t^2/4)
has M''=(t^2/4-1/2)M<=exp(-3/2) by differentiation (max at t^2=6).
Thus W lies above its chord in this b-cell minus exp(-3/2)(3r/m)^2/8.
  At m=288, P times this error is (1024/9)exp(-3/2)<26<37
  since e^3>2.7^3>19. The concave correction permits deducting
  37/P per endpoint (74 total in `A`).
   `kernel(t,1,0,...)` at t=i,i+1 bounds each endpoint from below uniformly
in both blocks. Interpolate those bounds and subtract 37/P. At fixed b,
a and x are independent integration axes; B is nonnegative. Multiply this
lower bound by the product of the two `single` bounds, uniform in b
(valid also where the chord bound is negative since the true product is
nonnegative). Integration thus uses the mean of the two endpoint bounds
minus 37/P. A applies the 74-unit deduction; its factor is
3 gamma^3/(16 pi m^3 Q^2 P).
Closed arms D. Rows h=1 for second argument b in [-7/2,0), columns d=2
for first argument a in [-2,0). At row i use the paired x sums directly.
For t0=Rf(i+h)+1-left(ma) keep blocks starting at or above max(t0,t0/2).
For x<0 require 2mx_left>=t0 (`p` clips also past leading zeros); for
x>=0 require mx_left>=t0. For column k and nonnegative block j (from 0)
this last test is d(j+k)>=Rf(i+h)+1+2m. The uniform kernel also depends
only on j+k. Zero its prefix (`shift`) and multiply by the reversed
nonnegative-side block polynomial. Coefficient length-1+k is the required
dot product. Add the negative-side dot product. Scale by 2 gamma^2 P/(m Q P)
rounding down: a pointwise table at scale P. `J` (not the fork function)
takes minima over consecutive pairs of D rows on the common square,
giving d by d blocks. Dot with transpose and multiply by d^2/(8 pi m^2 P^2)
for the P* certificate.
Nested supports. loose uses win and tight with W(1-F) instead of
W(1-U), without clipping, for O. At fixed parent block, in products
repeat width-two rows twice (col). If row origins are -R,-R', then by
triangle overlaps the convolution at mesh node y is coefficient
y+R+R'-1 divided by m P^2, interpolating linearly with zero extension.
add aligns products by origins; drop overflow terms (nonnegative).
For J1 use origin -2H, adding 2DO; free keeps only that term at
i<-5*n//4. J2 adds 2D free and 2O J1 to J1. For fork block i with parent
block -B+j, B=2m, use all bracketing nodes from Rf(i)-d+B-j through
Rf(i+d)+1+B-j. floor1 takes the minimum or zero outside, multiplying
by gamma/(m P) rounding down. For singles use D squared (C), D J1
(small), and 2D J2 plus J1 squared (extra) aligned to -H-B.
The routine dot(r,M,p,span) sums r[k] times the minimum in M at
p-k through p-k+span-1 inclusive. Its lower and upper-exclusive limits
j,l keep the entire range in bounds; other terms are dropped. The slices
for the simultaneous minima are in increasing table order, then reversed.
For centre cell i use D column (i+B)//d and unit x blocks starting at
-X+k. The integer nodes from Rf(i)+X-1-k through Rf(i+1)+1+X-k bracket
ms(b)-mx. Thus use span=Rf(i+1)-Rf(i)+3 and p=Rf(i)+X-1+R+R'-1 with
the unpaired B bounds. Factors are cf=3 gamma^2/(8 pi m^3 Q P^2)
for C and extra, twice cf for small.
For the supported pair bonus on -2m<=i<0, z[k] in the code is the pair
convolution coefficient at left sum j=-2X+2 first+k. The remaining mesh
coordinate ms(b)-ma-mx lies in [Rf(i)-j-2,Rf(i+1)+1-j). Thus D(b,z)
in the same column has possible row indices from Rf(i)-j-2+H through
Rf(i+1)-j+H inclusive: the same span. Multiply each coefficient by this
minimum. Add twice the sum to A because its scale includes two endpoints,
whereas this minimum already holds across the whole row. Both terms use
P for their remaining weight. See graph §10 for support and bridge, with
unit D rows (successive support offsets in D differ by d/h=2).
"""
from functools import lru_cache as cache
from array import array
from fractions import Fraction as R
from functools import cache as ic
from math import sumprod
import sys
def flip(law,cert):
 E,ROOT,T,PI,GAM,expneg,a8=(cert[k]for k in('E','ROOT','T','PI','GAM','expneg','a8'));n=288;Z=n;N=7*n//2+Z;X=3*n//2;Nx=X+7*n//2;a8(sys.byteorder=='little','e18')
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
  v=law[j,1][1][:75];dif=[abs(x-y)for x,y in zip(v,v[1:])];a8(192*max(dif)<=10*(1<<30)and v[0]+sum(dif)+v[-1]<=3<<29,'variation')
  for _ in range(4):v=[q for a,b,c in zip(v,v[1:],v[2:])for q in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
  A.append([min(a+4*b+c,4*b+2*c,2*b+4*c,b+4*c+e)//6 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])])
 l=len(A[0]);a8(0<=min(map(min,A))and max(map(max,A))<1<<31,'e21');o=int.from_bytes(b'\1\0\0\0\0'*l,'little');v=[vec(r,5)for r in A];o39=o*(2**39-1);o37=o*(2**37-1)
 for _ in range(4):
  w=[]
  for a,b,c in zip(v,v[1:],v[2:]):w+=(a+b)>>1&o39,(a+6*b+c)>>3&o37
  v=w+[(v[-2]+v[-1])>>1&o39]
 def mn(a,b,o,s):t=a-b;u=(t>>s)&o;m=(u<<s+1)-u;return b^((a^b)&m)
 #Stream x rows. One digit per t interval, scale 49152 after mk.
 def mk(v):
  bias=o*(131072-558);mask=o*131071;nz=mask
  def halves():
   for a,b,c in zip(v,v[1:],v[2:]):yield(a+b)>>1&o39;yield(a+6*b+c)>>3&o37
  it=halves();a,b,c=next(it),next(it),next(it)
  for e in it:m=mn(mn(a+4*b+c,4*b+2*c,o,39),mn(2*b+4*c,b+4*c+e,o,39),o,39);u=(m+bias)>>17&mask;yield u-((u+nz)>>17&o);a,b,c=b,c,e
 rv=mk(v);off=-(2*E-ROOT)*n*T.numerator//T.denominator;Rf=lambda j:(2*ROOT*j+off-10000)>>80;S=4400000;c=(E<<72)//(2*(ROOT+1)*S*n*1536);oN=int.from_bytes(b'\1\0\0\0\0\0\0\0'*N,'little');m32=oN*(2**32-1);o30=oN*(2**30-1);o22=oN*(2**22-1);flat=array('I');single=array('I')
 def mn2(a,b,oN=oN):u=((a-b)>>63)&oN;m=(u<<64)-u;return b^((a^b)&m)
 KB=int.from_bytes((b'\1'+b'\0'*15)*1000,'little');KB=(KB*((1<<127)-740000000001),KB<<127)
 #Crop the square only outside the window of nonnegative contributions.
 def kwin(xx,h0,Wm,mw):
  if h0<0:return((xx&((1<<(40*max(Wm+h0,0)))-1))**2<<-40*h0)&mw
  t=max(0,h0-(xx.bit_length()+39)//40+1);y=xx>>40*t
  return(y*y>>(40*(h0-2*t)))&mw
 w=lambda t:t-1 if t>0 else 0;CW=n//12;K2=(ROOT-E)*n*T.numerator//T.denominator-10000;del A
 spans=[arr(next(rv),l,5) for _ in range(1920)]
 def cover(j,tot,sp=1920):
  a=sp*j//tot;b=-(-sp*(j+1)//tot);return range(a,b)
 tcov=[list(cover(kk,3*n,1152)) for kk in range(3*n)]
 for r0 in range(Nx):
  rows=[spans[r] for r in cover(r0,Nx)]
  yr=rows[0]
  for q in rows[1:]:yr=list(map(min,yr,q))
  xr=[min(yr[k] for k in tc) for tc in tcov];xx=vec(xr,5);a8(max(xr)<1<<16 and sumprod(xr,xr)<1<<40,'norm');j=r0-X;F=Rf(j);G=Rf(j+1);h0=(F-1-Z)//2;h1=(G+3+N-Z)//2;Wm=h1-h0;kw=kwin(xx,h0,Wm,(1<<40*Wm)-1);b=kw.to_bytes(5*Wm,'little');oo=bytearray(16*Wm)
  for rr in range(5):oo[rr::16]=b[rr::5]
  Kx=int.from_bytes(oo,'little');a8(Wm<=1000 and(Kx+KB[0])&KB[1]==0,'Kmax');K=Kx+(Kx<<65)+(Kx<<128);Y=2*ROOT*j+off;a8(2<=G-F<=3,'node');p=Y-F*E;q=Y+2*ROOT-G*E;d=G-F;V=K>>64*((F-1)&1);F1=V>>64;F2=F1>>64;G0=V>>64*d;G1v=G0>>64;wx,w1x,wu,w1u=w(p*S>>80),w((E-p)*S>>80),w(q*S>>80),w((E-q)*S>>80);U=w1x*V+wx*F1;Uq=w1u*G0+wu*G1v;SV=S*V;mnv=mn2(mn2(mn2(U,SV>>64),mn2(U>>64,Uq)),mn2(SV>>64*(d+1),Uq>>64));qs=w((E-p)**2*S>>161)*F1+(w((E*E-p*p)*S>>161)+(S>>1)*(d-2))*F2+((S>>1)*(d-2)+w(q*(2*E-q)*S>>161))*G0+w(q*q*S>>161)*G1v+mnv;cell=((((qs>>32)&m32)*c+(((qs&m32)*c>>32)&m32))>>33)&(o30);yy=(cell>>8)&o22;yy-=mn2(yy,13*oN);b=yy.to_bytes(8*N,'little');oo=bytearray(4*N)
  for rr in range(4):oo[rr::4]=b[rr::8]
  single.frombytes(oo)
  if not r0%2:prev=int.from_bytes(oo,'little')
  else:flat.frombytes((prev+int.from_bytes(oo,'little')).to_bytes(4*N,'little'))
 del rv,v
 #Mesh units below. Each paired x row now spans one d-block.
 Q=3<<18;gamma=R(GAM-2,E);pi=R(PI+2,E);P=1<<24;scale=1<<24;d=2;h=1;B=2*n;H=7*n//2;D=[];strong=[];weak=[];a8(B%d==d%h==H%h==n%d==0,'tiling');a8(all(Rf(i)==(2*ROOT*i+off+10000)>>80 for i in range(-N,4*n+1)),'floors');W=[max(0,(expneg(-(-E*j*j//(4*n*n*64)))-2)>>56)for j in range(11*8*n)]+[0]*(80*n)
 @ic
 def weights(k,width,rem):return[W[max(t+2*k,-t+width)]for t in range(-64*n+rem,112*n+rem,k)]
 def kernel(i,k,width,j):v=8*(3*ROOT*i//2+K2)//E;high=8*(3*ROOT*(i+width)//2+K2+20000)//E+1;u=8*j-v;k*=8;return weights(k,high-v,u%k),(u+64*n)//k
 def column(i):return flat[Z-1-i::N].tolist()
 def sq(row):a8(max(row)*sum(row)<1<<64,'square');return int.from_bytes(array('Q',row).tobytes(),'little')**2
 def buf(x,m):return array('Q',x.to_bytes(8*m,'little')).tolist()
 gain=2*gamma**2*P/(n*Q*scale);top,bot=gain.as_integer_ratio()
 for i in range(-H,0,h):
  r=column(i);L=len(r);row=[];K,o=kernel(i,d,h,-B-X);t=Rf(i+h)+1+B;u=X//d
  #For x>=0 the eligibility cutoff and kernel both depend on j+k.
  width=(B+Z)//d;positive=r[u:];length=len(positive);shift=max(0,-(-t//d));vecK=[0]*shift+K[o+u+shift:o+L+width-1];a8(max(vecK)*sum(positive)<1<<64,'band');conv=buf((vec(positive[::-1],8)*vec(vecK,8)>>64*(length-1))&((1<<64*width)-1),width);lo=next((j for j,z in enumerate(r[:u])if z),u)
  left=[];right=[]
  for k in range(width):
   p=max(lo,u-(-t//(2*d)));y=conv[k]
   neg=sumprod(r[p:u],K[o+p:o+u])if p<u else 0
   if k*d>=B:left.append(neg*top//bot);right.append(y*top//bot)
   y+=neg
   row.append(y*top//bot);t-=d;o+=1
  D.append(row);strong.append(left);weak.append(right)
 #Strict and loose positive arms.
 opened=0;ac=2500000;iclip=5000000;step=ROOT*d//2
 offset=n*E*T.numerator//T.denominator
 def clip(i,j,table,div,mul=1):
  if not table:return 0
  y=E*j-ROOT*i//2+offset;v=(max(y+E*d,step-y)+E+10000)>>80;return min(table,W[8*v]*mul//div)
 arm=[];loose=[]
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
   v=[law[j,q]for j in range(g-1,g+3)]
   u=[lower(split([a-b for a,b in zip(w[0][:100],w[w0][:100])]))for w in v]
   l=len(u[0]);o=int.from_bytes(b'\1\0\0\0\0'*l,'little');mask=o*(2**35-1);u=[vec(x,5)for x in u]
   for _ in range(3):u=[r&mask for a,b,c in zip(u,u[1:],u[2:])for r in((a+b)>>1,(a+6*b+c)>>3)]+[((u[-2]+u[-1])>>1)&mask]
   return[[x//6 for x in arr(mn(mn(a+4*b+c,4*b+2*c,o,39),mn(2*b+4*c,b+4*c+e,o,39),o,39),l,5)]for a,b,c,e in zip(u,u[1:],u[2:],u[3:])]
  return side(0),side(1)
 for i in range(0,Z,d):
  gs=knots(i//(CW));low=Rf(i)-2*d;high=Rf(i+d);r=list(map(min,*(column(j)for j in range(i,i+d))))
  def win(j):
   a=low-j;b=high-j
   if b<0:return min(gs[0][(-b-1)//(CW):(1-a)//(CW)+1]or[0])if 1-a<len(gs[0])*16 else 0
   if a>=0:return min(gs[1][a//(CW):(b+1)//(CW)+1])
   return 0
  tt=tiled(i//(CW));u=8*i//(CW);v=(8*(i+d)-1)//(CW);vv=[list(map(min,zip(*r[u%8:v%8+1])))for r in tt]
  def tight(j):
   a=low-j;b=high-j
   if b<0:row=vv[0];l=(-b-1)*8//(CW);u=(-a)*8//(CW)+1
   elif a>=0:row=vv[1];l=a*8//(CW);u=(b+1)*8//(CW)+1
   else:return 0
   return max(win(j),(min(row[l:u])-93)>>6)if u<=len(row)else win(j)
  e=Rf(i+d)+1+B;G=[tight(-B-X+j*d)for j in range((B+Z)//d+len(r))];row=[]
  for k in range((B+Z)//d):p=X//d-(-e//(2*d));y=sumprod(r[p:],G[p+k:k+len(r)])if p<len(r)else 0;row.append(y*top//bot);e-=d
  gs=knots(i//(CW),1);tt=tiled(i//(CW),1);vv=[list(map(min,zip(*r[u%8:v%8+1])))for r in tt];G=[tight(-B-X+j*d)for j in range(B//d+len(r))];e=Rf(i+d)+1+B;more=[]
  for k in range(B//d):p=X//d-(-e//(2*d));y=sumprod(r[p:],G[p+k:k+len(r)])if p<len(r)else 0;more.append(y*top//bot);e-=d
  loose.append(more)
  arm.append([clip(k*d-B,i,x,ac,532000)if k*d<B else x for k,x in enumerate(row)])
 #An oriented edge whose two endpoints qualify.
 J=[list(map(min,x,y))for x,y in zip(D[H-B::2],D[H-B+1::2])];pair=sum(sumprod(row[:B//d],col)for row,col in zip(J,zip(*J)))*R(d*d,n*n*P*P)/(8*pi)
 # Support tables: D, one fork, two nested forks
 Rn=H;top1,bot1=(gamma/(n*P)).as_integer_ratio();J1=[];free=[];J2=[];sqD=[];plus=[]
 def prod(x,y):
  a8(sum(x)*max(y)<1<<64,'fork');return buf(vec(x,8)*vec(y,8),len(x)+len(y))
 def add(x,y,k,t=2):
  n=min(len(y),len(x)-k);x[k:k+n]=[a+t*b for a,b in zip(x[k:k+n],y)]
 def col(tab,k):return[r[k]for r in tab for _ in range(d)]
 for depth in range(2):
  for i in range(-B,0,d):
   k=(i+B)//d;row=[u[k]for u in D];O=col(loose,k);e=Rf(i)-d+B+2*H-1;f=Rf(i+d)+1+B+2*H-1
   def floor1(M,L=0,R=B):return array('I',(min(M[e-j:f-j+1])*top1//bot1 if 0<=e-j and f-j<len(M)else 0 for j in range(L,R,d)))
   if not depth:
    M=buf(sq(row),2*H);sqD.append(array('Q',M));plus.append(floor1(M,B,B+Z));Y=[0]*(2*H);add(Y,prod(row,O),H);M=list(map(sum,zip(M,Y)));J1.append(floor1(M));free.append(floor1(Y)if i<-5*n//4 else J1[-1])
   else:
    M=[0]*(2*H);add(M,prod(row,col(free,k)),H-B);add(M,prod(O,col(J1,k)),2*H-B);J2.append(array('I',map(sum,zip(J1[k],floor1(M)))))
 # positive arm and bridge supports
 Fd=4*n;thin=[];wide=[];baseop=0
 for i in range(-B,0,d):
  r=list(map(min,*(column(j)for j in range(i,i+d))));v=vec(r[::-1],8);e=Rf(i)+Fd+X-2*d;f=Rf(i+d)+Fd+X
  def band(row,offset,width):
   lo=e+offset;hi=f+offset
   y=[min(row[lo-j:hi-j+1])if lo>=j and hi-j<len(row)else 0 for j in range(0,(len(r)+width-1)*d,d)]
   a8(max(y)*sum(r)<1<<64,'supports')
   return buf((v*vec(y,8)>>64*(len(r)-1))&((1<<64*width)-1),width)
  k=(i+B)//d;D0=[u[k]for u in D];extra=band(col(arm,k),0,Fd//d)
  for q,tab in enumerate((thin,wide)):
   row=D0[:]
   if q:add(row,col(J2,k),H-B,1)
   conv=band(row,H,(Fd+Z)//d)
   tab.append(array('I',(clip(j*d-Fd,i,(x+y)*top//bot,2500000,204027)for j,(x,y)in enumerate(zip(conv,extra)))))
   t=sum(clip(j*d,i,x*top//bot,iclip,53000)*arm[j][k]for j,x in enumerate(conv[Fd//d:]))
   if q:opened+=t
   else:baseop+=t
 #Unused edge
 sm=0;prob=[0];t1,t2=(2*gamma/n).as_integer_ratio()
 for j in range(1,5*n+1):sm+=W[8*((ROOT*j>>80)+1)];prob.append(sm*t1//t2)
 bridge=baseG=0
 for i in range(-Fd,0,d):
  K,o=kernel(i,d,d,-2*B);z=Rf(i+d)+1+2*B;width=(2*E*i+2*n*E*T.numerator//T.denominator-3*ROOT*z-40000)//(4*E)
  def tail(k):
   if z-k*d>-5*n//4:return 0
   j=(width*E+3*ROOT*d*k//4)>>80
   if j<0:return 0
   return(3*prob[min(5*n,j)]+7*prob[min(5*n,j+n//4)])//10
  Wk=[tail(k)*K[o+k]>>24 for k in range(B)]
  def term(tab):return sumprod(Wk,buf(sq([u[(i+Fd)//d]for u in tab]),B))
  bridge+=term(wide);baseG+=term(thin)
 def dot(r,M,p,span):
  l=min(p+1,len(r));j=max(0,p+span-len(M))
  if l<=j:return 0
  x=p-l+1;y=p-j+1
  return sumprod(r[j:l],list(map(min,*(M[x+t:y+t]for t in range(span))))[::-1])
 A=C=extra=small=0
 #Disjoint pair counts, then D*D and D*fork against the same B columns.
 for i in range(-7*n//2,0):
  r=single[Z-1-i::N].tolist();m=X;left=r[:m];right=r[m:];first=next((k for k,x in enumerate(left)if x),m);left=left[first:];a8(2*max(r)*sum(left)<1<<64,'pairs');L=int.from_bytes(array('Q',left).tobytes(),'little');U=int.from_bytes(array('Q',right).tobytes(),'little');k=max(0,Rf(i+1)+1+X-first);cross=(L*U)<<1;z=buf(L*L+((cross>>(64*k))<<(64*(k+len(left)))),2*len(left)+len(right))
  A-=74*sum(z)
  for t in(i,i+1):K,o=kernel(t,1,0,-2*X+first*2);A+=sumprod(z,K[o:o+len(z)])
  if i>=-B:
   if i%d==0:
    k=(i+B)//d;row=[u[k]for u in D];M=sqD[k].tolist();old=prod(row,col(J1,k));Tm=prod(row,col(J2,k));Tm=[2*x for x in Tm];add(Tm,buf(sq(col(J1,k)),2*B),H-B,1)
   start=Rf(i)+X-1;span=Rf(i+1)-Rf(i)+3
   C+=dot(r,M,start+2*H-1,span);extra+=dot(r,Tm,start+H+B-1,span);small+=dot(r,old,start+H+B-1,span)
   A+=2*dot(z,row,Rf(i)+2*X-2*first-2+H,span)
 bright=cheap=0
 for i in range(0,Z,d):
  k=(B+i)//d;t=i//d;row=[u[k]for u in D[-B:]]+col(arm,k);M=prod(col(plus,t),row)
  L=[u[t]for u in strong[-B:]];V=[u[t]for u in weak[-B:]]+col(arm,k);Y=buf(sq(L),2*B)+[0]*Z;add(Y,prod(L,V),0)
  for j in(i,i+1):
   r=single[Z-1-j::N].tolist();p=Rf(j)+X+2*B-2;l=Rf(j+1)-Rf(j)+3;bright+=dot(r,M,p,l);cheap+=dot(r,Y,p,l)
 cf=3*gamma**2/(8*pi*n**3*Q*P**2);of=3*d*d/(8*pi*n*n*P**2);gf=3*d**3*gamma/(8*pi*n**3*P**3)
 return[A,C,small,extra,baseG,bridge,baseop,opened,bright,cheap],[3*gamma**3*A/(16*pi*n**3*Q**2*scale),cf*C,2*cf*small,cf*extra,gf*baseG,gf*bridge,of*baseop,of*opened,pair,2*cf*bright,cf*cheap]