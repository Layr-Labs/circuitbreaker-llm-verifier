"""Open-edge supplement to proof A.4.
Take a specified edge (a,b), 0<a<1, -2<b<0. At b require a witnessed
one and a closed arm (D) on its other branches. This has weighted
probability I(a,b), extending graph §10 to this parent (only the two
side tests, not yet b's bit). At a require a witnessed one at x and a
negative incoming trit from z, x>z, or the swap, z=s(a)-b-x. By the
same conditional density identity, its probability times W(b,a) is
  2 gamma^2 integral_{x>z} B(a,x) [W(1-U)](a,z) dx.
In B still restrict both child arguments to positive for a lower bound.
Tests use depth L incoming trits and are independent across the edge
given its modes. Both raw sends are nonpositive (closed arm sends -1).
If updated sends at L+1 remain nonpositive, both vertices are zeros
using these sends; each has a one neighbour. Thus b is a centre with
one positive-coordinate zero neighbour a and one negative-coordinate
zero neighbour, disjoint from the two-negative case in A.4. Sum over
three choices of the unique a. Replacing updated sends by depth L
costs o(1) as L grows by graph §2; use strict slack before §3.1.

arm computes the latter integral at scale P like D, using d-blocks and
2mx_left >= Rf(i+d)+1-mb_left for block i of a. With j=m(b_left+x_left),
mz lies between Rf(i)-2d-j and Rf(i+d)+1-j. win uses zero across zero
or beyond stored negative range; otherwise take the minimum mass minus
U control (difference before minimum) over all possible four-by-four
stencils in graph §5, subtract 93, clip and floor to scale P. This
bounds W(1-U) by convexity and the same uniform error as §9.
For a=low-j, b=high-j we have a <= mz < b+1. On the negative
side include every bin from (-b-1)//32 through (1-a)//32; on the
positive side include a//32 through (b+1)//32. Each span uses
four consecutive controls; d=2 divides 32 on the first axis.
`tight` also bounds the same difference on width-two spans. Refine
four times by graph §9 in the second coordinate (first 100 controls
from centre -1), taking floored Bernstein minima, then similarly on
the four first-coordinate rows. This gives 16 subspans per original
span; i//2 mod 16 selects the aligned one. For mz take the inclusive
bins (-b-1)//2 through (-a)//2 on the negative trace or a//2 through
(b+1)//2 on the positive, with the same error and scale. Use only
complete slices. Both estimates are pointwise, hence take their max.
No cell-mean approximation is used for this spare trit.

clip caps I and arm by 1/98 and 212/1000 times lower bounds for their W:
v bounds m|second-r first+T| over the box by endpoint monotonicity
(10000 guard as in kernel). Hence corresponding probability bounds
l,r after dividing by true W satisfy l<=1/98,r<=212/1000. If failure masses
(raw nonpositive to positive) are u,v conditionally, independence gives
at least (l-u)_+(r-v)_+ >= lr-212u/1000-v/98. By graph §3 the upward
failure is at most e_+ + R (add signed increase e to downward bound).
Let N and S here denote upper integrals of this error for the sends
b to a and a to b respectively on this rectangle, under edge measure.
Thus deduct 159N/250 + 3S/98 from the open centre bound.

In cut_cert.py charge 4 (one-based) now integrates just this rise bound:
`jr` selects exactly these grid cells (-24..-1 against 0..11 or reversed),
all retained since |u|<1, |v|<3 by graph §1. No tail is needed. In `cZ`
use 0 or the absolute bound q when e has known sign, otherwise use
2e_+=|e|+e, i.e. halve q (even) and add half the signed mean upper
bound at scale 360, including 180 times the remainder. As in graph §8
multiply by the opposite mass upper bound n, add the refresh charge s.
`loss` divides the respective subtotals as in §8, without rounding down.

Mixed forks (proof §A.4.1). `loose` repeats arm with W(1-F) replacing
W(1-U), using just win on channel 1, without probability clipping. This
bounds O below. In `fork`, after saving the unmodified D square for C,
add twice the product of D with this table (repeat rows to unit width).
Its sums start at -Rn instead of -2Rn, hence align at slot Rn. Terms past
the old window are dropped, as are lookups outside. This gives lower
nodes for the enlarged J, with the same interpolation and normalization.

Open twigs (graph §10). Use auxiliary thinning: a lower table entry V at
scale P for W times a conditional event probability permits retaining the
event with probability exactly V/(P W) given the edge coordinates. Use
an independent coin with the required ratio (zero if denominator zero).
Keep tests local to the indicated branch; conditional independence persists.

For a twig b with negative bridge parent c, in addition to the closed
case allow a witnessed child x and a positive arm a as above, using the
thinned clipped `arm` event. Both orders are disjoint: the arm at a has
a negative side trit, so cannot itself be witnessed. The closed case also
has a unique witnessed child and the other child's sign distinguishes it.
Call this a preliminary twig, without yet checking updated sends. In §10's
I integral add the same term with D replaced by the clipped arm table
(divided by P). Indeed W times the new conditional probability is just
that table, and the factors on the two branches still separate. Thus in
`band` use the same inclusive minimum, replacing H by 0 and repeating arm
rows twice (start 0 instead of -H). Use only negative parent columns for
this extra product. Sum before flooring. Cap this combined support by
1/12 times a lower W via `clip` and thin the preliminary twig accordingly.
For positive parents retain only the original term for open centres.

Apply the bridge integral to two such thinned preliminary twigs. The
unused branch has two zero children, disjoint from either twig test even
before updates. With nonpositive updated sends both ways on each new
arm edge, the argument above for open centres makes b and a zeros. Hence
b is a twig: its parent is zero by closed edges, x one and a in U_*.
As above replacing updates by original sends costs o(1). It remains to
charge failures. Both raw sends are nonpositive as for open centres.

Count spoiled incidences per vertex at b by reversal along c--b.
For each of the three choices b--a:
* A b to a failure costs at most (212/1000)N. Given edge modes, the clipped
arm lies in the independent a half. There is at most one possible c,
since c must have all incident edges closed and thus be zero, while the
other candidate is witnessed and thus one.
* An a to b failure costs at most 4S/12. There are two choices of c
and two of its remaining branches for the other preliminary twig. Each
requires that thinned test of conditional probability at most 1/12:
given b--a modes, expose the b and c splits, then the other twig's
exterior is independent of the a half given its own edge modes. Drop
all other requirements on the b side for this bound.
Thus deduct 159N/250 + S from gain2. Overcounting failures only hurts.

Mesh derivation for proof A.4.3 (notation there). Indices are mesh units.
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
has M''=(t^2/4-1/2)M<=exp(-3/2)<1/4 by differentiation. Thus W lies
above its chord in this b-cell minus (3r/m)^2/32 = 16/P: subtract a
quadratic of second derivative (3r/m)^2/4 to obtain a concave function.
`kernel(t,1,0,...)` at t=i,i+1 bounds each endpoint from below uniformly
in both blocks. Interpolate those bounds and subtract 16/P. At fixed b,
a and x are independent integration axes; B is nonnegative. Multiply this
lower bound by the product of the two `single` bounds, uniform in b
(valid also where the chord bound is negative since the true product is
nonnegative). Integration thus uses the mean of the two endpoint bounds
minus 16/P. A sums both with 16 deducted twice; its factor is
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

Centre and bare fork. Square each D column as a polynomial in row index.
With R rows the step-function convolution at integer mesh coordinate y is
coefficient y+2R-1 times h/(m P^2), by overlap length (h=1); interpolate
linearly between nodes, extending by zero. For the fork table at second
coordinate block i of width d and first block -2m+j use the minimum over
all bracketing nodes for ms(b)-ma, inclusive indices
 Rf(i)-d+2m+2R-1-j through Rf(i+d)+1+2m+2R-1-j.
If outside use zero. Multiply by gamma h/(m P) rounding down for a
pointwise table at scale P. To convolve D with this fork, repeat each
fork row twice (`leg`) so spacing is one for both. With input lengths R,R'
the node index is y+R+R'-1; `M` or `Tm` has length R+R' including a zero.

The routine dot(r,M,p,span) sums r[k] times the minimum in M at
p-k through p-k+span-1 inclusive. Its lower and upper-exclusive limits
j,l keep the entire range in bounds; other terms are dropped. The slices
for the simultaneous minima are in increasing table order, then reversed.

For centre cell i use D column (i+B)//d and unit x blocks starting at
-X+k. The integer nodes from Rf(i)+X-1-k through Rf(i+1)+1+X-k bracket
ms(b)-mx. Thus use span=Rf(i+1)-Rf(i)+3 and p=Rf(i)+X-1+R+R'-1 with
the unpaired B bounds. Factors for C and extra are respectively 3 and 6
times gamma^2 h/(8 pi m^3 Q P^2).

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
from array import array
from fractions import Fraction as R
from functools import cache as ic
from math import sumprod
import sys
def flip(law,cert):
 E,ROOT,T,PI,GAM,expneg,a8=(cert[k]for k in('E','ROOT','T','PI','GAM','expneg','a8'));n=384;Z=n;N=7*n//2+Z;X=3*n//2;Nx=X+7*n//2;a8(sys.byteorder=='little','e18')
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
  A.append([(a+11*b+11*c+e)//24 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])])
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
 w=lambda t:t-1 if t>0 else 0;K2=(ROOT-E)*n*T.numerator//T.denominator-10000;del A
 for r0 in range(Nx):
  xx=next(rv);xr=arr(xx,l,5);a8(max(xr)<1<<16 and sumprod(xr,xr)<1<<40,'norm');j=r0-X;F=Rf(j);G=Rf(j+1);h0=(F-1-Z)//2;h1=(G+3+N-Z)//2;Wm=h1-h0;kw=kwin(xx,h0,Wm,(1<<40*Wm)-1);b=kw.to_bytes(5*Wm,'little');oo=bytearray(16*Wm)
  for rr in range(5):oo[rr::16]=b[rr::5]
  Kx=int.from_bytes(oo,'little');a8(Wm<=1000 and(Kx+KB[0])&KB[1]==0,'Kmax');K=Kx+(Kx<<65)+(Kx<<128);Y=2*ROOT*j+off;a8(2<=G-F<=3,'node');p=Y-F*E;q=Y+2*ROOT-G*E;d=G-F;V=K>>64*((F-1)&1);F1=V>>64;F2=F1>>64;G0=V>>64*d;G1v=G0>>64;wx,w1x,wu,w1u=w(p*S>>80),w((E-p)*S>>80),w(q*S>>80),w((E-q)*S>>80);U=w1x*V+wx*F1;Uq=w1u*G0+wu*G1v;SV=S*V;mnv=mn2(mn2(mn2(U,SV>>64),mn2(U>>64,Uq)),mn2(SV>>64*(d+1),Uq>>64));qs=w((E-p)**2*S>>161)*F1+(w((E*E-p*p)*S>>161)+(S>>1)*(d-2))*F2+((S>>1)*(d-2)+w(q*(2*E-q)*S>>161))*G0+w(q*q*S>>161)*G1v+mnv;cell=((((qs>>32)&m32)*c+(((qs&m32)*c>>32)&m32))>>33)&(o30);yy=(cell>>8)&o22;yy-=mn2(yy,5*oN);b=yy.to_bytes(8*N,'little');oo=bytearray(4*N)
  for rr in range(4):oo[rr::4]=b[rr::8]
  single.frombytes(oo)
  if not r0%2:prev=int.from_bytes(oo,'little')
  else:flat.frombytes((prev+int.from_bytes(oo,'little')).to_bytes(4*N,'little'))
 del rv,v
 #Mesh units below. Each paired x row now spans one d-block.
 Q=3<<18;gamma=R(GAM-2,E);pi=R(PI+2,E);P=1<<24;scale=1<<24;d=2;h=1;B=2*n;H=1344;D=[];a8(B%d==d%h==H%h==n%d==0,'tiling');a8(all(Rf(i)==(2*ROOT*i+off+10000)>>80 for i in range(-N,4*n+1)),'floors');W=[max(0,(expneg(-(-E*j*j//(4*n*n*64)))-2)>>56)for j in range(11*8*n)]+[0]*(80*n)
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
  width=B//d;positive=r[u:];length=len(positive);shift=max(0,-(-t//d));vecK=[0]*shift+K[o+u+shift:o+L+width-1];a8(max(vecK)*sum(positive)<1<<64,'band');conv=buf((vec(positive[::-1],8)*vec(vecK,8)>>64*(length-1))&((1<<64*width)-1),width);lo=next((j for j,z in enumerate(r[:u])if z),u)
  for k in range(width):p=max(lo,u-(-t//(2*d)));y=conv[k]+(sumprod(r[p:u],K[o+p:o+u])if p<u else 0);row.append(y*top//bot);t-=d;o+=1
  D.append(row)
 #Strict and loose positive arms.
 opened=0;ac=1000;iclip=98;step=ROOT*d//2
 def clip(i,j,table,div,mul=1):y=E*j-ROOT*i//2+n*E*T.numerator//T.denominator;v=(max(y+E*d,step-y)+E+10000)>>80;return min(table,W[8*v]*mul//div)
 arm=[];loose=[]
 @ic
 def knots(g,ch=2):
  gs=[]
  for side in range(2):
   raw=[]
   for v0 in range(g-1,g+3):L=law[v0,side];raw.append([x-y for x,y in zip(L[0],L[ch])])
   u=list(map(min,*raw));gs.append([max(0,(min(u[j:j+4])-93)>>6)for j in range(len(u)-3)])
  return gs
 @ic
 def tiled(g):
  def split(v):
   for _ in range(4):v=[r for a,b,c in zip(v,v[1:],v[2:])for r in((a+b)//2,(a+6*b+c)//8)]+[(v[-2]+v[-1])//2]
   return v
  def lower(v):return[min(a+4*b+c,4*b+2*c,2*b+4*c,b+4*c+e)//6 for a,b,c,e in zip(v,v[1:],v[2:],v[3:])]
  def side(q):v=[law[j,q]for j in range(g-1,g+3)];u=[lower(split([a-b for a,b in zip(w[0][:100],w[2][:100])]))for w in v];return list(zip(*(lower(split(t))for t in zip(*u))))
  return side(0),side(1)
 for i in range(0,Z,d):
  gs=knots(i//(n//12));low=Rf(i)-2*d;high=Rf(i+d);r=list(map(min,*(column(j)for j in range(i,i+d))))
  def win(j):
   a=low-j;b=high-j
   if b<0:return min(gs[0][(-b-1)//32:(1-a)//32+1]or[0])if 1-a<len(gs[0])*32 else 0
   if a>=0:return min(gs[1][a//32:(b+1)//32+1])
   return 0
  vv=[r[i//2%16]for r in tiled(i//32)]
  def tight(j):
   a=low-j;b=high-j
   if b<0:row=vv[0];l=(-b-1)//2;u=(-a)//2+1
   elif a>=0:row=vv[1];l=a//2;u=(b+1)//2+1
   else:return 0
   return max(win(j),(min(row[l:u])-93)>>6)if u<=len(row)else win(j)
  e=Rf(i+d)+1+B;G=[tight(-B-X+j*d)for j in range(B//d+len(r))];row=[]
  for k in range(B//d):p=X//d-(-e//(2*d));y=sumprod(r[p:],G[p+k:k+len(r)])if p<len(r)else 0;row.append(y*top//bot);e-=d
  gs=knots(i//32,1);G=[win(-B-X+j*d)for j in range(B//d+len(r))];e=Rf(i+d)+1+B;more=[]
  for k in range(B//d):p=X//d-(-e//(2*d));y=sumprod(r[p:],G[p+k:k+len(r)])if p<len(r)else 0;more.append(y*top//bot);e-=d
  loose.append(more)
  arm.append([clip(k*d-B,i,x,ac,212)for k,x in enumerate(row)])
 #An oriented edge whose two endpoints qualify.
 J=[list(map(min,x,y))for x,y in zip(D[H-B::2],D[H-B+1::2])];pair=sum(sumprod(row,col)for row,col in zip(J,zip(*J)))*R(d*d,n*n*P*P)/(8*pi)
 #Directed supports, in columns of side d and rows of side d.
 Fd=4*n;support=[]
 for i in range(-B,0,d):
  r=list(map(min,*(column(j)for j in range(i,i+d))));v=vec(r[::-1],8);e=Rf(i)+Fd+X-2*d;f=Rf(i+d)+Fd+X
  def band(row,offset,width):
   lo=e+offset;hi=f+offset
   y=[min(row[lo-j:hi-j+1])if lo>=j and hi-j<len(row)else 0 for j in range(0,(len(r)+width-1)*d,d)]
   a8(max(y)*sum(r)<1<<64,'supports')
   return buf((v*vec(y,8)>>64*(len(r)-1))&((1<<64*width)-1),width)
  k=(i+B)//d
  conv=band([u[k]for u in D],H,(Fd+Z)//d)
  extra=band([u[k]for u in arm for _ in range(d)],0,Fd//d)
  support.append([clip(j*d-Fd,i,(x+y)*top//bot,12)for j,(x,y)in enumerate(zip(conv,extra))]+[x*top//bot for x in conv[Fd//d:]])
 #Free unused branch. W(b,w) times Pr(|N| < (b+T-3*r*w)/2).
 sm=0;prob=[0];t1,t2=(2*gamma/n).as_integer_ratio()
 for j in range(1,5*n+1):sm+=W[8*((ROOT*j>>80)+1)];prob.append(sm*t1//t2)
 bridge=0
 for i in range(-Fd,0,d):row=[u[(i+Fd)//d]for u in support];M=buf(sq(row),2*len(row));K,o=kernel(i,d,d,-2*B);z=(Rf(i+d)+1+2*B);width=(2*E*i+2*n*E*T.numerator//T.denominator-3*ROOT*z-40000)//(4*E);ww=[prob[min(5*n,max(0,(width*E+(3*ROOT*d*k//4))>>80))]for k in range(len(M))];bridge+=sumprod(M,map(lambda u,v:u*v>>24,ww,K[o:o+len(M)]))
 gain2=bridge*3*d**3*gamma/(8*pi*n**3*P**3)
 #Open centres.
 for u,row in enumerate(support):
  for k,r in enumerate(arm):i,j=d*k,d*u-B;opened+=clip(i,j,row[Fd//d+k],iclip)*r[u]
 op=3*opened*d*d/(8*pi*n*n*P**2);del support
 #Two supported branches: T(parent,b) at a bare vertex b
 fork=[];squares=[];Rn=H//h;top1,bot1=(gamma*h/(n*P)).as_integer_ratio()
 for i in range(-B,0,d):
  k=(i+B)//d;row=[u[k]for u in D];M=buf(sq(row),2*Rn);squares.append(array("Q",M))
  u=[v[k]for v in loose for _ in range(d)];a8(sum(u)*max(row)<1<<64,'open fork')
  M[Rn:]=[x+2*y for x,y in zip(M[Rn:],buf(vec(row,8)*vec(u,8),Rn+Z))]
  e=(Rf(i)-d+B)//h+2*Rn-1;f=-(-(Rf(i+d)+1+B)//h)+2*Rn-1;fork.append([min(M[e-j:f-j+1])*top1//bot1 if 0<=e-j and f-j<len(M)else 0 for j in range(0,B//h,d//h)])
 def dot(r,M,p,span):
  l=min(p+1,len(r));j=max(0,p+span-len(M))
  if l<=j:return 0
  x=p-l+1;y=p-j+1
  return sumprod(r[j:l],list(map(min,*(M[x+t:y+t]for t in range(span))))[::-1])
 A=C=extra=0
 #Disjoint pair counts, then D*D and D*fork against the same B columns.
 for i in range(-7*n//2,0):
  r=single[Z-1-i::N].tolist();m=X;left=r[:m];right=r[m:];first=next((k for k,x in enumerate(left)if x),m);left=left[first:];a8(2*max(r)*sum(left)<1<<64,'pairs');L=int.from_bytes(array('Q',left).tobytes(),'little');U=int.from_bytes(array('Q',right).tobytes(),'little');k=max(0,Rf(i+1)+1+X-first);cross=(L*U)<<1;z=buf(L*L+((cross>>(64*k))<<(64*(k+len(left)))),2*len(left)+len(right))
  A-=32*sum(z)
  for t in (i,i+1):K,o=kernel(t,1,0,-2*X+first*2);A+=sumprod(z,K[o:o+len(z)])
  if i>=-B:
   if i%d==0:
    row=[u[(i+B)//d]for u in D];M=squares[(i+B)//d].tolist();leg=[v for u in fork for v in (u[(i+B)//d],)*2];a8(sum(leg)*max(row)<1<<64,'fork');Tm=buf(vec(row,8)*vec(leg,8),len(leg)+len(row))
   start=Rf(i)+X-1;span=Rf(i+1)-Rf(i)+3
   C+=dot(r,M,start+len(M)-1,span);extra+=dot(r,Tm,start+len(Tm)-1,span)
   A+=2*dot(z,row,Rf(i)+2*X-2*first-2+H,span)
 return[A,C,extra,bridge,opened],[3*gamma**3*A/(16*pi*n**3*Q**2*scale),
 3*gamma**2*C*h/(8*pi*n**3*Q*P**2),
 6*gamma**2*extra*h/(8*pi*n**3*Q*P**2),gain2,pair,op]