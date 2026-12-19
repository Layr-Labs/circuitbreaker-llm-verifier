# From truth tables to graph compar.
Use as test spaces compl.midpt. metric spaces carrying tensor prices of scale one as in geometry.md §5.1.The midpt. ineqs.in that file apply,and every fin. admiss.wire table has isometric realization after quotienting dist.zero.Write E_K(x)=E d(x_i,x_j)^2 for unif.init.vertex i followed by step of sym.stoch. matrix K,and V(x) for average with indep.unif.verts..A compar. gamma means V<=gamma E_K for all placements in every test space.Degree d_* means sym.int.arc counts of const.row sum d_*,normalized by d_*.An undirected edge contributes two opp.arcs,and hold one.Keep multips..
Claim.For c=4397897703/12500000000 there are fixed ints.k,t,b for test below with foll. implication.Suppose that at arbitrarily large N a circ. of size s<= cN sqrt(log_2 N) has restr. to this test on data of proof.md.Then there are conn. degree-four graphs of unbounded power-of-two orders with one common fin. compar. Gamma.
## 1.Input layout and one topology for all controls
Fix k>= 9,0<eps<1,and pos.int.t large enough for (11) of geometry.md §5.3.Put D=2^(kt),choose fixed large multiple b of t,b>=3,and write R_b=b/t.We order these choices precisely in §5.
Let M_data be data len after universal prog. field.Reject immediately if it is below four.
Put h=ceil( log_2 M_data) and
m=floor(
(M_data-kh)/(kb+D)) .
Reject if m<2.Read k banks of m
blocks of b bits each,m truth tables A_i of D bits each,
and k unsigned h-bit shifts s_j,ignoring poss. trailing bits.
Use zero-based inds.and big-endian ints.,and list each truth table in
lex. order on kt bits.Reject shifts outside [0,m).
For each row 0<= i<m and 0<= a<R_b,concatenate a-th
succ.t-bit chunks of block (i+s_j) mod m from banks
1<= j<= k,in bank order.Accept exact if all corr.
ents in their resp. tables A_i are one.The prog. ignores the
witness.All widths other than h,m are fixed.Simple scans and counters,
even repeated per query,take O((M_data+2)^4) trans. eventu.
with consts.depending on fixed prog..At actual lens N,
m~ N/(kb+D);
L=log_2 m=log_2 N+O(1).
After fixing prog. and unused bits,normalize and trim circ.,
retaining g<= s+1 gates.All rem. bits are essential.A control
table bit can be selected on every chunk of its row by repeating its addr.,
with other rows' tables constantly one.Every bank bit can be tested using
a table accept. only zero addr.in its own row at zero shifts,setting other tables constantly one and start
at all-zero banks.Changing shift bit from zero either gives invalid code
or brings different block to selected row,distinguishable by that same
table and appropriate nonz. block.After removal of nonancestors all rem. inputs hence have uses,and output is gate for large lens.
Regard each gate as three-index array over F_2 indicating its truth relation.Use unary output pin for acceptance,sep.unary pins for all table and shift bits,and one eq. at leaf for each bank bit with its own exterior arg.A signal with a>=1 uses incl.output test is copied by binary tree with a-1 3-valent eq. verts..Repeated gate pins are sep.uses.If n_0=km b+mD+kh input bits remain,conn. graph has exact
g+n_0+1+(2g+1-g-n_0)=2g+2
verts..Every vertex has degree one or three.For fixed bank bits circ. has unique consistent Boolean evaluation before output test.The topology stays fixed as controls vary.For each valid shift tuple and each choice of nonz. tables array on exterior bits is tensor prod. over rows of R_b copies of A_i on corr.aligned blocks.Checks are combined by Boolean AND,each block occurs in one row and chunks are disjoint.This array is nonz. since one can choose accepted addr.in each row.
### The price of 3-valent vertex
A three-party binary diag.means sum of two rank-one arrays with all inds.equal.Consider 3-valent eq. or truth relation of any binary gate,with two inputs and one output.For every pos.int.r,its r-fold prod. is ord. sum of <=(r+1)^2 restr. of diag.of size 2^r.
Here letters for truth-table coeffs.and poly.indeterminates are local.Work over F_2.Write truth table as f(x,y)=a+bx+cy+dxy.The gate array on output leg is e_0+f(x,y)(e_0+e_1).If d=1,write f=(x+c)(y+b)+a+bc.This gives sum of two simple tensors.If d=0 and bc=0,same rank bound follows from dependence on at most one variable.If d=0 and bc=1,array is local image of
W=e_1e_0e_0+e_0e_1e_0+e_0e_0e_1 ,
where juxtaposition here denotes tensor prod..Send ordered basis e_0,e_1 to vectors (1,1),(0,1) on each input and to e_0+e_1,e_0+a(e_0+e_1),in that order,on output.The new output vector at x,y is e_0+(a+x+y)(e_0+e_1).W is coeff.of t in
(e_0+t e_1)^otimes3+e_0^otimes3,
whose const.term vanishes.In r-fold prod. extract coeff.of t^r.Expand 2^r words of simple tensors and take three local coeffs.of degrees i,j,k with i+j+k=r.For fixed i,j,k sum over words is restr. of single size-2^r diag.,and there are <=(r+1)^2 degree triples.There is no evaluation at field element or ext. of coeff.field.
Now choose int.l tending to infinity,n=(2l)^l,and use l-digit vectors in {0,...,l-1}^l,represented in base 2l.Some class with fixed sum of sq.digits has size >=l^l/(l^3+1).Call its set of ints.S.It has no nonconstant three-term progression,because addition of two such vectors and doubling have no carries,and midpt. of two dist. points on same Euclidean sphere has smaller norm.In partic.log |S|=(1-o(1)) log n.
On three sides of tri.use labels i,j,k in [0,3n).Keep pairs with j-i in S,k-j in S,k-i in 2S,resp.The two consec. diffs. are equal and each pair determines whole triple.There are >=n|S| triples by choosing 0<= i<n and that common diff..Select any 2^r of triples for
r=floor( log(n|S|));b'=ceil( log(3n)) .
Use same triple order at all sites,suppressing other pairs and unused codes.This is exact diag.with one b'-bit wire per side,with b'/r->1/2.
## 2.Balancing and graph on edge sites
Just before every bank leaf subdivide old incid. edge once.For given
block link its b new verts.by 3-valent tree having these verts.as
its leaves and b-2 fresh intern. verts..Such tree exists by growing
one edge via succ.leaf splits.The new tree edges are fixed to zero
at both ends,and subdivisions carry old bit along their orig.
edge.Thus every vertex still has degree one or three.This adds fewer than
2N verts.and keeps all orig.bank leaves.The new local arrays are
prod. pins or eq. with single pin and satisfy same 3-valent
diag.bound as ord. gates.Write V_0<=2g+2+2N for new number of verts..
Fix any int.A>=65536.Partition spanning tree of this graph into conn. pieces of sizes from A to 4A,poss. for large lens.From bottom combine vertex with rem. subtrees of size less than A at its children.Cut piece when this reaches A.Its size is <=3A.Attach poss. final remainder to neighboring piece.Subdivide one tree edge within each piece by 32 new verts..Each has spare slot.Use dist. slots within each piece for edges of balancing multigraph of maximum degree 32 on pieces.At every still unused slot of new subdivision attach new pendant vertex.Each new balancing edge or pendant edge is fixed to zero at both ends.Subdivision always transmits its orig.bit by eq.,so exterior array is unch..The new graph has <=(1+64/A)V_0 verts.,all of degree one or three.Its edge count M hence satis.
M<=3/2(1+64/A)(2g+2+2N).(12)
Here M denotes number of edge sites,dist. from data len M_data.
Here is balancing graph proof on D_0 pieces.Take 16 indep.unif.perms.,retaining each directed image as undirected edge and discarding loops.For fixed set of j<= D_0/2 pieces prob.prescr.u of 16j outg.slots stay in set is <=(j/D_0)^u by sampling without repl.. <=2^{16j H_2(1/20)} lists of <=16j/20 exceptions are poss.,where H_2(p)=-p log_2p-(1-p) log_2(1-p).Each such list has prob.at least reciprocal under indep.trials of param 1/20.Union over all lists and sets gives prob.of fewer than 16j/20 crossing edges for some such set of size j at most
[(eD_0/j)2^{16H_2(1/20)}(j/D_0)^{76/5}]^j<=2^(-8j).
Here \binom{D_0}j<=(eD_0/j)^j follows by comparing j-th term of (1+j/D_0)^{D_0} to e^j.The bracket is maximized at D_0/j=2,using e<3,H_2(1/20)<.287 as 20^1000<2^287*19^950 and 6^125<2^326.The prob.sum is less than one.
For nonneg.f supported on at most half pieces integrate boundaries of superlevel sets of f^2.With sum over unordered edges this gives
4/5 sum_i f_i^2<=sum_ij|f_i^2-f_j^2|
<=sqrt(64 sum_i f_i^2 sum_ij(f_i-f_j)^2).
Apply new bound to pos.and neg.parts about median.Their two edge energies sum to at most orig.one.Since mean minimizes sq.deviations,total sq.deviation from mean is <=100 times edge sum.
For subdivided graph incl.balancing edges but before pendants let J be sum of sq.diffs. of real fn.over its edges.Put D_1=4A+32.The sum of sq.diffs. to chosen repr. of one's own piece is <=D_1^2J,by intern. paths and Cauchy.The sum of sq.diffs. betw. reps. over balancing edges is <=3(D_1^2+1)J,going thru two slot verts..There are <=32<= D_1 such paths per piece,of len <=D_1,and each slot is used at most once.Comparing all verts.with mean of reps.,total sq.deviation from vertex mean is thus <=C_0 J with
C_0=2D_1^2+600D_1(D_1^2+1).
Restoring pendants,deviation sum about this same mean is <=(3C_0+2)J',where J' now includes their edges.Each pendant costs at most twice its edge diff. sq.plus twice adjacent vertex's deviation sq.,with at most one pendant per vertex.
Put one site at each edge of new graph.The two endpt incidences of site are its two slots.The slots at any 3-valent vertex form triple with fixed cyclic order,and each leaf slot is singleton.The sym.degree-four walk H selects one of two slots unif.and turns to next slot in either cyclic dir.with equal probs.,moving to its site.Singleton turns stay put.Each orig.bank leaf has its own site,since in conn. graph on more than two verts.no edge joins two leaves.Its singleton slot is available for later use.
For real fn.f on edge sites let U be sum of sq.diffs. along all tri.sides,so U=2M E_H(f).At each endpt vertex v let h_v be mean of its incid. values.The sum of sq.deviations over incidences from these means equals U/3 by three-point var.ident..Consequently sum J' for h on edges is <=2U/3 by going thru each edge site's own value.Decomposing deviations around incidence means,and applying preceding bound on h with each vertex counted at most three times,gives
2M Var(f)<= U/3+3(3C_0+2)J',
;Var(f)<= C_* E_H(f);
C_*=1/3+2(3C_0+2).
## 3.From array prices to barycentric estimate
For placement in test space write P for its tensor price and E=E_H.Place each 3-valent array at three sites of its incid. edges,one leg at each site.Taking their tensor prod.,applying unary tests and contracting two endpt legs locally at each intern. edge site gives exterior truth array.Thus cost of latter is at most sum of 3-valent prices.By §1,each is at most half sum of its tri.side lens.Take r copies as there,bound price of each summand by b' times perimeter for side bit width b',add 2 log_2(r+1) by geometry.md (10),divide by r,and let b'/r->1/2 with placement fixed.Equality times pin and prod. pins have rank at most two and obey same bound.The leaf eq. just exposes its bit at its edge site.Since there are <=2M tri.sides and their sq.lens sum to 2ME,Cauchy bounds total by Msqrt E.
Place each block at edge site of its first orig.leaf.For each bit transp. its exterior leg to chosen site of its own block.
The aggregate movement costs at most
B_b sqrt(NM)sqrt E (13)
for fixed const.B_b.In detail,use paths in aux. tree
incl.edges up to bank leaves.Every orig.edge of this tree
with leaf connections is subdivided <=32 times by balancing.There are
fewer than 3b such edges per block before balancing,hence any one
movement takes <=99b tri.sides.Subtrees for different
blocks are disjoint,and indiv. side occurrence is used by at most
b paths in its block.The sum of sq.movements is at most
99b^2(2ME) by Cauchy on each path,so B_b=15b suffices by Cauchy
on <=N movements.One binary wire per moved leg realizes this
transp..The price of new grouped truth array is now at most
(M+B_b sqrt(NM))sqrt E.
For any fixed placement and any valid shifts,choose in each row array
attaining maximum in R_t(P,x) of geometry.md §5.2 on aligned block
sites x.These choices just specify ord. control pins.Additivity
and geometry.md (11) bound total price below by
b(1-eps) sum_i J_Y(x^{(i)}) for these tuples.Average over indep.
unif.shifts in k banks.In any one row k sites are then
indep.and each is unif.among m repr. sites of its
bank.Denote them by X_1,...,X_k.We have proved
mb(1-eps)E J_Y(X_1,...,X_k)
<= (M+B_b sqrt(NM))sqrt E . (14)
This compar. uses price system for this placement.The circ. and
walk H are indep.of those choices.
For fin. prob.distribution on test space its barycen. z minimizes mean sq.dist.Indeed (8) of geometry.md makes every minimizing seq.Cauchy and completeness gives limit.For any w,apply (9) of that file to fraction theta>0 of seg.from z to w.Since objective there is no smaller than at z,division by theta and passage to zero give
E d(w,X)^2 >= d(w,z)^2+E d(z,X)^2 .
Let z_0 be barycen. of unif.point U of all M sites,
v=E d(U,z_0)^2,and
Delta=sqrt(C_* M/m)sqrt E.The scalar var.estimate gives
for every z in Y
E d(z,X_i)>= sqrt v-2Delta;
(E d(z_0,X_i)^2)^{1/2}<= sqrt v+Delta . (15)
d(z,U) has standard deviation <=sqrt(C_* E),so
its mean is at least its root mean square minus sqrt(C_* E),hence
>=(sqrt v-Delta) by minimality of z_0.Restriction to
any repr. bank costs <=Delta in mean by Cauchy
or,for z=z_0,in root mean square rel.to full mean,by
the mean-square tri.ineq.
The infimum defining J_Y can depend on entire sample.To control
its expectation,start y_0=z_0,and move from y_(i-1) toward X_i
by smaller of fixed step u>0 and D_i=d(y_(i-1),X_i),obtaining
y_i.For any point z,writing a_i=d(z,X_i),we have
2u(D_i-a_i)
<= d(y_(i-1),z)^2-d(y_i,z)^2+u^2 . (16)
For D_i>= u,geometry.md (9) bounds right side below by
(u/D_i)(d(y_(i-1),z)^2-a_i^2+D_i^2),enough by
d(y_(i-1),z)>=|D_i-a_i|.For D_i<u,y_i=X_i and
the same tri.bound leaves slack at least
(u-D_i)^2+2(u-D_i)a_i.
Sum (16) and let z approach minimizing pos.for this sample.
By avg. tri.ineqs.,
d(y_0,z)<= (2/k) sum_i d(z_0,X_i)+o(1),
since z_0 is poss. sample center.Take expectations after this
limit.The mean sq.bound is <=4(sqrt v+Delta)^2
by (15).Also E D_i>=sqrt v-2Delta,since current
X_i is indep.of previous moves.Dividing by 2uk gives
1/kE J_Y(X_1,...,X_k)
>= sqrt v-2Delta-(2(sqrt v+Delta)^2)/(ku)-u/2.
Set u=2(sqrt v+Delta)/sqrt k,omitting trivial case of zero
numerator.With (14) we obtain
sqrt v
<=
\frac1{1-2/sqrt k}
((M+B_b sqrt(NM))/(mkb(1-eps))
+(2+2/sqrt k) sqrt(C_* M/m))sqrt E
=: a_Hsqrt E . (17)
All consts.here are fixed by single graph.
Along any unbounded seq.s<= cN sqrt(log_2 N),(12) gives
M/m=O(sqrt L) and M/N<= [3c(1+64/A)+o(1)]sqrt L.
Hence
a_H<=
[\frac{3c(1+64/A)(1+D/(kb))}
{(1-eps)(1-2/sqrt k)}+o(1)]sqrt L . (18)
To use (17),we first derive upper energy estimate for walks described by
a short random choice of branch,assuming there is no compar. family.
We then construct walk whose energy lower bound from (17) exceeds this
estimate.
## 4.A smoothing estimate and consequence of having no compar. family
We call graphs as in claim,with one common bound,a compar. family.We show that in their absence some placements have small energy for walks with short descrs..In §4 use L=log_2 M with M order of kernel under consideration.The consts.are fixed before letting M tend to infinity.For prob.laws write v for mean sq.dist.to their barycen..For lists on same unif.vertex set put \|x-y\|_2^2=E_i d(x_i,y_i)^2.
### Smoothing
For any sym.walk U,let x^0=x and x_i^(g+1)=bar_{j~ U_i}x_j^g.Define
q_g=E_{i,j~ U_i}d(x_i^(g+1),x_j^g)^2;
m_g=[x^g,x^(g+1)]_{1/2}
using coordinatewise midpts..We use three elementary properties.
1. q_g is nonincreasing,by testing at x_i^(g-1) and reversing step for g>=1.The var.ineq.of §3 even gives \|x^(g+1)-x^(g-1)\|_2^2<= q_(g-1)-q_g.Also q_0+\|x^1-x\|_2^2<= E_U(x).
2.If U_ii>= u>=0 for all i,then
E_U(m_g)+u\|x^(g+1)-x^g\|_2^2<= q_g . (19)
Apply joint midpt. bound of geometry.md (4) with second seg.reversed.On squaring and avg. over nondiagonal ents,two cross terms have same mean by symmetry.The diag.terms on right give extra term displayed.
3.For endpt X_l of stationary U-walk,write U_i^l x for law of x_{X_l} given start i.Test at point determined by i and apply var.ineq.backward to last step and then to succ.lists of barycenters.Stationarity subtracts q_g in mean at each repl..With cond.barycen. or start pos.as test point this gives,resp.,
E_i v(U_i^l x)>=sum_{g<l}q_g;
E_{U^l}(x)>=\|x^l-x\|_2^2+sum_{g<l}q_g . (20)
If U has compar. gamma,then for s>=1 and 0<theta<1
U_*=(1-theta)U^s+
(theta)/(s+1) sum_{j=0}^s U^j
has compar. <=(8/theta+gamma/[s(1-theta)]).Some g<s satis.
(theta/2)\|x-m_g\|_2^2+s(1-theta)q_g<= E_{U_*}(x)
by avg. with (20),midpt. convexity of sq.dist.and 1/(2s)<=1/(s+1).Compare indep.points thru m_g using (19) to get sqrt(V(x))<=2\|x-m_g\|_2+sqrt(gamma q_g).Apply Cauchy.
### A bound in terms of branch probs.
Consider seq.of rat.sym.stoch. kernels P of orders M->inf,with
P=sum_{v in Ac}p_v P_v;
p_v>0;sum_v p_v=1;a=sum_v p_v log_2(k_v/p_v)>0 .
The alphabet Ac is fin..Each branch P_v is doubly stoch. with <=k_v poss. destinations in each row.Transposition permutes branches preserving p_v,k_v.The alphabet,probs.and bounds are fixed along seq..In absence of compar. family we can choose placement of M sites in test space with
L E_P(x)<= (4a+o(1))v(x);v(x)>0.(21)
If spaces had no dist. points compar. family would be immediate using cycles padded with holds.
To prove (21),a failure on unbounded subseq. would give v<= A L E_P on all placements there,with fixed 4Aa<1.We use one large enough member to construct compar. family.The kernel of each stage of constr.,except singleton start,will have form
U=(1-xi)P_copies+xi J .
Here vertex set is partitioned into copies of M sites of P,and J is involution on all sites,allowing fixed points.The branches have probs.(1-xi)p_v,xi,row bounds k_v,1,and mean cost a_xi=(1-xi)a+H_2(xi).For init.singleton take every branch to be ident..Choose rat. 0<xi<1 small enough,p>0 and small zeta,theta>0,with theta<1,so that
(4A)/(1-xi)<p(1-theta)^2;
p(a_xi+zeta)<1.(22)
Use continuity and 4Aa<1.
Suppose old U has compar. gamma.Form U_* above with s=floor( pL).For each len j<= s choose branches indep.,with cost Z=log_2(k/r) for symbol of prob.r and row bound k.The sum of these costs exceeds s(a_xi+zeta) with prob. <=ε_s=e^{-c_1s} for some fixed c_1>0.Z>=0,and for small λ>0 one has ln E e^{λ Z}<λ(a_xi+zeta) by derivative at zero.Apply exponential moment bound to s-term sum.Each ret. word has support bound prod. of k's,<=2^{s(a_xi+zeta)} times its prob.Even taking union over lens,each row has <=(s+1)2^{s(a_xi+zeta)} ret. destinations.Truncation is sym.by reversal with symbol transposition.
Cond.on any branch word unif.start remains unif.at every time.The mean energy of one step of that word is <=E_U/r_* for smallest branch prob.r_*>0.Cauchy on paths bounds discarded contribution to E_{U_*} by w E_U,w=s^2epsilon_s/r_*.Transfer discarded mass to diagonals,giving U_*'.Then (U_*'+wU)/(1+w) has energy >=E_{U_*}/(1+w).Its row support incl.diag.is <=theta M for large M by (22) and fixed support bound on U.Multiply by (1-theta)M,round each entry up and fill diag.to row sum M.This is sym.Divide by M to obtain U' with compar.
beta=(1+w)/(1-theta)
(8/theta+(gamma)/(s(1-theta))).
Now give every old vertex new copy of P.Use all M sites of each copy to realize int.ents of corr.row of MU',matching opp.off-diag.units and leaving diag.units fixed.This is involution J for new U.Denote mean intern. energy by I_0 and matching energy by J_0.Project every copy to its barycen..The mean sq.movement is <=AL I_0,and both ends of matching are unif.on all sites.Thus projected step,with kernel U',has root energy <=(2 sqrt(AL I_0)+sqrt(J_0)).Comparing indep.points via copy centers,new indep.-pair root energy is at most
2(1+sqrtbeta) sqrt(AL I_0)+sqrt(beta J_0).
The new step energy is (1-xi)I_0+xi J_0,so Cauchy yields compar.
F(gamma)=(4AL(1+sqrtbeta)^2)/(1-xi)
+(beta)/(xi).
At fixed M its limiting ratio to gamma as gamma->inf is
(1+w)/(s(1-theta)^2)
((4AL)/(1-xi)+\frac1{xi}).
This is strictly below one for large enough member of subseq. by (22).Freeze that member and choose fin. gamma_0>=1 with F(gamma_0)<=gamma_0.Iteration yields orders M^j and compar. gamma_0.Clearing rat.denominators of P and xi gives one fixed fin. regular degree indep.of j.Connectivity follows by testing two dist. values const.on components.
### Degree and order
Duplicate arcs if needed to have degree d_0>=3.Replace each vertex by cycle on d_0 sites,one per outg.arc,and join opp.slots or retain hold for fixed slot.This gives conn. degree-three graph.For its energy E,proj. to one repr. per cycle has root mean square movement <=d_0 sqrt(3E/2).Within cycle use paths of len <=d_0,charging each sq.side <=d_0^2 by Cauchy and counting start points.The sq.cycle side sum is <=3/2 times total number of sites times E.The energy of old arcs at their slot endpts is <=3E,with both slot marginals unif..Thus root indep.-pair dist.is at most
2d_0 sqrt(3E/2)+sqrt(gamma_0)(2d_0 sqrt(3E/2)+sqrt(3E))
by going thru reps..Denote this fixed compar. by gamma',squaring coeff.on sqrt E.
For order D'=d_0 M^j let D be least power of two >=D'.Add D-D' leaves,each attached to dist. orig.vertex,and fill with holds to degree four.Denote new energy by E.The orig.energy is <=4D/(3D') times E,hence <=(8/3)E.Send each leaf to its neighbor and keep other verts.fixed.The mean sq.movement is <=2E.The projected law has dens. at most two rel.to unif.on old graph.Comparing indep.samples thru their projections,three-seg.ineq.gives
V<=3(4E+4gamma'(8/3)E).
We have compar. family,proving (21) by contrad..
## 5.From edge sites to walks of len two
Take c=4397897703/12500000000,gamma=17952182959/20000000000.Since
(3c)^2gamma<1,choose A>=65536,k>=9 large and eps>0
small,then t as in §1 and finally b large enough multiple of t,
keeping
gamma[\frac{3c(1+64/A)(1+2^(kt)/(kb))}
{(1-eps)(1-2/sqrt k)}]^2<1.
Suppose circ. hypothesis holds on unbounded seq.of lens.
Let n_3 count 3-valent verts.of graph of §2,whose
M edges carry walk H.By connectedness n_3 is at least
the number of leaves minus two,hence >=(kmb-2).With (12)
this gives L/log_2 m->1 where L=log_2 n_3 in §§5–7 and powers and coding args.in proof.md.
Thus (17)–(18) give for all large members of seq.
L E_H(y)>=gamma v(y) (23)
on every placement of edge sites.Assume for contrad. that
there is no compar. family.We will apply (21) on n_3 verts..
All foll. metric estimates,incl.(23),are homogeneous.
We can change dist.units separ. for each placement obtained in
(21),making its var.one and retaining (23) for all lists in the
same space in new units.The root var.is dist.in root mean
square to const.lists,so changing list by o(1) in root
mean square changes its root var.by o(1).For doubly stoch.
kernels,also allowing nonsymmetric kernels in definition of E,
both marginals are unif.,so same holds for root energies by
the tri.ineq.
### The walk on verts.of degree three
Remove all leaves,keeping 3-valent end of each pendant edge as a
fixed slot.Each rem. vertex has three slots.A step follows slot
to its partner under edge involution,staying at vertex for a
fixed slot.In K_j take j steps start with unif.slot
and subsequently choosing unif.betw. two slots other than
the arrival slot.Take K_0=I.Reversal pres. path law with
a unif.start,making these kernels sym.Every departing and
arriving slot is marginally unif.by induction,with multips.
ret. even for loops or repeated edges.Thus
E_j(x):=E_{K_j}(x)<= j^2 E_1(x) by Cauchy along paths.
Call seq.of vertex lists eligible if its var.tends to one
and E_1=o(1).For such lists place edge sites at midpts. of
the two 3-valent ents,using same entry twice on pendant edges.
A unif. 3-valent slot sees midpt. within o(1) in root mean
square of unif.vertex,so its var.is >=(1-o(1)).
The unif.edge law dominates 3n_3/(2M) times this midpt. law,
since each edge receives at most two 3-valent slots.Thus edge var.
is >=(3n_3/(2M))(1-o(1)) by minimization.A turn thru a
3-valent vertex costs at most one quarter of sq.dist.
betw. opp.ents by geometry.md (4).A singleton turn
costs zero.Hence edge energy is <=(3n_3/(2M))E_2(x)/4.
The common factor cancels in (23),giving L E_2(x)>=4gamma-o(1).
### Frames and barycenters
We need d(a,b)<=E d(X,Y) for coupled fin. laws X,Y
with barycenters a,b.For any x,y,a,b put
F(x,y,a,b)=d(x,b)^2+d(y,a)^2-d(x,a)^2-d(y,b)^2.
Then F<= d(x,y)^2+d(a,b)^2.Test two endpts of
one diag.of quadrilateral with diagonals xb,ya against
the midpt. of other in geometry.md (8) and use tri.
ineq.thru that midpt..Subdivide xy,ab into p,q
equal parts resp.Apply this bound to every pair of parts and
sum.The left side telescopes in both inds.,giving
F<=(q/p)d(x,y)^2+(p/q)d(a,b)^2.Taking infimum over pos.
int.p,q gives F<=2d(x,y)d(a,b).Meanwhile
EF(X,Y,a,b)>=2d(a,b)^2 by testing each var.
ineq.at opp.barycen..This proves desired bound.
Label slots at each vertex in any order by 0,1,2.Use three
copies called frames a in Z/3.Assign slot j color
a+j mod3.A color move follows spec.color to next
vertex,selecting unique offset assigning that color to arrival
slot.This is an
involution,incl.on fixed slot.Given unif.start on
framed verts.,every fixed color uses unif.base slot.
Thus for fixed word of len b_0 and list x copied
from base mean sq.displ. is <=b_0^2 E_1(x)
by Cauchy,since all moves preserve uniformity.
## 6.A return walk with single and paired excursions
### The first frame and core
Use aux. compl.bipartite graph with three labels on each
side.The left labels are A=0,B=1,S=2,last called marker.
Right labels are 0,1,2.The edge joining h to i has color
h+i mod 3.Lift framed graph of §5 to its prod. with
these labels by foll. same color on both graphs.Each move
is still involution.Every right vertex has one neighbor of each
left type.Regard right verts.as edges joining their A,B
neighbors.These form cubic bipartite multigraph,called core.
Each core edge also names its adjacent marker and one slot there.
Thus unif.core edge is unif.marker and unif.slot.
### The trace with unequal conductances
Each right vertex gives tri.on its three left neighbors.On the
two arms incid. to marker put conductance 1.On arm joining
the two hidden labels put conductance λ,where
r=.351497062;p_n=(1-r)r^(n-1);(n>=1);
λ=(3r)/((1-r)(2-r)).
The marker degree is 6.The walk proportional to conductance at a
hidden vertex has three marker arms and three core arms,so its first
hit of markers is almost surely fin..
Unfold cubic core into tree of formal paths.With A_tr
the adjacency matrix on this tree,inv.of
3(1+λ)I-λ A_tr has entry G_0 u^d at tree
dist.d,where
u=r/2;3(1+λ)u=λ(1+2u^2);
G_0=1/(3(1+λ)-3lambda u).
The equations check inv.at and off source.Its rows are
summable since 2u<1.Equivalently,geometric series for the
hidden trans. converges in row norm with survival factor
λ/(1+λ)<1.Multiplying that series by exit
prob. 1/(3(1+λ)) along spec.marker arm gives
precisely this inv..Unfolding pres. all trajectories incl.
repeated phys.verts.and parallel edges.
On departing marker choose incid. core edge unif.and then
one of its ends unif.The prob.of exiting at that formal
edge is G_0(1+u)=(1-r)/3.For partic.edge n>=1 turns
away it is G_0(1+u)^2u^(n-1)/2,by four endpt dists.
n-1,n,n,n+1.There are 2^(n+1) such edges.Thus pos.
return kernel on markers is
R_0=(1-h_0)I+h_0P;h_0=(2+r)/3.
Here P is sym.by reversal,with len law p_n.
Coincidences of actual markers do not remove any pos.-radius terms.
In phys.terms P chooses unif.slot of marker,giving
an init.core edge,then makes n turns in core and takes
the marker of last edge.Choose first end unif.and
continue at opp.ends on all later turns.At each turn either
of two other edges there is equiprobable.Keep entire path,
incl.choices among parallel edges.
### A second fin. frame
We require random colors on core edges with reversible transp. and
an exact joint law on pairs of short paths.Fix cyclic port orders at
all core verts..On fin. set of reduced words in three colors
of len <=48 use three stack involutions,fixing word
if push would exceed cutoff.Let G be fin. perm.
group generated by them.No nonempty reduced word thru len 48
is ident.,by applying it from empty word.Thus from any group
element,dist. reduced words of len <=24 lead to dist.
elements by right mult.,as is seen by reversing one of the
words and canceling common part.
At core vertex keep state consisting of group element b,
a table sigma:G->{1,-1},and offset mod3.
Assign port j new color a+sigma(b)j mod3.Crossing
an edge of new color i multiplies b on right by generator
i and keeps table.Set new offset to give arriving
port color i.Reversal restores state.Represent state on
an edge at its A end,transporting to its B end when needed.
An edge turn identifies two states at common end,hence is
bijective with its inv.given by reversing turn.
Condition unif.state at init.edge on spec.color
there.For any fixed group element and table this determines offset
uniquely.In tree of formal paths from that edge,rem.
two colors are assigned by indep.fair swaps at all dist.
turn verts.along any two prescr.paths of <=15 turns.
Indeed,fix poss. pair of colored paths.From start
A end,dist. tree verts.used correspond to dist.
reduced prefixes of len <=16,incl.init.edge
when proceeding from its B end.Their table ents are indep.
Thus every consistent choice of colors on two paths has fair
swap prob.,even if they meet again in actual graph.
This arg.uses probs.of spec.paths and hence
also applies to fixing colors and tracing phys.paths.
At marker choose unif.cyclic rotation assigning three new
colors to its three slots.Give slots indep.unif.edge
states cond.on these colors and indep.fair bits assigning
opp.signs to A,B in each slot.These data form extra
frame.They have fixed fin. multiplicity indep.of graph order.
On exc. carry active edge state thru all turns with
its sign bit unch..At arriving marker use unique rotation
giving arriving slot its term.color.Transport both inactive
slots by rel.cyclic offsets from active one,preserving
their bits and ranks in fixed orderings of edge states of req.
colors.All these orderings have equal lens.Reversing prescr.
phys.path restores init.frame.
Each labeled exc. now consists of start new color,n
succ.nonz. diffs. of new colors modulo three and sign
specifying first end.Subsequent signs alternate.This determines
the entire lifted path from any start marker with extra frame.
Following reversed seq.of colors and signs undoes it.Hence
each labeled exc. acts by perm..The unif.choices of
these data cond.on n project from every frame to orig.
len-n law of P.
A prescr.unif.len-n path also has useful descr.
in orig.first-frame colors.Choose unif.start right
label,choose first interm. left label unif.in A,B,
alternate those labels,and at each turn choose one of two other
right labels unif.Insert marker label at both ends.The
succ.label pairs give 2(n+1) orig.colors by addition.
The law of this color word is indep.of init.phys.
vertex and first frame.This proves fixed-word property used below,
incl.on prods. start from any extra frame.
### The directed len law
The geometric law p_n will be used for var.estimate.
For walk itself use foll. different law pi_n.With
beta=.0115453682,chi=.0719290303,rho=1-beta and exact rat.
e,z,h,b_*=h/rho^2 of geometry.md §7,put
nu=.997526798,
(a_1,...,a_9,a_{>=10})=(.999096882,.995524641,.993534889,.992364121,.991525887,.99086166,.990449044,.989340299,.989600309,.989785581),
w_n=2^(-58)ceil((2^58)/(2a_n-(rho+e)a_n^2/rho^2+(z/rho^2) a_nnu)).
Set kappa=1/sum_n p_nw_n,pi_n=kappa p_n w_n and
abar=sum_npi_n a_n.All weights are pos.rats..
The two sums reduce to nine terms and tail with p-mass r^9.
The registered calculation certify checks abar>nu,so
pi_n(2a_n-(rho+e)a_n^2/rho^2+(z/rho^2) a_nabar)>=kappa p_n
;(n>=1).(24a)
Write Pi for unif.sym.path law with lens pi_n.
Cond.on len it is identical to P.
### Orientation
Write w=i_0... i_n for string of new colors.For n<=15
put V=(0,50,79),and compute
z_j=(-1)^(j-1)(V_{i_j}-V_{i_(j-1)}) for 1<= j<= n.
Use sign of their sum.At zero use central term in odd
len and sum of central pair in even len.These tie tests
cannot vanish since values are dist. and have no nonconstant
three-term arithmetic progression.Negate result when smaller
of w and its rev.in lex. order is in 283-string
list in certify (codes: three times sentinel-prefixed bit string plus start color,stored as byte-plane int16 diffs. and cumulatively summed;unpacking as in geometry.md §7).Call new sign omega(w).
It satis.omega(rev w)=(-1)^n omega(w),since the
indiv. terms transform by this rule in rev.order.
Define directed kernel T by same color and len law
as Pi.For n<=15 take omega(w) as first
sign.For n>15 use indep.fair first sign.Reversing a
short path with first sign omega(w) gives first sign
(-1)^(n-1)omega(w),opp.of prescr.one on rev..
Thus T is doubly stoch. and its sym.part is exact
the lifted sym.exc.,projecting to Pi.This uses the
perms. above and reversal invariance of color and len
law.Its incom. and outg.arms at fixed framed marker on
short phys.paths have dens. zero and two in some order,
with dens. one on long paths in both arms.
Fix eligible phys.list x^0 as in §5.We will use any
list y on markers with extra frames at root mean square dist.
o(1) from copied x^0,always measured in orig.
units after var.normalization.In partic.E_T(y)=o(1).
on copies its energy equals sym.energy,and
cond.on n sym.path is mixture of orig.
color words of len 2(n+1),indep.of init.
phys.framed vertex.Each has energy <=4(n+1)^2 E_1(x^0)
by §5,with fin. mean bound under both p and pi.
The same smallness transfers to y by tri.ineq.
### Var.on markers
Let T_j be T cond.on len j.For list y
as above take x_i to be its barycen. over extra frames at
marker i.Measure sq.dists.in units of 4gamma/L
except where orig.units are spec..Using rows of P
with lens p_n,set
b_i=bar_{P_i}x;m_i=[x_i,b_i]_{1/2},
;q=E_i v(P_i x).
We claim
q>= g-o(1);
g=(9lambda)/(h_0(1+2lambda))
=(81r)/((1+r)(2+r)^2).(24)
By (19),E_P(m)<= q.With n_0 markers extend m to a
list v on all left verts..We can make sum of conductance
times sq.len over unordered arms at most
3n_0 E_{R_0}(m)=3n_0 h_0 E_P(m).
Delete hidden verts.one at time.For incid. conductances
c_i to other verts.of sum c>0,add c_i c_j/c to each
pair i!= j once.Keep orig.degrees by filling diag.holds.
This gives walk skipping deleted vertex by geometric series
of holds there.All deletions are poss. because markers are reached
almost surely.At end degrees are 6 and kernel is R_0.
Restore verts.in rev.order at neighbor barycenters of weights
c_i/c.By avg. var.ineq.over test point with
that same law,cost of restored arms is at most
sum_i,j c_i c_j d^2(v_i,v_j)/(2c),exact cost being removed.
Let A_1,A_2 be mean sq.lens on marker arms and core
arms resp.There are 3n_0 triangles,whence
2A_1+λ A_2<= h_0 q .
Project v to z by barycenters over three first frames and
three left labels at each phys.vertex.A prescr.phys.
nonreversing two-step path bijects its nine init.and nine term.
copies.The colors are determined by start offset and recovered
in rev.from term.offset.For fixed offset three left
labels produce all three unordered types of tri.arms once each,
since change in label is fixed nonz. incr..By coupled
dist.bound of §5,projected len is bdd. by sum of
the three cond.mean lens divided by three.Take root mean
squares over unif.phys.paths.Each oriented arm is equally likely
before conditioning on type,since each copy has six equiprobable
nonreversing paths.The root mean square tri.ineq.and Cauchy
on two marker types give
3 sqrt(E_2(z))<=2 sqrt(A_1)+sqrt(A_2).
For eligibility revert to orig.units.Then x is within o(1)
in root mean square of copied x^0 by coupled barycen. bound.
The fixed-word estimate gives E_P(x)=o(1) since p has fin.
second moment.Thus q=o(1),and m has same closeness by
the row var.ineq.Both A_1,A_2 tend to zero.From either
hidden left label choose fixed nonreversing two-color route to S.
Its mean cost over unif.phys.framed verts.tends to zero
because it accounts for fixed pos.fraction of marker arms.
It ends unif.at markers.Compare there to copies of
x^0 and return on those copies at cost <=4E_1(x^0).
This proves same closeness for v,hence for z,which is
eligible.Returning to units of (24),§5 gives E_2(z)>=1-o(1).
Now 9-o(1)<=(2+1/λ)(2A_1+λ A_2),proving (24).
### The two directed arms
At fixed init.marker use uncolored paths as words with sym.law Pi,hence len law pi_n.For fixed word frame transp. is bijective,so barycen. of its actual endpt entry over init.frames is corr.entry of x.The outg.and incom. arms have dens. 1+sigma,1-sigma on short words,with orient. sign sigma,and both have dens. one for lens above K=15.Use eight equiprobable copies of each long word with identical endpt ents.Indep.per slot take unif.four-subset of eight inds.,pos.there and neg.elsewhere,shared across long words in slot.This represents both arms exact on proj. for each assign..Signs balance per slot and len: each short color string has two equiprobable first ends of opp.signs,and long copies balance separ..Different slots decorrelate by indep.swaps and subsets.Long signs within slot have correlation one for equal inds.and -1/7 o/w (by symmetry and zero sum),zero against short signs.Merge long copies with identical slot,index and list of endpt ents over all frames to obtain fin. law: verts.and frames are fin. and all long words have same scale.
For slot color d and short lens n,m,sd gives tag-pair probs.and prob.-weighted sign correlations by overlap class.For 0<= k<= h'=min(n,m),mat counts incr. strings agreeing thru k,with multiplier 2^k/2^(n+m).Keep ord. counts and counts weighted by orient. prods. for pos.init.end.Enumerate prefixes thru max(k,tag width) per side with common first k bits;extensions factor (tally sums orientations).Use k=h' for full overlap.For opp.ends use k=0 negating weighted counts only.For divergence after k use twice table at k minus that at k+1 (emit),by indep.fair swaps after separation,next agreement prob.half and opp.end signs only for opp.ends.Sum over tags and average colors for correlation (minimum -2/3).
### Matched signs
Use a=1/3-beta and tables of geometry.md §7.For n,m<=7 (special pairs) put xi_nm=0,o/w xi_nm=chi.Put f=(chi-Delta^d_ij-xi_nm)/2 with d shared color at match,where Delta^d is geometry table of geometry.md §7 (thru seven,Delta_8=0);thus pairs touching len eight are non-special,xi=chi and f=0,and walk pair operator below is exact geometry P-xi G with same Delta^d.Here i,j denote arms out of slot: for incom. tag read last increments backwards and negate them (back).Thus f is sign-indep.and zero outside special pairs.Use foll. pair rule on indep.T excursions:
* On mismatch (different slots) keep them with weight one.
* On match keep them with weight 3(a-xi_nm-f+J_d),or with additional weight 3f rev.all signs on just one unif.chosen exc. (not color order).
Write d' for half new unnormalized energy on y.Intermediate framed marker is unif.by perms..Given lens match has prob. 1/3 by balance.Symmetrizing endpt dists.,ord. incom. and outg.dens. give factor 1-s_i s_j for frame signs s_i,s_j.Exchanging signs on one path interchanges its arm dens.,hence avg. which one gives 1+s_i s_j.These idents. use symmetry under swapping arms: split and J_d are unch. and depend only on colors and lens,fixed for given phys.arms in that frame.Thus d' is averaged half-energy of
(a-xi+J_d)G-(a-chi+Delta^d+J_d)T+g(H-R)
in geometry.md notation,i.e.P-xi G: two same-slot dens. are (a-xi-f+J_d)(1-s_i s_j) and f(1+s_i s_j).Indeed 0<= f<.1,|J_d|<.07 and a>.27 ensure nonnegativity;certify also checks a-f+J_d>0 on special pairs with n,m<=4 (pulse coeff.margin).Here f is scalar,not frame index.
### Applying cone ineq.at ten scales
At fixed marker write i for word,x_i for its projected
endpt and y_fi for endpt in frame f.Write a_i
for scale of its len.Use barycen. o of x_i
with weights a_i/abar rel.to Pi.In tangent cone
at o put
Z_i=log_o x_i;X_i=(a_i/rho)Z_i;Y_fi=log_o y_fi.
First variation at o centers X_i at tip under Pi.
Frame transp. and var.ineq.at x_i give
E_f K(Z_i,Y_fi)>=\|Z_i\|^2 by contr. of logarithms.
Use geometry.md (12) with its split kernel P.By contr. and row sum rho,rho y_I-y_P is bdd. above by half energy in orig.space.Averaged,this half energy is d'+Ec_{xi G}(y),latter using dens. xi_nm on same-slot pairs.
After subst.,source prod. x_B in (12) uses cond.dens.
a_i a_j(z+hsigma_ij+F(i,j))/rho^2 on indep.words in common
unif.slot,where sigma_ij is frame-averaged sign prod. and F is overlap correction of geometry.md §7.
On expanding cone prods.,norm term for word i is (z/rho^2)a_iabar,since both T_0 and F annihilate fns.of len within slot.
All pair coeffs.are pos.,so contr. bounds subtracted sq.dists.by those on x.Averaging over init.markers and applying (24a) (as cost to o under trace law dominates its minimum there),
Ec_P(y)=d'+Ec_{xi G}(y)>=kappa q-Lc,(25)
Lc=1/2E_{Pi,Pi;same slot}
[a_i a_j(z+hsigma_ij+F(i,j))/(rho^2)d^2(x_i,x_j)].
### Paying projected and split terms with single excursions
For indep.core paths from common unif.edge fix lens n,m and let h'=min(n,m).The table gives cond.probs.and reduced turn count J from one term.edge to other:
| Departure and overlap | Prob. | J |
|---|---:|---:|
| Opp.ends | 1/2 | n+m |
| Same end,entire shorter path shared | 2^{-1-h'} | | n-m| |
| Same end,divergence after k<h' turns | 2^(-2-k) | n+m-1-2k |
The init.ends agree with prob.half,as do succ.common turns.Reversing first path and erasing common seg.reduces two turns thru divergence vertex to one.Given class (incl.k) and (n,m),surv. path is unif.among formal paths of radius J: each such path has equal compl. counts in rev.(split at edge for opp.ends;restore unique third incid. edge and nonbacktracking prefix at divergence;restore shared prefix for full overlap),retaining multips. on unfolded tree.
The same reduction gives exact full-frame ident. for Ec_{xi G}(y).Given lens and class,first phys.endpt is unif.by compl. counts.Even given phys.paths,its extra frame is unif.by bijective transp. from common slot.Reversing first arm and appending second cancels common turns and merges divergence turns,transporting inactive slots by rel.cyclic offsets.Thus second framed endpt is transp. of first along reduced path;for J=0 full framed marker is restored.Since sym.part of T_j is this lifted unif.len-j exc. for j>=1,
2Ec_{xi G}(y)=sum_{j>=1}E[xi_nm{1}_{J=j}]E_{T_j}(y).
Let sigma and F denote class sign correlation and overlap correction (zero if either path is long,since avg. virtual copies gives zero).Draw n,m~pi indep.and class by table.For j>=1 set
R_j=E[{1}_{J=j}(xi_nm+a_n a_m(z+hsigma+F)/(rho^2))]>=0.
Let C_j(x) be mean sq.dist.on markers betw. unif.core edge and end of unif.j-turn path.Then 2Lc=sum_{j>=1}E[{1}_{J=j}a_n a_m(z+hsigma+F)/rho^2]C_j(x) and E_{T_j}(y)>= C_j(x) (by symmetrization,bijective frame transp.,barycen. bound of §5 and Cauchy),so 2Ec_{xi G}(y)+2Lc<=sum_{j>=1}R_j E_{T_j}(y).
### One block of directed walk
Let xibar=Exi_nm.In pair rule discard exact special matches reducing to empty word by rules below.They act by ident..Write Omega for discarded mass.Take
t=(1-beta-xibar-Omega+sum_{j>=1}R_j)^(-1).
Mix rem. pairs scaled by t with single excursions of T_j of weights tR_j.This normalizes since before deletion mean match multiplier given lens and either color string is 3(a-xi) (J_d averages to zero over other tag) and mismatch prob. 2/3.
By (24)–(25) energy on y is at least
t[2d'+sum_{j>=1}R_j E_{T_j}(y)]
>= 2t(Ec_P(y)+Lc)>= 2tkappa q>= 2G-o(1);G=tkappa g.(26)
We will use one adjustment of matched pairs to reduce the
descr.cost while keeping this energy bound.
Represent each turn by its end sign and its magnitude,nonz.
incr. of new color modulo three.At match same marker
slot is used,active edge state and sign bit continue and the
other ranks and bits are carried by their rel.cyclic offsets.
Merge adjacent letters of equal sign by adding their magnitudes
modulo three and retaining that sign.Delete both if sum is
zero.This pres. action because turns at one end identify
the same state at that vertex.A zero sum returns to init.
edge with its orig.state.Each merge shortens word.Two
available merges are disjoint or overlap on same-sign triple,
where both choices reduce to same sum.Induction on len
proves uniqueness of final alternating word.The start color
and this word determine term.color by addition and suffice
for full perm.,incl.inactive ranks.The init.
and final rotations are determined by resp. active colors
and slots,and empty reduced word restores entire framed marker.
No independence of table on long runs is needed for this ident..
Compl.cancellation of matched special pair requires equal lens and exact inv.words.Thus colors must retrace in rev..By omega(rev w)=(-1)^nomega(w) this works exact with one exc.'s signs changed.Given start color i,lens n,n thru seven and match,each first incr. string p of len n has prob. 2^(-n) and retracing has further prob. 2^(-n) before weighting.Write d for middle color (i plus sum of increments modulo three) and q for outward tag,identical on both arms.Incl.match prob. 1/3 and multiplier 3f,discarded mass cond.on i is
D_i=sum_{n=1}^7pi_n^2 sum_p 2^(-2n-1)(chi-Delta^d,d_{(n,q),(n,q)});Omega=1/3 sum_i D_i;c_i=Omega-D_i
(disc;here inds.show just len and tag).Both block marginals on colors are hence B_i=(1+t c_i)/3: before deletion avg. over other exc. pres. uniformity,and discarded pairs end where they start.
Reduce each rem. matched pair of total len thru 15 (special pairs have total thru 14).If first sign of reduction differs from omega of
its new color string,exchange all signs in both excursions.
This commutes with reduction,giving desired sign and leaving
the entire color seq.intact.All other blocks are unch..
For orig.color strings w,v of such matched pair consider
the companion (rev v,rev w) with any one-exc. sign change carried to its new pos..
Before adjustment its signed words are reversed ones with signs
exchanged.The preferred sign on reduced string satis.this
same rule.Hence decision to exchange is identical for companions.
On exchanged pairs new prod. acts by inv.of old
companion prod..The companion involution pres. weights since
the lens are transposed and outward tags swapped at same color.The sym.
part of block kernel is thus unch.,incl.for fixed
companions.Denote new directed kernel by D.It is
doubly stoch. and still satis.(26).
## 7.The arithmetic of run bound
Use “Powers and fin. rat.branches” and “Encoding prod.”
in proof.md,which derive (A1)–(A2) and (B1)–(B2) from §6 above.
This section bounds rate in (B2).Here P_i denotes run law
at color i in (B2),and Y,M are word weights of (B1).
### Len before reduction
Before deletion,three times each row of Y,M in proof.md has orig.len generating fn.,resp.,
y(v)=sum_npi_n v^n;m(v)=t(sum_n,m(a-xi_nm)pi_npi_m v^(n+m)+sum_j R_j v^j).(B3)
Added J_d has zero cond.mean as above.Thus m(1)=1-2t/3+tOmega.
### Outward bounds
certify computes pi_n,kappa,abar,xibar,Omega,D_i exact rats.from §6/geometry.md §7 decimals (w_n ceiling formula),checks abar-nu>2*10^(-9) exact Fractions (margin 2.7513*10^(-9)).The class quantities sigma_nm,j and F corrections for n,m<=15 are computed from orient. sign table (checked against reversal) and F table;R_j,sum_jR_j are summed in float (fsum for sum) over n,m<=60 with explicit tail bound from pi_{>60} and multiplier bound chi+3b_*,then padded outward to intvls. R_j^+- and t_+- by reciprocals,giving B_i,W_i intvls. and G>t_-kappa g>3.877119;intvl.widths R_j<=2.3*10^(-15),t<=2.1*10^(-12) lie inside padded intvls. (G_lo slack over 3.877119 is >6.6*10^(-5)).Component masses at intvl.midpts.,rel.coeff.intvl.delta<4.3*10^(-9) (proof.md;mass round. in L1);truncations drop nonneg.terms,so lower masses stay lower,excess/drift use stated endpts.Excess e_i(q):proof.md.
### Lower masses by grade
Put A_i=1-B_i (lower endpt),writing A for this diag.color multiplier (left on init.,right on term.colors).Use (B1) of proof.md to compute lower masses of
F=R^{(0)}=M A+2tY/3+M*F;
Z=3/2 A F+tR^{(1)}=3/2 A(M A+2tY/3)+tY A+(3/2 A M+tY)*F.
Y/singles retain lens<=15;matched M input totals<=15 (also non-special 16..19 with arms<=15,adj. lens<=15,not reoriented by D:only the channel whose actual first sign is the prescribed one),weights summed by adj. word;pulse only variant-zero matched n,m<=4;sign-flip variants summed into same mass,so ret. laws use prescr.first sign per color string.Component grade=len after adjustment (pos.ret.);prod. grades add even when output shortens.Write F_n for grade-n part under these truncations,built from first two terms of F at grade n and sum_{k=1}^(n-1)M_k*F_(n-k).Compute thru grade E=20 (at 19 retain reduced lens <=16,17 for terms with k<=7;at 20 <=13,<=16 for k<=7).First components are unique,so induction gives lower bounds.Pruning offset 43 entropy/42 geometry: ents below 2^(-offset) dropped;pool/Z prods. (nb,tL) skip a prefix row with coeff.*largest suffix ent below T(tL): entropy 2*10^(-15) (5<=tL<=17) else 10^(-14);geometry pool 10^(-12) (1<=tL<=15),10^(-14) (tL=16,17),else 10^(-13);geometry Z 10^(-14);dropping nonneg.terms only lowers masses.Accumulate F_1,...,F_20 in pool by reduced word (incl.init.color,sign if nonempty),pruning again at same threshold (2^(-42) for len 18);lower bounds F entrywise even across grades.Feed once to Z formula,direct terms separ.,keeping prods. with prefix+reduced suffix len<=19 (20 for result len<=17),one more for prefix<=8 (<=13 for result len<=17,<=12 for len 18) if reduced result fits;ret. words len<=19.Empty-suffix terms are factored by term.color of prefix word.Multiply Z by 2/(3W_i) (upper W_i,with rel. 10^(-14) downward pad,>4 roundings) to get phat_w<= P_i(w).The excess bound uses no grade pruning.
### Float round. (fw/nb/tk)
These stages use only +,x on nonneg.normal binary64 values (RN,u=2^(-53)).For computed x^ let x be the exact value of the same comput. (same float inputs,pruning,branches);each round. multiplies by a factor in [1-u,1+u];a sum keeps each summand's factors and adds one,a prod. adds one,so if every term carries <=D factors then x^ in x[1-e,1+e],e=1.01Du (Du<10^(-6));underflow adds <=2^(-1074) per op,<10^(-300) in total,inside abs.pads.Each nb call computes,per destination array (color,sign;boundary scalars separate),a bound on #additions into any one of its cells and pc=max of these (concatenation:1 per block;keyed merge:#keys,as key and cell fix x,y;unkeyed merge:min(2^(k+1),|A|);a<l:|A|+|B|;a>l:min(2^l,|A|);boundary scalar:|A|+2);summing pc over the calls writing one (g,L) array bounds the additions A_{g,L} into any cell,so D_g<=D_{g-1}+16+max_L A_{g,L} (16:input depth,prod.,initial terms,boundary feed).certify forms D_t=sum_g(16+max_L A_{g,L})+E+40+max_L A_{Z,L} (pool sums,Z initial terms,fsum,scale) and asserts e_t=1.01D_tu<10^(-9) (measured 1.1*10^(-10));for fw (pairs share arrays) D_f=sum of all pc+#calls+260 and e_f=1.01D_fu+10^(-14) is added to delta (10^(-14)>40u covers forming M(1-delta),Y(1-delta),(1+delta));OX sums use fsum times (1-e_o).fw pair coeffs.f=(chi-SW)/2,nh=3t_m(a-f)+3t_mJT are formed exactly in rationals from the certified decimal grids (SW 10^(-7),JT 10^(-8),chi) and rounded once (rel.<=3u,delta term 3*10^(-16)).Exact values are lower bounds (monotone nonneg.comput. on lower coeffs.,terms dropped),so phat'=(1-e_t)phat are valid lower masses;Z_i from u_w=max(phat_w,b_w)>=max(phat'_w,b_w) stays an upper Kraft normaliser for c_w<=K;replacing phat by phat' costs <=e_t sum phat max(0,-c_w)<=20e_t sum phat (c_w>=-(11L+f(L))/16>=-20,asserted;certify charges 20e_t sum phat),K d_i uses nq=1-he(1-e_t-10^(-14))+10^(-12),and pruned mass qt=(fsum(all)(1+10^(-15))-fsum(kept))cs is an upper bound charged above K. In wg the sequential sums sum phat and sum(phat_w-b_w) over a block of n words (each diff. one more round.) are multiplied by 1+2.3*10^(-16)n>=(1+u)^n,so they are upper bounds;bh sums use fsum inside the existing 10^(-12) pads;le() (path counts,dot sums of <=2*10^3 terms,depth<=180,rel.<3*10^(-13)) and ld() drift prods. lie inside the existing 10^(-12) relative/abs.pads of Z_i and h.
### Logarithms
Charges c_w=log_2(1/u_w)+v/16,v=phi-f(|w|) (K=580/16,proof.md): certify encloses log2 by frexp (m in [1/2,1),j=floor(1024m),u=1024m/j-1<2^(-9)) + Decimal 50-digit grid table log2(j/1024) + 3-term Taylor (u-u^2/2+u^3/3)/ln2,pad 10^(-11) (tail <=u^4/(4ln2)<6*10^(-12),float/table err.<10^(-12);no libm log/pow),2^(k/16) by four intvl.square roots with exact power-of-two scaling;upper endpts used for charges/log_2Z_i,lower for thresholds.Geometry margins (geometry.md §7):intvl.lower endpts from exact grids/decimals thru frames,pair dets.,dens./top/Haar solves (residual/inv.-norm bounds in certify),aggregates,Q_f,pole,minclass/R_mult;no common float allowance.certify prints one JSON line,verifies h_hi-1.3296e-6<gamma G_lo,G_lo>3.877119 exact Fraction,eps_h=gamma_1000 x measured magnitudes: every remaining wg accumulation has <1000 sequential roundings (block results into bh,jk,sq,dx <60 adds;jf,nq,ku,Z_i,h <20 ops);per-word prods./logs lie in jk*10^(-12),block sums carry rf or fsum (above).Split:the geometry phase reruns this pipeline (pool grades thru 19 only:still lower masses) but does Z formula and wg only for len 19 and the len-18 colors i with ze_i=0 (ze in certify) and asserts its per-color sums bh,jk,sq,dx (upper) and sum phat (lower),with margin gamma_1000 x magnitudes+10^(-11),and its e_t against decimals zc in certify;the entropy phase does len<=17 and len-18 colors with ze_i=1,adds zc and uses the larger e_t.

For bg (empty phat) and nonempty masses all reductions add nonnegative terms;pruning only lowers masses.
