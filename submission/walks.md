# From truth tables to graph comparison
Use as test spaces complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1.The midpoint inequalities in that file apply,and every finite admissible wire table has isometric realization after quotienting distance zero.Write E_K(x)=E d(x_i,x_j)^2 for uniform initial vertex i followed by step of symmetric stochastic matrix K,and V(x) for average with independent uniform vertices.A comparison gamma means V<=gamma E_K for all placements in every test space.Degree d_* means symmetric integer arc counts of constant row sum d_*,normalized by d_*.An undirected edge contributes two opposite arcs,and hold one.Keep multiplicities.
Claim.For c=35183368/100000000 there are fixed integers k,t,b for test below with following implication.Suppose that at arbitrarily large N a circuit of size s<= cN sqrt(log_2 N) has restriction to this test on data of proof.md.Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison Gamma.
## 1.Input layout and one topology for all controls
Fix k>= 9,0<epsilon<1,and positive integer t sufficiently large for (11) of geometry.md §5.3.Put D=2^kt,choose fixed large multiple b of t,b>=3,and write R_b=b/t.We order these choices precisely in §5.
Let M_data be data length after universal program field.Reject immediately if it is below four.
Put h=ceil( log_2 M_data) and
m=floor(
(M_data-kh)/(kb+D)) .
Reject if m<2.Read k banks of m
blocks of b bits each,m truth tables A_i of D bits each,
and k unsigned h-bit shifts s_j,ignoring possible trailing bits.
Use zero-based indices and big-endian integers,and list each truth table in
lexicographic order on kt bits.Reject shifts outside [0,m).
For each row 0<= i<m and 0<= a<R_b,concatenate a-th
successive t-bit chunks of block (i+s_j) mod m from banks
1<= j<= k,in bank order.Accept exactly if all corresponding
entries in their respective tables A_i are one.The program ignores the
witness.All widths other than h,m are fixed.Simple scans and counters,
even repeated per query,take O((M_data+2)^4) transitions eventually
with constants depending on fixed program.At actual lengths N,
m~ N/(kb+D);
L=log_2 m=log_2 N+O(1).
After fixing program and unused bits,normalize and trim circuit,
retaining g<= s+1 gates.All remaining bits are essential.A control
table bit can be selected on every chunk of its row by repeating its address,
with other rows' tables constantly one.Every bank bit can be tested using
a table accepting only zero address in its own row at zero shifts,setting other tables constantly one and starting
at all-zero banks.Changing shift bit from zero either gives invalid code
or brings different block to selected row,distinguishable by that same
table and appropriate nonzero block.After removal of nonancestors all remaining inputs therefore have uses,and output is gate for large lengths.
Regard each gate as three-index array over F_2 indicating its truth relation.Use unary output pin for acceptance,separate unary pins for all table and shift bits,and one equality at leaf for each bank bit with its own exterior argument.A signal with a>=1 uses including output test is copied by binary tree with a-1 trivalent equality vertices.Repeated gate pins are separate uses.If n_0=km b+mD+kh input bits remain,connected graph has exactly
g+n_0+1+(2g+1-g-n_0)=2g+2
vertices.Every vertex has degree one or three.For fixed bank bits circuit has unique consistent Boolean evaluation before output test.The topology stays fixed as controls vary.For each valid shift tuple and each choice of nonzero tables array on exterior bits is tensor product over rows of R_b copies of A_i on corresponding aligned blocks.Indeed checks are combined by Boolean AND,each block occurs in one row and chunks are disjoint.This array is nonzero since one can choose accepted address in each row.
### The price of trivalent vertex
A three-party binary diagonal means sum of two rank-one arrays with all indices equal.Consider trivalent equality or truth relation of any binary gate,with two inputs and one output.For every positive integer r,its r-fold product is ordinary sum of <=(r+1)^2 restrictions of diagonal of size 2^r.
Here letters for truth-table coefficients and polynomial indeterminates are local.Work over F_2.Write truth table as f(x,y)=a+bx+cy+dxy.The gate array on output leg is e_0+f(x,y)(e_0+e_1).If d=1,write f=(x+c)(y+b)+a+bc.This gives sum of two simple tensors.If d=0 and bc=0,same rank bound follows from dependence on at most one variable.If d=0 and bc=1,array is local image of
W=e_1e_0e_0+e_0e_1e_0+e_0e_0e_1 ,
where juxtaposition here denotes tensor product.Indeed send ordered basis e_0,e_1 to vectors (1,1),(0,1) on each input and to e_0+e_1,e_0+a(e_0+e_1),in that order,on output.The resulting output vector at x,y is e_0+(a+x+y)(e_0+e_1).W is coefficient of t in
(e_0+t e_1)^otimes3+e_0^otimes3,
whose constant term vanishes.In r-fold product extract coefficient of t^r.Expand 2^r words of simple tensors and take three local coefficients of degrees i,j,k with i+j+k=r.For fixed i,j,k sum over words is restriction of single size-2^r diagonal,and there are <=(r+1)^2 degree triples.There is no evaluation at field element or extension of coefficient field.
Now choose integer l tending to infinity,n=(2l)^l,and use l-digit vectors in {0,...,l-1}^l,represented in base 2l.Some class with fixed sum of squared digits has size >=l^l/(l^3+1).Call its set of integers S.It has no nonconstant three-term progression,because addition of two such vectors and doubling have no carries,and midpoint of two distinct points on same Euclidean sphere has smaller norm.In particular log |S|=(1-o(1)) log n.
On three sides of triangle use labels i,j,k in [0,3n).Keep pairs with j-i in  S,k-j in  S,k-i in  2S,respectively.The two consecutive differences are equal and each pair determines whole triple.There are >=n|S| triples by choosing 0<= i<n and that common difference.Select any 2^r of triples for
r=floor( log(n|S|));b'=ceil( log(3n)) .
Use same triple order at all sites,suppressing other pairs and unused codes.This is exact diagonal with one b'-bit wire per side,with b'/r->1/2.
## 2.Balancing and graph on edge sites
Just before every bank leaf subdivide old incident edge once.For given
block link its b new vertices by trivalent tree having these vertices as
its leaves and b-2 fresh internal vertices.Such tree exists by growing
one edge via successive leaf splits.The new tree edges are fixed to zero
at both ends,and subdivisions carry old bit along their original
edge.Thus every vertex still has degree one or three.This adds fewer than
2N vertices and keeps all original bank leaves.The new local arrays are
product pins or equality with single pin and satisfy same trivalent
diagonal bound as ordinary gates.Write V_0<=2g+2+2N for resulting number of vertices.
Fix any integer A>=65536.Partition spanning tree of this graph into connected pieces of sizes from A to 4A,possible for large lengths.From bottom combine vertex with remaining subtrees of size less than A at its children.Cut piece when this reaches A.Its size is <=3A.Attach possible final remainder to neighboring piece.Subdivide one tree edge within each piece by 32 new vertices.Each has spare slot.Use distinct slots within each piece for edges of balancing multigraph of maximum degree 32 on pieces.At every still unused slot of new subdivision attach new pendant vertex.Each new balancing edge or pendant edge is fixed to zero at both ends.Subdivision always transmits its original bit by equality,so exterior array is unchanged.The resulting graph has <=(1+64/A)V_0 vertices,all of degree one or three.Its edge count M therefore satisfies
M<=3/2(1+64/A)(2g+2+2N). (12)
Here M denotes number of edge sites,distinct from data length M_data.
Here is balancing graph proof on D_0 pieces.Take 16 independent uniform permutations,retaining each directed image as undirected edge and discarding loops.For fixed set of j<= D_0/2 pieces probability prescribed u of 16j outgoing slots stay in set is <=(j/D_0)^u by sampling without replacement. <=2^{16j H_2(1/20)} lists of <=16j/20 exceptions are possible,where H_2(p)=-p log_2p-(1-p) log_2(1-p).Indeed each such list has probability at least reciprocal under independent trials of parameter 1/20.Union over all lists and sets gives probability of fewer than 16j/20 crossing edges for some such set of size j at most
[(eD_0/j)2^{16H_2(1/20)}(j/D_0)^{304/20}]^j<=2^(-8j).
Here \binom{D_0}j<=(eD_0/j)^j follows by comparing j-th term of (1+j/D_0)^{D_0} to e^j.The bracket is maximized at D_0/j=2,where e<3 and 6^2020^3202^160<19^3042^304 suffice.The probability sum is less than one.
For nonnegative f supported on at most half pieces integrate boundaries of superlevel sets of f^2.With sum over unordered edges this gives
4/5 sum_i f_i^2<=sum_ij|f_i^2-f_j^2|
<=sqrt(64 sum_i f_i^2 sum_ij(f_i-f_j)^2).
Apply resulting bound to positive and negative parts about median.Their two edge energies sum to at most original one.Since mean minimizes squared deviations,total squared deviation from mean is <=100 times edge sum.
For subdivided graph including balancing edges but before pendants let J be sum of squared differences of real function over its edges.Put D_1=4A+32.The sum of squared differences to chosen representative of one's own piece is <=D_1^2J,by internal paths and Cauchy.The sum of squared differences between representatives over balancing edges is <=3(D_1^2+1)J,going through two slot vertices.Indeed there are <=32<= D_1 such paths per piece,of length <=D_1,and each slot is used at most once.Comparing all vertices with mean of representatives,total squared deviation from vertex mean is thus <=C_0 J with
C_0=2D_1^2+600D_1(D_1^2+1).
Restoring pendants,deviation sum about this same mean is <=(3C_0+2)J',where J' now includes their edges.Each pendant costs at most twice its edge difference squared plus twice adjacent vertex's deviation squared,with at most one pendant per vertex.
Put one site at each edge of resulting graph.The two endpoint incidences of site are its two slots.The slots at any trivalent vertex form triple with fixed cyclic order,and each leaf slot is singleton.The symmetric degree-four walk H selects one of two slots uniformly and turns to next slot in either cyclic direction with equal probabilities,moving to its site.Singleton turns stay put.Each original bank leaf has its own site,since in connected graph on more than two vertices no edge joins two leaves.Its singleton slot is available for later use.
For real function f on edge sites let U be sum of squared differences along all triangle sides,so U=2M E_H(f).At each endpoint vertex v let h_v be mean of its incident values.The sum of squared deviations over incidences from these means equals U/3 by three-point variance identity.Consequently sum J' for h on edges is <=2U/3 by going through each edge site's own value.Decomposing deviations around incidence means,and applying preceding bound on h with each vertex counted at most three times,gives
2M Var(f)<= U/3+3(3C_0+2)J',
;Var(f)<= C_* E_H(f);
C_*=1/3+2(3C_0+2).
## 3.From array prices to barycentric estimate
For placement in test space write P for its tensor price and E=E_H.Place each trivalent array at three sites of its incident edges,one leg at each site.Taking their tensor product,applying unary tests and contracting two endpoint legs locally at each internal edge site gives exterior truth array.Thus cost of latter is at most sum of trivalent prices.By §1,each is at most half sum of its triangle side lengths.Indeed take r copies as there,bound price of each summand by b' times perimeter for side bit width b',add 2 log_2(r+1) by geometry.md (10),divide by r,and let b'/r->1/2 with placement fixed.Equality times pin and product pins have rank at most two and obey same bound.The leaf equality just exposes its bit at its edge site.Since there are <=2M triangle sides and their squared lengths sum to 2ME,Cauchy bounds total by Msqrt E.
Place each block at edge site of its first original leaf.For each bit transport its exterior leg to chosen site of its own block.
The aggregate movement costs at most
B_b sqrt(NM)sqrt E (13)
for fixed constant B_b.In detail,use paths in auxiliary tree
including edges up to bank leaves.Every original edge of this tree
with leaf connections is subdivided <=32 times by balancing.There are
fewer than 3b such edges per block before balancing,hence any one
movement takes <=99b triangle sides.Subtrees for different
blocks are disjoint,and individual side occurrence is used by at most
b paths in its block.The sum of squared movements is at most
99b^2(2ME) by Cauchy on each path,so B_b=15b suffices by Cauchy
on <=N movements.One binary wire per moved leg realizes this
transport.The price of resulting grouped truth array is now at most
(M+B_b sqrt(NM))sqrt E.
For any fixed placement and any valid shifts,choose in each row array
attaining maximum in R_t(P,x) of geometry.md §5.2 on aligned block
sites x.These choices just specify ordinary control pins.Additivity
and geometry.md (11) bound total price below by
b(1-epsilon) sum_i J_Y(x^{(i)}) for these tuples.Average over independent
uniform shifts in k banks.In any one row k sites are then
independent and each is uniform among m representative sites of its
bank.Denote them by X_1,...,X_k.We have proved
mb(1-epsilon)E J_Y(X_1,...,X_k)
<= (M+B_b sqrt(NM))sqrt E . (14)
This comparison uses price system for this placement.The circuit and
walk H are independent of those choices.
For finite probability distribution on test space its barycenter z minimizes expected squared distance.Indeed (8) of geometry.md makes every minimizing sequence Cauchy and completeness gives limit.For any w,apply (9) of that file to fraction theta>0 of segment from z to w.Since objective there is no smaller than at z,division by theta and passage to zero give
E d(w,X)^2 >= d(w,z)^2+E d(z,X)^2 .
Let z_0 be barycenter of uniform point U of all M sites,
v=E d(U,z_0)^2,and
Delta=sqrt(C_* M/m)sqrt E.The scalar variance estimate gives
for every z in  Y
E d(z,X_i)>= sqrt v-2Delta;
(E d(z_0,X_i)^2)^{1/2}<= sqrt v+Delta . (15)
Indeed d(z,U) has standard deviation <=sqrt(C_* E),so
its mean is at least its root mean square minus sqrt(C_* E),hence
>=(sqrt v-Delta) by minimality of z_0.Restriction to
any representative bank costs <=Delta in mean by Cauchy
or,for z=z_0,in root mean square relative to full mean,by
the mean-square triangle inequality.
The infimum defining J_Y can depend on entire sample.To control
its expectation,start y_0=z_0,and move from y_(i-1) toward X_i
by smaller of fixed step u>0 and D_i=d(y_(i-1),X_i),obtaining
y_i.For any point z,writing a_i=d(z,X_i),we have
2u(D_i-a_i)
<= d(y_(i-1),z)^2-d(y_i,z)^2+u^2 . (16)
For D_i>= u,geometry.md (9) bounds right side below by
(u/D_i)(d(y_(i-1),z)^2-a_i^2+D_i^2),enough by
d(y_(i-1),z)>=|D_i-a_i|.For D_i<u,y_i=X_i and
the same triangle bound leaves slack at least
(u-D_i)^2+2(u-D_i)a_i.
Sum (16) and let z approach minimizing position for this sample.
By averaging triangle inequalities,
d(y_0,z)<= (2/k) sum_i d(z_0,X_i)+o(1),
since z_0 is possible sample center.Take expectations after this
limit.The expected squared bound is <=4(sqrt v+Delta)^2
by (15).Also E D_i>=sqrt v-2Delta,since current
X_i is independent of previous moves.Dividing by 2uk gives
1/kE J_Y(X_1,...,X_k)
>= sqrt v-2Delta-(2(sqrt v+Delta)^2)/(ku)-u/2.
Set u=2(sqrt v+Delta)/sqrt k,omitting trivial case of zero
numerator.With (14) we obtain
sqrt v
<=
\frac1{1-2/sqrt k}
((M+B_b sqrt(NM))/(mkb(1-epsilon))
+(2+2/sqrt k) sqrt(C_* M/m))sqrt E
=: a_Hsqrt E . (17)
All constants here are fixed by single graph.No lower bound on the
efficiency of shift algorithm or on minimality of its circuit was used.
Along any unbounded sequence s<= cN sqrt(log_2 N),(12) gives
M/m=O(sqrt L) and M/N<= [3c(1+64/A)+o(1)]sqrt L.
Consequently
a_H<=
[\frac{3c(1+64/A)(1+D/(kb))}
{(1-epsilon)(1-2/sqrt k)}+o(1)]sqrt L . (18)
In particular added block tree,its transport correction,and the
scalar variance term affect no leading coefficient.
To use (17),we first derive upper energy estimate for walks described by
a short random choice of branch,assuming there is no comparison family.
We then construct walk whose energy lower bound from (17) exceeds this
estimate.
## 4.A smoothing estimate and consequence of having no comparison family
We call graphs as in claim,with one common bound,a comparison family.We show that in their absence some placements have small energy for walks with short descriptions.In §4 use L=log_2 M with M order of kernel under consideration.The constants are fixed before letting M tend to infinity.For probability laws write v for mean squared distance to their barycenter.For lists on same uniform vertex set put \|x-y\|_2^2=E_i d(x_i,y_i)^2.
### Smoothing
For any symmetric walk U,let x^0=x and x_i^(g+1)=bar_{j~ U_i}x_j^g.Define
q_g=E_{i,j~ U_i}d(x_i^(g+1),x_j^g)^2;
m_g=[x^g,x^(g+1)]_{1/2}
using coordinatewise midpoints.We use three elementary properties.

1. q_g is nonincreasing,by testing at x_i^(g-1) and reversing step for g>=1.The variance inequality of §3 even gives \|x^(g+1)-x^(g-1)\|_2^2<= q_(g-1)-q_g.Also q_0+\|x^1-x\|_2^2<= E_U(x).
2.If U_ii>= u>=0 for all i,then
E_U(m_g)+u\|x^(g+1)-x^g\|_2^2<= q_g . (19)
Apply joint midpoint bound of geometry.md (4) with second segment reversed.On squaring and averaging over nondiagonal entries,two cross terms have same mean by symmetry.The diagonal terms on right give extra term displayed.
3.For endpoint X_l of stationary U-walk,write U_i^l x for law of x_{X_l} given start i.Test at point determined by i and apply variance inequality backward to last step and then to successive lists of barycenters.Stationarity subtracts q_g in mean at each replacement.With conditional barycenter or starting position as test point this gives,respectively,
E_i v(U_i^l x)>=sum_{g<l}q_g;
E_{U^l}(x)>=\|x^l-x\|_2^2+sum_{g<l}q_g . (20)
If U has comparison gamma,then for s>=1 and 0<theta<1
U_*=(1-theta)U^s+
(theta)/(s+1) sum_{j=0}^s U^j
has comparison <=(8/theta+gamma/[s(1-theta)]).Indeed some g<s satisfies
(theta/2)\|x-m_g\|_2^2+s(1-theta)q_g<= E_{U_*}(x)
by averaging with (20),midpoint convexity of squared distance and 1/(2s)<=1/(s+1).Compare independent points through m_g using (19) to get sqrt(V(x))<=2\|x-m_g\|_2+sqrt(gamma q_g).Apply Cauchy.
### A bound in terms of branch probabilities
Consider sequence of rational symmetric stochastic kernels P of orders M->inf,with
P=sum_{v in Ac}p_v P_v;
p_v>0;sum_v p_v=1;a=sum_v p_v log_2(k_v/p_v)>0 .
The alphabet Ac is finite.Each branch P_v is doubly stochastic with <=k_v possible destinations in each row.Transposition permutes branches preserving p_v,k_v.The alphabet,probabilities and bounds are fixed along sequence.In absence of comparison family we can choose placement of M sites in test space with
L E_P(x)<= (4a+o(1))v(x);v(x)>0. (21)
If spaces had no distinct points comparison family would be immediate using cycles padded with holds.
To prove (21),a failure on unbounded subsequence would give v<= A L E_P on all placements there,with fixed 4Aa<1.We use one sufficiently large member to construct comparison family.The kernel of each stage of construction,except singleton start,will have form
U=(1-xi)P_copies+xi J .
Here vertex set is partitioned into copies of M sites of P,and J is involution on all sites,allowing fixed points.The branches have probabilities (1-xi)p_v,xi,row bounds k_v,1,and mean cost a_xi=(1-xi)a+H_2(xi).For initial singleton take every branch to be identity.Choose rational 0<xi<1 small enough,p>0 and small zeta,theta>0,with theta<1,so that
(4A)/(1-xi)<p(1-theta)^2;
p(a_xi+zeta)<1. (22)
This is possible by 4Aa<1 and continuity.
Suppose old U has comparison gamma.Form U_* above with s=floor( pL).For each length j<= s choose branches independently,with cost Z=log_2(k/r) for symbol of probability r and row bound k.The sum of these costs exceeds s(a_xi+zeta) with probability <=epsilon_s=e^{-c_1s} for some fixed c_1>0.Indeed Z>=0,and for small lambda>0 one has ln E e^{lambda Z}<lambda(a_xi+zeta) by derivative at zero.Apply exponential moment bound to s-term sum.Each retained word has support bound product of k's,<=2^{s(a_xi+zeta)} times its probability.Even taking union over lengths,each row has <=(s+1)2^{s(a_xi+zeta)} retained destinations.Truncation is symmetric by reversal with symbol transposition.
Conditional on any branch word uniform start remains uniform at every time.The mean energy of one step of that word is <=E_U/r_* for smallest branch probability r_*>0.Cauchy on paths bounds discarded contribution to E_{U_*} by w E_U,w=s^2epsilon_s/r_*.Transfer discarded mass to diagonals,giving U_*'.Then (U_*'+wU)/(1+w) has energy >=E_{U_*}/(1+w).Its row support including diagonal is <=theta M for large M by (22) and fixed support bound on U.Multiply by (1-theta)M,round each entry up and fill diagonal to row sum M.This is symmetric.Divide by M to obtain U' with comparison
beta=(1+w)/(1-theta)
(8/theta+(gamma)/(s(1-theta))).
Now give every old vertex new copy of P.Use all M sites of each copy to realize integer entries of corresponding row of MU',matching opposite off-diagonal units and leaving diagonal units fixed.This is involution J for new U.Denote mean internal energy by I_0 and matching energy by J_0.Project every copy to its barycenter.The mean squared movement is <=AL I_0,and both ends of matching are uniform on all sites.Thus projected step,with kernel U',has root energy <=(2 sqrt(AL I_0)+sqrt(J_0)).Comparing independent points via copy centers,new independent-pair root energy is at most
2(1+sqrtbeta) sqrt(AL I_0)+sqrt(beta J_0).
The new step energy is (1-xi)I_0+xi J_0,so Cauchy yields comparison
F(gamma)=(4AL(1+sqrtbeta)^2)/(1-xi)
+(beta)/(xi).
At fixed M its limiting ratio to gamma as gamma->inf is
(1+w)/(s(1-theta)^2)
((4AL)/(1-xi)+\frac1{xi}).
This is strictly below one for sufficiently large member of subsequence by (22).Freeze that member and choose finite gamma_0>=1 with F(gamma_0)<=gamma_0.Iteration yields orders M^j and comparison gamma_0.Clearing rational denominators of P and xi gives one fixed finite regular degree independent of j.Connectivity follows by testing two distinct values constant on components.
### Degree and order
Duplicate arcs if needed to have degree d_0>=3.Replace each vertex by cycle on d_0 sites,one per outgoing arc,and join opposite slots or retain hold for fixed slot.This gives connected degree-three graph.For its energy E,projection to one representative per cycle has root mean square movement <=d_0 sqrt(3E/2).Indeed within cycle use paths of length <=d_0,charging each squared side <=d_0^2 by Cauchy and counting starting points.The squared cycle side sum is <=3/2 times total number of sites times E.The energy of old arcs at their slot endpoints is <=3E,with both slot marginals uniform.Thus root independent-pair distance is at most
2d_0 sqrt(3E/2)+sqrt(gamma_0)(2d_0 sqrt(3E/2)+sqrt(3E))
by going through representatives.Denote this fixed comparison by gamma',squaring coefficient on sqrt E.
For order D'=d_0 M^j let D be least power of two >=D'.Add D-D' leaves,each attached to distinct original vertex,and fill with holds to degree four.Denote new energy by E.The original energy is <=4D/(3D') times E,hence <=(8/3)E.Send each leaf to its neighbor and keep other vertices fixed.The mean squared movement is <=2E.The projected law has density at most two relative to uniform on old graph.Comparing independent samples through their projections,three-segment inequality gives
V<=3(4E+4gamma'(8/3)E).
We have comparison family,proving (21) by contradiction.
## 5.From edge sites to walks of length two
Take c=35183368/100000000,gamma=89759955/100000000.Since
(3c)^2gamma<1,choose A>=65536,k>=9 large and epsilon>0
small,then t as in §1 and finally b sufficiently large multiple of t,
keeping
gamma[\frac{3c(1+64/A)(1+2^kt/(kb))}
{(1-epsilon)(1-2/sqrt k)}]^2<1.
For example take epsilon=10^(-10),A=64*10^10,
k=(2*10^10)^2 and 2^kt/(kb)<=epsilon.The factor
multiplying 3c is <=(1+epsilon)^2/(1-epsilon)^2.
Suppose circuit hypothesis holds on unbounded sequence of lengths.
Let n_3 count trivalent vertices of graph of §2,whose
M edges carry walk H.By connectedness n_3 is at least
the number of leaves minus two,hence >=(kmb-2).With (12)
this gives L/log_2 m->1 where L=log_2 n_3 in §§5–7 and powers and coding arguments in proof.md.
Thus (17)–(18) give for all large members of sequence
L E_H(y)>=gamma v(y) (23)
on every placement of edge sites.Assume for contradiction that
there is no comparison family.We will apply (21) on n_3 vertices.
All following metric estimates,including (23),are homogeneous.
We can change distance units separately for each placement obtained in
(21),making its variance one and retaining (23) for all lists in the
same space in new units.The root variance is distance in root mean
square to constant lists,so changing list by o(1) in root
mean square changes its root variance by o(1).For doubly stochastic
kernels,also allowing nonsymmetric kernels in definition of E,
both marginals are uniform,so same holds for root energies by
the triangle inequality.
### The walk on vertices of degree three
Remove all leaves,keeping trivalent end of each pendant edge as a
fixed slot.Each remaining vertex has three slots.A step follows slot
to its partner under edge involution,staying at vertex for a
fixed slot.In K_j take j steps starting with uniform slot
and subsequently choosing uniformly between two slots other than
the arrival slot.Take K_0=I.Reversal preserves path law with
a uniform start,making these kernels symmetric.Every departing and
arriving slot is marginally uniform by induction,with multiplicities
retained even for loops or repeated edges.Thus
E_j(x):=E_{K_j}(x)<= j^2 E_1(x) by Cauchy along paths.
Call sequence of vertex lists eligible if its variance tends to one
and E_1=o(1).For such lists place edge sites at midpoints of
the two trivalent entries,using same entry twice on pendant edges.
A uniform trivalent slot sees midpoint within o(1) in root mean
square of uniform vertex,so its variance is >=(1-o(1)).
The uniform edge law dominates 3n_3/(2M) times this midpoint law,
since each edge receives at most two trivalent slots.Thus edge variance
is >=(3n_3/(2M))(1-o(1)) by minimization.A turn through a
trivalent vertex costs at most one quarter of squared distance
between opposite entries by geometry.md (4).A singleton turn
costs zero.Hence edge energy is <=(3n_3/(2M))E_2(x)/4.
The common factor cancels in (23),giving L E_2(x)>=4gamma-o(1).
### Frames and barycenters
We need d(a,b)<=E d(X,Y) for coupled finite laws X,Y
with barycenters a,b.For any x,y,a,b put
F(x,y,a,b)=d(x,b)^2+d(y,a)^2-d(x,a)^2-d(y,b)^2.
Then F<= d(x,y)^2+d(a,b)^2.Indeed test two endpoints of
one diagonal of quadrilateral with diagonals xb,ya against
the midpoint of other in geometry.md (8) and use triangle
inequality through that midpoint.Subdivide xy,ab into p,q
equal parts respectively.Apply this bound to every pair of parts and
sum.The left side telescopes in both indices,giving
F<=(q/p)d(x,y)^2+(p/q)d(a,b)^2.Taking infimum over positive
integer p,q gives F<=2d(x,y)d(a,b).Meanwhile
EF(X,Y,a,b)>=2d(a,b)^2 by testing each variance
inequality at opposite barycenter.This proves desired bound.
Label slots at each vertex in any order by 0,1,2.Use three
copies called frames a in Z/3.Assign slot j color
a+j mod3.A color move follows specified color to next
vertex,selecting unique offset assigning that color to arrival
slot.This is an
involution,including on fixed slot.Given uniform start on
framed vertices,every fixed color uses uniform base slot.
Thus for fixed word of length b_0 and list x copied
from base mean squared displacement is <=b_0^2 E_1(x)
by Cauchy,since all moves preserve uniformity.
## 6.A return walk with single and paired excursions
### The first frame and core
Use auxiliary complete bipartite graph with three labels on each
side.The left labels are A=0,B=1,S=2,last called marker.
Right labels are 0,1,2.The edge joining h to i has color
h+i mod 3.Lift framed graph of §5 to its product with
these labels by following same color on both graphs.Each move
is still involution.Every right vertex has one neighbor of each
left type.Regard right vertices as edges joining their A,B
neighbors.These form cubic bipartite multigraph,called core.
Each core edge also names its adjacent marker and one slot there.
Thus uniform core edge is uniform marker and uniform slot.
### The trace with unequal conductances
Each right vertex gives triangle on its three left neighbors.On the
two arms incident to marker put conductance 1.On arm joining
the two hidden labels put conductance lambda,where
r=.3516021;p_n=(1-r)r^(n-1);(n>=1);
lambda=(3r)/((1-r)(2-r)).
The marker degree is 6.The walk proportional to conductance at a
hidden vertex has three marker arms and three core arms,so its first
hit of markers is almost surely finite.
Unfold cubic core into tree of formal paths.With A_tr
the adjacency matrix on this tree,inverse of
3(1+lambda)I-lambda A_tr has entry G_0 u^d at tree
distance d,where
u=r/2;3(1+lambda)u=lambda(1+2u^2);
G_0=1/(3(1+lambda)-3lambda u).
The equations check inverse at and off source.Its rows are
summable since 2u<1.Equivalently,geometric series for the
hidden transitions converges in row norm with survival factor
lambda/(1+lambda)<1.Multiplying that series by exit
probability 1/(3(1+lambda)) along specified marker arm gives
precisely this inverse.Unfolding preserves all trajectories including
repeated physical vertices and parallel edges.
On departing marker choose incident core edge uniformly and then
one of its ends uniformly.The probability of exiting at that formal
edge is G_0(1+u)=(1-r)/3.For particular edge n>=1 turns
away it is G_0(1+u)^2u^(n-1)/2,by four endpoint distances
n-1,n,n,n+1.There are 2^(n+1) such edges.Thus positive
return kernel on markers is
R_0=(1-h_0)I+h_0P;h_0=(2+r)/3.
Here P is symmetric by reversal,with length law p_n.
Coincidences of actual markers do not remove any positive-radius terms.
In physical terms P chooses uniform slot of marker,giving
an initial core edge,then makes n turns in core and takes
the marker of last edge.Choose first end uniformly and
continue at opposite ends on all later turns.At each turn either
of two other edges there is equiprobable.Keep entire path,
including choices among parallel edges.
### A second finite frame
We require random colors on core edges with reversible transport and
an exact joint law on pairs of short paths.Fix cyclic port orders at
all core vertices.On finite set of reduced words in three colors
of length <=48 use three stack involutions,fixing word
if push would exceed cutoff.Let G be finite permutation
group generated by them.No nonempty reduced word through length 48
is identity,by applying it from empty word.Thus from any group
element,distinct reduced words of length <=24 lead to distinct
elements by right multiplication,as is seen by reversing one of the
words and canceling common part.
At core vertex keep state consisting of group element b,
a table sigma:G->{1,-1},and offset mod3.
Assign port j new color a+sigma(b)j mod3.Crossing
an edge of new color i multiplies b on right by generator
i and keeps table.Set new offset to give arriving
port color i.Reversal restores state.Represent state on
an edge at its A end,transporting to its B end when needed.
An edge turn identifies two states at common end,hence is
bijective with its inverse given by reversing turn.
Condition uniform state at initial edge on specified color
there.For any fixed group element and table this determines offset
uniquely.In tree of formal paths from that edge,remaining
two colors are assigned by independent fair swaps at all distinct
turn vertices along any two prescribed paths of <=15 turns.
Indeed,fix possible pair of colored paths.From starting
A end,distinct tree vertices used correspond to distinct
reduced prefixes of length <=16,including initial edge
when proceeding from its B end.Their table entries are independent.
Thus every consistent choice of colors on two paths has fair
swap probability,even if they meet again in actual graph.
This argument uses probabilities of specified paths and therefore
also applies to fixing colors and tracing physical paths.
At marker choose uniform cyclic rotation assigning three new
colors to its three slots.Give slots independent uniform edge
states conditional on these colors and independent fair bits assigning
opposite signs to A,B in each slot.These data form extra
frame.They have fixed finite multiplicity independent of graph order.
On excursion carry active edge state through all turns with
its sign bit unchanged.At arriving marker use unique rotation
giving arriving slot its terminal color.Transport both inactive
slots by relative cyclic offsets from active one,preserving
their bits and ranks in fixed orderings of edge states of required
colors.All these orderings have equal lengths.Reversing prescribed
physical path restores initial frame.
Each labeled excursion now consists of starting new color,n
successive nonzero differences of new colors modulo three and sign
specifying first end.Subsequent signs alternate.This determines
the entire lifted path from any starting marker with extra frame.
Following reversed sequence of colors and signs undoes it.Hence
each labeled excursion acts by permutation.The uniform choices of
these data conditional on n project from every frame to original
length-n law of P.
A prescribed uniform length-n path also has useful description
in original first-frame colors.Choose uniform starting right
label,choose first intermediate left label uniformly in A,B,
alternate those labels,and at each turn choose one of two other
right labels uniformly.Insert marker label at both ends.The
successive label pairs give 2(n+1) original colors by addition.
The law of this color word is independent of initial physical
vertex and first frame.This proves fixed-word property used below,
including on products starting from any extra frame.
### The directed length law
The geometric law p_n will be used for variance estimate.
For walk itself use following different law pi_n.With
beta=.011549277,chi=.071928614,rho=1-beta and exact rational
e,z,h,b_*=h/rho^2 of geometry.md §7,put
nu=.99754093428,
(a_1,...,a_9,a_{>=10})=(.9991162,.9955422,.9935306,.9923273,.9914891,.9908249,.9904094,.9897443,.9895561,.9892363),
w_n=2^(-58)ceil((2^58)/(2a_n-(rho+e)a_n^2/rho^2+(z/rho^2) a_nnu)).
Set kappa=1/sum_n p_nw_n,pi_n=kappa p_n w_n and
abar=sum_npi_n a_n.All weights are positive rationals.
The two sums reduce to nine terms and tail with p-mass r^9.
The registered calculation certify.py checks abar>nu,so
pi_n(2a_n-(rho+e)a_n^2/rho^2+(z/rho^2) a_nabar)>=kappa p_n
;(n>=1). (24a)
Write Pi for uniform symmetric path law with lengths pi_n.
Conditional on length it is identical to P.
### Orientation
Write w=i_0... i_n for string of new colors.For n<=15
put V=(0,50,79),and compute
z_j=(-1)^(j-1)(V_{i_j}-V_{i_(j-1)}) for 1<= j<= n.
Use sign of their sum.At zero use central term in odd
length and sum of central pair in even length.These tie tests
cannot vanish since values are distinct and have no nonconstant
three-term arithmetic progression.Negate result when smaller
of w and its reverse in lexicographic order is in 283-string
list in certify.py (codes: three times sentinel-prefixed bit string plus starting color,stored as byte-plane int16 differences and cumulatively summed;unpacking as in geometry.md §7).Call resulting sign omega(w).
It satisfies omega(rev w)=(-1)^n omega(w),since the
individual terms transform by this rule in reverse order.
Define directed kernel T by same color and length law
as Pi.For n<=15 take omega(w) as first
sign.For n>15 use independent fair first sign.Reversing a
short path with first sign omega(w) gives first sign
(-1)^(n-1)omega(w),opposite of prescribed one on reverse.
Thus T is doubly stochastic and its symmetric part is exactly
the lifted symmetric excursion,projecting to Pi.This uses the
permutations above and reversal invariance of color and length
law.Its incoming and outgoing arms at fixed framed marker on
short physical paths have densities zero and two in some order,
with density one on long paths in both arms.
Fix eligible physical list x^0 as in §5.We will use any
list y on markers with extra frames at root mean square distance
o(1) from copied x^0,always measured in original
units after variance normalization.In particular E_T(y)=o(1).
Indeed on copies its energy equals symmetric energy,and
conditional on n symmetric path is mixture of original
color words of length 2(n+1),independent of initial
physical framed vertex.Each has energy <=4(n+1)^2 E_1(x^0)
by §5,with finite mean bound under both p and pi.
The same smallness transfers to y by triangle inequality.
### Variance on markers
Let T_j be T conditional on length j.For list y
as above take x_i to be its barycenter over extra frames at
marker i.Measure squared distances in units of 4gamma/L
except where original units are specified.Using rows of P
with lengths p_n,set
b_i=bar_{P_i}x;m_i=[x_i,b_i]_{1/2},
;q=E_i v(P_i x).
We claim
q>= g-o(1);
g=(9lambda)/(h_0(1+2lambda))
=(81r)/((1+r)(2+r)^2). (24)
By (19),E_P(m)<= q.With n_0 markers extend m to a
list v on all left vertices.We can make sum of conductance
times squared length over unordered arms at most
3n_0 E_{R_0}(m)=3n_0 h_0 E_P(m).
Indeed delete hidden vertices one at time.For incident conductances
c_i to other vertices of sum c>0,add c_i c_j/c to each
pair i!= j once.Keep original degrees by filling diagonal holds.
This gives walk skipping deleted vertex by geometric series
of holds there.All deletions are possible because markers are reached
almost surely.At end degrees are 6 and kernel is R_0.
Restore vertices in reverse order at neighbor barycenters of weights
c_i/c.By averaging variance inequality over test point with
that same law,cost of restored arms is at most
sum_i,j c_i c_j d^2(v_i,v_j)/(2c),exactly cost being removed.
Let A_1,A_2 be mean squared lengths on marker arms and core
arms respectively.There are 3n_0 triangles,whence
2A_1+lambda A_2<= h_0 q .
Project v to z by barycenters over three first frames and
three left labels at each physical vertex.A prescribed physical
nonreversing two-step path bijects its nine initial and nine terminal
copies.The colors are determined by starting offset and recovered
in reverse from terminal offset.For fixed offset three left
labels produce all three unordered types of triangle arms once each,
since change in label is fixed nonzero increment.By coupled
distance bound of §5,projected length is bounded by sum of
the three conditional mean lengths divided by three.Take root mean
squares over uniform physical paths.Each oriented arm is equally likely
before conditioning on type,since each copy has six equiprobable
nonreversing paths.The root mean square triangle inequality and Cauchy
on two marker types give
3 sqrt(E_2(z))<=2 sqrt(A_1)+sqrt(A_2).
For eligibility revert to original units.Then x is within o(1)
in root mean square of copied x^0 by coupled barycenter bound.
The fixed-word estimate gives E_P(x)=o(1) since p has finite
second moment.Thus q=o(1),and m has same closeness by
the row variance inequality.Both A_1,A_2 tend to zero.From either
hidden left label choose fixed nonreversing two-color route to S.
Its mean cost over uniform physical framed vertices tends to zero
because it accounts for fixed positive fraction of marker arms.
It ends uniformly at markers.Compare there to copies of
x^0 and return on those copies at cost <=4E_1(x^0).
This proves same closeness for v,hence for z,which is
eligible.Returning to units of (24),§5 gives E_2(z)>=1-o(1).
Now 9-o(1)<=(2+1/lambda)(2A_1+lambda A_2),proving (24).
### The two directed arms
At fixed initial marker use uncolored paths as words with symmetric law Pi,hence length law pi_n.For fixed word frame transport is bijective,so barycenter of its actual endpoint entry over initial frames is corresponding entry of x.The outgoing and incoming arms have densities 1+sigma,1-sigma on short words,with orientation sign sigma,and both have density one for lengths above K=15.Use eight equiprobable copies of each long word with identical endpoint entries.Independently per slot take uniform four-subset of eight indices,positive there and negative elsewhere,shared across long words in slot.This represents both arms exactly on projection for each assignment.Signs balance per slot and length: each short color string has two equiprobable first ends of opposite signs,and long copies balance separately.Different slots decorrelate by independent swaps and subsets.Long signs within slot have correlation one for equal indices and -1/7 otherwise (by symmetry and zero sum),zero against short signs.Merge long copies with identical slot,index and list of endpoint entries over all frames to obtain finite law: vertices and frames are finite and all long words have same scale.
For slot color d and short lengths n,m,sd gives tag-pair probabilities and probability-weighted sign correlations by overlap class.For 0<= k<= h'=min(n,m),mat counts increment strings agreeing through k,with multiplier 2^k/2^(n+m).Keep ordinary counts and counts weighted by orientation products for positive initial end.Enumerate prefixes through max(k,tag width) per side with common first k bits;extensions factor (tally sums orientations).Use k=h' for full overlap.For opposite ends use k=0 negating weighted counts only.For divergence after k use twice table at k minus that at k+1 (emit),by independent fair swaps after separation,next agreement probability half and opposite end signs only for opposite ends.Sum over tags and average colors for correlation (minimum -2/3).
### Matched signs
Use a=1/3-beta and tables of geometry.md §7.For n,m<=8 (special pairs) put xi_nm=0,otherwise xi_nm=chi.Put f=(chi-Delta^w,d_ij-xi_nm)/2 with d shared color at match,where Delta^w is walk table of geometry.md §7: Delta^w,d_ij=Delta^d_ij for n,m<=7,separate dw entries when exactly one length is eight (and on n=m=8 diagonal),while geometry table itself has Delta_8=0 and never sees dw.Here i,j denote arms out of slot: for incoming tag read last increments backwards and negate them (back).Thus f is sign-independent and zero outside special pairs.Use following pair rule on independent T excursions:

* On mismatch (different slots) keep them with weight one.
* On match keep them with weight 3(a-xi_nm-f+J_d),or with additional weight 3f reverse all signs on just one uniformly chosen excursion (not color order).
Write d' for half resulting unnormalized energy on y.Indeed intermediate framed marker is uniform by permutations.Given lengths match has probability 1/3 by balance.Symmetrizing endpoint distances,ordinary incoming and outgoing densities give factor 1-s_i s_j for frame signs s_i,s_j.Exchanging signs on one path interchanges its arm density,hence averaging which one gives 1+s_i s_j.These identities use symmetry under swapping arms: split and J_d are unchanged and depend only on colors and lengths,fixed for given physical arms in that frame.Thus d' is averaged half-energy of
(a-xi+J_d)G-(a-chi+Delta^w+J_d)T+g(H-R)
in geometry.md notation,i.e.P-xi G: two same-slot densities are (a-xi-f+J_d)(1-s_i s_j) and f(1+s_i s_j).Indeed 0<= f<.1,|J_d|<.07 and a>.27 ensure nonnegativity;certify.py also checks a-f+J_d>0 on special pairs with n,m<=4 (pulse coefficient margin).Here f is scalar,not frame index.
### Applying cone inequality at ten scales
At fixed marker write i for word,x_i for its projected
endpoint and y_fi for endpoint in frame f.Write a_i
for scale of its length.Use barycenter o of x_i
with weights a_i/abar relative to Pi.In tangent cone
at o put
Z_i=log_o x_i;X_i=(a_i/rho)Z_i;Y_fi=log_o y_fi.
First variation at o centers X_i at tip under Pi.
Frame transport and variance inequality at x_i give
E_f K(Z_i,Y_fi)>=\|Z_i\|^2 by contraction of logarithms.
Use geometry.md (12) with its split kernel P.By contraction and row sum rho,rho y_I-y_P is bounded above by half energy in original space.Averaged,this half energy is d'+Ec_{xi G}(y),latter using density xi_nm on same-slot pairs.
After substitution,source product x_B in (12) uses conditional density
a_i a_j(z+hsigma_ij+F(i,j))/rho^2 on independent words in common
uniform slot,where sigma_ij is frame-averaged sign product and F is overlap correction of geometry.md §7.
On expanding cone products,norm term for word i is (z/rho^2)a_iabar,since both T_0 and F annihilate functions of length within slot.
All pair coefficients are positive,so contraction bounds subtracted squared distances by those on x.Averaging over initial markers and applying (24a) (as cost to o under trace law dominates its minimum there),
Ec_P(y)=d'+Ec_{xi G}(y)>=kappa q-Lc,(25)
Lc=1/2E_{Pi,Pi;same slot}
[a_i a_j(z+hsigma_ij+F(i,j))/(rho^2)d^2(x_i,x_j)].
### Paying projected and split terms with single excursions
For independent core paths from common uniform edge fix lengths n,m and let h'=min(n,m).The table gives conditional probabilities and reduced turn count J from one terminal edge to other:

| Departure and overlap | Probability | J |
|---|---:|---:|
| Opposite ends | 1/2 | n+m |
| Same end,entire shorter path shared | 2^{-1-h'} | | n-m| |
| Same end,divergence after k<h' turns | 2^(-2-k) | n+m-1-2k |
The initial ends agree with probability half,as do successive common turns.Reversing first path and erasing common segment reduces two turns through divergence vertex to one.Given class (including k) and (n,m),surviving path is uniform among formal paths of radius J: each such path has equal completion counts in reverse (split at edge for opposite ends;restore unique third incident edge and nonbacktracking prefix at divergence;restore shared prefix for full overlap),retaining multiplicities on unfolded tree.
The same reduction gives exact full-frame identity for Ec_{xi G}(y).Given lengths and class,first physical endpoint is uniform by completion counts.Even given physical paths,its extra frame is uniform by bijective transport from common slot.Reversing first arm and appending second cancels common turns and merges divergence turns,transporting inactive slots by relative cyclic offsets.Thus second framed endpoint is transport of first along reduced path;for J=0 full framed marker is restored.Since symmetric part of T_j is this lifted uniform length-j excursion for j>=1,
2Ec_{xi G}(y)=sum_{j>=1}E[xi_nm{1}_{J=j}]E_{T_j}(y).
Let sigma and F denote class sign correlation and overlap correction (zero if either path is long,since averaging virtual copies gives zero).Draw n,m~pi independently and class by table.For j>=1 set
R_j=E[{1}_{J=j}(xi_nm+a_n a_m(z+hsigma+F)/(rho^2))]>=0.
Let C_j(x) be mean squared distance on markers between uniform core edge and end of uniform j-turn path.Then 2Lc=sum_{j>=1}E[{1}_{J=j}a_n a_m(z+hsigma+F)/rho^2]C_j(x) and E_{T_j}(y)>= C_j(x) (by symmetrization,bijective frame transport,barycenter bound of §5 and Cauchy),so 2Ec_{xi G}(y)+2Lc<=sum_{j>=1}R_j E_{T_j}(y).
### One block of directed walk
Let xibar=Exi_nm.In pair rule discard exactly special matches reducing to empty word by rules below.They act by identity.Write Omega for discarded mass.Take
t=(1-beta-xibar-Omega+sum_{j>=1}R_j)^(-1).
Mix remaining pairs scaled by t with single excursions of T_j of weights tR_j.This normalizes since before deletion mean match multiplier given lengths and either color string is 3(a-xi) (J_d averages to zero over other tag) and mismatch probability 2/3.
By (24)–(25) energy on y is at least
t[2d'+sum_{j>=1}R_j E_{T_j}(y)]
>= 2t(Ec_P(y)+Lc)>= 2tkappa q>= 2G-o(1);G=tkappa g. (26)
We will use one adjustment of matched pairs to reduce the
description cost while keeping this energy bound.
Represent each turn by its end sign and its magnitude,nonzero
increment of new color modulo three.At match same marker
slot is used,active edge state and sign bit continue and the
other ranks and bits are carried by their relative cyclic offsets.
Merge adjacent letters of equal sign by adding their magnitudes
modulo three and retaining that sign.Delete both if sum is
zero.This preserves action because turns at one end identify
the same state at that vertex.A zero sum returns to initial
edge with its original state.Each merge shortens word.Two
available merges are disjoint or overlap on same-sign triple,
where both choices reduce to same sum.Induction on length
proves uniqueness of final alternating word.The starting color
and this word determine terminal color by addition and suffice
for full permutation,including inactive ranks.The initial
and final rotations are determined by respective active colors
and slots,and empty reduced word restores entire framed marker.
No independence of table on long runs is needed for this identity.
Complete cancellation of matched special pair requires equal lengths and exact inverse words.Thus colors must retrace in reverse.By omega(rev w)=(-1)^nomega(w) this works exactly with one excursion's signs changed.Given start color i,lengths n,n through eight and match,each first increment string p of length n has probability 2^(-n) and retracing has further probability 2^(-n) before weighting.Write d for middle color (i plus sum of increments modulo three) and q for outward tag,identical on both arms.Including match probability 1/3 and multiplier 3f,discarded mass conditional on i is
D_i=sum_{n=1}^8pi_n^2 sum_p 2^(-2n-1)(chi-Delta^w,d_{(n,q),(n,q)});Omega=1/3 sum_i D_i;c_i=Omega-D_i
(disc;here indices show just length and tag).Both block marginals on colors are therefore B_i=(1+t c_i)/3: before deletion averaging over other excursion preserves uniformity,and discarded pairs end where they start.
Reduce each remaining matched pair of total length through 15 (the discarded n=m=8 empties above are only special pairs of total 16,and they act by identity).If first sign of reduction differs from omega of
its resulting color string,exchange all signs in both excursions.
This commutes with reduction,giving desired sign and leaving
the entire color sequence intact.All other blocks are unchanged.
For original color strings w,v of such matched pair consider
the companion (rev v,rev w) with any one-excursion sign change carried to its new position.
Before adjustment its signed words are reversed ones with signs
exchanged.The preferred sign on reduced string satisfies this
same rule.Hence decision to exchange is identical for companions.
On exchanged pairs new product acts by inverse of old
companion product.The companion involution preserves weights since
the lengths are transposed and outward tags swapped at same color.The symmetric
part of block kernel is thus unchanged,including for fixed
companions.Denote resulting directed kernel by D.It is
doubly stochastic and still satisfies (26).
## 7.The arithmetic of run bound
Use “Powers and finite rational branches” and “Encoding product”
in proof.md,which derive (A1)–(A2) and (B1)–(B2) from §6 above.
This section bounds rate in (B2).Here P_i denotes run law
at color i in (B2),and Y,M are word weights of (B1).
### Length before reduction
Before deletion,three times each row of Y,M in proof.md has original length generating function,respectively,
y(v)=sum_npi_n v^n;m(v)=t(sum_n,m(a-xi_nm)pi_npi_m v^(n+m)+sum_j R_j v^j). (B3)
Indeed added J_d has zero conditional mean as above.Thus m(1)=1-2t/3+tOmega.
### Outward bounds
certify.py (standard library only,tables embedded) computes pi_n,kappa,abar,xibar,Omega,D_i in exact rationals from decimals of §6 and geometry.md §7 (w_n by displayed ceiling formula),and checks abar>nu.The class quantities sigma_nm,j and F corrections for n,m<=15 are computed from orientation sign table (checked against reversal) and F table;R_j and sum_jR_j are summed in floating point over n,m<=60 with explicit tail bound from pi_{>60} and multiplier bound chi+3b_*,then padded outward to intervals R_j^+- and t_+- by reciprocals,giving B_i,W_i intervals and G>t_-kappa g>3.8776782.Component word masses below are evaluated at interval midpoints with relative coefficient interval delta of proof.md covering t and R_j widths and float error;every truncation drops nonnegative terms,so lower masses stay lower and excess/drift bounds use stated endpoints.See "Excess via pending turn" in proof.md for upper bounds e_i on expected excess of final length over 17 at color i.
### Lower masses by grade
Put A_i=1-B_i (lower endpoint),writing A for this diagonal color multiplier (left on initial,right on terminal colors).Use (B1) of proof.md to compute lower masses of
F=R^{(0)}=M A+2tY/3+M*F;
Z=3/2 A F+tR^{(1)}=3/2 A(M A+2tY/3)+tY A+(3/2 A M+tY)*F.
In Y and in singles retain lengths through 15.In matched part of M retain input totals through 15 and first add all weights giving same adjusted word;pulse coefficient enters only variant-zero matched weight for n,m<=4,and sign-flip variants are summed into same word mass,so retained laws use prescribed first sign on each color string.Give each component its length after this adjustment as grade;it is positive for retained components.In products add grades even when output shortens.Write F_n for grade-n part under these truncations,built from first two terms of F at grade n and sum_{k=1}^(n-1)M_k*F_(n-k).Compute through grade E=17.Each history has unique first component and additive grade,so by induction nonnegative arrays at each step are lower bounds.Pruning offset 38: entries below 2^(-38) and whole convolution blocks of total mass below 3*10^(-9) are dropped (dropped mass bound below 4.1*10^(-6),reported by script);dropping nonnegative terms only lowers masses.Accumulate F_1,...,F_17 in pool by reduced word (including initial color,and sign when nonempty),pruning again at same entry threshold.This lower bounds F entrywise even when one reduced word occurs at many grades.Feed it just once to displayed formula for Z,using direct terms separately and dropping products whose prefix length plus reduced suffix length exceeds L_max=18;every retained word then has length <=18.Empty-suffix terms are factored by terminal color of prefix word.Multiply Z by 2/(3W_i) (upper W_i,with relative 10^(-9) downward pad) to get phat_w<= P_i(w).The excess bound uses no grade pruning.
For exact bit operations implementing these reductions see "Word representation" in proof.md.
### Logarithms
Charges c_w=log_2(1/u_w)+v/8 are evaluated in floating point with relative 10^(-12) pads and dropped-entry correction of proof.md ("Signed charges");no grid or table approximation is used.With empty input registered experiment certify.py verifies
G>3.8776782;h<3.4806018<gamma*3.8776782
for (A1) and (B2),and checks strict parameter inequality of §5.The powers argument in proof.md now completes comparison claim.
