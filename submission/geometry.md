# Wire duality and geometry
Use binary arrays.Logs are binary except ln.
## 1.Wire sums and finite dual
Use finite set of sites.A wire of integer width b>=0 supplies equality array on two b-bit arguments,one at either end.All results about arrays use F_2.A local map is arbitrary array on incident supply arguments and demanded arguments of one site.A product of local maps summed over supply labels implements array on remaining arguments.Wires with equal endpoints can be handled within that site.Unused demanded bits can be set to zero at both ends.Packets with same endpoints can be concatenated,and path carries equality by imposing equality at internal sites.Sums of implementations below are ordinary array sums,with no requirement of disjoint supports.These operations compose by distributing finite sums.
A vector of demanded widths A has one coordinate per unordered pair of distinct sites.We say D<-(S_1,...,S_k) if product of wires D is implemented by sum of k>=1 terms using respective supply vectors S_j.Multiple edges may be aggregated by adding widths.Call nonnegative vector d admissible if every such exact identity satisfies
d* D<= log sum_j 2^{d* S_j}. (1)
In particular paths give triangle inequality.The entries of d are interpreted as pseudodistances.
Fix connected supply graph,with edge prices l_e>=0,allowing parallel edges with separate labels.For each integral demand A let G(A) be infimum of log sum_j2^{l* S_j} over all implementations from this graph.In this cost supply vector uses individual edges.This choice of scalar cost allows separate implementation inside each summand.Concatenating two independent sums adds their costs.Thus G is nonnegative,increasing in each coordinate by pinning,and subadditive.It is finite by routing on paths.For real x>=0 set
g(x)=lim_{n->inf}G(ceil( nx))/n .
The sequence in numerator is subadditive,so dividing n into blocks of any fixed size and remainder proves limit equals infimum.The path bound gives
 |g(x)-g(y)|<= C\|x-y\|_1
for fixed maximum path cost C.Integer homogeneity follows by subsequences,hence rational homogeneity and then real homogeneity by continuity.The extension g(z)=g(z_+) to all vectors is sublinear.
Dual claim.For each x>=0 there is admissible d,with d_uv<= l_e on every supply edge e=uv,for which g(x)=d* x.
First,for any exact identity as in (1) and any v>=0,
g(v+D)<=log sum_j 2^{g(v+S_j)}. (2)
Expand n copies of that identity.For particular branch word let n_j be its multiplicities.Implement separately demands ceil( n_j(v+S_j)) at costs within one of their infima,in addition to local maps of word.Their sum supplies at least needed ceil( nv) and every supply of word,so pin off any excess.The cost for this word is at most
sum_j n_j g(v+S_j)+o(n)
uniformly over multiplicities.Indeed each of finitely many errors is <=(epsilon n_j+O_epsilon(1)).Sum exponentials over words,take log and divide by n.The product formula for word sum gives (2).
Let Q={p:p* z<= g(z)  for all  z}.It is compact since coordinates are nonnegative by testing negative unit vectors and bounded by path bounds.Its support function is g.To see this,prescribe f(x)=g(x) on line through x and extend linearly one dimension at time under upper bound g.The allowed values at new vector w range from sup_y(f(y)-g(y-w)) to inf_y(g(y+w)-f(y)),over old subspace.Subadditivity orders endpoints and homogeneity verifies extension.The zero vector needs no initial prescription.
Choose d in  Q maximizing d* x+epsilon\|d\|_2^2,epsilon>0,and let u=x+2epsilon d.Then for every p in  Q,
p* u<= d* u-epsilon\|p-d\|_2^2 .
Consequently
d* z<= g(nu+z)-n g(u)
<= d* z+\|z\|_2^2/(4nepsilon).
Substitute v=nu into (2),subtract n g(u) and let n->inf to prove (1) for this d.A subsequential limit as epsilondownarrow0 remains admissible by closedness of each inequality,and supports g at x.Each edge bound follows by supplying that one wire directly.This proves claim.
Midpoint extension.Given admissible d,adjoin site M to graph of all old edges priced d,with just two extra edges AM,BM priced d_AB/2.For demand consisting of one wire on every old pair plus one on each of those two new edges,g equals their total price.Indeed,in any implementation of n copies,tie together two demanded packets at M.This gives n additional AB bits on old sites.At M a supply of widths a,b now contributes matrix of rank <=2^{min(a,b)},implementable by wire of width min(a,b) between A,B by matrix factorization.Its cost is <=(a+b)d_AB/2.Apply (1) at old sites to prove lower bound.The upper bound is direct.Applying dual claim at this demand gives admissible extension with all displayed edge prices unchanged,since each is individually bounded above.If two sites are identical use same point.
Homogeneous form.For any identity on any subset of sites with spanning tree of total d-length L,
d* D<=max_j d* S_j+L log k . (3)
Take n powers and group branch words by their multiplicities.In group total width on every pair is fixed.Use ceil( n log k) extra bits on each tree edge to select word.At each site check agreement and membership in group,allot packet segments in word order,and use prescribed local maps.Connectedness gives exactly one common selector per word.There are <=(n+1)^k groups.Use (1) and divide by n.For one site inequality is automatic.Identities on formally distinct sites can also be tested after assigning some sites to same point,by pinning both arguments of each newly internal demand to zero,grouping maps and summing only internal supply labels.The image of tree remains connected and has spanning subtree of cost <=L after discarding loops and cycles.Unlike (1),(3) persists under arbitrary rescaling and limits of distance matrices.
## 2.Joint midpoint convexity from ordinary sums
We detail binary identity to prove that any two midpoints U of A_0,A_1 and V of B_0,B_1 in metric satisfying (3) obey
d(U,V)<=1/2(d(A_0,B_0)+d(A_1,B_1)). (4)
In particular midpoints are unique after quotienting distance zero.
Fix m>=1 and Q=2^m.On subsets of [Q],let L_i insert i when absent and give zero otherwise,and D_j delete j when present and give zero otherwise.Then D_jL_i+L_iD_j=[i=j]I by checking two orders.At level b write R=\binom Qb,R_+-=\binom Q{b+-1}.For any |s|<= m choose 1<= b<Q with R_+-/R<=2^{+- s}.Indeed b can be integer between (Q-2^s)/(1+2^s) and (Q+1)/(1+2^s),intersected with [1,Q-1].Index first 2^{floor( log R)} states at that level with floor( log R) bits,transmitting remaining bits of a Q-bit packet unchanged.Restrict operator identity to same end states.Its intermediate levels need <=(Q+- s+2) bits including spare bits and rounding.
Start with an m-bit equality with its ends regarded as two movable marks.For each summand arising below maintain table z_ab,bounding implementation cost when marks are at A_a,B_b,after subtracting cost of auxiliary demanded wires introduced so far.Initially z_ab=m d(A_a,B_b).Put p=d(A_0,A_1),q=d(B_0,B_1).
A split of first mark introduces fresh Q-bit auxiliary equality on A_0,A_1.Sum old mark j against either (D_jL_i)_betaalpha or (L_iD_j)_betaalpha,retaining i as new mark and auxiliary arguments alpha,beta.Their sum is previous array with renamed mark times auxiliary equality.Placing both operations at new mark permits old placement there,paying Qp.In first term,when new mark is at A_0,one may put deletion and old mark at A_1 with intermediate wire of width <=(Q+s+2).In second term,when new mark is at A_1,old mark may be at A_0 using <=(Q-s+2).Therefore,writing z_0,z_1 for rows,after subtracting Qp two children have bounds
(min(z_0,z_1+c),z_1);
(z_0,min(z_1,z_0-c));c=ps,
with additional uniform error 2p.The minima choose implementations of same array.Keep rounding errors separately.
Take c halfway between two entries of z_0-z_1,using s=0 if p=0.The differences start in [-mp,mp] and are clipped above or below at c.Their range halves,and differences within each row stay in [-mq,mq] since taking entrywise minimum preserves this bound.After k such splits each table is entrywise at most original one and has mixed difference of magnitude <=2mp/2^k.Its mean is at most
m/2(d(A_0,B_0)+d(A_1,B_1))+mp/2^(k+1).
Now do one split placing first mark at U.In first branch use old mark at A_1,with widths Q,Q+s+2 as upper bounds along A_0,U,A_1.In second use old mark at A_0 with bounds Q-s+2,Q.After subtracting new Qp charge cost adjustments are c/2,-c/2,respectively,up to rounding.Take c to be difference of two row means.In chosen row similarly put second mark at V,taking qs' to be its first entry minus its second.The last split makes either column cost its row mean,and first adjustment then makes either row cost table mean.The shifts are allowed by difference bounds,with zero shifts at zero distances.
At every depth two auxiliary output lengths are independent of choices.Summing children therefore restores entire target,consisting of UV equality and all auxiliary equalities.All implementations use same six positions.In (3) auxiliary charges cancel,rounding is O((k+1)(p+q)),and selector charge is <=(k+2)L on fixed tree.Divide by m,let m->inf and then k->inf to obtain (4).
Starting from finite admissible metric,insert midpoints of every pair in finitely many insertions per round,repeating countably many rounds.All finite subconfigurations satisfy (3).Quotient distance zero and complete by Cauchy sequences.Inequality (4) extends midpoint operation continuously,and (3) holds by continuity on every finite configuration.Repeated bisection gives constant-speed segments,since distances of ordered dyadic points are forced by triangle inequality and their total length.Uniqueness follows at dyadics and hence everywhere.Write [x,y]_s for interpolation at fraction s.Applying (4) on subsegments gives
d([x,y]_s,[z,w]_s)<=(1-s)d(x,z)+s d(y,w). (5)
The same reasoning applies to any limit of countably many labels with designated midpoint labels if finite distances after normalization converge and (3) holds before limit.
## 3.A shifted two-wire factorization over binary field
This section establishes quantitative inequality needed in geometry argument.For t,u>0,S=t^2+u^2 and -S<delta<S,equality on two wires X_+X_-,Y_+Y_-,of respective widths nt+o(n),nu+o(n),has two-term decomposition.The first term has matrix rank <=2^{n sqrt(S+delta)+o(n)} across X_+Y_+| X_-Y_-,second <=2^{n sqrt(S-delta)+o(n)} across X_+Y_-| X_-Y_+.There is no assertion about both ranks of single term.
Use finite subsets I of nonnegative integers,of energy h(I)=sum_{i in  I}(i+1/2),as basis states.Define insertion and deletion c_i,a_i as above.Insertions commute with each other,deletions commute with each other,and a_i c_j+c_j a_i=[i=j]I.Use formal series
psi(z)=sum_{r>=0}(c_r z^r+a_r z^(-r-1));
psi_i(z)=[v^i]psi(z+v).
Here integer binomial coefficients,also for negative exponents,are taken modulo two.For I define Y_I(z) by expanding prod_{i in  I}psi_i(z) and putting all insertions to left of all deletions without adding any commutation terms.Each coefficient of z^b in Y_I shifts energy by b+h(I),as each individual chosen operator shifts by its exponent plus i+1/2.
Take nonempty I,J of same cardinality and L=h(I)+h(J)-1,a nonnegative integer.We have
(z+w)^L(Y_I(z)Y_J(w)+Y_J(w)Y_I(z))
= C_IJ sum_{s in Z} z^(-s-1)w^s Id,
;C_IJ=det[C(i+j,i)]_{i in  I,j in  J}. (6)
To see this,reorder product of two blocks,this time including every scalar term when deletion in first block passes insertion in second.Each partial matching of contracted pairs occurs once by successive commutations.The scalar for pair i,j is coefficient of v^i y^j in
sum_{r>=0}(z+v)^(-r-1)(w+y)^r
= (z+v+w+y)^(-1).
It equals C(i+j,i)(z+w)^(-i-j-1),expanded in w/z.In reversed product we get same rational functions expanded in z/w,times same reordered unmatched fields.Unless matching is full,at least one member of each block remains,so total pole order is <=L.Multiplication by (z+w)^L then makes expansions equal,hence their sum zero.A full matching leaves one inverse factor.Its two expansions add to indicated bilateral series.In characteristic two summing coefficients over bijections gives determinant.
These manipulations can be checked with every mode cut off at finite integer and then stabilized coefficientwise.Between fixed states,a single reordered block has deletion modes from input and insertion modes from output,hence finite Laurent polynomial.In product of blocks prescribed power of variable of first acting block fixes intermediate energy,leaving finitely many states.In partial matching expansion unmatched reordered block similarly gives finite Laurent polynomial.Prescribing remaining total exponent of w in first order bounds every contracted mode,since nonzero differentiated insertion of mode r has exponent r-j>=0.Use z for reverse order.Multiplication by fixed polynomial preserves stabilization.This justifies (6) without operations on divergent coefficient sums.
Write D(H) for number of states of energy <=H,zero for negative H.Use nonempty I,J of energy <=H,and any output and input states alpha,beta of energy <=E.Separate into blocks of fixed cardinality and fixed two energies.Extract [z^(-s-1)w^s] in (6) for any integer s.For multiplier monomial z^(L-a)w^a,first product reaches intermediate energy <=(E+h(J)+s-a<= E+H+s).The reverse product reaches <=(E-s-h(J)+a<= E+H-s).Factoring each matrix product through intermediate state gives decomposition of C_IJ[alpha=beta] on cuts (I,alpha)|(J,beta) and (I,beta)|(J,alpha).Extend blocks by zero,taking C_IJ=0 on unequal sizes.The two ranks are bounded by
poly(H+1)D(E+H+- s),
respectively,since energies are half integers,cardinalities <=2H,and 0<= a<=2H.
The matrix C is invertible over binary field.Indeed P_ir=\binom ir on modes up to largest one used has (PP^top)_ij=C(i+j,i) by coefficient identity for (1+x)^(i+j).On equal-size index sets take corresponding matrix of minors of P.A minor vanishes unless increasing column indices are componentwise at most increasing row indices,by triangularity.Thus only columns of energy <=H occur when expanding minor of PP^top.Expanding by multilinearity and grouping distinct intermediate indices gives product of restricted minor matrix and its transpose,with repeated indices vanishing.The restricted matrix is unit lower triangular in lexicographic order.Applying C^(-1) on I index therefore makes desired two equalities without increasing either rank.
For completeness,
log_2 D(H)~ csqrt H;
c=2 sqrt(A)/ln 2;
A=int_0^inf ln(1+e^(-x))dx .
Indeed for lambda>0 weighted state sum is
Z(lambda)=prod_{i>=0}(1+e^{-lambda(i+1/2)}).
Under weights e^{-lambda h(I)}/Z(lambda) occupancy indicators are independent,with success probabilities (1+e^{lambda(i+1/2)})^(-1).These statements follow by expanding convergent product over finite subsets.As lambdadownarrow0,midpoint Riemann sums give
ln Z~ A/lambda;
E h(I)~ A/lambda^2;
Var h(I)=O(lambda^(-3)).
For mean use int_0^inf x/(1+e^x)dx=A by integration by parts.For variance sum (i+1/2)^2e^{-lambda(i+1/2)}.All normalized tails are bounded by sums on unit intervals of quadratic times decreasing exponential.For upper bound take lambda=sqrt(A/H) in D(H)<= e^{lambda H}Z(lambda).For lower bound take lambda=sqrt(A/((1-epsilon)H)) with 0<epsilon<1/2.The variance bound puts probability 1-o(1) on energies between (1-2epsilon)H and H,so there are >=(1-o(1))Z(lambda)e^{lambda(1-2epsilon)H} such states.Let epsilondownarrow0.Taking
H=(nt/c)^2,E=(nu/c)^2,s=floor( n^2delta/c^2)
and restricting demand dimensions D(H)-1,D(E) to largest powers of two no greater than those dimensions proves factorization claim.Restricting four terminal indices cannot increase either rank.
In metric satisfying (3),place terminals anywhere.On first cut choose two centers z_+,w_+,on second z_-,w_-.A matrix factorization is implemented by sending each terminal argument to its center using equality and joining centers by rank wire.Thus (3),divided by n and taken to limit,gives
\begin{split}
t d(X_+,X_-)+u d(Y_+,Y_-)
<= max_{sigma=+-}{
&t[d(X_+,z_sigma)+d(X_-,w_sigma)]\\
+{}&u[d(Y_sigma,z_sigma)+d(Y_(-sigma),w_sigma)]
+sqrt(S+sigmadelta) d(z_sigma,w_sigma)}.
\end{split} (7)
## 4.Squared convexity without geometric hypothesis
Normed planes.Suppose metric of open part of real normed plane satisfies (7).Every finite configuration fits by translation and scaling,so (7) holds throughout plane.Let x,y be unit vectors where norm has unique supporting linear forms f,g of dual norm one.At such an x,for any fixed v,\|x+hv\|=1+h f(v)+o(h).Indeed maximizing dual forms at x+hv converge to f by compactness and uniqueness,so comparing two maximizers gives expansion.Supporting forms exist by sublinear extension argument of §1.Directions with unique support are dense by same quadratic perturbation argument there,now on dual unit ball,followed by unit normalization.
Put A_+-=\|tf+- ug\|_*.We must have
A_+^2+A_-^2<=2(t^2+u^2).
Otherwise A_+-^2<=(t+u)^2<=2S permits choosing -S<delta<S such that A_+->sqrt(S+-delta) for both signs.Let v_+- be unit maximizing directions for two forms.Put terminals at x,-x,y,-y and use centers eta v_sigma,-eta v_sigma.After division by two corresponding right sides in (7) are
t+u-eta(A_sigma-sqrt(S+sigmadelta))+o(eta),
both less than t+u for small positive eta.This contradicts (7).
The closed convex hull of unique supporting forms is dual unit ball,since its support function agrees with norm on dense set and hence everywhere.A point outside compact convex set is strictly separated by direction from its nearest Euclidean point in that set,by differentiating squared distances along segments.Thus equal support functions suffice.Convexity of left side in (f,g) extends inequality to all dual unit forms.Taking t,u to be arbitrary dual norms,then applying same inequality to sum and difference,gives parallelogram identity on dual.It makes norm Euclidean.Explicitly for Q(a)=\|a\|_*^2,(Q(a+b)-Q(a-b))/4 is symmetric,equals Q(a) on diagonal,and is midpoint-linear in a by parallelogram identity.Continuity and vanishing at zero give linearity.Now \|x\|=max_{\|f\|_*<=1}f(x) from supporting-form argument gives a Euclidean primal norm in dual basis.
Sectors.In complete space with (3) and midpoints,suppose two constant-speed rays a,b at common origin satisfy d(a(r),b(r))=cr.On nonnegative quadrant put
F(u,v)=[a(u+v),b(u+v)]_{v/(u+v)}
with common origin at (0,0).This sends every affine segment to its geodesic with same parameter.In fact at interpolated parameter (u,v),interpolation of two images is within cv of a(u+v) and cu of b(u+v),by (5) along rays.The sum equals distance between those two points,so uniqueness gives assertion.Continuity follows from (5) and constant speed,including at zero.
The distances of this map are given by seminorm.For interior point p,let N_p(w) be constant speed along line p+tw.If q is another interior point write q=(1-s)p+sz,0<s<1,with z still interior.Compare interpolations from p+tw/(1-s) and p to z for small t to obtain N_q(w)<= N_p(w).Exchanging points proves equality.Homogeneity and triangle inequality on small segments give common seminorm and segment assertion gives all distances,extending to boundary by continuity.In rank two it satisfies (7) on open part of its plane,so it is Euclidean by previous paragraph.Rank at most one is already Euclidean after quotienting.In particular distances in this sector obey ordinary cosine formula.
Midpoints.For any x,y,z and o=[x,y]_{1/2} we now prove
d(z,x)^2+d(z,y)^2>= 2d(z,o)^2+1/2d(x,y)^2. (8)
Use three segments from o to three points,parametrized on [0,1].View segments at parameters r/j with distances multiplied by j.For rational r>=0 these labels exist for all large integers j,and adjoin countably many further labels obtained by repeatedly taking midpoints.Each fixed label stays at bounded distance in these units from origin by (5).Successive subsequences and diagonal subsequence give convergence of every pairwise distance.By (3) and completion argument after (5),limiting configuration extends to complete space with (3) and unique segments.The original three lines of labels extend to rays by continuity.Each pair has linear separation at equal parameters because d(a(s),b(s))/s for two original segments is nondecreasing in s>0 by (5),so has limit at zero.At parameter one limiting distances are at most original endpoint distances.
Write A=d(x,o)=d(y,o),B=d(z,o),assuming both positive since zero cases are immediate.The first two limiting rays are opposite on one line.By sector calculation write u,v for cosines with third ray.Comparing first two rays at parameter T via third at parameter one gives
2TA<=sqrt((TA)^2+B^2-2TABu)
+sqrt((TA)^2+B^2-2TABv).
Subtract 2TA and let T->inf to obtain u+v<=0.The sum of squares of limiting distances to third ray at one is >=(2A^2+2B^2).This proves (8).Bisection on subsegments gives for all s in [0,1] by continuity
d(z,[x,y]_s)^2<=(1-s)d(z,x)^2+s d(z,y)^2
-s(1-s)d(x,y)^2. (9)
Indeed right side is quadratic whose midpoint correction on any parameter subinterval is exactly that of (8).
## 5.Full tensor prices and demand for one center
We now extend wire formalism to arrays of all formats.Work throughout
over F_2.All logarithms are binary.For any tuple
x=(x_1,...,x_k) in metric space Y,put
J_Y(x)=inf_{z in  Y} sum_{i=1}^k d(z,x_i).
For arbitrary binary k-index truth arrays,we will turn this expression into
a lower bound on supply cost.The new ingredient is that binary array can be
chosen separately for each tuple in tensor product.
### 5.1.Prices on all tensors
A tensor here is finite array with one local vector space at each site.
Multiple legs at site are grouped by taking tensor products of their spaces,
and unlisted site has dimension one.A local image applies one linear map
at each site.A price P on nonzero tensors is nonnegative,additive on
tensor products,nonincreasing under local images with nonzero output,and
satisfies for nonzero sums
P(sum_j T_j)
<= lambda log sum_j 2^{P(T_j)/lambda} (10)
for some fixed 0<lambda<inf,ignoring zero summands.Local basis changes
are harmless.The scalar unit and all nonzero product vectors have price zero.
The distance between two sites is price of their binary wire.In particular
it is pseudometric by concatenating wires.For integral a>=0,a leg of dimension <=2^a
can move from u to v at price increase <=a d(u,v),
by attaching wire and using local maps,with zero padding for unused part of its alphabet.This also gives reverse bound.
We allow coincident sites by grouping their legs.Separating them as distinct
formal labels would give same values whenever their mutual distances are
zero,by transport bound in both directions.
Every finite admissible wire table d of §1 extends to such
a price with lambda=1.In fact fix finite list of nonzero tensors
including binary wires on all distinct pairs.In proof of dual claim,
use as demand coordinates multiplicities of these tensors,and as supplies
the wires on complete graph priced at d.Implementing product means
it is ordinary sum of local images of supplied wire products.The
argument defining G,g,Q remains valid.For monotonicity one can project
any unwanted factor onto nonzero entry,and finiteness with fixed cost per
coordinate follows by preparing each tensor at single site and delivering its
legs.Subadditivity,error estimate for rounded multiplicities and limit
are unchanged.
For any exact identity with demand and all supplies now products of list tensors,
the expansion in (2) is still valid.One implements requisite
list products with graph wires and composes local maps term by term.
Consequently exposed support argument there gives nonnegative supporting
vector obeying (10) for all these identities,price on formal product
being dot product with its multiplicities.Choose support direction
with one on every binary wire and zero elsewhere.At this direction g
is sum of d's,by direct supply and old admissibility bound
on every power.Thus wire entries of supporting vector attain exactly
their individual upper bounds d.Local restrictions give monotonicity,and
the identities in both directions between listed tensor and its presentation
as product give additivity whenever all factors are listed.
Consider only finite site supports,padding other sites by trivial legs.There are countably many finite formats and binary tensors on any countable
set of sites.Exhausting tensors and their sites by finite lists and taking a
diagonal convergent subsequence yields simultaneous prices.Every coordinate
is bounded by transport from one of its own sites.Every required relation uses
only finitely many coordinates and passes to limit.This proves assertion
also on countable tables with every finite subtable admissible.Apply this to
the countable midpoint extension in this file before completion.Prices
extend to completion by taking limits of finitely many leg locations
in each tensor.The transport bound gives independence of approximations.
For relations using local maps at identified points,use same approximating
location for all legs at any one such point in entire relation.All the
axioms persist.
Thus for graph argument we may use as test spaces complete midpoint
spaces carrying such assignment P on all finite placements,with
lambda=1.This still covers every finite admissible wire table.For
limits it is useful to allow other scales.On finite connected list with a
spanning tree of total length L>0,(10) holds with lambda=L,even
if its initial scale was different.Indeed expand n copies of sum,
group by multiplicities n_j,and send word selector to all sites via
the tree at cost at most
Lceil( log(n!/prod n_j!)).Within this group single product
prod_j T_j^{otimes n_j} suffices in addition to selector.Every site
uses local permutations according to selector word and rejects invalid
selectors.This produces exact group sum.The original (10) charges
o(n) above largest group price for polynomial number of groups.
Now
sum_j n_j P(T_j)+L log(n!/prod n_j!)
<= nL log sum_j2^{P(T_j)/L}
by multinomial expansion.Divide by n to conclude.One may replace
L throughout by any positive upper bound,also if tree has length zero.
In particular homogeneous bound of (3) holds at every scale.
If exact tree has length zero all prices on that list vanish by transport.
### 5.2.Adding site at specified minimum
Fix any finite old list of sites with price P at scale lambda>0.
For nonzero tensor T on these and one new site o,define
B(T)=sup_{n>=1,l}1/n P(l(T^{otimes n})),
where l is single arbitrary functional on joint new-site leg of
the n copies,and outputs that are zero are omitted.Repeating closure
independently shows supremum is unchanged if powers are required to be
multiples of any fixed positive integer.Every extended price is at least
B(T) on T.There exists extension giving equality,as we now prove.
On any finite list of nonzero enlarged tensors T_i,including T,
and for nonnegative rational x_i with d x_i integral,define
b(x)=B(bigotimes_i T_i^{otimes d x_i})/d.
Homogeneity of B on powers follows by multiples observation.Independent
closures on common multiples make b superadditive.Adding one factor T_i
increases B by number between zero and
lambda log prod_v dim (T_i)_v,where dimensions range over its local
spaces.For lower bound isolate nonzero coordinate of that factor at
all sites.For upper bound expand all added copies in coordinates.
Each term leaves closure of other factors times local product vectors,
and (10) charges at most stated increment per copy.Thus b is Lipschitz
and extends to real nonnegative orthant as homogeneous concave function.
At strictly positive rational vector x,choose linear majorant u* y of
b(y) attaining equality at x.For instance apply sublinear extension
argument of §1 to -b on orthant,setting sublinear
upper bound to sum of corresponding coordinate increment bounds on the
negative part minus b on positive part.Sublinearity follows by
superadditivity and increment bounds,since cancellation of positive and
negative mass on any coordinate uses at most that increment.Explicitly,if
m_i=lambda log prod_v dim(T_i)_v and
c=y_++z_+-(y+z)_+=y_-+z_--(y+z)_-,
then b((y+z)_+)>= b(y_+)+b(z_+)-m* c.This proves required subadditivity of m* y_--b(y_+).Negate supporting minorant for this function at x to obtain u.The majorant
satisfies same individual bounds on u_i by testing small positive and
negative increments.For old tensor increment is exactly its old price
because it passes untouched through every closure.A local image relation
T_i-> T_j implies u_i>= u_j,by replacing small rational number
of copies of T_j per unit by T_i.Indeed b cannot decrease by that
replacement.A local map at new site is absorbed into closing
functional.Product identities give equality of corresponding sums of
coordinates by testing both replacements.
For relation T_i=sum_j T_j,expand nsigma copies of T_i in
the product with multiplicities nx,where 0<sigma<= x_i is rational
and n runs through common multiples of denominators.Under any closure,
a term with counts a_j has price at most
nu* x-nsigma u_i+sum_j a_j u_j by majorant.Applying (10) on
the old sites to full word expansion gives at most
nu* x-nsigma u_i+nsigmalambda log sum_j2^{u_j/lambda}.
For original mixed product supremum after division by n is b(x)=u* x,so entries obey
(10).Letting x tend to unit coordinate of T and taking convergent
subsequence gives same relations and equality u_T=B(T).Exhaust
finite lists as in §5.1 to obtain promised extension at scale lambda.
Apply this to T consisting of one binary wire from each of k specified
old points x_i to single new site.Its closures on t copies are all
binary arrays of k legs of dimension 2^t,even when some sites
coincide.Write
R_t(P,x)=max_{A!=0}P(A;x)/t;R(P,x)=sup_{t>=1}R_t(P,x).
We can therefore adjoin one site o with
sum_i d(o,x_i)=R(P,x),preserving all old prices simultaneously.Every
old point z gives reverse bound R(P,x)<=sum_i d(z,x_i) simply
by delivering all legs from z.
### 5.3.Uniform approximation of center cost
For each fixed k and epsilon>0,for all sufficiently large integers
t and all test spaces and k-tuples,
R_t(P,x) >= (1-epsilon)J_Y(x). (11)
The threshold need not be computed.Here is compactness proof including
the role of ambient space.
Suppose there are counterexamples t_j->inf.Scale each metric and price
by reciprocal of its tuple diameter,positive since collapsed tuple has
zero cost.The resulting price has possibly varying scale.We need only treat 0<epsilon<1 and tuples of positive diameter,since otherwise (11) is immediate.Use countable
list of labels consisting of original k labels and all midpoint recipes
obtained by finitely many midpoint operations on them.All distances are at
most one by joint convexity.Restrict prices to these formal labels by
grouping coincident legs.They are uniformly bounded at each fixed tensor by
transport.After passing to diagonal subsequence obtain limiting distances
and prices P_* on this list.On every finite sublist price axioms hold
with finite positive scale,for example its number of sites,by the
tree estimate of §5.1.This step avoids any assertion of uniform bounds on the
original scales.Also (3) passes to every fixed configuration.Let Z be the
completion of metric quotient of recipe list,with midpoint operation
extended by (4).All squared convexity conclusions of §4
apply.Since each fixed recipe gives candidate center in examples and
recipes are dense in Z,we have
limsup_j J_{Y_j}(x_j)<= J_Z(x_*),
where all data on left are now normalized.
We claim R(P_*,x_*)>= J_Z(x_*).Apply §5.2 on each initial finite sublist
containing original tuple,adding one site at sum R(P_*,x_*).
This number only uses prices on original labels.By further diagonal
subsequence new site's distances to every old label converge,being
bounded by its given sum plus one.To ensure ambient midpoint space for
this comparison,extend each of finite tables first to include all finite
midpoint recipes using new point as well.This is possible since (10)
at its finite scale implies (1) after dividing distances by that scale,so
the midpoint construction of §§1–2 applies,followed by rescaling.
Take same subsequence for all these extra distances,which are bounded
by joint convexity.The limiting table satisfies (3),since this is homogeneous
and closed.Quotient and complete to get complete midpoint space with
squared convexity containing Z and new point o.
The embedded Z is closed and geodesically convex by its prescribed
midpoints,uniqueness,and completion.
Project o to nearest point p in  Z.Existence follows since the
midpoint inequality (8) makes any minimizing sequence Cauchy.Applying (9)
to segment from p to any w in  Z,using minimality at p,then
dividing by positive segment parameter and letting it decrease to zero,
gives
d(o,w)^2>= d(o,p)^2+d(p,w)^2.
Thus J_Z(x_*)<=sum_i d(p,x_{*,i})<= R(P_*,x_*),as claimed.
Finally for any fixed a>=1 and nonzero 2^a-cubical tensor A,
pad floor( t_j/a) copies of A to local dimension 2^{t_j}.
The padding has local left inverse.Additivity and convergence give
liminf_j R_{t_j}(P_j,x_j)
>= P_*(A;x_*)/a .
Take supremum over A,a.This contradicts claimed failures of
(11),since J_Z(x_*)>= 1 by diameter normalization.
## 6.Tangent cones and simultaneous centering
We work in any complete metric space with midpoints satisfying joint distance convexity (5) and squared convexity (9),equivalently using their midpoint versions and bisection.For finite random point X,barycenter b=bar X minimizes E d^2(X,b)=v(X).The squared midpoint inequality makes every minimizing sequence Cauchy and gives uniqueness.Testing minimality along [b,z]_s in (9),dividing by s>0 and letting sdownarrow0 gives
E d^2(X,z)>= v(X)+d^2(b,z).
Thus 2v(X)<=E d^2(X,X') for independent copy X'.
### Cone products
A cone here is such space with tip 0,norm \|U\|=d(0,U),and dilations tU for t>=0 composing multiplicatively,with 1U=U,0U=0.We require product
K(U,V)=(\|U\|^2+\|V\|^2-d^2(U,V))/2
to be homogeneous separately in each argument.In particular \|tU\|=t\|U\|,and triangle inequality gives |K(U,V)|<=\|U\|\|V\|.We also have
|K(U,Z)-K(U,V)-K(W,Z)+K(W,V)|<= d(U,W)d(Z,V).
Indeed squared midpoint bound at midpoint of U,V,tested at W,Z,and triangle inequality between W,Z give
d^2(U,V)+d^2(W,Z)<= d^2(U,W)+d^2(V,Z)+d^2(U,Z)+d^2(V,W).
Interchanging V,Z gives other sign.Thus absolute difference is <=(d^2(U,W)+d^2(Z,V))/2.Subdivide UW,ZV into n,m equal parts and sum over all pairs of parts.The differences telescope.Take n/m-> d(U,W)/d(Z,V),with zero distances immediate.In particular K(U,*) is \|U\|-Lipschitz.
For b=bar X in cone,minimizing on ray tb gives
E K(X,b)=\|b\|^2;v(X)=E\|X\|^2-\|b\|^2,
;E K(X,Z)<= K(b,Z)
where last assertion follows from variance inequality.Thus tip centering is equivalent to E K(X,Z)<=0 for all Z.For M=[U,V]_{1/2} these identities give \|M\|^2=(\|U\|^2+\|V\|^2)/2-d^2(U,V)/4,since M minimizes two-point average by triangle inequality.By bisection (9) is equality for z=0.Write Uoplus V=2M.Then
\|Uoplus V\|^2=\|U\|^2+\|V\|^2+2K(U,V);
K(Uoplus V,Z)>= K(U,Z)+K(V,Z).
### Tangent construction
At any point b in original space use representatives U=(u,a),a>=0,with U_s=[b,u]_as for small s>0.The pseudometric
d_0(U,V)=lim_sdownarrow0d(U_s,V_s)/s
exists by (5),since ratio decreases as s decreases.Quotient by zero distance and complete.Multiplying a by t>=0 gives dilations multiplying distances by t.The tip has a=0.The map log_b u=(u,1) contracts distances and preserves distances from b.For p,q!= b comparison cosine
(d^2(b,p)+d^2(b,q)-d^2(p,q))/(2d(b,p)d(b,q))
is nondecreasing as either point moves towards b along its segment by (9).Its limit on approaching b on both segments is therefore independent of their positive relative speeds.This proves separate homogeneity of resulting product,extended by continuity including zero vectors.
For two representatives let m_s=[U_s,V_s]_{1/2} and Z(s)=(m_s,1/s).For 0<t<s,(5) bounds both distances from Z(s)_t to U_t,V_t by t d(U_s,V_s)/(2s).By midpoint inequality,
d_0(Z(s),Z(t))^2<= d^2(Z(s)_t,m_t)/t^2
<=1/4(d^2(U_s,V_s)/s^2-d^2(U_t,V_t)/t^2).
The limit of Z(s) is midpoint by bounds on both endpoint distances.Testing original midpoint inequalities at parameter s and dividing distances by s gives both inequalities in limit.Indeed each distance to moving midpoint after division bounds corresponding d_0 distance from above,and distances on right between fixed representatives converge after division.Joint convexity extends midpoints to completion.Thus tangent space is cone of required kind.
If b=bar X,then log_b X is tip centered.In fact [b,X]_s still has barycenter b,since its root mean squared distance to every test point is >=(sqrt(v(X))-(1-s) sqrt(v(X))).Apply variance inequality at test U_s,divide by s^2,and take limit,then use density.Also for any chosen base b,if x=bar Y,then
E K(log_b x,log_b Y)>=\|log_b x\|^2
by contraction and original variance inequality at b.
### Perpendicular projection
In cone let e be unit,t>0,and k=K(X,e).For P_s=[te,X]_s squared radius identity above and d(te,P_s)=s d(te,X) give K(P_s,e)=t+s(k-t).Thus
d^2(P_s,(t+- s)e)=s^2(d^2(te,X)+1mp2(k-t)).
In tangent cone at te,outward and inward radial units E,-E therefore have products k-t,t-k against log_teX.By homogeneity and completion their products are opposite against every point.
The product with E is additive under oplus by using also -E.For signed radial multiple A,(Voplus A)oplus(-A) consequently has norm \|V\| and product >=\|V\|^2 with V.It equals V.Applying product inequality to this inverse gives exact additivity against every test when adding A.Thus subtracting K(V,E)E yields its perpendicular component in closed convex cone E^perp={Z:K(Z,E)=0}.Pair products split into products of real coordinates plus products of perpendicular components.
Write log_teX_i=(k_i-t,U_i),k_i=K(X_i,e).From norm preservation and distance contraction,
\|U_i\|^2=\|X_i\|^2-k_i^2;
K(U_i,U_j)>= K(X_i,X_j)-k_i k_j.
If te is barycenter under probabilities p'_i,logarithms are centered so U_i are tip centered at these weights by testing perpendicular directions.Moreover sum p'_i k_i=t.
### Simultaneous centering
Let D be self-adjoint in langle u,vrangle_mu=sum_imu_i u_i v_i on finite index set with positive masses mu_i,with D_ij>=0 for i!= j.Call probabilities p admissible if
sum p_i k_i=0 => langle k,Dkrangle_mu<=0.
Allow zero probabilities.For any nonempty finite family of admissible probabilities take supremum of
J(X)=sum_ijmu_i D_ij K(X_i,X_j);
sum_imu_i\|X_i\|^2=1
over all cones and lists tip centered for some family member.If positive,supremum is attained and every maximizing list is centered for every member.
Indeed supremum is finite by norm bounds.Take maximizing sequence centered at one fixed member after subsequence.In each cone form all countably many expressions from tip and list using midpoints and nonnegative rational dilations.Each expression has uniformly bounded radius,so diagonal subsequence gives limits of all pair distances.Quotient limiting pseudometric and complete.Midpoints and rational dilations descend and extend by continuity with their metric inequalities and identities.Real dilations follow by d(sV,tV)=|s-t|\|V\|.Centering passes by product tests on all expressions and then by density.The limiting cone and list attain supremum.
If langle k,Dkrangle_mu>0,every admissible probability pairs with k with same strict sign.Indeed v=|k| coordinatewise also gives strictly positive form by off-diagonal signs.Choose sign of k giving langle v,Dkrangle_mu>=0.The segment from v to this signed vector has strictly positive form.Each admissible probability pairs positively with v and cannot vanish on segment.
Suppose maximizer centered at p has nonzero barycenter te at another member p'.Then sum p_i k_i<=0<sum p'_i k_i,so langle k,Dkrangle_mu<=0.Perpendicular projection gives list centered at p' with
J(U)>= J(X)-langle k,Dkrangle_mu>= J(X)>0.
Here diagonal entries give equality in projection formula.The weighted squared norm drops strictly.Rescaling gives contradiction.
Finally let positive maximum be lambda.If one of these centering laws omits index i,varying X_i freely preserves that centering.Thus J-lambda sum_jmu_j\|X_j\|^2 is maximal there by homogeneity.When lambda>D_ii,for all V
lambda K(X_i,V)>=sum_jD_ijK(X_j,V),
;with equality at  V=X_i .
Indeed X_i maximizes 2 sum_{j!= i}D_ijK(X_j,V)-(lambda-D_ii)\|V\|^2.For b_i=sum_{j!= i}D_ij>0 this makes it barycenter of neighbors multiplied radially by b_i/(lambda-D_ii) with probabilities D_ij/b_i.Apply barycenter product identities.If b_i=0 it is tip.
## 7.Directed comparison
### Operators
In walks.md §6 notation choose uniform slot then length law pi,giving law p.Short words (n<= K=15) have n+1 fair bits: end then turns.Merged long words (mass p_*) have eight equal virtual classes.Average (bar) over independent frame f,writing s for multiplication by its signs and sigma for within-slot correlations.
In real L^2(p),let G,H resample in same,respectively uniform other slot;T=sGs,R=sHs,T_0=Tbar,Rbar=0.Thus G^2=G,GH=HG=H,H^2=(G+H)/2,likewise for T,R,with zero cross-products by balance.Put
(M_1,M_2,M_3,M_4)=(G+T,G-T,H+R,H-R).
These are symmetric Markov kernels.All same-slot densities below are relative to G.Use exact decimals
beta=.011549277;chi=.071928614;rho=1-beta;g=2/3;a=rho-g,
C=.111240088,D=.560297951,z=.011625615;
tau=(1.003997242,.983090948,1.015797472,.967802068).
Use groups 1,...,8 (8 for lengths above seven),row and column lengths n,m,slot colors d,b.Tag word i by its first l_n color increments out of slot (bits 0,1 for increments 1,2,high bit first),with widths (1,2,3,3,3,2,2,0) by group.At fixed length in every frame tags alpha_i are uniform with signs balanced within each (two first ends per color string).
Specify symmetric tables Delta,J_d (write J_d also for its entries).Use lower triangles with diagonal in row order on (length,tag),lexicographic,per color 0,1,2.Outside stated ranges use zero. data reads signed big-endian int32 after base85 then zlib;data24 reads signed big-endian int24 same way (used for cc,sk,ray). dw,dirF use data in billionths. psi,theta,fs (int32),pulse (int24) and codes (int16 differences,cumulatively summed) are byte-plane transposed before zlib (datap: all first bytes,then second,etc.),then base85.

* Delta^d through seven: cc in 10^(-7) units by data24 (2223 entries).Delta_8=0 in this geometry table.
* Walk table Delta^w (walks.md §6 only,never in operators below): dw in billionths,117 entries in (d,m,q) order,m=1,...,8,q below tag count of m;exact-eight special pairs (d,8,m,0,q) and (d,m,8,q,0) read it,as does n=m=8 diagonal.Elsewhere Delta^w=Delta^d through seven.
* J_d through four: pulse in 10^(-8) units by datap (513 entries,per color lower triangle over rows (n,p),n<=4,p>=1),completing tag-zero entries by zero row and column means at each length pair.
Use psi in billionths for psi_n,centering entry one for zero pi mean,theta in billionths in (color,group,tag) order subtracting group averages.Thus phi_j=psi_m+theta_bj has zero p-mean and bar(theta_{bj)}=0 per word.With density multipliers put
P=J_d M_2+aG+gH-(a-chi+Delta^d)T-gR;Cc=(C+phi_j)M_1+(D+2phi_j)M_3.
Write r_di=sum_mpi_mE_{alpha_j|m}Delta^d_ij,r'=sym(r_di),b'=sym((2rho-chi+r_di)phi_j),sym averaging with transpose (swap (d,i) and (b,j)).Then
Lc=P+sym((rho I-P)Cc)=J_d M_2+sum_j u_j M_j+tT+lR,
;t=Cr'-Delta^d+b';l=Dr'+2b'.
Indeed (J_d M_2)Cc=0 by centering and tag balance,Delta^d T kills slot constants,and left multiplication by it scales rows of T,R by r_di.Also rho I-P kills phi_j(G+2H) (constant down columns) and scales rows of phi_j(T+2R) by 2rho-chi+r_di by balance.The base algebra gives
u_1=rho C+chi(1-C)/2;u_2=a+gC-gD/2-u_1,
;u_3=(rho-chi/2)D;u_4=g-gC+gD/2-u_3.
Write W=sum u_jtau_j M_j,X'=sum (u_jtau_j^2+epsilon_j) M_j,with 10^9epsilon=(5,5,5,5).Using coefficients in order G,H,T,R,put
s_0=2(W_G+W_H)/rho-1;e=(X'_G+X'_H)/s_0-rho;h=X'_T/s_0;b_*=h/rho^2.
For 12 and 34 let u,u' be their masses,v,v' their slopes,m_0=u+u',c=(uv+u'v')/m_0,g_0=(v-v')/m_0.Put U_+=u+b_0,U_-=u'-b_0+j where (b_0,j)=(t/2,J_d),(l/2,0) respectively.Set D_0=m_0 j_0^2/((m_0+j)E j_0^2) (positive denominators and U_+- by script).Choose symmetric j_0:

* For 12 through length three average squares over colors and ordered tag pairs given both lengths and exact common prefix length (av,cnt;last key is shorter length minus common length): with arc0 (base85 then zlib to signed big-endian int16 triples in triangle order,one per pair,component d),D_0=cnt z_d^2/av and sign sgn z_d,i.e. signed root s_12=sgn(z_d) sqrt(D_0).For other 12 pairs take s_12=(-1)^a (square one),bit a at q(q+1)/2+p of flip (base85 then zlib then little endian,low bit first;triple indices p<= q in theta order from zero).Then add c12 contrast: for group pairs i<= j and b=0,1,c12 in 10^(-4) units (signed big-endian int16 after base85 then zlib,72 entries,(i,j,b) order) times basis vector ((1,-1,0)/sqrt2,(1,1,-2)/sqrt6)_b at shared color (same addition on transposing groups),and renormalise: for i,j<=3 divide by root mean square of s_12 over colors and ordered tag pairs in exact common-prefix class above,else per tag pair over colors,so each class mean of s_12^2 is one;D_0=s_12^2,sign sgn s_12.
* For 34 use ordered pairs: j_0 before contrasts is ray[x]+ray[y]+ray2[x]-ray2[y] (ray integers by data24,same triple order;ray2 in units of 1000,signed big-endian int16 after base85 then zlib).Average squares over cyclic color rotations and independent uniform tags with orientation-wise denominators: ms_+[i,j] sums j_0^2 over ordered group pairs at successive colors,ms_-[i,j] is reverse orientation (ms sums;swap for reverse),and each orientation is normalised by its own ms (a pooled denominator would be wrong when ray2 is nonzero).Then add c34 contrast: for ordered group pairs i,j and b=0,1,c34 in 10^(-4) units (128 entries,(i,j,b) order,same unpacking as c12) times same basis at first-slot color,and renormalise per (i,j,orientation) so E[s_34^2]=1 over rotations and tags;D_0=s_34^2,sign sgn s_34.
The contrast coefficients are exact decimals on 10^(-4) grid and basis vectors are exact reals;certify.py evaluates s_12,s_34 in floating point,asserts frame-mean residuals below 10^(-12),and asserts every margin below at floor with slack over computed value,so float evaluation of irrational basis cannot flip checked inequality.
Hence bar((m_0+j)D_0)=m_0 at fixed words by §6 of walks.md (same end through three gives uniform ordered pairs in indicated prefix class by fair swaps;opposite ends give mixture of these classes;across slots tags are independent given colors).Put
 w=sgn(j_0)g_0 sqrt(D_0uu'U_+U_-);W_+-=cU_+-+- w;X_+-=c^2U_+-+-2cw+g_0^2D_0uu'U_mp+5*10^(-9).
Then U_+- X_+--W_+-^2>0 is checked in floating point at floor with slack (pair determinant margin below).The W sum changes by cj,X sum in frame mean by c^2jbar (variance term unchanged in mean).Put r_T,r_R=4(W_+-uv)-2cj respectively,b_T=X_+-X_- -uv^2+u'v'^2 for 12.Below c denotes 12 value.Weighted kernel sums give Lc for U and
 W'=W+cJ_d G+(r_T T+r_R R)/2;bar(X'')=bar(X')+bar(D_f);D_f=b_T T+c^2J_d G
for W and averaged X by cross-slot sign independence.Changes preserve row sums by centering and tag balance (for X'' after averaging,sufficient on frame-independent lists).Use actual lengths for correlations and Haar functions.Let F have symmetric density on lengths n,m<=8
F(i,j)=sum_{k=0}^{min(n,m)} f_nm,k{1}_{i_{1:k}=j_{1:k}}(-1)^{i_(k+1)+j_(k+1)},
with 10^9 f_nm,k entry k (from zero) of fs in billionths (156 entries,(min(n,m),max(n,m),k) lexicographic order).Thus opposite ends give -f_0,full overlap gives sum,divergence after t turns gives sum_{k<= t}f_k-f_(t+1).Additionally use directed long pairs f_1,m,k=f_m,1,k for m=8,...,15,k=0,1,given by first 16 dirF entries in billionths (k=0 row then k=1 row,m increasing;constants,not formulas in h);all unlisted entries vanish.The last dirF entry is l_0 subtraction constant below.It kills length functions in each slot by averaging bit k+1.
Use also F' with same formula,adding to f_nm,k entries sk in billionths by data24 for 8>= n>m>=1,0<= k<= m in lexicographic order (112 entries),subtracting on transposing lengths.On directed long pairs F' is zero on transpose (1,m) and doubles coefficient on longer row (m,1),for every m=8,...,15,k=0,1.Thus F'-F is skew-adjoint and still kills length functions.In coef,extra,last flag 1 selects F'.
### Claim and source tests
Write x_M,w_M,y_M for E_p,f sum_j M(i,j)K(*,*) on pairs (X_i,X_j),(X_i,Y_fj),(Y_fi,Y_fj),respectively.For lists in complete cone of §6 with X tip-centered under p,put B=zG+hT_0+F.We claim
J=2rho w_I-(rho+e)x_I+x_B-rho y_I+y_P<=0. (12)
Define
E=(rho+e)I-hT_0-F;A=(X'_G-s_0 z)/(rho+e-z);A_H=X'_H/(rho+e-z),
U_c=(bar(D_f)-s_0 F')E^(-1);U=AG+A_H H+U_c+(d_ppsi_n-psi_m)(G+2H);Q_f=2W'-rho(U+Cc).
Here d_p=(rho+e)/(rho+e-z).In particular U_c kills slot constants in both directions,and U((rho+e)I-B)=bar(X'')-s_0 B-s_0(F'-F)+(rho+e)(psi_n-psi_m)(G+2H): B acts on constants by z and on psi by zero.Set q=2W-rho(A+C,A_H+D,C,D) in base coordinates (starting at 0).Put d_0=max|Delta^d_ij|,f_*=max_nm sum_k|f_nm,k|.The script checks
0<chi<.1;.27<a;|J_d|<.07;d_0<.1;Delta^d<chi;C+D<1,
and,writing p_psi=max(|psi|,|phi|),checks p_psi<min(C,D/2),C+D+3p_psi<1 and positivity of u_j,tau_j,A,A_H,C,D,s_0,e,h,z,rhobeta+e-z,and
z+hsigma+F>0;z+h+f_*<min(rho+e,3h);
min(A-d_*,A_H/2)>(1+d_p)p_psi;|A-A_H/2|+d_*+3(1+d_p)p_psi<s_0,
q_1n-2rhotheta_bj>|k_R|;d_*=max|l_0|/(rho+e-z),
where q_0n=q_0-rho d_ppsi_n,q_1n=q_1-2rho d_ppsi_n.Thus
Q_f=(q_0n+2cJ_d)G+q_1nH+k_T T+k_R R-rho U_c-rhotheta_bj(G+2H);
k_T=q_2+r_T-rhophi_j;k_R=q_3+r_R-2rhophi_j.
For long classes use z>h/7.Thus P,B are nonnegative.On slot-centered lists E=(rho+e)I-B,and B has norm at most its row mass z by symmetry.Thus E>0,also on slot constants.
Let sigma_d be sign correlation conditional on slot color d and both tags,for each short overlap class (walks.md §6).Brackets average over uniform d and tags with their joint law for class;e.g. [b_Tsigma_d+c^2J_d] includes tag dependence of b_T.Use l_0=s_0 F'-[b_Tsigma_d+c^2J_d] through seven (no l_0 formula at length eight,despite support-eight F),-max|b_T| otherwise (maximum over colors and tags at fixed groups),subtracting another last-dirF constant in latter case for groups 1 and 8 in either order.Thus max|l_0| bounds absolute numerator density in U_c.Use b=k_Tsigma_d through seven when |sigma_d|=1 (sign product then forced),-|k_T| otherwise,checking all possible colors and tags.Since this numerator kills slot constants,right multiplication by E^(-1) uses geometric series in B/(rho+e),bounding density of U_c by d_*,so U>=0 entrywise.The script checks
(rho+e)(q_0n+2cJ_d+b-rhotheta_dj)+rho l_0>rho d_* z.
Indeed (rho+e)U_c=bar(D_f)-s_0F'+U_c B,so this gives nonnegativity on same-slot pairs;other slots use q_1n check.
### Admissibility
The scalar matrix of (12),each layer of mass one,is
Dc=\begin{pmatrix}B-(rho+e)I&rho E_f\rho E_f^*&P-rho I\end{pmatrix}.
On constants it has entries (z-rho-e,rho;rho,0),on centered slot constants (z-rho-e,rho;rho,-1);mean-zero frame fluctuations of these Y spaces have eigenvalues 0 and -1,respectively.The latter two-by-two block is negative definite by rhobeta+e-z>0.It remains to prove negativity on within-slot centered lists.This will give positive index one and admissibility of both layer laws (restricting either constant coordinate to zero).
Use (color,group,tag) coordinates with wt (group probability per tag,suppressing common third).On functions here times frame sign,rho I-P acts by
 A_s=rho I+L_s;L_s(d,n,alpha_i;b,m,alpha_j)=\begin{cases}a-chi+Delta^d_ij+J_d&d=b,\\g/2&d!= b.\end{cases}
On unsigned tag contrasts within each length and slot it acts by A_d=rho I-J_d,interpreting kernels by densities.Indeed signs cancel in pairs and balance within tags,and J_d kills length functions.Elsewhere on slot-centered lists it acts by rho I.Absolute row sums for L_s,J_d are below rho-10^(-4),rho/21 respectively by script.Thus N=(rho I-P)^(-1) exists here,correcting I/rho by -A_s^(-1)L_s/rho,A_d^(-1)J_d/rho on these respective spaces.
Signed cross blocks average to zero by independent signs.Thus Schur block is -B_* where subscript d takes diagonal color blocks:
 B_*=E-rho^2Nbar=eI+[v_dsigma_d-rho T_d]G-F;v_d=rho(A_s^(-1)L_s)_d-h;T_d=A_d^(-1)J_d.
Test also each Y law given by row i of Q_f over uniform frame,normalized by its frame-independent mass q_0n+q_1n.First omit last,theta_bj(G+2H) term only.The resulting unnormalized density (0,Q_f^*delta_i) (delta_i unit mass density,Q_f temporarily so shortened) is orthogonal to nullspace by constant row mass.Positive inverse quadratic form suffices for admissibility: modulo nullspace its inverse image spans positive line,so form on hyperplane orthogonal to density is nonpositive by index one.The two slot modes contribute 3C_+(n) (since q_0n-q_1n/2=q_0-q_1/2) by displayed two-by-two matrices (squared Y norms (q_0n+q_1n)^2,2(q_0-q_1/2)^2),where
3C_+(n)=(rho+e-z)[(q_0n+q_1n)^2/rho^2-2(q_0-q_1/2)^2/(rhobeta+e-z)].
On remaining space Q_f=K_f+J_0,where K_f=k_T T+k_R R+2cJ_d G,J_0=-rho U_c.Block inversion subtracts diagonal at delta_i of
bar(Q_f N Q_f^*)+rho^2bar(Q_f N) B_*^(-1)bar(N Q_f^*)
=bar(K_f N K_f^*)+Z B_*^(-1)Z^*-J_0 E J_0^*/rho^2,
;Z=rho bar(K_f N)+J_0 E/rho,
by expanding with rho^2Nbar=E-B_* (operators here extended by zero on slot constants).Retain credit from last term: J_0 E J_0^*/rho^2=N_0 E^(-1)N_0^* with N_0=U_c E.For u=rho+e let P_7 project orthogonally in each slot onto contrasts within lengths 1 through 7.Both N_0 and its adjoint kill length functions by sign balance,centering of J_d and prefix formula.Take D_7=P_7 N_0 P_7/u.Expanding (N_0-D_7 E)E^(-1)(N_0-D_7 E)^*>eq0 gives lower bound N_0D_7^*+D_7 N_0^*-D_7 E D_7^* for this term before negation.On diagonal through seven this gives D_7(2uI-E)D_7^* because there each cross term has diagonal equal to that of uD_7D_7^*;above seven it gives zero.Here K_f has signed density K_s (k_T on diagonal blocks,k_R/2 elsewhere),unsigned 2cJ_d and is zero elsewhere.Thus
 Z=[w_dsigma_d+2crho T_d-c^2J_d]G+s_0 F';w_d=rho(K_s A_s^(-1))_d-b_T.
Restore column density -3rhotheta_bj,orthogonal to signed functions.Its centered slot projection and within-slot residual have frame mean zero at each word (uniform colors and tags),still true after applying N to latter since T_d outputs tag contrasts.Thus no Schur cost or null component.Direct inverse cross terms vanish by frame means against fixed terms,sign balance and zero row-variable tag means of J_d (sum columns in tag coordinates first,then average uniform row tag at fixed color).Inverse cost on slot fluctuations and unsigned contrasts is bounded by 1.05/rho times squared norm by row bound,hence by 3 tax=3.15rho sum_x wt[x]theta_x^2.
The diagonal at delta_i is three times conditional diagonal density;certify.py checks conditional form.For each group i its diagonal cost before D_7 credit is 1.05 tax with tax=rho sum_x wt[x]theta_x^2 (the 1.05/rho row bound above,in conditional units),plus diagonal contribution of bar(K_f N K_f^*) summed over states of group i with their tag weights.Require this cost plus H_n,conditional diagonal density of Z B_*^(-1)Z^*,less D_7 credit c_n of next section (zero for n>=8),to be below C_+(n) for each length n (group min(n,8)),with long-group analogue checked separately.All quantities are evaluated in floating point and asserted at floors with slack below.
### Finite blocks
On length functions within centered space B_*=eI,Z=0 by balance.For long words T_0 has eigenvalue p_*/7 on contrasts of eight classes (mass p_*/8 times 1+1/7),zero on their orthogonal complement in this block,and diagonal density 1.Here v,w denote color averages.The script checks e+v_88p_*/7>0 and uses H_n=w_88^2(p_*/7)/(e+v_88p_*/7).
On short words take within-slot orthonormal Haar functions at length n,depth 0<= k<= n,prefix u of length k: sqrt(2^k/pi_n){1}_{i_{1:k}=u}(-1)^{i_(k+1)},zero at other lengths.They span contrasts by dimension.For fixed prefix correlation operator has matrix D_pi R_k D_pi with D_pi=diag(sqrt(pi_n)),indices max(k,1)<= n<= K.With l=min(n,m),b(0)=0,b(k)=k+1 for positive k,
R_k(n,m)=sigma_nm,1/2^(l+1)+sum_{t=k}^(l-1)sigma_(nm,t+2)/2^(t+2)-sigma_{nm,b(k)}/2^(k+1).
Indeed outside prefix signs cancel,inside subtract mass at first differing bit k+1 from agreement (indices 0 opposite ends,1 full overlap,t+2 divergence at turn t+1).The same formula uses full brackets above for B_*,Z replacing sigma;F uses F_k=2^(-k)f_nm,k (likewise for F').With same diagonal factors matrices of B_*,Z use respectively
M_k=e diag(1/pi_n)+R_k([v_dsigma_d-rho T_d])-F_k;Z_k=R_k([w_dsigma_d+2crho T_d-c^2J_d])+s_0F'_k
(entrywise;apply R_k formula after indicated class-wise averages including v,w factors,as in cf;tags are implicit inside brackets).Squared projection of within-slot delta on its one prefix per depth is 2^k/pi_n,so H_n=sum_{k=0}^n 2^k[Z_k M_k^(-1)Z_k^t]_nn.
For c_n through seven take i,j from max(k,1) through seven.Set v_j=pi_j(R_k([b_Tsigma_d+c^2J_d])_nj-s_0 F'_k(n,j))/u.The same basis calculation gives
c_n=sum_{k=0}^n2^k sum_i,jv_i v_j(udelta_ij/pi_i+h R_k(i,j)+F_k(i,j)).
Indeed v is Haar density row of D_7 with column weights,middle matrix represents 2uI-E after removing D_pi factors.This credit is computed exactly (I7).
certify.py solves for densities A_s^(-1)L_s,A_s^(-1)K_s^*,T_d by dense Gaussian elimination with partial pivoting in floating point,checking residuals below 10^(-11);symmetrise Haar matrices M_k.Cholesky pivots of every M_k in descending length order are asserted positive (minimum pivot above 0.0023),H_n is formed by solving M_kX=Z_k^t,D_7 credit c_n is evaluated by displayed formula in floating point (I7 values printed),and pole margins are asserted at floors: minimum margin above 2.8e-06 (computed 2.905*10^(-6)),long margin above 0.032.The Q_f source margin,checked in equivalent minimum-over-branches form of displayed inequality,is asserted above 1.8e-07 (computed 2.148*10^(-7)),and remaining finite checks (class positivity,pair determinants,row sums,pulse bounds including a-f+J_d>0 for n,m<=4,special-pair f range,abar>nu) are asserted positive,tight ones at floors in CONFIG,with margins printed by script.Thus B_*>0 and all margins are positive.
### Proof of (12)
Suppose (12) fails.Maximize J at x_I+y_I=1 centered for either layer or any of normalized rows.By §6 a maximizer of value lambda>0 is centered for all these laws.In particular w_{Q_f}<=0 by testing row i at X_i.Both layer diagonals are negative by density bounds (on Y diagonal of P is <=(chi+d_0<rho)).Each entry can vary preserving other layer's centering.Thus §6 gives for any test point V
(rho+e+lambda)K(X_i,V)>=(B K(X_*,V))_i+rho E_f K(Y_fi,V),
(rho+lambda)K(Y_fi,V)>=(P K(Y_{f*},V))_i+rho K(X_i,V),
with equality testing each entry at itself.Those equalities give
E_X=(rho+e+lambda)x_I-x_B-rho w_I=0,E_Y=(rho+lambda)y_I-y_P-rho w_I=0.
Test instead at X_j,Y_fj with weights U^*(i,j),Cc(i,j) respectively,and average rows and frames.Using symmetry of product and U((rho+e)I-B) above (both skew terms pair to zero with symmetric cone product) gives nonnegative
U'=x_{X''}-s_0 x_B+lambda x_U-rho w_U;
V'=(rho+lambda)y_Cc-y_PCc-rho w_Cc.
On each pair of kernel M_j,use X_j d_X^2+U_j d_Y^2>= W_j F_XY by determinant bound and four-distance inequality of walks.md §5 (both signs by reversal).Here subscripts on weights refer to three pair-specific coefficients,not list entries.Sum over four kernels.Dividing sum by two and expanding gives
Rc=(X'_G+X'_H)x_I+rho y_I-2(W_G+W_H)w_I-x_{X''}-y_Lc+2w_{W'}>=0.
Cancel using row sums,y_M=y_{sym(M)} for both M=Cc,PCc by symmetry of product,and definitions of Lc,Q_f:
0<=Rc+U'+V'-s_0E_X-E_Y-w_{Q_f}=lambda(x_U+y_Cc-s_0x_I-y_I).
But x_G+2x_H<=0 by source centering.Hence x_U<=(|A-A_H/2|+d_*+3(1+d_p)p_psi)x_I and y_Cc<=(C+D+3p_psi)y_I by Cauchy on Markov kernels and density bounds.This makes right side negative,a contradiction.
