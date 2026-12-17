# Wire duality and geometry

Use binary arrays. Logs are binary except ln.

## 1. Wire sums and a finite dual

Use a finite set of sites. A wire of integer width $b\ge0$ supplies the equality array on two $b$-bit arguments, one at either end. All results about arrays use $\mathbb F_2$. A local map is an arbitrary array on the incident supply arguments and the demanded arguments of one site. A product of local maps summed over supply labels implements the array on the remaining arguments. Wires with equal endpoints can be handled within that site. Unused demanded bits can be set to zero at both ends. Packets with the same endpoints can be concatenated, and a path carries an equality by imposing equality at internal sites. Sums of implementations below are ordinary array sums, with no requirement of disjoint supports. These operations compose by distributing finite sums.

A vector of demanded widths $A$ has one coordinate per unordered pair of distinct sites. We say $D\leftarrow(S_1,\ldots,S_k)$ if the product of wires $D$ is implemented by a sum of $k\ge1$ terms using respective supply vectors $S_j$. Multiple edges may be aggregated by adding widths. Call a nonnegative vector $d$ **admissible** if every such exact identity satisfies
\[
d\cdot D\le \log\sum_j 2^{d\cdot S_j}. \tag{1}
\]
In particular paths give the triangle inequality. The entries of $d$ are interpreted as pseudodistances.

Fix a connected supply graph, with edge prices $l_e\ge0$, allowing parallel edges with separate labels. For each integral demand $A$ let $G(A)$ be the infimum of $\log\sum_j2^{l\cdot S_j}$ over all implementations from this graph. In this cost the supply vector uses the individual edges. This choice of scalar cost allows a separate implementation inside each summand. Concatenating two independent sums adds their costs. Thus $G$ is nonnegative, increasing in each coordinate by pinning, and subadditive. It is finite by routing on paths. For real $x\ge0$ set
\[
g(x)=\lim_{n\to\infty}G(\lceil nx\rceil)/n .
\]
The sequence in the numerator is subadditive, so dividing $n$ into blocks of any fixed size and a remainder proves the limit equals the infimum. The path bound gives
$ |g(x)-g(y)|\le C\|x-y\|_1$
for a fixed maximum path cost $C$. Integer homogeneity follows by subsequences, hence rational homogeneity and then real homogeneity by continuity. The extension $g(z)=g(z_+)$ to all vectors is sublinear.

**Dual claim.** For each $x\ge0$ there is an admissible $d$, with $d_{uv}\le l_e$ on every supply edge $e=uv$, for which $g(x)=d\cdot x$.

First, for any exact identity as in (1) and any $v\ge0$,
\[
g(v+D)\le\log\sum_j 2^{g(v+S_j)}. \tag{2}
\]
Expand $n$ copies of that identity. For a particular branch word let $n_j$ be its multiplicities. Implement separately the demands $\lceil n_j(v+S_j)\rceil$ at costs within one of their infima, in addition to the local maps of the word. Their sum supplies at least the needed $\lceil nv\rceil$ and every supply of the word, so pin off any excess. The cost for this word is at most
$\sum_j n_j g(v+S_j)+o(n)$
uniformly over the multiplicities. Indeed each of finitely many errors is at most $\epsilon n_j+O_\epsilon(1)$. Sum the exponentials over words, take the log and divide by $n$. The product formula for the word sum gives (2).

Let $Q=\{p:p\cdot z\le g(z)\text{ for all }z\}$. It is compact since coordinates are nonnegative by testing negative unit vectors and bounded by the path bounds. Its support function is $g$. To see this, prescribe $f(x)=g(x)$ on the line through $x$ and extend linearly one dimension at a time under the upper bound $g$. The allowed values at a new vector $w$ range from $\sup_y(f(y)-g(y-w))$ to $\inf_y(g(y+w)-f(y))$, over the old subspace. Subadditivity orders the endpoints and homogeneity verifies the extension. The zero vector needs no initial prescription.

Choose $d\in Q$ maximizing $d\cdot x+\epsilon\|d\|_2^2$, $\epsilon>0$, and let $u=x+2\epsilon d$. Then for every $p\in Q$,
\[
p\cdot u\le d\cdot u-\epsilon\|p-d\|_2^2 .
\]
Consequently
\[
d\cdot z\le g(nu+z)-n g(u)
\le d\cdot z+\|z\|_2^2/(4n\epsilon).
\]
Substitute $v=nu$ into (2), subtract $n g(u)$ and let $n\to\infty$ to prove (1) for this $d$. A subsequential limit as $\epsilon\downarrow0$ remains admissible by closedness of each inequality, and supports $g$ at $x$. Each edge bound follows by supplying that one wire directly. This proves the claim.

**Midpoint extension.** Given an admissible $d$, adjoin a site $M$ to the graph of all old edges priced $d$, with just two extra edges $AM,BM$ priced $d_{AB}/2$. For the demand consisting of one wire on every old pair plus one on each of those two new edges, $g$ equals their total price. Indeed, in any implementation of $n$ copies, tie together the two demanded packets at $M$. This gives $n$ additional $AB$ bits on the old sites. At $M$ a supply of widths $a,b$ now contributes a matrix of rank at most $2^{\min(a,b)}$, implementable by a wire of width $\min(a,b)$ between $A,B$ by matrix factorization. Its cost is at most $(a+b)d_{AB}/2$. Apply (1) at the old sites to prove the lower bound. The upper bound is direct. Applying the dual claim at this demand gives an admissible extension with all displayed edge prices unchanged, since each is individually bounded above. If the two sites are identical use the same point.

**Homogeneous form.** For any identity on any subset of the sites with a spanning tree of total $d$-length $L$,
\[
d\cdot D\le\max_j d\cdot S_j+L\log k . \tag{3}
\]
Take $n$ powers and group the branch words by their multiplicities. In a group the total width on every pair is fixed. Use $\lceil n\log k\rceil$ extra bits on each tree edge to select the word. At each site check agreement and membership in the group, allot packet segments in word order, and use the prescribed local maps. Connectedness gives exactly one common selector per word. There are at most $(n+1)^k$ groups. Use (1) and divide by $n$. For one site the inequality is automatic. Identities on formally distinct sites can also be tested after assigning some sites to the same point, by pinning both arguments of each newly internal demand to zero, grouping maps and summing only internal supply labels. The image of a tree remains connected and has a spanning subtree of cost at most $L$ after discarding loops and cycles. Unlike (1), (3) persists under arbitrary rescaling and limits of distance matrices.

## 2. Joint midpoint convexity from ordinary sums

We detail a binary identity to prove that any two midpoints $U$ of $A_0,A_1$ and $V$ of $B_0,B_1$ in a metric satisfying (3) obey
\[
d(U,V)\le\tfrac12(d(A_0,B_0)+d(A_1,B_1)). \tag{4}
\]
In particular midpoints are unique after quotienting distance zero.

Fix $m\ge1$ and $Q=2^m$. On subsets of $[Q]$, let $L_i$ insert $i$ when absent and give zero otherwise, and $D_j$ delete $j$ when present and give zero otherwise. Then $D_jL_i+L_iD_j=[i=j]I$ by checking the two orders. At level $b$ write $R=\binom Qb$, $R_\pm=\binom Q{b\pm1}$. For any $|s|\le m$ choose $1\le b<Q$ with $R_\pm/R\le2^{\pm s}$. Indeed $b$ can be an integer between $(Q-2^s)/(1+2^s)$ and $(Q+1)/(1+2^s)$, intersected with $[1,Q-1]$. Index the first $2^{\lfloor\log R\rfloor}$ states at that level with $\lfloor\log R\rfloor$ bits, transmitting the remaining bits of a $Q$-bit packet unchanged. Restrict the operator identity to the same end states. Its intermediate levels need at most $Q\pm s+2$ bits including the spare bits and rounding.

Start with an $m$-bit equality with its ends regarded as two movable marks. For each summand arising below maintain a table $z_{ab}$, bounding the implementation cost when the marks are at $A_a,B_b$, after subtracting the cost of the auxiliary demanded wires introduced so far. Initially $z_{ab}=m d(A_a,B_b)$. Put $p=d(A_0,A_1)$, $q=d(B_0,B_1)$.

A split of the first mark introduces a fresh $Q$-bit auxiliary equality on $A_0,A_1$. Sum the old mark $j$ against either $(D_jL_i)_{\beta\alpha}$ or $(L_iD_j)_{\beta\alpha}$, retaining $i$ as new mark and the auxiliary arguments $\alpha,\beta$. Their sum is the previous array with the renamed mark times the auxiliary equality. Placing both operations at the new mark permits the old placement there, paying $Qp$. In the first term, when the new mark is at $A_0$, one may put deletion and the old mark at $A_1$ with an intermediate wire of width at most $Q+s+2$. In the second term, when the new mark is at $A_1$, the old mark may be at $A_0$ using at most $Q-s+2$. Therefore, writing $z_0,z_1$ for the rows, after subtracting $Qp$ the two children have bounds
\[
(\min(z_0,z_1+c),z_1),\qquad
(z_0,\min(z_1,z_0-c)),\qquad c=ps,
\]
with an additional uniform error $2p$. The minima choose implementations of the same array. Keep the rounding errors separately.

Take $c$ halfway between the two entries of $z_0-z_1$, using $s=0$ if $p=0$. The differences start in $[-mp,mp]$ and are clipped above or below at $c$. Their range halves, and the differences within each row stay in $[-mq,mq]$ since taking an entrywise minimum preserves this bound. After $k$ such splits each table is entrywise at most the original one and has mixed difference of magnitude at most $2mp/2^k$. Its mean is at most
\[
\tfrac m2(d(A_0,B_0)+d(A_1,B_1))+mp/2^{k+1}.
\]

Now do one split placing the first mark at $U$. In the first branch use the old mark at $A_1$, with widths $Q,Q+s+2$ as upper bounds along $A_0,U,A_1$. In the second use the old mark at $A_0$ with bounds $Q-s+2,Q$. After subtracting the new $Qp$ charge the cost adjustments are $c/2,-c/2$, respectively, up to rounding. Take $c$ to be the difference of the two row means. In the chosen row similarly put the second mark at $V$, taking $qs'$ to be its first entry minus its second. The last split makes either column cost its row mean, and the first adjustment then makes either row cost the table mean. The shifts are allowed by the difference bounds, with zero shifts at zero distances.

At every depth the two auxiliary output lengths are independent of choices. Summing children therefore restores the entire target, consisting of the $UV$ equality and all auxiliary equalities. All implementations use the same six positions. In (3) the auxiliary charges cancel, the rounding is $O((k+1)(p+q))$, and the selector charge is at most $(k+2)L$ on a fixed tree. Divide by $m$, let $m\to\infty$ and then $k\to\infty$ to obtain (4).

Starting from a finite admissible metric, insert midpoints of every pair in finitely many insertions per round, repeating countably many rounds. All finite subconfigurations satisfy (3). Quotient distance zero and complete by Cauchy sequences. Inequality (4) extends the midpoint operation continuously, and (3) holds by continuity on every finite configuration. Repeated bisection gives constant-speed segments, since the distances of ordered dyadic points are forced by the triangle inequality and their total length. Uniqueness follows at the dyadics and hence everywhere. Write $[x,y]_s$ for interpolation at fraction $s$. Applying (4) on subsegments gives
\[
d([x,y]_s,[z,w]_s)\le(1-s)d(x,z)+s d(y,w). \tag{5}
\]
The same reasoning applies to any limit of countably many labels with designated midpoint labels if the finite distances after normalization converge and (3) holds before the limit.

## 3. A shifted two-wire factorization over the binary field

This section establishes the quantitative inequality needed in the geometry argument. For $t,u>0$, $S=t^2+u^2$ and $-S<\delta<S$, the equality on two wires $X_+X_-,Y_+Y_-$, of respective widths $nt+o(n),nu+o(n)$, has a two-term decomposition. The first term has matrix rank at most $2^{n\sqrt{S+\delta}+o(n)}$ across $X_+Y_+\mid X_-Y_-$, the second at most $2^{n\sqrt{S-\delta}+o(n)}$ across $X_+Y_-\mid X_-Y_+$. There is no assertion about both ranks of a single term.

Use finite subsets $I$ of the nonnegative integers, of energy $h(I)=\sum_{i\in I}(i+1/2)$, as basis states. Define insertion and deletion $c_i,a_i$ as above. Insertions commute with each other, deletions commute with each other, and $a_i c_j+c_j a_i=[i=j]I$. Use the formal series
\[
\psi(z)=\sum_{r\ge0}(c_r z^r+a_r z^{-r-1}),\qquad
\psi_i(z)=[v^i]\psi(z+v).
\]
Here integer binomial coefficients, also for negative exponents, are taken modulo two. For $I$ define $Y_I(z)$ by expanding $\prod_{i\in I}\psi_i(z)$ and putting all insertions to the left of all deletions **without** adding any commutation terms. Each coefficient of $z^b$ in $Y_I$ shifts energy by $b+h(I)$, as each individual chosen operator shifts by its exponent plus $i+1/2$.

Take nonempty $I,J$ of the same cardinality and $L=h(I)+h(J)-1$, a nonnegative integer. We have
\[
(z+w)^L\big(Y_I(z)Y_J(w)+Y_J(w)Y_I(z)\big)
= C_{IJ}\sum_{s\in\mathbb Z} z^{-s-1}w^s\,\mathrm{Id},
\qquad C_{IJ}=\det[\tbinom{i+j}{i}]_{i\in I,j\in J}. \tag{6}
\]
To see this, reorder the product of the two blocks, this time including every scalar term when a deletion in the first block passes an insertion in the second. Each partial matching of contracted pairs occurs once by successive commutations. The scalar for a pair $i,j$ is the coefficient of $v^i y^j$ in
\[
\sum_{r\ge0}(z+v)^{-r-1}(w+y)^r
= (z+v+w+y)^{-1}.
\]
It equals $\binom{i+j}{i}(z+w)^{-i-j-1}$, expanded in $w/z$. In the reversed product we get the same rational functions expanded in $z/w$, times the same reordered unmatched fields. Unless the matching is full, at least one member of each block remains, so the total pole order is at most $L$. Multiplication by $(z+w)^L$ then makes the expansions equal, hence their sum zero. A full matching leaves one inverse factor. Its two expansions add to the indicated bilateral series. In characteristic two summing the coefficients over bijections gives the determinant.

These manipulations can be checked with every mode cut off at a finite integer and then stabilized coefficientwise. Between fixed states, a single reordered block has deletion modes from the input and insertion modes from the output, hence a finite Laurent polynomial. In a product of blocks a prescribed power of the variable of the first acting block fixes the intermediate energy, leaving finitely many states. In the partial matching expansion the unmatched reordered block similarly gives a finite Laurent polynomial. Prescribing the remaining total exponent of $w$ in the first order bounds every contracted mode, since a nonzero differentiated insertion of mode $r$ has exponent $r-j\ge0$. Use $z$ for the reverse order. Multiplication by the fixed polynomial preserves stabilization. This justifies (6) without operations on divergent coefficient sums.

Write $D(H)$ for the number of states of energy at most $H$, zero for negative $H$. Use nonempty $I,J$ of energy at most $H$, and any output and input states $\alpha,\beta$ of energy at most $E$. Separate into blocks of fixed cardinality and fixed two energies. Extract $[z^{-s-1}w^s]$ in (6) for any integer $s$. For the multiplier monomial $z^{L-a}w^a$, the first product reaches intermediate energy at most $E+h(J)+s-a\le E+H+s$. The reverse product reaches at most $E-s-h(J)+a\le E+H-s$. Factoring each matrix product through the intermediate state gives a decomposition of $C_{IJ}[\alpha=\beta]$ on cuts $(I,\alpha)\mid(J,\beta)$ and $(I,\beta)\mid(J,\alpha)$. Extend the blocks by zero, taking $C_{IJ}=0$ on unequal sizes. The two ranks are bounded by
\[
\operatorname{poly}(H+1)D(E+H\pm s),
\]
respectively, since energies are half integers, cardinalities at most $2H$, and $0\le a\le2H$.

The matrix $C$ is invertible over the binary field. Indeed $P_{ir}=\binom ir$ on modes up to the largest one used has $(PP^\top)_{ij}=\binom{i+j}{i}$ by the coefficient identity for $(1+x)^{i+j}$. On equal-size index sets take the corresponding matrix of minors of $P$. A minor vanishes unless the increasing column indices are componentwise at most the increasing row indices, by triangularity. Thus only columns of energy at most $H$ occur when expanding a minor of $PP^\top$. Expanding by multilinearity and grouping distinct intermediate indices gives the product of the restricted minor matrix and its transpose, with repeated indices vanishing. The restricted matrix is unit lower triangular in lexicographic order. Applying $C^{-1}$ on the $I$ index therefore makes the desired two equalities without increasing either rank.

For completeness,
\[
\log_2 D(H)\sim c\sqrt H,\qquad
c=2\sqrt{A}/\ln 2,\qquad
A=\int_0^\infty\ln(1+e^{-x})\,dx .
\]
Indeed for $\lambda>0$ the weighted state sum is
$Z(\lambda)=\prod_{i\ge0}(1+e^{-\lambda(i+1/2)})$.
Under weights $e^{-\lambda h(I)}/Z(\lambda)$ the occupancy indicators are independent, with success probabilities $(1+e^{\lambda(i+1/2)})^{-1}$. These statements follow by expanding the convergent product over finite subsets. As $\lambda\downarrow0$, midpoint Riemann sums give
\[
\ln Z\sim A/\lambda,\quad
\mathbb E h(I)\sim A/\lambda^2,\quad
\operatorname{Var}h(I)=O(\lambda^{-3}).
\]
For the mean use $\int_0^\infty x/(1+e^x)\,dx=A$ by integration by parts. For variance sum $(i+1/2)^2e^{-\lambda(i+1/2)}$. All normalized tails are bounded by sums on unit intervals of a quadratic times a decreasing exponential. For the upper bound take $\lambda=\sqrt{A/H}$ in $D(H)\le e^{\lambda H}Z(\lambda)$. For the lower bound take $\lambda=\sqrt{A/((1-\epsilon)H)}$ with $0<\epsilon<1/2$. The variance bound puts probability $1-o(1)$ on energies between $(1-2\epsilon)H$ and $H$, so there are at least $(1-o(1))Z(\lambda)e^{\lambda(1-2\epsilon)H}$ such states. Let $\epsilon\downarrow0$. Taking
$H=(nt/c)^2$, $E=(nu/c)^2$, $s=\lfloor n^2\delta/c^2\rfloor$
and restricting the demand dimensions $D(H)-1,D(E)$ to the largest powers of two no greater than those dimensions proves the factorization claim. Restricting the four terminal indices cannot increase either rank.

In a metric satisfying (3), place the terminals anywhere. On the first cut choose two centers $z_+,w_+$, on the second $z_-,w_-$. A matrix factorization is implemented by sending each terminal argument to its center using an equality and joining the centers by the rank wire. Thus (3), divided by $n$ and taken to the limit, gives
\[
\begin{split}
t d(X_+,X_-)+u d(Y_+,Y_-)
\le \max_{\sigma=\pm}\big\{
&t[d(X_+,z_\sigma)+d(X_-,w_\sigma)]\\
+{}&u[d(Y_\sigma,z_\sigma)+d(Y_{-\sigma},w_\sigma)]
+\sqrt{S+\sigma\delta}\ d(z_\sigma,w_\sigma)\big\}.
\end{split} \tag{7}
\]

## 4. Squared convexity without a geometric hypothesis

**Normed planes.** Suppose the metric of an open part of a real normed plane satisfies (7). Every finite configuration fits by translation and scaling, so (7) holds throughout the plane. Let $x,y$ be unit vectors where the norm has unique supporting linear forms $f,g$ of dual norm one. At such an $x$, for any fixed $v$, $\|x+hv\|=1+h f(v)+o(h)$. Indeed maximizing dual forms at $x+hv$ converge to $f$ by compactness and uniqueness, so comparing the two maximizers gives the expansion. Supporting forms exist by the sublinear extension argument of §1. Directions with unique support are dense by the same quadratic perturbation argument there, now on the dual unit ball, followed by unit normalization.

Put $A_\pm=\|tf\pm ug\|_*$. We must have
\[
A_+^2+A_-^2\le2(t^2+u^2).
\]
Otherwise $A_\pm^2\le(t+u)^2\le2S$ permits choosing $-S<\delta<S$ such that $A_\pm>\sqrt{S\pm\delta}$ for both signs. Let $v_\pm$ be unit maximizing directions for the two forms. Put the terminals at $x,-x,y,-y$ and use centers $\eta v_\sigma,-\eta v_\sigma$. After division by two the corresponding right sides in (7) are
\[
t+u-\eta(A_\sigma-\sqrt{S+\sigma\delta})+o(\eta),
\]
both less than $t+u$ for small positive $\eta$. This contradicts (7).

The closed convex hull of the unique supporting forms is the dual unit ball, since its support function agrees with the norm on a dense set and hence everywhere. A point outside a compact convex set is strictly separated by the direction from its nearest Euclidean point in that set, by differentiating squared distances along segments. Thus equal support functions suffice. Convexity of the left side in $(f,g)$ extends the inequality to all dual unit forms. Taking $t,u$ to be arbitrary dual norms, then applying the same inequality to the sum and difference, gives the parallelogram identity on the dual. It makes the norm Euclidean. Explicitly for $Q(a)=\|a\|_*^2$, $(Q(a+b)-Q(a-b))/4$ is symmetric, equals $Q(a)$ on the diagonal, and is midpoint-linear in $a$ by the parallelogram identity. Continuity and vanishing at zero give linearity. Now $\|x\|=\max_{\|f\|_*\le1}f(x)$ from the supporting-form argument gives a Euclidean primal norm in the dual basis.

**Sectors.** In a complete space with (3) and midpoints, suppose two constant-speed rays $a,b$ at a common origin satisfy $d(a(r),b(r))=cr$. On the nonnegative quadrant put
\[
F(u,v)=[a(u+v),b(u+v)]_{v/(u+v)}
\]
with the common origin at $(0,0)$. This sends every affine segment to its geodesic with the same parameter. In fact at an interpolated parameter $(u,v)$, the interpolation of the two images is within $cv$ of $a(u+v)$ and $cu$ of $b(u+v)$, by (5) along the rays. The sum equals the distance between those two points, so uniqueness gives the assertion. Continuity follows from (5) and constant speed, including at zero.

The distances of this map are given by a seminorm. For an interior point $p$, let $N_p(w)$ be the constant speed along the line $p+tw$. If $q$ is another interior point write $q=(1-s)p+sz$, $0<s<1$, with $z$ still interior. Compare the interpolations from $p+tw/(1-s)$ and $p$ to $z$ for small $t$ to obtain $N_q(w)\le N_p(w)$. Exchanging the points proves equality. Homogeneity and the triangle inequality on small segments give a common seminorm and the segment assertion gives all distances, extending to the boundary by continuity. In rank two it satisfies (7) on an open part of its plane, so it is Euclidean by the previous paragraph. Rank at most one is already Euclidean after quotienting. In particular distances in this sector obey the ordinary cosine formula.

**Midpoints.** For any $x,y,z$ and $o=[x,y]_{1/2}$ we now prove
\[
d(z,x)^2+d(z,y)^2\ge 2d(z,o)^2+\tfrac12d(x,y)^2. \tag{8}
\]
Use the three segments from $o$ to the three points, parametrized on $[0,1]$. View the segments at parameters $r/j$ with distances multiplied by $j$. For rational $r\ge0$ these labels exist for all large integers $j$, and adjoin countably many further labels obtained by repeatedly taking midpoints. Each fixed label stays at bounded distance in these units from the origin by (5). Successive subsequences and a diagonal subsequence give convergence of every pairwise distance. By (3) and the completion argument after (5), the limiting configuration extends to a complete space with (3) and unique segments. The original three lines of labels extend to rays by continuity. Each pair has linear separation at equal parameters because $d(a(s),b(s))/s$ for two original segments is nondecreasing in $s>0$ by (5), so has a limit at zero. At parameter one the limiting distances are at most the original endpoint distances.

Write $A=d(x,o)=d(y,o)$, $B=d(z,o)$, assuming both positive since zero cases are immediate. The first two limiting rays are opposite on one line. By the sector calculation write $u,v$ for the cosines with the third ray. Comparing the first two rays at parameter $T$ via the third at parameter one gives
\[
2TA\le\sqrt{(TA)^2+B^2-2TABu}
+\sqrt{(TA)^2+B^2-2TABv}.
\]
Subtract $2TA$ and let $T\to\infty$ to obtain $u+v\le0$. The sum of squares of the limiting distances to the third ray at one is at least $2A^2+2B^2$. This proves (8). Bisection on subsegments gives for all $s\in[0,1]$ by continuity
\[
d(z,[x,y]_s)^2\le(1-s)d(z,x)^2+s d(z,y)^2
-s(1-s)d(x,y)^2. \tag{9}
\]
Indeed the right side is a quadratic whose midpoint correction on any parameter subinterval is exactly that of (8).

## 5. Full tensor prices and a demand for one center

We now extend the wire formalism to arrays of all formats. Work throughout
over $\mathbb F_2$. All logarithms are binary. For any tuple
$x=(x_1,\ldots,x_k)$ in a metric space $Y$, put
\[
J_Y(x)=\inf_{z\in Y}\sum_{i=1}^k d(z,x_i).
\]
For arbitrary binary $k$-index truth arrays, we will turn this expression into
a lower bound on supply cost. The new ingredient is that the binary array can be
chosen separately for each tuple in a tensor product.

### 5.1. Prices on all tensors

A tensor here is a finite array with one local vector space at each site.
Multiple legs at a site are grouped by taking tensor products of their spaces,
and an unlisted site has dimension one. A local image applies one linear map
at each site. A price $P$ on nonzero tensors is nonnegative, additive on
tensor products, nonincreasing under local images with nonzero output, and
satisfies for nonzero sums
\[
P\left(\sum_j T_j\right)
\le \lambda\log\sum_j 2^{P(T_j)/\lambda} \tag{10}
\]
for some fixed $0<\lambda<\infty$, ignoring zero summands. Local basis changes
are harmless. The scalar unit and all nonzero product vectors have price zero.
The distance between two sites is the price of their binary wire. In particular
it is a pseudometric by concatenating wires. For integral $a\ge0$, a leg of dimension at most $2^a$
can move from $u$ to $v$ at a price increase at most $a d(u,v)$,
by attaching a wire and using local maps, with zero padding for an unused part of its alphabet. This also gives the reverse bound.
We allow coincident sites by grouping their legs. Separating them as distinct
formal labels would give the same values whenever their mutual distances are
zero, by the transport bound in both directions.

Every finite admissible wire table $d$ of §1 extends to such
a price with $\lambda=1$. In fact fix a finite list of nonzero tensors
including the binary wires on all distinct pairs. In the proof of the dual claim,
use as demand coordinates the multiplicities of these tensors, and as supplies
the wires on the complete graph priced at $d$. Implementing a product means
it is the ordinary sum of local images of the supplied wire products. The
argument defining $G,g,Q$ remains valid. For monotonicity one can project
any unwanted factor onto a nonzero entry, and finiteness with a fixed cost per
coordinate follows by preparing each tensor at a single site and delivering its
legs. Subadditivity, the error estimate for rounded multiplicities and the limit
are unchanged.

For any exact identity with demand and all supplies now products of list tensors,
the expansion in (2) is still valid. One implements the requisite
list products with graph wires and composes the local maps term by term.
Consequently the exposed support argument there gives a nonnegative supporting
vector obeying (10) for all these identities, the price on a formal product
being the dot product with its multiplicities. Choose the support direction
with a one on every binary wire and zero elsewhere. At this direction $g$
is the sum of the $d$'s, by direct supply and the old admissibility bound
on every power. Thus the wire entries of the supporting vector attain exactly
their individual upper bounds $d$. Local restrictions give monotonicity, and
the identities in both directions between a listed tensor and its presentation
as a product give additivity whenever all factors are listed.

Consider only finite site supports, padding other sites by trivial legs. There are countably many finite formats and binary tensors on any countable
set of sites. Exhausting tensors and their sites by finite lists and taking a
diagonal convergent subsequence yields simultaneous prices. Every coordinate
is bounded by transport from one of its own sites. Every required relation uses
only finitely many coordinates and passes to the limit. This proves the assertion
also on countable tables with every finite subtable admissible. Apply this to
the countable midpoint extension in this file before completion. Prices
extend to the completion by taking limits of the finitely many leg locations
in each tensor. The transport bound gives independence of approximations.
For relations using local maps at identified points, use the same approximating
location for all legs at any one such point in the entire relation. All the
axioms persist.

Thus for the graph argument we may use as test spaces the complete midpoint
spaces carrying such an assignment $P$ on all finite placements, with
$\lambda=1$. This still covers every finite admissible wire table. For
limits it is useful to allow other scales. On a finite connected list with a
spanning tree of total length $L>0$, (10) holds with $\lambda=L$, even
if its initial scale was different. Indeed expand $n$ copies of the sum,
group by multiplicities $n_j$, and send the word selector to all sites via
the tree at cost at most
$L\lceil\log(n!/\prod n_j!)\rceil$. Within this group a single product
$\prod_j T_j^{\otimes n_j}$ suffices in addition to the selector. Every site
uses local permutations according to the selector word and rejects invalid
selectors. This produces the exact group sum. The original (10) charges
$o(n)$ above the largest group price for the polynomial number of groups.
Now
\[
\sum_j n_j P(T_j)+L\log(n!/\prod n_j!)
\le nL\log\sum_j2^{P(T_j)/L}
\]
by the multinomial expansion. Divide by $n$ to conclude. One may replace
$L$ throughout by any positive upper bound, also if the tree has length zero.
In particular the homogeneous bound of (3) holds at every scale.
If the exact tree has length zero all prices on that list vanish by transport.

### 5.2. Adding a site at a specified minimum

Fix any finite old list of sites with price $P$ at scale $\lambda>0$.
For a nonzero tensor $T$ on these and one new site $o$, define
\[
B(T)=\sup_{n\ge1,\,\ell}\frac1n P(\ell(T^{\otimes n})),
\]
where $\ell$ is a single arbitrary functional on the joint new-site leg of
the $n$ copies, and outputs that are zero are omitted. Repeating a closure
independently shows the supremum is unchanged if the powers are required to be
multiples of any fixed positive integer. Every extended price is at least
$B(T)$ on $T$. There exists an extension giving equality, as we now prove.

On any finite list of nonzero enlarged tensors $T_i$, including $T$,
and for nonnegative rational $x_i$ with $d x_i$ integral, define
\[
b(x)=B\left(\bigotimes_i T_i^{\otimes d x_i}\right)/d.
\]
Homogeneity of $B$ on powers follows by the multiples observation. Independent
closures on common multiples make $b$ superadditive. Adding one factor $T_i$
increases $B$ by a number between zero and
$\lambda\log\prod_v\dim (T_i)_v$, where the dimensions range over its local
spaces. For the lower bound isolate a nonzero coordinate of that factor at
all sites. For the upper bound expand all the added copies in coordinates.
Each term leaves a closure of the other factors times local product vectors,
and (10) charges at most the stated increment per copy. Thus $b$ is Lipschitz
and extends to the real nonnegative orthant as a homogeneous concave function.

At a strictly positive rational vector $x$, choose a linear majorant $u\cdot y$ of
$b(y)$ attaining equality at $x$. For instance apply the sublinear extension
argument of §1 to $-b$ on the orthant, setting the sublinear
upper bound to the sum of the corresponding coordinate increment bounds on the
negative part minus $b$ on the positive part. Sublinearity follows by
superadditivity and the increment bounds, since cancellation of positive and
negative mass on any coordinate uses at most that increment. Explicitly, if
$m_i=\lambda\log\prod_v\dim(T_i)_v$ and
$c=y_++z_+-(y+z)_+=y_-+z_--(y+z)_-$,
then $b((y+z)_+)\ge b(y_+)+b(z_+)-m\cdot c$. This proves the required subadditivity of $m\cdot y_--b(y_+)$. Negate a supporting minorant for this function at $x$ to obtain $u$. The majorant
satisfies the same individual bounds on $u_i$ by testing small positive and
negative increments. For an old tensor the increment is exactly its old price
because it passes untouched through every closure. A local image relation
$T_i\to T_j$ implies $u_i\ge u_j$, by replacing a small rational number
of copies of $T_j$ per unit by $T_i$. Indeed $b$ cannot decrease by that
replacement. A local map at the new site is absorbed into the closing
functional. Product identities give equality of the corresponding sums of
coordinates by testing both replacements.

For a relation $T_i=\sum_j T_j$, expand $n\sigma$ copies of $T_i$ in
the product with multiplicities $nx$, where $0<\sigma\le x_i$ is rational
and $n$ runs through common multiples of the denominators. Under any closure,
a term with counts $a_j$ has price at most
$nu\cdot x-n\sigma u_i+\sum_j a_j u_j$ by the majorant. Applying (10) on
the old sites to the full word expansion gives at most
\[
nu\cdot x-n\sigma u_i+n\sigma\lambda\log\sum_j2^{u_j/\lambda}.
\]
For the original mixed product the supremum after division by $n$ is $b(x)=u\cdot x$, so the entries obey
(10). Letting $x$ tend to the unit coordinate of $T$ and taking a convergent
subsequence gives the same relations and equality $u_T=B(T)$. Exhaust
finite lists as in §5.1 to obtain the promised extension at scale $\lambda$.

Apply this to $T$ consisting of one binary wire from each of $k$ specified
old points $x_i$ to a single new site. Its closures on $t$ copies are all
binary arrays of $k$ legs of dimension $2^t$, even when some sites
coincide. Write
\[
R_t(P,x)=\max_{A\ne0}P(A;x)/t,\qquad R(P,x)=\sup_{t\ge1}R_t(P,x).
\]
We can therefore adjoin one site $o$ with
$\sum_i d(o,x_i)=R(P,x)$, preserving all old prices simultaneously. Every
old point $z$ gives the reverse bound $R(P,x)\le\sum_i d(z,x_i)$ simply
by delivering all legs from $z$.

### 5.3. Uniform approximation of the center cost

For each fixed $k$ and $\epsilon>0$, for all sufficiently large integers
$t$ and **all** test spaces and $k$-tuples,
\[
R_t(P,x)\ \ge\ (1-\epsilon)J_Y(x). \tag{11}
\]
The threshold need not be computed. Here is a compactness proof including
the role of the ambient space.

Suppose there are counterexamples $t_j\to\infty$. Scale each metric and price
by the reciprocal of its tuple diameter, positive since a collapsed tuple has
zero cost. The resulting price has a possibly varying scale. We need only treat $0<\epsilon<1$ and tuples of positive diameter, since otherwise (11) is immediate. Use a countable
list of labels consisting of the original $k$ labels and all midpoint recipes
obtained by finitely many midpoint operations on them. All distances are at
most one by joint convexity. Restrict the prices to these formal labels by
grouping coincident legs. They are uniformly bounded at each fixed tensor by
transport. After passing to a diagonal subsequence obtain limiting distances
and prices $P_*$ on this list. On every finite sublist the price axioms hold
with a finite positive scale, for example its number of sites, by the
tree estimate of §5.1. This step avoids any assertion of uniform bounds on the
original scales. Also (3) passes to every fixed configuration. Let $Z$ be the
completion of the metric quotient of the recipe list, with midpoint operation
extended by (4). All the squared convexity conclusions of §4
apply. Since each fixed recipe gives a candidate center in the examples and
recipes are dense in $Z$, we have
\[
\limsup_j J_{Y_j}(x_j)\le J_Z(x_*),
\]
where all data on the left are now normalized.

We claim $R(P_*,x_*)\ge J_Z(x_*)$. Apply §5.2 on each initial finite sublist
containing the original tuple, adding one site at sum $R(P_*,x_*)$.
This number only uses prices on the original labels. By a further diagonal
subsequence the new site's distances to every old label converge, being
bounded by its given sum plus one. To ensure an ambient midpoint space for
this comparison, extend each of the finite tables first to include all finite
midpoint recipes using the new point as well. This is possible since (10)
at its finite scale implies (1) after dividing distances by that scale, so
the midpoint construction of §§1–2 applies, followed by rescaling.
Take the same subsequence for all these extra distances, which are bounded
by joint convexity. The limiting table satisfies (3), since this is homogeneous
and closed. Quotient and complete to get a complete midpoint space with
squared convexity containing $Z$ and the new point $o$.
The embedded $Z$ is closed and geodesically convex by its prescribed
midpoints, uniqueness, and completion.

Project $o$ to the nearest point $p\in Z$. Existence follows since the
midpoint inequality (8) makes any minimizing sequence Cauchy. Applying (9)
to the segment from $p$ to any $w\in Z$, using minimality at $p$, then
dividing by the positive segment parameter and letting it decrease to zero,
gives
\[
d(o,w)^2\ge d(o,p)^2+d(p,w)^2.
\]
Thus $J_Z(x_*)\le\sum_i d(p,x_{*,i})\le R(P_*,x_*)$, as claimed.

Finally for any fixed $a\ge1$ and nonzero $2^a$-cubical tensor $A$,
pad $\lfloor t_j/a\rfloor$ copies of $A$ to local dimension $2^{t_j}$.
The padding has a local left inverse. Additivity and convergence give
\[
\liminf_j R_{t_j}(P_j,x_j)
\ge P_*(A;x_*)/a .
\]
Take the supremum over $A,a$. This contradicts the claimed failures of
(11), since $J_Z(x_*)\ge 1$ by the diameter normalization.

## 6. Tangent cones and simultaneous centering

We work in any complete metric space with midpoints satisfying joint distance convexity (5) and squared convexity (9), equivalently using their midpoint versions and bisection. For a finite random point $X$, the barycenter $b=\operatorname{bar}X$ minimizes $\mathbb E d^2(X,b)=v(X)$. The squared midpoint inequality makes every minimizing sequence Cauchy and gives uniqueness. Testing minimality along $[b,z]_s$ in (9), dividing by $s>0$ and letting $s\downarrow0$ gives
\[
\mathbb E d^2(X,z)\ge v(X)+d^2(b,z).
\]
Thus $2v(X)\le\mathbb E d^2(X,X')$ for an independent copy $X'$.

### Cone products

A cone here is such a space with tip $0$, norm $\|U\|=d(0,U)$, and dilations $tU$ for $t\ge0$ composing multiplicatively, with $1U=U,\ 0U=0$. We require the product
\[
K(U,V)=(\|U\|^2+\|V\|^2-d^2(U,V))/2
\]
to be homogeneous separately in each argument. In particular $\|tU\|=t\|U\|$, and the triangle inequality gives $|K(U,V)|\le\|U\|\|V\|$. We also have
\[
|K(U,Z)-K(U,V)-K(W,Z)+K(W,V)|\le d(U,W)d(Z,V).
\]
Indeed the squared midpoint bound at the midpoint of $U,V$, tested at $W,Z$, and the triangle inequality between $W,Z$ give
$d^2(U,V)+d^2(W,Z)\le d^2(U,W)+d^2(V,Z)+d^2(U,Z)+d^2(V,W)$.
Interchanging $V,Z$ gives the other sign. Thus the absolute difference is at most $(d^2(U,W)+d^2(Z,V))/2$. Subdivide $UW,ZV$ into $n,m$ equal parts and sum over all pairs of parts. The differences telescope. Take $n/m\to d(U,W)/d(Z,V)$, with zero distances immediate. In particular $K(U,\cdot)$ is $\|U\|$-Lipschitz.

For $b=\operatorname{bar}X$ in a cone, minimizing on the ray $tb$ gives
\[
\mathbb E K(X,b)=\|b\|^2,\qquad v(X)=\mathbb E\|X\|^2-\|b\|^2,
\qquad \mathbb E K(X,Z)\le K(b,Z)
\]
where the last assertion follows from the variance inequality. Thus tip centering is equivalent to $\mathbb E K(X,Z)\le0$ for all $Z$. For $M=[U,V]_{1/2}$ these identities give $\|M\|^2=(\|U\|^2+\|V\|^2)/2-d^2(U,V)/4$, since $M$ minimizes the two-point average by the triangle inequality. By bisection (9) is equality for $z=0$. Write $U\oplus V=2M$. Then
\[
\|U\oplus V\|^2=\|U\|^2+\|V\|^2+2K(U,V),\qquad
K(U\oplus V,Z)\ge K(U,Z)+K(V,Z).
\]

### Tangent construction

At any point $b$ in the original space use representatives $U=(u,a)$, $a\ge0$, with $U_s=[b,u]_{as}$ for small $s>0$. The pseudometric
\[
d_0(U,V)=\lim_{s\downarrow0}d(U_s,V_s)/s
\]
exists by (5), since the ratio decreases as $s$ decreases. Quotient by zero distance and complete. Multiplying $a$ by $t\ge0$ gives dilations multiplying distances by $t$. The tip has $a=0$. The map $\log_b u=(u,1)$ contracts distances and preserves distances from $b$. For $p,q\ne b$ the comparison cosine
\[
\frac{d^2(b,p)+d^2(b,q)-d^2(p,q)}{2d(b,p)d(b,q)}
\]
is nondecreasing as either point moves towards $b$ along its segment by (9). Its limit on approaching $b$ on both segments is therefore independent of their positive relative speeds. This proves separate homogeneity of the resulting product, extended by continuity including zero vectors.

For two representatives let $m_s=[U_s,V_s]_{1/2}$ and $Z(s)=(m_s,1/s)$. For $0<t<s$, (5) bounds both distances from $Z(s)_t$ to $U_t,V_t$ by $t d(U_s,V_s)/(2s)$. By the midpoint inequality,
\[
d_0(Z(s),Z(t))^2\le d^2(Z(s)_t,m_t)/t^2
\le\tfrac14\big(d^2(U_s,V_s)/s^2-d^2(U_t,V_t)/t^2\big).
\]
The limit of $Z(s)$ is a midpoint by the bounds on both endpoint distances. Testing the original midpoint inequalities at parameter $s$ and dividing distances by $s$ gives both inequalities in the limit. Indeed each distance to the moving midpoint after division bounds the corresponding $d_0$ distance from above, and the distances on the right between fixed representatives converge after division. Joint convexity extends midpoints to the completion. Thus the tangent space is a cone of the required kind.

If $b=\operatorname{bar}X$, then $\log_b X$ is tip centered. In fact $[b,X]_s$ still has barycenter $b$, since its root mean squared distance to every test point is at least $\sqrt{v(X)}-(1-s)\sqrt{v(X)}$. Apply the variance inequality at a test $U_s$, divide by $s^2$, and take the limit, then use density. Also for any chosen base $b$, if $x=\operatorname{bar}Y$, then
\[
\mathbb E K(\log_b x,\log_b Y)\ge\|\log_b x\|^2
\]
by contraction and the original variance inequality at $b$.

### Perpendicular projection

In a cone let $e$ be unit, $t>0$, and $k=K(X,e)$. For $P_s=[te,X]_s$ the squared radius identity above and $d(te,P_s)=s d(te,X)$ give $K(P_s,e)=t+s(k-t)$. Thus
\[
d^2(P_s,(t\pm s)e)=s^2(d^2(te,X)+1\mp2(k-t)).
\]
In the tangent cone at $te$, the outward and inward radial units $E,-E$ therefore have products $k-t,t-k$ against $\log_{te}X$. By homogeneity and completion their products are opposite against every point.

The product with $E$ is additive under $\oplus$ by using also $-E$. For a signed radial multiple $A$, $(V\oplus A)\oplus(-A)$ consequently has norm $\|V\|$ and product at least $\|V\|^2$ with $V$. It equals $V$. Applying the product inequality to this inverse gives exact additivity against every test when adding $A$. Thus subtracting $K(V,E)E$ yields its perpendicular component in the closed convex cone $E^\perp=\{Z:K(Z,E)=0\}$. Pair products split into products of the real coordinates plus products of the perpendicular components.

Write $\log_{te}X_i=(k_i-t,U_i)$, $k_i=K(X_i,e)$. From norm preservation and distance contraction,
\[
\|U_i\|^2=\|X_i\|^2-k_i^2,\qquad
K(U_i,U_j)\ge K(X_i,X_j)-k_i k_j.
\]
If $te$ is the barycenter under probabilities $p'_i$, the logarithms are centered so $U_i$ are tip centered at these weights by testing perpendicular directions. Moreover $\sum p'_i k_i=t$.

### Simultaneous centering

Let $D$ be self-adjoint in $\langle u,v\rangle_\mu=\sum_i\mu_i u_i v_i$ on a finite index set with positive masses $\mu_i$, with $D_{ij}\ge0$ for $i\ne j$. Call probabilities $p$ admissible if
\[
\sum p_i k_i=0\ \Longrightarrow\ \langle k,Dk\rangle_\mu\le0.
\]
Allow zero probabilities. For any nonempty finite family of admissible probabilities take the supremum of
\[
J(X)=\sum_{ij}\mu_i D_{ij} K(X_i,X_j),\qquad
\sum_i\mu_i\|X_i\|^2=1
\]
over all cones and lists tip centered for some family member. **If positive, the supremum is attained and every maximizing list is centered for every member.**

Indeed the supremum is finite by the norm bounds. Take a maximizing sequence centered at one fixed member after a subsequence. In each cone form all countably many expressions from the tip and list using midpoints and nonnegative rational dilations. Each expression has uniformly bounded radius, so a diagonal subsequence gives limits of all pair distances. Quotient the limiting pseudometric and complete. Midpoints and rational dilations descend and extend by continuity with their metric inequalities and identities. Real dilations follow by $d(sV,tV)=|s-t|\|V\|$. Centering passes by the product tests on all expressions and then by density. The limiting cone and list attain the supremum.

If $\langle k,Dk\rangle_\mu>0$, every admissible probability pairs with $k$ with the same strict sign. Indeed $v=|k|$ coordinatewise also gives a strictly positive form by the off-diagonal signs. Choose the sign of $k$ giving $\langle v,Dk\rangle_\mu\ge0$. The segment from $v$ to this signed vector has strictly positive form. Each admissible probability pairs positively with $v$ and cannot vanish on the segment.

Suppose a maximizer centered at $p$ has nonzero barycenter $te$ at another member $p'$. Then $\sum p_i k_i\le0<\sum p'_i k_i$, so $\langle k,Dk\rangle_\mu\le0$. Perpendicular projection gives a list centered at $p'$ with
\[
J(U)\ge J(X)-\langle k,Dk\rangle_\mu\ge J(X)>0.
\]
Here diagonal entries give equality in the projection formula. The weighted squared norm drops strictly. Rescaling gives a contradiction.

Finally let the positive maximum be $\lambda$. If one of these centering laws omits index $i$, varying $X_i$ freely preserves that centering. Thus $J-\lambda\sum_j\mu_j\|X_j\|^2$ is maximal there by homogeneity. When $\lambda>D_{ii}$, for all $V$
\[
\lambda K(X_i,V)\ge\sum_jD_{ij}K(X_j,V),
\qquad\text{with equality at }V=X_i .
\]
Indeed $X_i$ maximizes $2\sum_{j\ne i}D_{ij}K(X_j,V)-(\lambda-D_{ii})\|V\|^2$. For $b_i=\sum_{j\ne i}D_{ij}>0$ this makes it the barycenter of the neighbors multiplied radially by $b_i/(\lambda-D_{ii})$ with probabilities $D_{ij}/b_i$. Apply the barycenter product identities. If $b_i=0$ it is the tip.

## 7. Directed comparison

### Operators

In walks.md §6 notation choose a uniform slot then length law $\pi$, giving law $p$. Short words ($n\le K=15$) have $n+1$ fair bits: end then turns. Merged long words (mass $p_*$) have eight equal virtual classes. Average (bar) over the independent frame $f$, writing $s$ for multiplication by its signs and $\sigma$ for within-slot correlations.

In real $L^2(p)$, let $G,H$ resample in the same, respectively a uniform other slot; $T=sGs,R=sHs,T_0=\bar T,\bar R=0$. Thus $G^2=G,GH=HG=H,H^2=(G+H)/2$, likewise for $T,R$, with zero cross-products by balance. Put
\[
(M_1,M_2,M_3,M_4)=(G+T,G-T,H+R,H-R).
\]
These are symmetric Markov kernels. All same-slot densities below are relative to $G$. Use the exact decimals
\[
\beta=.011548976,\quad\chi=.071928127,\quad\rho=1-\beta,\quad g=2/3,\quad a=\rho-g,
\]
\[
C=.111234859,\ D=.560292775,\ z=.01162447,\quad
\tau=(1.00398846,.983052625,1.015782943,.96778016).
\]
Use groups $1,\dots,8$ (8 for lengths above seven), row and column lengths $n,m$, slot colors $d,b$. Tag word $i$ by its first $\ell_n$ color increments **out** of the slot (bits 0,1 for increments 1,2, high bit first), with widths $(1,2,3,3,3,2,2,0)$ by group. At fixed length in every frame the tags $\alpha_i$ are uniform with signs balanced within each (two first ends per color string).

Specify symmetric tables $\Delta,J_d$ (write $J_d$ also for its entries). Use lower triangles with diagonal in row order on (length,tag), lexicographic, per color 0,1,2. Outside stated ranges use zero. `data` reads signed big-endian int32 after base85 then zlib.

* $\Delta^d$ through seven: `cc` in billionths (same unpacking but one big unsigned integer: low 2223 mask bits, low first, give 71927100 on ones; zeros take successive 21-bit chunks above mask, low first, subtract $2^{20}$ and multiply by 100).
* $J_d$ through four: `pulse` in $10^{-8}$ units omitting tag zero of each length, completing those entries by zero row and column means at each length pair (`pulse0`).

Use `psi` in billionths for $\psi_n$, centering entry one for zero $\pi$ mean, `theta` in billionths in (color,group,tag) order subtracting group averages. Thus $\phi_j=\psi_m+\theta_{bj}$ has zero $p$-mean and $\overline{\theta_{bj}}=0$ per word. With density multipliers put
\[
P=J_d M_2+aG+gH-(a-\chi+\Delta^d)T-gR,\qquad \mathcal C=(C+\phi_j)M_1+(D+2\phi_j)M_3.
\]
Write $r_{di}=\sum_m\pi_m\mathbb E_{\alpha_j|m}\Delta^d_{ij},\ r'=\mathrm{sym}(r_{di}),\ b'=\mathrm{sym}((2\rho-\chi+r_{di})\phi_j)$, sym averaging with the transpose (swap $(d,i)$ and $(b,j)$). Then
\[
\mathcal L=P+\mathrm{sym}((\rho I-P)\mathcal C)=J_d M_2+\sum_j u_j M_j+tT+lR,
\quad t=Cr'-\Delta^d+b',\quad l=Dr'+2b'.
\]
Indeed $(J_d M_2)\mathcal C=0$ by centering and tag balance, $\Delta^d T$ kills slot constants, and left multiplication by it scales rows of $T,R$ by $r_{di}$. Also $\rho I-P$ kills $\phi_j(G+2H)$ (constant down columns) and scales rows of $\phi_j(T+2R)$ by $2\rho-\chi+r_{di}$ by balance. The base algebra gives
\[
u_1=\rho C+\chi(1-C)/2,\quad u_2=a+gC-gD/2-u_1,
\quad u_3=(\rho-\chi/2)D,\quad u_4=g-gC+gD/2-u_3.
\]
Write $W=\sum u_j\tau_j M_j,X'=\sum (u_j\tau_j^2+\epsilon_j) M_j$, with $10^9\epsilon=(5,5,5,5)$. Using coefficients in order $G,H,T,R$, put
\[
s_0=2(W_G+W_H)/\rho-1,\quad e=(X'_G+X'_H)/s_0-\rho,\quad h=X'_T/s_0,\quad b_*=h/\rho^2.
\]
For 12 and 34 let $u,u'$ be their masses, $v,v'$ their slopes, $m_0=u+u'$, $c=(uv+u'v')/m_0$, $g_0=(v-v')/m_0$. Put $U_+=u+b_0,U_-=u'-b_0+j$ where $(b_0,j)=(t/2,J_d),(l/2,0)$ respectively. Set $D_0=m_0 j_0^2/((m_0+j)\mathbb E j_0^2)$ (positive denominators and $U_\pm$ by script). Choose symmetric $j_0$:

* For 12 through length three average squares over colors and ordered tag pairs given both lengths and exact common prefix length (`av,cnt`; last key is shorter length minus common length). Use `arc0` (base85 to signed big-endian int16 triples in triangle order, one per pair, component $d$). For other 12 pairs take $(-1)^a$ (square one), bit $a$ at $q(q+1)/2+p$ of `flip` (base85 then zlib then little endian, low bit first; triple indices $p\le q$ in `theta` order from zero).
* For 34 sum both `ray` integers (`data`, same triple order). Average squares over cyclic color rotations and independent uniform tags (`ms` sums for ordered groups at successive colors; swap for reverse).

Hence $\overline{(m_0+j)D_0}=m_0$ at fixed words by §6 of walks.md (same end through three gives uniform ordered pairs in the indicated prefix class by fair swaps; opposite ends give a mixture of these classes; across slots tags are independent given colors). Put
\[
 w=\operatorname{sgn}(j_0)g_0\lfloor10^{18}\sqrt{D_0uu'U_+U_-}\rfloor/10^{18},\quad W_\pm=cU_\pm\pm w,\quad X_\pm=c^2U_\pm\pm2cw+g_0^2D_0uu'U_\mp+5\cdot10^{-9}.
\]
Then $U_\pm X_\pm-W_\pm^2>0$ by rounding toward zero. The $W$ sum changes by $cj$, the $X$ sum in frame mean by $c^2\bar j$ (variance term unchanged in mean). Put $r_T,r_R=4(W_+-uv)-2cj$ respectively, $b_T=X_+-X_- -uv^2+u'v'^2$ for 12. Below $c$ denotes the **12** value. Weighted kernel sums give $\mathcal L$ for $U$ and
\[
 W'=W+cJ_d G+(r_T T+r_R R)/2,\quad \overline{X''}=\overline{X'}+\overline{D_f},\quad D_f=b_T T+c^2J_d G
\]
for $W$ and averaged $X$ by cross-slot sign independence. Changes preserve row sums by centering and tag balance (for $X''$ after averaging, sufficient on frame-independent lists). Use actual lengths for correlations and Haar functions. Let $F$ have symmetric density on lengths $n,m\le7$
\[
F(i,j)=\sum_{k=0}^{\min(n,m)} f_{nm,k}{\bf1}_{i_{1:k}=j_{1:k}}(-1)^{i_{k+1}+j_{k+1}},
\]
with $10^9 f_{nm,k}$ entry $k$ (zero-based) of `F0[min(n,m),max(n,m)]`. Thus opposite ends give $-f_0$, full overlap gives the sum, divergence after $t$ turns gives $\sum_{k\le t}f_k-f_{t+1}$. Additionally use $f_{1,m,0}=f_{m,1,0}=-h/50$ for $m=12,13$, $-h/200$ for $m=8,14,15$; all unlisted entries vanish. It kills length functions in each slot by averaging bit $k+1$.

Use also $F'$ with the same formula, adding to $f_{nm,k}$ the entries `sk` in billionths for $7\ge n>m\ge1,0\le k\le m$ in lexicographic order, subtracting on transposing lengths. On the five additional pairs double the coefficients for the longer row and set them to zero on transposition. Thus $F'-F$ is skew-adjoint and still kills length functions. In `coef,extra`, last flag 1 selects $F'$.

### Claim and source tests

Write $x_M,w_M,y_M$ for $\mathbb E_{p,f}\sum_j M(i,j)K(\cdot,\cdot)$ on pairs $(X_i,X_j),(X_i,Y_{fj}),(Y_{fi},Y_{fj})$, respectively. For lists in a complete cone of §6 with $X$ tip-centered under $p$, put $B=zG+hT_0+F$. We claim
\[
J=2\rho w_I-(\rho+e)x_I+x_B-\rho y_I+y_P\le0. \tag{12}
\]
Define
\[
E=(\rho+e)I-hT_0-F,\quad A=(X'_G-s_0 z)/(\rho+e-z),\quad A_H=X'_H/(\rho+e-z),
\]
\[
U_c=(\overline{D_f}-s_0 F')E^{-1},\quad U=AG+A_H H+U_c+(d_p\psi_n-\psi_m)(G+2H),\qquad Q_f=2W'-\rho(U+\mathcal C).
\]
Here $d_p=(\rho+e)/(\rho+e-z)$. In particular $U_c$ kills slot constants in both directions, and $U((\rho+e)I-B)=\overline{X''}-s_0 B-s_0(F'-F)+(\rho+e)(\psi_n-\psi_m)(G+2H)$: $B$ acts on constants by $z$ and on $\psi$ by zero. Set $q=2W-\rho(A+C,A_H+D,C,D)$ in the base coordinates (starting at 0). Put $d_0=\max|\Delta^d_{ij}|, f_*=\max_{nm}\sum_k|f_{nm,k}|$. The script checks
\[
0<\chi<.1,\quad .27<a,\quad |J_d|<.07,\quad d_0<.1,\quad \Delta^d<\chi,\quad C+D<1,
\]
and, writing $p_\psi=\max(|\psi|,|\phi|)$, checks $p_\psi<\min(C,D/2)$, $C+D+3p_\psi<1$ and positivity of $u_j,\tau_j,A,A_H,C,D,s_0,e,h,z,\rho\beta+e-z$, and
\[
z+h\sigma+F>0,\quad z+h+f_*<\min(\rho+e,3h),\qquad
\min(A-d_*,A_H/2)>(1+d_p)p_\psi,\quad |A-A_H/2|+d_*+3(1+d_p)p_\psi<s_0,
\]
\[
q_{1n}-2\rho\theta_{bj}>|k_R|,\qquad d_*=\max|l_0|/(\rho+e-z),
\]
where $q_{0n}=q_0-\rho d_p\psi_n,\ q_{1n}=q_1-2\rho d_p\psi_n$. Thus
\[
Q_f=(q_{0n}+2cJ_d)G+q_{1n}H+k_T T+k_R R-\rho U_c-\rho\theta_{bj}(G+2H),\quad
k_T=q_2+r_T-\rho\phi_j,\quad k_R=q_3+r_R-2\rho\phi_j.
\]
For long classes use $z>h/7$. Thus $P,B$ are nonnegative. On slot-centered lists $E=(\rho+e)I-B$, and $B$ has norm at most its row mass $z$ by symmetry. Thus $E\succ0$, also on slot constants.

Let $\sigma_d$ be the sign correlation conditional on slot color $d$ **and both tags**, for each short overlap class (walks.md §6). Brackets average over uniform $d$ and tags with their joint law for the class; e.g. $[b_T\sigma_d+c^2J_d]$ includes tag dependence of $b_T$. Use $l_0=s_0 F'-[b_T\sigma_d+c^2J_d]$ through seven, $-\max|b_T|$ otherwise (maximum over colors and tags at fixed groups), minus $s_0h/25$ for groups 1, 8 in either order, as beyond seven $J_d=0$, $|\sigma_d|\le1$, and `coef` gives $|F'|\le h/25$, nonzero only for groups 1, 8. Thus $\max|l_0|$ bounds the absolute numerator density in $U_c$. Use $b=k_T\sigma_d$ through seven when $|\sigma_d|=1$ (sign product then forced), $-|k_T|$ otherwise, checking all possible colors and tags. Since this numerator kills slot constants, right multiplication by $E^{-1}$ uses the geometric series in $B/(\rho+e)$, bounding the density of $U_c$ by $d_*$, so $U\ge0$ entrywise. The script checks
\[
(\rho+e)(q_{0n}+2cJ_d+b-\rho\theta_{dj})+\rho l_0>\rho d_* z.
\]
Indeed $(\rho+e)U_c=\overline{D_f}-s_0F'+U_c B$, so this gives nonnegativity on same-slot pairs; other slots use the $q_{1n}$ check.

### Admissibility

The scalar matrix of (12), each layer of mass one, is
\[
\mathcal D=\begin{pmatrix}B-(\rho+e)I&\rho\mathbb E_f\\\rho\mathbb E_f^*&P-\rho I\end{pmatrix}.
\]
On constants it has entries $(z-\rho-e,\rho;\rho,0)$, on centered slot constants $(z-\rho-e,\rho;\rho,-1)$; mean-zero frame fluctuations of these Y spaces have eigenvalues 0 and $-1$, respectively. The latter two-by-two block is negative definite by $\rho\beta+e-z>0$. It remains to prove negativity on within-slot centered lists. This will give positive index one and admissibility of both layer laws (restricting either constant coordinate to zero).

Use (color,group,tag) coordinates with `wt` (group probability per tag, suppressing a common third). On functions here times frame sign, $\rho I-P$ acts by
\[
 A_s=\rho I+L_s,\quad L_s(d,n,\alpha_i;b,m,\alpha_j)=\begin{cases}a-\chi+\Delta^d_{ij}+J_d&d=b,\\g/2&d\ne b.\end{cases}
\]
On unsigned tag contrasts within each length and slot it acts by $A_d=\rho I-J_d$, interpreting kernels by densities. Indeed signs cancel in pairs and balance within tags, and $J_d$ kills length functions. Elsewhere on slot-centered lists it acts by $\rho I$. Absolute row sums for $L_s,J_d$ are below $\rho-10^{-4},\rho/21$ respectively by script. Thus $N=(\rho I-P)^{-1}$ exists here, correcting $I/\rho$ by $-A_s^{-1}L_s/\rho,A_d^{-1}J_d/\rho$ on these respective spaces.

Signed cross blocks average to zero by independent signs. Thus the Schur block is $-B_*$ where subscript $d$ takes diagonal color blocks:
\[
 B_*=E-\rho^2\bar N=eI+[v_d\sigma_d-\rho T_d]G-F,\quad v_d=\rho(A_s^{-1}L_s)_d-h,\quad T_d=A_d^{-1}J_d.
\]

Test also each Y law given by row $i$ of $Q_f$ over a uniform frame, normalized by its frame-independent mass $q_{0n}+q_{1n}$. First omit the last, $\theta_{bj}(G+2H)$ term only. The resulting unnormalized density $(0,Q_f^*\delta_i)$ ($\delta_i$ unit mass density, $Q_f$ temporarily so shortened) is orthogonal to the nullspace by constant row mass. Positive inverse quadratic form suffices for admissibility: modulo the nullspace its inverse image spans a positive line, so the form on the hyperplane orthogonal to the density is nonpositive by index one. The two slot modes contribute $3C_+(n)$ (since $q_{0n}-q_{1n}/2=q_0-q_1/2$) by the displayed two-by-two matrices (squared Y norms $(q_{0n}+q_{1n})^2,2(q_0-q_1/2)^2$), where
\[
3C_+(n)=(\rho+e-z)\left[(q_{0n}+q_{1n})^2/\rho^2-2(q_0-q_1/2)^2/(\rho\beta+e-z)\right].
\]
On the remaining space $Q_f=K_f+J_0$, where $K_f=k_T T+k_R R+2cJ_d G, J_0=-\rho U_c$. Block inversion subtracts the diagonal at $\delta_i$ of
\[
\overline{Q_f N Q_f^*}+\rho^2\overline{Q_f N} B_*^{-1}\overline{N Q_f^*}
=\overline{K_f N K_f^*}+Z B_*^{-1}Z^*-J_0 E J_0^*/\rho^2,
\qquad Z=\rho\overline{K_f N}+J_0 E/\rho,
\]
by expanding with $\rho^2\bar N=E-B_*$ (operators here extended by zero on slot constants). Retain a credit from the last term: $J_0 E J_0^*/\rho^2=N_0 E^{-1}N_0^*$ with $N_0=U_c E$. For $u=\rho+e$ let $P_7$ project orthogonally in each slot onto the contrasts within lengths 1 through 7. Both $N_0$ and its adjoint kill length functions by sign balance, centering of $J_d$ and the prefix formula. Take $D_7=P_7 N_0 P_7/u$. Expanding $(N_0-D_7 E)E^{-1}(N_0-D_7 E)^*\succeq0$ gives a lower bound $N_0D_7^*+D_7 N_0^*-D_7 E D_7^*$ for this term before negation. On the diagonal through seven this gives $D_7(2uI-E)D_7^*$ because there each cross term has diagonal equal to that of $uD_7D_7^*$; above seven it gives zero. Here $K_f$ has signed density $K_s$ ($k_T$ on diagonal blocks, $k_R/2$ elsewhere), unsigned $2cJ_d$ and is zero elsewhere. Thus
\[
 Z=[w_d\sigma_d+2c\rho T_d-c^2J_d]G+s_0 F',\quad w_d=\rho(K_s A_s^{-1})_d-b_T.
\]
Restore column density $-3\rho\theta_{bj}$, orthogonal to signed functions. Its centered slot projection and within-slot residual have frame mean zero at each word (uniform colors and tags), still true after applying $N$ to the latter since $T_d$ outputs tag contrasts. Thus no Schur cost or null component. Direct inverse cross terms vanish by frame means against fixed terms, sign balance and zero row-variable tag means of $J_d$ (sum columns in tag coordinates first, then average the uniform row tag at fixed color). Inverse cost on slot fluctuations and unsigned contrasts is bounded by $1.05/\rho$ times squared norm by the row bound, hence by $3\,\texttt{tax}=3.15\rho\sum_x\texttt{wt}[x]\theta_x^2$.

The diagonal at $\delta_i$ is three times the conditional diagonal density. As $\sigma_d=1$ there (average the diagonal with a single uniform tag), require for each length
\[
[(K_s A_s^{-1}K_s^*)_d+4c^2(T_d J_d)]_{nn}+H_n-c_n+\texttt{tax}<C_+(n),\quad
H_n=\text{conditional diagonal density of }Z B_*^{-1}Z^*. \tag{13}
\]

Here $c_n$ is that lower bound on the conditional diagonal, computed next.

### Finite blocks

On length functions within the centered space $B_*=eI,Z=0$ by balance. For long words $T_0$ has eigenvalue $p_*/7$ on contrasts of the eight classes (mass $p_*/8$ times $1+1/7$), zero on their orthogonal complement in this block, and diagonal density 1. Here $v,w$ denote color averages. The script checks $e+v_{88}p_*/7>0$ and uses $H_n=w_{88}^2(p_*/7)/(e+v_{88}p_*/7)$.

On short words take the within-slot orthonormal Haar functions at length $n$, depth $0\le k\le n$, prefix $u$ of length $k$: $\sqrt{2^k/\pi_n}\,{\bf1}_{i_{1:k}=u}(-1)^{i_{k+1}}$, zero at other lengths. They span the contrasts by dimension. For a fixed prefix the correlation operator has matrix $D_\pi R_k D_\pi$ with $D_\pi=\operatorname{diag}(\sqrt{\pi_n})$, indices $\max(k,1)\le n\le K$. With $l=\min(n,m), b(0)=0,b(k)=k+1$ for positive $k$,
\[
R_k(n,m)=\sigma_{nm,1}/2^{l+1}+\sum_{t=k}^{l-1}\sigma_{nm,t+2}/2^{t+2}-\sigma_{nm,b(k)}/2^{k+1}.
\]
Indeed outside the prefix the signs cancel, inside subtract the mass at first differing bit $k+1$ from agreement (indices 0 opposite ends, 1 full overlap, $t+2$ divergence at turn $t+1$). The same formula uses the full brackets above for $B_*,Z$ replacing $\sigma$; $F$ uses $F_k=2^{-k}f_{nm,k}$ (likewise for $F'$). With the same diagonal factors the matrices of $B_*,Z$ use respectively
\[
M_k=e\operatorname{diag}(1/\pi_n)+R_k([v_d\sigma_d-\rho T_d])-F_k,\quad Z_k=R_k([w_d\sigma_d+2c\rho T_d-c^2J_d])+s_0F'_k
\]
(entrywise; apply the $R_k$ formula **after** the indicated class-wise averages including the $v,w$ factors, as in `cf`; tags are implicit inside brackets). Squared projection of the within-slot delta on its one prefix per depth is $2^k/\pi_n$, so $H_n=\sum_{k=0}^n 2^k[Z_k M_k^{-1}Z_k^t]_{nn}$.

For $c_n$ through seven take $i,j$ from $\max(k,1)$ through seven. Set $v_j=\pi_j(R_k([b_T\sigma_d+c^2J_d])_{nj}-s_0 F'_k(n,j))/u$. The same basis calculation gives
\[
c_n=\sum_{k=0}^n2^k\sum_{i,j}v_i v_j(u\delta_{ij}/\pi_i+h R_k(i,j)+F_k(i,j)).
\]
Indeed $v$ is the Haar density row of $D_7$ with column weights, the middle matrix represents $2uI-E$ after removing $D_\pi$ factors. This credit is computed exactly (`I7`).

`solve` approximates densities $A_s^{-1}L_s,A_s^{-1}K_s^*,T_d$ (`L0,Z0,T0`; transpose the second to use it on the right). It checks residuals entrywise below $10^{-26}$, so errors are below $10^{-22}$ by the row bound and geometric series. Symmetrize the first and third (both exact operators are self-adjoint by commutation); check rounded $M_k$ symmetry before elimination. The script adds $10^{-19}$ for diagonal cost error ($|K_s|<1$, total weight three, $|c|<2$), uses $10^{-20}$ outward for long $v,w$ (the norm of $w$ upward), and incurs below $10^{-20}$ entrywise in the short matrices by the displayed linear formulas.

`check_pole` floors both matrices to multiples of $10^{-17}$, subtracts $10^{-15}I$ from the first and adds $10^{-15}$ to each resulting inverse quadratic value before weighting. This bounds upward: border the first matrix by row $n$ of the second and its transpose, using that padded value as bottom diagonal. The rounded bordered matrix is positive semidefinite by Schur complement even after removing the bottom padding. Restoring exact entries adds the padding on all diagonals against an error of norm at most $17\cdot10^{-17}$ by row sums. Exact descending elimination checks positive pivots and sums squared transformed row entries divided by pivots. The finite experiment reports floors in trillionths: minimum pivot $2400609022$, minimum short margin $1695161$, long margin $32525602266$. Thus $B_*\succ0$; all margins in (13) exceed $10^{-7}$.

### Proof of (12)

Suppose (12) fails. Maximize $J$ at $x_I+y_I=1$ centered for either layer or any of the normalized rows. By §6 a maximizer of value $\lambda>0$ is centered for all these laws. In particular $w_{Q_f}\le0$ by testing row $i$ at $X_i$. Both layer diagonals are negative by the density bounds (on Y the diagonal of $P$ is at most $\chi+d_0<\rho$). Each entry can vary preserving the other layer's centering. Thus §6 gives for any test point $V$
\[
(\rho+e+\lambda)K(X_i,V)\ge(B K(X_\cdot,V))_i+\rho\mathbb E_f K(Y_{fi},V),
\]
\[
(\rho+\lambda)K(Y_{fi},V)\ge(P K(Y_{f\cdot},V))_i+\rho K(X_i,V),
\]
with equality testing each entry at itself. Those equalities give
$E_X=(\rho+e+\lambda)x_I-x_B-\rho w_I=0,E_Y=(\rho+\lambda)y_I-y_P-\rho w_I=0$.
Test instead at $X_j,Y_{fj}$ with weights $U^*(i,j),\mathcal C(i,j)$ respectively, and average rows and frames. Using symmetry of the product and $U((\rho+e)I-B)$ above (both skew terms pair to zero with the symmetric cone product) gives nonnegative
\[
U'=x_{X''}-s_0 x_B+\lambda x_U-\rho w_U,\qquad
V'=(\rho+\lambda)y_{\mathcal C}-y_{P\mathcal C}-\rho w_{\mathcal C}.
\]
On each pair of kernel $M_j$, use $X_j d_X^2+U_j d_Y^2\ge W_j F_{XY}$ by the determinant bound and the four-distance inequality of walks.md §5 (both signs by reversal). Here subscripts on weights refer to the three pair-specific coefficients, not list entries. Sum over the four kernels. Dividing the sum by two and expanding gives
\[
\mathcal R=(X'_G+X'_H)x_I+\rho y_I-2(W_G+W_H)w_I-x_{X''}-y_{\mathcal L}+2w_{W'}\ge0.
\]
Cancel using row sums, $y_M=y_{\mathrm{sym}(M)}$ for both $M=\mathcal C,P\mathcal C$ by symmetry of the product, and definitions of $\mathcal L,Q_f$:
\[
0\le\mathcal R+U'+V'-s_0E_X-E_Y-w_{Q_f}=\lambda(x_U+y_{\mathcal C}-s_0x_I-y_I).
\]
But $x_G+2x_H\le0$ by source centering. Hence $x_U\le(|A-A_H/2|+d_*+3(1+d_p)p_\psi)x_I$ and $y_{\mathcal C}\le(C+D+3p_\psi)y_I$ by Cauchy on the Markov kernels and the density bounds. This makes the right side negative, a contradiction.
