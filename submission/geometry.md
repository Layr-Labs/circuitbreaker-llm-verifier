# A finite dual for ordinary wire sums and its geometry

This file proves the facts about finite wire implementations used by walks.md and compression.md. All arrays and maps are over the binary field. Logarithms have base two except for the natural logarithm denoted by ln. The hypothesis throughout is an inequality on finite ordinary sums. No existence theorem for tensor spectral points is needed.

## 1. Wire sums and a finite dual

Use a finite set of sites. A wire of integer width \(b\ge0\) supplies the equality array on two \(b\)-bit arguments, one at either end. All results about arrays use \(\mathbb F_2\). A local map is an arbitrary array on the incident supply arguments and the demanded arguments of one site. A product of local maps summed over supply labels implements the array on the remaining arguments. Wires with equal endpoints can be handled within that site. Unused demanded bits can be set to zero at both ends. Packets with the same endpoints can be concatenated, and a path carries an equality by imposing equality at internal sites. Sums of implementations below are ordinary array sums, with no requirement of disjoint supports. These operations compose by distributing finite sums.

A vector of demanded widths \(A\) has one coordinate per unordered pair of distinct sites. We say \(D\leftarrow(S_1,\ldots,S_k)\) if the product of wires \(D\) is implemented by a sum of \(k\ge1\) terms using respective supply vectors \(S_j\). Multiple edges may be aggregated by adding widths. Call a nonnegative vector \(d\) **admissible** if every such exact identity satisfies
\[
                 d\cdot D\le \log\sum_j 2^{d\cdot S_j}.         \tag{1}
\]
In particular paths give the triangle inequality. The entries of \(d\) are interpreted as pseudodistances.

Fix a connected supply graph, with edge prices \(l_e\ge0\), allowing parallel edges with separate labels. For each integral demand \(A\) let \(G(A)\) be the infimum of \(\log\sum_j2^{l\cdot S_j}\) over all implementations from this graph. In this cost the supply vector uses the individual edges. This choice of scalar cost allows a separate implementation inside each summand. Concatenating two independent sums adds their costs. Thus \(G\) is nonnegative, increasing in each coordinate by pinning, and subadditive. It is finite by routing on paths. For real \(x\ge0\) set
\[
                 g(x)=\lim_{n\to\infty}G(\lceil nx\rceil)/n .
\]
The sequence in the numerator is subadditive, so dividing \(n\) into blocks of any fixed size and a remainder proves the limit equals the infimum. The path bound gives
\( |g(x)-g(y)|\le C\|x-y\|_1\)
for a fixed maximum path cost \(C\). Integer homogeneity follows by subsequences, hence rational homogeneity and then real homogeneity by continuity. The extension \(g(z)=g(z_+)\) to all vectors is sublinear.

**Dual claim.** For each \(x\ge0\) there is an admissible \(d\), with \(d_{uv}\le l_e\) on every supply edge \(e=uv\), for which \(g(x)=d\cdot x\).

First, for any exact identity as in (1) and any \(v\ge0\),
\[
              g(v+D)\le\log\sum_j 2^{g(v+S_j)}.              \tag{2}
\]
Expand \(n\) copies of that identity. For a particular branch word let \(n_j\) be its multiplicities. Implement separately the demands \(\lceil n_j(v+S_j)\rceil\) at costs within one of their infima, in addition to the local maps of the word. Their sum supplies at least the needed \(\lceil nv\rceil\) and every supply of the word, so pin off any excess. The cost for this word is at most
\(\sum_j n_j g(v+S_j)+o(n)\)
uniformly over the multiplicities. Indeed each of finitely many errors is at most \(\epsilon n_j+O_\epsilon(1)\). Sum the exponentials over words, take the log and divide by \(n\). The product formula for the word sum gives (2).

Let \(Q=\{p:p\cdot z\le g(z)\text{ for all }z\}\). It is compact since coordinates are nonnegative by testing negative unit vectors and bounded by the path bounds. Its support function is \(g\). To see this, prescribe \(f(x)=g(x)\) on the line through \(x\) and extend linearly one dimension at a time under the upper bound \(g\). The allowed values at a new vector \(w\) range from \(\sup_y(f(y)-g(y-w))\) to \(\inf_y(g(y+w)-f(y))\), over the old subspace. Subadditivity orders the endpoints and homogeneity verifies the extension. The zero vector needs no initial prescription.

Choose \(d\in Q\) maximizing \(d\cdot x+\epsilon\|d\|_2^2\), \(\epsilon>0\), and let \(u=x+2\epsilon d\). Then for every \(p\in Q\),
\[
            p\cdot u\le d\cdot u-\epsilon\|p-d\|_2^2 .
\]
Consequently
\[
  d\cdot z\le g(nu+z)-n g(u)
            \le d\cdot z+\|z\|_2^2/(4n\epsilon).
\]
Substitute \(v=nu\) into (2), subtract \(n g(u)\) and let \(n\to\infty\) to prove (1) for this \(d\). A subsequential limit as \(\epsilon\downarrow0\) remains admissible by closedness of each inequality, and supports \(g\) at \(x\). Each edge bound follows by supplying that one wire directly. This proves the claim.

**Midpoint extension.** Given an admissible \(d\), adjoin a site \(M\) to the graph of all old edges priced \(d\), with just two extra edges \(AM,BM\) priced \(d_{AB}/2\). For the demand consisting of one wire on every old pair plus one on each of those two new edges, \(g\) equals their total price. Indeed, in any implementation of \(n\) copies, tie together the two demanded packets at \(M\). This gives \(n\) additional \(AB\) bits on the old sites. At \(M\) a supply of widths \(a,b\) now contributes a matrix of rank at most \(2^{\min(a,b)}\), implementable by a wire of width \(\min(a,b)\) between \(A,B\) by matrix factorization. Its cost is at most \((a+b)d_{AB}/2\). Apply (1) at the old sites to prove the lower bound. The upper bound is direct. Applying the dual claim at this demand gives an admissible extension with all displayed edge prices unchanged, since each is individually bounded above. If the two sites are identical use the same point.

**Homogeneous form.** For any identity on any subset of the sites with a spanning tree of total \(d\)-length \(L\),
\[
                 d\cdot D\le\max_j d\cdot S_j+L\log k .       \tag{3}
\]
Take \(n\) powers and group the branch words by their multiplicities. In a group the total width on every pair is fixed. Use \(\lceil n\log k\rceil\) extra bits on each tree edge to select the word. At each site check agreement and membership in the group, allot packet segments in word order, and use the prescribed local maps. Connectedness gives exactly one common selector per word. There are at most \((n+1)^k\) groups. Use (1) and divide by \(n\). For one site the inequality is automatic. Identities on formally distinct sites can also be tested after assigning some sites to the same point, by pinning both arguments of each newly internal demand to zero, grouping maps and summing only internal supply labels. The image of a tree remains connected and has a spanning subtree of cost at most \(L\) after discarding loops and cycles. Unlike (1), (3) persists under arbitrary rescaling and limits of distance matrices.

## 2. Joint midpoint convexity from ordinary sums

We detail a binary identity to prove that any two midpoints \(U\) of \(A_0,A_1\) and \(V\) of \(B_0,B_1\) in a metric satisfying (3) obey
\[
               d(U,V)\le\tfrac12(d(A_0,B_0)+d(A_1,B_1)).     \tag{4}
\]
In particular midpoints are unique after quotienting distance zero.

Fix \(m\ge1\) and \(Q=2^m\). On subsets of \([Q]\), let \(L_i\) insert \(i\) when absent and give zero otherwise, and \(D_j\) delete \(j\) when present and give zero otherwise. Then \(D_jL_i+L_iD_j=[i=j]I\) by checking the two orders. At level \(b\) write \(R=\binom Qb\), \(R_\pm=\binom Q{b\pm1}\). For any \(|s|\le m\) choose \(1\le b<Q\) with \(R_\pm/R\le2^{\pm s}\). Indeed \(b\) can be an integer between \((Q-2^s)/(1+2^s)\) and \((Q+1)/(1+2^s)\), intersected with \([1,Q-1]\). Index the first \(2^{\lfloor\log R\rfloor}\) states at that level with \(\lfloor\log R\rfloor\) bits, transmitting the remaining bits of a \(Q\)-bit packet unchanged. Restrict the operator identity to the same end states. Its intermediate levels need at most \(Q\pm s+2\) bits including the spare bits and rounding.

Start with an \(m\)-bit equality with its ends regarded as two movable marks. For each summand arising below maintain a table \(z_{ab}\), bounding the implementation cost when the marks are at \(A_a,B_b\), after subtracting the cost of the auxiliary demanded wires introduced so far. Initially \(z_{ab}=m d(A_a,B_b)\). Put \(p=d(A_0,A_1)\), \(q=d(B_0,B_1)\).

A split of the first mark introduces a fresh \(Q\)-bit auxiliary equality on \(A_0,A_1\). Sum the old mark \(j\) against either \((D_jL_i)_{\beta\alpha}\) or \((L_iD_j)_{\beta\alpha}\), retaining \(i\) as new mark and the auxiliary arguments \(\alpha,\beta\). Their sum is the previous array with the renamed mark times the auxiliary equality. Placing both operations at the new mark permits the old placement there, paying \(Qp\). In the first term, when the new mark is at \(A_0\), one may put deletion and the old mark at \(A_1\) with an intermediate wire of width at most \(Q+s+2\). In the second term, when the new mark is at \(A_1\), the old mark may be at \(A_0\) using at most \(Q-s+2\). Therefore, writing \(z_0,z_1\) for the rows, after subtracting \(Qp\) the two children have bounds
\[
       (\min(z_0,z_1+c),z_1),\qquad
       (z_0,\min(z_1,z_0-c)),\qquad c=ps,
\]
with an additional uniform error \(2p\). The minima choose implementations of the same array. Keep the rounding errors separately.

Take \(c\) halfway between the two entries of \(z_0-z_1\), using \(s=0\) if \(p=0\). The differences start in \([-mp,mp]\) and are clipped above or below at \(c\). Their range halves, and the differences within each row stay in \([-mq,mq]\) since taking an entrywise minimum preserves this bound. After \(k\) such splits each table is entrywise at most the original one and has mixed difference of magnitude at most \(2mp/2^k\). Its mean is at most
\[
           \tfrac m2(d(A_0,B_0)+d(A_1,B_1))+mp/2^{k+1}.
\]

Now do one split placing the first mark at \(U\). In the first branch use the old mark at \(A_1\), with widths \(Q,Q+s+2\) as upper bounds along \(A_0,U,A_1\). In the second use the old mark at \(A_0\) with bounds \(Q-s+2,Q\). After subtracting the new \(Qp\) charge the cost adjustments are \(c/2,-c/2\), respectively, up to rounding. Take \(c\) to be the difference of the two row means. In the chosen row similarly put the second mark at \(V\), taking \(qs'\) to be its first entry minus its second. The last split makes either column cost its row mean, and the first adjustment then makes either row cost the table mean. The shifts are allowed by the difference bounds, with zero shifts at zero distances.

At every depth the two auxiliary output lengths are independent of choices. Summing children therefore restores the entire target, consisting of the \(UV\) equality and all auxiliary equalities. All implementations use the same six positions. In (3) the auxiliary charges cancel, the rounding is \(O((k+1)(p+q))\), and the selector charge is at most \((k+2)L\) on a fixed tree. Divide by \(m\), let \(m\to\infty\) and then \(k\to\infty\) to obtain (4).

Starting from a finite admissible metric, insert midpoints of every pair in finitely many insertions per round, repeating countably many rounds. All finite subconfigurations satisfy (3). Quotient distance zero and complete by Cauchy sequences. Inequality (4) extends the midpoint operation continuously, and (3) holds by continuity on every finite configuration. Repeated bisection gives constant-speed segments, since the distances of ordered dyadic points are forced by the triangle inequality and their total length. Uniqueness follows at the dyadics and hence everywhere. Write \([x,y]_s\) for interpolation at fraction \(s\). Applying (4) on subsegments gives
\[
 d([x,y]_s,[z,w]_s)\le(1-s)d(x,z)+s d(y,w).                 \tag{5}
\]
The same reasoning applies to any limit of countably many labels with designated midpoint labels if the finite distances after normalization converge and (3) holds before the limit.

## 3. A shifted two-wire factorization over the binary field

This section establishes the quantitative inequality needed in the geometry argument. For \(t,u>0\), \(S=t^2+u^2\) and \(-S<\delta<S\), the equality on two wires \(X_+X_-,Y_+Y_-\), of respective widths \(nt+o(n),nu+o(n)\), has a two-term decomposition. The first term has matrix rank at most \(2^{n\sqrt{S+\delta}+o(n)}\) across \(X_+Y_+\mid X_-Y_-\), the second at most \(2^{n\sqrt{S-\delta}+o(n)}\) across \(X_+Y_-\mid X_-Y_+\). There is no assertion about both ranks of a single term.

Use finite subsets \(I\) of the nonnegative integers, of energy \(h(I)=\sum_{i\in I}(i+1/2)\), as basis states. Define insertion and deletion \(c_i,a_i\) as above. Insertions commute with each other, deletions commute with each other, and \(a_i c_j+c_j a_i=[i=j]I\). Use the formal series
\[
       \psi(z)=\sum_{r\ge0}(c_r z^r+a_r z^{-r-1}),\qquad
       \psi_i(z)=[v^i]\psi(z+v).
\]
Here integer binomial coefficients, also for negative exponents, are taken modulo two. For \(I\) define \(Y_I(z)\) by expanding \(\prod_{i\in I}\psi_i(z)\) and putting all insertions to the left of all deletions **without** adding any commutation terms. Each coefficient of \(z^b\) in \(Y_I\) shifts energy by \(b+h(I)\), as each individual chosen operator shifts by its exponent plus \(i+1/2\).

Take nonempty \(I,J\) of the same cardinality and \(L=h(I)+h(J)-1\), a nonnegative integer. We have
\[
 (z+w)^L\big(Y_I(z)Y_J(w)+Y_J(w)Y_I(z)\big)
       = C_{IJ}\sum_{s\in\mathbb Z} z^{-s-1}w^s\,\mathrm{Id},
 \qquad C_{IJ}=\det[\tbinom{i+j}{i}]_{i\in I,j\in J}.        \tag{6}
\]
To see this, reorder the product of the two blocks, this time including every scalar term when a deletion in the first block passes an insertion in the second. Each partial matching of contracted pairs occurs once by successive commutations. The scalar for a pair \(i,j\) is the coefficient of \(v^i y^j\) in
\[
        \sum_{r\ge0}(z+v)^{-r-1}(w+y)^r
                    = (z+v+w+y)^{-1}.
\]
It equals \(\binom{i+j}{i}(z+w)^{-i-j-1}\), expanded in \(w/z\). In the reversed product we get the same rational functions expanded in \(z/w\), times the same reordered unmatched fields. Unless the matching is full, at least one member of each block remains, so the total pole order is at most \(L\). Multiplication by \((z+w)^L\) then makes the expansions equal, hence their sum zero. A full matching leaves one inverse factor. Its two expansions add to the indicated bilateral series. In characteristic two summing the coefficients over bijections gives the determinant.

These manipulations can be checked with every mode cut off at a finite integer and then stabilized coefficientwise. Between fixed states, a single reordered block has deletion modes from the input and insertion modes from the output, hence a finite Laurent polynomial. In a product of blocks a prescribed power of the variable of the first acting block fixes the intermediate energy, leaving finitely many states. In the partial matching expansion the unmatched reordered block similarly gives a finite Laurent polynomial. Prescribing the remaining total exponent of \(w\) in the first order bounds every contracted mode, since a nonzero differentiated insertion of mode \(r\) has exponent \(r-j\ge0\). Use \(z\) for the reverse order. Multiplication by the fixed polynomial preserves stabilization. This justifies (6) without operations on divergent coefficient sums.

Write \(D(H)\) for the number of states of energy at most \(H\), zero for negative \(H\). Use nonempty \(I,J\) of energy at most \(H\), and any output and input states \(\alpha,\beta\) of energy at most \(E\). Separate into blocks of fixed cardinality and fixed two energies. Extract \([z^{-s-1}w^s]\) in (6) for any integer \(s\). For the multiplier monomial \(z^{L-a}w^a\), the first product reaches intermediate energy at most \(E+h(J)+s-a\le E+H+s\). The reverse product reaches at most \(E-s-h(J)+a\le E+H-s\). Factoring each matrix product through the intermediate state gives a decomposition of \(C_{IJ}[\alpha=\beta]\) on cuts \((I,\alpha)\mid(J,\beta)\) and \((I,\beta)\mid(J,\alpha)\). Extend the blocks by zero, taking \(C_{IJ}=0\) on unequal sizes. The two ranks are bounded by
\[
                  \operatorname{poly}(H+1)D(E+H\pm s),
\]
respectively, since energies are half integers, cardinalities at most \(2H\), and \(0\le a\le2H\).

The matrix \(C\) is invertible over the binary field. Indeed \(P_{ir}=\binom ir\) on modes up to the largest one used has \((PP^\top)_{ij}=\binom{i+j}{i}\) by the coefficient identity for \((1+x)^{i+j}\). On equal-size index sets take the corresponding matrix of minors of \(P\). A minor vanishes unless the increasing column indices are componentwise at most the increasing row indices, by triangularity. Thus only columns of energy at most \(H\) occur when expanding a minor of \(PP^\top\). Expanding by multilinearity and grouping distinct intermediate indices gives the product of the restricted minor matrix and its transpose, with repeated indices vanishing. The restricted matrix is unit lower triangular in lexicographic order. Applying \(C^{-1}\) on the \(I\) index therefore makes the desired two equalities without increasing either rank.

For completeness,
\[
   \log_2 D(H)\sim c\sqrt H,\qquad
   c=2\sqrt{A}/\ln 2,\qquad
   A=\int_0^\infty\ln(1+e^{-x})\,dx .
\]
Indeed for \(\lambda>0\) the weighted state sum is
\(Z(\lambda)=\prod_{i\ge0}(1+e^{-\lambda(i+1/2)})\).
Under weights \(e^{-\lambda h(I)}/Z(\lambda)\) the occupancy indicators are independent, with success probabilities \((1+e^{\lambda(i+1/2)})^{-1}\). These statements follow by expanding the convergent product over finite subsets. As \(\lambda\downarrow0\), midpoint Riemann sums give
\[
  \ln Z\sim A/\lambda,\quad
  \mathbb E h(I)\sim A/\lambda^2,\quad
  \operatorname{Var}h(I)=O(\lambda^{-3}).
\]
For the mean use \(\int_0^\infty x/(1+e^x)\,dx=A\) by integration by parts. For variance sum \((i+1/2)^2e^{-\lambda(i+1/2)}\). All normalized tails are bounded by sums on unit intervals of a quadratic times a decreasing exponential. For the upper bound take \(\lambda=\sqrt{A/H}\) in \(D(H)\le e^{\lambda H}Z(\lambda)\). For the lower bound take \(\lambda=\sqrt{A/((1-\epsilon)H)}\) with \(0<\epsilon<1/2\). The variance bound puts probability \(1-o(1)\) on energies between \((1-2\epsilon)H\) and \(H\), so there are at least \((1-o(1))Z(\lambda)e^{\lambda(1-2\epsilon)H}\) such states. Let \(\epsilon\downarrow0\). Taking
\(H=(nt/c)^2\), \(E=(nu/c)^2\), \(s=\lfloor n^2\delta/c^2\rfloor\)
and restricting the demand dimensions \(D(H)-1,D(E)\) to the largest powers of two no greater than those dimensions proves the factorization claim. Restricting the four terminal indices cannot increase either rank.

In a metric satisfying (3), place the terminals anywhere. On the first cut choose two centers \(z_+,w_+\), on the second \(z_-,w_-\). A matrix factorization is implemented by sending each terminal argument to its center using an equality and joining the centers by the rank wire. Thus (3), divided by \(n\) and taken to the limit, gives
\[
 \begin{split}
 t d(X_+,X_-)+u d(Y_+,Y_-)
    \le \max_{\sigma=\pm}\big\{
    &t[d(X_+,z_\sigma)+d(X_-,w_\sigma)]\\
    +{}&u[d(Y_\sigma,z_\sigma)+d(Y_{-\sigma},w_\sigma)]
    +\sqrt{S+\sigma\delta}\ d(z_\sigma,w_\sigma)\big\}.
 \end{split}                                                    \tag{7}
\]

## 4. Squared convexity without a geometric hypothesis

**Normed planes.** Suppose the metric of an open part of a real normed plane satisfies (7). Every finite configuration fits by translation and scaling, so (7) holds throughout the plane. Let \(x,y\) be unit vectors where the norm has unique supporting linear forms \(f,g\) of dual norm one. At such an \(x\), for any fixed \(v\), \(\|x+hv\|=1+h f(v)+o(h)\). Indeed maximizing dual forms at \(x+hv\) converge to \(f\) by compactness and uniqueness, so comparing the two maximizers gives the expansion. Supporting forms exist by the sublinear extension argument of §1. Directions with unique support are dense by the same quadratic perturbation argument there, now on the dual unit ball, followed by unit normalization.

Put \(A_\pm=\|tf\pm ug\|_*\). We must have
\[
                    A_+^2+A_-^2\le2(t^2+u^2).
\]
Otherwise \(A_\pm^2\le(t+u)^2\le2S\) permits choosing \(-S<\delta<S\) such that \(A_\pm>\sqrt{S\pm\delta}\) for both signs. Let \(v_\pm\) be unit maximizing directions for the two forms. Put the terminals at \(x,-x,y,-y\) and use centers \(\eta v_\sigma,-\eta v_\sigma\). After division by two the corresponding right sides in (7) are
\[
                 t+u-\eta(A_\sigma-\sqrt{S+\sigma\delta})+o(\eta),
\]
both less than \(t+u\) for small positive \(\eta\). This contradicts (7).

The closed convex hull of the unique supporting forms is the dual unit ball, since its support function agrees with the norm on a dense set and hence everywhere. A point outside a compact convex set is strictly separated by the direction from its nearest Euclidean point in that set, by differentiating squared distances along segments. Thus equal support functions suffice. Convexity of the left side in \((f,g)\) extends the inequality to all dual unit forms. Taking \(t,u\) to be arbitrary dual norms, then applying the same inequality to the sum and difference, gives the parallelogram identity on the dual. It makes the norm Euclidean. Explicitly for \(Q(a)=\|a\|_*^2\), \((Q(a+b)-Q(a-b))/4\) is symmetric, equals \(Q(a)\) on the diagonal, and is midpoint-linear in \(a\) by the parallelogram identity. Continuity and vanishing at zero give linearity. Now \(\|x\|=\max_{\|f\|_*\le1}f(x)\) from the supporting-form argument gives a Euclidean primal norm in the dual basis.

**Sectors.** In a complete space with (3) and midpoints, suppose two constant-speed rays \(a,b\) at a common origin satisfy \(d(a(r),b(r))=cr\). On the nonnegative quadrant put
\[
             F(u,v)=[a(u+v),b(u+v)]_{v/(u+v)}
\]
with the common origin at \((0,0)\). This sends every affine segment to its geodesic with the same parameter. In fact at an interpolated parameter \((u,v)\), the interpolation of the two images is within \(cv\) of \(a(u+v)\) and \(cu\) of \(b(u+v)\), by (5) along the rays. The sum equals the distance between those two points, so uniqueness gives the assertion. Continuity follows from (5) and constant speed, including at zero.

The distances of this map are given by a seminorm. For an interior point \(p\), let \(N_p(w)\) be the constant speed along the line \(p+tw\). If \(q\) is another interior point write \(q=(1-s)p+sz\), \(0<s<1\), with \(z\) still interior. Compare the interpolations from \(p+tw/(1-s)\) and \(p\) to \(z\) for small \(t\) to obtain \(N_q(w)\le N_p(w)\). Exchanging the points proves equality. Homogeneity and the triangle inequality on small segments give a common seminorm and the segment assertion gives all distances, extending to the boundary by continuity. In rank two it satisfies (7) on an open part of its plane, so it is Euclidean by the previous paragraph. Rank at most one is already Euclidean after quotienting. In particular distances in this sector obey the ordinary cosine formula.

**Midpoints.** For any \(x,y,z\) and \(o=[x,y]_{1/2}\) we now prove
\[
        d(z,x)^2+d(z,y)^2\ge 2d(z,o)^2+\tfrac12d(x,y)^2.        \tag{8}
\]
Use the three segments from \(o\) to the three points, parametrized on \([0,1]\). View the segments at parameters \(r/j\) with distances multiplied by \(j\). For rational \(r\ge0\) these labels exist for all large integers \(j\), and adjoin countably many further labels obtained by repeatedly taking midpoints. Each fixed label stays at bounded distance in these units from the origin by (5). Successive subsequences and a diagonal subsequence give convergence of every pairwise distance. By (3) and the completion argument after (5), the limiting configuration extends to a complete space with (3) and unique segments. The original three lines of labels extend to rays by continuity. Each pair has linear separation at equal parameters because \(d(a(s),b(s))/s\) for two original segments is nondecreasing in \(s>0\) by (5), so has a limit at zero. At parameter one the limiting distances are at most the original endpoint distances.

Write \(A=d(x,o)=d(y,o)\), \(B=d(z,o)\), assuming both positive since zero cases are immediate. The first two limiting rays are opposite on one line. By the sector calculation write \(u,v\) for the cosines with the third ray. Comparing the first two rays at parameter \(T\) via the third at parameter one gives
\[
       2TA\le\sqrt{(TA)^2+B^2-2TABu}
                    +\sqrt{(TA)^2+B^2-2TABv}.
\]
Subtract \(2TA\) and let \(T\to\infty\) to obtain \(u+v\le0\). The sum of squares of the limiting distances to the third ray at one is at least \(2A^2+2B^2\). This proves (8). Bisection on subsegments gives for all \(s\in[0,1]\) by continuity
\[
    d(z,[x,y]_s)^2\le(1-s)d(z,x)^2+s d(z,y)^2
                                    -s(1-s)d(x,y)^2.             \tag{9}
\]
Indeed the right side is a quadratic whose midpoint correction on any parameter subinterval is exactly that of (8).

## 5. Full tensor prices and a demand for one center

We now extend the wire formalism to arrays of all formats. Work throughout
over \(\mathbb F_2\). All logarithms are binary. For any tuple
\(x=(x_1,\ldots,x_k)\) in a metric space \(Y\), put
\[
                 J_Y(x)=\inf_{z\in Y}\sum_{i=1}^k d(z,x_i).
\]
For arbitrary binary \(k\)-index truth arrays, we will turn this expression into
a lower bound on supply cost. The new ingredient is that the binary array can be
chosen separately for each tuple in a tensor product.

### 5.1. Prices on all tensors

A tensor here is a finite array with one local vector space at each site.
Multiple legs at a site are grouped by taking tensor products of their spaces,
and an unlisted site has dimension one. A local image applies one linear map
at each site. A price \(P\) on nonzero tensors is nonnegative, additive on
tensor products, nonincreasing under local images with nonzero output, and
satisfies for nonzero sums
\[
 P\left(\sum_j T_j\right)
    \le \lambda\log\sum_j 2^{P(T_j)/\lambda}                    \tag{10}
\]
for some fixed \(0<\lambda<\infty\), ignoring zero summands. Local basis changes
are harmless. The scalar unit and all nonzero product vectors have price zero.
The distance between two sites is the price of their binary wire. In particular
it is a pseudometric by concatenating wires. For integral \(a\ge0\), a leg of dimension at most \(2^a\)
can move from \(u\) to \(v\) at a price increase at most \(a d(u,v)\),
by attaching a wire and using local maps, with zero padding for an unused part of its alphabet. This also gives the reverse bound.
We allow coincident sites by grouping their legs. Separating them as distinct
formal labels would give the same values whenever their mutual distances are
zero, by the transport bound in both directions.

Every finite admissible wire table \(d\) of §1 extends to such
a price with \(\lambda=1\). In fact fix a finite list of nonzero tensors
including the binary wires on all distinct pairs. In the proof of the dual claim,
use as demand coordinates the multiplicities of these tensors, and as supplies
the wires on the complete graph priced at \(d\). Implementing a product means
it is the ordinary sum of local images of the supplied wire products. The
argument defining \(G,g,Q\) remains valid. For monotonicity one can project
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
with a one on every binary wire and zero elsewhere. At this direction \(g\)
is the sum of the \(d\)'s, by direct supply and the old admissibility bound
on every power. Thus the wire entries of the supporting vector attain exactly
their individual upper bounds \(d\). Local restrictions give monotonicity, and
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
spaces carrying such an assignment \(P\) on all finite placements, with
\(\lambda=1\). This still covers every finite admissible wire table. For
limits it is useful to allow other scales. On a finite connected list with a
spanning tree of total length \(L>0\), (10) holds with \(\lambda=L\), even
if its initial scale was different. Indeed expand \(n\) copies of the sum,
group by multiplicities \(n_j\), and send the word selector to all sites via
the tree at cost at most
\(L\lceil\log(n!/\prod n_j!)\rceil\). Within this group a single product
\(\prod_j T_j^{\otimes n_j}\) suffices in addition to the selector. Every site
uses local permutations according to the selector word and rejects invalid
selectors. This produces the exact group sum. The original (10) charges
\(o(n)\) above the largest group price for the polynomial number of groups.
Now
\[
   \sum_j n_j P(T_j)+L\log(n!/\prod n_j!)
                  \le nL\log\sum_j2^{P(T_j)/L}
\]
by the multinomial expansion. Divide by \(n\) to conclude. One may replace
\(L\) throughout by any positive upper bound, also if the tree has length zero.
In particular the homogeneous bound of (3) holds at every scale.
If the exact tree has length zero all prices on that list vanish by transport.

### 5.2. Adding a site at a specified minimum

Fix any finite old list of sites with price \(P\) at scale \(\lambda>0\).
For a nonzero tensor \(T\) on these and one new site \(o\), define
\[
 B(T)=\sup_{n\ge1,\,\ell}\frac1n P(\ell(T^{\otimes n})),
\]
where \(\ell\) is a single arbitrary functional on the joint new-site leg of
the \(n\) copies, and outputs that are zero are omitted. Repeating a closure
independently shows the supremum is unchanged if the powers are required to be
multiples of any fixed positive integer. Every extended price is at least
\(B(T)\) on \(T\). There exists an extension giving equality, as we now prove.

On any finite list of nonzero enlarged tensors \(T_i\), including \(T\),
and for nonnegative rational \(x_i\) with \(d x_i\) integral, define
\[
        b(x)=B\left(\bigotimes_i T_i^{\otimes d x_i}\right)/d.
\]
Homogeneity of \(B\) on powers follows by the multiples observation. Independent
closures on common multiples make \(b\) superadditive. Adding one factor \(T_i\)
increases \(B\) by a number between zero and
\(\lambda\log\prod_v\dim (T_i)_v\), where the dimensions range over its local
spaces. For the lower bound isolate a nonzero coordinate of that factor at
all sites. For the upper bound expand all the added copies in coordinates.
Each term leaves a closure of the other factors times local product vectors,
and (10) charges at most the stated increment per copy. Thus \(b\) is Lipschitz
and extends to the real nonnegative orthant as a homogeneous concave function.

At a strictly positive rational vector \(x\), choose a linear majorant \(u\cdot y\) of
\(b(y)\) attaining equality at \(x\). For instance apply the sublinear extension
argument of §1 to \(-b\) on the orthant, setting the sublinear
upper bound to the sum of the corresponding coordinate increment bounds on the
negative part minus \(b\) on the positive part. Sublinearity follows by
superadditivity and the increment bounds, since cancellation of positive and
negative mass on any coordinate uses at most that increment. Explicitly, if
\(m_i=\lambda\log\prod_v\dim(T_i)_v\) and
\(c=y_++z_+-(y+z)_+=y_-+z_--(y+z)_-\),
then \(b((y+z)_+)\ge b(y_+)+b(z_+)-m\cdot c\). This proves the required subadditivity of \(m\cdot y_--b(y_+)\). Negate a supporting minorant for this function at \(x\) to obtain \(u\). The majorant
satisfies the same individual bounds on \(u_i\) by testing small positive and
negative increments. For an old tensor the increment is exactly its old price
because it passes untouched through every closure. A local image relation
\(T_i\to T_j\) implies \(u_i\ge u_j\), by replacing a small rational number
of copies of \(T_j\) per unit by \(T_i\). Indeed \(b\) cannot decrease by that
replacement. A local map at the new site is absorbed into the closing
functional. Product identities give equality of the corresponding sums of
coordinates by testing both replacements.

For a relation \(T_i=\sum_j T_j\), expand \(n\sigma\) copies of \(T_i\) in
the product with multiplicities \(nx\), where \(0<\sigma\le x_i\) is rational
and \(n\) runs through common multiples of the denominators. Under any closure,
a term with counts \(a_j\) has price at most
\(nu\cdot x-n\sigma u_i+\sum_j a_j u_j\) by the majorant. Applying (10) on
the old sites to the full word expansion gives at most
\[
  nu\cdot x-n\sigma u_i+n\sigma\lambda\log\sum_j2^{u_j/\lambda}.
\]
For the original mixed product the supremum after division by \(n\) is \(b(x)=u\cdot x\), so the entries obey
(10). Letting \(x\) tend to the unit coordinate of \(T\) and taking a convergent
subsequence gives the same relations and equality \(u_T=B(T)\). Exhaust
finite lists as in §5.1 to obtain the promised extension at scale \(\lambda\).

Apply this to \(T\) consisting of one binary wire from each of \(k\) specified
old points \(x_i\) to a single new site. Its closures on \(t\) copies are all
binary arrays of \(k\) legs of dimension \(2^t\), even when some sites
coincide. Write
\[
    R_t(P,x)=\max_{A\ne0}P(A;x)/t,\qquad R(P,x)=\sup_{t\ge1}R_t(P,x).
\]
We can therefore adjoin one site \(o\) with
\(\sum_i d(o,x_i)=R(P,x)\), preserving all old prices simultaneously. Every
old point \(z\) gives the reverse bound \(R(P,x)\le\sum_i d(z,x_i)\) simply
by delivering all legs from \(z\).

### 5.3. Uniform approximation of the center cost

For each fixed \(k\) and \(\epsilon>0\), for all sufficiently large integers
\(t\) and **all** test spaces and \(k\)-tuples,
\[
                R_t(P,x)\ \ge\ (1-\epsilon)J_Y(x).            \tag{11}
\]
The threshold need not be computed. Here is a compactness proof including
the role of the ambient space.

Suppose there are counterexamples \(t_j\to\infty\). Scale each metric and price
by the reciprocal of its tuple diameter, positive since a collapsed tuple has
zero cost. The resulting price has a possibly varying scale. We need only treat \(0<\epsilon<1\) and tuples of positive diameter, since otherwise (11) is immediate. Use a countable
list of labels consisting of the original \(k\) labels and all midpoint recipes
obtained by finitely many midpoint operations on them. All distances are at
most one by joint convexity. Restrict the prices to these formal labels by
grouping coincident legs. They are uniformly bounded at each fixed tensor by
transport. After passing to a diagonal subsequence obtain limiting distances
and prices \(P_*\) on this list. On every finite sublist the price axioms hold
with a finite positive scale, for example its number of sites, by the
tree estimate of §5.1. This step avoids any assertion of uniform bounds on the
original scales. Also (3) passes to every fixed configuration. Let \(Z\) be the
completion of the metric quotient of the recipe list, with midpoint operation
extended by (4). All the squared convexity conclusions of §4
apply. Since each fixed recipe gives a candidate center in the examples and
recipes are dense in \(Z\), we have
\[
                 \limsup_j J_{Y_j}(x_j)\le J_Z(x_*),
\]
where all data on the left are now normalized.

We claim \(R(P_*,x_*)\ge J_Z(x_*)\). Apply §5.2 on each initial finite sublist
containing the original tuple, adding one site at sum \(R(P_*,x_*)\).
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
squared convexity containing \(Z\) and the new point \(o\).
The embedded \(Z\) is closed and geodesically convex by its prescribed
midpoints, uniqueness, and completion.

Project \(o\) to the nearest point \(p\in Z\). Existence follows since the
midpoint inequality (8) makes any minimizing sequence Cauchy. Applying (9)
to the segment from \(p\) to any \(w\in Z\), using minimality at \(p\), then
dividing by the positive segment parameter and letting it decrease to zero,
gives
\[
                   d(o,w)^2\ge d(o,p)^2+d(p,w)^2.
\]
Thus \(J_Z(x_*)\le\sum_i d(p,x_{*,i})\le R(P_*,x_*)\), as claimed.

Finally for any fixed \(a\ge1\) and nonzero \(2^a\)-cubical tensor \(A\),
pad \(\lfloor t_j/a\rfloor\) copies of \(A\) to local dimension \(2^{t_j}\).
The padding has a local left inverse. Additivity and convergence give
\[
    \liminf_j R_{t_j}(P_j,x_j)
          \ge P_*(A;x_*)/a .
\]
Take the supremum over \(A,a\). This contradicts the claimed failures of
(11), since \(J_Z(x_*)\ge 1\) by the diameter normalization.

## 6. Tangent cones and simultaneous centering

We work in any complete metric space with midpoints satisfying joint distance convexity (5) and squared convexity (9), equivalently using their midpoint versions and bisection. For a finite random point \(X\), the barycenter \(b=\operatorname{bar}X\) minimizes \(\mathbb E d^2(X,b)=v(X)\). The squared midpoint inequality makes every minimizing sequence Cauchy and gives uniqueness. Testing minimality along \([b,z]_s\) in (9), dividing by \(s>0\) and letting \(s\downarrow0\) gives
\[
                 \mathbb E d^2(X,z)\ge v(X)+d^2(b,z).
\]
Thus \(2v(X)\le\mathbb E d^2(X,X')\) for an independent copy \(X'\).

### Cone products

A cone here is such a space with tip \(0\), norm \(\|U\|=d(0,U)\), and dilations \(tU\) for \(t\ge0\) composing multiplicatively, with \(1U=U,\ 0U=0\). We require the product
\[
             K(U,V)=(\|U\|^2+\|V\|^2-d^2(U,V))/2
\]
to be homogeneous separately in each argument. In particular \(\|tU\|=t\|U\|\), and the triangle inequality gives \(|K(U,V)|\le\|U\|\|V\|\). We also have
\[
 |K(U,Z)-K(U,V)-K(W,Z)+K(W,V)|\le d(U,W)d(Z,V).
\]
Indeed the squared midpoint bound at the midpoint of \(U,V\), tested at \(W,Z\), and the triangle inequality between \(W,Z\) give
\(d^2(U,V)+d^2(W,Z)\le d^2(U,W)+d^2(V,Z)+d^2(U,Z)+d^2(V,W)\).
Interchanging \(V,Z\) gives the other sign. Thus the absolute difference is at most \((d^2(U,W)+d^2(Z,V))/2\). Subdivide \(UW,ZV\) into \(n,m\) equal parts and sum over all pairs of parts. The differences telescope. Take \(n/m\to d(U,W)/d(Z,V)\), with zero distances immediate. In particular \(K(U,\cdot)\) is \(\|U\|\)-Lipschitz.

For \(b=\operatorname{bar}X\) in a cone, minimizing on the ray \(tb\) gives
\[
  \mathbb E K(X,b)=\|b\|^2,\qquad v(X)=\mathbb E\|X\|^2-\|b\|^2,
  \qquad \mathbb E K(X,Z)\le K(b,Z)
\]
where the last assertion follows from the variance inequality. Thus tip centering is equivalent to \(\mathbb E K(X,Z)\le0\) for all \(Z\). For \(M=[U,V]_{1/2}\) these identities give \(\|M\|^2=(\|U\|^2+\|V\|^2)/2-d^2(U,V)/4\), since \(M\) minimizes the two-point average by the triangle inequality. By bisection (9) is equality for \(z=0\). Write \(U\oplus V=2M\). Then
\[
 \|U\oplus V\|^2=\|U\|^2+\|V\|^2+2K(U,V),\qquad
 K(U\oplus V,Z)\ge K(U,Z)+K(V,Z).
\]

### Tangent construction

At any point \(b\) in the original space use representatives \(U=(u,a)\), \(a\ge0\), with \(U_s=[b,u]_{as}\) for small \(s>0\). The pseudometric
\[
 d_0(U,V)=\lim_{s\downarrow0}d(U_s,V_s)/s
\]
exists by (5), since the ratio decreases as \(s\) decreases. Quotient by zero distance and complete. Multiplying \(a\) by \(t\ge0\) gives dilations multiplying distances by \(t\). The tip has \(a=0\). The map \(\log_b u=(u,1)\) contracts distances and preserves distances from \(b\). For \(p,q\ne b\) the comparison cosine
\[
 \frac{d^2(b,p)+d^2(b,q)-d^2(p,q)}{2d(b,p)d(b,q)}
\]
is nondecreasing as either point moves towards \(b\) along its segment by (9). Its limit on approaching \(b\) on both segments is therefore independent of their positive relative speeds. This proves separate homogeneity of the resulting product, extended by continuity including zero vectors.

For two representatives let \(m_s=[U_s,V_s]_{1/2}\) and \(Z(s)=(m_s,1/s)\). For \(0<t<s\), (5) bounds both distances from \(Z(s)_t\) to \(U_t,V_t\) by \(t d(U_s,V_s)/(2s)\). By the midpoint inequality,
\[
 d_0(Z(s),Z(t))^2\le d^2(Z(s)_t,m_t)/t^2
 \le\tfrac14\big(d^2(U_s,V_s)/s^2-d^2(U_t,V_t)/t^2\big).
\]
The limit of \(Z(s)\) is a midpoint by the bounds on both endpoint distances. Testing the original midpoint inequalities at parameter \(s\) and dividing distances by \(s\) gives both inequalities in the limit. Indeed each distance to the moving midpoint after division bounds the corresponding \(d_0\) distance from above, and the distances on the right between fixed representatives converge after division. Joint convexity extends midpoints to the completion. Thus the tangent space is a cone of the required kind.

If \(b=\operatorname{bar}X\), then \(\log_b X\) is tip centered. In fact \([b,X]_s\) still has barycenter \(b\), since its root mean squared distance to every test point is at least \(\sqrt{v(X)}-(1-s)\sqrt{v(X)}\). Apply the variance inequality at a test \(U_s\), divide by \(s^2\), and take the limit, then use density. Also for any chosen base \(b\), if \(x=\operatorname{bar}Y\), then
\[
      \mathbb E K(\log_b x,\log_b Y)\ge\|\log_b x\|^2
\]
by contraction and the original variance inequality at \(b\).

### Perpendicular projection

In a cone let \(e\) be unit, \(t>0\), and \(k=K(X,e)\). For \(P_s=[te,X]_s\) the squared radius identity above and \(d(te,P_s)=s d(te,X)\) give \(K(P_s,e)=t+s(k-t)\). Thus
\[
       d^2(P_s,(t\pm s)e)=s^2(d^2(te,X)+1\mp2(k-t)).
\]
In the tangent cone at \(te\), the outward and inward radial units \(E,-E\) therefore have products \(k-t,t-k\) against \(\log_{te}X\). By homogeneity and completion their products are opposite against every point.

The product with \(E\) is additive under \(\oplus\) by using also \(-E\). For a signed radial multiple \(A\), \((V\oplus A)\oplus(-A)\) consequently has norm \(\|V\|\) and product at least \(\|V\|^2\) with \(V\). It equals \(V\). Applying the product inequality to this inverse gives exact additivity against every test when adding \(A\). Thus subtracting \(K(V,E)E\) yields its perpendicular component in the closed convex cone \(E^\perp=\{Z:K(Z,E)=0\}\). Pair products split into products of the real coordinates plus products of the perpendicular components.

Write \(\log_{te}X_i=(k_i-t,U_i)\), \(k_i=K(X_i,e)\). From norm preservation and distance contraction,
\[
 \|U_i\|^2=\|X_i\|^2-k_i^2,\qquad
 K(U_i,U_j)\ge K(X_i,X_j)-k_i k_j.
\]
If \(te\) is the barycenter under probabilities \(p'_i\), the logarithms are centered so \(U_i\) are tip centered at these weights by testing perpendicular directions. Moreover \(\sum p'_i k_i=t\).

### Simultaneous centering

Let \(D\) be self-adjoint in \(\langle u,v\rangle_\mu=\sum_i\mu_i u_i v_i\) on a finite index set with positive masses \(\mu_i\), with \(D_{ij}\ge0\) for \(i\ne j\). Call probabilities \(p\) admissible if
\[
       \sum p_i k_i=0\ \Longrightarrow\ \langle k,Dk\rangle_\mu\le0.
\]
Allow zero probabilities. For any nonempty finite family of admissible probabilities take the supremum of
\[
        J(X)=\sum_{ij}\mu_i D_{ij} K(X_i,X_j),\qquad
        \sum_i\mu_i\|X_i\|^2=1
\]
over all cones and lists tip centered for some family member. **If positive, the supremum is attained and every maximizing list is centered for every member.**

Indeed the supremum is finite by the norm bounds. Take a maximizing sequence centered at one fixed member after a subsequence. In each cone form all countably many expressions from the tip and list using midpoints and nonnegative rational dilations. Each expression has uniformly bounded radius, so a diagonal subsequence gives limits of all pair distances. Quotient the limiting pseudometric and complete. Midpoints and rational dilations descend and extend by continuity with their metric inequalities and identities. Real dilations follow by \(d(sV,tV)=|s-t|\|V\|\). Centering passes by the product tests on all expressions and then by density. The limiting cone and list attain the supremum.

If \(\langle k,Dk\rangle_\mu>0\), every admissible probability pairs with \(k\) with the same strict sign. Indeed \(v=|k|\) coordinatewise also gives a strictly positive form by the off-diagonal signs. Choose the sign of \(k\) giving \(\langle v,Dk\rangle_\mu\ge0\). The segment from \(v\) to this signed vector has strictly positive form. Each admissible probability pairs positively with \(v\) and cannot vanish on the segment.

Suppose a maximizer centered at \(p\) has nonzero barycenter \(te\) at another member \(p'\). Then \(\sum p_i k_i\le0<\sum p'_i k_i\), so \(\langle k,Dk\rangle_\mu\le0\). Perpendicular projection gives a list centered at \(p'\) with
\[
 J(U)\ge J(X)-\langle k,Dk\rangle_\mu\ge J(X)>0.
\]
Here diagonal entries give equality in the projection formula. The weighted squared norm drops strictly. Rescaling gives a contradiction.

Finally let the positive maximum be \(\lambda\). If one of these centering laws omits index \(i\), varying \(X_i\) freely preserves that centering. Thus \(J-\lambda\sum_j\mu_j\|X_j\|^2\) is maximal there by homogeneity. When \(\lambda>D_{ii}\), for all \(V\)
\[
          \lambda K(X_i,V)\ge\sum_jD_{ij}K(X_j,V),
                 \qquad\text{with equality at }V=X_i .
\]
Indeed \(X_i\) maximizes \(2\sum_{j\ne i}D_{ij}K(X_j,V)-(\lambda-D_{ii})\|V\|^2\). For \(b_i=\sum_{j\ne i}D_{ij}>0\) this makes it the barycenter of the neighbors multiplied radially by \(b_i/(\lambda-D_{ii})\) with probabilities \(D_{ij}/b_i\). Apply the barycenter product identities. If \(b_i=0\) it is the tip.

## 7. A directed comparison with split same-slot and overlap corrections

### Setting and witness

In each of three slots take the finite word law of walks.md §6 with cutoff \(K=15\): for \(1\le n\le K\), \(2^{n+1}\) words \(i=(i_1,\ldots,i_{n+1})\in\{0,1\}^{n+1}\) (initial end and \(n\) turns), each of within-slot probability \(\pi_n/2^{n+1}\), plus finitely many merged long-word copies of total mass \(\pi_{\rm tail}=1-\sum_{n=1}^K\pi_n\) split into four equal virtual classes of mass \(\pi_{\rm tail}/4\). Let \(p\) choose a uniform slot and then a word from this law. Let \(f\) be an independent finite frame with signs \(s_f(i)=\pm1\) balanced on each slot at every length, \(\mathbb E_f s_f(i)s_f(k)=0\) across slots, and same-slot correlation \(\sigma_{ij}=\mathbb E_f s_f(i)s_f(j)\) given by: the overlap-class table \(\sigma_{nm,j}\) of walks.md §6 for \(n,m\le K\) (\(j=0\) opposite ends, \(j=1\) full overlap, \(j=t+2\) divergence after \(t<\min(n,m)\) turns); \(0\) between short and long words; and \(1\) or \(-1/3\) on equal or distinct long virtual classes.

In the real \(p\)-weighted inner product let \(I\) be identity, \(G\) within-slot resampling, \(H\) uniform other-slot resampling, \(T=sGs\), \(R=sHs\), \(T_0=\bar T\), \(\bar R=0\), and Markov kernels \(M_1=G+T,\ M_2=G-T,\ M_3=H+R,\ M_4=H-R\). Fix exact rationals
\[
 \beta=.0279025,\quad \chi=.0900597,\quad \rho=1-\beta,\quad a=\tfrac13-\beta,\quad g=\tfrac23,
\]
\[
 C=.0425697,\quad D=.6210848,\quad z=.0272403,\quad
 \tau=(1.0000296,\ .9884596,\ 1.0113270,\ .9627193).
\]
Set \(P=(a-\chi)(G-T)+g(H-R)+\chi G=aG+gH-(a-\chi)T-gR\) (row sum \(\rho\)) and \(\mathcal C=C(G+T)+D(H+R)\). By slot balance, \(G^2=G,\ GH=H,\ H^2=(G+H)/2\), likewise for \(T,R\), with zero cross-products. Hence \(\mathcal L=P+(\rho I-P)\mathcal C=\sum_{j=1}^4 u_j M_j\) has \(\sum_j u_j=\rho\) and
\[
 u_1=\rho C+\tfrac{\chi(1-C)}2,\quad u_2=a+gC-\tfrac{gD}2-u_1,\quad
 u_3=\rho D-\tfrac{\chi D}2,\quad u_4=g-gC+\tfrac{gD}2-u_3.
\]
Put \(W=\sum_j u_j\tau_j M_j\), \(X'=\sum_j u_j\tau_j^2 M_j\), and in the \((G,H,T,R)\) basis define
\[
 s_0=\frac{2(W_G+W_H)}{\rho}-1,\qquad
 e=\frac{X'_G+X'_H}{s_0}-\rho,\qquad
 h=\frac{X'_T}{s_0},\qquad b_*=\frac{h}{\rho^2}.
\]
Define the self-adjoint overlap correction \(F\) on same-slot words of lengths \(n,m\le4\) (zero otherwise) by conditional within-slot density
\[
 F(i,j)=\sum_{k=0}^{\min(n,m)} f_{nm,k}\,{\bf1}_{i_{1:k}=j_{1:k}}(-1)^{i_{k+1}+j_{k+1}},
\]
symmetric in \((n,m)\), with \(10^7 f_{nm,k}\) entry \(k\) (from zero) of row \((\min(n,m),\max(n,m))\) in the integer table `F0` in `certify.py`. On overlap classes \((n,m,j)\), \(F\) evaluates to \(-f_{nm,0}\) (\(j=0\)), \(\sum_{k=0}^{\min(n,m)}f_{nm,k}\) (\(j=1\)), and \(\sum_{k=0}^t f_{nm,k}-f_{nm,t+1}\) (\(j=t+2\)). Averaging over bit \(j_{k+1}\) gives zero, so \(Fv=0\) for every function constant on each slot and length; thus \(FG=GF=FH=HF=0\). Put \(\mathcal B=zG+hT_0+F\).

### Cone inequality and source tests

With \(K(A,B)=(\|A\|^2+\|B\|^2-d^2(A,B))/2\), write \(x_M,w_M,y_M\) for the \(p\)-weighted (frame-averaged) sums \(\sum_{i,k}p_i M(i,k)K(\cdot,\cdot)\) on \((X_i,X_k),(X_i,Y_{fk}),(Y_{fi},Y_{fk})\); symmetry of \(K_X\) gives \(x_M=x_{M^*}\). We prove that if \(X\) is tip-centered under \(p\) in any complete cone of §6, then
\[
 \boxed{J=2\rho w_I-(\rho+e)x_I+x_{\mathcal B}-\rho y_I+y_P\le0.}     \tag{12}
\]

Set \(L=hT_0+F\), \(E=(\rho+e)I-L\), \(A=(X'_G-s_0 z)/(\rho+e-z)\), \(A_H=X'_H/(\rho+e-z)\), \(U_c=-s_0 F E^{-1}\), \(\mathcal U=AG+A_H H+U_c\). Then \(U_c^*=-s_0 E^{-1}F\) satisfies \(E U_c^*=-s_0 F=U_c E\), and \(U_c G=GU_c=U_c H=HU_c=0\). Put \((q_0,q_1,q_2,q_3)=2W-\rho(A+C,A_H+D,C,D)\) and \(\mathcal Q_f=q_0 G+q_1 H+q_2 T+q_3 R-\rho U_c\). For same-slot operators with conditional densities \(\rho_a,\rho_b\), composition gives \(\rho_{ab}(i,k)=\mathbb E_{m\mid\text{slot}}[\rho_a(i,m)\rho_b(m,k)]\), so \(\|\rho_{ab}\|_\infty\le\|\rho_a\|_\infty\|\rho_b\|_\infty\). With \(f_*=\max_{n,m}\sum_k|f_{nm,k}|\), we have \(\|\rho_L\|_\infty\le h+f_*<\rho+e\); the Neumann series for \(E^{-1}\) gives
\[
 \|\rho_{U_c}\|_\infty=\|\rho_{U_c^*}\|_\infty\le d_*=\frac{s_0 f_*}{\rho+e-h-f_*}.
\]
The registered script `certify.py` checks in exact rational arithmetic: \(0<\chi<a\); \(u_j,\tau_j,A,A_H,C,D,s_0,e,h,z,\rho\beta+e-z>0\); \(C+D<1\); \(\rho+e>h+f_*\); \(A>d_*\); \(|A-A_H/2|+d_*<s_0\); \(q_0>|q_2|+\rho d_*\); \(q_1>|q_3|\); \(z+h\sigma_{nm,j}+F(n,m,j)>0\) on all short classes; \(z>h/3\); and \(z+h+f_*<\min(\rho+e,\,2h)\). Hence \(\mathcal B,\mathcal U,\mathcal U^*,\mathcal Q_f\) are entrywise nonnegative.

### Centering matrix and Haar-basis Schur complement

The self-adjoint operator of (12) on \(X\oplus Y\) (each layer of mass \(1\)) is
\[
 \mathcal D=\begin{pmatrix}-(\rho+e)I+\mathcal B&\rho\mathbb E\\\rho\mathbb E^*&-\rho I+P\end{pmatrix},
\]
with nonnegative off-diagonal entries. Split scalar lists orthogonally into: (1) overall constants (plus the nullspace \(\{(0,c_f\mathbf1):\mathbb E_f c_f=0\}\) annihilated by \(\mathcal D\)), (2) frame-independent centered slot constants (and frame-dependent ones on \(Y\), where \(\mathcal D=-I\prec0\) and \(v_i\) vanishes), and (3) within-slot centered lists. On (1), \(\mathcal D\) has matrix \(\begin{pmatrix}-(\rho+e-z)&\rho\\\rho&0\end{pmatrix}\) of determinant \(-\rho^2<0\) (one positive, one negative eigenvalue, \((Y,Y)\) inverse entry \((\rho+e-z)/\rho^2\)). On (2), \(G=I,\ H=-I/2,\ T=R=F=0\), so the \(Y\)-block is \(-1\), the negative Schur complement is \(-(\rho\beta+e-z)I\prec0\), and the \((Y,Y)\) inverse entry is \(-(\rho+e-z)/(\rho\beta+e-z)\). On (3), \(G=H=0\) and \(\rho I-P_f=\rho I+(a-\chi)T+gR\); on the three slot signs, \(T=I_3\) and \(R=(J_3-I_3)/2\), giving \((1-2\beta-\chi)I_3+\frac13 J_3\) with positive eigenvalues \(2\rho-\chi\) and \(1-2\beta-\chi\). Hence
\[
 N_f=(\rho I-P_f)^{-1}=\frac{I-G-T}{\rho}+dT+jR,
\]
\[
 d=\frac{1}{3(2\rho-\chi)}+\frac{2}{3(1-2\beta-\chi)},\qquad
 j=\frac{2}{3(2\rho-\chi)}-\frac{2}{3(1-2\beta-\chi)}.
\]
With \(h_c=\rho-\rho^2 d\), we get \(\rho^2\bar N=\rho I-h_c T_0\), so the negative Schur complement on (3) is \(-B_*\) where \(B_*=E-\rho^2\bar N=eI+(h_c-h)T_0-F\). Below we prove \(B_*\succ0\); thus \(\mathcal D\) has positive index one, and both layer laws are admissible.

For any source word \(i\) set \(\delta_i={\bf1}_{\{i\}}/p_i\). Row \(i\) of \(\mathcal Q_f\) is a nonnegative \(Y\)-density of frame-constant mass \(q_0+q_1\), represented in \(L^2(p)\) by \(v_i=(0,\mathcal Q_f^*\delta_i)\) with \(\mathcal Q_f^*=q_0 G+q_1 H+K_f+J_0^*\), \(K_f=q_2 T+q_3 R\), \(J_0=-\rho U_c\). Since \(\mathcal D\) has positive index one, this normalized row is admissible if \(\langle v_i,\mathcal D^{-1}v_i\rangle>0\). Indeed divide the row by \(q_0+q_1\). Its constant mass across frames gives orthogonality to the nullspace. Any positive direction in its kernel would be \(\mathcal D\)-orthogonal to the positive direction \(\mathcal D^{-1}v_i\), contradicting index one. Parts (1)–(2) have squared norms \((q_0+q_1)^2\) and \(2(q_0-q_1/2)^2\), contributing \(3C_{\rm pos}\) where
\[
 C_{\rm pos}=\frac{(q_0+q_1)^2(\rho+e-z)}{3\rho^2}-\frac{2(q_0-q_1/2)^2(\rho+e-z)}{3(\rho\beta+e-z)}.
\]
On (3), \(v_{i,\perp}=(K_f+J_0^*)\delta_i\). Block inversion of \(\mathcal D_\perp\) gives \(-\langle v_{i,\perp},\mathcal D_\perp^{-1}v_{i,\perp}\rangle=\langle\delta_i,\mathcal W\delta_i\rangle_p\) with
\[
 \mathcal W=\overline{(K_f+J_0)N_f(K_f+J_0^*)}+\rho^2\overline{(K_f+J_0)N_f}\,B_*^{-1}\overline{N_f(K_f+J_0^*)}.
\]
In the \((T,R)\) algebra, \(\overline{K_f N_f}=m_0 T_0\) and \(\overline{K_f N_f K_f}=n_0 T_0\) for \(m_0=dq_2+jq_3/2\), \(n_0=d(q_2^2+q_3^2/2)+j(q_2q_3+q_3^2/4)\). Using \(\rho^2\bar N=E-B_*\) and \(E J_0^*=\rho s_0 F=J_0 E\), put \(Z=\rho m_0 T_0+s_0 F\). Then \(\rho\overline{(K_f+J_0)N_f}=Z-J_0B_*/\rho\). Expanding the square gives the exact identity \(\mathcal W=n_0 T_0+Z B_*^{-1}Z-\rho^{-2}J_0 E J_0^*\). Because \(E\succ0\), the last term is negative semidefinite, and \(\langle\delta_i,M\delta_i\rangle_p=3\rho_M(i,i)\) with \(\rho_{T_0}(i,i)=1\). Dividing by \(3\), admissibility follows from
\[
 \rho_{Z B_*^{-1}Z}(i,i)<C_{\rm pos}-n_0.                            \tag{13}
\]

Both \(T_0\) and \(F\) separate short (\(n\le K\)) and long (\(n>K\)) words and annihilate length-constant functions. On long words \(F=0\) and the four balanced virtual copies yield a 3D contrast space where \(T_0=\pi_{\rm tail}/3\) (and \(0\) orthogonally); since \(e>0,\ h_c>h\), \(B_*\succ0\) there and \(\rho_{Z B_*^{-1}Z}(i,i)=(\rho m_0)^2(\pi_{\rm tail}/3)/(e+(h_c-h)\pi_{\rm tail}/3)\). Length-constant contrasts have \(Z=0,\ B_*=eI\). On the remaining short-word space in a slot use the orthonormal binary prefix Haar basis \(\psi_{k,w,n}(m,i)=\delta_{m,n}\sqrt{2^k/\pi_n}\,{\bf1}_{i_{1:k}=w}(-1)^{i_{k+1}}\) for \(0\le k\le K\), \(w\in\{0,1\}^k\), \(n\in I_k=\{\max(1,k),\ldots,K\}\). By prefix-tree invariance of \(\sigma_{ij}\) and definition of \(F\), \(T_0\) and \(F\) are block-diagonal across \((k,w)\) with \(w\)-independent blocks \(D_\pi R_k D_\pi\) and \(D_\pi F_k D_\pi\) (\(D_\pi=\operatorname{diag}(\sqrt{\pi_n})_{n\in I_k}\)), where \(F_k(n,m)=2^{-k}f_{nm,k}\) and, for \(l=\min(n,m)\), \(b(0)=0\), \(b(k)=k+1\) (\(k>0\)),
\[
 R_k(n,m)=\frac{\sigma_{nm,1}}{2^{l+1}}+\sum_{t=k}^{l-1}\frac{\sigma_{nm,t+2}}{2^{t+2}}-\frac{\sigma_{nm,b(k)}}{2^{k+1}}.
\]
In \(R_k\), disagreement before bit \(k+1\) cancels on averaging that bit. Disagreement there gives the negative term. Agreement gives the full overlap and later divergences. Thus \(B_*\) and \(Z\) have blocks \(D_\pi M_k D_\pi\) and \(D_\pi Z_k D_\pi\) with \(M_k=e\operatorname{diag}(1/\pi_n)+(h_c-h)R_k-F_k\) and \(Z_k=\rho m_0 R_k+s_0 F_k\). For word \(i\) of length \(n\le K\), its unit-mass within-slot delta has squared projection \(2^k/\pi_n\) on \(\psi_{k,i_{1:k},n}\) for \(0\le k\le n\), so
\[
 \rho_{Z B_*^{-1}Z}(i,i)=\sum_{k=0}^n 2^k[Z_k M_k^{-1} Z_k^t]_{nn}.
\]
Rounding \(\pi_n\) upward to \(\pi_n^+=(\lfloor 10^{12}\pi_n\rfloor+1)/10^{12}\) decreases \(M_k\) in positive-semidefinite order. In `certify.py`, exact rational \(LDL^t\) elimination on every \(M_k(\pi^+)\) verifies strictly positive pivots (proving \(B_*\succ0\)) and verifies that the upper-bound short-length margins and exact long-word margin in (13) all exceed \(10^{-6}\).

### Proof of (12)

Suppose (12) can be positive at \(p\)-centering of \(X\). Maximize \(J\) at \(x_I+y_I=1\) over cone lists centered at either layer or any normalized row of \(\mathcal Q_f\). Simultaneous centering (§6) gives a maximizer of value \(\lambda>0\) centered for every law; testing row \(i\) of \(\mathcal Q_f\) at \(X_i\) and averaging yields \(w_{\mathcal Q_f}\le0\).

Because each entry may vary while preserving centering at the other layer, and \(\mathcal D_{ii}\le-(\rho+e)+(z+h+f_*)<0<\lambda\) on \(X\) while \(\mathcal D_{ii}=-\rho+\chi G(i,i)\le-\rho+\chi<0<\lambda\) on \(Y\), first variation gives for all \(V\) (with equality at the maximizing entry):
\[
 (\rho+e+\lambda)K(X_i,V)-(\mathcal B K(\cdot,V))_i-\rho\mathbb E_f K(Y_{fi},V)\ge0,\quad
 (\rho+\lambda)K(Y_{fi},V)-(P_f K(Y_{f\cdot},V))_i-\rho K(X_i,V)\ge0.
\]
Setting \(V=X_i\) and \(V=Y_{fi}\) gives \(E_X=(\rho+e+\lambda)x_I-x_{\mathcal B}-\rho w_I=0\) and \(E_Y=(\rho+\lambda)y_I-y_P-\rho w_I=0\). Testing the \(X\)-row inequality at \(V=X_k\) with nonnegative weight \(p_i\mathcal U^*(i,k)\) and summing (using self-adjointness of \(\mathcal B\), symmetry of \(K_X\), and \(((\rho+e)I-\mathcal B)\mathcal U^*=(\rho+e-z)(AG+A_H H)-s_0 F\)) gives
\[
 U=(\rho+e+\lambda-z)(Ax_G+A_H x_H)-s_0 x_F+\lambda x_{U_c}-\rho w_{\mathcal U}\ge0.
\]
Testing the \(Y\)-row inequality with \(p_i\mathcal C_f(i,k)\) gives \(V=(\rho+\lambda)y_{\mathcal C}-y_{P\mathcal C}-\rho w_{\mathcal C}\ge0\). Summing the four weighted quadrilateral inequalities \(u_j[\tau_j^2(x_I-x_{M_j})+(y_I-y_{M_j})-2\tau_j(w_I-w_{M_j})]\ge0\) gives
\[
 \mathcal R=(X'_G+X'_H)x_I+\rho y_I-2(W_G+W_H)w_I-x_{X'}-y_{\mathcal L}+2w_W\ge0.
\]
Collecting coefficients (checked on all 17 scalar basis coordinates at \(\lambda\in\{0,1\}\) in `certify.py`) yields
\[
 0\le\mathcal R+U+V-s_0 E_X-E_Y-w_{\mathcal Q_f}=\lambda(x_{\mathcal U}+y_{\mathcal C}-s_0 x_I-y_I).
\]
Source centering gives \(x_G+2x_H\le0\), so \(Ax_G+A_H x_H\le(A-A_H/2)x_G\le|A-A_H/2|x_I\). Since \(|U_c(i,k)|\le d_* G(i,k)\) and \(G\) is symmetric Markov, Cauchy gives \(|x_{U_c}|\le d_* x_I\), so \(x_{\mathcal U}\le(|A-A_H/2|+d_*)x_I<s_0 x_I\) for \(x_I>0\). Similarly \(y_{\mathcal C}\le(C+D)y_I<y_I\) for \(y_I>0\). Since \(x_I+y_I=1\) and \(\lambda>0\), the right side is negative, a contradiction. This proves (12).
