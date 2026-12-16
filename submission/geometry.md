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

## 7. A directed comparison for arbitrary finite word laws

### Statement

In each of three slots take any finite nonempty set of words with positive probabilities. Let \(p\) be the law choosing a uniform slot and then a word with those conditional probabilities. Let \(f\) be an independent finite frame with positive probabilities. Its signs \(s_f(i)=\pm1\) have conditional mean zero over the words of **each** slot. Assume
\[
 \mathbb E_f s_f(i)s_f(k)=0\ \text{in different slots},\qquad
 \mathbb E_f s_f(i)s_f(k)\ge-2/3\ \text{in a common slot}.
\]
Use the following self-adjoint operators in the real \(p\)-weighted inner product. \(I\) is identity, \(G\) resamples within the slot, and \(H\) chooses a uniform different slot and resamples there. With \(s\) acting diagonally put \(T=sGs, R=sHs\), depending on the frame. The four operators \(G\pm T,H\pm R\) are Markov. When an operator acts only on the word layer independent of \(f\), use a bar to denote its frame mean.

Fix the exact rational parameters
\[
 \beta=.063167,\quad r=1-\beta,\quad a=1/3-\beta,\quad g=2/3,\qquad
 P=a(G-T)+g(H-R).
\]
Write coefficients in the ordered basis \((G,H,T,R)\) and set
\[
 C=.139127,\quad D=.557619,\quad \mathcal C=(C,D,C,D)^t,\quad
 p_0=(a,g,-a,-g)^t,\quad
 B=\begin{pmatrix}a&g/2&0&0\\g&a+g/2&0&0\\
 0&0&-a&-g/2\\0&0&-g&-a-g/2\end{pmatrix}.
\]
The matrix \(B\) represents multiplication by \(P\) in these coordinates, using balance, \(G^2=G,GH=H,H^2=(G+H)/2\) and their sign conjugates. Put \(L=p_0+(rI-B)\mathcal C\), so \(L_G+L_H=a+g=r\). Decompose \(L=\sum_{j=1}^4 u_j M_j\) in the Markov basis \(M_1=G+T,\ M_2=G-T,\ M_3=H+R,\ M_4=H-R\), giving
\[
 u=\tfrac12(L_G+L_T,\ L_G-L_T,\ L_H+L_R,\ L_H-L_R),\qquad \sum_{j=1}^4 u_j=r.
\]
With the four scales \(\tau=(1.000022,\ .978338,\ .992877,\ .956997)\) define
\[
 W=\sum_{j=1}^4 u_j\tau_j M_j,\qquad X'=\sum_{j=1}^4 u_j\tau_j^2 M_j,
\]
and the exact rational scalars
\[
 s_0=\frac{2(W_G+W_H)}{r}-1,\qquad
 e=\frac{X'_G+X'_H}{s_0}-r=\frac{\sum_{j=1}^4 u_j(\tau_j-1)^2}{s_0},\qquad
 h=\frac{X'_T}{s_0},\qquad z=gh,\qquad c=\frac{h}{r^2}.
\]
Here the second formula for \(e\) follows from \(W_G+W_H=\sum_j u_j\tau_j\), \(X'_G+X'_H=\sum_j u_j\tau_j^2\) and \(\sum_j u_j=r\).

For any frame lists \(y_{fi}\) in any complete space as in §6 let \(x_i=\operatorname{bar}_f y_{fi}\), \(q=v_p(x)\). For a kernel \(M\) use the half energy
\[
 \mathscr E_M(y)=\tfrac12\mathbb E_{f,i\sim p}\sum_k M_f(i,k)d^2(y_{fi},y_{fk}).
\]
Use the same formula for lists independent of the frame. Write \(d_*=\mathscr E_{G-T}(y),\ d=\mathscr E_{P}(y)+\beta d_*,\ S=\mathscr E_{G+T}(x),\ U=\mathscr E_G(x)\). Thus \(d\) is half the independent squared distance between the two sign arms. Then for every \(\alpha\ge0\),
\[
 \boxed{d\ \ge\ \left(2\alpha-\frac{(r+e)\alpha^2}{r^2}+\frac{2}{3}\alpha^2 c\right) q
                   +\beta d_*-\alpha^2 c(S-U/3).}                    \tag{12}
\]
No assumption on commutation of barycenters is needed.

### A cone objective

Use the cone product \(K(A,B)=(\|A\|^2+\|B\|^2-d^2(A,B))/2\). Let \(X_i,Y_{fi}\) be arbitrary cone points. Write \(x_M,w_M,y_M\) for the averages with operator \(M\) of the cone products of \((X_i,X_k),(X_i,Y_{fk}),(Y_{fi},Y_{fk})\). Thus \(x_I\) in the next formulas is a scalar different from the list \(x_i\) in the statement. The operators are self-adjoint and the averages include the frame. In particular \(x_R=0\). Put
\[
 J_e=2r w_I-(r+e) x_I+z x_G+h x_T-r y_I+y_P.                     \tag{13}
\]
We will show \(J_e\le0\) when the tip centers the \(X\) list with law \(p\).

For the application take logarithms at the barycenter of \(x_i\). Let \(Z_i=\log x_i,\ Y_{fi}=\log y_{fi}\), and \(X_i=(\alpha/r)Z_i\). Logarithms contract, preserve radii and center the \(Z\) list. The variance inequality at each \(x_i\) gives \(\mathbb E_fK(Z_i,Y_{fi})\ge\|Z_i\|^2\), using contraction on the cross distance. Also \(S-U/3\) is a half energy with nonnegative average coefficients by the correlation bound. Thus on writing \(S_Z,U_Z\) for the corresponding half energies after the logarithm,
\[
 S_Z-U_Z/3\le S-U/3,\qquad
 z x_G+h x_T=\alpha^2 c(2q/3-S_Z+U_Z/3).
\]
Since \(r y_I-y_P\le\mathscr E_P(y)\), (13) gives (12).

### Centering measures

Write \(\mathcal D_e\) for the self-adjoint matrix of (13) in the weighted direct sum of word and frame-word spaces. Each layer has mass one. With \(\mathbb E\) denoting the frame average and its adjoint copying across frames,
\[
 \mathcal D_e=\begin{pmatrix}
 -(r+e)I+zG+h\bar T & r\mathbb E\\
 r\mathbb E^* & -rI+P
 \end{pmatrix}.
\]
The associated symmetric coefficient matrix in ordinary coordinates is obtained by multiplying rows by the corresponding masses. Off-diagonal entries are nonnegative since \(z/h=g=2/3\) and \(\mathbb E_f s_f(i)s_f(k)\ge-2/3\) in a common slot.

Introduce the auxiliary coefficients \(h_0=h-e/g\), \(z_0=z-e=gh_0\), and let \(\mathcal D_0\) be the operator obtained from \(\mathcal D_e\) by replacing the source block with \(-rI+z_0G+h_0\bar T\). Their difference is supported on the source layer and equals
\[
 \mathcal D_0-\mathcal D_e=e(I-G-\bar T/g).
\]
By the same-slot correlation bound and slot balance, \(G+\bar T/g\) is entrywise nonnegative, \(p\)-reversible and stochastic. Hence \(I-G-\bar T/g\) is positive semidefinite on real lists, and since \(e>0\),
\[
 \langle k,\mathcal D_e k\rangle\le\langle k,\mathcal D_0 k\rangle
\]
for every real list \(k\). Every admissible centering law for \(\mathcal D_0\) is therefore also admissible for \(\mathcal D_e\).

The scalar quadratic form of \(\mathcal D_0\) is nonpositive on the hyperplane perpendicular to either layer's probability law. To see this, separate means on the \(X\) layer and in each frame of the \(Y\) layer. Their contribution at overall means \(u,v\) is \(2ruv-(r-z_0)u^2\). For centered \(X\), maximize over centered \(Y\) in each frame. On centered word lists the frame inverse of \(rI-P\) is identity on slot constants, \(1/r\) on the component orthogonal to slot constants and signs, and on the three slot signs it is
\[
 \left[(1-2\beta)I+\mathbf1\mathbf1^t/3\right]^{-1}.
\]
This follows by applying \(G,H,T,R\) to the indicated components. The sign inverse has diagonal \(d_0=1/(6r)+g/(1-2\beta)\). Its off-diagonal contributions vanish in frame mean by the zero cross-slot correlation. Therefore the maximum over the centered components is
\[
 (z_0-r\beta) x_G + (h_0+r^2 d_0-r)x_T\le0
\]
with \(x_G,x_T\ge0\) for these real lists; the exact checks verify \(0<z_0<r\beta\) and \(h_0+r^2d_0<r\). In particular \(\mathcal D_0\) has at most one positive eigenvalue. For any real vector \(u\) with \(\langle u,\mathcal D_0u\rangle>0\) and \(\mathcal D_0u\ge0\), the density \(\mathcal D_0u\), normalized to total mass one, is admissible for \(\mathcal D_0\) and hence for \(\mathcal D_e\). Indeed a positive vector of the \(\mathcal D_0\)-form orthogonal to \(\mathcal D_0u\) would give a two-dimensional positive definite restriction.

Suppose (13) can be positive at the specified centering. Maximize \(J_e\) at \(x_I+y_I=1\) over cone lists centered at either layer or any of the finitely many laws constructed next. Use simultaneous centering from §6 with this weighted normalization. Its projection decreases the weighted squared norm strictly because all coordinate masses are positive. Thus a maximizer exists, has value \(\lambda>0\), and is centered for every indicated law.

### Signed centering test

Define
\[
 A=\frac{X'_G-s_0 z}{r+e-z},\qquad A_H=\frac{X'_H}{r+e-z},\qquad
 \mathcal A=(A,A_H,0,0)^t,\qquad q_Y=2W-r(\mathcal A+\mathcal C).
\]
We claim
\[
      q_Y\cdot w\le0,                                               \tag{14}
\]
where the dot uses the displayed \((G,H,T,R)\) coordinates and the corresponding cross-product averages.

For the claim, use the seven-dimensional matrix \(F\) in coordinates \((u_G,u_H,u_T,v_G,v_H,v_T,v_R)\),
\[
 \begin{split}
 Fx=\big(&-(r-z_0)u_G+rv_G,\ -(r-z_0)u_H+rv_H,\ -(r-h_0)u_T+rv_T,\\
        &ru_G-gv_G+(g/2)v_H,\ ru_H+gv_G-(g/2)v_H,\\
        &ru_T-(r+a)v_T-(g/2)v_R,\ -gv_T-(r+a+g/2)v_R\big)^t.
 \end{split}
\]
Here the argument \(x\) of \(F\) denotes a coefficient vector only. Let \(Q_7=(0,0,0,q_{Y,G},q_{Y,H},q_{Y,T},q_{Y,R})^t\), \(v_7=F^{-1}Q_7\), and \(W_7=\operatorname{diag}(1,1/2,1,1,1/2,1,1/2)\). The exact checks verify
\[
 u_j,\tau_j,A,A_H,C,D,s_0,e,h>0,\qquad
 |A-A_H/2|<s_0,\qquad C+D<1,
\]
\[
 q_{Y,G}>|q_{Y,T}|,\qquad q_{Y,H}>|q_{Y,R}|,\qquad Q_7^t W_7 v_7>10^{-6}.
\]

For a word \(i\), view each row \(M(i,\cdot)\) as a density relative to \(p\). Use \(v_7=(u_G,u_H,u_T,v_G,v_H,v_T,v_R)\) to construct a vector \(U_i\) on the two layers whose densities are the rows at \(i\) of
\[
 \begin{array}{ll}
 X:&u_T I+(u_G-u_T)G+u_H H,\\
 Y_f:&u_T I+(v_G-u_T)G+v_H H+(v_T-u_T)T+v_R R .
 \end{array}
\]
Application of \(\mathcal D_0\) cancels both identity terms. Because operators applied to a row density multiply its defining operator on the right by self-adjointness, the remaining coordinates are the seven components of \(Fv_7=Q_7\): \((\mathcal D_0U_i)_X=0\) and \((\mathcal D_0U_i)_{Y_f}\) is the row at \(i\) of \(q_{Y,G}G+q_{Y,H}H+q_{Y,T}T+q_{Y,R}R\). The inequalities \(q_{Y,G}>|q_{Y,T}|\) and \(q_{Y,H}>|q_{Y,R}|\) ensure nonnegative densities. For every fixed frame the rows of \(G,H,T,R\) are orthogonal with squared norms \(3,3/2,3,3/2\), and the row of \(I\) has products \(3,0,3,0\) against them, so \(\langle U_i,\mathcal D_0U_i\rangle=3Q_7^tW_7v_7>0\), independent of the mass of the word. Hence the normalized \(\mathcal D_0U_i\) are admissible for \(\mathcal D_0\) and thus for \(\mathcal D_e\), so they center the maximizing list. Since each is supported on the \(Y\) layer, testing its centering at \(X_i\) and averaging over \(i\) proves (14).

### The certificate

One can vary each entry of one layer individually while preserving the centering at the other. Thus in every row \(i\) of the combined list \(Z\),
\[
 \lambda K(Z_i,V)-\sum_j (\mathcal D_e)_{ij}K(Z_j,V)\ge0
\]
for every cone point \(V\), with equality at \(Z_i\). Indeed the diagonal entries satisfy \((\mathcal D_e)_{ii}\le-(r+e)+(z+h)<0<\lambda\) on \(X\) and \((\mathcal D_e)_{ii}=-r<0<\lambda\) on \(Y\), so each entry maximizes a sum of products with nonnegative neighbor weights minus a positive multiple of its squared radius. It is the barycenter of the neighbors normalized by their total weight and multiplied radially by this weight divided by \(\lambda-(\mathcal D_e)_{ii}\), and the product variance inequality and radial equality apply there.

The following are consequently zero,
\[
 E_X=(r+e+\lambda)x_I-zx_G-hx_T-r w_I,\qquad
 E_Y=(r+\lambda)y_I-y_P-r w_I.
\]
For \(M=G,H\) the quantities
\[
 U_M=(r+e+\lambda-z)x_M-r w_M
\]
are nonnegative by testing the first layer on its own \(M\)-neighbors (using \(\bar TG=\bar TH=0\)). For \(M=G+T,H+R\) the quantities
\[
 V_M=(r+\lambda)y_M-y_{PM}-r w_M
\]
are nonnegative by testing each frame layer on its own \(M\)-neighbors. Extend these expressions linearly by positive coefficients to \(U_{\mathcal A}=AU_G+A_HU_H\) and \(V_{\mathcal C}=CV_{G+T}+DV_{H+R}\). Finally, for each of the four Markov kernels \(M_j\) and scale \(\tau_j>0\), the four-point inequality followed by weighted arithmetic-geometric mean gives
\[
 \tau_j^2(x_I-x_{M_j})+(y_I-y_{M_j})-2\tau_j(w_I-w_{M_j})\ge0.
\]
Multiplying by \(u_j>0\) and summing gives
\[
 \mathcal R=(X'_G+X'_H)x_I+ry_I-2(W_G+W_H)w_I-X'\cdot x-L\cdot y+2W\cdot w\ge0.
\]

Direct collection, writing \(\mathcal A\cdot x,\mathcal C\cdot y\) for the indicated linear combinations, gives
\[
 \begin{aligned}
 0&\le \mathcal R+U_{\mathcal A}+V_{\mathcal C}-s_0E_X-E_Y-q_Y\cdot w\\
  &=\lambda(\mathcal A\cdot x+\mathcal C\cdot y-s_0x_I-y_I).
 \end{aligned}
\]
Indeed \(x_I\) cancels by \(X'_G+X'_H=s_0(r+e)\), \(y_I\) by \(L_G+L_H=r\), \(w_I\) by \(2(W_G+W_H)=r(s_0+1)\), the remaining source products by the definitions of \(A,A_H,h\) and \(x_R=0\), the target products by \(L=p_0+(rI-B)\mathcal C\), and the cross products by the definition of \(q_Y\). Centering at the word layer gives \(x_G+2x_H\le0\), whence \(\mathcal A\cdot x\le(A-A_H/2)x_G\le|A-A_H/2|x_I<s_0x_I\) whenever \(x_I>0\), using \(A_H>0\) and \(|x_G|\le x_I\). The two Markov kernels in \(\mathcal C\) satisfy \(y_{G+T}\le y_I\) and \(y_{H+R}\le y_I\), whence \(\mathcal C\cdot y\le(C+D)y_I<y_I\) whenever \(y_I>0\). Since \(x_I+y_I=1\) and \(\lambda>0\), the right side is strictly negative, a contradiction. This proves (12).

The rational coefficient checks, including verification of the certificate identity on all fourteen scalar basis coordinates at \(\lambda\in\{0,1\}\), are given in the registered experiment `certify.py`.
