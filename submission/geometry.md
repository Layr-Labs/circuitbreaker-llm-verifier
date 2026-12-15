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
uniformly over the multiplicities. Indeed, for fixed \(w_j=v+S_j\), \(G(\lceil mw_j\rceil)\le m g(w_j)+\epsilon m+O_\epsilon(1)\) for every \(m\ge0\) (the \(O_\epsilon(1)\) absorbs small \(n_j\), where the asymptotic alone gives nothing); the implemented wires are allocated to the \(v\)-demand, the branch-word supplies, and pinned excess. Each of finitely many errors is thus at most \(\epsilon n_j+O_\epsilon(1)\). Sum the exponentials over words, take the log and divide by \(n\). The product formula for the word sum gives (2).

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
Substitute \(v=nu\) into (2), subtract \(n g(u)\) and let \(n\to\infty\) to prove (1) for this \(d\). A subsequential limit as \(\epsilon\downarrow0\) remains admissible by closedness of each inequality, and supports \(g\) at \(x\). The edge bound does **not** follow from admissibility (1) alone; it follows because the constructed \(d\) lies in \(Q\): for a supply edge \(e=AB\), \(d_{AB}=d\cdot e_{AB}\le g(e_{AB})\le l_{AB}\), the last inequality by supplying that one wire directly, and the same holds for the subsequential limit since \(Q\) is closed. Two details of the extension argument: on the line through \(x\) the prescription \(f(tx)=tg(x)\) is consistent for negative \(t\) because \(g\) vanishes on nonpositive vectors and is positively homogeneous (if \(x=0\) there is nothing to prescribe), and at each one-dimensional extension the displayed interval is nonempty by subadditivity, for either sign of the new coordinate. Also \(g(u)=d\cdot u\) at the maximizer: \(d\in Q\) gives \(d\cdot u\le g(u)\), and if strict, a supporting vector at \(u\) would contradict the strict quadratic separation displayed above. This proves the claim.

**Midpoint extension.** Given an admissible \(d\), adjoin a site \(M\) to the graph of all old edges priced \(d\), with just two extra edges \(AM,BM\) priced \(d_{AB}/2\). For the demand consisting of one wire on every old pair plus one on each of those two new edges, \(g\) equals their total price. Indeed, in any implementation of \(n\) copies, tie together the two demanded packets at \(M\). This gives \(n\) additional \(AB\) bits on the old sites. At \(M\) a supply of widths \(a,b\) now contributes a matrix of rank at most \(2^{\min(a,b)}\), implementable by a wire of width \(\min(a,b)\) between \(A,B\) by matrix factorization. Its cost is at most \((a+b)d_{AB}/2\). Apply (1) at the old sites to prove the lower bound. The upper bound is direct. Applying the dual claim at this demand gives an admissible extension with all displayed edge prices unchanged: each old pair has coefficient \(1\) in the test demand and each new coordinate is at most its displayed price (by the \(Q\)-argument above, applied to this graph), so equality of the total forces every old distance and both new edge lengths to attain their prices. If the two sites are identical use the same point.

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

Fix \(m\ge1\) and \(Q=2^m\). On subsets of \([Q]\), let \(L_i\) insert \(i\) when absent and give zero otherwise, and \(D_j\) delete \(j\) when present and give zero otherwise. Then \(D_jL_i+L_iD_j=[i=j]I\) by checking the two orders. At level \(b\) write \(R=\binom Qb\), \(R_\pm=\binom Q{b\pm1}\). For any \(|s|\le m\) choose \(1\le b<Q\) with \(R_\pm/R\le2^{\pm s}\). Indeed \(b\) can be an integer between \((Q-2^s)/(1+2^s)\) and \((Q+1)/(1+2^s)\), intersected with \([1,Q-1]\). Index the first \(2^{\lfloor\log R\rfloor}\) states at that level with \(\lfloor\log R\rfloor\) bits, transmitting the remaining \(Q-\lfloor\log R\rfloor\) spare bits of a \(Q\)-bit packet unchanged; this spare-bit split is the same at both ends and at every split below. Restrict the operator identity to the same end states. Its intermediate width is the integer \(\lceil\log(R_\pm2^{Q-\lfloor\log R\rfloor})\rceil\le Q\pm s+2\) bits including the spare bits and rounding. Note \(\Delta_b=z_{0b}-z_{1b}\) stays in \([-mp,mp]\) (clipping only shrinks it), so \(s=c/p\) satisfies \(|s|\le m\) as required, with \(s=0\) if \(p=0\); row differences stay in \([-mq,mq]\) since \(|\min(a,b)-\min(a',b')|\le\max(|a-a'|,|b-b'|)\).

Start with an \(m\)-bit equality with its ends regarded as two movable marks. For each summand arising below maintain a table \(z_{ab}\), bounding the implementation cost when the marks are at \(A_a,B_b\), after subtracting the cost of the auxiliary demanded wires introduced so far. Initially \(z_{ab}=m d(A_a,B_b)\). Put \(p=d(A_0,A_1)\), \(q=d(B_0,B_1)\).

A split of the first mark introduces a fresh \(Q\)-bit auxiliary equality on \(A_0,A_1\). Sum the old mark \(j\) against either \((D_jL_i)_{\beta\alpha}\) or \((L_iD_j)_{\beta\alpha}\), retaining \(i\) as new mark and the auxiliary arguments \(\alpha,\beta\). Their sum is the previous array with the renamed mark times the auxiliary equality. Placing both operations at the new mark permits the old placement there, paying \(Qp\). In the first term, when the new mark is at \(A_0\), one may put deletion and the old mark at \(A_1\) with an intermediate wire of width at most \(Q+s+2\). In the second term, when the new mark is at \(A_1\), the old mark may be at \(A_0\) using at most \(Q-s+2\). Therefore, writing \(z_0,z_1\) for the rows, after subtracting \(Qp\) the two children have bounds
\[
       (\min(z_0,z_1+c),z_1),\qquad
       (z_0,\min(z_1,z_0-c)),\qquad c=ps,
\]
with an additional uniform error \(2p\). The minima choose implementations of the same array. The rounding error is carried as a **separate additive term** throughout, never folded into the table \(z\): after \(k\) splits it contributes \(O(kp)\) in total, whereas folding it into \(z\) would corrupt the mean bound below, whose error \(mp/2^{k+1}\) is smaller. Differences and clipping are unaffected by the separate term. The mean bound then follows from entrywise domination plus the mixed-difference bound: a \(2\times2\) table entrywise at most the original, with mixed difference at most \(2mp/2^k\), has mean at most the original mean plus \(mp/2^{k+1}\).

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
The same reasoning applies to any limit of countably many labels **closed under a designated midpoint for every pair of labels** (as in the repeated-insertion construction above; a designated midpoint for some pairs only does not suffice) if the scaled finite distances converge and (3) holds before the limit. With closure for every pair, (4) extends the midpoint operation to the completion and (3) passes by continuity.

## 3. A shifted two-wire factorization over the binary field

This section establishes the quantitative inequality needed in the geometry argument. For \(t,u>0\), \(S=t^2+u^2\) and \(-S<\delta<S\), the equality on two wires \(X_+X_-,Y_+Y_-\), of respective widths \(nt+o(n),nu+o(n)\), has a two-term decomposition. The first term has matrix rank at most \(2^{n\sqrt{S+\delta}+o(n)}\) across \(X_+Y_+\mid X_-Y_-\), the second at most \(2^{n\sqrt{S-\delta}+o(n)}\) across \(X_+Y_-\mid X_-Y_+\). There is no assertion about both ranks of a single term.

Use finite subsets \(I\) of the nonnegative integers, of energy \(h(I)=\sum_{i\in I}(i+1/2)\), as basis states. Define insertion and deletion \(c_i,a_i\) as above. Insertions commute with each other, deletions commute with each other, and \(a_i c_j+c_j a_i=[i=j]I\). Use the formal series
\[
       \psi(z)=\sum_{r\ge0}(c_r z^r+a_r z^{-r-1}),\qquad
       \psi_i(z)=[v^i]\psi(z+v).
\]
Here integer binomial coefficients, also for negative exponents, are taken modulo two. For \(I\) define \(Y_I(z)\) by expanding \(\prod_{i\in I}\psi_i(z)\) and putting all insertions to the left of all deletions **without** adding any commutation terms. \(Y_I\) is used only entrywise between fixed finite-energy states, where the stabilization argument below makes every coefficient a finite sum; it is not asserted to be a finite operator sum coefficientwise. Each coefficient of \(z^b\) in \(Y_I\) shifts energy by \(b+h(I)\), as each individual chosen operator shifts by its exponent plus \(i+1/2\).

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
This identity is in characteristic two, expanded in \((w+y)/(z+v)\); it is false over \(\mathbb Q\). It equals \(\binom{i+j}{i}(z+w)^{-i-j-1}\), expanded in \(w/z\). In the reversed product we get the same rational functions expanded in \(z/w\), times the same reordered unmatched fields. Unless the matching is full, at least one member of each block remains, so the total pole order is at most \(L\). Multiplication by \((z+w)^L\) then makes the expansions equal, hence their sum zero. A full matching leaves one inverse factor. Its two expansions add to the indicated bilateral series. In characteristic two summing the coefficients over bijections gives the determinant.

These manipulations can be checked with every mode cut off at a finite integer and then stabilized coefficientwise. Between fixed states, a single reordered block has deletion modes from the input and insertion modes from the output, hence a finite Laurent polynomial. In a product of blocks a prescribed power of the variable of the first acting block fixes the intermediate energy, leaving finitely many states. In the partial matching expansion the unmatched reordered block similarly gives a finite Laurent polynomial. Prescribing the remaining total exponent of \(w\) in the first order bounds every contracted mode, since a nonzero differentiated insertion of mode \(r\) has exponent \(r-j\ge0\). Use \(z\) for the reverse order. Multiplication by the fixed polynomial preserves stabilization. This justifies (6) without operations on divergent coefficient sums.

Write \(D(H)\) for the number of states of energy at most \(H\), zero for negative \(H\). Use nonempty \(I,J\) of energy at most \(H\), and any output and input states \(\alpha,\beta\) of energy at most \(E\). Separate into blocks of fixed cardinality and fixed two energies. Extract \([z^{-s-1}w^s]\) in (6) for any integer \(s\). For the multiplier monomial \(z^{L-a}w^a\), the first product reaches intermediate energy at most \(E+h(J)+s-a\le E+H+s\). The reverse product reaches at most \(E-s-h(J)+a\le E+H-s\). Factoring each matrix product through the intermediate state gives a decomposition of \(C_{IJ}[\alpha=\beta]\) on cuts \((I,\alpha)\mid(J,\beta)\) and \((I,\beta)\mid(J,\alpha)\). Extend the blocks by zero, taking \(C_{IJ}=0\) on unequal sizes. The two ranks are bounded by
\[
                  \operatorname{poly}(H+1)D(E+H\pm s),
\]
respectively, since energies are half integers, cardinalities at most \(2H\), and \(0\le a\le2H\).

The matrix \(C\) is invertible over the binary field. Indeed \(P_{ir}=\binom ir\) on modes up to the largest one used has \((PP^\top)_{ij}=\binom{i+j}{i}\) by the coefficient identity for \((1+x)^{i+j}\). On equal-size index sets take the corresponding matrix of minors of \(P\). A minor vanishes unless the increasing column indices are componentwise at most the increasing row indices, by triangularity. Thus only columns of energy at most \(H\) occur when expanding a minor of \(PP^\top\). Expanding by multilinearity and grouping distinct intermediate indices gives the product of the restricted minor matrix and its transpose, with repeated indices vanishing. The restricted matrix is unit lower triangular in lexicographic order **taken within each fixed cardinality** (equivalently any order extending it), since \(Q_{I,R}=0\) unless \(|I|=|R|\); blocks are indexed by cardinality and the two energies, the polynomial factor absorbs the number of blocks and \(a\le L\), and \(D(H)=0\) for \(H<0\) is a zero term. Applying \(C^{-1}\) on the \(I\) index therefore makes the desired two equalities without increasing either rank.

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
For the mean use \(\int_0^\infty x/(1+e^x)\,dx=A\) by integration by parts. For variance sum \((i+1/2)^2e^{-\lambda(i+1/2)}\). All rescaled tails are bounded by sums on unit intervals of a quadratic times a decreasing exponential. For the upper bound take \(\lambda=\sqrt{A/H}\) in \(D(H)\le e^{\lambda H}Z(\lambda)\). For the lower bound take \(\lambda=\sqrt{A/((1-\epsilon)H)}\) with \(0<\epsilon<1/2\). The variance bound puts probability \(1-o(1)\) on energies between \((1-2\epsilon)H\) and \(H\), so there are at least \((1-o(1))Z(\lambda)e^{\lambda(1-2\epsilon)H}\) such states. Let \(\epsilon\downarrow0\). Taking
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

**Sectors.** In a complete space with (3) and midpoints, suppose two constant-speed rays \(a,b\) at a common origin, of arbitrary speeds \(A,B\ge0\) (not only unit speed: in the blow-up below \(A=d(o,x)\), \(B=d(o,z)\); the proof is the unit-speed proof rescaled, with \(N(1,0)=A\), \(N(0,1)=B\) and continuity at \(0\) from \(d(a(r),b(r))=cr\)), satisfy \(d(a(r),b(r))=cr\). On the nonnegative quadrant put
\[
             F(u,v)=[a(u+v),b(u+v)]_{v/(u+v)}
\]
with the common origin at \((0,0)\). This sends every affine segment to its geodesic with the same parameter. In fact at an interpolated parameter \((u,v)\), the interpolation of the two images is within \(cv\) of \(a(u+v)\) and \(cu\) of \(b(u+v)\), by (5) along the rays. The sum equals the distance between those two points, so by uniqueness of segments (the concatenated-segment argument: a point at the two displayed distances from the endpoints lies on the unique segment at the corresponding parameter) the assertion follows. Continuity follows from (5) and constant speed, including at zero.

The distances of this map are given by a seminorm. For an interior point \(p\), let \(N_p(w)\) be the constant speed along the line \(p+tw\). If \(q\) is another interior point write \(q=(1-s)p+sz\), \(0<s<1\), with \(z\) still interior. Compare the interpolations from \(p+tw/(1-s)\) and \(p\) to \(z\) for small \(t\) to obtain \(N_q(w)\le N_p(w)\). Exchanging the points proves equality. The comparison shows \(N_p\) is independent of the interior base point \(p\), including at shifted base points; homogeneity and the triangle inequality on small segments then give a common seminorm and the segment assertion gives all distances, extending to the boundary by continuity. In rank two it satisfies (7) on an open part of its plane, so it is Euclidean by the previous paragraph. Rank at most one is already Euclidean after quotienting. In particular distances in this sector obey the ordinary cosine formula.

**Midpoints.** For any \(x,y,z\) and \(o=[x,y]_{1/2}\) we now prove
\[
        d(z,x)^2+d(z,y)^2\ge 2d(z,o)^2+\tfrac12d(x,y)^2.        \tag{8}
\]
Use the three segments from \(o\) to the three points, parametrized on \([0,1]\). View the segments at parameters \(r/j\) with distances multiplied by \(j\). For rational \(r\ge0\) these labels exist for all large integers \(j\), and adjoin countably many further labels obtained by repeatedly taking midpoints. Each fixed label stays at bounded scaled distance from the origin by (5). Successive subsequences and a diagonal subsequence give convergence of every pairwise distance. By (3) and the completion argument after (5), the limiting configuration extends to a complete space with (3) and unique segments. The original three lines of labels extend to rays by continuity. Each pair has linear separation at equal parameters because \(d(a(s),b(s))/s\) for two original segments is nondecreasing in \(s>0\) by (5), so has a limit at zero. At parameter one the limiting distances are at most the original endpoint distances.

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
Indeed the right side is a quadratic whose midpoint correction on any parameter subinterval is exactly that of (8); midpoint convexity of \(s\mapsto d(z,[x,y]_s)^2\) relative to this quadratic, plus continuity, gives (9) from (8).

## 5. Full tensor prices and a demand for one center

**Interface.** Sections 1–4 prove geometry conditional on admissible metrics, (3) and (7); they do not by themselves construct a price \(P\) on arbitrary tensors satisfying (10) (formally \(P\equiv0\) satisfies (10) but realizes no nonzero distance). The price axioms (10) and the center cost (11) come from this section: §5.1 extends admissible wire tables to prices, §5.2 adds a site at a specified minimum, §5.3 gives (11). Consumers use exactly (4), (8), (9), (10), (11) and the §1 duality.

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
\(L\) throughout by any positive upper bound, also if the tree has length zero: \(\lambda\log\sum_j2^{a_j/\lambda}\) is nondecreasing in \(\lambda\) for \(a_j\ge0\) (each term is at least \(1\)), and the selector ceiling is absorbed in the \(o(n)\).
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
spaces. For the lower bound, close the new leg at a nonzero entry and project the **old** legs of the added factor onto that entry, then invoke monotonicity under local images; isolating a coordinate at the new site alone would not suffice, since \(\ell\) acts only there. For the upper bound expand all the added copies in coordinates.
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
negative increments; also \(u_i\ge0\), since \(u\cdot y\ge b(y)\ge0\) for all \(y\ge0\). For an old tensor the increment is exactly its old price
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
(10); here the argument is quantified over all common multiples \(n\), and replacing \(n\) by \(nm\) bounds \(B\) of the \(m\)-th power, which is what the sum relation needs. Letting \(x\) tend to the unit coordinate of \(T\) and taking a convergent
subsequence gives the same relations and equality \(u_T=B(T)\). Exhaust
finite lists as in §5.1 — taking the lists nested and eventually containing each finite relation (products, sums, and the scalar unit, whose price is zero) — to obtain the promised extension at scale \(\lambda\).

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
midpoints, uniqueness, and completion: recipe midpoints converge to ambient midpoints by (4), \(Z\) is closed, and dyadic midpoints therefore lie in \(Z\), giving convexity by continuity.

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
