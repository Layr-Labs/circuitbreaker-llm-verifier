# From one shift circuit to graphs of unbounded order

Use as test spaces **all** complete metric spaces with midpoints satisfying inequality (3) of geometry.md on every finite set. Each finite admissible pseudometric from geometry.md has an isometric realization after identifying points at zero distance. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by one step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the same average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An ordinary undirected edge contributes two opposite arcs, and a hold one arc. Keep multiplicities.

**Claim.** Suppose that for arbitrarily large integers \(N\) there is a binary circuit of size
\[
                      s\le N\sqrt{\log_2 N}/5
\]
with a restriction testing equality after a supplied cyclic shift of two \(m\)-bit banks, with \(m\sim N/2\) and \(h\) shift bits where \(2^h\ge m\). Codes at least \(m\) reject. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\). We prove this quantitatively, with no bound on the final \(\Gamma\) required.

## 1. Using all shift settings on one topology

After restriction and normalization as in transfer.md §4, remove nonancestors of the output. Write \(g\le s+1\) for the retained gates. All \(2m+h\) inputs are used. Each bank bit matters at shift zero, and flipping a shift bit from the all-zero shift either gives an invalid code or selects a distinct permutation distinguishable by a one-point pair of banks. There is a gate output for large \(m\).

Regard a gate as a three-index array over \(\mathbb F_2\) indicating its truth relation. Use a unary output pin for acceptance, a separate unary pin for each shift bit, and one equality site per bank bit with its own exterior argument. A signal with \(a\ge1\) uses including the output test is copied by a binary tree with \(a-1\) trivalent equality sites. Repeated gate arguments are separate uses. Thus the connected internal graph has maximum degree three, every bank site is a leaf, and the exact number of sites is
\[
          V_0=g+2m+h+1+(2g+1-g-2m-h)=2g+2.
\]
For every assignment of the bank bits the circuit has a unique consistent Boolean evaluation before the output test. Thus for each valid shift \(0\le z<m\) the product of the internal one-bit wires implements precisely the independent bank equalities in that permutation, by local arrays. The topology is unchanged as the unary shift pins vary. For each placement, geometry.md (3) with one term shows that the sum of the \(m\) demanded distances is at most the sum of the internal edge lengths.

## 2. A graph with a scalar variance estimate

We give details to keep the leading coefficient in the comparison. Fix \(A=65536\). Partition a spanning tree of the internal graph into connected pieces of sizes from \(A\) to \(4A\), eventually possible. From the bottom combine a vertex with the residual subtrees of size less than \(A\) at its children. Cut a piece when this reaches \(A\). Its size is at most \(3A\). Attach the possible final residual to a neighboring piece. Subdivide one tree edge per piece by 32 new vertices within the piece. Each has a spare slot of degree. Use distinct slots at each piece to put the edges of a balancing graph of maximum degree 32 on the pieces. Pad to degree three with holds, leaving at least one hold at each bank site. The resulting graph \(H\) has
\[
                     V_0\le M\le(1+32/A)V_0
\]
vertices and every original edge retains its own path disjoint in edges from the others.

Here is a balancing graph proof on \(D_0\) pieces. Take 16 independent uniform permutations, retaining each directed image as an undirected edge and discarding loops. For a fixed set of \(j\le D_0/2\) pieces the probability a prescribed \(u\) of the \(16j\) outgoing slots stay in the set is at most \((j/D_0)^u\) by sampling without replacement. At most \(2^{16j H_2(1/20)}\) lists of at most \(16j/20\) exceptions are possible, where \(H_2(p)=-p\log_2p-(1-p)\log_2(1-p)\). Indeed each such list has probability at least the reciprocal under independent trials of parameter \(1/20\). Union over all lists and sets gives probability of fewer than \(16j/20\) crossing edges for some such set of size \(j\) at most
\[
           [(eD_0/j)\,2^{16H_2(1/20)}(j/D_0)^{304/20}]^j\le2^{-8j}.
\]
Here \(\binom{D_0}j\le(eD_0/j)^j\) follows by comparing the \(j\)-th term of \((1+j/D_0)^{D_0}\) to \(e^j\). The bracket is maximized at \(D_0/j=2\), where \(e<3\) and \(6^{20}20^{320}2^{160}<19^{304}2^{304}\) suffice. The probability sum is less than one.

For nonnegative \(f\) supported on at most half the pieces integrate boundaries of the superlevel sets of \(f^2\). With the sum over unordered edges this gives
\[
       \tfrac45\sum_i f_i^2\le\sum_{ij}|f_i^2-f_j^2|
             \le\sqrt{64\sum_i f_i^2\sum_{ij}(f_i-f_j)^2}.
\]
Apply the resulting bound to the positive and negative parts about a median. Their two edge energies sum to at most the original one. Since the mean minimizes squared deviations, the total squared deviation from the mean is at most 100 times the edge sum.

Consequently a real function \(f\) on \(H\) satisfies \(\operatorname{Var} f\le C E_H(f)\) with a fixed \(C\). To check this set \(D_1=4A+32\), take a representative in each piece and let \(U\) be the total undirected squared edge sum in \(H\). The sum of squared differences to one's representative is at most \(D_1^2 U\), by internal paths and Cauchy. The sum of squared differences between representatives over balancing edges is at most \(3(D_1^2+1)U\), by going through both slot vertices, each used at most once (at most \(32\le D_1\) slot paths per piece, each of length \(<D_1\), hence \(\le 32D_1\le D_1^2\)). Comparing all vertices with the mean of the representatives thus allows
\[
             C=\tfrac32(2D_1^2+600D_1(D_1^2+1)),
\]
because \(E_H(f)=2U/(3M)\).

## 3. Pricing the bank pairs

For a placement in a test space write \(E=E_H(x)\) and \(r=M/m\). Average the last bound of §1 over uniform shifts. Each destination is uniform in the other bank. By the paths in §2, the triangle inequality, and Cauchy on the \(3M\) arcs, the mean distance between independent bank sites, one per bank, is at most
\[
                          (3M/(2m))\sqrt E.
\]
Any real 1-Lipschitz function on the placed points has variance at most \(CE\). Its mean over either bank differs from its full mean by at most \(\sqrt{CrE}\), by Cauchy on that bank. Apply this successively to the two arguments of distance, averaging the other argument. Moreover, on two independent uniform vertices the variance of distance is at most \(2CE\), by conditioning on one vertex and applying the same bound to the conditional mean. Therefore \(H\) has comparison
\[
                          \beta=(3r/2+2\sqrt{Cr})^2+2C.           \tag{1}
\]
For \(B=2m\) and \(L=\log_2 B\), along the assumed sequence
\[
       M/B=O(\sqrt L),\qquad
       \beta\le\big(36(1+32/A)^2/25+o(1)\big)L.                  \tag{2}
\]
The large constant \(C\) is fixed before taking this limit.
## 4. Smoothing and rounding a degree-three walk

Use any degree-three graph with walk \(K\) having comparison \(\gamma\). Set
\[
     t=\lfloor(59/20)L\rfloor,\quad \eta=1/200,\quad
     S=(1-\eta)K^t+\frac{\eta}{t+1}\sum_{g=0}^t K^g.
\]
We assume \(B\) sufficiently large. For a finite probability distribution on a test space its barycenter \(z\) minimizes the expected squared distance. Indeed (8) of geometry.md makes every minimizing sequence Cauchy and completeness gives the limit. For any \(w\), apply (9) of that file to a fraction \(\theta>0\) of the segment from \(z\) to \(w\). Since the objective there is no smaller than at \(z\), division by \(\theta\) and passage to zero give
\[
         \mathbb E d(w,X)^2\ \ge\ d(w,z)^2+\mathbb E d(z,X)^2 .
\]

Start with \(x^0=x\) and let \(x_i^{g+1}\) be the barycenter of \(x_j^g\) with weights \(K_{ij}\). Put
\[
 u_g=\mathbb E_i d(x_i,x_i^g)^2,\qquad
 q_g=\mathbb E_{i,j\sim K_i}d(x_i^{g+1},x_j^g)^2
\]
where the starting vertex is uniform. In a stationary \(h\)-step walk condition on the first \(h-1\) steps. Apply the barycenter inequality to the last point, with the initial point as \(w\). Iterate backwards, each time using the next array of barycenters. Stationarity gives
\[
                    E_{K^h}(x)\ge u_h+\sum_{g<h}q_g.
\]
Let \(y_i^g\) be the midpoint of \(x_i^g,x_i^{g+1}\), and \(u'_g=\mathbb E_i d(x_i,y_i^g)^2\). In the joint midpoint bound (4) of geometry.md take the second segment in reverse order. On squaring and averaging, the two cross terms have the same mean by symmetry of \(K\). Thus \(E_K(y^g)\le q_g\), while \(u'_g\le(u_g+u_{g+1})/2\). The displayed sum and \(1/(2t)\le1/(t+1)\) give some \(g<t\) with
\[
                   (\eta/2)u'_g+t(1-\eta)q_g\le E_S(x).
\]
Indeed the average over those \(g\) is at most its right side. Triangle inequality in mean-square norm gives \(\sqrt{V(x)}\le2\sqrt{u'_g}+\sqrt{\gamma q_g}\). Cauchy proves comparison \(8/\eta+\gamma/(t(1-\eta))\) for \(S\).

We reduce the support before rounding. In a stationary walk of length \(h\le t\), read arcs in order, erasing the last retained arc if its inverse is read and appending otherwise. Each hold is its own inverse. The retained length \(D_h\) increases at zero and otherwise increments with probability \(2/3\) and decrements with probability \(1/3\). The retained path has the same endpoints.

Conditional on the pattern of appending and erasing, **each original step is uniform among all arcs**. To see this, given any prefix pattern the retained path is uniform among paths of its length without immediate reversals, keeping the starting vertex also at length zero. The assertion follows inductively because the number of extensions is constant at each length, three at zero and two thereafter. Deleting the last arc of a uniform path likewise leaves a uniform shorter path. The last arc of a uniform positive-length path is uniform by counting in reverse, so the step taken at either an append or an erasure is uniform. Future pattern probabilities depend only on the length, which proves the assertion under conditioning on the full pattern.

For \(\lambda>0\) put \(w=(2e^\lambda+e^{-\lambda})/3>1\). Then
\[
 \mathbb E e^{\lambda D_{h+1}}
    =w\mathbb E e^{\lambda D_h}+(e^\lambda-w)\Pr(D_h=0).
\]
Since \((\ln w)'|_{\lambda=0}=1/3<27/80\), choose a fixed small \(\lambda>0\) with \(c_0=(27/80)\lambda-\ln w>0\). Iteration gives \(\mathbb E e^{\lambda D_h}\le(h+1)e^\lambda w^h\). Thus for \(a=\lceil(27/80)t\rceil\),
\[
                  \Pr(D_h>a)\le(t+1)e^{\lambda-c_0t}=:\epsilon_t.
\]
Endpoint graph distance greater than \(a\) requires \(D_h>a\). On this latter event, by conditioning on the pattern, the expected sum of squared step lengths is \(hE_K(x)\) times the event's probability when counted with its indicator. Cauchy along the path shows that the contribution of the far endpoints to \(E_{K^h}(x)\) is at most \(t^2\epsilon_t E_K(x)\). The estimate is uniform in the old graph and placement.

Transfer all mass of \(S\) at graph distance greater than \(a\) to the diagonal of each row. The resulting kernel \(S'\) is symmetric. With
\[
              T=\frac{S'+t^2\epsilon_t K}{1+t^2\epsilon_t}
\]
we have \(E_S\le(1+t^2\epsilon_t)E_T\). A ball of radius \(a\) has size at most \(1+3(2^a-1)\) by counting shortest paths. This is at most \(\eta B\) for large \(B\) since \(a\le(1593/1600)L+1\). Round all entries of \((1-\eta)BT\) up to integers and pad the diagonal to row sum \(B\). The support estimate ensures this is possible. Dividing by \(B\) gives a symmetric kernel \(R\ge(1-\eta)T\) entrywise, with comparison
\[
                   \rho=(1+t^2\epsilon_t)
                 \left(\frac8{\eta(1-\eta)}
                       +\frac{\gamma}{t(1-\eta)^2}\right).        \tag{3}
\]

## 5. Replacing vertices and fixing the comparison

Replace every old vertex by a copy of \(H\). In each copy remove one hold at every bank site. Split its \(B\) bank sites into groups of sizes \(BR_{ij}\) according to its row. Match opposite groups bijectively for \(i\ne j\) and fix the diagonal groups, using each freed slot once. The new graph has degree three, and walking by this matching from a uniform bank site of a copy projects to its row of \(R\). Its energy is
\[
                    E_{\rm new}=E_I+\frac{B}{3M}E_J
\]
where \(E_I\) averages the original \(H\) energies in the copies and \(E_J\) averages squared matching lengths from uniform bank sites.

Let \(z_i\) be each copy's barycenter. Denote the mean squared distance to one's own barycenter by \(v\), and its bank-site version by \(v_*\). Applying the barycenter inequality against a second independent sample from the same copy gives \(v\le(\beta/2)E_I\). Distance to the barycenter is 1-Lipschitz, so the mean squared deviation from its copy mean is at most \(CE_I\). On the bank sites alone it grows by a factor at most \(M/B\). The mean-square norm of the copy means is at most \(\sqrt v\) under either sampling, hence
\[
                     \sqrt{v_*}\le\sqrt v+\sqrt{CM/B}\sqrt{E_I}.
\]
Both endpoints of a matching step are uniform bank sites. Going between the two barycenters via a matched pair gives
\(\sqrt{E_R(z)}\le2\sqrt{v_*}+\sqrt{E_J}\). Going between independent vertices via their barycenters now gives
\[
                \sqrt{V_{\rm new}}
                  \le 2\sqrt v+\sqrt{\rho}\,(2\sqrt{v_*}+\sqrt{E_J}).
\]
Cauchy with the coefficients of \(E_{\rm new}\) proves the new comparison
\[
 F(\gamma)=4\left[\sqrt{\beta/2}
            +\sqrt\rho\,\left(\sqrt{\beta/2}+\sqrt{CM/B}\right)\right]^2
                   +\frac{3M}{B}\rho.
\]
For fixed \(H,B,t\), by (3) the limit of \(F(\gamma)/\gamma\) as \(\gamma\to\infty\) is
\[
     \frac{1+t^2\epsilon_t}{t(1-\eta)^2}
        \left(4(\sqrt{\beta/2}+\sqrt{CM/B})^2+3M/B\right).
\]
Along the sequence of §1 the parentheses equal \(2\beta+o(L)\), since \(M/B=O(\sqrt L)\), \(\beta=O(L)\) and \(C\) is fixed. By (2) and
\[
                 (72/25)(1+32/65536)^2
                         < (59/20)(199/200)^2
\]
this limit is strictly below one for a sufficiently late member. **Fix one such member now.** Choose a finite \(\gamma_0\ge1\) so large that \(F(\gamma_0)\le\gamma_0\). Starting with one vertex and three holds, iterate the construction always using this upper bound. One obtains degree-three graphs of orders \(M^j\), all with comparison \(\gamma_0\). They are connected because \(H\) is connected and the retained positive weight of \(K\) in \(T\) ensures all old adjacencies survive in \(R\).

Finally, for order \(D'=M^j\) let \(D\) be the least power of two at least \(D'\). Add \(D-D'\) leaves, each attached to a distinct original vertex, and pad to degree four with holds. Denote the new energy by \(E\). The original energy is at most \(4D/(3D')\) times \(E\), hence at most \((8/3)E\). Send each leaf to its neighbor and keep original vertices fixed. The mean squared movement is at most \(2E\). The projected law has density at most two relative to uniform on the old graph. Comparing independent samples through their projections, by the three-segment inequality we get
\[
                     V\le3\big(4E+4\gamma_0(8/3)E\big).
\]
This proves the claim with \(\Gamma=12+32\gamma_0\). The order can still be made arbitrarily large *after* fixing this comparison.
