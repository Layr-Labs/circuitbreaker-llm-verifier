# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=8700813/25000000=0.34803252\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

## 1. Input layout and one topology for all controls

Fix \(k\ge 9\), \(0<\epsilon<1\), and a positive integer \(t\) sufficiently large for (11) of geometry.md §5.3. Put \(D=2^{kt}\), choose a fixed large multiple \(b\) of \(t\), \(b\ge3\), and write \(R_b=b/t\). We order these choices precisely in §5.

Let \(M_{\rm data}\) be the data length after the universal program field. Reject immediately if it is below four.
Put \(h=\lceil\log_2 M_{\rm data}\rceil\) and
\[
               m=\left\lfloor
                      \frac{M_{\rm data}-kh}{kb+D}\right\rfloor .
\]
Reject if \(m<2\). Read \(k\) banks of \(m\)
blocks of \(b\) bits each, \(m\) truth tables \(A_i\) of \(D\) bits each,
and \(k\) unsigned \(h\)-bit shifts \(s_j\), ignoring possible trailing bits.
Use zero-based indices and big-endian integers, and list each truth table in
lexicographic order on \(kt\) bits. Reject shifts outside \([0,m)\).
For each row \(0\le i<m\) and \(0\le a<R_b\), concatenate the \(a\)-th
successive \(t\)-bit chunks of block \((i+s_j)\bmod m\) from banks
\(1\le j\le k\), in bank order. Accept exactly if **all** corresponding
entries in their respective tables \(A_i\) are one. The program ignores the
witness. All widths other than \(h,m\) are fixed. Simple scans and counters,
even repeated per query, take \(O((M_{\rm data}+2)^4)\) transitions eventually
with constants depending on the fixed program. At actual lengths \(N\),
\[
                  m\sim N/(kb+D),\qquad
                  L=\log_2 m=\log_2 N+O(1).
\]

After fixing the program and unused bits, normalize and trim the circuit,
retaining \(g\le s+1\) gates. All remaining bits are essential. A control
table bit can be selected on every chunk of its row by repeating its address,
with other rows' tables constantly one. Every bank bit can be tested using
a table accepting only the zero address in its own row at zero shifts, setting the other tables constantly one and starting
at all-zero banks. Changing a shift bit from zero either gives an invalid code
or brings a different block to a selected row, distinguishable by that same
table and an appropriate nonzero block. After removal of nonancestors all remaining inputs therefore have uses, and the output is a gate for large lengths.

Regard each gate as a three-index array over \(\mathbb F_2\) indicating its truth relation. Use a unary output pin for acceptance, separate unary pins for all table and shift bits, and one equality at a leaf for each bank bit with its own exterior argument. A signal with \(a\ge1\) uses including the output test is copied by a binary tree with \(a-1\) trivalent equality vertices. Repeated gate pins are separate uses. If \(n_0=km b+mD+kh\) input bits remain, the connected graph has exactly
\[
           g+n_0+1+(2g+1-g-n_0)=2g+2
\]
vertices. Every vertex has degree one or three. For fixed bank bits the circuit has a unique consistent Boolean evaluation before the output test. The topology stays fixed as the controls vary. For each valid shift tuple and each choice of nonzero tables the array on the exterior bits is the tensor product over rows of \(R_b\) copies of \(A_i\) on the corresponding aligned blocks. Indeed the checks are combined by Boolean AND, each block occurs in one row and the chunks are disjoint. This array is nonzero since one can choose an accepted address in each row.

### The price of a trivalent vertex

A three-party binary diagonal means the sum of the two rank-one arrays with all indices equal. Consider a trivalent equality or the truth relation of **any** binary gate, with two inputs and one output. For every positive integer \(r\), its \(r\)-fold product is an ordinary sum of at most \((r+1)^2\) restrictions of the diagonal of size \(2^r\).

Here the letters for truth-table coefficients and polynomial indeterminates are local. Work over \(\mathbb F_2\). Write a truth table as \(f(x,y)=a+bx+cy+dxy\). The gate array on the output leg is \(e_0+f(x,y)(e_0+e_1)\). If \(d=1\), write \(f=(x+c)(y+b)+a+bc\). This gives a sum of two simple tensors. If \(d=0\) and \(bc=0\), the same rank bound follows from dependence on at most one variable. If \(d=0\) and \(bc=1\), the array is a local image of
\[
          W=e_1e_0e_0+e_0e_1e_0+e_0e_0e_1 ,
\]
where juxtaposition here denotes tensor product. Indeed send the ordered basis \(e_0,e_1\) to the vectors \((1,1),(0,1)\) on each input and to \(e_0+e_1,e_0+a(e_0+e_1)\), in that order, on the output. The resulting output vector at \(x,y\) is \(e_0+(a+x+y)(e_0+e_1)\). \(W\) is the coefficient of \(t\) in
\[
          (e_0+t e_1)^{\otimes3}+e_0^{\otimes3},
\]
whose constant term vanishes. In the \(r\)-fold product extract the coefficient of \(t^r\). Expand the \(2^r\) words of simple tensors and take the three local coefficients of degrees \(i,j,k\) with \(i+j+k=r\). For fixed \(i,j,k\) the sum over words is a restriction of a single size-\(2^r\) diagonal, and there are at most \((r+1)^2\) degree triples. There is no evaluation at a field element or extension of the coefficient field.

Now choose an integer \(l\) tending to infinity, \(n=(2l)^l\), and use the \(l\)-digit vectors in \(\{0,\ldots,l-1\}^l\), represented in base \(2l\). Some class with fixed sum of squared digits has size at least \(l^l/(l^3+1)\). Call its set of integers \(S\). It has no nonconstant three-term progression, because addition of two such vectors and doubling have no carries, and the midpoint of two distinct points on the same Euclidean sphere has smaller norm. In particular \(\log |S|=(1-o(1))\log n\).

On the three sides of a triangle use labels \(i,j,k\) in \([0,3n)\). Keep pairs with \(j-i\in S\), \(k-j\in S\), \(k-i\in 2S\), respectively. The two consecutive differences are equal and each pair determines the whole triple. There are at least \(n|S|\) triples by choosing \(0\le i<n\) and that common difference. Select any \(2^r\) of the triples for
\[
             r=\lfloor\log(n|S|)\rfloor,\qquad b'=\lceil\log(3n)\rceil .
\]
Use the same triple order at all sites, suppressing other pairs and unused codes. This is an exact diagonal with one \(b'\)-bit wire per side, with \(b'/r\to1/2\).

## 2. Balancing and the graph on edge sites

Just before every bank leaf subdivide the old incident edge once. For a given
block link its \(b\) new vertices by a trivalent tree having these vertices as
its leaves and \(b-2\) fresh internal vertices. Such a tree exists by growing
one edge via successive leaf splits. The new tree edges are fixed to zero
at both ends, and the subdivisions carry the old bit along their original
edge. Thus every vertex still has degree one or three. This adds fewer than
\(2N\) vertices and keeps all original bank leaves. The new local arrays are
product pins or equality with a single pin and satisfy the same trivalent
diagonal bound as ordinary gates. Write \(V_0\le2g+2+2N\) for the resulting number of vertices.

Fix any integer \(A\ge65536\). Partition a spanning tree of this graph into connected pieces of sizes from \(A\) to \(4A\), possible for large lengths. From the bottom combine a vertex with the residual subtrees of size less than \(A\) at its children. Cut a piece when this reaches \(A\). Its size is at most \(3A\). Attach the possible final residual to a neighboring piece. Subdivide one tree edge within each piece by 32 new vertices. Each has a spare slot. Use distinct slots within each piece for the edges of a balancing multigraph of maximum degree 32 on the pieces. At every still unused slot of a new subdivision attach a new pendant vertex. Each new balancing edge or pendant edge is fixed to zero at both ends. Subdivision always transmits its original bit by equality, so the exterior array is unchanged. The resulting graph has at most \((1+64/A)V_0\) vertices, all of degree one or three. Its edge count \(M\) therefore satisfies
\[
         M\le\tfrac32(1+64/A)(2g+2+2N).                         \tag{12}
\]
Here \(M\) denotes the number of edge sites, distinct from the data length \(M_{\rm data}\).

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

For the subdivided graph including balancing edges but before pendants let \(J\) be the sum of squared differences of a real function over its edges. Put \(D_1=4A+32\). The sum of squared differences to a chosen representative of one's own piece is at most \(D_1^2J\), by internal paths and Cauchy. The sum of squared differences between representatives over balancing edges is at most \(3(D_1^2+1)J\), going through the two slot vertices. Indeed there are at most \(32\le D_1\) such paths per piece, of length at most \(D_1\), and each slot is used at most once. Comparing all vertices with the mean of the representatives, the total squared deviation from the vertex mean is thus at most \(C_0 J\) with
\[
             C_0=2D_1^2+600D_1(D_1^2+1).
\]
Restoring the pendants, the deviation sum about this same mean is at most \((3C_0+2)J'\), where \(J'\) now includes their edges. Each pendant costs at most twice its edge difference squared plus twice the adjacent vertex's deviation squared, with at most one pendant per vertex.

Put one site at each edge of the resulting graph. The two endpoint incidences of a site are its two slots. The slots at any trivalent vertex form a triple with a fixed cyclic order, and each leaf slot is a singleton. The symmetric degree-four walk \(H\) selects one of the two slots uniformly and turns to the next slot in either cyclic direction with equal probabilities, moving to its site. Singleton turns stay put. Each original bank leaf has its own site, since in a connected graph on more than two vertices no edge joins two leaves. Its singleton slot is available for later use.

For a real function \(f\) on the edge sites let \(U\) be the sum of squared differences along all triangle sides, so \(U=2M E_H(f)\). At each endpoint vertex \(v\) let \(h_v\) be the mean of its incident values. The sum of squared deviations over incidences from these means equals \(U/3\) by the three-point variance identity. Consequently the sum \(J'\) for \(h\) on the edges is at most \(2U/3\) by going through each edge site's own value. Decomposing the deviations around the incidence means, and applying the preceding bound on \(h\) with each vertex counted at most three times, gives
\[
       2M\operatorname{Var}(f)\le U/3+3(3C_0+2)J',
       \qquad \operatorname{Var}(f)\le C_* E_H(f),\qquad
       C_*=1/3+2(3C_0+2).
\]

## 3. From array prices to a barycentric estimate

For a placement in a test space write \(P\) for its tensor price and \(E=E_H\). Place each trivalent array at the three sites of its incident edges, one leg at each site. Taking their tensor product, applying unary tests and contracting the two endpoint legs locally at each internal edge site gives the exterior truth array. Thus the cost of the latter is at most the sum of the trivalent prices. By §1, each is at most half the sum of its triangle side lengths. Indeed take \(r\) copies as there, bound the price of each summand by \(b'\) times the perimeter for the side bit width \(b'\), add \(2\log_2(r+1)\) by geometry.md (10), divide by \(r\), and let \(b'/r\to1/2\) with the placement fixed. Equality times a pin and product pins have rank at most two and obey the same bound. The leaf equality just exposes its bit at its edge site. Since there are at most \(2M\) triangle sides and their squared lengths sum to \(2ME\), Cauchy bounds the total by \(M\sqrt E\).

Place each block at the edge site of its first original leaf. For each bit transport its exterior leg to the chosen site of its own block.
The aggregate movement costs at most
\[
                             B_b\sqrt{NM}\sqrt E                \tag{13}
\]
for a fixed constant \(B_b\). In detail, use paths in the auxiliary tree
including the edges up to the bank leaves. Every original edge of this tree
with leaf connections is subdivided at most 32 times by balancing. There are
fewer than \(3b\) such edges per block before balancing, hence any one
movement takes at most \(99b\) triangle sides. Subtrees for different
blocks are disjoint, and an individual side occurrence is used by at most
\(b\) paths in its block. The sum of squared movements is at most
\(99b^2(2ME)\) by Cauchy on each path, so \(B_b=15b\) suffices by Cauchy
on the at most \(N\) movements. One binary wire per moved leg realizes this
transport. The price of the resulting grouped truth array is now at most
\((M+B_b\sqrt{NM})\sqrt E\).

For any fixed placement and any valid shifts, choose in each row an array
attaining the maximum in \(R_t(P,x)\) of geometry.md §5.2 on the aligned block
sites \(x\). These choices just specify ordinary control pins. Additivity
and geometry.md (11) bound the total price below by
\(b(1-\epsilon)\sum_i J_Y(x^{(i)})\) for these tuples. Average over independent
uniform shifts in the \(k\) banks. In any one row the \(k\) sites are then
independent and each is uniform among the \(m\) representative sites of its
bank. Denote them by \(X_1,\ldots,X_k\). We have proved
\[
     mb(1-\epsilon)\,\mathbb E J_Y(X_1,\ldots,X_k)
                \le (M+B_b\sqrt{NM})\sqrt E .                  \tag{14}
\]
This comparison uses the price system for this placement. The circuit and
walk \(H\) are independent of those choices.

For a finite probability distribution on a test space its barycenter \(z\) minimizes the expected squared distance. Indeed (8) of geometry.md makes every minimizing sequence Cauchy and completeness gives the limit. For any \(w\), apply (9) of that file to a fraction \(\theta>0\) of the segment from \(z\) to \(w\). Since the objective there is no smaller than at \(z\), division by \(\theta\) and passage to zero give
\[
         \mathbb E d(w,X)^2\ \ge\ d(w,z)^2+\mathbb E d(z,X)^2 .
\]

Let \(z_0\) be the barycenter of a uniform point \(U\) of all \(M\) sites,
\(v=\mathbb E d(U,z_0)^2\), and
\(\Delta=\sqrt{C_* M/m}\sqrt E\). The scalar variance estimate gives
for every \(z\in Y\)
\[
   \mathbb E d(z,X_i)\ge \sqrt v-2\Delta,\qquad
   (\mathbb E d(z_0,X_i)^2)^{1/2}\le \sqrt v+\Delta .           \tag{15}
\]
Indeed \(d(z,U)\) has standard deviation at most \(\sqrt{C_* E}\), so
its mean is at least its root mean square minus \(\sqrt{C_* E}\), hence
at least \(\sqrt v-\Delta\) by minimality of \(z_0\). Restriction to
any representative bank costs at most \(\Delta\) in the mean by Cauchy
or, for \(z=z_0\), in the root mean square relative to the full mean, by
the mean-square triangle inequality.

The infimum defining \(J_Y\) can depend on the entire sample. To control
its expectation, start \(y_0=z_0\), and move from \(y_{i-1}\) toward \(X_i\)
by the smaller of a fixed step \(u>0\) and \(D_i=d(y_{i-1},X_i)\), obtaining
\(y_i\). For any point \(z\), writing \(a_i=d(z,X_i)\), we have
\[
   2u(D_i-a_i)
       \le d(y_{i-1},z)^2-d(y_i,z)^2+u^2 .                    \tag{16}
\]
For \(D_i\ge u\), geometry.md (9) bounds the right side below by
\((u/D_i)(d(y_{i-1},z)^2-a_i^2+D_i^2)\), enough by
\(d(y_{i-1},z)\ge|D_i-a_i|\). For \(D_i<u\), \(y_i=X_i\) and
the same triangle bound leaves slack at least
\((u-D_i)^2+2(u-D_i)a_i\).

Sum (16) and let \(z\) approach a minimizing position for this sample.
By averaging the triangle inequalities,
\[
       d(y_0,z)\le (2/k)\sum_i d(z_0,X_i)+o(1),
\]
since \(z_0\) is a possible sample center. Take expectations after this
limit. The expected squared bound is at most \(4(\sqrt v+\Delta)^2\)
by (15). Also \(\mathbb E D_i\ge\sqrt v-2\Delta\), since the current
\(X_i\) is independent of the previous moves. Dividing by \(2uk\) gives
\[
 \frac1k\mathbb E J_Y(X_1,\ldots,X_k)
    \ge \sqrt v-2\Delta-\frac{2(\sqrt v+\Delta)^2}{ku}-\frac u2.
\]
Set \(u=2(\sqrt v+\Delta)/\sqrt k\), omitting the trivial case of a zero
numerator. With (14) we obtain
\[
 \sqrt v
 \le
 \frac1{1-2/\sqrt k}
 \left(\frac{M+B_b\sqrt{NM}}{mkb(1-\epsilon)}
                   +(2+2/\sqrt k)\sqrt{C_* M/m}\right)\sqrt E
                  =: a_H\sqrt E .                             \tag{17}
\]
All constants here are fixed by the single graph. No lower bound on the
efficiency of a shift algorithm or on the minimality of its circuit was used.

Along any unbounded sequence \(s\le cN\sqrt{\log_2 N}\), (12) gives
\(M/m=O(\sqrt L)\) and \(M/N\le [3c(1+64/A)+o(1)]\sqrt L\).
Consequently
\[
        a_H\le
 \left[\frac{3c(1+64/A)(1+D/(kb))}
                {(1-\epsilon)(1-2/\sqrt k)}+o(1)\right]\sqrt L .    \tag{18}
\]
In particular the added block tree, its transport correction, and the
scalar variance term affect no leading coefficient.

To use (17), we first derive an upper energy estimate for walks described by
a short random choice of branch, assuming there is no comparison family.
We then construct a walk whose energy lower bound from (17) exceeds this
estimate.

## 4. A smoothing estimate and a consequence of having no comparison family

We call graphs as in the claim, with one common bound, a comparison family. We show that in their absence some placements have small energy for walks with short descriptions. In §4 use \(L=\log_2 M\) with \(M\) the order of the kernel under consideration. The constants are fixed before letting \(M\) tend to infinity. For probability laws write \(v\) for the mean squared distance to their barycenter. For lists on the same uniform vertex set put \(\|x-y\|_2^2=\mathbb E_i d(x_i,y_i)^2\).

### Smoothing

For any symmetric walk \(U\), let \(x^0=x\) and \(x_i^{g+1}=\operatorname{bar}_{j\sim U_i}x_j^g\). Define
\[
 q_g=\mathbb E_{i,j\sim U_i}d(x_i^{g+1},x_j^g)^2,\qquad
 m_g=[x^g,x^{g+1}]_{1/2}
\]
using coordinatewise midpoints. We use three elementary properties.

1. \(q_g\) is nonincreasing, by testing at \(x_i^{g-1}\) and reversing the step for \(g\ge1\). The variance inequality of §3 even gives \(\|x^{g+1}-x^{g-1}\|_2^2\le q_{g-1}-q_g\). Also \(q_0+\|x^1-x\|_2^2\le E_U(x)\).
2. If \(U_{ii}\ge u\ge0\) for all \(i\), then
\[
               E_U(m_g)+u\|x^{g+1}-x^g\|_2^2\le q_g .             \tag{19}
\]
Apply the joint midpoint bound of geometry.md (4) with the second segment reversed. On squaring and averaging over nondiagonal entries, the two cross terms have the same mean by symmetry. The diagonal terms on the right give the extra term displayed.
3. For the endpoint \(X_l\) of a stationary \(U\)-walk, write \(U_i^l x\) for the law of \(x_{X_l}\) given the start \(i\). Test at a point determined by \(i\) and apply the variance inequality backward to the last step and then to the successive lists of barycenters. Stationarity subtracts \(q_g\) in the mean at each replacement. With the conditional barycenter or the starting position as test point this gives, respectively,
\[
 \mathbb E_i v(U_i^l x)\ge\sum_{g<l}q_g,\qquad
 E_{U^l}(x)\ge\|x^l-x\|_2^2+\sum_{g<l}q_g .                    \tag{20}
\]

If \(U\) has comparison \(\gamma\), then for \(s\ge1\) and \(0<\theta<1\)
\[
              U_*=(1-\theta)U^s+
                    \frac{\theta}{s+1}\sum_{j=0}^s U^j
\]
has comparison at most \(8/\theta+\gamma/[s(1-\theta)]\). Indeed some \(g<s\) satisfies
\[
       (\theta/2)\|x-m_g\|_2^2+s(1-\theta)q_g\le E_{U_*}(x)
\]
by averaging with (20), midpoint convexity of squared distance and \(1/(2s)\le1/(s+1)\). Compare independent points through \(m_g\) using (19) to get \(\sqrt{V(x)}\le2\|x-m_g\|_2+\sqrt{\gamma q_g}\). Apply Cauchy.

### A bound in terms of branch probabilities

Consider a sequence of rational symmetric stochastic kernels \(P\) of orders \(M\to\infty\), with
\[
 P=\sum_{v\in\mathcal A}p_v P_v,\qquad
 p_v>0,\quad\sum_v p_v=1,\qquad a=\sum_v p_v\log_2(k_v/p_v)>0 .
\]
The alphabet \(\mathcal A\) is finite. Each branch \(P_v\) is doubly stochastic with at most \(k_v\) possible destinations in each row. Transposition permutes the branches preserving \(p_v,k_v\). The alphabet, probabilities and bounds are fixed along the sequence. In the absence of a comparison family we can choose a placement of the \(M\) sites in a test space with
\[
                      L E_P(x)\le (4a+o(1))v(x),\qquad v(x)>0.    \tag{21}
\]
If the spaces had no distinct points a comparison family would be immediate using cycles padded with holds.

To prove (21), a failure on an unbounded subsequence would give \(v\le A L E_P\) on all placements there, with a fixed \(4Aa<1\). We use one sufficiently large member to construct a comparison family. The kernel of each stage of the construction, except the singleton start, will have the form
\[
                         U=(1-\xi)P_{\rm copies}+\xi J .
\]
Here the vertex set is partitioned into copies of the \(M\) sites of \(P\), and \(J\) is an involution on all sites, allowing fixed points. The branches have probabilities \((1-\xi)p_v,\xi\), row bounds \(k_v,1\), and mean cost \(a_\xi=(1-\xi)a+H_2(\xi)\). For the initial singleton take every branch to be the identity. Choose a rational \(0<\xi<1\) small enough, \(p>0\) and small \(\zeta,\theta>0\), with \(\theta<1\), so that
\[
                 \frac{4A}{1-\xi}<p(1-\theta)^2,\qquad
                          p(a_\xi+\zeta)<1.                       \tag{22}
\]
This is possible by \(4Aa<1\) and continuity.

Suppose the old \(U\) has comparison \(\gamma\). Form \(U_*\) above with \(s=\lfloor pL\rfloor\). For each length \(j\le s\) choose branches independently, with cost \(Z=\log_2(k/r)\) for a symbol of probability \(r\) and row bound \(k\). The sum of these costs exceeds \(s(a_\xi+\zeta)\) with probability at most \(\epsilon_s=e^{-c_1s}\) for some fixed \(c_1>0\). Indeed \(Z\ge0\), and for small \(\lambda>0\) one has \(\ln\mathbb E e^{\lambda Z}<\lambda(a_\xi+\zeta)\) by the derivative at zero. Apply the exponential moment bound to the \(s\)-term sum. Each retained word has support bound the product of the \(k\)'s, at most \(2^{s(a_\xi+\zeta)}\) times its probability. Even taking the union over lengths, each row has at most \((s+1)2^{s(a_\xi+\zeta)}\) retained destinations. Truncation is symmetric by reversal with symbol transposition.

Conditional on any branch word a uniform start remains uniform at every time. The mean energy of one step of that word is at most \(E_U/r_*\) for the smallest branch probability \(r_*>0\). Cauchy on paths bounds the discarded contribution to \(E_{U_*}\) by \(w E_U\), \(w=s^2\epsilon_s/r_*\). Transfer the discarded mass to the diagonals, giving \(U_*'\). Then \((U_*'+wU)/(1+w)\) has energy at least \(E_{U_*}/(1+w)\). Its row support including the diagonal is at most \(\theta M\) for large \(M\) by (22) and the fixed support bound on \(U\). Multiply by \((1-\theta)M\), round each entry up and fill the diagonal to row sum \(M\). This is symmetric. Divide by \(M\) to obtain \(U'\) with comparison
\[
             \beta=\frac{1+w}{1-\theta}
                 \left(\frac8\theta+\frac{\gamma}{s(1-\theta)}\right).
\]

Now give every old vertex a new copy of \(P\). Use all \(M\) sites of each copy to realize the integer entries of the corresponding row of \(MU'\), matching opposite off-diagonal units and leaving diagonal units fixed. This is the involution \(J\) for the new \(U\). Denote mean internal energy by \(I_0\) and matching energy by \(J_0\). Project every copy to its barycenter. The mean squared movement is at most \(AL I_0\), and both ends of the matching are uniform on all sites. Thus the projected step, with kernel \(U'\), has root energy at most \(2\sqrt{AL I_0}+\sqrt{J_0}\). Comparing independent points via the copy centers, the new independent-pair root energy is at most
\[
                2(1+\sqrt\beta)\sqrt{AL I_0}+\sqrt{\beta J_0}.
\]
The new step energy is \((1-\xi)I_0+\xi J_0\), so Cauchy yields comparison
\[
          F(\gamma)=\frac{4AL(1+\sqrt\beta)^2}{1-\xi}
                                      +\frac{\beta}{\xi}.
\]
At fixed \(M\) its limiting ratio to \(\gamma\) as \(\gamma\to\infty\) is
\[
           \frac{1+w}{s(1-\theta)^2}
                 \left(\frac{4AL}{1-\xi}+\frac1{\xi}\right).
\]
This is strictly below one for a sufficiently large member of the subsequence by (22). Freeze that member and choose finite \(\gamma_0\ge1\) with \(F(\gamma_0)\le\gamma_0\). Iteration yields orders \(M^j\) and comparison \(\gamma_0\). Clearing the rational denominators of \(P\) and \(\xi\) gives one fixed finite regular degree independent of \(j\). Connectivity follows by testing two distinct values constant on components.

### Degree and order

Duplicate arcs if needed to have degree \(d_0\ge3\). Replace each vertex by a cycle on \(d_0\) sites, one per outgoing arc, and join opposite slots or retain a hold for a fixed slot. This gives a connected degree-three graph. For its energy \(E\), projection to one representative per cycle has root mean square movement at most \(d_0\sqrt{3E/2}\). Indeed within a cycle use paths of length at most \(d_0\), charging each squared side at most \(d_0^2\) by Cauchy and counting starting points. The squared cycle side sum is at most \(3/2\) times the total number of sites times \(E\). The energy of old arcs at their slot endpoints is at most \(3E\), with both slot marginals uniform. Thus the root independent-pair distance is at most
\[
       2d_0\sqrt{3E/2}+\sqrt{\gamma_0}\,(2d_0\sqrt{3E/2}+\sqrt{3E})
\]
by going through the representatives. Denote this fixed comparison by \(\gamma'\), squaring the coefficient on \(\sqrt E\).

For order \(D'=d_0 M^j\) let \(D\) be the least power of two at least \(D'\). Add \(D-D'\) leaves, each attached to a distinct original vertex, and fill with holds to degree four. Denote the new energy by \(E\). The original energy is at most \(4D/(3D')\) times \(E\), hence at most \((8/3)E\). Send each leaf to its neighbor and keep the other vertices fixed. The mean squared movement is at most \(2E\). The projected law has density at most two relative to uniform on the old graph. Comparing independent samples through their projections, the three-segment inequality gives
\[
                    V\le3\big(4E+4\gamma'(8/3)E\big).
\]
We have a comparison family, proving (21) by contradiction.

## 5. From edge sites to walks of length two

Take \(c=8700813/25000000\), \(\gamma=573321/625000\). Since
\((3c)^2\gamma<1\), choose \(A\ge65536,\ k\ge9\) large and \(\epsilon>0\)
small, then \(t\) as in §1 and finally \(b\) a sufficiently large multiple of \(t\),
keeping
\[
 \gamma\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}
 {(1-\epsilon)(1-2/\sqrt k)}\right]^2<1.
\]
For example take \(\epsilon=10^{-10}\), \(A=64\cdot10^{10}\),
\(k=(2\cdot10^{10})^2\) and \(2^{kt}/(kb)\le\epsilon\). The factor
multiplying \(3c\) is at most \((1+\epsilon)^2/(1-\epsilon)^2\).
Suppose the circuit hypothesis holds on an unbounded sequence of lengths.
Let \(n_3\) count the trivalent vertices of the graph of §2, whose
\(M\) edges carry the walk \(H\). By connectedness \(n_3\) is at least
the number of leaves minus two, hence at least \(kmb-2\). With (12)
this gives \(L/\log_2 m\to1\) where \(L=\log_2 n_3\) in §§5–8.
Thus (17)–(18) give for all large members of the sequence
\[
                  L E_H(y)\ge\gamma v(y)                          \tag{23}
\]
on every placement of the edge sites. Assume for contradiction that
there is no comparison family. We will apply (21) on the \(n_3\) vertices.

All the following metric estimates, including (23), are homogeneous.
We can change distance units separately for each placement obtained in
(21), making its variance one and retaining (23) for all lists in the
same rescaled space. The root variance is the distance in root mean
square to the constant lists, so changing a list by \(o(1)\) in root
mean square changes its root variance by \(o(1)\). For doubly stochastic
kernels, also allowing nonsymmetric kernels in the definition of \(E\),
both marginals are uniform, so the same holds for root energies by
the triangle inequality.

### The walk on vertices of degree three

Remove all leaves, keeping the trivalent end of each pendant edge as a
fixed slot. Each remaining vertex has three slots. A step follows a slot
to its partner under the edge involution, staying at the vertex for a
fixed slot. In \(K_j\) take \(j\) steps starting with a uniform slot
and subsequently choosing uniformly between the two slots other than
the arrival slot. Take \(K_0=I\). Reversal preserves the path law with
a uniform start, making these kernels symmetric. Every departing and
arriving slot is marginally uniform by induction, with multiplicities
retained even for loops or repeated edges. Thus
\(E_j(x):=E_{K_j}(x)\le j^2 E_1(x)\) by Cauchy along paths.

Call a sequence of vertex lists eligible if its variance tends to one
and \(E_1=o(1)\). For such lists place edge sites at the midpoints of
the two trivalent entries, using the same entry twice on pendant edges.
A uniform trivalent slot sees a midpoint within \(o(1)\) in root mean
square of the uniform vertex, so its variance is at least \(1-o(1)\).
The uniform edge law dominates \(3n_3/(2M)\) times this midpoint law,
since each edge receives at most two trivalent slots. Thus edge variance
is at least \((3n_3/(2M))(1-o(1))\) by minimization. A turn through a
trivalent vertex costs at most one quarter of the squared distance
between the opposite entries by geometry.md (4). A singleton turn
costs zero. Hence edge energy is at most \((3n_3/(2M))E_2(x)/4\).
The common factor cancels in (23), giving \(L E_2(x)\ge4\gamma-o(1)\).

### Frames and barycenters

We need \(d(a,b)\le\mathbb E d(X,Y)\) for coupled finite laws \(X,Y\)
with barycenters \(a,b\). For any \(x,y,a,b\) put
\[
   F(x,y,a,b)=d(x,b)^2+d(y,a)^2-d(x,a)^2-d(y,b)^2.
\]
Then \(F\le d(x,y)^2+d(a,b)^2\). Indeed test the two endpoints of
one diagonal of the quadrilateral with diagonals \(xb,ya\) against
the midpoint of the other in geometry.md (8) and use the triangle
inequality through that midpoint. Subdivide \(xy,ab\) into \(p,q\)
equal parts respectively. Apply this bound to every pair of parts and
sum. The left side telescopes in both indices, giving
\(F\le(q/p)d(x,y)^2+(p/q)d(a,b)^2\). Taking the infimum over positive
integer \(p,q\) gives \(F\le2d(x,y)d(a,b)\). Meanwhile
\(\mathbb EF(X,Y,a,b)\ge2d(a,b)^2\) by testing each variance
inequality at the opposite barycenter. This proves the desired bound.

Label the slots at each vertex in any order by \(0,1,2\). Use six
copies called frames \(f=(a,t)\) with \(a\in\mathbb Z/3,\ t=\pm1\).
Assign slot \(j\) color \(a+tj\bmod3\). A color move follows the
specified color to the next vertex keeping \(t\) and selecting the
unique offset assigning that color to the arrival slot. This is an
involution, including on a fixed slot. Given a uniform start on
framed vertices, every fixed color uses a uniform base slot.
Thus for a fixed word of length \(b_0\) and a list \(x\) copied
from the base the mean squared displacement is at most \(b_0^2 E_1(x)\)
by Cauchy, since all moves preserve uniformity.

## 6. A weighted walk between marker visits

Use left and right auxiliary labels \(0,1,2\) on each side of a
complete bipartite graph. Color the edge from left \(l\) to right
\(i\) by \(l+i\bmod 3\). Each color acts by an involution. Designate
left label 2 as marker. Put
\[
 (k_0,k_1,k_2)=(96,102,97),\qquad
 (j_0,j_1,j_2)=(94,112,99).
\]
For right label \(i\), the edge from either nonmarker left label has
conductance \(b_i=2k_i+j_i\). The marker edge has conductance
\(m_i=b_i j_i/k_i\). Write \(S_i=2b_i+m_i\),
\(H_0=\sum_i b_i\), \(M_0=\sum_i m_i\) for the corresponding
weighted degrees on the right, nonmarker left and marker, respectively.

At each step choose an incident auxiliary edge proportional to its conductance and
follow its color simultaneously on the framed vertices. Start on the
marker and stop on the first strictly positive return. This defines a
symmetric kernel \(P\) on framed vertices. Each raw stopped word acts by
a permutation independent of the starting framed vertex. Its reversal
is also stopped, acts by the inverse and has the same probability,
since the edge conductances are unchanged and the two endpoint
weighted degrees agree. The raw length \(B_1\) divided by two is
stochastically dominated by a geometric variable of parameter \(1/4\)
on the positive integers. Indeed \(m_i/S_i>1/4\) for every \(i\).
The generating function \(pz/(1-(1-p)z)\) gives third moment
\((6-6p+p^2)/p^3\), equal to 292 at \(p=1/4\). Thus
\(\mathbb E B_1^3\le8\cdot292\).

### Extension from the marker

Restrict the two-step kernel to the left side. It has the same first
return kernel \(P\). Multiplying each transition by the source weighted
degree gives symmetric weights. For a left path \(l,i,l'\) through
right label \(i\) with \(l\ne l'\), the weight is
\[
 \kappa(l,i,l')=
 \begin{cases}
 b_i^2/S_i=k_i &\text{if both ends are nonmarkers},\\
 b_i m_i/S_i=j_i &\text{otherwise}.
 \end{cases}
\]
A return to the same left label undoes the physical move and costs zero.
For a marker placement \(Y\) there exists an extension \(y\) to the
left states with
\[
 M_0 E_P(Y)\ge\frac1{6n_3}\sum_{v,f,l}
      \sum_{i,l'\ne l}\kappa(l,i,l')d(y_{v,f,l},y_{v',f',l'})^2.   \tag{24}
\]
Here \(v',f'\) result from the two color moves. To see this, delete
nonmarker states one at a time, connecting consecutive visits to
remaining states. If the removed state's weights to other states
are \(a_i\) with \(a=\sum_i a_i>0\), add \(a_i a_j/a\) between
remaining distinct states \(i,j\) and restore the previous row totals
by diagonal weights. This follows by summing all possible holds before
exit from the deleted state. Each state reaches the marker almost surely,
so successive deletions are possible. They simply omit states from the
visited sequence. The final weights thus give \(M_0 P\).
Restore the deleted states in reverse order, placing each at its
neighbors' barycenter with probabilities \(a_i/a\). Its new cost on
unordered incident edges is at most
\(\sum_{i,j}a_i a_j d(y_i,y_j)^2/(2a)\)
by averaging the variance inequality with the neighbor law as test point.
This is exactly the cost of the added weights being removed. Hence the
unnormalized cost cannot increase on restoration. Counting both directions
and dividing by \(6n_3\) proves (24).

At each base vertex let \(z_v\) be the barycenter over its eighteen
left copies, uniformly weighted. For a fixed nonbacktracking two-step
physical slot path from \(v\) to \(v'\), each starting frame and label
induces a unique auxiliary path. This transports the eighteen initial
copies bijectively onto the final ones by reversal. All eighteen triples
\((l,i,l')\), \(l\ne l'\), occur exactly once. Indeed the second color
minus the first is \(t\) times the fixed nonzero difference of slot
indices at the turn. Thus the ordered pair of distinct colors and the
initial left label uniquely determine the starting frame and label.

The barycenter inequality in §5 followed by weighted Cauchy gives for this path
\[
 d(z_v,z_{v'})^2\le
 \frac{R}{18}\sum_{f,l}\kappa(l,i,l')d(y_{v,f,l},y_{v',f',l'})^2,
 \qquad R=\frac19\sum_i (1/k_i+2/j_i),
\]
where \(R\) is the mean reciprocal weight. Averaging over the six
paths per base start and applying (24) yields
\(E_P(Y)\ge 18E_2(z)/(M_0 R)\).

Take \(v(x)=1\), \(E_1(x)=o(1)\), and allow any \(Y\) within
\(o(1)\) in root mean square of the copied \(x\) on the marker. The
word bound of §5 and finite second moment give \(E_P(Y)=o(1)\).
For each nonmarker left label choose a fixed two-color path to the
marker. By (24) its mean squared displacement on \(y\) over uniform
framed starts at that label is \(o(1)\), as its weight is fixed positive.
Compare to \(Y\) there, then to the copied \(x\) and back along that
path in reverse on the copies. The marker endpoint is uniform and the
last mean squared cost is at most \(4E_1(x)\). Thus \(y\) and hence
\(z\) are within \(o(1)\) of their respective copies of \(x\) by
the triangle and variance inequalities. Applying §5 anew to the
eligible list \(z\) gives
\[
                    L E_P(Y)\ge\frac{72}{M_0 R}\gamma-o(1).       \tag{25}
\]

### The reduced return law

Cancel consecutive equal colors until none remain, using a stack that
pops an equal top and otherwise pushes the next color. Each cancellation
preserves both actions since each color is an involution. Reducing a
prefix before continuing gives the same stack. More generally deleting
any consecutive identical pair preserves the final stack, because their
two operations on any incoming reduced stack cancel. Hence reversing the
input reverses the reduced word. The tree of all reduced words rooted
at the empty word has one edge for each color operation. The auxiliary
label at a vertex of this tree is obtained by following the word from
the marker. The raw process is the conductance walk on this tree, stopped
on first positive visit to a vertex with marker label.

The terminal reduced path is either empty or has \(n+1\) right labels
\(i_0,\ldots,i_n\), with \(n\ge1\), adjacent labels distinct, separated
by \(n\) intermediate left labels alternating between 0 and 1. Indeed
the unique tree path to the terminal vertex cannot contain an earlier
marker after the root. Tree copies carry the same incident conductances
as their projected auxiliary labels. In particular first-step calculations
can be made after rerooting at any other marker. The right labels and the first intermediate left
label determine all colors, including the two marker edges. There are
\(3\cdot2^{n+1}\) paths for this \(n\).


For a nonmarker left child of a right parent \(i\), let \(A_i\)
be the probability of reaching its parent before any marker. From a
right child \(i\) let \(R_i\) be the analogous probability with
a nonmarker left parent and \(E_i\) the probability of reaching a
marker parent before any other marker. The symbols \(E_i\) here denote
hitting probabilities, distinct from the walk energies \(E_i(x)\).
The two nonmarker labels are symmetric. Conditioning on the next step,
a safe detour must return before a fresh attempt. Thus
\[
 R_i=\frac{b_i}{S_i-b_i A_i},\qquad
 A_i=\frac{b_i}{H_0-\sum_{j\ne i} b_j R_j},\qquad
 E_i=\frac{m_i}{S_i-2b_i A_i}.
\]
For \(R_i\) just one alternative left child is safe. For \(E_i\)
there are two. For \(A_i\) both other right children may be visited.

The probability of a nonempty reduction and its conditional initial
right label distribution are
\[
 D_0=\sum_i m_i(1-E_i),\qquad p_*=D_0/M_0,\qquad
 p_i=m_i(1-E_i)/D_0 .
\]
Indeed after a first step to \(i\) the return reduces to the empty word
with probability \(E_i\). For a specified nonempty terminal path with
specified first intermediate left label the probability before
conditioning is
\[
 \frac{m_{i_0}}{M_0}\left(\prod_{a=1}^n R_{i_{a-1}} A_{i_a}\right)E_{i_n}.
\]
Root the tree at that terminal marker. The starting marker must step
toward it, since any other step requires revisiting the start to succeed.
Successive first hits of parents toward the target then have the stated
probabilities. The multiplication follows by restarting independent
transition choices at each hit. This argument includes all raw paths
with that reduction.

## 7. Orienting returns and taking powers

Assign signs \(+1,-1\) to left labels \(0,1\), respectively. Put
\(V_0=0,V_1=50,V_2=79\). For a nonempty reduced return let \(a_j\)
be the sign of the \(j\)-th intermediate left label times
\(V_{i_j}-V_{i_{j-1}}\), for \(1\le j\le n\). Orient by the sign of
\(\sum_j a_j\). If it vanishes take the sign of the central entry when
\(n\) is odd and the sign of the sum of the two central entries otherwise.
The central entry is nonzero. A central pair could sum to zero only for
equal consecutive nonzero increments in \(V\). The three values contain
no three-term arithmetic progression with nonzero difference, so this
is impossible.

Finally reverse the chosen sign if the right-label string or its
reverse occurs in the list of 38 strings in the verification code.
This operation preserves the two sign symmetries below.

Reversal negates the score and its tie breaker, as does exchanging
the two nonmarker left labels. Condition on nonempty reduction and
give positive paths twice their conditional weights, dropping negative
ones. The resulting directed kernel \(T\) is a mixture of permutations
on framed vertices. Since the nonmarker labels have equal conductances,
this chooses exactly one sign sequence at each right string and
preserves the right-string law. Both right endpoint marginals equal
\((p_i)\) by reversal. The mass of a directed excursion with a given
right string is
\[
       u(i_0,\ldots,i_n)=
       \frac{2m_{i_0}E_{i_n}}{D_0}
          \prod_{a=1}^n R_{i_{a-1}} A_{i_a}.                      \tag{26}
\]
By reversal of raw paths the symmetric part of \(T\) is the
conditional trace, and the raw length law agrees with the one
conditioned on nonempty reduction. The numerical bounds below give
\(p_*>1/3\), so this length has third moment less than 7008.
All discarded empty reductions act by the identity. In particular
\(E_P(Y)=p_* E_{(T+T^\top)/2}(Y)\). With
\(g_*=18/(D_0 R)\), (25) gives
\[
       L E_{(T+T^\top)/2}(Y)\ge4 g_*\gamma-o(1)
\]
for all marker lists in the stated neighborhood of copied \(x\).

For powers of two \(s\ge1\) put \(Q_s=(T^s+(T^\top)^s)/2\).
Project \(Q_s\) by starting uniformly in the frame fiber of the initial
vertex and forgetting the terminal frame. Denote the resulting symmetric
kernel on the base by \(D_s\). For every fixed such \(s\) we claim
\[
                       L E_{D_s}(x)\ge4s g_*\gamma-o(1).          \tag{27}
\]

To prove it, let \(A,B\) be doubly stochastic, with symmetric
\(U=(A+B)/2\), and let \(m\) be the midpoint list between a list
\(y\) and its list of \(U\)-row barycenters. Then
\[
 E_{A^\top B}(y)\ge2\mathbb E_i v(U_i y)\ge2E_U(m),\qquad
 \|m-y\|_2^2\le E_U(y)/4 .
\]
At a fixed row, take independent draws \(X,Z\) from the placed laws
of \(A,B\). Testing the first law at \(Z\) and the mixture at the
first law's barycenter \(a\) gives
\(\mathbb E d(X,Z)^2\ge v(X)+\mathbb E d(a,Z)^2\ge
2v((\operatorname{law} X+\operatorname{law} Z)/2)\).
Averaging over uniform rows proves the first inequality. The other
bounds are §4 (19) and the variance inequality.

We prove the same lower bound as (27) on the lift for \(Q_s\) and
every \(Y\) in the stated neighborhood, by doubling from \(s=1\).
The raw total length \(B_s\) of \(s\) independent directed excursions
has \(\mathbb E B_s^3<7008s^3\) by convexity. Thus the word bound in §5
gives \(E_{Q_s}(Y)=o(1)\) for fixed \(s\) by first applying it to
the copied list. Take \(A=T^s\), \(B=(T^\top)^s\), and \(y=Y\).
The midpoint list stays in the neighborhood, so the induction hypothesis
applies anew. Since \(A^\top B=(T^\top)^{2s}\) has the same energy as
\(Q_{2s}\), this doubles the lower bound. On the copied list itself the
energy is exactly that of the projected kernel, giving (27).

### Finite rational branches

Let \(Z_s\) be the formal reduced color word of the product of \(s\)
independent directed excursions. Write \(\mathsf H\) for binary Shannon
entropy. We will bound \(\mathsf H(Z_s)\) shortly. Fix
\(s=2^{32}\) and \(C=8192s^3\). Condition the entire forward tuple
of raw excursions on \(B_s\le C\), an event of probability \(p\).
Then
\[
 \mathbb E[B_s^2\mathbf1_{\{B_s>C\}}]\le\mathbb E B_s^3/C<1,\qquad
 p>1-C^{-2}>1-1/s .
\]
There are finitely many retained tuples. Their unconditioned weights
in the directed process are \((2/p_*)^s\) times the product of
the original rational transition probabilities, for every tuple of
positively oriented raw returns. The common factor cancels in
the conditional distribution. This order of conditioning is important.
We retain complete raw tuples first, then group by their reduced word.

Symmetrize and project the conditioned kernel as for \(D_s\), obtaining
\(D'_s\). For any base list, applying the §5 word bound on its copies
to the omitted tail gives
\[
 E_{D_s}(x)\le p E_{D'_s}(x)+E_1(x)\le E_{D'_s}(x)+E_1(x).
\]
A branch of \(D'_s\) specifies the reduced word and an independent
fair direction bit. In reverse orientation follow the inverse of this
same word. The lifted permutation projects to a doubly stochastic kernel
with row support at most six. Projection commutes with transposition,
since all frame fibers have the same size. Transposition exchanges the
two directions with equal weight, even if some words give coincident
permutations. These positive rational branch weights and their finite
alphabet are independent of the base graph.

By concavity of \(-u\log_2 u\) applied word by word,
\(p\,\mathsf H(Z_s\mid B_s\le C)\le\mathsf H(Z_s)\). Apply (21) to
the finite rational kernel \((D'_s+K_1)/2\) on \(n_3\) sites. The
extra branch \(K_1\) is symmetric with support at most three. The total
branch cost is at most
\[
              1+\tfrac12(\log_2 18+1+\mathsf H(Z_s)/p).
\]
The resulting normalized lists have \(E_1=O(1/L)\). By (27) and
the tail bound, \(4s g_*\gamma-o(1)\le L(E_{D'_s}+E_1)\), and (21)
bounds the right side by eight times the displayed cost plus \(o(1)\).
Letting graph order tend to infinity with \(s,C\) fixed yields
\[
                s g_*\gamma\le 3+\log_2 18+\mathsf H(Z_s)/p .     \tag{28}
\]


## 8. Coding the reduced product

### Entropy and countable descriptions

For a countable law \(p_i\) use
\(\mathsf H(p)=\sum_{p_i>0}p_i\log_2(1/p_i)\), allowing infinity.
If messages with this law have nonnegative assigned weights \(q_i\)
summing to at most one, their expected cost
\(\sum p_i\log_2(1/q_i)\) bounds their entropy above. For finite
expected cost all positive masses have positive weights. Sum
\(p_i\ln(q_i/p_i)\le q_i-p_i\) over increasing finite subsets of
the support. The two partial costs converge monotonically, and the
right side has limit at most zero. This proves the bound including
finiteness. A deterministic function of the message has no greater
entropy, since each output mass is at least that of the given message.
These conclusions also hold for randomized encoding when the message
determines the output. We can use ordinary binary prefix descriptions
of length \(d\) as weight \(2^{-d}\), since their cylinders in an
infinite fair bit stream are disjoint.

### Runs of excursions

Use the untruncated forward process in §7. In a reduced excursion
write the transition from right label \(i\) to right label \(j\)
through the intermediate left label as a signed letter. The magnitude
is \(j-i\bmod 3\), taken in \(\{1,2\}\). The sign is that of the left
label. Given the starting right label, the letters specify the
auxiliary edges and hence their colors. The signs alternate within
each excursion.

In an independent sequence of these excursions, continue a run when
the final right label of the preceding excursion equals the initial
one of the next. Conditionally on everything through the preceding
excursion ending at right label \(i\), continuation has probability \(p_i\). On continuation
the next excursion has its law given that initial label. A run stops
almost surely. At continuation, the two intervening edges to the marker
and back cancel. Concatenate the signed words within the run, merging
adjacent letters of the same sign by adding their **magnitudes** modulo
three and retaining the common sign. Delete the pair if the sum is
zero modulo three. Indeed a segment through the same left label twice
contains a backtrack out of that left label and back into it. Removing
it leaves the merged letter, or a second backtrack precisely when the
outer right labels coincide. This also proves that the empty word
represents a return to the initial right label.

Keep merging until signs alternate. Each merge strictly shortens the input. The resulting internal path has
no backtrack. Its color word is therefore exactly the stack reduction
of the concatenated internal colors, so the result is independent of
merge order. In particular one may reduce a suffix first. The initial
right label and the reduced word determine the final right label by
addition of the magnitudes modulo three. Restore the marker edges at
both ends of each run, including an empty one. From all these run
descriptions the final color stack \(Z_s\) can be recovered just by
concatenating and reducing again. No injectivity on a particular
framed graph is required.


### Tail of a run

Let \(P_i\) be the law of a complete reduced run word starting at
right label \(i\). Write \(T_0\) for the total number of internal letters
before reduction in this run. The right-label process can be studied
without exposing signs. At label \(i\) the total product weight of
nonempty suffixes using factors \(R_i A_j\) for transitions and
\(E_j\) on termination is \((1-E_i)/2\). Indeed sum (26) over all
strings starting at \(i\), obtaining \(p_i\), and divide by \(2m_i/D_0\).
Including immediate termination gives total \((1+E_i)/2\).

Thus whenever another internal letter is required from \(i\), the
next right label \(j\ne i\) has probability
\(R_i A_j(1+E_j)/(1-E_i)\). Upon reaching \(j\), the chance of ending
the excursion is \(2E_j/(1+E_j)\). Then a fresh independent excursion
breaks the run with probability \(1-p_j\). Otherwise another letter
is required from \(j\), with the same conditional path law whether
continuing the current excursion or starting a new one. Consequently
\[
 Q_{ii}=0,\quad Q_{ij}=\frac{R_i A_j(1-E_j+2E_jp_j)}{1-E_i}
 \quad(j\ne i),\qquad
 \Pr_i(T_0>t)=(Q^t\mathbf1)_i .
\]
The verifier computes a nonnegative entrywise upper bound \(\widehat Q\)
with maximum row sum \(\rho<2/3\). Thus \(\mathbb E_i T_0<3\), and
\[
       \mathbb E_i[(T_0-N_0)_+]
        \le\frac{(\widehat Q^{N_0}\mathbf1)_i}{1-\rho}
\]
by summing the remaining geometric bound.

### Entropy of the product

A reduced word of \(j\) letters has a prefix description in \(2j+2\)
bits using \(j\) ones and a zero, a first sign (a fixed bit if empty)
and \(j\) magnitude bits. Thus \(\mathsf H(P_i)\le8\).
For the \(s=2^{32}\) excursions describe the number of runs minus one
in 32 bits, and the initial right label in two bits. For each run
except the last, with known initial label \(i\), give its word weight
\(P_i(w)\). After its terminal label \(j\), give the next initial
label the distribution \(F_j(k)=p_k/(1-p_j)\), \(k\ne j\).
Use the elementary prefix description for the last run. Products of
the assigned weights sum to at most one by successive summation in
decoding order. There is no per-run rounding. From the count one can
locate the last word without knowing any individual run length in
excursions.

For the nonnegative word charges of the earlier runs, include also
the charge under \(P_i\) of the final run extended to completion in
an infinite independent sequence. At each excursion after the first,
the probability of starting a run with initial right label \(i\)
equals \(p_i(1-p_i)\). Conditional on that event the whole word has
law \(P_i\). The first such charge has mean at most eight. Likewise
the probability a given adjacent pair has a break with preceding
terminal label \(i\) is \(p_i(1-p_i)\), and on this event the next
start has law \(F_i\). This uses only independence across excursions.

The elementary last-run code costs at most 14 bits in expectation.
The expected internal length of any excursion is at most the expected
run length from its initial label, hence at most three. Conditionally
on everything through the excursion \(\ell\) places from the end, its
chance of belonging to the final run is at most \((\max_i p_i)^\ell\).
As \(\max_i p_i<1/2\) by the numerical check, the mean number of
letters in that run is at most six before reduction. Thus
\[
 \mathsf H(Z_s)\le sh+56,\qquad
 h=\sum_i p_i(1-p_i)\bigl(\mathsf H(P_i)+\mathsf H(F_i)\bigr).      \tag{29}
\]

### Exact computation

Use \(U=2^{96}\) and \(N_0=17\). Start \(A_i,R_i\) in \([0,1]\).
For 130 rounds substitute the preceding bounds simultaneously into
their first-step formulas, rounding outward on the grid \(1/U\).
The formulas are increasing in the hit probabilities on their right sides. All denominators stay positive even at the endpoints of the unit intervals.
Enclose \(E_i,D_0,p_i\) by the same rules, using upper bounds in
negative terms and denominators for lower estimates, and conversely.
This encloses the actual probabilities without a uniqueness assumption.
Compute a lower bound on \(g_*\) using the upper bound on \(D_0\).
For \(\widehat Q\) take upper endpoints in positive numerator factors,
a lower bound for the subtracted \(E_j\) and the lower denominator.

Compute lower counts for (26) in units \(1/U\). Round down the
factors \(2m_{i_0}/D_0\), \(R_i A_j\), and \(E_{i_n}\) and every
product. Enumerate all binary magnitude strings through length \(N_0\)
at each start, computing their right labels and selected first sign.
The code packs magnitudes one and two as binary digits zero and one
in chronological order, least significant bit last. When joining words
with equal boundary signs, opposite magnitudes cancel. Count successive
cancellations by comparing the first word's low bits with the second
word's reversed bits, while complementary. At the first equal pair
flip the common bit, since \(1+1=2\) and \(2+2=1\) modulo three.
The result has alternating signs. This implements the reduction above,
also when an entire side cancels.

For a fixed start and total internal length \(t\le N_0\), group products
of (26) by reduced word and terminal label. Include the single excursions
of length \(t\). For each \(n<t\) positive, append a final excursion of
length \(t-n\) to a previously computed product at \(n\), requiring its
initial label to equal the previous terminal label. Add each product
rounded down. These are lower counts by induction, since the masses in
(26) include the probabilities of the starts and the excursions are
independent. Each sequence has a unique last excursion. Sum over
\(t\) and multiply each resulting mass from \(i\) to \(j\) by
\((1-p_j)/p_i\), imposing the final stop and conditioning only on the
initial start. Round down using upper bounds for both probabilities.
This gives lower counts \(p_w\) for \(P_i(w)\), since the terminal
label is determined by the word and initial label. Indeed prescribing each
successive path in the product already forces all continuations between
paths. There is no further probability factor at those joins.

Write \(D=U-\sum_w p_w\).
Split the actual word law into the represented masses \(p_w/U\) and
the residual mass \(D/U\). For example, on seeing \(w\) of positive
probability, mark it represented with probability
\(p_w/(U P_i(w))\). Use weight \(p_w/U\) for the represented message
and \(D/U\) times an elementary prefix weight for a residual message.
These weights sum to at most one, and the decoded word is determined
in either case.

For a residual word of length \(j\) let \(d=(j-N_0)_+\). Encode \(d\)
in \(d+1\) unary bits, then its word by rank among all alternating
words of lengths at most \(N_0+d\). There are
\(1+\sum_{k=1}^{N_0+d} 2^{k+1}=2^{N_0+d+2}-3\) such words, so
\(N_0+d+2\) more bits suffice. The cost is \(N_0+3+2d\), with
\(d\le(T_0-N_0)_+\). Thus each
initial label has
\[
 \mathsf H(P_i)\le
 \sum_{w:p_w>0}\frac{p_w}U\log_2\frac U{p_w}
    +\frac DU\left(\log_2\frac UD+N_0+3\right)
    +\frac{2(\widehat Q^{N_0}\mathbf1)_i}{1-\rho}.
\]
The last term uses the unconditional expectation of the positive part,
bounding the contribution from all residual events by summing the
matrix tail bound.

For any positive integer \(m\le U\), normalize \(m\) as \(2^e x\)
with \(1\le x<2\) and \(e=\lfloor\log_2 m\rfloor\). Starting with
the exact mantissa \(x\), perform 24 squarings, keeping lower and
upper mantissas on the grid \(2^{-148}\), rounding outward at each
squaring and doubling the exponent. Whenever the lower bound reaches
two, halve both bounds with outward rounding and increment the exponent.
The code checks after every step that both bounds lie in \([1,2)\).
Since they enclose the true mantissa, the final exponent equals
\(k(m)=\lfloor2^{24}\log_2 m\rfloor\). Precompute the exact table
\(T[m]=12\cdot2^{24}-k(m)\ge2^{24}(12-\log_2 m)\) for all integer
knots \(m\in[2^{12},2^{13}]\). For a positive integer count \(a\le U\)
with \(e=\lfloor\log_2 a\rfloor\), if \(e<12\) use the direct bound
\(96\cdot2^{24}-k(a)\). If \(e\ge12\), write \(a=m\cdot2^{e-12}+r\)
with \(m\in[2^{12},2^{13}-1]\) and \(0\le r<2^{e-12}\). By strict
convexity of \(-\log_2\) on \([m,m+1]\),
\[
 \log_2(U/a)=(96-e)+(12-\log_2(m+r2^{12-e}))
 \le (96-e)+2^{-24}\bigl(T[m]-r2^{12-e}(T[m]-T[m+1])\bigr),
\]
rounded up on the grid \(2^{-24}\). This gives a certified upper cost
in units \(2^{-24}\) for \(\log_2(U/a)\).

For the entropy of \(F_i\), use upper bounds as probability multipliers
and lower bounds rounded down to the grid \(1/U\) inside the negative
logarithms. Use upper bounds on both nonnegative factors of \(p_i(1-p_i)\)
when forming \(h\). The exact arithmetic gives
\[
 h<h_+=3.470235579,\qquad g_*>g_-=3.7830417026,\qquad
 8+\frac{sh_++56}{1-1/s}<s g_-\gamma .
\]
By (29) this contradicts (28), since \(3+\log_2 18<8\). Thus the
claimed comparison family exists.

The full executable Python certificate, including the 38 reversal classes and all exact rational and integer checks, is declared in [certify.py](certify.py).
