# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=171/500\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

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

The rest of the proof uses (17) to construct the graph family.
We orient short paths on a finite cover and take powers of the directed
walk. The symmetric part controls the energy, while the distribution of
the reduced paths lowers the cost of specifying their endpoints.
The two estimates will contradict each other if the comparison family
is unavailable.

## 4. A smoothing estimate and a consequence of having no comparison family

We call graphs as in the claim, with one common bound, a comparison family. We show that in their absence some placements have small energy for walks with short descriptions. Throughout §§4–8 use \(L=\log_2 M\) with \(M\) the order of the supplied kernel or the number of wire sites, as appropriate. The constants are fixed before letting \(M\) tend to infinity. For probability laws write \(v\) for the mean squared distance to their barycenter. For lists on the same uniform vertex set put \(\|x-y\|_2^2=\mathbb E_i d(x_i,y_i)^2\).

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

## 5. Fixing the constants

Use \(c=171/500=0.342\) and \(\gamma=9499/10000\). We have
\((3c)^2\gamma<1\). Choose \(A,k\) large and \(\epsilon>0\) small,
then the chunk size \(t\) as in §1 and finally \(b\) a sufficiently
large multiple of \(t\), all fixed, keeping
\[
 \gamma\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}
 {(1-\epsilon)(1-2/\sqrt k)}\right]^2<1.
\]
For the first choices omit \(1+2^{kt}/(kb)\) and keep strict slack.
There is no need for a numerical bound on the threshold for \(t\).
Suppose the circuit hypothesis of the claim holds along an unbounded
sequence of actual lengths. For the resulting \(H\) the ratio
\(L/\log_2 m=\log_2 M/\log_2 m\) tends to one by the lower count of bank
leaves and the upper count (12). Thus (17)–(18) give, eventually,
\[
                        L E_H\ge\gamma v                         \tag{23}
\]
for every placement. Suppose for a contradiction that there is no
comparison family. We will apply (21) to a kernel on these \(M\) sites
specified before choosing the placement. All logarithms are binary.
The notation below is local to this argument. We normalize a nonconstant
placement by measuring distances in units of its root variance. All inequalities
used from (23) onward are homogeneous under that change of units, so the
proof requires prices only at the original scale. Root variance is the
distance of a list to the set of constant lists in the root mean square
metric and is therefore 1-Lipschitz.

We will choose a distribution on path lengths by repeatedly pairing short
paths with long ones. A sign rule then favors some paths over their reversals,
in a way that preserves the symmetric part. Taking a large dyadic power of
this directed walk retains the energy lower bound. Its endpoint can be
described by a string with fewer bits on average than that lower bound
would permit in (21).

## 6. Orienting a walk on six copies

Use symbols \(-1,0,1\) in cyclic order. Each original site gets six copies, one for each choice of a symbol and a bijection labeling the two slots by \(+1,-1\). A lifted move uses the original signed turn at its chosen slot and changes the symbol by that same cyclic turn. At the destination label the landing slot by the label of the departure slot, and the other by its opposite. Reversal restores everything. Every original labeled turn gives a bijection between the two sets of six copies. Write \(H'\) for the lifted walk.

The turns along a common slot group combine by addition modulo three, deleting a zero turn. This also holds for an original singleton. Reduce a path so that each turn after the first leaves by the other slot from its predecessor's landing. Reduction preserves endpoints. Each given path has a unique reduced form under these rules. Different
reduced forms may terminate at the same site. Disjoint reductions commute and overlapping ones have a common result by associativity in the same group, so uniqueness follows by induction on path length. It follows that segments may be reduced first and then concatenated and reduced again.

### Choosing the length distribution

Use the following calculation first on the original graph.

Let \(K_j\) be the walk of uniform reduced length \(j\), with \(K_0=I\), \(K_1=H\). A nonempty reduced path first uses a uniform slot, then independent uniform turn signs, always departing from the slot opposite the previous arrival. These are formal paths even on singleton slots. Reversal preserves the law. Incidences remain uniform at each turn because the two rotations and the interchange of opposite slots are permutations. In particular
\[
 E_{K_j}(x)\le j^2 E_H(x)
\]
by Cauchy on each path.

The products \(K_iK_j\) are symmetric. For \(m=\min(i,j)>0\) one has
\[
 K_iK_j=\tfrac12 K_{i+j}
       +\sum_{k=0}^{m-1}2^{-k-2}K_{i+j-2k-1}
       +2^{-m-1}K_{|i-j|}.
\]
Indeed with probability \(1/2\) the second path continues through the opposite slot. Otherwise each exposed pair either cancels or merges, with equal probabilities until one path is exhausted. A merger replaces two equal signs by their opposite. The surviving signs are independent and fair even after conditioning on the number of cancellations and the occurrence of a merger. The initial slot stays uniform because every choice concerning slot agreement was an independent fair coin at the join, and a complete deletion of the first path leaves the opposite of its original slot as the continuation slot if signs remain. These reductions only use rotation by turns modulo three at one slot group.

Write \(P(p)=\sum p_j K_j\) for a finite rational probability vector and \(g(j)=j-\frac32(1-2^{-j})\). Put \(G(p)=\sum_jp_j g(j)\). The corresponding convolution \(p*q\) from this product rule satisfies \(G(p*q)=G(p)+G(q)\). For instance, for a single \(H\) step the identity follows by substituting
\[
 K_j H=\tfrac12K_{j+1}+\tfrac14K_j+\tfrac14K_{j-1}
 \quad(j\ge1),\qquad K_0 H=H.
\]
The identity for all \(j\) follows by induction, solving the recurrence for \(K_{j+1}\) and applying it after \(K_i\). This is an identity of formal radial probabilities on the triangle tree, so possible coincidences in a finite graph do not affect the computation.

Suppose that \(L E_H(x)\ge\gamma v(x)\) for all placements along the circuit sequence. Begin with \(p=\delta_1\) and perform the following operation eight times. Use the successive cutoffs \(0,1,1,0,2,2,0,4\).

1. At a positive cutoff \(k\) put \(\delta=\sum_{j=1}^k p_j\). This lies strictly between zero and one half at the five indicated stages. Replace \(p\) temporarily by
\[
 \frac{p+(1-2\delta)\delta_0}{2-2\delta}.
\]
Here \(\delta_0\) denotes unit mass at zero. At cutoff zero just keep \(p\).
2. Form two probability vectors \(a,b\) by assigning the shorter half of the mass of \(p\) to \(a\) and the longer half to \(b\), doubling each half and splitting an atom when necessary. Thus \(a+b=2p\).
3. Set \(d=a*b\), discard its formal length-zero mass and renormalize to get \(p'\). Continue with \(p'\).

Each of the nine laws satisfies \(p_1>0\) and
\[
 L E_{P(p)}(x)\ge (4G(p)\gamma-o(1))v(x). \tag{24}
\]
The starting case is the hypothesis. For the induction, the temporary replacement preserves (24) since \(E_{P(p)}\) and \(G(p)\) scale by the same factor. With that replacement made when indicated, set \(U=P(p), A=P(a), B=P(b)\). For independent draws \(X,Y\) from the two rows of \(A,B\) at a given site, the variance inequality gives
\[
 \mathbb E d(X,Y)^2\ge v(X)+\mathbb E d(o_X,Y)^2
 \ge 2v\big((\mathrm{law}(X)+\mathrm{law}(Y))/2\big).
\]
The second inequality tests the mixture at the barycenter \(o_X\) of the first draw. Since \(A\) is symmetric, summing over the site gives
\[
 (1-d_0)E_{P(p')}(x)=E_{AB}(x)
 \ge 2q,\qquad q=\mathbb E_i v(U_i x).
\]
Normalize \(v(x)=1\) and consider only placements with \(L E_{P(p')}(x)\) bounded, since other placements cannot violate the fixed lower bound. As \(p'_1>0\), we have \(E_H(x)=O(1/L)\). The path bound gives \(E_U(x)=O(1/L)\). For the coordinatewise midpoint \(y\) between \(x\) and its list of \(U\)-row barycenters, the variance inequality gives \(\|y-x\|_2^2\le E_U(x)/4\), hence \(v(y)=1+o(1)\). Joint midpoint convexity with the second segment reversed gives \(E_U(y)\le q\) by symmetry. Applying (24) at \(y\) now gives \(L q\ge4G(p)\gamma-o(1)\). Finally \(G(p')=2G(p)/(1-d_0)\), proving (24).

The eight operations give a law supported on \(1,\ldots,18\), with
\[
 G(p)=\frac{118663455698977610755773595681511440384}
 {17010353237344295126752138107699922097}.
\]
For a short reproduction of this arithmetic, start the vector with entries zero and one. At each positive cutoff perform the displayed adjustment. Then set \(h=1/2\), scan entries in increasing order and take \(a_j=2\min(h,p_j)\), subtracting \(a_j/2\) from \(h\) each time. Set \(b_j=2p_j-a_j\) and apply the product rule to compute \(d\). The next entries are \(0,d_1/(1-d_0),d_2/(1-d_0),\ldots\) after dropping trailing zeros. All these calculations use rational arithmetic.

We now apply these same turn rules to the lift with this final law. Its numerical parameter will be denoted by \(G=G(p)\).

### Choosing the orientation

A reduced segment of positive length has symbols \(v_0,\ldots,v_r\) along its path. If the first departing slot has label \(a\), write
\[
                   x_i=(-1)^{i+1}a v_i,\qquad 0\le i\le r.
\]
Thus \(x_i\ne-x_{i-1}\), and for a fixed start and initial slot the two choices for each next letter correspond bijectively to the turns. Reversing the word changes the list to its negative reverse. Use the following symmetric lists of integer weights \((w_0,\ldots,w_r)\).
For lengths 1 through 9 use the lists on successive lines.
```
-1 -1
-2 -1 -2
0 1 1 0
1 1 1 1 1
2 4 3 3 4 2
1 2 2 3 2 2 1
2 6 7 9 9 7 6 2
1 4 5 6 7 6 5 4 1
1 3 4 5 6 6 5 4 3 1
```
For lengths 10 through 18 concatenate \((1,3,4,5,6)\), then \(r-9\) copies of 7, then \((6,5,4,3,1)\).

At a given length, choose a uniform reduced path with the two initial slots and all turns equally likely and independent.
Multiply the ordinary probability of the reduced segment by
\[
              \eta\left(\sum_i w_i x_i\right),\qquad
              \eta(z)=1+\operatorname{sgn}(z),\quad \operatorname{sgn}(0)=0,
                                                               \tag{25}
\]
and average over the chosen length law. Call this kernel \(A\). Exchanging the initial slot while keeping the same turns negates all letters. Hence mean multiplier is one at each length and each start. The transpose uses the opposite sign in the multiplier, by reversal. Thus \(A\) is doubly stochastic. Put \(B=(I+A)/2\), so
\[
                     (B+B^\top)/2=(I+P'(p))/2,
\]
where \(P'(p)\) denotes the lifted radial kernel. The diagonal of \(B\) is at least \(1/2\).

### Directed powers and the energy comparison

For dyadic \(t\ge1\) write \(Q_t=(B^t+(B^\top)^t)/2\).
For every placement \(y\) on the copies,
\[
         E_{Q_{2t}}(y)\ge2\mathbb E_i v((Q_t)_i y).             \tag{26}
\]
Indeed take independent samples \(X,Y\) from the placed rows of \(B^t,(B^\top)^t\) at the same site. If \(o_X\) is the first barycenter, then
\[
 \mathbb E d(X,Y)^2\ge v(X)+\mathbb E d(o_X,Y)^2
 \ge 2v\left(\tfrac12\operatorname{law}X+\tfrac12\operatorname{law}Y\right)
\]
by the variance inequality and testing the mixture at \(o_X\). Averaging gives (26) by matrix multiplication.

Let \(P_t\) project \(Q_t\) to the original sites, starting in a uniform copy and forgetting the final copy. This is symmetric stochastic. For every fixed dyadic \(t\),
\[
              L E_{P_t}\ge(2tG\gamma-o(1))v .                    \tag{27}
\]
To prove it, take an original list \(z\) of variance one and copy each entry across its six sites to get \(z'\). The projected energy equals that of the copied list. More generally we show the lower bound \(2tG\gamma-o(1)\) on \(L E_{Q_t}(y)\) whenever \(\|y-z'\|_2=o(1)\). We can assume this scaled energy is bounded, since any failure of the lower bound admits such a subsequence.

For \(t=1\), we have \(Q_1=(I+P'(p))/2\). Average the six entries of \(y\) in each fiber by taking their barycenter to get \(\widehat y\). Then \(\|\widehat y-z\|_2=o(1)\) and
\[
           E_{P(p)}(\widehat y)\le E_{P'(p)}(y)=2 E_{Q_1}(y).
\]
Indeed couple the two fibers by the bijection given by each labeled reduced path. Squared distance of barycenters is at most the coupled mean square. To verify this, add the two variance inequalities at the opposite centers. The sum of the crossed squared distances is at most the sum of the two own squared distances, the squared center distance and the paired squared distance, by the quadrilateral inequality. This last inequality follows by comparing the two ends of one diagonal to the midpoint of the other using squared segment convexity. Cancel the common terms to obtain the assertion. Apply (24) at \(\widehat y\), which has variance \(1+o(1)\). This proves the base case.

For the step from \(t\) to \(2t\), by (26) the average conditional variance of \(Q_t\) on \(y\) is \(O(1/L)\). The diagonal of \(Q_t\) is at least \(2^{-t}\), so (19) gives a midpoint list within \(o(1)\) of \(y\) whose \(Q_t\) energy is at most that conditional variance. Apply the induction hypothesis to it and use (26) again. This proves (27) without a comparison assumption for the lifted walk.

## 7. Describing the reduced endpoint

Read the letter list of a reduced path in reverse order as a stack \(y_0,\ldots,y_R\) with newest letter first, where \(R\) is the number of turns. Consecutive letters cannot be negatives of each other. Charge each window \((y_i,\ldots,y_{i+7})\) a cost for predicting its first letter given the last seven. List the 192 possible seven-letter contexts in lexicographic order. The following numerators, divided by 1024, give the probabilities of the smaller legal first letter, the complement giving the other probability.
```
76 141 108 206 105 164 233 264 89 155 118 221 201 289 288 304
109 145 126 203 118 173 245 265 125 216 271 293 231 288 299 302
87 140 108 204 99 163 246 265 77 144 110 221 206 276 278 284
101 183 137 249 314 330 339 339 245 304 347 346 360 357 358 360
29 62 37 106 35 71 134 157 36 66 48 116 82 164 161 180
37 74 47 117 41 86 142 161 66 129 208 214 193 225 239 238
74 115 83 167 100 146 229 249 298 313 321 323 330 328 327 329
208 264 273 312 340 339 337 340 353 349 346 349 346 349 348 351
318 342 320 361 327 348 369 381 335 353 334 371 387 413 420 420
405 431 434 444 449 448 446 448 452 451 449 450 448 451 450 451
373 388 383 417 404 414 443 442 453 454 453 454 452 455 453 454
454 459 459 458 456 459 457 458 458 457 458 459 456 459 457 459
```
For a probability \(u/1024\) use integer charge
\[
 c=10J+1-\operatorname{bitlength}(u^J),\qquad J=2^{16}.
\]
Here bitlength is the number of binary digits of a positive integer. Then \(c/J\ge-\log(u/1024)\). Write \(C(y)\) for the sum of all window charges, zero for a stack shorter than eight. We prove in §8 that after \(t\) steps of \(B\) from the empty word,
\[
                  \mathbb E C/J\le 3.3132 t+O(1),              \tag{28}
\]
with the constant independent of \(t\) and the original graph.

For \(P_t\) use a branch specifying which orientation of the power was taken, its final reduced length \(R\le 18t\), and the histogram of all eight-letter windows, including multiplicities. Keep precisely the branches of positive probability. The branch probabilities
do not depend on the original starting site. Indeed after a uniform initial lift the successive symbol choices and first slot labels determine all the reduced letters and the cancellations, as detailed below. The symbols, slot labels and (25) can all be sampled independently of the original graph. Reversing the trajectory permutes branches by reversing orientation and applying negative reversal to the windows. Every path has the same weight after this change, including the factor \(1/6\) for the initial lift. Thus paired branches have equal probabilities and their normalized kernels are transposes, hence doubly stochastic.

For a forward branch the histogram fixes \(C\). There are at most \(3\cdot2^6\,2^{C/J}\) possible stacks. Indeed allow any first seven letters in chronological order and then predict each next letter by the given probabilities. Each sequence counted has probability at least \(2^{-C/J}\) given its initial letters. The count also holds for shorter stacks at a specified length. At a fixed starting site, the initial lift and first slot, at most twelve choices, together with the stack determine the endpoint by recovering the signed turns from the symbol changes. Use the ceiling of this support bound including the factor twelve. For a backward branch use the forward charge of the paired branch, since negative reversal is a bijection on letter sequences. This bounds its row support by the same number. The branch entropy is \(O(\log(t+1))\) since there are a fixed number of histogram entries. Consequently (28) gives the mean cost in (21) bounded by
\[
                   a_t\le 3.3132t+O(\log(t+1)).
\]
All branch probabilities are rational. Choose a sufficiently large fixed dyadic \(t\) so that \(4a_t<2tG\gamma\), possible since \(4\cdot3.3132<2G\gamma\). Apply (21) at that fixed \(t\). This contradicts (27).

## 8. Integer check of the description cost

We give a bounded recursion for (28). A state \(y\) is the newest nine letters of the current stack. Let \(c(y)\) denote the above charge for its first eight letters. A push of a legal letter \(a\ne-y_0\) gives
\[
              p_a=(a,y_0,\ldots,y_7),
\]
at cost \(c(p_a)\). A pop gives \((y_1,\ldots,y_8,b)\) at cost \(-c(y)\), where \(b\ne-y_8\) is the next older letter. A merge gives
\[
              u=(y_1-y_0,y_1,\ldots,y_8)
\]
at cost \(c(u)-c(y)\). These costs telescope for the change of \(C\).

For clarity, if the incoming segment starts by the other slot, then \(x_0=y_0\) and all new letters push. If it starts by the landing slot, then \(x_0=-y_0\). Its next letter is either \(-y_1\), canceling a turn and keeping the incoming direction toward the stack, or \(y_1-y_0\), merging a turn and leaving all later turns to push. These are the two legal symbols since the three symbols sum to zero. They follow also by tracking the sign of the used slot in the definition of \(x_i\). Under the ordinary law each alternative is a fair choice. In the recursion the multiplier (25) is applied at the end.

Here is the entire finite calculation. For an integer terminal potential \(h(y)\), compute four integers \(U_+,V_+,U_-,V_-\) at a state \(y\), an integer partial score \(s\) and a list of remaining weights. The plus mode pushes. The minus mode may cancel. Each \(U\) counts the total terminal multipliers over the ordinary continuations, and \(V\) bounds the sum of those multipliers times the additional charge plus terminal potential. Empty lists use
\[
            U_+=U_-=\eta(s),\qquad V_+=V_-=\eta(s)h(y).
\]
For nonempty lists write \(w\) for the first weight. In the next formulas a prime uses the shorter list and the score \(s+wa\), with \(a\) the indicated new letter. For plus take
\[
 U_+=\sum_a U'_+(p_a),\qquad
 V_+=\sum_a\big(V'_+(p_a)+c(p_a)U'_+(p_a)\big)
\]
over the two legal pushes, using \(a\) as the indicated letter. For minus, use \(a=-y_1\) for the two possible states \(l_0,l_1\) after a pop, and \(a=y_1-y_0\) for the merge state \(u\). Put
\[
 \begin{split}
 U_- &= U'_-(l_0)+U'_+(u),\\
 V_- &= \max\{V'_-(l_0),V'_-(l_1)\}+V'_+(u)
                       +c(u)U'_+(u)-c(y)U_- .
 \end{split}
\]
The two \(U'_-\) values coincide since the remaining letter distribution depends only on the current letter and direction. More explicitly, either after a pop or after a merge, the possible subsequent incoming letters are the two legal extensions of the last incoming letter, for every choice of the older stack. Induction on the remaining length shows that the total multiplier depends only on the last incoming letter, score and weights. The maximum therefore bounds every possible unseen older letter, including in the term subtracting the pop charge. These formulas now follow by induction, since the immediate charge must be multiplied by the sum of the terminal multipliers. They apply at any initial length \(R\ge 18+9\), so the finite stack always has enough letters. Scores beyond \(\pm(1+\sum|w|)\) for the remaining list can be clipped to these endpoints, because the sign of the final score is then fixed.

Let \(q\) be the least common multiple of the denominators of the final probabilities \(p_r\) in §6. Write \(b_r=qp_r\). For each \(r=1,\ldots,18\) use the list \((w_1,\ldots,w_r)\) at initial scores \(w_0 y_0\) in plus mode and \(-w_0 y_0\) in minus mode. Put
\[
 T_h(y)=\sum_{r=1}^{18} b_r 2^{18-r}(V_++V_-)(y),\qquad
 D=q\cdot 2^{19}.
\]
Then \(T_h(y)/D\) bounds the expected change of \(C\) plus the new potential in one step of \(A\). The divisor counts the radial probabilities and at each length the two initial directions and \(2^r\) ordinary turn sequences.

Starting with \(h_0=0\), update componentwise by \(h_{j+1}=\lfloor T_{h_j}/D\rfloor\) twice. The minima and maxima in order are
```
183432 486641
613607 920754
```
The third evaluation gives
\[
 \left\lceil10^8 \max_y\frac{T_{h_2}(y)-D h_2(y)}{DJ}\right\rceil
 =662613623< 6.6264\cdot 10^8 .
\]
These integer loops use 768 states. For example, for each \(r\), start with the empty-list tables on scores \(-1,0,1\). For \(i=r,r-1,\ldots,1\), prepend \(w_i\) to the remaining list and tabulate the displayed formulas on scores of absolute value at most
\(\min\{\sum_{j<i}|w_j|,1+\sum_{j\ge i}|w_j|\}\).
The first bound limits the possible prefix scores. The second is the sign clipping rule. Lookups outside a table are clipped to its nearest endpoint.

Finally the expected total number of steps of \(B\) beginning with \(R<27\) is bounded independently of the duration. In a step of \(A\) the conditional mean incoming length is at least \(G>5\). The probability of at least \(j\ge1\) cancellations is at most \(2^{-j}\), since the ordinary probability is at most \(2^{-j-1}\) including slot agreement, and (25) is at most two. Each cancellation costs two turns and a merge at most one. The conditional mean increase of \(R\) in \(A\) is therefore at least two. In \(B\) it is at least one, with absolute change at most 18. For small fixed \(u>0\), Taylor's inequality gives conditional expectation of \(\exp(-u\Delta R)\) at most \(1-u/2\). Thus the probability of length below 27 after \(j\) steps is at most \(e^{27u}(1-u/2)^j\). Extend the potential by zero on too short stacks. The change of charge plus potential on exceptional steps is bounded by a fixed constant. On the other steps of \(B\), holding contributes zero change, so the expected change of charge plus potential is at most \(6.6264J/2\) by the third evaluation. Sum and telescope. This proves (28) and completes the claim.

### Reproducing the finite arithmetic

The following standalone Python code evaluates the integer recurrences above.

```python
from fractions import Fraction as F
from math import lcm
N=18
D=8
M=7
SCALE=2**16
CODE=[76, 141, 108, 206, 105, 164, 233, 264, 89, 155, 118, 221, 201, 289, 288, 304, 109, 145, 126, 203, 118, 173, 245, 265, 125, 216, 271, 293, 231, 288, 299, 302, 87, 140, 108, 204, 99, 163, 246, 265, 77, 144, 110, 221, 206, 276, 278, 284, 101, 183, 137, 249, 314, 330, 339, 339, 245, 304, 347, 346, 360, 357, 358, 360, 29, 62, 37, 106, 35, 71, 134, 157, 36, 66, 48, 116, 82, 164, 161, 180, 37, 74, 47, 117, 41, 86, 142, 161, 66, 129, 208, 214, 193, 225, 239, 238, 74, 115, 83, 167, 100, 146, 229, 249, 298, 313, 321, 323, 330, 328, 327, 329, 208, 264, 273, 312, 340, 339, 337, 340, 353, 349, 346, 349, 346, 349, 348, 351, 318, 342, 320, 361, 327, 348, 369, 381, 335, 353, 334, 371, 387, 413, 420, 420, 405, 431, 434, 444, 449, 448, 446, 448, 452, 451, 449, 450, 448, 451, 450, 451, 373, 388, 383, 417, 404, 414, 443, 442, 453, 454, 453, 454, 452, 455, 453, 454, 454, 459, 459, 458, 456, 459, 457, 458, 458, 457, 458, 459, 456, 459, 457, 459]
WEIGHTS=[[], [-1, -1], [-2, -1, -2], [0, 1, 1, 0], [1, 1, 1, 1, 1], [2, 4, 3, 3, 4, 2], [1, 2, 2, 3, 2, 2, 1], [2, 6, 7, 9, 9, 7, 6, 2], [1, 4, 5, 6, 7, 6, 5, 4, 1], [1, 3, 4, 5, 6, 6, 5, 4, 3, 1]]
for r in range(10,19):
    WEIGHTS.append([1,3,4,5,6]+[7]*(r-9)+[6,5,4,3,1])
G=F(118663455698977610755773595681511440384, 17010353237344295126752138107699922097)


def multiply(p, q):
    s = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            m = min(i, j)
            if not m:
                s[i+j] += a*b
                continue
            s[i+j] += a*b/2
            for k in range(m):
                s[i+j-2*k-1] += a*b/2**(k+2)
            s[abs(i-j)] += a*b/2**(m+1)
    while not s[-1]:
        s.pop()
    return s


def costs(p):
    return sum(q*(i-F(3, 2)+F(3, 2**(i+1))) for i, q in enumerate(p))


def radial():
    p = [F(0), F(1)]
    for k in (0,1,1,0,2,2,0,4):
        if k:
            delta = sum(p[:k+1])
            assert 0 < delta < F(1, 2)
            p = [(1-2*delta)/(2-2*delta)] + [x/(2-2*delta) for x in p[1:]]
            assert sum(p) == 1
        h = F(1, 2)
        a = []
        for v in p:
            u = min(h, v)
            a.append(2*u)
            h -= u
        b = [2*v-u for v,u in zip(p,a)]
        assert h == 0 and sum(a)==sum(b)==1 and min(a+b)>=0
        d = multiply(a,b)
        assert sum(d)==1 and costs(d)==2*costs(p)
        p = [F(0)] + [x/(1-d[0]) for x in d[1:]]
        assert sum(p)==1 and p[1]>0
    assert costs(p)==G and len(p)==N+1
    for i in range(N+1):
        for j in range(N+1):
            a,b=[F(0)]*i+[F(1)],[F(0)]*j+[F(1)]
            d = multiply(a,b)
            assert d==multiply(b,a) and sum(d)==1 and min(d)>=0
            assert costs(d)==costs(a)+costs(b)


    q=lcm(*(v.denominator for v in p))
    return [int(v*q) for v in p]


P=radial()


def states(d):
    if d==0:
        return [(-1,),(0,),(1,)]
    return [word+(x,) for word in states(d-1) for x in (-1,0,1) if x!=-word[-1]]


def choices(x):
    return [y for y in (-1,0,1) if y!=-x]


def setup(d=D,m=M,table=CODE,scale=SCALE):
    words=states(d)
    index={w:i for i,w in enumerate(words)}
    code=dict(zip(states(m-1),table,strict=True))
    assert all(0<q<1024 for q in table)
    costs={q:10*scale+1-(q**scale).bit_length() for x in table for q in (x,1024-x)}
    cost=[]
    for w in words:
        q=code[w[1:m+1]]
        if w[0]==choices(w[1])[1]:
            q=1024-q
        cost.append(costs[q])
    moves=[]
    for y in words:
        pp,qq=(index[(t,)+y[:-1]] for t in choices(y[0]))
        p0,p1=(index[y[1:]+(t,)] for t in choices(y[-1]))
        merge=index[(y[1]-y[0],)+y[1:]]
        moves.append((pp,qq,p0,p1,merge,y[0],y[1]))
    return cost,moves


def operator(h,cost,moves,n=N):
    # Each table b[y] is a quadruple of score-indexed lists U+,V+,U-,V-.
    # U sums weights. V sums scaled costs including the terminal potential.
    # Score clipping at one beyond the sum of remaining absolute weights.
    def update(b,a,limit):
        width=len(b[0][0])
        # Restrict the score to the smaller of the reachable and clipped ranges.
        size=2*limit+1
        def shift(x,y):
            j=width//2-limit+a*y
            if j<0:
                return ([x[0]]*(-j)+x+[x[-1]]*max(0,j+size-width))[:size]
            if j>=width:
                return [x[-1]]*size
            return x[j:j+size]+[x[-1]]*max(0,j+size-width)
        out=[]
        for i,(j,k,l,t,z,x0,x1) in enumerate(moves):
            p0=shift(b[j][0],moves[j][5])
            p1=shift(b[k][0],moves[k][5])
            q0=shift(b[j][1],moves[j][5])
            q1=shift(b[k][1],moves[k][5])
            ml=shift(b[l][2],-x1)
            my=shift(b[z][0],x1-x0)
            ql=shift(b[l][3],-x1)
            qt=shift(b[t][3],-x1)
            qy=shift(b[z][1],x1-x0)
            assert b[l][2]==b[t][2]
            a0,a1,am,ar=cost[j],cost[k],cost[z],cost[i]
            u=[v+w for v,w in zip(p0,p1)]
            v=[x+y+a0*l0+a1*l1 for x,y,l0,l1 in zip(q0,q1,p0,p1)]
            um=[x+y for x,y in zip(ml,my)]
            vm=[(x if x>y else y)+a2+am*b2-ar*u2
                for x,y,a2,b2,u2 in zip(ql,qt,qy,my,um)]
            assert len(um)==size
            out.append((u,v,um,vm))
        return out

    hist=P
    total=[v*hist[0]*(1<<(n+1)) for v in h]
    def plus(r,b):
        for i,(u,v,um,vm) in enumerate(b):
            j=len(u)//2
            k=max(0,min(2*j,j+WEIGHTS[r][0]*moves[i][5]))
            assert u[k]+um[2*j-k]==2**(r+1)
            total[i]+=hist[r]*(v[k]+vm[2*j-k])*(1<<(n-r))
    initial=[([0,1,2],[0,v,2*v],[0,1,2],[0,v,2*v]) for v in h]
    for r in range(1,n+1):
        w=WEIGHTS[r]
        assert w==w[::-1] and len(w)==r+1
        b=initial
        for i in range(r,0,-1):
            limit=min(sum(map(abs,w[:i])),1+sum(map(abs,w[i:])))
            b=update(b,w[i],limit)
        plus(r,b)
    return total


def certificate(d=D,m=M,table=CODE,scale=SCALE,n=N,rounds=3):
    cost,moves=setup(d,m,table,scale)
    h=[0]*len(cost)
    denom=sum(P)<<(n+1)
    for step in range(rounds):
        g=operator(h,cost,moves,n)
        bound=max(a-b*denom for a,b in zip(g,h))
        h=[a//denom for a in g]
        print(step+1,'min, max potential',min(h),max(h),'numerator',bound,
              'scaled bound',-(-bound*10**8//(denom*scale)),flush=True)
    ratio=F(bound,denom*scale)/G
    print('Exact normalized ratio',ratio,'millionths ceiling',-((-ratio*10**6)//1),flush=True)
    return ratio


def check_finite():
    ratio=certificate()
    rho=F(9499,10000)
    c=F(171,500)
    assert -(-ratio*G*10**8//1)==662613623
    assert ratio*G<F(66264,10000)<rho*G
    assert ratio<rho<1/(3*c)**2
    print('Exact directed-tilt certificate for c=0.342 passed.')


if __name__=='__main__':
    check_finite()
```
