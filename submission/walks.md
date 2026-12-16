# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=\frac{3413}{10000}\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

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

The remainder of the proof turns (17) into the graph family. We lift \(H\) to a finite cover built from two copies of a symmetric 32-leaf trivalent tree, replace interior sites by their Schur-complement Laplacian on the 32 terminals, and add an upper-triangular skew-symmetric orientation across eight 4-leaf blocks. The lifted non-reversible terminal walk has covering-tree endpoint entropy governed by an explicit closed-form resolvent, contradicting (17) if no comparison family exists.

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

### A bound in terms of row entropy

Consider rational symmetric stochastic kernels \(P\) of orders \(M\to\infty\), with a common fixed denominator. Suppose each row has entropy at most \(a>0\) in bits, independent of order. In the absence of a comparison family we can choose placements in the test spaces satisfying
\[
                      L E_P(x)\le (4a+o(1))v(x),\qquad v(x)>0.    \tag{21}
\]
If the spaces had no distinct points a comparison family would be immediate using cycles padded with holds.

To prove (21), a failure on an unbounded subsequence would give \(v\le A L E_P\) on all placements there, with a fixed \(4Aa<1\). Use one sufficiently large member to construct a comparison family. The kernel at each stage except the singleton start will have the form
\[
                         U=(1-\xi)P_{\rm copies}+\xi J .
\]
The vertices are partitioned into copies of the \(M\) sites of \(P\), and \(J\) is an involution on all sites allowing fixed points. On the initial singleton use the identity. Revealing the choice of step bounds every row entropy by \(a_\xi=(1-\xi)a+H_2(\xi)\), where \(H_2\) is binary entropy. Indeed the entropy of a function of a finite outcome is at most that of the outcome by grouping probabilities. By continuity choose rational \(0<\xi<1\) small, \(p>0\) and small \(\zeta,\theta>0\), with \(\theta<1\), so that
\[
                 \frac{4A}{1-\xi}<p(1-\theta)^2,\qquad
                          p(a_\xi+\zeta)<1.                       \tag{22}
\]

Suppose the old \(U\) has comparison \(\gamma\). Form \(U_*\) above with \(s=\lfloor pL\rfloor\). For every length \(j\le s\) retain paths of total cost at most \(s(a_\xi+\zeta)\), using step cost \(Z=-\log_2 U_{ij'}\) for a positive transition \(i\to j'\). This is symmetric. Its conditional mean from any start is at most \(a_\xi\), and it is uniformly bounded by a fixed constant by the denominator assumption. Thus for some small fixed \(\lambda>0\) the conditional moment of \(e^{\lambda Z}\) is at most \(e^{\lambda(a_\xi+\zeta/2)}\), by Taylor's inequality with a uniform second derivative bound. Iterating bounds the probability that the cutoff is exceeded by \(e^{-c_1s}\) for fixed \(c_1>0\). The same holds for large \(s\), decreasing \(c_1\) if needed, even conditional on a prescribed directed step at a prescribed time in a stationary path. Indeed the preceding steps in reverse order and the following steps are independent walks from the two ends using \(U\), and the fixed step adds only bounded cost. Each retained path from a site has probability at least \(2^{-s(a_\xi+\zeta)}\). The union over lengths has at most \((s+1)2^{s(a_\xi+\zeta)}\) destinations per row.

By Cauchy on paths, conditioning each squared step as above, the discarded contribution to \(E_{U_*}\) is at most \(w E_U\), where \(w=s^2e^{-c_1s}\). Transfer the discarded mass to the diagonals, giving \(U_*'\). Then \((U_*'+wU)/(1+w)\) has energy at least \(E_{U_*}/(1+w)\). Its row support including the diagonal is at most \(\theta M\) for large \(M\) by (22) and the fixed support bound on \(U\). Multiply by \((1-\theta)M\), round each entry up and fill the diagonal to row sum \(M\). This is symmetric. Divide by \(M\) to obtain \(U'\) with comparison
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

Use \(c=\frac{3413}{10000}\) and \(\gamma_{\rm ub}=\frac{85.84215}{90}=\frac{572281}{600000}\). In §8 we verify by exact integer arithmetic that
\[
 (3c)^2\gamma_{\rm ub}
  =\left(\frac{10239}{10000}\right)^2\frac{8584215}{9000000}
  =\frac{899944386645015}{900000000000000}<1.
\]
Fix a rational \(\gamma>\gamma_{\rm ub}\) with \((3c)^2\gamma<1\). Choose \(A,k\) large and \(\epsilon>0\) small, then \(t\) as in §1 and \(b\) a sufficiently large multiple of \(t\), all fixed, keeping
\[
 \gamma\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}{(1-\epsilon)(1-2/\sqrt k)}\right]^2<1
\]
(omitting \(1+2^{kt}/(kb)\) in the initial choices with strict slack). Suppose the circuit hypothesis holds along an unbounded sequence of lengths. Since \(L/\log_2 m=\log_2 M/\log_2 m\to1\) by bank leaves and (12), equations (17)–(18) give eventually
\[
 L E_H(x)\ge\gamma v(x)                                        \tag{23}
\]
for every placement \(x\) in every test space. Assuming for a contradiction that there is no comparison family, §§6–8 prove \(\gamma\le\gamma_{\rm ub}\). All logarithms are binary except natural logarithms \(\ln\).

## 6. Barycenter contraction, directed averaging, and the lifted cover

### Quadrilateral bound and barycenter contraction

For any four points \(p,q,r,s\) in a test space,
\[
 d(p,r)^2+d(q,s)^2-d(p,s)^2-d(q,r)^2\le 2\,d(p,q)\,d(r,s).     \tag{24}
\]
Indeed, setting \(o=[p,r]_{1/2}\), adding geometry.md (8) for \((q;p,r)\) and \((s;p,r)\), and using \(2(d(q,o)^2+d(s,o)^2)\ge d(q,s)^2\) gives \(d(p,r)^2+d(q,s)^2-d(p,s)^2-d(q,r)^2\le d(p,q)^2+d(r,s)^2\). Put \(a=d(p,q)\), \(b=d(r,s)\), \(p_i=[p,q]_{i/n_1}\) (\(0\le i\le n_1\)), and \(r_j=[s,r]_{j/n_2}\) (\(0\le j\le n_2\)). By constant segment speed (geometry.md §2), applying the base bound to \((p_i,p_{i+1},r_{j+1},r_j)\) and summing over \(0\le i<n_1\), \(0\le j<n_2\) telescopes to
\[
 d(p,r)^2+d(q,s)^2-d(p,s)^2-d(q,r)^2\le\frac{n_2}{n_1}a^2+\frac{n_1}{n_2}b^2.
\]
If \(a=0\) or \(b=0\) the left side vanishes; else letting rational \(n_2/n_1\to b/a\) proves (24).

For any finitely supported coupled pair \((X,Y)\) with barycenters \(\bar X,\bar Y\),
\[
 d(\bar X,\bar Y)\le\mathbb E\,d(X,Y),\qquad
 d(\bar X,\bar Y)^2\le\mathbb E\,d(X,Y)^2.                     \tag{25}
\]
Proof: add the variance inequality of §3 for \(X\) at \(\bar Y\) and \(Y\) at \(\bar X\), and apply (24) to \((\bar X,\bar Y,Y,X)\) to get \(2d(\bar X,\bar Y)^2\le 2d(\bar X,\bar Y)\mathbb E\,d(X,Y)\); Cauchy–Schwarz gives the square. Also \(|\sqrt{v(x)}-\sqrt{v(y)}|\le\|x-y\|_2\) on a common uniform index set by testing each law at the other's barycenter and applying the \(L^2\) triangle inequality.

### Non-dyadic directed time-averaging

Let \(U\) be any doubly stochastic matrix on a finite set \(\Omega\) (not necessarily symmetric), and \(f^0:\Omega\to Y\). Put \(f_i^{j+1}=\operatorname{bar}_{k\sim U_i}f_k^j\), \(q_j=\mathbb E_{i,k\sim U_i}d(f_i^{j+1},f_k^j)^2\) (uniform \(i\)), and for integer \(T\ge1\) set \(z_i=\operatorname{bar}\{f_i^0,\ldots,f_i^{T-1}\}\) (uniform weights). Writing \(E_Q(f)=\mathbb E_{i,k\sim Q_i}d(f_i,f_k)^2\) (note \(E_{Q^\top}=E_Q\)), we have
\[
 E_{U^T}(f^0)\ge\frac{T}{1+1/T}E_U(z),\qquad
 \|z-f^0\|_2\le T\sqrt{E_U(f^0)},\qquad
 E_U(z)\le(T+1)E_U(f^0).                                       \tag{26}
\]
For a stationary \(U\)-chain \((X_0,\ldots,X_T)\), each \(X_r\) is uniform by double stochasticity. Conditioning on \((X_0,\ldots,X_{r-1})\) and applying the variance inequality of §3 to \(f^{T-r}_{X_r}\) tested at \(f^0_{X_0}\) gives \(\mathbb E d(f^0_{X_0},f^{T-r}_{X_r})^2\ge\mathbb E d(f^0_{X_0},f^{T-r+1}_{X_{r-1}})^2+q_{T-r}\). Summing \(r=T,\ldots,1\) gives \(E_{U^T}(f^0)\ge\|f^T-f^0\|_2^2+\sum_{j<T}q_j\). Put \(z'_i=\operatorname{bar}\{f_i^1,\ldots,f_i^T\}\). Coupling common times identically and \(0\) with \(T\) in (25) gives \(d(z_i,z'_i)\le T^{-1}d(f_i^0,f_i^T)\). Coupling time \(j+1\) in \(z'_i\) with \(j\) in \(z_k\) in (25) and applying Cauchy gives \(d(z'_i,z_k)\le(T^{-1}\sum_{j<T}d(f_i^{j+1},f_k^j)^2)^{1/2}\). Triangle and Minkowski inequalities give \(\sqrt{E_U(z)}\le T^{-1}\|f^T-f^0\|_2+(T^{-1}\sum_{j<T}q_j)^{1/2}\); squaring via Cauchy \((A/T+B/\sqrt T)^2\le T^{-1}(1+1/T)(A^2+B^2)\) proves the first bound of (26). Next, testing \(f_i^1\) at \(f_i^0\) gives \(\|f^1-f^0\|_2\le\sqrt{E_U(f^0)}\), and (25) with double stochasticity gives \(\|f^{j+1}-f^j\|_2\le\|f^j-f^{j-1}\|_2\le\sqrt{E_U(f^0)}\), so \(\|f^j-f^0\|_2\le j\sqrt{E_U(f^0)}\) and \(\|z-f^0\|_2^2\le T^{-1}\sum_{j<T}j^2 E_U(f^0)\le T^2 E_U(f^0)\). Finally, \(d(f^0_{X_0},f^0_{X_T})^2\le T\sum_{j<T}d(f^0_{X_j},f^0_{X_{j+1}})^2\) gives \(E_{U^T}(f^0)\le T^2 E_U(f^0)\), yielding the third bound.

### Unit-triangle tree cells and Schur restoration

Let \(\mathcal T\) be a tree of \(m_0-2\) trivalent vertices (\(m_0\ge3\)), having \(m_0\) terminal half-edges and \(m_0-3\) interior edges. Put one site on each edge (\(2m_0-3\) sites: \(m_0\) terminals with one slot in \(\mathcal T\) and one outer slot; \(m_0-3\) interiors with both slots in \(\mathcal T\)), and give every triangle side unit conductance \(1\). For distinct terminals \(i\ne j\), let \(l(i,j)\) count the trivalent vertices on the path between them, and set \(Q_{ij}=2^{-l(i,j)}\) (\(Q_{ii}=0\)). Then \(Q\) is symmetric stochastic with positive off-diagonals and \(m_0\ge3\), so \(I+Q\) is invertible (any \(Qx=-x\) forces all \(x_j=-x_i\) at a maximal-modulus \(i\), impossible since two other indices are adjacent). Put \(K=(I+Q)^{-1}(I-Q)\). We claim every terminal placement \(z\) in a test space extends to a placement \(y\) on all \(2m_0-3\) sites of \(\mathcal T\) obeying
\[
 \sum_{\text{unordered sides }\{u,v\}\in\mathcal T} d(y_u,y_v)^2
   \le \sum_{0\le i<j<m_0}(-K_{ij})\,d(z_i,z_j)^2.               \tag{27}
\]
For scalar boundary values \(b\in\mathbb R^{m_0}\) extended harmonically to interiors, the net current into a unit triangle at site \(a\) is \(I_a=2b_a-b_{a'}-b_{a''}\), obeying \(b_a-I_a=\tfrac12((b_{a'}+I_{a'})+(b_{a''}+I_{a''}))\). Opposite currents at shared interior sites propagate \(b_u+I_u^{(1)}=b_u-I_u^{(2)}\) without backtracking, so \(b-I=Q(b+I)\) and \(I=Kb\). On the other hand, deleting one interior site \(o\) of total incident weight \(W_o=\sum_{u\sim o}w_{ou}>0\) adds conductance \(w_{ou}w_{ov}/W_o\) to each unordered neighbor pair \(\{u,v\}\) while preserving \(I=Kb\) (eliminating \(b_o=W_o^{-1}\sum_{u\sim o}w_{ou}b_u\)). Reversing one deletion in any test space, restore \(y_o\) as the weighted barycenter of \(\mu_o(y_u)=w_{ou}/W_o\). Averaging the variance inequality of §3 at \(y_v\) over \(v\sim\mu_o\) gives \(\mathbb E_{u,v\sim\mu_o}d(y_v,y_u)^2\ge2\,\mathbb E_{u\sim\mu_o}d(y_o,y_u)^2\); multiplying by \(W_o/2\) gives \(\sum_{u\sim o}w_{ou}d(y_o,y_u)^2\le\sum_{\{u,v\}}w_{ou}w_{ov}W_o^{-1}d(y_u,y_v)^2\). Deleting all \(m_0-3\) interiors yields the unique effective Laplacian \(K=(I+Q)^{-1}(I-Q)\) (\(-K_{ij}>0\) for \(i\ne j\)); restoring in reverse order proves (27).

### Two-cell template, fiber-product lift, and row-entropy transfer

Glue two copies \(A,B\) of \(\mathcal T\) at equally labeled terminals \(i\in\{0,\ldots,m_0-1\}\) along their outer slots, keeping the two slots per terminal distinct (one in \(A\), one in \(B\)). This template \(\mathcal M\) has \(3m_0-6\) sites, \(2m_0-4\) triangles, and two slots per site partitioned into oriented triples. Put \(W=(3m_0-6)/m_0\).

Given the edge-site graph of order \(M\) from §2, form the lifted graph \(\widetilde G\) of all triples \((u,\sigma,\pi)\) with \(u\) an original site, \(\sigma\) a template site, and \(\pi\) one of the \(2\) bijections between their two slots (\(N_{\rm all}=2(3m_0-6)M\) sites, \(N_{\rm term}=2m_0 M\) lifted terminals). A signed turn \(\pm1\) at a slot rotates \(\sigma\)'s slot by \(\pm1\) around its template triangle and simultaneously rotates \(u\)'s matched slot by \(\pm1\) around its cyclic triple (staying put if \(u\)'s slot is a leaf singleton), setting \(\pi'\) to match the landing slots. Opposite signs invert turns; three equal turns restore \((u,\sigma,\pi)\) even at singletons; every lifted triangle is a genuine 3-cycle by projection to \(\mathcal M\); both projections biject fibers on every labeled turn. Propagating from any lift of a fixed root edge of \(A\) (or \(B\)) along the unique tree paths of \(\mathcal T\) avoids collisions (reverse paths are unique), partitioning the lifted triangles into \(2M\) disjoint copies of \(A\) and \(2M\) of \(B\), with every lifted terminal in exactly one lifted \(A\)-cell and one lifted \(B\)-cell.

Fix a rational skew-symmetric \(m_0\times m_0\) matrix \(S\) with \(K+S\) nonpositive off the diagonal. Write \(K+S=\operatorname{diag}(d_i)-a\) (\(a_{ii}=0,a_{ij}\ge0\)) and \(\delta=S{\bf1}\), so \(\sum_j a_{ij}=d_i-\delta_i\), \(\sum_j a_{ji}=d_i+\delta_i\), and \(a_{ij}+a_{ji}=-2K_{ij}\) (\(i\ne j\)). Fix rational \(\Lambda\ge2\max_i d_i\). Define the lifted terminal walk \(U\) on the \(N_{\rm term}\) lifted terminals: from index \(i\), step to terminal \(j\ne i\) in its \(A\)-cell with probability \(a_{ij}/\Lambda\), in its \(B\)-cell with probability \(a_{ji}/\Lambda\), and hold with probability \(1-2d_i/\Lambda\ge0\). Incoming and outgoing non-hold sums both equal \(2d_i/\Lambda\), so \(U\) is doubly stochastic.

For any terminal placement \(z\), restore every lifted cell independently via (27) to \(y\) on \(\widetilde G\), and set \(\tilde z_u=\operatorname{bar}\{y_w:w\text{ above }u\}\). Then
\[
 E_H(\tilde z)\le E_{\text{lifted }H}(y)\le\frac{\Lambda}{4W}\,E_U(z). \tag{28}
\]
Indeed, (25) and fiber bijections give the first bound. On \(\widetilde G\), each unordered triangle side gives two directed turns of probability \(1/4\), so \(E_{\text{lifted }H}(y)=(2N_{\rm all})^{-1}\sum_{\mathcal C}\sum_{\{u,v\}\in\mathcal C}d(y_u,y_v)^2\), while \(a_{ij}+a_{ji}=-2K_{ij}\) gives \(E_U(z)=2(\Lambda N_{\rm term})^{-1}\sum_{\mathcal C}\sum_{i<j}(-K_{ij})d(z_{\mathcal C,i},z_{\mathcal C,j})^2\); applying (27) and \(N_{\rm all}/N_{\rm term}=W\) proves (28).

For fixed integer \(T\ge1\), let \(\widetilde U^T\) on the \(M\) original sites start uniformly on the \(2m_0\) lifted terminals above \(u\), run \(T\) steps of \(U\), and project to the final original site. Put
\[
 P=\frac12 H+\frac14\widetilde U^T+\frac14(\widetilde U^T)^\top.       \tag{29}
\]
Then \(P\) is rational symmetric stochastic with a common fixed denominator independent of \(M\) (dividing \(8m_0 q_U^T\) where \(q_U\) is the common denominator of \(U\)). Lift the terminal-index walk to the infinite covering tree of alternating \(A\)- and \(B\)-cells (unfolding the 2-vertex, \(m_0\)-parallel-edge graph, one site per edge), fix one lift \(x_i\) per index \(i\), and let \(H_T\) be the mean binary entropy (over uniform \(i\)) of the time-\(T\) covering-tree endpoint from \(x_i\). Every row of \(P\) satisfies
\[
 H\big(P(u,\cdot)\big)\le 3+\frac12\log_2 m_0+\frac12 H_T .             \tag{30}
\]
Indeed, reversing unique tree paths in each cell shows \(U^\top\) simply swaps \(A\)- and \(B\)-cell rates, an isomorphism of the covering tree preserving \(i\) and \(H_T\). To sample \(Y\sim P(u,\cdot)\), draw tag \(\tau\in\{H,\mathrm{fwd},\mathrm{rev}\}\) with weights \((1/2,1/4,1/4)\) (entropy \(3/2\)). Given \(H\), support is at most \(4\) (entropy \(\le2\)). Given \(\mathrm{fwd}\) (or \(\mathrm{rev}\)), draw uniform \(I\in\{0,\ldots,m_0-1\}\) (\(\log_2 m_0\) bits), slot bijection \(\Pi\in\{0,1\}\) (\(1\) bit), and the time-\(T\) covering-tree endpoint \(W^*\) from \(x_I\) for \(U\) (or \(U^\top\), conditional entropy \(H_T\)). Deleting holds and merging consecutive same-cell turns (\(i\to j\to k\) into \(i\to k\), cancelling \(i=k\)) reduces the \(T\)-step sequence to the unique path from \(x_I\) to \(W^*\) without changing the lifted endpoint on \(\widetilde G\). Since each reduced turn acts deterministically on lifted terminals, \(Y\) is a deterministic function of \((u,I,\Pi,W^*)\). Data processing and the chain rule give \(H(Y)\le\frac32+\frac12\cdot2+\frac12(\log_2 m_0+1+H_T)\), proving (30).

Apply (21) to \(P\) along \(M\to\infty\) at fixed \(T\) to obtain placements \(x\) with \(v(x)>0\) and \(L E_P(x)\le (2H_T+12+2\log_2 m_0+o_M(1))v(x)\); rescaling distance units by \(1/\sqrt{v(x)}\) (all inequalities (23)–(28) are homogeneous in distance) puts \(v(x)=1\) and \(E_H(x)=O_T(1/L)\). Let \(f^0,f^{\rm all}\) be the copies of \(x\) on lifted terminals and all lifted sites. Pairs in one cell lie within \(m_0-2\) triangle sides, so \(E_U(f^0)=O_{m_0,T}(1/L)\); also \(E_{\widetilde U^T}(x)=E_{(\widetilde U^T)^\top}(x)=E_{U^T}(f^0)\) by double stochasticity. Apply (26) to \(U,f^0,T\) to get \(z\) with \(\|z-f^0\|_2=O_{m_0,T}(1/\sqrt L)\) and \(E_U(z)=O_{m_0,T}(1/L)\), restore to \(y\), and average fibers to \(\tilde z\). Comparing each site \(w\) in a cell \(\mathcal C\) to a reference terminal \(v_{\mathcal C}\) along at most \(m_0-2\) sides gives \(d(y_w,f^{\rm all}_w)^2\le 3d(y_w,y_{v_{\mathcal C}})^2+3d(z_{v_{\mathcal C}},f^0_{v_{\mathcal C}})^2+3d(f^{\rm all}_{v_{\mathcal C}},f^{\rm all}_w)^2\). Summing over cells and sites (using (28) for \(y\)) gives \(\|y-f^{\rm all}\|_2^2=O_{m_0,T}(1/L)\), so \(\|\tilde z-x\|_2=o_M(1)\) by (25) and \(v(\tilde z)=1+o_M(1)\). Combining (29), (26), (28), and (23) at \(\tilde z\) gives
\[
 L E_P(x)\ge\frac12 L E_{U^T}(f^0)\ge\frac{2W}{\Lambda}\frac{T}{1+1/T}L E_H(\tilde z)
         \ge\frac{2W}{\Lambda}\frac{T}{1+1/T}\gamma(1+o_M(1)).
\]
Comparing with the upper bound from (21) and sending \(M\to\infty\) at fixed \(T\) yields
\[
 \frac{2W}{\Lambda}\frac{T}{1+1/T}\gamma\le 2H_T+12+2\log_2 m_0 .       \tag{31}
\]

## 7. Covering-tree resolvent entropy bound

Keep \(K,S,a,d,\delta,\Lambda\) from §6 with \(m_0\ge3\), \(\Lambda\ge2\max_i d_i\). Suppose a real vector \(\mu\) with \(\mu_i>|\delta_i|\) for all \(i\) satisfies
\[
 R=\big(K+S+\operatorname{diag}(\mu_i)\big)^{-1},\qquad 2\mu_i R_{ii}=1 \quad (0\le i<m_0). \tag{32}
\]
Both \(K+S+\operatorname{diag}(\mu_i)\) and its transpose are strictly row diagonally dominant (\(d_i+\mu_i>d_i\pm\delta_i\ge0\)), so \(R\) exists and is entrywise nonnegative by the convergent Neumann series. The diagonal equation \((d_i+\mu_i)R_{ii}=1+\sum_{j\ne i}a_{ij}R_{ji}\ge1=2\mu_i R_{ii}\) gives \(d_i\ge\mu_i>|\delta_i|\), so both outgoing rates \(d_i\pm\delta_i\) are strictly positive.

For cell \(A\) set \(F^A_{ij}=2\mu_j R_{ij}\), \(r^A_i=\frac{\mu_i+\delta_i}{2\mu_i}\), \(\Pi^A_{ij}=R_{ij}(\mu_j+\delta_j)=F^A_{ij}r^A_j\), \(q^A_i=\frac{(\mu_i-\delta_i)^2}{2\mu_i}\), and \(\Phi^A_{ij}=\frac{2\mu_i R_{ij}(\mu_j+\delta_j)}{\mu_i-\delta_i}\) (\(i\ne j\); \(\Phi^A_{ii}=0\)); define \(F^B,r^B,\Pi^B,q^B,\Phi^B\) via \((R^\top,-\delta)\). Then \(r^A_i,r^B_i>0\), \(r^A_i+r^B_i=1\), \(F^A_{ii}=F^B_{ii}=1\), and \(R(\mu+\delta)={\bf1}\) gives \(\Pi^A{\bf1}={\bf1}\) with \(\Pi^A_{ii}=r^A_i\) and \(\Pi^A_{ij}=r^B_i\Phi^A_{ij}\) (\(i\ne j\)), so \(\Phi^A,\Phi^B\) are stochastic. Multiplying column \(k\) of \((K+S+\operatorname{diag}(\mu_i))R=I\) by \(2\mu_k\) gives
\[
 \sum_{j\ne i}a_{ij}F^A_{jk}=(d_i+\mu_i)F^A_{ik}-2\mu_i[i=k],           \tag{33}
\]
and analogously for \(F^B\) with \(a_{ji}\). For fixed \(k\), maximizing \(F^A_{ik}\) over \(i\ne k\) in (33) gives \((d_i+\mu_i)F^A_{ik}\le(d_i-\delta_i)\max(1,F^A_{ik})\), so every off-diagonal entry of \(F^A,F^B\) lies in \([0,\theta]\) with \(\theta=\max_i\frac{d_i+|\delta_i|}{d_i+\mu_i}<1\).

### Hitting probabilities and transience

For covering-tree sites \(x,y\), let \(F(x,y)\) be the product of \(F^Z_{ij}\) along the unique reduced path of cells from \(x\) to \(y\) (\(F(x,x)=1\)). Fix \(y\) and put \(\psi(x)=F(x,y)\). For \(x\ne y\), suppose the first turn toward \(y\) is from \(i\) through cell \(A\) to \(k\ne i\) at \(y'\) (cell \(B\) is identical), so \(\psi(x)=F^A_{ik}\psi(y')\). Holds contribute \((1-2d_i/\Lambda)\psi(x)\); moves in \(A\) to \(j\ne i\) give \(\Lambda^{-1}\sum_{j\ne i}a_{ij}F^A_{jk}\psi(y')=\Lambda^{-1}(d_i+\mu_i)\psi(x)\) by (33) (including when \(F^A_{ik}=0\), where every summand vanishes by nonnegativity); moves in \(B\) return through \(x\) and give \(\Lambda^{-1}\sum_{j\ne i}a_{ji}F^B_{ji}\psi(x)=\Lambda^{-1}(d_i-\mu_i)\psi(x)\) by the diagonal case of (33) for \(B\). Thus \(\mathbb E_x[\psi(X_1)]=\psi(x)\). Stopping at \(\tau_n\) (hitting \(y\) or cell-turn distance \(n\) from \(y\)), the outward probability is at least \(p_{\rm out}=\min_i(d_i-|\delta_i|)/\Lambda>0\), so \(n\) consecutive outward steps have probability \(\ge p_{\rm out}^n>0\) and \(\tau_n<\infty\) a.s. Optional stopping on \(0\le\psi\le1\) and the outer bound \(\psi\le\theta^n\to0\) prove \(\Pr_x(\text{ever hit }y)=F(x,y)\).

After departing any site, return probability is at most \(\theta<1\) and holds decay geometrically, so every site is visited finitely often a.s. and the walk converges a.s. to a unique end (infinite non-backtracking ray). The one-step escape probability from \(i\) through \(B\) is \(\Lambda^{-1}\sum_{j\ne i}a_{ji}(1-F^B_{ji})=(\mu_i+\delta_i)/\Lambda\) by (33), and through \(A\) is \((\mu_i-\delta_i)/\Lambda\); by renewal the final escape from \(i\) uses \(B\) with probability \(r^A_i\) and \(A\) with probability \(r^B_i\). Thus from terminal \(i\) of cell \(A\), the walk permanently exits cell \(A\) through terminal \(k\) with probability \(F^A_{ik}r^A_k=\Pi^A_{ik}\) (and \(\Pi^B_{ik}\) for \(B\)).

### Finite boundary partition and entropy upper bound

Fix start \(x\) and horizon \(T\ge1\). Let \(B_T(x)\) be the sites at distance \(\le T\) from \(x\), \(\mathcal C_T(x)\) the cells incident to \(B_T(x)\), and \(\partial\mathcal C_T(x)\) the boundary sites at distance \(T+1\). Almost surely the eventual ray from any \(u\in B_T(x)\) crosses \(\partial\mathcal C_T(x)\) at a unique site \(B^*\); let \(\nu_u\) be its finite law started from \(u\). For any \(C\in\mathcal C_T(x)\) and \(b\in\partial\mathcal C_T(x)\), the path from \(C\) to \(b\) exits \(C\) at a unique terminal \(k=k(C,b)\), so \(\nu_i(b)=\Pi^C_{ik}\beta(C,k,b)\) with \(\sum_{b:k(C,b)=k}\beta(C,k,b)=1\). Whenever \(a^C_{ij}>0\), any \(k\) with \(\Pi^C_{jk}>0\) has \(\Pi^C_{ik}>0\) by (33), so \(\nu_j\ll\nu_i\) and \(D_{\rm KL}(\nu_j\Vert\nu_i)=D_{\rm KL}(\Pi^C_j\Vert\Pi^C_i)\).

For the first \(T\) steps \((Y_0=x,\ldots,Y_T)\), tail invariance of \(B^*\) makes its conditional law given \((Y_0,\ldots,Y_s)\) equal to \(\nu_{Y_s}\). By the Markov property and mutual-information chain rule,
\[
 \mathbb E_x\big[D_{\rm KL}(\nu_{Y_T}\Vert\nu_x)\big]
  =I(Y_T;B^*)=I(Y_1,\ldots,Y_T;B^*)
  =\sum_{s=0}^{T-1}\mathbb E_x\big[D_{\rm KL}(\nu_{Y_{s+1}}\Vert\nu_{Y_s})\big].
\]
Averaging over uniform starting index \(i\in\{0,\ldots,m_0-1\}\) keeps the terminal index of \(Y_s\) uniform at every \(s\), and holds contribute zero, yielding \((T/(m_0\Lambda))\) times \(\sum_{i,j}a_{ij}D_{\rm KL}(\Pi^A_j\Vert\Pi^A_i)+\sum_{i,j}a_{ji}D_{\rm KL}(\Pi^B_j\Vert\Pi^B_i)\). For cell \(A\) (writing \(\Pi=\Pi^A\), omitting zero terms), \(\sum_i a_{ij}=d_j+\delta_j\) and \((d_i+\mu_i)\Pi_{ik}-\sum_j a_{ij}\Pi_{jk}=[i=k](\mu_i+\delta_i)\) give
\[
\begin{aligned}
 \sum_{i,j}a_{ij}D_{\rm KL}(\Pi_j\Vert\Pi_i)
  &=\sum_{i,k}\left((d_i+\delta_i)\Pi_{ik}-\sum_j a_{ij}\Pi_{jk}\right)\log_2\Pi_{ik}\\
  &=\sum_{i,k}\big((\delta_i-\mu_i)\Pi_{ik}+[i=k](\mu_i+\delta_i)\big)\log_2\Pi_{ik}\\
  &=\sum_i\big(q^A_i H_2(\Phi^A_i)+q^B_i\log_2 r^A_i-q^A_i\log_2 r^B_i\big).
\end{aligned}
\]
Adding the symmetric \(B\)-cell sum cancels the \(\log_2 r^A_i,\log_2 r^B_i\) terms. With \(w_{ij}=(\mu_i-\delta_i)R_{ij}(\mu_j+\delta_j)=q^A_i\Phi^A_{ij}=q^B_j\Phi^B_{ji}\) (\(i\ne j\)) and \(\Phi^A_{ij}\Phi^B_{ji}=4\mu_i\mu_j R_{ij}^2\) for \(R_{ij}>0\), the sum equals
\[
 h:=\sum_i\big(q^A_i H_2(\Phi^A_i)+q^B_i H_2(\Phi^B_i)\big)
   =-\sum_{i\ne j}(\mu_i-\delta_i)R_{ij}(\mu_j+\delta_j)\log_2(4\mu_i\mu_j R_{ij}^2), \tag{34}
\]
with \(0\log_2 0=0\).

For any reachable \(y\in B_T(x)\) (\(F(x,y)\ge\Pr_x(Y_T=y)>0\)), let \(x=u_0\to\cdots\to u_\ell=y\) be the reduced cell path, with turn \(r\) crossing cell \(C_r\) of type \(Z_r\in\{A,B\}\) from \(i_r\) to \(j_r\). Every \(F^{Z_r}_{i_r j_r}>0\), and for any \(b\in\partial\mathcal C_T(x)\) with \(\nu_y(b)>0\) we have \(\nu_{u_r}(b)\ge F(u_r,y)\nu_y(b)>0\) by strong Markov at hitting \(y\), so
\[
 \log_2\frac{\nu_y(b)}{\nu_x(b)}
  =\sum_{r=1}^\ell\log_2\frac{\Pi^{Z_r}_{j_r,k(C_r,b)}}{\Pi^{Z_r}_{i_r,k(C_r,b)}}.
\]
If \(k(C_r,b)=j_r\), the \(r\)-th term is \(-\log_2 F^{Z_r}_{i_r j_r}\). Otherwise \(k\ne j_r\) with \(\Pi^{Z_r}_{j_r,k}>0\) implies \(F^{Z_r}_{i_r k}\ge F^{Z_r}_{i_r j_r}F^{Z_r}_{j_r k}>0\) and \(\Pi^{Z_r}_{i_r k}>0\), so the difference from \(-\log_2 F^{Z_r}_{i_r j_r}\) has magnitude at most the finite cell constant \(C_{\rm ratio}=\max|\log_2(\Pi^Z_{jk}/\Pi^Z_{ik})+\log_2 F^Z_{ij}|\) over \((Z,i\ne j,k)\) with \(F^Z_{ij}>0,\Pi^Z_{jk}>0\). Under \(\nu_y\), \(k(C_r,B^*)\ne j_r\) requires hitting \(u_r\) from \(y\), of probability \(F(y,u_r)\le\theta^{\ell-r}\); hence \(D_{\rm KL}(\nu_y\Vert\nu_x)\ge-\log_2 F(x,y)-C_{\rm ratio}/(1-\theta)\).

At each distance \(l\in\{1,\ldots,T\}\), the events of permanently exiting beyond \(y\) (through the opposite cell of the last turn entering \(y\)) are disjoint across all \(y\) at distance \(l\) from \(x\) and have probabilities \(F(x,y)r^{Z(y)}_{i(y)}\ge r_{\min}F(x,y)\) with \(r_{\min}=\min_{i,Z}r^Z_i>0\). Summing \(l=0,\ldots,T\) gives \(Z_T:=\sum_{y\in B_T(x)}F(x,y)\le(T+1)/r_{\min}\). Nonnegativity of \(D_{\rm KL}(\operatorname{Law}(Y_T)\Vert F(x,\cdot)/Z_T)\) yields
\[
 H(Y_T)\le\mathbb E_x[-\log_2 F(x,Y_T)]+\log_2 Z_T
       \le\mathbb E_x[D_{\rm KL}(\nu_{Y_T}\Vert\nu_x)]+\frac{C_{\rm ratio}}{1-\theta}+\log_2\frac{T+1}{r_{\min}}.
\]
Averaging over uniform \(i\in\{0,\ldots,m_0-1\}\) gives
\[
 H_T\le\frac{T}{m_0\Lambda}\,h+\frac{C_{\rm ratio}}{1-\theta}+\log_2\frac{T+1}{r_{\min}}. \tag{35}
\]
Substituting (35) into (31), dividing by \(2T\), and letting \(T\to\infty\) (\(m_0 W=3m_0-6\)) proves
\[
 \gamma\le\frac{h}{3m_0-6}.                                             \tag{36}
\]

## 8. The 32-terminal upper-triangular cell and finite rational certificate

### The 32-leaf tree and its exact block Laplacian

Take \(\mathcal T\) to be the symmetric depth-4 binary tree with \(m_0=32\) terminals (\(30\) trivalent vertices, \(29\) interior edges, \(3m_0-6=90\)): grow a complete binary tree of depth \(4\) from each slot of one central edge. Label each terminal by its 5-bit index \(i=4u+\ell\in\{0,\ldots,31\}\) with block \(u\in\{0,\ldots,7\}\) (highest bit selecting the half) and local index \(\ell\in\{0,1,2,3\}\). For \(i\ne j\):
* same block (\(u=w\)): siblings (\(\ell\oplus\ell'=1\)) have \(l=1,Q_{ij}=1/2\); cousins (\(\ell\oplus\ell'\in\{2,3\}\)) have \(l=3,Q_{ij}=1/8\);
* distinct blocks (\(u\ne w\)): \(l=4+L_{\rm top}(u,w)\) where \(L_{\rm top}(u,w)\) is \(1\) for \(u\oplus w=1\), \(3\) for \(u\oplus w\in\{2,3\}\), and \(4\) for \(u\oplus w\ge4\) (crossing the central edge); thus \(Q_{ij}=\frac1{16}(Q_{\rm top})_{uw}\) with \((Q_{\rm top})_{uw}=2^{-L_{\rm top}(u,w)}\) (\(u\ne w\)), \((Q_{\rm top})_{uu}=0\).

On the orthogonal splitting \(\mathbb R^{32}=\mathcal H_{\rm const}\oplus\mathcal H_{\rm cous}\oplus\mathcal H_{\rm sib}\):
* on \(\mathcal H_{\rm sib}\) (dim \(16\), \((+1,-1)\) on sibling pairs), \(Q=-\frac12\), so \(K=3\);
* on \(\mathcal H_{\rm cous}\) (dim \(8\), \((+1,+1,-1,-1)\) on 4-leaf blocks), \(Q=\frac12-\frac28=\frac14\), so \(K=\frac35\);
* on \(\mathcal H_{\rm const}\) (dim \(8\), block-constant), \(Q\) acts as \(Q_{\rm bar}=\frac34 I_8+\frac14 Q_{\rm top}\), so \(K\) acts as \(K_{\rm bar}=(I_8+Q_{\rm bar})^{-1}(I_8-Q_{\rm bar})=(7I_8+Q_{\rm top})^{-1}(I_8-Q_{\rm top})\).

Diagonalizing \(Q_{\rm top}\) by the 3-bit Walsh–Hadamard characters \(\chi_\xi(u)=(-1)^{\xi\cdot u}\) gives eigenvalues of \((Q_{\rm top},K_{\rm bar})\): \((1,0)\) at \(\xi=0\) (mult \(1\)); \((-\frac12,\frac3{13})\) at \(\xi\in\{1,3,5,7\}\) (mult \(4\)); \((\frac14,\frac3{29})\) at \(\xi\in\{2,6\}\) (mult \(2\)); \((\frac12,\frac1{15})\) at \(\xi=4\) (mult \(1\)). With \(45240=8\cdot13\cdot29\cdot15\), \(4\cdot\frac3{13}=\frac{5220}{5655}\), \(2\cdot\frac3{29}=\frac{1170}{5655}\), \(\frac1{15}=\frac{377}{5655}\), inverse Walsh–Hadamard transformation gives
\[
 d_{\rm bar}=\frac{6767}{45240},\qquad
 k_1=\frac{3673}{45240}\ (u\oplus w=1),\qquad
 k_2=\frac{793}{45240}\ (u\oplus w\in\{2,3\}),\qquad
 k_3=\frac{377}{45240}=\frac1{120}\ (u\oplus w\ge4),
\]
with \((K_{\rm bar})_{uw}=-k_r<0\) for \(u\ne w\) (row sum \(6767-3673-2\cdot793-4\cdot377=0\)). Cross-block entries satisfy \(K_{ij}=\frac14(K_{\rm bar})_{uw}<0\), and every terminal has \(d_i=\frac14 d_{\rm bar}+\frac14\cdot\frac35+\frac12\cdot3=\frac{305351}{180960}<2\), so we fix the exact integer \(\Lambda=4\ge2\max_i d_i\).

### Upper-triangular orientation and exact closed-form resolvent

Set \((S_{\rm bar})_{uw}=(K_{\rm bar})_{uw}\) for \(u<w\), \(-(K_{\rm bar})_{uw}\) for \(u>w\), \(0\) for \(u=w\), and \(S_{ij}=\frac14(S_{\rm bar})_{uw}\) (so \(\mathcal H_{\rm cous}\oplus\mathcal H_{\rm sib}\subset\ker S\) and \(K+S\) is nonpositive off the diagonal). The imbalance \(\delta=S{\bf1}\) is constant on block \(u\) with \(\delta_u=\sum_{w>u}(K_{\rm bar})_{uw}-\sum_{w<u}(K_{\rm bar})_{uw}\):
\[
 45240\,(\delta_0,\ldots,\delta_7)=(-6767,\;579,\;-3595,\;3751,\;-3751,\;3595,\;-579,\;6767),
\]
with \(\delta_{7-u}=-\delta_u\) and \(\max_u|\delta_u|=\frac{6767}{45240}<0.15\). For any scalar \(\mu>\max_u|\delta_u|\), \(R=(K+S+\mu I_{32})^{-1}\) acts as \(R_{\rm bar}=(K_{\rm bar}+S_{\rm bar}+\mu I_8)^{-1}\) on \(\mathcal H_{\rm const}\), \((\mu+\frac35)^{-1}\) on \(\mathcal H_{\rm cous}\), and \((\mu+3)^{-1}\) on \(\mathcal H_{\rm sib}\). In \(4\times4\) block form,
\[
 K_{\rm bar}+S_{\rm bar}+\mu I_8
  =\begin{pmatrix}A_4&-2k_3{\bf1}_4{\bf1}_4^\top\\0&A_4\end{pmatrix},\qquad
 A_4=\begin{pmatrix}
  d_{\rm bar}+\mu&-2k_1&-2k_2&-2k_2\\
  0&d_{\rm bar}+\mu&-2k_2&-2k_2\\
  0&0&d_{\rm bar}+\mu&-2k_1\\
  0&0&0&d_{\rm bar}+\mu
 \end{pmatrix}.
\]
With \(\alpha=(d_{\rm bar}+\mu)^{-1}\), \(x=2k_1\alpha\), \(y=2k_2\alpha\), \(\zeta=2k_3\alpha=\alpha/60\), \(p=1+x\), \(q=1+y(1+p)\), direct multiplication verifies
\[
 A_4^{-1}=\alpha\begin{pmatrix}1&x&yp&yp^2\\0&1&y&yp\\0&0&1&x\\0&0&0&1\end{pmatrix},\qquad
 A_4^{-1}{\bf1}_4=\alpha(pq,q,p,1)^\top,\qquad
 {\bf1}_4^\top A_4^{-1}=\alpha(1,p,q,pq),
\]
whence
\[
 R_{\rm bar}=\begin{pmatrix}A_4^{-1}&2k_3(A_4^{-1}{\bf1}_4)({\bf1}_4^\top A_4^{-1})\\0&A_4^{-1}\end{pmatrix},\qquad
 (R_{\rm bar})_{u,4+\tilde w}=\alpha\zeta\,s_u s_{3-\tilde w}\quad\big(s=(pq,q,p,1)\big). \tag{37}
\]
Every diagonal entry of \(R_{\rm bar}\) is \(\alpha\). Projecting back via the orthogonal projectors onto \(\mathcal H_{\rm const},\mathcal H_{\rm cous},\mathcal H_{\rm sib}\) gives:
* diagonal (all \(32\) identical): \(R_{ii}=\frac{\alpha}{4}+\frac{1}{4(\mu+3/5)}+\frac{1}{2(\mu+3)}\);
* siblings (\(u=w,\ell\oplus\ell'=1\)): \(R_{\rm sib}=\frac{\alpha}{4}+\frac{1}{4(\mu+3/5)}-\frac{1}{2(\mu+3)}\);
* cousins (\(u=w,\ell\oplus\ell'\in\{2,3\}\)): \(R_{\rm cous}=\frac{\alpha}{4}-\frac{1}{4(\mu+3/5)}\);
* cross-block: \(R_{ij}=\frac14(R_{\rm bar})_{uw}\) for \(u<w\), and \(0\) for \(u>w\).

### Scalar root bracket and elementary logarithm bound

Equation (32) with constant \(\mu_i=\mu\) becomes \(f(\mu):=2\mu R_{ii}(\mu)=\frac{\mu}{2(d_{\rm bar}+\mu)}+\frac{\mu}{2(\mu+3/5)}+\frac{\mu}{\mu+3}=1\), strictly increasing on \(\mu>0\). At \(\mu_-=1.0071=\frac{10071}{10000}\):
\[
 \frac{\mu_-}{2(d_{\rm bar}+\mu_-)}=\frac{11390301}{26164102}<0.435341,\quad
 \frac{\mu_-}{2(\mu_-+3/5)}=\frac{3357}{10714}<0.313329,\quad
 \frac{\mu_-}{\mu_-+3}=\frac{3357}{13357}<0.251329,
\]
so \(f(1.0071)<0.999999<1\). At \(\mu_+=1.0072=\frac{1259}{1250}\):
\[
 \frac{\mu_+}{2(d_{\rm bar}+\mu_+)}=\frac{2847858}{6541591}>0.435346,\quad
 \frac{\mu_+}{2(\mu_++3/5)}=\frac{1259}{4018}>0.313339,\quad
 \frac{\mu_+}{\mu_++3}=\frac{1259}{5009}>0.251347,
\]
so \(f(1.0072)>1.000032>1\). Thus \(\mu\in(1.0071,1.0072)\), strictly exceeding \(\max_u|\delta_u|<0.15\), so §7 applies.

For \(u\in(0,1]\), take integer \(e\ge0\) with \(\frac12<2^e u\le1\), \(y=(2^e u)^{-1}\in[1,2)\), and \(\eta=\frac{y-1}{y+1}=\frac{1-2^e u}{1+2^e u}\in[0,1/3)\). From \(\ln y=2\sum_{n\ge0}\frac{\eta^{2n+1}}{2n+1}\) and \(\frac{1}{2n+1}\le\frac13\) (\(n\ge1\)), \(\ln y\le 2(\eta+\frac{\eta^3}{3(1-\eta^2)})\); at \(y=2\) (\(\eta=1/3\)), three positive terms give \(\ln 2>2(\frac13+\frac1{81}+\frac1{1215})=\frac{842}{1215}\). Hence for any \(u\ge u_{\rm lo}\in(0,1]\) with \(\frac12<2^e u_{\rm lo}\le1\) and \(\eta_{\rm ub}\ge\frac{1-2^e u_{\rm lo}}{1+2^e u_{\rm lo}}\),
\[
 -\log_2 u\le e+\frac{1215}{421}\left(\eta_{\rm ub}+\frac{\eta_{\rm ub}^3}{3(1-\eta_{\rm ub}^2)}\right). \tag{38}
\]

### Chained six-digit certificate

Elementary arithmetic from \(\mu\in[1.0071,1.0072]\) and \(45240\,\delta\) gives:
* Imbalances (\(\delta_{7-u}=-\delta_u\)): \(\delta_0\in[-0.149581,-0.149580]\), \(\delta_1\in[0.012798,0.012799]\), \(\delta_2\in[-0.079466,-0.079465]\), \(\delta_3\in[0.082913,0.082914]\).
* Block scalars (all decreasing in \(\mu\)): \(\alpha\in[0.864468,0.864544]\), \(x\in[0.140370,0.140384]\), \(y\in[0.030306,0.030309]\), \(\zeta\in[0.014407,0.014410]\), \(p\in[1.140370,1.140384]\), \(q\in[1.064866,1.064873]\).
* Internal terms: \(\frac{\alpha}{4}\in[0.216117,0.216136]\), \(\frac{1}{4(\mu+3/5)}\in[0.155550,0.155560]\), \(\frac{1}{2(\mu+3)}\in[0.124775,0.124779]\), so \(R_{\rm sib}\in[0.246888,0.246921]\), \(R_{\rm cous}\in[0.060557,0.060586]\), and \(\sum_{u=0}^7(\mu^2-\delta_u^2)\le 8\mu_+^2-2(0.149580^2+0.012798^2+0.079465^2+0.082913^2)<8.04417=:S_{\rm ub}\).

Every off-diagonal entry satisfies \(2\mu R_{ij}\le\theta<1\), so \(-\log_2(4\mu^2 R_{ij}^2)>0\). Group (34) into its 15 distinct off-diagonal types:
* For each cross-block monomial \((R_{\rm bar})_{uw}\) (\(u<w\)), its \(16\) terminal pairs give \(16 R_{ij}=4(R_{\rm bar})_{uw}\) and \(-\log_2(4\mu^2 R_{ij}^2)=2-2\log_2(\mu(R_{\rm bar})_{uw})\). Setting \(F_{\rm ub}\ge\sum(\mu_+-\delta_u^-)(\mu_++\delta_w^+)\), \(u_{\rm lo}\le\mu_- R_{\rm bar}^-\), and \(L_{\rm ub}\ge 2+2\cdot\text{RHS}(38)\) bounds its total contribution by \(4 F_{\rm ub} R_{\rm bar}^+ L_{\rm ub}\).
* For internal siblings (\(4\) ordered pairs/block) and cousins (\(8\) ordered pairs/block), setting \(u_{\rm lo}\le 2\mu_- R^-\) and \(L_{\rm ub}\ge 2\cdot\text{RHS}(38)\) bounds their contributions by \(4 S_{\rm ub} R_{\rm sib}^+ L_{\rm ub}\) and \(8 S_{\rm ub} R_{\rm cous}^+ L_{\rm ub}\).

| Type | Pairs \((u,w)\) / count | \([R^-,R^+]\) | \(F_{\rm ub}/S_{\rm ub}\) | \(u_{\rm lo}\) | \(e\) | \(\eta_{\rm ub}\) | \(L_{\rm ub}\) | Row bound |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| \(\alpha x\) | \((0,1),(2,3),(4,5),(6,7)\) | \([0.121345,0.121369]\) | \(4.72902\) | \(0.122206\) | \(3\) | \(0.011303\) | \(8.06525\) | \(18.51641\) |
| \(\alpha y\) | \((1,2),(5,6)\) | \([0.026198,0.026204]\) | \(1.84509\) | \(0.026384\) | \(5\) | \(0.084430\) | \(12.48850\) | \(2.41522\) |
| \(\alpha yp\) | \((0,2),(1,3),(4,6),(5,7)\) | \([0.029876,0.029883]\) | \(4.31440\) | \(0.030088\) | \(5\) | \(0.018945\) | \(12.10937\) | \(6.24491\) |
| \(\alpha yp^2\) | \((0,3),(4,7)\) | \([0.034069,0.034077]\) | \(2.52205\) | \(0.034310\) | \(4\) | \(0.291189\) | \(11.73264\) | \(4.03340\) |
| \(\alpha\zeta\) | \((3,4)\) | \([0.012454,0.012459]\) | \(0.85431\) | \(0.012542\) | \(6\) | \(0.109455\) | \(14.63433\) | \(0.62307\) |
| \(\alpha\zeta p\) | \((2,4),(3,5)\) | \([0.014202,0.014207]\) | \(2.00879\) | \(0.014302\) | \(6\) | \(0.044208\) | \(14.25534\) | \(1.62733\) |
| \(\alpha\zeta q\) | \((1,4),(3,6)\) | \([0.013262,0.013267]\) | \(1.83823\) | \(0.013356\) | \(6\) | \(0.078293\) | \(14.45284\) | \(1.40990\) |
| \(\alpha\zeta p^2\) | \((2,5)\) | \([0.016196,0.016202]\) | \(1.18085\) | \(0.016310\) | \(5\) | \(0.314130\) | \(13.87932\) | \(1.06217\) |
| \(\alpha\zeta pq\) | \((0,4),(1,5),(2,6),(3,7)\) | \([0.015123,0.015129]\) | \(4.29957\) | \(0.015230\) | \(6\) | \(0.012802\) | \(14.07390\) | \(3.66193\) |
| \(\alpha\zeta q^2\) | \((1,6)\) | \([0.014122,0.014127]\) | \(0.98884\) | \(0.014222\) | \(6\) | \(0.047007\) | \(14.27153\) | \(0.79746\) |
| \(\alpha\zeta p^2 q\) | \((0,5),(2,7)\) | \([0.017246,0.017253]\) | \(2.51407\) | \(0.017368\) | \(5\) | \(0.285533\) | \(13.69686\) | \(2.37642\) |
| \(\alpha\zeta pq^2\) | \((0,6),(1,7)\) | \([0.016104,0.016111]\) | \(2.30062\) | \(0.016218\) | \(5\) | \(0.316677\) | \(13.89577\) | \(2.06021\) |
| \(\alpha\zeta p^2 q^2\) | \((0,7)\) | \([0.018365,0.018372]\) | \(1.33815\) | \(0.018495\) | \(5\) | \(0.256408\) | \(13.51470\) | \(1.32901\) |
| \(R_{\rm sib}\) | \(32\) ordered pairs | \([0.246888,0.246921]\) | \(8.04417\) | \(0.497281\) | \(1\) | \(0.002727\) | \(2.01575\) | \(16.01534\) |
| \(R_{\rm cous}\) | \(64\) ordered pairs | \([0.060557,0.060586]\) | \(8.04417\) | \(0.121973\) | \(3\) | \(0.012257\) | \(6.07076\) | \(23.66937\) |

Summing the 15 row bounds gives
\[
 h\le 18.51641+2.41522+6.24491+4.03340+0.62307+1.62733+1.40990+1.06217
      +3.66193+0.79746+2.37642+2.06021+1.32901+16.01534+23.66937
  =85.84215.
\]
By (36) with \(3m_0-6=90\), \(\gamma\le h/90\le 85.84215/90=\frac{572281}{600000}=\gamma_{\rm ub}\), contradicting \(\gamma>\gamma_{\rm ub}\) from §5 and completing the proof of the claim.
