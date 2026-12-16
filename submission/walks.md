# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=\frac{8751}{25000}\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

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

To turn (17) into a comparison family, we lift the edge sites to a finite template and eliminate its hidden vertices. A first return to a marker has an explicit distribution on paths in a trivalent tree. We orient paths using an order on its edges. Consecutive returns that meet at the same port then admit one short description, even when they cancel part of each other's paths.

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

Use \(c=8751/25000\) and \(\gamma_{\rm ub}=90679/100000\). Direct multiplication gives
\[
 (3c)^2\gamma_{\rm ub}
  = \frac{62497781196111}{62500000000000} < 1 .
\]
Fix a rational \(\gamma>\gamma_{\rm ub}\) with \((3c)^2\gamma<1\). Choose \(A,k\) large and \(\epsilon>0\) small, then \(t\) as in §1 and \(b\) a sufficiently large multiple of \(t\), all fixed, keeping
\[
 \gamma\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}{(1-\epsilon)(1-2/\sqrt k)}\right]^2<1
\]
(omitting \(1+2^{kt}/(kb)\) in the initial choices with strict slack). Suppose the circuit hypothesis holds along an unbounded sequence of lengths. Since \(L/\log_2 m=\log_2 M/\log_2 m\to1\) by bank leaves and (12), equations (17)–(18) give eventually
\[
 L E_H(x)\ge\gamma v(x)                                        \tag{23}
\]
for every placement \(x\) in every test space. Assuming for a contradiction that there is no comparison family, §§6–8 and proof.md Appendices A–B prove \(\gamma\le\gamma_{\rm ub}\). All logarithms are binary except natural logarithms \(\ln\).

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

### Plan of the return walk

Three ingredients will work together.

* Collapse some triangles in a fixed cover and give the remaining triangles two types of conductance. A return through the collapsed hidden vertices gives a geometric law on paths. The strengthened estimate below permits different lists at the two ends of this symmetric trace.
* Orient paths using a strict order on an unfolded tree. Group the excursions into pairs. At their middle marker decrease the probability of using the same port again. A cone inequality in proof.md Appendix A shows exactly which conditional variances this change costs.
* Change the length law by mixing in a small fraction of paths joining two samples from a common signed port. This pays the conditional variances. The law is specified by a contraction. Appendix B bounds all needed quantities by hand, using just pairs with at most three turns each and bounds on the tails.

### A template with four ports per marker

Use the following local notation for the rest of the proof. The letters \(a,b,D,g\) below are walk constants, independent of all input sizes and of the fixed parameters of §1.

Construct a template by specifying trivalent vertices and their incident edges. Each vertex defines a cyclic triple on the three edge sites there. Call this triple a triangle, and use any fixed cyclic orders.

* For each \(p=1,2,3,4\) take two hidden vertices labeled \(+,-\) and three active vertices of colors \(0,1,2\). Join each of the three to both hidden vertices in this copy.
* For each color take one marker consisting of two new trivalent vertices joined by an internal edge. Attach its other four ports to the active vertices of this color in the four copies, in order, two at each end of the internal edge.

This gives 12 active triangles among 26 triangles and there are 39 edge sites. We lift the \(M\) physical sites of §2 to triples \((u,\sigma,\pi)\) of physical site, template site and one of the two bijections of their slots. To turn, rotate the chosen slot and its match by the same sign in the respective cyclic triples, keeping physical singleton slots fixed. The new bijection must match the landing slots. Opposite turns are inverse, and three equal rotations restore the starting triple. Each lifted triangle projects bijectively onto its template triangle even over singletons. For a prescribed physical slot and sign the turn bijects the whole starting fiber with the landing fiber.

Each template triangle occurs \(2M\) times. The lifted markers are disjoint pairs of triangles, one pair per lift of an internal edge. Use that site as the marker representative. Thus there are \(6M\) markers with exactly six representatives over each physical site. Put \(A_0=12\cdot 2M\), the number of lifted active triangles. Each has one site touching a marker and two sites touching hidden triangles. Regard it also as a single edge of its color between those two hidden vertices. The resulting **core** is a bipartite cubic multigraph, with one incident edge of each color at each vertex. Each core edge belongs to just one marker port. All incidences are distinguished even when vertices or endpoints coincide under projection.

Given points \(z\) on the markers, assign each marker's point to all its sites and assign one point per hidden triangle to its three sites. This specifies a list \(y\) on all lifted sites. The triangle sides with possibly positive length are just the active sides. Give conductance \(1\) to both sides from a marker to a hidden point and conductance \(\kappa\) to the side joining the two hidden points, where
\[
 b=.182,\qquad a=\tfrac12-b=.318,\qquad
 \kappa=\frac{3b}{1-3b+2b^2}=\frac{22750}{21677}.
\]
Let \(C(y)\) be the sum of conductance times squared distance over these unordered sides. Average \(y\) over each physical fiber by taking the barycenter, giving \(\bar y\). Then
\[
 E_H(\bar y)\ \le\ \left(\frac{12}{26}\right)^2
      \frac{2+1/\kappa}{3}\,\frac{C(y)}{3A_0}.                     \tag{27}
\]
Indeed for each fixed physical turn the matched template slot is uniform on the 78 slots. A fraction \(12/26\) are active. Among active slots the three side positions occur equally often for either rotation sign. By (25) the distance after averaging is at most \(12/26\) times the conditional mean length on active slots, as all other lengths vanish. By weighted Cauchy the square of this conditional mean is at most \((2+1/\kappa)/3\) times the conditional mean of conductance times squared length. On averaging over physical turns each active side occurs equally often, proving (27).

### Eliminating the hidden points

Eliminating a vertex of total conductance \(W\) with incident weights \(w_i\) adds \(w_iw_j/W\) between every pair of its neighbors \(i,j\). Parallel edges add and loops cost zero. This is substitution of the weighted average in the scalar current equations. In reverse order in a test space, assign the eliminated point the barycenter for weights \(w_i/W\). Averaging the variance inequality of §3 over the same law of test points gives
\[
 \sum_i w_i d(y_i,\operatorname{bar})^2
 \le \sum_{i<j} (w_iw_j/W)d(y_i,y_j)^2 .
\]
Thus any marker placement extends with cost bounded by the scalar eliminated network evaluated with squared distances. All steps exist since every hidden vertex connects to a marker. The scalar eliminated conductances between distinct markers also equal the weights of paths from marker to marker with only hidden intermediates, summing the product of edge conductances divided by total conductance at each intermediate visit. Indeed at each hidden vertex the harmonic equation assigns \(1/[3(1+\kappa)]\) to each of its three marker legs and \(\kappa/[3(1+\kappa)]\) to each of its three core steps. Substituting repeatedly in the current at a marker converges by the geometric tail for remaining hidden. This is the unique solution, hence agrees with successive eliminations. We may keep all paths back to the starting marker at cost zero.

For paths through the core, unfold from an edge to the cubic tree by always putting fresh copies at forward neighbors. A walk lifts uniquely, with adjacent reversals erased to give its unique tree path. For fixed hidden vertices in the tree at distance \(l\) the sum over intervening walks, including both endpoint denominators, is
\[
 G b^l,\qquad G=\frac1{3(1+\kappa)-3\kappa b}=\frac{106}{591}.
\]
Indeed these bounded entries satisfy the preceding substitution with a unit source at the target. At distance \(l>0\) this uses \(3(1+\kappa)b=\kappa(1+2b^2)\), and at zero it uses the formula for \(G\). Uniqueness follows from contraction by \(\kappa/(1+\kappa)\) in supremum norm. The tree sum counts all walks including those whose projections repeat vertices.

Begin through one specified marker port at core edge \(e\). The two possible first legs give total path weight 2. Ending at the very same tree edge has weight \(2G(1+b)\), with zero cost. Every different final tree edge is reached by a path of \(n\ge1\) turns from edge to edge, through alternating hidden signs and with consecutive colors different. The four endpoint distances are \(n-1,n,n,n+1\), so this path gets weight \(G(1+b)^2 b^{n-1}\). The total over different tree edges is
\[
 D=2-2G(1+b)=\frac{197}{125}=\frac{4G(1+b)^2}{1-2b}.
\]
Such paths can still end at the original physical marker, which causes no problem.

Define \(P_n\) on markers by choosing a uniform port, a fair first hidden sign and a uniform choice of one of the two new colors at each of \(n\) turns, then going to the marker of the last edge. This kernel is symmetric by reversal. Put
\[
 P_*=\sum_{n\ge1} G_n P_n,\qquad G_n=2a(2b)^{n-1} .
\]
The path calculation and restoration give \(C(y)\le A_0 D E_{P_*}(z)/2\), since summing from all \(A_0\) ports counts both directions. Consequently (27) yields
\[
 4g E_H(\bar y)\le E_{P_*}(z),\qquad
 g=\frac{3}{2}\left(\frac{26}{12}\right)^2
            \frac{3}{(2+1/\kappa)D}=\frac{240296875}{52935476}.       \tag{28}
\]

### A stronger estimate with two boundary lists

For lists \(u,x\) on markers let \(s=\mathbb E_i d(u_i,x_i)^2,\ z_i=[u_i,x_i]_{1/2}\). For a kernel \(P\) let \(Q_P(u,x)=\mathbb E_{i,j\sim P_i}d(u_i,x_j)^2\), always starting uniformly. Restore \(y\) from \(z\) by the same eliminations. We have
\[
 Q_{P_*}(u,x)\ \ge\ \frac{2C(y)}{A_0 D}+\lambda s
 \ \ge\ 4g E_H(\bar y)+\lambda s,\qquad \lambda=1-1/D=72/197.       \tag{29}
\]

Here are details of the variance saving used for this assertion. Put
\(\Delta(X)=\tfrac12\mathbb E d(X,X')^2-v(X)\) with independent copies. For a mixture of laws \(\mu=lX+kY,\ l+k=1,\ l,k\ge0\),
\[
                     \Delta(\mu)\ge l^2\Delta(X)+k^2\Delta(Y).
\]
To verify this, first take logarithms at the mixture barycenter as constructed in proof.md A.2. On the images, still called \(X,Y\) for this calculation, use the cone product \(K\), and let \(a',b'\) be their respective centers. The mixture is centered, so
\[
 0\ge l\|a'\|^2+k\mathbb E K(a',Y)\ge l\|a'\|^2+k\mathbb E K(X,Y).
\]
Multiply by \(l\) and add the analogous inequality multiplied by \(k\) to get
\(-2lk\mathbb E K(X,Y)\ge l^2\|a'\|^2+k^2\|b'\|^2\).
Expanding the three variances by A.2 proves the desired bound for the images. The mixture variance is preserved, the other two variances cannot increase, and the decrease of the mixture pair cost includes at least the \(l^2,k^2\) portions from the two component laws. This proves the assertion for the original points as well.

Let \(n_0=A_0/4\) be the number of markers. Their unconditioned first-return kernel is
\(R=(1-D/2)I+(D/2)P_*\).
At each elimination \(v\) of a hidden vertex use the current total conductance \(W_v\) to all remaining neighbors, discarding loops. Let \(l_v\) be the fraction to markers, \(\nu_v\) its normalized neighbor law restricted to those markers, and \(h_v=W_v l_v^2\). These fractions are positive because the original marker legs remain. Including diagonal terms,
\[
               8R_{ij}=\sum_v h_v\nu_v(i)\nu_v(j).
\]
Indeed each marker initially has conductance eight and there are no direct marker-to-marker terms. Elimination adds these products including the self-return at each marker, retaining row sum eight. Off-diagonal entries are exactly the first-return weights by the path calculation. This proves the diagonal identity too. In reverse restoration the saving in cost at \(v\) is \(W_v\) times the variance defect of its neighbor law on points. By the mixture bound it is at least \(h_v\Delta((\nu_v)_*z)\). The marker-only cost before restoring is the sum over \(v\) of \(h_v\) times half the independent-pair cost under \(\nu_v\), by the displayed identity. Hence
\[
                   C(y)\le\sum_v h_v v_{\nu_v}(z).
\]

For any law \(\nu\) on indices and independent \(i,j\sim\nu\),
\[
 \mathbb E d(u_i,x_j)^2
 \ge 2v_\nu(z)+\tfrac12\mathbb E d(u_i,x_i)^2 .                     \tag{30}
\]
Indeed the variance inequality on \(u_i\) tested at \(x_j\) gives at least twice the variance of the equal mixture by testing the latter at the center of the \(u\) list. The squared midpoint inequality gives the result at the mixture minimizer. Apply (30) to each \(\nu_v\) with weight \(h_v/(8 n_0)\). The marginals are uniform, so
\[
 (1-D/2)s+(D/2)Q_{P_*}(u,x)\ge C(y)/(4n_0)+s/2.
\]
This proves (29) using (27).

## 7. The oriented two-excursion walk

### A strict order on the unfolded edges

We will keep exactly one first sign for each nonempty color word \(i_0,\ldots,i_n\) with adjacent colors different. The rule must be consistent under reversal, changes of first sign and concatenation followed by reduction. A strict order achieves all three at once.

Use centers \(c_i=(i,V_i,0)\) for \(i=0,1,2\), \(V=(0,-1,0)\), in lexicographic order on \(\mathbb Z^2\times\mathbb Q\). On a common countable subset containing the centers take decreasing involutions \(F_i\) fixing \(c_i\), acting by point reflection about \(c_i\) on the first two coordinates, with this property:
\[
 F_{i_{n-1}}\cdots F_{i_1}(c_{i_0})\ne c_{i_n}
 \quad(n\ge1,\ i_{j-1}\ne i_j).                                  \tag{31}
\]
For \(n=1\) the product is empty. Here is an elementary construction. Begin with only the three centers and the three fixed pairs \(F_i(c_i)=c_i\). Process points in order of creation, filling each still missing image \(F_i(x)\) by a fresh point \(y\) and setting \(F_i(y)=x\). Use the prescribed first two coordinates. For the last coordinate there is an open interval of choices maintaining a decreasing partial map. In fact only earlier inputs with the same first two coordinates as \(x\) constrain this choice, giving the reversed gap between their images, with unbounded end gaps allowed. Since the map is its own inverse, the constraints at the new input \(y\) against old pairs are identical. The pair \(x,y\) itself is reversed automatically. One can always avoid the finite set of used last coordinates. Thus the union defines all three maps. The nonloop pairs grow three disjoint trees from the centers. In (31) any nonempty sequence of reflections starts away from the center, never immediately reverses and cannot reach a center again. This proves (31).

Give each hidden vertex of the unfolded tree a copy of this ordered set, with order reversed at negative vertices. Identify copies across a color \(i\) edge by \(F_i\), an order isomorphism with these conventions. Since the graph is a tree this identifies all copies consistently. An edge of color \(i\) has value \(c_i\) as seen from either endpoint. Equation (31) makes any two distinct edges strictly ordered. Whether a path ascends from its initial edge to its final edge depends only on the word and first sign. Exchanging all hidden signs reverses that decision. Reversing a path does so too.

More explicitly, if \(\sigma_j=\pm1\) is the sign of the vertex at turn \(j\), the primary difference is
\[
 S=\sum_{j=1}^n\sigma_j(i_j-i_{j-1}).                             \tag{32}
\]
The secondary difference replaces \(i\) by \(V_i\). Indeed in common coordinates the first two axes at successive vertices have alternating directions by reflection. Both differences add along any path, including a path with reversals. An ascending path has \(S\ge0\). A concatenation of ascending paths joined at the same edge, even after reducing to the unique tree path, is ascending and nonempty. Thus its colors alone recover its first sign. The last coordinate is needed only for strictness when both differences vanish.

### Random colors recorded in a finite state

In this section colors in the ordering are newly assigned colors. The original template colors remain as fixed labels of the core edges. Given a positive integer \(J\), we describe extra frames on markers with the following properties.

* On every pair of unfolded core paths of at most \(J\) turns starting at a common edge, conditional on its new color, the other two colors at each newly encountered hidden vertex are assigned by an independent fair permutation.
* Each port has an independent sign bit determining which class of the bipartition of the core is taken as positive. This bit stays fixed in that core traversal.
* A fixed path from one marker port to another, specified by actual edges independently of new colors and signs, transports the starting marker's frames bijectively to the terminal marker's frames. Reversal inverts the transport, and erasing a backtrack leaves it unchanged.

For a finite construction, take the set of words of length at most \(2J+2\) in the three original edge labels, with no equal consecutive letters. For each label the operation of appending it with cancellation of an equal final letter, fixing the boundary words where extension would exceed the limit, is a permutation of order two. In the finite group generated by the three permutations, no nonempty reduced product of length at most \(2J+2\) is the identity, by applying it to the empty word in traversal order.

A state at an edge records a group cursor at its original \(+\) end, a table of fair bits indexed by the group, the new color of this edge, and a sign bit. Multiply the cursor on the right by the generator of the edge to get the cursor at its other end. At a hidden vertex use the cursor bit to decide whether its cyclic order of original edge labels is sent to the same or the reverse cyclic order of the new colors. One known edge color therefore specifies the other two. On turning to a new edge retain this vertex cursor, converting to the cursor at the new edge's original \(+\) end if needed. Retain both the table and the sign bit. Every turn is invertible and consecutive decisions in the same unfolded tree are consistent. Distinct hidden vertices in the union of the two paths have distinct cursors since their joining reduced path has length at most \(2J+2\). This proves the stated independence with a uniform cursor and independent table. Even on longer paths the labeling extends consistently to the unfolded tree by the unique paths there.

At each marker use one common uniform new color for all four ports and independent uniform cursor, table and sign data for each port. Transport the active port state as above and set the terminal common color to the color of the final edge. Send inactive data to the other three ports in increasing order of port indices at both ends. This is a bijection for each fixed path, since the final color determines the old common color by reversal of the active state. If the next traversal starts at that same arriving port, the active state continues without any change, and the inactive data keep their order among the complementary ports. Thus reducing any number of such traversals to a single tree path preserves the terminal frame as well as the terminal marker.

### The length law

For a probability \(l=(l_n)_{n\ge1}\) on positive integers, assign to a port the symmetric excursion law with length \(n\) of probability \(l_n\), either first hidden side uniformly, then either forward edge uniformly at each turn. The unsigned new color word has two choices per turn. The **ascending law** doubles the symmetric weights on ascending paths and discards the others. Given \(n\) this still gives each unsigned word probability \(2^{-n}\), by (31). Similarly define the descending law. A simultaneous interchange of the hidden signs interchanges these laws.

On the unfolded tree from a common initial edge with uniform new color, draw two independent ascending paths for this law in that same coloring. Let \(K_n(l)\), \(n\ge0\), be the probabilities of the distance between their terminal edges in turns. This depends only on the color and sign rules since a cubic tree with distinct edge colors at each vertex is determined up to a rooted isomorphism by the initial edge color and the choice of its positive end. The same length law results from two descending paths. Their agreement probability is
\[
                  m=K_0(l)=\sum_{n\ge1}l_n^2/2^n .
\]
Use \(\theta=.02727\) and choose \(l\) to satisfy
\[
         l_n=\omega G_n+\theta K_n(l)\quad(n\ge1),\qquad
                 \omega=1-\theta(1-m).                             \tag{33}
\]
In other words, with probability \(\theta\) propose the pair distance, using a fresh draw from \(G\) at zero, and otherwise use \(G\). This map contracts total variation by \(2\theta\) by coupling the two input lengths. It has a unique fixed point, since the probability simplex is complete in the sum norm (coordinate limits of a Cauchy sequence retain mass by uniform smallness of the tails). The second moment is finite. Iteration starting at \(G\) gives second moments bounded by the geometric second moment plus \(4\theta\) times the previous second moment, since the distance is at most the sum of lengths. Pass to the limit on finite partial sums. Appendix B will show \(.2128<m<.2134\).

Choose rational probability laws \(l^J\) supported on \(1,\ldots,J\) tending to \(l\) in the norm \(\sum_n(1+n^2)|l_n^J-l_n|\). One may truncate by moving the tail to 1 and then approximate on the finite simplex. Then \(K(l^J)\to K(l)\) in the analogous norm including zero. Indeed, in the difference of the two product laws change one factor at a time and bound the weight by \(1+2n^2+2n'^2\) at input lengths \(n,n'\). We only use the finite rational walks at fixed \(J\).

### Pairing and stationarity

A state consists of a marker and its frame. Take two ascending excursions with length law \(l^J\). Choose the initial port uniformly. At the middle marker, if the arriving port is \(i\), choose the next port \(j\) with probability
\[
           \frac{1/4-\beta{\bf1}_{i=j}}{r},\qquad
                    \beta=.0532,\quad r=1-\beta .
\]
Call the paired kernel \(U_J\). It is doubly stochastic. Reversing paths replaces ascending by descending, preserves individual path weights \(l^J_n/2^n\), and inverts frame transport. From a specified port the descending weights sum to one. Since the port transition is symmetric stochastic, the reversed construction with uniform first port and descending excursions is exactly the transpose. In particular a stationary paired step has a uniform middle framed marker, a uniform arriving port there and the displayed conditional law for the next port. Given those data the two paths viewed from the middle are independent, the preceding one descending and the following one ascending.

To relate paired samples to (33), we record one consequence of recoloring. At a uniform marker pick a uniform port and a uniform frame, then draw two independent paths in the **same** direction (both ascending, or both descending) from that port. After forgetting the frames, the joint law of their terminal markers is uniform start followed by
\[
                  \sum_{n\ge0}K_n(l^J)P_n,\qquad P_0=I.             \tag{34}
\]
Indeed the initial port is a uniform core edge. Given the two unsigned words and initial color, the sign bit is fair. The independent color permutations give a uniform realization of the two paths with that relative position in the tree. In particular they may share an initial segment, or have opposite initial sides. Erasing the common segment and replacing two turns through a single fork by the direct turn there leaves the unique tree path between the endpoints. Its projection is uniform among oriented paths of its length with multiplicities. To check this counting fact, reverse the first part and keep the second part. For opposite sides the old root edge occupies a prescribed position in the path. At a fork the erased edge incident there is the unique third edge, and one may complete the erased stem by two choices at each subsequent hidden vertex. When one path is a prefix, the prescribed stem can again be added at the unused end with constant multiplicity. When both paths coincide, all such initial paths ending at a given edge have the same count at every edge. All choices refer to incidences, so projection cannot change the counts even if portions meet again in the finite core. The same argument applies in both directions. This proves (34).

## 8. Energy of the pair and the comparison contradiction

### Paying for the conditional variances

Give each framed marker a value \(y_{iF}\) in a test space. Write \(x_i=\operatorname{bar}_F y_{iF}\), \(P^J=\sum l_n^J P_n\),
\(u_i=\operatorname{bar}_{j\sim P^J_i}x_j\), \(z_i=[u_i,x_i]_{1/2}\),
\(q=Q_{P^J}(u,x)\), and \(s=\mathbb E_i d(u_i,x_i)^2\).
Let \(S(x)\) be the mean over initial markers, ports, frames and a fair choice of direction of the variance of the terminal \(x\)'s in that port and direction. Define \(S(z)\) similarly.

At each middle marker apply (A1) of proof.md. Its symmetric word law includes the initial uniform port, actual choice of first side and successive forward edges, independently of the frame. Conditional on all data except the four sign bits, each port has two equiprobable groups. Its bit interchanges them. For a specified path from the middle, the original \(y\)-entry to use is at the terminal framed marker, with the frame transported from the middle. Its barycenter over middle frames is exactly \(x\) at the terminal marker by the path bijection. Thus (A1) averaged over middle markers and the stationary description of §7 give
\[
 \tfrac r2 E_{U_J}(y)\ge A q-B S(x),\qquad
 A=.99872364,\qquad 0<B/A<.052560 .                                \tag{35}
\]
In fact the half-crossed cost in (A1) has port factor \(1-4\beta{\bf1}_{i=j}\), with both ports sampled uniformly before weighting. The actual paired step divides this by \(r\).

We use (33) with the two boundary lists \(u,x\). Approximation by \(l^J,K(l^J)\) incurs at most \(o_J(1)(q+s)\) error in the cross costs, uniformly in graph size and placement. To see this, \(Q_{P_n}(u,x)\le2s+2n^2 E_{P_1}(x)\). One can visit the marker of each intermediate edge, using the same port again to continue. Each turn in a uniform length-\(n\) path has the \(P_1\) marginal, since uniformity of an oriented edge is preserved by a forward turn, with two equally likely predecessors. Apply path Cauchy. Also \(l^J_1 E_{P_1}(x)\le 2q+2s\), and \(l^J_1\to l_1>0\). The two weighted norm limits prove the error bound.

Let \(Y\) be the full lifted list restored from \(z\) as in (29), with no extra frames. By (34) and (30) the cross cost between \(u,x\) for the pair kernel including length zero is at least \(2S(z)+s/2\). Indeed, within each initial port and direction the two terminal marker draws are independent, and the terminal marginal is uniform overall. Length zero contributes \(K_0(l^J)s\). Thus from (33) and (29),
\[
 q\ge \omega\left(\frac{2C(Y)}{A_0 D}+\lambda s\right)
       +\theta\big(2S(z)+(1/2-m)s\big)-o_J(1)(q+s).                 \tag{36}
\]
The variance comparison after (25) gives \(\sqrt{S(x)}\le\sqrt{S(z)}+\sqrt s/2\) by coupling the same terminal marker and using the uniform marginal. Hence for \(\epsilon=.0362\),
\[
 S(z)\ge (1-\epsilon)S(x)+(1-1/\epsilon)s/4 .
\]
Here \(2\theta(1-\epsilon)>.052560\), and using \(.2128<m<.2134\),
\[
 \omega\lambda+\theta(1-m-1/(2\epsilon))
 >(1-.79\theta)\cdot .36548+\theta(.78-1/(2\epsilon))>.002 .
\]
These estimates absorb the \(S(x)\) and \(s\) terms. For the error in \(q\), note that \(S(x)\le q\) by testing each group at the entire row center, so (35) gives \(q\le r E_{U_J}(y)/(2(A-B))\). We conclude
\[
 (1+o_J(1))\tfrac12 E_{U_J}(y)
 \ \ge\ \frac{A\omega}r\frac{2C(Y)}{A_0D}
 \ \ge\ 4g_1 E_H(\bar Y),\qquad
 g_1=\frac{gA\omega}r>4.68557 .                                    \tag{37}
\]
The last arithmetic uses \(g>4.53942\) and \(m>.2128\).

### Passing back to the physical sites

For \(T\) paired steps let \(K_T\) start at a physical site, choose a uniform one of its six marker representatives with an independent uniform frame, run \(U_J^T\) and project the terminal representative to its physical site. The transpose uses the transposed paired walk, by equal fiber sizes. In proof.md Appendix B we prove for both directions the row entropy bound
\[
       2T h_J+O_J(\log(T+1)),\qquad \lim_{J\to\infty} h_J<4.24878 .  \tag{38}
\]
Use the symmetric physical kernel
\[
                   P=\tfrac12 H+\tfrac14 K_T+\tfrac14 K_T^\top .
\]
It is stochastic with a fixed common denominator for fixed \(J,T\). By revealing the mixture tag, its row entropies are at most \(T h_J+O_J(\log(T+1))\). Under the assumed absence of a comparison family, apply (21) with \(M\to\infty\) and \(J,T\) fixed. Taking placements \(f\) and dividing all distances in the homogeneous inequalities by the original root variance gives
\[
 v(f)=1,\qquad L E_P(f)\le 4T h_J+O_J(\log(T+1))+o_M(1).           \tag{39}
\]

Let \(f^0\) copy \(f\) on framed representatives, and \(f^{\rm all}\) copy it on the entire template lift without extra frames. We have \(E_H(f)=O_{J,T}(1/L)\), \(E_{K_T}(f)=E_{U_J^T}(f^0)\), and \(E_{U_J}(f^0)=O_{J,T}(1/L)\). Indeed each step connects representatives by at most \(O(J+1)\) lifted sides, traversing marker pairs, active and hidden triangles. Each side can be used by only a bounded number of such starts and paths at fixed \(J\), since degrees and frame counts are bounded there. Apply path Cauchy and use that \(f^{\rm all}\) has lifted one-turn energy \(E_H(f)\).

Apply (26) to get a list \(y\) on framed markers with \(\|y-f^0\|_2^2+E_{U_J}(y)=O_{J,T}(1/L)\). Use (37) with this \(y\), taking \(J\) sufficiently large. Averaging over frames shows the same mean square closeness of \(x\) to the copies on representatives, and \(q=O_{J,T}(1/L)\) by (35). The displacement \(s\) is at most \(E_{P^J}(x)=O_{J,T}(1/L)\) by the bounded path argument applied to the copies and the mean square closeness at both endpoints. Thus \(z\) too has that closeness. By (37), \(C(Y)/A_0=O_{J,T}(1/L)\). Every lifted site is a bounded number of sides from a representative. Compare \(Y\) there to \(f^{\rm all}\) by following such a path in \(Y\), comparing at the representative and retracing in \(f^{\rm all}\). Bounded multiplicity again gives \(\|Y-f^{\rm all}\|_2=o_M(1)\), since collapsed sides have zero length in \(Y\). Thus by (25) we have \(v(\bar Y)=1+o_M(1)\).

Combining (26), (37) and (23) yields
\[
 L E_P(f)\ge\tfrac L2 E_{U_J^T}(f^0)
 \ge \frac{T}{1+1/T}\frac{4g_1}{1+o_J(1)}\ \gamma\,(1+o_M(1)).
\]
Comparing with (39), take limits first in \(M\), then \(T\), then \(J\). This would imply \(4.68557\gamma\le4.24878\), contradicting \(\gamma>.90679\) in §5. This proves the comparison claim subject to the hand calculation of (38) in Appendix B.
