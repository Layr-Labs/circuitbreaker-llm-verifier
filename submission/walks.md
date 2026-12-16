# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=\frac{52003}{156000}\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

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

The remainder of the proof turns (17) into the graph family. The leading
constant is determined by a walk with correlated consecutive paths.
A finite-field equation relates each word to an auxiliary state. A reversible
update at each endpoint permits repeated use of the same state space. The equation
saves bits in a replacement graph. We will show
that if the graph family were unavailable, those savings would be
incompatible with (17).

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

Use \(c=\frac{52003}{156000}\), \(\rho=\frac{577}{5000000}\). We have
\((3c)^2(1-\rho)<1\). Choose \(A,k\) large and \(\epsilon>0\) small,
then the chunk size \(t\) as in §1 and finally \(b\) a sufficiently
large multiple of \(t\), all fixed, keeping
\[
 (1-\rho)\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}
 {(1-\epsilon)(1-2/\sqrt k)}\right]^2<1.
\]
For the first choices omit \(1+2^{kt}/(kb)\) and keep strict slack.
There is no need for a numerical bound on the threshold for \(t\).
Suppose the circuit hypothesis of the claim holds along an unbounded
sequence of actual lengths. For the resulting \(H\) the ratio
\(L/\log_2 m=\log_2 M/\log_2 m\) tends to one by the lower count of bank
leaves and the upper count (12). Thus (17)–(18) give, eventually,
\[
                        L E_H\ge(1-\rho)v                         \tag{22a}
\]
for every placement. Suppose for a contradiction that there is no
comparison family. We will apply (21) to a kernel on these \(M\) sites
specified before choosing the placement. All logarithms are binary.

## 6. Stopped paths and a reversible update

We will construct a kernel of low row entropy. Its central part consists of two longer terminal words with fourteen shorter words between them. The state carried from word to word saves five bits at each join. For the energy, one must estimate the loss in row variance due to the restriction, then control propagation of this loss. The exterior portions of the kernel will absorb all error terms with the coefficients they receive in the lower bound.

Symbols for the walk in §§6–8 are local. Use the following two triples of radius, time cap and number of free final signs,
\[
                 (r,N,s)=(14,76,1),\qquad (18,96,5).
\]
Refer to these as the interior and terminal choices, respectively, and use a prime on quantities of the second choice when distinguishing them. We use \(M\) for the number of sites and \(\gamma=1-\rho\). All small errors tend to zero as \(M\to\infty\) with the walk parameters fixed, except where we explicitly take a large fixed number of blocks.

### Reduced words and effective lengths

Reduce a path using a stack of signed moves with their departure and landing slots. From an empty stack append. Otherwise turning at the other slot appends, turning at the landing slot in opposite direction to the last sign deletes the last move, and repeating that sign at the landing slot reverses the last retained sign, keeping its departure slot. Two equal turns in a triple equal one opposite turn, and two opposite turns cancel. Both rules preserve the endpoint also at singletons. At positive length the next operation appends, changes the last sign, or deletes, with probabilities \(1/2,1/4,1/4\). From zero it appends. At a fixed start and conditional on length \(r\), the reduced word is uniform on a label set of size
\[
                      k(0)=1,\qquad k(r)=2^{r+1}\quad(r>0).
\]
Indeed the first move takes two bits and successive moves one sign each, always using the other slot. At any fixed length appending has a constant number of choices, sign change is bijective, and deletion has constant preimage count. This proves uniformity by induction even when conditioning on the entire operation pattern. Reversal bijects words with their reverse words at the landing sites, including their incident slots and reversed signs. These statements use labeled moves even when endpoints coincide. The conclusion remains true for a random number of steps chosen independently of the moves.

Write \(K_j\) for the resulting uniform kernel at length \(j\). A radial mixture chooses a length independently and uses \(K_j\). The one-step calculation shows
\[
 K_0=I,\quad K_1=H,\quad K_j H=\tfrac12 K_{j+1}+\tfrac14 K_j+\tfrac14 K_{j-1}
                       \quad(j>0).
\]
In particular \(K_j\) is a polynomial in \(H\) of degree \(j\), with value one at one and derivative there
\[
                      d_j=4j-6+6\cdot2^{-j}.                     \tag{23}
\]
Indeed \(d_0=0,d_1=1\) and the expected increment is one by the displayed recurrence. For any radial mixture \(U\), its effective length \(d(U)\) is the corresponding mean of \(d_j\).

A product of radial mixtures is radial, with effective lengths adding. To justify this even when the sites have extra identifications, first use the infinite graph formed by giving a root two triangles with fresh sites, and extending each new site's other slot by a triangle with two more fresh sites, indefinitely. Its reduced words from the root correspond bijectively to sites. The root-preserving symmetries act transitively at each length by exchanging the root slots and permuting the two children in each construction step. The product walk there has uniform endpoint conditional on final radius. The resulting polynomial identity holds formally, since the \(K_j\) have distinct degrees and disjoint nonempty row supports from the root. It therefore holds on the supplied graph by the recurrence, and derivatives add. We can always sample a product by taking the final radial length law from the infinite graph and using a uniform word of that length on the supplied graph. In particular, from a current length \(j\), a \(K_i\) move increases the conditional mean effective length by \(d_i\).

### Capped hitting

Run \(H\) from a site up to the first hit of reduced length \(r\) or time \(N\), whichever comes first. Denote this stopping time by \(\sigma\), with a hit at the cap counted as success. Use
\[
 p=\Pr(\text{success}),\quad \delta=1-p,\quad
 t\sim(N-\sigma\mid\text{success}),\quad C_r=\mathbb E H^t .
\]
The successful endpoint uses \(K_r\) independently of the time by the operation-pattern calculation. The conditional failure kernel \(F_r\) is radial. Summing the mean increments in (23) up to the cap, with the increment at step \(j+1\) counted when \(\sigma>j\), gives
\[
                 n=\mathbb E\sigma=N-p\mathbb E t
                     =p d_r+\delta d(F_r).                       \tag{24}
\]

Here is the finite arithmetic for these laws. Start a vector \(v\) of length \(r\) with 1 at zero and zeros elsewhere. At each \(k=1,\ldots,N\) form a zero vector \(w\) of length \(r+1\), add \(4v_0\) at position 1 and for each \(i=1,\ldots,r-1\) add \(2v_i,v_i,v_i\) at positions \(i+1,i,i-1\), respectively. Record \(a_k=4^{N-k}w_r\) and set \(v=(w_0,\ldots,w_{r-1})\). This counts the four choices at each ordinary step with a free continuation after success. Thus with \(A=\sum_k a_k\),
\[
 p=A/4^N,\qquad \Pr(t=N-k)=a_k/A,\qquad
 F_r=\sum_{i<r}\frac{v_i}{4^N-A}K_i.
\]
Both success and failure have positive probability. We use \(C_0\) to denote the interior choice \(C_{14}\) and \(C'=C_{18}\) for the terminal choice.

### Labels and transitions

Number the two slots of each site by bits and use consistent signed turns in each triple, with the two labeled directions even for singletons. Use the fields of sizes 128 and 32, available by transfer.md §1, with fixed binary bases. A state consists of \(x\in\mathbb F_{128}\) and \(y\in\mathbb F_{32}\). For either radius let \(X\in\mathbb F_{128}\) encode the departure slot and first six signs in that order. Let \(V\in\mathbb F_{32}\) encode signs two through six, \(Z\in\mathbb F_{32}\) signs seven and eight padded by three zeros, and \(Y\in\mathbb F_{32}\) signs nine through thirteen. If \(\pi\) projects onto the first five bits, set
\[
                  L_x=Y+\pi(xX)+VZ .                             \tag{25}
\]
Given the state, choose uniformly subject to \(L_x=y\). The slot and first eight signs are free, \(Y\) is determined and the remaining \(s\) signs are free. Each word occurs under exactly one \(y\) per slope \(x\). In particular a uniform state gives a uniform word.

The interior space has a uniform state at each site and an independent interior time label with law \(t\) at radius 14. A time law is implemented by uniform copies with multiplicities \(a_k\). The exterior space has only a terminal time label per site with the corresponding law at radius 18. Both spaces have the uniform law on their copies. All transitions ignore the old time and choose a fresh independent time at the arrival.

* On the interior space, \(S\) uses a restricted interior word, retains \(x\), and sets \(y\) on arrival to the label of the reversed word there. Reversing restores the input state, so the kernel is symmetric, including the independent time refresh.
* The transition \(T\) from the interior to the exterior uses a restricted terminal word and forgets the state. The reverse \(T^*\) uses an unrestricted terminal word and a uniform independent slope, setting the arrival \(y\) by the label of the reversed word. Indeed the stationary law gives the same weight to each oriented word and slope before the time labels, and reversal is bijective.

Let \(h=14\). Write \(R\) for the site kernel of \(T^*S^hT\), initializing the exterior time uniformly and forgetting the final time. It is symmetric, and its time labels do not affect any word choice.

## 7. A lower bound on the central energy

### A geometric estimate for the iterates

Take a finite reversible kernel \(S\) and write
\[
 F(x,y)=\mathbb E_{i\to j}d(x_i,y_j)^2,\quad Bx=\operatorname{bar}_S x,\quad
 p(x)=F(Bx,x).
\]
Suppose \(T\) is any transition from the same stationary space to an exterior space, with reverse \(T^*\). Place its exterior at \(z\) and the stationary space at \(x_0\). Define
\[
 y_0=\operatorname{bar}_T z,\quad
 J=F(x_0,x_0),\quad \eta=J-p(x_0),\quad
 J'=\mathbb E_{i\xrightarrow{T}j}d(x_{0,i},z_j)^2,\quad
 \eta'=J'-\mathbb E_{i\xrightarrow{T}j}d(y_{0,i},z_j)^2.
\]
Here \(m=h/2=7\), and all norms are root mean square distances with respect to the corresponding stationary law. Set \(x_j=B^jx_0,y_j=B^jy_0\), \(r_j=\sqrt{p(x_j)},s_j=\sqrt{p(y_j)}\). Using the variance inequality as in (20) from both ends of the chain \(T^*S^{2m}T\) gives
\[
 E_{T^*S^{2m}T}(z)\ge 2(J'-\eta')+2\sum_{0\le j<m}s_j^2.
\]

We first give the quadrilateral and decay estimates needed below.
For arbitrary four points the sum of the squares of the four sides minus the sum
of the squares of the diagonals is at least the squared difference of the lengths
of either pair of opposite sides. To see this, denote that pair of lengths by
\(a,b\). Subdivide the two sides into \(m,n\) equal parts respectively, oriented
so that matching endpoints are joined by the other two sides. Sum the ordinary
quadrilateral inequality over all \(mn\) choices of one subsegment on each side.
The signed cross terms telescope in each index. The sum of the squares of the two
original diagonals minus the sum of the squares of the other two original sides is
at most \(na^2/m+mb^2/n\). Taking the infimum over positive integers gives \(2ab\),
also when a length vanishes. The ordinary inequality itself follows from applying
midpoint convexity to one diagonal and the squared two-segment bound to the other.

In particular, by Cauchy on the opposite sides, for any lists
\[
 \begin{split}
 F(a,c)-F(b,c)\le{}& F(a,d')-F(b,d')
      +\|a-b\|_2^2+\|c-d'\|_2^2\\
 &-\big(\sqrt{F(a,d')}-\sqrt{F(b,c)}\big)^2.\tag{26}
 \end{split}
\]
All expectations use the same edge in this calculation. By rowwise variance,
\(F(a,c)\ge F(Bc,c)+\|a-Bc\|_2^2\). In particular
\(p_{g-1}-p_g\ge\|f^{g+1}-f^{g-1}\|_2^2\) by symmetry.

Here \(f^0=x_0,\ f^{g+1}=Bf^g,\ p_g=p(f^g)\), so \(p_0=J-\eta\). Assume \(J>0\) and set \(t=\eta/J\) temporarily.

For \(g\ge2\) apply (26) with \((a,b,c,d')=(f^{g-1},f^{g+1},f^g,f^{g-2})\).
The first difference on the right cancels at least \(\|a-b\|_2^2\) by rowwise
variance. Thus
\[
 p_{g-1}-p_g
 \le p_{g-2}-p_{g-1}
       -(\sqrt{p_{g-2}}-\sqrt{p_g})^2.
\]
Equivalently \(p_{g-1}\le\sqrt{p_{g-2}p_g}\).

Write \(B_1=F(f^1,f^1)\) and \(\zeta=\|f^1-f^0\|_2^2\le\eta\).
Applying (26) with \((a,b,c,d')=(f^0,f^1,f^1,f^0)\) gives
\(p_0-B_1\le J-p_0+2\zeta-(\sqrt J-\sqrt{B_1})^2\).
The choice \((f^1,f^2,f^1,f^0)\), cancelling by variance as above, gives
\(B_1-p_1\le \zeta-(\sqrt{p_0}-\sqrt{p_1})^2\).
Hence
\[
 \sqrt{JB_1}\ge p_0-\zeta,\qquad
 2\sqrt{p_0p_1}\ge B_1+p_0-\zeta.
\]
If \(t<1/2\), the second right side is at least
\((p_0-\eta)^2/J+p_0-\eta=2p_0(1-2t)\).
Log convexity then yields
\[
 p_g\ge p_0(1-2t)^{2g}\quad(g\ge0).
\]

### A tangent allowing different terminal words

For \(\eta_j=F(x_j,x_j)-r_j^2\) and \(\delta_j=\|x_j-y_j\|\) the refined quadrilateral gives
\[
 \eta_j\le \eta-\sum_{i=1}^j(r_i-r_{i-1})^2,\qquad
 \delta_j^2\le\eta'-\sum_{i<j}(r_i-s_i)^2.
\]
Indeed \(F(Bx,Bx)\le p(Bx)+\|Bx-x\|^2-(\sqrt{p(x)}-\sqrt{p(Bx)})^2\) and \(\|Bx-x\|^2\le F(x,x)-p(x)\). Applying the same quadrilateral with diagonals \((Bx,y),(By,x)\), then the variance inequality twice, gives \(\|Bx-By\|^2\le \|x-y\|^2-(\sqrt{p(x)}-\sqrt{p(y)})^2\). Start with \(\delta_0^2\le\eta'\).

Fix \(\alpha=117/100,\ \theta=1/125,\ \lambda=1-2\theta\). We claim
\[
 2r_js_j\ge [2-\alpha(1-\lambda)^2]r_j^2-
                 (1+\lambda)(\alpha\lambda\eta_j+\delta_j^2/\alpha). \tag{27}
\]
Write \(x=x_j,y=y_j,w=[x,y]_{1/\alpha}\). The product form of the refined quadrilateral (diagonals \((Bx,x),(x,w)\)) gives
\[
 2\sqrt{F(x,x)F(Bx,w)}
 \ge p(x)+F(x,w)-\|x-Bx\|^2-\delta_j^2/\alpha^2
 \ge 2r_j^2-\eta_j-\delta_j^2/\alpha^2.
\]
Here \(F(x,w)\ge p(x)\) by symmetry and minimization. So \(F(Bx,w)\ge \lambda(2r_j^2-\eta_j-\delta_j^2/\alpha^2)-\lambda^2F(x,x)\).
By squared segment convexity,
\[
 F(Bx,y)\ge \alpha F(Bx,w)-(\alpha-1)p(x)+(1-1/\alpha)\delta_j^2.
\]
The quadrilateral with diagonals \((Bx,y),(By,x)\) and cancellation from \(F(By,x)\ge p(x)+\|Bx-By\|^2\) give
\(s_j^2\ge F(Bx,y)-\delta_j^2+(r_j-s_j)^2\). Substitution proves (27).

Put \(u=1-\alpha(1-\lambda)>0\), and set
\[
 a_j=u\lambda^{2(m-1-j)},\quad b_j=\sum_{k=j}^{m-1}a_k,
 \quad c_j=u+\alpha\lambda(1-\lambda)a_j,\qquad b_m=0.
\]
Define the convex quadratic
\[
 G(r)=\sum_{j=0}^{m-1}c_jr_j^2+
 \alpha\lambda(1+\lambda)\sum_{j=1}^{m-1}b_j(r_j-r_{j-1})^2.
\]
Multiply (27) by \(a_j\), sum and apply both decrement estimates. Completing squares in the terms containing \(s_j\) gives
\[
 \sum s_j^2\ge G(r)-D\eta-E\eta',\quad
 D=\alpha\lambda(1+\lambda)b_0,\qquad E=(1+\lambda)b_0/\alpha .
\]
Explicitly the coefficient of \(s_j^2\) in the completed square is \(1+V_j\), where \(V_j=(1+\lambda)b_{j+1}/\alpha\). The square is centered at \(u r_j\), since \(a_j+V_j=u(1+V_j)\), and the residual coefficient of \(r_j^2\) is \(a_j[2-\alpha(1-\lambda)^2]+V_j-u^2(1+V_j)=c_j\).

Write \(v_j=\lambda^j\). The derivative of \(G\) at \(v\) in coordinate \(j\ge1\) is \(2u^2v_j\) because
\(c_j-\alpha(1-\lambda^2)(b_j-\lambda b_{j+1})=u^2\).
The preceding log convexity estimate for \(S\) starting at \(x_0\) gives
\(r_j\ge r_0(1-2\eta/J)_+^j\) for \(j\ge1\) when \(J>0\). At \(\eta/J\ge1/2\) this uses nonnegativity only. Take the tangent of \(G\) at \(r_0v\), then the tangent of \((1-2t)_+^j\) at \(t=\theta\). Use \(r_0^2=J-\eta\) and \((1-t)(t-\theta)\le(1-\theta)(t-\theta)\). With
\[
 C=G(v),\quad W=4u^2(1-\theta)\sum_{j=1}^{m-1}j\lambda^{2j-1}
\]
one obtains \(G(r)\ge(C+W\theta)J-(C+W)\eta\), also clear at \(J=0\). Thus
\[
 E_{T^*S^{2m}T}(z)\ge A J+2J'-B_*\eta-Z\eta',\qquad
 A=2(C+W\theta),\ B_*=2(C+W+D),\ Z=2(1+E).                 \tag{28}
\]

### A defect inequality

For a probability law \(\mu\) let \(W(\mu)\) be its independent pair energy and \(D(\mu)=W(\mu)-2v(\mu)\ge0\), by the variance inequality. Extend both \(W,D\) homogeneously of degree two to finite positive measures and by zero to zero. The appendix to proof.md proves
\[
                     D(\mu+\nu)\ge D(\mu)+D(\nu).                  \tag{29}
\]

### Stopped energies

From now on consider a placement \(z\) of the sites in units where
\(v(z)/L\to1\) and \(E_H(z)\) is bounded. Such a placement will be obtained in §8 by rescaling, which leaves the metric inequalities unchanged. Define for every radial walk \(U\)
\[
                       u_U=E_U(z)-d(U)\gamma .
\]
We allow these quantities to be signed. Put \(y^0=z\), \(y^{j+1}=B_H y^j\). All iterates used are at bounded root mean square distance from \(z\). Indeed the first step is bounded by the root energy and all subsequent two-step displacements are bounded by property 1 in §4, through any fixed number of steps. The same holds for midpoints, so their variances divided by \(L\) tend to one. By (19) and (22a), the corresponding \(q_j\) are at least \(\gamma-o(1)\). In particular \(u_H\ge-o(1)\).

On the interior and exterior copies place the point \(y_i^t\) at site \(i\) with the time of the corresponding copy. Use these as the two lists in (28) and denote the left side there by \(\mathcal E\). For either triple write \(J_r,\eta_r\) for the corresponding \(J,\eta\) or \(J',\eta'\). Thus \(J_r\) uses the independent **interior** time at the starting site as anchor in both cases. Its endpoint has the unrestricted success law from that site because the state is uniform.

For a start \(i\) take the law \(\mu_i\) of \(y^{N-\sigma}\) at the stopped site. With \(\nu_i,\psi_i\) the success and failure laws, \(\mu_i=p\nu_i+\delta\psi_i\). Here \(\nu_i\) uses \(K_r\) and its independent time, while \(\psi_i\) uses \(F_r\) on \(z\). Write \(v,W,D\) of row laws for their uniform averages over \(i\). Then
\[
 v(\mu)\ge n\gamma-o(1),\qquad
 W(\mu)\le 2n\gamma+u_{H^{2N}}+o(1),\qquad
 p^2D(\nu)\le D(\mu)\le u_{H^{2N}}+o(1).                       \tag{30}
\]
For the first bound fix any test point for each starting site. At time \(k<N\) before stopping, the expected squared distance from this point to \(y^{N-k-1}\) at the next site is at least its squared distance to \(y^{N-k}\) at the current site plus the current row variance. On the event \(\sigma>k\) the current site is uniform when averaged over starts. Indeed the event depends only on the reduction operations and conditional on their pattern the word is uniform, with symmetric endpoint kernel. Thus the mean contribution is \(\Pr(\sigma>k)q_{N-k-1}\). Sum and take the test points to be the row barycenters. For the second bound split a stationary \(2N\)-step path at its middle into two independent \(N\)-step walks conditional on that site. Stop both from the middle. Conditional on the stopped histories, the remaining paths have ordinary independent steps. Peel these remaining steps at both ends using the variance inequality. Each stopped site is uniform conditional on its stopping time, so the subtracted contribution is at least \(2(N-n)\gamma-o(1)\), leaving the indicated pair energy. The last bounds follow from (29) and the first two.

### The pairs in a restricted row

Let \(\nu_{i,x,y}\) denote the success endpoint law conditioned by (25), with an independent endpoint time. For each \(i,x\), mixing uniformly over the 32 values of \(y\) restores \(\nu_i\). Thus (29) gives
\[
                  \mathbb E_{i,x,y}D(\nu_{i,x,y})\le32D(\nu).
\]
To bound the corresponding average \(W\), take two independent uniform words at the same start. Relative to this law, after conditioning both by a common uniform state, their density is
\[
                 32\Pr_x(L_x^{(1)}=L_x^{(2)}).
\]
Indeed each restriction has factor 32 and matching labels prescribe the common \(y\). For different \(X\)'s the density is one, since multiplication by a nonzero difference is bijective before projection.

For equal \(X\)'s and unequal \(Z\)'s the contribution to pair energy also equals the ordinary independent contribution **after averaging the starting site**. Fix the two continuations after the first six common signs, including the independent time labels. The common initial slot and uniform site form a uniform incidence. Conditional on any fixed first six signs, the incidence reached ready for the seventh sign is still uniform. Each signed turn permutes incidences, fixing singleton incidences, and switching to the other slot is also bijective. Thus the five bits \(V\) are uniform even given that resulting incidence, and the two endpoints with their assigned times now use only this incidence and the fixed continuations. The label condition is \(Y_1+Y_2=V(Z_1+Z_2)\), true for exactly one value of \(V\), cancelling the factor 32.

The ordinary probability of equal \((X,Z)\) is \(1/q\) for \(q=512\). Conditional on this event there are two independent tails of \(k=5+s\) signs after the common prefix. Their connecting kernel, from one endpoint to the other averaged over the uniform start, is
\[
             X_r=2^{-k}I+\sum_{j=0}^{k-1}2^{-1-j}K_{2(k-j)-1}.
\]
Indeed the first divergence after \(j\) common signs has probability \(2^{-1-j}\). Reversing one path, the two diverging turns combine to one, leaving the stated reduced length. The two remaining sign strings and the combined sign are independent fair bits. At fixed signs the incidence ready for the divergence is uniform, so the initial incidence of the connecting word is uniform by the same permutation argument. Identical tails leave length zero. These are formal reductions valid also at singletons.

Let \(W_X\) be the energy across \(X_r\) at two independent times of this radius. Put \(a_{14}=1/2, a_{18}=0\) locally. The restricted contribution on equal \((X,Z)\) is at least \((a_r\gamma-o(1))/q\). Indeed the factor 32 forces identical \(Y\), an event of probability \(1/32\), so the mass is restored and only the final \(s\) signs are independent. For radius 14 these single signs differ with probability \(1/2\). As above the connecting move then has law \(H\). At independent times, its energy is at least \(E_H\) on the list of pointwise barycenters over time by two applications of the variance inequality. This list is at bounded root mean square distance from \(z\), so (22a) applies. For radius 18 use nonnegativity. Therefore
\[
 \mathbb E_{i,x,y}W(\nu_{i,x,y})\ge W(\nu)-(W_X-a_r\gamma)/q-o(1),\qquad
 \eta_r\le J_r-\tfrac12 W(\nu)+16D(\nu)+(W_X-a_r\gamma)/(2q)+o(1).                \tag{31}
\]
The second inequality uses \(2v=W-D\) on the restricted rows.

### Including the failed paths

Write \(W_{\nu\psi}\) for pair energy of an independent success and failure from a common site. Expanding \(W(\mu)\) in (30) before using its defect bound gives
\[
 p^2[W(\nu)-32D(\nu)]
 \ge 2n\gamma-31u_{H^{2N}}-2p\delta W_{\nu\psi}-\delta^2W(\psi)-o(1).
\]
In fact \(W(\mu)=2v(\mu)+D(\mu)\), recovering one copy of the defect. We also have
\[
\begin{aligned}
 J_r&\le d_r\gamma+u_{C_0K_r C_r}+o(1),\\
 W_X&\le d(X_r)\gamma+u_{C_r X_r C_r}+o(1),\\
 W_{\nu\psi}&\le(d_r+d(F_r))\gamma+u_{C_r K_r F_r}+o(1),\\
 W(\psi)&=2d(F_r)\gamma+u_{F_r^2}.
\end{aligned}
\]
Indeed in each product the independent ordinary time portions can be peeled from the ends at a cost of at least \(\gamma-o(1)\) per step, as in (20). Condition on their lengths and use stationarity. All other factors are symmetric so reversing the first arm from a common site is valid. Effective lengths add by (23).

For the interior and terminal choices respectively take
\[
                (G,K)=(A,B_*)\quad\text{and}\quad (2,Z)
\]
from (28), in both cases with \(K>G\). Form the following five terms for **each** radius,
\[
\begin{array}{c|c}
 U_i & w_i\\ \hline
 C_0K_r C_r & K-G\\
 C_r X_r C_r & w_X=K/(2q)\\
 H^{2N} &31K/(2p^2)\\
 C_r K_r F_r &K\delta/p\\
 F_r^2 &K\delta^2/(2p^2).
\end{array}                                                     \tag{32}
\]
Inserting the estimates in (31) yields
\[
 GJ_r-K\eta_r
 \ge (Gd_r-w_X(d(X_r)-a_r))\gamma-\sum_{i\text{ for }r}w_i u_{U_i}-o(1).
\]
For the cancellation here use
\(n-p\delta(d_r+d(F_r))-\delta^2d(F_r)=p^2d_r\) by (24).
Thus (28) yields
\[
             \mathcal E+\sum_i w_i u_{U_i}
               \ge \gamma\sum_{r}(Gd_r-w_X(d(X_r)-a_r))-o(1).           \tag{33}
\]

## 8. The exterior portions and the contradiction

### A single kernel for the error terms

These kernels and all parameters are fixed before choosing the placement. Terminating decimals denote exact rational numbers. For the sum of the ten weights of (32) the arithmetic below gives
\(4243<\sum_i w_i<4244\). Add one more entry \(U_i=H\) with weight \(4245-\sum_i w_i\), preserving (33) since \(u_H\ge-o(1)\). Set
\[
 Q=\tfrac1{4245}\sum_i w_i U_i,\qquad
 B_0=\tfrac12(Q^{2122}+Q^{2123})C',\qquad P=B_0R B_0 .
\]
The radial factors commute, so \(P\) is symmetric. All kernels are rational with denominators bounded independently of \(M\). Indeed all probabilities come from fixed finite laws and fixed products or projections, even though some of the constants are large. Write \(\tau=d(Q)\), and
\[
                  \mu=d(B_0^2)=4245\tau+2\mathbb E t',
\]
where \(t'\) has the terminal time law.

### The distribution of the exterior length

Sample \(B_0^2\) as a single radial word with length \(D_0\). We give a bound on \(\operatorname{Var}(d_{D_0})\). In the infinite graph calculation each ordinary step has conditional variance of its effective length increment at most 11. At a positive length \(j\) the two nonzero possible increments are \(4-3\cdot2^{-j},-4+6\cdot2^{-j}\) with total probability \(3/4\), and at zero the increment is deterministic. The mean is one. A \(K_j\) step changes length by at most \(j\), hence has conditional variance of the effective increment at most \(16j^2\) by (23). A second bound is 313. The length reduction \(R\) from simple addition is zero unless the slots agree at the join, of probability at most \(1/2\). Then each sign cancels with probability half until a merge or exhaustion. Thus \(R\) is dominated there by \(2i+1\) with probabilities \(2^{-i-1}\) for \(i\ge0\), whence \(\mathbb E R^2\le17/2\) including the slot probability. By (23) the effective increment differs from \(4j\) by at most \(4R+6\), so its conditional variance is at most \((4\sqrt{17/2}+6)^2<313\).

For each \(U_i\) use mean \(\mu_i=d(U_i)\) and variance bound \(V_i\), adding the bounds over independent factors. Use \(\operatorname{Var}(t)+11\mathbb E t\) for \(\mathbb E H^t\) with any independent time law, including deterministic powers. For a mixture of \(K_j\) with length law \(J\), use \(\operatorname{Var}(d_J)+\mathbb E\min(16J^2,313)\). These bounds follow by conditioning on the time or length. Conditional mean increments are independent of the current length, so after subtracting their means the increments have zero pairwise correlations by successive conditioning. Choosing the mixture in \(Q\) independently at each step and allowing the two independent adjacent exponents gives
\[
 \operatorname{Var}(d_{D_0})
 \le\sum_i w_i\big(V_i+(\mu_i-\tau)^2\big)
       +\tau^2/2+2(\operatorname{Var}(t')+11\mathbb E t')=:V_* . \tag{34}
\]
Indeed the total number of \(Q\) steps has mean 4245 and variance \(1/2\).

For clarity the following are rational checks by substitution. Use \(j=0,\ldots,6\) in the \(a_j,b_j,c_j\) of §7, compute (28), and for each triple use (24) with the count recurrence, (23) for each finite length law and (32). Means and second moments of a variable taking values \(z_j\) with masses \(p_j\) use \(\sum p_j z_j,\sum p_j z_j^2\). Subtract the squared mean for its variance. Form (34) after the filler entry has been added. The table gives floors after multiplying by \(10^3\) (the weight sum in the first row excludes the filler).
\[
\begin{array}{c|r}
\text{quantity}&\lfloor 10^3\,\text{quantity}\rfloor\\ \hline
 \sum_{i\text{ in }(32)}w_i&4243622\\
 \tau&154358\\
 \mu&655325164\\
 V_*&8301726862\\
 \sum_r(Gd_r-w_X(d(X_r)-a_r))&818388
\end{array}
\]
In particular \(V_*<2882^2\), \(\mu<655326\), and the right side of (33) is at least \(818.29-o(1)\). The nearest integer to \(\mu/4\) is \(z_0=163831\). As \(0\le4D_0-d_{D_0}\le6\), the root mean square distance of \(D_0\) from \(z_0\) is at most \((2882+8)/4=722.5\). Hence
\[
             p_0=\Pr(D_0\le10)\le722.5^2/(z_0-10)^2<1/40000.
\]

### Counting consecutive blocks

Take a large fixed integer \(l\) and consider \(P^l=B_0 R (B_0^2 R)^{l-1}B_0\). We bound the row entropy from every fixed origin. Call an occurrence of \(R\) a block. The two separate exterior ends can be described with bounded cost independent of \(l,M\), by their lengths and uniform words. For every block the first terminal word in \(T^*\) is unrestricted. Then choose the seven-bit slope, the fourteen restricted interior words and the restricted terminal word. Time labels are unnecessary. The total before any savings is
\[
                          19+7+14\cdot10+14
\]
bits per block. Each intervening \(B_0^2\) would use at most \(D_0+1\) bits for the word given its length, of mean at most \(\mu/4+5/2\) by (23).

At each boundary between two blocks combine the five free final signs of the left block, the whole intervening \(B_0^2\) word and the first five signs and initial slot of the incoming unrestricted word of the right block. Reduce this combined portion and send its length \(D'\) and its \(D'\) signs. Ordinarily the departure slot is opposite the preceding landing, and the next departure after the combined portion is opposite its landing. Use two binary flags for the exceptions. If \(D'=0\), send a dummy first flag and let the second specify the next slot directly. Thus after the first thirteen signs of the outgoing restricted terminal word, which the decoder knows from nine bits and the state, it can follow the combined portion. The second flag permits decoding the remaining thirteen signs of the incoming unrestricted word using only those thirteen bits. Its landing slot and these signs suffice for the reversed label in (25). This yields left-to-right decoding, including all states needed for the next restricted words.

Always \(|D'-D_0|\le10\). Conditional on \(D_0>10\), the two ends reduce separately, since some middle move survives. At each end, at least \(j\) pairs cancel with probability \(2^{-j-1}\) for \(1\le j\le5\). Indeed the two slots must agree at the join and then each sign must cancel. At the left join we have the independent uniform middle word and at the right join an independent uniform incoming word. After \(i<5\) cancellations an agreeing slot with noncanceling signs merges a pair into a single turn, an event of probability \(2^{-i-2}\) including the \(i\) cancellations. Thus the mean length reduction from \(D_0+10\) is \(3(1-2^{-5})\) for both ends together. Each flag is zero unless all five corresponding signs cancel. For \(D_0\le10\) use only nonnegative reduction. Each exception probability is therefore at most \(1/64+p_0<1/63\). The entropy charge per flag is below \(0.12\), using reference probability \(1/63\) for an exception, since \(63^{6300}<62^{6200}2^{756}\). Allowing the cost of \(D'\) separately, this saves at least
\[
                    5-3/32-3/40000-0.24
\]
bits per boundary. The two initial slot bits of the middle and incoming words were both charged before combination.

Charge the entropy of \(D'\) using its marginal law for this origin as reference. The root mean square distance to \(z_0\) is at most \(732.5\). Adding independent uniform noise in \([-1/2,1/2]\) yields a piecewise constant density \(f\) whose differential entropy in bits equals this entropy. For the Gaussian density \(g\) of mean \(z_0\) and variance \(V=733^2\), integration of \(f\log_2(g/f)\) over \(f>0\) gives at most zero by Jensen. The second moment around \(z_0\) is at most \(732.5^2+1/12<V\), so integrating \(-f\log_2 g\) bounds the charge by \(\frac12\log_2(2\pi e V)<11.57\), using \(((44/7)(2719/1000)V)^{50}<2^{1157}\).

There is one more saving inside each block. At each of the fifteen joins of its sixteen words the last and first turns cancel with probability \(1/4\), since the fresh restricted word has uniform first slot and first sign conditional on the state. At a canceling join toggle the two signs simultaneously. The pair still returns along the same triangle, via the other direction, returning to the same incidence, also at singletons. Read the two words away from the join. Their two labels were equal, and the slot and first sign agree both before and after the change. The slot bit can change at the new join site. Only these two bits in the prefixes can change. Since \(V\) omits the first sign, the changes to the two labels in (25) are identical by linearity of \(X\mapsto\pi(xX)\) and use of the same slope. Read from the opposite ends, the changed final signs are free and affect neither label. Thus the path remains legal with the new intermediate state. These choices commute at all canceling joins, preserve the cancellation indicators and do not affect the combined boundary portions. They give distinct descriptions because the first sign of every restricted word is transmitted.

To see why these savings bound entropy, give descriptions product reference weights, using the stated weights for lengths and flags and fair bits elsewhere (use fixed bounded codes at the outer ends). The weights sum to at most one by sequential decoding. Keep valid descriptions and sum their weights by endpoint for the given origin. An actual path with \(k\) internal cancellations gives at least \(2^k\) distinct descriptions of equal weight in its endpoint group by the toggles. The negative log of that group's weight is therefore at most the negative log description weight minus \(k\). Its expectation bounds the endpoint entropy from above. Indeed for probabilities \(p_i\) and nonnegative weights \(w_i\) of total at most one, concavity of the logarithm gives \(\sum_{p_i>0}p_i\log_2(w_i/p_i)\le0\). No independence of the flags or cancellation indicators is needed.

Consequently four times the row entropy per block is at most
\[
 \mu+4\left(19+7+14\cdot10+14+5/2+11.57
          -(5-3/32-3/40000-0.24)-15/4\right)+O(1/l)
             < \mu+742.62+O(1/l).                                \tag{35}
\]

### Applying the comparison bound

Choose \(l\) large enough to have the strict bound \(\mu+742.62\) in (35). Apply (21) to \(P^l\), with this fixed \(l\), normalizing to variance one. In §4 with \(U=P\), the sum of the first \(l\) terms \(q_g\) is at most \(E_{P^l}\) by (20). The diagonal of \(P\) has a fixed positive lower bound since \(B_0\) can return by an even number of ordinary steps with positive probability and \(R\) can retrace half its steps. By (19) each of the first \(l\) midpoint lists is \(o(1)\) from the initial list in root mean square. Their root variances are \(1+o(1)\). Take one with \(q_g\) at most the average, apply (19), normalize to variance one and multiply distances by \(\sqrt L\). This gives a placement \(x\) with \(v(x)=L\) and
\[
                     E_P(x)\le \mu+742.62+o(1).
\]

Use the \(Q\) barycentric iterates \(x^g\) of §4 and put \(z=[x^{2122},x^{2123}]_{1/2}\). Peel the exterior powers of \(Q\) on both ends, conditioning on the two independent exponents. Each removed step contributes its \(q_g\) by stationarity, at least \(q_{2122}\ge E_Q(z)\) by (19) and monotonicity. For the remaining endpoint energy average the two possible lists independently on each side and use squared midpoint convexity, leaving at least \(E_{C'R C'}(z)\). Thus
\[
              4245 E_Q(z)+E_{C'R C'}(z)\le E_P(x).
\]
The diagonal of \(Q\) has a fixed strictly positive lower bound by the even powers in (32). Each \(q_g\) used is bounded since it enters the peeling with positive weight. Hence (19) puts \(z\) at bounded root mean square distance from \(x\), so \(v(z)/L\to1\). Also \(E_H(z)\) is bounded since \(Q\) contains \(H\) with positive weight. The conditions in §7 are met.

Finally peel the ordinary steps of the two \(C'\) portions. The independent endpoint times have exactly the law used in the exterior placement of §7. Thus \(E_{C'R C'}(z)\ge2(\mathbb E t')\gamma+\mathcal E-o(1)\). By linearity of the signed excess,
\[
 \mathcal E+4245u_Q
   \le742.62+\mu\rho+o(1)<818.25+o(1).
\]
The same left side is at least \(818.29-o(1)\) by (33) with the filler entry. This contradiction proves the claim.
