# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write \(E_K(x)=\mathbb E d(x_i,x_j)^2\) for a uniform initial vertex \(i\) followed by a step of a symmetric stochastic matrix \(K\), and \(V(x)\) for the average with independent uniform vertices. A comparison \(\gamma\) means \(V\le\gamma E_K\) for all placements in every test space. Degree \(d_*\) means symmetric integer arc counts of constant row sum \(d_*\), normalized by \(d_*\). An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For \(c=(1+2^{-56})/3\) there are fixed integers \(k,t,b\) for the test below with the following implication. Suppose that at arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison \(\Gamma\).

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
A join in this walk uses a finite-field equation on the two adjacent
path descriptions. It saves bits in a replacement graph. We will show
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
If the spaces had no distinct points a comparison family would be immediate using cycles padded with holds. The negation used below is explicit: if (21) fails, there are a fixed \(A\) with \(4Aa<1\) and arbitrarily large orders on which **every** placement with \(v(x)>0\) satisfies \(v(x)\le A L E_P(x)\); the trivial placement \(v(x)=0\) is excluded throughout, and a one-point space is the comparison case just noted.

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

Use \(c=(1+2^{-56})/3\), \(\rho=2^{-55}\). Then exactly
\(1-(3c)^2(1-\rho)=3\cdot2^{-112}+2^{-167}>0\). Choose \(A,k\) large and
\(\epsilon>0\) small, then the chunk size \(t\) as in §1, then \(b\) a
large multiple of \(t\), all fixed, keeping
\[
 (1-\rho)\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}
 {(1-\epsilon)(1-2/\sqrt k)}\right]^2<1.
\]
For the first choices omit \(1+2^{kt}/(kb)\) and keep strict slack.
There is no need for a numerical bound on the threshold for \(t\).
**Quantifier remark.** \(A,k,\epsilon,t,b\) are fixed finite constants
chosen after \(c,\rho\) and before any limit in \(M\); they are enormous
(the bracket must lie within \(O(2^{-112})\) of \(1\)) and no bound on them
is needed or claimed. No later \(o(1)\) is ever compared with \(2^{-112}\):
every margin in §§6–8 below is a fixed positive constant (the smallest is
the §8 increment margin, \(>0.09\)). Nothing chosen here feeds back into
\(c\) or \(\rho\).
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

## 6. Correlating path choices at successive joins

Use the following constants locally in §§6–8. Here \(n,h\) are walk parameters independent of input length, and \(q\) is a field size.
\[
   n=224,\quad q=2^{17},\quad h=40,\quad T=2^{54},\quad
   Q=(I+H+H^n+H^{2n})/4,\quad \tau=(1+3n)/4=673/4.
\]
All later \(o(1)\)'s are as \(M\to\infty\) at these fixed values.

Reduce a path using a stack of signed moves with their departure and landing slots. From an empty stack append. Otherwise turning at the other slot appends, turning at the landing slot in opposite direction to the last sign deletes the last move, and repeating that sign at the landing slot reverses the last retained sign, keeping its departure slot. Two equal turns in a triple equal one opposite turn, and two opposite turns cancel. Both rules preserve the endpoint also at singletons. At positive length the next operation appends, changes the last sign, or deletes, with probabilities \(1/2,1/4,1/4\). From zero it appends. At a fixed start and conditional on length \(r\), the reduced word is uniform on a label set of size
\[
                      k(0)=1,\qquad k(r)=2^{r+1}\quad(r>0).
\]
Indeed the first move takes two bits and successive moves one sign each, always using the other slot. At any fixed length appending has a constant number of choices, sign change is bijective, and deletion has constant preimage count. This proves uniformity by induction even when conditioning on the entire operation pattern. Reversal bijects words with their reverse words at the landing sites, including their incident slots and reversed signs. These statements use labeled moves even when endpoints coincide. The conclusion remains true for a random number of steps chosen independently of the moves.

Write \(D_j\) for the length after \(j\) original steps. Then \(\mathbb E D_j\le j/4+3/2\). Indeed the process \(2^{-D_j}\), started at a positive length and stopped at zero, has constant expectation by the three probabilities. Starting from one, stopping at zero or a finite time bounds the probability of any return by \(1/2\) upon taking the time to infinity. Thus there are at most two visits to zero in expectation, counting the start. At each such visit the expected increment is raised by \(3/4\).

Let \(p=\Pr(r\ge33)\) for reduction of \(n\) steps. We use \(p\ge0.9799\). A short reproducible integer calculation is as follows. Initialize a vector \(v=(1)\). Repeat 224 times, making a fresh zero vector \(w\) of length one greater than \(v\). Add \(4v_0\) to \(w_1\). For \(j\ge1\) in the old vector add \(2v_j,v_j,v_j\) respectively to \(w_{j+1},w_j,w_{j-1}\). Replace \(v\) by \(w\). These count the four labeled moves at each time. One obtains
\[
             9799<10000\sum_{r=33}^{224}v_r/4^{224}<9800 ,
\]

Construct a kernel \(R\) by taking \(h\) consecutive segments, independently drawing each reduced length by this law. The first word is uniform. Fix any binary encodings, bijections of words of length \(r>0\) at each site with \(r+1\) bits. At a join, if either adjacent length is \(<33\), draw the next word uniformly. Otherwise use the first 34 bits, interpreted as two elements of \(\mathbb F_q\) by a fixed field representation. This field exists by transfer.md §1. For prefix \((x,y)\) of the reversed incoming word at this site, choose the outgoing word with prefix \((X,Y)\) uniformly subject to
\[
                               y+Y=xX.                             \tag{23}
\]
There are \(k(r)/q\) choices when the outgoing length is \(r\). For example \(X\) is uniform and the remaining bits after the prefix are independent. Every such rectangular transition takes a uniform incoming word to a uniform outgoing word by the same counts in reverse.

For each length sequence the kernel is doubly stochastic. From a uniform start every successive site with its reversed incoming word is uniform among all site-word pairs of that length, by reversal and the preceding transition. Also each allowed concatenation has probability the reciprocal of
\[
                       \prod_j k(r_j)\ q^{-e},
\]
where \(e\) counts joins with both lengths at least 33. This is a row-support bound. Reversal preserves the criterion and the probability and gives exactly the transpose branch for the reversed length sequence. In particular \(R\) is symmetric.

In (21) use
\[
                         B=Q^T,\qquad P=B R B .
\]
A branch records the reduced length in each \(B\) and the \(h\) reduced lengths in \(R\). These lengths are independent. The branches satisfy the hypotheses by composition and reversal.

**Entropy-variance bound.** If \(X\) is integer-valued then
\(H(X)\le\frac12\log_2(2\pi e(\operatorname{Var}X+1/12))\).
Indeed, for \(U\) uniform on \((-1/2,1/2)\) independent of \(X\), the density of \(X+U\) is piecewise constant with values \(\Pr(X=k)\) on unit intervals, so its differential entropy is \(H(X)\), and \(\operatorname{Var}(X+U)=\operatorname{Var}X+1/12\); a Gaussian maximizes differential entropy at fixed variance, by nonnegativity of the Kullback–Leibler divergence to the Gaussian of the same mean and variance.

The same integer DP above gives \(\operatorname{Var}(D_{224})<147.76\) (an explicit integer inequality in the counts \(v_r\)), so a segment of \(R\) has length entropy at most \(\frac12\log_2(2\pi e\cdot147.85)<5.652\) and expected log word count at most \(56+5/2\).

Each \(B\) is an \(H\)-walk of independent random length \(\mathcal L\), the sum of \(T\) independent lengths in \(\{0,1,224,448\}\) with mean \(\tau=673/4\) and variance \((1+5\cdot224^2)/4-\tau^2=34412.1875\), independent of the moves; its reduced length is \(r_B=D_{\mathcal L}\) and its expected log support is at most \(T\tau/4+5/2\). Write \(D_{\mathcal L}=M+\mathcal L/4+3N/4\), where \(N=\#\{j<\mathcal L:D_j=0\}\) and \(M\) is the sum of the centered increments: the conditional mean increment is \(1/4\) off zero and \(1\) at zero, and the conditional variance is at most \(11/16\) (increment values \(1,0,-1\) with probabilities \(1/2,1/4,1/4\) off zero, deterministic at zero), so \(\operatorname{Var}M\le11\mathbb E\mathcal L/16=11T\tau/16\). Return to zero has probability at most \(1/2\), as shown above, so \(\Pr(N\ge k)\le2^{-(k-1)}\) for \(k\ge1\) and \(\mathbb EN^2\le6\). Hence
\[
\operatorname{Var}(r_B)\le3\big[11T\tau/16+T\cdot34412.1875/16+27/8\big]<6800T,
\]
and the entropy-variance bound gives \(H(r_B)\le\frac12\log_2(2\pi e(6800T+1/12))<35.42\) for \(T=2^{54}\). The saving per eligible join is 17. Thus
\[
  \begin{split}
 4a&\le 2T\tau+8\cdot35.42+20+
       4\big[40(5.652+56+5/2)-39\cdot17(0.9799)^2\big]\\
     &<2T\tau+8022 .
  \end{split}                                                       \tag{24}
\]
The mixture is finite with rational probabilities. Its large fixed size imposes no constructive requirement on the NP verifier.

## 7. What the exterior segments force

Take \(x=x^0\) from (21), measuring distances in units of its positive root variance. Thus \(v(x)=1\). The original placement was in a test space and we use (22a) and the convexity inequalities only in homogeneous form.

Use the iterates and midpoints of §4 with \(U=Q\). Condition on the endpoints of the middle \(R\)-step in \(P\), so both exterior branches are independent ordinary \(Q\)-walks from these endpoints by symmetry. Peel the outermost steps successively on both sides by the variance inequality. Stationarity gives
\[
       2\sum_{g<T} L q_g+ L E_R(x^T) \le L E_P(x)
                                             \le 2T\tau+8022.    \tag{25}
\]
Here (24) has strict slack. Each \(q_g=O(1/L)\), so (19) and the fixed \(T\) put all iterates and midpoints within \(o(1)\) of \(x\) in root mean square. Their variances are \(1+o(1)\) since root variance is the distance to constant lists.

For every \(z=m_g\), \(g<T\), we have \(L E_Q(z)=O(1)\), so \(L E_H(z)=O(1)\). Start instead with \(z\) and take up to \(2n\) successive **\(H\)** barycenters. All displacements are \(o(1)\) in root mean square from \(z\). Indeed the first step has squared movement at most \(E_H(z)\) by the variance inequality. Each new step's root movement is at most the previous root movement plus \(2\sqrt{E_H(z)}\), by testing the next conditional variance and comparing to the point two iterates before. More explicitly, the mean squared distance between iterates \(j+1,j-1\) is at most \(q_{j-1}-q_j\) for the new \(H\) sequence, by §4, property 1; since \(q_j\) is nonincreasing and \(q_0\le E_H(z)=O(1/L)\), summing these bounds along the even and odd subsequences separately bounds every displacement by \(o(1)\). Thus every midpoint list has variance \(1+o(1)\), and (22a) and (19) at \(u=0\) give \(L q_j\ge 1-\rho-o(1)\) for this \(H\) sequence. By (20) and testing also at the starting position, for \(l=1,n,2n\),
\[
       L E_{H^l}(z)\ge L\mathbb E_i v(H_i^l z)\ge l(1-\rho)-o(1).
                                                                    \tag{26}
\]
Here \(v(H_i^l z)\) is the variance of the placed row of the kernel \(H^l\). Hence \(L E_Q(m_g)\ge \tau(1-\rho)-o(1)\) for every \(g<T\).

Return to the \(Q\) sequence. Put \(z=m_{T-1}\). By monotonicity and (25), \(L q_{T-1}\le\tau+8022/(2T)\). By (19) and (26), for all sufficiently large \(M\),
\[
 \begin{split}
  L E_R(x^T)&\le8022+2T\tau\rho+o(1)=8190.25+o(1)<8190.3,\\
  L\|z-x^T\|_2^2&\le \rho\tau+8022/(2T)+o(1)<2.3\cdot10^{-13}.
 \end{split}                                                       \tag{27}
\]
From now on multiply the normalized distances by \(\sqrt L\), so energies and variances are multiplied by \(L\). Then
\[
                       E_R(z)<8191,                            \tag{28}
\]
by the root mean square triangle inequality and stationarity. Also each of the three terms in (26), as a local step energy, exceeds its lower bound \(l(1-\rho)\) by at most \(4(\tau\rho+8022/(2T))+o(1)<9.2\cdot10^{-13}\). This follows by subtracting the other lower bounds from \(E_Q(z)\).

## 8. The same correlated steps must cost more

For the row law \(\mu_i=H_i^n z\), write \(U_i=\int d(z_i,w)^2\,d\mu_i(w)\), \(V_i=v(\mu_i)\), and \(W_i\) for the independent pair energy of \(\mu_i\). By reversibility \(\mathbb E W_i=E_{H^{2n}}(z)\). The preceding estimates imply
\[
   223.99<J=\mathbb E U_i<225,\qquad
   0\le\mathbb E(U_i-V_i)<9.2\cdot10^{-13},\qquad
   0\le\mathbb E(W_i-2V_i)<9.2\cdot10^{-13}.                                 \tag{29}
\]
The two nonnegative differences follow from minimality and the variance inequality. The strict upper bounds use the slack in (27) to absorb \(o(1)\).

For a finitely supported positive measure \(\mu\) of mass \(m\), write
\[
 D(\mu)=\iint d(x,y)^2\,d\mu(x)d\mu(y)-2m\min_w\int d(w,x)^2\,d\mu(x).
\]
This defect is homogeneous of degree two and nondecreasing under adding mass. Indeed if the old objective is \(F\) with minimizer \(o\), add mass \(a>0\) at \(p\) and test the new objective at \([o,p]_{a/(m+a)}\). The squared segment inequality gives
\[
      (m+a)\min_w(F(w)+a d(w,p)^2)\le m F(o)+a F(p).
\]
The first integral pair term increases by \(2aF(p)\). This proves monotonicity, also from zero on setting \(D(0)=0\).

Expose the \(R\)-walk one segment at a time, drawing its next length only when needed. At a join, conditional on the history, the law \(\nu\) of the next placed point is dominated by \(q\mu_i\) at the current site \(i\). For each length its word probabilities are increased by a factor at most \(q\). Thus \(D(\nu)\le q^2D(\mu_i)\). For the first segment \(\nu=\mu_i\).

At each subsequent segment, conditioning only on the site and incoming length, the reversed incoming word is uniform. Averaging \(\nu\) over this word recovers \(\mu_i\). For its independent pair energy \(W(\nu)\), we claim
\[
                 \mathbb E[W(\nu)\mid i]\ge W_i-4U_i/q.                \tag{30}
\]
To see this draw two outgoing lengths independently from the common law. If the incoming length or either outgoing length is ineligible, the averaged pair is just the independent pair for these lengths. Otherwise two prescribed eligible outgoing words with different first field coordinates \(X_1,X_2\) have exactly their independent-pair probability. Indeed the two equations \(y+Y_j=xX_j\) uniquely determine \((x,y)\), with probability \(1/q^2\), and the conditional word probabilities each gain \(q\). The remaining independent-pair contribution, where \(X_1=X_2\), is at most \(4U_i/q\), since either word has matching probability \(1/q\) against the other conditional on eligible lengths. Bound the squared distance by twice the two squared distances to \(z_i\). All remaining actual contributions are nonnegative. This argument only averages after using the full conditional law at a given history.

Let \(\eta\) be the expected anchored second moment of \(\nu\) minus its variance, at any of the \(h\) steps. Then the expected anchored moment is \(J\). Using \(2v(\nu)=W(\nu)-D(\nu)\), (29) and (30) give
\[
          0\le\eta < 9.2\cdot10^{-13}(1+q^2/2)+450/q < 0.0114 .                \tag{31}
\]
By the variance inequality the mean squared displacement of the conditional barycenter from the current point is at most \(\eta\). Write \(A_j\) for mean squared distance from start after \(j\) segments. Test the conditional law at that start and apply the variance inequality. By Cauchy and the triangle inequality,
\[
                 A_{j+1}\ge A_j+J-\eta-2\sqrt{A_j\eta}.             \tag{32}
\]
The first value is \(A_1=J>204.8\). We show \(A_j\ge204.8j\) by induction. For \(j\ge1\) the right side of (32), with \(J=223.99\) and \(\eta=0.0114\), is increasing in \(A_j\) for \(A_j>\eta\) (derivative \(1-\sqrt{\eta/A_j}>0\)), so it is at least its value at \(A_j=204.8j\); there the increment over \(204.8j\) is \(223.99-0.0114-2\sqrt{204.8j\cdot0.0114}\), smallest at \(j=39\), where it exceeds \(204.89>204.8\). Hence \(A_{40}\ge8192\), contradicting (28).

Consequently the proposed absence of a comparison family is impossible.
This proves the claim, including the availability of arbitrarily large
orders after the comparison constant is fixed.
