# From repeated truth tables to a common comparison on arbitrarily large graphs

Use as test spaces the complete midpoint metric spaces carrying tensor prices of scale one as in geometry.md §5.1. The midpoint inequalities in that file apply, and every finite admissible wire table has an isometric realization after quotienting distance zero. Write $E_K(x)=\mathbb E d(x_i,x_j)^2$ for a uniform initial vertex $i$ followed by a step of a symmetric stochastic matrix $K$, and $V(x)$ for the average with independent uniform vertices. A comparison $\gamma$ means $V\le\gamma E_K$ for all placements in every test space. Degree $d_*$ means symmetric integer arc counts of constant row sum $d_*$, normalized by $d_*$. An undirected edge contributes two opposite arcs, and a hold one. Keep multiplicities.

**Claim.** For $c=175860593/500000000$ there are fixed integers $k,t,b$ for the test below with the following implication. Suppose that at arbitrarily large $N$ a circuit of size $s\le cN\sqrt{\log_2 N}$ has a restriction to this test on the data of proof.md. Then there are connected degree-four graphs of unbounded power-of-two orders with one common finite comparison $\Gamma$.

## 1. Input layout and one topology for all controls

Fix $k\ge 9$, $0<\epsilon<1$, and a positive integer $t$ sufficiently large for (11) of geometry.md §5.3. Put $D=2^{kt}$, choose a fixed large multiple $b$ of $t$, $b\ge3$, and write $R_b=b/t$. We order these choices precisely in §5.

Let $M_{\rm data}$ be the data length after the universal program field. Reject immediately if it is below four.
Put $h=\lceil\log_2 M_{\rm data}\rceil$ and
\[
m=\left\lfloor
\frac{M_{\rm data}-kh}{kb+D}\right\rfloor .
\]
Reject if $m<2$. Read $k$ banks of $m$
blocks of $b$ bits each, $m$ truth tables $A_i$ of $D$ bits each,
and $k$ unsigned $h$-bit shifts $s_j$, ignoring possible trailing bits.
Use zero-based indices and big-endian integers, and list each truth table in
lexicographic order on $kt$ bits. Reject shifts outside $[0,m)$.
For each row $0\le i<m$ and $0\le a<R_b$, concatenate the $a$-th
successive $t$-bit chunks of block $(i+s_j)\bmod m$ from banks
$1\le j\le k$, in bank order. Accept exactly if **all** corresponding
entries in their respective tables $A_i$ are one. The program ignores the
witness. All widths other than $h,m$ are fixed. Simple scans and counters,
even repeated per query, take $O((M_{\rm data}+2)^4)$ transitions eventually
with constants depending on the fixed program. At actual lengths $N$,
\[
m\sim N/(kb+D),\qquad
L=\log_2 m=\log_2 N+O(1).
\]

After fixing the program and unused bits, normalize and trim the circuit,
retaining $g\le s+1$ gates. All remaining bits are essential. A control
table bit can be selected on every chunk of its row by repeating its address,
with other rows' tables constantly one. Every bank bit can be tested using
a table accepting only the zero address in its own row at zero shifts, setting the other tables constantly one and starting
at all-zero banks. Changing a shift bit from zero either gives an invalid code
or brings a different block to a selected row, distinguishable by that same
table and an appropriate nonzero block. After removal of nonancestors all remaining inputs therefore have uses, and the output is a gate for large lengths.

Regard each gate as a three-index array over $\mathbb F_2$ indicating its truth relation. Use a unary output pin for acceptance, separate unary pins for all table and shift bits, and one equality at a leaf for each bank bit with its own exterior argument. A signal with $a\ge1$ uses including the output test is copied by a binary tree with $a-1$ trivalent equality vertices. Repeated gate pins are separate uses. If $n_0=km b+mD+kh$ input bits remain, the connected graph has exactly
\[
g+n_0+1+(2g+1-g-n_0)=2g+2
\]
vertices. Every vertex has degree one or three. For fixed bank bits the circuit has a unique consistent Boolean evaluation before the output test. The topology stays fixed as the controls vary. For each valid shift tuple and each choice of nonzero tables the array on the exterior bits is the tensor product over rows of $R_b$ copies of $A_i$ on the corresponding aligned blocks. Indeed the checks are combined by Boolean AND, each block occurs in one row and the chunks are disjoint. This array is nonzero since one can choose an accepted address in each row.

### The price of a trivalent vertex

A three-party binary diagonal means the sum of the two rank-one arrays with all indices equal. Consider a trivalent equality or the truth relation of **any** binary gate, with two inputs and one output. For every positive integer $r$, its $r$-fold product is an ordinary sum of at most $(r+1)^2$ restrictions of the diagonal of size $2^r$.

Here the letters for truth-table coefficients and polynomial indeterminates are local. Work over $\mathbb F_2$. Write a truth table as $f(x,y)=a+bx+cy+dxy$. The gate array on the output leg is $e_0+f(x,y)(e_0+e_1)$. If $d=1$, write $f=(x+c)(y+b)+a+bc$. This gives a sum of two simple tensors. If $d=0$ and $bc=0$, the same rank bound follows from dependence on at most one variable. If $d=0$ and $bc=1$, the array is a local image of
\[
W=e_1e_0e_0+e_0e_1e_0+e_0e_0e_1 ,
\]
where juxtaposition here denotes tensor product. Indeed send the ordered basis $e_0,e_1$ to the vectors $(1,1),(0,1)$ on each input and to $e_0+e_1,e_0+a(e_0+e_1)$, in that order, on the output. The resulting output vector at $x,y$ is $e_0+(a+x+y)(e_0+e_1)$. $W$ is the coefficient of $t$ in
\[
(e_0+t e_1)^{\otimes3}+e_0^{\otimes3},
\]
whose constant term vanishes. In the $r$-fold product extract the coefficient of $t^r$. Expand the $2^r$ words of simple tensors and take the three local coefficients of degrees $i,j,k$ with $i+j+k=r$. For fixed $i,j,k$ the sum over words is a restriction of a single size-$2^r$ diagonal, and there are at most $(r+1)^2$ degree triples. There is no evaluation at a field element or extension of the coefficient field.

Now choose an integer $l$ tending to infinity, $n=(2l)^l$, and use the $l$-digit vectors in $\{0,\ldots,l-1\}^l$, represented in base $2l$. Some class with fixed sum of squared digits has size at least $l^l/(l^3+1)$. Call its set of integers $S$. It has no nonconstant three-term progression, because addition of two such vectors and doubling have no carries, and the midpoint of two distinct points on the same Euclidean sphere has smaller norm. In particular $\log |S|=(1-o(1))\log n$.

On the three sides of a triangle use labels $i,j,k$ in $[0,3n)$. Keep pairs with $j-i\in S$, $k-j\in S$, $k-i\in 2S$, respectively. The two consecutive differences are equal and each pair determines the whole triple. There are at least $n|S|$ triples by choosing $0\le i<n$ and that common difference. Select any $2^r$ of the triples for
\[
r=\lfloor\log(n|S|)\rfloor,\qquad b'=\lceil\log(3n)\rceil .
\]
Use the same triple order at all sites, suppressing other pairs and unused codes. This is an exact diagonal with one $b'$-bit wire per side, with $b'/r\to1/2$.

## 2. Balancing and the graph on edge sites

Just before every bank leaf subdivide the old incident edge once. For a given
block link its $b$ new vertices by a trivalent tree having these vertices as
its leaves and $b-2$ fresh internal vertices. Such a tree exists by growing
one edge via successive leaf splits. The new tree edges are fixed to zero
at both ends, and the subdivisions carry the old bit along their original
edge. Thus every vertex still has degree one or three. This adds fewer than
$2N$ vertices and keeps all original bank leaves. The new local arrays are
product pins or equality with a single pin and satisfy the same trivalent
diagonal bound as ordinary gates. Write $V_0\le2g+2+2N$ for the resulting number of vertices.

Fix any integer $A\ge65536$. Partition a spanning tree of this graph into connected pieces of sizes from $A$ to $4A$, possible for large lengths. From the bottom combine a vertex with the remaining subtrees of size less than $A$ at its children. Cut a piece when this reaches $A$. Its size is at most $3A$. Attach the possible final remainder to a neighboring piece. Subdivide one tree edge within each piece by 32 new vertices. Each has a spare slot. Use distinct slots within each piece for the edges of a balancing multigraph of maximum degree 32 on the pieces. At every still unused slot of a new subdivision attach a new pendant vertex. Each new balancing edge or pendant edge is fixed to zero at both ends. Subdivision always transmits its original bit by equality, so the exterior array is unchanged. The resulting graph has at most $(1+64/A)V_0$ vertices, all of degree one or three. Its edge count $M$ therefore satisfies
\[
M\le\tfrac32(1+64/A)(2g+2+2N).\tag{12}
\]
Here $M$ denotes the number of edge sites, distinct from the data length $M_{\rm data}$.

Here is a balancing graph proof on $D_0$ pieces. Take 16 independent uniform permutations, retaining each directed image as an undirected edge and discarding loops. For a fixed set of $j\le D_0/2$ pieces the probability a prescribed $u$ of the $16j$ outgoing slots stay in the set is at most $(j/D_0)^u$ by sampling without replacement. At most $2^{16j H_2(1/20)}$ lists of at most $16j/20$ exceptions are possible, where $H_2(p)=-p\log_2p-(1-p)\log_2(1-p)$. Indeed each such list has probability at least the reciprocal under independent trials of parameter $1/20$. Union over all lists and sets gives probability of fewer than $16j/20$ crossing edges for some such set of size $j$ at most
\[
[(eD_0/j)\,2^{16H_2(1/20)}(j/D_0)^{304/20}]^j\le2^{-8j}.
\]
Here $\binom{D_0}j\le(eD_0/j)^j$ follows by comparing the $j$-th term of $(1+j/D_0)^{D_0}$ to $e^j$. The bracket is maximized at $D_0/j=2$, where $e<3$ and $6^{20}20^{320}2^{160}<19^{304}2^{304}$ suffice. The probability sum is less than one.

For nonnegative $f$ supported on at most half the pieces integrate boundaries of the superlevel sets of $f^2$. With the sum over unordered edges this gives
\[
\tfrac45\sum_i f_i^2\le\sum_{ij}|f_i^2-f_j^2|
\le\sqrt{64\sum_i f_i^2\sum_{ij}(f_i-f_j)^2}.
\]
Apply the resulting bound to the positive and negative parts about a median. Their two edge energies sum to at most the original one. Since the mean minimizes squared deviations, the total squared deviation from the mean is at most 100 times the edge sum.

For the subdivided graph including balancing edges but before pendants let $J$ be the sum of squared differences of a real function over its edges. Put $D_1=4A+32$. The sum of squared differences to a chosen representative of one's own piece is at most $D_1^2J$, by internal paths and Cauchy. The sum of squared differences between representatives over balancing edges is at most $3(D_1^2+1)J$, going through the two slot vertices. Indeed there are at most $32\le D_1$ such paths per piece, of length at most $D_1$, and each slot is used at most once. Comparing all vertices with the mean of the representatives, the total squared deviation from the vertex mean is thus at most $C_0 J$ with
\[
C_0=2D_1^2+600D_1(D_1^2+1).
\]
Restoring the pendants, the deviation sum about this same mean is at most $(3C_0+2)J'$, where $J'$ now includes their edges. Each pendant costs at most twice its edge difference squared plus twice the adjacent vertex's deviation squared, with at most one pendant per vertex.

Put one site at each edge of the resulting graph. The two endpoint incidences of a site are its two slots. The slots at any trivalent vertex form a triple with a fixed cyclic order, and each leaf slot is a singleton. The symmetric degree-four walk $H$ selects one of the two slots uniformly and turns to the next slot in either cyclic direction with equal probabilities, moving to its site. Singleton turns stay put. Each original bank leaf has its own site, since in a connected graph on more than two vertices no edge joins two leaves. Its singleton slot is available for later use.

For a real function $f$ on the edge sites let $U$ be the sum of squared differences along all triangle sides, so $U=2M E_H(f)$. At each endpoint vertex $v$ let $h_v$ be the mean of its incident values. The sum of squared deviations over incidences from these means equals $U/3$ by the three-point variance identity. Consequently the sum $J'$ for $h$ on the edges is at most $2U/3$ by going through each edge site's own value. Decomposing the deviations around the incidence means, and applying the preceding bound on $h$ with each vertex counted at most three times, gives
\[
2M\operatorname{Var}(f)\le U/3+3(3C_0+2)J',
\qquad \operatorname{Var}(f)\le C_* E_H(f),\qquad
C_*=1/3+2(3C_0+2).
\]

## 3. From array prices to a barycentric estimate

For a placement in a test space write $P$ for its tensor price and $E=E_H$. Place each trivalent array at the three sites of its incident edges, one leg at each site. Taking their tensor product, applying unary tests and contracting the two endpoint legs locally at each internal edge site gives the exterior truth array. Thus the cost of the latter is at most the sum of the trivalent prices. By §1, each is at most half the sum of its triangle side lengths. Indeed take $r$ copies as there, bound the price of each summand by $b'$ times the perimeter for the side bit width $b'$, add $2\log_2(r+1)$ by geometry.md (10), divide by $r$, and let $b'/r\to1/2$ with the placement fixed. Equality times a pin and product pins have rank at most two and obey the same bound. The leaf equality just exposes its bit at its edge site. Since there are at most $2M$ triangle sides and their squared lengths sum to $2ME$, Cauchy bounds the total by $M\sqrt E$.

Place each block at the edge site of its first original leaf. For each bit transport its exterior leg to the chosen site of its own block.
The aggregate movement costs at most
\[
B_b\sqrt{NM}\sqrt E\tag{13}
\]
for a fixed constant $B_b$. In detail, use paths in the auxiliary tree
including the edges up to the bank leaves. Every original edge of this tree
with leaf connections is subdivided at most 32 times by balancing. There are
fewer than $3b$ such edges per block before balancing, hence any one
movement takes at most $99b$ triangle sides. Subtrees for different
blocks are disjoint, and an individual side occurrence is used by at most
$b$ paths in its block. The sum of squared movements is at most
$99b^2(2ME)$ by Cauchy on each path, so $B_b=15b$ suffices by Cauchy
on the at most $N$ movements. One binary wire per moved leg realizes this
transport. The price of the resulting grouped truth array is now at most
$(M+B_b\sqrt{NM})\sqrt E$.

For any fixed placement and any valid shifts, choose in each row an array
attaining the maximum in $R_t(P,x)$ of geometry.md §5.2 on the aligned block
sites $x$. These choices just specify ordinary control pins. Additivity
and geometry.md (11) bound the total price below by
$b(1-\epsilon)\sum_i J_Y(x^{(i)})$ for these tuples. Average over independent
uniform shifts in the $k$ banks. In any one row the $k$ sites are then
independent and each is uniform among the $m$ representative sites of its
bank. Denote them by $X_1,\ldots,X_k$. We have proved
\[
mb(1-\epsilon)\,\mathbb E J_Y(X_1,\ldots,X_k)
\le (M+B_b\sqrt{NM})\sqrt E .\tag{14}
\]
This comparison uses the price system for this placement. The circuit and
walk $H$ are independent of those choices.

For a finite probability distribution on a test space its barycenter $z$ minimizes the expected squared distance. Indeed (8) of geometry.md makes every minimizing sequence Cauchy and completeness gives the limit. For any $w$, apply (9) of that file to a fraction $\theta>0$ of the segment from $z$ to $w$. Since the objective there is no smaller than at $z$, division by $\theta$ and passage to zero give
\[
\mathbb E d(w,X)^2\ \ge\ d(w,z)^2+\mathbb E d(z,X)^2 .
\]

Let $z_0$ be the barycenter of a uniform point $U$ of all $M$ sites,
$v=\mathbb E d(U,z_0)^2$, and
$\Delta=\sqrt{C_* M/m}\sqrt E$. The scalar variance estimate gives
for every $z\in Y$
\[
\mathbb E d(z,X_i)\ge \sqrt v-2\Delta,\qquad
(\mathbb E d(z_0,X_i)^2)^{1/2}\le \sqrt v+\Delta .\tag{15}
\]
Indeed $d(z,U)$ has standard deviation at most $\sqrt{C_* E}$, so
its mean is at least its root mean square minus $\sqrt{C_* E}$, hence
at least $\sqrt v-\Delta$ by minimality of $z_0$. Restriction to
any representative bank costs at most $\Delta$ in the mean by Cauchy
or, for $z=z_0$, in the root mean square relative to the full mean, by
the mean-square triangle inequality.

The infimum defining $J_Y$ can depend on the entire sample. To control
its expectation, start $y_0=z_0$, and move from $y_{i-1}$ toward $X_i$
by the smaller of a fixed step $u>0$ and $D_i=d(y_{i-1},X_i)$, obtaining
$y_i$. For any point $z$, writing $a_i=d(z,X_i)$, we have
\[
2u(D_i-a_i)
\le d(y_{i-1},z)^2-d(y_i,z)^2+u^2 .\tag{16}
\]
For $D_i\ge u$, geometry.md (9) bounds the right side below by
$(u/D_i)(d(y_{i-1},z)^2-a_i^2+D_i^2)$, enough by
$d(y_{i-1},z)\ge|D_i-a_i|$. For $D_i<u$, $y_i=X_i$ and
the same triangle bound leaves slack at least
$(u-D_i)^2+2(u-D_i)a_i$.

Sum (16) and let $z$ approach a minimizing position for this sample.
By averaging the triangle inequalities,
\[
d(y_0,z)\le (2/k)\sum_i d(z_0,X_i)+o(1),
\]
since $z_0$ is a possible sample center. Take expectations after this
limit. The expected squared bound is at most $4(\sqrt v+\Delta)^2$
by (15). Also $\mathbb E D_i\ge\sqrt v-2\Delta$, since the current
$X_i$ is independent of the previous moves. Dividing by $2uk$ gives
\[
\frac1k\mathbb E J_Y(X_1,\ldots,X_k)
\ge \sqrt v-2\Delta-\frac{2(\sqrt v+\Delta)^2}{ku}-\frac u2.
\]
Set $u=2(\sqrt v+\Delta)/\sqrt k$, omitting the trivial case of a zero
numerator. With (14) we obtain
\[
\sqrt v
\le
\frac1{1-2/\sqrt k}
\left(\frac{M+B_b\sqrt{NM}}{mkb(1-\epsilon)}
+(2+2/\sqrt k)\sqrt{C_* M/m}\right)\sqrt E
=: a_H\sqrt E .\tag{17}
\]
All constants here are fixed by the single graph. No lower bound on the
efficiency of a shift algorithm or on the minimality of its circuit was used.

Along any unbounded sequence $s\le cN\sqrt{\log_2 N}$, (12) gives
$M/m=O(\sqrt L)$ and $M/N\le [3c(1+64/A)+o(1)]\sqrt L$.
Consequently
\[
a_H\le
\left[\frac{3c(1+64/A)(1+D/(kb))}
{(1-\epsilon)(1-2/\sqrt k)}+o(1)\right]\sqrt L .\tag{18}
\]
In particular the added block tree, its transport correction, and the
scalar variance term affect no leading coefficient.

To use (17), we first derive an upper energy estimate for walks described by
a short random choice of branch, assuming there is no comparison family.
We then construct a walk whose energy lower bound from (17) exceeds this
estimate.

## 4. A smoothing estimate and a consequence of having no comparison family

We call graphs as in the claim, with one common bound, a comparison family. We show that in their absence some placements have small energy for walks with short descriptions. In §4 use $L=\log_2 M$ with $M$ the order of the kernel under consideration. The constants are fixed before letting $M$ tend to infinity. For probability laws write $v$ for the mean squared distance to their barycenter. For lists on the same uniform vertex set put $\|x-y\|_2^2=\mathbb E_i d(x_i,y_i)^2$.

### Smoothing

For any symmetric walk $U$, let $x^0=x$ and $x_i^{g+1}=\operatorname{bar}_{j\sim U_i}x_j^g$. Define
\[
q_g=\mathbb E_{i,j\sim U_i}d(x_i^{g+1},x_j^g)^2,\qquad
m_g=[x^g,x^{g+1}]_{1/2}
\]
using coordinatewise midpoints. We use three elementary properties.

1. $q_g$ is nonincreasing, by testing at $x_i^{g-1}$ and reversing the step for $g\ge1$. The variance inequality of §3 even gives $\|x^{g+1}-x^{g-1}\|_2^2\le q_{g-1}-q_g$. Also $q_0+\|x^1-x\|_2^2\le E_U(x)$.
2. If $U_{ii}\ge u\ge0$ for all $i$, then
\[
E_U(m_g)+u\|x^{g+1}-x^g\|_2^2\le q_g .\tag{19}
\]
Apply the joint midpoint bound of geometry.md (4) with the second segment reversed. On squaring and averaging over nondiagonal entries, the two cross terms have the same mean by symmetry. The diagonal terms on the right give the extra term displayed.
3. For the endpoint $X_l$ of a stationary $U$-walk, write $U_i^l x$ for the law of $x_{X_l}$ given the start $i$. Test at a point determined by $i$ and apply the variance inequality backward to the last step and then to the successive lists of barycenters. Stationarity subtracts $q_g$ in the mean at each replacement. With the conditional barycenter or the starting position as test point this gives, respectively,
\[
\mathbb E_i v(U_i^l x)\ge\sum_{g<l}q_g,\qquad
E_{U^l}(x)\ge\|x^l-x\|_2^2+\sum_{g<l}q_g .\tag{20}
\]

If $U$ has comparison $\gamma$, then for $s\ge1$ and $0<\theta<1$
\[
U_*=(1-\theta)U^s+
\frac{\theta}{s+1}\sum_{j=0}^s U^j
\]
has comparison at most $8/\theta+\gamma/[s(1-\theta)]$. Indeed some $g<s$ satisfies
\[
(\theta/2)\|x-m_g\|_2^2+s(1-\theta)q_g\le E_{U_*}(x)
\]
by averaging with (20), midpoint convexity of squared distance and $1/(2s)\le1/(s+1)$. Compare independent points through $m_g$ using (19) to get $\sqrt{V(x)}\le2\|x-m_g\|_2+\sqrt{\gamma q_g}$. Apply Cauchy.

### A bound in terms of branch probabilities

Consider a sequence of rational symmetric stochastic kernels $P$ of orders $M\to\infty$, with
\[
P=\sum_{v\in\mathcal A}p_v P_v,\qquad
p_v>0,\quad\sum_v p_v=1,\qquad a=\sum_v p_v\log_2(k_v/p_v)>0 .
\]
The alphabet $\mathcal A$ is finite. Each branch $P_v$ is doubly stochastic with at most $k_v$ possible destinations in each row. Transposition permutes the branches preserving $p_v,k_v$. The alphabet, probabilities and bounds are fixed along the sequence. In the absence of a comparison family we can choose a placement of the $M$ sites in a test space with
\[
L E_P(x)\le (4a+o(1))v(x),\qquad v(x)>0.\tag{21}
\]
If the spaces had no distinct points a comparison family would be immediate using cycles padded with holds.

To prove (21), a failure on an unbounded subsequence would give $v\le A L E_P$ on all placements there, with a fixed $4Aa<1$. We use one sufficiently large member to construct a comparison family. The kernel of each stage of the construction, except the singleton start, will have the form
\[
U=(1-\xi)P_{\rm copies}+\xi J .
\]
Here the vertex set is partitioned into copies of the $M$ sites of $P$, and $J$ is an involution on all sites, allowing fixed points. The branches have probabilities $(1-\xi)p_v,\xi$, row bounds $k_v,1$, and mean cost $a_\xi=(1-\xi)a+H_2(\xi)$. For the initial singleton take every branch to be the identity. Choose a rational $0<\xi<1$ small enough, $p>0$ and small $\zeta,\theta>0$, with $\theta<1$, so that
\[
\frac{4A}{1-\xi}<p(1-\theta)^2,\qquad
p(a_\xi+\zeta)<1.\tag{22}
\]
This is possible by $4Aa<1$ and continuity.

Suppose the old $U$ has comparison $\gamma$. Form $U_*$ above with $s=\lfloor pL\rfloor$. For each length $j\le s$ choose branches independently, with cost $Z=\log_2(k/r)$ for a symbol of probability $r$ and row bound $k$. The sum of these costs exceeds $s(a_\xi+\zeta)$ with probability at most $\epsilon_s=e^{-c_1s}$ for some fixed $c_1>0$. Indeed $Z\ge0$, and for small $\lambda>0$ one has $\ln\mathbb E e^{\lambda Z}<\lambda(a_\xi+\zeta)$ by the derivative at zero. Apply the exponential moment bound to the $s$-term sum. Each retained word has support bound the product of the $k$'s, at most $2^{s(a_\xi+\zeta)}$ times its probability. Even taking the union over lengths, each row has at most $(s+1)2^{s(a_\xi+\zeta)}$ retained destinations. Truncation is symmetric by reversal with symbol transposition.

Conditional on any branch word a uniform start remains uniform at every time. The mean energy of one step of that word is at most $E_U/r_*$ for the smallest branch probability $r_*>0$. Cauchy on paths bounds the discarded contribution to $E_{U_*}$ by $w E_U$, $w=s^2\epsilon_s/r_*$. Transfer the discarded mass to the diagonals, giving $U_*'$. Then $(U_*'+wU)/(1+w)$ has energy at least $E_{U_*}/(1+w)$. Its row support including the diagonal is at most $\theta M$ for large $M$ by (22) and the fixed support bound on $U$. Multiply by $(1-\theta)M$, round each entry up and fill the diagonal to row sum $M$. This is symmetric. Divide by $M$ to obtain $U'$ with comparison
\[
\beta=\frac{1+w}{1-\theta}
\left(\frac8\theta+\frac{\gamma}{s(1-\theta)}\right).
\]

Now give every old vertex a new copy of $P$. Use all $M$ sites of each copy to realize the integer entries of the corresponding row of $MU'$, matching opposite off-diagonal units and leaving diagonal units fixed. This is the involution $J$ for the new $U$. Denote mean internal energy by $I_0$ and matching energy by $J_0$. Project every copy to its barycenter. The mean squared movement is at most $AL I_0$, and both ends of the matching are uniform on all sites. Thus the projected step, with kernel $U'$, has root energy at most $2\sqrt{AL I_0}+\sqrt{J_0}$. Comparing independent points via the copy centers, the new independent-pair root energy is at most
\[
2(1+\sqrt\beta)\sqrt{AL I_0}+\sqrt{\beta J_0}.
\]
The new step energy is $(1-\xi)I_0+\xi J_0$, so Cauchy yields comparison
\[
F(\gamma)=\frac{4AL(1+\sqrt\beta)^2}{1-\xi}
+\frac{\beta}{\xi}.
\]
At fixed $M$ its limiting ratio to $\gamma$ as $\gamma\to\infty$ is
\[
\frac{1+w}{s(1-\theta)^2}
\left(\frac{4AL}{1-\xi}+\frac1{\xi}\right).
\]
This is strictly below one for a sufficiently large member of the subsequence by (22). Freeze that member and choose finite $\gamma_0\ge1$ with $F(\gamma_0)\le\gamma_0$. Iteration yields orders $M^j$ and comparison $\gamma_0$. Clearing the rational denominators of $P$ and $\xi$ gives one fixed finite regular degree independent of $j$. Connectivity follows by testing two distinct values constant on components.

### Degree and order

Duplicate arcs if needed to have degree $d_0\ge3$. Replace each vertex by a cycle on $d_0$ sites, one per outgoing arc, and join opposite slots or retain a hold for a fixed slot. This gives a connected degree-three graph. For its energy $E$, projection to one representative per cycle has root mean square movement at most $d_0\sqrt{3E/2}$. Indeed within a cycle use paths of length at most $d_0$, charging each squared side at most $d_0^2$ by Cauchy and counting starting points. The squared cycle side sum is at most $3/2$ times the total number of sites times $E$. The energy of old arcs at their slot endpoints is at most $3E$, with both slot marginals uniform. Thus the root independent-pair distance is at most
\[
2d_0\sqrt{3E/2}+\sqrt{\gamma_0}\,(2d_0\sqrt{3E/2}+\sqrt{3E})
\]
by going through the representatives. Denote this fixed comparison by $\gamma'$, squaring the coefficient on $\sqrt E$.

For order $D'=d_0 M^j$ let $D$ be the least power of two at least $D'$. Add $D-D'$ leaves, each attached to a distinct original vertex, and fill with holds to degree four. Denote the new energy by $E$. The original energy is at most $4D/(3D')$ times $E$, hence at most $(8/3)E$. Send each leaf to its neighbor and keep the other vertices fixed. The mean squared movement is at most $2E$. The projected law has density at most two relative to uniform on the old graph. Comparing independent samples through their projections, the three-segment inequality gives
\[
V\le3\big(4E+4\gamma'(8/3)E\big).
\]
We have a comparison family, proving (21) by contradiction.

## 5. From edge sites to walks of length two

Take $c=175860593/500000000$, $\gamma=449086912117/500000000000$. Since
$(3c)^2\gamma<1$, choose $A\ge65536,\ k\ge9$ large and $\epsilon>0$
small, then $t$ as in §1 and finally $b$ a sufficiently large multiple of $t$,
keeping
\[
\gamma\left[\frac{3c(1+64/A)(1+2^{kt}/(kb))}
{(1-\epsilon)(1-2/\sqrt k)}\right]^2<1.
\]
For example take $\epsilon=10^{-8}$, $A=64\cdot10^8$,
$k=(2\cdot10^8)^2$ and $2^{kt}/(kb)\le\epsilon$. The factor
multiplying $3c$ is at most $(1+\epsilon)^2/(1-\epsilon)^2$.
Suppose the circuit hypothesis holds on an unbounded sequence of lengths.
Let $n_3$ count the trivalent vertices of the graph of §2, whose
$M$ edges carry the walk $H$. By connectedness $n_3$ is at least
the number of leaves minus two, hence at least $kmb-2$. With (12)
this gives $L/\log_2 m\to1$ where $L=\log_2 n_3$ in §§5–7 and the powers and coding arguments in proof.md.
Thus (17)–(18) give for all large members of the sequence
\[
L E_H(y)\ge\gamma v(y)\tag{23}
\]
on every placement of the edge sites. Assume for contradiction that
there is no comparison family. We will apply (21) on the $n_3$ vertices.

All the following metric estimates, including (23), are homogeneous.
We can change distance units separately for each placement obtained in
(21), making its variance one and retaining (23) for all lists in the
same space in the new units. The root variance is the distance in root mean
square to the constant lists, so changing a list by $o(1)$ in root
mean square changes its root variance by $o(1)$. For doubly stochastic
kernels, also allowing nonsymmetric kernels in the definition of $E$,
both marginals are uniform, so the same holds for root energies by
the triangle inequality.

### The walk on vertices of degree three

Remove all leaves, keeping the trivalent end of each pendant edge as a
fixed slot. Each remaining vertex has three slots. A step follows a slot
to its partner under the edge involution, staying at the vertex for a
fixed slot. In $K_j$ take $j$ steps starting with a uniform slot
and subsequently choosing uniformly between the two slots other than
the arrival slot. Take $K_0=I$. Reversal preserves the path law with
a uniform start, making these kernels symmetric. Every departing and
arriving slot is marginally uniform by induction, with multiplicities
retained even for loops or repeated edges. Thus
$E_j(x):=E_{K_j}(x)\le j^2 E_1(x)$ by Cauchy along paths.

Call a sequence of vertex lists eligible if its variance tends to one
and $E_1=o(1)$. For such lists place edge sites at the midpoints of
the two trivalent entries, using the same entry twice on pendant edges.
A uniform trivalent slot sees a midpoint within $o(1)$ in root mean
square of the uniform vertex, so its variance is at least $1-o(1)$.
The uniform edge law dominates $3n_3/(2M)$ times this midpoint law,
since each edge receives at most two trivalent slots. Thus edge variance
is at least $(3n_3/(2M))(1-o(1))$ by minimization. A turn through a
trivalent vertex costs at most one quarter of the squared distance
between the opposite entries by geometry.md (4). A singleton turn
costs zero. Hence edge energy is at most $(3n_3/(2M))E_2(x)/4$.
The common factor cancels in (23), giving $L E_2(x)\ge4\gamma-o(1)$.

### Frames and barycenters

We need $d(a,b)\le\mathbb E d(X,Y)$ for coupled finite laws $X,Y$
with barycenters $a,b$. For any $x,y,a,b$ put
\[
F(x,y,a,b)=d(x,b)^2+d(y,a)^2-d(x,a)^2-d(y,b)^2.
\]
Then $F\le d(x,y)^2+d(a,b)^2$. Indeed test the two endpoints of
one diagonal of the quadrilateral with diagonals $xb,ya$ against
the midpoint of the other in geometry.md (8) and use the triangle
inequality through that midpoint. Subdivide $xy,ab$ into $p,q$
equal parts respectively. Apply this bound to every pair of parts and
sum. The left side telescopes in both indices, giving
$F\le(q/p)d(x,y)^2+(p/q)d(a,b)^2$. Taking the infimum over positive
integer $p,q$ gives $F\le2d(x,y)d(a,b)$. Meanwhile
$\mathbb EF(X,Y,a,b)\ge2d(a,b)^2$ by testing each variance
inequality at the opposite barycenter. This proves the desired bound.

Label the slots at each vertex in any order by $0,1,2$. Use three
copies called frames $a\in\mathbb Z/3$. Assign slot $j$ color
$a+j\bmod3$. A color move follows the specified color to the next
vertex, selecting the unique offset assigning that color to the arrival
slot. This is an
involution, including on a fixed slot. Given a uniform start on
framed vertices, every fixed color uses a uniform base slot.
Thus for a fixed word of length $b_0$ and a list $x$ copied
from the base the mean squared displacement is at most $b_0^2 E_1(x)$
by Cauchy, since all moves preserve uniformity.

## 6. A return walk with single and paired excursions

### The first frame and the core

Use an auxiliary complete bipartite graph with three labels on each
side. The left labels are $A=0,B=1,S=2$, the last called a marker.
Right labels are $0,1,2$. The edge joining $h$ to $i$ has color
$h+i\bmod 3$. Lift the framed graph of §5 to its product with
these labels by following the same color on both graphs. Each move
is still an involution. Every right vertex has one neighbor of each
left type. Regard the right vertices as edges joining their $A,B$
neighbors. These form a cubic bipartite multigraph, called the core.
Each core edge also names its adjacent marker and one slot there.
Thus a uniform core edge is a uniform marker and uniform slot.

### The trace with unequal conductances

Each right vertex gives a triangle on its three left neighbors. On the
two arms incident to the marker put conductance 1. On the arm joining
the two hidden labels put conductance $\lambda$, where
\[
r=.3518085,\qquad p_n=(1-r)r^{n-1}\quad(n\ge1),\qquad
\lambda=\frac{3r}{(1-r)(2-r)}.
\]
The marker degree is 6. The walk proportional to conductance at a
hidden vertex has three marker arms and three core arms, so its first
hit of the markers is almost surely finite.

Unfold the cubic core into a tree of formal paths. With $A_{\rm tr}$
the adjacency matrix on this tree, the inverse of
$3(1+\lambda)I-\lambda A_{\rm tr}$ has entry $G_0 u^d$ at tree
distance $d$, where
\[
u=r/2,\qquad 3(1+\lambda)u=\lambda(1+2u^2),\qquad
G_0=1/(3(1+\lambda)-3\lambda u).
\]
The equations check the inverse at and off the source. Its rows are
summable since $2u<1$. Equivalently, the geometric series for the
hidden transitions converges in row norm with survival factor
$\lambda/(1+\lambda)<1$. Multiplying that series by the exit
probability $1/(3(1+\lambda))$ along a specified marker arm gives
precisely this inverse. Unfolding preserves all trajectories including
repeated physical vertices and parallel edges.

On departing a marker choose an incident core edge uniformly and then
one of its ends uniformly. The probability of exiting at that formal
edge is $G_0(1+u)=(1-r)/3$. For a particular edge $n\ge1$ turns
away it is $G_0(1+u)^2u^{n-1}/2$, by the four endpoint distances
$n-1,n,n,n+1$. There are $2^{n+1}$ such edges. Thus the positive
return kernel on markers is
\[
R_0=(1-h_0)I+h_0P,\qquad h_0=(2+r)/3.
\]
Here $P$ is symmetric by reversal, with length law **$p_n$**.
Coincidences of actual markers do not remove any positive-radius terms.
In physical terms $P$ chooses a uniform slot of a marker, giving
an initial core edge, then makes $n$ turns in the core and takes
the marker of the last edge. Choose the first end uniformly and
continue at opposite ends on all later turns. At each turn either
of the two other edges there is equiprobable. Keep the entire path,
including choices among parallel edges.

### A second finite frame

We require random colors on core edges with reversible transport and
an exact joint law on pairs of short paths. Fix cyclic port orders at
all core vertices. On the finite set of reduced words in three colors
of length at most 48 use the three stack involutions, fixing a word
if a push would exceed the cutoff. Let $G$ be the finite permutation
group generated by them. No nonempty reduced word through length 48
is the identity, by applying it from the empty word. Thus from any group
element, distinct reduced words of length at most 24 lead to distinct
elements by right multiplication, as is seen by reversing one of the
words and canceling the common part.

At a core vertex keep a state consisting of a group element $b$,
a table $\sigma:G\to\{1,-1\}$, and an offset $a\bmod3$.
Assign port $j$ the new color $a+\sigma(b)j\bmod3$. Crossing
an edge of new color $i$ multiplies $b$ on the right by generator
$i$ and keeps the table. Set the new offset to give the arriving
port color $i$. Reversal restores the state. Represent a state on
an edge at its $A$ end, transporting to its $B$ end when needed.
An edge turn identifies the two states at the common end, hence is
bijective with its inverse given by reversing the turn.

Condition a uniform state at the initial edge on a specified color
there. For any fixed group element and table this determines the offset
uniquely. In the tree of formal paths from that edge, the remaining
two colors are assigned by independent fair swaps at all distinct
turn vertices along any two prescribed paths of at most 15 turns.
Indeed, fix a possible pair of colored paths. From the starting
$A$ end, the distinct tree vertices used correspond to distinct
reduced prefixes of length at most 16, including the initial edge
when proceeding from its $B$ end. Their table entries are independent.
Thus every consistent choice of colors on the two paths has the fair
swap probability, even if they meet again in the actual graph.
This argument uses the probabilities of specified paths and therefore
also applies to fixing the colors and tracing the physical paths.

At a marker choose a uniform cyclic rotation assigning the three new
colors to its three slots. Give the slots independent uniform edge
states conditional on these colors and independent fair bits assigning
opposite signs to $A,B$ in each slot. These data form the extra
frame. They have fixed finite multiplicity independent of graph order.
On an excursion carry the active edge state through all turns with
its sign bit unchanged. At the arriving marker use the unique rotation
giving the arriving slot its terminal color. Transport both inactive
slots by relative cyclic offsets from the active one, preserving
their bits and ranks in fixed orderings of edge states of the required
colors. All these orderings have equal lengths. Reversing a prescribed
physical path restores the initial frame.

Each labeled excursion now consists of a starting new color, $n$
successive nonzero differences of new colors modulo three and a sign
specifying the first end. Subsequent signs alternate. This determines
the entire lifted path from any starting marker with extra frame.
Following the reversed sequence of colors and signs undoes it. Hence
each labeled excursion acts by a permutation. The uniform choices of
these data conditional on $n$ project from every frame to the original
length-$n$ law of $P$.

A prescribed uniform length-$n$ path also has a useful description
in the original first-frame colors. Choose a uniform starting right
label, choose the first intermediate left label uniformly in $A,B$,
alternate those labels, and at each turn choose one of the two other
right labels uniformly. Insert the marker label at both ends. The
successive label pairs give $2(n+1)$ original colors by addition.
The law of this color word is independent of the initial physical
vertex and first frame. This proves the fixed-word property used below,
including on products starting from any extra frame.

### The directed length law

The geometric law $p_n$ will be used for the variance estimate.
For the walk itself use the following different law $\pi_n$. With
$\beta=.027828208,\ \chi=.073577787,\ \rho=1-\beta$ and the exact rational
$e,z,h,b_*=h/\rho^2$ of geometry.md §7, put
$\nu=.99012196982$,
\[
(a_1,\ldots,a_9,a_{\ge10})=(.9931225,.9862279,.9828039,.9802183,.9784068,.9768218,.975817,.9753498,.975117,.9738611),
\]
\[
w_n=2^{-58}\left\lceil\frac{2^{58}}{2a_n-(\rho+e)a_n^2/\rho^2+(z/\rho^2) a_n\nu}\right\rceil.
\]
Set $\kappa=1/\sum_n p_nw_n,\ \pi_n=\kappa p_n w_n$ and
$\bar a=\sum_n\pi_n a_n$. All weights are positive rationals.
The two sums reduce to nine terms and a tail with $p$-mass $r^9$.
The registered calculation `certify.py` checks $\bar a>\nu$, so
\[
\pi_n(2a_n-(\rho+e)a_n^2/\rho^2+(z/\rho^2) a_n\bar a)\ge\kappa p_n
\qquad(n\ge1).\tag{24a}
\]
Write $\Pi$ for the uniform symmetric path law with lengths $\pi_n$.
Conditional on length it is identical to $P$.

### Orientation

Write $w=i_0\cdots i_n$ for the string of new colors. For $n\le15$
put $V=(0,50,79)$, and compute
$z_j=(-1)^{j-1}(V_{i_j}-V_{i_{j-1}})$ for $1\le j\le n$.
Use the sign of their sum. At zero use the central term in odd
length and the sum of the central pair in even length. These tie tests
cannot vanish since the values are distinct and have no nonconstant
three-term arithmetic progression. Negate the result when the smaller
of $w$ and its reverse in lexicographic order is in the 283-string
list `FLIP` in `certify.py`. Call the resulting sign $\omega(w)$.
It satisfies $\omega(\operatorname{rev}w)=(-1)^n \omega(w)$, since the
individual terms transform by this rule in reverse order.

Define the directed kernel $T$ by the same color and length law
as $\Pi$. For $n\le15$ take $\omega(w)$ as first
sign. For $n>15$ use an independent fair first sign. Reversing a
short path with first sign $\omega(w)$ gives first sign
$(-1)^{n-1}\omega(w)$, the opposite of the prescribed one on the reverse.
Thus $T$ is doubly stochastic and its symmetric part is exactly
the lifted symmetric excursion, projecting to $\Pi$. This uses the
permutations above and reversal invariance of the color and length
law. Its incoming and outgoing arms at a fixed framed marker on
short physical paths have densities zero and two in some order,
with density one on long paths in both arms.

Fix an eligible physical list $x^0$ as in §5. We will use any
list $y$ on markers with extra frames at root mean square distance
$o(1)$ from the copied $x^0$, always measured in the original
units after variance normalization. In particular $E_T(y)=o(1)$.
Indeed on copies its energy equals the symmetric energy, and
conditional on $n$ a symmetric path is a mixture of original
color words of length $2(n+1)$, independent of the initial
physical framed vertex. Each has energy at most $4(n+1)^2 E_1(x^0)$
by §5, with finite mean bound under both $p$ and $\pi$.
The same smallness transfers to $y$ by the triangle inequality.

### Variance on the markers

Let $T_j$ be $T$ conditional on length $j$. For a list $y$
as above take $x_i$ to be its barycenter over extra frames at
marker $i$. Measure squared distances in units of $4\gamma/L$
except where original units are specified. Using the rows of $P$
with lengths **$p_n$**, set
\[
b_i=\operatorname{bar}_{P_i}x,\qquad m_i=[x_i,b_i]_{1/2},
\qquad q=\mathbb E_i v(P_i x).
\]
We claim
\[
q\ge g-o(1),\qquad
g=\frac{9\lambda}{h_0(1+2\lambda)}
=\frac{81r}{(1+r)(2+r)^2}.\tag{24}
\]
By (19), $E_P(m)\le q$. With $n_0$ markers extend $m$ to a
list $v$ on all left vertices. We can make the sum of conductance
times squared length over unordered arms at most
$3n_0 E_{R_0}(m)=3n_0 h_0 E_P(m)$.

Indeed delete the hidden vertices one at a time. For incident conductances
$c_i$ to other vertices of sum $c>0$, add $c_i c_j/c$ to each
pair $i\ne j$ once. Keep original degrees by filling diagonal holds.
This gives the walk skipping the deleted vertex by the geometric series
of holds there. All deletions are possible because markers are reached
almost surely. At the end the degrees are 6 and the kernel is $R_0$.
Restore vertices in reverse order at the neighbor barycenters of weights
$c_i/c$. By averaging the variance inequality over a test point with
that same law, the cost of the restored arms is at most
$\sum_{i,j} c_i c_j d^2(v_i,v_j)/(2c)$, exactly the cost being removed.

Let $A_1,A_2$ be the mean squared lengths on marker arms and core
arms respectively. There are $3n_0$ triangles, whence
\[
2A_1+\lambda A_2\le h_0 q .
\]
Project $v$ to $z$ by barycenters over the three first frames and
three left labels at each physical vertex. A prescribed physical
nonreversing two-step path bijects its nine initial and nine terminal
copies. The colors are determined by the starting offset and recovered
in reverse from the terminal offset. For fixed offset the three left
labels produce all three unordered types of triangle arms once each,
since the change in label is a fixed nonzero increment. By the coupled
distance bound of §5, the projected length is bounded by the sum of
the three conditional mean lengths divided by three. Take root mean
squares over uniform physical paths. Each oriented arm is equally likely
before conditioning on type, since each copy has six equiprobable
nonreversing paths. The root mean square triangle inequality and Cauchy
on the two marker types give
\[
3\sqrt{E_2(z)}\le2\sqrt{A_1}+\sqrt{A_2}.
\]

For eligibility revert to original units. Then $x$ is within $o(1)$
in root mean square of the copied $x^0$ by the coupled barycenter bound.
The fixed-word estimate gives $E_P(x)=o(1)$ since $p$ has finite
second moment. Thus $q=o(1)$, and $m$ has the same closeness by
the row variance inequality. Both $A_1,A_2$ tend to zero. From either
hidden left label choose a fixed nonreversing two-color route to $S$.
Its mean cost over uniform physical framed vertices tends to zero
because it accounts for a fixed positive fraction of the marker arms.
It ends uniformly at the markers. Compare there to the copies of
$x^0$ and return on those copies at cost at most $4E_1(x^0)$.
This proves the same closeness for $v$, hence for $z$, which is
eligible. Returning to the units of (24), §5 gives $E_2(z)\ge1-o(1)$.
Now $9-o(1)\le(2+1/\lambda)(2A_1+\lambda A_2)$, proving (24).

### The two directed arms

At a fixed initial marker use the uncolored paths as words with symmetric law $\Pi$, hence length law $\pi_n$. For fixed word the frame transport is bijective, so the barycenter of its actual endpoint entry over initial frames is the corresponding entry of $x$. The outgoing and incoming arms have densities $1+\sigma,1-\sigma$ on the short words, with the orientation sign $\sigma$, and both have density one for lengths above $K=15$. Use four equal copies of every long word with identical endpoint entries. Independently for each slot take a uniform two-element subset of the four indices and use signs positive on that subset and negative on the other two, sharing this assignment across long words of the slot. This extra averaging only represents the two arms in the proof. For every assignment both arms project to exactly the required laws. Each slot is balanced at each length for each frame. Indeed for each fixed short color string starting at the slot color there are two equally likely first-end choices giving opposite signs. The virtual copies balance the long words separately. Different slots have zero sign correlation by the independent swaps and subsets. The long copies have correlation one or $-1/3$ with one another in the same slot and zero with short words. The proof can use a finite law by merging long copies with identical slot, index and list of endpoint entries over all frames, since only finitely many vertices and frames occur and all long words have the same scale.

For two short words in one slot of lengths $u,v$ put $h'=\min(u,v)$. At initial color $i$, let $s_i(z)$ be the sign with positive initial end for a sequence $z$ of nonzero color increments. For a length-$k$ prefix $t$, sum over sequences extending it to form
\[
L_k=2\sum_{|t|=k}\left(\sum_{|z|=u,\ z\succeq t}s_i(z)\right)
\left(\sum_{|w|=v,\ w\succeq t}s_i(w)\right).
\]
By the two-path color law the correlations are the means over $i$ of the following ratios,
\[
\frac{-L_0}{2^{u+v+1}},\qquad
\frac{L_k-L_{k+1}}{2^{u+v-k}}\quad(0\le k<h'),\qquad
\frac{L_{h'}}{2^{u+v-h'+1}} .
\]
These count opposite initial ends, a common initial end and divergence after $k$ turns, and full overlap of the shorter path. Indeed each possible pair of increments in an overlap class is equally likely. The factor two counts the two initial end assignments, and on opposite ends one sign changes. The registered calculation `certify.py` checks that the minimum is $-2/3$.

By double stochasticity, $E_{T^2}(y)$ is the average squared distance between independent incoming and outgoing endpoints at a uniform framed marker. A match (first terminal color equals second initial color) means equal slots. This has probability $1/3$ even given lengths, by balance. Put $\chi_{nm}=\chi-\delta_{nm}$ from geometry.md §7. Denote by $d'$ half this energy after weighting each match by $1-3(\beta+\chi_{nm})$ for lengths $n,m$, leaving mismatches unchanged, without normalization. It is the averaged half-energy of
$(a-\chi_{nm})(G-T)+g(H-R)$ in geometry.md notation: on either slot event symmetrizing the two arms gives sign factor $1-s_i s_j$, since the length multiplier is symmetric.

### Applying the cone inequality at ten scales

At a fixed marker write $i$ for a word, $x_i$ for its projected
endpoint and $y_{fi}$ for the endpoint in frame $f$. Write $a_i$
for the scale of its length. Use the barycenter $o$ of the $x_i$
with weights $a_i/\bar a$ relative to $\Pi$. In the tangent cone
at $o$ put
\[
Z_i=\log_o x_i,\qquad X_i=(a_i/\rho)Z_i,\qquad Y_{fi}=\log_o y_{fi}.
\]
First variation at $o$ centers the $X_i$ at the tip under $\Pi$.
Frame transport and the variance inequality at $x_i$ give
$\mathbb E_f K(Z_i,Y_{fi})\ge\|Z_i\|^2$ by contraction of logarithms.

Use geometry.md (12) with its split kernel $P$. By contraction and row sum $\rho$, $\rho y_I-y_P$ is bounded above by the half energy in the original space. Averaged, this half energy is $d'+\mathscr E_{\chi G}(y)$, the latter using density $\chi_{nm}$ on same-slot pairs.
After substitution, the source product $x_B$ in (12) uses conditional density
$a_i a_j(z+h\sigma_{ij}+F(i,j))/\rho^2$ on independent words in a common
uniform slot, where $\sigma_{ij}$ is the frame-averaged sign product and $F$ is the overlap correction of geometry.md §7.
On expanding cone products, the norm term for word $i$ is $(z/\rho^2)a_i\bar a$, since both $T_0$ and $F$ annihilate functions of length within a slot.
All pair coefficients are positive, so contraction bounds the subtracted squared distances by those on $x$. Averaging over initial markers and applying (24a) (as the cost to $o$ under the trace law dominates its minimum there),
\[
\mathscr E_P(y)=d'+\mathscr E_{\chi G}(y)\ge\kappa q-\mathcal L,\tag{25}
\]
\[
\mathcal L=\tfrac12\mathbb E_{\Pi,\Pi;\,\mathrm{same\ slot}}
\left[a_i a_j\frac{z+h\sigma_{ij}+F(i,j)}{\rho^2}\,d^2(x_i,x_j)\right].
\]

### Paying the projected and split terms with single excursions

For independent core paths from a common uniform edge fix lengths $n,m$ and let $h'=\min(n,m)$. The table gives the conditional probabilities and reduced turn count $J$ from one terminal edge to the other:

| Departure and overlap | Probability | $J$ |
|---|---:|---:|
| Opposite ends | $1/2$ | $n+m$ |
| Same end, entire shorter path shared | $2^{-1-h'}$ | $\lvert n-m\rvert$ |
| Same end, divergence after $k<h'$ turns | $2^{-2-k}$ | $n+m-1-2k$ |

The initial ends agree with probability half, as do successive common turns. Reversing the first path and erasing the common segment reduces two turns through a divergence vertex to one. Given the class (including $k$) and $(n,m)$, the surviving path is uniform among formal paths of radius $J$: each such path has equal completion counts in reverse (split at the edge for opposite ends; restore the unique third incident edge and nonbacktracking prefix at a divergence; restore the shared prefix for full overlap), retaining multiplicities on the unfolded tree.

The same reduction gives an exact full-frame identity for $\mathscr E_{\chi G}(y)$. Given lengths and class, the first physical endpoint is uniform by the completion counts. Even given the physical paths, its extra frame is uniform by bijective transport from the common slot. Reversing the first arm and appending the second cancels common turns and merges the divergence turns, transporting inactive slots by relative cyclic offsets. Thus the second framed endpoint is the transport of the first along the reduced path; for $J=0$ the full framed marker is restored. Since the symmetric part of $T_j$ is this lifted uniform length-$j$ excursion for $j\ge1$,
\[
2\mathscr E_{\chi G}(y)=\sum_{j\ge1}\mathbb E[\chi_{nm}{\bf1}_{J=j}]E_{T_j}(y).
\]
Let $\sigma$ and $F$ denote the class sign correlation and overlap correction (zero if either path is long, since averaging virtual copies gives zero). Draw $n,m\sim\pi$ independently and a class by the table. For $j\ge1$ set
\[
R_j=\mathbb E\left[{\bf1}_{J=j}\left(\chi_{nm}+a_n a_m\frac{z+h\sigma+F}{\rho^2}\right)\right]\ge0.
\]
Let $C_j(x)$ be the mean squared distance on markers between a uniform core edge and the end of a uniform $j$-turn path. Then $2\mathcal L=\sum_{j\ge1}\mathbb E[{\bf1}_{J=j}a_n a_m(z+h\sigma+F)/\rho^2]C_j(x)$ and $E_{T_j}(y)\ge C_j(x)$ (by symmetrization, bijective frame transport, the barycenter bound of §5 and Cauchy), so $2\mathscr E_{\chi G}(y)+2\mathcal L\le\sum_{j\ge1}R_j E_{T_j}(y)$.

### One block of the directed walk

Set $t=(1-\beta-\chi+\sum_{j\ge1}R_j)^{-1}$. Take the following mixture
of permutations on the full framed marker set.

* Give every ordered pair of independent excursions of $T$ its
  product weight times $t$ on a mismatch and times $t(1-3(\beta+\chi_{nm}))$
  on a match.
* Give a single excursion of $T_j$ total weight $tR_j$.

These weights are nonnegative and sum to one: $0<\chi_{nm}<1/3-\beta$, with mean $\chi$ by centering.
By (24)–(25) the energy on $y$ is at least
\[
t\left[2d'+\sum_{j\ge1}R_j E_{T_j}(y)\right]
\ge 2t(\mathscr E_P(y)+\mathcal L)\ge 2t\kappa q\ge 2G-o(1),\qquad G=t\kappa g.\tag{26}
\]
We will use one adjustment of the matched pairs to reduce the
description cost while keeping this energy bound.

Represent each turn by its end sign and its magnitude, the nonzero
increment of the new color modulo three. At a match the same marker
slot is used, the active edge state and sign bit continue and the
other ranks and bits are carried by their relative cyclic offsets.
Merge adjacent letters of equal sign by adding their magnitudes
modulo three and retaining that sign. Delete both if the sum is
zero. This preserves the action because turns at one end identify
the same state at that vertex. A zero sum returns to the initial
edge with its original state. Each merge shortens the word. Two
available merges are disjoint or overlap on a same-sign triple,
where both choices reduce to the same sum. Induction on length
proves uniqueness of the final alternating word. The starting color
and this word determine the terminal color by addition and suffice
for the full permutation, including the inactive ranks. The initial
and final rotations are determined by the respective active colors
and slots, and an empty reduced word restores the entire framed marker.
No independence of the table on long runs is needed for this identity.

For a matched pair with total internal length at most 15, reduce the
product. The reduced word is nonempty. Otherwise the two alternating
words must be exact inverses, since complete cancellation can only
erase successive inverse letters at their junction. The reversed
color string would then have the inverse first sign, excluded by
$\omega(\operatorname{rev}w)=(-1)^{|w|-1}\omega(w)$ with $|w|$ the number
of colors. If the first sign of the reduction differs from $\omega$ of
its resulting color string, exchange all signs in both excursions.
This commutes with reduction, giving the desired sign and leaving
the entire color sequence intact. All other blocks are unchanged.

For original color strings $w,v$ of such a matched pair consider
the companion $(\operatorname{rev}v,\operatorname{rev}w)$.
Before adjustment its signed words are the reversed ones with signs
exchanged. The preferred sign on the reduced string satisfies this
same rule. Hence the decision to exchange is identical for companions.
On exchanged pairs the new product acts by the inverse of the old
companion product. The companion involution preserves weights since
the lengths are transposed and the match preserved. The symmetric
part of the block kernel is thus unchanged, including for fixed
companions. Denote the resulting directed kernel by $D$. It is
doubly stochastic and still satisfies (26).

## 7. The arithmetic of the run bound

Use “Powers and finite rational branches” and “Encoding the product”
in proof.md, which derive (A1)–(A2) and (B1)–(B2) from §6 above.
This section bounds the rate in (B2). Here $P_i$ denotes the run law
at color $i$ in (B2), and $Y,M$ are the word weights of (B1).

### Length before reduction

Let $J$ be the total internal length in a completed run before
any reductions, counting a matched pair by its two original lengths.
For a single excursion of the second alternative in the sampling bound
only its new length $j$ is counted. Write
\[
y(z)=\sum_{n\ge1}\pi_n z^n,\qquad
m(z)=t\left(\sum_{n,m}(1/3-\beta-\chi_{nm})\pi_n\pi_m z^{n+m}+\sum_{j\ge1}R_j z^j\right).
\]
Given any initial color the probabilities of the three block types
and the corresponding length distributions agree. This uses the
independent uniform starting color of the second excursion before
the match test. Thus the generating functions $f_0,f_1$ of $J$
at the two phases are independent of starting color. Equivalently
one may sum (B1) at each total length in increasing order. Since
$m(1)=1-2t/3$ (the $\delta$ correction has zero mean; for $m'(1)$ include $t\cdot2\sum_{n\le9}n\pi_n r_n$ from geometry.md §7), this gives
\[
\begin{split}
f_0(z)&=\frac{2t\,y(z)/3+2m(z)/3}{1-m(z)/3},\qquad
f_1(z)=y(z)(2/3+f_0(z)/3),\\
f_0'(1)&=\frac{2t\,y'(1)/3+m'(1)}{1-m(1)/3},\qquad
f_1'(1)=y'(1)+f_0'(1)/3 .
\end{split}\tag{B3}
\]
For the law $P_i$, mix these two experiments in proportions $1:t$.

### Outward bounds

The experiment `certify.py` takes $U=2^{58}$ and computes with integers
and exact rationals. Its globals `B, xx, e, c, kappa` are $\beta,\chi,e,b_*,\kappa$.
`check_pole` implements the padded Schur tests of geometry.md §7. The sign table checks reversal at every short word. The longest exception has twelve colors, so above
eleven turns a nonzero running score determines the sign immediately. In
`single_weights` the entries of each prefix tally are the sums defining
$L_k$ in §6, so the three ratios there cover all pairs, including
complete overlaps.

Keep $\lfloor U\pi_j\rfloor/U$ through length 35. Write $u,v$
for the mass and first moment of this sublaw. Using the overlap table
and these lower weights gives lower single masses $R_j^-$. Since
$a_n\le1,\ z+h\sigma+F\le z+h+f_*<3h$ and $j\le n+m$, each single
multiplier satisfies $0\le\chi_{nm}+a_n a_m(z+h\sigma+F)/\rho^2\le\chi+\max|\delta|+3b_*$,
so the missing mass and missing first moment are at most
\[
(\chi+\max|\delta|+3b_*)(1-u^2),\qquad (\chi+\max|\delta|+3b_*)(2\mu-2uv),
\]
respectively, where $\mu$ bounds $y'(1)$ above using the exact
geometric tail from length 10. These give an interval for $t$ by
reciprocals and an upper bound on the single first moment. Round the
interval outward to $t_-,t_+$ and the moment upward on the same grid.
After rounding $R_j^-$ down once more, an upper bound for each $R_j$
is this last number plus $1/t_--1/t_++1/U$.

Use these same bounds and $(\lfloor U\pi_j\rfloor+1)/U$ in (B3).
See “Excess via a pending turn” in proof.md for upper bounds $e_i$
on the expected excess of final length over 18 at color $i$.
`excess` returns a bound on their average.

### Lower masses by grade

Compute submeasures of $F=R^{(0)}$ and $Z=R^{(0)}+tR^{(1)}$
from the positive formulas
\[
F=\tfrac23(M+tY)+M*F,\qquad
Z=\tfrac23(M+2tY)+(M+tY)*F .
\]
In $Y$ and in the singles retain lengths through 15. In the matched
part of $M$ retain input totals through 15 and first add all weights
giving the same adjusted word. Thus both retained laws use the
prescribed first sign on each color string. Give each component its
length **after** this adjustment as grade. It is positive. In products
add grades even when the output shortens. Induction on grade proves
that keeping grades through 19 gives lower masses. The code rounds
products down in units $1/U$ and uses $t_-$ in positive numerators.
It may drop any small terms, since every term is nonnegative. In
particular discarding an entry of $F$ loses only its future
contributions. Divide the resulting $3Z$ by $1+t_+$, rounding
down, to get $\widehat p_w\le P_i(w)$. The excess bound does not rely on grade pruning.

For the exact bit operations implementing these reductions see
“Word representation” in proof.md.

### A floor using signed increments

Give each turn from color $i$ to $j$ score $\pm(V'_j-V'_i)$ with its end sign, $V'=(0,2,3)$. Sum to get $\phi(w)$. At every reduction equal signs allow telescoping, so scores add under reduced concatenation. The sign adjustment inside a block is made **before** computing its score. Write $\Phi(A)$ for the sum of score times weight over all three rows of a word law. Absolute convergence follows from the length bounds. For $Y,M$ in (B1) the terminal colors are uniform after normalization, since conditioning on an internal match preserves each uniform marginal, and sign adjustment leaves all colors fixed. Thus
\[
 \Phi(A*R^{(0)})=(\Phi(A)+|A|\Phi(R^{(0)}))/3
\]
for these two laws with total masses $1,1-2t/3$. Applying (B1) gives
\[
 \tfrac13\sum_i\mathbb E_{P_i}\phi
 =\frac{3\Phi(M)+4t\Phi(Y)}{2(1+t)}\ge\texttt{drift}.
\]

Indeed `vals` appends either next color with alternating signs from positive, negating the result for negative first sign in the calling loop. The sums `Yd` over color strings are nonnegative at each short length, and longer excursions have zero expected score. Thus `sumY/U` bounds $\Phi(Y)$ below and downward rounding of singles in $M$ is safe. Matched pairs above total length 15 have nonnegative mean at each length pair by additivity and the uniform color marginals, since these pairs are unadjusted.

For the rest, `Md` totals the retained scores of $M$ in grid units, including singles. For a pair of lengths $n,m$ the multiplier apart from $t$ on the product weights is between zero and one. Replacing $t$ by its lower endpoint costs at most $10^{-12}U$ in aggregate absolute mass units by the interval check. Flooring both word masses costs less than one further unit per pair since each mass is at most $1/6$ and $t<2$. Flooring $U\pi_n$ before integer division by $3\cdot 2^n$ gives the same floor as a single division. Including product flooring, the score error is at most
$45(10^{-12}U+2\cdot3\cdot14\cdot2^{16})<10^{10}$
by counting at most $3\cdot2^{n+m}$ pairs per split. Hence $(\texttt{Md}-10^{10})/U$ bounds $\Phi(M)$ below, giving the claimed bound using endpoint arithmetic.

Set $a=927/24$, $L(w)=(|w|-18)_+$ and
\[
 b(w)=2^{-a+\phi(w)/6-2L(w)},\quad
 u_w=\max(\widehat p_w,b(w)),\quad Z_i=\sum_w u_w
\]
within row $i$. The sum of these floors over all rows is below $3\cdot9872000\,2^{-a}$. In fact, omitting $2^{-a}$, average the sum over starting colors. Count the empty word once. For each first sign propagate unit weights at the three colors through length 100, weighting each extension by $2^{d/6}$ for turn score $d$ and alternating signs. Use upper bounds $1.122463,0.890899$ for $2^{1/6},2^{-1/6}$ by sixth powers. The script sums the three resulting weights per length divided by three with factor $4^{-(n-18)_+}$. The remaining sum is at most $8\cdot3^{18}(3/4)^{82}<1$ since each letter has two choices of weight below $3/2$.

Use the coding weights $u_w/Z_i$ in “Weights on messages” of proof.md. The adjusted price $c_w=\log_2(1/u_w)+\phi(w)/6-2L(w)$ is at most $a$. Consequently, summing over all colors and words with $d_i=1-\sum_w\widehat p_w$,
\[
 \sum_i H(P_i)\le \sum_{i,w}\widehat p_wc_w+a\sum_i d_i
 -\texttt{drift}/2+6\,\texttt{tail}
 +\tfrac{36}{25}\,\texttt{dz}/U.
\]
Use $c_w\le a$ on omitted mass and $\sum_i e_i\le3\,\texttt{tail}$. Restoring the score and excess under the true laws gives the next two terms. For the last term,
$\sum_i\log_2 Z_i\le(\sum_i Z_i-3)/\ln2\le(36/25)\,\texttt{dz}/U$,
using $U(\sum_i Z_i-3)\le\texttt{dz}<0$ below and
$\ln2\le2(1/3+1/81+1/1080)<25/36$ by integrating $2/(1-x^2)$ up to $1/3$, bounding the tail after $2(1+x^2)$ by $9x^4/4$.

In grid units `Gg` floors $Ub(w)$ by exact 24th powers at index $\phi-12L$. For retained lengths $0$ to $19$, $|\phi|\le3|w|$, so this index is in $[-69,57]$. Thus `cover` bounds $U\sum_{i,w}\min(\widehat p_w,b(w))$ below. Since $Z_i=1-d_i+\sum_w b(w)-\sum_w\min(\widehat p_w,b(w))$, subtract this and $U\sum_i d_i$ from the upper total floor in grid units (allowing $10^8$ for rounding `Gg[0]`) to get `dz`, checked negative. On or below the floor use price $a$. Otherwise use the log bound with the score and length adjustment. The non-logarithmic terms in these prices accumulate in `dc` in units $1/(24U)$.

To price a positive mass $a/U$, write $a=2^k x,\ 1\le x<2$.
At each grid point $1+i/2048$ obtain a lower bound for its logarithm
by 28 successive squarings. Keep the mantissa on a $2^{-54}$ grid
rounding down. After a square divide by $2^b$ to return to $[1,2)$
and replace the accumulated binary integer $v$ by $2v+b$.
Inductively $v+\log_2(\text{mantissa})$ bounds the corresponding
power-of-two multiple of the initial logarithm from below. The right
endpoint 2 is exact. Round $x$ down to 35 binary places and linearly
interpolate the lower table values, rounding down. Monotonicity and
concavity justify both steps. Subtraction from $58-k$ gives an upper
price. With empty input object `{}` the registered experiment verifies
\[
G>3.87795689133,\qquad h<3.4830793713<\gamma\cdot3.87795689133
\]
for (A1) and (B2), and checks the strict parameter inequality of §5.
The powers argument in proof.md now completes the comparison claim.
