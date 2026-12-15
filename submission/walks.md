# From one shift circuit to graphs built from triangles

Put \(c=2357/10000\). Use the class of all complete metric spaces with midpoints satisfying (3) of geometry.md on finite configurations. The results of that file give joint midpoint convexity and the squared distance inequality (9) there. Every finite admissible price table occurs isometrically, after distance-zero identification, in a space in this class.

For a symmetric stochastic kernel \(K\), let \(E_K(x)\) be the expected squared distance of the images of a uniform vertex and its \(K\)-step. Write \(V(x)\) for the corresponding average on two independent uniform vertices. Comparison \(\gamma\) means \(V\le\gamma E_K\) for every placement in every space in the class. A regular graph counts arcs with multiplicity, one per hold and two opposite arcs per undirected edge. Its walk chooses uniformly among the outgoing arcs. All logs below are binary except \(\ln\).

**Claim.** Suppose for arbitrarily large \(N\) a circuit of size \(s\le cN\sqrt{\log_2 N}\) has the shift restriction in proof.md on banks of \(m\sim N/2\) bits and \(h=O(\log N)\) shift bits. Then there exist connected degree-four graphs of unbounded power-of-two orders with a single finite comparison \(\Gamma\).

The key changes from the degree-three construction are to put a vertex on a wire, supply a three-legged tensor at half the perimeter of a triangle, and retain triangles even when joining copies of the graph. This changes the reduced walk drift to \(1/4\). We give all details, including the charge for the new vertices.

## 1. Cells and wires

Normalize the restricted circuit as in transfer.md §4. Keep the same topology for all shift settings. Remove nonancestors of the output and write \(g\le s+1\) for the remaining gates. Constant propagation can be performed before trimming. Each bank bit matters at shift zero. Changing just one shift bit from zero either makes the code invalid or gives a nonzero shift distinguished by singleton banks. Thus every input matters, and for large \(m\) the output comes from a gate.

Represent each gate as its three-argument truth relation over \(\mathbb F_2\). Include an accepting unary output test, \(h\) unary shift pins and one cell per bank bit with an exterior argument joined by equality to its signal. For a source with \(a\ge1\) uses, including the output test, use \(a-1\) three-argument equality cells in a binary copying tree. Count repeated pins as separate uses. The connected network of cells has maximum internal degree three and no self-edges. There are
\[
 P_0=g+2m+h+1+(2g+1-g-2m-h)=2g+2
\]
cells. Each bank argument stays external. For each valid shift fix just its unary values. Every bank input gives exactly one internal evaluation before the output test, so contracting the network over \(\mathbb F_2\) produces the product of the \(m\) bank-to-bank equality tensors for that shift.


Improve scalar expansion as follows. Fix \(A=2^{26}\). Cut a spanning tree into connected pieces of sizes from \(A\) to \(4A\), eventually possible. Collect at each vertex its child remainders of size less than \(A\) and the vertex. Cut when size reaches \(A\), giving size at most \(3A\). Attach any nonempty final remainder to an adjacent piece. Subdivide one tree edge in each piece by 32 cells transmitting the old bit by equality. Use the 32 available third ports in each piece for a balancing multigraph on the pieces of maximum degree 32, one port per edge end. These added edges are auxiliary and have a singleton label set. Thus no multiplicity enters the contraction. Every unused port also has a singleton alphabet on a separate terminal wire. Count each external bank argument as one terminal wire with a binary alphabet. Now each cell has three distinct incident wires. Denote by \(P\) the new cell count, \(S\) the number of terminal wires and \(M\) the number of wires in total. Put \(B=2m,\ L=\log_2 B\). We have
\[
 P\le(1+32/A)P_0,\qquad
 S\le 2(B+h+1)+32P_0/A,\qquad
 M=(3P+S)/2\le(3+128/A)g+O(B).
\]
Indeed the original gates and copy cells are full, and each inserted cell can add at most one terminal. Parallel wires remain distinct.

## 2. The scalar comparison

We reproduce the balancing argument of the predecessor. Write \(H_2(p)=-p\log p-(1-p)\log(1-p)\).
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

For real values on cells let \(U\) be the sum of squared differences along internal wires including balancing edges. Write \(D_1=4A+32\). Within each piece choose a representative. The total squared displacement to representatives is at most \(D_1^2 U\) by paths inside each piece. The squared differences between representatives over balancing edges sum to at most \(3(D_1^2+1)U\), by going through the two assigned ports and using at most 32 paths of length at most \(D_1\) per piece. Comparing all cells to the mean of the representatives gives a total squared deviation from their own mean at most
\[
 C_0 U,\qquad C_0=2D_1^2+600D_1(D_1^2+1).
\]

Make the graph \(H\) on the \(M\) wires. Each cell gives a triangle on its incident wires. Each wire has two incidence slots, each occupied by a triangle or, for the free end of a terminal, by two holds. This is a connected degree-four multigraph. In particular each of the \(B\) bank sites has a free slot. Every triangle contributes its three unordered edges separately. If \(U_H\) is their squared distance sum, then
\[
 E_H=U_H/(2M).
\]
For real wire values take their mean on each cell. The sum of squared deviations over all incidences from these cell means is \(U_H/3\) by the three-point variance identity. Hence the internal wire sum for the cell means is at most \(2U_H/3\). Comparing each wire value to the grand mean of the cell means, and summing over incidences (each wire appears at least once), gives
\[
 \operatorname{Var}_H f\le C E_H(f),\qquad C=2(2/3+4C_0).
\]
All these constants are fixed independently of the circuit and its size.

## 3. Half the perimeter for every cell

The sites in the wire inequality (3) of geometry.md are now the vertices of \(H\). Here we prove that, for each valid shift and every placement in a test space, the sum of the \(m\) requested distances is at most half the sum of the perimeters of the cell triangles. We use exact finite identities first, then a limit for a **fixed** circuit, shift and placement.

**Supplying the diagonal tensor.** A three-party diagonal of size \(D\) has value one exactly when its three labels in \([D]\) are equal. It supplies every sum of at most \(D\) products of three one-index arrays via local maps, by using the common label as summand and zeroing the surplus. We show that diagonals of size \(2^b\) for unbounded \(b\) can be supplied using one equality wire on each pair with width \(b/2+o(b)\).

Let \(r\ge2\) grow, \(Q=(2r)^r\), and take digit vectors of length \(r\) with digits \(0,\ldots,r-1\). Keep a largest class of equal squared Euclidean norm and interpret its members in base \(2r\), giving \(S_r\subset[0,Q-1]\) of size at least \(r^r/(1+r(r-1)^2)\). If \(a+b'=2d\) for members of the set, there are no carries, so the digit vector of \(d\) is the midpoint of those of \(a,b'\). Equal norms force equality of all three.

Use the three independent pair wires for integers \(i,j,k\) in \([0,3Q-1]\), rejecting invalid codes. Each party sees a different pair. For the triples
\[
 (i,j,k)=(i,i+a,i+2a),\qquad 0\le i<Q,\quad a\in S_r,
\]
each pair determines the entire triple. If all three pairs belong to their respective projections, then \(j-i,k-j,(k-i)/2\in S_r\), so the preceding argument puts the triple on the list. Restrict the list to any \(2^b\) triples with \(b=\lfloor\log(Q|S_r|)\rfloor\). Each party checks its projected pair and reports the corresponding list index. The three checks select exactly the restricted list, with one internal assignment per index. This gives the diagonal with no cancellation. Since \(\log|S_r|/\log Q\to1\), the wire width \(\lceil\log(3Q)\rceil\) has the required asymptotics. This sequence of \(b\)'s suffices at every circuit length.

**Gate tensors.** A three-bit equality already is a sum of two products. So is any equality on two legs with a singleton third leg. Pins with singleton legs satisfy the same upper bound. A binary gate with inputs \(x,y\) and output \(z\) has relation tensor
\[
 T=1+z+d+a x+b' y+c' xy
\]
over \(\mathbb F_2\), by the multilinear form of its truth table. If \(c'=1\), use the two products \((x+b')(y+a)\cdot1\) and \(1\cdot1\cdot(1+z+d+ab')\). Otherwise write \(T=X(x)+Y(y)+Z(z)\) using its three unary summands. With a formal variable \(u\) put
\[
 R(u)=(1+uX)(1+uY)(1+uZ)+1.
\]
The constant coefficient cancels in the field, and the linear coefficient is \(T\). Consequently \([u^b]R(u)^{\otimes b}=T^{\otimes b}\), including unary or constant gate functions. Expand the two products in each copy by using a common \(b\)-bit label for their choices. At each party take a local coefficient of the resulting product polynomial on its \(b\) legs. For any fixed triple of local degrees summing to \(b\), summing over the labels uses just one diagonal of size \(2^b\). Summing the \(\binom{b+2}{2}\) degree triples implements \(T^{\otimes b}\) exactly. For rank at most two, direct tensor powering only requires one such diagonal.

**Assembling all cells.** Use independent supplies for every triangle occurrence, even at repeated vertex pairs. At each internal wire site contract the two reported old arguments locally by equality and summation. At terminals leave the bank argument exposed or close the singleton. The sum over choices of all degree triples therefore implements exactly the product of \(b\)-bit bank equalities for the fixed shift. It has at most \(\binom{b+2}{2}^{P}\) terms, each using at most \(\lceil\log(3Q)\rceil\) bits per triangle edge occurrence. Apply geometry.md (3) using a fixed spanning tree on the sites. Its extra charge divided by \(b\) tends to zero, since \(P\) and the tree length are fixed. Divide by \(b\) and take the limit to get the claimed half-perimeter price.

**Comparison.** Write \(E=E_H(x)\) and \(r_*=M/m\). Averaging the price over shifts makes each destination uniform in the opposite bank. Since \(3P\le2M\), the expected distance between independent vertices from opposite banks is at most
\[
 \frac{\sqrt{3P\cdot 2M E}}{2m}\le r_*\sqrt E .
\]
Any real 1-Lipschitz function on the image has variance at most \(CE\) under uniform sampling, so its mean on either bank differs from its full mean by at most \(\sqrt{Cr_* E}\). Apply this first to one argument of distance with the other averaged on its bank, then to the other with the first averaged on all vertices. The variance of distance on two independent uniform vertices is at most \(2CE\) by conditioning on one vertex and using the same Lipschitz estimate on the conditional mean. Hence \(H\) has comparison
\[
 \beta=(r_*+2\sqrt{Cr_*})^2+2C,\qquad
 \beta\le\left(36(1+128/(3A))^2 c^2+o(1)\right)L.                 \tag{1}
\]
Indeed \(B\sim N\), \(L\sim\log_2 N\), \(g\le s+1\), and §1 gives \(r_*\le 6(1+128/(3A))c\sqrt L+o(\sqrt L)\). Also \(1\le M/B=O(\sqrt L)\). The large constant \(C\) stays fixed.

## 4. Heat at the last two times

Take an old graph with a uniform symmetric walk \(K\) and comparison \(\gamma\). For an odd integer \(t\ge3\) let \(h_t=\sum_{1\le j<t,\ j\ {\rm odd}}1/j\). We show
\[
 V(x)\le (\gamma/t+2h_t) E_{K^t}(x).                            \tag{2}
\]
For any finite law with random point \(X\), minimize the mean squared distance. A minimizing sequence is Cauchy by geometry.md (8) and has a limit by completeness. The minimizer \(z\) is unique. Apply (9) there to a fraction \(s>0\) of the segment from \(z\) to \(w\), integrate, use minimality, divide by \(s\) and let \(s\downarrow0\). This gives
\[
 \mathbb E d(w,X)^2\ge d(w,z)^2+\mathbb E d(z,X)^2 .
\]

Start at \(x^0=x\), and let \(x_i^{j+1}\) be the minimizer for the row \(K_i\) applied to \(x^j\). With uniform \(i\) and \(l\) sampled by \(K_i\), set
\[
 q_j=\mathbb E d(x_i^{j+1},x_l^j)^2,\quad
 D_j=\mathbb E d(x_i^j,x_i)^2,\quad
 \delta_j=\mathbb E d(x_i^{j+1},x_i^{j-1})^2\quad(j\ge1\text{ for }\delta_j).
\]
Write \(W=E_{K^t}(x)\). In a stationary \(t\)-step walk condition on the prefix through the penultimate vertex, apply the minimizing inequality with the initial image as \(w\), and repeat backwards. At step \(j\) the endpoint array is \(x^j\) and the averaged variance term is \(q_j\) by stationarity. Thus \(W\ge D_t+\sum_{j<t}q_j\). The same inequality at vertex \(i\) with \(w=x_i^{j-1}\), followed by reversal of the sampled edge, gives \(q_{j-1}\ge q_j+\delta_j\). With \(q=q_{t-1}\), the path through the even iterates and Cauchy give
\[
 D_{t-1}\le h_t\sum_{j<t,\ j\ {\rm odd}} j\delta_j
 \le h_t\left(\sum_{j<t}q_j-tq\right),\qquad
 D_t+D_{t-1}\le h_t(W-tq).
\]
The middle inequality sums \(j(q_{j-1}-q_j)\) from 1 to \(t-1\).

Use the midpoint \(y_i\) of \(x_i^{t-1},x_i^t\). Reversing the second segment in the joint midpoint inequality of geometry.md (4), squaring and using symmetry gives \(E_K(y)\le q\). The mean squared movement to \(y\) is at most \((D_t+D_{t-1})/2\). Therefore
\[
 \sqrt{V(x)}\le\sqrt{\gamma q}+\sqrt{2h_t(W-tq)}.
\]
Cauchy on \(\sqrt{tq},\sqrt{W-tq}\) gives (2). This midpoint step allows triangles without any bipartiteness hypothesis.

## 5. Radius and truncation on a triangle graph

Assume now the old graph has two slots at every vertex, each either incident to a triangle on three distinct vertices or carrying two holds. Use separate triangle occurrences. Choose an orientation on each triangle. On the set of slots let \(P\) permute the three incidences around every triangle and fix each empty slot. Let \(J\) interchange the two slots of each vertex. These letters are local to this paragraph and the walk argument. Starting at a vertex, choose a uniform slot and apply \(P\) or \(P^{-1}\) with equal probabilities. This implements \(K\), even when both choices give holds. A step is labelled by its departure slot and its sign.

Maintain a reduced path from the starting vertex. At length zero append a step. Otherwise, choosing the slot other than the last arrival appends a step. Choosing the arrival slot with opposite sign removes the last step. Choosing it with equal sign replaces that step by the opposite sign on its original departure slot, since \(P^2=P^{-1}\). All three operations preserve the actual endpoint after the step. Treat empty slots by these same formal rules. Consecutive retained steps use different slots at their common vertex. Thus there are at most \(1+4(2^a-1)\) possible endpoints up to reduced length \(a\) from any start, since after the first step there are only two choices for each extension.

For positive length the probabilities of append, removal and replacement are \(1/2,1/4,1/4\), independently of the actual positions. **Conditional on any full sequence of those operations, each original step has uniform labelled arc marginal** under a uniform start. To see this, after any prefix, conditional on its operations, the retained path is uniform among formal reduced paths of its length. This means a uniform vertex at length zero, and otherwise a uniform first slot, independent fair signs and the forced changes by \(J\) between signs. Appending preserves this law, removal drops the last sign (at length one leaving the uniform starting vertex), and replacement flips the last sign. More explicitly, at a positive length the two same-slot operations each have probability \(1/4\) conditional even on the retained path, and the other-slot operation chooses a fresh fair sign. Under the retained law, for every fixed sign string the last arrival slot is uniform by composition of permutations. In a removal or replacement the original step therefore uses a uniform arrival slot and a fair sign independent of that slot. For appending, the corresponding assertion uses the other slot or the initial uniform choice. Later operation probabilities depend only on the new length, proving the claim also after conditioning on the suffix.

Set
\[
 \tau=399999/100000,\quad \theta=2500005/10000000,\quad
 \eta=1/1000000,\quad
 t=\text{largest odd integer at most }\tau L,\quad a=\lceil\theta t\rceil .
\]
We work at large enough \(B\) that \(t\ge3\). For the reduced length \(R_j\) after \(j\) steps put \(w(\lambda)=e^\lambda/2+1/4+e^{-\lambda}/4\). Since \((\ln w)'(0)=1/4<\theta\), fix a small \(\lambda>0\) with \(w>1\) and \(c_0=\theta\lambda-\ln w>0\). Then
\[
 \mathbb E e^{\lambda R_{j+1}}=w\,\mathbb E e^{\lambda R_j}
             +(e^\lambda-w)\Pr(R_j=0),\qquad
 \Pr(R_t>a)\le (t+1)e^{\lambda-c_0t}=:\epsilon_t .
\]
Indeed iteration bounds the moment by \((t+1)e^\lambda w^t\). A shortest graph path has no two successive edges from the same triangle (otherwise shortcut or cancel), and no holds. Hence its balls have the same upper cardinality bound as above. Endpoints farther apart than \(a\) require \(R_t>a\). By the conditional marginal just proved, the expected sum of the original squared step distances times the indicator of \(R_t>a\) is \(t E_K(x)\Pr(R_t>a)\). Cauchy along each original path bounds the far contribution to \(W\) by \(t^2\epsilon_t E_K(x)\).

Move entries of \(K^t\) beyond graph distance \(a\) to the row diagonal, preserving symmetry. Call the result \(S\), and put
\[
 T=\frac{S+t^2\epsilon_t K}{1+t^2\epsilon_t}.
\]
Thus \(W\le(1+t^2\epsilon_t)E_T(x)\). Row support is at most \(1+4(2^a-1)=o(B)\) uniformly in the old graph since \(\tau\theta=199999899999/200000000000<1\). Round every entry of \((1-\eta)BT\) upward to the nearest even integer (keeping zero), and fill the diagonal to row sum \(B\). This is possible since \(B\) is even and the overhead is at most twice the support. Divide by \(B\) to get \(R\), symmetric with \(R\ge(1-\eta)T\) entrywise. It retains every old adjacency and has comparison
\[
 \rho=\frac{1+t^2\epsilon_t}{1-\eta}\left(\frac{\gamma}{t}+2h_t\right).      \tag{3}
\]

## 6. Replacing vertices, including the connector sites

Use one copy of \(H\) per old vertex. Split its \(B\) bank sites into groups of sizes \(BR_{ij}\) according to its row. Pair opposite groups bijectively for \(i\ne j\) and pair the diagonal group internally in disjoint pairs, possible by the even rounding. For each pair install a new triangle on the two distinct bank sites and one fresh connector vertex. This uses the free slot of each bank site and one slot of the connector. Its other slot carries holds. Thus the new graph has the required two-slot structure and is connected whenever the old graph is connected. The number of vertices per old vertex, averaged globally, is \(M'=M+B/2\). In a uniformly directed bank pair both endpoints are uniform among all bank sites, and the law of their copy indices is a uniform old vertex followed by a step of \(R\).

For any placement, write \(E_I\) for the average original copy energy, \(E_J\) for the mean squared distance of a paired bank pair, and \(E_X\) for the average squared distance between a connector and a uniformly chosen one of its two bank neighbors. Holds have zero energy. Summing all three edges of each added triangle gives
\[
 E_{\rm new}=\frac{M}{M'} E_I+\frac{B}{4M'} E_J+\frac{B}{2M'} E_X.           \tag{4}
\]
Let \(z_i\) be the minimizing point of the uniform law in copy \(i\), excluding the connectors. Let \(v,v_*\) denote mean squared distance to the corresponding \(z_i\) for a uniform original vertex and a uniform bank vertex respectively. Averaging the minimizing inequality in §4 against a second independent point of each copy gives \(2v\le\beta E_I\). Distance to \(z_i\) has variance at most \(C\) times the copy energy by §2. On its bank sites the second moment about the full copy mean is at most \(M/B\) times that variance. The square mean of the copy means is at most \(v\). Hence by the triangle inequality in mean square
\[
 \sqrt{v_*}\le\sqrt v+\sqrt{CM/B}\sqrt{E_I}
       \le b_*\sqrt{E_I},\qquad b_*=\sqrt{\beta/2}+\sqrt{CM/B}.
\]
Move between two copy centers along their matched pair. From the two uniform bank marginals we get
\[
 \sqrt{E_R(z)}\le 2b_*\sqrt{E_I}+\sqrt{E_J},
 \qquad E_R(z)\le Q_* E_{\rm new},\qquad
 Q_*=4b_*^2 M'/M+4M'/B,                                          \tag{5}
\]
by Cauchy using (4). No independent selection of the endpoints is assumed.

Project an original vertex to its own center and a connector to the center of a uniformly selected endpoint. A uniform new vertex projects to a uniform copy index, even including diagonal pairs. The mean squared movement is at most
\[
 \frac{M}{M'} v+\frac{B}{2M'}(2 E_X+2v_*)
       \le C_1 E_{\rm new},\qquad C_1=\beta/2+2+(B/M)b_*^2 .
\]
Use independent projections for two independent vertices. By (3) and (5) the new comparison can be taken to be
\[
 F(\gamma)=\left(2\sqrt{C_1}+\sqrt{\rho Q_*}\right)^2 .
\]

For each fixed shift circuit and its graph, the limit of \(F(\gamma)/\gamma\) at infinity is
\[
 \frac{1+t^2\epsilon_t}{t(1-\eta)}\, Q_* .                       \tag{6}
\]
Along the assumed sequence, set \(u=M/B\ge1\). Since \(\beta=O(u^2)\) with fixed constants, \(M'/M=1+1/(2u)\), and \(u=O(\sqrt L)\), we have
\[
 Q_*=2\beta+O(u^{3/2}+u)=2\beta+o(L).
\]
The leading term has no constant penalty from the extra connectors, even if \(u\) stays bounded. Using (1), \(t/L\to\tau\), and \(t^2\epsilon_t\to0\), the limsup along the sequence of the numbers in (6) is strictly below one. The requisite rational comparison, by clearing denominators, is
\[
 72(2357/10000)^2\left(1+\frac{128}{3\cdot 2^{26}}\right)^2
      < 399993/100000 < (399999/100000)(999999/1000000).
\]
Fix one sufficiently late circuit with (6) below one and with all preceding conditions in force. Then choose \(\gamma_0\ge1\) finite and sufficiently large that \(F(\gamma_0)\le\gamma_0\). Starting at one vertex with two empty slots, iterate the replacement, always using the same comparison bound \(\gamma_0\). The graphs have orders \((M')^j\) and comparison at most \(\gamma_0\). No threshold in the choice of the circuit depends on the iteration number.

## 7. Power-of-two orders at degree four

Only after the iteration, for order \(n_0\ge2\) let \(D\) be the least power of two at least \(n_0\). Root a spanning tree and subdivide \(D-n_0\le n_0-1\) distinct tree edges once each. Give each inserted vertex two holds. This preserves degree four and connectivity. Write \(E'\) for this graph's energy. Restrict a placement to the old vertices. Its old energy is at most \(2D E'/n_0\le4 E'\) by the two-edge paths. Project a new vertex to the child end of its subdivided edge and keep every old vertex fixed. The projected law has density at most two against the old uniform law. The mean squared movement is at most \(2 E'\) by summing the selected edges. Comparing two independent samples via their projections and using the three-segment squared bound gives
\[
 V'\le 3(4+16\gamma_0)E'.
\]
These graphs need no further replacement. They give the required common \(\Gamma=12+48\gamma_0\) on unbounded power-of-two orders, exactly the input to compression.md §2.
