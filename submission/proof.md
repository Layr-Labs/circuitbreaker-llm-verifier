# A uniform NP language with an eventual coefficient 8751/25000

## The theorem

There is a single total language \(L\) with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for every sufficiently large integer bit length \(N\),
\[
 C_{B_2}(L_N)> c\,N\sqrt{\log_2 N},\qquad
 c=\frac{8751}{25000}.        \tag{1}
\]
In particular the declared eventual lower bound holds with zero remainder.

The model has one output, arbitrary acyclic depth and fan-out, all 16 two-pin truth tables, and exact computation on every argument. It counts each retained gate once, including degenerate gates. Wires, input nodes and output selection are free. The proof allows a different circuit at each length. Witness bits are never circuit inputs.

The central point is to make two tests available by fixing a short program field of genuine input bits. If the first test is cheap at arbitrarily large lengths, it supplies **fixed finite maps** for a computation that would contradict cheap circuits for the second test at all sufficiently large later lengths. A procedure for finding those maps would be unnecessary. The second test verifies computations specified by its ordinary inputs, and the maps appear only inside special inputs in the proof.

The sections of this proof are distributed among the following files. Each argument needed for (1) is included.

* [transfer.md](transfer.md) constructs one NP language from a uniform computation with short field-table queries. It proves that a small circuit for the language gives a circuit at essentially the same size for that computation.
* [geometry.md](geometry.md) proves a finite cost duality for sums of wire maps, squared convexity, and a uniform relation between a tuple's minimum total distance to one center and prices of binary arrays.
* [walks.md](walks.md), with Appendices A and B below, turns small circuits for shifted truth-table tests into unbounded graph orders with a common finite comparison.
* [compression.md](compression.md) constructs the finite maps, iterates them on networks and bounds the work to produce all local descriptions for one history.
* [diagonal.md](diagonal.md) specifies the uniform computation and shows that those finite maps rule out its small circuits. §§1–2 there define the computation independently of any lower-bound hypotheses.

## The total language

We use a universal language so that its values are independent of choices of intermediate algorithms or encodings in the proof. Let \(N\) be the actual input length. Reject for \(N<4\). Put
\[
        r=\lfloor\sqrt N\rfloor,\qquad M=N-r,\qquad
        W(N)=(N+2)^{500},\qquad T(N)=(N+2)^{10000}.
\]
The first \(r\) bits are a padded program and the remaining \(M\) bits its data. The witness is a separate binary string of length at most \(W(N)\). A longer witness is rejected. Use one deterministic transition machine with two read-only endmarked tapes for the data and the witness, and a work tape of \(T(N)+1\) cells. The two read alphabets in order are left end, 0, 1, right end. The work alphabet is blank, 0, 1. Start in state zero with heads on both left ends and work cell one, with the work tape blank.

The program begins with \(1^v0\) for \(v\ge1\) nonhalting states. In lexicographic order of tuples of state \(0,\ldots,v-1\) and the three scanned symbols, read \(48v\) entries. Each gives a two-bit work symbol, three two-bit moves in tape order (left, stay, right), and a \(\lceil\log_2(v+2)\rceil\)-bit next state. Indices are zero-based and integers big-endian. States \(v,v+1\) halt accepting and rejecting respectively. Require zeroes in the rest of the program field. Reject invalid indices, truncation, and any attempted move past a boundary. Execute a transition by writing the work symbol, moving the heads and taking the new state. Accept exactly on an accepting halt within \(T(N)\) transitions. This is the verifier \(V\). Define \(L_N(x)=1\) exactly when \(V\) accepts some witness for \(x\).

This is one explicit polynomial-time verifier. A simulator can scan the prefix for each transition, represent the tapes with marked positions, and count steps on a binary counter. Even full scans of all allowed tape regions each step take polynomial time. Every accepting witness therefore gives a genuine accepting run, and every legal accepting run within the bounds on any allowed witness is reproduced by the deterministic simulation. The padded syntax allows each fixed program below to be installed for every sufficiently large \(N\) just by fixing the \(r\) **ordinary input bits**. No witness is pinned or supplied to a circuit.

## Two restrictions

Choose the constants \(k,t,b\) of [walks.md](walks.md) §§1, 5. The first program ignores the witness and performs the test of §1 there with \(M_{\rm data}=M\). It checks entries of input truth tables on independently shifted blocks of \(k\) banks. It reuses each table on many disjoint chunks, so even very large fixed tables cost an arbitrarily small fixed fraction of the data length. The entire test takes \(O((M+2)^4)\) transitions with a program-dependent constant. That fixed program fits the prefix and the clock eventually. Thus its restriction gives the exact test, including rejection on invalid shift codes. The language and verifier stay fixed.

For the second program, use the data as the input of \(B_M\) of transfer.md §4, substituting \(M\) for the length variable of that file. For the list and final algorithm use diagonal.md §§1–2 with \(n=\lfloor M/2\rfloor\) and \(k=\lfloor M^{1/200}\rfloor\). Reject for \(M<4\) or \(k<2\). All format and size exceptions in those files reject. The program checks the separate witness stream, including its own length bound
\[
                     W_B(M)=(1+(M+2)^{100})(M+2)^{300}\le W(N).
\]
The algorithm uses \(Q_k\) in its mathematical specification. The program has **no oracle**. Its uniform rules implement the bounded transition relation, \(k\) squarings, elimination of endpoints and parity of the padded assignments as proved in diagonal.md §1. Transfer.md §5 supplies the two-copy field representation. All table degree, dependency and generation conditions of transfer.md §1 are thus met. Transfer.md §4 gives the precise verifier behavior on arbitrary parameter records and proves both directions on the restrictions used for the intended computation. Use any one fixed implementation of these deterministic loops for this second program. Different implementations are allowed in the proof because the universal language itself was fully specified before choosing them.

### Fitting the fixed clock

We give generous bounds for implementing this second program. Write \(P=M+2\). Check for excessive witness length by scanning at most \(W_B(M)+1\) bits and endmarkers. All intermediate counters can use \(O(\log P)\) bits. At an active length the field size in transfer.md is at most \(P^{80}\). The two finite-field searches can each use at most \(P^{80}\) candidates and \(P^{80}\) trial divisors with bit-polynomial arithmetic in \(\log P\). Compute them once. The direct gate loops in diagonal.md §1, including the multilinear table conversion, use fewer than \(O(P^{20})\) elementary operations with indexed storage. They just enumerate polynomially many coordinates, states, bit tests and gate pairs, with increasing indices. The final algorithm has its own \(P^{100}\) clock with supplied replies.

There are \(O(P^{102})\) field-value certifications including the preliminary lists, as counted in transfer.md §4. A value uses at most \(4P\) trials on at most \(P^{160}\) bit slots each. To check a slot, enumerate at most \(P^3\) sample occurrences at active lengths, computing the addresses, matching any preliminary label by its list entry, and testing at most one supplied \(M^2\)-bit binary program per slot on those occurrences. Even with full scans of lists of size \(P^3\), gate scans for every predecessor in that program, the hash and polynomial evaluations by ordinary coefficient loops, and all coordinate arithmetic, \(O(P^{30})\) elementary operations per slot suffice. For example each design occurrence uses at most \(P\) coordinates, each indexed among \(O(P^2)\) seed cells, and testing all pointers of one program by scanning its records uses \(O(P^4)\) comparisons. Scores and densities use sums of the slot contributions, and no list of competing polynomials is computed. The larger witness allowance also covers trailing-bit checks. Thus \(O(P^{1000})\) indexed operations and words suffice, including all scans, generation, rejection paths and ordinary arithmetic. These bounds allow reading and rejecting malformed data before any out-of-range size is used as a loop bound.

This implementation can be compiled into the program syntax above with a fixed finite state table. For example, store the indexed words as an addressed list on the work tape, use marked positions encoded in a fixed number of binary cells per track symbol, and implement scans and binary arithmetic by repeated sweeps. There are \(O(P^{1000}\log P)\) symbols. A read, update or arithmetic operation can use at most a quadratic number of moves in this length by bringing each bit of an addressed word to a fixed scratch area and scanning back. Additional input or witness scans fit the same bound. The total is \(O(P^{3100})\) transitions and fewer cells, within \(T(N)\) eventually. All these bounds are for the implementation of the verifier, not for deciding \(Q_k\) by work-tape enumeration. The fixed program therefore accepts every honest accepting stream at the restriction for large \(N\), and longer or malformed streams cannot introduce spurious acceptances. Its restriction gives exactly \(B_M\).

## The all-length implication

Suppose (1) fails. Then there are arbitrarily large integer lengths \(N\) with \(s=C_{B_2}(L_N)\le c N\sqrt{\log_2 N}\). Fixing the program field to the first program and every spare bit to zero leaves the test of walks.md. Constant propagation costs at most one extra gate as proved at the end of transfer.md §4. That extra gate is included in the count \(g\le s+1\) in walks.md. In particular its topology is common to all settings of the shifts and tables. No independence of subcircuits is assumed.

Apply walks.md along this sequence. It gives connected degree-four graphs of unbounded power-of-two orders with a common comparison \(\Gamma<\infty\) on the spaces of geometry.md. By compression.md the comparison gives a finite collection of maps on one sufficiently large graph. Its order is selected after the comparison and the number of initial packing steps have been fixed. No universal numerical upper bound on \(\Gamma\) is used.

It follows by diagonal.md (1) that there is a fixed \(\nu>0\) such that \(C_{B_2}(H_M)>n^{1+\nu}\) at every sufficiently large \(M\). This statement concerns a deterministic computation with mathematical queries. To transfer the conclusion, at each of the original exceptional lengths instead install the second program. Then
\[
        C_{B_2}(B_M)\le s+1\le cN\sqrt{\log_2 N}+1
                                      \le\lfloor M^{3/2}\rfloor
\]
eventually. By transfer.md (1),
\[
        C_{B_2}(H_M)\le s+2\le cN\sqrt{\log_2 N}+2.
\]
But \(n=\lfloor(N-\lfloor\sqrt N\rfloor)/2\rfloor\sim N/2\), so the right side is \(o(n^{1+\nu})\) for every fixed \(\nu>0\). Taking a sufficiently late member of the same infinite sequence contradicts the strict lower bound. This excludes every such sequence and proves (1) over all integer lengths, including both parities. Nonuniform choices were used only in the contradiction. Neither the verifier nor its clock depends on the sequence, the chosen graph, the finite maps or \(\nu\).

Since \(c>0\), (1) gives the declared projection \(C_{B_2}(L_N)/N\to+\infty\).

## Provenance of the methods

For attribution, the following are the sources of the constructions used for motivation. No theorem from them is taken as an external premise. The statements, variants and proofs needed for this result are in the six proof files.

* The 24 November 2026 source of *Euclidean geometry in the asymptotic spectrum of tensors*, sections on joint convexity of placement, the integral crossing identity and shifted crossing, norm rigidity, nonpositive curvature, fixed wire identities and compression, motivates geometry.md §§2–4 and the packing argument. Here §1 of geometry.md uses a finite log-sum cost and an exposed supporting price. Its extension and limit arguments are included. The crossing proof is over the binary field.
* The same date's *Circuit lower bounds for Hamiltonian cycle and the permanent*, sections on smoothing a walk, logarithmic comparison, the clock gap and contraction, motivates the walk replacement and public computation. The uniform destination argument in *The matrix multiplication exponent is nine fourths*, same date, motivates the shift test. The price extension section of the latter manuscript motivated the one-site extension and uniform limit proof of geometry.md §5. Walks.md uses a replacement construction with truncation by the probability of each path and diagonal.md gives the full trace argument.
* Earlier working drafts in this line of development—on elementary packing, deterministic distributed diagonalization, and short-query NP transfer—informed the exposition. The decoder here uses a single signed predicate, a rounded density, one independent quadratic anchor and absolute Fourier scores. The public computation checks one physical row layout and sends unpadded private jobs. All claims here concern the explicitly defined NP language.
* This proof strengthens our earlier coefficient \(1/5\), \((1+2^{-68})/3\), and \(1000057/3000000\) constructions and their edge-site, triangle, and lifted-walk arguments. Here independent table choices on the same circuit topology lower-bound the mean cost of a common center for several random points. The estimate in walks.md §3 uses those costs directly to bound squared dispersion around the barycenter. This version proves a simultaneous price extension by optimizing closures on one new site, uses separate control tables repeated across disjoint chunks, and applies a clipped geodesic update for the empirical center.
* The \(3413/10000\) argument supplies the fiber lift, directed averaging and barycentric restoration. The bipartite first-return, sign-frame, variance-defect and cone projection arguments developed in earlier working drafts of this line motivate the following appendices. We use an ordered tree, four ports per marker, a signed group estimate proved by reducing a cone extremum to eight points on the projected side, a changed transition at the middle of a pair of excursions and a length law that pays for the remaining conditional variances. The detailed proofs are in walks.md §§6–8 and these appendices.

## Appendix A. A comparison for four independently reversed ports

This appendix proves the metric estimate used in walks.md §8. It uses only completeness, joint convexity of distance and the squared segment inequality of geometry.md §§2,4. We use variance \(v\) for minimum mean squared distance to a point, and \(\operatorname{bar}\) for its minimizer. The variance inequality, four-point inequality and contraction of barycenters were proved in walks.md §§3,6. In particular they hold in every complete space with these midpoint assumptions. There is no price assumption on auxiliary cones.

### A.1. The estimate

A finite word law \(P\) chooses one of four ports uniformly. Conditional on extra data \(f\) it is partitioned within each port into two groups of equal probability. The law \(P\) itself is independent of \(f\). A frame \(F\) consists of \(f\) and four independent fair signs, independent of \(f\). The sign of each port selects which of its groups to put on the positive side. Call the normalized laws on the positive and negative sides \(A_F,B_F\). All frame laws are finite. Use independent samples for a product of two laws and write \(i(w)\) for a word's port.

Let \(y_{Fw}\) be arbitrary points, set \(x_w=\operatorname{bar}_F y_{Fw}\), and put
\[
 q=v_P(x),\qquad S=\mathbb E_{f,g}v_{w\mid g}(x),\qquad
 C(y)=\tfrac12\mathbb E_F\mathbb E_{w\sim A_F,z\sim B_F}
          (1-4\beta\,{\bf1}_{i(w)=i(z)})\,d(y_{Fw},y_{Fz})^2 .
\]
Here \(g\) is uniform among the eight groups defined using \(f\). Use the constants
\[
 \begin{gathered}
 \beta=.0532,\quad r=1-\beta,\quad \sigma=.0004,\quad h=1+\sigma,
 \quad c_0=\beta/r-\sigma,\quad \alpha=.970,\\
 A=2\alpha-h\alpha^2=.99872364,\qquad B=\alpha^2 c_0,\qquad
                       .052559<B/A<.052560 .
 \end{gathered}
\]
We claim
\[
                         C(y)\ge A q-B S .                       \tag{A1}
\]
In particular the words in a group need not have the same endpoint. Controlling their variance will allow a change in the length law, in walks.md §8.

### A.2. Metric cone facts

For clarity we give the needed construction. At a base point \(b\), a representative \(U=(x,a)\), \(a\ge0\), gives \(U_s=[b,x]_{as}\) for sufficiently small \(s>0\). Use the limit of \(d(U_s,V_s)/s\) as \(s\downarrow0\), which exists by joint convexity, quotient by zero distance and complete. We call this space a tangent cone. Its tip is \(0\), the common class with \(a=0\). Write \(\log_b x=(x,1)\), a contraction preserving distances from \(b\). Nonnegative dilations multiply the second coordinate of representatives and extend continuously. Write
\[
 \|U\|=d(U,0),\qquad K(U,V)=(\|U\|^2+\|V\|^2-d(U,V)^2)/2
\]
using the cone metric. Then \(K\) is homogeneous in each argument. In fact for points \(x',y'\ne b\) the quotient
\[
 \frac{d(b,x')^2+d(b,y')^2-d(x',y')^2}{2d(b,x')d(b,y')}
\]
is bounded by one in absolute value and nondecreasing when either point is moved toward \(b\) on its segment, by squared segment convexity. Thus the limit as both approach \(b\) is independent of positive relative speeds. This proves the assertion first on representatives. Continuity gives it in general.

The tangent cone again has the midpoint assumptions. For two representatives use \(m_s=[U_s,V_s]_{1/2}\) and \(Z(s)=(m_s,1/s)\). For \(0<t<s\), joint convexity bounds each distance from \(Z(s)_t\) to \(U_t,V_t\) by \(t d(U_s,V_s)/(2s)\). Hence
\[
 d(Z(s),Z(t))^2 \le d(Z(s)_t,m_t)^2/t^2
 \le \tfrac14\big(d(U_s,V_s)^2/s^2-d(U_t,V_t)^2/t^2\big).
\]
The limit of \(Z(s)\) is a midpoint. Testing the original midpoint inequality at \(W_s\) and dividing by \(s^2\) proves that inequality for the limit, since the limiting-cone distance from \(W\) to \(Z(s)\) is at most \(d(W_s,m_s)/s\). Joint convexity between two such midpoint constructions gives the joint midpoint bound the same way. The midpoint operation extends continuously to the completion, where the squared inequality implies uniqueness. Segment inequalities follow by dyadic interpolation.

Below a cone means any complete space with these midpoint properties, tip, continuous nonnegative dilations (with the usual composition law) and the homogeneous product formula just proved. Finite products with the sum of squared distances, also after a common rescaling, are cones. We record three facts.

1. With \(U\oplus V=2[U,V]_{1/2}\) we have
\[
 \|U\oplus V\|^2=\|U\|^2+\|V\|^2+2K(U,V),\qquad
 K(U\oplus V,W)\ge K(U,W)+K(V,W).
\]
Indeed, for \(Z=[U,V]_{1/2}\) the polynomial
\(2d(tU,Z)^2+2d(tV,Z)^2-t^2d(U,V)^2\)
is nonnegative by the triangle inequality for \(t\ge0\) and zero at 1. It has degree at most two, so its constant and quadratic coefficients agree. This gives the norm equality. The second assertion follows from the squared midpoint inequality.
2. For \(z=\operatorname{bar} X\) in a cone,
\[
 \mathbb E K(z,X)=\|z\|^2,\qquad
 v(X)=\mathbb E\|X\|^2-\|z\|^2,\qquad
 K(z,W)\ge\mathbb E K(X,W).
\]
Minimize along the ray \(tz\) for the first two, then apply the variance inequality at \(W\). Thus the condition of having barycenter zero, called centering, is exactly \(\mathbb E K(X,W)\le0\) for all \(W\), the converse following by taking \(W=z\).
3. In the original space the image of a law by \(\log_b\) at its barycenter \(b\) is centered. Indeed the law on the segments contracted toward \(b\) by the factor \(s\in(0,1)\) still has that center. The root mean square movement is \((1-s)\sqrt{v}\), so every test point has root mean square distance at least \(s\sqrt v\) from the contracted law. Apply the variance inequality there at \(W_s\), divide by \(s^2\) and pass to the limit. This gives the product criterion of item 2 on representatives and hence by continuity everywhere.

We need a projection in a cone. Fix a unit \(e\) and \(t>0\), and use the tangent cone at \(te\). Its outward and inward radial units \(E_+,E_-\) have opposite products against every vector. More precisely the outward product of \(\log_{te}X\) is \(K(e,X)-t\). To verify this, let \(l=d(te,X)>0\), and write \(m=K(e,X)-t\). For either sign, the squared distance from \((t\pm u)e\) to \(X\) equals \(l^2+u^2\mp 2um\) for small \(u>0\). The monotonicity of the angle quotient above gives \(K(E_\pm,\log_{te}X)\ge\pm m\). The two products sum to at most zero by testing their midpoint zero against \(\log_{te}X\) in the squared midpoint inequality. This proves equality, also for \(l=0\), and extends by scaling and completion.

Write \(k(V)=K(E_+,V)\) in this tangent cone, and \(aE=|a|E_{\operatorname{sign}(a)}\) for real \(a\), with \(0E=0\). The function \(k\) and its negative both satisfy item 1, so \(k(V\oplus aE)=k(V)+a\). Adding \(aE\) and then \(-aE\) by this operation restores \(V\). Indeed the norm returns to its original value and the product against \(V\) is at least \(\|V\|^2\). Applying item 1 in both directions now shows exact additivity of the product with any test point under radial addition. Consequently \(k=0\) defines a closed convex subcone, and subtracting the radial part of each vector gives an isometric splitting into a real coordinate and this subcone, by the product formula.

In particular for a list \(X_i\), writing \(k_i=K(e,X_i)\), take the perpendicular parts \(U_i\) of \(\log_{te}X_i\). We have
\[
 \|U_i\|^2=\|X_i\|^2-k_i^2,\qquad
 K(U_i,U_j)\ge K(X_i,X_j)-k_i k_j.                              \tag{A2}
\]
Use the radial coordinate \(k_i-t\) and contraction of the logarithm. If the \(X_i\) have barycenter \(te\) for some weights then the \(U_i\) are centered for those weights, by item 3 and the splitting.

### A.3. A centering argument

Let \(J=\sum_{ij}D_{ij}K(X_i,X_j)\) for a real symmetric matrix \(D\) with nonnegative off-diagonal entries. Suppose the scalar form \(v^TDv\) is nonpositive whenever \(a^Tv=0\) for some \(a\) on a fixed closed segment of probability vectors. Zero entries of the probabilities are allowed. Consider lists in all cones, centered for at least one of these probabilities and normalized by \(\sum_i \lambda_i\|X_i\|^2=1\), with fixed positive \(\lambda_i\).

If the supremum of \(J\) is positive, it is attained and every maximizing list is centered for both ends of the segment. To prove attainment take a maximizing sequence with convergent centering probabilities. Mark the tip and the finitely many entries, and close these expressions under midpoints and nonnegative rational dilations. Each expression has bounded norm along the sequence. Pass to a diagonal subsequence on which all distances between these countably many expressions converge. Quotienting the limit pseudometric and completing gives a cone. Indeed the midpoint inequalities pass to the limit and the midpoint operation is continuous, while the cosine formula
\[
 d(sU,tV)^2=s^2\|U\|^2+t^2\|V\|^2-2stK(U,V)
\]
extends the rational dilations continuously. The centering criterion passes first to all marked expressions and then to the completion. The normalization and objective pass to the limit as well.

If the maximizing list has nonzero barycenter \(te\) at some other probability on the segment, the \(k_i\) in (A2) have nonpositive average at the original probability and average \(t>0\) at the new one. Some probability on the segment therefore kills \(k\). By (A2) the projected list is centered at the new probability and has objective at least \(J-k^TDk\ge J\), with strictly smaller weighted squared norm. This contradicts maximality by dilation. The argument also holds when certain auxiliary entries have weight zero in the normalization and enter only as centers in a negative sum of expected squared distances with positive coefficients to the main entries. Choose each such center optimally at a barycenter before taking the limit, so it is bounded. In the projection the norm loss is still strict provided all centering probabilities use only main entries, as will be the case here.

### A.4. Reducing to one point per group

Hold \(f\) fixed. Average only over the four signs, denoting their vector by \(H\). In a cone take a centered \(P\)-list \(X\), arbitrary points \(Y_{Hw}\) and eight auxiliary points \(T_g\). Write \(C_H\) for the cost inside the expectation over frames in \(C\), including the half. We prove
\[
 J=2\mathbb E_{H,w}K(X_w,Y_{Hw})-h\mathbb E_w\|X_w\|^2
  -c_0\mathbb E_w d(X_w,T_{g(w)})^2-\mathbb E_H C_H(Y)\le0 .       \tag{A3}
\]
All averages in \(w\) without a designated side use \(P\). The displayed objective is a form as in A.3 since \(c_0>0\) and \(4\beta<1\).

Use the segment between the \(X\) law and the full \(Y\) law. To check the scalar condition, for real lists decompose the word space, orthogonally for \(P\), into constants, centered functions constant on each port, functions taking opposite constants on the two groups of each port, and residuals of mean zero on each group. The operator of the quadratic form \(C_H\) is \(rI-R_H\), where the row of \(R_H\) at \(w\) uses the opposite side's normalized law multiplied by \(1-4\beta{\bf1}_{i(w)=i(z)}\). It has row mass \(r\) and is reversible for \(P\). The four blocks of the quadratic form are
\[
             0,\quad I,\quad (1-2\beta)I+HH^T/4,\quad rI .
\]
For the third block index the four coefficients by port in a fixed group ordering. At a positive-side word on port \(i\), opposite-side coefficients are \(-H_j a_j\) on port \(j\). Substituting in \(rI-R_H\) gives the displayed matrix upon converting back to the fixed ordering. The other blocks follow by summing the row on the four ports. The inverse on the third block has eigenvalue \(1/(2r)\) along \(H\) and \(1/(1-2\beta)\) on its orthogonal complement. Its average is scalar with value \(1/(8r)+3/[4(1-2\beta)]<1\), by independent signs. In (A3) the auxiliary cost after optimization charges \(c_0\) on residuals, with \(h+c_0=1/r\). Thus completing squares in each nonconstant block of \(Y\) gives a nonpositive result after averaging. For the constant part the two overall scalar means have product at most zero if a probability on the segment has zero mean. This proves the required scalar condition.

If (A3) fails, take a positive maximum \(\delta\) as in A.3, normalizing by
\(N_0=\mathbb E_w\|X_w\|^2+\mathbb E_{H,w}\|Y_{Hw}\|^2\).
Use only positive-mass words. Both lists are separately centered at the maximum. Thus \(J-\delta N_0\le0\) there with equality, and any variation of the whole \(X\) list or of the whole \(Y\) list, keeping the other list fixed, preserves at least one centering law. The same is true of variations of the auxiliary points. For a nonnegative weighted list denote by \(\mathcal S\) its total mass times its barycenter, using dilation. Optimizing any one variable gives
\[
 \begin{aligned}
 (h+c_0+\delta)X_w
   &=\mathcal S\{\mathbb E_H Y_{Hw}+c_0 T_{g(w)}\},\\
 (r+\delta)Y_{Hw}
   &=\mathcal S\{X_w+\textstyle\sum_z R_H(w,z)Y_{Hz}\},
       \qquad T_g=\operatorname{bar}_{w\mid g}X_w .                \tag{A4}
 \end{aligned}
\]
Inside \(\mathcal S\) the sums denote weighted lists. For example the variable \(V\) with objective \(2\sum a_i K(V,Z_i)-l\|V\|^2\), \(l>0\), has unique optimum \(lV=\mathcal S\{\sum a_i Z_i\}\) by homogeneity and the definition of the barycenter.

Two words \(w,w'\) in one group have identical \(R_H\) rows. Apply (25) of walks.md to (A4), coupling identical terms together. We get
\[
 (h+c_0+\delta)d(X_w,X_{w'})\le\mathbb E_H d(Y_{Hw},Y_{Hw'}),\qquad
 (r+\delta)d(Y_{Hw},Y_{Hw'})\le d(X_w,X_{w'}).
\]
Since \((h+c_0)r=1\) and \(\delta>0\), both distances are zero. Merge each group. In the reduced problem the list is still a maximum since every competitor can be copied to the original words. The auxiliary term can be dropped after optimizing, so that the first equation is now
\((h+\delta)X_w=\operatorname{bar}_H Y_{Hw}\).

### A.5. The eight-point argument

Symmetrize the maximizing list by taking a product over all permutations of ports and all interchanges of the two groups at the ports. These operations also permute the frames so as to preserve their selected sides. Include simultaneous reversal of every frame's selected side, which preserves the cost by exchanging its two arguments. Put the corresponding transformed list in each factor and use the root mean square metric. Products preserve both centers and the normalized objective. All products and distances of entries are now invariant under these permutations, and (A4) still holds.

Fix a frame and write \(x_{i+},x_{i-}\) for the two \(X\) points of port \(i\) in that frame's positive and negative order, and \(y_{i+},y_{i-}\) for the corresponding \(Y\)'s. For this calculation only, abbreviate
\[
 p=1/4,\quad s=1-p,\quad t=p-\beta,\quad R=r+\delta,\quad H_0=h+\delta,
 \qquad
 A_0=\|x_{i+}\|^2,\quad B_0=\|y_{i+}\|^2,\quad C_0=K(x_{i+},y_{i+}) .
\]
These last three values are independent of frame, port and sign. The \(X\) equation and A.2 give \(C_0=H_0 A_0\le B_0\), the inequality by \(|K|\le\sqrt{A_0 B_0}\).

If a port's two \(X\)'s agree, they agree on every port. In each frame the \(Y\) optimizer is unique, since the negative of its objective has a strictly convex term \(\delta\mathbb E_w\|Y_{Hw}\|^2\), convex squared distances and convex negative products with \(X\). Interchanging the two groups on every port preserves the fixed-frame optimization in this case, so paired \(Y\)'s agree too. Thus \(C_H\) is half the cost of two independent uniform port draws and controls the variance of the four \(Y\)'s. Subtract the product with their barycenter inside \(\mathbb E_w K(X_w,Y_{Hw})\), which can only increase the value by centering of \(X\). By (24) the difference is at most \(\sqrt{A_0 C_H}\) on average. The bound \(2\sqrt{A_0 C_H}\le A_0+C_H\) contradicts positivity of (A3).

We may therefore choose units \(A_0-K(x_{i+},x_{i-})=1\). For \(i\ne j\) write
\[
\begin{array}{ll}
 a=A_0-K(x_{i+},x_{j+}),& J_0=B_0-K(y_{i+},y_{i-}),\\
 V=B_0-K(y_{i+},y_{j+}),& W=B_0-K(y_{i+},y_{j-}),\\
 k=C_0-K(y_{i+},x_{i-}),&
 e=C_0-K(y_{i+},x_{j+}),\qquad g=C_0-K(y_{i+},x_{j-}).
\end{array}
\]
Products between \(X\)'s of distinct ports are independent of signs. Centering tested against \(x_{i+}\), then the \(X\) equation tested against the opposite point and against another port, give
\[
             A_0\le sa+p/2,\qquad k\ge H_0,\qquad e+g\ge2H_0 a .
\]
For the last two tests use \(K(\operatorname{bar}_H Y_{Hw},Z)\ge\mathbb E_H K(Y_{Hw},Z)\). The quadrilateral inequality (24) on corresponding differences in the \(x\) and \(y\) lists gives
\[
             k\le\sqrt{J_0},\qquad e\le\sqrt{aV},\qquad g\le\sqrt{aW}.
\]
For instance the cross difference of products for \(i+,j+\) is \(2e\) by symmetry and the product of distances is \(2\sqrt{aV}\).

For \(y_{i+}\), (A4) says for every \(Z\)
\[
 R K(y_{i+},Z)\ge K(x_{i+},Z)+tK(y_{i-},Z)+p\sum_{j\ne i}K(y_{j-},Z),
\]
with equality at \(Z=y_{i+}\). Use that equality, then test at \(y_{j+}\) and at \(x_{i-}\). This gives
\[
 C_0=tJ_0+sW+\delta B_0,\qquad
 RV\le e+\beta(J_0-W),\qquad Rk\le1+se+\delta C_0-A_0 .
\]
In the middle test the neighbors contribute the deficits \(pJ_0+(r-p)W\), in place of \(tJ_0+sW\) at equality.

Set \(u=.0176\) and \(E=e-ha\). From \(V\ge2(h+u)e-(h+u)^2a\), and likewise for \(W\) with \(g,h-u\), we get
\[
 \begin{aligned}
 V&\ge (h^2-u^2)a+2(h+u)E,\\
 W&\ge (h^2-u^2)a-2(h-u)E+4(h-u)\delta a .
 \end{aligned}
\]
Combine with \(rV+\beta W\le e+\beta J_0\). Next use
\[
 tJ_0+s(W-e)\le 1-Rk+(\sigma+\delta)A_0+\delta(C_0-B_0).
\]
Substituting \(k\ge h+\delta,\ A_0\le sa+p/2,\ C_0\le B_0\), and the bound on \(W\), yields the following two inequalities, the second strict since \(r>p/2,\ 4(h-u)>1,\ \delta>0\):
\[
 \begin{aligned}
 M E&\le\beta J_0-(h\sigma-u^2)a,\qquad M=2(h(1-2\beta)+u)-1,\\
 t J_0&<\beta-\sigma(r-p/2)+s\big(N E-(\sigma^2-u^2)a\big),
             \qquad N=2h+1-2u .
 \end{aligned}
\]
Here \(M=.82311488\) and \(3.602<N/M<3.603\). Direct multiplication gives
\[
 3.602(h\sigma-u^2)+\sigma^2>u^2,\qquad
 0<\beta-\sigma(r-p/2)< t-3.603s\beta .
\]
Inserting the first inequality for \(E\) into the second and using \(J_0\ge k^2\ge1\) would give \(tJ_0<tJ_0\). This proves (A3).

Finally take the tangent cone at \(b=\operatorname{bar}_P x\), use \(X_w=\alpha\log_b x_w,\ Y_{Fw}=\log_b y_{Fw}\), and for \(T_g\) use \(\alpha\) times the logarithm of the group barycenter of \(x\). The \(X\) law is centered by A.2. Apply (A3) conditional on \(f\), and average. The costs contract since the pair coefficients are nonnegative. For each word,
\[
 \mathbb E_F K(\log_b x_w,\log_b y_{Fw})\ge d(b,x_w)^2
\]
by contraction and the variance inequality at \(b\) for the law with center \(x_w\). These facts give (A1).

## Appendix B. Hand calculation for the ordered walk

We prove (38) of walks.md. All constants written as terminating decimals are rationals. Logarithms are binary unless written \(\ln\). Use the order, signs and new colors of walks.md §7 and the constants \(a=.318,\ b=.182\) of §6. All path calculations in this appendix take place in the unfolded tree. A turn is a move between edge midpoints across a hidden vertex. It comprises two half-edges. Two paths from a given midpoint have the same initial half-edge exactly when they use the same first hidden side.

### B.1. Six short pair counts enclose the length law

Recall the symmetric length law \(l\) of (33), also used in a single ascending excursion. Abbreviate \(K_n=K_n(l)\), \(m=K_0\). We will use the following bounds:
\[
\begin{array}{rcl}
 (.6300,.2320,.0855)&\le (l_1,l_2,l_3)&\le(.6305,.2325,.0869),\\
 (.2128,.2874,.2037,.1146)&< (K_0,K_1,K_2,K_3)&<(.2134,.2897,.2125,.1573),\\
 (.0598,.0160,.0030)&<(K_4,K_5,K_6).&
\end{array}                                                       \tag{B1}
\]
All comparisons of vectors are componentwise. We show the first box maps into itself under (33). Starting with any law in that box and iterating then proves the bounds.

Given the two lengths \(n\ge j\), for each starting color use every unsigned word of the indicated length once. Its ascending path has a unique first sign, determined by (32) of walks.md and the secondary score there. For a pair with different first signs the distance is \(n+j\). If signs agree and the common prefix has \(k\) turns, it is \(n-j\) if \(k=j\), and \(n+j-2k-1\) otherwise. At a fork one turn replaces two. This gives the following integer counts, dividing each row by its sum \(3\cdot2^{n+j}\) for probabilities:
\[
\begin{array}{cc|rrrrrrr}
 n&j&0&1&2&3&4&5&6\\\hline
 1&1&6&4&2&0&0&0&0\\
 2&1&0&11&7&6&0&0&0\\
 2&2&12&10&0&12&14&0&0\\
 3&1&0&0&20&12&16&0&0\\
 3&2&0&22&18&0&20&36&0\\
 3&3&24&24&0&32&0&32&80
\end{array}                                                       \tag{B2}
\]
Here is a quick way to check the entries. Order the words lexicographically by increments \(1,2\) modulo three. For initial colors \(0,1,2\) in that order the sign strings at lengths \(1,2,3\) are
\[
 (++,+-,--),\qquad (-+++,++--,----),\qquad
 (--++++++,++++----,------++).
\]
For a common prefix of at least \(k\) turns and matching signs, divide each string into \(2^k\) equal consecutive blocks and sum products of matching sign counts in corresponding blocks. Subtract consecutive totals for exact common prefix. For example row \(3,2\) has matching totals \(60,40,22\) for \(k=0,1,2\), so the opposite signs contribute \(96-60=36\) at distance five.

Multiply each probability row by \(l_n l_j\), doubled for \(n\ne j\). Substituting the three lower endpoints of (B1) and adding gives the seven stated strict lower bounds. For the first four upper bounds substitute the upper endpoints \(x=.6305,y=.2325,z=.0869\). Write \(U=.0525\), an upper bound on the probability of length at least four. Add respectively
\[
 U^2/16,\quad 2Uz/8+U^2/16,\quad
 2U(y/4+z/8)+U^2/16,\quad
 2U(x/2+y/4+z/4)+U^2/8 .
\]
Indeed when the longer length is at least four and the other at most three, distance one requires the three-turn prefix, distance two requires other length two or three and matching the prefix or taking the sibling at its last turn, and distance three has probability at most \(1/2,1/4,1/4\) for the three short lengths. These follow directly from the two distance formulas, ignoring first signs. For instance a specified last-turn sibling, like a specified full prefix, has probability \(2^{-j}\). With both lengths at least four, distances through two require a full prefix or its last-turn sibling, with at most one possibility for each fixed distance and pair of lengths. Distance three can also come from divergence at the penultimate turn, giving the \(1/8\) bound. This verifies (B1) for \(K\). Substitution in
\[
          (1-.02727(1-m))\cdot .636\cdot .364^{n-1}+.02727K_n
\]
gives numbers in the first box for \(n=1,2,3\), proving invariance. In particular
\[
                   .978533056<\omega<.978549418.                    \tag{B3}
\]

### B.2. Encoding paired steps

Write
\[
 p=1/4,\qquad p'=\frac{p-\beta}{1-\beta},\qquad Q=(p+p')/2,\qquad
                 .22892<Q<.22893 .
\]
A run is a maximal string of excursions joined at the same port. The successive probabilities of continuing, conditional on the entire past, alternate \(p',p,p',p,\ldots\) since the middle of each paired step uses \(p'\). At a change the other three ports are uniform. We may sample the continuation decisions independently in advance. Conditional on their pattern, the unsigned word at each excursion from a known color uses the prescribed length law and fair successive color changes, independently of the preceding history. The initial color is uniform even at each fixed physical start of (38), by the frame choice. Uniformity is preserved by the color changes, and all ports at a marker have the same color. The starting color of each excursion is therefore uniform conditional on the pattern. The same holds with descending excursions in the transpose.

In one run reduce the concatenated tree path. It is nonempty and ascending by the strict order. Its starting port and unsigned reduced word suffice to recover the terminal framed marker and arriving port, by the bijections in §7. A descending run uses the same description with first sign exchanged. Use the code probabilities
\[
      w=.2154,\qquad v_0=1.157,\qquad
      Q_i(\text{word})=w^n v_0^{|S|}/Z_i
\]
for nonempty words of length \(n\) from color \(i\), where \(S\) is the primary score for positive first sign, and \(Z_i\) is the sum of the numerators. They are finite by \(2w v_0^2<1\). The absolute score on each reduced run equals the sum of absolute excursion scores, since all oriented score changes have the same weak sign and add under reduction.

For \(2T\) excursions give the initial representative, frame and port at bounded cost for fixed \(J\), the number of runs in \(\lceil\log(2T+1)\rceil\) bits, a choice among three ports at each change, and the code \(Q_i\) on each run. These probabilities form a subprobability on descriptions by summing in decoding order. Entropy of any described output is at most the expected negative log cost, by grouping by output and using \(\ln t\le t-1\). In particular there is no integer rounding cost per run.

The mean number of runs per excursion is \(1-Q+O(1/T)\). To count length, reduce each run from the end backwards. At every join erase the common prefix of the reversed preceding excursion and the already reduced suffix. If the common prefix has \(k\) half-edges the saving is exactly \(k\) turns, since it is erased twice. Conditional on the color at the join, the reversed excursion has the descending law, independently of the following run in local tree coordinates. Indeed the color before the excursion was uniform and reversal preserves the weights of unsigned words, exchanging the selected direction. A following run depends on the arriving state only through its color for its law in the colored tree.

For the limiting calculation use the full law \(l\). Denote the ascending excursion kernel on the tree by \(\mu\), so that
\[
               \mu(x,y)=l_n/2^n\quad\text{if }x<y
\]
at distance \(n\), zero otherwise. The descending law exchanges first signs and is its transpose. Let \(R\) be the law of the following run conditional on a join, with the two kinds of join weighted proportionally to \(p,p'\), and with the run extended until the next change. Let \(\Delta\) be the expected shared half-edge count for that run and an independent descending excursion, from a common edge of uniform color. Write \(L_0=\sum n l_n\) and \(C_s\) for the mean absolute score of one excursion. The expected total code cost per excursion in the limit is
\[
 h_*=(1-Q)\left(\log 3+\tfrac13\sum_{i=0}^2\log Z_i\right)
      +(L_0-Q\Delta)\log(1/w)-C_s\log v_0 .                       \tag{B4}
\]
For the finite laws \(l^J\), use the same expression with their means and overlaps to define \(h_J\). This proves the entropy bound of (38). More precisely the two kinds of boundaries occur \(T\) and \(T-1\) times. Extending a suffix beyond the horizon can change the overlap only if it continues all the way to the end. For a boundary \(k\) positions from the end that probability is at most \(p^{k-1}\), and the overlap is bounded by \(2J\). Thus the resulting error summed over all boundaries is bounded at fixed \(J\). Also \(h_J\to h_*\). For the overlap first cap the number of excursions in the following run, incurring an error bounded by a geometric tail times twice the bounded mean preceding length. At fixed cap the laws converge by coupling the finitely many lengths, and the shared counts are uniformly integrable since the preceding lengths have bounded second moment. The length and score means converge directly. It remains to bound (B4).

### B.3. A scalar series and the first turn

Here is the scalar series used both for the geometric part of the law and for the code. For \(u=b,w\), sum \(u^n z^s\) over all words from \(i\), including the empty word, to get \(F_i(z)\). The Laurent series converge absolutely on \(|z|=1\). Reflection of colors gives \(F_i(1/z)=F_{2-i}(z)\). Conditioning on the first turn gives
\[
 F_i(z)=1+u\sum_{j\ne i}z^{j-i}F_j(1/z).
\]
Put \(A(z)=\sum_j z^{j-1}F_j(1/z)=A(1/z)\). Moving the excluded term left and solving the two equations at \(z,1/z\) gives
\[
 F_i(z)=\frac{1}{1+u}+
       \frac{u(z^{1-i}-u z^{i-1})}{1-u^2} A(z),\quad
 A(z)=\frac{(1-u)(1+z+z^{-1})}{1-u+2u^2-u(z^2+z^{-2})},
\]
the latter by substitution in the sum. Let \(0<\lambda<1\) solve
\[
 \lambda+1/\lambda=1/u-1+2u,\qquad
 d=\lambda/[(1-\lambda^2)(1+u)] .
\]
The reciprocal of the denominator in \(A\) equals
\(\lambda\sum_{m\in\mathbb Z}\lambda^{|m|} z^{2m}/[u(1-\lambda^2)]\), by multiplication. Hence the coefficients at positive scores \(2m+1,2m+2\) for \(m\ge0\) are \(O_i\lambda^m,E_i\lambda^m\), where
\[
 \begin{aligned}
 O&=d(1-u\lambda,\ (1-u)(1+\lambda),\ \lambda-u),\\
 E&=d((1-u\lambda)(1+\lambda),\ (1-u)\lambda,\ (\lambda-u)(1+\lambda)).
 \end{aligned}                                                     \tag{B5}
\]
Negative scores use the reflected color.

Substitution in the decreasing function \(\lambda+1/\lambda\) gives
\[
 \begin{aligned}
 .21537178&<\lambda<.21537179 &&(u=.182),\\
 .26240370&<\lambda<.26240371 &&(u=.2154).
 \end{aligned}
\]
In (B5) use lower endpoints on increasing factors and upper endpoints on decreasing factors for lower bounds, and conversely for upper bounds. The mean absolute score \(C_G\) of a geometric excursion and the code normalizers are obtained by summing geometric series and their first moments:
\[
 \begin{aligned}
 C_G&=\frac{2a}{3b}\,
   \frac{(1+\lambda)\sum_i O_i+2\sum_i E_i}{(1-\lambda)^2}
     >1.87467 &&(u=b),\\
 Z_i&=\frac{2w}{1-2w}+(O_i+O_{2-i})f(v_0)
                  +(E_i+E_{2-i})f(v_0^2) &&(u=w),\\
 f(t)&=\frac{t}{1-\lambda v_0^2}-\frac{1}{1-\lambda},\qquad
 Z_0=Z_2<1.060265,\quad Z_1<1.020879 .
 \end{aligned}                                                     \tag{B6}
\]
In the first line the mass of an unsigned word is \((a/b)b^n\). In \(Z_i\) the first term counts all nonempty words before tilting, so the correction subtracts the untilted weight of each nonzero score.

The mean absolute score at fixed length is nondecreasing. To see this write \(X_j=(-1)^j(i_j-1)\), taking the starting color uniform. The score is \(-\sum_{j=1}^n(X_{j-1}+X_j)\). The stationary chain \(X_j\) chooses uniformly among \(-1,0,1\) excluding \(-X_{j-1}\). It is reversible, invariant under negation and monotone (couple the smaller and larger choices by rank). Thus the conditional mean of the sign of the sum given \(X_n\) is nondecreasing in \(X_n\), by running the chain backward. It is odd, taking sign zero at a tie. The next summand has conditional mean \(3X_n/2\) given the past. The bound \(|u+v|\ge|u|+\operatorname{sign}(u)v\) proves the assertion. At lengths \(1,2,3,4\) the means are \(4/3,7/3,10/3,47/12\), respectively. These small sums can be checked by starting with \(X_0=0,1\), weights \(1/3,2/3\) by reflection, and using the two choices just specified. With \(r_n=1-\sum_{j<n}K_j\) for \(n\ge1\), (B1) gives
\[
 \tfrac43 r_1+r_2+r_3+\tfrac7{12}r_4>1.904,\qquad
 C_s\ge\omega C_G+\theta(\tfrac43 r_1+r_2+r_3+\tfrac7{12}r_4)>1.88634 .
                                                                    \tag{B7}
\]

For the first color change \(ij\) call the sign of \(j-i\) direct, since it is used by the ascending one-turn word. Write \(x_{ij}\) for the probability under \(\mu\) from \(i\) of first going to \(j\) on the other side. The direct probability is \(1/2-x_{ij}\).

For \(i<j\) the score from the positive side is \(j-i\) minus the suffix score from \(j\) computed from the positive side. For the geometric part, the strict other-sign mass \(G_{ij}\) and the primary tie mass \(T_{ij}\) are therefore \(a\) times the tail strictly above \(j-i\) and the atom there in (B5), with \(u=b\). For \(i>j\) use the same masses for \(2-i,2-j\). In the last two columns the entries are lower bounds in units of \(10^{-7}\), with upper bounds one unit larger, from the first root bracket.
\[
\begin{array}{c|cc|rr}
 ij &(1-\lambda)G_{ij}/a&T_{ij}/a&10^7G_{ij}&10^7T_{ij}\\\hline
 01&E_1+\lambda O_1&O_1&302238&604070\\
 02&\lambda(O_2+E_2)&E_2&12330&24644\\
 12&E_2+\lambda O_2&O_2&36974&20277
\end{array}
\]
Only a few individual ties are needed. With the secondary values \((0,-1,0)\), the following ties use the other sign at \(01,10,20\) respectively:
\[
 \{012,01210,010120\},\qquad\{10121\},\qquad\{20120,201212\}.
\]
Their reflections use the direct sign at \(21,12,02\), by alternating the successive differences in each displayed word. Add the stated other-sign masses \(ab^{n-1}\) to \(G_{ij}\) for a lower bound. Subtract the stated direct masses from \(G_{ij}+T_{ij}\) for an upper bound. Denote the resulting geometric bounds by \(L_{ij},H_{ij}\).

To include the other part of (33), let \(f_n\) for this \(ij\) be the fraction of all length-\(n\) words from \(i\) that start with this change and use the other sign. Then \(f_1=0,\ f_n\le1/4\). Indeed for \(i<j\) the suffix starts at \(j\ge1\), so by the monotonicity coupling of \(X\) its score is stochastically at most the score starting at 1, symmetric about zero. The chance of reaching the strictly positive threshold is at most half. Include the probability \(1/2\) of choosing \(j\). Reflection proves the other case even allowing every tie. The three entries \(16(f_2,f_3,f_4)\) for each pair are given in the table of B.5. To check them the words using the other sign are \(012\) at length two, \(0120,0121,2101,2102\) at length three, and
\[
 01201,\ 01202,\ 01212,\ 01210,\ 12102,\ 10120,\ 10121,\ 20120,\ 21010,\ 21020,\ 21021
\]
at length four. Equivalently, pair the two extensions of each length-three word and test (32) with the secondary rule on ties. Let \(k_j\) be the displayed lower endpoints for \(K_j\) in (B1), \(j=0,\ldots,4\), and \(b_{ij}=\sum_{n=2}^4 f_n k_n\). Then
\[
 \omega L_{ij}+\theta b_{ij}\ \le\ x_{ij}\ \le\
 \omega H_{ij}+\theta\left(b_{ij}+(1-\textstyle\sum_{j'=0}^4 k_{j'})/4\right).
                                                                    \tag{B8}
\]
Using (B3) gives the bounds \(X,Y\) in the table below.

### B.4. A lower bound on run mass in a prescribed prefix

Write \(R=\sum_{n\ge1} w_n\mu^n\) for the run at a join from B.2. Here \(n\) counts excursions. The join has phase probabilities \(p/(p+p'),p'/(p+p')\), and the next continuation coin uses the other phase. Consequently
\[
 \begin{aligned}
 w_1&=1-pp'/Q,\qquad .7730<w_1<.7731,\\
 w_2&=pp'(1-Q)/Q,\qquad w_{n+2}=pp' w_n .
 \end{aligned}
\]
In particular \(\sum_{j>n}w_j\le\tau w_n\) with \(\tau=.297\). For \(n=1,2\) the ratios are \((1-w_1)/w_1\) and \(Q/(1-Q)\), and they repeat. For an initial edge \(x\) call the set of endpoints with a prescribed initial path a cone \(C\) in the tree. Telescoping
\(R-\mu=\sum_{n\ge1}(\sum_{j>n}w_j)(\mu^{n+1}-\mu^n)\)
and dropping inflow into \(C\) yields
\[
 R(x,C)\ge\mu(x,C)-\tau\sum_{y\in C} R(x,y)\mu(y,C^c).            \tag{B9}
\]
All terms of a loss have \(x<y<z\) for the exiting step \(y\to z\).

Here is the only approximation needed for nongeometric exit probabilities. Put \(b'= .19\). Then
\[
 \sum_{n\ge1}(l_{n+k}/2^k-(b')^k l_n)_+ < .0025
                       \qquad(k\ge1).                             \tag{B10}
\]
For \(k=1\) the first two summands vanish by (B1). By (33) the others together are at most
\(\theta(1-\sum_{j=0}^3 k_j)/2<.0025\), since \(G_{n+1}/2=bG_n\). For the induction from \(k\) to \(k+1\), shift the \(k\) difference one place, multiply by \(1/2\), and add \((b')^k\) times the first difference. The sum of these two factors is at most \(.69\). Thus for any set of \(z>x\) for which the distance from \(y\) is exactly \(k\) turns more than that from \(x\), the \(\mu\) mass from \(y\) is at most \((b')^k\) times the mass from \(x\), plus .0025. At distance \(n\) from \(x\) at most \(2^n\) edges are above it. This proves the assertion by summing (B10), even if some are below \(y\). For \(k=0\) the assertion holds without an error.

### B.5. Four half-edges of cancellation

We bound \(\Delta\) from B.2 by estimating the four probabilities of sharing at least \(1,2,3,4\) half-edges. For the first half-edge the less likely side for the ascending excursion has mass \(m_i\le1/2\) at color \(i\). It is the negative, negative and positive side for \(i=0,1,2\) respectively. Indeed sum \(x_{ij}\) on the other side and \(1/2-x_{ij}\) on the direct side for the two choices of \(j\). Using the \(X,Y\) columns below gives the intervals for \(10^5m_i\)
\[
                   [9220,9434],\quad[49707,49897],\quad[3418,3631].
\]
To leave that side on an ascending step from \(y>x\) requires going through \(x\) and beyond. If \(y\) is \(n_y\) turns from \(x\), this requires length at least \(n_y+1\) and \(n_y\) prescribed successive colors. At \(i=0,2\) we have \(n_y\ge2\) on the less likely side, and at \(i=1\) at least one. Thus exit probabilities are at most \(e_i=.035,.185,.035\) respectively, using \((1-l_1-l_2)/4\) and \((1-l_1)/2\). By (B9), the run mass there is at least \(m_i/(1+\tau e_i)\). The descending excursion exchanges sides. Hence the conditional first sharing probabilities are at least
\[
 m_i+(1-2m_i)m_i/(1+\tau e_i),
\]
increasing up to \(1/2\). Using the three lower endpoints gives respectively at least \(16662,49983,6569\) in units \(10^{-5}\).

For the second and third half-edges fix \(ij\). Put \(t=x_{ij}\), and let \(s\) be the entire direct-side mass from \(i\) under \(\mu\). Denote the \(R\) masses for first color change \(ij\) on the direct and other sides by \(C,B'\), respectively. Let \(P\) be the \(R\) mass at the direct one-turn neighbor \(j_*\) itself. For exits from the direct cone (the first change \(ij\) on its direct side), the endpoints \(z>x\) reached on that same side via the third color have shift \(n_y-1\) in (B10). For exits ending on the opposite side it is \(n_y\). The first set has root mass \(s-(1/2-t)\), the second \(1-s\). For the other cone the corresponding masses are \(1-s-t\) and \(s\). Use upper bounds
\[
            U\ge (1-b')s-1/2+b'+t,\qquad W\ge1-(1-b')s-t .
\]
Then exit probabilities are at most \((b')^{n_y-1}U+.005\) and \((b')^{n_y-1}W+.005\), respectively. Only \(j_*\) can have \(n_y=1\) on the ascending support of these cones. By (B9),
\[
 B'\ge\frac{t}{1+\tau(b'W+.005)},\qquad
 C\ge\frac{1/2-t-\tau(1-b')UP}{1+\tau(b'U+.005)}.                 \tag{B11}
\]
The contribution of \(ij\), given color \(i\), to the sum of the next two sharing probabilities is
\[
 (1/2-t)B'+tC+(1/2-t-l_1/2)B'+t(C-P)
       =(1-l_1/2-2t)B'+t(2C-P).                                \tag{B12}
\]
Indeed sharing a third half-edge requires both paths to continue beyond that neighbor.

Here are the upper bounds on \(P\). By (B1), any individual \(\mu\) mass is at most \(c_1=.6305/2\), and at distances at least two and three the bounds are \(c_2=.2325/4,\ c_3=.0869/8\). This uses also \(1-l_1-l_2-l_3\le .0525\). Any positive power of \(\mu\) has the first bound by conditioning on its last step. Given a run with at least two excursions, remove the last. The resulting intermediate edge has law with weight \(w_2/(1-w_1)=1-Q\) on \(\mu\) and the rest on higher powers. Thus any intermediate edge at distance at least two from \(x\) has conditional probability at most \((1-Q)c_2+Q c_1<.117\).

To end at \(j_*\) the intermediate edge must be strictly between \(x\) and \(j_*\). Of the four neighbors of \(j_*\), one is \(x\), one other is one turn from \(x\), and two are two turns from \(x\). So for the conditional intermediate mass within one turn of \(j_*\) we can use \(M'=c_1+2\cdot.117\). This gives
\[
                 P\le w_1 c_1+(1-w_1)(c_2+(c_1-c_2)M')<.290 .
\]
For \(21\) the third color at the common vertex is above \(j_*\) and the extension \(212\) is also higher. Hence \(M'=.117\) suffices, giving \(P<.265\). For \(01\) no intermediate edge is within two turns of \(j_*\). Indeed the neighbors other than \(x\) correspond from \(x\) to \(02,010,012\) with positive first sign. The first two are above \(j_*\), and \(012\) is below \(x\) by the secondary difference. At distance two from \(j_*\), paths via \(x\) go below \(x\) through the negative vertex. Extending \(02,010,012\) away from \(j_*\) by one further turn gives primary scores \((4,3),(3,4),(-2,-1)\), respectively, allowing either order within each pair. Thus \(P\le w_1 c_1+(1-w_1)c_3<.247\).

The table gives the three fractions from B.3 scaled by 16, the bounds \(X,Y\) from (B8), then \(U,W\), then lower bounds on \(B',C\) and (B12). Scale \(U,W\) by \(10^3\), and \(X,Y,B',C\) and (B12) by \(10^5\).
\[
\begin{array}{c|rrr|rr|rr|rr|r}
 ij&16f_2&16f_3&16f_4&X&Y&U&W&B'&C&\text{(B12)}\\\hline
 01&4&4&4&9100&9210&518&176&8997&36588&8914\\
 02&0&0&0&120&224&428&266&118&45620&154\\
 10&0&0&2&569&664&101&592&549&48284&753\\
 12&0&0&1&371&466&103&591&358&48461&493\\
 20&0&0&1&352&455&477&216&347&44940&448\\
 21&0&4&3&3066&3176&505&189&3029&42335&3665
\end{array}
\]
For \(s\) use the interval for \(m_i\) or \(1-m_i\) as appropriate. For \(U\) use both upper endpoints and for \(W\) both lower endpoints. Use \(X\) for \(B'\), \(Y\) for \(C\) and the specified upper bound on \(P\) in (B11). For the last column use \((1-.6305/2-2Y)B'+X(2C-P)\) with the displayed lower bounds on \(B',C\). These checks use only multiplication after clearing positive denominators.

For the fourth half-edge, fix the first two changes starting with \(ij\). The two signs give two cones with \(\mu\) masses summing to \((1-l_1)/4\). Each has run mass at least \(.75\) of its \(\mu\) mass by \(w_1>.75\). One of the two-turn endpoints is below \(x\), so every \(y\) in the ascending support of that cone lies farther away. To exit it a step must pass through the two-turn endpoint and beyond, requiring at least two turns and a prescribed first change. By (B9) this cone has run mass at least \(1/(1+\tau\cdot.185)\) times its \(\mu\) mass. The two ratios add to more than \(1.69\). If the other-sign masses for the two choices of second new color are \(u_1,u_2\), summing to \(t\), swapping signs on the descending path gives a contribution at least
\[
 1.69\sum_{j'=1,2}u_{j'}((1-l_1)/4-u_{j'})
     \ \ge\ 1.69 X\big((1-.6305)/4-Y\big).
\]
Summing the last expression over the six rows and dividing by three gives more than \(.00175\). The bounds for the first three half-edges sum to at least
\[
 (16662+49983+6569+8914+154+753+493+448+3665)/300000>.29213 .
\]
Therefore
\[
                             \Delta>.29388 .                     \tag{B13}
\]

### B.6. Mean excursion length and final arithmetic

The law \(K\) also depends on cancellation, this time between two excursions from the same side of the order. Write \(d_{=}\) for the expected number of shared half-edges of two independent ascending paths, and \(d_{\ne}\) for an ascending and a descending path, in both cases from an edge with uniform color. In particular \(\sum nK_n=2L_0-d_{=}\). We bound \(d_{=}\) below using its sum with \(d_{\ne}\).

Write \(t_n=\sum_{j\ge n}l_j\). Averaging the two possibilities for the second path makes its initial hidden sign fair independently of the unsigned word. Sharing \(2n-1\) half-edges then requires both lengths at least \(n\), that sign match and \(n-1\) matching colors. For \(2n\) it requires one more matching color. Hence
\[
 d_{=}+d_{\ne}=\sum_{n\ge1}3t_n^2/2^n
   \ge 1.5+.75(1-.6305)^2+.375(1-.6305-.2325)^2>1.6094 .
\]
Here are upper bounds on \(d_{\ne}\) using the same table.

* For the first half-edge average \(2m_i(1-m_i)\), using the three upper endpoints. This gives less than \(.24696\).
* For the second and third take \(B'=t,\ C=1/2-t,\ P=l_1/2\) in (B12), since the run has been replaced by an excursion. The resulting sum over the six rows of \(Y(2-.6300-4X)\), divided by three, is less than \(.05226\).
* For the fourth use \(2\sum_{j'=1,2}u_{j'}((1-l_1)/4-u_{j'})\le Y(1-.6300)/2-X^2\) by \(u_1^2+u_2^2\ge t^2/2\). Summing and dividing by three gives less than \(.00566\).
* For each subsequent pair \(2n-1,2n\), use \(3t_n^2/2^{n+1}\). In fact for each prescribed unsigned prefix the two sign masses are interchanged in the descending law, so the product sum \(2ab\) is at most \((a+b)^2/2\). For the odd half-edge the sum of the sign masses for a prefix of \(n-1\) colors and length at least \(n\) is \(t_n/2^{n-1}\), and for the even one the sum for a prefix of \(n\) colors is \(t_n/2^n\). Thus the tail starting with \(n=3\) is at most \(3(.138^2+.0525^2)/16<.00409\), using (B1) and a geometric series from \(n=4\).

This gives \(d_{\ne}<.3091\). Taking first moments in (33) and using (B3),
\[
 L_0=\frac{\omega/.636-\theta d_{=}}{1-2\theta}
 <\frac{.97855/.636-.02727(1.6094-.3091)}{1-.05454}<1.58986 .
\]
Consequently \(L_0-Q\Delta<1.58986-.22892\cdot .29388<1.52259\).

For the binary logs the necessary bounds are
\[
 \log(1/.2154)<2.21492,\quad \log(1.157)>.21038,\quad
 \log(1.060265)<.08443,\quad \log(1.020879)<.02982,\quad
 \log 3<1.58497 .
\]
For a direct check remove the integer power of two to reduce each argument to \(1\le z\le2\), put \(y=(z-1)/(z+1)\), and use
\[
 0\le\ln z-2\sum_{k=0}^6\frac{y^{2k+1}}{2k+1}
          \le\frac{2y^{15}}{15(1-y^2)}
\]
by integrating the geometric series. Divide by the same bounds for \(\ln 2\) with the opposite rounding direction. Now (B4), (B6) and (B7) give
\[
 \begin{aligned}
 h_* &<(1-.22892)\left(1.58497+\frac{2\cdot .08443+.02982}{3}\right)
       +1.52259\cdot2.21492-1.88634\cdot.21038\\
     &<4.24878<.90679\cdot4.68557 .
 \end{aligned}
\]
This proves (38) and completes the comparison contradiction in walks.md §8.
