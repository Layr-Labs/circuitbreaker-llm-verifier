# Distributed diagonalization and exact eventual quantifiers (§§6–7)

> Continuation of `proof.md` (§§1–5) for the fixed uniform polynomial-time language \(L_{\rm joint}\).

## 6. A distributed diagonal using only deterministic local computations

### 6.1. Parameters at a later length

The entire block of §5 is now fixed. Increase the constant in its local description estimates if necessary, and choose an integer \(D_0\ge1\) with \(2^{D_0}\) at least this enlarged constant, \(2^{s_0}\), and \(2^{b_0}\). This \(D_0\) is an exponent bounding constants and is unrelated to the name of the distinctness function. Take
\[
            z=\frac1{128 D_0},\qquad H=\lceil\log n\rceil,\qquad
            t=\lfloor z\log H\rfloor,\qquad Q_*=2^{D_0t}\le H^{1/128}.
\tag{14}
\]
Here \(n=n_j-1\) for a sufficiently late index \(j\) in (1), **after** freezing the block. Pinning the first bit to zero gives a circuit for \(U_n\) of size \(s\le nH^{z/2}\). Indeed take \(1/j<z/4\) and then absorb the bounded factors between the lengths and logarithms. We can take \(n\) arbitrarily large subject to this.

Use the wire width \(B_*=\lceil H^{1/8}\rceil\), the spare order \(r_{\rm sp}=2^{\lceil4\log H\rceil}\), and a group of processors
\[
 \mathcal I=\mathbb Z/B_*\mathbb Z
      \times \mathbb F_2^{b_0t}\times\mathbb F_2^{\lceil4\log H\rceil},
   \qquad R=|\mathcal I|=B_*2^{b_0t}r_{\rm sp}.
\tag{15}
\]
In particular \(H^{33/8}\le R\le 4 H^{33/8+1/128}\). All these integer scales are computable by comparisons of integer powers. A fixed total order on each group, and lexicographic product order, identify the processors with \(0,\ldots,R-1\).

At each processor the string of length \(n\) has a fixed prefix, two local banks of \(\lfloor n/10\rfloor\) bits apiece, and one outgoing and one incoming bank for each offset in \(\mathcal I\). Reserve \(A_0=\lceil n/H^{1/16}\rceil\) prefix bits, divide what remains after the local banks equally among the \(2R\) offset banks and put the remainder in the prefix. Write \(A\) for the actual prefix length. Then \(A_0\le A<A_0+2R\), and each offset bank has length \(\Theta(n/R)\). These positions are fixed independently of any prefix contents.

Pair the local banks bitwise at each processor. Pair the outgoing bank for offset \(v\) at \(u\) with the incoming bank for \(v\) at \(u+v\), also bitwise, including \(v=0\). Each pair gets a single summed bit. For a vector \(\mathcal D\) of the \(R\) prefixes define
\[
           Z(\mathcal D)=\sum_{\text{assignments to pairs}}
                     \prod_{u\in\mathcal I} U_n(x_u)\quad\text{in }\mathbb F_2,
\tag{16}
\]
where \(x_u\) is the string at \(u\). This definition does not presuppose that any of the strings are valid programs.

### 6.2. The circuit representation of the same sum

Substitute a copy of the supposed circuit for \(U_n\) at every processor, using the construction in §1. There is one distinct input site per input coordinate. A paired bit connects the corresponding two input legs. At each prefix coordinate attach a separate unary pin, for now leaving its **value** unspecified. The resulting base per processor has \(O(n+s)\) sites and degree at most three before padding, and every bank edge joins different site types. A used input bit has an equality to its signal. An unused input has an all-ones termination that makes every paired assignment count exactly as in (16).

At each site type group the \(B_*\) copies differing only in the first component of (15). An internal edge has width \(B_*\) with no shift. A paired bank edge has the same width with the cyclic permutation of the first coordinate absorbed at one endpoint and an XOR displacement on the remaining lane. A literal site receives the corresponding \(B_*\)-vector of prefix bits. The original local tables are thus stacks of fixed small tables with pins or cyclic shifts. Their entries are products of at most \(O(B_*)\) simple tests. Padding as in §5 gives \(m=O(n+s)=O(nH^{z/2})\) base vertices, with one pin vertex per prefix coordinate. The initial network has
\[
            P_0=mR/B_*,\qquad W_0=B_* .
\]
For every choice of \(\mathcal D\), its value is exactly (16). The equality uses pointwise circuit correctness, with no lower bound on the cost of taking several copies.

By §5 this contraction is a sum over lists of outer indices, called histories, and final shared labels. Each summand is a product of local contractions at terminal sites. There are \(s_0t\) common layout decisions, fixed by the histories. For every admitted history the total final width satisfies
\[
       F_t=O(2^{-t}P_0 B_*)=O(Rn H^{-z/2})=o(Rn).
\tag{17}
\]
Here \(2^{-t}\le2H^{-z}\). The number of hidden bits in any one terminal contraction is bounded by
\[
       Q_*^2(B_*+1)\le 3H^{9/64}\le H^{1/4}
\tag{18}
\]
for sufficiently large \(H\). A local contraction can therefore be evaluated by a deterministic parity sum on at most \(2^{H^{1/4}}\) assignments. This is \(n^{o(1)}\) since \(H^{1/4}/\log n\to0\). All finite maps have fixed descriptions and polynomial-time entry tests at the indicated widths. In particular any constant from the selected cheap width is fixed before taking \(n\) large in (18).

### 6.3. Placing a description in the prefixes

We now construct one fixed deterministic program and a choice of prefixes for this program. The program uses the paired banks as data. The word “guess” below means that one prescribed part of a local bank holds the indicated bits of the assignment in (16). Its twin holds the same bits. There is no nondeterminism in evaluating a processor on a given string.

We give implementation details to bound every stored address, literal and message. All static plans can be chosen with unlimited preprocessing in the contradiction. They encode the supposed **one** circuit, the unweighted graphs, names and orderings of local computations, never tables of answers to growing contractions. Their internal consistency need only hold for the particular prefixes we install. The program carrying out the checks is fixed and independent of \(n\). A record can be encoded by a fixed tag, binary integers in fixed-size fields with out-of-range codes rejected, and lists with lengths and then the prescribed fields. For numerical records at a position the estimates of §5 allow \(O(\log H)\) bits per field, since \(t=O(\log H)\). A single global address, list length for a processor or partial energy score takes \(O(H)\) bits. Implicit constants in these field sizes can be hardwired for the fixed block. One can take the powers of two immediately above all fixed constants and use a fixed multiple of \(\lceil\log(H+2)\rceil\) or \(H\), respectively.

Make an original base vertex, with **all** of its lanes, a unit of static allocation. Use the plan of §5 for this vertex, with every reference to a group of spare indices stored once, including its shift and its order at the two ends. For each possible common layout string, include the addresses of requested records and the reverse lists needed to send them. The earlier dependency bounds give at most \(Q_*\) representatives per original vertex, after increasing the constant in (14) beforehand. Each representative needs an absolute address only once, even if there are \(r_{\rm sp}\) different short numerical values across it. Terminal bases are indexed by an original base and some tags. We keep their terminal lists with that original base. All possible references for sending final labels can be stored at both ends in the same manner.

For each base vertex count as weight the number of original pin vertices from which it might need data, counting also itself if a pin. Take the union over all layouts. Each weight and each pin's number of consumers are \(O(Q_*)\) by the two bounds of §5. Thus the total is \(O(AQ_*)\). Allocate pin vertices in nonincreasing weight order cyclically to the \(R\) processors, then non-pins in nonincreasing weight order, continuing the cycle. Each processor receives at most \(m/R+1\) vertices and \(A/R+1\) pin vertices. In either of the two lists the difference between any two processor weight sums is at most the largest term. To see it, extend the list by zeros to whole rounds. The sum of the differences between the first and last terms of successive rounds is at most the first term of the whole list by telescoping. This bounds the possible difference between any two cyclic allocations. The allocated weight is therefore \(O((A/R+1)Q_*)\) per processor. We call these processors the static owners. All ordering and weight choices refer to **positions** of pins, before any actual values have been specified.

Even allowing a factor \(Q_*^4\) in place of \(Q_*\) for nested lists and duplicates, a processor's plan and the static short-record traffic each fit within
\[
 \begin{aligned}
       O\!\left((m/R+1)Q_*^4(H+r_{\rm sp}\log(H+2))\right)
       &\le O\!\left(nH^{z/2-1/8+4/128}\log(H+2)\right)+H^{O(1)}\\
       &=o(A).
 \end{aligned}
\tag{19}
\]
In the inequality use \(R\ge B_*r_{\rm sp}\), \(r_{\rm sp}\ge H^4\). In the last line \(z/2\le1/256\), so the power is at most \(-23/256<-1/16\). The long-address term in this estimate has **no** multiplier \(r_{\rm sp}\). All lists with actual bit data will be counted separately.

### 6.4. Checking one history and retrieving data

In the simulation branch processor zero guesses the \(s_0t\) common layout bits and broadcasts them. For that pattern, each motif has a single static owner of its proposed outer index at its substep. All these short indices can be guessed at once. Allocate the slots in static order, enforcing zero for unused slots and rejecting malformed indices; once the \(s_0t\)-bit layout pattern is broadcast, each static owner reads its motif outer indices from the static-order slots designated for that layout pattern, with all inactive or trailing local-bank bits required to be zero. Static owners exchange the necessary numerical records in a single phase following their prescribed lists. In particular they can send the guessed earlier indices to all owners whose computations need them. This uses (19) at both senders and recipients. The current common pattern selects the unweighted topology. From the available earlier indices each owner recomputes its numerical lengths, checks its own admissions and constructs its terminal descriptions by following the ordered substeps. The global comparisons are separate. For every shrinking step each owner sums its contributions to the two layout scores and sends the two integer totals to processor zero. That processor checks the prescribed minimum and tie rule against every guessed layout. The number of bits in these totals, even including all senders, is \(O(RHt)\) times a fixed constant. All broadcasts of such short decisions cost \(H^{O(1)}\) bits. Induction over the substeps gives a unique layout pattern for an admitted sequence of indices. An index outside a specified range or a false layout cannot pass.

For the actual prefix values, distribute the coordinate numbers \(1,\ldots,A\) cyclically among \(R\) gathering processors. Each processor sends its bit for each coordinate to the corresponding gatherer. Thus each sends \(A\) bits and receives at most \(A+R\) in a prescribed order. A gatherer sends the whole vector of \(R\) values for a coordinate to the static owner of the symbolic pin. Each side handles at most \(A/R+1\) coordinates and needs at most \(O((A/R+1)H)=o(A)\) plan bits to do this. The fixed destinations and source orders suffice to group the vectors into bundles. The static owner can send the full vector to every possible consumer, which takes the components it needs. The outgoing cost is \(O((A+R)Q_*)\) by the number of consumers per pin. The incoming cost satisfies the same bound by the weight allocation. Even \(O((A+R)Q_*^4)=o(n)\). These actions read actual program and plan bits as ordinary data. They require no prior knowledge of what those bits mean as literals.

### 6.5. Balancing terminal work before guessing the labels

A terminal group is one terminal base with all its \(r_{\rm sp}\) spare indices. Its static owner now has a description for each job in the group, with incident field lengths, all needed literals, local references by ordinal, and numerical parameters of the fixed maps. It knows the translations and static owner and ordinal of each neighboring group. Before computing weights, reserve one fixed-length global header of \(O(H)\) bits per group transition and use short lengths for the individual spare indices. Use fields for the neighboring static owner, its group ordinal and slot, a spare displacement and a destination processor number to fill in after balancing. Their lengths are already fixed. There are only a fixed number of transition slots per terminal base. The description need not include any bits of still-unknown summation variables.

Give each group weight one plus its total description length, including routing information and literals, plus the sum of all incident shared label lengths. Every single weight is \(H^{O(1)}\), since both the group size and all local data and widths have that bound. The part excluding shared labels is \(o(n)\) per static owner by (19) and the literal estimates. In particular, for the total weight \(T\),
\[
  T=O\!\left(m Q_*^4(H+r_{\rm sp}\log(H+2))
                     +RA Q_*^4+ F_t\right)=o(Rn).
\tag{20}
\]
A shared label appears at its two endpoints, which is covered by the constant in this bound. No such label has yet been guessed.

Order groups by static owner and then by the known local ordinal. Give a group with preceding cumulative weight \(v\) to evaluation processor \(\lfloor Rv/T\rfloor\). Each evaluation processor receives at most \(T/R\) plus the largest group weight. Indeed starting weights in one interval range over length \(T/R\), and just the last group can overshoot. This is \(o(n)\). Broadcast owner totals, followed by the local ordinal boundaries in each owner for these intervals (the \(R\) contiguous evaluation intervals intersect the \(R\) static-owner ranges in at most \(2R-1\) nonempty subintervals). Empty intervals have canonical encodings. This costs only \(H^{O(1)}\) bits, even after duplicating \(O(R^2H)\) bits to all processors. Each end of a transition can now determine the other's evaluation owner.

Send the descriptions from static to evaluation owners. These sends and receives are \(o(n)\) at every processor by the two estimates just proved. Each evaluation owner at the source end of an oriented arc now guesses its shared label exactly once and sends it to the other end, using the prescribed group ordering and spare translation. Both endpoints know all lengths. One header for a transition suffices, including zero-length conventions. Again send, receive and local guess costs are \(o(n)\) at every processor. This includes arcs whose two ends have the same owner, which can be copied locally. Each processor evaluates its own jobs by (18), requiring every local parity to be one. Empty products are one. This implements the product of the terminal contractions over \(\mathbb F_2\).

### 6.6. Physical banks, clock and the extra summand

Here is a deterministic way to enforce every abstract exchange just used. Its prescribed messages at any one source have total length \(o(n)\), and likewise at a destination. Concatenate by source and destination with any required inner headers included in that count. Stripe the bits of each such message in their original order cyclically over the \(R\) relays. At the first hop each source-to-relay slot uses at most the source total divided by \(R\), plus \(O(RH)\) for one rounding and length field per destination. The second hop, with a relay sending pieces to their actual destinations, has the same bound by the destination total and one header per source. Thus each ordered pair uses
\[
                         o(n/R)+O(RH)=o(n/R)
\]
at each hop, since \(R^2H=o(n)\). The unique offset for each ordered pair supplies its two linked bank ends. Use fixed subregions for the finitely many phases and hops, including broadcasts. All indices for all stages were sent together, and scores for all stages together, so the number of phases is bounded independently of \(n\). Each subregion can use a fixed fraction of its offset bank rounded down. The local bank has \(\lfloor n/10\rfloor\) paired bits, which suffices for the \(o(n)\) guesses.

Use fixed-width lengths in fixed order, including zero lengths. Check that every outgoing message has exactly its specified contents computed from local data and earlier incoming messages. Relays check forwarding, and destinations interleave pieces in order. Require all unused bits, including unused guesses and unused regions, to be zero. Reject an invalid length or overflow. The two linked bank ends in (16) already hold the same bit. Induction on the ordered exchanges proves that for prescribed valid guesses the message contents are unique. There is no free choice of length, padding, routing or make-up bits. The local guesses occupy only one side of a paired local bank, the other side adding no choice.

In a separate first phase broadcast one branch bit from the local guesses of processor zero, with the same checks in both branches. For bit zero require every remaining free bit outside this forced broadcast and the branch bit to be zero, and accept. This gives exactly one assignment. For bit one perform the preceding checks and deterministic evaluations. On this branch every surviving assignment specifies one admitted history and one assignment of the shared labels. Conversely for each such pair the guessed layouts, short records, lengths, all copies and all messages are uniquely fixed through the local parity tests. The checks on that transcript accept precisely when the product of the local entries equals one. Thus the branch contributes exactly the compressed contraction.

To see the time bound in the machine model, implement all steps as list scans. There are a bounded number of physical phases. The local length-\(n\) input, the used messages, and the static plan have \(O(n)\) bits. Each record gives rise to at most a fixed polynomial in \(H\) subrecords or arithmetic operations. This follows from the \(Q_*\) bounds on the actual dependency lists, fixed motif and refresh data, the \(O(\log H)\) substeps up to fixed factors, and the group size in (15). One can tabulate each layer before the next and use scans for every lookup, avoiding recursion over the full original graph. Each local assignment in (18) is also evaluated with polynomially many operations in \(H\), using hardwired base tables. For any fixed exponent \(a\), \(H^a2^{H^{1/4}}=n^{o(1)}\). In particular expanding per-record lists and loops on an intended transcript uses fewer than \(n^2\) bits of work lists and fewer than \(n^2\) per-record requests in aggregate for large \(n\), before any sorting or lookup scans. Even performing a quadratic comparison scan over such lists for each request, and a complete tape scan per compared bit, stays below \(n^{20}\) transitions for large \(n\). Arithmetic on \(O(H)\)-bit words can use the elementary digit algorithms. This fits the clock \(n^{200}\). A program rejects unless all specified tests complete successfully. On malformed transcripts a timeout also rejects. It suffices that all intended transcripts have the time bound.

Finally choose \(\mathcal D\) by putting **the same fixed program** just described in each prefix with the processor number, parameters and its static plan. Use zero padding. This is possible by (19), the gatherer bound and \(H^{O(1)}=o(A)\). The program may include any of the fixed finite tables, however large, because \(n\) can be taken arbitrarily large after they are fixed. No part of the plan was computed from the values of the symbolic pin bits. When read by the program those bits supply the actual literals, with no recursive program execution. The definition of \(U\) itself has never changed.

On these prefixes, (16) evaluates by its two branches to one plus the compressed contraction. The kernel identities show that this contraction equals the circuit version of (16), which equals (16) by pointwise circuit correctness. Hence
\[
                     Z(\mathcal D)=1+Z(\mathcal D)\quad\text{in }\mathbb F_2,
\]
an impossibility. The assumed sequence (1) cannot exist.

## 7. Quantifiers and the exact eventual comparison

The negation used in (1) was the failure of an eventual strict lower bound for **every** positive exponent. Its contradiction proves the existence of \(\sigma_0,N_0\) in the theorem. In particular the conventional assertion \(\mathsf P\not\subseteq\mathsf{SIZE}(n(\log n)^\sigma)\), where size classes absorb a constant factor, holds for example with \(\sigma=\sigma_0/2\). Equivalently one can shrink the initially chosen exponent throughout the statement.

For fixed integers \(C,R\ge1\), write \(y=\log\log n\). Choose an integer \(J\ge1\) with \(1/J\le\sigma_0\), set \(k=R+1\) and put \(M=\lfloor y/J\rfloor\). When \(y\ge 2Jk\), we have \(M\ge k\) and \(M\ge y/(2J)\). In particular
\[
  2^{\sigma_0 y}\ge2^M\ge\binom{M}{k}
  =\prod_{i=0}^{k-1}\frac{M-i}{k-i}
  \ge (M/k)^k\ge (y/(2Jk))^k .
\]
Each factor is at least \(M/k\) because \(i(M-k)\ge0\). Thus \(y\ge C(2Jk)^k\) suffices for the comparison. Beyond this threshold and \(N_0\),
\[
         C_{B_2}(L_{{\rm joint},n})>n\,2^{\sigma_0 y}
                                           \ge C n y^R .
\]
There is no subtractive remainder or change of language. Taking \(C=R=10^{256}-1\) is one instance. The varying exponent \(1/j\) in (1) allowed the later lengths to absorb all dependence on the fixed earlier width. This proof does not identify an unconditional numerical positive logarithmic exponent.
