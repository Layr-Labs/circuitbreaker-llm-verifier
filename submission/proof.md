# A uniform NP language with an eventual coefficient above one third

**Attribution.** This construction and proof are due to **Gajesh2007** (submission 345f34cf, coefficient \((1+2^{-68})/3\)); this package is an adversarially audited correction of that proof, strengthened only by re-optimizing the constants in walks.md §§5–8 (entropy-variance bounds and walk parameters) to coefficient \((1+2^{-56})/3\); no new construction is claimed. In particular the trace specification of diagonal.md §2 now gives a complete probe table: initialization rows write the description, fetch rows read it, execution rows probe exactly the instruction's access (dummy only when there is none), padding rows probe dummy reads, and readout rows read the output. An earlier correction erroneously also called the initialization and readout probes dummy; that statement was inconsistent — those rows cannot both perform their access and be dummy reads — and is withdrawn. The repairs formerly listed in an appendix are now integrated at their locations in the body files; a one-line changelog is at the end.

**Roadmap.** Assume cheap circuits at arbitrarily large lengths. Pinning program P1 gives cheap shifted-table tests; geometry (duality, squared convexity, center cost) and walks (barycenter, correlated joins) force degree-four graphs of unbounded order with one common comparison \(\Gamma\); compression turns \(\Gamma\) into fixed finite maps in one block; diagonal then gives \(C_{B_2}(H_M)>n^{1+\nu}\) for all large \(M\); transfer plus pinning P2 at a late cheap length gives \(C_{B_2}(H_M)\le s+2=o(n^{1+\nu})\), a contradiction.

**Quantifiers.** \(L\), both programs and \(H_M\) are fixed first; then \(c,\rho,A,k,\epsilon,t,b\) (walks §5); \(\Gamma\) is common to unbounded orders; the block and its finite maps are fixed before \(\nu\); thresholds depend on the block, never on \(M\) or on a proposed circuit. Finite maps occur only inside special inputs in the proof, never in \(L\).

**Constants.** Only walks §5 is razor-thin and it is inert: its parameters are chosen after \(c,\rho\) and before any limit, and no \(o(1)\) is ever compared with \(2^{-112}\) (the exact slack there is \(1-(3c)^2(1-\rho)=3\cdot2^{-112}+2^{-167}\) with \(\rho=2^{-55}\)). Every walks §§6–8 margin is a fixed positive constant: \(p\ge0.9799\) (exact DP value \(0.979933\ldots\)), \(\operatorname{Var}(D_{224})<147.76\), segment entropy \(<5.652\), exterior entropy \(<35.42\), (24) excess \(<8021.22<8022\), \(\eta<0.0114\), §8 increment margin \(>0.09\), and \(E_R(z)<8191\le A_{40}\). These are exact integer-DP and elementary checks. The clock bound below is an estimate with exponent slack \(O(P^{3100})\) against \((N+2)^{10000}\).

**\(B_2\) conventions** (stated once, used at both pinnings): one output, all 16 two-pin truth tables, degenerate gates and repeated pins counted as retained gates with consistent pin values, constant output realized by at most one extra gate, wires/input nodes/output selection free; restriction by pinning input bits costs at most one extra gate in total, as proved at the end of transfer.md §4.

## The theorem

There is a single total language \(L\) with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for every sufficiently large integer bit length \(N\),
\[
 C_{B_2}(L_N)> c\,N\sqrt{\log_2 N},\qquad
 c=\frac{1+2^{-56}}{3}
   =\frac{72057594037927937}{216172782113783808}.        \tag{1}
\]
In particular the declared eventual lower bound holds with zero remainder.

The model has one output, arbitrary acyclic depth and fan-out, all 16 two-pin truth tables, and exact computation on every argument. It counts each retained gate once, including degenerate gates. Wires, input nodes and output selection are free. The proof allows a different circuit at each length. Witness bits are never circuit inputs.

The central point is to make two tests available by fixing a short program field of genuine input bits. If the first test is cheap at arbitrarily large lengths, it supplies **fixed finite maps** for a computation that would contradict cheap circuits for the second test at all sufficiently large later lengths. A procedure for finding those maps would be unnecessary. The second test verifies computations specified by its ordinary inputs, and the maps appear only inside special inputs in the proof.

The sections of this proof are distributed among the following files. Each argument needed for (1) is included.

* [transfer.md](transfer.md) constructs one NP language from a uniform computation with short field-table queries. It proves that a small circuit for the language gives a circuit at essentially the same size for that computation.
* [geometry.md](geometry.md) proves a finite cost duality for sums of wire maps, squared convexity, and a uniform relation between a tuple's minimum total distance to one center and prices of binary arrays.
* [walks.md](walks.md) turns small circuits for shifted truth-table tests into unbounded graph orders with a common finite comparison.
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

Taking just \(c=1/4\) already gives the declared projection \(C_{B_2}(L_N)/N\to+\infty\).

## Provenance (non-load-bearing; no external theorem is used)

For attribution only, the following are the sources of the constructions as supplied in the research workspace. No theorem from them is taken as an external premise. The statements, variants and proofs needed for this result are in the six proof files.

* The 24 November 2026 source of *Euclidean geometry in the asymptotic spectrum of tensors*, sections on joint convexity of placement, the integral crossing identity and shifted crossing, norm rigidity, nonpositive curvature, fixed wire identities and compression, motivates geometry.md §§2–4 and the packing argument. Here §1 of geometry.md uses a finite log-sum cost and an exposed supporting price. Its extension and limit arguments are included. The crossing proof is over the binary field.
* The same date's *Circuit lower bounds for Hamiltonian cycle and the permanent*, sections on smoothing a walk, logarithmic comparison, the clock gap and contraction, motivates the walk replacement and public computation. The uniform destination argument in *The matrix multiplication exponent is nine fourths*, same date, motivates the shift test. The price extension section of the latter manuscript motivated the one-site extension and uniform limit proof of geometry.md §5. Walks.md uses a replacement construction with truncation by the probability and support of each sequence of walk choices and diagonal.md gives the full trace argument.
* Earlier working drafts in this line of development—on elementary packing, deterministic distributed diagonalization, and short-query NP transfer—informed the exposition. The decoder here uses a single signed predicate, a rounded density, one independent quadratic anchor and absolute Fourier scores. The public computation checks one physical row layout and sends unpadded private jobs. All claims here concern the explicitly defined NP language.
* This proof strengthens our earlier coefficient \(1/5\) construction and its edge-site, triangle, and labeled-walk argument. Here independent table choices on the same circuit topology lower-bound the mean cost of a common center for several random points. The estimate in walks.md §3 uses those costs directly to bound squared dispersion around the barycenter. This version proves a simultaneous price extension by optimizing closures on one new site, uses separate control tables repeated across disjoint chunks, and applies a clipped geodesic update for the empirical center.
* In walks.md §§4–8 the proof combines this price estimate with correlated choices of reduced paths. The replacement argument in §4 uses a separate matching and doubly stochastic branches. The joins in §6 impose an affine equation on labels. Conditional variances in §§7–8 turn the saving into the explicit strict gain over one third.

## Changelog of audit repairs (all integrated in the body)

Attribution: construction/proof Gajesh2007, submission 345f34cf.

1. Compression §1: first price-witnessing choice, not arbitrary (counterexample in audit); deterministic selection also makes selector decoding well-defined.
2. Diagonal §2: complete probe table — initialization writes description, fetch reads description at pc+phase, execution probes exactly the instruction access or dummy if none, padding dummy, readout reads output. (Withdraws the inconsistent earlier statement that initialization/readout probes were dummy.)
3. Geometry §1: edge bound via \(d\in Q\), \(d_{AB}\le g(e_{AB})\le l_{AB}\); small-\(n_j\) bound in (2); Hahn–Banach sign/\(x=0\)/uniqueness lines.
4. Geometry §2: midpoint-label closure for every label pair; rounding carried as a separate additive term; spare-bit invariants.
5. Geometry §3: \(Y_I\) entrywise between finite-energy states; contraction identity in characteristic two with expansion domain; triangular order within equal cardinality; block indexing by cardinality/energies.
6. Geometry §4: sector lemma for arbitrary ray speeds \(A,B\); triangle-equality identification; seminorm base-shift independence; (9) from (8).
7. Geometry §5: old-leg projection and \(u_i\ge0\); sum relation via \(n\to nm\); nested relation-closed exhaustion; soft-max monotonicity in \(\lambda\); dyadic convexity of \(Z\); interface statement for (10)/(11). Walks §4 negation quantifiers; §7 \(H\)-iterate displacement via \(q\)-monotonicity.
8. Transfer: preliminary list excludes the distinguished occurrence; encoding orders/widths/invalid-reject conventions; active-length threshold; §5 padding \(\ell\ge k\); label-source indexing.
9. Compression §1 finite-neighborhood witness lemma (strict widths, branch cost, pinning positions, selector decoding); §2 \(V=[C,N]_{1/3}\) explicit; §5 \(C_0/p\) rescaling and relative-key slot-order/topology lemma with layout-graph history dependence; §8 record schema, fixed field lengths, length-prefixed guess fields.
10. Diagonal §§3–4: description layout/offsets and circuit encoding in fixed lexicographic order; RAM compilation by a fixed finite program with the stated work bound.
11. Walks §§5–8 constants re-optimized: \(c=(1+2^{-56})/3\), \(\rho=2^{-55}\), walk parameters \(n=224\), \(q=2^{17}\), \(h=40\), \(T=2^{54}\), with entropy-variance bounds replacing the crude entropy estimates; all downstream margins rechecked exactly. Diagonal §2: padding flag pinned to one exactly on padding rows.
