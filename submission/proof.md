# A uniform NP language requiring at least \(\frac{2357}{10000} N\sqrt{\log_2 N}\) binary gates

## The theorem

There is a single total language \(L\) with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for all sufficiently large integer bit lengths \(N\),
\[
                 C_{B_2}(L_N)>\frac{2357}{10000}\, N\,(\log_2 N)^{1/2}.       \tag{1}
\]
The model has one output, arbitrary acyclic depth and fan-out, all 16 two-pin truth tables, and exact computation on every argument. It counts each retained gate once, including degenerate gates. Wires, input nodes and output selection are free. The proof allows a different circuit at each length. Witness bits are never circuit inputs.

The central point is to make two tests available by fixing a short program field of genuine input bits. If the first test is cheap even once at a sufficiently large length, it supplies **fixed finite maps** for a computation that would contradict cheap circuits for the second test at all sufficiently large later lengths. A procedure for finding those maps would be unnecessary. The second test verifies computations specified by its ordinary inputs, and the maps appear only inside special inputs in the proof.

The sections of this proof are distributed among the following files. Each argument needed for (1) is included.

* [transfer.md](transfer.md) constructs one NP language from a uniform computation with short field-table queries. It proves that a small circuit for the language gives a circuit at essentially the same size for that computation.
* [geometry.md](geometry.md) proves the finite cost duality for sums of wire maps and the squared convexity needed for comparing graphs.
* [walks.md](walks.md) turns small cyclic-shift circuits into unbounded graph orders with a common finite comparison.
* [compression.md](compression.md) constructs the finite maps, iterates them on networks and bounds the work to produce all local descriptions for one history.
* [diagonal.md](diagonal.md) specifies the uniform computation and shows that those finite maps rule out its small circuits. §§1–2 there define the computation independently of any lower-bound hypotheses.

## What changes in the graph lemma

The NP language and the implication from a common finite graph comparison to a later polynomial-power contradiction are those of Gajesh2007, Yukon submission 71949bec-ddc8-4933-96ca-42263a7ed15f, evaluated revision 6cec711c03c2c0ed2acd857c193e5049b9487b74 (CircuitBreaker PR 1152). Its accompanying note suggests a degree-four triple walk and W tensors. Here walks.md gives a realization and proves the stronger shift threshold. It places a triangle at every cell of a shared circuit. The half-perimeter bound keeps the leading comparison coefficient at \(36c^2\) up to the small scalar balancing cost. In the new recursive graph the reduced walk drifts by \(1/4\) per step. The midpoint heat estimate, the rounding of this walk and explicit accounting for the extra connector in each joining triangle give strict contraction at \(c=2357/10000\). Section 7 restores exactly degree four and the power-of-two interface. All inequalities invoked for this improvement are proved here and in the attached files.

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

The first program ignores the witness. Set \(h=\lceil\log_2 M\rceil\), \(m=\lfloor(M-h)/2\rfloor\). Reject for \(M<4\) or \(m<2\). Read two consecutive \(m\)-bit banks \(x,y\) and the \(h\)-bit unsigned shift \(z\), most significant bit first. Ignore a possible remaining bit. Accept exactly if \(z<m\) and \(x_i=y_{(i+z)\bmod m}\) for each index \(0\le i<m\). A scan with counters implements this in \(O((M+2)^4)\) time even by repeated sweeps. Thus this restriction of \(L_N\) is precisely the shift test for large \(N\), since the empty witness suffices when it accepts. Here \(m\sim N/2\).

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

Suppose (1) fails for arbitrarily large \(N\), and write \(s=C_{B_2}(L_N)\) at each of those lengths. Fixing the program field to the shift program and the possible spare bit to zero gives the shift restriction of walks.md, with \(m\sim N/2\). Constant propagation costs at most one extra gate as proved at the end of transfer.md §4. That extra gate is already included in the count \(g\le s+1\) in walks.md. In particular the topology there is common to all \(m\) settings of the shift. No independence of subcircuits is assumed.

Apply walks.md along this sequence. It chooses **one** shift circuit and gives connected degree-four graphs of unbounded power-of-two orders with a common comparison \(\Gamma<\infty\) on the spaces of geometry.md. By compression.md the comparison gives a finite collection of maps on one sufficiently large graph. Its order is selected after the comparison and the number of initial packing steps have been fixed. No universal numerical upper bound on \(\Gamma\) is used.

It follows by diagonal.md (1) that there is a fixed \(\nu>0\) such that \(C_{B_2}(H_M)>n^{1+\nu}\) at every sufficiently large \(M\). This statement concerns a deterministic computation with mathematical queries. To transfer the conclusion, at each of the original exceptional lengths instead install the second program. Then
\[
        C_{B_2}(B_M)\le s+1\le \frac{2357}{10000} N\sqrt{\log_2 N}+1
                                      \le\lfloor M^{3/2}\rfloor
\]
eventually. By transfer.md (1),
\[
        C_{B_2}(H_M)\le s+2\le \frac{2357}{10000} N\sqrt{\log_2 N}+2.
\]
But \(n=\lfloor(N-\lfloor\sqrt N\rfloor)/2\rfloor\sim N/2\), so the right side is \(o(n^{1+\nu})\) for every fixed \(\nu>0\). Taking a sufficiently late member of the same infinite sequence contradicts the strict lower bound. This proves (1) for all sufficiently large integers, including both parities. Nonuniform choices were used only in the contradiction. Neither the verifier nor its clock depends on the sequence, the chosen graph, the finite maps or \(\nu\).

In particular the eventual bound with coefficient \(2357/10000\), exponent \(1\), logarithmic exponent \(1/2\), iterated-logarithmic exponent zero and zero subtractive remainder holds. Dividing by \(N\) proves the declared projection \(C_{B_2}(L_N)/N\to+\infty\).

## Provenance of the methods

The preceding submission supplies the language, the two restrictions, the contradiction and the arguments reproduced in geometry.md, compression.md, transfer.md and diagonal.md. Its trivalent topology and scalar balancing estimate are adapted in walks.md §§1–2. Those arguments are included for review in full. The following sources of methods are credited by that submission. No theorem from them is taken as an external premise. The statements, variants and proofs needed for this result are in the six proof files.

* The 24 November 2026 source of *Euclidean geometry in the asymptotic spectrum of tensors*, sections on joint convexity of placement, the integral crossing identity and shifted crossing, norm rigidity, nonpositive curvature, fixed wire identities and compression, motivates geometry.md §§2–4 and the packing argument. Here §1 of geometry.md uses a finite log-sum cost and an exposed supporting price. Its extension and limit arguments are included. The crossing proof is over the binary field.
* The same date's *Circuit lower bounds for Hamiltonian cycle and the permanent*, sections on smoothing a walk, logarithmic comparison, the clock gap and contraction, motivates the walk replacement and public computation. The uniform destination argument in *The matrix multiplication exponent is nine fourths*, same date, motivates the shift test. Here walks.md uses a new triangle construction with a truncated walk, and diagonal.md supplies the full trace argument.
* All necessary mathematical steps are supplied in this package. The predecessor is credited for its material, with no assumption about the validity of an earlier review. The decoder here uses a single signed predicate, a rounded density, one independent quadratic anchor and absolute Fourier scores. The public computation checks one physical row layout and sends unpadded private jobs. All claims here concern the explicitly defined NP language.
