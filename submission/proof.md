# A directed walk with a certified cost for a uniform NP language

## The theorem

There is a single total language \(L\) with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for every sufficiently large integer bit length \(N\),
\[
 C_{B_2}(L_N)> c\,N\sqrt{\log_2 N},\qquad
 c=\frac{34221}{100000}        \tag{1}
\]
In particular the declared eventual lower bound holds with zero remainder.

The model has one output, arbitrary acyclic depth and fan-out, all 16 two-pin truth tables, and exact computation on every argument. It counts each retained gate once, including degenerate gates. Wires, input nodes and output selection are free. The proof allows a different circuit at each length. Witness bits are never circuit inputs.

The central point is to make two tests available by fixing a short program field of genuine input bits. If the first test is cheap at arbitrarily large lengths, it supplies **fixed finite maps** for a computation that would contradict cheap circuits for the second test at all sufficiently large later lengths. A procedure for finding those maps would be unnecessary. The second test verifies computations specified by its ordinary inputs, and the maps appear only inside special inputs in the proof.

The sections of this proof are distributed among the following files. Each argument needed for (1) is included.

* [transfer.md](transfer.md) constructs one NP language from a uniform computation with short field-table queries. It proves that a small circuit for the language gives a circuit at essentially the same size for that computation.
* [geometry.md](geometry.md) proves a finite cost duality for sums of wire maps, squared convexity, and a uniform relation between a tuple's minimum total distance to one center and prices of binary arrays.
* [walks.md](walks.md) turns small circuits for shifted truth-table tests into unbounded graph orders with a common finite comparison.
* [compression.md](compression.md) constructs the finite maps, iterates them on networks and bounds the work to produce all local descriptions for one history.
* The trace appendix below specifies the uniform computation and shows that those finite maps rule out its small circuits. §§1–2 there define the computation independently of any lower-bound hypotheses.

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

For the second program, use the data as the input of \(B_M\) of transfer.md §4, substituting \(M\) for the length variable of that file. For the list and final algorithm use the trace appendix §§1–2 with \(n=\lfloor M/2\rfloor\) and \(k=\lfloor M^{1/200}\rfloor\). Reject for \(M<4\) or \(k<2\). All format and size exceptions in those files reject. The program checks the separate witness stream, including its own length bound
\[
                     W_B(M)=(1+(M+2)^{100})(M+2)^{300}\le W(N).
\]
The algorithm uses \(Q_k\) in its mathematical specification. The program has **no oracle**. Its uniform rules implement the bounded transition relation, \(k\) squarings, elimination of endpoints and parity of the padded assignments as proved in the trace appendix §1. Transfer.md §5 supplies the two-copy field representation. All table degree, dependency and generation conditions of transfer.md §1 are thus met. Transfer.md §4 gives the precise verifier behavior on arbitrary parameter records and proves both directions on the restrictions used for the intended computation. Use any one fixed implementation of these deterministic loops for this second program. Different implementations are allowed in the proof because the universal language itself was fully specified before choosing them.

### Fitting the fixed clock

We give generous bounds for implementing this second program. Write \(P=M+2\). Check for excessive witness length by scanning at most \(W_B(M)+1\) bits and endmarkers. All intermediate counters can use \(O(\log P)\) bits. At an active length the field size in transfer.md is at most \(P^{80}\). The two finite-field searches can each use at most \(P^{80}\) candidates and \(P^{80}\) trial divisors with bit-polynomial arithmetic in \(\log P\). Compute them once. The direct gate loops in the trace appendix §1, including the multilinear table conversion, use fewer than \(O(P^{20})\) elementary operations with indexed storage. They just enumerate polynomially many coordinates, states, bit tests and gate pairs, with increasing indices. The final algorithm has its own \(P^{100}\) clock with supplied replies.

There are \(O(P^{102})\) field-value certifications including the preliminary lists, as counted in transfer.md §4. A value uses at most \(4P\) trials on at most \(P^{160}\) bit slots each. To check a slot, enumerate at most \(P^3\) sample occurrences at active lengths, computing the addresses, matching any preliminary label by its list entry, and testing at most one supplied \(M^2\)-bit binary program per slot on those occurrences. Even with full scans of lists of size \(P^3\), gate scans for every predecessor in that program, the hash and polynomial evaluations by ordinary coefficient loops, and all coordinate arithmetic, \(O(P^{30})\) elementary operations per slot suffice. For example each design occurrence uses at most \(P\) coordinates, each indexed among \(O(P^2)\) seed cells, and testing all pointers of one program by scanning its records uses \(O(P^4)\) comparisons. Scores and densities use sums of the slot contributions, and no list of competing polynomials is computed. The larger witness allowance also covers trailing-bit checks. Thus \(O(P^{1000})\) indexed operations and words suffice, including all scans, generation, rejection paths and ordinary arithmetic. These bounds allow reading and rejecting malformed data before any out-of-range size is used as a loop bound.

This implementation can be compiled into the program syntax above with a fixed finite state table. For example, store the indexed words as an addressed list on the work tape, use marked positions encoded in a fixed number of binary cells per track symbol, and implement scans and binary arithmetic by repeated sweeps. There are \(O(P^{1000}\log P)\) symbols. A read, update or arithmetic operation can use at most a quadratic number of moves in this length by bringing each bit of an addressed word to a fixed scratch area and scanning back. Additional input or witness scans fit the same bound. The total is \(O(P^{3100})\) transitions and fewer cells, within \(T(N)\) eventually. All these bounds are for the implementation of the verifier, not for deciding \(Q_k\) by work-tape enumeration. The fixed program therefore accepts every honest accepting stream at the restriction for large \(N\), and longer or malformed streams cannot introduce spurious acceptances. Its restriction gives exactly \(B_M\).

## The all-length implication

Suppose (1) fails. Then there are arbitrarily large integer lengths \(N\) with \(s=C_{B_2}(L_N)\le c N\sqrt{\log_2 N}\). Fixing the program field to the first program and every spare bit to zero leaves the test of walks.md. Constant propagation costs at most one extra gate as proved at the end of transfer.md §4. That extra gate is included in the count \(g\le s+1\) in walks.md. In particular its topology is common to all settings of the shifts and tables. No independence of subcircuits is assumed.

Apply walks.md along this sequence. It gives connected degree-four graphs of unbounded power-of-two orders with a common comparison \(\Gamma<\infty\) on the spaces of geometry.md. By compression.md the comparison gives a finite collection of maps on one sufficiently large graph. Its order is selected after the comparison and the number of initial packing steps have been fixed. No universal numerical upper bound on \(\Gamma\) is used.

It follows by the trace appendix (1) that there is a fixed \(\nu>0\) such that \(C_{B_2}(H_M)>n^{1+\nu}\) at every sufficiently large \(M\). This statement concerns a deterministic computation with mathematical queries. To transfer the conclusion, at each of the original exceptional lengths instead install the second program. Then
\[
        C_{B_2}(B_M)\le s+1\le cN\sqrt{\log_2 N}+1
                                      \le\lfloor M^{3/2}\rfloor
\]
eventually. By transfer.md (1),
\[
        C_{B_2}(H_M)\le s+2\le cN\sqrt{\log_2 N}+2.
\]
But \(n=\lfloor(N-\lfloor\sqrt N\rfloor)/2\rfloor\sim N/2\), so the right side is \(o(n^{1+\nu})\) for every fixed \(\nu>0\). Taking a sufficiently late member of the same infinite sequence contradicts the strict lower bound. This excludes every such sequence and proves (1) over all integer lengths, including both parities. Nonuniform choices were used only in the contradiction. Neither the verifier nor its clock depends on the sequence, the chosen graph, the finite maps or \(\nu\).

Since the coefficient is positive and \(\sqrt{\log_2 N}\) diverges, the declared projection \(C_{B_2}(L_N)/N\to+\infty\) follows.

## Where the coefficient enters

The coefficient in (1) enters only in walks.md. Its first three sections bound dispersion using the prices of truth tables on a common circuit topology. Section 4 constructs the comparison family from an inequality on walks whose destinations have short descriptions. The remaining sections choose a walk on six copies of the original sites. They bound its energy by repeated applications of the variance inequality and bound the description cost by counting short strings in the reduced paths. The full combinatorial reduction and finite recurrences are in walks.md. The file certify.py contains the explicit integer potential and checks all its inequalities with exact arithmetic in one declared computation.

## Prior work and what changes

This proof builds directly on Gajesh2007's Yukon submission
`178005e5-c0fc-4fdc-9e28-f5253906968f` (evaluated commit
`699b68ddb6ab882faeb8dc488a1861a19950d780`). The six-copy orientation,
dyadic inequality and charge recursion are from that work. I also used
the same author's `c5be7884-ceab-4d13-9dcd-64e6bf7cf028` for the common
language and supporting arguments. The graph argument in this proof does
not require a bound for a stopped reversible walk. Neither a positive
nor a negative prior verdict is a premise.

The changes are a nine-stage radial law with added length-one mass,
different orientation weights and code probabilities, and an eleven-letter
state. Instead of relying on a reported maximum over a recursively defined
potential, this proof provides all its coordinates. For the proof any
finite vector satisfying the componentwise inequalities suffices. Its
method of discovery plays no role. The check enumerates the entire state
space, while §§6–8 of walks.md explain why this suffices on arbitrary
graphs and for arbitrarily many steps.

The common construction draws on the 24 November 2026 versions of
*Euclidean geometry in the asymptotic spectrum of tensors* (price geometry
and packing), *Circuit lower bounds for Hamiltonian cycle and the permanent*
(comparison and the clock gap), and *The matrix multiplication exponent
is nine fourths* (price extension and shifted tests), as credited in
`c5be7884`. All needed specialized arguments are included.


# Trace appendix. The fixed trace test and its lower bound

Use \(M\) for the length passed to transfer.md, \(n=\lfloor M/2\rfloor\), and \(k=\lfloor M^{1/200}\rfloor\). This appendix uses local numbering and specifies the algorithm \(H_M\) on \(n\) bits before any choices of graphs, blocks or circuits. It also proves that, **if the graphs of walks.md exist**, some \(\nu>0\) satisfies
\[
                         C_{B_2}(H_M)>n^{1+\nu}                  \tag{1}
\]
for every sufficiently large \(M\). The value of \(\nu\) has no role in the verifier.

## 1. The private Boolean query

Let \(Q_k\) be the following fixed language of \(k\)-bit words. Return zero when \(k<2\). Use big-endian unsigned integers, and put \(l=\lceil\log_2(k+2)\rceil\). Read three \(l\)-bit fields for a nonhalting state count \(1\le v\le k\), a data length \(d\le k\), and an assignment length \(h\le k\). Next read the deterministic transition table defined below, \(d\) bits of data, and require the remainder to be zero. Reject truncation or malformed encodings.

The program has two read-only endmarked tapes for the data and the \(h\)-bit string \(y\), and one work tape of \(k\) cells. Read symbols, in order, are left end, 0, 1, right end. Work symbols are blank, 0, 1. The read heads start at the left ends and the work head at the first cell, with all cells blank. Start in state zero. For each tuple of a state \(0,\ldots,v-1\) and the three scanned symbols in lexicographic order, read a two-bit new work symbol, three two-bit moves in tape order (left, stay, right), and an \(l\)-bit next state. Use zero-based indices with \(v,v+1\) the accept and reject states. Out-of-range entries invalidate the program. Thus the table uses \(48v(8+l)\) bits. A move across a boundary fails. The query is the parity of the \(h\)-bit assignments on which the program accepts within \(2^k\) transitions. Errors and timeouts contribute zero. A fixed interpreter can decide this by enumerating \(y\) with a binary counter and simulating with a \(k+1\)-bit clock, using \(O(k^2)\) space even with separate parsing and tape areas. No such enumeration is undertaken by the NP verifier.

Here is a direct uniform table realization for transfer.md, specifying the query independently of any particular universal interpreter. On Boolean coordinates use the word, a \(k\)-bit \(y\) with the last \(k-h\) positions required zero, and three configuration arrays of \(O(k)\) bits each. Use one-hot head positions on the two \(k+2\) read positions and the \(k\) work positions, two bits per work cell, and \(l\) state bits. An endpoint is legal if all symbols and state codes are in range and each head has exactly one mark within its tape bounds. Construct the Boolean relation of equality or a valid transition between legal endpoints, with halting states admitting no proper transition. The program parse, input range tests, initialization and acceptance tests are ordinary Boolean circuits. To be explicit about uniform bounds, scan all \(k\) possible state rows, testing fields only for states below \(v\). Locations beyond the word can be read as zero with a separate length check. For data access, enumerate the possible \(v\) to locate the start, then select the marked read position. Check each head by a disjunction and pairwise exclusions, select the scanned work symbol by the head bits, select the current table row by equalities of codes, then check each resulting head, cell and state. Binary comparisons and additions can scan bits from one end with a carry or a comparison flag. Even using a separate scan of the word per candidate offset and coordinate, these circuits are generated in polynomial time and have \(O(k^4)\) gates.

Square the relation \(k\) times using a shared intermediate array and OR-elimination of its bits as in transfer.md §5. Check the specified initial and accepting configurations and eliminate the endpoints by OR. Include the parse and padding tests, then eliminate the \(k\) bits of \(y\) one by one by XOR of the restrictions to zero and one. The halting and equality conventions make this exactly the bounded reachability test on each padded assignment. OR only tests existence, so waiting at intermediate vertices creates no multiplicity. The padding gives precisely one word per \(h\)-bit assignment. Convert these Boolean table operations to the field rules by the disjoint copies and coordinate merges of transfer.md §5. There are \(b=O(k)\) field coordinates and \(J=O(k^5)\) stages, within the size bounds of that file. The last table at the query word and all remaining coordinates zero gives the Boolean answer. Use the coordinate of the constant polynomial-basis monomial for that bit.

All constructions here are fixed deterministic loops. Lists may always be generated in increasing index order, Boolean conjunctions and disjunctions folded from left to right starting with their neutral constants, and bits eliminated in coordinate order. Fix the circuit generation once, independently of every lower-bound parameter. The argument works for every such fixed uniform implementation of the specified tests with the stated resource bounds.

## 2. A processor and a deterministic trace test

Return zero if \(n<64\). Put \(w=64\lceil\log_2(n+2)\rceil\). A word consists of \(w\) bits in big-endian order. The \(n\)-bit argument starts with four words \(R,A,u,i\). Require \(R,A,u\) to be powers of two at most \(n\), \(u\ge16\), \(A\le u/16\), and \(0\le i<R\). Next come \(A\) words of a description, followed by the trace fields below and zero padding. Reject malformed fields and lengths that do not fit. The intended interpretation is processor \(i\) of \(R\). Across the processors, processor \(i\)'s description words occupy indices \(i+Rj\), \(0\le j<A\), of a common \(RA\)-word description \(\mathcal D\). A single processor knows only its own fragment.

### Machine checked by the trace

All 16 word registers and the word program counter start at zero, with phase zero, an empty buffer and the padding flag zero. Instructions are five words \((\mathrm{op},x,y,z,b)\), with \(x,y,z<16\). Use consecutive opcodes starting at zero in this order.

* Load immediate \(b\), copy register \(y\), add, subtract, AND, XOR, left shift, right shift, unsigned less than. The last seven operations use registers \(y,z\) in order. Results go to register \(x\). Arithmetic wraps modulo \(2^w\), shifts fill with zero and shifts by at least \(w\) return zero. A comparison returns a bit.
* Load description, load work, store work, store output. Address by the contents of register \(y\), with data in register \(x\). Loads write \(x\) and stores read it. Only bit values are allowed in the output area.
* Jump if register \(x\) is zero to word \(b\), binary choice writing the chosen bit to \(x\), accept, reject.

Ignore unused operands. Unless halting or taking a jump, advance by five words. Reject program-counter overflow, unaligned fetches, out-of-region accesses, invalid opcodes and rejecting halts. Fetch all five words from the description starting at the counter in five consecutive microsteps. Execute in a sixth microstep, with at most one memory access. The four disjoint address regions, numbered in order, are description, work, output and dummy. Work has all \(w\)-bit addresses. The other sizes are \(RA,Ru/16,1\), respectively for description, output and dummy. All are initially zero. The description can be written only during initialization. Dummy accesses are reads of zero at address zero.

Let \(U=Ru\) and \(L=\log_2 U\). There are \(U\) rows numbered \(0,\ldots,U-1\). Each has a single probe.

1. Rows \(0,\ldots,RA-1\) write the description at their row indices.
2. Rows \(RA,\ldots,U-U/16-1\) perform the machine microsteps. The first has the initial state. Require an accepting halt within this interval and thereafter use only canonical padding rows. Nonprobing steps and padding use dummy accesses.
3. The last \(U/16\) rows in order read all output cells starting at zero.

### Row checks

A probe tuple is five words giving region, address, chronological row number, write flag, and value. A fetch probes its indexed description word, and a memory operation probes its specified cell. Only a nonmemory execution or simulation padding uses the dummy read. Each row vector uses \(V=31+5L(L+1)/2\) words. Its fields in order are the 16 pre-step registers, counter, phase from 0 to 5, five-word instruction buffer, padding flag, choice bit, original probe tuple, one probe tuple after every sorting layer, and a current-memory-value word for the sorted row. Initialize all inactive fields to zero and check this convention. In particular the buffer contains only the words already fetched in the current instruction and clears on completing it. The choice bit is zero except at execution of a choice instruction. Simulation padding has padding flag one and no live machine state. The initialization and readout rows have no machine fields, including a zero padding flag.

At every original probe require the row number to equal the chronological index. Require write, padding and choice flags to be bits. Check each row's probe and chronological transition, including the next pre-step state, using the returned read value from its probe. The end of the simulation interval must be padding or an accepting transition. Check initialization data against the corresponding local description words. To check memory globally, sort the original probes by the first three words lexicographically. Check both outputs of every compare-exchange via the supplied tuples. For the final sorted sequence, the preceding current value at a new region-address is zero, and otherwise is that of the preceding row. A read must return it and leave it unchanged. A write sets the new current value to the written value. These tests use adjacent rows and the chronological row numbers in the sorted keys are unique.

The sorting network doubles the span from 2 through \(U\). For a span \(s\) use strides \(s/2,s/4,\ldots,1\), comparing a row to the row obtained by XOR with the stride. Keep the smaller tuple at the smaller row if the bit of value \(s\) in the row number is zero, and reverse otherwise. To verify sorting, threshold the keys at any cut. Compare-exchanges commute with thresholding. At the start of a span, the two halves are sorted in opposite directions by induction. Their binary concatenation has its ones in a cyclic interval. Comparing antipodal positions, the half of minima is all zero if at most half the bits are ones, and otherwise the half of maxima is all one. The other half still has a cyclic interval of ones, by projecting the shorter interval of ones or zeroes to the half-sized cycle. Induction on the remaining strides sorts both halves and hence the span in the prescribed direction. This proves the sort on every threshold and thus on the original keys. It uses \(L(L+1)/2\) layers.

### Pairing the rows

Processor \(i\) checks its rows \(i+Rj\), \(0\le j<u\). Use the distinct nonzero XOR masks consisting of the \(L\) one-bit masks and the \(L\) suffixes of ones. There are \(2L-1\) since they intersect just at 1. This covers each comparison and the XOR between any two consecutive rows. For each local row in order allocate two local copies of its whole vector, then a send and a receive vector for every mask in increasing order. Check equality of both local copies and all sends. Use the receives as the necessary neighboring vectors when doing the checks above. A receive not needed for a check can be ignored. The local trace thus uses exactly \(4LuVw\) bits. The last output reads at this processor yield \(u/16\) bits in order, corresponding to output addresses \(i+Rj\) for \(0\le j<u/16\).

For the proof below, pair the two local copies bitwise. For mask \(s\) pair a send from row \(i+Rj\) with the corresponding receive at processor and local row
\[
                i\mathbin{\rm xor}(s\bmod R),\qquad
                j\mathbin{\rm xor}\lfloor s/R\rfloor.
\]
All trace bits are paired exactly once. Each pair is between **distinct local slot types**, joined across processors by a fixed XOR independent of the processor number. This holds for chronological carries too, since all masks always have slots. Any needed slot and its mate can be indexed in \(\log^{O(1)}n\) bit operations. Pairing is used only in the proof. The function on an individual argument does the local checks on the fields it is given.

### Jobs and correctness

In the \(u/16\) output bits of this processor parse a sequence of jobs. Each starts with a one bit, then a \(w\)-bit length and that many bits. A zero in place of the start marker means the entire remaining suffix must be zero. Empty lists and exact end of field are valid. Reject truncation or a length exceeding \(k\). Pad each job on the right with zero bits to length \(k\) **here**, and require \(Q_k=1\) on each padded word. Return one if and only if all checks pass. This is \(H_M\). It has a fixed polynomial running time with table replies, even if each access to a word is a full rescan. For example take \(R_{\rm time}(M)=(M+2)^{100}\) in transfer.md for the final algorithm, using direct loops on positions, rows, layers, masks and word bits, with a rejecting timeout. Each dimension is at most \(O((M+2)^2)\), each row has \(O(\log^2(M+2))\) words, and indexed reads can use linear scans. There are at most \(n\) calls, each writing at most \(O(M)\) bits of address at active lengths. School arithmetic and these loops take less than this clock eventually.

For fixed compatible headers and description fragments, summing over the pairs means using one bit variable per pair. Before the job checks, a successful global assignment is exactly an accepting public machine path with its unique trace. Indeed the pairs and equality tests force all copies of every row, including unused receives. The sort is deterministic on the probe keys. The sorted recursion forces every read to see precisely the last preceding write or zero. Induction in time therefore forces the genuine computation given just its actual choice bits. The forced padding prevents multiplicities on halts. Conversely every path meeting the clock and accepting fills all row data, current values, messages and otherwise unused fields uniquely. A malformed list of jobs gives the path weight zero. For a well-formed list, the job checks make its weight over \(\mathbb F_2\) the product of the stated query bits, including the empty product one.
## 3. Closing a hypothetical circuit

Assume the hypothesis for (1). Fix the parameters \(b_0,C_2\) and all finite maps from compression.md. Choose the following auxiliary numbers, used only to construct a special description for the contradiction:
\[
 \sigma=1/200,\quad \beta=\sigma/32,\quad
 D_0=\max(1,b_0,\lceil\log_2 C_2\rceil),\quad
 \alpha=\beta/(1024D_0),\quad \nu=\alpha/4 .
\]
At every sufficiently large \(M\), use
\[
 \begin{split}
     t&=\lceil\alpha\log_2 n\rceil,\qquad
     B_0=2^{\lfloor\beta\log_2 n\rfloor},\qquad R=B_0\,2^{b_0t},\\
     A&=2^{\lfloor(1-\beta/2)\log_2 n\rfloor},\qquad
     u=2^{\lfloor(1-\alpha/4)\log_2 n\rfloor}.
 \end{split}
\]
The letter \(B_0\) here denotes a bundle size. These are integer sizes obtainable by comparisons of powers. They can equally be supplied in the description. We have
\[
  R=O(n^{\beta+\beta/1024}),\quad C_2^t=O(n^{\beta/1024}),
     \quad A=o(u),\quad u\log^{O(1)}n=o(n).
\]
Hence the layout of §2 fits the \(n\) bits of each processor, including all word factors.

Suppose one circuit of size \(s\le n^{1+\nu}\) computes \(H_M\) exactly. Its topological description with both pins of every gate, the truth tables and the output pointer takes \(O(n+s)\) words. Description capacity \(RA=\Omega(n^{1+\beta/2})\) words suffices for this circuit, the fixed program below and the parameters, since \(\nu<\beta/2\). Place the fixed instructions at the start, data following them at known locations, with zero filler. Code can access its own constants and data by description loads. The description does not contain the results of any queries.

For any such \(\mathcal D\), fix the \(R\) input fragments, headers and zero padding as in §2, leaving exactly the paired variables. For the argument \(x_i\) at processor \(i\), set
\[
              Z(\mathcal D)=\sum_{\text{paired bits}}
                                        \prod_{i=0}^{R-1} H_M(x_i)
                                \quad\text{in }\mathbb F_2.        \tag{2}
\]
First substitute the supposed circuit at each processor. A gate is its truth relation on three bit arguments. As in walks.md §1 give every use its own edge via equality trees, and attach a unary accepting pin. Give each input coordinate its own site even if unused. A used input is an equality between its supplied bit and its signal. An unused input terminates at an all-ones unary array, so free assignments still have exactly the weight in (2). Terminate unused gate outputs the same way. Accept a direct circuit input by attaching the accepting pin to that use. A constant output can be realized by one additional gate. Fixed inputs, including padding, use separate literal pins. Paired arguments are joined between their distinct sites. This is a trivalent network on \(O(n+s)\) site types per processor. Acyclic evaluation gives one consistent internal assignment before the output test. Thus the closed value is exactly (2), without any claim of additivity of circuit size.

Combine the low \(\log_2 B_0\) bits of the processor index into a bundle at every site type, leaving \(b_0t\) binary lane coordinates. An internal edge has no shift. Every paired edge has a fixed XOR by §2, whose low part is a permutation within one bundle absorbed at one endpoint and whose high part is a lane displacement. The initial factors are therefore repeated truth relations or pins, with possible permutations. Orient each undirected edge in one direction and add the opposite arc at width zero. There are no base loops because every paired edge joins distinct slot types and all internal edges use distinct site occurrences. If needed subdivide an edge by an equality. To pad every vertex to \(d_0\) in both directions, add a disjoint copy of the base with all widths zero and all factors one. Join each vertex to its copy by as many opposite zero pairs as its deficit. This preserves the value and gives
\[
                P_0=O((n+s)R/B_0),\qquad W_0=B_0.
\]

One program can form this network from its description without visiting \(Rn\) individual bits. Read the circuit using one record per gate and build its lists of uses by linked records or prefix counts. There are at most \(2s+1\) consumers apart from terminations. Use the slot formulas of §2 to generate the paired edges once per coordinate, then instantiate the \(R/B_0\) high lanes. Repeated factors and the fixed zero bundles have constant-size tags and width or XOR fields. The headers and description pins use \(O(R(A+1)w)\) varying literal bits in total, obtainable by indexed reads, including reads of the very program words. These values do not change the pairing or the topology. Indices for the given sizes and arrays need \(O(\log n)\) bits.

## 4. A program with two branches

The fixed public program starts with one binary choice. One branch accepts without writing anything. On the other branch it constructs the network just described, computes a history of \(t\) blocks by compression.md §§3–8, guesses every final shared bit once, and writes one private job per terminal. Reject invalid outer choices. There is one successful public path before the job tests for each admitted history and final labeling. In particular all global layout decisions are deterministic functions of the outer tuples. There is no guess of the internal selector strings except as prescribed shared or local variables.

A job gives the program from §1 that tests one local assignment, a flattened terminal description with the required literal and final-argument bits, and the exact number \(h\) of independent hidden bits. The latter is computed by summing lengths, with one range per variable, without writing the assignment. The fixed finite tables of the block may be built into this program. Its number of states is fixed before \(M\) grows. In the \(l\)-bit state encoding it uses \(O(\log(k+2))\) bits up to a fixed factor. Enumerate fields and masks in the same canonical order at both ends of each wire. Local tests are exactly those of compression.md §8. The two demand arguments of an old wire that are locally summed independently are distinct variables. A shared supply between two local roles at one host uses a single variable. Repeated uses read the same variable. A single work tape suffices, using scans over the data tape, the assignment and the workspace and binary counters for the records. If a fixed number of tracks are wanted, represent them by consecutive fixed-size strings on the work tape and scan for their head positions. This changes time by a polynomial factor and space by a constant factor. Hence \(Q_k\) gives exactly the local contraction, provided the following size checks hold.

With \(H\) as in compression.md §8 we have \(H=O(\log n)\). The job length before final zero padding, hidden assignment length and all charged operand widths together are bounded by
\[
          O\big(C_2^{2t}(B_0+1)\log^{O(1)}n\big)
              =O(n^{\beta+2\beta/1024}\log^{O(1)}n)=o(n^{2\beta}).
\]
Even the quadratic space bound in §8 of that file is \(o(n^{4\beta})\), which fits \(k\) since \(4\beta<\sigma\). The running time of the private program on one assignment is polynomial in \(n\), hence below \(2^k\) eventually. Every needed state count and length field fits. All these bounds are uniform over admitted histories for the fixed block.

Only the unpadded job, with its start bit and word length, is written by the public computation. One may first scan the records to determine lengths and then emit the records. The total work counting every written bit and every choice is at most
\[
       O\left(\left(C_2^t P_0+RA+2^{-t}P_0(B_0+1)\right)
                                      \log^{O(1)}n\right).         \tag{3}
\]
Indeed the first term covers all topology, history, record and job-header work by compression.md §8. The second pays for all varying literal data, since each old factor has one terminal and \(A\ge1\). The third pays for the final labels, including both end copies, by (19) of that file. Internal computations such as repeating a fixed template according to a width, scanning the selector or checking all bits of a bundled gate take place inside the private test. The private interpreter can reconstruct all such repetitions from its records.

Divide (3) by \(R\). The three resulting powers, before logarithmic factors, have exponents at most
\[
                1+\nu-\beta+\beta/1024,\qquad
                1-\beta/2,\qquad 1+\nu-\alpha.
\]
All are strictly below \(1-\alpha/4\). Therefore (3) is \(o(Ru)\). Pack successive whole jobs greedily into output blocks of \(u/16\) bits, each block assigned to one processor. Each job has length \(o(u)\), so every closed block before the last is at least half full. The total number of blocks used is \(o(R)+1\le R\) eventually. Write bit \(j\) of block \(i\) to address \(i+Rj\) as in §2. Unwritten bits are zero. In particular there is no public charge of \(k\) bits per job.

For precision concerning the RAM, all steps described use fixed loops, bit operations, bounded finite tables, binary integer operations and indexed reads and writes. Fixed code, including an arbitrary finite table, can be compiled to finitely many instructions before choosing the later length. Any needed extra registers can be stored at fixed work addresses. Integer multiplication, comparisons on several words, interval intersections, shifts, division with remainder and integer square-root comparisons can be implemented by scans and elementary binary algorithms in \(\log^{O(1)} n\) instructions on the \(O(\log n)\)-bit record numbers. The constants in these bit lengths can depend on the block. Such data can occupy several words. Addresses index actual records, not the values represented by multiword lengths. The construction uses at most (3) times a fixed polynomial in \(\log n\) work cells, plus its input and output regions. Consecutive arrays and the explicit low-dimensional indices of compression.md §8 fit the \(w\)-bit address space, since \(Ru\le n^2\), even after any fixed factor and these logarithms. The fixed program need not contain \(n,M\) or a circuit in its instruction stream. These are read as data. This implements the stated procedure on the instruction set in §2. Even with instruction fetches the \(o(Ru)\) microsteps fit in the simulation interval of length \(Ru-RA-Ru/16\). These estimates apply on all admitted branches. An error or timeout produces no accepting path.

## 5. Contradiction at each length

Install this program, the hypothesized circuit and the parameters in a single \(\mathcal D\) as in §3. This uses the same word layout the program will read in forming the literal pins. It only copies literals of its description as data. No recursive call to \(H_M\) or to a circuit for the transfer language occurs in the program.

Evaluate (2) by the trace interpretation of §2. The silent branch contributes exactly one because its unique trace has all output lists empty. On the other branch sum over histories and final labels. For each one the product of all the processor tests is the product of the local contraction values returned by the private queries. By repeated (18) of compression.md this branch contributes exactly the contraction in §3. By the assumed circuit correctness on **every** \(n\)-bit argument, that contraction is (2) itself. We have proved
\[
                       Z(\mathcal D)=1+Z(\mathcal D)
                                  \qquad\text{in }\mathbb F_2 ,
\]
which is impossible. This proves (1). The argument used only the existence of a sufficiently small circuit at the very length being contradicted. Every threshold after fixing the finite block is independent of which circuit at that length was proposed.
