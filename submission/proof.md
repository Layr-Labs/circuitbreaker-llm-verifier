# A uniform NP language with an eventual coefficient of 0.35160125

## The theorem

There is a single total language \(L\) with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for every sufficiently large integer bit length \(N\),
\[
 C_{B_2}(L_N)> c\,N\sqrt{\log_2 N},\qquad
 c=\frac{281281}{800000}=0.35160125. \tag{T}
\]
In particular the declared eventual lower bound holds with zero remainder.

The model has one output, arbitrary acyclic depth and fan-out, all 16 two-pin truth tables, and exact computation on every argument. It counts each retained gate once, including degenerate gates. Wires, input nodes and output selection are free. The proof allows a different circuit at each length. Witness bits are never circuit inputs.

The central point is to make two tests available by fixing a short program field of genuine input bits. If the first test is cheap at arbitrarily large lengths, it supplies **fixed finite maps** for a computation that would contradict cheap circuits for the second test at all sufficiently large later lengths. A procedure for finding those maps would be unnecessary. The second test verifies computations specified by its ordinary inputs, and the maps appear only inside special inputs in the proof.

The sections of this proof are distributed among the following files. Each argument needed for (T) is included.

* [transfer.md](transfer.md) constructs one NP language from a uniform computation with short field-table queries. It proves that a small circuit for the language gives a circuit at essentially the same size for that computation.
* [geometry.md](geometry.md) proves a finite cost duality for sums of wire maps, squared convexity, and a uniform relation between a tuple's minimum total distance to one center and prices of binary arrays.
* [walks.md](walks.md), together with the powers and coding sections below, turns small circuits for shifted truth-table tests into unbounded graph orders with a common finite comparison.
* [compression.md](compression.md) constructs the finite maps, iterates them on networks and bounds the work to produce all local descriptions for one history.
* The diagonal computation at the end of this file specifies the uniform computation and shows that those finite maps rule out its small circuits. §§1–2 there define the computation independently of any lower-bound hypotheses.

**Prior work.** We build on Gajesh2007 (`c5be7884`, `9ed791f5`, `1effe20e`), dadon (`2161eab0`, `68bffdff`), and our four- and five-turn fits (`29a1e5ad`, `332d9bf5`). We use our sign-stretch estimate (`56edbd45`), following carni-ships (`c676cea0`) on excess length. Here a pointwise floor and a normalization bound sharpen the entropy estimate. All proofs are included.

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

For the second program, use the data as the input of \(B_M\) of transfer.md §4, substituting \(M\) for the length variable of that file. For the list and final algorithm use §§1–2 of the diagonal computation below with \(n=\lfloor M/2\rfloor\) and \(k=\lfloor M^{1/200}\rfloor\). Reject for \(M<4\) or \(k<2\). All format and size exceptions in those specifications reject. The program checks the separate witness stream, including its own length bound
\[
 W_B(M)=(1+(M+2)^{100})(M+2)^{300}\le W(N).
\]
The algorithm uses \(Q_k\) in its mathematical specification. The program has **no oracle**. Its uniform rules implement the bounded transition relation, \(k\) squarings, elimination of endpoints and parity of the padded assignments as proved in §1 of the diagonal computation below. Section 5 of transfer.md supplies the two-copy field representation. All table degree, dependency and generation conditions of transfer.md §1 are thus met. Section 4 of transfer.md gives the precise verifier behavior on arbitrary parameter records and proves both directions on the restrictions used for the intended computation. Use any one fixed implementation of these deterministic loops for this second program. Different implementations are allowed in the proof because the universal language itself was fully specified before choosing them.

### Fitting the fixed clock

We give generous bounds for implementing this second program. Write \(P=M+2\). Check for excessive witness length by scanning at most \(W_B(M)+1\) bits and endmarkers. All intermediate counters can use \(O(\log P)\) bits. At an active length the field size in transfer.md is at most \(P^{80}\). The two finite-field searches can each use at most \(P^{80}\) candidates and \(P^{80}\) trial divisors with bit-polynomial arithmetic in \(\log P\). Compute them once. The direct gate loops in §1 of the diagonal computation below, including the multilinear table conversion, use fewer than \(O(P^{20})\) elementary operations with indexed storage. They just enumerate polynomially many coordinates, states, bit tests and gate pairs, with increasing indices. The final algorithm has its own \(P^{100}\) clock with supplied replies.

There are \(O(P^{102})\) field-value certifications including the preliminary lists, as counted in transfer.md §4. A value uses at most \(4P\) trials on at most \(P^{160}\) bit slots each. To check a slot, enumerate at most \(P^3\) sample occurrences at active lengths, computing the addresses, matching any preliminary label by its list entry, and testing at most one supplied \(M^2\)-bit binary program per slot on those occurrences. Even with full scans of lists of size \(P^3\), gate scans for every predecessor in that program, the hash and polynomial evaluations by ordinary coefficient loops, and all coordinate arithmetic, \(O(P^{30})\) elementary operations per slot suffice. For example each design occurrence uses at most \(P\) coordinates, each indexed among \(O(P^2)\) seed cells, and testing all pointers of one program by scanning its records uses \(O(P^4)\) comparisons. Scores and densities use sums of the slot contributions, and no list of competing polynomials is computed. The larger witness allowance also covers trailing-bit checks. Thus \(O(P^{1000})\) indexed operations and words suffice, including all scans, generation, rejection paths and ordinary arithmetic. These bounds allow reading and rejecting malformed data before any out-of-range size is used as a loop bound.

This implementation can be compiled into the program syntax above with a fixed finite state table. For example, store the indexed words as an addressed list on the work tape, use marked positions encoded in a fixed number of binary cells per track symbol, and implement scans and binary arithmetic by repeated sweeps. There are \(O(P^{1000}\log P)\) symbols. A read, update or arithmetic operation can use at most a quadratic number of moves in this length by bringing each bit of an addressed word to a fixed scratch area and scanning back. Additional input or witness scans fit the same bound. The total is \(O(P^{3100})\) transitions and fewer cells, within \(T(N)\) eventually. All these bounds are for the implementation of the verifier, not for deciding \(Q_k\) by work-tape enumeration. The fixed program therefore accepts every honest accepting stream at the restriction for large \(N\), and longer or malformed streams cannot introduce spurious acceptances. Its restriction gives exactly \(B_M\).

## The all-length implication

Suppose (T) fails. Then there are arbitrarily large integer lengths \(N\) with \(s=C_{B_2}(L_N)\le c N\sqrt{\log_2 N}\). Fixing the program field to the first program and every spare bit to zero leaves the test of walks.md. Constant propagation costs at most one extra gate as proved at the end of transfer.md §4. That extra gate is included in the count \(g\le s+1\) in walks.md. In particular its topology is common to all settings of the shifts and tables. No independence of subcircuits is assumed.

Apply walks.md along this sequence. It gives connected degree-four graphs of unbounded power-of-two orders with a common comparison \(\Gamma<\infty\) on the spaces of geometry.md. By compression.md the comparison gives a finite collection of maps on one sufficiently large graph. Its order is selected after the comparison and the number of initial packing steps have been fixed. No universal numerical upper bound on \(\Gamma\) is used.

It follows by equation (1) of the diagonal computation below that there is a fixed \(\nu>0\) such that \(C_{B_2}(H_M)>n^{1+\nu}\) at every sufficiently large \(M\). This statement concerns a deterministic computation with mathematical queries. To transfer the conclusion, at each of the original exceptional lengths instead install the second program. Then
\[
 C_{B_2}(B_M)\le s+1\le cN\sqrt{\log_2 N}+1
 \le\lfloor M^{3/2}\rfloor
\]
eventually. By transfer.md (1),
\[
 C_{B_2}(H_M)\le s+2\le cN\sqrt{\log_2 N}+2.
\]
But \(n=\lfloor(N-\lfloor\sqrt N\rfloor)/2\rfloor\sim N/2\), so the right side is \(o(n^{1+\nu})\) for every fixed \(\nu>0\). Taking a sufficiently late member of the same infinite sequence contradicts the strict lower bound. This excludes every such sequence and proves (T) over all integer lengths, including both parities. Nonuniform choices were used only in the contradiction. Neither the verifier nor its clock depends on the sequence, the chosen graph, the finite maps or \(\nu\).

As \(c\sqrt{\log_2 N}\to+\infty\), this also proves the declared projection \(C_{B_2}(L_N)/N\to+\infty\).

## Where the coefficient enters

Section 5 of walks.md transfers the circuit bound to physical two-step energy. Its §6
uses a weighted trace to lower-bound a variance. The directed excursions
have a different length law, chosen so the ten norm coefficients in the
radial-penalty cone inequality pay for that same variance. A nonnegative mixture of single
excursions cancels the projected distance term. We amplify the resulting
bound here, price the runs, and conclude using the rigorous entropy estimate
in walks.md §7. The registered experiment `certify.py` checks the finite
arithmetic in geometry.md §7 and walks.md §§6–7. All terminating decimals
used as parameters or certified bounds are exact.

## Powers and finite rational branches

Use walks.md §§5–6 in the original distance units, assuming there
is no comparison family. For dyadic \(s\ge2\) sample \(s/2\)
independent blocks of \(D\) with the indicated adjustment.
Write \(Q_s\) for the symmetric part of \(D^{s/2}\) and \(D_s\)
for its projection to physical vertices by starting with uniform
frames and forgetting the terminal frames. We count two nominal
excursions per block even when a single excursion is used.
For every eligible \(x^0\) of walks.md §5, with \(s\) fixed as
graph order grows, we will have
\[
 L E_{D_s}(x^0)\ge 4s\gamma G-o(1),\qquad
 G=t\kappa g. \tag{A1}
\]

### A sampling bound

Draw two lengths \(n,m\) independently with law \(\pi_j\) of walks.md §6.
Use the following nonnegative rational weights conditional on the lengths,
normalizing only after averaging over the lengths.

* Draw labeled excursions independently at those lengths. Multiply by one
  on a mismatch and \(1-3(\beta+\chi)\) on a match and apply the matched-pair
  adjustment of walks.md §6.
* Draw an overlap class by the table there. For positive resulting radius
  \(j\) draw a fresh \(T_j\) excursion with weight
  \(\chi+a_n a_m(z+h\sigma+F)/\rho^2\). For radius zero use weight zero.

The mean total weight is \(1/t\), so normalization gives exactly \(D\).
For a tuple of \(s\) input lengths \(n_1,\ldots,n_s\), put
\(B_s=2\sum_{\ell=1}^s(n_\ell+1)\). Under the independent law of these
lengths, denoted by subscript zero, this has finite second moment because
\(\pi_j\) has a geometric tail. Fix the entire tuple. Before normalization
the first alternative has density at most four relative to independent
uniform labeled paths of the indicated lengths with fair first signs.
The color strings retain their original weights or smaller and there
are four possible sign pairs per pair of strings, even after adjustment.
The second alternative has density at most \(2(\chi+2b_*)\) relative to
drawing the class and using a uniform labeled path of its length with
fair first sign, or the identity for zero. Indeed \(a_n,a_m\le1\) and
\(z+h\sigma+F\le z+h+f_*<2h\), so the weight is at most \(\chi+2b_*\),
and \(T_j\) has density at most two relative to a fair first sign.

The uniform choices project from every extra frame to uniform core paths.
At any specified length these are mixtures of original color words
independent of the initial physical vertex and first frame, as proved in
walks.md §6. A single length \(j\le n+m\) uses \(2(j+1)\) original steps.
Every product therefore uses at most \(B_s\) steps. By the fixed-word
estimate of walks.md §5, on copies of \(x^0\) the contribution to energy
from any event \(\mathcal A\) on the length tuple is at most
\[
 C_s\,\mathbb E_0[B_s^2{\bf1}_{\mathcal A}] E_1(x^0),
 \qquad C_s=[t(4+2(\chi+2b_*))]^{s/2}.
\]
This follows by summing the two density bounds independently at every
block. The normalized probability of the event is at most
\(C_s\Pr_0(\mathcal A)\).

### Doubling

In particular \(E_{Q_s}(y)=o(1)\) for every \(y\) within \(o(1)\)
in root mean square of the copied \(x^0\), by the preceding bound
on copies and double stochasticity. We prove (A1) at the level
of \(Q_s\) on every such \(y\). For \(s=2\) this is walks.md (26)
after reverting to original units. To double take
\(A=D^{s/2}\), \(B=(D^\top)^{s/2}\). At each row, independent draws
from \(A,B\) on \(y\) have expected squared distance at least twice
the variance of their equal mixture. Indeed test the variance
inequality of the first law at a draw of the second and then test
the mixture at the first barycenter. Write \(m\) for the midpoint
list between \(y\) and the row barycenters of \(Q_s\) on \(y\).
By walks.md (19) and the variance inequality,
\[
 E_{Q_{2s}}(y)=E_{A^\top B}(y)\ge2\mathbb E_i v((Q_s)_i y)
 \ge2E_{Q_s}(m),\qquad \|m-y\|_2^2\le E_{Q_s}(y)/4 .
\]
The induction hypothesis applies to \(m\), proving the bound for
the next power. On copies the lifted energy is exactly the projected
one, giving (A1).

### Finite branches

For fixed \(s\) choose an integer cutoff \(C\) so that
\[
 \theta_s=\Pr(B_s\le C)>1-1/s,\qquad
 C_s\mathbb E_0[B_s^2{\bf1}_{\{B_s>C\}}]\le1 .
\]
The first probability uses the normalized joint law. Both requirements
follow from the preceding bounds. Condition the **whole** tuple on
\(B_s\le C\). Its length probability before reweighting is
\(\prod_\ell\pi_{n_\ell}\), rational by the ten explicit weights and
the geometric tail sum in walks.md §6. Each retained overlap class,
sign correlation and label probability is rational as well. The common
factor \(t^{s/2}\) cancels. This gives finitely many rational branches
without needing rationality of any infinite sum defining \(R_j\).

Let \(Z_s\) be the description in “Encoding the product” below of the resulting product
permutation, defined for the untruncated law as well. Grouping after
conditioning gives positive rational branch probabilities on a finite
alphabet independent of the physical graph. Symmetrize and project
the retained law to \(D'_s\) as for \(D_s\). The sampling bound on
the omitted tail gives
\[
 E_{D_s}(x^0)\le\theta_s E_{D'_s}(x^0)+E_1(x^0)\le E_{D'_s}(x^0)+E_1(x^0).
\]
A branch specifies \(Z_s\) and a fair direction bit, projecting a
permutation or its inverse. It is doubly stochastic, with row support
at most the fixed number \(F\) of all frame choices at a physical
site. Transposition swaps directions by uniform fiber size. For binary
Shannon entropy \(\mathsf H\), concavity of \(-u\log_2 u\) applied
outcome by outcome gives
\(\theta_s\mathsf H(Z_s\mid B_s\le C)\le\mathsf H(Z_s)\).

Apply walks.md (21) to \((D'_s+K_1)/2\), treating the symmetric \(K_1\)
as one branch of row support at most three. The branch cost is at most
\[
 1+\tfrac12\log_2 3+\tfrac12(1+\log_2 F+\mathsf H(Z_s)/\theta_s).
\]
The normalized lists have \(E_1=O(1/L)\), hence are eligible.
Combining (A1) with (21) and taking graph order to infinity at this
fixed \(s\) gives
\[
 s\gamma G\le3+\log_2(3F)+\mathsf H(Z_s)/\theta_s. \tag{A2}
\]

## Encoding the product

### Weights on messages

For a countable probability law \(a_i\) put
\(\mathsf H(a)=\sum_{a_i>0}a_i\log_2(1/a_i)\), allowing infinity.
If messages with this law have assigned nonnegative weights \(b_i\)
summing to at most one, their expected cost
\(\sum_i a_i\log_2(1/b_i)\) bounds their entropy above. For finite
expected cost the weights on the positive support are positive.
Sum \(a_i\ln(b_i/a_i)\le b_i-a_i\) over increasing finite subsets
of that support. The two partial costs converge monotonically and
the right side has limit at most zero. This proves the claim including
finiteness. A deterministic function of a message has no greater
entropy, since each output probability is at least the corresponding
message probability. These bounds allow randomized descriptions which
determine the output. Ordinary prefix codes of length \(d\) can use
weight \(2^{-d}\) by disjointness of their cylinders in the fair bit
stream.

### Two ways to start a run

Use the untruncated law. Expand each block as its one or two excursions
with their final signs. Continue a run when consecutive colors at the
junction match. For each run keep the starting color and the reduced
alternating word of signed turns, including the empty word if it
arises. As proved in walks.md §6 this determines the action on the
whole framed marker set. The ordered list \(Z_s\) of these descriptions
determines the product permutation regardless of any block boundaries
inside or between runs.

Every block starts and ends with a uniform color marginally. To see
this, before any reweighting every excursion chooses a uniform initial
color and uniform independent nonzero increments given its length.
A match or mismatch against an independent uniform color has constant
probability whatever the preceding final or following initial color.
The adjustment preserves every color. Singles also have uniform
marginals at each length. In particular the chance of a match at
an external boundary is \(1/3\) given all preceding blocks. A run
therefore ends almost surely on continuing in an infinite independent
sequence of blocks.

A run starting at a block boundary has phase zero. A run starting on
the second excursion of a pair after an internal mismatch has phase one.
For \(a=0,1\) let \(R^{(a)}(i,\cdot)\) be the law of a completed run
given phase \(a\) and starting color \(i\), multiplied by \(1/3\).
The terminal color is determined by the starting color and reduced
magnitudes. For rows of word weights let \(*\) multiply a first
word's weight by the weight of a second word in the row indexed by
the first word's terminal color. Reduce their concatenation and add
the masses of equal outcomes.

Let \(Y\) be the original directed excursion law, including its
starting-color factor \(1/3\). Form \(M\) by adding the following
masses in each starting-color row.

* For each matched pair of paths \(w,v\), use weight
  \(t(1-3(\beta+\chi))Y(w)Y(v)\) on its adjusted reduced word.
* For a single path of length \(j\), use weight \(tR_j/(3\cdot 2^j)\)
  per color string on its prescribed signs through \(j=15\).
  At larger lengths divide that weight equally between the two signs.

A mismatch ends a phase-zero run after the first excursion with
probability \(2t/3\). The first excursion then has its ordinary
law given its initial color, since the second starts independently
before the mismatch test. A single or matched block reaches the
next external boundary. The second excursion of a mismatched pair
has the ordinary conditional law given its starting color, independent
of the later blocks. Thus
\[
 R^{(0)}=\tfrac{2t}3Y+\tfrac23M+M*R^{(0)},\qquad
 R^{(1)}=\tfrac23Y+Y*R^{(0)}. \tag{B1}
\]
In the continued products the next row already includes the \(1/3\)
probability of the matching color. At an internal mismatch the
conditional distribution of the second excursion, given its starting
color, is unaffected by any event determined by the first excursion.

### Entropy charge

At each block after the first, the probability of a phase-zero start
with specified color \(i\) is \(2/9\). At each block the probability
of a phase-one start with specified color \(i\) is \(2t/9\).
The first probability follows from independence across blocks, the
second from the mismatch weight \(t\). For each color use the mixture
\[
 P_i=\frac{3}{1+t}\big(R^{(0)}(i,\cdot)+tR^{(1)}(i,\cdot)\big).
\]
Here \(P_i\) is a run law, distinct from the trace row in walks.md §6.
These entropies are finite. A word of length \(j\) has an elementary
prefix code with \(j\) ones, a zero, one initial sign bit (fixed
for the empty word) and \(j\) magnitude bits. The expected total
unreduced length of a run is finite. Indeed the mean block length is
finite under the bounded weights of the sampling bound above, and the chance of
reaching the next block at each external boundary is at most \(1/3\).
Given a specified starting color the mean block length stays bounded,
as there are only three colors of positive probability. The same
argument applies given either starting phase.

Send the number of runs minus one in \(\log_2 s\) bits, since there are
at most \(s\) excursions. Send the initial color in two bits and one
bit at each break for the next starting color, one of two alternatives
to the known terminal color. Use weight \(P_i(w)\) on each complete
run except the last, and the elementary code on the last run. The
product weights sum to at most one by successive summation in decoding
order. The phase is never needed by the decoder.

For an upper bound on nonnegative complete-word charges, include
the last run extended to completion in the infinite sequence. At
the initial block the charge has bounded expectation since \(P_i\)
dominates \(3R^{(0)}(i,\cdot)/(1+t)\). For the other starts, sum
expectations at potential start positions without conditioning on
the number of runs. With at most \(s/2\) positions per phase, for
each color the mixture formula gives a total expected charge at most
\[
 \frac{s}{2}\frac{2(1+t)}9\,\mathsf H(P_i).
\]
The expected number of breaks is at most \(s(1+t)/3\) by the same
count. The last partial word has bounded expected elementary cost.
For the block \(\ell\) places before the last, inclusion in that run
requires matches at the \(\ell\) remaining external boundaries.
Given all blocks through this one, the probability of these matches
is \(3^{-\ell}\) by successive conditioning, so summing its full
length in expectation with these weights is bounded. We obtain
\[
 \mathsf H(Z_s)\le hs+O(\log s),\qquad
 h=\frac{1+t}{3}\left(1+\tfrac13\sum_i\mathsf H(P_i)\right). \tag{B2}
\]

### Word representation

A bit denotes a color increment of one plus the bit modulo three.
In `build_blocks` a leading one records length. The recurrence uses
separate indices for length and first sign, with sign index zero
for the empty word. The last sign of a word of length
\(k>0\) is its first sign toggled for even \(k\). Unequal signs at
a junction concatenate unchanged. For equal signs compare the suffix
of the first word with the reversed bits of the second. Differing
bits cancel to zero, and the first equal bits combine to their
complement. This is the least set bit of the masked complement of
the exclusive-or. If none exists, remove the whole common length,
advancing the remaining suffix's sign by the number of deleted letters.
The empty word has its own unique key. These rules implement exactly
the reductions of walks.md §6 including empty continuations.

### Bounding excess length by counting sign changes

Use the two phases of (B1). Each component is a single excursion or a matched pair, internally reduced and adjusted for retained pairs, in its full original form for omitted long pairs. Concatenate the components before doing any reductions across their boundaries. Let \(J\) count the maximal stretches of constant sign in this concatenation. Each such stretch reduces to at most one letter by addition modulo three. Reducing further only shortens, so the final word length is at most \(J\).

For each color \(i\) we bound \(e_i=\mathbb E_{P_i}(J-18)_+\), taking the run experiment that produces \(P_i\). The experiment `excess` computes an upper bound \(e_{\rm ex}\) on their average. Its states record the starting color and the previous sign, encoded as 2 if absent. The threshold \(q\) ranges from 0 through 18.

The two component measures conditional on the starting color are \(3Y\) and \(3M\). Write \(\ell=1/3-\beta-\chi\). For original lengths (matched pair counted by both lengths, single counted by its own length) the masses of these measures are \(1\) and \(1-2t/3\le m_0=1-2t_-/3\). Their first moments are at most \(\mu\) and \(m_1=t_+(2\ell\mu+\text{mean})\), using the single moment bound `mean` in walks.md §7. These calculations use the uniform independent color increments and apply at each starting color. By (B1) a phase-zero run has mean original length at most
\[
 (2t_+\mu/3+m_1)/(1-m_0/3)<4.
\]
Indeed the contribution of continuation is bounded by \(m_0/3\) times the supremum of those means, finite by the geometric continuation bound. Initialize the upper bounds for phase zero at four, including when a previous sign is supplied.

For a retained component let \(n\) be its length after internal adjustment less one when its first sign equals the previous sign. This counts exactly its new stretches, even for a single letter extending the last stretch. Apply
\[
 (n+u-q)_+=(n-q)_++(u-(q-n)_+)_+
\]
to the later stretch count \(u\). The next state uses the terminal color and last sign of this component. In phase zero use \(3M\) with continuation probability \(1/3\), and \(3Y\) with weight \(2t/3\) without continuation. In phase one use \(3Y\) with continuation probability \(1/3\). Every continuation goes to phase zero. Conditional on any terminal color, the next component starts with that color with probability \(1/3\) at an external boundary. This also holds after retaining a fraction of a component weight, since the next block is independent. Thus for each retained mass multiply the immediate excess by that mass and add the previous bound at the new state and threshold times the mass divided by three when continuation is allowed. In the table the weights are stored with the starting-color factor \(1/3\). Accordingly `c0` triples the immediate excess. The program uses \(t_+\) for the termination weight.

For omitted mass of either measure at original length \(j\), charge \((j-q)_++4/3\), allowing continuation even on stopping terms. To bound its sum, `lost` starts with the upper original first moment plus \(4/3\) times the upper mass. It subtracts the retained contributions to that expression at their **original** lengths. For \(3Y\), `ym` counts the \(2^j\) increment strings using the retained weight for each, times three. For \(3M\), `mm` counts the same strings for a single and for every split of \(j\) into a matched pair, with exactly the downward-rounded weights of `build_blocks`. Internal adjustment changes no mass. No original length above \(K=15\) is retained. From the remainder subtract lower bounds for \(\sum_{K<j\le35}\min(q,j)\,p_j\), where \(p_j\) denotes original mass in the component measure. These use lower length probabilities for \(3Y\), and for \(3M\) the lower bound on
\[
 t\left(R_j+\ell\sum_{k=1}^{j-1}\pi_k\pi_{j-k}\right).
\]
These subtractions are valid because \((j-q)_+=j-\min(q,j)\).

All upper charges are rounded upward on the \(1/U\) grid. Induction therefore preserves upper bounds through all twelve updates. Average the two phases in proportions \(1:t\) at threshold 18 with no previous sign, using the upper endpoint of the interval for \(t\) in the numerator and the lower in the denominator, then average over the three colors. This gives the stated \(e_{\rm ex}\).

### Completing the comparison

By walks.md §7 the complete-run rate in (B2) and the gain in (A1) satisfy
\[
 h<3.48409029<\gamma\cdot3.87643766<\gamma G .
\]
Divide (A2) by \(s\) and let dyadic \(s\) tend to infinity. Since
\(\theta_s>1-1/s\) and \(F\) is fixed, (B2) implies \(\gamma G\le h\),
a contradiction. This completes the comparison claim in walks.md.

## The diagonal computation

The following self-contained part has its own sections 1–5 and equation
numbers. Its equation (1) is the strict bound on \(H_M\) used in the
all-length implication. References to “this file” inside this part refer
to the diagonal computation. The main theorem above is labeled (T).

# The fixed trace test and its lower bound

Use \(M\) for the length passed to transfer.md, \(n=\lfloor M/2\rfloor\), and \(k=\lfloor M^{1/200}\rfloor\). This file specifies the algorithm \(H_M\) on \(n\) bits before any choices of graphs, blocks or circuits. It also proves that, **if the graphs of walks.md exist**, some \(\nu>0\) satisfies
\[
 C_{B_2}(H_M)>n^{1+\nu} \tag{1}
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

A probe tuple is five words giving region, address, chronological row number, write flag, and value. Each row vector uses \(V=31+5L(L+1)/2\) words. Its fields in order are the 16 pre-step registers, counter, phase from 0 to 5, five-word instruction buffer, padding flag, choice bit, original probe tuple, one probe tuple after every sorting layer, and a current-memory-value word for the sorted row. Initialize all inactive fields to zero and check this convention. In particular the buffer contains only the words already fetched in the current instruction and clears on completing it. The choice bit is zero except at execution of a choice instruction. Simulation padding has padding flag one and no live machine state. The initialization and readout rows have no machine fields, including a zero padding flag.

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
 \quad\text{in }\mathbb F_2. \tag{2}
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
 \log^{O(1)}n\right). \tag{3}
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
