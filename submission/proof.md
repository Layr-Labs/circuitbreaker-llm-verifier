# A uniform NP language with an eventual coefficient of 0.351745345

## The theorem

There is a single total language $L$ with a fixed deterministic polynomial-time verifier and polynomial witness bound such that for every sufficiently large integer bit length $N$,
\[
C_{B_2}(L_N)>c\,N\sqrt{\log_2 N},\qquad
c=\frac{70349069}{200000000}=0.351745345.\tag{T}
\]
In particular the declared eventual lower bound holds with zero remainder.

In a deterministic acyclic circuit we count one per retained two-pin gate, including degenerate ones. All 16 truth tables are allowed, sharing and depth are unrestricted, wires and output selection are free, and there is one exact output. Only ordinary input bits are available, and circuits may vary by length.

Based on newjordan (`38d16138`), Holindauer (`7630989d`), Gajesh2007 and other work credited in the note. We price runs by a signed sum with unequal color weights. See walks.md, geometry.md, compression.md and transfer.md for the supporting proofs.

## The total language

Let $N$ be the actual input length. Reject for $N<4$. Put
\[
r=\lfloor\sqrt N\rfloor,\qquad M=N-r,\qquad
W(N)=(N+2)^{500},\qquad T(N)=(N+2)^{10000}.
\]
The first $r$ bits are a padded program and the remaining $M$ bits its data. The witness is a separate binary string of length at most $W(N)$. A longer witness is rejected. Use one deterministic transition machine with two read-only endmarked tapes for the data and the witness, and a work tape of $T(N)+1$ cells. The two read alphabets in order are left end, 0, 1, right end. The work alphabet is blank, 0, 1. Start in state zero with heads on both left ends and work cell one, with the work tape blank.

The program begins with $1^v0$ for $v\ge1$ nonhalting states. In lexicographic order of tuples of state $0,\ldots,v-1$ and the three scanned symbols, read $48v$ entries. Each gives a two-bit work symbol, three two-bit moves in tape order (left, stay, right), and a $\lceil\log_2(v+2)\rceil$-bit next state. Indices are zero-based and integers big-endian. States $v,v+1$ halt accepting and rejecting respectively. Require zeroes in the rest of the program field. Reject invalid indices, truncation, and any attempted move past a boundary. Execute a transition by writing the work symbol, moving the heads and taking the new state. Accept exactly on an accepting halt within $T(N)$ transitions. This is the verifier $V$. Define $L_N(x)=1$ exactly when $V$ accepts some witness for $x$.

Simulation is polynomial even scanning all allowed regions and the transition table at each step with a binary clock. Each fixed program fits eventually just by fixing the first $r$ ordinary input bits.

## Two restrictions

Choose the constants $k,t,b$ of [walks.md](walks.md) §§1, 5. The first program ignores the witness and performs the test of §1 there with $M_{\rm data}=M$. The entire test takes $O((M+2)^4)$ transitions with a program-dependent constant. That fixed program fits the prefix and the clock eventually. Thus its restriction gives the exact test, including rejection on invalid shift codes. The language and verifier stay fixed.

For the second program, use the data as the input of $B_M$ of transfer.md §4, substituting $M$ for the length variable of that file. For the list and final algorithm use §§1–2 of the diagonal computation below with $n=\lfloor M/2\rfloor$ and $k=\lfloor M^{1/200}\rfloor$. Reject for $M<4$ or $k<2$. All format and size exceptions in those specifications reject. The program checks the separate witness stream, including its own length bound
\[
W_B(M)=(1+(M+2)^{100})(M+2)^{300}\le W(N).
\]
The algorithm uses $Q_k$ in its mathematical specification. The program has **no oracle**. Its uniform rules implement the bounded transition relation, $k$ squarings, elimination of endpoints and parity of the padded assignments as proved in §1 of the diagonal computation below. Section 5 of transfer.md supplies the two-copy field representation. All table degree, dependency and generation conditions of transfer.md §1 are thus met. Section 4 of transfer.md gives the precise verifier behavior on arbitrary parameter records and proves both directions on the restrictions used for the intended computation. Use any one fixed implementation of these deterministic loops for this second program. Different implementations are allowed in the proof because the universal language itself was fully specified before choosing them.

### Clock bounds

Put $P=M+2$. Scan at most $W_B(M)+1$ witness bits and endmarkers. All counters need $O(\log P)$ bits. The fields have size at most $P^{80}$, so each search takes at most $P^{80}$ candidates times $P^{80}$ trial divisors with bit-polynomial work in $\log P$. The gate generation loops of diagonal §1, including conversion to multilinear tables, take $O(P^{20})$ indexed operations enumerating coordinates, states, bit tests and gate pairs. The final algorithm with supplied replies has its own $P^{100}$ clock.

By transfer.md §4 there are $O(P^{102})$ field certifications including preliminary lists. Each takes at most $4P$ trials on at most $P^{160}$ bit slots. Per slot use $O(P^{30})$ indexed operations to compute addresses, look up labels and test at most one $M^2$-bit program on up to $P^3$ sample occurrences. This allows full scans of lists of size $P^3$, at most $P$ coordinates per occurrence among $O(P^2)$ seed cells, $O(P^4)$ pointer comparisons by scanning program records per evaluation, and direct coefficient loops for hashes and polynomials. Sum slot contributions for scores and densities without listing candidate polynomials. Check all size fields before using them as bounds.

Thus $O(P^{1000})$ indexed operations and words suffice including rejection paths. Use an addressed list on the work tape with fixed binary codes for symbols and marks. Each scan, indexed access or arithmetic operation takes at most quadratic time in the $O(P^{1000}\log P)$ total storage, moving addressed bits to scratch by sweeps. This fixed transition program takes $O(P^{3100})$ steps and fewer cells, within the clock eventually. It checks the witness for $B_M$ without enumerating $Q_k$.

## The all-length implication

Suppose (T) fails. Then there are arbitrarily large integer lengths $N$ with $s=C_{B_2}(L_N)\le c N\sqrt{\log_2 N}$. Fixing the program field to the first program and every spare bit to zero leaves the test of walks.md. Constant propagation costs at most one extra gate as proved at the end of transfer.md §4. That extra gate is included in the count $g\le s+1$ in walks.md. In particular its topology is common to all settings of the shifts and tables. No independence of subcircuits is assumed.

Apply walks.md along this sequence. It gives connected degree-four graphs of unbounded power-of-two orders with a common comparison $\Gamma<\infty$ on the spaces of geometry.md. By compression.md the comparison gives a finite collection of maps on one sufficiently large graph. Its order is selected after the comparison and the number of initial packing steps have been fixed. No universal numerical upper bound on $\Gamma$ is used.

It follows by equation (1) of the diagonal computation below that there is a fixed $\nu>0$ such that $C_{B_2}(H_M)>n^{1+\nu}$ at every sufficiently large $M$. This statement concerns a deterministic computation with mathematical queries. To transfer the conclusion, at each of the original exceptional lengths instead install the second program. Then
\[
C_{B_2}(B_M)\le s+1\le cN\sqrt{\log_2 N}+1
\le\lfloor M^{3/2}\rfloor
\]
eventually. By transfer.md (1),
\[
C_{B_2}(H_M)\le s+2\le cN\sqrt{\log_2 N}+2.
\]
But $n=\lfloor(N-\lfloor\sqrt N\rfloor)/2\rfloor\sim N/2$, so the right side is $o(n^{1+\nu})$ for every fixed $\nu>0$. Taking a sufficiently late member of the same infinite sequence contradicts the strict lower bound. This excludes every such sequence and proves (T) over all integer lengths, including both parities. Nonuniform choices were used only in the contradiction. Neither the verifier nor its clock depends on the sequence, the chosen graph, the finite maps or $\nu$.

As $c\sqrt{\log_2 N}\to+\infty$, this also proves the declared projection $C_{B_2}(L_N)/N\to+\infty$.

All terminating decimals are exact. `certify.py` checks finite inequalities of geometry.md §7 and walks.md §§6–7.

## Powers and finite rational branches

Use walks.md §§5–6 in the original distance units, assuming there
is no comparison family. For dyadic $s\ge2$ sample $s/2$
independent blocks of $D$ with the indicated adjustment.
Write $Q_s$ for the symmetric part of $D^{s/2}$ and $D_s$
for its projection to physical vertices by starting with uniform
frames and forgetting the terminal frames. We count two nominal
excursions per block even when a single excursion is used.
For every eligible $x^0$ of walks.md §5, with $s$ fixed as
graph order grows, we will have
\[
L E_{D_s}(x^0)\ge 4s\gamma G-o(1),\qquad
G=t\kappa g.\tag{A1}
\]

### A sampling bound

Draw two lengths $n,m$ independently with law $\pi_j$ of walks.md §6.
Use $\xi$ from there and rational weights given the lengths,
normalizing only after averaging over the lengths.

* Use the pair rule including deletion and adjustment of walks.md §6.
* Draw an overlap class by the table there. For positive resulting radius
  $j$ draw a fresh $T_j$ excursion with weight
  $\xi_{nm}+a_n a_m(z+h\sigma+F)/\rho^2$. For radius zero use weight zero.

The mean total weight is $1/t$, so normalization gives exactly $D$.
For a tuple of $s$ input lengths $n_1,\ldots,n_s$, put
$B_s=2\sum_{\ell=1}^s(n_\ell+1)$. Under the independent law of these
lengths, denoted by subscript zero, this has finite second moment because
$\pi_j$ has a geometric tail. Fix the entire tuple. Before normalization
the first alternative has density at most four relative to independent
uniform labeled paths of the indicated lengths with fair first signs.
The color strings retain their original weights or smaller and there
are four possible sign pairs per pair of strings, even after adjustment.
With $d_\delta=\max|\delta_{nm}|$, the second alternative has density at most $2(\chi+d_\delta+3b_*)$ relative to
drawing the class and using a uniform labeled path of its length with
fair first sign, or the identity for zero. Indeed $a_n,a_m\le1$ and
$z+h\sigma+F\le z+h+f_*<3h$, so the weight is at most $\chi+d_\delta+3b_*$,
and $T_j$ has density at most two relative to a fair first sign.

The uniform choices project from every extra frame to uniform core paths.
At any specified length these are mixtures of original color words
independent of the initial physical vertex and first frame, as proved in
walks.md §6. A single length $j\le n+m$ uses $2(j+1)$ original steps.
Every product therefore uses at most $B_s$ steps. By the fixed-word
estimate of walks.md §5, on copies of $x^0$ the contribution to energy
from any event $\mathcal A$ on the length tuple is at most
\[
C_s\,\mathbb E_0[B_s^2{\bf1}_{\mathcal A}] E_1(x^0),
\qquad C_s=[t(4+2(\chi+d_\delta+3b_*))]^{s/2}.
\]
This follows by summing the two density bounds independently at every
block. The normalized probability of the event is at most
$C_s\Pr_0(\mathcal A)$.

### Doubling

In particular $E_{Q_s}(y)=o(1)$ for every $y$ within $o(1)$
in root mean square of the copied $x^0$, by the preceding bound
on copies and double stochasticity. We prove (A1) at the level
of $Q_s$ on every such $y$. For $s=2$ this is walks.md (26)
after reverting to original units. To double take
$A=D^{s/2}$, $B=(D^\top)^{s/2}$. At each row, independent draws
from $A,B$ on $y$ have expected squared distance at least twice
the variance of their equal mixture. Indeed test the variance
inequality of the first law at a draw of the second and then test
the mixture at the first barycenter. Write $m$ for the midpoint
list between $y$ and the row barycenters of $Q_s$ on $y$.
By walks.md (19) and the variance inequality,
\[
E_{Q_{2s}}(y)=E_{A^\top B}(y)\ge2\mathbb E_i v((Q_s)_i y)
\ge2E_{Q_s}(m),\qquad \|m-y\|_2^2\le E_{Q_s}(y)/4 .
\]
The induction hypothesis applies to $m$, proving the bound for
the next power. On copies the lifted energy is exactly the projected
one, giving (A1).

### Finite branches

For fixed $s$ choose an integer cutoff $C$ so that
\[
\theta_s=\Pr(B_s\le C)>1-1/s,\qquad
C_s\mathbb E_0[B_s^2{\bf1}_{\{B_s>C\}}]\le1 .
\]
The first probability uses the normalized joint law. Both requirements
follow from the preceding bounds. Condition the **whole** tuple on
$B_s\le C$. Its length probability before reweighting is
$\prod_\ell\pi_{n_\ell}$, rational by the ten explicit weights and
the geometric tail sum in walks.md §6. Each retained overlap class,
sign correlation and label probability is rational as well. The common
factor $t^{s/2}$ cancels. This gives finitely many rational branches
without needing rationality of any infinite sum defining $R_j$.

Let $Z_s$ be the description in “Encoding the product” below of the resulting product
permutation, defined for the untruncated law as well. Grouping after
conditioning gives positive rational branch probabilities on a finite
alphabet independent of the physical graph. Symmetrize and project
the retained law to $D'_s$ as for $D_s$. The sampling bound on
the omitted tail gives
\[
E_{D_s}(x^0)\le\theta_s E_{D'_s}(x^0)+E_1(x^0)\le E_{D'_s}(x^0)+E_1(x^0).
\]
A branch specifies $Z_s$ and a fair direction bit, projecting a
permutation or its inverse. It is doubly stochastic, with row support
at most the fixed number $F$ of all frame choices at a physical
site. Transposition swaps directions by uniform fiber size. For binary
Shannon entropy $\mathsf H$, concavity of $-u\log_2 u$ applied
outcome by outcome gives
$\theta_s\mathsf H(Z_s\mid B_s\le C)\le\mathsf H(Z_s)$.

Apply walks.md (21) to $(D'_s+K_1)/2$, treating the symmetric $K_1$
as one branch of row support at most three. The branch cost is at most
\[
1+\tfrac12\log_2 3+\tfrac12(1+\log_2 F+\mathsf H(Z_s)/\theta_s).
\]
The normalized lists have $E_1=O(1/L)$, hence are eligible.
Combining (A1) with (21) and taking graph order to infinity at this
fixed $s$ gives
\[
s\gamma G\le3+\log_2(3F)+\mathsf H(Z_s)/\theta_s.\tag{A2}
\]

## Encoding the product

### Weights on messages

For a countable probability law $a_i$ put
$\mathsf H(a)=\sum_{a_i>0}a_i\log_2(1/a_i)$, allowing infinity.
If messages with this law have assigned nonnegative weights $b_i$
summing to at most one, their expected cost
$\sum_i a_i\log_2(1/b_i)$ bounds their entropy above. For finite
expected cost the weights on the positive support are positive.
Sum $a_i\ln(b_i/a_i)\le b_i-a_i$ over increasing finite subsets
of that support. The two partial costs converge monotonically and
the right side has limit at most zero. This proves the claim including
finiteness. A deterministic function of a message has no greater
entropy, since each output probability is at least the corresponding
message probability. These bounds allow randomized descriptions which
determine the output. Ordinary prefix codes of length $d$ can use
weight $2^{-d}$ by disjointness of their cylinders in the fair bit
stream.

### Two ways to start a run

Use the untruncated law. Expand each block as its one or two excursions
with their final signs. Continue a run when consecutive colors at the
junction match. For each run keep the starting color and the reduced
alternating word of signed turns, including the empty word if it
arises. As proved in walks.md §6 this determines the action on the
whole framed marker set. The ordered list $Z_s$ of these descriptions
determines the product permutation regardless of any block boundaries
inside or between runs.

Here $B_i$ for a color denotes a marginal, unrelated to tuple length cost $B_s$. Use the two phases:

* A phase-zero run starts at a block boundary. Let $R^{(0)}$ be the law of the completed run starting at a fresh block in an infinite sequence, **including** starting-color mass $B_i$ (walks.md §6).
* Phase one starts at the second excursion of a mismatched pair. Use $R^{(1)}$ including starting-color mass $1/3$. Indeed conditional on mismatch, this excursion has its original law, since the first would independently end at a uniform color before testing. Conditional also on its starting color the preceding history does not affect it. The analogous marginal holds for the first excursion.

Let $Y$ be the directed excursion law including starting-color mass $1/3$. Form $M$ by summing the adjusted match weights (including the factor $t$ and both excursion probabilities, excluding deletions) and the singles $tR_j T_j$, on reduced words with their starting colors. Write $*$ for multiplying such weights at matching terminal and starting colors, reducing concatenations and summing by result. Terminal color follows by addition. Let $A$ multiply by $1-B_i$, on the right for terminal colors. Then
\[
R^{(0)}=2tY/3+M A+M*R^{(0)},\qquad R^{(1)}=Y A+Y*R^{(0)}.\tag{B1}
\]
Indeed internal mismatch of mass $2t/3$ ends the first run. Otherwise, at terminal color $j$ the next independent block starts with $j$ with probability $B_j$ already included in its row. Since $B_j<.334$, continuation ends almost surely, with finite expected length by the geometric bound and bounded conditional mean block lengths.

### Entropy charge

At each block except the first, phase zero starts with color $i$ with probability $(1-B_i)B_i$ by independence. Phase one starts with that color with probability $2t/9$ per block. Use mixture laws
\[
W_i=(1-B_i)B_i+2t/9,\quad P_i=((1-B_i)R^{(0)}_i+2t R^{(1)}_i/3)/W_i.
\]
Indeed the conditional laws are $R^{(0)}_i/B_i$ and $3R^{(1)}_i$: an incoming external break imposes no further condition given the new starting color, by block independence. Their entropies are finite: use the elementary prefix code for length $j$ consisting of $j$ ones, a zero, one initial sign bit (fixed at zero length) and $j$ magnitude bits.

Send run count minus one in $\log_2 s$ bits, initial color in two bits and at each break one bit choosing a color different from the last terminal. Use weights $P_i(w)$ for each complete run except the last, and the elementary code for the last. Product weights sum to at most one by successive summation in decoding order; phases are unnecessary.

For nonnegative complete-word charges include even the last run extended to completion. Summing at potential start positions, without conditioning on run count, gives expected charge at most $(s/2)\sum_i W_i\mathsf H(P_i)+O(1)$: the first start has bounded cost since the mixture dominates a positive multiple of its law. Expected breaks are at most $(s/2)\sum_i W_i$. The partial last run also has bounded expected elementary cost: conditional on blocks through the one $\ell$ places before the last, its inclusion requires $\ell$ external matches of combined probability at most $.334^\ell$; sum this times the mean full block length. Thus
\[
\mathsf H(Z_s)\le hs+O(\log s),\qquad h=\tfrac12\sum_i W_i(1+\mathsf H(P_i)).\tag{B2}
\]

### Word representation

A bit denotes a color increment of one plus the bit modulo three.
A leading one records the length, and a separate
array index records the first sign. The last sign of a word of length
$k>0$ is its first sign toggled for even $k$. Unequal signs at
a junction concatenate unchanged. For equal signs compare the suffix
of the first word with the reversed bits of the second. Differing
bits cancel to zero, and the first equal bits combine to their
complement. This is the least set bit of the masked complement of
the exclusive-or. If none exists, remove the whole common length,
advancing the remaining suffix's sign by the number of deleted letters.
The empty word has its own unique key. The signed table uses the zero-sign slot for the empty word. `TripleView` iterates the stored triples of word, mass and reversal, with the same pruning threshold as in list form. These rules implement exactly
the reductions of walks.md §6 including empty continuations.

### Excess via two pending turns

For `excess` bound expected excess of reduced length over 15. Use adjusted components of (B1) and initially empty state $u$ of up to two letters. A letter is twice its sign bit plus its magnitude bit. Append each retained alternating component of length $n$ and reduce at the join. Only the first two letters can interact since $|u|\le2$. Equal signs at the join clear both letters for unequal magnitude bits and replace them by one with complemented bit for equal bits. The rest of the component is untouched. Keep the last two letters of this result (all if shorter) and emit the rest. Thus to cache the emitted count $d$ and new state one needs just $u,n$ and the first and last up to two letters. Emitted letters need not be revisited since further reductions only shorten.

First compute as with uniform colors: triple the rows. Phase zero uses $M$ plus terminating $Y$ with multiplier $2t/3$; phase one uses $Y$. Except for that terminating option, finish with probability $2/3$ or continue in phase zero at the new color with probability $1/3$. For upper bounds multiply each entire update by 1.0021: conditioning phase zero requires factor $1/(3B_i)$ and continuing or stopping requires $3B_j$ or $3(1-B_j)/2$, respectively. Even combined these are covered by the bounds on $B$ in walks.md. For remaining threshold $q=0,\ldots,15$ put $p=(q-d)_+$. Charge $(d-q)_+$, then on finishing add $(h-p)_+$ for new pending length $h$; on continuing add the phase-zero bound at the new state and threshold $p$. This follows by splitting positive parts. Start phase-zero bounds at 6 (original mean below 4 by (B3), plus two pending), so every update remains an upper bound.

Use the lower masses of `build_blocks` and the integer arrays `P,rr` before grade pruning. For omitted mass through original length 35, `rem` subtracts retained mass from upper coefficients of **gross** $y,m$ in (B3), using the outward bounds of walks.md §7. Subtract at **original** length: at each split of a retained pair of total length $n$ there are $2^n$ strings from each color with the same total pre-reduction weight. On special splits two products are floored separately; `rem` adds $6\cdot2^n$ units per split (two floors and factor three), enough beyond the floor of the combined product, harmless also on $Y$. Subtract even retained empty matches here: discarded mass is in the gross coefficients but contributes nothing. For omissions take $d=n+|u|$, reset to empty and maximize continuation over colors. This upper bounds the length by concatenating without reducing that component or its joins. Beyond 35 charge $n+2+4/3$ even at positive thresholds, using upper total moments and masses less lower contributions through 35. All omitted charges may ignore any shortening. `step` scales probabilities and costs by $U$, with a further factor three in the cost numerator to clear thirds, rounding upper bounds up. Use ten phase-zero updates, then phase one (an earlier valid continuation maximum also suffices). Mix from empty in proportions $1:t$, bounding numerator up and denominator down and multiplying by 1.0004. `verify` checks $(1+t)\max(B_i(1-B_i),2/9)<1.0004 W_i$ outward, so both true mixture proportions are covered.

Tag components independently given their values by splitting off the lower masses. Prefix emission costs at most the prefix length plus reduced suffix length.

### Signed score

Use $U$, $t_-$, $e_i$ and the lower masses of walks.md §7. A turn $i\to j$ has score $\pm(V'_j-V'_i)$ with its end sign, $V'=(0,3,5)$. The sum $\phi$ telescopes at equal-sign joins, hence adds under reduction. Score each adjusted block **after** sign choice. For a word law $J$ let $s_J$ be the column of score sums by starting color, $[J]$ the matrix of masses by start and end colors, and $\Phi(J)=\mathbf1^t s_J$. All sums converge absolutely by the length bound. Write $s_j=s_{R^{(j)}}$. By (B1), additivity and complementary stopping and continuation probabilities give
\[
 (I-[M])s_0=s_M+(2t/3)s_Y,\qquad s_1=s_Y+[Y]s_0 .
\]
The column sums of $[M],[Y]$ are $B_i-2t/9,1/3$ since mismatches contribute $2t/9$ at each end color. Deleted identities score zero. Hence
\[
 \sum_i W_i\mathbb E_{P_i}\phi=\mathbf1^t(A s_0+(2t/3)s_1)=\Phi(M)+(4t/3)\Phi(Y)\ge\texttt{drift}.
\]
Indeed `vals` appends colors with alternating signs from positive, negating for negative starts in the caller. The sums `Yd` at each short length are nonnegative. Long excursions have mean zero. Thus `sumY/U` bounds $\Phi(Y)$ below, and flooring singles is safe.

For pairs of total length above 15 both arms have nonnegative mean at each length pair by uniform matching and no sign adjustment. Through individual lengths 15 add twice the first-arm sum to `Md` by exchange symmetry. For a fixed first word and second length $m$, the matching second mass is $\pi_m/3$. Floor each nonnegative contribution, using lower masses and $t_-$ throughout. Longer individual lengths need no credit.

Before this addition, `Md` totals retained scores of $M$ in grid units, including singles. At total lengths through 15 consider the error on pairs. The sum of pair multipliers apart from $t$ is at most one. Replacing $t$ by its lower endpoint costs at most $10^{-12}U$ in aggregate mass units by the interval check. Each word mass $\le1/6$ loses less than one grid unit (nested floors before integer division are exact). Thus product losses before the final two floors are below one unit per pair since $t<2$. Counting $3\cdot2^{n+m}$ pairs per split and using $|\phi|\le75$, the score error is at most $75(10^{-12}U+3\cdot3\cdot14\cdot2^{16})<10^{10}$. Therefore $(\texttt{Md}-10^{10})/U\le\Phi(M)$.

Set $a=277/8$, $L=(|w|-15)_+$ and within row $i$
\[
 b(w)=2^{-a+\phi(w)/8-2L},\quad u_w=\max(\widehat p_w,b(w)),\quad Z_i=\sum_w u_w.
\]
Then $\sum_{i,w}b(w)<3\cdot1796500\,2^{-a}$. To check after removing $2^{-a}$, average over starting colors. Count the empty word once. For each first sign propagate unit weights from each color through length 100, multiplying for turn score $d$ by $2^{d/8}$ and alternating signs. Use upper bounds $1.090508,0.917005$ for $2^{1/8},2^{-1/8}$ by eighth powers. Sum at each length with factor $4^{-L}/3$. Each letter has two choices of weight below $31/20$, so the remaining sum is below $10(31/10)^{15}(31/40)^{85}<1$.

Use weights $u_w/Z_i$ in “Weights on messages” of proof.md. As $c_w=\log_2(1/u_w)+\phi(w)/8-2L\le a$, putting $d_i=1-\sum_w\widehat p_w$ gives
\[
 2h\le\sum_i W_i\big(1+\sum_w\widehat p_wc_w+ad_i+2e_i\big)
 -\texttt{drift}/8+\tfrac{36}{25}\,\texttt{dz}/U.
\]
Indeed charge omitted mass at $a$, then restore score and excess under the full laws. The script uses upper $W_i$ on the positive computed bound for each parenthesis. For normalization use $\sum_i W_i\log_2 Z_i\le\sum_i W_i(Z_i-1)/\ln2$. Here $\ln2\le2(1/3+1/81+1/1080)<25/36$ by integrating $2/(1-x^2)$ to $1/3$ using remainder $\le9x^4/4$ after $2+2x^2$.

By exact eighth powers `Gg` floors $Ub(w)$ at index $\phi-16L\in[-159,95]$ through length 19. Thus `cover` bounds $U\sum_{i,w}\min(\widehat p_w,b(w))$ below. Since $Z_i-1=\sum_w(b(w)-\min(\widehat p_w,b(w)))-d_i$, use maximum upper $W_i$ on the total floor (allow $10^8$ grid units for rounding `Gg[0]`) and minimum lower $W_i$ on overlap and deficit. This bounds $U\sum_i W_i(Z_i-1)$ above by `dz`, checked negative. At or below the floor use adjusted price $a$. Otherwise use the log bound in proof.md (“Logarithm table”) with score and length adjustments. The non-log terms accumulate in `dc` in units $1/(8U)$.

### Logarithm table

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
price.

### Completing the comparison

By walks.md §7 the complete-run rate in (B2) and the gain in (A1) satisfy
\[
h<3.48258077798<\gamma\cdot3.87793412035<\gamma G .
\]
Divide (A2) by $s$ and let dyadic $s$ tend to infinity. Since
$\theta_s>1-1/s$ and $F$ is fixed, (B2) implies $\gamma G\le h$,
a contradiction. This completes the comparison claim in walks.md.

## The diagonal computation

The following self-contained part has its own sections 1–5 and equation
numbers. Its equation (1) is the strict bound on $H_M$ used in the
all-length implication. References to “this file” inside this part refer
to the diagonal computation. The main theorem above is labeled (T).

# The fixed trace test and its lower bound

Use $M$ for the length passed to transfer.md, $n=\lfloor M/2\rfloor$, and $k=\lfloor M^{1/200}\rfloor$. This file specifies the algorithm $H_M$ on $n$ bits before any choices of graphs, blocks or circuits. It also proves that, **if the graphs of walks.md exist**, some $\nu>0$ satisfies
\[
C_{B_2}(H_M)>n^{1+\nu}\tag{1}
\]
for every sufficiently large $M$. The value of $\nu$ has no role in the verifier.

## 1. The private Boolean query

Let $Q_k$ be the following fixed language of $k$-bit words. Return zero when $k<2$. Use big-endian unsigned integers, and put $l=\lceil\log_2(k+2)\rceil$. Read three $l$-bit fields for a nonhalting state count $1\le v\le k$, a data length $d\le k$, and an assignment length $h\le k$. Next read the deterministic transition table defined below, $d$ bits of data, and require the remainder to be zero. Reject truncation or malformed encodings.

The program has two read-only endmarked tapes for the data and the $h$-bit string $y$, and one work tape of $k$ cells. Read symbols, in order, are left end, 0, 1, right end. Work symbols are blank, 0, 1. The read heads start at the left ends and the work head at the first cell, with all cells blank. Start in state zero. For each tuple of a state $0,\ldots,v-1$ and the three scanned symbols in lexicographic order, read a two-bit new work symbol, three two-bit moves in tape order (left, stay, right), and an $l$-bit next state. Use zero-based indices with $v,v+1$ the accept and reject states. Out-of-range entries invalidate the program. Thus the table uses $48v(8+l)$ bits. A move across a boundary fails. The query is the parity of the $h$-bit assignments on which the program accepts within $2^k$ transitions. Errors and timeouts contribute zero. A fixed interpreter can decide this by enumerating $y$ with a binary counter and simulating with a $k+1$-bit clock, using $O(k^2)$ space even with separate parsing and tape areas. No such enumeration is undertaken by the NP verifier.

Here is a direct uniform table realization for transfer.md, specifying the query independently of any particular universal interpreter. On Boolean coordinates use the word, a $k$-bit $y$ with the last $k-h$ positions required zero, and three configuration arrays of $O(k)$ bits each. Use one-hot head positions on the two $k+2$ read positions and the $k$ work positions, two bits per work cell, and $l$ state bits. An endpoint is legal if all symbols and state codes are in range and each head has exactly one mark within its tape bounds. Construct the Boolean relation of equality or a valid transition between legal endpoints, with halting states admitting no proper transition. The program parse, input range tests, initialization and acceptance tests are ordinary Boolean circuits. To be explicit about uniform bounds, scan all $k$ possible state rows, testing fields only for states below $v$. Locations beyond the word can be read as zero with a separate length check. For data access, enumerate the possible $v$ to locate the start, then select the marked read position. Check each head by a disjunction and pairwise exclusions, select the scanned work symbol by the head bits, select the current table row by equalities of codes, then check each resulting head, cell and state. Binary comparisons and additions can scan bits from one end with a carry or a comparison flag. Even using a separate scan of the word per candidate offset and coordinate, these circuits are generated in polynomial time and have $O(k^4)$ gates.

Square the relation $k$ times using a shared intermediate array and OR-elimination of its bits as in transfer.md §5. Check the specified initial and accepting configurations and eliminate the endpoints by OR. Include the parse and padding tests, then eliminate the $k$ bits of $y$ one by one by XOR of the restrictions to zero and one. The halting and equality conventions make this exactly the bounded reachability test on each padded assignment. OR only tests existence, so waiting at intermediate vertices creates no multiplicity. The padding gives precisely one word per $h$-bit assignment. Convert these Boolean table operations to the field rules by the disjoint copies and coordinate merges of transfer.md §5. There are $b=O(k)$ field coordinates and $J=O(k^5)$ stages, within the size bounds of that file. The last table at the query word and all remaining coordinates zero gives the Boolean answer. Use the coordinate of the constant polynomial-basis monomial for that bit.

All constructions here are fixed deterministic loops. Lists may always be generated in increasing index order, Boolean conjunctions and disjunctions folded from left to right starting with their neutral constants, and bits eliminated in coordinate order. Fix the circuit generation once, independently of every lower-bound parameter. The argument works for every such fixed uniform implementation of the specified tests with the stated resource bounds.

## 2. A processor and a deterministic trace test

Return zero if $n<64$. Put $w=64\lceil\log_2(n+2)\rceil$. A word consists of $w$ bits in big-endian order. The $n$-bit argument starts with four words $R,A,u,i$. Require $R,A,u$ to be powers of two at most $n$, $u\ge16$, $A\le u/16$, and $0\le i<R$. Next come $A$ words of a description, followed by the trace fields below and zero padding. Reject malformed fields and lengths that do not fit. The intended interpretation is processor $i$ of $R$. Across the processors, processor $i$'s description words occupy indices $i+Rj$, $0\le j<A$, of a common $RA$-word description $\mathcal D$. A single processor knows only its own fragment.

### Machine checked by the trace

All 16 word registers and the word program counter start at zero, with phase zero, an empty buffer and the padding flag zero. Instructions are five words $(\mathrm{op},x,y,z,b)$, with $x,y,z<16$. Use consecutive opcodes starting at zero in this order.

* Load immediate $b$, copy register $y$, add, subtract, AND, XOR, left shift, right shift, unsigned less than. The last seven operations use registers $y,z$ in order. Results go to register $x$. Arithmetic wraps modulo $2^w$, shifts fill with zero and shifts by at least $w$ return zero. A comparison returns a bit.
* Load description, load work, store work, store output. Address by the contents of register $y$, with data in register $x$. Loads write $x$ and stores read it. Only bit values are allowed in the output area.
* Jump if register $x$ is zero to word $b$, binary choice writing the chosen bit to $x$, accept, reject.

Ignore unused operands. Unless halting or taking a jump, advance by five words. Reject program-counter overflow, unaligned fetches, out-of-region accesses, invalid opcodes and rejecting halts. Fetch all five words from the description starting at the counter in five consecutive microsteps. Execute in a sixth microstep, with at most one memory access. The four disjoint address regions, numbered in order, are description, work, output and dummy. Work has all $w$-bit addresses. The other sizes are $RA,Ru/16,1$, respectively for description, output and dummy. All are initially zero. The description can be written only during initialization. Dummy accesses are reads of zero at address zero.

Let $U=Ru$ and $L=\log_2 U$. There are $U$ rows numbered $0,\ldots,U-1$. Each has a single probe.

1. Rows $0,\ldots,RA-1$ write the description at their row indices.
2. Rows $RA,\ldots,U-U/16-1$ perform the machine microsteps. The first has the initial state. Require an accepting halt within this interval and thereafter use only canonical padding rows. Nonprobing steps and padding use dummy accesses.
3. The last $U/16$ rows in order read all output cells starting at zero.

### Row checks

A probe tuple is five words giving region, address, chronological row number, write flag, and value. Each row vector uses $V=31+5L(L+1)/2$ words. Its fields in order are the 16 pre-step registers, counter, phase from 0 to 5, five-word instruction buffer, padding flag, choice bit, original probe tuple, one probe tuple after every sorting layer, and a current-memory-value word for the sorted row. Initialize all inactive fields to zero and check this convention. In particular the buffer contains only the words already fetched in the current instruction and clears on completing it. The choice bit is zero except at execution of a choice instruction. Simulation padding has padding flag one and no live machine state. The initialization and readout rows have no machine fields, including a zero padding flag.

At every original probe require the row number to equal the chronological index. Require write, padding and choice flags to be bits. Check each row's probe and chronological transition, including the next pre-step state, using the returned read value from its probe. The end of the simulation interval must be padding or an accepting transition. Check initialization data against the corresponding local description words. To check memory globally, sort the original probes by the first three words lexicographically. Check both outputs of every compare-exchange via the supplied tuples. For the final sorted sequence, the preceding current value at a new region-address is zero, and otherwise is that of the preceding row. A read must return it and leave it unchanged. A write sets the new current value to the written value. These tests use adjacent rows and the chronological row numbers in the sorted keys are unique.

The sorting network doubles the span from 2 through $U$. For a span $s$ use strides $s/2,s/4,\ldots,1$, comparing a row to the row obtained by XOR with the stride. Keep the smaller tuple at the smaller row if the bit of value $s$ in the row number is zero, and reverse otherwise. To verify sorting, threshold the keys at any cut. Compare-exchanges commute with thresholding. At the start of a span, the two halves are sorted in opposite directions by induction. Their binary concatenation has its ones in a cyclic interval. Comparing antipodal positions, the half of minima is all zero if at most half the bits are ones, and otherwise the half of maxima is all one. The other half still has a cyclic interval of ones, by projecting the shorter interval of ones or zeroes to the half-sized cycle. Induction on the remaining strides sorts both halves and hence the span in the prescribed direction. This proves the sort on every threshold and thus on the original keys. It uses $L(L+1)/2$ layers.

### Pairing the rows

Processor $i$ checks its rows $i+Rj$, $0\le j<u$. Use the distinct nonzero XOR masks consisting of the $L$ one-bit masks and the $L$ suffixes of ones. There are $2L-1$ since they intersect just at 1. This covers each comparison and the XOR between any two consecutive rows. For each local row in order allocate two local copies of its whole vector, then a send and a receive vector for every mask in increasing order. Check equality of both local copies and all sends. Use the receives as the necessary neighboring vectors when doing the checks above. A receive not needed for a check can be ignored. The local trace thus uses exactly $4LuVw$ bits. The last output reads at this processor yield $u/16$ bits in order, corresponding to output addresses $i+Rj$ for $0\le j<u/16$.

For the proof below, pair the two local copies bitwise. For mask $s$ pair a send from row $i+Rj$ with the corresponding receive at processor and local row
\[
i\mathbin{\rm xor}(s\bmod R),\qquad
j\mathbin{\rm xor}\lfloor s/R\rfloor.
\]
All trace bits are paired exactly once. Each pair is between **distinct local slot types**, joined across processors by a fixed XOR independent of the processor number. This holds for chronological carries too, since all masks always have slots. Any needed slot and its mate can be indexed in $\log^{O(1)}n$ bit operations. Pairing is used only in the proof. The function on an individual argument does the local checks on the fields it is given.

### Jobs and correctness

In the $u/16$ output bits of this processor parse a sequence of jobs. Each starts with a one bit, then a $w$-bit length and that many bits. A zero in place of the start marker means the entire remaining suffix must be zero. Empty lists and exact end of field are valid. Reject truncation or a length exceeding $k$. Pad each job on the right with zero bits to length $k$ **here**, and require $Q_k=1$ on each padded word. Return one if and only if all checks pass. This is $H_M$. It has a fixed polynomial running time with table replies, even if each access to a word is a full rescan. For example take $R_{\rm time}(M)=(M+2)^{100}$ in transfer.md for the final algorithm, using direct loops on positions, rows, layers, masks and word bits, with a rejecting timeout. Each dimension is at most $O((M+2)^2)$, each row has $O(\log^2(M+2))$ words, and indexed reads can use linear scans. There are at most $n$ calls, each writing at most $O(M)$ bits of address at active lengths. School arithmetic and these loops take less than this clock eventually.

For fixed compatible headers and description fragments, summing over the pairs means using one bit variable per pair. Before the job checks, a successful global assignment is exactly an accepting public machine path with its unique trace. Indeed the pairs and equality tests force all copies of every row, including unused receives. The sort is deterministic on the probe keys. The sorted recursion forces every read to see precisely the last preceding write or zero. Induction in time therefore forces the genuine computation given just its actual choice bits. The forced padding prevents multiplicities on halts. Conversely every path meeting the clock and accepting fills all row data, current values, messages and otherwise unused fields uniquely. A malformed list of jobs gives the path weight zero. For a well-formed list, the job checks make its weight over $\mathbb F_2$ the product of the stated query bits, including the empty product one.
## 3. Closing a hypothetical circuit

Assume the hypothesis for (1). Fix the parameters $b_0,C_2$ and all finite maps from compression.md. Choose the following auxiliary numbers, used only to construct a special description for the contradiction:
\[
\sigma=1/200,\quad \beta=\sigma/32,\quad
D_0=\max(1,b_0,\lceil\log_2 C_2\rceil),\quad
\alpha=\beta/(1024D_0),\quad \nu=\alpha/4 .
\]
At every sufficiently large $M$, use
\[
\begin{split}
t&=\lceil\alpha\log_2 n\rceil,\qquad
B_0=2^{\lfloor\beta\log_2 n\rfloor},\qquad R=B_0\,2^{b_0t},\\
A&=2^{\lfloor(1-\beta/2)\log_2 n\rfloor},\qquad
u=2^{\lfloor(1-\alpha/4)\log_2 n\rfloor}.
\end{split}
\]
The letter $B_0$ here denotes a bundle size. These are integer sizes obtainable by comparisons of powers. They can equally be supplied in the description. We have
\[
R=O(n^{\beta+\beta/1024}),\quad C_2^t=O(n^{\beta/1024}),
\quad A=o(u),\quad u\log^{O(1)}n=o(n).
\]
Hence the layout of §2 fits the $n$ bits of each processor, including all word factors.

Suppose one circuit of size $s\le n^{1+\nu}$ computes $H_M$ exactly. Its topological description with both pins of every gate, the truth tables and the output pointer takes $O(n+s)$ words. Description capacity $RA=\Omega(n^{1+\beta/2})$ words suffices for this circuit, the fixed program below and the parameters, since $\nu<\beta/2$. Place the fixed instructions at the start, data following them at known locations, with zero filler. Code can access its own constants and data by description loads. The description does not contain the results of any queries.

For any such $\mathcal D$, fix the $R$ input fragments, headers and zero padding as in §2, leaving exactly the paired variables. For the argument $x_i$ at processor $i$, set
\[
Z(\mathcal D)=\sum_{\text{paired bits}}
\prod_{i=0}^{R-1} H_M(x_i)
\quad\text{in }\mathbb F_2.\tag{2}
\]
First substitute the supposed circuit at each processor. A gate is its truth relation on three bit arguments. As in walks.md §1 give every use its own edge via equality trees, and attach a unary accepting pin. Give each input coordinate its own site even if unused. A used input is an equality between its supplied bit and its signal. An unused input terminates at an all-ones unary array, so free assignments still have exactly the weight in (2). Terminate unused gate outputs the same way. Accept a direct circuit input by attaching the accepting pin to that use. A constant output can be realized by one additional gate. Fixed inputs, including padding, use separate literal pins. Paired arguments are joined between their distinct sites. This is a trivalent network on $O(n+s)$ site types per processor. Acyclic evaluation gives one consistent internal assignment before the output test. Thus the closed value is exactly (2), without any claim of additivity of circuit size.

Combine the low $\log_2 B_0$ bits of the processor index into a bundle at every site type, leaving $b_0t$ binary lane coordinates. An internal edge has no shift. Every paired edge has a fixed XOR by §2, whose low part is a permutation within one bundle absorbed at one endpoint and whose high part is a lane displacement. The initial factors are therefore repeated truth relations or pins, with possible permutations. Orient each undirected edge in one direction and add the opposite arc at width zero. There are no base loops because every paired edge joins distinct slot types and all internal edges use distinct site occurrences. If needed subdivide an edge by an equality. To pad every vertex to $d_0$ in both directions, add a disjoint copy of the base with all widths zero and all factors one. Join each vertex to its copy by as many opposite zero pairs as its deficit. This preserves the value and gives
\[
P_0=O((n+s)R/B_0),\qquad W_0=B_0.
\]

One program can form this network from its description without visiting $Rn$ individual bits. Read the circuit using one record per gate and build its lists of uses by linked records or prefix counts. There are at most $2s+1$ consumers apart from terminations. Use the slot formulas of §2 to generate the paired edges once per coordinate, then instantiate the $R/B_0$ high lanes. Repeated factors and the fixed zero bundles have constant-size tags and width or XOR fields. The headers and description pins use $O(R(A+1)w)$ varying literal bits in total, obtainable by indexed reads, including reads of the very program words. These values do not change the pairing or the topology. Indices for the given sizes and arrays need $O(\log n)$ bits.

## 4. A program with two branches

The fixed public program starts with one binary choice. One branch accepts without writing anything. On the other branch it constructs the network just described, computes a history of $t$ blocks by compression.md §§3–8, guesses every final shared bit once, and writes one private job per terminal. Reject invalid outer choices. There is one successful public path before the job tests for each admitted history and final labeling. In particular all global layout decisions are deterministic functions of the outer tuples. There is no guess of the internal selector strings except as prescribed shared or local variables.

A job gives the program from §1 that tests one local assignment, a flattened terminal description with the required literal and final-argument bits, and the exact number $h$ of independent hidden bits. The latter is computed by summing lengths, with one range per variable, without writing the assignment. The fixed finite tables of the block may be built into this program. Its number of states is fixed before $M$ grows. In the $l$-bit state encoding it uses $O(\log(k+2))$ bits up to a fixed factor. Enumerate fields and masks in the same canonical order at both ends of each wire. Local tests are exactly those of compression.md §8. The two demand arguments of an old wire that are locally summed independently are distinct variables. A shared supply between two local roles at one host uses a single variable. Repeated uses read the same variable. A single work tape suffices, using scans over the data tape, the assignment and the workspace and binary counters for the records. If a fixed number of tracks are wanted, represent them by consecutive fixed-size strings on the work tape and scan for their head positions. This changes time by a polynomial factor and space by a constant factor. Hence $Q_k$ gives exactly the local contraction, provided the following size checks hold.

With $H$ as in compression.md §8 we have $H=O(\log n)$. The job length before final zero padding, hidden assignment length and all charged operand widths together are bounded by
\[
O\big(C_2^{2t}(B_0+1)\log^{O(1)}n\big)
=O(n^{\beta+2\beta/1024}\log^{O(1)}n)=o(n^{2\beta}).
\]
Even the quadratic space bound in §8 of that file is $o(n^{4\beta})$, which fits $k$ since $4\beta<\sigma$. The running time of the private program on one assignment is polynomial in $n$, hence below $2^k$ eventually. Every needed state count and length field fits. All these bounds are uniform over admitted histories for the fixed block.

Only the unpadded job, with its start bit and word length, is written by the public computation. One may first scan the records to determine lengths and then emit the records. The total work counting every written bit and every choice is at most
\[
O\left(\left(C_2^t P_0+RA+2^{-t}P_0(B_0+1)\right)
\log^{O(1)}n\right).\tag{3}
\]
Indeed the first term covers all topology, history, record and job-header work by compression.md §8. The second pays for all varying literal data, since each old factor has one terminal and $A\ge1$. The third pays for the final labels, including both end copies, by (19) of that file. Internal computations such as repeating a fixed template according to a width, scanning the selector or checking all bits of a bundled gate take place inside the private test. The private interpreter can reconstruct all such repetitions from its records.

Divide (3) by $R$. The three resulting powers, before logarithmic factors, have exponents at most
\[
1+\nu-\beta+\beta/1024,\qquad
1-\beta/2,\qquad 1+\nu-\alpha.
\]
All are strictly below $1-\alpha/4$. Therefore (3) is $o(Ru)$. Pack successive whole jobs greedily into output blocks of $u/16$ bits, each block assigned to one processor. Each job has length $o(u)$, so every closed block before the last is at least half full. The total number of blocks used is $o(R)+1\le R$ eventually. Write bit $j$ of block $i$ to address $i+Rj$ as in §2. Unwritten bits are zero. In particular there is no public charge of $k$ bits per job.

For precision concerning the RAM, all steps described use fixed loops, bit operations, bounded finite tables, binary integer operations and indexed reads and writes. Fixed code, including an arbitrary finite table, can be compiled to finitely many instructions before choosing the later length. Any needed extra registers can be stored at fixed work addresses. Integer multiplication, comparisons on several words, interval intersections, shifts, division with remainder and integer square-root comparisons can be implemented by scans and elementary binary algorithms in $\log^{O(1)} n$ instructions on the $O(\log n)$-bit record numbers. The constants in these bit lengths can depend on the block. Such data can occupy several words. Addresses index actual records, not the values represented by multiword lengths. The construction uses at most (3) times a fixed polynomial in $\log n$ work cells, plus its input and output regions. Consecutive arrays and the explicit low-dimensional indices of compression.md §8 fit the $w$-bit address space, since $Ru\le n^2$, even after any fixed factor and these logarithms. The fixed program need not contain $n,M$ or a circuit in its instruction stream. These are read as data. This implements the stated procedure on the instruction set in §2. Even with instruction fetches the $o(Ru)$ microsteps fit in the simulation interval of length $Ru-RA-Ru/16$. These estimates apply on all admitted branches. An error or timeout produces no accepting path.

## 5. Contradiction at each length

Install this program, the hypothesized circuit and the parameters in a single $\mathcal D$ as in §3. This uses the same word layout the program will read in forming the literal pins. It only copies literals of its description as data. No recursive call to $H_M$ or to a circuit for the transfer language occurs in the program.

Evaluate (2) by the trace interpretation of §2. The silent branch contributes exactly one because its unique trace has all output lists empty. On the other branch sum over histories and final labels. For each one the product of all the processor tests is the product of the local contraction values returned by the private queries. By repeated (18) of compression.md this branch contributes exactly the contraction in §3. By the assumed circuit correctness on **every** $n$-bit argument, that contraction is (2) itself. We have proved
\[
Z(\mathcal D)=1+Z(\mathcal D)
\qquad\text{in }\mathbb F_2 ,
\]
which is impossible. This proves (1). The argument used only the existence of a sufficiently small circuit at the very length being contradicted. Every threshold after fixing the finite block is independent of which circuit at that length was proposed.
