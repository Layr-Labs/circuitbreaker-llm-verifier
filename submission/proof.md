# A single polynomial-time language with a superlinear circuit lower bound at all large lengths


> **Document structure:** This self-contained proof is split into two files to satisfy the 64 KiB per-file limit: `proof.md` (§§1–5: statement, uniform \(\mathsf{P}\) language \(L_{\rm joint}\), elementary \(\mathbb{F}_2\) CAR identity, six-site saving, self-refresh, and \(K=4d^2\) packing) and `diagonal_and_quantifiers.md` (§§6–7: deterministic \(\mathsf{P}\)-time distributed diagonalization and the exact eventual lower bound quantifier chain for all integers \(C,R\ge 1\), including \(C=R=10^{256}-1\) with zero subtractive remainder).
## 1. The statement, the language and the plan

All logarithms are to base two. Following Li–Yang (ECCC TR21-023, §§1.1, 2.1, 2.4 footnotes 3–4, and 3.3), an unrestricted \(B_2\) circuit is a finite deterministic acyclic Boolean circuit with one output, unrestricted depth and fan-out, arbitrary reuse of signals, repeated input pins allowed, and all 16 two-input Boolean truth tables. We count every retained gate once (including trivial, degenerate, or retained negated-projection gates); inputs, wires, and output selection cost zero, and constant nodes during substitutions cost zero under Li–Yang normalization. Negations can be absorbed into descendant truth tables or handled with at most one gate. For a Boolean function \(f\), write \(C_{B_2}(f)\) for the minimum gate count.

**Theorem.** There is an explicitly specified total language \(L_{\rm joint}\in\mathsf P\) and there are numbers \(\sigma_0>0\) and \(N_0\) such that
\[
     C_{B_2}(L_{{\rm joint},n})>n(\log n)^{\sigma_0}
                   \qquad(n\ge N_0).
\]
In particular the same language satisfies, for every two integers \(C,R\ge 1\),
\[
     C_{B_2}(L_{{\rm joint},n})\ge Cn(\log\log n)^R
                   \qquad(n\ge N(C,R)).
\]
The language is fixed before any choices in the proof. The proof of the first assertion gives existence of the exponent. The threshold in the second assertion can depend on both prescribed integers.

### A precise universal function

Define \(U\) on words \(x\) of length \(n\). Its header is \(1^j0\) followed by exactly \(j\) program bits, with an arbitrary suffix after that code. A missing or malformed header or program returns zero. A program describes a deterministic multitape machine with a read-only input tape carrying **all of \(x\)** between end markers, and two-way infinite work tapes initially blank. Input starts at the left marker and attempts to move past an end marker leave the head there. Work heads start at cell zero. Run for at most \(n^{200}\) transitions of the described machine. Output one just for an explicit accept by that time. In particular \(U\) rejects the empty string.

For definiteness encode positive numbers of work tapes and nonhalting states, in that order, by unary runs of ones terminated by a zero. States start at 1, the starting state. The next two numbers after the nonhalting states denote accept and reject. List one transition per nonhalting state and tuple of scanned symbols, in lexicographic order. Use the orders left marker, 0, 1, right marker on the input and blank, 0, 1 on each work tape. A transition gives a positive next-state number in unary with terminating zero, one symbol per work tape, then a direction per tape, input first. Use \(00,01,10\) for the three work symbols in order and likewise for left, stay, right. Require valid ranges and no leftover program bits. A parser can stop once a required table would exceed the code length. A universal machine may scan the whole code and the simulated tape lists for every step. The number of work tapes is at most \(n\), and a tape visits at most \(1+n^{200}\) cells. This direct implementation takes polynomial time. Only the simulated transitions are subject to the stated clock.

For \(w\ge1\), let \(D_w\) test that the \(2^w\) successive words of length \(2w\) on its input are pairwise distinct. Its length is \(n_w=2w2^w\). On a nonempty string \(bx\), define \(L_{\rm joint}\) as follows.

* At \(b=0\) return \(U(x)\).
* At \(b=1\) take the largest \(w\) with \(n_w\le |x|\), and return \(D_w\) on that prefix of \(x\). Return zero when there is no such \(w\).

Reject the empty string. Comparing all pairs suffices for the second branch, so this defines a single total language in polynomial time.

### The order of choices

If the first assertion fails, we can choose strictly increasing \(n_j\) going to infinity and circuits of size at most
\[
                       n_j(\log n_j)^{1/j}.
\tag{1}
\]
Indeed for each \(j\) the exponent \(1/j\) then fails at arbitrarily large lengths. At the distinctness branch put \(h=w-1\) and \(N=2^h\). Then \(n_{h+1}=4N(h+1)\), consecutive admissible lengths have ratio at most four, and \(h\sim\log n_j\). Pinning the branch and unused bits gives \(D_{h+1}\) at cost \(O(NhB)\) for a sequence \(2\le B=h^{o(1)}\). We always mean that \(\log B/\log h\to0\) **along this sequence**. Bounded overhead is allowed.

We first prove a constant improvement for a local identity on six sites. Next we use one of the distinctness circuits to supply an identity for reducing degrees. A packing argument will show that **one sufficiently late member** of the sequence can be chosen to make these operations repeatable with a fixed saving. Only then do we choose a small positive exponent for a diagonal argument at later lengths, using the universal branch. This last step is essential because the fixed constants of the repeatable operation can be extremely large.

### Elementary algebra and conventions

All arrays and their contractions below are over \(\mathbb F_2\) unless a real or rational estimate is being made. A wire of dimension \(d\) between two sites \(X,Y\) is the array \(E_{XY}(d)\) whose entry at \(i,j\in[d]\) is \([i=j]\). A wire of bit width \(a\) has dimension \(2^a\). An empty wire contributes one. All wire ends have separate arguments. To contract a network, multiply the entries of its local arrays and equality arrays and sum over each internal argument. Equivalently one may use a single common label at both ends of each wire, summing once. External arguments are left free. These finite sums distribute over products. Thus an identity of arrays can replace the corresponding part of any larger contraction.

A list of demanded wires can be obtained from supply wires if we place one array at each site, with arguments for incident supplies and incident demanded ends, and summing the supply labels gives precisely the demand array. These arrays are also the matrices of local linear maps. We allow a sum of such implementations. A path implements a wire by equality at intermediate vertices, with exactly one internal labeling for equal ends. Parallel binary wires concatenate, and both ends can undo the operation in any common order. Unused binary coordinates of an **output** can be fixed to zero at both ends. An arbitrary dimension \(d\) can be carried by \(\lceil\log d\rceil\) bits by giving illegal codes coefficient zero.

Assign prices \(l_e\ge0\) to supply edges. For a finite sum over \(s_*\ge1\) choices use a distinct selector of length \(s=\lceil\log s_*\rceil\) per choice. For a term of widths \(v_e\) call \(c_e=v_e+s\) its charged widths. The scalar cost of the sum is the maximum of \(\sum l_e c_e\) over its terms. Charging all edges allows the common selector to be enforced on a connected graph. We will detail that implementation, including variable selector lengths, in §3. Independent sums can be multiplied by concatenating choices and fields. Their scalar costs are subadditive.

One fact used twice is that an acyclic circuit of size \(s\) on \(n\) bits with one output has an exact network of \(O(n+s)\) sites of at most three binary incidences each. Replace a gate by the relation asserting that its output is its Boolean function of its inputs. For a signal with several consumers put equality trees with one incoming and two outgoing arguments, with as many leaves as uses. The total consumer count including the output test is at most \(2s+1\) apart from any explicitly added identity gates. Terminate an unused signal by a unary all-ones array. Use a distinct input site for each bit and test the chosen output by the unary indicator of one. Constants are unary pins. Acyclicity gives a unique extension of each input to all signal values before testing, so the network computes the function exactly. This also covers a constant output or an output equal to an input. Subdivision by equality sites removes any self-incidences at linear cost. The total count of binary incidences, including external ones, is called volume below. Substituting fixed constants \(0\) or \(1\) into selected input bits (as when fixing the branch bit \(b\) or unused suffix bits below) introduces zero additional gates and maps directly to unary pin sites in the resulting \(O(n+s)\) trivalent network.

## 2. An auxiliary-wire identity and a strict scalar saving

### 2.1. A four-site identity

Let \(X,Y\) be endpoints and \(U,V\) the other two sites. The available supplies are \(XU,YU,XV,YV\), all at unit price. For every integer \(m\ge1\) and \(k\ge0\), set \(Q=2^m,\ v=(k+2)Q\). We prove that the pair of demands \(XY\) of width \(v\) and \(UV\) of width \(m\) has an implementation with at most \(2^{k+2}\) terms and total **payload** width at most
\[
               2v+m/2^k+8k+12
\tag{2}
\]
in every term. In particular for fixed \(\epsilon>0\) the charged scalar cost is at most \(2v+\epsilon m+O_\epsilon(1)\), with a bounded number of choices. The same conclusion holds for width zero by using the unit. All the large auxiliary \(XY\) wires in this statement are demanded outputs.

Use the vector space on subsets of \([Q]\). The map \(L_i\) inserts \(i\) if absent and gives zero otherwise. The map \(D_j\) deletes \(j\) if present and gives zero otherwise. On each basis state,
\[
                         D_jL_i+L_iD_j=[i=j]I .
\tag{3}
\]
For distinct indices the two orders coincide and cancel. For equal indices exactly one acts as identity. On the level of cardinality \(b\) use \(R=\binom Qb,\ R_\pm=\binom Q{b\pm1}\). For any real \(|c|\le m\) one can arrange
\[
                 1\le b<Q,\qquad R_\pm/R\le 2^{\pm c}.
\]
In fact put \(y=2^c\) and choose \(b=\min(Q-1,\lfloor(Q+1)/(1+y)\rfloor)\). The interval from \((Q-y)/(1+y)\) to \((Q+1)/(1+y)\) has length one, its top is at least 1 and its bottom at most \(Q-1\), since \(1/Q\le y\le Q\). The claim follows from \((Q-b)/(b+1)\) and \(b/(Q-b+1)\).

At one use of (3) we adjoin an auxiliary \(Q\)-bit \(XY\) output. At each end use \(a=\lfloor\log R\rfloor\le Q\) bits to index the first \(2^a\) states of that level in the same order. Transmit the other \(Q-a\) bits unchanged by equality. Thus an intermediate state of level \(b\pm1\), including the spare bits, needs at most
\[
                 Q-a+\lceil\log R_\pm\rceil\le Q\pm c+2 .
\]
We allow \(+4\) here. A segment carrying an end state unchanged needs just its original \(Q\) bits. The same restriction of (3) at both ends preserves the identity and produces the same \(Q\)-bit output format on either branch.

Begin with the array for the small wire with both marks (its two indices) provisionally assignable to \(X\) or \(Y\). For each resulting term after \(s\) splits bound the base-two log of its matrix rank across \(X\mid Y\) by \(s(Q+4)+z_{ab}\) for the four assignments \(a,b\in\{0,1\}\) of its marks, with \(X=0,Y=1\). A zero term can be dropped. Initially the bound table is
\[
                z=\begin{pmatrix}0&m\\m&0\end{pmatrix}.
\]
A two-party matrix of rank \(r_*\) can be sent over a single wire of dimension \(r_*\), by taking a column basis and the matrix of column coefficients. Conversely a wire of dimension \(r_*\) between the two sides gives matrix rank at most \(r_*\), by summing \(r_*\) outer products.

For a split at the first mark \(j\), sum the old array against \((D_jL_i)_{\beta\alpha}\) or \((L_iD_j)_{\beta\alpha}\) over \(j\), with auxiliary end states \(\alpha,\beta\) and new mark \(i\). The sum of the two children reproduces the old marked array renamed, times the new auxiliary equality. Write \(z_0,z_1\) for the rows. For either child, keeping both operations at the new mark site permits the old placement there with \(Q\) extra bits. For the first child and new mark at \(X\), one can instead put the old mark and deletion at \(Y\), paying \(Q+c+4\) on the intermediate state. For the second child and new mark at \(Y\), one can put the old mark and deletion at \(X\), paying \(Q-c+4\). Hence valid new row pairs, with minima entrywise, are
\[
  (\min(z_0,z_1+c),z_1),\qquad (z_0,\min(z_1,z_0-c)).
\tag{4}
\]
The minima select implementations of the same term. There is no sum over them.

Take \(c\) midway between the two entries of \(z_0-z_1\). Equation (4) clips those differences from above or below at \(c\), halving their range. Their magnitudes stay at most \(m\). Within each row the difference also stays at most \(m\) in magnitude, because the minimum of two pairs with that bound has the same bound. Diagonal entries never increase. Thus after \(k\) splits the mixed difference has magnitude at most \(2m/2^k\), and \(2\bar z\le m/2^k\) for the mean of all four entries.

Finally apply (3) to put the first mark at \(U\). For insertion at \(U\) and deletion at \(Y\) send \(Q\) and \(Q+c+4\) bits along \(X,U,Y\). For deletion at \(X\) and insertion at \(U\) send \(Q-c+4\) and \(Q\) bits. Take \(c\) equal to row mean 0 minus row mean 1. With the resulting old mark at position \(a\), do the same for the second mark at \(V\) using \(c'=z_{a0}-z_{a1}\). Both shifts lie in \([-m,m]\). For old positions \(a,b\) carry the old matrix by rank factorization through \(U\) at cost at most \(2k(Q+4)+2z_{ab}+2\), including rounding. Now
\[
                   (2a-1)c+(2b-1)c'+2z_{ab}=2\bar z.
\]
Adding the costs proves (2). At every split both branches have exactly the same auxiliary output width. Inductively the continuation of any term supplies the same remaining auxiliary wires upon summation. This is why no cancellation of auxiliary resources, or extra hypothesis about their availability, enters the argument.

### 2.2. A comparison on six sites

Use the sites \(A,B,C,D,M,N\). Here the letters \(D,N\) are site names. The two demands are \(AB,CD\), with relative masses \(r=1/3,1\). There are eight supplies in four pairs
\[
                  (AC,BC),\quad(AM,BN),\quad(CM,CN),\quad(DM,DN).
\]
Give both members of pair \(i\) mass \(q_i\), with \(\sum_i q_i=1+r\). We will choose these masses. We use edge names for prices whenever they appear in scalar calculations.

For \(x=(x_1,x_2)\ge0\) with \(x_1^2/r+x_2^2=1\) and prices \(l\ge0\), let \(G(x,l)\) be the infimum of the charged scalar cost divided by \(m\) over positive integer \(m\) and finite implementations whose two integral demands strictly exceed \(mx_i\). The strict inequality ensures joint upper semicontinuity. Indeed whenever the infimum is below a number, one finite implementation witnesses it, and its finite maximum of linear costs is continuous while the two strict inequalities persist in a neighborhood. The function is nonnegative and homogeneous in \(l\).

Write
\[
       a=AC+BC,\qquad d=\min(CM+DM,CN+DN).
\]
Rounding to \(\lfloor mx_i\rfloor+1\) and sending by those paths shows \(G\le ax_1+dx_2\). If equality holds, there can be no finite implementation on demand widths \((u,v)\) with charged cost strictly less than \(au+dv\) when each positive demand is in a coordinate with \(x_i>0\). Otherwise, take \(\lfloor\lambda m\rfloor\) independent copies with fixed \(\lambda>0\) small enough that \(\lambda(u,v)\le x\) coordinatewise, and fill to the rounded widths by paths. The saving is linear in \(m\). If an unused output must be pinned off first, its width earns no allowance.

At \(q^0=(r,0,1/2,1/2)\) we have
\[
  G^2\le(ax_1+dx_2)^2\le r a^2+d^2\le 2\sum_e q^0_e l_e^2 .
\tag{5}
\]
For the last inequality, bound the minimum path price squared by the average of the two squared path prices and use \((u+v)^2\le2(u^2+v^2)\). Equality throughout requires
\[
              AC=BC=a/2,\qquad CM=DM=CN=DN=d/2.
\tag{6}
\]
If \((a,d)\ne(0,0)\), equality in the middle also forces \(x\) proportional to \((ra,d)\).

We establish two further necessary conditions at equality.

**First, \(AM+BN\ge a\).** This holds for \(a=0\). For \(d=0<a\) use the alternative path \(A,M,C,N,B\) and the preceding saving test. When \(a,d>0\), apply (2) with endpoints \(C,D\) and intermediate sites \(M,N\). At the prices (6), for every \(\epsilon>0\) and width \(u\) it supplies \(u\) bits of \(MN\) together with some width \(v\) of \(CD\) at charged cost
\[
                          dv+\epsilon u+O_{l,\epsilon}(1).
\tag{7}
\]
Choose \(k\) large enough relative to \(d,\epsilon\). The \(k+2\) selector bits on **all eight** supply edges cost a fixed amount. Extend \(MN\) by \(AM,BN\) to get \(AB\). If their sum were below \(a\), choosing \(\epsilon\) smaller than that gap and \(u\) sufficiently large would contradict equality.

**Second, if \(d>0\), equality with \(AM=BN=a/2\) is impossible.** For \(a=0\), send \(CD\) by \(C,A,M,D\) at price \(d/2\). For \(a>0\) we explain the two nested uses of (2), including all overheads.

1. Allow a temporary supply \(BM\) at price \(a/2\). Apply (2) to \(A,B,C,M\) in that order, at four equal prices \(a/2\). Choose the depth, then a sufficiently large width \(m_0\), so the implementation gives \(m_0\) bits of \(CM\) and some \(v_0\) of \(AB\) at provisional payload cost at most \(av_0+dm_0/16\). Its selector on the actual eight edges costs at most \(dm_0/16\) by increasing \(m_0\). Fix these choices and let \(U_0\) be the largest provisional \(BM\) width in one term.
2. Implement a provisional \(BM\) wire of width \(u\) by \(BN\) followed by \(NM\), using (7). Its cost, including the inner selector, is at most \((a/2+\epsilon)u+dv(u)+C_{l,\epsilon}\), with \(v(u)\) extra \(CD\) bits. For any finite set of \(u\)'s we can use the same \(CD\) width \(v_1=\max v(u)\) throughout, filling any missing \(CD\) bits directly. The selector length bound is independent of \(u\), with canonical unused codes.
3. Take \(\epsilon U_0\le dm_0/16\) with \(\epsilon>0\). In \(L\) independent instances of step 1, concatenate all provisional \(BM\) fields, conditional on the list of outer terms, and apply step 2 **once** to this bundle. Its width is at most \(LU_0\). For this \(L\), use the common \(v_1\) just described. The excess over the provisional charge and \(dv_1\) is at most \(Ld m_0/16+C_{l,\epsilon}\). Choose \(L\) large enough for the constant to be at most \(Ld m_0/16\). This bound is unaffected by the choice of \(v_1\). The list of outer selectors costs at most \(L\) times its single-copy charge.
4. Extend the \(Lm_0\) bits of \(CM\) to \(CD\) using \(MD\). The result costs at most
\[
           aLv_0+dv_1+\tfrac34 dLm_0<aLv_0+d(v_1+Lm_0).
\]
The four sixteenths pay respectively for the first payload error, its selectors, the proportional error on the bundle and its additive overhead. The remaining half pays for \(MD\). Both coordinates are positive in the direction \(x\), and every auxiliary output credited in this inequality remains in the final demand. This contradicts the saving test.

### 2.3. Positive rational masses

Normalize the prices by \(\sum l_e^2=1\). The product of this nonnegative sphere with the normalized demand curve is compact. The vanishing set of the nonnegative gap \(2\sum q^0_e l_e^2-G^2\) is closed there by upper semicontinuity of \(G\). On this equality set put
\[
                     T=AM^2+BN^2-a^2/2.
\]
We have \(T\ge0\) by the first condition and \(T>0\) for \(d>0\) by the second. At \(a=d=0\), (6) gives \(T=1\). Therefore on the compact part \(d\ge a\), if nonempty, \(T\) has positive minimum. Since prices are bounded, a sufficiently small rational \(0<\lambda<1\) gives
\[
                     T+\lambda(a^2-d^2)/2>0
\]
on the whole equality set, including \(a>d\). If the equality set is empty any such \(\lambda\) works.

Let \(q=q^0+\theta(\lambda-1,1,-\lambda,0)\). At an equality point the coefficient of \(\theta\) in \(\sum q_e l_e^2\) equals the last display, by (6). This coefficient is continuous in the prices and stays positive on an open neighborhood of the equality set. On the compact complement the original gap has a positive minimum if the complement is nonempty. The coefficient is bounded there. Consequently a sufficiently small positive rational \(\theta\) gives positive masses of unchanged total and strict inequality \(G^2<2\sum q_e l_e^2\) everywhere on the normalized domain. The ratio is upper semicontinuous with positive denominator and attains its maximum. By homogeneity there is \(H_*<2\) with
\[
                     G(x,l)\le\sqrt{H_*}\left(\sum q_e l_e^2\right)^{1/2}
                           \qquad(l\ge0).
\tag{8}
\]
These compactness steps use just the finite-dimensional subsequence property for closed bounded sets. One can obtain it by repeated bisection of a bounding box, retaining a subbox containing infinitely many sequence terms at each step. In particular the positive-minimum assertions follow by taking a convergent subsequence of a minimizing sequence.

## 3. From scalar costs to terms of controlled energy

Define \(\|v\|^2=\sum v_e^2/q_e\) and \(\|l\|_*^2=\sum q_e l_e^2\). Fix \(\sqrt{H_*}<R_1<R_2<\sqrt 2\). For each pair of a normalized demand direction \(x\) and nonnegative dual unit vector \(l\), (8) supplies one finite implementation strictly dominating \(mx\) at cost below \(mR_1\). It still works on a neighborhood. Compactness gives a finite list covering all pairs. For completeness, if an open cover of a closed bounded set had no finite subcover, successive bisections could retain a closed subbox with that property at every step. The common limit point in the set would have a neighborhood from the cover containing a late subbox, a contradiction.

Take a common multiple \(M_0\) of the finitely many integer scales, repeating each choice to that scale. For each attainable integer pair \(b_i=\lfloor M_0x_i\rfloor+1\) keep every choice supplying at least those widths and pin off the excess. This list works for **all** nonnegative dual unit vectors. Indeed any choice witnessing the strict inequalities for \(x,l\) supplies at least that same integer pair. Only finitely many lists are needed. Bound the norm of every charged branch vector by \(M_0 B_0\) for a fixed \(B_0\).

For a list concatenate \(t_0\) choices adaptively. Given the accumulated charged vector \(v\ne0\), use \(l_e=v_e/(q_e\|v\|)\), and otherwise use any fixed nonnegative dual unit vector. Select an implementation of cost below \(M_0R_1\) in a fixed order. At any of its children, with charged increment \(c\),
\[
          \|v+c\|^2\le\|v\|^2+2M_0R_1\|v\|+M_0^2B_0^2 .
\]
Induction gives \(\|v\|/M_0\le iR_1+B_0\sqrt i\) after \(i\) choices. On substituting the bound into the right side, the next squared upper bound exceeds it after division by \(M_0^2\) by \(R_1^2+2(i+1)R_1B_0(\sqrt{i+1}-\sqrt i)\). Take \(t_0\) sufficiently large that every leaf has \(\|v\|\le t_0M_0R_2\).

This finite tree implements the same \(t_0 b\) demand by summation. Conditional on each child the continuation still supplies the same remaining demand. Induction from the bottom and distributivity prove exactness. The selector of a leaf is the concatenation of the individual selector strings along its path. It is a prefix code, since after any decoded prefix the next length is known and the depth is fixed. Unary choices take zero bits. The length charged to a leaf on every edge is its actual length, which can vary with the leaf. We can fix the finite choices of implementations in these trees outright.

Given actual integral demand \(a=(a_1,a_2)\), put \(m=\sqrt{a_1^2/r+a_2^2}\). At zero use the unit with a unique empty index. Otherwise use direction \(x=a/m\). Repeat the corresponding tree \(u=\lceil m/(t_0 M_0)\rceil\) times, and pin all surplus demands at both ends. The norm of the sum of charged vectors is at most \(R_2(m+t_0M_0)\) by the triangle inequality. Choose rational \(R_2^2<H'<2\). With \(s\) the total actual selector length and \(v_e\) the eight total payload widths, this gives
\[
        \sum_e(s+v_e)^2/q_e\le H'(a_1^2/r+a_2^2)+C_{\rm mot}.
\tag{9}
\]
For example take a rational upper bound on \(H'R_2^2(t_0M_0)^2/(H'-R_2^2)\) for the additive constant, by completing a square.

Only **nine integers** \((s,(v_e)_e)\) are needed as an outer summation index. Admit every nonnegative tuple satisfying (9), with the separate zero convention. Each entry is \(O(m+1)\). Give each edge \(s+v_e\) bits. Use the first \(s\) for the concatenated leaf codes. Each site checks equality of incident selectors, decodes exactly \(u\) leaves with no leftover bits and checks all nine totals from the code, including nonincident totals. The supply graph is connected, so there is a common selector. Each site knows its payload subdivisions and multiplies the corresponding fixed local map entries, checking the required pins. Each leaf sequence has exactly one encoding, and every impossible tuple gives the zero array. The common selector is enforced before any regrouping of sites. Even after some edges become internal its copies are still summed as specified. This proves the identity with the stated outer index.

The length and admission computations are deterministic integer calculations of polynomial cost in \(\log(m+2)\). For the floors and ceilings involving \(m\), compare nonnegative quantities after squaring, using binary search. The tree list is fixed. A given entry of a local map can be evaluated by scanning the selected blocks, with at most a quadratic number of bit accesses times a fixed polynomial in \(\log(m+2)\) even by rescanning. All finite intermediate contractions within a fixed choice can be stored as tables. No multiplication of the outer index count into the width estimate is needed.

## 4. A fixed supply for all ordered pairs from one distinctness circuit

Take a candidate circuit for \(D_{h+1}\) of size \(O(BNh)\) as in (1), where \(N=2^h,\ B\ge2\). We track constants independent of this width until the graph has been chosen. The goal is a graph on \(D=N2^{\lfloor\log h\rfloor}\) sites of degree \(O(B)\) which supplies two arbitrary matrices of intersite equalities. The letter \(D\) in this section denotes an order.

### 4.1. Exact permutation tensors

On \(N\) inputs \((j_i,x_i)\) and \(N\) output words \(y_j\), each tag and each payload of length \(h\), the tagged test should be one precisely when the tags are a permutation \(\pi\) and \(x_i=y_{j_i}\) for all \(i\). Here is an exact network for it.

* Test distinctness on the \(N\) words \((0,j_i,0^{h+1})\) together with the \(N\) fillers \((1,j,0^{h+1})\). This checks exactly that the tags are a permutation.
* In a second test use \((j_i,0,x_i,0)\) in the first half. For each \(j\) independently sum over a reserve word \((j,1,0^h,0)\) or a comparison word \((j,0,y_j,0)\) in its slot in the second half. Both weights are one in \(\mathbb F_2\). Conditional on a permutation, collisions can occur only at the same address with the comparison word. The sum factors as
\[
                 \prod_j\big(1+[x_{\pi^{-1}(j)}\ne y_j]\big)
                         =\prod_j[x_{\pi^{-1}(j)}= y_j].
\]
For other tags the first test gives zero. Each word in both tests has \(2h+2\) bits. Binary selection with one summed control per address, equality trees, constants and two copies of the circuit network give volume \(O(BNh)\).

Let \(b=2^{\lfloor\log h\rfloor}\), pin the other payload bits at both ends, and identify the \(D=Nb\) retained positions with pairs \((i,j)\) of an \(h\)-bit address and a \(\log b\)-bit index. A fixed permutation of these binary coordinates can be implemented by relabeling wire ends. Use one tagged network with tags XOR-translating the address by an arbitrary \(h\)-bit mask. Use another with the low \(\log b\) address bits exchanged with the index before and after, translating just those low bits. Composing realizes every XOR translation on the \(D\) positions by **pins alone on one topology**. Between translations the intermediate payloads are uniquely determined. For each ordered pair of positions exactly one mask sends the first to the second.

Give each exposed end its own equality site. Co-locate the two ends indexed by a position at its corresponding site, and distribute the remaining \(O(BD)\) trivalent sites as evenly as possible among the \(D\) sites. This uses \(b>h/2\). Sum wires internal to each site locally. The remaining edges form a loop-free multigraph of maximum degree \(O(B)\) and at most \(A D\) edges for some \(A=O(B)\). Parallel edges are allowed. Running all \(D\) translations together supplies one bit for every ordered pair at cost \(D\) bits on each graph edge. More generally, uniform ordered-pair width \(u\) uses \(Du\) bits per edge for integral \(u\). These are identities under local linear maps. No physical edge-disjoint routing of the translations is asserted.

### 4.2. A bounded-degree balancing graph

We need a loop-free multigraph \(H\) on \(D\) vertices with maximum degree \(\Delta\le32\) and at least \(c|S|\) boundary edges whenever \(0<|S|\le D/2\), with \(c=16/20\). Take 16 independent uniform permutations, insert every arc from a vertex to its image, forget orientations retaining multiplicities, and discard loops.

For a fixed set of size \(s\) and a fixed permutation, \(u\) specified images from that set all stay inside with probability \((s)_u/(D)_u\le(s/D)^u\), using falling factorials. If fewer than \(16s/20\) arcs leave over the 16 permutations, choose the exceptional slots and apply the last bound independently to the others. For \(p=1/20,\ m=16s\), the number of subsets of at most \(pm\) slots is at most \(2^{mH_2(p)}\), where \(H_2(p)=-p\log p-(1-p)\log(1-p)\). Indeed each has probability at least \(2^{-mH_2(p)}\) in the binomial experiment with parameter \(p\). Also \(\binom Ds\le(eD/s)^s\), by retaining its term in \((1+s/D)^D\le e^s\). Thus the probability of any bad set of this size is at most
\[
          \left[e(D/s)\,2^{16H_2(1/20)}(s/D)^{304/20}\right]^s
                           \le 2^{-8s}.
\]
The bracket is largest at \(D/s=2\). Using \(e<3\), the strict numerical test after taking twentieth powers is \(6^{20}20^{320}2^{160}<19^{304}2^{304}\). The estimate \(e<3\) follows from its factorial series by bounding \(1/i!\le2^{1-i}\) for \(i\ge2\), strictly from \(i=3\) on. Summing over \(s\) gives probability less than one. Outgoing crossing arcs remain boundary edges. This proves existence.

For nonnegative \(g\) supported on at most half the vertices, summing the boundaries of superlevel sets of \(g^2\) with weights equal to consecutive level differences gives
\[
 c\sum_i g_i^2
   \le\sum_{ij\in H}|g_i^2-g_j^2|
   \le\left(\sum_{ij\in H}(g_i-g_j)^2\right)^{1/2}
      \left(2\Delta\sum_i g_i^2\right)^{1/2}.
\]
Each edge is counted once with its multiplicity. Subtract a median from a vector \(z\) and apply this to the positive and negative parts separately. Their squared edge differences add to at most those of \(z\), since across opposite signs \((a+b)^2\ge a^2+b^2\) for \(a,b\ge0\). The mean minimizes summed squared deviations. It follows that
\[
            \sum_i(z_i-\bar z)^2\le K\sum_{ij\in H}(z_i-z_j)^2,
                       \qquad K=100=2\cdot32/c^2 .
\tag{10}
\]

Given rational nonnegative loads \(a_i\), redistribute them to their mean \(\bar a\). Define \((Lz)_i=\sum_{j:ij\in H}(z_i-z_j)\) with multiplicities. On the mean-zero subspace \(L\) is invertible by (10) and \(z^\top Lz=\sum_{ij\in H}(z_i-z_j)^2\). Solve \(Lz=a-\bar a\mathbf1\) with \(\bar z=0\). The solution is rational by elimination. Direct each nonzero gradient downhill, with edge load \(f_{ij}=|z_i-z_j|\). These loads have divergence \(a_i-\bar a\) and
\[
          \sum f_{ij}^2=z^\top Lz=z^\top a
                     \le\sqrt{K z^\top Lz}\,\|a\|_2,
          \qquad \sum f_{ij}^2\le K\|a\|_2^2.
\tag{11}
\]
Add a source sending \(a_i\) into vertex \(i\) and a sink receiving \(\bar a\) there. Repeatedly follow a positive path from source to sink and subtract its smallest edge weight. Internal flow conserves loads, there are no directed cycles and a positive edge disappears each time. This gives rational path amounts, including possible length-zero moves, leaving no residual flow.

### 4.3. Two-stage transport and integral templates

Let \(w_{ij}\ge0\) be a rational matrix, \(S=\sum w_{ij}\), \(E=\sum w_{ij}^2\). Balance the row totals \(r_i\) and column totals \(c_j\) by (11) on disjoint copies of \(H\). Their squared norms are each at most \(DE\) by Cauchy–Schwarz. For each \(w_{ij}>0\), divide it among pairs of source and target paths out of \(i\) and \(j\), multiplying it by the two path fractions independently. The denominators are \(r_i,c_j>0\). Ignore zero rows and columns. This realizes both path marginals exactly and leaves a matrix between the path endpoints with every row and column sum \(S/D\). Split each such pair into \(D\) equal portions via every possible intermediate site. Both successive matrices are now uniform, of width \(S/D^2\) per ordered pair. Use two separate copies of the graph of §4.1. Follow the target paths in reverse. At each intermediate site tie the specified matching portions by equality.

At this stage a rational width is an accounting device for an integral construction after clearing denominators. Each uniform graph uses \(S/D\) per edge and at most \(AD\) edges. Since \(S^2\le D^2 E\), the four graphs together have sum of squared widths at most
\[
                             K_0 DE,\qquad K_0=2(K+A).
\tag{12}
\]
All graph degrees are \(O(B)\). The only extra operations are the local equalities ordering the portions.

To get actual identities for arbitrary integral widths \(w\), at \(\|w\|_2=u>0\) round \(w/u\) upwards coordinatewise to multiples of \(1/D\). The resulting grid matrix \(\hat w\) has norm at most 2 because the error has \(D^2\) coordinates each at most \(1/D\). For each of the finitely many such matrices fix a construction above. A single integer \(M_1\) clears all their denominators, including the uniform demands and all subdivisions. Use \(\lceil u/M_1\rceil\) instances of the integral template for \(M_1\hat w\) and pin both ends of every unwanted bit. At \(u=0\) use the unit. By (12) the sum of squared supply widths is bounded by
\[
             4K_0D(u+M_1)^2\le K'_B D (u^2+M_1^2),
                          \qquad K'_B=8K_0=O(B).
\tag{13}
\]
Use two disjoint copies for two such matrices, adding their estimates. This is a single term. Each direction and repetition count is calculated by integer comparisons after squaring. For fixed \(D\) the number of integer operations is polynomial in the bit length of the largest demand plus two. The local maps are products of fixed entries with the indicated local order and pins. If desired, all sums within a fixed site of one template can be precomputed. The costs of scanning repeated templates are polynomial in the width, and the maximum field length is at most a constant times one plus the largest old width.

Choose a power of two \(d_0\ge4\) so \(d_0-1\) is at least twice the maximum required degree of the union of the two constructions. The least such choice is \(O(B)\), independently of \(D\). Give each undirected edge opposite arcs, using its width on one and zero on the other. To fill the internal degree to \(d_0-1\) in each direction, list the deficits as consecutive stubs per site. Their sum is even, since \(D\) is even. For \(D\ge4\) each deficit is at most half their sum, since each is at least \((d_0-1)/2\) and at most \(d_0-1\). Pair stubs half a list apart. No loop arises. Add a zero-width opposite pair for each such match. This leaves one incoming and one outgoing slot for external wires.

## 5. Packing, degree restoration and iteration

Here we combine the six-site identity and the two-matrix supply construction. The latter will use one fixed choice of a cheap distinctness circuit. For clarity, \(B\) in \(K'_B\) denotes its volume overhead. Later we can choose the width of the wires in the network being compressed independently of this overhead.

### 5.1. Indexed networks and energy

Use a directed multigraph on an indexed set of **base vertices**, with distinct endpoints on every arc and \(d\) incoming and \(d\) outgoing slots at each vertex. Number the slots separately in each direction. The degree \(d\ge 4\) is a power of two. The **positions** over a base vertex \(x\) are \((x,g)\) with \(g\) in a common binary vector space of lanes. A base arc \(e:x\to y\) has a displacement \(\tau_e\) and represents the actual arcs
\[
               (x,g)\longrightarrow (y,g+\tau_e).
\]
Each actual arc carries an equality of arbitrary nonnegative integer bit width. A zero-width arc contributes one. Directions serve only to index the fields. Widths and local factors can vary arbitrarily across lanes.

For the initial graph, any loop-free base of undirected maximum degree three with such shifts can be brought to this form at degree \(d_0\ge4\). Replace each edge by two opposite arcs, carrying the old wire in one direction and width zero in the other. Add isolated scalar-one vertices if necessary so that the number \(m\) of base vertices is even and at least eight. The deficits \(d_0-\deg(x)\) have even sum at least \(m(d_0-3)\ge2d_0\). In a list of all deficit stubs grouped by vertex, pair each stub in the first half with the one half a list later. No pair is at the same vertex because a group has length at most half the list. Insert an opposite pair of zero-width arcs with zero shifts for each such pair.

With \(P\) positions put \(p=1/(Pd)\). For widths \(b_f\) on the actual arcs \(f\), set
\[
        \mathcal L=\sum_f b_f^2/p,\qquad
        \sum_f b_f\le\sqrt{\mathcal L}.
\]
The inequality follows by Cauchy–Schwarz since the masses sum to one. Two elementary rules will be useful. Concatenating fields of widths \(b_i\) and masses \(p_i>0\) gives
\[
        \frac{(\sum_i b_i)^2}{\sum_i p_i}\le\sum_i b_i^2/p_i .
\]
Splitting \(b\) bits evenly into \(k\) integer pieces gives sum of squared widths \(b^2/k+u(k-u)/k\le b^2/k+k/4\), where \(u\) is the remainder modulo \(k\). Give the first \(u\) pieces the extra bit in a fixed order.

In every substep let \(a_v\) denote the separate old half-wire arguments at position \(v\), and \(W((a_v)_v)\) their product of wire equalities. We will obtain identities of the form
\[
   W((a_v)_v)=\sum_{\iota}\sum_z\prod_{w}
   K_{w,\iota}\big((a_v)_{\pi_\iota(v)=w},z|_w\big).
\]
Here \(\iota\) lists admitted outer indices, \(w\) runs over new positions, and \(z\) chooses one string for each new arc, read at both ends. Each kernel can sum further local indices. Multiplying by the old vertex factors and summing the old arguments places the **entire** factor at \(v\) inside the new position \(\pi_\iota(v)\). In particular its data move just once. The two halves of a replaced wire are independent argument variables in this expression. Its old equality is already represented by the right hand side.

### 5.2. Bundles and two placements

Split off lane coordinates so that positions have the form \((x,U,h,j,g)\). In this paragraph \(h\) labels a slot in a binary space of size \(d\), \(U\in\mathbb F_2^k\), \(j\) is a tag in a binary space of order \(J\), and \(g\) denotes the remaining lane. Take
\[
 k=\lceil\log_2(2d+2)\rceil,\quad K=d2^k=4d^2,\quad Q=3K/4,\qquad
 J=\text{least power of two greater than }2d\big((d+1)+(d+1)^2\big).
\]
Both slot numberings use the same ordered set of binary labels. Greedily color the base in vertex order with at most \(2d+1\) colors, since there are at most \(2d\) neighbors. Give the colors distinct nonzero \(k\)-vectors \(a_c\). Call a position thick if \(a_{c(x)}\cdot U=1\), and thin otherwise. Along an arc the two tests are distinct nonzero linear forms in the source \(U\), up to an added constant in the second test. They are linearly independent over \(\mathbb F_2\). Thus for any specified tag and remaining lane at one endpoint, even with the slot label fixed there, each of the four endpoint types occurs \(2^{k-2}\) times. This holds with either endpoint specified because translation is bijective.

Pack all \(K/2\) thick positions at fixed \(x,j,g\) into the new position with base \((x,j)\) and lane \(g\). There are \(P'=P/K\) new positions. For each outgoing base arc and each fixed source tag and remaining lane, concatenate its \(K/4\) thick–thick wires into a bundle between packed hosts \(A,B\), in the same order at both ends.

Every other wire will be a \(CD\) demand. On mixed wires let \(C\) be the thin end, and on thin–thin wires let \(C\) be the source. Give vertex \(x\) a tag offset \(\phi_x\) to be specified below. Assign a thin position \((x,U,h,j,g)\) to the bundle of outgoing base slot \(h\) with source tag \(j+\phi_x\) and remaining lane \(g\). All occurrences of this position as \(C\) use that bundle. For a fixed bundle the possible \(C\)'s thus have fixed base, tag, slot and remaining lane. Their outgoing arcs supply \(d2^{k-1}=K/2\) demands. Their incoming arcs from thick positions supply \(d2^{k-2}=K/4\). This gives \(Q\) demands per bundle. Split the bundle payload evenly into \(Q\) pieces and pair them in order with those demands as the \(AB\) parts of \(Q\) motifs. Both ends can slice by the same intervals even when a piece straddles an old wire boundary.

In layout 1 send each thin position to the \(A\) of its assigned bundle, and in layout 2 to its \(B\). All thick positions stay at their packed hosts. Denote the resulting host of the other old endpoint \(D\) by \(D^*\). This rule also covers a thin \(D\) which serves as \(C\) in other motifs. Each new position gets exactly \(K\) old positions in either layout. In layout 1 the \(K/2\) thin preimages follow by inverting the tag offset. In layout 2 each of the \(d\) incoming bundles has a unique source tag and remaining lane, and supplies \(2^{k-1}\) thin positions of its assigned slot.

Choose the offsets so that \(A,B,D^*\) have three distinct new bases. The old base components of \(A,B\) differ. Write \(\tau_e^j\) for the tag component of a shift and
\[
       L_x=\{0\}\cup\{\tau_f^j:f\text{ leaves }x\}.
\]
If \(C\) is at \(x\) with tag \(j\) and its wire goes to a neighbor \(y\) along the base incidence \(e\) in either direction, the tags of \(A,B\) lie in \(j+\phi_x+L_x\). A thick \(D\) has tag \(j+\tau_e^j\), and the tags possible for a thin \(D^*\) lie in \(j+\tau_e^j+\phi_y+L_y\). Hence it suffices to require at each incidence
\[
      \phi_x\notin \tau_e^j+L_x,\qquad
      \phi_x+\phi_y\notin\tau_e^j+L_x+L_y .
\]
The first constraints at \(x\) and the second constraints involving already assigned neighbors exclude at most \(2d((d+1)+(d+1)^2)\) values. The second constraints are symmetric. Choose the first available value greedily.

Each of the roles \(A,B,D^*\) occurs exactly \(dQ\) times per new position. For \(A,B\) count the \(d\) outgoing and \(d\) incoming bundles. For \(D^*\) the mixed incidences with thick \(D\) contribute \(2dK/4=dK/2\) by the two endpoint counts. Before placement, thin–thin destinations at fixed base, tag and remaining lane contribute \(dK/4\), split evenly among their \(d\) slot labels. Layout 1 permutes their tags. In layout 2 each of the \(d\) incoming bundles brings the occurrences of one assigned slot at its source, namely \(d2^{k-2}=K/4\) occurrences. Thus either layout adds \(dK/4\), as required.

### 5.3. Energy saving and regular slots

Use \(r=1/3\) and the fixed positive rational \(q_e\) of the six-site identity, with total \(1+r\) in each of the two groups
\[
             S_1=\{AC,AM,CM,DN\},\qquad S_2=\{BC,BN,CN,DM\}.
\]
Give \(AB,CD\) masses \(rp,p\). Since \(Qr=K/4\), the equal real split of a bundle would cost at most the energy of its constituents. The integer split adds at most \(Q/(4rp)\) per bundle. There are \(P'd\) bundles, and each \(CD\) keeps its energy. The total demand energy is therefore at most \(\mathcal L+O_d(P^2)\). For each motif take one admitted outer index. With supply masses \(pq_e\), the motif bound gives, for **every** such list of indices, total supply energy at most
\[
                 H'\mathcal L+O_d(P^2).
\]
Indeed the additive error per motif is \(O(1/p)\) and there are \(P'dQ\) motifs. These estimates include all selector bits in the supply widths.

In layout 1 put the fresh \(M\) at \(A\) and \(N\) at \(D^*\). The group \(S_1\) becomes local and the surviving edges \(BC,BN,CN,DM\) have respective ends \(BA,BD^*,AD^*,D^*A\). In layout 2 put \(N\) at \(B\) and \(M\) at \(D^*\). Now \(S_2\) becomes local and \(AC,AM,CM,DN\) have ends \(AB,AD^*,BD^*,D^*B\). Choose **one** layout for the whole step giving smaller total surviving energy, breaking ties toward layout 1. This keeps at most half the total. Each selected term defines an array before the hosts are identified. Either placement of its maps gives the same term after contraction. Consequently choosing the layout after the indices introduces no extra summand. Each local supply is summed once at its new host. The remaining supplies become the new wire variables after splitting. Together with the consistent placement of the old factors, this proves the kernel formula.

Choose a fixed rational \(0<\delta_0<1\) with \(\rho=H'/(2(1-\delta_0))<1\). For output degree use any power of two
\[
             d'\ge\frac{Kd}{\delta_0\min_e q_e}.
\]
The new arc mass is \(p'=pKd/d'\). Give each occurrence of surviving type \(e\) exactly \(m_e=\lfloor p q_e/p'\rfloor\) parallel arcs, oriented by a fixed order of their two host roles. Then \(m_e>0\) and \(m_e p'\ge(1-\delta_0)pq_e\). At each new position the in-count and out-count are both
\[
      dQ\sum_{e\ {\rm surviving}}m_e
           \le dQp(1+r)/p'=d'.
\]
Fill the common deficit by parallel zero-width arcs from each tag to the next in a fixed cyclic order, keeping the old base component and the remaining lane unchanged. These and the surviving arcs have distinct base endpoints. Divide each surviving width \(b\) evenly among its slots. The energy is at most
\[
           \frac{b^2}{m_e p'}+\frac{m_e}{4p'}
           \le \frac{1}{1-\delta_0}\frac{b^2}{p q_e}+\frac{m_e}{4p'}.
\]
Summing the rounding terms over at most \(P'd'\) slots gives \(O_{d,d'}(P^2)\). We obtain the one-step inequality
\[
                  \mathcal L_{\rm new}\le \rho\mathcal L+O_{d,d'}(P^2).
\]

For later iterations it matters that slot identities are independent of widths once the layout is specified. Name a motif by its old \(CD\) arc, including its source position and outgoing slot. Identify a surviving arc by this name, its supply type and its subdivision index. Use separate names for dummy arcs. In a list at an endpoint, write the remaining lane of every name relative to that endpoint by XOR. For bundle lists use the bundle source as reference. Order by these relative keys, numbering the two directions separately at each vertex. Translating every remaining lane by a common vector preserves all the lists and placements. Hence every slot at lane zero extends to an arc with a fixed displacement on the remaining lanes. The argument also proves that all slice orders can be recovered from the topology and numerical lengths.

### 5.4. Restoring the initial degree

Suppose the current degree is \(D\), the order used for the two-matrix construction. Here \(D\) denotes the number of sites in that construction. Take \(\log_2 D\) fresh lane coordinates as an index \(j\) and move them into the base, leaving every old position at the corresponding new position. For each old base vertex \(x\) and remaining lane \(g\) we have a group of \(D\) sites \((x,j,g)\). A base arc from \(x\) to \(y\) induces a bijection of the sites in one such group onto those in a single destination group by translation in \(j\) and \(g\).

For that arc and source group concatenate the \(D\) old wires in source-index order, using that order also at the destination. Send this single external wire from the site indexed by the outgoing slot at \(x\) to the site indexed by the incoming slot at \(y\). Each site has one outgoing and one incoming external arc. With \(p=1/(PD)\) and \(p'=1/(Pd_0)=Dp/d_0\), each such bundle has energy
\[
          \frac{(\sum_j b_j)^2}{p'}\le\frac{D}{p'}\sum_j b_j^2
                   =d_0\sum_j b_j^2/p.
\]
Inside each group tie every old half-wire to its corresponding segment at the assigned slot site. For outgoing and incoming halves separately this makes one matrix of ordered-pair widths, indexed by old site and slot. In particular the destination ties use the inverse of the index translation when locating the segment. Summing the external wire with those ties restores all the old equalities. Diagonal ties can be handled locally. The sum of squared tie widths is at most \(2p\mathcal L\) over all groups because each old wire contributes twice.

Use the fixed construction for the two matrices inside each group. Its \(d_0-1\) internal slots per direction, including padding, complete the degree to \(d_0\). They have distinct site endpoints and zero remaining displacement. The external slots have different old base endpoints and the old remaining displacement. These choices again respect translation of the remaining lanes. This gives the kernel formula with a single outer term. The sum of squared internal widths, before division by \(p'\), is at most \(K'_B D\cdot 2p\mathcal L+O_D(P/D)\). Therefore
\[
      \mathcal L_{\rm new}\le C_*\mathcal L+O_D(P^2),\qquad
      C_*=d_0+2K'_B d_0 .
\]
In particular the factor \(D\) cancels in the leading term. The additive constant can depend on the entire fixed construction.

### 5.5. Choosing one block and repeating it

Along a sequence of cheap widths \(h\to\infty\) with overhead \(2\le B=h^{o(1)}\), the construction gives \(D=2^h 2^{\lfloor\log_2 h\rfloor}\), \(d_0=O(B)\) and \(K'_B=O(B)\). The motif constants were chosen independently. Take the least positive \(s_0\) with \(C_*\rho^{s_0}\le1/4\), so \(s_0=O(\log(2B))\). Starting at \(d_0\), take the least allowed powers of two for \(s_0\) successive shrinking steps provisionally. Since \(K=4d^2\), each such choice has \(d'\le C_1d^3\) with \(C_1\ge1\) fixed independently of the width. Thus the provisional last degree satisfies
\[
   \log_2 d_{s_0}\le
   3^{s_0}\log_2 d_0+\tfrac12(3^{s_0}-1)\log_2 C_1
   \le (2B)^{O(1)}=h^{o(1)}.
\]
For a sufficiently late member this is less than \(h\le\log_2 D\). Fix **one** such member, raise just the last output degree to \(D\), and follow the \(s_0\) steps by one degree restoration. This fixes all block data permanently.

Write \(K_i,J_i\) for the parameters of the \(s_0\) shrinking steps. A block uses
\[
      b_0=\log_2 D+\sum_{i=1}^{s_0}\log_2(K_iJ_i)
\]
lane coordinates and divides the position count by \(\kappa_0=\prod_i K_i>2\). Given \(t b_0\) available coordinates, use disjoint sets in the \(t\) blocks. At block boundaries \(P_i=P_0/\kappa_0^i\). Composing the fixed estimates in a block yields a constant \(c\) with
\[
   \mathcal L_{i+1}\le\mathcal L_i/4+cP_i^2,\qquad
   \mathcal L_t\le4^{-t}\left(\mathcal L_0+
                 4cP_0^2\sum_{i=0}^{t-1}(4/\kappa_0^2)^i\right).
\]
For every history of admitted indices the final shared width \(F_t\) therefore satisfies
\[
             F_t\le2^{-t}\big(\sqrt{\mathcal L_0}+O(P_0)\big)
                 =O\big(2^{-t}P_0(W_0+1)\big),
\]
where \(W_0\) is the largest starting width. The last estimate uses \(\sqrt{\mathcal L_0}\le P_0d_0W_0\). Repeatedly substituting the kernel identities expresses the initial contraction as a sum over histories and over final shared labels of the product of independent local contractions.

### 5.6. What a local description must contain

The following bounds supply the information needed to evaluate those sums on a distributed machine. There is a constant \(C\ge2\) depending only on the fixed block. We may increase it throughout this paragraph. Take \(t\ge1\).

* Each field, including fields hidden during the construction, has at most \(C^t(W_0+1)\) bits. One terminal position uses at most \(C^t\) occurrences of fields, maps and old factors. Hence at most \(C^{2t}(W_0+1)\) hidden bits suffice to evaluate its contraction by enumeration once the final labels are fixed.
* Given the common layout bits, all endpoint and allocation information for the maps can be fixed independently of all numerical widths and all literal values in old factors. For each outer index it suffices to store a fixed number of integers of \(O(t+\log_2(W_0+2))\) bits. The same bound applies to a local field length, offset or ordinal. The comparison of the two layouts in a shrinking step needs just the two sums of \(b_e^2/q_e\) over the proposed surviving supplies. One fixed denominator clears these sums. Including partial sums, \(O(\log_2(P_0+2)+t+\log_2(W_0+2))\) bits suffice.
* Suppose the lanes consist of the \(t b_0\) coordinates and a spare binary vector space of order \(r_{\rm sp}\). A static plan for one original base vertex, including every possible layout sequence, needs at most \(C^t\) topological records when spare translations are represented by their masks. Each such record takes \(O(\log_2(P_0+2)+t)\) address bits. Per original base vertex the corresponding local computations need at most \(r_{\rm sp}C^t\) short numerical records. The same bound applies to requests for short records from other vertices and requests by other vertices. Literal payloads are counted separately. Each base vertex carrying a symbolic pin has at most \(C^t\) requesting base vertices, and each requesting base vertex needs pins from at most \(C^t\) base vertices.

Here is a construction proving these assertions. In one shrinking step list for each bundle its old slots, its \(CD\) demands and the two possible placements. Compute lengths and pieces first, then check the proposed outer index for each motif, form its contribution to the two scores, and use the specified layout to form the next slots. For the description of a map keep its template and role, both demand lengths, the outer index with all totals, and references to its argument fields. Where a split follows concatenation, intersect the old and new intervals to describe the slices at both ends. One can reserve entries for every pair of intervals and use length zero for empty intersections. Record the local identifications and the preimage lists of old positions. At restoration the two matrices and the external segment orders can be listed within each fixed group and its incident arcs. The direction and scale tests for the supply are deterministic functions of the lengths. The maps in both substeps are represented by their compact descriptions. Their individual repeated copies and selector bits are accessed only at evaluation.

Each substep uses bounded lists because all degrees, bundles, tag sets and groups in one block are fixed. At one position the number of immediate old positions, fields and maps is bounded, and each length is at most a constant times one plus the maximum entering width, by the two supply estimates and the fixed concatenations. Iteration proves the first assertion. The tests use the given numerical procedures for the two supplies. The integer lengths and ordinals fit the stated bit counts, and the number of terms in each score is \(O(P_0)\), giving the second assertion. Unused fields can be required to be zero in fixed-length encodings.

For the static plan, enumerate the at most \(2^{s_0t}\) possible strings of common layout bits. For each string calculate **all unweighted graphs first**, including greedy choices, relative orders, shifts and endpoint references. These calculations can be made when choosing the plan. In particular a long chain in a greedy coloring never becomes a dependency on guessed data. Retain only the resulting finite lists needed by the local computations. Assign each position at each level to the original base component of its current base name. Assign an arc to its source and a motif to the source of its old \(CD\) arc. Intermediate lists can likewise be assigned to one of their incident positions.

With this static information, the computations of lengths, index admissions, individual score contributions and map descriptions above have a layered graph of dependencies of depth \(O(t)\), with bounded in-degree and out-degree. Indeed each old slot belongs to one bundle or one \(CD\) demand, each motif uses one such bundle and demand, and each map refers to a bounded list of fields incident to its host. Bundle sizes, numbers of incidences at hosts, and restoration group sizes are fixed. A description handed to the next level can reference the preceding list instead of copying its contents into every field. Global score sums and the common bits are handled separately. Thus the list of all earlier records needed at any one output and the list of outputs needing any one earlier record both have size at most a constant to the power \(t\), by counting paths in this layered graph. This count is independent of distances in the original graph.

All reference lists commute with a common translation of spare lanes. Store one representative per orbit, with the relative spare displacement along each reference. A path uses the XOR of its displacements. At each level, before tracing dependencies, the number of representatives per original base vertex is bounded by a constant times \(2^{tb_0}\). Indeed each consumed coordinate is either deleted or retained once in the new base name. Even after multiplying by the number of levels, all layout strings, and both bounds on dependency lists, a bound \(C^t\) holds with a larger fixed \(C\). Order all possible requests and their replies by fixed representative identifiers, then by spare lane. This supplies the claimed address and request bounds in both directions. Long absolute addresses can be stored once per representative. The \(r_{\rm sp}\) copies need just short local data. The same forward and backward counts apply to symbolic pins, whose values did not enter the plan.

For a proposed layout string, assign one fixed slot to each required outer index, with a unique owner. If a plan reserves slots for alternative strings, set all inactive slots to zero. Each owner can obtain the earlier proposed indices in its lists and recompute its numerical checks. Check the two global score sums for each step with the specified tie rule. Induction on the steps gives exactly one layout string for each admitted history and one encoding of its indices. No consistency test here enumerates hidden assignments. At evaluation a terminal description lists only its own old factors, local maps, slices and summation fields, with local ordinals in place of global names. The old factors occur once because the placements moved them whole. Summing the private fields with the shared ones held fixed gives exactly the required local entry.

