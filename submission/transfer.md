# Short queries at the same circuit length

The decoder uses a signed predicate, a rounded density of positive answers, free field multipliers, and one anchor on each quadratic curve. All parameters in this file are local. In proof.md this construction is applied to the suffix of the actual input and its bit length is substituted for the length below.

## 1. The transfer statement

Write \(N\) for the actual input length. Set \(L=\lceil\log_2 N\rceil\), \(m=40L\), \(q=2^m\), \(F=\mathbb F_q\), \(D=N^2\), \(\delta=N^{-4}\), and \(\rho=\delta/128\). We work at lengths \(N\ge 4\). Fix a deterministic polynomial-time generator of an ordered list of \(J\ge 1\) polynomial tables
\[
             P_i:F^b\longrightarrow F,\qquad 1\le i\le J.
\]
Here \(b\ge 1\), \(a=(b+1)m\), and \(a,J\le N^{1/10}\) eventually. The generated descriptions are rules for values, not expanded tables. Each polynomial has total degree at most \(b\). At a specified address, its rule is a Boolean circuit of at most \(N\) ordinary binary gates and at most two additional operations querying earlier field values. A field query takes a field-vector address, uses a specified earlier index and returns \(m\) bits. The second address may depend on the first reply. The rule descriptions include ports for constants. Let \(H_N\) be a deterministic polynomial-time algorithm on \(n=\lfloor N/2\rfloor\) bits with polynomially many adaptive calls to these tables, returning one bit. The time bound includes generating and writing queries and treats each reply as supplied. Take \(R(N)\ge N\) a fixed integer polynomial upper bound for its steps. All generators and clocks are uniform.

There is a **single total NP language** \(B\) such that at every sufficiently large \(N\),
\[
 s=C_{B_2}(B_N)\le \lfloor N^{3/2}\rfloor
       \quad\Longrightarrow\quad C_{B_2}(H_N)\le s+1.                 \tag{1}
\]
Advice occurs only in a proof that a restriction of a hypothetical small circuit works. In particular \(B\) takes no advice. Its parameter bits are actual input bits, with behavior defined on every possible setting.

Use the first coordinate \(\lambda:F\to\mathbb F_2\) in a polynomial basis. Always take the lexicographically first monic irreducible of the required degree over the binary field, testing by trial division by all monic polynomials of degrees up to half that degree. The fields used have degrees \(O(\log N)\), so this takes polynomial time. For existence at degree \(d\), the roots of \(T^{2^d}-T\) in a splitting field are distinct by the derivative and form a field by Frobenius. Each orbit under squaring has size dividing \(d\). Its orbit polynomial has coefficients fixed by squaring and hence binary. Any binary polynomial vanishing at the element vanishes throughout its orbit, so the orbit polynomial is irreducible. For \(d\ge2\) fewer than \(2^d\) elements lie in orbits of smaller sizes, by summing \(2^i\) for \(1\le i\le\lfloor d/2\rfloor\). Degree one is immediate. We only use elementary polynomial division and the fact that a nonzero polynomial of degree \(k\) has at most \(k\) roots.

## 2. Extracting a single existential predicate

For a Boolean function \(f\) on \(a\) bits suppose some \(D\)-bit program computes \(f\) under a fixed deterministic polynomial-time evaluator \(E(p,x)\). Below this evaluator simply reads a padded binary circuit. We construct an existential predicate \(U(y)\), with \(D\)-bit positive certificates and polynomial checking time, such that
\[
                   |\mathbb E_y(-1)^{U(y)+f(y)}|\ge\delta.           \tag{2}
\]
Its description uses a short choice of parameters and a polynomial list of genuine values of \(f\) at addresses computable from those parameters alone. Only the short choice is to be pinned in (1). The list has to be audited.

Use \(D+1\) blocks of \(w=32L+2m+1\) addresses and labels. In block \(j\) the test \(T_j\) requires that \(p\) predict the first \(32L\) labels on the indicated addresses. The remaining labels specify \(\gamma,\beta\in F\) and \(e\in\mathbb F_2\). The test \(H_j\) requires
\[
          p_j+\lambda\left(\beta\sum_{r=j+1}^D p_r\gamma^{r-j-1}\right)=e
\]
for \(j\le D\). Put \(H_{D+1}\) identically false. Define
\[
 B_i^*=[\,\exists p\in\{0,1\}^D:
                 H_1,\ldots,H_i,T_{i+1},\ldots,T_{D+1}
                 \text{ all pass}\,],\qquad W_j=B_{j-1}^*-B_j^* .
\]
For genuine labels \(B_0^*=1\), \(B_{D+1}^*=0\), so \(\sum_j W_j=1\).

Fix all addresses and all labels outside block \(j\). Refresh just its labels to independent fair bits. Let \(V\) be the programs passing \(H_1,\ldots,H_{j-1},T_{j+1},\ldots,T_{D+1}\). If \(|V|\le N^{12}\), the probability of \(B_{j-1}^*=1\) is at most \(N^{12}2^{-32L}\), by a union bound, even with repeated addresses. At \(j=D+1\) the triangular equations give \(|V|\le1\). Otherwise, when \(|V|>N^{12}\), each member passes \(H_j\) with probability \(1/2\). Distinct members differ somewhere in coordinates \(j,\ldots,D\) by back substitution. If they differ there only in \(p_j\), joint passage is impossible. If their tails differ, the difference polynomial vanishes at \(\gamma\) with probability at most \(D/q\). Off that event the coordinate bit from multiplication by uniform \(\beta\) is fair, and \(e\) is independent. Thus joint passage has probability at most \(1/4+D/(4q)\). The variance of the number passing is at most \(|V|/4+|V|^2 D/(4q)\). The probability none passes is at most \(1/|V|+D/q\). Since \(W_j\le [B_{j-1}^*=1,B_j^*=0]\), the conditional refreshed expectation satisfies
\[
                            \mathbb E W_j\le 2N^{-12}.             \tag{3}
\]

We specify the joint distribution of addresses. Take \(Q=2^{\lceil L/10\rceil}\ge a\) and an array of \(aQ\) independent fair bits indexed by a row and a column in \(\mathbb F_Q\), using the first \(a\) distinct row indices. Assign each address occurrence a different polynomial of degree at most 30 over \(\mathbb F_Q\), in order of coefficient tuples. There are \(Q^{31}\ge (D+1)w\) available eventually. An address consists of the bits in the columns given by the polynomial in the successive rows. Each address is uniform, and two use at most 30 common cells.

Average over this array. By (3) some block loses at least
\(\Delta=1/(D+1)-2N^{-12}\) in expected \(W_j\) on refreshing its labels. Replacing labels in order gives some position with loss at least \(\Delta/w\). The earlier refreshed bits are still independent fair bits. Denote by \(y\) the address at this position, and by \(B_i^*(c)\) the predicate obtained by forcing its label to \(c\). The loss equals
\[
 \tfrac12\mathbb E\big[(-1)^{f(y)}
       \big(B_{j-1}^*(0)-B_{j-1}^*(1)-B_j^*(0)+B_j^*(1)\big)\big].
\]
For a training position the last difference vanishes. For a hash position the first vanishes. Writing each bit as \((1-(-1)^{\text{bit}})/2\), one remaining predicate \(B_i^*(c)\) has absolute sign correlation at least \(2\Delta/w\ge\delta\) eventually. Fix all array cells outside the distinguished address and the earlier refreshed bits by averaging in the successful direction. The cells of the distinguished address still range freely over \(y\).

The parameters are block, position, forced bit, earlier replacement bits, and exterior array cells. They occupy \(O(aQ+\log N)\) bits. The **preliminary list excludes the distinguished occurrence itself**: its label is \(f(y)\), which varies with \(y\) and is not a preliminary label. Each **other** address occurrence using a genuine label varies over at most \(2^{30}\) words as \(y\) varies. Enumerate this list, occurrence by occurrence in the fixed order of blocks and positions, in binary order of the common cells for that occurrence, allowing duplicates; a label is sourced by its occurrence index and common-cell assignment, which the verifier recomputes from the parameters alone. It is independent of \(y\) and the total list has size at most \(2^{30}(D+1)w\le N^3\) eventually. Given these labels, the predicate \(U=B_i^*(c)\) uses a single guessed program and deterministic checks. This proves (2) with the promised format. No selection of a program computing \(f\) is needed in the predicate.
## 3. Exact local decoding with no negative certificates

Apply §2 to
\[
                     f(y,u)=\lambda(uP(y)),\qquad (y,u)\in F^b\times F,
\]
for one of the polynomials \(P\), supposing such a short program exists. Assume for this section the preliminary labels are genuine. Write \(g(y,u)=(-1)^{U(y,u)}\), and define
\[
 c(y,v)=\left|q^{-1}\sum_{u\in F}g(y,u)(-1)^{\lambda(uv)}\right|.
\]
For each \(y\), \(\sum_v c(y,v)^2=1\). Indeed for \(u\ne u'\) the sum of \((-1)^{\lambda((u-u')v)}\) over \(v\) vanishes by the bijection under multiplication and the nonzero linear functional. Expanding the squares proves the identity. Equation (2) gives
\[
                     \mathbb E_y c(y,P(y))\ge\delta.                 \tag{4}
\]
Let \(\mu=\mathbb E_{y,u}U(y,u)\). Include the integer \(\lfloor\mu/\rho\rfloor\) among the parameters. It specifies \(\hat\mu\in[\mu-\rho,\mu]\) in steps of \(\rho\) using \(O(\log N)\) bits. The existential test will only need to certify enough positive answers. No computation of this parameter is required of the verifier.

For a request \(x\in F^b\), a trial is specified by \(A\) uniform in \(F^\times\) and \(Z,V_1\) independent uniform in \(F^b\), all independent. Also pin \(P(Z)\) as part of this trial's parameters. Put
\[
        V_2=(Z-x-AV_1)/A^2,\qquad Y(t)=x+tV_1+t^2V_2.
\]
For each fixed \(x\), the pair \((V_1,V_2)\) is independent uniform conditional on every \(A\), and hence independent of \(A\). For two distinct nonzero \(t,t'\), the matrix with rows \((t,t^2),(t',t'^2)\) has determinant \(tt'(t'-t)\ne0\). Thus the corresponding \(Y\)'s are independent uniform. This works in characteristic two.

To certify a field value \(v\) for this trial, provide a univariate polynomial \(G\) of degree at most \(2b\) and an array \(\widetilde U(t,u)\) of \(q^2\) bits, with a valid witness for every one-entry for the predicate \(U(Y(t),u)\). Require
\[
 \begin{split}
 G(0)&=v,\qquad G(A)=P(Z),\\
 q^{-2}\sum_{t,u}\widetilde U(t,u)&\ge\hat\mu-\rho,\\
 q^{-1}\sum_t\left|q^{-1}\sum_u
                 (-1)^{\widetilde U(t,u)+\lambda(uG(t))}\right|
                &\ge\delta/2.                                     \tag{5}
 \end{split}
\]
The \(P(Z)\) on the first line means the input parameter specified above. All tests use integer comparisons after clearing denominators.

**Completeness and soundness for a trial.** Except with probability at most
\[
                  \frac{4}{q\rho^2}+\frac{64}{q\delta^2}
                        +\frac{32\delta^{-2}\cdot2b}{q-1},          \tag{6}
\]
there exists a passing certificate of \(P(x)\) and none of any other value. To see this, let \(d(y)=q^{-1}\sum_u U(y,u)\). The average over \(t\) of \(d(Y(t))\) has bias at most \(1/q\) from \(\mu\) and variance at most \(1/q\), since the zero term is fixed and the others are pairwise independent. Similarly the average of \(c(Y(t),P(Y(t)))\) has bias at most \(1/q\) from its expectation in (4) and variance at most \(1/q\). For sufficiently large \(N\), \(1/q\le\min(\rho/2,\delta/8)\). By the second-moment bound on deviations, apart from the first two probabilities in (6), the true density on the curve lies in \([\mu-\rho,\mu+\rho]\), and the true average score of \(P(Y(T))\) is at least \(3\delta/4\). This degree-\(\le2b\) polynomial and the exact bits therefore pass.

Conversely, any passing array can only omit positives. It omits at most \(3\rho\) of all entries, by the density condition. For any \(G\) the effect on the score is at most \(6\rho\), by the triangle inequality. Its true score
\[
                         q^{-1}\sum_t c(Y(t),G(t))
\]
must be at least \(\delta/4\). The list of all degree-\(\le2b\) polynomials meeting this latter bound has size \(\ell\le32\delta^{-2}\). In the inner product \(\langle h,k\rangle=q^{-1}\sum_{t,v}h(t,v)k(t,v)\), the array \(c(Y(t),v)\) has norm one. Each graph indicator \([G(t)=v]\) also has norm one, and distinct indicators have inner product at most \(2b/q\) by the root bound. Applying Cauchy to the sum of the list indicators gives
\[
                (\ell\delta/4)^2\le\ell+\ell(\ell-1)2b/q.
\]
Here \(2b/q\le\delta^2/32\) eventually, proving the list bound. This list depends only on \(x,V_1,V_2\) and the already fixed predicate. It is independent of \(A\). The polynomial \(P(Y(T))\) is independent of \(A\) conditional on the same data. Each other polynomial in the list equals it at a uniform nonzero \(A\) with probability at most \(2b/(q-1)\). The union bound gives the third term of (6). This argument uses the true list even if the adversary chooses the guessed arrays after seeing all the parameters.

**Simultaneous trials.** The quantity (6) is at most \(1/64\) eventually. Use
\[
                         T=a+\lceil\log_2(J+1)\rceil+2
\]
independent trials per stage. Require a strict majority of these trials to certify the same requested value. For any fixed stage and request, the probability that at least half are bad is at most \(2^T(1/64)^{T/2}=2^{-2T}\). There are at most \(J2^a\) requests. Since \(J2^a2^{-2T}<1\), choices exist, fixed for the entire input length, that give completeness and soundness for all covered requests at once. This union bound includes adaptive requests. The anchor values are included in the restriction and only need \(mT\) bits per stage. They need not be checked independently on arbitrary parameter settings.
## 4. One fixed verifier and the circuit induction

Use one format for all \(N\). **Encoding conventions.** All integers in fixed ranges are in binary, most significant bit first, with the minimum number of bits for the stated maximum, at least one bit; widths are thus determined by the length parameters alone. Number field coordinates from zero; field elements are given in the polynomial basis of §1 in coordinate order. Tuples, rows and coefficient lists have their natural lexicographic or increasing order. All designated padding and unused slots within records must be zero, and any invalid code (out-of-range index, nonzero padding, \(A=0\) where \(A\ne0\) is required, truncated or excess field) rejects. Below an **active length** — \(N\) large enough that \(Q\ge a\), \(Q^{31}\ge(D+1)w\), \(2^{30}(D+1)w\le N^3\) and the record format fits — the verifier rejects outright; this affects only finitely many lengths and none of the eventual statements. Check the syntax of all \(J\) parameter records in either mode, even those past the audited prefix. In the circuit evaluator \(E\), use \(h=\lceil\log_2(D+a+3)\rceil\) bits for indices. Read a gate count and an output index, then that many topological gate records, each with two earlier indices and a four-bit truth table in input order \(00,01,10,11\). Number the two constants, the inputs and then the gates starting at zero. Require trailing zeroes in the \(D\) bits. Invalid descriptions evaluate to zero. A circuit with \(o(D/\log N)\) gates fits for all sufficiently large \(N\).

The actual \(N\)-bit input consists of a mode bit, an \(n\)-bit payload, and \(J\) fixed parameter records. The last part is followed by zero padding. Each record contains the block, position and forced bit in §2, \(w\) bits for the earlier replacements with unused tail zero, the \(aQ\) array bits with the distinguished cells zeroed, the density integer between 0 and \(128N^4\), and \(T\) tuples \((A,Z,V_1,P(Z))\) in the field representation with \(A\ne0\). The distinguished cells in the verifier are replaced by the argument being tested. The index \(i\) of \(B_i^*\) is \(j-1\) for a training position and \(j\) for a hash position. The record length bound in aggregate is
\[
            O\big(J(aQ+\log N+Ta)\big)=O(N^{3/10}+N^{1/10}\log N)=o(N).
\]
In mode zero the payload specifies a table index \(i\), a \(b\)-tuple and one of the \(m\) coordinate bits, with zero padding. In mode one it is the argument to \(H_N\). Reject invalid formats. Return zero on all inputs for \(N<4\), for generator failures, if the syntactic list or rule size bounds in §1 fail, if \(Q<a\), \(Q^{31}<(D+1)w\) or \(2^{30}(D+1)w>N^3\), or if any stated field does not fit. These exceptions affect only finitely many lengths.

The verifier audits the first \(i\) stages in mode zero and all \(J\) in mode one. At each stage in increasing order it generates the preliminary list in §2, which excludes that stage's distinguished occurrence; each stored label is indexed by occurrence and common-cell assignment, recomputed from the parameters by the enumeration of §2, so repeated words keep separate entries. To find the label at an address \((y,u)\), it runs the stage rule at \(y\) with **each** earlier query answered by a guessed field value and a §3 strict-majority certificate using the previously stored list for that earlier stage. It stores \(\lambda(uP(y))\) as computed using the replies, indexed by occurrence and common-cell assignment, even for repeated words. These earlier certificates use the explicit \(D\)-bit program witnesses for (5) and the available list. They perform no further audits. After this one pass, mode zero asks for a certified value at the specified address and accepts exactly for a one in the specified coordinate. Mode one runs \(H_N\) with each query answered by a certified value and accepts for output one. The witness consists of the reply and certificate stream in this deterministic order. Each certificate can use a \(T\)-bit mask of the tested trials, followed in trial order by \(2b+1\) field coefficients and \(q^2\) slots of \(1+D\) bits per tested trial. Require a zero program slot for a zero-entry, reject on truncation, failed tests or excess bits. Reject a malformed query or a timeout after \(R(N)\) final steps even with false replies.

A fixed witness bound is \(W(N)=(1+R(N))(N+2)^{300}\). Indeed there are at most \(2JN^3+R(N)+1\) certified values. Each requires at most
\[
 m+T+T\big((2b+1)m+q^2(D+1)\big)
\]
bits. Use \(q\le N^{80}\) for \(N\ge 4\), \(m,b,J,a\le N\) at active lengths, \(T\le4N\). The displayed bounds fit \(W\), also by rejecting longer witnesses. Every test is deterministic polynomial time in \(N\). Even the largest loops are over polynomially many trial positions, programs actually supplied, and sample occurrences. No loop enumerates all \(D\)-bit programs. This defines membership for every setting of the parameters by existence of an accepting witness. Arbitrary settings have no promised semantic connection to the tables.

Here is why the intended restrictions work. Set \(S=\lfloor N^{3/2}\rfloor+1\). Call stage \(j\) **covered** if one circuit of at most \(S\) gates on the mode-zero payload gives every correct coordinate of every stage strictly earlier than \(j\) on canonical queries. Thus the covered indices form a nonempty initial segment. For any covered \(j\), \(f_j(y,u)=\lambda(uP_j(y))\) has a \(D\)-bit program. Use the rule of size at most \(N\), two batches of \(m\) copies of the prefix circuit wired to the two queries with appropriate constants, and \(O(m^2)\) gates for the bilinear coordinate of the field product. This uses \(O(N+mS+m^2)=o(D/\log N)\) gates. For the first stage one needs no earlier replies. Existence suffices. Each target \(f_j\) is the true fixed mathematical function, independent of all parameter choices.

Choose good parameters as in §§2–3 for all covered stages. All anchors and the density refer to the genuine data. The other records may be any syntactically valid settings. On any audited covered prefix the stored lists are forced to be correct and a truthful audit exists. Indeed the first rule uses no earlier calls. Once all earlier lists are correct, the simultaneous certification property forces the exact value on every call to them, even along any adaptive path, and provides certificates for those values. This proves the induction, including for repeated addresses and shared uses. The last query of mode zero consequently accepts exactly the desired bit for every covered stage.

Take an exact circuit of size \(s\le\lfloor N^{3/2}\rfloor\) for \(B_N\). Pin these parameters, padding and mode zero. This **one restriction** computes all coordinates of the covered segment. If the first uncovered stage existed, this restriction would certify that it was covered, a contradiction. Hence all stages are covered. With the same successful parameters, mode one forces every query of \(H_N\) to be correct. If \(H_N\) outputs one, truthful replies and the guaranteed certificates give acceptance. If it outputs zero, there is no accepting transcript. Restricting the mode, parameters and padding gives (1).

For either restriction, substitute constants and scan the acyclic circuit in order. A surviving node may be represented by a constant, a literal of a previous signal, or a retained gate. Evaluate constant cases and projections on the actual distinct live signals, treating repeated pins consistently. Absorb literal signs into the four-entry truth tables. Retain at most one gate per old gate. A terminal constant uses a free constant or one constant gate, a direct literal needs at most one negated projection, and a general retained output needs at most one extra negation. The total is at most \(s+1\), with arbitrary shared descendants preserved. The same convention applies to programs used for the covered-stage test.
## 5. Realizing polynomial-space queries

Let \(k=k(N)\) be a polynomial-time computable integer tending to infinity with \(k=N^{o(1)}\), for example \(2^{\lfloor\sqrt{\lfloor\log_2 N\rfloor}\rfloor}\). Any fixed Boolean query language decided in polynomial space on \(k\)-bit inputs can replace the table oracle in the final algorithm in §1. Here and below the time for an oracle reply is excluded, while writing the query is charged. This is also valid for \(k=\lfloor N^{1/200}\rfloor\) if the query machine is fixed with \(O(k^2)\) space as detailed next.

Encode one configuration by \(\ell=\operatorname{poly}(k)\) bits on the polynomially bounded work regions of a fixed deterministic multitape decider. With \(O(k^2)\) space use \(\ell=O(k^2)\); pad \(\ell\) up to at least \(k\) (and at least the input length) by adding inert zero coordinates, so that \(\ell\ge k\) in the stage count \(J=O(\ell^3)\) below — without this padding that estimate need not dominate the \(k\) input coordinates. Include all control data and one-hot head positions, with the endmarked read-only input stored separately. An explicit sufficient tape bound may be hardwired in the generator. Legality, equality, start, accepting status and the bounded transition have circuit descriptions uniformly constructible with \(O(\ell^2)\) gates. Check ranges and unique head positions by pairwise tests, select each scanned symbol by disjunction over the positions, apply the fixed transition table, and check the changed symbols and shifted pointers at every cell. Illegal transitions, including out-of-range motion, fail.

Use pointwise Boolean tables on \(l=k+3\ell\) Boolean coordinates, comprising the input, two candidate configurations and scratch for one intermediate configuration. Start with equality or one transition on legal configurations. Square this reachability relation by conjoining two projected copies sharing the intermediate configuration. Eliminate each bit of that configuration by OR of the two restrictions to 0 and 1. Each such elimination is a new pointwise table independent of that bit. The scratch coordinates can then be reused. After \(\ell\) squarings all reachable endpoints are covered, since any simple path has fewer than \(2^\ell\) steps. Check the start and an accepting endpoint, and eliminate their coordinates in the same way. This uses \(O(\ell^2)\) pointwise Boolean gates over projections and restrictions. Projections may be taken to be permutations of live coordinates and substitutions of constants, without repeating a live coordinate inside one argument. In particular the two uses of a shared intermediate configuration occur in different arguments. Coordinate tables and constants start the list.

Make these into multilinear polynomials on \(b=2l\) field coordinates, always returning the completed Boolean table on the first \(l\), independent of the spare \(l\). For one binary gate, use disjoint copies \(X,Y\) of the \(l\) coordinates for its two arguments and apply the unique bivariate multilinear interpolation of its truth table. This uses two earlier calls and a bounded number of field operations. The result is multilinear on the separate arrays. For each \(i=1,\ldots,l\) in turn replace the current polynomial \(T\) by
\[
       (1-X_i)T|_{X_i=Y_i=0}+X_i T|_{X_i=Y_i=1}.
\]
This uses two calls, is multilinear, becomes independent of \(Y_i\), and agrees with the desired identification on Boolean inputs. After the \(l\) steps the table is ready for further gates. The last table on a Boolean input with all spare coordinates zero answers the query. The list has \(J=O(\ell^3)\) stages, each of degree at most \(b\), and each rule uses at most two earlier calls and \(O(bm+m^2)\) ordinary gates by polynomial-basis field arithmetic. Coefficients and wirings can be generated in polynomial time. For the subpower choice all size conditions follow. For \(k=\lfloor N^{1/200}\rfloor\), \(\ell=O(k^2)\) gives
\[
                  J=O(N^{3/100}),\quad
                  a=O(N^{1/100}\log N),
\]
again sufficient. Degenerate input lengths can use the rejecting convention of §4.

The actual language may depend on one such fixed decider, generator and final algorithm. The proof makes no assertion that arbitrary long polynomial-space computations are in NP. Its conclusion is (1), a lower-bound transfer at the original length when the query length and program fit these parameters.
