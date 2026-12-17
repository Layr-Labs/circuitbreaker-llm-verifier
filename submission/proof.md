# A full-$B_2$ lower bound for the simultaneous quadratic tests
With the cut cap $c=59721058693/500000000000$ and bias cap $\beta=21678361/250000000000$ from §A.4, set
$$
 L=1+\frac{1/2-\beta}c,\quad \zeta=10^{-10},\quad
 s_0=\frac{1497697921}{10^{10}},\quad
 d_0=s_0/3,\quad d=(s_0-\zeta)/3=\frac{780051}{15625000}.
$$
**Theorem.** For every sufficiently large integer length $N$ the fixed family below satisfies the declaration in `bound.json`
$$
 C_{B_2}(f_N)\ge (L+d)N,\qquad L+d=4885299564851408343/933141542078125000.
$$
Use deterministic nonuniform acyclic circuits on the input alone, one output, all 16 binary tables, repeated pins, any sharing and depth, exact on every input; count each gate once, inputs/wires/output selection free. Use bit entropies and Boolean arithmetic over $\mathbb F_2$.

**Provenance and structure.** The circuit argument, tree construction, witness and most proof and code are adapted from GoJackzi, Yukon d6eae010, building on Jbenisek, carni-ships and yukonautominer. We build on 0284ec1f and 54167624, adding conditional bias estimates, triple covers and a joint bound on two terms in the tree integral. The zero flip of §A.4 and its eligibility certificate (`flip`) are from Jbenisek, Yukon ab3e98b1, here with mesh $1/384$ and $b\ge-4$. The folded evaluation determinant in §A.3 uses the folded Wronskian idea of Guruswami and Kopparty (Forbes–Guruswami, ECCC TR14-162, Thm. 2.8).

## A. One fixed family
### A.1 Uniform evaluation
Reject for $N<256$. Otherwise all $n=N$ bits are active, called raws. Locally put
$$
 r=4\left\lfloor\sqrt{n\lfloor\log_2 n\rfloor}/4\right\rfloor,\qquad
 t=3r/2,\qquad J=\lceil20n/r\rceil .
$$
Thus $t$ is even and $0<r<t\le n$. Use $F=\mathbb F_{2^s}$ for the least $s$ with $2^s>Jt+1$. Take the lexicographically first monic irreducible binary polynomial of degree $s$ and first primitive element $g$ in the power basis (high coefficients first). Both exist: irreducibles of every degree exist (the roots of $X^{2^s}-X$ form a field), the multiplicative group of a finite field is cyclic, and a generator has degree $s$. Since $Jt=O(n)$, exhaustive divisor and order tests take polynomial time.

For $0\le j<J$ let $A_j$ be the $t\times n$ matrix with entries $g^{(jt+a)b}$, indices starting at zero. Let $H$ swap successive pairs of coordinates $(0,1),(2,3),\ldots$ in $F^t$. Then $M_j=A_j^\top H A_j$ is symmetric with zero diagonal, since $z^\top H z=0$ in characteristic two. Accept precisely when
$$
 q_j(x)=\sum_{0\le a<b<n}(M_j)_{ab}x_a x_b=0\qquad(0\le j<J).
$$
This uses polynomially many polynomial-time field operations. With $W(N)=0$ the verifier accepts iff the witness is empty and the evaluator accepts, so yes inputs have that witness and acceptance implies membership (also for $N<256$).

### A.2 Density and essentiality
The accepting set $S$ has density $2^{-\delta}$ with $\delta\le 2Js=O(\sqrt{n\log n})$. Indeed its binary indicator is the product of one plus each of the $Js$ binary coordinates of the tests, of degree at most $2Js$ after multilinearization. It is one at zero. Fix all bits outside a highest-degree monomial arbitrarily. That monomial survives, so some assignment passes (the sum mod two over its variables is one). Let $\nu$ be uniform on $S$.

Vandermonde gives $A_0$ full row rank over $F$, with no zero columns. Thus $A_0^\top H$ is injective and no column of $M_0$ vanishes. Hence for every raw $a$ some $b\ne a$ has $(M_0)_{ab}\ne0$. The unit vector at $b$ passes, and flipping bit $a$ then fails.

### A.3 Additive exclusion
For any $r$-dimensional binary space $W$ all but at most $8n/r$ indices satisfy $\dim_F\langle A_jW\rangle_F>t/2$. View vectors as polynomial coefficients, low to high. Take a basis $p_i$ of distinct degrees by elimination. The polynomial
$$
 P(Z)=\det[p_i(g^aZ)]_{0\le a<r,\ 1\le i\le r}
$$
has degree below $rn$ and nonzero leading term by Vandermonde on the distinct $g^{\deg p_i}$. Each bad index gives $t-r+1$ roots $g^{jt+b}$, $0\le b\le t-r$, all distinct across starts and indices. At each such point the matrix has rank at most $t/2$, being a row window of the evaluations. Constant invertible row operations make at least $r-t/2=r/4$ rows vanish there, giving at least that multiplicity. Each bad index uses at least $(r/2)(r/4)$ of the degree budget.

Set $k=r=o(n)$ and $K=2^k$. If $A+B\subseteq S$ with both sizes at least $K$, the binary spans of $A+A,B+B$ each have dimension at least $k$ by translation. Take $r$-spaces $U,V$ respectively inside them. Writing $u=a+a'$, $v=b+b'$ for differences and $z=a+b$, the sum of $q_j$ on $z,z+u,z+v,z+u+v$ equals $u^\top M_jv$ by expansion, and vanishes. Bilinear extension gives $(A_j u)^\top H A_j v=0$ for $u\in U,v\in V$. Some index is good for both since $J>16n/r$, impossible because the image spans are orthogonal for a nondegenerate pairing yet their dimensions sum to more than $t$. This excludes such sumsets, including rectangles on any raw partition, and accepting affine spaces of dimension at least $2k$ by splitting directions.


### A.4 Cut and computation
`graph.md` gives a finite-radius equivariant rule on i.i.d. labels of the infinite cubic tree with $\frac32\Pr(\text{edge disagreement})<c_{\rm cap}$ and $\Pr(1,0)=\Pr(0,1)$ by reversal. At $T=-7116061/20000000$, the Grid 12 computation gives $C_{\rm up}=956228443081/8\cdot10^{12}<c_{\rm cap}=59764277693/5\cdot10^{11}$ and certified bounds `mu_lo`, `mu_hi` on the limit $\Pr(1)$: $\mu_-=(5\cdot10^{11}-279629)/10^{12}$, $\mu_+=(5\cdot10^{11}+275443)/10^{12}$; $d_\mu=1/2-\mu_-$.

**Zero flips.** Flip eligible zeros (at least two one neighbors) simultaneously, thinning by independent vertex coins to density $p=86438/10^9$. Ones stay, so a flipped zero loses at least two disagreements with ones and gains at most one with an unflipped zero; edges between flipped zeros agree. By invariance (charge each change to its flipped endpoint) disagreements per vertex ($\frac32$ times edge probability) drop by $\ge p$ and $\Pr(1)$ rises by $p$. Equivariance and reversal persist; radius grows by 1. So $c=c_{\rm cap}-p>C_{\rm up}-p$ and $\beta=\mu_++p-1/2+10^{-12}>1/2-\mu_--p$ hold with strict gaps, allowing finite radius. Only $c,\beta$ carry over to the circuit proof; grid 12 is independent of $n$.

*Eligibility.* Write outgoing center coordinates $(a,b),(w,b),(z,b)$, where $w,z=\ell\pm N$ as in graph.md §1. Set $s(x)=2\sqrt2 x-2\sigma T$, so $z=s(b)-a-w$. Require $b<0$, at least one of $a,w$ negative, and both above $s(b)/3$. Then $z$ is least, two incident edges are closed and the center is zero. Neighbors $a,w$ are ones if each gets two exterior positives. Given the star these are independent, of probabilities $H(b,a),H(b,w)$, at every depth (graph.md §2 prescribes the law at each depth). Least-edge choices are disjoint. The ordered star density in $da\,dw\,db$ is $\gamma W(b,a)W(b,w)W(b,z)/(8\pi)$ by graph.md §§1,5. Replace each $W(b,x)H(b,x)$ for $x=a,w$ by $\gamma\int f(x,t)f(x,s(x)-b-t)\,dt$, $f=WF$, restricting second coordinates to $(0,6)$.

In `flip` take mesh $1/m$, $m=384$, for $b\in[-4,0),x\in[-1,3)$. Refine the positive-half numerator controls of graph.md §5 five times per axis by floored B-spline subdivision (`small` along $t$; along $x$ in 48-bit lanes, masking floors) (index $2j$: mean of $j,j+1$; $2j+1$: $(1,6,1)/8$ at $j$). On a cell the Bernstein controls from four consecutive values $A,B,C,D$ starting one before are $(A+4B+C,4B+2C,2B+4C,B+4C+D)/6$. Take the floored minimum, first along $t$, then along $x$. Subtract 93 units of $2^{-30}$ for the §5 mass error $\eta$, clip at zero and floor to units $2^{-15}$.

Square each $x$ row by discrete convolution in carry-free 40-bit lanes: entries are at most the row's squared norm (Cauchy–Schwarz), checked below $2^{40}$ (`norm`). In mesh units the step convolution $K$ is linear between nodes, with entry $h-1$ (divided by $m$, zero padded) at node $h$. For cells $i,j$ ($b,x$) let $r=-i-1$, $y_j=ms(j/m)$, $A=y_j+r$. Fixing $b$, $ms(x)-mb$ sweeps $[\alpha,\alpha+L]$, $L=2\sqrt2$, $\alpha\in[A,A+1]$: it contains $[A+1,A+L]$, and the rest consists of pieces of $[A,A+1]$ and $[A+L,A+L+1]$ of total length one. So every $b$ in the cell gives $x$-mean of $K(ms(x)-mb)$ at least $(\int_{A+1}^{A+L}K+\min(\mu_0,\mu_1))/L$, the cell value (units $2^{-16}$), with $\mu_0,\mu_1$ the minima of $K$ on those unit intervals (endpoints and inner node). Given $b$ the two neighbor integrals factor. Integral and endpoint values are nonnegative node combinations, weights polynomial in the fractional parts of $y_j,y_{j+1}$ with slopes at most one; `flip` floors each at scale $2^{20}$ minus one unit (absorbing the guard below), takes $L\le2(\mathrm{ROOT}+1)/E$, divides by a floored 64-bit reciprocal in 96-bit lanes and checks $\lfloor y_j\rfloor,\lfloor y_{j+1}\rfloor$ under the guard (`node`). Drop negative cells unless $3j\ge R(i+1)+2$ where $R$ floors $ms$ downward with error below two. When a negative cell survives, $s(b)<0$, so positive cells clear $s(b)/3$. Radical floors use §5's integer root and 10000 outward guard units of $2^{-80}$ (coefficients below 3100; floors cost under three).

Convolve negative cells with themselves and twice with positive cells. This uses carry-free 48-bit lanes: at most $m$ products below $2^{39}$ (`width` checks entries $<2^{19}$). Weight by $W(b,z)$: its argument $3rb-a-w+(\sqrt2-1)T$ is negative since $z<s(b)/3$ implies $z-rb+T<(rb+(3-2\sigma)T)/3<0$. Use its lower endpoint in mesh units, omit out-of-table terms and `expneg` with magnitude rounded up minus two units, floored to $2^{-16}$. The sum $181775549195450324246$ times $3(.39894)^3/(8(3.1416)m^3 2^{48})$ exceeds $p$. This holds at every depth, hence at large finite $J$ by graph.md §3 convergence, so the thinning probability exists.

Evidence (Python 3.12): feed `{"phase":"first"}` and `{"phase":"second"}` separately on stdin to `python3 -IB replay.py`. **Both are required.** They integrate half-open rows $[-96,30)$ and $[30,276)$, compare each nine-integer subtotal with its literal, check both groups of §6.3 and evaluate `finish` on the joint sum, the only rounding; `first` also checks `flip`.

## 1. Weighted finite graphs
By reversal in §A.4 each crossing orientation has probability at most $p_c=c/3$.

Take a subcubic multigraph on $O(n)$ vertices with bounded raw weights totaling $n$ and two sums of bounded submodular edge or star costs, boundedly many per center. Join each missing half-edge to the subdivision vertex of a fresh once-subdivided $K_4$, adding zero weights and costs. Count loops twice and distinguish parallel incidences. In each component the tree of walks without immediate reversal is cubic, the endpoint map locally bijective on incidences. Re-rooting at any lift of the basepoint gives the same projected tree by unique walk lifting, hence deck maps act transitively on each fiber.

Run the rule on independent tree labels and lift each cost to one star or edge. Process base-vertex fibers in fixed order. Integrate each output over the labels of the current fiber, fixing all other labels and previous uniforms. Replace it by $\mathbf1[U<p_v]$ for its conditional mean $p_v$ and one fresh uniform $U$ shared by this fiber. This preserves marginals. For submodular $f$ on sets of ones, order slots by decreasing conditional marginal with prefixes $S_j$. Diminishing returns gives
$$
 f(A)\ge f(\varnothing)+\sum_{j\in A}(f(S_j)-f(S_{j-1})).
$$
The common threshold attains equality, so expected costs cannot increase. Integration commutes with deck maps. Final outputs therefore agree within fibers, even with loops, parallel edges or short cycles.

Only uniforms for fibers meeting the original support can affect an output, by induction since otherwise the output is already fixed. Disjoint projected supports are independent, so fixed radius and bounded degree give $O(n)$ overlapping pairs and variance $O(n)$ per sum and raw mass. Chebyshev at $n^{2/3}$ and a union bound give one cut with both raw masses at least $(1/2-\beta)n-o(n)$ (means $\mu n$ and $(1-\mu)n$, $|\mu-1/2|<\beta$) and sums at most their tree means plus $o(n)$.

## 2. Circuits and carriers
Process gates in topological order. Substitute constants and input signs into each table, reducing repeated sources to one variable. Replace trivial gates by constants or signed references, absorbing signs into all uses. Complement the output producer's table if necessary. These substitutions preserve the function and never increase the original gate count. Essentiality excludes constant or unary outputs. Remaining gates are signed XOR or signed AND (alternating diagonals or one exceptional entry). Let $t$ count the remaining gates. Assume $t\le(L+d_0+1)n$, since larger counts suffice eventually.

Prune again and add a dummy output use, so each producer has at least one use. The connected wiring has $n+t+1$ vertices and $2t+1$ edges, of cycle rank $\xi=t-n+1$. Expand $q$ native uses by $q-1$ binary copy forks (wiring only), giving $2q-1$ carriers of the same bit. Expansion and nonloop contractions preserve rank. Keep parallel edges and loops.

## 3. Raw inputs and bags
A private raw has one native use. Bundle two private raws at a gate, or a twice-used raw with private raws at both recipients. Each type occurs $o(n)$ times. Otherwise take linearly many disjoint bundles by bounded overlap. With $q$ raws and $q-1$ outputs at most half of assignments have singleton fibers. These events are independent on disjoint bundles under uniform cube measure. For their nonsingleton count $Z_*$, $\Pr(Z_*<2k)\le2^{2k}\mathbb E 2^{-Z_*}\le2^{2k}(3/4)^{\Omega(n)}=o(2^{-\delta})$. At an accepting word $2k$ such fibers allow independent binary choices preserving outputs. Splitting them in half violates §A.3.

For raw degree $q\ge2$ merge leaf, first fork and one child, leaving $2q-3$ carriers. For $q\ge3$ choose a child fork preserving all arms. At $q=2$ absorb into the recipient without a private raw if unique, else the earlier recipient. This owner knows the raw initially and supplies the other use even if earlier. Bags hold at most two raws and are trivalent except private leaves and dummy. Designate one retained input per gate in priority order private raw, gate output, degree-$\ge3$ raw (fixed ties). Only pairs of twice-used raws lack designations. Their loopless multigraph has degree at most two, so three matchings suffice by alternating along paths and cycles with a third color for odd closures. In each matching, for any law of the active raw vector $X$,
$$
 \sum I(U;V)\le\sum(2-H(U,V))\le n-H(X)
$$
by subadditivity. Input signs preserve this estimate.

## 4. Pinning and innovations
List $O(n)$ bits $R_i$ including $2q+2$ copies of every producer (raw or gate) at use count $q$ and four pair indicators per gate. Under $\nu$ reveal uniform list entries with replacement. A fresh uniform entry's mean conditional entropy given its index starts at most one. Its expected drop per reveal is the mean $I(R_i;R_j\mid\text{past})$ for independent uniform indices $i,j$, by the entropy chain rule. Telescoping over $\lfloor\sqrt n\rfloor$ steps fixes $a_0<\sqrt n$ pin indices with the latter mean $O(n^{-1/2})$ averaged over outcomes $\sigma$. Pinsker in bits, $2\,{\rm TV}^2\le(\ln2)D_{\rm KL}$, and Cauchy–Schwarz give
$$
 \mathbb E_\sigma\sum_{i,j}|\operatorname{Cov}(R_i,R_j\mid\sigma)|=O(n^{7/4})
$$
by comparison to the product law. For Pinsker, merge outcomes where the first law exceeds the second, and merge the rest. Jensen precludes an increase. Binary divergence in nats has second derivative $1/(x(1-x))\ge4$ in its first probability and minimum zero at equality. Mean raw deficit $n-H(X\mid\sigma)$ is at most $\delta+a_0$. Markov gives covariance sum $o(n^2)$ and deficit $o(n)$ uniformly off $o(1)$ accepting mass (take square-root thresholds on normalized bounds). Fix such a mode and suppress conditioning. Thus fixed bounded-coefficient mode-dependent sums deviate by $o(n)$ with high probability by Chebyshev. An invertible affine chart preserves deficit, bounding each block deficit conditional on the rest by the chain rule.

At an accepting word, fixing one affine operand chronologically per nonlinear gate makes each output affine. Including the accepting equation leaves dimension at least $n-m-1$, so the nonlinear count $m\ge n-2k$. Expand operands as affine forms of raws and earlier formal nonlinear outputs. At each nonlinear gate append a basis of new raw rows modulo previous rows. Write $j_g$ for the increment, $P_g$ for earlier basis values and $N_g'$ for new ones. Prior nonlinear outputs depend only on $P_g$. Fixing the basis and final raw row fixes output, so $n-2k\le R_b=\sum j_g\le n$.

Replace $N_g'$ locally by independent fair bits keeping $P_g$'s law. Deficits $j_g-H(N'_g\mid P_g)$ sum to $R_b-H(\text{basis})=o(n)$. Pinsker and Cauchy–Schwarz give summed TV error $o(n)$, hence $o(n)$ aggregate change for uniformly continuous local scores on fixed alphabets. Products with bounded functions of earlier basis values permit reverse averaging of successive fresh operands, using each replacement boundedly often.

Write $Z=UV$ on signed inputs, carrying output signs to uses. Rank two gives independent fair operands. At rank one take $V$ fresh fair. Either $U$ is earlier or $U+V$ is earlier with both marginals fair. In the latter (unflagged) case $u=\Pr(U=V)$ gives $I(U;V)=1-H_2(u)$ and $z=\Pr(Z=1)=u/2$. In all other cases $u=\Pr(U=1)$ and $z=\Pr(Z=1)$. At rank zero only §5's marginal adjustments are needed.

## 5. The flag forest and affine forcing
Flag a nonlinear slot supplied directly by a nonlinear gate with that sole native use. These links form a forest directed to roots. Write $F=Z_p+\epsilon$ for a flagged bit including both signs. Its raw row is zero, so $b_g$ flags imply $j_g\le2-b_g$. Class $i_g$ is 0 without flags, $A,B$ for one flag at rank 0,1 ($U=F,V=W$), and $T$ for two. Let $o_g$ be successor class (0 at roots), $h_g$ the number of consecutive $B$ successors and $l_g=\min(h_g,3)$. Code `out` is 0 at roots, 1 into $A$, 2,4,5,6 at horizons $1,2,3,\ge4$, and 3,7 into nonroot, root $T$ respectively.

Tag flags from rank-two producers, with ideal marginal $1/4+\epsilon/2$. A special edge is a complemented flag into a $T$-root from a $B$ with complemented tagged input, giving $1-(3/4)/2=5/8$. Correct tagged and special receiving marginals by shifting mass within rows or columns, preserving the other marginal at TV cost equal to the error. Retain fresh independence at $B$. Sole uses and bounded path lengths give aggregate error $o(n)$ by §4.

### 5.1 Affine equations at an accepting word
Process roots in native order. A flagged producer cannot leave its tree before the root by sole use. Expanded nonflagged operands and final output are affine in raws and earlier roots. Substitute roots' certified affine forms. Nonroots must certify constants when requested. Use equations through the given word.

* Without flags, fix a zero operand if present, otherwise both ones. At a root on $11$ instead impose $U+V=0$, making $UV=U$.
* With one flag, if $W=0$ fix that zero. Otherwise certify the flag producer and fix $W=1$ only if the flag is 1 and a constant is needed.
* With two flags, certify both for $11$ and otherwise certify a zero flag of least cost.

Skipped subtrees have no other uses. Let $N_g$ be the number of equations including recursive requests, excluding the final output equation. Imposing this last equation gives an accepting affine space, so $\sum_{\rm roots}N_g\ge n-2k$. Every nonroot has $N_g\ge1+Z_g$ by induction.

Define $L_g$ for zero, one and two flags respectively as $1+Z_g,F_g,0$, replacing the first two by $1,F_g(1-W_g)$ at roots. Put
$$
 G_g=L_g+\sum_{p\to g}N_p-N_g .
$$
Summing $L_g-G_g$ counts exactly the root costs. Without flags $G_g=0$. With one flag $G_g=(1-W_g)(N_p+F_g-1)$, since $N_g=1+W_g(N_p-1)+Z_g$ with the last term omitted at roots.

Use these lower bounds for $G_g,N_g$, the latter needed only at nonroots. For $A$ they are $(2U(1-V),1+2UV)$ at sign zero and $(1-V,1+V)$ at sign one, by $N_p\ge1+Z_p$. For $T$ with signs $e,f$ on inputs $U,V$, in order $00,10,01,11$, they are
$$
 (1+\max(e,f),2-e,2-f,0),\qquad
 (1+\min(e,f),1+f,1+e,4-e-f).
$$
Indeed the discarded cost is the larger on $00$ and the cost for the 1 on mixed pairs. Keep the complementary costs.

### 5.2 Propagation through class $B$
For a $B$ nonroot write $N_g=1+W_g(F_g-1)+W_gN_p$. In every $B$ gain expand the predecessor size to include the first three predecessor bases or stop at the first non-$B$. For $B$ use base $1+W_g(F_g-1)$, for $A,T$ use their stated size bounds, and for zero flags use $1+Z_g$. Drop any remaining nonnegative tail. A base $i$ steps before the gain has multiplier the final $1-W$ times $i-1$ intervening $W$'s, giving mean factor $2^{-i}$ by successive reverse averaging. The $B$ base itself then averages to $(1+\Pr(F_g=1))/2$. This calculation has total error $o(n)$ by §4 since the windows have bounded length and each gate on a flagged path has at most one successor. The direct $B$ gain term $(1-W_g)(F_g-1)$ averages to $(u-1)/2$, $u=\Pr(U=1)$.

Let $K_g$ be the expected base, and $G'_g$ the expected local gain bound at $A,T$, zero without flags and $(u-1)/2$ at $B$. Each base contributes to $\min(h_g,3)$ successive gains, with total multiplier $1-2^{-l_g}$. Hence the ideal charges
$$
 C_g^*=\mathbb E L_g-j_g-G'_g-(1-2^{-l_g})K_g
 \quad\text{satisfy}\quad \sum_g C_g^*\ge-o(n)
$$
by the root lower bound and $\sum j_g\le n$. Root size bases have coefficient zero.

## 6. The entropy inequality
### 6.1 A weighted cover
To prove $\sum J_g\ge n-o(n)$ process roots as in §5 by a finite tree of affine restrictions with branch weights summing to one. Take preimages under the certified affine forms, allowing redundant and inconsistent equations. Branch weights use only mode and certified values. Impose the requested constancy or affinity, then append the accepting equation. Leaves are empty or accepting affine spaces of size at most $2^{2k}$.

Let $w(x)$ sum path weights of leaves containing $x$. Then $\sum_x w(x)\le2^{2k}$. For a word in the mode, normalize at each step over branches containing it. Their total original weight is its positive local inclusion (a zero-frequency split cannot be needed in this mode). By path expansion the expected product of inclusions under this walk is $w(x)$. Jensen bounds $-\log_2 w(x)$ by expected summed negative log inclusions. Relative entropy against normalized $w$ gives
$$
 n-o(n)=H(X)\le 2k+\mathbb E[-\log_2 w(X)].
$$
We bound the expected cost by $\sum J_g+o(n)$. Use fair binary splits (cost 1) except at rank-one zero-flag roots, where actual mode frequencies cost the split entropy on average. Skipped subtrees may be overcharged.

**Elementary requests.** For the default zero-flag constant request give weight $1/4$ to each of the three lines joining two distinct zero corners of $UV$ and to the singleton $11$. The cost is $1+Z$. For a zero-flag root use the following affine charges.

* At rank zero let $S_c=2^{42}$, $x=\lfloor19441801 S_c/10^8\rfloor/S_c$, $y=\lfloor22663720 S_c/10^8\rfloor/S_c$ and $P_*=(x,y,y,1-x-2y)$ in order $00,10,01,11$. For each law $P$ below use pair lines with inclusion vector $2P$. This lies in $[0,1]^4$ with sum two, whose extreme points are pair indicators (two fractional coordinates permit a perturbation). Every function is affine on a pair. Charge the least ideal expectation of $-\log_2(2P_i)$ over $P=P_*,R,Q$ or the transpose of $Q$ interchanging the middle entries. For $R,Q$ respectively floor $(212,227,227)/1000$ and $(204,216,238)/1000$ componentwise on the same grid and complete to mass one. All entries are in $(0,1/2)$. These bounded costs and permutations allow the same aggregate TV estimate as below.
* At rank one split the earlier operand, or split $U+V$ when both contain the innovation. On either value the product is affine. Charge $H_2(u)$ where $u$ is the earlier one-probability or the equality probability in the latter case.
* At rank two split one operand fairly and charge 1.

For a zero-flag nonroot except `out=2`, sharpen the constant cost $1+Z$ as follows. Choose a reference corner law $R$: $P_*$ at rank zero, at rank one the ideal law with $u$ replaced by $a=\lfloor59S_c/100\rfloor/S_c$, and uniform at rank two. For `out=7` at rank one maximize the log deduction below over $a=y/S_c$ with integer $S_c/2\le y\le\lfloor 2S_c/3\rfloor$, using the ideal mode law. In the rank-one case two corners have mass $a/2$ (both $U=1$ corners for the independent case, both equal corners in the other case), the rest $(1-a)/2$. Use the singleton $11$ with weight $R_{11}$ and, for each other corner $i$, the line through the other two zero corners with weight $1-R_{11}-2R_i$. These are nonnegative (at rank one use $1/2\le a\le 2/3$, hence $R_{11}+2R_i\le3a/2\le1$) and sum with the singleton to one. Inclusion is $2R_i$ on the zero corners. Thus subtract $\log_2(4R_i)$ from the default cost pointwise, averaging to the deduction $(1-u)\log_2(2-2a)+u\log_2(2a)$ at rank one. These costs are uniformly bounded since the reference masses stay bounded away from zero. Even with mode-dependent maximization, replacing the law changes every candidate expectation by at most a common constant times TV, so the aggregate error remains $o(n)$.

At $A$ request its parent constant and split $W$ only if $F=1$ and constancy is needed, charging $u$ for constancy and 0 for affinity. Nonroot $T$ requests both parents constant at no own cost.

**Runs of $B$.** In a maximal run $P\to B_1\to\cdots\to B_r$ with $r\ge2$, split $W_{r-1},\ldots,W_1$ fairly backwards until a zero. A zero fixes that product, hence the last flag $F_r$ by propagation through known later values with all signs. If all were 1 request $P$ constant. Now $Z_{B_r}=F_r W_r$. Split $W_r$ only for a constant request with $F_r=1$, charging $u_r=\Pr(F_r=1)$ for constancy and 0 for affinity.

Querying $W_i$, $i<r$, requires the next $a=\min(r-1-i,3)$ operands $W_{i+1},\ldots,W_{i+a}$ all 1, costing at most $2^{-a}$ up to §4 errors. Similarly charge $P$'s own cost only on $W_1=\cdots=W_{\min(r-1,3)}=1$. Reverse averaging gives factor $2^{-\min(r-1,3)}$ on the adjusted mean constant cost, $u_P$, or 0 for zero flags, $A,T$, respectively. Budget ancestors in full. For $r=1$ with $P$ of class $A,T$ request $P$ constant and treat $W_1$ as the last operand above.

**Triple covers.** For $(UV+\epsilon)W$ with parent product $UV$, use the seven planes avoiding $111$ ($UVW=0$) and seven lines through $111$ for affinity. Equal plane weights $5/42$ and line weights $1/42$ give inclusions $1/2$ except $1/6$ at $111$. Charge $1+2\alpha\mathbf1_{111}$, where $\alpha=24727/31202$ and $3^{15601}<2^{24727}$.

We can multiply inclusions by $4R_i$ for parent corner $i$ and reference $R$ as for constant requests, with rank-one $1/2\le a\le.6$. Permute the three zero corners (affine, preserving $UV$) to put the larger rank-one masses at $00,11$. At $.6$ use plane weights $(1,1,0,1,2,2,1)/10$ in mask order 1 through 7 (odd inner product with the point translated by $111$, bits $U,V,W$ weighted $1,2,4$) and $.2$ on the line $000,111$. This gives $(.6,.4,.4,.6,.6,.4,.4,.2)$. Interpolate from uniform. For $P_*$ put $2R_{11}/21$ on each line. Let $d_j$ on points $j\ne111$ be desired inclusion less line weight. Each plane gets half its sum of $d_j$ minus a quarter of the total, positive by substitution (minimum $>.009$). Each point lies on four planes, each pair on two, proving the inclusions. Total weight is one by counting incidences with $111$ counted thrice.

At a complemented $A$-root input from a zero-flag parent use this modified cover with probability $.4$, otherwise the earlier strategy. The parent log deduction persists in both strategies. Each cost changes from its uniform counterpart by $-\log_2(4R_i)$, including both points over $11$. Mixtures can use the mean charge by convexity of negative log. Writing $u,v,z$ for probabilities of flag, $W$ and product, add $.4(2\alpha(v-z)+u-1)$ to $J_A$ since $\Pr(111)=v-z$.

For a single $B$ after a zero-flag parent $P$ (`out=2` at $P$), put $p=\Pr(Z_P=1)$ and $u=\Pr(UV+\epsilon=1)$. Affinity costs $J_P=1+\alpha p$ by the unmodified cover and §4. For constancy with sign zero resolve $P$ and split $W$ if needed, costing $1+p+u$. With sign one split $W$ first and resolve $P$ only on 1, costing $1+(1+p)/2$. Thus charge $B$ additionally $u+(1-\alpha)p-\epsilon u/2$ for constancy.

If $P$ has rank one deduct half its rank-one log correction from $J_P$, maximizing as for `out=7` up to $a=.6$. For affinity mix the two covers equally, and for sign-zero constancy mix default and sharpened parent requests equally. Log concavity gives this deduction, with mixed inclusions at most $(.5+.6)/2=.55$. For sign-one constancy use the sharpened request on $W=1$, giving the same deduction by §4. All errors total $o(n)$ as before.

**Two-flag roots.** Choose uniformly which parent to request constant first. If its flag is zero skip the other, else request the other affine. Halve each parent's own constant charge. A zero-flag parent requested affine splits one operand fairly, so charge the root half the opposite flag probability for each such parent. Other affine requests have zero additional own charge. Budget ancestors fully, including $J_P$ above. Choose the order before any restrictions here, so both orders are compatible with every word.

For each parent with flags of its own subtract at the root $3/8$ of the probability that the opposite flag is zero, using $1/2$ instead on a special $5/8$ edge. Indeed, if $C,A$ are this parent's hypothetical full subtree costs at the word for constant and affine requests, and $F$ is the opposite flag, the fair-order average is $(C+A)/2-(1-F)A/2$. First budget $(C+A)/2$, including the affine request even when skipped. Such a request costs at least $3/4$ pointwise: it includes a constant request, a fair split in a longer run, or the three-operand affine cover. The special case always uses the three-operand affine cover, costing at least 1. Constant requests here cost at least $3/4$ recursively, grouping a single $B$ with its zero-flag parent. Such a group starts with a split or a parent request of inclusion at most $.55$. Other zero-flag constant inclusions are at most $.59$ with $8(.59)^4<1$ (`out=7` is never inside a skipped subtree). Other gates start with splits or recursive requests. For this comparison the skipped request is priced hypothetically at the given word; all its costs depend only on operand values there, independently of the compatible branch choices. It shares no producers within the flag forest with the other request. The full prior budget covers that hypothetical price, including the earlier charges in a run. The skip occurs with half the stated probability.

Thus `gain.py` uses these charges with 1 for $B$ feeding $B$, halving for `out=7` and factor $2^{-\min(h_g-1,3)}$ if $h_g\ge2$. Sole uses prevent duplicate requests. All averaging errors sum to $o(n)$ by bounded window multiplicity in §4.

### 6.2 Physical credits and the finite inequality
For a bit $Y$ write $D'(Y)=1-H(Y)$ and $t_Y=|1-2\Pr(Y=1)|$. Before further contractions let $S_0$ sum $D'$ over all carriers and $I=I(U;V)$ at each designated gate (including XOR). Thus ordinary carriers cost $H(Y)$, designated inputs $U$ cost $H(U\mid V)$; designation need not match ledger order. At **every** gate put $\Delta=\min(I,H(U,V\mid Z))$ with $Z$ its output. For nonlinear gates put
$$
 E_g=D'(Z)+c_uD'(U)+c_vD'(V)+I,
$$
using $c_u,c_v=0$ on flagged operands and 1 otherwise, $c_z=1$. All transfer weights $\eta$ vanish.

**Transport of bias.** For the bias functions and their verification, write $(h_f,a_f,M)=(.0215,.086,.004135)$ and $(k,d,b)=(.07,.083,.269)$ locally, with exact decimals. Use
$$
 f(t)=\max(0,\min(M,k(t-d),h_f-a_f t)),\quad
 g(t)=\max(2f(t),\min(M,\phi(t-b))),
$$
where
$$
 \phi(u)=\max(0,.01975u,.02316u-.0001364).
$$
Then $2f(t_Y)\le g(t_Y)\le D'(Y)$. Indeed $g(t)\le.14(t-d)_+$, dominated by $t^2/(2\ln2)$ by completing the square, and Pinsker applies. Here $\ln2<.694$ by the exponential series.

At an XOR with input biases $x\ge y$ and output bias $t$,
$$
 f(t)\le g(x)+g(y)+I+\Delta .
$$
Assume $g(x)+g(y)+I<M$ and $f(t)>0$. With $s=(x-b)_++(y-b)_+$, Jensen gives $2\phi(s/2)\le g(x)+g(y)<M$ since neither cap binds, so $s<.196$. Each bias is below $.465$, hence each entropy exceeds $.535$ by concavity. Thus $H(U,V\mid Z)\ge H(U)+H(V)-I-1>I$, giving $\Delta=I$. Assume also $2I<M$.

Complement as needed to represent inputs by signs $A,B$ of means $x,y$, preserving the absolute product mean. For $q=\operatorname{Cov}(A,B)$ Pinsker gives $|q|\le\sqrt{2(\ln2)I}<.055$. Given $A=\pm1$, the conditional mean of $B$ shifts by $d_\pm=\pm q/(1\pm x)$. Averaging binary divergence to the marginal law by Taylor’s integral formula in the mean coordinate (second derivative $1/(1-z^2)$ in nats, first derivative zero at $y$) gives
$$
 2(\ln2)I=\sum_\pm\tfrac{1\pm x}2 d_\pm^2
 \int_0^1\frac{2(1-r)\,dr}{1-(y+rd_\pm)^2}.
$$
The outside coefficients total $q^2/(1-x^2)$ with proportions $(1\mp x)/2$. For $q=0$ the next inequality is immediate. Otherwise normalize these weights and the density $2(1-r)$. The averaged argument is $y-2xq/(3(1-x^2))\ge y-.022$. By convexity of $1/(1-z^2)$,
$$
 q^2\le 2(\ln2)I(1-x^2)(1-(y-.022)_+^2)
 \le 2(\ln2)I(1-(w-.011)_+^2)^2
$$
by AM-GM and convexity of the squared positive part, $w=(x+y)/2$. Thus $t\le w^2+|q|$ gives by completing the square
$$
 f(t)-2I\le k[G(w)-d],\qquad
 G(w)=w^2+.694(k/4)(1-(w-.011)_+^2)^2.
$$
This function $G$ is increasing and convex on $[0,.465]$ by differentiation. Since $w\le b+s/2$ and $k[G(b+u)-d]\le2\phi(u)$ by substitution at $0,.04,.098$ and convexity between these breakpoints, the claim follows.

At a nonlinear gate define $B_g$ by adding $f(t_U)+f(t_V)$ only for gates without flags and subtracting $g(t_Z)$ only at roots. Then
$$
 S_0+\sum_{\rm all}\Delta\ \ge\ \sum_{\rm nonlinear}(E_g+\Delta_g+B_g)-o(n).
$$
Indeed allocate $D'$ for each unflagged input of a nonlinear gate, plus its indicated $f$ bonus. For an XOR recipient allow instead $g$ per operand. A nonlinear producer with one use pays $D'$ for its own output: the receiving nonlinear slot is flagged, or the root discount supplies $g$ for an XOR. A nonlinear producer with $q\ge2$ uses has $2q-1$ copies of $D'$. After own charge $D'-g$ and $qD'$ for uses, $(q-2)D'+g\ge qf$ remains. An XOR producer with $q\ge2$ has $(2q-1)D'\ge q(D'+f)$ and no own output charge. With one use it pays the ordinary deficit and can supply the extra $f$ via its two input allowances and its own $I+\Delta$ as just proved. Dummy uses need nothing. Raw producers with $q\ge6$ have $2q-3\ge3q/2$ carriers; at smaller $q$ total demand is $o(n)$ by subadditivity and the mode deficit. Missing designations lose $o(n)$ by §3.

Use these scores on ideal laws (§4). At positive rank drop $\Delta$ from the nonlinear side, except that in the dependent rank-one case replace the two zero bonuses by $f(|1-2u|)$. Indeed $I=1-H_2(u)$, $H(U,V\mid Z)\ge H_2(u)$, and for a nonzero bonus $|1-2u|<.30$, so $\Delta=I\ge 2f(|1-2u|)$. Call the resulting summand $E_g^\star$. With $(\beta_{\rm led},\theta,\kappa)=(853884104,528074751,643813816)/10^{10}$ the local inequality is
$$
 E_g^\star\ge\beta_{\rm led}j_g+\theta C_g^*+\kappa J_g+\zeta+\mathcal L_g .
$$
Here $\mathcal L_g$ is a signed linear combination of balances. To specify it exactly use the array `W` of `_semantic_verify` divided by $10^{10}$, omitted entries zero. Add each statistic at the flag consumer and subtract at the producer. Write $q$ for its signed one-probability, $z_p$ for its unsigned producer probability, $\epsilon$ for its sign and $\psi(q)=\min(q,1-q)$. A marked edge has a zero-flag producer and class-$T$ consumer.

| Indices | Edges | Statistics in order |
|---|---|---|
| 3–8, 19–24, 35–40 | into $A,B,T$ respectively | $1,\psi(q),\epsilon,q,z_p,$ tagged indicator |
| 51–52, 53–54 | producer $l_g=2,3$ respectively | $1,\psi(q)$ |
| 66–67 | marked | $1,\psi(q)$ |
| 68–70 | into $T$-root | $1,\psi(q),q$ |
| 71–74 | zero-flag parent into $B$ | $1,\psi(q),q,\epsilon$ |
| 75–77 | marked into $T$-root | $1,\psi(q),q$ |
| 78–79 | tagged into $T$-root | $1,\epsilon$ |
| 80 | special $5/8$ edge | $1$ |

Additionally put $.0007$ in $\mathcal L$ at any producer with flags sending a complemented flag into $A$, subtracting it at the recipient only for a root. Each subtraction has a distinct corresponding addition, so this extra sum is nonnegative.

At $B$ the incoming depth is $\min(3,h_g+1)$. Since $\psi(q)=\psi(z_p)$, the tabulated balances cancel on true laws and sum to $o(n)$ on ideal laws. Transfer entries 9,25,41 are zero.

### 6.3 Verification over whole probability domains
The 563 tuples in `configurations` cover $b_g,j_g$, outgoing code, marked count, tag code, flag signs and outgoing sign. At $T$ order marked first (tagged first among these), special last. Encode tagged count plus three times special count. Special slots are complemented and unmarked at a root. For one flag encode 1 if tagged, 2 for other zero-flag parents into $B$ or complemented into an $A$-root, else 0. `fixed_margins` imposes §5's tagged and special marginals.

In `row` use $u,v,z$ for marginal and product probabilities with §4's equality convention. Drop $\Delta$ at positive rank after funding the dependent-case bonus. Rank two has $(1/2,1/2,1/4)$. Rank one has $v=1/2,z=u/2$ and input credits including information $c_u(1-H_2(u))$, also in the dependent case where $c_u=c_v=1$. Thus `rank_positive` needs only tangent bounds on negative binary entropies and a split at $1/2$ for $\psi(u)$ or the tagged point. For rank one the zero-flag bonus is $f(|2u-1|)$; its minimum on a half-interval and the separate affine log correction's minimum occur at endpoints. For `out=7,2` lower bound the maximum deduction throughout each interval with the feasible $y$ given by clipping its scaled midpoint. For `out=2` take the maximum with zero (allowed by $a=1/2$), still monotone. At a root bound $g(1-u)$ above by the smaller of $2M$ and the maximum of $0,\min(M,\phi(.731-u)),2(h_f-a_f(1-u))$ on that interval. Remaining lower bounds are affine, tested at endpoints. Rank two has $f(0)=0$ and pays $M$ at roots.

The rank-zero corner masses are $(1-u-v+z,u-z,v-z,z)$. Compute the affine part at all corners, keeping clips separate. All reference log adjustments are linear in them, with attenuation as in §6.1. Check both branches for $\Delta$. In the first branch and for flagged gates start with a flat penalty $2M$ at roots, dropping bonuses. For an unflagged gate in the second branch, bound $f(|2u-1|)$ below by the minimum of $.07(2u-1-.083),h_f-a_f(2u-1),M$ (trivial for $u<1/2$); likewise for $v$. At roots bound $g(|1-2z|)$ above by the maximum of $0,\phi(1-2z-.269),2(h_f-a_f(1-2z))$ since $|1-2z|\ge1-2z$, and for $z>1/2$ the last term dominates $\phi(2z-1-.269)$ by its positive intercept at $1/2$ and larger slope. `cases` checks every combination of these affine forms up to interchanging the unflagged operands, a symmetry of all other terms. At a root use $R$ for two rising input lines and $Q$ for a rising line paired with the constant, in that order. Use $P_*$ otherwise. The minimum charge is symmetric under swapping. Each choice upper-bounds it. In `cases` the original reference term for a root cancels exactly at the integer log precision when replaced, since attenuation is one. Each case has its own group, indexed by 32 times the tuple index plus case number, both zero-based.

* With $H(U,V\mid Z)$ the joint entropy cancels. The entropy terms are $(1-c_u)H_2(u)+(1-c_v)H_2(v)-(1+c_z)H_2(z)$. For negative input clip coefficient $a$, use $a\psi(x)\ge aH_2(x)/2$ by entropy concavity on each half. `branch_one` checks remaining coefficients nonnegative except the last entropy, which uses a tangent lower bound. At fixed $z$ the concave remainder has minimum on the zero-face triangle at a vertex, or, with $u$ fixed, at $v=z,1-u+z$. With both fixed use $\max(0,u+v-1)\le z\le\min(u,v)$. These vertices are affine in $z$, so check interval ends.
* With $I(U;V)$ use
$$
 (2-c_u)H(U)+(2-c_v)H(V)-2H(U,V)
 =(2-c_u-c_v)H(U)-c_v H(V\mid U)-(2-c_v)H(U\mid V).
$$
For $0<p<1$ use $-H_2(x)\ge(1-x)\log_2(1-p)+x\log_2p$ by relative entropy. Five supports cover the four conditional rows and $-H_2(z)$. Multiplying by conditioning mass makes each bound linear, including at zero mass. A nonpositive $v$ clip uses the same coefficient times a convex combination of $v,1-v$. A negative $u$ clip is split at its kink. For a positive $z$ clip either retain concavity or check both affine branches. With $u$ fixed the free columns have masses $1-u,u$, each independently distributable over two entries. Their four extreme points vary affinely with $u$, so concavity reduces each slab to its endpoints. For two fixed marginals use the two segment ends above. A single fixed second marginal is swapped first. `coverage` checks both branches span the domain without gaps, even for a singleton.

For a flagged root in the second branch let $p$ be the support for $-H_2(z)$, $x=|1-2p|$ and $t=|1-2z|$. The tangent has slack at least $(t-x)^2/(2\ln2)$ by Pinsker, and $c_z=1$. Since $g(t)\le\max(0,.14(t-.083))$, completing the square bounds the penalty net of slack above by
$$
 \min(2M,\max(0,.14(x-.083)+.00686)),
$$
using $.14^2\ln2/2<.00686$. Thus `check_plane` adds back the difference from $2M$, rounded down at scale $10^{10}$, at all four corners.

Arithmetic scales are $2^{42}$ for probability, $2^{62}$ for logs, $10^{10}$ for multipliers and $12480800$ for affine coefficients (divisible by all row denominators, including attenuation). For $1\le x/y\le2$ the log routine sums $2\sum_{j=1,3,\dots,23}t^j/j$, $t=(x-y)/(x+y)$, with tail at most $2t^{25}/(25(1-t^2))$ by the geometric series. Floors and ceilings propagate through positive terms. `loglo` removes a binary exponent, uses a lower seven-bit mantissa table, then three positive terms for the residual and the upper $\ln2$ divisor. `entropy` uses upper mantissa logs divided by lower $\ln2$ for subtractions, treating zero mass as zero. Thus positive interval tests suffice. The table only proposes supports. Every rounded support is checked as supplied. Grid values use differences in units $2^{-21}$ followed by direct integers at scale $2^{42}$. Rank-one endpoints stay even in scaled units (dyadic bisections only at widths $\ge8$), so halving them is exact. Both bisection loops shrink integer widths or fail at guards. The two independent groups yield $(4065,1545,1076)$ and $(24,1,43)$ checks for slabs, first branches and positive ranks.

Summing over nonlinear gates, using §§4–6, continuity of $f,g,\Delta$ and $m\ge n-o(n)$, gives (left sum over all gates)
$$
 S_0+\sum_g\Delta_g\ge(\beta_{\rm led}+\kappa+\zeta)n-o(n)=s_0n-o(n).
$$

## 7. From credits to a contradiction
### 7.1 Contracting private inputs
Mark each gate having exactly one private raw $X_g$ and a retained other arm $V_g$. Only $o(n)$ private raws are unmarked by §3 and the ownership rule. Denote its output by $Y_g$ and first outgoing carrier by its stem. For an accepting word at most $2k$ marked gates are constant in their private bit. Otherwise all their private bits can vary simultaneously by native induction, violating §A.3. Thus their masking probabilities sum to at most $2k$.

Group marked bits by the earliest native consumer of $Y_g$, dummy last. Each group $A_i$ has size at most two. Let $P_i$ contain all unmarked raws and earlier groups, and $E_g'=(P_i,A_i\setminus\{X_g\})$. The other input $V_g$ depends only on $P_i$, since every marked output used in its computation has its first use before group $i$. For a stem entering a sole consumer without private inputs, that consumer's other input is determined by $E_g'$ (an additional direct marked supplier can be in the same group). Hence
$$
 1-H(X_g\mid E_g')\le |A_i|-H(A_i\mid P_i),\qquad
 1-H(Y_g\mid E_g')\le1-H(X_g\mid E_g')+\Pr(g\text{ masked}).
$$
Unmasked gates are bijective in the private bit. Summing gives $o(n)$ since each group deficit occurs at most twice and the deficits sum to at most $n-H(X)$. On a contracted designated input $U$ the lost credit $1-H(U\mid V)$ is at most $1-H(U\mid E_g^\prime)$ when $V$ is known given $E_g^\prime$. This covers each marked leaf and each designated stem. A stem into a fork is ordinary. A consumer with a private raw is itself marked and designates that raw. Also $\Delta\le I$ costs $o(n)$ at marked gates and at all consumers losing a stem input, by these same bounds.

Contract marked leaves. The resulting degree-two marked bags point along their stems in native order, forming disjoint chains ending at unmarked bags, at most three chains per endpoint. For a large fixed integer $B$ contract successive groups of $\lfloor B/5\rfloor$ marked bags along each chain from its free end, merging the short residual into its endpoint. Each marked bag has one raw, so the resulting raw bound is $B$ for large $B$. At most $O(n/B)$ marked pieces remain. All these contractions preserve rank. With $E$ remaining edges and $S'$ retained credits (remove credits on contracted carriers), the degree sum gives
$$
 E=3\xi-3+\sum_v(3-\deg v)\le3(t-n+1)+o(n)+O(n/B),\qquad S'\ge S_0-o(n).
$$
Indeed only the remaining marked pieces, dummy and unmarked private leaves can have positive deficiency.

### 7.2 Internal raw arms
Here $U$ denotes the designated input regardless of flag order. Expose a gate (XOR included) when it has a designation and both input arms remain as carriers (including any loops). We show $\sum_{\rm unexposed}\Delta_g=o(n)$. Lost leaves and stems use §7.1, missing designations §3. For a twice-used raw $X$ absorbed at $g$, only the other input $U$ can be designated. The internal $X$ costs zero, and a retained designated arm costs $H(U\mid X)$. Count the copy carrier to the other consumer separately.

For an earlier owner $g$, group all raws by first native use, with groups $A_i$ of size at most two and preceding raws $P_i$. The other operand is determined by $P_i,A_i\setminus\{X\}$. Therefore
$$
 \Delta_g\le I(U;X)\le 1-H(X\mid P_i,A_i\setminus\{X\})\le |A_i|-H(A_i\mid P_i).
$$
Summing costs at most twice the mode deficit. A later owner has an earlier private recipient $h$ with private raw $Y$, outside the $o(n)$ double-private exceptions. All but $o(n)$ raws have biases in $[1/4,3/4]$ by the deficit. A nonlinear $h$ is marked (the arm from $X$ remains) and then masked with probability at least $1/4$, so only $O(k)$ such recipients occur. For affine $h$ use the chart $(X,Y)\mapsto(X,X+Y+\epsilon)$ for all these disjoint pairs. In this chart replace $h$ by the second coordinate, so $X$ is first needed at the later owner. Apply the same first-use estimate in this chart. This estimate leaves physical owners and carriers unchanged.

### 7.3 Directional costs
For a fixed direction charge an ordinary incoming crossing its carrier cost and zero otherwise. At an exposed gate set
$$
 j=H(U,V),\quad a=H(U\mid V),\quad b=H(V\mid U),\quad
 D_*=\max(a,b,H(Z)),\quad B_*=\max(b,D_*-a),
$$
with $U$ designated. For incoming crossing indicators $A_U,A_V$ replace the charges by
$$
 (D_*-B_*)A_U+(D_*-a)A_V+(a+B_*-D_*)\mathbf1[A_U\lor A_V].
$$
The coefficients are nonnegative, and the four costs are $0,a,B_*,D_*$. Since $j-a=H(V)$, $H(V)-B_*=\min(I,j-D_*)=\Delta_g$ (both marginal entropies dominate $I$). For receiver bit $z$ and supplier bits $x,y$, the three indicators are $z(1-x),z(1-y),z(1-xy)$, submodular by nonpositive mixed differences. Complement all bits for the reverse direction. Identified inputs simply restrict the state, with a loop contributing no crossing. On the tree their means are bounded by $p_c,p_c,2p_c$. Thus the mean charge is at most $p_c(a+B_*)$. Other carriers retain their nonnegative costs. Fix the mode before cutting. By §1 there is a cut with both raw counts at least $(1/2-\beta)n-o(n)$ and both directional costs
$$
 W_{\rm dir}\le (c/3)(E-S'-\sum_{\rm exposed}\Delta_g)+o(n).
$$

### 7.4 Deterministic simulation and counting
Fix the mode and cut publicly. Each party knows its own raw bits. Follow a fixed native order with forks after their producers. Send each crossing bit at its consuming event and evaluate gates at their owners. Owners know absorbed raws initially. Gate and routing events within a bag still follow native order. At ordinary gates arrange any incoming transmissions for the other operand before the designated one. At an exposed gate with one crossing the receiver already knows its local operand. With two crossings both suppliers lie on the opposite side, which sends just the signed output to the gate owner, omitting both inputs. Subsequent uses still start at that owner. The output owner announces acceptance.

For counting, weight each received bit by its mode probability, conditional on the known other operand for designated crossings or exposed single crossings, otherwise unconditional. Use a fair law for null conditions and mix every distribution with fixed fair weight $\omega>0$. Charge negative binary log weight. The mean cost of each bit is at most its corresponding entropy plus $-\log_2(1-\omega)$, hence covered by §7.3 up to this excess. The sums are bounded-coefficient combinations of §4's list plus constants, since an input pair determines each conditional charge and producer copies cover repeated transmissions. For fixed $\epsilon>0$ choose $\omega$ sufficiently small, then both realized costs are at most $W_{\rm dir}+\epsilon n$ outside $o(1)$ mode mass by §4. Each side announces whether its received cost passes.

Each transcript passing both tests and accepting is an accepting rectangle on the raw partition. Given the announcements so far, each next bit restricts only the speaking party's inputs. No mode test is needed. For fixed receiver raws its received bits determine all its sends. Successive receiver distributions are normalized and depend only on this local history. Hence products of weights sum to at most one over possible receive strings, by branching in schedule order. Each passing string has weight at least $2^{-W_{\rm dir}-\epsilon n}$. Including the constant number of announcement bits gives at most $2^{W_{\rm dir}+\epsilon n+O(1)}$ passing transcripts per receiver word.

If $t\le(L+d_0-\tau)n$ infinitely often for fixed $\tau>0$, the credit bound and $3d_0=s_0$ give $W_{\rm dir}\le(1/2-\beta-c\tau)n+O(n/B)+o(n)$ since $c(L-1)=1/2-\beta$. Fix $B$ large enough, then both sender raw counts, each at least $(1/2-\beta)n-o(n)$, exceed their directional costs by $\gamma n$ for some fixed $\gamma>0$. Take $\epsilon<\gamma/2$. Assign each passing rectangle to a side of size $<K$ by §A.3. For each direction and each fixed receiver word the possible words on this thin sender side number at most $K2^{W_{\rm dir}+\epsilon n+O(1)}$. Dividing by the sender cube size and summing over both directions and at most $2^{a_0}$ modes gives cube fraction $2^{-\Omega(n)}$. But these words cover $1-o(1)$ of accepting mass, of cube density $2^{-\delta}$ with $\delta=o(n)$. This is impossible.

Thus for each fixed $\tau>0$ eventually $t\ge(L+d_0-\tau)n$. Set $\tau=\zeta/6$. Since $n=N$ and $d_0-\tau=d+\zeta/6$, the original circuit has at least $(L+d+\zeta/6)n\ge(L+d)N$ gates at every sufficiently large integer length. This proves the empty remainder and hence the projected liminf.

# Appendix to the tree proof
Sections 1–7 of the tree proof are in `graph.md`. We continue with its notation and equation numbers.

## 8. Integration, exterior and conclusion
### Quartic estimates
The range bound uses $[0,1]$ for nonconstant even-even monomials and $[-1,1]$ otherwise. `_prod_coeffs` keeps total degrees through four, charging higher terms by absolute products and adding each input error times the other polynomial norm and the error product once. The uniform square mean of $x^iy^j$ is $1/((i+1)(j+1))$ for even-even powers and zero otherwise. Thus the mean at scale 45 uses weights $45,15,15,9,5,9$ for $(0,0),(2,0),(0,2),(4,0),(2,2),(0,4)$. `avgprod` returns $1575$ times the exact mean of the product of the two quartics, including the even-even monomials of total degree 6 and 8 (means $1/7,1/15,1/15,1/7,1/9,1/21,1/25,1/21,1/9$, all dividing 1575), and a ceiling of $1575$ times a remainder bound. For the remainders $E|x^iy^j|=1/((i+1)(j+1))$ gives $E|P|\le\sum|c_{ij}|/((i+1)(j+1))$ (denominators dividing 360), so $sE|P|+rE|Q|+rs$ bounds $|E[(P+e)(Q+d)]-E[PQ]|$ for arbitrary, spatially varying remainders $|e|\le r$, $|d|\le s$ (no cancellation or constancy of $e,d$ is assumed). `_prod_coeffs` retains the pointwise norm charge.

`moments` precomputes the entries $1575 E[P x^i y^j]$ with a zero remainder slot; `avgft` takes their dot product with the other polynomial, preserving the same error charge. In `one` the weighted variables of §4 are used, now with $J=WJ_0$, $e=f-A,\ g=u-B$. By (2) the product for $V$ uses $f'$ times
$$
 2g-J+Z=2u-A-B-J=(u-A)-(J-g)
$$
with factor $3/2$. This last form charges the uncertainty of $B$ only once. The density uses $(f'(3Z-J)+2Au')/2$, distributing the two over both mean and error. Since the reversed weight supplies $W'$, the Gaussian factor $WW'$ is included. At scale $360U_0^2$ the $V$ charge is $\lceil12(v+t)/35\rceil$ from the $1575$-scaled `avgprod` pair $(v,t)$; the density center is $\lfloor4(x+2w)/35\rfloor$ with radius $\lceil4(y+2r)/35\rceil+1$, the $+1$ covering the center floor. Keep the density center and radius separately.

For residuals of certain sign use signed means with error. Otherwise `l1` bounds 180 times the mean absolute value. Let $a,b,c$ be the absolute constant and linear coefficients with $b\ge c$ after exchanging axes. Symmetry allows each sign change. For independent uniform $X,Y$ on $[-1,1]$ and $c>0$,
$$
 180\,\mathbb E|a+bX+cY|
 =180a+\frac{15}{bc}\big((b+c-a)_+^3-(b-c-a)_+^3\big).
$$
Indeed use $|s|=s+2(-s)_+$, integrate the positive ramp twice and divide by four. The other two corner terms vanish. For $a\ge b+c$ use $180a$, and for $c=0,\ a<b$ one integration gives $90b+90a^2/b$. Round up and add 180 times the uniform remainder and the absolute higher coefficients weighted by $180/((i+1)(j+1))$, rounding $22.5$ up to 23.

Also `l1` minimizes with $180t+\lfloor\sqrt{144\,\texttt{moments}(v)\cdot v/7}\rfloor+1$ for quartic $P$ with remainder bound $t$ in vector $v$. Indeed $E|P|\le\sqrt{EP^2}$ and $180^2/1575=144/7$.

For uncertain sign, $2g_-\le |p-t|-(p-t)$ for center polynomial $p$ and uniform error $t$ of $g$. Use `l1` on $p-t$ with zero error. `ea` and `ga` then bound 360 times the cell means of $|e|,g_-$ in weighted units. For the $e$ charge multiply by an upper bound on $u'-f'$ or, for fixed sign, minimize also with $\pm E[(u'-f')e]$ from `avgprod` using the upper error and rounding up after scaling by $8/35$.

**Joint $g$ charge.** Use $ga$ above for the diagnostic and square. In the remaining charge combine $g_-$ with the $V$ estimate. Write $Y=2u-A-B-J$, $Y_0,g_0$ for center polynomials and $t_v$ for the remainder bound of $v$. Then
$$
 Y+4g_-\le Y_0+t_Y+4(d-g_0)_+,\qquad d=\lceil t_B/2\rceil.
$$
Indeed $Y-4g=-2u-A+3B-J$ has error at most $t_Y+2t_B$. Interpolate this estimate with $Y\le Y_0+t_Y$ using weight $(f'-W'H')_+/f'$ (zero when $f'=0$), and multiply by $f'$. Thus the existing $V$ estimate including all product errors and a separate upper bound for $2(f'-W'H')_+(d-g_0)_+$ suffice together in (1), since $V$ uses factor $3/2$. In particular the $t_Y$ term uses $E f'\le E|f'_0|+t_{f'}$ as before. The proxy vanishes if $g\ge0$ by the original lower endpoint test, since $d\le t_g$.

Bound $(d-g_0)_+$ as above with zero remainder and multiply by twice the upper bound `fl` on $(f'-W'H')_+$ using `dl` below. When $g_0\le d$ throughout, also use `avgprod` for $2f'(d-g_0)$ minus $2\min(\texttt{dl},\max(0,\inf_{\rm bound} f'))$ times the mean of $d-g_0$, where $\inf_{\rm bound}$ denotes the lower endpoint. Round upward and minimize. The revised $g$ charge is used jointly with $V$ only on the retained region.

The first refresh return bounds $\min_{\rm option}mR$, hence $mR_{\rm ch}$ over options pointwise. Its charge uses $E[W']\le\lceil\mathrm{mean}(m')/45\rceil+t_{m'}$ in place of $\sup W'$ when smaller. For the square terms use one integrated weighted factor and one uniform unweighted bound. If $H$ bounds the weighted factor and $m_0$ lower-bounds mass in the same integer units, the unweighted factor is bounded by $\min(1,H/\max(1,m_0))$. For $m_0\le0$ this is 1 unless $H=0$, which forces zero since $W>0$. Multiply the squares and the separate residual diagnostics by an upper bound for $W'$. The square charge gets a further factor $5/4$ rounded up. For the second entry of $R_{\rm ch}$, multiply the §4 pairs by upper bounds for $u'-f',(f'-W'H')_+$ respectively and sum. Add four times the square bound as above for $R$ using the larger component as the pointwise weighted bound. Minimize all these refresh estimates.

### Lower bound on $H'$
For $j<0$ use zero. Otherwise `Htable` bounds $F$ below on cells $na\in[j,j+1]$ with second coordinate in positive mesh units $[k,k+1]$, $0\le k<\min(325,j+64)$. Convert both mass and positive controls to cubic Bernstein form on each axis. For four consecutive controls $a,b,c,d$, multiplying the resulting coefficients by six gives
$$
 (a+4b+c,4b+2c,2b+4c,b+4c+d)
$$
by expansion in $\binom3i s^i(1-s)^{3-i}$. Nonnegative tensor weights give the minimum of the 16 positive-to-mass ratios as lower bound, using zero for zero mass and flooring at scale $2^{16}$. Store sliding minima of lengths three and four.

The second arguments for $H'$ in mesh units are $z\pm nN$, with $z=\sqrt2 na-nb/2-n\sigma T$. The integers `l,u` in `hlow` bracket $\lfloor z\rfloor$ since $|10^6\sqrt2-1414214|<1$, $|na|\le276$ and $1250500<-10^6n\sigma T<1250600$. Their difference is one or two. For $n|N|\in[k,k+1]$ the two panel ranges start at $l+k,l-k-1$ and each has length $u-l+2$ up to null boundaries. Multiply the corresponding minima where available, using zero otherwise. The bin probability is at least $\gamma\exp(-(k+1)^2/288)/6$. For $0\le k<36$ the code floors this lower bound at scale $2^{20}$, rounding the exponential argument magnitude up and taking two units off both `GAM` and `expneg` by §5. Sum products and drop 32 bits for a lower bound on $H'$ at scale $2^{20}$. Multiplication by a nonnegative lower bound on $W'$ followed by flooring gives `dl`.

### Domain and polar bound
`bounds` uses indices in $[-8n,23n)$ with at least one nonnegative and $|i-j|\le8n$. It covers all open points with $a,b<23$ and $|a-b|<8$, up to null boundaries. Put $\rho^2=u^2+v^2$ in §1 coordinates and $R_*=620/100$. Both coordinates $a,b$ have linear part of norm $\sqrt{12}$ and constant $-T/\sigma$. Thus $23+T/\sigma=21.785\ldots>R_*\sqrt{12}=21.477\ldots$ and $8(1+r)/2=6.828\ldots>R_*$ show that omitted open points have $\rho>R_*$.

On each base rectangle the sum and difference of $nb,na$ are within one of $s=i+j+1,d=i-j$. Squaring endpoints gives $292893<10^6\sigma<292894$ and $1707106<10^6(1+r)<1707107$. Since $|s|\le551$ and $2\cdot10^6T=-711606.1$, we have $292894+551+6.1n<293893$ at $n=12$. Thus lower bounds for $2n\,10^6|u|,2n\,10^6|v|$ are
$$
 U_*=\max(0,|292893s-711600n|-293893),\qquad
 V_*=1707106\max(0,|d|-1).
$$
Thus `inner(i)` rejects only if $U_*^2+V_*^2>(20000n\cdot620)^2$, certifying $\rho>R_*$ throughout. For fixed $i$ the left side is convex in $j$ since each squared term is the square of a nonnegative convex function. Passing integers therefore fill the interval between first and last. Both index tests are symmetric, so the retained union and its complement are invariant under reversal.

For open points at radius $\rho\ge R_*$, $u/\rho>T/R_*-\kappa>-1/4$. The angular fraction is below $7/12$ since $\cos(7\pi/12)=-(\sqrt6-\sqrt2)/4<-1/4$. Integrating $\rho e^{-\rho^2/2}$ bounds the omitted open mass by
$$
 \frac7{12}e^{-R_*^2/2}
 \le\frac{7}{12E_0}\left(\operatorname{expneg}(\lfloor E_0\,620^2/20000\rfloor)+2\right).
$$
This uses monotonicity and §5. Round the right side up to a multiple $\tau$ of $10^{-12}$.

### Joint crossing charge
Return to unweighted §3 notation. Apply (2) globally before restricting the mixed-depth inequality. Reversing $Hg'$ gives $H'g$, so $C$ is bounded by three times the expectation of
$$
 F'[g+(Z-J_0)/2]+ Z'|e|-e'g+2w'g_-+2Z'R_F+2w'R_U .
$$
On the retained region every reversal leading to (1) still holds. Outside, combine $F'g-e'g=A'g$. Since $0\le w'\le A'$,
$$
 A'g+2w'g_-+2w'R_U\le A'(|U-B|+2U(1-U)).
$$
The other correction is at most $Z'(|F-A|+2F(1-F))$. For $0\le t,s\le1$,
$$
 |t-s|+2t(1-t)\le\max(t,1-t)+2t(1-t)\le9/8
$$
by completing the square on each half interval. Now $A'+Z'=B'\le1$ and $F'(Z-J_0)/2\le1/2$, giving $3(9/8+1/2)=39/8$ on open edges. All terms vanish on closed edges. Hence the joint exterior allowance is $39\tau/8$.

### Exact replay
Each visit in `integrate` reads one 3-bit symbol from `SPLITBITS` (base85 of raw LZMA2, packed from the low bits, row order then depth first): 0 charges its nine integers with weight $4096/h^2$ (`AREA` $=4096$, exact for dyadic $h\le64$), 1 replaces the cell by its four children without charge, 2 charges its four quadrants, 4 and 5 halve along $x$ or $y$, each half reading its own symbol (0 charge, 4/5 halve again). `split_bits` checks the decoded length, rejects 3, 6, 7, refuses 1 and 2 at $h=64$ and halving at odd weight, and records each row's leaves. The table affects only accuracy and time: every leaf enclosure is valid for its piece, and children, quadrants and halves tile the parent.

**Restrictions.** For a quadrant (symbol 2) substitute $x=(x'+s)/2,y=(y'+s')/2$, $s,s'=\pm1$ in each of the 13 quartics from §7. In the resulting $16Q$, the coefficient of $x'^ay'^b$ is $\sum_{i\ge a,j\ge b} c_{ij}\binom ia\binom jb s^{i-a}s'^{j-b}2^{4-i-j}$: scale by degree and Taylor shift twice. For a half (4 or 5) transform only one variable: e.g. for $x$, use $j=b$ and omit the factors $\binom jb s'^{j-b}2^{-j}$. In each substitution the uniform measure maps to the uniform measure on that piece, and the error bound remains valid. Flooring 15 coefficients adds at most 15 to it since monomials have modulus at most one. Thus `one` gives the same sort of nine charges on each piece.

`_q0,_q1` (quadrants) and `_h0,_h1` (halves) implement these sums, applying the powers of two by floored signed shifts.

To depth three `one` optionally averages two halves. Whether and along which axis to split (`_one_decision`) affects only accuracy and time. The halves tile the cell and their enclosures are the restrictions above, so averaging is valid: upper-bound components are rounded up, the density center is floored and its radius is rounded up plus one, covering the center floor.

Quadrants have weight $4096/(4h^2)$; each halving divides the current weight by two, guarded against odd weight. These pieces tile the parent, so summation is exact. Divide totals by $4096\cdot360U_0^2\cdot8\pi n^2$. For upper bounds use $(\mathrm{PI}-2)/E_0$ for nonnegative numerators and $(\mathrm{PI}+2)/E_0$ otherwise. Negation gives the lower density bound. In (2) the $V$ integrand is at most 3 and density lies in $[0,3/2]$ by $J_0\le Z,\ A+Z\le1$. The two residual diagnostics are bounded by 1 each, $R_{\rm ch}\le1/2$, and the three remaining charges by $1,2,3$. Add these individual allowances times $\tau$ and round outward at denominator $10^{12}$. The cost using these diagnostics includes at least the interior bound plus $(3+6/2+3(1+2+3))\tau=24\tau$. Hence one may subtract exactly $(24-39/8)\tau=153\tau/8$ from that sum. Writing $v,r,x,y,z$ for the rounded $V$, refresh, $e$, joint $g$ and square estimates respectively gives
$$
 C\le C_{\rm up}=v+6r+3(x+y+z)-153\tau/8 .
$$

The two batches in proof.md partition all rows $-96,\ldots,275$. Compare each freshly integrated nine-integer subtotal to its checkpoint before summing. Only the joint sum is rounded by `finish`. The SHA-256 (including the terminal LF) of `witness.b85` is `51dbaa79c88a817290f33101a648541d3bafcc95e0fee08d4f9146584ea02b3b`. The base caps $c_{\rm cap},\beta_{\rm cap}$ of the Tree Theorem are the next strictly larger multiples of $10^{-12}$ above $C_{\rm up}$ and $d_\mu$. This completes the proof by §3. `finish` then applies §A.4's flip, giving `c_cert,b_cert`.
