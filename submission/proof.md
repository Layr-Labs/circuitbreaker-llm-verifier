# Full-$B_2$ bound, norm-one predicate
With the cut cap $c=c_{\rm cap}=119392618804344/1000000000000000$ and bias cap $\beta=\beta_{\rm cap}=445810556/1000000000000000$ from §A.4, set
$$
L=1+\frac{1/2-\beta}c,\quad \zeta=10^{-10},\quad
s_0=\frac{1497592841}{10^{10}},\quad
d_0=s_0/3,\quad d=(s_0-\zeta)/3=\frac{37439821}{750000000}.
$$
**Theorem.** For all large integer $N$ the fixed family below satisfies `bound.json`
$$
C_{B_2}(f_N)\ge (L+d)N,\qquad L+d=6514085666973567685867/1243673112545250000000.
$$
Deterministic nonuniform acyclic circuits, input alone: one output, 16 binary tables, repeated pins, unrestricted sharing/depth, exact, each gate counted once; inputs/wires/output selection free. Bit entropies, $\mathbb F_2$ arithmetic.

**Attribution.** F/U/q knot descent by carni-ships on radoslawcz 9202935c (F/U update of GoJackzi 047f4ad3), adapted from Jbenisek 58b72690, carni-ships 2f9f202d after GoJackzi bce03664, yukonautominer. The $p_A$ certificate `flip` (§A.4.2) is from yukonautominer b9d54e91 after Jbenisek ab3e98b1; the size-$5,6$ component closures $p_5,p_6$ (graph.md §3.1, §A.4.3) are due to GoJackzi.

**Proof outline.** No sumset with two large summands lies in the accepting set (§A). A small circuit gives a protocol across a nearly balanced partition; §1 cut + §§4–6 entropy bound its cost; §7 transcripts give rectangles contradicting density. Reserve $\zeta$ passes $n\to N$, zero remainder.
## A. One fixed family
### A.1 Uniform evaluation
Reject for $N<64$. Otherwise set
$$
l=\lfloor\log_2 N\rfloor,\quad b=\lceil\log_2(l+1)\rceil,\quad
a=l-b,\quad p=2^a,\quad \ell=\lfloor N/p\rfloor,\quad n=p\ell,
\quad D=2^{\lfloor a/2\rfloor},\quad k_0=n/D,\quad Q=2^{k_0}.
$$
Here $a\ge3$, $D\mid n$, $2^b\le\ell<2^{b+1}<4(l+1)$, and $N/(4(l+1))\le p\le N/(l+1)$. Thus $0\le N-n<p$, $n/N\to1$, and $k_0,D\log_2 D=O(\sqrt{N\log N})=o(n)$.

Use the lexicographically first monic binary polynomial of degree $\ell$ (high coefficients first) having no divisor of degree 1 through $\lfloor\ell/2\rfloor$. The $2^\ell$ distinct roots of $X^{2^\ell}-X$ form a field by Frobenius. Proper subfields have degrees dividing $\ell$ and lie in the roots of $X^{2^j}-X$ for those degrees $j$, covering at most $\sum_{j\le\ell/2}2^j<2^\ell$ roots. Thus an irreducible exists and trial division is polynomial since $\ell=O(\log N)$.

Start with the power basis $1,X,\ldots,X^{\ell-1}$. At each of $a$ doublings take the first basis element $u$ with absolute trace 1. In dimension $m$ the trace $\sum_{i<m}z^{2^i}$ is binary, linear and nonzero by degree. Since $z\mapsto z^2+z$ has kernel size two and trace-zero image of codimension one, $X^2+X+u$ is irreducible. Append its root times the old basis in order. At most five old multiplications per new one across $O(\log N)$ levels and polynomially many trace squarings suffice.

Read the first $n$ bits in this basis, ignoring the rest. Accept their element $z$ iff
$$
z^e=1,\qquad e=(2^n-1)/(Q-1)=\sum_{j=0}^{D-1}Q^j .
$$
The verifier accepts exactly with empty witness and this equality, tested by polynomial-time repeated squaring. The witness bound is zero.
### A.2 Density and polynomial bound
Since $X^e-1$ divides the split square-free $X^{2^n-1}-1$, the accepting set $S$ has odd size $e$ and density $2^{-\delta}\ge2^{-k_0}$. An inessential active bit would pair its words. Call active bits raws. Let $\nu$ be uniform on $S$.

For a $D\times D$ field array distinct down each column, $\prod_j(z_j-a_{ij})=1$ has at most $D^D$ common solutions. Put $L_{ij}=X_j-a_{ij}Y_j$, $W=\prod_jY_j$, working modulo $\prod_j L_{ij}-W$ for all rows. Products $\prod_{r\ne i}L_{rj}$ span degree $D-1$ in pair $j$ by evaluation at $(a_{ij},1)$. Their monomial multiples span higher degrees.

Homogenize to common degree $m\ge D$ in each pair. Extract $Y_j$ successively. Terms lacking it contain $X_j^m$. Expand all other columns in the spanning products after reserving previously extracted factors (remaining degrees $\ge D-1$). At most $D-1$ rows are omitted, so some $i$ occurs throughout. Replacing one $X_j$ by $L_{ij}+a_{ij}Y_j$ yields $Y_j$ in both terms by the row relation. This gives $W$ times common degree $m-1$. Iterating and setting $Y_j=1$ leaves $D^D$ monomials spanning the affine quotient. Evaluation on any finite set of solutions surjects onto all lists of values by products of affine linear factors separating each point from the rest.
### A.3 Additive exclusion
If $A+B\subseteq S$ and $u_1,\ldots,u_D\in A$ are distinct, every $v\in B$ satisfies $\prod_{j<D}(v^{Q^j}+u_i^{Q^j})=1$ for every $i$. Frobenius is injective and the first coordinate is $v$. Thus $|B|\le D^D$. Set $K=D^D+1$, $k=\lceil\log_2 K\rceil=o(n)$. No accepting sumset has both sides of size $\ge K$. This covers rectangles on any partition of raw bits, and excludes accepting affine spaces of dimension $\ge2k$ by splitting independent directions into two groups.
### A.4 Max-Edge cut
`graph.md`: finite-radius equivariant rule on the cubic tree, $|\Pr(1)-1/2|<\beta$, $\frac32\Pr(\text{disagreement})<c$, $\Pr(1,0)=\Pr(0,1)$. At $T=-4437/12500$ Grid 12 gives $C_{\rm up}=119548151192315/10^{15}$, $d_\mu=409472105856/10^{15}$. Closures (§3.1): $p_{A,\rm lo}=86163760828/10^{15}$ (`flip` §A.4.2), $p_{B,\rm lo}=201947233795/10^{15}$, $p_P\ge3567211586324/10^{15}$ (used $p_{P,\rm lo}=116816687510/10^{15}$), $p_{4,\rm lo}=4062959140/10^{15}$, $p_{5,\rm lo}=35495659/10^{15}$, $p_{6,\rm lo}=158369/10^{15}$ (§A.4.3); caps $c=119392618804344/10^{15}$, $\beta=445810556/10^{15}$, $(1/2-|\tilde\mu-1/2|)/\tilde c_0>(1/2-\beta)/c$ for large finite $L,J$; Grid 12 $n$-independent.
#### A.4.1 `closure_lb` audit
Events use exact depth-$L$ stationary trits (graph §2) on disjoint outer subtrees only, never raw-vs-stationary equality on open edges.
- `bU,B,aj`: Bernstein/de Casteljau bisection of $4\times4$ B-spline controls of $(m,f)$: exact lower/upper `aU,bk,bm,az,dq` for $F=f/m$, mesh $1/8,1/16$.
- `c7,aR,aT`: with certified lower/upper Gaussian Riemann weights `W,eC` (`cC` at $1/16$), bracket $H(a,b)=E_N[F(b,\ell+N)F(b,\ell-N)]$, the closed-edge $\Pr(s_w=1)$, in `[c7,aR]`, and lower-bound the open-edge $\Pr(M_w=2)\le\Pr(s_w=1)$ by `aT`.
- `dh,di,cD`: `e6`/`eZ` masses $\times H(v\to x)$, closed $(v,x)$ ($a_v,b_x<0$), give `be`. ($p_A$: `flip` §A.4.2; 1st return $p_P$ §A.4.3.)
- `dD,cy,dz,dY,cT`: for $3$-bridges ($b_v<0$; $(v,u_i),(u_i,w_i),(w_i,z_{ik})$ closed) `dD`/`cy` lower-bound $R_{\rm cl}=\Pr(s_{z_{i1}}=s_{z_{i2}}=0,\,(w_i,z_{ik})\text{ closed})$ by $E_N[(1-\overline H_1)(1-\overline H_2)\mathbf1_{\text{closed}}]$ (decreasing in $\overline H_k$); `dz` (the leaf event) combines $R_{\rm cl}$ at $w_i$ with $M_{y_i}=2$ over disjoint open (`e4`,`aT`) and closed (`e2`,`c7`) $(u_i,y_i)$; `dY` integrates the independent `dz` at $u_1,u_2$ against $M_x=2$ (`aT`, or `be` if $a_x<0$) over $b_v<0$: $p_B=9a_B\ge9\,\texttt{cT}/(E\,2^{30})$.
- Ranges: `dd=96` cut: `dz`/`Qt`/`T2` rows, bridge centres in $[96,336)$, edge sums $m,l\in[-240,0)$ ($e6$ index $4(m+l)+2304\ge384$, `be` independent); raising `dd` drops only nonnegative terms/rows of the same formulas; `cy` loop $n\ge-96$ ($b_w\in[-3.5,0)$, inside `bI`), same formula, `max` with `cy`; `al=6c=V` truncation cap, nonnegative terms, guarded slices, $W$ to $V$.
#### A.4.2 $p_A$ via `flip`
yukonautominer b9d54e91 after Jbenisek ab3e98b1; depth-$L$ stationary trits only (graph §2), disjoint exterior subtrees, same $\eta,H$, Gaussian density.

*Event.* Let the center's outgoing coordinates be $(a,b),(w,b),(z,b)$ ($w,z=\ell\pm N$, graph.md §1), $s(x)=2\sqrt2x-2\sigma T$, so $z=s(b)-a-w$. Require $b<0$, $\min(a,w)<0$ and $a,w>s(b)/3$: then $z$ is least, two edges are closed, the center is zero, and neighbors $a,w$ are ones if each gets two exterior positives, independently with probabilities $H(b,a),H(b,w)$ at every depth. Least-edge labels are disjoint. With ordered star density $\gamma W(b,a)W(b,w)W(b,z)/(8\pi)$ (graph.md §§1,5) write $W(b,x)H(b,x)=\gamma\int f(x,t)f(x,s(x)-b-t)\,dt$, $f=WF$, restricting second coordinates to $(0,6)$.

*Tables.* Mesh $1/m$, $m=384$, $b\in[-4,0)$, $x\in[-1,3)$. Refine the positive-half numerator controls of graph.md §5 five times per axis by floored B-spline subdivision (index $2j$: mean of $j,j+1$; $2j+1$: $(1,6,1)/8$ at $j$; $x$ in masked 48-bit lanes). On a cell the Bernstein controls from consecutive $A,B,C,D$ are $(A+4B+C,4B+2C,2B+4C,B+4C+D)/6$; take floored minima along $t$, then $x$, subtract 93 units of $2^{-30}$ ($\eta$), clip at zero, floor to $2^{-15}$.

*Window.* Square each $x$ row in carry-free 40-bit lanes (`norm`: squared norm $<2^{40}$ bounds entries). In mesh units the step convolution $K$ is linear between nodes, with entry $h-1$ (over $m$, zero padded) at node $h$. For cells $i,j$ ($b,x$) let $y_j=ms(j/m)$, $A=y_j-i-1$. Fixing $b$, $ms(x)-mb$ sweeps $[\alpha,\alpha+L]$, $L=2\sqrt2$, $\alpha\in[A,A+1]$, which contains $[A+1,A+L]$ plus pieces of $[A,A+1]$ and $[A+L,A+L+1]$ of total length one. So for every $b$ in the cell the $x$-mean of $K$ is at least $(\int_{A+1}^{A+L}K+\min(\mu_0,\mu_1))/L$, the cell value (units $2^{-16}$), $\mu_0,\mu_1$ the minima of $K$ on those unit intervals (endpoints and inner node). These are nonnegative node combinations with weights polynomial in the fractional parts of $y_j,y_{j+1}$ (slopes at most one), each floored at scale $2^{20}$ minus one unit; $L\le2(\mathrm{ROOT}+1)/E$; division uses a floored 64-bit reciprocal in 96-bit lanes; `node` checks $\lfloor y_j\rfloor,\lfloor y_{j+1}\rfloor$ (radical floors: §5's integer root, 10000 outward guard units of $2^{-80}$). Negative cells survive only if $3j\ge R(i+1)+2$, $R$ flooring $ms$ downward with error below two; then $s(b)<0$ and positive cells clear $s(b)/3$.

*Sum.* Convolve negative cells with themselves and twice with positive cells (carry-free 48-bit lanes: at most $m$ products below $2^{39}$; `width` checks entries $<2^{19}$). Weight by $W(b,z)$, whose argument $3rb-a-w+(\sqrt2-1)T$ is negative as $z-rb+T<(rb+(3-2\sigma)T)/3<0$, at its lower endpoint via `expneg` (magnitude rounded up, minus two units, floored to $2^{-16}$; out-of-table terms omitted). The sum $181198660164549370925$ times $3(.39894)^3/(8(3.1416)m^32^{48})$ exceeds $86163760828/10^{15}$ (phase `first`). The event implies $A_v=1$, so $p_A>86163760828/10^{15}$.
#### A.4.3 $p_P,p_4,p_5,p_6$ (sizes $2,4,5,6$; graph §3.1)
If a closed edge $u_1u_2$ has the `dz` leaf event at each end ($M_{y_i}=2$; $(u_i,w_i),(w_i,z_{ik})$ closed; $s_{z_{ik}}=0$), $u_i$ is zero, $d_1(u_i)=1$, $d_1(w_i)=0$: a size-$2$ component. Halves are independent given modes (graph.md §1); with $S(A,B)=\sum_{m,l\in[dd-k,0)}\texttt{e6}(m,l,1)A[k+m][k+l]B[k+l][k+m]/(E2^{60})$, `e6` the certified cell masses of `dh,di`, $p_P\ge3S(\texttt{dz},\texttt{dz})$ (1st return, floored to `p_pair_cert`). `Qt=DZ(..)` reruns `dz`'s loop with $w$-table replaced by `dz[t]`, bounding $\Pr(M_x=2$ at one child, leaf event at the other$)$; closed $v_1v_2$ with `Qt` at both ends is size $4$, $p_4\ge6S(\texttt{Qt},\texttt{Qt})$ (3rd, `p_four_lo`). Likewise `T2=DZ(a(dd,k),lambda t:[0]*(ca-k)+Qt[t])` bounds $\Pr(M_x=2$ at one child, `Qt` at the other$)$ at centre $v_0$ with closed parent edge: $v_0$ zero (closed parent, $v_0v_2$), $d_1(v_0)=1$; `Qt` side $v_2,u_2$ zero, $d_1=1$, outer $w_2$ $d_1=0$. So closed directed $v_1\to v_0$, `Qt` at $v_1$, `T2` at $v_0$, is exactly size $5$ ($u_1v_1v_0v_2u_2$); any qualifying directed edge certifies one (head centre, tail inner), at most $2$ qualify per component. Qualifying directed edges/vertex $\ge3S(\texttt{Qt},\texttt{T2})$, so $p_5\ge\frac{15}2S(\texttt{Qt},\texttt{T2})$ (4th return, `p_five_lo`; normalisation as $p_P=3S$, $p_4=6S$). Closed central edge, `T2` both ends, is size $6$: $p_6\ge9S(\texttt{T2},\texttt{T2})$ (5th, `p_six_lo`). `finish` floors all five at $10^{-15}$, subtracts $3p_{5,\rm lo}/5+2p_{6,\rm lo}/3$ in $c_{\rm cert}$, $p_{5,\rm lo}+p_{6,\rm lo}$ in pair re-centring/bias (graph.md §§3.1, 8).

Run `python3 -IB replay.py --phase first`, then `second` (Python 3.12+). Both check ledgers/disjoint rows; `first`: `flip`; `second`: `closure_lb`, adds `first` subtotals (`requires_subtotal`).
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
Fix ignored bits to zero. Process gates in topological order. Substitute constants and input signs into each table, reducing repeated sources to one variable. Replace trivial gates by constants or signed references, absorbing signs into all uses. Complement the output producer's table if necessary. These substitutions preserve the function and never increase the original gate count. Essentiality excludes constant or unary outputs. Remaining gates are signed XOR or signed AND (alternating diagonals or one exceptional entry). Let $t$ count the remaining gates. Assume $t\le(L+d_0+1)n$, since larger counts suffice eventually.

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

* At rank zero let $S_c=2^{42}$, $x=\lfloor19366064 S_c/10^8\rfloor/S_c$, $y=\lfloor22630929 S_c/10^8\rfloor/S_c$ and $P_*=(x,y,y,1-x-2y)$ in order $00,10,01,11$. Use pair lines with inclusion vector $2P_*$. This lies in $[0,1]^4$ with sum two, whose extreme points are pair indicators (two fractional coordinates permit a perturbation). Every function is affine on a pair. Charge the expectation of $-\log_2(2P_{*,i})$.
* At rank one split the earlier operand, or split $U+V$ when both contain the innovation. On either value the product is affine. Charge $H_2(u)$ where $u$ is the earlier one-probability or the equality probability in the latter case.
* At rank two split one operand fairly and charge 1.

For a zero-flag nonroot except `out=2`, sharpen the constant cost $1+Z$ as follows. Choose a reference corner law $R$: $P_*$ at rank zero, at rank one the ideal law with $u$ replaced by $a=\lfloor59S_c/100\rfloor/S_c$, and uniform at rank two. In the rank-one case two corners have mass $a/2$ (both $U=1$ corners for the independent case, both equal corners in the other case), the rest $(1-a)/2$. Use the singleton $11$ with weight $R_{11}$ and, for each other corner $i$, the line through the other two zero corners with weight $1-R_{11}-2R_i$. These are nonnegative and sum with the singleton to one. Inclusion is $2R_i$ on the zero corners. Thus subtract $\log_2(4R_i)$ from the default cost pointwise, averaging to the deduction $(1-u)\log_2(2-2a)+u\log_2(2a)$ at rank one. This is a bounded cost depending only on local operands.

At $A$ request its parent constant and split $W$ only if $F=1$ and constancy is needed, charging $u$ for constancy and 0 for affinity. Nonroot $T$ requests both parents constant at no own cost.

**Runs of $B$.** In a maximal run $P\to B_1\to\cdots\to B_r$ with $r\ge2$, split $W_{r-1},\ldots,W_1$ fairly backwards until a zero. A zero fixes that product, hence the last flag $F_r$ by propagation through known later values with all signs. If all were 1 request $P$ constant. Now $Z_{B_r}=F_r W_r$. Split $W_r$ only for a constant request with $F_r=1$, charging $u_r=\Pr(F_r=1)$ for constancy and 0 for affinity.

Querying $W_i$, $i<r$, requires the next $a=\min(r-1-i,3)$ operands $W_{i+1},\ldots,W_{i+a}$ all 1, costing at most $2^{-a}$ up to §4 errors. Similarly charge $P$'s own cost only on $W_1=\cdots=W_{\min(r-1,3)}=1$. Reverse averaging gives factor $2^{-\min(r-1,3)}$ on the adjusted mean constant cost, $u_P$, or 0 for zero flags, $A,T$, respectively. Budget ancestors in full. For $r=1$ with $P$ of class $A,T$ request $P$ constant and treat $W_1$ as the last operand above.

**One $B$ after a zero-flag parent.** For this case alone ($P$ has `out=2`), set $\alpha=24727/31202$ and charge $J_P=1+\alpha p$ with $p=\Pr(Z_P=1)$. Write the output as $(UV+\epsilon)W$ with $U,V$ the operands at $P$ and $u=\Pr(UV+\epsilon=1)$ at its successor. For affinity give weight $5/42$ to each of the seven planes avoiding $111$ and $1/42$ to each line joining $111$ to another point. On these planes $UVW=0$, and on a line every function is affine. Each point except $111$ belongs to four planes and one line, giving inclusion $1/2$, and $111$ has inclusion $1/6$. Since $3^{15601}<2^{24727}$ and the ideal probability of $111$ is $p/2$, this costs at most $J_P$ with aggregate error $o(n)$. For a constant with $\epsilon=0$ resolve $P$ then query $W$ if needed, costing $1+p+u$. With $\epsilon=1$ query $W$ first and resolve $P$ only on 1, costing $1+(1+p)/2$ by §4. After subtracting $J_P$ the last gate's constant charge is
$$
u+(1-\alpha)p-\mathbf1[\epsilon=1]u/2,\qquad p=\Pr(Z_P=1).
$$
**Two-flag roots.** Choose uniformly which parent to request constant first. If its flag is zero skip the other, else request the other affine. Halve each parent's own constant charge. A zero-flag parent requested affine splits one operand fairly, so charge the root half the opposite flag probability for each such parent. Other affine requests have zero additional own charge. Budget ancestors fully, including $J_P$ above. Choose the order before any restrictions here, so both orders are compatible with every word.

For each parent with flags of its own subtract at the root $3/8$ of the probability that the opposite flag is zero, using $1/2$ instead on a special $5/8$ edge. Indeed, if $C,A$ are this parent's hypothetical full subtree costs at the word for constant and affine requests, and $F$ is the opposite flag, the fair-order average is $(C+A)/2-(1-F)A/2$. First budget $(C+A)/2$, including the affine request even when skipped. Such a request costs at least $3/4$ pointwise: it includes a constant request, a fair split in a longer run, or the three-operand affine cover. The special case always uses the three-operand affine cover, costing at least 1. Every constant request costs at least $3/4$ recursively: zero-flag constant inclusions are at most $0.59$ with $8(0.59)^4<1$, $A,T$ request constants, and a $B$ constant starts with a split or parent request. For this comparison the skipped request is priced hypothetically at the given word; all its costs depend only on operand values there, independently of the compatible branch choices. It shares no producers within the flag forest with the other request. The full prior budget covers that hypothetical price, including the earlier charges in a run. The skip occurs with half the stated probability.

Thus `gain.py` uses these charges with 1 for $B$ feeding $B$, halving for `out=7` and factor $2^{-\min(h_g-1,3)}$ if $h_g\ge2$. Sole uses prevent duplicate requests. All averaging errors sum to $o(n)$ by bounded window multiplicity in §4.
### 6.2 Physical credits and the finite inequality
For a bit $Y$ write $D'(Y)=1-H(Y)$ and $t_Y=|1-2\Pr(Y=1)|$. Before further contractions let $S_0$ sum $D'$ over all carriers and $I=I(U;V)$ at each designated gate (including XOR). Thus ordinary carriers cost $H(Y)$, designated inputs $U$ cost $H(U\mid V)$; designation need not match ledger order. At **every** gate put $\Delta=\min(I,H(U,V\mid Z))$ with $Z$ its output. For nonlinear gates put
$$
E_g=D'(Z)+c_uD'(U)+c_vD'(V)+I,
$$
using $c_u,c_v=0$ on flagged operands and 1 otherwise, $c_z=1$. All transfer weights $\eta$ vanish.

**Transport of bias.** Use the $5$-piece concave tent $f$ and non-monotone carrier $g$ certified in `gain.py` (finite decimals exact):
$$
f(t)=\max\big(0,\min\big(.107(t-.08),.00428+.038(t-.12),.00580-.035(t-.16),.00440-.065(t-.20),.090(.26-t)\big)\big),
$$
$$
g_{\rm tail}(t)=\max\big(0,\min\big(.00515,.0180t-.00368,.0115t-.00147,.0070t+.00078\big)\big),\qquad g(t)=\max(2f(t),g_{\rm tail}(t)).
$$
Note $\max_{t\in[0,1]}f(t)=.00580$ (at $t=.16$) and $\max_{t\in[0,1]}g(t)=.01160$. Pure integer interval bisection in `gain.py` (`bQ(0)`) certifies $0\le 2f(t)\le g(t)\le D'(t)=1-H_2((1+t)/2)$ for all $t\in[0,1]$.

At any XOR gate $Z=U\oplus V$ with input biases $x=|2u-1|$, $y=|2v-1|$ and output bias $t=|2z-1|$, we have $H(U,V\mid Z)=H(U,V)-H(Z)=H(U)+H(V)-H(Z)-I(U;V)$, so adding $I=I(U;V)$ to $\Delta=\min(I,H(U,V\mid Z))$ yields the exact identity
$$
I+\Delta=\min\big(2I,\ H_2((1+x)/2)+H_2((1+y)/2)-H_2((1+t)/2)\big).
$$
Under the product law $U\oplus V$ has bias $xy$, so data processing and Pinsker give $I\ge D(P_Z\|P_U*P_V)\ge (t-xy)^2/(2\ln 2)$. `gain.py` (`bQ(0)`) certifies via interval bisection over $[0,1]^3$ that
$$
f(t)\le g(x)+g(y)+\min\big(2I_{\rm Pin},\ H_2((1+x)/2)+H_2((1+y)/2)-H_2((1+t)/2)\big)\le g(x)+g(y)+I+\Delta,
$$
where $I_{\rm Pin}=(t-xy)^2/(2\ln 2)$.

At a nonlinear gate define $B_g$ by adding $f(t_U)+f(t_V)$ only for gates without flags and subtracting $g(t_Z)$ only at roots. Then
$$
S_0+\sum_{\rm all}\Delta\ \ge\ \sum_{\rm nonlinear}(E_g+\Delta_g+B_g)-o(n).
$$
Indeed allocate $D'$ for each unflagged input of a nonlinear gate, plus its indicated $f$ bonus. For an XOR recipient allow instead $g$ per operand. A nonlinear producer with one use pays $D'$ for its own output: the receiving nonlinear slot is flagged, or the root discount supplies $g$ for an XOR. A nonlinear producer with $q\ge2$ uses has $2q-1$ copies of $D'$. After own charge $D'-g$ and $qD'$ for uses, $(q-2)D'+g\ge qf$ remains since $D'\ge g\ge 2f$. An XOR producer with $q\ge2$ has $(2q-1)D'\ge q(D'+f)$ and no own output charge. With one use it pays the ordinary deficit and supplies the extra $f$ via its two input $g$-allowances and its own $I+\Delta$ as just proved. Dummy uses need nothing. Raw producers with $q\ge6$ have $2q-3\ge3q/2$ carriers; at smaller $q$ total demand is $o(n)$ by subadditivity and the mode deficit. Missing designations lose $o(n)$ by §3.

Use these scores on ideal laws (§4). At positive rank drop $\Delta$ from the nonlinear side, except that in the dependent rank-one case replace the two zero bonuses by $f(|1-2u|)$. Indeed $I=1-H_2(u)=D'(|1-2u|)\ge g(|1-2u|)\ge 2f(|1-2u|)$ and $H(U,V\mid Z)\ge H_2(u)$; whenever $f(|1-2u|)>0$ we have $|1-2u|<.26$, so $H_2(u)>0.95>.0116\ge 2f(|1-2u|)$, giving $\Delta\ge 2f(|1-2u|)$. Call the resulting summand $E_g^\star$. With the exact multipliers of `gain.py` (`bO[0..2]` and `aR=1` at scale $P=10^{10}$),
$$
(\beta_{\rm led},\theta,\kappa,\zeta)=(856056601,\ 540015294,\ 641536239,\ 1)/10^{10},
$$
the local inequality verified across all $562$ configurations is
$$
E_g^\star\ge\beta_{\rm led}j_g+\theta C_g^*+\kappa J_g+\zeta+\mathcal L_g .
$$
Here $\mathcal L_g$ is a signed linear combination of edge balances using the dictionary `bO` in `bQ` of `gain.py` divided by $10^{10}$ (omitted entries zero). Add each statistic at the flag consumer and subtract at the producer. Write $q$ for its signed one-probability, $z_p$ for its unsigned producer probability, $\epsilon$ for its sign and $\psi(q)=\min(q,1-q)$. A marked edge has a zero-flag producer and class-$T$ consumer.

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

At $B$ the incoming depth is $\min(3,h_g+1)$. Since $\psi(q)=\psi(z_p)$, balances cancel on true laws and sum to $o(n)$ on ideal laws. Transfer entries 9,25,41 are zero.
### 6.3 Verification over whole probability domains
The 562 tuples in `bh` (`gain.py`) cover $b_g,j_g$, outgoing code, marked count, tag code, flag signs and outgoing sign. At $T$ order marked first (tagged first among these), special last. Encode tagged count plus three times special count. Special slots are complemented and unmarked at a root. For one flag encode 1 if tagged, 2 for other zero-flag parents into $B$, else 0. `bn` imposes §5's tagged and special marginals.

In `cq` use $u,v,z$ for marginal and product probabilities with §4's equality convention. Drop $\Delta$ at positive rank after funding the dependent-case bonus. Rank two has $(1/2,1/2,1/4)$, so $f(0)=0$ and $g(|1-2z|)=g(1/2)=.00428$ (`bt(a//2)`). Rank one has $v=1/2,z=u/2$ and input credits including information $c_u(1-H_2(u))$, also in the dependent case where $c_u=c_v=1$. Thus `co` (`rank_positive`) needs only tangent bounds on negative binary entropies and a split at $1/2$ for $\psi(u)$ or the tagged point. For rank one the zero-flag bonus is $f(|2u-1|)$ (`ac`); at a root `bs` bounds $g(|2z-1|)$ above over the $z$-interval $[i/2,k/2]$ via $\max(2\max f,g_{\rm tail}(t_{\max}))$. Remaining lower bounds are affine, tested at endpoints.

The rank-zero corner masses are $(1-u-v+z,u-z,v-z,z)$. Compute the affine part at all corners, keeping clips separate. All reference log adjustments are linear in them, with attenuation as in §6.1. Check both branches for $\Delta$. In the first branch (`bX`), `bs` directly bounds $g(|2z-1|)$ above on each bisected $z$-interval (dropping $f$ bonuses). In the second branch (`c0`/`c4`), `gain.py` certifies a $20$-piece symmetric partition `aa` of $[0,1]$ on which $g(|2z-1|)\le S(1-z)+Tz$ on each piece $[O,G]$, checked at all kink points `bP`, and a $5$-piece concave lower envelope `aP` of $f(|2u-1|)$ checked at all $f$-kinks. Flagged configurations use the flat cap $g(t)\le .0116$ (`c9=116000000`) at roots except the $17$ class-$T$ root configurations `bK`, which split over `aa`; the $8$ unflagged configurations `bH` split over `aa` (at roots) and over pairs of `aP` pieces (by symmetry of $u,v$, skipping the $15$ outer $z$-pieces `bI` where $f$ is not needed). Each case has its own group indexed by $512o+h$.

* With $H(U,V\mid Z)$ the joint entropy cancels. The entropy terms are $(1-c_u)H_2(u)+(1-c_v)H_2(v)-(1+c_z)H_2(z)$. For negative input clip coefficient $a$, use $a\psi(x)\ge aH_2(x)/2$ by entropy concavity on each half. `bX` checks remaining coefficients nonnegative except the last entropy, which uses a tangent lower bound. At fixed $z$ the concave remainder has minimum on the zero-face triangle at a vertex, or, with $u$ fixed, at $v=z,1-u+z$. With both fixed use $\max(0,u+v-1)\le z\le\min(u,v)$. These vertices are affine in $z$, so check interval ends.
* With $I(U;V)$ use
$$
(2-c_u)H(U)+(2-c_v)H(V)-2H(U,V)
=(2-c_u-c_v)H(U)-c_v H(V\mid U)-(2-c_v)H(U\mid V).
$$
For $0<p<1$ use $-H_2(x)\ge(1-x)\log_2(1-p)+x\log_2p$ by relative entropy. Five supports cover the four conditional rows and $-H_2(z)$. Multiplying by conditioning mass makes each bound linear, including at zero mass. A nonpositive $v$ clip uses the same coefficient times a convex combination of $v,1-v$. A negative $u$ clip is split at its kink. For a positive $z$ clip either retain concavity or check both affine branches. With $u$ fixed the free columns have masses $1-u,u$, each independently distributable over two entries. Their four extreme points vary affinely with $u$, so concavity reduces each slab to its endpoints. For two fixed marginals use the two segment ends above. A single fixed second marginal is swapped first. `c4` checks both branches span the domain without gaps, even for a singleton.

Arithmetic scales are $2^{42}$ for probability, $2^{62}$ for logs, $10^{10}$ for multipliers and $12480800$ for affine coefficients (divisible by all row denominators, including attenuation). For $1\le x/y\le2$ the log routine `b3` sums $2\sum_{j=1,3,\dots,23}t^j/j$, $t=(x-y)/(x+y)$, with tail at most $2t^{25}/(25(1-t^2))$ by the geometric series. Floors and ceilings propagate through positive terms. `aB` removes a binary exponent, uses a lower seven-bit mantissa table, then three positive terms for the residual and the upper $\ln2$ divisor. `ay` uses upper mantissa logs divided by lower $\ln2$ for subtractions, treating zero mass as zero. Thus positive interval tests suffice. The encoded support table only proposes planes. Rank-one endpoints stay even in scaled units (dyadic bisections only at widths $\ge8$), so halving them is exact. Both bisection loops shrink integer widths or fail at guards. The two independent groups (`ae=0,1`) yield $(5779,2135,803)$ and $(246,1,27)$ checks for slabs, first branches and positive ranks.

Summing over nonlinear gates, using §§4–6, continuity of $f,g,\Delta$, and $m\ge n-o(n)$, gives (left sum over all gates)
$$
S_0+\sum_g\Delta_g\ge(\beta_{\rm led}+\kappa+\zeta)n-o(n)=(s_0+\zeta)n-o(n),
$$
where $s_0=\beta_{\rm led}+\kappa=1497592840/10^{10}=37439821/250000000$ ($s_0/3=37439821/750000000$) and the strict positive reserve $\zeta=1/10^{10}$ ($\beta_{\rm led}+\kappa+\zeta=1497592841/10^{10}$) absorbs the $o(n)$ term.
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
Fix the mode and cut publicly. Each party knows its own raw bits. Follow a fixed native order with forks after their producers. Send each crossing bit at its consuming event and evaluate gates at their owners. Owners know absorbed raws initially. Gate and routing events within a bag still follow native order. At ordinary gates arrange any incoming transmissions for the other operand before the designated one. At an exposed gate with one crossing the receiver already knows its local operand. With two crossings both suppliers lie on the opposite side, which sends just the signed output to the gate owner, omitting both inputs. Subsequent uses still start at that owner. This fixed schedule works on every input. The output owner announces acceptance.

For counting, weight each received bit by its mode probability, conditional on the known other operand for designated crossings or exposed single crossings, otherwise unconditional. Use a fair law for null conditions and mix every distribution with fixed fair weight $\omega>0$. Charge negative binary log weight. The mean cost of each bit is at most its corresponding entropy plus $-\log_2(1-\omega)$, hence covered by §7.3 up to this excess. The sums are bounded-coefficient combinations of §4's list plus constants, since an input pair determines each conditional charge and producer copies cover repeated transmissions. For fixed $\epsilon>0$ choose $\omega$ sufficiently small, then both realized costs are at most $W_{\rm dir}+\epsilon n$ outside $o(1)$ mode mass by §4. Each side announces whether its received cost passes.

Each transcript passing both tests and accepting is an accepting rectangle on the raw partition. Given the announcements so far, each next bit restricts only the speaking party's inputs. No mode test is needed. For fixed receiver raws its received bits determine all its sends. Successive receiver distributions are normalized and depend only on this local history. Hence products of weights sum to at most one over possible receive strings, by branching in schedule order. Each passing string has weight at least $2^{-W_{\rm dir}-\epsilon n}$. Including the constant number of announcement bits gives at most $2^{W_{\rm dir}+\epsilon n+O(1)}$ passing transcripts per receiver word.

Using $(\tilde c_0,\tilde\beta)$ from `graph.md` §3.1 with $\tilde L:=1+(1/2-\tilde\beta)/\tilde c_0>1+(1/2-\beta)/c=:L$, if $t\le(L+d_0-\tau)n$ infinitely often for fixed $\tau>0$, the credit bound and $3d_0=s_0$ give $W_{\rm dir}\le(1/2-\beta-c\tau)n+O(n/B)+o(n)$ since $c(L-1)=1/2-\beta$. Fix $B$ large enough, then both sender raw counts, each at least $(1/2-\beta)n-o(n)$, exceed their directional costs by $\gamma n$ for some fixed $\gamma>0$. Take $\epsilon<\gamma/2$. Assign each passing rectangle to a side of size $<K$ by §A.3. For each direction and each fixed receiver word the possible words on this thin sender side number at most $K2^{W_{\rm dir}+\epsilon n+O(1)}$. Dividing by the sender cube size and summing over both directions and at most $2^{a_0}$ modes gives cube fraction $2^{-\Omega(n)}$. But these words cover $1-o(1)$ of accepting mass, of cube density $2^{-\delta}$ with $\delta=o(n)$. This is impossible.

Thus for each fixed $\tau>0$ eventually $t\ge(L+d_0-\tau)n$. Set $\tau=\zeta/6$. Since $n/N\to1$, eventually $n/N\ge(L+d)/(L+d+\zeta/6)$, so the original circuit has at least $(L+d+\zeta/6)n\ge(L+d)N$ gates at every sufficiently large integer length. This proves the empty remainder and hence the projected liminf.
