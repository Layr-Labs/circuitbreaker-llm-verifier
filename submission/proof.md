# A circuit bound from optimizing paths of a two-factor

**Theorem.** For the single family in §1, for every sufficiently large integer
$n$, every nonuniform one-output full binary-basis circuit computing $f_n$
exactly on all $n$ input bits has at least $(5933/1250)n=4.7464n$ gates.
The language is in P. The bound is eventual with zero subtracted loss.

Here is the plan. A rectangle argument forces a wire graph to have cutwidth
at least $n-o(n)$ if the circuit has linear size. Its cycle rank is the
number of gates minus $n$ plus one. We will upper bound the width by about
$0.2669222$ times that rank. The main idea is to assign correlated scores to
a perfect matching and **optimize the other edges jointly along paths**.
The optimized cost is submodular. This makes it possible to compare any
graph to the tree, even when a long path window winds many times around a
short cycle. The only numerical inequality uses nine small Gaussian
integrals. §7 gives the full finite calculation with one-sided bounds.

## 1. One family with small accepting rectangles

Take $f_0=0$. At positive length define
$$
 b=\lceil\log_2(64(n+1))\rceil,\quad N=\lceil n/b\rceil,\quad
 u=\lceil\sqrt N\rceil,\quad k=4u,\quad L=6u,\quad
 m=\lceil 4N/u\rceil,\quad D=n-mb .
$$
If $k>N$ or $D<Lb$, output zero. These exceptions stop since $N\to\infty$,
$u,m=O(\sqrt N)$ and $(m+L+k)b=O(\sqrt{n\log n})=o(n)$.

Use the first monic primitive polynomial of degree $b$ over $\mathbb F_2$,
in increasing order of the integer having its coefficient of $X^i$ at bit
$i$ (least significant bit numbered zero). In the quotient field $F$ use
$g$ equal to the residue of $X$. To see existence, the roots of
$X^{2^b}-X$ in a splitting field are distinct by the derivative and form a
field of size $2^b$ by Frobenius. Its multiplicative group is cyclic. In
fact its exponent is attained by combining elements of maximal prime-power
orders (take appropriate powers and multiply), and the root bound for
$X^e-1$ forces that exponent $e$ to be at least the group order. A generator
generates the whole field over the prime field, giving a primitive minimal
polynomial of degree $b$. Trial division by monic factors up to degree
$\lfloor b/2\rfloor$ tests irreducibility and successive powers test the
order of $g$. The entire search is polynomial time since $2^b<128(n+1)$.

The first $mb$ bits are $m$ field elements $h_i$ called the header. Take
the remaining $D$ data bits, append zeros on the right to $Nb$ bits and
read the $N$ symbols as coefficients of $p$, in order of increasing degree.
In every $b$-bit symbol the first bit gives the constant coefficient, then
powers increase. For $0\le i<m$, put
$$
 E_i p=(p(g^{iL+j}))_{0\le j<L},\qquad
 Q(z)=\sum_{j=0}^{3u-1}z_{2j}z_{2j+1}.
$$
Accept exactly if $h_i=Q(E_i p)$ for every $i$. All evaluation points are
distinct since $mL\le24N+6u\le30N<2^b-1$. Polynomial evaluation and these
field operations have polynomial bit cost. The fixed verifier accepts
exactly when the witness is empty and this algorithm accepts, with witness
bound zero. Thus an accepting input has that witness and any valid witness
implies acceptance. Circuits receive only the original bits.

At ordinary lengths there are exactly $2^D$ accepting strings. Each header
bit is essential by uniqueness. For a data bit flip, the change of $E_0p$
is a fixed nonzero $v$ (a nonzero monomial at nonzero points). The polar
form $B(z,v)=Q(z+v)+Q(z)+Q(v)$ is bilinear and nondegenerate over $F$,
as its matrix swaps adjacent pairs. So $Q(z+v)+Q(z)$ is nonconstant in $z$.
Every $z$ occurs by interpolation using the first $L$ full data symbols.
Choose one with nonzero change, and take the correct header before the
flip. This proves essentiality.

**Rank fact.** For each $k$-dimensional $F$-space of polynomials of degree
less than $N$, fewer than $2N/u$ windows have evaluation rank at most $3u$.
Choose a basis $p_j$ with distinct degrees by elimination. The determinant
$$
 T(X)=\det[p_j(g^aX)]_{0\le a<k,\ 1\le j\le k}
$$
has degree less than $kN$ and is nonzero. Its coefficient at the sum of
the degrees is the product of the leading coefficients times a Vandermonde
determinant on the distinct $g^{\deg p_j}$. A bad window gives $L-k+1=2u+1$
starts of $k$ consecutive rows. At each corresponding $X=g^{iL+s}$,
$0\le s\le L-k$, the determinant matrix has nullity at least $u$.
By a constant invertible column change with $u$ columns of the change
matrix in the kernel, at least $u$ resulting columns vanish at that point.
The root has multiplicity at least $u$. All starts count distinct roots.
The number of bad windows is less than $kN/(u(2u+1))<2N/u$.

**Rectangle bound.** For any partition of the bit positions, suppose every
concatenation in a nonempty rectangle $A\times C$ is accepted. Then
$$
 \min(|A|,|C|)\le H:=2^{b(k-1)}.
$$
Indeed fixing one side, the other side gives distinct data encodings by
header uniqueness. Differences of data polynomials from a fixed base point
on that side therefore span a space of dimension at least $k$ over $F$ if
the side has more than $H$ elements. Suppose both do. Add the four header
identities from the two base choices and two alternative choices, one on
each side. The header cancels because the encoding is additive in the two
parts, even if they split symbols. For data differences $v,w$ on opposite
sides this gives $B(E_i v,E_i w)=0$ for all $i$. This extends by
bilinearity to the spans. Pick a $k$-space in each. Since $m\ge4N/u$,
the rank fact gives a window where both images have dimension above $3u$.
Orthogonal subspaces for a nondegenerate form in dimension $6u$ have
dimensions summing to at most $6u$, a contradiction.

## 2. Wires force width

Cutwidth is the minimum, over orders of the vertices, of the largest
number of edges between a prefix and its complement. Parallel edges count
separately. For connected graphs write $\mu=|E|-|V|+1$.

Consider any circuit at an ordinary sufficiently large length. Count every
retained gate, including degenerate ones, once. Process it topologically.
Substitute constants into truth tables, propagating constant results.
A nonconstant unary result can be kept as one binary gate with repeated
live pin and an appropriate truth table. Two live pins, even equal, use the
given table, with constant results on a diagonal also eligible for
propagation. A complemented wire, if represented separately, can be absorbed
in the receiving tables, or for a complemented output into its last table.
An output constant, input or complemented input is impossible since more
than one variable is essential. A retained negated projection costs a gate.
Drop everything outside the output ancestry. This gives $t$ gates, no more
than the original count, with two pins each and all $n$ variables present.
There is no restriction on the 16 tables, sharing, depth or fan-out.

For every signal used $d\ge1$ times distribute it by a binary tree of
$d-1$ new copy vertices, each with one incoming and two identical outgoing
bits. For $d=1$ use one direct wire. The output gate has no uses. The $2t$
uses are spread over $n+t-1$ signals, giving $t-n+1$ copy vertices. These
are devices for describing wire constraints only. Forgetting directions
gives a connected loopless multigraph of maximum degree three, of order
$2t+1$, with $2t+(t-n+1)$ edges and $\mu=t-n+1$. In particular shared
signals have not been counted as multiple computations.

In any vertex order of width $w$, form layers at successive cuts with one
state for each assignment to the crossing wires. Start and end with the
unique empty state. A transition preserves wires that remain across the
cut. At the vertex just visited it enforces the full local relation on all
incident wires (their values are available from the two cuts), including
output value one at the output gate. At an input it reads exactly its own
bit, requiring the outgoing value to agree. Permit all choices consistent
with these tests, regardless of wire directions. Each state has at most
$16$ outgoing transitions including bit labels, by degree three. Full paths
are exactly consistent accepting evaluations by acyclicity. In particular
the total transition count is at most $16(2t+1)2^w$.

At each state the reachable assignments of bits already read and the
completing assignments of unread bits form an accepting rectangle by path
concatenation. Ignore states on no complete path. On each accepting path
charge its input to the transition first taking the number of reachable
assignments from at most $H$ to more than $H$. This exists since the first
count is one and the last is $2^D>H$ eventually. For that transition
there are at most $H$ choices before the source, a fixed bit or no bit on
the transition, and at most $H$ suffixes at its target by the rectangle
bound. Even with nondeterminism this covers at most $H^2$ distinct strings.
Consequently
$$
 w\ \ge\ D-2b(k-1)-\log_2(16(2t+1))=n-o(n)\qquad(t\le6n).
$$

## 3. Reducing the upper bound to cubic graphs

Set $\kappa=1334611/10^7$. We will prove in §§4–7 that for any
$\eta>0$, every sufficiently large simple connected bridgeless cubic graph
of order $h$ has cutwidth at most $(\kappa+\eta)h$. We first spell out the
consequences. A bridge is an edge whose removal disconnects its component.

In a connected bridgeless subcubic multigraph merge adjacent vertices
whenever one has degree at most two or they have at least two edges between
them. Delete all internal edges in the merger. The resulting vertex has
degree at most three by the degree sum minus twice the multiplicity.
Every surviving edge still has an alternative walk between its ends by
projection of such a walk before contraction. No loops remain and $\mu$
does not increase. This terminates at a singleton or a simple bridgeless
cubic graph of order $h=2(\mu_{\rm final}-1)$. Thus a terminal layout has
width at most $2(\kappa+\eta)\mu+O_\eta(1)$, allowing the finitely many
small orders.

For expansion, each merged set has at most three original boundary edges
and a binary merger tree. Expand the terminal vertices consecutively,
putting the larger child first at each split. In a partially expanded set
of size $s$, the processed prefix is a union of completed left siblings
on the path to the first unprocessed leaf. Each such sibling corresponds
to a right turn, at least halving the current subtree size. At most
$\lfloor\log_2 s\rfloor$ such siblings each have at most three boundary
edges. Edges from earlier terminal sets to later ones or to the current set
already fit in the terminal cut just before it. This adds only $O(\log(2s))$
to the width.

For a general connected graph of maximum degree three on $v$ vertices,
delete all bridges and contract the resulting components to a tree weighted
by component orders. Each component is bridgeless because every nonbridge
lies on a cycle. Choose a central component whose removal leaves each branch
of weight at most $v/2$. Moving into a branch heavier than half until
none remains finds one, since one never moves back. Lay out that component
as above. Immediately before each vertex insert, one after another, the
recursively ordered branches attached to it. At a cut the central edges pay
at most the central width, at most one branch pays its internal width, and
at most three attachment bridges can cross, all at the pending central
vertex. The ranks of the components add to $\mu$ since joining by bridges
adds no rank. The recursion depth is $O(\log(2v))$, so following the
branch containing the cut gives
$$
 {\rm cw}(G)\le2(\kappa+\eta)\mu+O_\eta(\log^2(2v)).                 \tag{1}
$$

We also justify the perfect matching used below. For every vertex set $S$
of a connected bridgeless cubic graph, each odd component of its deletion
has an odd number of edges out by the degree sum, hence at least three.
There are at most $|S|$ of these components. Here is a proof of sufficiency
of this condition. Otherwise add edges on the same vertices to a maximal
simple graph without a perfect matching. The condition persists, as merging
components cannot increase their odd count. Its order is even by $S=\varnothing$.
Remove the set $U$ of universal vertices. If the remaining components are
cliques, match one vertex of each odd clique to a different member of $U$,
then pair off within the remaining cliques and unused $U$ by parity.

Otherwise there is a path $x,y,z$ among nonuniversal vertices with $xz$
missing (take part of a shortest path). Also $yw$ is missing for some
fourth vertex $w$. Adding either missing edge separately gives a perfect
matching using that edge. Superpose the two matchings, counting shared
edges twice. On distinct alternating cycles containing the missing edges
choose the matching avoiding each missing edge. If the missing edges lie
on one cycle, removing them leaves two even-length paths, each joining
one of $x,z$ to one of $y,w$. Match $y$ across to the endpoint $x$ or $z$
on the other path, then pair off the even numbers of remaining vertices on
the paths. All unaffected cycles can use either matching. Both cases
contradict maximality.

## 4. Edge times and the optimization on a path

Fix a perfect matching $M$ of the cubic graph. Its complement consists of
cycles. First give real scores to the matching edges. At threshold $t$ an
edge with score at most $t$ has bit one, otherwise zero. Call a vertex
split if its incident bits disagree. We want few split vertices at once
for all $t$.

For a cycle or a path of at least two vertices, keep a terminal at each
vertex, carrying the matching bit $s_i$. Optimize bits on all edges of
the cycle or path. At path ends the missing edge is omitted. Denote the
minimum split count by $F(s)$. The following three descriptions agree.

1. The minimum just defined.
2. The minimum over binary vertex labels $z_i$ of
   $\sum_i |z_i-s_i|+\sum_{ij}|z_i-z_j|$, the second sum over path or
   cycle edges.
3. The maximum number of pairwise vertex-disjoint edges $ij$ with
   $s_i\ne s_j$.

Indeed the split indicator at degree two or three is the minimum number
of bits disagreeing with a common label there. Minimize jointly and
eliminate each edge bit between two labels to obtain 2. To get 3, attach
an edge of capacity one from each vertex to the source or sink according
to its terminal, and give internal edges capacity one. A cut is exactly
the energy in 2. For completeness, starting with zero integral flow,
augment by one along residual source-to-sink paths until none exists,
treating an undirected edge as allowing signed net flow in $[-1,1]$.
The value increases and is bounded by the number of terminals. The
reachable side then has every outgoing edge saturated, proving equality
with minimum cut. Remove directed flow cycles and decompose into unit
paths by conservation. Their internal vertices are disjoint by degree at
most three. Each path uses some internal edge where terminal bits change,
and conversely a disjoint collection of such edges directly routes that
many units using the terminals. This proves equality. An isolated vertex
with just its terminal costs zero as well.

As a function on bit vectors, $F$ is symmetric under complementation and
submodular, meaning $F(x)+F(y)\ge F(x\wedge y)+F(x\vee y)$. In 2 each
absolute difference is submodular (check the two incomparable pairs of
bits), and taking the meet and join also on optimizing internal labels
proves the assertion after minimization. The same argument applies before
eliminating edge bits, with the sum of disagreements to common labels.
Thus a least joint minimizer exists by taking meets. For $s\le s'$ the
meet and join of the two least minimizers are optimal for $s,s'$
respectively by submodularity, so the least minimizers are ordered.
At constant terminal bits the internal edges must all agree for zero cost.
It follows that each internal edge can be given one fixed score, the
terminal score at which its least optimizing bit first becomes one.
This realizes all thresholds simultaneously, including repeated terminal
values.

Fix an integer $B\ge 2$. Keep cycles of length at most $B$ whole. Split
longer ones into consecutive paths of at most $B$ vertices by removing at
most $2h/B$ edges in total (use $\lceil l/B\rceil$ paths on length $l$).
Call the resulting pieces blocks. Give each removed edge the score of the
matching edge at one of its ends. The actual split count at any threshold
is at most the sum of optimized block costs plus $4h/B$, charging both ends.
The sum of block costs is at most the sum of optimized whole-cycle costs,
by description 3. Each terminal score is used from a matching edge by
at most $2B+5$ edges counting itself, all edges in its two endpoint blocks,
and incident removed edges. Here and below this bound counts copies by
origin, including when distinct matching edges happen to have equal scores.

For any integer $q\ge1$, read $q$ successive cycle edges starting at each
vertex in a fixed cyclic direction as a path, even if it wraps around.
The whole-cycle optimum is at most the sum of these path optima divided
by $q$. Indeed repeat a fixed maximum disjoint collection periodically.
Each lifted collection restricted to a window is feasible on the path,
and over starts every selected edge is counted $q$ times. This reduces
expected cost to a comparison on paths of a fixed size.

## 5. Comparing finite graphs to a line in the cubic tree

**Gaussian comparison.** For any symmetric under complementation,
submodular function $F$ on finitely many bits, threshold unit-variance
centered Gaussian variables at a common real $t$ using the convention
above. Expected $F$ is maximized over $t$ at zero, and at fixed $t$ it
cannot increase if all off-diagonal covariances increase.

For the first assertion assume positive definite covariance. Differentiate
in each threshold and sum. The contribution for coordinate $i$ is the
standard normal density at $t$ times the conditional expectation given
$X_i=t$ of
$\Delta_i F=F(1,s_{-i})-F(0,s_{-i})$ with the indicated bit inserted at
$i$. This follows by integration of the density at the moving boundary.
Conditional on $X_i=t$, the other variables equal $\rho_{ij}t$ plus
centered residuals with law independent of $t$ (subtract the regression
on $X_i$, giving zero covariance and hence independence). Their bits
are nondecreasing in $t$ in this coupling since $1-\rho_{ij}\ge0$.
The increment is nonincreasing in those bits by submodularity and has
mean zero at zero by reflection and complementation. Thus the derivative
is nonpositive for $t\ge0$, and symmetry gives the assertion.

For the second assertion interpolate linearly between positive definite
covariances. Differentiating the Gaussian density $\phi$ in an off-diagonal
entry varying both symmetric positions gives
$\partial_{x_i}\partial_{x_j}\phi$. In fact both give the density times
$(C^{-1}x)_i(C^{-1}x)_j-(C^{-1})_{ij}$ for covariance $C$. Integrating
twice at the thresholds weights $F_{11}-F_{10}-F_{01}+F_{00}\le0$ by
a nonnegative boundary density over the other variables. The line has
uniform positive smallest eigenvalue, so polynomial times Gaussian bounds
justify differentiation and integration. For singular endpoints mix both
covariances with the identity by the same positive fraction and let it
vanish. The bit laws converge since individual thresholds have probability
zero. This also covers identical variables.

**The field.** Use the rational parameters
$$
 t_*=\frac{17}{61},\quad a=\frac{1-2t_*^2}{1+2t_*^2},\qquad
 s=\frac{2t_*}{1+2t_*^2},\qquad a^2+2s^2=1.
$$
Here $0<a<1$. For positive integers $J,R$ put
$p_j=(1-a^2)a^{2(j-1)}/(1-a^{2J})$ for $1\le j\le J$, zero otherwise.
Define a probability distribution $P_e$ on matching edges starting at
matching edge $e$ by this walk.

* Choose a number of steps uniformly from $1,\ldots,R$, and one endpoint
  of $e$ uniformly.
* At each step choose one of the two cycle directions uniformly and a
  length $j$ with probabilities $p_j$. Walk that many consecutive cycle
  edges without reversing. Take the matching edge at arrival and cross it.
  Its far endpoint starts the next step. All fresh choices are independent.
* Return the last matching edge crossed.

For independent standard normals $G_f$ on matching edges use scores
$X_e=\sum_f\sqrt{P_e(f)}G_f$. They have variance one and use randomness
within a bounded radius depending only on $J,R$.

Unroll the graph into a tree of nonbacktracking walks from a vertex,
with the empty walk as root, moving to the parent by deleting the last
edge. Endpoint projection maps incident edges bijectively and pulls
the matching back to a perfect matching. Every cycle window lifts to a
segment on a bi-infinite nonmatching line. Starting the same walk at any
lift of a matching edge projects to exactly its base law by the local
bijection. Thus the covariance between two base scores is at least the
tree covariance between the chosen lifts. Indeed on each fiber over $f$
the sum of products of square roots of the two lifted masses is at most
the square root of the product of their sums by Cauchy–Schwarz. No
injectivity of the window in the graph is needed.

Index the line by integers, with matching edge $e_i$ at position $i$.
Partition the matching edges of the tree by their branch off the line,
including $e_l$ in branch $l$. For the walk starting at $e_i$, branch
$l$ has probability
$$
 \pi_{l-i},\qquad \pi_0=1/2,\qquad \pi_{\pm j}=p_j/4\quad(j>0).
$$
Indeed starting at the endpoint off the line forces branch $i$.
Otherwise the first cycle run determines the branch. No subsequent
return is possible because the walk never backtracks on the tree.
Conditional on entering a fixed branch $l$, the continuation starts
at the far endpoint of $e_l$. If $l=i$ there remain uniformly $1$ to
$R$ steps, otherwise uniformly $0$ to $R-1$ steps, with zero returning
$e_l$. These two laws share a subdistribution of mass at least
$1-1/R$ from the common step counts. Their square-root inner product is
therefore between $1-1/R$ and one. This shows directly that as $R$ tends
to infinity the covariance at distance $d$ on the line tends to
$\sum_l\sqrt{\pi_l\pi_{l-d}}$.

Letting $J$ then tend to infinity is justified by the geometric tails,
or convergence in $\ell^2$ of the square roots. The limit is $r_0=1$ and
$$
 r_d=\tfrac12 a^d+s a^{d-1}+\tfrac12(d-1)s^2 a^{d-2}\quad(d\ge1).
$$
Indeed the limiting square roots are $1/\sqrt2$ at zero and
$s a^{|l|-1}/\sqrt2$ elsewhere. The two exterior tails, the two endpoints
and the $d-1$ interior positions give the three terms respectively.
Their translates paired with independent standard normals define a
stationary Gaussian sequence (the sums converge in mean square).

For fixed $q$ the expected optimized cost of each base window at any
threshold is bounded by the tree expectation at zero, by the two Gaussian
comparisons and §4. The latter expectation tends to the length-$q$ path
expectation for the limiting sequence by convergence of the finite
covariance matrices and zero mass on threshold boundaries. All tree windows
have the same law by the walk construction (at each vertex there is one
matching and two nonmatching edges, with identical rooted branches by
recursion). Thus we may fix $J$ sufficiently large and then $R$ sufficiently
large for any prescribed accuracy, independently of the base graph.

## 6. An order working at every cut

At threshold zero in the limiting sequence let $A_d$ be the probability
of $d$ consecutive bit changes on $d+1$ positions. On a path greedily
choose a change edge whenever its predecessor was not chosen. This gives
a maximum disjoint collection since one can exchange the first edge of
a nonempty optimum for the first available change edge and recurse.
Writing $D_i$ for the change indicator and $Y_i$ for selection on edge
$i$, we have $Y_i=D_i(1-Y_{i-1})$, $Y_0=0$. Unrolling nine times for
$i\ge9$ gives an alternating sum of the last one through nine consecutive
products of $D$'s, minus the nonnegative length-nine product times
$Y_{i-9}$. Thus for $q\ge9$ the expected optimum per edge is at most
$$
 8/q+\sum_{d=1}^9(-1)^{d-1}A_d < 8/q+\kappa ,
$$
where §7 proves the strict inequality. In particular this uses no
independence between successive changes.

For any small $\delta>0$ choose $q$ with $8/q<\delta$, then $J,R$ as in
§5 within $\delta$ in expected cost per edge. The path-window inequality
of §4 now bounds the expected sum of block costs by
$(\kappa+2\delta)h$ at every fixed threshold, including graphs with
short cycles. Take $B$ large enough that $4/B<\delta$.

To pass to a single successful draw, fix a grid from $-\infty$ to $+\infty$
with standard normal mass at most $\delta/(2B+5)$ per interval. At each
grid point the sum of block costs has variance $O_{B,J,R}(h)$.
Indeed each summand is at most $B$ and determined by independent normals
within a fixed radius of that block. A block has bounded size and bounded
degree neighborhoods, so only a bounded number of other blocks have
overlapping sets of normals. The same argument gives variance $O_{J,R}(h)$
for the number of matching scores in any one grid interval. Its expectation
is at most $h\delta/(2(2B+5))$. Chebyshev's inequality and a finite union
bound give, for all sufficiently large $h$, a draw with every grid sum at
most $(\kappa+3\delta)h$ and at most $h\delta/(2B+5)$ matching scores per
interval. No score hits a finite grid point almost surely.

Assign all edge scores as in §4 and sort them, breaking ties arbitrarily.
At grid points the split count is at most $(\kappa+4\delta)h$.
At any intermediate edge prefix, including partway through a tie, at
most $\delta h$ edges were added since the preceding grid point by the
copy bound. Each affects at most two vertices, so at most
$(\kappa+6\delta)h$ vertices are split.

Order the vertices by the rank of their median incident edge in this edge
order, breaking vertex ties arbitrarily. For a proper nonempty prefix let
$r$ be the last included median rank. A crossing edge of rank below $r$
charges its excluded endpoint, whose median is at least $r$. It is the
only edge there below that median and the endpoint is split just before
rank $r$. A crossing edge above $r$ charges its included endpoint, whose
median is at most $r$. It is the only edge there above the median and that
endpoint is split just before $r$ as well, since its lowest rank is below
$r$. The two types charge disjoint sides. At most one edge of rank $r$
remains. This proves the cubic assertion of §3 by taking $6\delta<\eta$
and then $h$ sufficiently large to absorb one.

## 7. One-sided arithmetic for the nine terms

We give the reduction and the entire short integer calculation. All
roundings are directed. No numerical integration, convergence assumption
about a series at its evaluation point, or random data are required.

Use dimension $l=d+1$ from 2 through 10. Negate alternate variables to
obtain covariance $C_{ij}=(-1)^{i+j}r_{|i-j|}$, with indices from zero.
Then $A_d$ is twice the positive orthant probability by symmetry.
The pivots in exact elimination below are positive, certifying positive
definiteness by successive Schur complements. Write $A=C^{-1}$.
For a positive diagonal $b$ substitute $x=b y$ in the orthant integral.
With $Y$ independent standard half-normal coordinates this gives
$$
 A_d=\frac{2\det b}{2^l\sqrt{\det C}}\,
 \mathbb E\exp\big(Y^\top (I-bAb)Y/2\big).
$$
We choose the diagonal near $\sqrt{0.73/A_{ii}}$ simply to control the
size of intermediate terms. For even $l$ we need an upper bound, for
odd $l$ a lower one. Round each entry of $Q_0(I-bAb)$ up in the first
case and down in the second, with $Q_0=10^{12}$, obtaining an integer
symmetric matrix $H$. The exponent with $H/Q_0$ instead is ordered in the
desired direction because every $Y_iY_j$ is nonnegative.

Let $x=Y^\top H Y/(2Q_0)$. For the lower bound use the degree-35
Taylor polynomial of $\exp(x)$, which lies below it for every real $x$
by the sign of the remainder. For the upper bound use degree $K=36$.
This is already an upper bound at $x\le0$. For $x>0$ we also add an
integrated tail bound. The calculation checks that the maximum row sum
of the entrywise positive part of $H$ is at most $2Q_0/5$. By symmetry
and $2Y_iY_j\le Y_i^2+Y_j^2$ we have $x\le(2/5)\|Y\|^2/2$.
The omitted terms on $x>0$ therefore have total expectation at most
$$
 \sum_{j>K}\binom{j+4}{4}(2/5)^j
 \le 2\binom{K+5}{4}(2/5)^{K+1}.
$$
Indeed append independent coordinates up to ten. The moment generating
function of their total squared norm divided by two is $(1-z)^{-5}$
by the one-dimensional Gaussian integral. Its coefficient of $z^j$ is
the corresponding moment divided by $j!$. The tail ratio is
$(2/5)(j+5)/(j+1)<1/2$ for $j\ge37$. This treatment remains valid
irrespective of the magnitude of negative $x$.

Here are the moment recurrences to make the arithmetic reproducible.
For index subset $S$, abbreviate $W=Y_S^\top H_{SS}Y_S$ and
$c_0=\sqrt{2/\pi}$. Define
$$
 Z_{S,k}=\mathbb E W^k,\quad L_{S,i,k}=\mathbb E[Y_i W^k]/c_0,\quad
 M_{S,ij,k}=\mathbb E[Y_iY_j W^k].
$$
Start at $Z_{S,0}=1$ even for the empty set, and omit terms multiplied by
$k$ at $k=0$. Writing $S-i$ for deletion, the identities are
$$
 L_{S,i,k}=Z_{S-i,k}+2k\sum_{p\in S}H_{ip}L_{S,p,k-1},
$$
$$
 M_{S,ij,k}=
 \begin{cases}
 Z_{S,k}&i=j,\\
 (2/\pi)L_{S-i,j,k}&i\ne j
 \end{cases}
 +2k\sum_{p\in S}H_{ip}M_{S,jp,k-1},\qquad
 Z_{S,k+1}=\sum_{i,j\in S}H_{ij}M_{S,ij,k}.
$$
In fact integration by parts in $Y_i$ sends the expectation of $Y_i f$
to the expectation of $\partial_i f$ plus $c_0$ times the boundary
expectation at $Y_i=0$. Apply this to $W^k$ and $Y_jW^k$.
The last identity expands one factor. In increasing subset size the
boundary terms are already available. Only two successive orders are
needed. The Taylor sum is $\sum_{k=0}^K Z_{S,k}/((2Q_0)^k k!)$ on
the full set, with endpoint 35 instead for lower bounds.

The Python 3 calculation below uses local names Q for $Q_0$, n for
dimension, and P for a common integer scale. Each pair of integers
encloses a value after division by P. Addition and signed integer
linear combinations are exact on endpoints. The only noninteger
multiplier in the recurrence is $2/\pi$, rounded outwards each time.
For its enclosure, $16\arctan(1/5)-4\arctan(1/239)=\pi$ by the tangent
addition formula (the tangent of $4\arctan(1/5)$ is $120/119$, and
subtracting $\arctan(1/239)$ gives angle $\pi/4$ in the first quadrant).
The alternating series for arctangent is bounded by consecutive partial
sums. The function root returns the floor of P times the square root
for positive rational arguments. The diagonal b is used exactly as
chosen, and rounding of the determinant factor is in the required
direction with positive bounds. Thus no floating point enters.

```python
from fractions import Fraction as F
from math import isqrt, factorial, comb
from itertools import combinations

Q = 10**12
P = 10**45
def arc(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))

p0=16*arc(5,40)-4*arc(239,41)
p1=16*arc(5,41)-4*arc(239,40)
lo,hi=(2*P)//p1,(2*P)//p0+1

def root(x):
    return isqrt(int(P**2*x))

def inverse(A):
    n = len(A)
    R = [row+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    det = 1
    for i in range(n):
        p = R[i][i]
        assert p > 0
        det *= p
        R[i] = [z/p for z in R[i]]
        for j in range(n):
            if i!=j:
                R[j] = [v-R[j][i]*w for v,w in zip(R[j],R[i])]
    return det,[row[n:] for row in R]

def summul(v,w):
    l=u=0
    for h,(x,y) in zip(v,w):
        l += h*(x if h>=0 else y)
        u += h*(y if h>=0 else x)
    return l,u

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def times_t(v):
    x,y = v
    return x*(lo if x>=0 else hi)//P,-((-y)*(hi if y>=0 else lo)//P)

def series(H,K):
    I = tuple(range(len(H)))
    sets = [S for n in range(len(I)+1) for S in combinations(I,n)]
    rows = {S:[[H[i][j] for j in S] for i in S] for S in sets}
    subs = {S:[tuple(j for j in S if j!=i) for i in S] for S in sets}
    Z = {S:(P,P) for S in sets}
    L,M = {},{}
    l=u=F(1)
    for k in range(K):
        new={}
        for S in sets:
            J=range(len(S))
            prev = L.get(S,[])
            old = M.get(S,[])
            row = rows[S]
            sub = subs[S]
            cum = (0,0)
            L[S]=[]
            M[S]=[]
            for i in J:
                scale = [2*k*h for h in row[i]]
                L[S].append(add(Z[sub[i]],summul(scale,prev)))
                row_i = [Z[S] if j==i else times_t(L[sub[i]][j-(j>i)]) for j in J]
                if k:
                    row_i = [add(x,summul(scale,old[j])) for j,x in enumerate(row_i)]
                M[S].append(row_i)
                cum = add(cum,summul(row[i],row_i))
            new[S]=cum
        Z=new
        d=P*(2*Q)**(k+1)*factorial(k+1)
        l += F(Z[I][0],d)
        u += F(Z[I][1],d)
    return l,u

def bounds(t,N,K):
    a=(1-2*t*t)/(1+2*t*t)
    s=2*t/(1+2*t*t)
    def r(j):
        return F(1) if j==0 else a**j/2+s*a**(j-1)+(j-1)*s*s*a**(j-2)/2
    total=F(0)
    for n in range(2,N+1):
        sign=(-1)**n
        I = range(n)
        det,A = inverse([[(-1)**(i+j)*r(abs(i-j)) for j in I] for i in I])
        # choose a positive diagonal change of variables
        b=[F(root(F(73,100)/A[i][i]),P) for i in I]
        assert min(b)>0
        pref=F(2,2**n)
        for x in b:
            pref*=x
        pref*=F(root(1/det)+(sign==1),P)
        def h(i,j):
            y=Q*((i==j)-b[i]*A[i][j]*b[j])
            return -int((-y)//1) if sign==1 else int(y//1)
        H=[[h(i,j) for j in I] for i in I]
        assert 5*max(sum(max(0,x) for x in row) for row in H) <= 2*Q
        l,u=series(H,K-(n%2))
        u+=2*comb(K+5,4)*F(2,5)**(K+1)
        assert 0<l<=u
        val=pref*(u if sign==1 else l)
        total+=sign*val
        print(n, val*10**10//1, total*10**10//1)
    return total
upper=bounds(F(17,61),10,36)
assert 0 < upper < F(1334611,10**7)
assert 2*F(1334611,10**7)*(F(5933,1250)-1) < 1
```

The output records dimension, floor of $10^{10}$ times the directed
bound on $A_{l-1}$ and floor of $10^{10}$ times the running upper bound.
Floors here are for reporting only. All comparisons use the rationals.

    2 1778139304 1778139304
    3 595370843 1182768461
    4 199053912 1381822373
    5 63069088 1318753285
    6 20881419 1339634704
    7 6746542 1332888162
    8 2206430 1335094592
    9 717819 1334376773
    10 234016 1334610789

In particular the directed sum is below $0.1334610790<\kappa$.
This proves the only numerical premise of §6.

## 8. Quantifiers and conclusion

The strict inequality
$$
 2\kappa(5933/1250-1)<1
$$
allows one fixed $\eta>0$ with the same strict inequality after replacing
$\kappa$ by $\kappa+\eta$. Use this $\eta$ in (1). For $t\le6n$, §§2–3
give, uniformly over circuits,
$$
 n-o(n)\ \le\ 2(\kappa+\eta)(t-n+1)+O_\eta(\log^2(4n+2)).
$$
If $t<(5933/1250)n$, division by $n$ contradicts the fixed strict gap
for all sufficiently large $n$. Larger than $6n$ already suffices.
All graph parameters were fixed independently of $n$ and the family.
This proves the eventual inequality with no subtracted term, hence
also the joint finite projection $(5933/1250,1)$, at actual bit length.
The graph ordering is used existentially and is never supplied as advice
to the family evaluator.

## Attribution

The references explain antecedents. The argument above includes the
needed reductions and inequalities.

* McGuire, Schlesinger and Williams, *Explicit functions requiring circuits
  larger than 4.5n*, accompanying
  [proof, revision a565000](https://github.com/rrwilliams0/circuit-lb-4.6155n/blob/a56500014ba159397903dea81d41ac836f6880d5/proof.md),
  §§2.2–2.4 and 3.2, for the read-once count, cubic reduction and
  median-edge layout. We use the same general strategy. Here the terminal
  edges are the perfect matching and the optimized edges are the two-factor.
  No numerical certificate from that work is used.
* Guruswami and Kopparty, [Explicit Subspace Designs](https://www.math.utoronto.ca/swastik/subspace-designs.pdf),
  Lemma 12 and Theorem 14, for the folded determinant and disjoint evaluation
  windows. Compare Forbes and Guruswami,
  [Dimension Expanders via Rank Condensers](https://www.ias.edu/sites/default/files/math/csdm/14-15/ForbesGur.pdf),
  Construction 2.7 and Theorem 2.8. §1 gives the degree and multiplicity
  argument over the chosen fields and the quadratic checks needed here.
* The circuit convention is that of Li and Yang, ECCC TR21-023,
  2021-02-20, §§1.1, 2.1, 2.4 and 3.3, as specified in the challenge.
  No gate-elimination bound or affine-disperser construction is assumed.
