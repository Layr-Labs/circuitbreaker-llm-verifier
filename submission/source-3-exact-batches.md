# source-3-exact-batches.md

Purpose: Ports-case input: exact batch lower bound (Theorem 12.1, thm:batches) of the Hamiltonian-cycle companion with its proof, the clock gap theorem and the compression it uses.

Provenance: verbatim, unmodified LaTeX source files from the repository openai/math at commit 92b516ef8e2abf66c3db7aa31438d3010bc7956f. Each file below is reproduced byte-for-byte with its path and SHA-256. Copyright OpenAI; licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0), as stated in the repository LICENSE. No modifications were made. Cross-references of the form \ext{G}{...} and \ext{P}{...} point to the Euclidean-geometry companion (G) and the Hamiltonian-cycle companion (P); \ext{M}{...} or local \ref point within the same preprint.

## File `preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/prices.tex` (sha256 200774b8b4ed797505f9df88784bab7b0142524678bf077f3ef7f7e7843ee006, 13413 bytes)

````latex
\section{Tensor prices and wire distances}\label{sec:prices}

A tensor network supplies a coefficient array by sending labels along
wires and contracting tensors at their endpoints. A price assigns a
number to the array once its indices have been placed at sites. Local
linear maps can only decrease that number, and the prices of independent
wires add. Thus the wires in a network must together pay at least the
price of its output. We will also need the cost of two operations on a
network, moving an output index and summing several possible supplies.
Throughout this section and Part~\ref{part:no}, we use natural logarithms
for prices. This multiplies the base-two prices of \cite{oaG} by
$\log 2$ and preserves the units of wire distance.

\subsection{Local maps, placements and limits of tensors}

Fix a field $K$ and a finite set $J$ of at least two sites. A
\emph{restriction} acts on a tensor by a linear map at each site
(or by precomposition when the tensor is viewed as a multilinear
form). Two operations combine tensors on $J$. The tensor product
groups the corresponding factors at each site. The direct sum places
the two tensors in disjoint blocks of the local spaces. Up to mutual
restriction, these operations form the tensor semiring in Strassen's
asymptotic spectrum \cite{Strassen}.

A \emph{spectral point} $\varphi$ is a nonnegative real-valued
function on this semiring. It is monotone under restriction,
multiplies on tensor products, adds on direct sums, and preserves
zero and one. Matrix rank after flattening across a fixed nontrivial
bipartition is one example. Choose a scale $D>0$ and put
$H(T)=D\log\varphi(T)$, with $H(0)=-\infty$. Every nonzero tensor
restricts to a nonzero simple tensor, so $H(T)\ge0$ for $T\ne0$.

To share one label with $q$ possible values among the sites of a
nonempty $A\subseteq J$, use the diagonal tensor
\[
 \Delta_A(q)=\sum_{i=1}^q\bigotimes_{a\in A}e_i,\qquad
 \delta(A)=H(\Delta_A(2))/\log 2 ,
\]
with one-dimensional slots outside $A$. Tensor products multiply
label sizes, and restriction can reduce them. Comparing powers of
$q$ with powers of two therefore gives $H(\Delta_A(q))=\delta(A)\log q$.
In particular $\delta(J)=D$, since $\Delta_J(q)$ is the direct sum of
$q$ unit tensors. For $a\ne b$, the two-site diagonal is a wire from
$a$ to $b$. Its rate $d(a,b)=\delta(\{a,b\})$ defines a pseudometric
when $d(a,a)=0$. Joining two wires gives the triangle inequality.
A diagonal restricts to a wire between any pair of its sites.
Conversely, equating the labels on the edges of a tree spanning $A$
supplies the diagonal, even if the tree uses auxiliary vertices.
Consequently
\[
    \operatorname{diam}(A)\leq\delta(A)\leq
    \sum_{uv\ \mathrm{in\ the\ tree}}d(u,v).
\]

In a \emph{spectral space}, every finite set $A$ of positive diameter
carries a price $H_A=\delta(A)\log\varphi_A$ that induces the given
wire distances. The prices agree when one adds one-dimensional slots,
and a nonzero tensor supported at a single site has price zero. The
metric quotient of the sites of any spectral point carries this
structure \cite[Section~\ext{G}{sec:spectra}]{oaG}. A \emph{placement}
$x=(x_i)$ assigns each index of a tensor $T$ to a site. Group indices
assigned to the same site and write $H(T;x)$ for the resulting price.
A local map may act jointly on all indices at its site.

\par\Needspace{6\baselineskip}
\begin{lemma}[Price inequalities]\label{price:rules}
Let $T\ne0$ have local dimensions $q_i$ and let $x,y$ be two placements
in one spectral space. Then
\begin{equation}\label{price:transport}
   |H(T;x)-H(T;y)|\leq\sum_i d(x_i,y_i)\log q_i .
\end{equation}
For $L\ge1$ tensors of the same format at sites in $A$,
\begin{equation}\label{price:sum}
    H\left(\sum_{j=1}^L T_j\right)
       \leq\max_j H(T_j)+\delta(A)\log L.
\end{equation}
At fixed placement and format over an algebraically closed field, every
price sublevel is Zariski closed.
\end{lemma}

\begin{proof}
A wire of dimension $q_i$ can transport index $i$ from $x_i$ to $y_i$
by a contraction. Reversing the move proves Equation~\eqref{price:transport}.
Folding the local summand spaces takes a direct sum to an ordinary
sum. Apply additivity of $\varphi_A$ and take logarithms to obtain
Equation~\eqref{price:sum}. At a single site every nonzero sum has
price zero.

For closedness, let $U$ lie in the closure of a set of tensors of
price at most $b$ in an ambient tensor space of dimension $v$.
For every $h\ge1$, the map $T\mapsto T^{\otimes h}$ is polynomial.
The span of its values on the set is closed and hence contains
$U^{\otimes h}$. Expanding in degree-$h$ monomials in the entries
of $T$ bounds the dimension of this span by
$\binom{v+h-1}{v-1}$. Express $U^{\otimes h}$ in a basis of such
powers. Scaling a tensor by a nonzero constant preserves its price.
Equation~\eqref{price:sum} thus gives
\[
 hH(U)\le hb+\delta(A)\log\binom{v+h-1}{v-1},
\]
where $A$ is the set of occupied sites. Dividing by $h$ and letting
$h\to\infty$ proves the claim
\cite[Lemma~\ext{G}{lem:spectral-closure}]{oaG}
(see also \cite{SpectralSublevels}).
\end{proof}

For a network with fixed output sites, applying its local coefficient
tables to the product of its wire tensors supplies the output by
restriction. The sum of the wire prices therefore bounds the output
price, including in a limit at the same format. If a network shares
one label across several sites, its contribution is the corresponding
diagonal price. Equation~\eqref{price:sum} gives the same charge for
the common label selecting a summand.

\subsection{The spaces of wire distances}

A Hadamard space is a complete geodesic $\operatorname{CAT}(0)$ space.
Every spectral space extends isometrically to a Hadamard spectral
space that preserves its prices. The price of a nonzero tensor is
convex as its indices move simultaneously along constant-speed
geodesics. Three operations preserve spectral realizability. One can
rescale the metric and all prices by a common positive factor, pass
to a closed convex subspace, or take a pointed ultralimit
\cite[Theorem~\ext{G}{thm:geometry}, Proposition~\ext{G}{prop:joint-convexity}
and Section~\ext{G}{sec:limits}]{oaG}. For an ultralimit,
Equation~\eqref{price:transport} bounds the price on bounded
configurations and ensures independence of the representing sequences.

Let $\mathcal X_\chi$ denote the class of Hadamard spaces admitting
spectral prices over a field of characteristic $\chi$. The geometry
depends only on $\chi$. Indeed, scalar extension preserves the
possible simultaneous spectral values of tensors over the subfield
\cite[Lemma~\ext{G}{lem:comparison}]{oaG}, and every binary wire is
defined over the prime field. Finite wire-distance tables suffice to
recover a spectral structure on a Hadamard space. Fix a basepoint
and take a pointed ultralimit of realizations of its finite subsets
containing that point. An ultrafilter containing every tail gives an
isometric copy of the space, to which the limiting prices restrict.
We may therefore work over an uncountable algebraically closed field
of the chosen characteristic.

A class of metric spaces \emph{admits ports} if regular multigraphs
of a single positive degree and unbounded orders satisfy a uniform
Poincar\'e inequality for squared distances in all its spaces, as in
Section~\ref{sec:intro}. We allow symmetric nonnegative integral arc
counts of the given row sum, including diagonal entries. The condition
for $\mathcal X_\chi$ is precisely port admission by $\chi$
\cite[Definition~\ext{G}{def:ports}]{oaG}. Taking a metric quotient,
duplicating sites, or rescaling their distances preserves the inequality.

\subsection{The cost of sharing the summand index}

The balanced-cut decomposition in Part~\ref{part:no} will have at most
$2^d$ summands for $d$ row sites in a unit ball. By
Equation~\eqref{price:sum}, the charge for choosing the summand
depends on the diagonal rate of the row sites. The tree bound can grow
linearly in the number of sites. In the spaces we use, the following
estimate reduces this growth to the square root of its logarithm.

If $\chi$ has no ports, Theorem~\ref{prod:main} gives a subclass of
$\mathcal X_\chi$ that still has no ports and is closed under finite
$\ell_2$ products, positive rescaling, closed convex subspaces and
pointed ultralimits. This subclass contains a nontrivial segment,
since a class of one-point spaces admits every port family. Rescaling
segments and taking a pointed limit gives a line. Products of lines
and pointed limits then give a copy of the separable Hilbert space
$\ell_2$ (pass to the closed convex subspace generated by the
coordinate directions). Thus for $Y$ in the subclass we can place a
configuration in $Y\times\ell_2$ at Hilbert coordinate zero and choose
spectral prices on the product.

When $Y$ is a metric cone with tip $o$, these prices can be made
positively homogeneous under radial dilations. For $T\ne0$ replace
$H(T;x)$ by
\[
       \lim_{s\downarrow0} H(T;s x)/s .
\]
Joint convexity and the zero price at the tip give the limit. It is
also an ultralimit of the rescaled spectral prices, so it has the
same wire metric and satisfies the spectral axioms. This construction
applies to products of cones as well.

\begin{lemma}[Diagonal price in a ball]\label{price:diagonal}
Let $A$ consist of $n\ge2$ sites in a ball of radius $r$ in a geodesic
metric space $Y$. Equip $Y\times\ell_2$ with spectral prices, and
place the sites at Hilbert coordinate zero. Then
\[
  \delta(A)\leq \sqrt{2\pi}\,r n\,
  \phi\bigl(\Phi^{-1}(1-1/n)\bigr)=O(r\sqrt{\log n}),
\]
where $\Phi$ and $\phi$ are the standard normal distribution function
and density.
\end{lemma}

\begin{proof}
Rescale to $r=1$, since the claim at $r=0$ is immediate. Write $o$
for the ball center. We will compare the marginal cost of adding
each $a\in A$ to a ball in the Hilbert coordinates through $o$. Each
comparison takes place in a Euclidean patch, the product of a single
geodesic segment $[o,a]$ with a finite-dimensional Euclidean space.

First we show that on any finite-dimensional convex Euclidean patch
the diagonal rate of a finite nonempty set $V$ equals its mean width,
\[
 W(V)=\sqrt{2\pi}\,\EE\max_{v\in V}\langle G,v\rangle,\qquad
 G\ \text{a standard Gaussian vector}.
\]
The flat law of \cite[Theorem~\ext{G}{thm:flatlaw}]{oaG} gives this
identity on an entire Euclidean space. At a relative interior point
$y$ of a patch, each tangent rescaling limit contains its whole
translation space. Hence for every finite nonempty configuration $E$
of directions in that space,
\[
          \lim_{h\downarrow0}\delta(y+hE)/h=W(E).
\]
To pass from tangent configurations to $V$, work in its convex hull.
Adjoining any point of this hull preserves price. Indeed, the added
leg can be copied at any existing site, and its price is convex
in its position. Discarding the added leg gives the reverse inequality.
Choose a relative interior point as origin and
adjoin it to $V$. Thus $t\mapsto\delta(tV)$ has right derivative
$W(V)$ at $t=0$.

To bound its derivative at $0<t<1$, adjoin $(t+h)v$ to $tV$ for
each $v\in V$ in turn. Write $y=tv$ and $E=tV-y$, so $0\in E$.
For fixed $M>0$ and small $h>0$, the smaller configuration
$y+MhE$ lies in the convex hull of $tV$ and contains $y$. Adjoin
it at zero additional cost. Submodularity on intersecting sets
\cite[Proposition~\ext{G}{lem:submod}]{oaG} now bounds the increment
from adding $y+hv$ by the same increment starting from $y+MhE$
alone. The point $y$ is interior relative to the hull of $V$. After
division by $h$, the latter increment tends to
\[
             W(ME\cup\{v\})-W(ME).
\]
Let $M\to\infty$. Since $0\in E$, dominated convergence gives the bound
\[
 \sqrt{2\pi}\,\EE\!\left[
   \langle G,v\rangle_+\,
   \mathbf1_{\{\max_{e\in E}\langle G,e\rangle=0\}}\right].
\]
The event means precisely that $v$ maximizes $\langle G,\cdot\rangle$
on $V$. Almost surely the maximizing point is unique, and its value
is nonnegative since $0$ is in the hull. Summing these increments over
$v$ bounds the right derivative of $\delta(tV)$ by $W(V)$.
Convexity and continuity now give $\delta(V)=W(V)$.

For $t\ge0$, take a finite net $F$ in the Euclidean ball of radius
$t/\sqrt j$ in $j$ Hilbert directions through $(o,0)$. Monotonicity
and submodularity give
\[
 \delta(A)\leq\delta(F)+
        \sum_{a\in A}\bigl(\delta(F\cup\{a\})-\delta(F)\bigr).
\]
Use the patch formula for $F$ and $F\cup\{a\}$. Sending the mesh to
zero at fixed $j$ gives the Gaussian maximum $t\|G_j\|/\sqrt j$ on
the ball, where $G_j$ is a standard $j$-dimensional Gaussian. The same Gaussian linear functional has
value at $a$ equal to $d(o,a)G$ for an independent standard normal $G$.
The ball maximum tends in mean square to $t$ as $j\to\infty$, so
\[
 \delta(A)\leq\sqrt{2\pi}\left(t+
          \sum_{a\in A}\mathbb E(d(o,a)G-t)_+\right)
       \leq\sqrt{2\pi}\left(t+n\mathbb E(G-t)_+\right).
\]
Taking $t=\Phi^{-1}(1-1/n)$ and integrating the normal density gives
the stated expression. Taking $t=\sqrt{2\log n}$ gives the order bound.
\end{proof}

The leading constant is sharp even on a Hilbert space. For $n$
orthogonal unit vectors the flat law gives
$\delta(A)=\sqrt{2\pi}\,\EE\max_{i\le n}G_i$ for independent standard
normals $G_i$. The normal tail estimate gives
$\EE\max_iG_i\sim\sqrt{2\log n}$, so both sides of the bound have
leading term $2\sqrt{\pi\log n}$ at radius one.
````

## File `preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/model.tex` (sha256 2c5f4f923b199c4757fc35c8fc9ecaa3e3c35122950b797d35cb8cf690e9f35d, 6875 bytes)

````latex
\section{A signed counting tensor}\label{sec:model}

Fix a characteristic $\chi$ admitting ports, in the sense of
Section~\ref{sec:prices}. The bounded-degree expansion property can
equivalently be tested at power-of-two orders
\cite[Definition~\ext{G}{def:ports} and the discussion there]{oaG}.
In this case the port identities compress a tensor network while
preserving its contraction. We encode the signed counts of a universal
machine as coefficients of a polynomial. For exact networks the
contradiction comes from making a machine recover its own count and
add one. Extending the argument to the closure of circuit outputs gives
a stretched-exponential circuit lower bound for Hamiltonian cycle and,
when $\chi\ne2$, for the permanent.

Throughout Part~\ref{part:port}, logarithms are to base two. A wire
with $2^b$ possible labels has width $b$ bits. Unless specified to be
absolute, exponents in the length estimates may depend on $\chi$ and
the port constants.

\subsection{The coefficient of a computation}

Fix a self-delimiting binary encoding of multitape Turing-machine
programs, for example by transition tables with explicit tapes and
a fixed alphabet. An input $x\in\{0,1\}^n$ begins with the code of a
program. Run the program with read access to all of $x$. At each
step it may request a fresh private bit and branch on its value.
Give each branch $n^{100}$ simulated steps. A valid halt returns
$+1$, $-1$ or $0$, and a malformed program, an error or a timeout
contributes zero. The encoding admits deterministic universal
simulation with polynomial overhead.

Let $U_n^*(x)$ be the sum of these outputs in $\mathbb Z$. This is a
clocked universal GapP function \cite{GapP}. Viewing its table as a
tensor with $n$ bit indices, form the polynomial
\begin{equation}\label{eq:signed-witness}
  P_n^*(Z)=\sum_{x\in\{0,1\}^n}U_n^*(x)\prod_{i=1}^n Z_{i,x_i}.
\end{equation}
The choice of one variable from each pair $(Z_{i,0},Z_{i,1})$
records the bits of $x$. Thus the coefficient of the corresponding
monomial is the signed count for that input, and every monomial
has degree $n$. We use the same notation over a field after mapping
the integer coefficients to it.

To see uniform $\VNP$ membership, supply $x$ and a string of $n^{100}$
guess bits as Boolean summation variables. A deterministic verifier
feeds the bits to the program as it requests them and requires every
unused bit to be zero. Each computation path therefore has exactly
one padded guess string, and $|U_n^*(x)|\le 2^{n^{100}}$. Implement
the verifier by a uniform polynomial-size Boolean circuit of bounded
fan-in. Introduce a sum bit for each gate output and multiply the
truth-table predicates of all gates. Each predicate is a
constant-degree integral polynomial, obtained by summing products of
literals for the allowed rows. For fixed input and guesses there is
one consistent gate assignment. Weight it by the positive-output
indicator minus the negative-output indicator and by
\[
                 \prod_i\big((1-x_i)Z_{i,0}+x_i Z_{i,1}\big).
\]
The resulting polynomial has polynomial size and degree before the
Boolean sum. The same construction over each field yields
\eqref{eq:signed-witness}.

\subsection{Batches and border circuits}

A bit network contracts local tensors by summing products over paired
bit indices. A ternary equality tensor can pass the same bit to
several factors. The \emph{volume} counts tensors and wires, including
one wire for each unpaired exterior index. A network is
\emph{trivalent} if each tensor has at most three incident indices,
including exterior ones. Loops, parallel wires and disconnected
networks are allowed.

A batch of $k$ copies has the exterior table
\[
        (x^{(1)},\ldots,x^{(k)})\longmapsto
              \prod_{j=1}^k U_n^*(x^{(j)}).
\]
A network realizing this table may connect indices from different
copies internally. The first lower bound controls the cost per copy
even with this freedom.

\begin{theorem}[Exact batches]\label{thm:batches}
Fix a finite field $F$ of characteristic $\chi$.
There are constants $\sigma,\delta>0$ such that, for all sufficiently
large $n$ and every $1\le k\le 2^{n^\sigma}$, every trivalent bit
network over $F$ realizing the batch $(U_n^*)^{\otimes k}$ has
volume greater than $kn^{1+\delta}$.
\end{theorem}

\begin{theorem}[Border lower bound in port characteristics]\label{thm:stretch}
There are $\sigma,\varepsilon>0$ such that over every field $F$ of
characteristic $\chi$, including the case $\chi=0$,
\[
   \bsz_F^{[n]}(P_n^*)>2^{n^\sigma}
       \qquad\text{for all sufficiently large }n .
\]
For all sufficiently large $N$ in this characteristic,
\[
   \bsz_F^{[N]}(\HC_N)>2^{N^\varepsilon}.
\]
The same bound holds for $\Per_N$ when $\chi\ne2$.
\end{theorem}

\paragraph{How the computation uses its own count.}
Pin the program bits of $R$ tensors $U_n^*$ and join pairs of their
other bit indices. Each tensor can then check a portion of a
computation or carry out a private job. Summing the shared bits
multiplies the local path counts and adds over consistent public
computations. For an appropriate wiring, the resulting scalar counts
the successes of a prescribed program whose code and advice are
supplied as pins.

Suppose the batch in Theorem~\ref{thm:batches} had a small exact
network. Use it in place of each group of $k$ processors. An evaluator
can read the program and advice as data, recover the pins and links,
and count assignments in the substituted network modulo the
characteristic. This evaluator needs too many public steps for the
original processors to run directly. The port identities reduce the
number of bits that must be guessed and checked jointly. The remaining
checks split into short private jobs that individual processors can
execute. The original program can consequently run the compressed
evaluator on its own description and contribute one additional
success. The two evaluations of its count then differ by one in the
prime field. Section~\ref{sec:batches} gives the exact argument, whose
batch lower bound also enters the analysis of matrix multiplication
in \cite{oaM}.

For Theorem~\ref{thm:stretch}, the proposed small circuit supplies a
table of coefficient queries in formal scalar parameters. Many such
queries can again be counted together. The target coefficient vector
may, however, lie only in the closure of the circuit outputs. On a
curve reaching that vector the parameters can have poles, even
when the contracted count has a well-defined value. The Cartier
operator on differentials yields matrices for the monomials in the
parameters. Their weighted sum acts on one common nonzero vector by
the boundary value of the count. This identity lets the program add
one at a nonzero coordinate without having to compute the vector.
The projections to Hamiltonian cycle and the permanent then complete
Theorem~\ref{thm:main}.
````

## File `preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/compress.tex` (sha256 6273f48addd858ba25c97df562698ae669347c54d74335c0dc608cff6343929d, 9340 bytes)

````latex
\section{Compression from ports}\label{sec:compr}

Assume throughout this section that the characteristic admits ports.
To enumerate a contraction directly, one assigns a bit to every wire
and multiplies the entries of all tensors. The compressor replaces
this enumeration by a sum in which fewer bits are shared between
positions. Once those bits are fixed, each position can sum over its
own indices independently. We describe the expansion from
\cite[Theorems~\ext{G}{thm:compressor} and~\ext{G}{thm:conversion},
Lemma~\ext{G}{lem:descriptors}]{oaG} and use it to evaluate a closed
network in subexponential time. Section~\ref{sec:gap} will use the
separate bounds on shared and private work.

\subsection{An exact expansion with fewer shared bits}
The compressor applies to a network indexed by base vertices and lanes.
The base is a directed loop-free multigraph of fixed in- and out-degree
$d$, a power of two with $d\ge4$. Each pair $(u,x)$ of a base vertex
and a lane $x\in\{0,1\}^h$ is a \emph{position}. A base arc
$e:u\to v$ with mask $\tau_e$ induces an actual arc from $(u,x)$ to
$(v,x+\tau_e)$ in each lane, with addition bitwise modulo two. Each
actual arc carries a string of bits shared by its two endpoints. The
width may vary from lane to lane and may be zero. Write $P$ for the
number of positions, $D$ for the maximum width and $A$ for the
contraction of the factors at the positions. A factor may also
depend on parameters, including advice bits.

One compression block applies a fixed sequence of local tensor
identities. Each identity is a sum, and a \emph{history} records one
admissible summand at every application. Given $t\ge1$ blocks with
$b_0t\le h$, where $b_0$ is fixed, the final network in a history
$\lambda$ has bounded degree and at most $P$ positions. Let $z$ assign
bits to its arcs. At a final position $v$, let $y_v$ assign the bits
private to that position and let $K_{\lambda,v}$ be the product of its
local entries and equality tests. The compressor gives the identity
\[
 A=\sum_{\lambda}\sum_z
          \prod_v\left(\sum_{y_v}
             K_{\lambda,v}(z|_v,y_v)\right),
\]
where $z|_v$ denotes the strings on arcs incident to $v$. Each original
factor moves intact to one final position, with all of its arguments.
Three estimates determine the cost of implementing this identity.

\begin{enumerate}
\item The shared string $z$ has length $O(2^{-t}P(D+1))$ in every
history. The construction controls a quadratic energy of the wire
widths. Local tensor identities derived from a comparison of
Dirichlet energies reduce the leading coefficient in the energy bound
while raising the degree. The ports restore bounded degree at a fixed
cost. Grouping enough shrinking steps into each block gives the factor
$2^{-t}$ in the bound on total width.

\item The local contraction at any one $v$ uses at most $C^t$
occurrences of bit strings, map entries and original factors across
all its recursive levels, for a fixed $C>1$. Each string has length
at most $C^t(D+1)$. Here an original factor counts as one occurrence.
The maps use a fixed finite list of scalars satisfying fixed integer
polynomial equations. Applying the companion theorems over the prime
field gives a solution there, and the identities hold over any
commutative unital ring containing a solution. For given bit strings
a map entry is zero if a forbidden pattern occurs. Otherwise it is a
monomial in these scalars, of degree at most $C^t(D+1)$. The tests
and exponents take binary work polynomial in the string widths, with
an absolute exponent.

\item A history specifies the layout before any private bits are
read. Suppose $P,D\le V$ and $t=O(\log V)$. Given the initial arc
widths, indexed endpoint slots and masks, a nondeterministic
random-access procedure uses $O(P\operatorname{polylog}(2V))$ bit
operations and guessed bits per path. Its successful paths are in
bijection with admissible histories. At each level the procedure
records the fields, slices and ties needed for the local sums, and a
description of each map test of length $\operatorname{polylog}(2V)$.
These records can be accessed by address.
\end{enumerate}

\subsection{Evaluating closed networks}

The application to integer multiplication in \cite{oaT} uses both the cost
of evaluating the contraction and the cost of constructing its formula.

\begin{theorem}[Enumerable contraction]\label{thm:closed}
Fix a characteristic admitting ports. There is an $\eta>0$ such that
every closed bit network of volume at most $s$ and maximum degree at
most $s^{1/20}$, over any field of this characteristic, has a formula
for its contraction using $2^{O(s^{1-\eta})}$ arithmetic operations
and local entry queries. The topology determines the formula, which
can be generated deterministically in $2^{O(s^{1-\eta})}$ bit
operations and uses fixed prime-field constants. In characteristic
zero, for integer entries of polynomial bit length, evaluation takes
the same number of bit operations plus the time for the queries.
\end{theorem}

\begin{proof}
\emph{Routing the input network.}
For large $s$ choose the least $h$ with $P=h2^h\ge s^{9/10}$.
Then $P=\Theta(s^{9/10})$ and $h=\Theta(\log s)$. Use the positions
$(j,x)$ with $j\in\mathbb Z/h\mathbb Z$ and $x\in\{0,1\}^h$. From
$(j,x)$ put arcs to $(j+1,x)$ and $(j+1,x+e_j)$, where $e_j$ is the $j$th unit
vector. Add parallel slots of width zero to reach base degree $d$.

Place the input tensors in the $2^h$ lanes at $j=0$. Give each
tensor weight one plus its degree and always place the next tensor
in a lane of least current load. The total weight is at most $2s$.
The largest final load $q$ is at most the average load plus the
largest weight, so
\[
       q\le 2s/2^h+1+s^{1/20}=O(s^{1/10}\log s).
\]
Orient the original wires arbitrarily, and form a bipartite graph on
two copies of the lanes by joining the source lane of each wire to
its destination lane. Both sides have maximum degree at most $q$.
Pair their unused slots to complete a $q$-regular bipartite
multigraph. Successive perfect matchings split its edges into $q$
permutations.

Each permutation can be routed in one forward and one reverse trip
around the cursor $j$, by the Bene\v s construction~\cite{Benes}.
To see this, pair lanes differing in the first bit at both source
and destination. The permutation induces a degree-two bipartite
multigraph on the pairs. Color each cycle alternately. The switches
at the first and last stages can now send one color to each half, and
within either half the colored edges specify a permutation on one
fewer bit. Induction routes each permutation with at most one item
per lane on each pass. The reverse trip traverses the same arcs in
the opposite direction, which is allowed for bit equalities. Give
the two passes distinct bit slots and discard the padding wires.
Each original bit assignment has a unique extension satisfying the
equalities along these routes.
The maximum actual arc width $D$ and the local load, including the
tensors placed at $j=0$ and the routing ties, are both $O(q)$.

\emph{Enumerating the compressed expansion.}
Take $T=\lfloor a\log_2 s\rfloor$ blocks for a sufficiently small
fixed $a>0$ so that $b_0T\le h$. For each history the shared arc
bits have total length
\[
        O(2^{-T}P(D+1))=O(s^{1-a}\log s).
\]
The choices of local summands themselves use $O(PT\log s)$ bits.
There are $O(P)$ applications per substep and boundedly many substeps
per block. Each choice is a fixed number of integers of polynomial
magnitude. To enumerate histories deterministically, enumerate
the guess tapes for the layout procedure, checking choices in order
and requiring unused bits to be zero. This counts each successful
path once and costs $O(P\operatorname{polylog}s)$ bits per tape.

At each final position there are at most $C^T$ private fields of
length at most $C^T(D+1)$. Expanding the initial position factors
adds at most $O(C^T q)$ original tensors and routing ties. By taking
$a$ small enough, the number of private bits and the local load are
each at most $s^{1/2}$ for large $s$. For each pair $(\lambda,z)$
form the sum over $y_v$ at each position, then multiply the local
sums. For fixed $(\lambda,z)$ the work is the sum of the local enumeration
costs, because each private assignment occurs in a single local sum.
Thus the logarithm of the total work is at most
\[
 O\bigl(P\operatorname{polylog}s+s^{1-a}\log s+s^{1/2}\bigr)
       =O(s^{1-\eta})
\]
for some $\eta>0$. The layout records generate all indices, tests
and scalar monomials in polynomial work per assignment. This gives
both the arithmetic formula and the claimed bound for listing it.

In characteristic zero choose the fixed map scalars in $\mathbb Q$
and let $m$ clear their denominators. Each term of a local sum is
a product of polynomially many input entries and scalars with
polynomial total degree. Its denominator divides $m^{\mathrm{poly}(s)}$.
A local sum has at most $2^{\mathrm{poly}(s)}$ terms. Multiplying
polynomially many such sums and then adding over the outer enumeration
still gives polynomial bit length, since a common denominator at each
stage is a polynomial power of $m$. This argument also works for
inputs in a fixed ring of cyclotomic integers by using a fixed
integral basis. The polynomial cost per operation is absorbed into
the displayed bound.
\end{proof}
````

## File `preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/gap.tex` (sha256 2401abf1cee65141dbd466e6b2dcf885c8b0952096b22707e9ae5340ae699336, 17134 bytes)

````latex
\section{Two public clocks for counting computations}\label{sec:gap}

A batch and its description can both be exponential in a power of $n$.
The enumeration bound of Theorem~\ref{thm:closed} measures work in
terms of the whole network. The diagonal argument needs a different
bound. A public computation must specify the bits shared between
processors, while each processor can spend polynomial time in $n$
checking its own bits. We will distribute a long public computation
among private jobs whose inputs fit on individual processors.
We adapt the distribution of random access traces in
\cite[Section~\ext{G}{app:trace}]{oaG}.

The public machine is a universal random access machine (RAM) on
$w$-bit words. A tick acts on a bounded number of words, can address
memory indirectly, and can request one binary guess. Its fixed finite
instruction set includes Boolean operations, comparison, shifts and
addition. Multiplication, division, parsing and indexing take
$\operatorname{poly}(w)$ ticks on word-sized data. The machine starts
with a description of at most $R$ words, including its program, input
and any advice. Pad its reserved $R$ words with zeros and initialize
all other cells to zero. Instructions can equivalently
be fetched from read-only memory. We count paths that halt with output
one within the prescribed cap.

For small positive rational constants $b,\rho$, let
\[
    n^\rho\le \log R\le 3n^\rho,\qquad
    w=\lceil 20\log(nR)\rceil,\qquad
    T_-=\lfloor R n^{1-b}\rfloor,\quad
    T_+=\lceil R n^{1+b}\rceil .
\]
Our arrays have size $R n^{O(1)}$ with small absolute exponents, or
length $o(R)$. Counters of $O(w)$ bits use a bounded number of words.
Given $(n,R)$ explicitly, the programs compute the clocks and other
rounded powers with fixed rational exponents by integer comparisons or
bit lengths in $\operatorname{poly}(w)$ time.

At the smaller public cap $T_-$, the RAM may issue \emph{private jobs}.
Each job supplies at most $\lfloor n^{1/2}\rfloor$ bits to a fixed
multitape machine that can make binary guesses and has $n^{20}$ steps
per path. Its only input is the job string. The public cost includes one
tick per job and one per bit issued. A \emph{completed path} consists
of a public path and one private path for each job it issues. It
succeeds when the public path and all those private paths accept.
To use a quantity computed in private, the public machine guesses
its value and includes the claim in the job for verification.

\begin{theorem}[Clock gap]\label{thm:gap}
Fix the compressor identities of Section~\ref{sec:compr}. Choose
$0<b<1/20$ sufficiently small for these identities, then $0<\rho<b$
sufficiently small. The following statements hold for all sufficiently
large $n$, with the private machine fixed in (1).
\begin{enumerate}
\item \emph{Realizing the smaller clock.} For any fixed private machine,
$R$ copies of $U_n^*$ realize the number of completed successes at cap
$T_-$. Pin some slots to bits, pair the rest, and sum over the common
bit in each pair. The equality holds over $\mathbb Z$. From the size
parameters and the public description, a uniform RAM generates all
pairs and literal pins in $Rn\operatorname{poly}(w)$ ticks, with
polynomial exponent independent of $b,\rho$. The same pairing works
for every description of at most $R$ words at the given $(n,R)$,
with its literal pins set from the padded description.

\item \emph{Simulating the larger clock.} For a RAM computation at cap
$T_+$ without private jobs, a uniform procedure with a fixed private
machine uses $o(T_-)$ public ticks with jobs. Each completed success
has a monomial weight in the compressor scalars. Its public path
records the exponents, in $O(w)$ bits each. Over any commutative
unital ring satisfying the compressor identities, the sum of these
weights equals the simulated acceptance count in the ring. The
procedure takes any simulated description of at most $R$ words,
including one already in public memory. Its fixed compressor templates
use only the names of the scalars.
\end{enumerate}
\end{theorem}

The first construction uses only Boolean predicates and does not
require port admission. In the second, compression leaves enough
public time for additional $\operatorname{poly}(w)$ work per original
processor. Both diagonal arguments will call the first construction on
a supplied description that includes the actual program and advice.
For this reason its generator must reproduce the literal pins as well
as the pairings.

\subsection{Encoding a random access trace}

Both constructions use the same encoding of a RAM trace as a trivalent
Boolean network.
For a tick cap $U$ between $T_-$ and $T_+\operatorname{poly}(w)$,
it has one satisfying assignment per accepting path. Specified final
memory reads may be tested against supplied bits or exposed as outputs.
We use the guess-and-check representation of nondeterministic
computations \cite{Cook} and a sorting-based memory check
\cite{TinyRAM}.

Record initialization writes of the description. Split each tick into
a bounded number of microsteps making at most one memory access apiece,
including instruction fetches. Guess read values and any requested
nondeterministic bit, check the register transition, and record every
probe. Sort the initialization, probe and final-read records by address
and time, breaking any ties in a fixed order. Within each address,
adjacent records propagate the current value starting at zero. A write
replaces that value and a read must return it. Pin input literals and
acceptance, force unused guesses to zero, and pad a halted computation
uniquely. All auxiliary values, including the outputs of comparisons
and the current-value fields, are forced on a given path. Replacing
gates by their Boolean relations and distributing repeated bits by
binary or ternary equality gives the asserted multiplicity.

Use $O(U)$ rows, rounded up to a power of two, allowing $O(U)$ final
reads. Put one initialization, probe or output record in each occupied
row, with successive microsteps in consecutive rows. The contacts of a
row with other rows have a useful regularity. In each layer of
Batcher's bitonic sorting network \cite{Batcher}, a comparator's partner
row is obtained by XOR with a fixed mask. Consecutive rows have XOR
masks consisting of a suffix of ones. All transitions, memory checks
and comparisons therefore use only $\operatorname{poly}(w)$ types
of links per row. The comparisons, transition circuits and equality
gates within each row also have size $\operatorname{poly}(w)$.

Index a gate and each of its slots by row, phase (including comparator
layer), local operation and bit number. The bitonic recursion gives
the partner rows and comparator directions. Thus a row's size
parameters, index and incident literal bits suffice to generate all
its gates, pins, links and designated outputs in $\operatorname{poly}(w)$
time. The whole network costs $O(U\operatorname{poly}(w))$ to generate.
Its links are determined before any memory addresses are guessed.
All word-cost exponents here are independent of the program, $b$ and
$\rho$.

\subsection{Wiring the smaller clock}
\begin{proof}[Proof of Theorem~\ref{thm:gap}(1)]
The wiring has two tasks. It checks a public trace and sends each
private job in that trace to one processor. To supply the jobs in
fixed positions, augment the public computation with a stream in a
separate address space inaccessible to the simulated program. Write the stream in consecutive chunks of
$J=\lfloor n/8\rfloor$ bits. Each job record has a start bit, a
fixed-width length and the data bits. Before starting a job, open a
new chunk if the largest allowed record would not fit. Zero-pad the
unused part of each chunk. For large $n$ a maximum record uses less
than half a chunk, so each closed chunk, apart from the last one, is
at least half full. No job crosses a chunk boundary.

Reserve space for the worst case, allowing $O(w)$ record expansion
per charged job bit or job, a factor of two for padding, and rounding
to a whole chunk. The begin, append-bit and end instructions implement
the stream and reject malformed jobs. Checking the public cost cap
and record lengths, writing the stream, and reading every reserved bit
in address order on halt take $T_-\operatorname{poly}(w)$ ticks.
This control is fixed for all public descriptions. Use the trivalent
trace network at this enlarged cap, with the final stream reads as
outputs.

Wire each chunk's $J$ outputs to one $U_n^*$ whose remaining slots
specify a fixed program, $n$ if needed, and padding. The program
executes its jobs in order, accepting exactly when all accept. A
successful path selects one accepting private path for each job.
A chunk contains at most $n$ jobs of at most $n^{20}$ private steps
each. Even scanning the used tape at every simulated private step
keeps the joint computation within the processor's $n^{100}$ steps.

Pack the trivalent vertices into further processors. A fixed checking
program reads, for each assigned vertex, its truth table and at most
three incident bits. A padded list with its length specified costs a
constant number of bits per vertex apart from its header. Add trivalent
vertices as needed to connect literal pins and chunk bits. Wire the
two slots of each link, including when both belong to checks on a
single processor. Its program thus needs only the
individual checks.

The chunks and the packed vertices together use
\[
           O\bigl(1+T_-\operatorname{poly}(w)/n\bigr)
\]
processors. For fixed $b$, take $\rho$ small enough that this is less
than $R$ and pin the remaining processors to return one. Generating
the trace, packing it in order and listing its pins and pairs costs
$Rn\operatorname{poly}(w)$ ticks. On contraction, a valid trace has
one extension to the public checking bits. The chunk processors count
all independent choices of accepting private paths. Their product
gives precisely the number of completions of that public path.
\end{proof}

\subsection{Compressing the larger clock}
\begin{proof}[Proof of Theorem~\ref{thm:gap}(2)]
Set $U=T_+$. We put its verification trace on the cyclic butterfly
of Theorem~\ref{thm:closed}, using the fixed XOR links to generate the
wiring within the smaller public budget \cite[Section~\ext{G}{app:trace}]{oaG}.

\emph{Routing the rows.}
Fix $a=1/20$, and group consecutive rows into buckets of
$S=2^{\lfloor a\log n\rfloor}$ rows. The low row bits give the offset
in the bucket and the high bits give its lane. Put one bucket at
cursor zero on each lane. The two arcs to the next cursor position
either stay on the lane or flip its active coordinate. Add empty
parallel slots to reach the compressor's fixed degree. To route a
link with a prescribed inter-bucket XOR mask, traverse the cursor
cycle, flipping each coordinate
specified by the mask when its turn comes. At every cursor step
this induces a bijection of lanes. The coordinates already flipped
recover the source lane from a relay's lane.

Reserve slots on each arc by mask, exchange type, low source row
bits and bit number. A relay equates successive bits on an occupied
route and pins surplus slots to zero. Thus every satisfying trace
has a unique extension to the routed network. Its number of positions
$P$ and maximum arc width $D$ satisfy
\[
              P=O((U/S)w^{O(1)}),\qquad D=O(Sw^{O(1)}).
\]
The slot ranges give all capacities, arc identifiers, lane displacements
and bucket ranges in $P\operatorname{poly}(w)$ public work. They
require no scan of the $S$ low row indices of each bucket.
Description words enter only as literals of initialization rows. On
given arguments a bucket or relay factor counts locally guessed
assignments that pass the row predicates, wire equalities and padding
checks. Generating row descriptions and making these checks costs
$O(S\operatorname{poly}(w))$ per local random access path. At a relay
the source lane and type schedule identify occupied slots independently
of the description words. The same mask, type and row identifiers
identify the slots at their destinations.

\emph{Choosing the shared bits.}
Apply $t=\lceil z\log n\rceil$ blocks from Section~\ref{sec:compr}.
Choose $z>0$ rational and small enough that $C^t\le S^{1/4}$ for all
large $n$. The available $\log(U/S)+O(1)$ lane coordinates suffice.
The public machine generates the initial descriptors and reads the
guesses for a history in their canonical encoding. It checks admission
and constructs the recursive descriptors. Position and capacity
indices have $O(w)$ bits, so this costs $P\operatorname{poly}(w)$ ticks
per path. Guess the surviving bits once per arc, a total of at most
\[
              2^{-t}O(P(D+1))\le U n^{-z}\operatorname{poly}(w).
\]

\emph{Issuing the jobs.}
For each final position, issue its final arguments and the recursive
layout of its local contraction. Follow the recorded preimages to
generate slices, ties and internal field identifiers, using local
indices for each job. For example, write a new local index into an
array at the original identifier upon visiting it. Each occurrence
takes $\operatorname{poly}(w)$ public work. The layout gives each
initial bucket or relay by its identifier and size parameters. Supply
also the literal description words in the intersection of its bucket
range with the initialization segment. The public machine visits
actual literals and skips padding. The hidden field bits will be
guessed in private.

For each compressor scalar, guess a fixed-length exponent for each
position and supply it to that job as a claim. Sum these exponents in
public counters. Each path uses only polynomially many map entries
and polynomial monomial degrees in $C^t,D,w$ per position, and there
are at most $P$ positions. Canonical encodings of $O(w)$ bits
therefore suffice for every local exponent and its global total.
Each job has length at most
\[
                 (C^t)^2(D+S+1)\operatorname{poly}(w)<n^{1/4}
\]
once $\rho$ is small enough. Allowing for all steps, including issuing
each job, the public cost is
\begin{equation}\label{eq:dump}
                 (C^t P+R+U n^{-z})\operatorname{poly}(w).
\end{equation}
The first term pays for $O(C^t)$ layout records per final position
and the exponent claims. The second pays for the description words,
since each initial bucket moves intact to exactly one final position.
The third pays for the final arc bits supplied at their two endpoints.
The polynomial overhead covers addressing, guesses and admission checks,
including rejected paths.

\emph{Checking the private counts.}
Each private machine guesses the hidden fields, checks local map
patterns, and runs the path tests for its moved initial factors. It
accepts only if the map entries are allowed and their monomial
exponents sum to the supplied claims. There are at most $C^t$
occurrences and $(C^t)^2 O(D+1)$ field bits in one job. Slices and
ties can be checked bit by bit. For a map, let $m$ be the largest field length in its
motif. The selector scans in
\cite[proof of Theorem~\ext{G}{thm:conversion}]{oaG} test the entry
and determine its monomial exponents in $(1+m)^2\operatorname{poly}(w)$
steps.

For a fixed $q$, the bound $B=(C^t)^2(D+S+1)w^q$ covers both the
combined length of a job's expanded records and fields and the
largest field length in any of its motifs. A private RAM can store
the local records in arrays indexed within the job. Charge each occurrence
$B^2$ steps for scans and $O(S)$ for any original row group it holds,
with fixed polynomial factors in $w$. Since $S\le n^a$ and
$C^t\le S^{1/4}$, the resulting bound is
$C^t(B^2+S)w^{O(1)}\le n^{13a/4}w^{O(1)}<n^2$ for small $\rho$. Scanning lists
on tapes incurs at most quadratic simulation overhead, leaving room
for universal interpretation within $n^{20}$ private steps. A fixed
private program implements these tests. The public machine discards
nonadmitted histories before issuing jobs, and the checks can reject
malformed data within the caps.

Fix a history and all final arc bits. Write $\boldsymbol\alpha$ for
the list of compressor scalars and $N_j(e)$ for the number of accepting
private paths at position $j$ when its exponent claim is $e$. The
local contraction at $j$ is $\sum_e N_j(e)\boldsymbol\alpha^e$.
For publicly claimed exponents $(e_j)_j$ there are
$\prod_j N_j(e_j)$ completed successes, each with public weight
$\boldsymbol\alpha^{\sum_j e_j}$. Summing these contributions gives
the product of the local contractions. Summing over arc bits and
admitted histories now gives the original acceptance count by the
compressor identity.

It remains to fit the public cost into the smaller clock.
Since $C^t\le S^{1/4}$ and $U=T_+$, Equation~\eqref{eq:dump} is
\[
             O\bigl(U(n^{-3a/4}+n^{-z}+n^{-1-b})w^{O(1)}\bigr).
\]
Choose $b>0$ sufficiently small after $a,z$, for example
$2b<\min\{a/2,z\}/2$. The required saving is
$T_-/U=\Theta(n^{-2b})$. Since $w=\Theta(n^\rho)$, decreasing $\rho$
makes the displayed cost $o(T_-)$ and meets the wiring, job-length
and private-time bounds above. The finitely many exponents on $w$
in these estimates are fixed before $b,\rho$ are chosen.
\end{proof}
````

## File `preprints/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/batch.tex` (sha256 929b1e622ca1bc5d85d9566dfe3eb89ead1392cb66dbe0a6a7fe6c18b42c3469, 4754 bytes)

````latex
\section{Hardness of batches}\label{sec:batches}

The two parts of Theorem~\ref{thm:gap} give two ways to recover the
count specified by one description. Wiring the signed processors realizes the
success count of a public program. Substituting a hypothetical batch
network into that wiring lets an evaluator recover the count with
enough time left, after compression, for the program to add one.

\begin{proof}[Proof of Theorem~\ref{thm:batches}]
Fix the finite field $F$ and write $p=\operatorname{char}F$.
Choose the compressor scalars in $\mathbb F_p$. Take $b,\rho$ as in
Theorem~\ref{thm:gap}, decreasing $\rho$ below as needed, and take
$0<\delta<b/2$ and $0<\sigma<\rho$. Suppose that for some sufficiently
large $n$ and some $1\le k\le 2^{n^\sigma}$ a trivalent network
$\mathcal B$ of volume at most $kn^{1+\delta}$ realizes
$(U_n^*)^{\otimes k}$ over $F$. Put
\[
                    R=k\,2^{\lceil n^\rho\rceil}.
\]
This choice meets the clock hypotheses and partitions the processors
into $R/k$ whole batches. Use the wiring of Theorem~\ref{thm:gap}(1)
with the private machine fixed by Theorem~\ref{thm:gap}(2).
For a description $D$, let $Z(D)\in\mathbb F_p$ be the value of this
wiring with its pins set to $D$. It is the integer success count of the
stored program, reduced modulo $p$.

Reserve fields in $D$ for its public code, the size parameters, and
an indexed description of $\mathcal B$ with all its local entries in
$F$. Each tensor has bounded degree and $F$ is fixed, so the network
uses $O(kn^{1+\delta})$ words, even giving each wire endpoint and each
local entry its own word. All active fields, including the code chosen
below, fit in $\lfloor R/10\rfloor$ words for large $n$. The public
machine can read its entire description, including its program.

\smallskip
\noindent\emph{Evaluate the substituted network.}
Fix an evaluator $E$ whose input is a description $D$ with this network
and these size parameters. Generate the pins and links for $D$, and
replace each consecutive group of $k$ processors by a copy of
$\mathcal B$. This preserves the scalar in $F$ for every choice of the
public code in $D$. Guess each summed wire bit once and multiply the
selected tensor entries in $F$, enforcing the pins and links.

To turn a product $u\in F$ into an acceptance count, fix an
$\mathbb F_p$-linear map $\lambda:F\to\mathbb F_p$ with $\lambda(1)=1$.
Guess $\lceil\log p\rceil$ bits and accept when the resulting integer
is smaller than the representative of $\lambda(u)$ in $[0,p-1]$.
Summing over assignments applies $\lambda$ to the entire contraction.
Since $Z(D)$ lies in $\mathbb F_p$, the evaluator satisfies
\[
                    \#E(D)\equiv Z(D)\pmod p ,
\]
where $\#E(D)$ is its integer number of accepting paths and the
congruence identifies $\mathbb F_p$ with residues modulo $p$.

The evaluator only reads the stored instructions as literal data
when setting the pins. Generating the genuine wiring takes
$O(Rn\operatorname{poly}(w))$ ticks by Theorem~\ref{thm:gap}(1).
Each exterior slot has an $O(w)$-bit identifier for its batch and
corresponding leg. Traversing the $R/k$ copies of $\mathcal B$,
checking the assignments and multiplying their entries therefore takes
$O(Rn^{1+\delta}\operatorname{poly}(w))$ ticks in all. The exponent
on $w$ is fixed, so $\delta<b/2$ and a sufficiently small $\rho$ put
this procedure within $T_+$, without private jobs.

\smallskip
\noindent\emph{Choose the program whose pins are evaluated.}
Give the public program two branches. The first accepts once.
The second runs the compressed simulation of $E$ on its actual $D$
using Theorem~\ref{thm:gap}(2). All layout generators, field offsets
and description sizes can be chosen before installing this
constant-length program. To present $D$ to the evaluator, copy the
active words, including the stored instructions, and fill unused
words with zeros. This costs $O(R)$ ticks. The evaluator generates
pins from these words without any recursive call to the program.

On a successful public path of the simulation, evaluate the
compressor monomial in $\mathbb F_p$ from its public exponent tallies.
Use the same binary-guess test as above to accept with this
multiplicity modulo $p$. Every successful completion of the private
jobs receives the prescribed public weight. The simulation takes
$o(T_-)$ ticks, leaving room for the copy, the prime-field arithmetic
and the extra branch. Thus the program at cap $T_-$ has count
$1+\#E(D)$ modulo $p$. Its genuine wiring has value $Z(D)$, while
the substituted wiring used by $E$ has the very same value.
Figure~\ref{fig:clock} displays the resulting contradiction
\[
                Z(D)=1+\#E(D)=1+Z(D)\quad\text{in }\mathbb F_p .\qedhere
\]
\end{proof}

\input{clock-figure}
````
