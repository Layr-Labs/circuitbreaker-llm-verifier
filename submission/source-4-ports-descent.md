# source-4-ports-descent.md

Purpose: Ports-case input: definition of ports (Definition 11.1), tagged permutation (def:tag) and descent with tagged-permutation gates (Proposition 14.1, prop:oracle-descent) of the Euclidean-geometry companion.

Provenance: verbatim, unmodified LaTeX source files from the repository openai/math at commit 92b516ef8e2abf66c3db7aa31438d3010bc7956f. Each file below is reproduced byte-for-byte with its path and SHA-256. Copyright OpenAI; licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0), as stated in the repository LICENSE. No modifications were made. Cross-references of the form \ext{G}{...} and \ext{P}{...} point to the Euclidean-geometry companion (G) and the Hamiltonian-cycle companion (P); \ext{M}{...} or local \ref point within the same preprint.

## File `preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/port-graphs.tex` (sha256 e723c3f81c1b8feaae99ab86b5bbe0c81ae34c366426b559f6f9aa705916d394, 3053 bytes)

````latex
\section{Port graphs from cube exclusion}\label{sec:ports}

Network compression can bring many wires to a single vertex. To restore
bounded degree, Section~\ref{subsec:refresh} replaces all-pairs demands
among that vertex's ports by wires on a sparse graph. The metric estimate
this replacement requires is a Poincar\'e inequality, uniform over all
spectral placements of the ports. We show that the cube exclusion of
Section~\ref{sec:prices} gives graphs with precisely this property.

Let $G$ be a symmetric stochastic matrix on a finite vertex set $V$
and assign a point $x_i$ of a spectral space to each vertex $i$. The
mean squared length of a step of $G$ and the mean squared distance
between two independent uniform vertices are, respectively,
\[
 \mathcal E_G(x)=\frac1{|V|}\sum_{i,j\in V}G_{ij}d(x_i,x_j)^2,
 \qquad
 \mathcal V(x)=\frac1{|V|^2}\sum_{i,j\in V}d(x_i,x_j)^2.
\]

\begin{definition}\label{def:ports}
A field \emph{has ports} if it admits a family of regular, symmetric
multigraphs of unbounded order and bounded degree, and a constant
$\gamma$ such that
\[
 \mathcal V(x)\le\gamma\mathcal E_G(x)
\]
for every graph in the family and every assignment into a spectral space
over the field. Here $G$ denotes normalized adjacency. A diagonal arc
keeps the walk at its current vertex.
\end{definition}
This property depends only on the characteristic, since it concerns
only joint prices of binary wires (Lemma~\ref{lem:comparison}).
By Theorem~\ref{thm:geometry} one may test either finite spectral
points or complete $\operatorname{CAT}(0)$ spectral spaces. Testing
an assignment that is constant on each of two components and takes two
distinct values shows that every port graph is connected.

For use in Section~\ref{subsec:refresh}, we may take the graphs to be
loopless, of arbitrarily large power-of-two order and of one fixed
power-of-two degree. Given a graph of order $M$, duplicate enough
vertices to reach the next power of two. Keep the old edges between
the original representatives, join each duplicate to its representative,
and pad with holding arcs to a fixed power-of-two degree. To compare any
pair, follow the path through its two representatives. A uniform endpoint
chooses any particular representative with probability at most $2/M$.
The mean squared distance from a vertex to its representative is controlled
by a constant times the new edge energy, since each such pair is an edge
and the degree is bounded. The triangle inequality therefore gives a
uniform Poincar\'e bound after duplication. To remove loops, take two
copies of this graph. Replace each holding arc by a crossing to the
corresponding vertex in the other copy, and join every such pair of vertices
by as many additional parallel edges as the previous degree. The degree
doubles. The same comparison through representatives again gives a
uniform bound.

\begin{proposition}\label{lem:refresh-graph}\label{lem:ports}
If a finite field $F$ has a largest spectral flat dimension $k$, then
$F$ has ports.
\end{proposition}

\input{ports-appendix}
````

## File `preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/catalysts.tex` (sha256 30efc0d823d20ab04f6d39efd50dd75d2c7a7cea65cb10cf73798ffc94caadec, 5356 bytes)

````latex
\section{Borrowed wires and the cost of an error}\label{sec:catalysts}

We now use a maximal $k$-flat to route a permutation. Each payload must
reach its prescribed output. Alongside the payloads we supply pairs of
binary ports at opposite ends of the coordinate axes and require the
router to return an identity wire on every pair. These extra wires are
the \emph{catalysts}. Their placements have two roles. In the construction
of Section~\ref{sec:protocol}, keeping all $k$ directions at full price
constrains the local wire distances available to the router. In
Section~\ref{sec:width}, a term that saves sufficiently much on the
catalysts may be discarded, and the surviving terms leave little budget
for transporting payloads. We define the permutation tensor and make
precise how much error this argument permits.

\paragraph{Bit networks.}
A bit network has a binary index at each port. A wire equates two
indices and sums over their common bit. The entry at an assignment of
the open bits is the sum, over internal bits, of the product of the local
tensor entries. A trivalent network has at most three ports per local
tensor. Size counts tensors and wires with multiplicity, including a wire
for each open port. Equivalently, an open port can be a terminal wire end,
counting both ends when both are open. Joined ends cease to be open and may
be joined without subdividing the edge. A closed wire with no vertex
contributes the field element $2$.

Any fixed arity reduces to three at constant cost by expanding the local
table in elementary tensors and testing the selected entry. Bit copying
and Boolean gates have trivalent implementations, with the cost of
fan-out included. In particular, a deterministic verification computes
the indicator tensor of its relation over any field if each accepting
input has exactly one witness, including its padding bits. Unless
specified otherwise, we bound network size without a uniformity
requirement.

\begin{definition}[Tagged permutation]\label{def:tag}
For integers $h,w\ge1$, put $n=2^h$. The open data of
$\operatorname{Tag}(h,w)$ are an ordered list $(p_a)_{a=0}^{n-1}$ of
$w$-bit payloads and a list $((a_i,q_i))_{i=0}^{n-1}$ of records with
$h$-bit address and $w$-bit payload. The tensor entry is one exactly when
the addresses $a_i$ are a permutation of $0,\ldots,n-1$ and
$q_i=p_{a_i}$ for every $i$. All other entries are zero.
\end{definition}

\subsection{Approximation on an ordered Euclidean frame}

Let $e_1,\ldots,e_k$ be the coordinate vectors. A tensor $X$ has data ports
at the origin and $b_j$ pairs of catalyst ports, with one port per pair at
each of $-e_j$ and $+e_j$. Write $I_X$ for the product of identity wires
on these pairs and $h_X=2\sum_j b_j$ for its price. We say that $X$
\emph{approximates} a data tensor $f$ with \emph{gap} $D$ if
\begin{equation}\label{eq:catalyst-gap}
 H(X-f\otimes I_X)\le h_X-D
\end{equation}
for every isometric placement of this ordered frame induced by a spectral
$k$-flat over $F$, in any spectral space. The estimate consequently holds
at translated and rotated frames and, with both sides multiplied by the
dilation factor, on dilated frames. The latter statement follows by first
rescaling the entire spectral space. Thus $D$ measures the saving in
price of the error relative to the exact return of the borrowed wires.
If $X=f\otimes I_X$, every finite gap is admissible. All open catalyst
bits contribute to network size.

Exposed data ports in \eqref{eq:catalyst-gap} remain available for arbitrary
local contractions. For designated \emph{pins} we sometimes require the
estimate only after fixing all their bit values. Exposing $p$ such pins costs
at most $2kp$ in gap. In fact the full tensor is the sum of the $2^p$
conditional tensors tensored with their local pin indicators. The star
joining $0$ to the $2k$ catalyst sites bounds the summation scale by $2k$.
Fixing an exposed bit is a restriction and cannot increase the error price.

The following estimate accounts for the loss of gap when several
approximations are used in the same contraction.
\begin{lemma}[Substitution]\label{lem:substitution}
Suppose a contraction approximates $g$ with gap $D$ using $m$ exact data
tensors $f_i$, counted by occurrence. Replace occurrence $i$ by
$X_i$ of gap $D_i\ge0$ relative to $f_i$, keeping all new catalyst pairs
open. The resulting gap is at least
$\min(D,D_1,\ldots,D_m)-2km$. Pointwise estimates can be used on any pins
whose values stay fixed throughout the contraction.
\end{lemma}
\begin{proof}
Expand each replacement as $f_i\otimes I_{X_i}$ plus its error. In the term
with no replacement errors, subtract the target. The original error bound
applies with the prices of the new identity wires added. For a nonempty set of
replacement errors, carry out the old contraction at the origin, placing the
new catalyst ports in their prescribed frames. At every erroneous occurrence
save $D_i$ from its through price. Other new pairs cost only their through
prices. Move the old exterior catalyst bits from the origin to their
prescribed sites. This costs one per bit, in total exactly the budget for the
old through wires. Thus every term is below the combined through budget by at
least the indicated minimum. There are at most $2^m$ terms, and
\eqref{eq:price-ordinary-sum} with the star bound proves the result.
\end{proof}
````

## File `preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/exact.tex` (sha256 4c117e5c81545968d813a26e964b0c955afb80cb91ee15c51ea8f4e9e52ee7b4, 14576 bytes)

````latex
\section{Exact descent with tagged-permutation gates}\label{sec:exact}

In Theorem~\ref{thm:compressor}, each summand uses few wire bits. The
available slots may nevertheless occupy a large network, and the local
contractions still have to be evaluated. We realize the full sum in
one network by compressing a batch of copies together. Copies share
the cost of specifying the wiring, and short descriptions of the local
contractions permit simultaneous table lookup. The only gates of
unbounded arity are tagged-permutation tests of a single length.

Call a trivalent network \emph{normalized} if it has no self-loops and
each open bit is carried by a separate equality leaf adjacent to an
interior vertex. Inserting equality leaves and subdividing self-loops
changes the size by at most a constant factor.

\begin{proposition}[Descent with tagged-permutation gates]
\label{prop:oracle-descent}
Let the finite field have ports in the sense of Definition~\ref{def:ports}.
There is an $a\in(0,1)$ with the following property. Fix $J\ge 2$.
For every sufficiently large $h$, put $N=2^h$, let $N\le m\le N^J$,
and let $G$ be
a normalized trivalent network of size at most $m$ with $e$ open bits.
There is a positive integer $d$ with $\log_2 d=O((\log h)^2)$ and an
exact network for $G^{\otimes d}$ of size
\[
                      O\bigl(d(m/h^a+e\operatorname{polylog} h)\bigr)
\]
whose gates are trivalent except for calls to $\operatorname{Tag}(h,h)$.
The size charges every incident bit wire, including those at calls.
The bounds are uniform in $m$ and $G$.
\end{proposition}

\subsection{Length lifting}
The following version of the column-sorting construction of
Leighton~\cite{Leighton} records the total number of short sorts as
well as their depth.
\begin{lemma}[Lifting the length of a sort]\label{lem:sort-lift}
Let $b\ge 16$ be a power of two. A sort of length $l\ge b$ can
be carried out by layers of independent sorts on $b$ records,
interspersed with fixed permutations, insertions of sentinels, and
deletions of padding. For an absolute $C$, with
$u=1+\log(l)/\log b$, there are at most $C u^C$ layers, using altogether
at most $C(l/b)u^C$ sorts of length $b$. For stability it suffices to
carry the original position through the layers.
\end{lemma}

\begin{proof}
Pad to a power of two $L\in[l,2l)$. First suppose $L=kb'$,
with $b'$ and $k$ powers of two and $k^2\le b'/2$. Arrange $k$
columns of height $b'$. Sort each column. Deal its sorted entries
cyclically into the $k$ new columns and concatenate the contributions
within each new column. Each destination receives $b'/k$ entries from
each source. Sort the new columns and list them in row-major order.
For any cut in the total order, the counts of elements below the cut
in any two new columns differ by at most $k$, since the counts from
each source differ by at most one. In row-major order the binary
string indicating membership below the cut thus has a prefix of ones
and a suffix of zeros separated by a window of at most $k^2$ bits.

Sort aligned blocks of $b'$ consecutive positions, then blocks shifted
by $b'/2$, handling the end half-blocks by padding. A window inside
an aligned block is resolved in the first pass. A window crossing an
aligned boundary is contained in the shifted block centered on that
boundary. Sorting the aligned blocks leaves the already ordered prefix
and suffix outside the window intact, so the second pass resolves the
cut. This holds for every cut. The four passes consequently sort the
list. Each pass uses at most $2L/b'$ calls, a bound allowing for the
two end blocks.

Starting from $b_0=b$, set $b_{i+1}=2^{\lfloor(5/4)\log b_i\rfloor}$.
For $b_i\ge16$ these powers increase, and their logarithms grow at
least geometrically (with ratio at least $8/7$, for example).
Whenever $b_i<L\le b_{i+1}$ we may take $b'=b_i$ in the preceding
construction. At each recursion take the largest $b_i$ strictly below the current
length as the child length, and pad only the end half-blocks.
There are $O(1+\log u)$ levels. The number of sequential passes
increases by a factor at most four per level and their combined padded
record volume by a factor at most eight. At the bottom each full call
uses $b$ record slots. These bounds give the stated constants. Appending
the original position once orders all genuine records distinctly. A
flag distinguishes sentinels and permits their deletion, including
in intermediate calls.
\end{proof}

Apply Lemma~\ref{lem:sort-lift} with base length $b=N=2^h$.
A stable sort of $N$ records of $O(h)$ bits costs $O(Nh)$ using
$\operatorname{Tag}(h,h)$ gates and charging their incident wires
(Section~\ref{sec:width}). If a payload exceeds $h$ bits, split it into a bounded number of
fields and use the same tags for all fields. For $l<N$ pad to
$N$. For $N\le l\le N^{O(1)}$ the ratio $\log l/\log N$ is bounded,
so a stable sort costs $O((l+N)h)$ throughout this range. This bound
also gives simultaneous lookup when $l$ counts the query and
dictionary records together. Sort by key, placing the unique
dictionary record first in each group. Scan the group to answer its
queries, then return the answers in their original order by a second
sort. Each valid input and output has a unique witness.

\subsection{Realizing the compressed expansion}

\begin{proof}[Proof of Proposition~\ref{prop:oracle-descent}]
A compressed bit has two uses. At its vertex it is part of the
argument to a local factor. On its arc it must agree with the bit
at the other endpoint. Vertex lookup requires short keys, since the
table size grows exponentially in the key length. Arc comparison
uses addresses of $\Theta(h)$ bits, so each comparison should cover
a long string. We stack the copies of $G$ to obtain both orderings
within the wire budget.

\paragraph{Stacking the copies.}
Let $d_0\ge4$ be the degree in Theorem~\ref{thm:compressor}. Give each
internal edge of $G$ an arc in both directions, with the wire on just
one arc. Copy this loop-free topology with all widths zero, no
exterior indices, and scalar factor one at each duplicate vertex. Each
vertex and its duplicate have the same in- and out-degree, so we can give
both degree $d_0$ by adding zero-width arcs in both directions between
them. Keep the exterior bits as free indices of their original vertices.

Take $s=\lceil 2a\log h\rceil$ compressor blocks, consuming $b_0 s$
lane coordinates. We choose the constant $a>0$ below. Set
\[
 L=2^{b_0s},\qquad B=\lceil h^{1/2}\rceil,\qquad
 R=2^{\lceil4\log h\rceil},\qquad d=B L R .
\]
Since $b_0$ is fixed, $d=h^{O(1)}$. Use $LR$ lanes with zero initial
displacements and reserve the $\log_2 R$ replication coordinates
throughout. Each lane starts with a tensor product of $B$ copies of
$G$, with $B$ bits per nonempty arc. Put $P=mLR$. There are $O(P)$
initial positions, the maximum width is $B$, and the square root of
the energy is $O(PB)$. Hence Theorem~\ref{thm:compressor} bounds the
total internal wire width in each term of the final expansion by
$O(dm/h^{2a})$.

One binary choice per shrinking substep specifies the \emph{layout
pattern}. Its $O(s)$ bits determine every unweighted topology and
placement in the sequence. Each substep translates by previous arc
displacements or moves locally on the remaining lanes, so the
replication coordinates still have zero displacement. The final graph
therefore consists of $R$ copies of the same set of positions, which
we call \emph{hosts}. Widths and tensors can vary across copies. For
each exterior bit position of $G$ and each lane in $[L]$, the layout
pattern fixes a single host carrying one exterior port of width $B$
per replica. At most $2^{O(s)}$ such ports reach one host, since each
substep merges a bounded number of positions.

\paragraph{Encoding the local contractions.}
For each host and replica we record two kinds of data.
\begin{itemize}
\item The \emph{operands} are the bits in its incident slots and exterior
ports. Their total length is at most $2^{O(s)}B$ by
Theorem~\ref{thm:compressor}.
\item The \emph{program key} describes the factor to evaluate on the
operands and gives the length of each field. Unfold the contraction
records of Lemma~\ref{lem:descriptors} using local names for the
constituent objects. The key lists field offsets, incidence ordinals,
widths, ties, motif templates and term indices. Each leaf carries one
label for the original trivalent factor over the fixed finite field,
which determines its $B$-fold product. Lengths and term indices use
$O(\log h)$ bits apiece, giving $2^{O(s)}\operatorname{polylog} h$
bits for the key.
\end{itemize}

Boolean circuits construct the keys from guesses for the motif terms.
To count each history exactly once, select one layout pattern, check
all its guesses, and set the guesses for the other patterns to zero.
Use a circuit template for each pattern with the graph sequence, greedy
colors, offsets and slot lists hardwired. The only global calculations
are the sums of energies that verify the layout choices. After removing
the common mass factor, all terms have a fixed denominator and
$O(\log h)$-bit numerators. Balanced addition costs
$O(P\operatorname{polylog} h+h)$ per sum, as the word length grows by
one bit per level. Apply the prescribed tie rule.

The width calculations, term checks and slice intersections at one
position use a bounded number of operations on quantities of
polynomial size in $h$. By Theorem~\ref{thm:conversion}, their cost is
$\operatorname{polylog} h$ bits and gates. Fixed wires supply the
local data from preceding steps. Gathering the $2^{O(s)}$ records for
a final kernel, checking for rejection, and copying the selected
outputs over all patterns costs $P\,2^{O(s)}\operatorname{polylog} h$.
A long name, such as an exterior port identifier, is read once per
host slot and shared over all replicas. For fixed $J$ the names use
$O(h)$ bits. Selecting them from the hardwired lists costs an additional
$(P/R)\,2^{O(s)}O(h)$.

Fix $a<0.02$ small enough that all preceding
$2^{O(s)}\operatorname{polylog} h$ bounds are $O(h^{.1})$.
A fixed-format array of program keys takes $O(Rh^{.1})$ bits per host,
including padding for the largest topology. Use base order within each
pattern and pad to $O(P/R)$ hosts, with blank keys encoding unit
factors. Each key gives the operand lengths in local slot order,
including the exterior ports.

\paragraph{Matching the wires.}
Use rows of $h$ bits. For each incident slot at a host, concatenate its
operand bits in replica order to form a stream. An internal stream
must equal the stream at the other end of its arc. An exterior stream
of $BR$ bits must equal the corresponding input bits, which are ordered
by their fixed names for every layout pattern. For each host reserve
control rows for the program keys, stream identifiers, flags and
padding. These occupy $O(R h^{.1}+h^{1.1})$ bits. Reserve whole rows
for each stream, padding its final row after combining its replicas.

The total allocated bit count is
\[
 O\big(P h^{.1}+(P/R) h^{1.1}+d(m/h^{2a}+e)\big)
   =O(S_*),\qquad S_*=d(m/h^{2a}+e).
\]
Each allocation needs at most $O(Rh^{.6}+h^{1.1})$ bits even counting operand bits.

Pack the host allocations in order into bins of $h^8$ rows, starting
a new bin when the next host does not fit. Each host uses at most half a
bin, so a fixed pool of $O(S_*/h+h^8)$ rows suffices. Computing the
allocation lengths costs $O(P h^{.1}\operatorname{polylog} h)$ by
summing the stream sizes given in the keys. Each such local size is
polynomial in $h$.

Scanning the hosts to assign their bins costs $O(h)$ per host for the
bin index and occupancy. Sort the control rows into their prescribed
positions, mark each host's start, and assign a blank control flag to
the remaining rows. An absolute row address uses $O(h)$ bits and can
be updated in linear work by concatenating the bin and offset fields.
The scatter costs $O(S_*+Nh)=O(S_*)$, since $m\ge N$, $R\ge h^4$
and $S_*\ge BLR\,m/h^{2a}$. Sum over guesses for
the stream rows, requiring zeros in all padding and outside the
streams. Parse each allocation deterministically from its controls.
A stream row receives its matching name, side and ordinal, copying
the common prefix from its stream header. One sort and scan verifies
the equality of every pair of internal streams and matches the
exterior streams with fixed input rows. The latter can be rounded to
whole rows per exterior stream within the same $O(S_*/h)$ row budget.

\paragraph{Evaluating the vertex factors.}
For each host and replica, join its program key and operand bits in
operand order into one self-delimiting record. Reserve a length field
in the key and fix the encoding of empty padding. Each record has
$O(h^{.6})$ bits and fits into a row of $\lfloor h/2\rfloor$ bits for
large $h$. Within each bin the sum of record lengths is at most a
constant times the bin capacity. Pack records in order, beginning a
new row when the next record does not fit and padding unused bits
uniquely. A fixed array of $O(h^8)$ rows per bin suffices.

A bit RAM with $O(\log h)$-bit addresses performs these local operations
in at most the bin capacity times $\operatorname{polylog} h$ steps.
It scans the controls, checks padding, and maintains a current offset
for each stream to copy the fields into replica order. Copying the
long headers bitwise costs $O(h)$ transfers per row. As in
Lemma~\ref{lem:tag-amplification}, bitonic sorting of time-stamped
memory records together with local instruction checks verifies the
deterministic trace by a trivalent network. The overhead is
$\operatorname{polylog} h$ since the bin size is polynomial in $h$.

Each packed row specifies the product of the vertex factors in its
records, with value one for an empty row. The fixed finite field and
the local contractions determine a table of at most $\sqrt N$ entries
with constant-sized outputs. Hardwire this table and perform
simultaneous lookup with one scalar factor per request. The cost
is $O(S_*)$, including the table, since all lists have length
polynomial in $N$ for fixed $J$.

Fix the selector bits and exterior indices. The surviving stream
assignments are in bijection with assignments of the final wire bits.
Every deterministic check has a unique valid completion or is used
as its exact relation tensor. Summing the products of the returned
scalars over these assignments and over the selectors gives
$G^{\otimes d}$. The total size is $O(S_*\operatorname{polylog} h)$.
For fixed $a>0$, the factor $h^{-2a}\operatorname{polylog} h$ in the
interior cost is $O(h^{-a})$, as claimed.
\end{proof}
````

## File `preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/descent.tex` (sha256 26867c00ed067eaa95326e15111707e203985ac9a20db4890fa0182fbb3b49ed, 12246 bytes)

````latex
\section{From tagged permutations to amortized simulation}
\label{sec:descent}

Fix a finite field $F$ with largest spectral flat dimension $k$. A
\emph{tick} is a trivalent bit network and its \emph{pins} are its open
data bits. For a tick of size at most $V$, we can reduce the size per
copy to $V/(\log_2 V)^A$ for any fixed $A$, provided the tick has
sufficiently few pins. Each copy retains its own pins. The approximation
must work for every joint choice of their values.

\begin{theorem}[Amortized simulation]
\label{thm:collapse}
For every sufficiently large fixed integer $A$ there is a constant
integer $A'>A$ with the following property. Let $V=2^w$. For all
sufficiently large integers $w$, let a tick have size at most $V$ and
at most $V/w^{A'}$ pins. For some positive integer $q\le V^{o(1)}$,
there is a trivalent network of size at most $qV/w^A$ approximating
the product of $q$ copies of the tick, with gap at least $V^{1-o(1)}$
pointwise in their separate pins. Both asymptotic envelopes are
uniform in the tick.
\end{theorem}

Two costs determine whether the saving can be iterated.
Proposition~\ref{prop:oracle-descent} reduces the size per tick by a
power of the address length, using exact tagged-permutation gates.
Theorem~\ref{thm:cheaptag} replaces those gates at a smaller overhead,
but each replacement exposes new catalyst bits. At the next descent
step every exposed bit counts toward the compiler's boundary cost. We
control that cost by placing copies on a grid and passing each
catalyst wire successively through the cells of a coordinate line.
Only the two ends of the line remain exposed. The price estimate below
quantifies how much of the original gap this operation preserves.

\subsection{Pricing error on a grid}

Consider the grid $\{3,6,\ldots,3g\}^k$. For direction $j$, place
two \emph{foci} at $\pm Re_j$, with $R\ge8g$. There are $E$ external
pairs of bits, each assigned a direction and having one end at each
focus of that direction. In a fixed wiring, choose a grid line in the
assigned direction for each pair. Its \emph{rail} runs from the
negative focus to the first cell on the line, visits its cells in order
and ends at the positive focus.

At each cell the exact wiring uses one factor $f\otimes I_X$. Attach
each of its catalyst pairs to a distinct rail passage in the prescribed
direction. The minus and plus catalyst ports form the incoming and
outgoing ends of that passage. All other passages and the data ports
may participate in an arbitrary local contraction. The rails supply all
intercell connections, and their endpoints at the foci are the only
outputs. The approximate wiring replaces the factor at every cell by
$X$ with gap at least $D>0$. Its data are exposed except for pointwise
pins, whose values must be fixed. We allow both constructions to be
summed over the same collection of at most $2^\ell$ choices of wiring,
local factors and settings.

\begin{lemma}[Lens estimate]\label{lem:lens}
The difference of the two sums has price at most
\[
  2RE-D+O_k(Eg^2/R)+2kR(\ell+g^k).
\]
More precisely, putting $L=g^k$ and taking $c$ to be the binary diagonal
price on the set of all $2k$ foci, it has price at most
\begin{equation}\label{eq:lens-binomial}
  2RE+C_k Eg^2/R+c\ell+
       c\log_2\big((1+2^{-D/c})^L-1\big)
\end{equation}
for a constant $C_k$ depending only on $k$.
\end{lemma}

\begin{proof}
Expand the difference for one wiring by multilinearity. Each term has
a nonempty set of cells at which it uses $X-f\otimes I_X$. At cell $x$,
place the incoming and outgoing ends of a direction-$j$ passage at
$x-e_j$ and $x+e_j$, and the data operations at $x$. Allow two units of
price per passage. This pays for the through identity on a catalyst pair
or, on another passage, for moving both ends to $x$. A cell error saves $D$ from the total allowance at that
cell by \eqref{eq:catalyst-gap} in the translated frame. An interior link
along a rail has length $3-2=1$. Each of its two end links has a longitudinal
component $a\ge R/2$ and perpendicular displacement $u$ with
$\|u\|^2\le 9(k-1)g^2$. Its excess length is
\[
   \sqrt{a^2+\|u\|^2}-a
      =\frac{\|u\|^2}{\sqrt{a^2+\|u\|^2}+a}
      \le \frac{\|u\|^2}{2a}.
\]
The longitudinal parts telescope, including the passage allowances, to $2R$
per rail (Figure~\ref{fig:spectral-lens}). A summand with $i$ erroneous
cells therefore has price at most $2RE+C_kEg^2/R-iD$.

There are at most $2^\ell\binom{L}{i}$ terms of this kind.
Equation~\eqref{eq:price-ordinary-sum} gives \eqref{eq:lens-binomial} by
summing these spectral values. Simply bounding the number of terms by
$2^{\ell+L}$ and using $i\ge1$, with $c\le2kR$, gives the first assertion.
The same output frame is used for every wiring, even when each selector sends
the external pairs to different grid lines.
\end{proof}

\begin{figure}[tbp]
\centering
\begin{tikzpicture}[scale=.9,line cap=round,line join=round,font=\small]
  \definecolor{lensfirst}{RGB}{27,91,130}
  \definecolor{lenssecond}{RGB}{165,72,32}
  \draw[gray!38,dashed] (-3.55,0)--(3.55,0);
  \draw[gray!38,dashed] (0,-3.55)--(0,3.55);
  \foreach \v in {.44,.88,1.32}{
     \draw[gray!40] (.44,\v)--(1.32,\v);
     \draw[gray!40] (\v,.44)--(\v,1.32);
  }
  \draw[lensfirst!55,densely dotted] (1.32,.88)--(1.32,0)
       node[midway,right,font=\scriptsize,text=black] {$\|u\|$};
  \node[below,font=\scriptsize] at (2.43,0) {$a$};
  \draw[lensfirst,thick] (-3.55,0)--(.44,.88)--(1.32,.88)--(3.55,0);
  \draw[lenssecond,thick,dashed] (0,-3.55)--(.88,.44)--(.88,1.32)--(0,3.55);
  \foreach \x in {.44,.88,1.32}{
    \foreach \y in {.44,.88,1.32}{
      \fill[black] (\x,\y) circle (1.45pt);
    }
  }
  \draw[black,fill=white] (.88,.88) circle (2.5pt);
  \fill[lensfirst] (-3.55,0) circle (2pt) node[left] {$-Re_1$};
  \fill[lensfirst] (3.55,0) circle (2pt) node[right] {$Re_1$};
  \fill[lenssecond] (0,-3.55) circle (2pt) node[right] {$-Re_2$};
  \fill[lenssecond] (0,3.55) circle (2pt) node[right] {$Re_2$};
  \begin{scope}[shift={(7.65,.3)}]
    \draw[black!45,rounded corners] (-2.78,-2.12) rectangle (2.78,2.02);
    \draw[lensfirst,thick] (-1.18,0)--(1.18,0);
    \draw[lenssecond,thick,dashed] (0,-1.18)--(0,1.18);
    \fill[lensfirst] (-1.18,0) circle (2pt) node[left] {$x-e_1$};
    \fill[lensfirst] (1.18,0) circle (2pt) node[right] {$x+e_1$};
    \fill[lenssecond] (0,1.18) circle (2pt) node[above] {$x+e_2$};
    \fill[lenssecond] (0,-1.18) circle (2pt) node[below] {$x-e_2$};
    \draw[fill=white] (0,0) circle (2.5pt) node[above right] {$x$};
    \node at (0,-2.56) {$H(X-f\otimes I_X)\le 2(b_1+b_2)-D$};
  \end{scope}
\end{tikzpicture}
\caption{Two rails on a planar grid. At the circled cell each rail uses
the ordered pair of sites shown at right. Its projection from focus to focus
has length $2R$. Only the sloping end links add excess length. The marked
link has length $\sqrt{a^2+\|u\|^2}$ and contributes at most
$\|u\|^2/(2a)$ beyond its projection.}
\label{fig:spectral-lens}
\end{figure}

Splicing a line of $g$ copies reduces its number of external catalyst
pairs by a factor $g$. To transfer this construction back to unit frames,
choose the foci far enough away that the total excess rail length is
small compared with the gap.

\begin{lemma}[Grid reuse]\label{lem:reuse}
Suppose a scalar network at fixed pins has gap at least $D=V^{1-o(1)}$ and
uses $B\le V^{1+o(1)}$ catalyst pairs. Put $g=V^{o(1)}$, a positive
integer. Take $g^k$ copies with separate pins and splice consecutive
catalyst ports on each line in their common direction. The resulting
network approximates the product pointwise with gap $V^{1-o(1)}$ and has
$g^{k-1}B$ external catalyst pairs.
\end{lemma}
\begin{proof}
In each direction there are $g^{k-1}$ grid lines. After fixing the pins
the target is the product of the scalar values times the identity on the
$E=g^{k-1}B$ remaining pairs. Take $D\le V$ by decreasing the claimed
gap if necessary. With $\ell=0$, choose $R=V^{o(1)}$, $R\ge8g$, so that
$Eg^2/R=o(D)$. This is possible since $Eg^2/D\le V^{o(1)}$, and such
an $R$ still gives $Rg^k=o(D)$. For any prescribed unit output frame with
placement $i:\mathbb R^k\to\mathcal X$, use the spectral space with prices
and distances multiplied by $R$ and the isometry $u\mapsto i(u/R)$ into
that rescaled space. The lens foci are now exactly $i(\pm e_j)$.
Lemma~\ref{lem:lens} gives an error price at most $2RE-D/2$ there.
Dividing by $R$ returns to the prescribed frame with gap at least
$D/(2R)=V^{1-o(1)}$. Bounds uniform in the original networks can use a
common choice of $R$.
\end{proof}

\subsection{Iteration of the descent step}

\begin{proof}[Proof of Theorem~\ref{thm:collapse}]
Take $a\in(0,1)$ from Proposition~\ref{prop:oracle-descent}. Apply
Theorem~\ref{thm:cheaptag} with $r=a/4$, so its network for
$\operatorname{Tag}(h,h)$ has size $O(2^h h^{1+r})$ and exposed gap
at least $2^{h-C\sqrt h}$ for a fixed $C$. Choose
\[
 b=a/2,\qquad L=\lceil A/b\rceil,\qquad
 A'=\lceil bL+4\rceil,\qquad
 h=w-\lceil A'\log_2 w\rceil,\qquad N=2^h .
\]
Thus $h\sim w$ and $V/(2w^{A'})\le N\le V/w^{A'}$.

After $i$ steps we shall have a network $G_i$ representing $q_i$ ticks
pointwise with gap $V^{1-o(1)}$ or better. Its size per tick is at most
$V/w^{bi}$, and its total number of open bits per tick, including the
two ends of every catalyst pair, is at most $2V/w^{A'}$.
We also require $q_i\le V^{o(1)}$. The tick itself satisfies these
conditions at $i=0$ with $q_0=1$ and zero error.

Suppose $i<L$. First compile the product using exact tagged gates.
Normalize $G_i$, write $e$ for its open bit count, and
let $m$ be the larger of its normalized size and $N$. Then
$m\le N^2$ for large $w$, since $q_i V=V^{1+o(1)}$ and
$N=V^{1-o(1)}$. Proposition~\ref{prop:oracle-descent} gives an exact
network for $G_i^{\otimes d}$ with
$d=2^{O((\log h)^2)}$. Its size is $V^{1+o(1)}$. The number of tag
calls is $V^{o(1)}$, since each has $3Nh$ bit incidences and each
wire contributes at most two incidences to this count. Replace every
call by the approximation above, retaining all of its catalyst ports.

First apply Lemma~\ref{lem:substitution} to $d$ copies of $G_i$ in
the product of $dq_i$ ticks, with the original pins fixed.
The resulting error bound depends only on the tensor, hence applies
to the exact oracle realization. Apply the lemma a second time to its
tag calls, with their data exposed so that the internal indices may be
contracted. The two applications each lose at most $V^{o(1)}$ in
absolute gap to summation over error terms. The tag gaps
$N2^{-C\sqrt h}$ and the inherited gap are at least $V^{1-o(1)}$.
Thus the result still has gap at least $V^{1-o(1)}$ pointwise in all
$dq_i$ copies' pins.

The compiler charges every bit incident to a tag call. Replacing the
calls therefore increases size by a factor of at most $O(h^r)$.
The compiler's interior cost and boundary cost give, respectively, the
two terms in the following bound on size per tick.
\[
 O\left(\frac{V}{w^{bi+a-r}}+
         \frac{V\operatorname{polylog} w}{w^{A'-r}}\right)
              \le \frac{V}{w^{b(i+1)}}
\]
for sufficiently large $w$. Indeed normalization costs a constant
factor, the floor $m\ge N$ contributes at most the second term, and
$e/q_i\le 2V/w^{A'}$. The two exponents have slack because
$a-r>b$ and $A'-r>bL$.

The new catalyst ports can outnumber the original pins. Apply
Lemma~\ref{lem:reuse} to a grid of side $g=\lceil w^{A'}\rceil$.
Replication by $g^k$ and splicing along the lines in each catalyst
direction preserves the pointwise gap $V^{1-o(1)}$. Indeed the number
of pairs before reuse is at most the total network size
$V^{1+o(1)}$, and $g=V^{o(1)}$. Each line has $g$ copies and keeps
one pair of ends in place of $g$ such pairs. Hence the number of open
catalyst bits per tick falls by a factor $g$, and is now at most
$V/g$. The number of pins per tick is still at most $V/w^{A'}$.
Splicing does not increase the size per tick. This proves the inductive
bounds with $q_{i+1}=g^k d q_i\le V^{o(1)}$.

After the fixed number $L$ of steps, $bL\ge A$ gives the asserted size.
Normalization, the compiler, the tag estimates, and grid reuse allow
uniform bounds at each step. Taking their composition a fixed number
of times gives the stated envelopes.
\end{proof}
````
