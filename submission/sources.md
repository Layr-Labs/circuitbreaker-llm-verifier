# Verbatim source excerpts (supplied evidence)

All excerpts are copied verbatim from the LaTeX sources of the OpenAI Math Release preprints at the immutable
repository revision `3344da59991ed94f9ba711217b29c1d760badfa6` of github.com/openai/math (directory `preprints/`,
files under each paper's `build/`). The same text appears in the November 24, 2026 PDF editions; the PDF numbering is
given in each heading. Cross-reference macros such as `\ext{G}{...}` are left as in the source. Only the quoted
statements are used as premises; see proof.md for exactly which ones and how their hypotheses are met.

Abbreviations used in proof.md:
- [MM] OpenAI, *The matrix multiplication exponent is nine fourths*, November 24, 2026 edition.
- [G]  OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*, November 24, 2026 edition.
- [HC] OpenAI, *Circuit lower bounds for Hamiltonian cycle and the permanent*, November 24, 2026 edition.

## E1. [MM] Section 2.1 (network conventions) and Theorem 2.2 (PDF numbering), file obstruction.tex

```latex
\subsection{Two estimates for networks on bits}
A \emph{bit tensor} of arity \(u\) is a function \(\{0,1\}^u\to k\).
In a tensor network each vertex carries such a table. A wire pairs two
argument positions, and each unpaired position is a named exterior bit.
For a fixed setting of the exterior bits, multiply the vertex entries
and sum over all settings of the internal wires. This gives the tensor
represented by the network. A network is \emph{trivalent} if each
vertex has arity at most three. Its \emph{size} counts the vertices and
exterior bits. Its \emph{volume} counts the vertices and all wires,
including the exterior wires. These counts agree up to an absolute
factor by trivalency. For networks of unrestricted arity we count
vertices plus their total arity.

The first estimate starts with an arbitrary trivalent network. Its
conclusion gives a network for a tensor power, with separate exterior
bits for each copy. On these bits it must compute the product of the
original answers.

\begin{theorem}[Compression of tensor powers]\label{thm:shaving}
Suppose \(\omega_k<9/4\). For every \(\eta>0\) there is a \(\gamma>0\)
such that the following holds for all sufficiently large \(n\).
Write \(h=\lceil\log_2 n\rceil\). If a trivalent \(k\)-network of size
...
For \(w\ge1\), let \(D_w\) be the zero-one tensor for a list of \(2^w\)
words of \(2w\) bits each. Its value is one exactly when the words
are pairwise distinct. It has \(n_w=2w\,2^w\) exterior bits. The tensor
\(D_w^{\otimes t}\) tests distinctness separately within each of \(t\)
independently specified lists. The network may connect vertices across
lists. Let \(\operatorname{vol}_k\) denote minimum trivalent volume over \(k\).

\begin{theorem}[Volume of list distinctness]\label{thm:many}
There is a constant \(\sigma>0\), depending only on \(k\), such that for
all sufficiently large \(w\) and every integer \(1\le t\le 2^w\),
\begin{equation}\label{eq:many}
                  \operatorname{vol}_k(D_w^{\otimes t})
                          >t n_w w^\sigma .
\end{equation}
\end{theorem}

Section~\ref{sec:list} proves Theorem~\ref{thm:many}. Its uniformity
in \(t\) is essential because the replication factor in
Theorem~\ref{thm:shaving} is chosen by the compression.
```

## E2. [MM] Proposition 2.3, first paragraph of proof (Boolean circuit to network), file obstruction.tex

```latex
\begin{proposition}\label{prop:finitefield}
Over every finite field \(k\), \(\omega_k\ge 9/4\).
\end{proposition}
\begin{proof}
A sorting network on \(2^w\) records uses \(O(2^w w^2)\) comparisons
\citep{batcher}. Comparing and conditionally exchanging two \(2w\)-bit
words takes \(O(w)\) Boolean gates. After sorting, the conjunction of
the inequalities between adjacent words computes \(D_w\). To realize
this circuit as a tensor network, use the zero-one table of each gate,
copy bits at fan-outs with equality tables, and pin the output to one.
For each accepted input there is exactly one consistent assignment of
the internal wires. This gives a trivalent network over \(k\) of size
\(m_0=O(n_w w^2)\).

```

## E3. [MM] Section 4, Sections 4.1 and 4.2 in full (Lemma 4.1 and the no-ports case of Theorem 2.2), file list.tex

```latex
\section{The cost of testing many lists}\label{sec:list}

Two distinctness tests suffice to check that records have reached their
specified destinations. This gives a common starting point for the two
cases of Theorem~\ref{thm:many}. In a field without ports, the possible
destinations force many wires to have large total length in a suitable
spectral space. In a finite field with ports, cheap distinctness tests
would make it possible to compress a family of tensors with a known
lower bound.

\subsection{Checking a tagged permutation}

Write \(h=w-1\), \(N=2^h\), and index records by the \(h\)-bit words.
The tagged-permutation tensor \(\operatorname{Tag}(h,h)\) of
\cite[Definition~\ext{G}{def:tag}]{oaG} takes
\(N\) records \((j_i,x_i)\) and an ordered list of \(N\) payloads
\(y_j\), with \(h\) bits per tag or payload. Its value is one when
\(i\mapsto j_i\) is a permutation and \(x_i=y_{j_i}\) for every \(i\).
Its other entries are zero.

The first \(D_w\) test checks the tags. Encode each \(j_i\) as
\((0,j_i,0^{h+1})\) and fill the remaining \(N\) positions with the
distinct words \((1,j,0^{h+1})\). All \(2N\) words have length \(2w\),
and the test passes precisely when the tags form a permutation \(\pi\).

The second \(D_w\) test checks the payloads. Its first \(N\) words are
\((j_i,0,x_i,0)\). At the position for \(j\) in the second half, sum
over two choices, the reserve word \((j,1,0^h,0)\) with weight \(1\)
and the comparison word \((j,0,y_j,0)\) with weight \(-1\).
For tags forming \(\pi\), the only possible collision at address \(j\)
is between the comparison word and the word from \(i=\pi^{-1}(j)\).
Thus the signed sum factors as
\[
     \prod_j \bigl(1-\mathbf 1_{\{x_{\pi^{-1}(j)}\ne y_j\}}\bigr)
       =\prod_j\mathbf 1_{\{x_{\pi^{-1}(j)}=y_j\}} .
\]
This identity holds in every characteristic. A summed selector bit for
each address controls its word and its weight. Copying the tags,
selecting the words, and pinning the constants cost \(O(Nh)\) trivalent
volume. Consequently, if \(D_w^{\otimes t}\) has a realization of
volume \(V\), two uses of that realization give a network for
\(\operatorname{Tag}(h,h)^{\otimes t}\) of volume at most
\(2V+O(tNh)\), including when the realization shares work among lists.

\subsection{Fields without ports}

A class of Hadamard spaces has \emph{ports} if it admits regular
graphs of unbounded order and common bounded degree with the following
property. For every placement of their vertices into any space of the
class, the mean squared distance of two independent uniform vertices
is at most a fixed constant times the mean squared edge length.
A field has ports when its Hadamard spectral spaces have this property
\cite[Definition~\ext{G}{def:ports}]{oaG}.

\begin{lemma}[Uniform destinations]\label{lem:uniform-demand}
Let the field have no ports. Consider a fixed trivalent topology with
\(r\) input bits and \(r\) output bits. Suppose that for every permutation
in the support of a distribution, some choice of vertex tables realizes
the \(r\) independent wires joining each input to its assigned output.
If each input has a uniform destination on a set of \(q\ge2\) outputs,
the topology has size \(\Omega(r\sqrt{\log q})\). The destination sets
may depend on the input.
\end{lemma}

\begin{proof}
Give each exterior bit its own equality leaf. Connect the resulting
components in a path by adding edges to the graph used to measure
distances. This increases the maximum degree by at most two and gives
\(m\) edges, with \(m\) at most a constant times the network size.
Let \(\alpha\) be the law of a uniform oriented edge, and let \(\mu\)
be the joint law of a uniform input and its random destination.
For any placement in a spectral space with distance \(d\),
\[
                    r\,\mathbb E_\mu d\ \le\ m\,\mathbb E_\alpha d .
\]
Indeed, for each permutation the network tensors locally contract
the product of its internal bit wires to the prescribed exterior
wires. Monotonicity and additivity of prices bound the sum of the
destination distances by the sum of the internal edge lengths.
Average over the permutations and include the extra edges on the right.

We need a placement where many destinations are far away at once.
The class of Hadamard spectral spaces is closed under isometry,
rescaling, closed convex subspaces, and pointed ultralimits
(Section~\ref{sec:prices-background}). The product theorem
\cite[Theorem~\ext{P}{prod:main}]{oaP} gives a subclass with the same
properties and no ports, closed also under finite \(\ell_2\) products.
Let \(\mathcal K\) be the squared distance tables \(D=d^2\) realized
in this subclass with \(\mathbb E_\alpha D\le1\). Products of rescaled
placements give convex combinations of tables. Connectivity bounds
every entry, and pointed ultralimits realize coordinatewise limits.
Hence \(\mathcal K\) is convex and compact.

For a probability law \(\nu\le 2\mu\) on ordered pairs, let
\(\beta_\nu=\max_{D\in\mathcal K}\mathbb E_\nu D\). By rescaling,
\(\mathbb E_\nu d^2\le\beta_\nu\mathbb E_\alpha d^2\) for every
placement in the subclass. Write \(X,Y\) for the endpoints under
\(\nu\). The graph entropy bound \cite[Corollary~\ext{P}{cor:graph-entropy}]{oaP}
and the bounded degree of our graph give
\(H_\nu(Y\mid X)\le C(1+\beta_\nu)\), with entropy in bits.
Every pair has \(\nu\)-mass at most \(2/(rq)\), so
\[
    H_\nu(Y\mid X)=H_\nu(X,Y)-H_\nu(X)
               \ge \log_2(rq/2)-\log_2 r=\log_2(q/2).
\]
It follows that \(\beta_\nu\ge c\log q\) for all sufficiently large
\(q\), uniformly in \(\nu\).

Bilinear minimax on \(\mathcal K\) and the compact convex set of
laws \(\nu\le2\mu\) gives a single \(D=d^2\in\mathcal K\) for which
\(\mathbb E_\nu D\ge c\log q\) for every such law. If the pairs with
\(D<c\log q\) had \(\mu\)-mass at least \(1/2\), conditioning \(\mu\)
on those pairs would violate this bound. Hence
\(\mathbb E_\mu d\ge \tfrac12\sqrt{c\log q}\), while
\(\mathbb E_\alpha d\le1\) by Cauchy--Schwarz. The price inequality
gives the result. For bounded \(q\), counting exterior bits suffices.
\end{proof}

In a network for \(\operatorname{Tag}(h,h)^{\otimes t}\), pin each
list's tags to a uniform permutation. The topology realizes a permutation
of \(r=tNh\) payload bits. Each input bit has \(q=N\) possible
destinations, at its own bit position in its own list, all equally
likely. By Lemma~\ref{lem:uniform-demand},
\(2V+O(tNh)\ge c\,tNh\sqrt h\). Since \(n_w=4N(h+1)\), this proves
\eqref{eq:many} for any fixed \(0<\sigma<1/2\) and all sufficiently
large \(w\), uniformly in \(t\).

```

## E4. [MM] Section 4.3, first paragraph (the ports case uses [HC, Theorem 12.1]), file list.tex

```latex
\subsection{Finite fields with ports}

Fix a finite field with ports. We use the signed counting tensor
\(U_\ell^*\) on \(\ell\) exterior bits from the circuit lower-bound
paper. Its entries count the signed computation paths of a polynomially
clocked universal machine, reduced in the field. The polynomial-size
verifier gives an exact trivalent network of size \(\ell^{O(1)}\) for
one copy. Sum over its guess strings, requiring the unused bits on
each computation path to be zero, and weight the outcome by its sign. The exact batch lower bound
\cite[Theorem~\ext{P}{thm:batches}]{oaP} gives \(\delta,\xi>0\)
such that, for all sufficiently large \(\ell\),
\[
       \operatorname{vol}_k\bigl((U_\ell^*)^{\otimes j}\bigr)
              >j\ell^{1+\delta}
       \qquad (1\le j\le 2^{\ell^\xi}).
\]
```

## E5. [G] Definition 11.1 (ports) and the remark after it, file port-graphs.tex

```latex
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
```

## E5b. [HC] Section 2.2 (PDF numbering), the class X_chi and port admission by a characteristic, file prices.tex

```latex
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
```

## E6. [HC] Section 12 opening, Section 12.1, Section 12.2 through Theorem 12.1, file model.tex

```latex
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

```
