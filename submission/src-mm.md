# Source excerpts [MM]: OpenAI, *The matrix multiplication exponent is nine fourths*, November 24, 2026 edition

Verbatim LaTeX from github.com/openai/math at revision `3344da59991ed94f9ba711217b29c1d760badfa6`, directory `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/`. Nothing has been edited inside the fenced blocks. Section numbers follow the PDF: obstruction.tex is Section 2, background.tex is Section 3, list.tex is Section 4.

## MM-1. Section 2.1, definitions, Theorem 2.2, and the network construction in the proof of Proposition 2.3 (file obstruction.tex, lines 1-79)
```latex
\section{The obstruction from list distinctness}\label{sec:obstruction}
Fix a finite field \(k\). Consider the test that accepts a list precisely when
its records are pairwise distinct. Sorting gives one way to perform the
test. Our lower bound applies to every tensor network computing it, even
when a single network tests many lists at once. The contradiction will
come from estimating the cost per input bit. A matrix multiplication
exponent below \(9/4\) would drive that cost below the lower bound after
a fixed number of compressions.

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
\(m\le n^{1.05}\) with \(e\ge n\) exterior bits represents \(V\), then
for some integer \(d\ge1\) its power \(V^{\otimes d}\) has a trivalent
\(k\)-network with \(de\) distinct exterior bits and size at most
\begin{equation}\label{eq:shave}
                   d\big(mh^{-\gamma}+eh^\eta\big).
\end{equation}
Here \(d\le n^{o(1)}\) uniformly in the input network for fixed \(k,\eta\).
\end{theorem}

Section~\ref{sec:shaving} proves Theorem~\ref{thm:shaving}. Per copy,
the first term saves a power of \(h\) on the original size. The second
charges \(h^\eta\) for each exterior bit. The choice of \(\eta\) lets
us compare this charge with the cost of list distinctness.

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

\subsection{Comparison at a fixed input length}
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

## MM-2. Section 3, tensor prices and wire distances (file background.tex, complete)
```latex
\section{Tensor prices and wire distances}\label{sec:prices-background}
A bilinear algorithm of rank \(r\) constructs its tensor from \(r\)
independent scalar products by local linear maps. A \emph{spectral
point} assigns a value to tensors that can only decrease under such
maps. Tensoring multiplies the values, so their logarithms add. We call
these logarithms \emph{prices}. Applied to a wire, the price measures
the cost of sharing an index between its two sites. This is how a
spectral point gives a geometry on the sites of a tensor network.

\subsection{From tensors to distances}
Fix a field and a finite set \(S\) of at least two sites. Each tensor
has one finite-dimensional vector space at each site. A tensor \(T\)
is a \emph{restriction} of \(U\) if one linear map at each site takes
\(U\) to \(T\). For a tensor product, group the factors at each site.
For a direct sum, take the direct sum of the spaces at every site, so
the two tensors occupy separate blocks. The unit \(\mathbf 1\) is the
tensor \(1\) in one-dimensional spaces.

A spectral point \(\varphi\) is a restriction-monotone map to
\(\mathbb R_{\ge0}\) that preserves zero and the unit and satisfies
\[
     \varphi(T\oplus U)=\varphi(T)+\varphi(U),\qquad
     \varphi(T\otimes U)=\varphi(T)\varphi(U).
\]
Every nonzero tensor restricts to \(\mathbf 1\), so its value is at least
one. The price at scale \(D>0\) is \(H(T)=D\log\varphi(T)\), with
\(H(0)=-\infty\). In this section and Part~I logarithms are natural.
Thus the prices of~\cite{oaG} are multiplied by \(\log 2\) at the same scale.

For a nonempty \(A\subseteq S\), the tensor
\[
         \Delta_A(q)=\sum_{j=1}^q\bigotimes_{i\in A} e_j
\]
shares a \(q\)-valued index among the sites of \(A\). Its other legs are
one-dimensional. Tensoring diagonals multiplies their dimensions, and a
local projection can discard any set of labels. Comparing powers of
dimensions \(q\) and \(2\) therefore gives
\[
            H(\Delta_A(q))=\delta(A)\log q,\qquad q\ge2.
\]
We call \(\delta(A)\) the common-label rate on \(A\). In particular
\(\Delta_S(q)\) is a direct sum of \(q\) units, so \(\delta(S)=D\).
For \(a\ne b\), \(\Delta_{\{a,b\}}(q)\) is a wire of dimension \(q\).
Write \(d(a,b)=\delta(\{a,b\})\) and set \(d(a,a)=0\).
For example, matrix rank across a fixed cut of \(S\) is a spectral
point. At scale one its wire distance is one for sites on opposite
sides of the cut and zero for sites on the same side.

Joining two wires by contracting their common endpoint gives a wire
between their other endpoints. Monotonicity and additivity of price
give the triangle inequality for \(d\). A \(q_i\)-dimensional wire
can also move a leg of dimension \(q_i\) from \(x_i\) to \(y_i\).
Moving each leg of a nonzero tensor \(T\), then applying the same
argument in reverse, gives the transport bound
\begin{equation}\label{eq:prices-transport}
       |H(T;x)-H(T;y)|\le\sum_i d(x_i,y_i)\log q_i .
\end{equation}
Here \(x=(x_i)\) and \(y=(y_i)\) are the placements of the legs. Group
the legs assigned to one site. When all legs are at a single site, any
nonzero tensor there is equivalent to the unit and has price zero.

\subsection{Geometric extension and spectral comparison}
A \emph{spectral space} is a metric space with compatible prices for
all finite placements, whose wire rates are the given distances.
Compatibility allows trivial legs to be added and legs at coincident
sites to be grouped. On a finite set of positive diameter the scale is
its common-label rate, which may vary with the set. At a single point the
scale is zero. Identifying sites at zero wire distance turns a spectral
price on finitely many sites into a spectral space.

Every spectral space embeds, with all its prices, in a complete
\(\operatorname{CAT}(0)\) spectral space. In the extension every pair
\(a,b\) has a unique midpoint \(m\), and every point \(o\) satisfies
\[
      d(o,m)^2\le \tfrac12 d(o,a)^2+\tfrac12 d(o,b)^2
                                      -\tfrac14 d(a,b)^2 .
\]
Prices are jointly convex as their legs move along geodesics. Distances
and prices may be rescaled together. In a pointed metric ultralimit
of these spaces, the price of a fixed tensor on a bounded sequence of
placements is the ultralimit of its prices
\citep[Sections~\ext{G}{sec:spectra} and~\ext{G}{sec:limits},
Theorem~\ext{G}{thm:geometry} and Proposition~\ext{G}{prop:joint-convexity}]{oaG}.
We also use convexity of distance and nonexpansiveness of nearest-point
projection onto a nonempty closed convex set. A finitely supported
probability measure has a unique barycenter \(b\) minimizing its mean
squared distance. Evaluating the same mean at \(z\) increases it by at
least \(d(z,b)^2\) \citep{BridsonHaefliger,oaG}.

Over an algebraically closed field, price sublevel sets in a fixed tensor
format are Zariski closed. Under a field extension, the possible joint
values of spectral points on tensors defined over the original field
are preserved \citep[Section~\ext{G}{sec:spectra}]{oaG}.
Finally, if two nonzero tensors on the same sites satisfy
\(\varphi(T)<\varphi(U)\) for every spectral point, there is a fixed
integer \(C\) such that, for every \(j\ge1\), \(T^{\otimes j}\)
is a restriction of the direct sum of \(C\) copies of \(U^{\otimes j}\).
We use this strict form of spectral comparison to turn price inequalities
into exact tensor restrictions \citep[Lemma~\ext{G}{lem:spectral-comparison}]{oaG}.
```

## MM-3. Sections 4, 4.1 and 4.2 (file list.tex, lines 1-127; Section 4.3, the ports case, is NOT used and is omitted)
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
