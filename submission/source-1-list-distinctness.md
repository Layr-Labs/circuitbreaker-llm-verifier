# source-1-list-distinctness.md

Purpose: Theorem 2.2 (thm:many), its statement context, the price background and its complete proof (Section 4) from the 9/4 preprint.

Provenance: verbatim, unmodified LaTeX source files from the repository openai/math at commit 92b516ef8e2abf66c3db7aa31438d3010bc7956f. Each file below is reproduced byte-for-byte with its path and SHA-256. Copyright OpenAI; licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0), as stated in the repository LICENSE. No modifications were made. Cross-references of the form \ext{G}{...} and \ext{P}{...} point to the Euclidean-geometry companion (G) and the Hamiltonian-cycle companion (P); \ext{M}{...} or local \ref point within the same preprint.

## File `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/obstruction.tex` (sha256 278bc0cd9fb9697056bcbd3cbefede89d07d965af83cb72a160ffb25f1521dfa, 9352 bytes)

````latex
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

Suppose \(\omega_k<9/4\). Choose \(0<\eta<\sigma\), take \(\gamma\)
from Theorem~\ref{thm:shaving}, and fix an integer \(J>2/\gamma\).
Set \(n=n_w\) and \(h=\lceil\log_2 n\rceil=w+O(\log w)\). These
parameters stay fixed through all \(J\) applications of the theorem.
At step \(j\) write \(t_j\) for the number of lists, \(m_j\) for the
network size and \(x_j=m_j/(t_jn)\) for the size per exterior bit.
Initially \(t_0=1\) and \(x_0=O(w^2)\). With replication factor \(d_j\),
\eqref{eq:shave} gives
\[
         t_{j+1}=d_jt_j,\qquad
         x_{j+1}\le h^{-\gamma}x_j+h^\eta .
\]
Inductively, at each of the first \(J\) steps the network has at least
\(n\) exterior bits and \(t_j=n^{o(1)}\), since the bound on \(d_j\)
is uniform and \(J\) is fixed. The recurrence gives
\(x_j=O(w^2+h^\eta)\), so \(m_j=t_j n x_j\le n^{1.05}\) for large \(w\).
This verifies the size hypothesis at each step. Summing the recurrence gives
\[
       x_J \le h^{-J\gamma}x_0+
                     h^\eta\sum_{r=0}^{J-1}h^{-r\gamma}
               = O(w^\eta).
\]
Since \(\log_2 t_J=o(w)\), Theorem~\ref{thm:many} applies to these
\(t_J\) lists. Their network has volume \(O(t_J n w^\eta)\) by
trivalency, which violates \eqref{eq:many} for sufficiently large \(w\).
\end{proof}

\subsection{Passing from finite fields to arbitrary fields}
The step that permits specialization is to extract a single bilinear
identity with a strict rank saving. Its coefficients generate a
finitely generated ring, and its equations survive reduction to a finite field.

\begin{lemma}[Bilinearization of a formal circuit]\label{lem:bilinearize}
If a formal circuit for multiplying two \(s\)-by-\(s\) matrices over
\(F\) uses \(q\) nonscalar multiplication or division gates, then
\begin{equation}\label{eq:gate-rank}
                     \operatorname{rank}_{\overline F}(T_s)\le 2q .
\end{equation}
Here \(q\) counts a multiplication when both inputs are nonconstant and
a division when its divisor is nonconstant.
\end{lemma}
\begin{proof}
Over the infinite field \(\overline F\), choose matrices \(A,B\) at
which all intermediate rational functions are regular and every divisor
is nonzero. Evaluate the circuit on \(A+uX,B+vY\) with \(u^2=v^2=0\).
Each gate has a unique expansion
\[
       f=f_{00}+u f_{10}+v f_{01}+uv f_{11}.
\]
Here \(f_{00}\) is a scalar, \(f_{10}\) is linear in \(X\), and
\(f_{01}\) is linear in \(Y\). At a product gate \(f=ab\), the mixed
coefficient satisfies
\[
        f_{11}=a_{00}b_{11}+a_{11}b_{00}
                         +a_{10}b_{01}+a_{01}b_{10}.
\]
Only the last two terms require new products of linear forms.
At a quotient gate \(f=a/b\), use \(bf=a\) and \(b_{00}\ne0\) to obtain
\[
        b_{00} f_{11}=a_{11}-b_{11}f_{00}-b_{10}f_{01}-b_{01}f_{10}.
\]
This again requires at most two new products. Linear operations,
including multiplication or division by a field scalar, contribute none.
The mixed coefficients of the outputs are the entries of \(XY\).
They all belong to the span of at most \(2q\) products of an
\(X\)-linear form and a \(Y\)-linear form, giving \eqref{eq:gate-rank}.
\end{proof}

\begin{lemma}[Finite specialization]\label{lem:specialize}
If \(\omega_F<9/4\) over a field \(F\), then \(\omega_k<9/4\)
over some finite field \(k\).
\end{lemma}
\begin{proof}
The circuit bound has the form \(O(s^{9/4-\epsilon})\) for some fixed
\(\epsilon>0\). By Lemma~\ref{lem:bilinearize}, at a sufficiently large
side \(s\ge2\) we have a rank decomposition of \(T_s\) over \(\overline F\)
with \(r<s^{9/4}\) terms. Let
\(R\subseteq\overline F\) be the unital ring generated over \(\mathbb Z\)
by all of its coefficients. The decomposition identities are polynomial
equations over \(R\) with target coefficients zero and one.

Choose a maximal ideal of \(R\). Its residue field \(k\) is finitely
generated as a \(\mathbb Z\)-algebra. In positive characteristic Zariski's
lemma makes \(k\) a finite extension of its prime field. In characteristic
zero the same lemma over \(\mathbb Q\) would make \(k\) a number field.
Multiplying its algebra generators by a common positive integer \(M\)
would then make them algebraic integers. Consequently the generated
ring would lie in the ring of integers of \(k\) with \(M\) inverted.
This ring omits \(1/\ell\) for every prime \(\ell\nmid M\), whereas
the field \(k\) contains all of \(\mathbb Q\). Thus \(k\) is finite.
Reducing the identities gives \(\operatorname{rank}_k(T_s)\le r\).

Finally, take the \(j\)-th power of this fixed bilinear algorithm.
Each of the three linear maps can be applied one tensor coordinate at
a time. Since \(s^2\le r\) by flattening rank, every intermediate
array has at most \(r^j\) entries. The linear work and the \(r^j\)
scalar products together cost \(O_{r,s}(j r^j)\) operations at side
\(s^j\). Padding to the next power of \(s\) gives
\(\omega_k\le\log_s r<9/4\).
\end{proof}

\begin{proof}[Proof of Theorem~\ref{thm:square}]
Proposition~\ref{prop:finitefield} and Lemma~\ref{lem:specialize} give
the lower bound over every field. The upper bound over every field is
due to Amanov, van den Berg and Zuiddam \citep{abvz}.
\end{proof}
````

## File `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/background.tex` (sha256 345a8495660aa4bb07f9432235df2473bb3c3cf8fb64bdeda22aca538d5fbea8, 5426 bytes)

````latex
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
````

## File `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/list.tex` (sha256 4a3601cf8fd4519ec984538a6f7f6eedeab9338fcf3226e6bd56c73481c12120, 10333 bytes)

````latex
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

The descent with tagged permutations
\cite[Proposition~\ext{G}{prop:oracle-descent}]{oaG} supplies a
constant \(a>0\). For all sufficiently large \(h\), given a trivalent
network of size \(s\) in the range \(N\le s\le N^4\), with \(e\)
exterior bits, it constructs a network for \(d\) copies of its tensor
using trivalent gates and \(\operatorname{Tag}(h,h)\) tests. Its size
\(S\), charging every incident bit including those at tests, satisfies
\[
            S\le C d\bigl(sh^{-a}+e(\log h)^C\bigr),
           \qquad \log_2 d=O\bigl((\log h)^2\bigr).
\]
These bounds are uniform in the network. The normalization required
for descent attaches equality leaves and subdivides self-loops. It
costs only a constant factor, and the cited bound holds on every fixed
polynomial size range.

Choose \(b>\max\{2,2/\xi\}\) and
\(0<\sigma<\min\{a/4,b\delta/4,1/4\}\). Suppose there are arbitrarily
large \(w=h+1\) for which some \(1\le t\le 2N\) admits a realization
of \(D_w^{\otimes t}\) of volume at most \(tn_w w^\sigma\).
The two-list construction gives a network for \(t\) tagged-permutation
tests of size \(O(tNh^{1+\sigma})\).

Group the tests in a descent network into batches of \(t\) and
substitute this realization for each batch. In the last batch pin
unused tests to the identity permutation with zero payloads, where
each has value one. Since the substituted network realizes the full
product tensor, the replacement stays exact under every contraction
of the surrounding wires, including wires joining tests in one batch.
Each full batch contributes \(3tNh\) incident bits to \(S\).
Paying separately for the last batch therefore gives trivalent size
\[
                     O\bigl(h^\sigma S+tNh^{1+\sigma}\bigr).
\]

Set \(\ell=\lceil h^b\rceil\) and begin with \(j=N^2\) copies of
the polynomial-size network for \(U_\ell^*\). At each descent let
\(x=s/(j\ell)\) be the size per exterior bit. The new batch has \(dj\)
copies. Its size per bit, for all sufficiently large \(h\), satisfies
\[
 \begin{split}
 x'&\le C'\left(h^{-a+\sigma}x+
        h^\sigma(\log h)^C+\frac{tNh^{1+\sigma}}{dj\ell}\right)\\
   &\le h^{-a/2}x+h^{2\sigma}.
 \end{split}
\]
Here \(j\ge N^2\), \(d\ge1\), and \(t\le 2N\), so the fraction is
\(O(h^{1+\sigma-b})\). This is the reason for starting with \(N^2\)
copies.

Initially \(x\le h^A\) for some fixed \(A\). Choose a fixed integer
\(L>2A/a\). At every one of these \(L\) steps, the product of the
replication factors is \(N^{o(1)}\). Inductively, \(j=N^{2+o(1)}\)
and \(x\) stays polynomial in \(h\), so the current network and its
normalization have size in the descent range. Iterating the last
inequality gives \(x=O(h^{2\sigma})\). Now \(j\le 2^{\ell^\xi}\)
because \(\log_2 j=(2+o(1))h\), while
\(h^{2\sigma}=o(\ell^\delta)\) by the choice of \(\sigma\).
The final trivalent volume is therefore \(o(j\ell^{1+\delta})\),
contradicting the exact batch lower bound. This proves
Theorem~\ref{thm:many} in the remaining case.
````
