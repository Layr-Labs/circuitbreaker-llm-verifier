# Norm-indicator family and wire-graph cutwidth lower bound

## 0. Statement and roadmap

We define one total Boolean family $f_N:\{0,1\}^N\to\{0,1\}$ for every
$N\ge0$, prove it is computable in deterministic polynomial time (hence in
NP with empty witnesses), and prove that in the full binary basis $B_2$
(fan-in-two gates, each gate an arbitrary Boolean function of its two
inputs, size = number of gates) its circuit size $C_{B_2}(f_N)$ satisfies

$$\liminf_{N\to\infty}\frac{C_{B_2}(f_N)}{N}\ge\frac{5703}{1250}=4.5624,$$

with the explicit remainder in Section 6. The proof has five steps:
explicit norm-indicator family (Sections 1-2), ones count and rectangle
bound via the product-equation lemma in `appendix-krs.md` (Section 3),
circuit-to-branching-program compiler (Section 4), rectangle counting
(Section 5), and the cubic cutwidth bound in `appendix-cutwidth.md`
assembled in Section 6. The method is that of McGuire-Schlesinger-Williams
(wire-graph cutwidth) applied to a norm-indicator family; every step used
is proved in this package, with standard textbook facts (finite fields,
Gaussian linear forms, and the algebraic-geometry facts listed in
`appendix-krs.md`) stated precisely where used.

## 1. Parameters and family definition

For $N<65536$ put $f_N\equiv0$. For $N\ge65536$ put

$$m=m(N)=\lfloor\log_2\log_2N\rfloor,\qquad d=d(N)=\lfloor N/m\rfloor,
\qquad D=dm,\qquad r=N-D,\qquad q=2^d.$$

Then $m\ge4$, $m\to\infty$, $r=N\bmod m<m<d$ (since $N\ge2^{2^m}$ and
$m\ge4$ give $d=\lfloor N/m\rfloor>m$), and $D+r=N$: the first $D$
coordinates are the payload, the last $r$ are leftover coordinates.
Section 2 constructs, deterministically in time polynomial in $N$, the
field $E$ with $2^D$ elements together with a fixed $\mathbf F_2$-basis
$\beta_0,\dots,\beta_{D-1}$ (the flattened tower basis). The payload
$x_0,\dots,x_{D-1}$ encodes

$$z(x)=\sum_{i=0}^{D-1}x_i\beta_i\in E,$$

an $\mathbf F_2$-linear bijection $\{0,1\}^D\to E$. Since $d\mid D$, $E$
has a unique subfield $\mathbf F_q$, $q=2^d$, namely
$\{a\in E:a^q=a\}$: indeed $X^q-X\mid X^{2^D}-X$ because
$q-1\mid2^D-1$, and $X^{2^D}-X$ splits in $E$ with distinct roots, so
$X^q-X$ has exactly $q$ roots in $E$, forming the fixed field of
$a\mapsto a^q$. The norm is

$$\operatorname N(z)=\prod_{j=0}^{m-1}z^{q^j}\in\mathbf F_q,$$

in $\mathbf F_q$ because raising to the $q$-th power permutes the factors
(using $z^{q^m}=z^{2^D}=z$); for $z\ne0$,
$\operatorname N(z)=z^S$ with
$S=1+q+\cdots+q^{m-1}=(2^D-1)/(2^d-1)$, and $\operatorname N(0)=0$.
Define, for $N\ge65536$,

$$f_N(x)=1\iff x_D=\cdots=x_{N-1}=0\ \text{and}\ \operatorname N(z(x))=1.$$

Evaluation algorithm: compute $m,d,D,r$ from bit lengths
($m=\lfloor\log_2\lfloor\log_2N\rfloor\rfloor$, as $\lfloor\log_2N\rfloor$
is the bit length of $N$ minus one); construct $E$ and its
basis by Section 2; check leftover bits are $0$; compute $z^S$ by binary
exponentiation ($S$ has at most $D$ bits; $O(D)$ multiplications in $E$,
each polynomial in $D$ by naive tower arithmetic) and accept iff $z^S=1$
($z=0$ rejects). No per-length advice is used. Hence
$\{x:f_{|x|}(x)=1\}\in\mathrm P$, and in NP with empty witnesses:
a verifier accepts $(x,w)$ iff $w$ is empty and the deterministic
algorithm accepts $x$.

## 2. Explicit field construction

We construct $\mathrm{GF}(2^D)$ for arbitrary $D\le N$ by factoring $D$
into primes (trial division, polynomial in $N$) and successively
adjoining prime-degree extensions. All choices are fixed by the
deterministic rules below (factors sorted lexicographically by
coefficient lists in the current basis representation, first factor
taken), so the output field and basis are uniquely determined by $D$.

### 2.1 Deterministic factoring over $\mathrm{GF}(2^e)$

Lemma. A squarefree polynomial $f$ of degree $n$ over
$F=\mathrm{GF}(2^e)$ (represented in a fixed $\mathbf F_2$-basis) can be
factored deterministically in time polynomial in $e$ and $n$.

Proof. Let $q=2^e$ and
$B=\{h\bmod f:\deg h<n,\ h^q=h\bmod f\}$, an $\mathbf F_2$-linear space;
an $\mathbf F_2$-basis is computed by Gaussian elimination in fixed
row-major order over $\mathbf F_2$ (coefficients represented by $e$ bits;
$h\mapsto h^q-h\bmod f$ is $\mathbf F_2$-linear, and $h^q\bmod f$ is
computed by binary exponentiation with $O(e)$ multiplications mod $f$,
each polynomial in $e,n$). Basis elements are tested in the order
produced by the elimination, and the first admissible one below is taken. If $f=\prod_{a=1}^s f_a$ is the irreducible
factorisation, CRT gives $F[X]/(f)\cong\prod_a F[X]/(f_a)$, and $h^q=h$
iff every component lies in the fixed field $F$ of the $q$-Frobenius;
hence $B\cong F^s$ as an algebra. If $s=1$, $f$ is irreducible. If
$s\ge2$, consider $T(h)=\sum_{t=0}^{e-1}h^{2^t}\bmod f$; componentwise
$T$ is the trace $\operatorname{Tr}_{F/\mathbf F_2}$, so $T(h)\bmod f_a$
is a constant bit. The map $B\to\mathbf F_2^s$,
$h\mapsto(\operatorname{Tr}(c_a))_a$, is surjective because
$B$ ranges over all tuples $(c_a)\in F^s$ and
$\operatorname{Tr}_{F/\mathbf F_2}$ is surjective (for $e=1$ it is the
identity; for $e\ge2$ the trace polynomial
$X+X^2+\cdots+X^{2^{e-1}}$ is nonzero of degree $2^{e-1}<2^e$, so does
not vanish on all of $F$, and a nonzero $\mathbf F_2$-linear map to
$\mathbf F_2$ is surjective). Hence some $\mathbf F_2$-basis element $h$
of $B$ has trace bits not all equal (otherwise the image would lie in
the diagonal); take the first such basis element in the fixed order.
Then $\gcd(f,T(h))$ is the product of the $f_a$ with trace
bit $0$: a nontrivial proper factor. Recurse on the gcd and the quotient
(both squarefree, smaller degree). At most $n$ leaves, each step
polynomial in $e,n$. Sorting factors lexicographically gives the
deterministic tie-break. $\square$

### 2.2 Prime-degree extension

Lemma. Given $F=\mathrm{GF}(2^e)$ as above and a prime $k$, a degree-$k$
extension of $F$ (with basis $1,y,\dots,y^{k-1}$) can be constructed
deterministically in time polynomial in $e$ and $k$.

Proof. For $k=2$: the trace $\operatorname{Tr}_{F/\mathbf F_2}$ is a
nonzero $\mathbf F_2$-linear functional (as above), so some basis element
$c$ has $\operatorname{Tr}(c)=1$; test basis elements in order and take
the first. Then $X^2+X+c$ is irreducible over $F$: a root $y$ would give
$\operatorname{Tr}(c)=\operatorname{Tr}(y^2+y)=0$ since
$\operatorname{Tr}(y^2)=\operatorname{Tr}(y)$. Output
$F[X]/(X^2+X+c)$.

Let $k$ be odd, $q=2^e$. Let $m_0$ be the multiplicative order of $q$
modulo $k$ ($m_0\mid k-1$) and $s\ge1$ maximal with $k^s\mid q^{m_0}-1$.
$\Phi_k=(X^k-1)/(X-1)$ over $F$ is separable (derivative of $X^k-1$ is
$X^{k-1}$, nonzero at roots) with roots the primitive $k$-th roots of
unity. Factor $\Phi_k$ by Section 2.1; let $f_1$ be the first factor.
Frobenius over $F$, $\zeta\mapsto\zeta^q$, permutes primitive $k$-th
roots with orbit size $m_0$ (since $\zeta^{q^j}=\zeta\iff k\mid q^j-1
\iff m_0\mid j$), and roots of an irreducible factor form one orbit, so
$\deg f_1=m_0$. For $2\le i\le s$, factor $g_i(X)=f_{i-1}(X^k)$ and let
$f_i$ be its first factor. A root $\eta$ of $g_i$ has $\eta^k$ of order
$k^{i-1}$, hence $\eta$ of order $k^i$; $g_i$ is separable since
$X^k-\zeta$ has derivative $X^{k-1}\ne0$ at $\eta\ne0$ ($k$ odd,
characteristic $2$) and $f_{i-1}$ is separable. Since
$k^i\mid q^{m_0}-1$, $\eta^{q^{m_0}}=\eta$, so $\eta$ lies in the unique
subfield $\mathrm{GF}(q^{m_0})$ of an algebraic closure and
$[F(\eta):F]\mid m_0$; but $F(\eta)$ contains $\eta^{k^{i-1}}$, a
primitive $k$-th root, of degree $m_0$ over $F$, so $[F(\eta):F]=m_0$
and $\deg f_i=m_0$ with primitive $k^i$-th roots.

Put $K_0=F[Z]/(f_s)$, $\alpha=[Z]$, a primitive $k^s$-th root of unity,
$|K_0|=q^{m_0}$, $K_0^*$ cyclic of order $q^{m_0}-1=\ell k^s$ with
$\gcd(\ell,k)=1$ by maximality of $s$. Then $\alpha$ is not a $k$-th
power in $K_0$: if $\alpha=y^k$ with $\operatorname{ord}(y)=k^u d$,
$d\mid\ell$, then $\operatorname{ord}(y^k)=k^{\max(u-1,0)}d=k^s$ forces
$d=1$, $u=s+1$, i.e. $k^{s+1}\mid q^{m_0}-1$, contradiction.
$\zeta=\alpha^{k^{s-1}}$ is a primitive $k$-th root in $K_0$.

$X^k-\alpha$ is irreducible over $K_0$: its roots are
$\beta\zeta^i$, $i=0,\dots,k-1$, for one root $\beta$; Frobenius
$x\mapsto x^{q^{m_0}}$ generates $\operatorname{Gal}(K_0(\beta)/K_0)$
and sends $\beta$ to a root $\beta\zeta^j$ (since
$(\beta^{q^{m_0}})^k=\alpha^{q^{m_0}}=\alpha$); $j=0$ would put
$\beta\in K_0$, making $\alpha$ a $k$-th power, impossible; $j\ne0$
gives orbit $\{\beta\zeta^{jt}\}$ of size $k$ ($k$ prime), so $\beta$
has $k$ distinct $K_0$-conjugates and minimal polynomial degree $k$.
Put $\mathcal E=K_0[\beta]/(X^k-\alpha)$, of degree $m_0k$ over $F$.

Let $\sigma(x)=x^{q^k}$ on $\mathcal E$ and $H$ its fixed field.
$X^{q^k}-X\mid X^{q^{m_0k}}-X$ (as $q^k-1\mid q^{m_0k}-1$), is separable
(derivative $1$), and $X^{q^{m_0k}}-X$ splits in $\mathcal E$ with roots
exactly $\mathcal E$; hence $|H|=q^k$ and $[H:F]=k$.
Put $y=\sum_{j=0}^{m_0-1}\sigma^j(\beta)$; since
$\sigma^{m_0}(x)=x^{q^{km_0}}=x$ on $\mathcal E$ (as
$|\mathcal E|=q^{m_0k}$), $\sigma$ permutes the summands, so $y\in H$. We claim
$[F(y):F]=k$; it divides $k$, so suffices to show $y\notin F$.
If $m_0=1$ then $y=\beta\notin K_0\supseteq F$ by irreducibility above.
If $m_0>1$ and $y\in F\subseteq K_0$: write
$\sigma^j(\beta)=\beta^{q^{kj}}=\alpha^{x_j}\beta^{y_j}$ where
$q^{kj}=x_jk+y_j$, $0\le y_j<k$; then
$y_j\equiv q^{kj}\equiv q^j\pmod k$ (as $q^k\equiv q\pmod k$), and the
$y_j$ are distinct for $j<m_0$ by definition of $m_0$ as the order of
$q$ mod $k$. Hence $P(X)=\sum_j\alpha^{x_j}X^{y_j}-y\in K_0[X]$ is
nonzero (the $j=1$ term has exponent $q\bmod k\in\{1,\dots,k-1\}$, as
$k\nmid q=2^e$ and $q\not\equiv1\pmod k$ since $m_0>1$, coefficient
$\alpha^{x_1}\ne0$, and all exponents are distinct), of degree $\le k-1$,
with $P(\beta)=0$, contradicting $[K_0(\beta):K_0]=k$.
Thus $H=F(y)$. The conjugates $y^{q^i}$, $0\le i<k$, are distinct
($y\in H=\mathrm{GF}(q^k)$, $y\notin F$, $[F(y):F]=k$ prime, so the
Frobenius orbit has size $k$), and the minimal polynomial of $y$ over
$F$ is $\prod_{i=0}^{k-1}(X-y^{q^i})$, computed in $\mathcal E$ by
binary exponentiation for the Frobenius powers; its coefficients are
fixed by $x\mapsto x^q$, hence lie in the fixed field $F$ of
$x\mapsto x^q$ in $\mathcal E$, and are recovered in the basis
representation by linear algebra over $\mathbf F_2$. Output
$F[T]/(\text{minimal polynomial})$ with basis $1,y,\dots,y^{k-1}$.
All steps are polynomial in $e,k$: $m_0\mid k-1$ and
$k^s\le q^{m_0}$ gives $s=O(em_0)$; $s$ factorisations of degree
$\le m_0k$ by Section 2.1; field arithmetic in $\mathcal E$ polynomial
in $e,m_0,k$ by naive multiplication in the tower basis. $\square$

### 2.3 Tower

Factor $D=\prod_i k_i$ into primes in nondecreasing order
$k_1\le k_2\le\cdots$. Start with $\mathbf F_2$ (basis $\{1\}$) and
apply Section 2.2 successively with $k=k_i$; after step $i$ the field
has $2^{e_i}$ elements, $e_i=\prod_{i'\le i}k_{i'}$, with basis defined
recursively as follows: if the previous basis is
$\gamma_0,\dots,\gamma_{e_{i-1}-1}$ (with $\gamma_0=1$) and the new
extension basis over the previous field is $1,y,\dots,y^{k_i-1}$, the
new basis lists $\gamma_a y^b$ in lexicographic order of $(b,a)$,
$b$ major; in particular the first basis vector is $1$. The final
field is $E$, $|E|=2^D$, with fixed basis
$\beta_0,\dots,\beta_{D-1}$, $\beta_0=1$, so the test $z^S=1$ is
comparison with the first basis vector. Total time is polynomial in
$D\le N$ (at most $\log_2D$ steps, each polynomial in the current
$e_i\le D$ and $k_i\le D$). Naive multiplication in the flattened
basis, including reduction at each tower level, costs $O(D^3)$
coefficient operations by a crude recurrence over tower levels, hence
arithmetic in $E$ is polynomial in $D$.

## 3. Ones count and rectangle bound

For $N\ge65536$, accepted inputs have leftover bits $0$ and payloads
$z\in E$ with $z^S=1$, $S=(2^D-1)/(2^d-1)$. Since $S\mid2^D-1$,
$X^S-1\mid X^{2^D-1}-1$, which splits in $E$ with distinct roots $E^*$;
hence $X^S-1$ has exactly $S$ roots and

$$|\{x:f_N(x)=1\}|=S=1+2^d+\cdots+2^{d(m-1)}>2^{D-d}=2^{N-e(N)},$$

where $e(N)=r+d\le m+N/m=o(N)$. Note $S$ is odd. Consequently $f_N$
depends on every coordinate: a Boolean function independent of one
coordinate has an even number of ones. In particular any circuit
computing $f_N$ ($N\ge65536$) reads every input variable, and its output
is a gate (a variable or constant function has $2^{N-1}$, $0$, or $2^N$
ones, all even).

Rectangle bound. Let $F(t)=(2t)^{2^t-1}$ be the bound from
`appendix-krs.md`: for any field, coefficients $A_{s,j}$
($1\le s\le t$, $0\le j<t$) distinct in $s$ for each fixed $j$, and
$B_s\ne0$, the system $\prod_{j=0}^{t-1}(x_j-A_{s,j})=B_s$ has at most
$F(t)$ solutions. Claim: for any coordinate partition
$[N]=\mathcal S\sqcup\mathcal T$ and sets $P,Q$ of assignments supported
on $\mathcal S,\mathcal T$ respectively with $f_N(p+q)=1$ for all
$p\in P$, $q\in Q$ (coordinatewise addition), we have
$\min(|P|,|Q|)\le K(m):=\max(m,F(m))$.

Proof. Assume $P,Q$ nonempty. Every $p\in P$, $q\in Q$ has leftover
coordinates $0$: for a leftover coordinate $t\ge D$ in $\mathcal S$,
$q_t=0$ by support and acceptance forces $p_t=0$; if $t\in\mathcal T$,
$p_t=0$ by support; symmetrically for $q$. Map $p\mapsto p^*=z(p|_{\text{payload}})\in E$
and $q\mapsto q^*$; these are injective (payload determines the field
element, leftover coordinates are $0$) and $(p+q)^*=p^*+q^*$ by
$\mathbf F_2$-linearity. Acceptance gives
$\operatorname N(p^*+q^*)=1$ for all $p\in P$, $q\in Q$.
If $|P|\le m$ we are done. Else choose distinct
$p^{(1)},\dots,p^{(m+1)}\in P$, write $a_i=(p^{(i)})^*$, distinct.
Fix $q\in Q$, $b=q^*$; $\operatorname N(b+a_1)=1$, so $b+a_1\ne0$.
Put $Z_q=1/(b+a_1)$, $x_j=Z_q^{q^j}$ ($0\le j<m$), and
$c_i=a_i+a_1$ for $2\le i\le m+1$, distinct and nonzero. In
characteristic $2$, $b+a_i=Z_q^{-1}+c_i$, and multiplicativity of the
norm with $\operatorname N(Z_q^{-1})=1$ gives
$1=\operatorname N(1+c_iZ_q)=\prod_{j=0}^{m-1}(1+c_i^{q^j}x_j)
=\operatorname N(c_i)\prod_j(x_j+c_i^{-q^j})$, i.e.

$$\prod_{j=0}^{m-1}\bigl(x_j-c_i^{-q^j}\bigr)=\operatorname N(c_i)^{-1}
\qquad(2\le i\le m+1),$$

using $-=+$. Reindexing $i=s+1$, this is the product system with
$A_{s,j}=c_{s+1}^{-q^j}$, $B_s=\operatorname N(c_{s+1})^{-1}\ne0$;
for fixed $j$ the $A_{s,j}$ are distinct in $s$ since the $c_{s+1}$ are
distinct nonzero and inversion and $u\mapsto u^{q^j}$ are injective.
The map $q\mapsto(x_0,\dots,x_{m-1})$ is injective: $x_0=Z_q$ recovers
$b=x_0^{-1}+a_1=q^*$, hence $q$. By the product-equation lemma there
are at most $F(m)$ such tuples, so $|Q|\le F(m)$. In all cases
$\min(|P|,|Q|)\le K(m)$. $\square$

Note $\log_2K(m)\le(2^m-1)\log_2(2m)\le(\log_2N)\log_2(2m)=o(N)$,
since $2^m\le\log_2N$.

## 4. Wire graph and branching-program compiler

Let $C$ be a $B_2$ circuit with $s$ gates computing $f_N$, $N\ge65536$.
By Section 3 the output is a gate and every variable is read.
Delete gates that are not ancestors of the output; $s'\le s$ gates
remain, every non-output gate feeding at least one remaining gate.
Absorb constant inputs into gate functions; if both slots of a gate have
the same nonconstant source, collapse to one incidence with the induced
unary function. Gate $i$ then has $k_i\le2$ distinct nonconstant input
incidences and function $F_i:\{0,1\}^{k_i}\to\{0,1\}$. Let $t$ be the
number of gate-sourced incidences, $v$ the number of variable-sourced
incidences, $o_k$ the number of incidences of variable $k$ (all $N$
variables occur, so $o_k\ge1$), $f_j$ the number of incidences sourced
by gate $j$ ($f_{\mathrm{out}}=0$, $f_j\ge1$ otherwise), and
$\rho=\#\{k:o_k\ge2\}$. Then $t+v=\sum_i k_i\le2s'$.

Wire graph $G$: one vertex per remaining gate. For a non-output gate $j$
with $f_j=1$, join it directly to its sole consumer. If $f_j\ge2$, add
$f_j-1$ copy vertices in a chain from gate $j$, attaching the $f_j$
consumers as leaves (one to each copy vertex except the last, which
gets two; if $f_j=2$ both consumers attach to the single copy vertex).
For a variable occurring $o=o_k$ times: if $o=1$, add a pendant vertex
joined to the sole consumer; if $o=2$, join the two consumers directly
by an edge labelled by that variable; if $o\ge3$, add $o-2$ copy
vertices in a chain and attach the $o$ consumers as leaves (two to the
first copy vertex, one to each intermediate, two to the last; all three
to the sole copy vertex if $o=3$). Consumers of a fixed source are
distinct (duplicate incidences collapsed) and gate sources differ from
consumers (acyclicity), so $G$ is loopless; parallel edges may occur
between gate vertices and are counted with multiplicity. Gate vertices
have degree $k_i$ (output) or $k_i+1$ (otherwise), copy vertices degree
$\le3$, pendant vertices degree $1$: $G$ is subcubic. $G$ is connected:
every gate has a consumer path to the output, distribution trees connect
gates to consumers, variable trees attach to consumers. Counting,

$$|V(G)|=s'+\sum_{j\ne\mathrm{out}}\max(0,f_j-1)
+\#\{k:o_k=1\}+\sum_{k:o_k\ge3}(o_k-2)=t+v+1-2\rho\le2s+1,$$
$$|E(G)|=\sum_{j\ne\mathrm{out}}(2f_j-1)+(2v-N-2\rho)
=2(t+v)-s'+1-N-2\rho,$$

so $|E(G)|-|V(G)|=(t+v)-s'-N\le s'-N\le s-N$.

Local constraints on an edge assignment $\alpha$: copy vertices have all
incident edges equal; all edges of a variable tree (the direct edge if
$o_k=2$, the pendant edge if $o_k=1$) equal that variable's value;
a non-output gate $i$ with input-incidence values $a_1,\dots,a_{k_i}$
and output-distribution edge value $y$ satisfies $y=F_i(a_1,\dots,a_{k_i})$;
the output gate satisfies $F_{\mathrm{out}}(a_1,\dots,a_{k_{\mathrm{out}}})=1$.
For fixed input $x$ there is exactly one satisfying $\alpha$ if $C$
accepts $x$ and none otherwise: variable-tree edges are forced by $x$;
in topological order each gate's input edges equal its sources' values
(equality throughout distribution trees), so its output edge is forced
to the computed gate value; the output constraint holds iff the
computed output is $1$. Conversely computed values give a satisfying
$\alpha$ on accepting inputs.

Fix an ordering of $V(G)$ with cutwidth $w$ (maximum, over prefixes, of
crossing edges counted with multiplicity). Build a layered branching
program with one macro-layer per vertex: after processing $i$ vertices
a state is an assignment to the $i$-th cut edges, so width $\le2^w$;
initial and final states are unique. Processing $v_{i+1}$: a transition
chooses values $\beta$ on edges from $v_{i+1}$ to later vertices such
that incoming cut values together with $\beta$ satisfy the local
constraint at $v_{i+1}$; the successor state keeps old cut values not
incident to $v_{i+1}$ and uses $\beta$ on the new cut edges. Query each
variable at the first vertex of its variable tree (including consumer
gates) in the ordering: at that moment all tree edges incident to that vertex are
outgoing, and the transition label is the common $\beta$-value on those
incident tree edge(s) (copy-vertex equality propagates the value through
the rest of the tree)
(for a consumer gate, $\beta$ on its incidence edge for that variable).
Each variable is queried exactly once, in an order fixed by the vertex
ordering; a macro-layer queries at most two new variables. Outdegree is
at most $4$: at a copy/pendant vertex all incident values are equal, so
$\le2$ extensions $\beta$; at a gate vertex $\beta$ is determined by its
values on outgoing input-incidence edges ($\le2$ of them), the output
edge value being forced by $F_i$ if outgoing. Hence the number of
transitions is

$$E_{\mathrm{BP}}\le4|V(G)|2^w\le4(2s+1)2^w.$$

Accepting paths are in bijection with satisfying edge assignments
(restrict $\alpha$ to successive cuts; conversely a path assigns each
edge when its earlier endpoint is processed, cut-state preservation
makes the later endpoint see the same value, local constraints and
variable labels hold by construction), so the program is unambiguous
and computes $f_N$. Splitting macro-layers into guess steps and
one-variable query steps does not change width or the transition bound
up to the stated count; we use the macro form with variable blocks.

## 5. Rectangle counting

Consider a read-once nondeterministic branching program with layers
$0,\dots,L$, $L\ge1$, one start node, transitions from layer $i-1$ to
$i$ labelled by assignments to a block $B_i$ of variables, the blocks
partitioning $[N]$ in fixed order (Section 4 gives this form). For a
node $u$ at layer $i$ let $P_u$ be the set of assignments to
$B_1\cup\cdots\cup B_i$ reaching $u$ from the start, and $Q_u$ the set
of assignments to $B_{i+1}\cup\cdots\cup B_L$ reaching an accept node
from $u$. Then $P_u\times Q_u$ consists of accepting inputs, for the
coordinate partition induced by layer $i$ (concatenate prefix and suffix
paths through $u$).

Suppose every accepting rectangle for any coordinate partition has
$\min(|A|,|B|)\le K$, $K\ge1$ (Section 3 gives this with $K=K(m)$; note
$K(m)\ge m\ge4$). Let $\mathrm{Ones}$ be the number of accepting inputs
and $E$ the number of transitions. For each accepting input choose one
accepting path $u_0,\dots,u_L$; $|P_{u_0}|=1\le K$. If some node on the
path has $|P_{u_i}|\ge K+1$, let $i$ be the first such index; then
$|P_{u_{i-1}}|\le K$ and the rectangle property at $u_i$ gives
$|Q_{u_i}|\le K$ (otherwise $\min(|P_{u_i}|,|Q_{u_i}|)\ge K+1$); assign
the input to the traversed edge $u_{i-1}\to u_i$.
Otherwise assign it to the last edge $u_{L-1}\to u_L$, where
$|P_{u_{L-1}}|\le K$ and $|Q_{u_L}|=1\le K$. For a fixed edge $e:u\to z$
receiving assigned inputs, $|P_u|\le K$ and $|Q_z|\le K$, and every input
assigned to $e$ is determined by its assignment before the block of $e$
(in $P_u$), the fixed label of $e$, and its assignment after (in $Q_z$);
so at most $|P_u||Q_z|\le K^2$ inputs are assigned to $e$. Summing,

$$\mathrm{Ones}\le E K^2,\qquad E\ge\mathrm{Ones}/K^2.$$

## 6. Assembly and explicit remainder

By `appendix-cutwidth.md`, the connected loopless subcubic multigraph
$G$ has an ordering of cutwidth

$$w\le\alpha_0\bigl(|E(G)|-|V(G)|\bigr)+\mathcal R(|V(G)|)
\le\alpha_0(s-N)+\mathcal R(2s+1),$$

where $\alpha_0=280709/10^6=0.280709$,
$\mathcal R(n)=3\lceil\log_2\max(n,2)\rceil+7+\tfrac32H_0$ with the
explicit constant $H_0$ defined there, and
$1+1/\alpha_0>5703/1250$ (since
$280709\cdot4453=1249997177<1250000000$, i.e.
$\alpha_0<1250/4453=1/(5703/1250-1)$).
Combining Sections 3-5, for $N\ge65536$ and any $B_2$ circuit of size
$s$ computing $f_N$,

$$2^{N-e(N)-2\log_2K(m)}<\frac{\mathrm{Ones}}{K(m)^2}
\le E_{\mathrm{BP}}\le4(2s+1)2^w.$$

If $s\ge5N$ there is nothing to prove for the bound below, so assume
$s<5N$. Taking $\log_2$ and inserting the cutwidth bound,

$$N-e(N)-2\log_2K(m)<\log_2(8s+4)+\alpha_0(s-N)+\mathcal R(2s+1),$$

hence, with $\delta=(1+1/\alpha_0)-5703/1250>0$ an explicit positive
rational,

$$s\ge\Bigl(1+\frac1{\alpha_0}\Bigr)N
-\frac{e(N)+2\log_2K(m)+\log_2(40N+4)+\mathcal R(10N+1)}{\alpha_0}
=\frac{5703}{1250}N+\delta N-o(N),$$

using $e(N)\le m+N/m=o(N)$, $\log_2K(m)\le(\log_2N)\log_2(2m)=o(N)$,
and $\mathcal R(10N+1)=O(\log N)+O(1)$ with the explicit constant from
`appendix-cutwidth.md`. In particular
$s\ge\frac{5703}{1250}N-E(N)$ for all $N\ge65536$ with the explicit
remainder
$E(N)=\max\{0,\alpha_0^{-1}[e(N)+2\log_2K(m)+\log_2(40N+4)
+\mathcal R(10N+1)]-\delta N\}=o(N)$,
and $s\ge\frac{5703}{1250}N$ for all sufficiently large $N$. This proves
$\liminf C_{B_2}(f_N)/N\ge5703/1250=4.5624$ for the single explicit
family of Section 1, in P hence in NP with empty witnesses, at actual
input length $N$ for all lengths. $\square$
