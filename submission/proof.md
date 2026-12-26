# Self-Contained Unconditional $4N - 36N/\log_2 N$ Lower Bound in the Full $B_2$ Model

## Theorem Statement

There exists one fixed, uniformly defined total Boolean family $\{f_N : \{0,1\}^N \to \{0,1\}\}_{N \ge 0}$ whose yes-language $L = \{x \in \{0,1\}^* : f_{|x|}(x) = 1\}$ lies in $\mathrm{P}$ (and hence in $\mathrm{NP}$ with empty witnesses and witness bound $W(N)=0$), and an integer threshold $N_0$, such that for **every** integer $N \ge N_0$, every acyclic $B_2$-circuit computing $f_N$ at actual input length $N = |x|$ has at least

$$C_{B_2}(f_N) \ge 4N - \frac{36N}{\log_2 N}$$

gates. In particular, this establishes the declared `circuitbreaker-expression-v2` explicit `eventual_lower_bound` guarantee $4N - 36 N (\log_2 N)^{-1}$ and its finite projection $(4, 1)$.

The proof is completely self-contained: Section 1 defines $\{f_N\}_{N \ge 0}$; Section 2 proves the prime-product bounds, composite field construction, and $L \in \mathrm{P} \subseteq \mathrm{NP}$; Section 3 proves $f_N$ is a $(d(N)+1)$-affine disperser; Section 4 proves $|C| \ge 4N - 9D$ in full $B_2$; Section 5 combines both halves.

---

## 1. Definition of the Fixed Total Family $\{f_N\}_{N \ge 0}$

We define $f_N : \{0,1\}^N \to \{0,1\}$ for every integer $N \ge 0$ as follows.

1. **Small-length convention.** If $N < 4096$, define $f_N(x) = 0$ for all $x \in \{0,1\}^N$ (in particular $f_0(\varepsilon) = 0$).
2. **Parameter selection for $N \ge 4096$.**
   - Set $\ell = \ell(N) := \lfloor \lfloor \log_2 N \rfloor / 3 \rfloor \ge 4$, where $\lfloor \log_2 N \rfloor$ is the unique integer $b \ge 0$ with $2^b \le N < 2^{b+1}$.
   - Enumerate all primes in $(\ell, 4\ell]$ in strictly ascending order: $p_1 < p_2 < \dots < p_M$.
   - Compute running products $k_j = \prod_{i=1}^j p_i$, stopping at the **first** $m \in \{1, \dots, M\}$ with $k_m^5 > N^3$, and set $k := k_m = p_1 \cdots p_m$.
   - If $\prod_{i=1}^M p_i \le N^{3/5}$, or $r := \lfloor N / k \rfloor < 1$, or $k \le r + 1$, define $f_N(x) = 0$ for all $x \in \{0,1\}^N$.
   - Otherwise, set $r := \lfloor N / k \rfloor \ge 1$ and $t := \lceil \sqrt{r} \rceil \ge 1$.
3. **Canonical finite field $K \cong \mathbb{F}_{2^k}$.**
   - For each $j \in \{1, \dots, m\}$, let $q_j(Z) = Z^{p_j} + \sum_{u=0}^{p_j - 1} c_u Z^u \in \mathbb{F}_2[Z]$ be the **lexicographically first** (by $(c_{p_j - 1}, \dots, c_0)$) monic irreducible polynomial of degree $p_j$ over $\mathbb{F}_2$.
   - Define the commutative $\mathbb{F}_2$-algebra
     $$K := \mathbb{F}_2[Z_1]/(q_1(Z_1)) \otimes_{\mathbb{F}_2} \cdots \otimes_{\mathbb{F}_2} \mathbb{F}_2[Z_m]/(q_m(Z_m)),$$
     with $\mathbb{F}_2$-basis $\mathcal{B} = \{ \bar{Z}_1^{e_1} \otimes \cdots \otimes \bar{Z}_m^{e_m} : 0 \le e_j < p_j \}$ of size $k$, ordered lexicographically by $(e_1, \dots, e_m)$ so that its first element is $1_K = 1 \otimes \cdots \otimes 1$.
4. **Function evaluation.**
   - Partition the first $rk \le N$ bits of $x \in \mathbb{F}_2^N$ into $r$ contiguous $k$-bit blocks, and interpret the $i$-th block as $\phi_i(x) \in K$ via $\mathcal{B}$ (ignoring the last $N - rk$ bits). The map $\phi = (\phi_1, \dots, \phi_r) : \mathbb{F}_2^N \to K^r$ is surjective $\mathbb{F}_2$-linear with $\dim(\ker \phi) = N - rk$.
   - Compute $y_i := \phi_i(x)^{2^{i+1} - 1} \in K$ ($1 \le i \le r$) and $z := \mathrm{Sym}_r^t(y_1, \dots, y_r) = \sum_{I \subseteq \{1, \dots, r\},\, |I| = t} \prod_{i \in I} y_i \in K$.
   - Let $\pi : K \to \mathbb{F}_2$ be the coordinate of $1_K$ in $\mathcal{B}$ (a nonzero $\mathbb{F}_2$-linear map), and define $f_N(x) := \pi(z)$.

---

## 2. Elementary Number Theory, Field Construction, and $\mathrm{P} \subseteq \mathrm{NP}$ Membership

### 2.1. Elementary Prime-Product Bounds

**Lemma 2.1 (Upper bound on primorials).** *For every integer $n \ge 1$, $\prod_{p \le n} p \le 4^n$, where the product is over all primes $p \le n$.*

*Proof.* By strong induction on $n$. For $n = 1$, the empty product is $1 \le 4^1$; for $n = 2$, $2 \le 16$. For even $n = 2a \ge 4$, $2a$ is composite, so $\prod_{p \le 2a} p = \prod_{p \le 2a - 1} p \le 4^{2a - 1} < 4^{2a}$. For odd $n = 2a + 1 \ge 3$, every prime $p \in (a + 1, 2a + 1]$ divides $(2a + 1)!$ and does not divide $a!(a + 1)!$, so $p \mid \binom{2a + 1}{a}$. Because $\binom{2a + 1}{a} = \binom{2a + 1}{a + 1}$ are two equal terms in the binomial expansion of $(1 + 1)^{2a + 1} = 2^{2a + 1}$, we have $2\binom{2a + 1}{a} \le 2^{2a + 1}$, hence $\binom{2a + 1}{a} \le 4^a$. Therefore
$$\prod_{p \le 2a + 1} p = \left(\prod_{p \le a + 1} p\right) \left(\prod_{a + 1 < p \le 2a + 1} p\right) \le 4^{a + 1} \cdot \binom{2a + 1}{a} \le 4^{a + 1} \cdot 4^a = 4^{2a + 1}. \qquad \square$$

**Lemma 2.2 (Lower bound on $\prod_{\ell < p \le 4\ell} p$).** *For every integer $\ell \ge 2$,*
$$\prod_{\ell < p \le 4\ell} p \ge \frac{4^\ell}{(4\ell + 1)(4\ell)^{2\sqrt{\ell}}}.$$

*Proof.* Consider the central binomial coefficient $\binom{4\ell}{2\ell}$. Since $\binom{4\ell}{2\ell}$ is the largest of the $4\ell + 1$ terms in $(1 + 1)^{4\ell} = 16^\ell$, we have $\binom{4\ell}{2\ell} \ge \frac{16^\ell}{4\ell + 1}$.

For any prime $p \le 4\ell$, Legendre's formula gives the $p$-adic valuation
$$v_p\!\left(\binom{4\ell}{2\ell}\right) = \sum_{j = 1}^{\lfloor \log_p(4\ell) \rfloor} \left(\left\lfloor \frac{4\ell}{p^j} \right\rfloor - 2\left\lfloor \frac{2\ell}{p^j} \right\rfloor\right).$$
Since $\lfloor 2x \rfloor - 2\lfloor x \rfloor \in \{0, 1\}$ for every real $x$, each summand is at most $1$, so $v_p(\binom{4\ell}{2\ell}) \le \lfloor \log_p(4\ell) \rfloor$, which implies $p^{v_p(\binom{4\ell}{2\ell})} \le 4\ell$. Moreover, if $p > \sqrt{4\ell} = 2\sqrt{\ell}$, then $p^2 > 4\ell$, so $\lfloor \log_p(4\ell) \rfloor \le 1$, hence $v_p(\binom{4\ell}{2\ell}) \le 1$. Since there are at most $\lfloor 2\sqrt{\ell} \rfloor \le 2\sqrt{\ell}$ primes $p \le 2\sqrt{\ell}$, we obtain
$$\frac{16^\ell}{4\ell + 1} \le \binom{4\ell}{2\ell} = \left(\prod_{p \le 2\sqrt{\ell}} p^{v_p(\binom{4\ell}{2\ell})}\right) \left(\prod_{2\sqrt{\ell} < p \le 4\ell} p^{v_p(\binom{4\ell}{2\ell})}\right) \le (4\ell)^{2\sqrt{\ell}} \cdot \prod_{p \le 4\ell} p.$$
Dividing by $\prod_{p \le \ell} p \le 4^\ell$ (Lemma 2.1) yields
$$\prod_{\ell < p \le 4\ell} p = \frac{\prod_{p \le 4\ell} p}{\prod_{p \le \ell} p} \ge \frac{16^\ell}{(4\ell + 1)(4\ell)^{2\sqrt{\ell}} \cdot 4^\ell} = \frac{4^\ell}{(4\ell + 1)(4\ell)^{2\sqrt{\ell}}}. \qquad \square$$

**Corollary 2.3 (Asymptotic parameter validity).** *There exists $N_1 \ge 4096$ such that for every integer $N \ge N_1$, the greedy prime product $k = p_1 \cdots p_m$ exists and satisfies:*
1. $N^{3/5} < k \le 4\ell \cdot N^{3/5}$,
2. $r = \lfloor N/k \rfloor \ge 1$ and $k > r + 1$,
3. $s := \lfloor k/\ell \rfloor \ge r + 1$, and every proper divisor $a \mid k$ with $a < k$ satisfies $a \le s$.

*Proof.* Since $\ell = \lfloor \lfloor \log_2 N \rfloor / 3 \rfloor = \lfloor (\log_2 N)/3 \rfloor > \frac{1}{3}\log_2 N - 1$, we have $\log_2(4^\ell) = 2\ell > \frac{2}{3}\log_2 N - 2$. By Lemma 2.2,
$$\log_2\!\left(\prod_{\ell < p \le 4\ell} p\right) \ge 2\ell - \log_2(4\ell + 1) - 2\sqrt{\ell}\log_2(4\ell) > \frac{2}{3}\log_2 N - 2 - O(\sqrt{\log_2 N}\log\log_2 N).$$
Since $\frac{2}{3} - \frac{3}{5} = \frac{1}{15} > 0$, for all sufficiently large $N$ the right-hand side exceeds $\frac{3}{5}\log_2 N$, so $\prod_{\ell < p \le 4\ell} p > N^{3/5}$. Thus the stopping index $m$ exists. Because $k_{m-1} \le N^{3/5}$ (with $k_0 = 1$) and $p_m \le 4\ell$, we have $N^{3/5} < k = k_{m-1} p_m \le 4\ell N^{3/5}$.

From $k > N^{3/5}$ we get $r = \lfloor N/k \rfloor < N^{2/5}$. From $k \le 4\ell N^{3/5}$ we get $N/k \ge N^{2/5}/(4\ell) \to \infty$, so $r \ge 1$ eventually. Also $s = \lfloor k/\ell \rfloor \ge N^{3/5}/\ell - 1$, whereas $r + 1 < N^{2/5} + 1$; since $N^{3/5}/\ell = \omega(N^{2/5})$, we have $k > s \ge r + 1$ for all sufficiently large $N$. Finally, every proper divisor $a \mid k$ has $a \le k / p_1 < k / \ell$ (since $p_1 > \ell$), and as $a$ is an integer, $a \le \lfloor k/\ell \rfloor = s$. $\square$

### 2.2. Existence and Polynomial-Time Irreducibility Test for Prime Degree

**Lemma 2.4.** *For every prime $p \ge 2$, a monic polynomial $q(Z) \in \mathbb{F}_2[Z]$ of degree $p$ is irreducible over $\mathbb{F}_2$ if and only if $q(0) = 1$, $q(1) = 1$, and $Z^{2^p} \equiv Z \pmod{q(Z)}$. Moreover, at least one such polynomial exists.*

*Proof.* In $\mathbb{F}_2[Z]$, $Z^{2^p} - Z$ has formal derivative $1$, so it is squarefree. A monic irreducible $h$ of degree $e$ divides $Z^{2^p} - Z$ iff $\mathbb{F}_{2^e}$ embeds in $\mathbb{F}_{2^p}$, iff $e \mid p$. Since $p$ is prime, the irreducible factors of $Z^{2^p} - Z$ are precisely $Z$, $Z + 1$, and all monic irreducibles of degree $p$.
- *Existence:* Since $\deg(Z^{2^p} - Z) = 2^p > 2 = \deg(Z(Z+1))$, $(Z^{2^p} - Z)/(Z(Z+1))$ has an irreducible factor, which must have degree $p$.
- *($\Rightarrow$):* An irreducible $q$ of degree $p \ge 2$ has no root in $\mathbb{F}_2$ (so $q(0) = q(1) = 1$) and divides $Z^{2^p} - Z$.
- *($\Leftarrow$):* If $\deg(q) = p$, $q(0) = q(1) = 1$, and $q \mid (Z^{2^p} - Z)$, then every irreducible factor $h$ of $q$ has degree $\in \{1, p\}$ and is neither $Z$ nor $Z+1$, forcing $\deg(h) = p = \deg(q)$ and $q = h$. $\square$

### 2.3. Tensor-Product Field Construction and $\mathrm{P} \subseteq \mathrm{NP}$ Membership

**Lemma 2.5.** *If $p_1, \dots, p_m$ are pairwise distinct primes and $q_j \in \mathbb{F}_2[Z]$ is irreducible of degree $p_j$, then $K = \bigotimes_{j=1}^m \mathbb{F}_2[Z_j]/(q_j(Z_j))$ is a finite field isomorphic to $\mathbb{F}_{2^k}$ where $k = p_1 \cdots p_m$.*

*Proof.* By induction on $r \in \{1, \dots, m\}$, $K_r := \bigotimes_{j=1}^r \mathbb{F}_2[Z_j]/(q_j(Z_j)) \cong \mathbb{F}_{2^{k_r}}$ ($k_r = p_1 \cdots p_r$). For $r = 1$, $K_1 \cong \mathbb{F}_{2^{p_1}}$. For $r \ge 2$, $K_r \cong K_{r-1}[Z_r]/(q_r(Z_r))$. If $h \in K_{r-1}[Z_r]$ is an irreducible factor of $q_r$ of degree $e \le p_r$ with root $\alpha$, then $\mathbb{F}_2(\alpha) \subseteq K_{r-1}(\alpha) \cong \mathbb{F}_{2^{k_{r-1} e}}$ has degree $p_r$, so $p_r \mid k_{r-1} e$. Since $\gcd(p_r, k_{r-1}) = 1$, $p_r \mid e$, hence $e = p_r$ and $q_r$ is irreducible over $K_{r-1}$. $\square$

**Proposition 2.6 ($L \in \mathrm{P} \subseteq \mathrm{NP}$).** *There is a uniform deterministic polynomial-time algorithm $A$ computing $f_N(x)$ for all $N \ge 0$ and $x \in \{0,1\}^N$. With verifier $V(x, w) = 1 \iff (w = \varepsilon \wedge A(x) = 1)$ and witness bound $W(N) = 0$, $x \in L \iff \exists w\, (|w| \le W(|x|) \wedge V(x, w) = 1)$, so $L \in \mathrm{P} \subseteq \mathrm{NP}$.*

*Proof.* Given $x \in \{0,1\}^N$: if $N < 4096$, output $0$. Otherwise compute $\ell = \lfloor \lfloor \log_2 N \rfloor / 3 \rfloor$, find all primes in $(\ell, 4\ell]$ by trial division in $O(\ell^2)$ steps, and form $k = p_1 \cdots p_m$ checking $k^5 > N^3$ in $O(\ell \log^2 N)$ time (outputting $0$ on any fallback).

For each of the $m \le 4\ell$ primes $p_j \le 4\ell$, there are $2^{p_j} \le 2^{4\ell} \le N^{4/3}$ monic degree-$p_j$ polynomials. Testing each via Lemma 2.4 computes $Z^{2^{p_j}} \bmod q$ by $p_j$ squarings in $O(p_j^3)$ bit operations, finding $q_1, \dots, q_m$ in $O(m \cdot N^{4/3} \cdot \ell^3) = \mathrm{poly}(N)$ time.

Next, build the multiplication table of $K$ in basis $\mathcal{B}$ ($|\mathcal{B}| = k \le N$): multiplying two basis elements reduces $Z_j^{e_j + e'_j} \bmod q_j$ in each factor and takes the Kronecker product, taking $\mathrm{poly}(N)$ total time; field addition/multiplication then take $O(k)$/$O(k^3)$ bit operations. Each $y_i = \phi_i(x)^{2^{i+1} - 1}$ takes $i$ steps of $u \mapsto u^2 \cdot \phi_i(x)$ ($2i \le 2r$ multiplications). Computing $\mathrm{Sym}_r^t(y_1, \dots, y_r)$ by DP without division ($E_0 = 1_K$, $E_j = 0$ for $1 \le j \le t$; for $i = 1, \dots, r$, update $E_j \leftarrow E_j + y_i E_{j-1}$ for $j = \min(i, t)$ down to $1$) satisfies $E_j = \mathrm{Sym}_i^j(y_1, \dots, y_i)$ by induction on $i$, using $O(rt) = O(N)$ field operations. Output $\pi(E_t)$. Every step is uniform $\mathrm{poly}(N)$, and $x \in L \iff \exists w\, (|w| \le 0 \wedge V(x, w) = 1)$ is immediate. $\square$

---

## 3. Proof That $f_N$ Is an Affine Disperser for Dimension $d(N) + 1$

Throughout Section 3, fix an integer $N \ge N_1$ (from Corollary 2.3), so $k = p_1 \cdots p_m$, $r = \lfloor N/k \rfloor$, $t = \lceil \sqrt{r} \rceil$, $s = \lfloor k/\ell \rfloor$ satisfy $k > s \ge r + 1$, and every proper subfield of $K \cong \mathbb{F}_{2^k}$ has $\mathbb{F}_2$-dimension at most $s$. Identify $K$ with $\mathbb{F}_{2^k}$.

### 3.1. Trace Representation and Subspace Polynomials

**Lemma 3.1 (Trace representation of $\mathbb{F}_2$-linear maps).** *Let $\mathrm{Tr}(z) := \sum_{u=0}^{k-1} z^{2^u}$ be the trace from $\mathbb{F}_{2^k}$ to $\mathbb{F}_2$. For every nontrivial $\mathbb{F}_2$-linear map $\pi : \mathbb{F}_{2^k} \to \mathbb{F}_2$, there exists $\mu \in \mathbb{F}_{2^k} \setminus \{0\}$ such that $\pi(z) = \mathrm{Tr}(\mu z)$ for all $z \in \mathbb{F}_{2^k}$.*

*Proof.* For each $z \in \mathbb{F}_{2^k}$, $\mathrm{Tr}(z)^2 = \sum_{u=0}^{k-1} z^{2^{u+1}} = \mathrm{Tr}(z)$ since $z^{2^k} = z$, so $\mathrm{Tr}(z) \in \mathbb{F}_2$. Moreover $\mathrm{Tr}$ is $\mathbb{F}_2$-linear and not identically zero (since the polynomial $\sum_{u=0}^{k-1} Z^{2^u}$ has degree $2^{k-1} < 2^k$). For each $\mu \in \mathbb{F}_{2^k}$, let $\Lambda_\mu(z) := \mathrm{Tr}(\mu z) \in \mathrm{Hom}_{\mathbb{F}_2}(\mathbb{F}_{2^k}, \mathbb{F}_2)$. The map $\mu \mapsto \Lambda_\mu$ is $\mathbb{F}_2$-linear and injective: if $\mu \ne 0$, pick $y$ with $\mathrm{Tr}(y) = 1$ and set $z = y/\mu$, giving $\Lambda_\mu(z) = 1 \ne 0$. Since $|\mathbb{F}_{2^k}| = 2^k = |\mathrm{Hom}_{\mathbb{F}_2}(\mathbb{F}_{2^k}, \mathbb{F}_2)|$, the map $\mu \mapsto \Lambda_\mu$ is bijective. As $\pi \ne 0$, its preimage $\mu$ is nonzero. $\square$

A polynomial $P(X) \in \mathbb{F}_{2^k}[X]$ is **linearized** (over $\mathbb{F}_2$) if every term with nonzero coefficient has the form $a_j X^{2^j}$. Over $\mathbb{F}_{2^k}$ (characteristic $2$), every linearized polynomial induces an $\mathbb{F}_2$-linear map $\mathbb{F}_{2^k} \to \mathbb{F}_{2^k}$.

**Lemma 3.2 (Kernel-subspace and image-subspace polynomials).** *Let $V \subseteq \mathbb{F}_{2^k}$ be an $\mathbb{F}_2$-linear subspace of dimension $d \in \{0, 1, \dots, k\}$.*
1. *The polynomial $P_V(X) := \prod_{\alpha \in V} (X - \alpha)$ is monic, linearized of degree $2^d$, and its set of roots in $\mathbb{F}_{2^k}$ is $V$.*
2. *There exists a monic linearized polynomial $Q_V(X) = \sum_{j=0}^{k-d} a_j X^{2^j} \in \mathbb{F}_{2^k}[X]$ of degree $2^{k-d}$ (with $a_{k-d} = 1$) whose image $\{Q_V(x) : x \in \mathbb{F}_{2^k}\}$ equals $V$, and whose kernel has size $2^{k-d}$.*

*Proof.* (1) We induct on $d$. For $d = 0$, $P_{\{0\}}(X) = X$ is monic linearized of degree $1$. For $d \ge 1$, write $V = V' \oplus \mathbb{F}_2 v$ with $\dim V' = d - 1$ and $v \notin V'$. By induction $P_{V'}$ is monic linearized of degree $2^{d-1}$, so $P_{V'}$ is additive on $\mathbb{F}_{2^k}[X]$:
$$P_V(X) = \prod_{\alpha \in V'} (X - \alpha) \prod_{\alpha \in V'} (X - v - \alpha) = P_{V'}(X) \cdot P_{V'}(X - v) = P_{V'}(X)\bigl(P_{V'}(X) - P_{V'}(v)\bigr) = P_{V'}(X)^2 - P_{V'}(v) P_{V'}(X).$$
In characteristic $2$, the square of a linearized polynomial is linearized, so $P_V$ is monic linearized of degree $2^d$, and its roots are $V$.

(2) Let $U := P_V(\mathbb{F}_{2^k}) \subseteq \mathbb{F}_{2^k}$. Since $P_V$ is $\mathbb{F}_2$-linear with kernel $V$ of dimension $d$, $U$ is an $\mathbb{F}_2$-linear subspace of dimension $k - d$. Set $Q_V(X) := P_U(X)$. By (1), $Q_V$ is monic linearized of degree $2^{k-d}$ with kernel $U$ of size $2^{k-d}$. Notice that $Q_V(P_V(X))$ is a monic polynomial of degree $2^{k-d} \cdot 2^d = 2^k$ that vanishes on every $x \in \mathbb{F}_{2^k}$ (since $P_V(x) \in U = \ker Q_V$). Because $\prod_{\gamma \in \mathbb{F}_{2^k}} (X - \gamma) = X^{2^k} - X$, we have the polynomial identity $Q_V(P_V(X)) = X^{2^k} - X$. Composing on the left with $P_V$ and using that $P_V$ is linearized over $\mathbb{F}_{2^k}$ (so $a_j^{2^k} = a_j$ for all coefficients of $P_V$, whence $P_V(X^{2^k} - X) = P_V(X)^{2^k} - P_V(X)$), we obtain
$$P_V(Q_V(P_V(X))) = P_V(X)^{2^k} - P_V(X).$$
Set $g(Y) := P_V(Q_V(Y)) - (Y^{2^k} - Y) \in \mathbb{F}_{2^k}[Y]$. Then $g(P_V(X)) = 0$ in $\mathbb{F}_{2^k}[X]$. Since $\deg(P_V) = 2^d \ge 1$, this forces $g(Y) = 0$, i.e., $P_V(Q_V(Y)) = Y^{2^k} - Y$. Evaluating at any $y \in \mathbb{F}_{2^k}$ gives $P_V(Q_V(y)) = 0$, so $Q_V(y) \in \ker(P_V) = V$. Thus $Q_V(\mathbb{F}_{2^k}) \subseteq V$. Since $\dim Q_V(\mathbb{F}_{2^k}) = k - \dim(\ker Q_V) = k - (k - d) = d = \dim V$, we conclude $Q_V(\mathbb{F}_{2^k}) = V$. $\square$

### 3.2. Main Structural Lemma for Composite-Degree Fields

Index the coefficients of $Q_V(X) = \sum_{j=0}^{k-1} a_j X^{2^j}$ by $\mathbb{Z}_k = \mathbb{Z}/k\mathbb{Z}$, where $a_{k-d} = 1$ and $a_{k-d+1} = \dots = a_{k-1} = 0$. Write $S(Q_V) := \{j \in \mathbb{Z}_k : a_j \ne 0\}$.

**Lemma 3.3 (Zero-run structural lemma).** *Let $V \subseteq \mathbb{F}_{2^k}$ be an $\mathbb{F}_2$-linear subspace of dimension $d > s$ (where every proper subfield of $\mathbb{F}_{2^k}$ has dimension at most $s$), and let $Q_V(X) = \sum_{j=0}^{k-1} a_j X^{2^j}$ be its image-subspace polynomial from Lemma 3.2(2). Then:*
1. *$a_0 \ne 0$, $a_{k-d} = 1$, and $a_j = 0$ for all $j \in \{k-d+1, \dots, k-1\}$.*
2. *For every integer $u \in \{1, 2, \dots, k-d\}$, the window $\{u, u+1, \dots, u+d-2\} \pmod k$ of $d - 1$ consecutive indices in $\mathbb{Z}_k$ contains at least one index $j$ with $a_j \ne 0$. (Equivalently, $\{k-d+1, \dots, k-1\}$ is the unique run of $d - 1$ consecutive zeros of $(a_j)_{j \in \mathbb{Z}_k}$.)*

*Proof.* For any integer $h$, reducing $Q_V(X)^{2^h}$ modulo $X^{2^k} - X$ uses $X^{2^k} \equiv X$ and $(a_j X^{2^j})^{2^h} = a_j^{2^h} X^{2^{(j+h) \bmod k}}$, giving the linearized polynomial
$$Q^{(h)}(X) := Q_V(X)^{2^h} \bmod (X^{2^k} - X) = \sum_{j=0}^{k-1} a_{(j-h) \bmod k}^{2^h} X^{2^j}.$$
Note that $Q^{(h)}(x) = Q_V(x)^{2^h}$ for every $x \in \mathbb{F}_{2^k}$. In particular, $Q^{(h)}$ vanishes on all $2^{k-d}$ elements of $\ker Q_V$.

To see $a_0 \ne 0$: if $d = k$, then $a_0 = a_{k-d} = 1 \ne 0$ immediately; assume $d < k$, so $k - d - 1 \ge 0$. If $a_0 = 0$, then $a_{k-d+1} = \dots = a_{k-1} = a_0 = 0$, so setting $h = k - 1$ makes $Q^{(k-1)}(X)$ have zero coefficients at $j = k-d, \dots, k-1$, giving $\deg(Q^{(k-1)}) \le 2^{k-d-1}$. Yet $Q^{(k-1)}$ is nonzero (its $X^{2^{k-d-1}}$ coefficient is $a_{k-d}^{2^{k-1}} = 1$) and vanishes on $\ker Q_V$ of size $2^{k-d} > 2^{k-d-1}$, a contradiction. Thus $a_0 \ne 0$, proving (1).

For (2), suppose for contradiction that for some $u \in \{1, \dots, k-d\}$, $a_j = 0$ for all $j \in \{u, \dots, u+d-2\} \pmod k$. Set $h := (k - d + 1 - u) \bmod k$. Because $1 \le u \le k - d$, we have $1 \le h \le k - d < k$. In $Q^{(h)}(X)$, for every $j \in \{k-d+1, \dots, k-1\}$, $(j - h) \bmod k$ lies in $\{u, \dots, u+d-2\} \pmod k$, so the coefficient of $X^{2^j}$ in $Q^{(h)}$ is $0$. Thus $\deg(Q^{(h)}) \le 2^{k-d}$, and $Q^{(h)}$ vanishes on all $2^{k-d}$ roots of $Q_V$. Let $c \in \mathbb{F}_{2^k}$ be the coefficient of $X^{2^{k-d}}$ in $Q^{(h)}(X)$ (note $c \ne 0$, else $\deg(Q^{(h)}) \le 2^{k-d-1}$ with $2^{k-d}$ roots, impossible since $Q^{(h)} \ne 0$). Then $Q^{(h)}(X) - c Q_V(X)$ has degree at most $2^{k-d-1}$ and vanishes on all $2^{k-d}$ elements of $\ker Q_V$, so $Q^{(h)}(X) = c Q_V(X)$ identically.

Evaluating at every $x \in \mathbb{F}_{2^k}$ gives $Q_V(x)^{2^h} = c Q_V(x)$. Since $Q_V(\mathbb{F}_{2^k}) = V$, every $y \in V$ satisfies $y^{2^h} = c y$. Pick any nonzero $\beta \in V$ (possible since $d > s \ge 1$). Then $\beta^{2^h} = c \beta$, so $c = \beta^{2^h - 1}$. Hence for every $y \in V$,
$$\left(\frac{y}{\beta}\right)^{2^h} = \frac{y^{2^h}}{\beta^{2^h}} = \frac{c y}{c \beta} = \frac{y}{\beta}.$$
Therefore $\beta^{-1} V \subseteq \{z \in \mathbb{F}_{2^k} : z^{2^h} = z\} = \mathbb{F}_{2^{\gcd(h, k)}}$. Because $1 \le h < k$, $\gcd(h, k) < k$ is a proper divisor of $k$. By Corollary 2.3(3), $\dim_{\mathbb{F}_2}(\mathbb{F}_{2^{\gcd(h, k)}}) = \gcd(h, k) \le s < d = \dim(\beta^{-1} V)$, a contradiction. $\square$

### 3.3. Moore Determinants as Finite Differences

**Lemma 3.4 (Finite difference of $x^{2^e - 1}$).** *Let $e \ge 1$ and $a, u_0, \dots, u_{e-1} \in \mathbb{F}_{2^k}$. Then*
$$\sum_{c \in \mathbb{F}_2^e} \left(a + \sum_{\ell=0}^{e-1} c_\ell u_\ell\right)^{2^e - 1} = \sum_{\sigma \in S_e} \prod_{m=0}^{e-1} u_{\sigma(m)}^{2^m} = \det\!\left(u_\ell^{2^m}\right)_{0 \le \ell, m < e},$$
*where the determinant and permanent coincide over $\mathbb{F}_{2^k}$ (characteristic $2$).*

*Proof.* Write $2^e - 1 = \sum_{m=0}^{e-1} 2^m$. Since squaring is additive in characteristic $2$,
$$\left(a + \sum_{\ell=0}^{e-1} c_\ell u_\ell\right)^{2^e - 1} = \prod_{m=0}^{e-1} \left(a^{2^m} + \sum_{\ell=0}^{e-1} c_\ell u_\ell^{2^m}\right).$$
Expanding the product yields monomials in $(c_0, \dots, c_{e-1})$ of total degree at most $e$. For any $T \subsetneq \{0, \dots, e-1\}$, $\sum_{c \in \mathbb{F}_2^e} \prod_{\ell \in T} c_\ell = 2^{e - |T|} = 0$ in $\mathbb{F}_{2^k}$, while $\sum_{c \in \mathbb{F}_2^e} \prod_{\ell=0}^{e-1} c_\ell = 1$. Thus only terms selecting each $c_\ell$ from a distinct factor $m$ survive, corresponding bijectively to $\sigma \in S_e$, giving $\sum_{\sigma \in S_e} \prod_{m=0}^{e-1} u_{\sigma(m)}^{2^m}$. $\square$

**Lemma 3.5 (Monomial expansion of products of Moore permanents).** *Let $\mu \in \mathbb{F}_{2^k} \setminus \{0\}$, $t \ge 1$, and for each $q \in \{1, \dots, t\}$ let $e_q \ge 1$ and $Q_q(w) = \sum_{j \in \mathbb{Z}_k} a_{q, j} w^{2^j}$ be a linearized polynomial over $\mathbb{F}_{2^k}$. Consider the polynomial in $E = \sum_{q=1}^t e_q$ formal variables $\{W_{q, \ell} : 1 \le q \le t,\; 0 \le \ell < e_q\}$:*
$$F(W) := \mathrm{Tr}\!\left(\mu \prod_{q=1}^t \det\!\left(Q_q(W_{q, \ell})^{2^m}\right)_{0 \le \ell, m < e_q}\right) \bmod \bigl\langle W_{q, \ell}^{2^k} - W_{q, \ell} \bigr\rangle.$$
*For any choice of ordered tuples $B_q = (b_{q, 0}, \dots, b_{q, e_q - 1}) \in \mathbb{Z}_k^{e_q}$ ($1 \le q \le t$), the coefficient of the monomial $M = \prod_{q=1}^t \prod_{\ell=0}^{e_q - 1} W_{q, \ell}^{2^{b_{q, \ell}}}$ in $F(W)$ is*
$$c_M = \sum_{u = 0}^{k-1} \mu^{2^u} \prod_{q=1}^t \mathrm{Perm}\!\left(M_q(B_q - u)\right)^{2^u},$$
*where $M_q(B_q - u)$ is the $e_q \times e_q$ matrix with $(v, w)$-entry $a_{q, (b_{q, w} - u - v) \bmod k}^{2^v}$ for $0 \le v, w < e_q$.*

*Proof.* Expanding $Q_q(W_{q, \ell})^{2^m} \equiv \sum_{r \in \mathbb{Z}_k} a_{q, r - m}^{2^m} W_{q, \ell}^{2^r} \pmod{W_{q, \ell}^{2^k} - W_{q, \ell}}$ gives
$$\det\!\left(Q_q(W_{q, \ell})^{2^m}\right) \equiv \sum_{\tau : \{0,\dots,e_q-1\} \to \mathbb{Z}_k} \left(\sum_{\sigma \in S_{e_q}} \prod_{m=0}^{e_q - 1} a_{q, \tau(\sigma(m)) - m}^{2^m}\right) \prod_{\ell=0}^{e_q - 1} W_{q, \ell}^{2^{\tau(\ell)}}.$$
Because all $W_{q, \ell}$ are distinct with degree $< 2^k$, multiplying across $q = 1, \dots, t$ and applying $\mathrm{Tr}(\mu \cdot) = \sum_{u=0}^{k-1} \mu^{2^u} (\cdot)^{2^u}$ shifts each exponent $2^{\tau_q(\ell)}$ to $2^{(\tau_q(\ell) + u) \bmod k}$. Collecting the coefficient of $M$ requires $\tau_q(\ell) = (b_{q, \ell} - u) \bmod k$, giving
$$c_M = \sum_{u=0}^{k-1} \mu^{2^u} \prod_{q=1}^t \left(\sum_{\sigma \in S_{e_q}} \prod_{v=0}^{e_q - 1} a_{q, (b_{q, \sigma(v)} - u - v) \bmod k}^{2^v}\right)^{2^u} = \sum_{u=0}^{k-1} \mu^{2^u} \prod_{q=1}^t \mathrm{Perm}\!\left(M_q(B_q - u)\right)^{2^u}. \qquad \square$$

### 3.4. Explicit Shift-Covering Lemma

**Lemma 3.6 (Single-factor interval covering).** *Let $k \ge d > e \ge 2$ be integers, and let $S \subseteq \mathbb{Z}_k$ satisfy:*
- *$0 \in S$, $k - d \in S$, and $S \cap \{k - d + 1, \dots, k - 1\} = \emptyset$;*
- *for every $u \in \{1, \dots, k - d\}$, the window $\{u, u+1, \dots, u+d-2\} \pmod k$ meets $S$.*

*Then for every $U \in \{1, 2, \dots, k - 1\}$, there exists an ordered tuple $B = (b_0, b_1, \dots, b_{e-1}) \in \mathbb{Z}_k^e$ of $e$ pairwise distinct elements such that:*
1. *The $e \times e$ indicator matrix $M(B)$ with $(v, w)$-entry $\mathbf{1}[(b_w - v) \bmod k \in S]$ is either upper triangular or lower triangular with all diagonal entries equal to $1$ (hence $\mathrm{Perm}(M_q(B)) \ne 0$ whenever $S = S(Q_q)$).*
2. *For every integer $u \in \{U, U + 1, \dots, \min(k - 1, U + d - e - 1)\}$, the shifted matrix $M(B - u)$ has an all-zero column (hence $\mathrm{Perm}(M_q(B - u)) = 0$).*

*Proof.* Set $m := k - d \ge 0$ and $c := U - 1 \in \{0, 1, \dots, k - 2\}$. For any $b \in \mathbb{Z}_k$, column $b$ of $M(B - u)$ is all-zero whenever $(b - u - v) \bmod k \in \{m + 1, \dots, k - 1\}$ for all $v \in \{0, \dots, e - 1\}$, i.e., for every $u$ in the cyclic interval
$$I(b) := \{(b + 1) \bmod k,\; (b + 2) \bmod k,\; \dots,\; (b + d - e) \bmod k\}$$
of length $d - e$. In particular, $I(c)$ contains $\{U, U + 1, \dots, \min(k - 1, U + d - e - 1)\}$.

Let $H := \{v \in \{0, \dots, e - 1\} : (c - v) \bmod k \in S\}$.

**Case 1: $H \ne \emptyset$.** Let $v^* := \max H$.
- If $c \in \{0, \dots, e - 1\}$, set $B := (0, 1, \dots, e - 1)$. For $w = v$, $(b_w - v) \bmod k = 0 \in S$. For $w < v$, $(b_w - v) \bmod k = k - (v - w) \in \{k - e + 1, \dots, k - 1\} \subseteq \{m + 1, \dots, k - 1\}$, disjoint from $S$. Thus $M(B)$ is upper triangular with all-1 diagonal, and $c \in B$ kills $I(c)$.
- If $c \notin \{0, \dots, e - 1\}$, set $b_{v^*} := c$ and $b_w := w$ for $w \ne v^*$. The entries of $B$ are pairwise distinct. On the diagonal, $b_w - w = 0 \in S$ ($w \ne v^*$) and $(c - v^*) \bmod k \in S$. Below the diagonal ($v > w$): if $w \ne v^*$ then $(w - v) \bmod k \in \{k - e + 1, \dots, k - 1\} \notin S$; if $w = v^*$ then $(c - v) \bmod k \notin S$ by maximality of $v^*$. Thus $M(B)$ is upper triangular with all-1 diagonal, and $c \in B$ kills $I(c)$.

**Case 2: $H = \emptyset$.** Since $0 \in S$ and $H = \emptyset$, we have $c \ge e$, so $c - e + 1 \ge 1$ and $\{c - e + 1, \dots, c\} \subseteq \{1, \dots, k - 2\}$ is disjoint from $S$ (no wrap-around modulo $k$).
- **Subcase 2a: $c \ge m + 1$.** Since $m \in S$ and $H = \emptyset$, we must have $c - e + 1 > m$, i.e., $c \ge m + e$, so $U = c + 1 \ge m + e + 1$. Set $B := (0, m + 1, m + 2, \dots, m + e - 1)$. Since $e < d$, $0 < m + 1 < \dots < m + e - 1 < k$, so $B$ has $e$ distinct elements. On the diagonal: $b_0 = 0 \in S$ and $b_v - v = m \in S$ ($v \ge 1$). Above the diagonal ($w > v$, so $w \ge 1$): $b_w - v = m + w - v \in \{m + 1, \dots, m + e - 1\} \notin S$. Thus $M(B)$ is lower triangular with all-1 diagonal, and $b_{e-1} = m + e - 1$ kills $I(m + e - 1) = \{m + e, \dots, k - 1\} \supseteq \{U, \dots, k - 1\}$.
- **Subcase 2b: $c \le m$.** Since $0, m \in S$ and $H = \emptyset$, we have $e \le c \le m - 1$. Let $z \in \{0, \dots, c - e\}$ be the largest element of $S$ strictly less than $c - e + 1$, and $z_{\mathrm{next}} \in \{c + 1, \dots, m\}$ the smallest element of $S$ strictly greater than $c$. Then $\{z + 1, \dots, z_{\mathrm{next}} - 1\} \subseteq \{1, \dots, m - 1\}$ is disjoint from $S$. By the second hypothesis on $S$, $z_{\mathrm{next}} - z - 1 \le d - 2$, i.e., $z_{\mathrm{next}} \le z + d - 1$.

  Set $B := (z_{\mathrm{next}}, z + 1, z + 2, \dots, z + e - 1)$. Since $z + e - 1 < c < z_{\mathrm{next}} \le m < k$, $B$ has $e$ distinct entries. On the diagonal: $b_0 = z_{\mathrm{next}} \in S$ and $b_v - v = z \in S$ ($v \ge 1$). Above the diagonal ($w > v$, so $w \ge 1$): $b_w - v = z + w - v \in \{z + 1, \dots, z + e - 1\} \notin S$. Thus $M(B)$ is lower triangular with all-1 diagonal.

  Finally, because $e \ge 2$, the columns $b_w = z + w$ ($1 \le w \le e - 1$) kill $\bigcup_{w=1}^{e-1} I(z + w) \supseteq \{z + 2, \dots, z + d - 1\}$ (note $z + d - 1 \le c - e + d - 1 < m + d - 1 = k - 1$, no wrap-around). Since $z + 2 \le z + e \le c < U \le z_{\mathrm{next}} \le z + d - 1$, this kills $\{U, \dots, z_{\mathrm{next}}\}$. Column $b_0 = z_{\mathrm{next}}$ kills $I(z_{\mathrm{next}}) \supseteq \{z_{\mathrm{next}} + 1, \dots, \min(k - 1, z_{\mathrm{next}} + d - e)\}$. Since $z_{\mathrm{next}} \ge U$, the union kills $\{U, \dots, \min(k - 1, U + d - e - 1)\}$. $\square$

**Corollary 3.7 (Multi-factor nonvanishing).** *Let $V_1, \dots, V_t \subseteq \mathbb{F}_{2^k}$ be $\mathbb{F}_2$-linear subspaces of dimensions $d_1, \dots, d_t$, and let $e_1, \dots, e_t \ge 2$ be integers such that $d_q > \max(e_q, s)$ for all $q = 1, \dots, t$ and $\sum_{q=1}^t (d_q - e_q) \ge k - 1$. Let $Q_q$ be the image-subspace polynomial of $V_q$ and $\mu \in \mathbb{F}_{2^k} \setminus \{0\}$. Then there exist values $w_{q, \ell} \in \mathbb{F}_{2^k}$ ($1 \le q \le t$, $0 \le \ell < e_q$) such that*
$$\mathrm{Tr}\!\left(\mu \prod_{q=1}^t \det\!\left(Q_q(w_{q, \ell})^{2^m}\right)_{0 \le \ell, m < e_q}\right) \ne 0.$$

*Proof.* Set $U_1 := 1$ and $U_{q+1} := \min(k, U_q + d_q - e_q)$ for $q = 1, \dots, t$. Since $\sum_{q=1}^t (d_q - e_q) \ge k - 1$, we have $U_{t+1} = k$. For each $q$: if $U_q < k$, apply Lemma 3.6 to $S(Q_q)$ (valid by Lemma 3.3, including $d_q = k$) with target $U_q$ to obtain $B_q$ killing $\{U_q, \dots, U_{q+1} - 1\}$; if $U_q = k$, set $B_q = (0, 1, \dots, e_q - 1)$ (upper triangular with all-1 diagonal). By Lemma 3.5, the coefficient $c_M$ of $M = \prod_{q, \ell} W_{q, \ell}^{2^{b_{q, \ell}}}$ in $F(W)$ has:
- for $u = 0$: every $M_q(B_q)$ is triangular with nonzero diagonal entries, so $\mu \prod_{q=1}^t \mathrm{Perm}(M_q(B_q)) \ne 0$;
- for every $u \in \{1, \dots, k - 1\}$: there is a unique $q$ with $U_q \le u < U_{q+1}$, for which $M_q(B_q - u)$ has an all-zero column, so $\mathrm{Perm}(M_q(B_q - u)) = 0$.

Hence $c_M \ne 0$, so $F(W)$ is a nonzero reduced polynomial of degree $< 2^k$ in each variable. By induction on the number of variables (a nonzero univariate polynomial of degree $< 2^k$ cannot vanish on all of $\mathbb{F}_{2^k}$), there exist $w_{q, \ell} \in \mathbb{F}_{2^k}$ with $F(w) \ne 0$. $\square$

### 3.5. Top-Down Chunking and the Affine Disperser Threshold

**Theorem 3.8 (Affine disperser bound for $f_N$).** *For every integer $N \ge N_1$, define*
$$d(N) := (N - rk) + r \cdot \max(r + 1, s) + r(r + 1) + kt + \left\lfloor \frac{kr}{t} \right\rfloor.$$
*Then $f_N$ is a $(d(N) + 1)$-affine disperser: for every affine subspace $A \subseteq \mathbb{F}_2^N$ of dimension $\dim(A) \ge d(N) + 1$, $f_N$ is nonconstant on $A$.*

*Proof.* Let $A \subseteq \mathbb{F}_2^N$ have $\dim(A) \ge d(N) + 1$. Since $\dim(\ker \phi) = N - rk$, the affine subspace $B := \phi(A) \subseteq K^r$ satisfies
$$\dim(B) \ge \dim(A) - (N - rk) \ge r \cdot \max(r + 1, s) + r(r + 1) + kt + \left\lfloor \frac{kr}{t} \right\rfloor + 1.$$
Fix $a^{(0)} \in B$ and let $W = B - a^{(0)} \subseteq K^r$. Perform a top-down pass for $i = r, r - 1, \dots, 1$, maintaining a linear subspace $W_{\mathrm{curr}} \subseteq W$ (initially $W$) and a current chunk $C$ of heavy blocks (initially $\emptyset$).

At step $i$: all blocks $> i$ are $0$ on $W_{\mathrm{curr}}$. Let $L_i := \mathrm{proj}_i(W_{\mathrm{curr}}) \subseteq K$ and $d_i := \dim_{\mathbb{F}_2}(L_i)$.
- If $d_i \le \max(r + 1, s)$: set $W_{\mathrm{curr}} \leftarrow \{w \in W_{\mathrm{curr}} : w_i = 0\}$ (dropping $\dim(W_{\mathrm{curr}})$ by $d_i \le \max(r + 1, s)$).
- If $d_i > \max(r + 1, s)$: record $(i, L_i, W_{\mathrm{curr}})$ in $C$ and set $W_{\mathrm{curr}} \leftarrow \{w \in W_{\mathrm{curr}} : w_i = 0\}$ (dropping $\dim$ by $d_i$). Whenever $|C| = t$:
  - If $\sum_{j \in C} (d_j - (j + 1)) \ge k - 1$: **halt** and output $I := C$.
  - Otherwise, $\sum_{j \in C} d_j < k + \sum_{j \in C} (j + 1)$; reset $C \leftarrow \emptyset$ and continue.

The pass **must halt** with a valid chunk $I$: otherwise $\dim(W)$ would be the sum of drops from (i) at most $r$ light blocks ($\le r \max(r+1, s)$), (ii) at most $\lfloor r/t \rfloor$ discarded full chunks (the $k$-terms sum to $\le \lfloor r/t \rfloor k \le \lfloor kr/t \rfloor$, and the $(j+1)$-terms sum to $\le \sum_{j=1}^r (j + 1) \le r(r + 1)$), and (iii) at most $t - 1$ heavy blocks in the final incomplete chunk ($\le (t - 1)k < kt$). Thus
$$\dim(W) < r \max(r + 1, s) + r(r + 1) + \left\lfloor \frac{kr}{t} \right\rfloor + kt,$$
contradicting the lower bound on $\dim(B) = \dim(W)$.

Thus the pass halts with $I = \{i_1 < i_2 < \dots < i_t\}$ such that:
1. $d_{i_q} > \max(r + 1, s) \ge \max(i_q + 1, s)$ for every $q \in \{1, \dots, t\}$, and $\sum_{q=1}^t (d_{i_q} - (i_q + 1)) \ge k - 1$.
2. Letting $W^{(q)} \subseteq W$ be the snapshot of $W_{\mathrm{curr}}$ when $i_q$ was processed, every $v \in W^{(q)}$ satisfies $v_j = 0$ for **all** $j > i_q$, and $\mathrm{proj}_{i_q}(W^{(q)}) = L_{i_q}$.

Choose an $\mathbb{F}_2$-linear section $\psi_q : L_{i_q} \to W^{(q)}$ (so $\mathrm{proj}_{i_q}(\psi_q(z)) = z$). Set $e_q := i_q + 1 \ge 2$ and $E := \sum_{q=1}^t e_q$. By Lemma 3.1, $\pi(z) = \mathrm{Tr}(\mu z)$ for some $\mu \in \mathbb{F}_{2^k} \setminus \{0\}$. By Corollary 3.7 applied to $V_q = L_{i_q}$ and $e_q$, choose $w_{q, \ell} \in \mathbb{F}_{2^k}$ ($1 \le q \le t$, $0 \le \ell < e_q$) with
$$\mathrm{Tr}\!\left(\mu \prod_{q=1}^t \det\!\left(Q_{L_{i_q}}(w_{q, \ell})^{2^m}\right)_{0 \le \ell, m < e_q}\right) \ne 0.$$
Define $v^{(q, \ell)} := \psi_q(Q_{L_{i_q}}(w_{q, \ell})) \in W^{(q)}$ and the $E$-dimensional cube map
$$\gamma(c) := a^{(0)} + \sum_{q=1}^t \sum_{\ell=0}^{e_q - 1} c_{q, \ell} v^{(q, \ell)} \in B, \qquad c = (c^{(1)}, \dots, c^{(t)}) \in \mathbb{F}_2^E,$$
where $c^{(q)} = (c_{q, 0}, \dots, c_{q, e_q - 1}) \in \mathbb{F}_2^{e_q}$. Let $\Delta_E g := \sum_{c \in \mathbb{F}_2^E} g(\gamma(c))$. For every $j \in \{1, \dots, r\}$, $\gamma(c)_j$ is affine in $c$, so $y_j(\gamma(c)) = \prod_{m=0}^j \gamma(c)_j^{2^m}$ has total degree at most $j + 1$ in $c$. We evaluate $\Delta_E(\prod_{j \in J} y_j(\gamma(c)))$ for each $t$-subset $J = \{j_1 < \dots < j_t\} \subseteq \{1, \dots, r\}$:
- **Case $J \ne I$ with $j_q \le i_q$ for all $q$:** At least one inequality is strict, so $\sum_{j \in J} (j + 1) < \sum_{q=1}^t (i_q + 1) = E$. Hence $\prod_{j \in J} y_j(\gamma(c))$ has total degree $< E$ in $c$, so $\Delta_E(\prod_{j \in J} y_j(\gamma(c))) = 0$.
- **Case $J \ne I$ with some $j_q > i_q$:** Let $m \in \{1, \dots, t\}$ be the **smallest** index with $j_m > i_m$, and set $E_m := \sum_{p=1}^m e_p$. For every $j \in J$ with $j > i_m$ and every $p \le m$, we have $i_p \le i_m < j$, so every $v \in W^{(p)}$ has $v_j = 0$; thus $y_j(\gamma(c))$ does not depend on $(c^{(1)}, \dots, c^{(m)})$. Only factors $y_j(\gamma(c))$ with $j \in J$ and $j \le i_m$ can depend on $(c^{(1)}, \dots, c^{(m)})$. Since $j_m > i_m$, all such $j$ lie in $\{j_1, \dots, j_{m-1}\}$, and by minimality of $m$, $j_p \le i_p$ for all $p < m$. Holding $(c^{(m+1)}, \dots, c^{(t)})$ fixed, the total degree of $\prod_{j \in J} y_j(\gamma(c))$ in $(c^{(1)}, \dots, c^{(m)})$ is at most $\sum_{p=1}^{m-1} (j_p + 1) \le \sum_{p=1}^{m-1} (i_p + 1) < E_m$. Summing over $(c^{(1)}, \dots, c^{(m)}) \in \mathbb{F}_2^{E_m}$ already gives $0$, so $\Delta_E(\prod_{j \in J} y_j(\gamma(c))) = 0$.
- **Case $J = I$:** Sum over $c^{(1)}, c^{(2)}, \dots, c^{(t)}$ in order. Because every $v \in W^{(1)}$ has $v_j = 0$ for all $j > i_1$, only $y_{i_1}(\gamma(c))$ depends on $c^{(1)}$. Holding $(c^{(2)}, \dots, c^{(t)})$ fixed, Lemma 3.4 gives $\sum_{c^{(1)} \in \mathbb{F}_2^{e_1}} y_{i_1}(\gamma(c)) = \det(Q_{L_{i_1}}(w_{1, \ell})^{2^m})_{0 \le \ell, m < e_1}$, which is **independent** of $(c^{(2)}, \dots, c^{(t)})$. Inductively, at step $q$ only $y_{i_q}(\gamma(c))$ depends on $c^{(q)}$, yielding
  $$\Delta_E\!\left(\prod_{q=1}^t y_{i_q}(\gamma(c))\right) = \prod_{q=1}^t \det\!\left(Q_{L_{i_q}}(w_{q, \ell})^{2^m}\right)_{0 \le \ell, m < e_q}.$$

Applying $\mathrm{Tr}(\mu \cdot)$ gives $\Delta_E(f_N \circ \phi^{-1}) = \mathrm{Tr}(\mu \prod_{q=1}^t \det(Q_{L_{i_q}}(w_{q, \ell})^{2^m})) \ne 0$. Since the sum over $2^E$ points in $\mathbb{F}_2$ of a constant function is $0$, $f_N$ is nonconstant on $A$. $\square$

---

## 4. The $4N - 9D$ Gate-Elimination Lower Bound in the Full $B_2$ Model

### 4.1. Circuit Model and Initial Folding

We work in the pinned Li–Yang full $B_2$ model: a circuit $C$ on $N$ inputs $x_1, \dots, x_N$ is an acyclic directed graph with $N$ input vertices (indegree $0$, costing $0$), optional constant vertices $0, 1$ (costing $0$), and $|C|$ gates (each of ordered indegree $2$, labelled by one of the $16$ binary Boolean operations $B_2$, with unrestricted fan-out and depth, each costing $1$, including constant or unary gates), with one designated output vertex (or input/constant) computing $f : \mathbb{F}_2^N \to \mathbb{F}_2$ exactly on every input.

The $16$ operations of $B_2$ partition into: $2$ constant operations, $4$ unary operations (projections and negated projections), $2$ **affine** (XOR-type) operations $u \oplus v \oplus c$, and $8$ **non-affine** (AND-type) operations $(u \oplus a)(v \oplus b) \oplus c$ ($a, b, c \in \{0,1\}$).

**Folding constants and unary gates.** Given any $B_2$-circuit $C$ computing $f$, process its gates in topological order, replacing each constant gate by its constant value and each unary gate (or gate with repeated input pins computing a constant or unary function of that pin) by the corresponding constant or literal (wire or negated wire) in all downstream gates and the output. Absorbing input negations into downstream binary operations preserves the $10$ genuinely binary operations (affine stays affine, non-affine stays non-affine) and produces an acyclic circuit with $|G| \le |C|$ genuinely binary gates and an output **literal** $\mathrm{out}$ (a constant $0/1$, or a wire or negated wire) computing $f$ identically.

### 4.2. Zero-Locus Fair Semi-Circuit States

Let $f : \mathbb{F}_2^N \to \mathbb{F}_2$ be a $D$-affine disperser (nonconstant on every affine subspace of $\mathbb{F}_2^N$ of dimension $\ge D$). A **valid state** $S = (P, U, \mathcal{Q}, A, E, G, \mathrm{out}, \phi)$ for $f$ consists of:

1. **Parameters and zero-locus pairs.** A finite set of **parameters** $P$, partitioned into **unpaired parameters** $U \subseteq P$ and $q = |\mathcal{Q}|$ pairwise disjoint **zero-locus pairs** $\mathcal{Q} = \{(\{p_i, r_i\}, (b_{p_i}, b_{r_i}))\}_{i=1}^q$ with $b_{p_i}, b_{r_i} \in \{0,1\}$. The **zero-locus** is
   $$\mathcal{L}(S) := \left\{ v \in \mathbb{F}_2^P : (v(p_i) \oplus b_{p_i})(v(r_i) \oplus b_{r_i}) = 0 \text{ for all } i = 1, \dots, q \right\}.$$
   The **effective affine dimension** is $a(S) := |U| + q = |P| - q$.
2. **Injective affine parameter map.** An **injective affine map** $\phi : \mathbb{F}_2^P \to \mathbb{F}_2^N$ (meaning $\phi(v) = M v + v_0$ with $\ker M = \{0\}$).
3. **Fair 3-term affine system.** A finite set $A$ of **auxiliary wires** (disjoint from $P$) and a finite set $E$ of **affine equations** over $\mathbb{F}_2$, each of the form $\bigoplus_{w \in T_e} w = c_e$ with $T_e \subseteq P \cup A$, $|T_e| \le 3$, and $c_e \in \{0, 1\}$. **Fairness** requires $|E| = |A|$ and that the $|E| \times |A|$ incidence matrix $M_{E, A}$ over $\mathbb{F}_2$ is **invertible**. Consequently, for every $v \in \mathbb{F}_2^P$, the system $E$ has a **unique** solution $y(v) \in \mathbb{F}_2$ for each $y \in A$, and each $y(v)$ is a uniquely determined affine function of $v \in \mathbb{F}_2^P$:
   $$y(v) = c_y \oplus \bigoplus_{p \in T_y} v(p), \qquad T_y \subseteq P.$$
4. **Acyclic gate layer and correctness.** An acyclic sequence $G$ of genuinely binary $B_2$-gates (each reading two wires from $P \cup A \cup G_{\text{earlier}}$) and an output literal $\mathrm{out}$ (constant, or wire/negated wire in $P \cup A \cup G$) such that for every $v \in \mathcal{L}(S)$, evaluating $A$ via $E$ and then $G$ yields $\mathrm{out}(v) = f(\phi(v))$.

For any parameter $p \in P$, its **children** $\mathrm{ch}(p)$ are the gates $g \in G$ reading $p$ together with the equations $e \in E$ with $p \in T_e$; its **degree** is $\deg(p) := |\mathrm{ch}(p)|$. An unpaired parameter $u \in U$ is **used** if $\deg(u) \ge 1$. Write $u_{\mathrm{used}}(S) := |\{u \in U : \deg(u) \ge 1\}|$, $s(S) := |G| + |E|$, and define the **potential**
$$W(S) := s(S) + 3q + 5 u_{\mathrm{used}}(S) = |G| + |E| + 3q + 5 u_{\mathrm{used}}(S).$$

**Initial state $S_0$.** From a folded circuit $G$ with $|G| \le |C|$ computing $f$, set $P = U = \{x_1, \dots, x_N\}$, $\mathcal{Q} = \emptyset$, $A = E = \emptyset$, $\phi = \mathrm{id}_{\mathbb{F}_2^N}$. Then $S_0$ is a valid state with $a(S_0) = N$, $q = 0$, $s(S_0) = |G| \le |C|$, and $W(S_0) \le |C| + 5N$.

**Lemma 4.1 (Embedded affine subspaces and output non-affinity).** *For any valid state $S$ of a $D$-affine disperser $f$:*
1. *$\phi(\mathcal{L}(S))$ contains an affine subspace of $\mathbb{F}_2^N$ of dimension $a(S)$. In particular, if $a(S) \ge D$, then $\mathrm{out}$ is not constant on $\mathcal{L}(S)$.*
2. *If $a(S) \ge D + 1$, then $\mathrm{out}$ cannot be a constant, a literal of any parameter $p \in P$, or a literal of any auxiliary wire $y \in A$; hence $\mathrm{out}$ must be a literal of some gate in $G$.*

*Proof.* (1) For each pair $(\{p_i, r_i\}, (b_{p_i}, b_{r_i})) \in \mathcal{Q}$, impose $v(p_i) = b_{p_i}$ and leave $v(r_i)$ free. The resulting set $H \subseteq \mathcal{L}(S)$ is an affine subspace of $\mathbb{F}_2^P$ of dimension $|U| + q = a(S)$. Since $\phi$ is injective and affine, $\phi(H) \subseteq \mathbb{F}_2^N$ is an affine subspace of dimension $a(S)$. When $a(S) \ge D$, $f$ is nonconstant on $\phi(H)$, so $\mathrm{out}$ is nonconstant on $\mathcal{L}(S)$.

(2) Suppose $a(S) \ge D + 1$. On the $a(S)$-dimensional affine subspace $H \subseteq \mathcal{L}(S)$ from (1), any constant, any parameter $p \in P$, and any auxiliary wire $y \in A$ restricts to an affine function $\ell : H \to \mathbb{F}_2$. Restricting $H$ to a level set $\{v \in H : \ell(v) = c\}$ (choosing a nonempty level set) yields an affine subspace $H' \subseteq H$ of dimension at least $a(S) - 1 \ge D$ on which $\ell$ is constant. Since $\phi(H')$ is an affine subspace of $\mathbb{F}_2^N$ of dimension $\ge D$, $f$ is nonconstant on $\phi(H')$, so $\mathrm{out}$ cannot agree with $\ell$ on $H'$. Thus $\mathrm{out}$ must read a gate in $G$. $\square$

### 4.3. Primitive Operations and Invariants

We record the primitive state transformations used in the elimination step; each preserves validity (fairness, 3-term equations, injectivity and affinity of $\phi$, and exact computation of $f \circ \phi$ on $\mathcal{L}(S)$).

- **Parameter–auxiliary swap $\mathrm{swap}(u, y)$.** Suppose $u \in U$ is an unpaired parameter and $y \in A$ has unique affine expression $y(v) = c_y \oplus \bigoplus_{p \in T_y} v(p)$ with $u \in T_y$ (since $u \in T_y$, $u$ appears in $E$, so $\deg(u) \ge 1$). Swap the labels of $u$ and $y$ so $y \in U' = (U \setminus \{u\}) \cup \{y\}$ and $u \in A' = (A \setminus \{y\}) \cup \{u\}$.
  *Validity:* The map $\psi : \mathbb{F}_2^{P'} \to \mathbb{F}_2^P$ fixing $P \setminus \{u\}$ and setting $u := c_y \oplus y \oplus \bigoplus_{p \in T_y \setminus \{u\}} p$ is an invertible affine bijection, so $\phi' := \phi \circ \psi$ is injective and affine, $\mathcal{L}(S') = \psi^{-1}(\mathcal{L}(S))$, and $M_{E, A'}$ is invertible. Clearly $\Delta a = \Delta s = \Delta q = 0$, and $\Delta W \le 0$ (since $u$ was already used, and $y$ contributes at most $5$).
- **Fixing a parameter $p = c$ ($\mathrm{fix}(p, c)$).** Replace $p$ by $c$ in $G, E, \mathrm{out}$, remove $p$ from $P$, and restrict $\phi$ to $\{v(p) = c\}$ (still injective and affine). $M_{E, A}$ is unchanged and equation sizes do not increase.
  - If $p \in U$: $U' = U \setminus \{p\}$, $\Delta a = -1$, $\Delta q = 0$, and if $p$ was used then $\Delta(5 u_{\mathrm{used}}) \le -5$.
  - If $p$ is paired with $r$ (biases $(b_p, b_r)$) and $c = b_p$ (**bias**): $(b_p \oplus b_p)(r \oplus b_r) = 0$ holds identically, so $\{p, r\}$ dissolves, $r$ moves into $U$, $\Delta q = -1$, $\Delta a = 0$.
  - If $p$ is paired with $r$ and $c = \bar{b}_p$ (**anti-bias**): the pair constraint forces $r = b_r$, so we fix both $p = \bar{b}_p$ and $r = b_r$: $\Delta q = -1$, $\Delta |U| = 0$, $\Delta a = -1$.
  - **Consequence of the 3-term invariant:** After $\mathrm{fix}(p, c)$, every gate $g \in G$ reading $p$ becomes unary or constant (deleted by (D1)) and every equation $e \in E$ containing $p$ has $\le 2$ remaining terms (deleted by (D3)); thus fixing $p = c$ deletes **every** child $H \in \mathrm{ch}(p)$.

### 4.4. Phase A: Zero-Dimension-Loss Simplifications

Assume $a(S) \ge D + 1$. With lexicographic measure $\Phi(S) := (a(S),\; 2|G| + |E| + q) \in \mathbb{N}^2$, each Phase A rule has $\Delta a = 0$, $\Delta(2|G|+|E|+q) < 0$, and $\Delta W \le 0$:

- **(M) Move affine gate.** If some gate $J \in G$ computes $u \oplus v \oplus c$ for **distinct** inputs $u, v \in P \cup A$ (if $u = v$, (D1) applies instead): move $J$ from $G$ to $A$ and add the 3-term equation $J \oplus u \oplus v = c$ to $E$.
  *Check:* $M_{E', A'}$ is block lower-triangular with a $1$ at $(e_J, J)$, hence invertible. No parameter's degree changes. Thus $\Delta a = \Delta s = \Delta q = \Delta W = 0$ and $\Delta(2|G| + |E| + q) = -1$.
- **(D1) Degenerate gate.** If some $g \in G$ computes a constant $c$ or a literal of one of its own inputs $w$ on $\mathcal{L}(S)$: replace $g$ by $c$ or that literal in all consumers and $\mathrm{out}$, and delete $g$ from $G$.
  *Check:* If $w \in U$, $w$ was already used ($g \in \mathrm{ch}(w)$), so $\Delta u_{\mathrm{used}} \le 0$. Thus $\Delta a = 0$, $\Delta s = -1$, $\Delta W \le -1$, $\Delta(2|G|+|E|+q) = -2$.
- **(D2) Dead gate.** If some $g \in G$ is read by no gate in $G$ and not by $\mathrm{out}$: delete $g$ from $G$.
  *Check:* $\Delta a = 0$, $\Delta s = -1$, $\Delta W \le -1$, $\Delta(2|G|+|E|+q) = -2$.
- **(D3) Short equation.** If some $e \in E$ has $|T_e| \le 2$: since $M_{E, A}$ is invertible, $T_e$ contains some $y \in A$, so $e$ is $y = c$ or $y = w \oplus c$ ($w \in (P \cup A) \setminus \{y\}$). Substitute $y \leftarrow c$ (or $w \oplus c$) in $E, G, \mathrm{out}$, and delete $e$ from $E$ and $y$ from $A$.
  *Check:* Substituting a single wire or constant never increases $|T_{e'}|$; on $M_{E, A}$ this is row elimination plus deleting row $e$ and column $y$, preserving invertibility. If $w \in U$, $w$ was already used in $e$, so $\Delta u_{\mathrm{used}} \le 0$. Thus $\Delta a = 0$, $\Delta s = -1$, $\Delta W \le -1$, $\Delta(2|G|+|E|+q) = -1$.
- **(D4) Unit delete.** If some $u \in U$ has $\deg(u) = 1$ with sole child $e \in E$: by Lemma 4.1(2), $\mathrm{out}$ does not read $u$. In $M_{E, A} \mathbf{y} = M_{E, P} \mathbf{v} + \mathbf{c}$, column $u$ of $M_{E, P}$ is $\mathbf{e}_e \ne 0$, so $M_{E, A}^{-1} \mathbf{e}_e \ne 0$; thus some $y \in A$ has $u \in T_y$. Apply $\mathrm{swap}(u, y)$ (making $u \in A'$ and $y \in U'$); now $u$ appears only in $e$, so delete $e$ from $E$ and $u$ from $A'$.
  *Check:* Deleting row $e$ and column $u$ (which has a single $1$ at $(e, u)$) preserves invertibility; $u$ (used) is replaced by $y$ (at most used), so $\Delta u_{\mathrm{used}} \le 0$. Thus $\Delta a = 0$, $\Delta s = -1$, $\Delta W \le -1$, $\Delta(2|G|+|E|+q) = -1$.

### 4.5. Phase B: The Five Main Cases

Suppose $a(S) \ge D + 1$ and none of (M), (D1)–(D4) applies. Then every gate in $G$ is non-degenerate and non-dead, every topologically minimal gate in $G$ is **non-affine**, every $e \in E$ has $|T_e| = 3$, and every degree-1 $u \in U$ has a gate as its sole child. One of Cases 1–5b applies, giving a valid $S'$ with $\Phi(S') < \Phi(S)$ and $\Delta W \le 9 \Delta a$:

- **Case 1 (Degenerate pair).** Some paired $p$ (in $\{p, r\}$ with biases $(b_p, b_r)$) has $\deg(p) = 0$.
  *Action:* $\mathrm{fix}(r, b_r)$. Then $\Delta a = 0$, $\Delta q = -1$ ($-3$), $p$ enters $U$ with $\deg(p) = 0$ ($+0$), $\Delta s \le 0$, so $\Delta W \le -3 < 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -1$.

- **Case 2 (Paired parameter of degree $\ge 2$).** Some paired $p$ (in $\{p, r\}$) has $\deg(p) \ge 2$.
  *Action:* $\mathrm{fix}(p, b_p)$ and delete all children of $p$ via (D1)/(D3). Then $\Delta a = 0$, $\Delta q = -1$ ($-3$), $r$ enters $U$ ($\le +5$), $\Delta s \le -2$, so $\Delta W \le 5 - 3 - 2 = 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -3$.

*After Cases 1–2, every paired parameter $p$ has $\deg(p) = 1$.*

- **Case 3 (Partners share their sole child).** Some pair $\{p, r\}$ (biases $(b_p, b_r)$) has $\mathrm{ch}(p) = \mathrm{ch}(r) = \{H\}$.
  - **Subcase 3a ($H \in G$):** Since (D1) does not apply, $H(p, r)$ is neither constant nor unary on the 3-point set $\{(p, r) : (p \oplus b_p)(r \oplus b_r) = 0\}$; of the $8$ Boolean functions on $3$ points, $6$ are constant or unary, leaving only $p \oplus r \oplus c$ ($c \in \{0, 1\}$). Impose the diagonal affine restriction $p \leftarrow r \oplus b_p \oplus b_r \oplus 1$ (on which $(p \oplus b_p)(r \oplus b_r) = 0$ identically, dissolving $\{p, r\}$ into unpaired $r$ with $\Delta a = 0$, $\Delta q = -1$). Then $H$ becomes constant $b_p \oplus b_r \oplus 1 \oplus c$. By Lemma 4.1(1) ($a(S') \ge D + 1$), $H$ is not $\mathrm{out}$, so $H$ has a consumer $K \in G \setminus \{H\}$. Deleting $H, K$ via (D1) gives $\Delta s \le -2$, so $\Delta W \le 5 - 3 - 2 = 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -5$.
  - **Subcase 3b ($H \in E$):** Since $|T_H| = 3$, $H$ is $y \oplus p \oplus r = c_H$ ($y \in A$). The same restriction $p \leftarrow r \oplus b_p \oplus b_r \oplus 1$ dissolves $\{p, r\}$ into unpaired $r$ ($\Delta a = 0$, $\Delta q = -1$) and turns $H$ into $y = c_H \oplus b_p \oplus b_r \oplus 1$, deleted by (D3) ($\Delta s = -1$). Because $H$ was the sole child of $p$ and $r$, $\deg(r) = 0$ (unused, $+0$), so $\Delta W \le -3 - 1 = -4 < 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -2$.

- **Case 4 (Paired parameter in $E$).** Some paired $p$ (in $\{p, r\}$) has sole child $e \in E$; by Case 3, $r$'s sole child $H_r \ne e$.
  *Action:* Apply $\mathrm{fix}(r, b_r)$ and delete $H_r$ via (D1)/(D3), giving a valid state $S_2$ with $\Delta a = 0$, $\Delta q = -1$, $\Delta s \le -1$, and $p$ unpaired. Because $H_r \ne e$ and $\mathrm{ch}(p) = \{e\}$, $H_r$ does not contain $p$, so deleting $H_r$ cannot introduce $p$ into any other gate or equation; hence $\deg_{S_2}(p) \le 1$.
  - If $\deg_{S_2}(p) = 0$: $p$ is unused ($+0$), so $\Delta W \le -3 - 1 = -4 < 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -2$.
  - If $\deg_{S_2}(p) = 1$: its sole child is $e \in E$. Apply **(D4)** to $p$ through $e$ (valid by Lemma 4.1(2) since $a(S_2) \ge D + 1$), deleting $e$ as well (total $\Delta s \le -2$) and replacing $p$ by an unpaired parameter ($\le +5$). Thus $\Delta W \le 5 - 3 - 2 = 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -3$.

*After Cases 1–4, no paired parameter occurs in $E$, so every $y \in A$ has $T_y \subseteq U$, and every paired parameter's sole child is a gate in $G$.*

- **Case 5 (Topologically minimal non-affine gate).** By Lemma 4.1(2), $G \ne \emptyset$. Pick a topologically minimal $G_0 \in G$; since (M) does not apply, $G_0$ is non-affine with inputs in $P \cup A$.
  - *Preparing inputs:* If an input $y_1$ of $G_0$ lies in $A$, then $T_{y_1} \ne \emptyset$ (else (D1) applies) and $T_{y_1} \subseteq U$; pick $u_1 \in T_{y_1}$ and apply $\mathrm{swap}(u_1, y_1)$ ($\Delta a = \Delta s = \Delta q = 0$, $\Delta W \le 0$), making $y_1 \in U'$. If the other input $y_2$ lies in $A$, then $T'_{y_2} \subseteq U'$ is neither $\emptyset$ nor $\{y_1\}$ (else (D1) applies); pick $u_2 \in T'_{y_2} \setminus \{y_1\}$ and apply $\mathrm{swap}(u_2, y_2)$. (Swaps only touch $U$ and $E$, so Cases 1–4 remain false.)
  - Thus $G_0$ reads two distinct parameters $p, w \in P$, computing $(p \oplus a_p)(w \oplus a_w) \oplus c$.

  - **Case 5a (At least one of $p, w$ is paired).** WLOG $p$ is in $\{p, r\}$ with biases $(b_p, b_r)$. By Cases 1–4, $\mathrm{ch}(p) = \{G_0\}$, $\mathrm{ch}(r) = \{H_r\}$ with $H_r \in G \setminus \{G_0\}$, and $w \ne r$.
    - **Subcase 5a-I ($w \in U$ unpaired):** Apply $\mathrm{fix}(r, b_r)$ and $\mathrm{fix}(w, a_w)$. Then $\Delta a = -1$, $\Delta q = -1$ ($-3$), $w$ is removed ($-5$), $G_0$ (now constant $c$) and $H_r \ne G_0$ are deleted by (D1) ($\Delta s \le -2$), and $p$ enters $U$ with $\deg(p) = 0$ (unused, $+0$). Thus $\Delta W \le -5 - 3 - 2 = -10 < -9 = 9\Delta a$.
    - **Subcase 5a-II ($w$ paired in $\{w, w'\}$ with biases $(b_w, b_{w'})$):** By Cases 1–4, $\mathrm{ch}(w) = \{G_0\}$ and $\mathrm{ch}(w') = \{H_{w'}\}$ with $H_{w'} \in G \setminus \{G_0\}$.
      - *If $a_w = b_w$:* Apply $\mathrm{fix}(w, b_w)$. Then $\Delta a = 0$, $\Delta q = -1$ ($-3$), $w'$ enters $U$ ($\le +5$), and $G_0$ becomes constant $c$. By Lemma 4.1(1) ($a(S') \ge D + 1$), $G_0$ is not $\mathrm{out}$, so $G_0$ has a consumer $K \in G \setminus \{G_0\}$. Deleting $G_0, K$ via (D1) gives $\Delta s \le -2$, so $\Delta W \le 5 - 3 - 2 = 0 = 9\Delta a$ and $\Delta(2|G|+|E|+q) \le -5$.
      - *If $a_w = \bar{b}_w$:* Apply $\mathrm{fix}(r, b_r)$ ($\Delta a = 0$) and $\mathrm{fix}(w, \bar{b}_w)$ (forcing $w' = b_{w'}$, $\Delta a = -1$). Total $\Delta a = -1$, $\Delta q = -2$ ($-6$). Since $w = a_w$, $G_0$ becomes constant $c$; by Lemma 4.1(1) ($a(S') \ge D$), $G_0$ is not $\mathrm{out}$, so $G_0$ has a consumer $K \in G \setminus \{G_0\}$. All four gates $G_0, K, H_r, H_{w'} \in G$ are deleted by (D1). Here $G_0 \notin \{K, H_r, H_{w'}\}$, and because $K$ has fan-in $2$ and already reads $G_0$, at most one of the two distinct parameters $r, w'$ can be $K$'s second input; hence at least one of $H_r, H_{w'}$ differs from $K$, so $|\{G_0, K, H_r, H_{w'}\}| \ge 3$ and $\Delta s \le -3$. Also $p$ enters $U$ with $\deg(p) = 0$ ($+0$). Thus $\Delta W \le -6 - 3 = -9 = 9\Delta a$.

  - **Case 5b (Both $p, w \in U$ unpaired).** Add $(\{p, w\}, (a_p, a_w))$ to $\mathcal{Q}$, moving $p, w$ out of $U$. Then $\Delta |U| = -2$, $\Delta q = +1$, so $\Delta a = -1$, and parameter weight changes by $-10 + 3 = -7$. On the new zero-locus, $G_0 = c$; by Lemma 4.1(1) ($a(S') \ge D$), $G_0$ is not $\mathrm{out}$ and has a consumer $K \in G \setminus \{G_0\}$. Deleting $G_0, K$ via (D1) gives $\Delta s \le -2$, so $\Delta W \le -7 - 2 = -9 = 9\Delta a$.

### 4.6. Induction and Conclusion of the $4N - 9D$ Bound

**Theorem 4.2.** *If $f : \mathbb{F}_2^N \to \mathbb{F}_2$ is a $D$-affine disperser, then every acyclic $B_2$-circuit $C$ computing $f$ satisfies $|C| \ge 4N - 9D$.*

*Proof.* By well-founded induction on $\Phi(S) = (a(S), 2|G| + |E| + q) \in \mathbb{N}^2$, every valid state $S$ for $f$ satisfies $9 a(S) \le W(S) + 9D$:
- *Base case ($a(S) \le D$):* $9 a(S) \le 9D \le W(S) + 9D$.
- *Inductive step ($a(S) \ge D + 1$):* By Sections 4.4–4.5, there is a valid $S'$ with $\Phi(S') < \Phi(S)$ and $W(S') + 9(a(S) - a(S')) \le W(S)$. By the IH, $9 a(S') \le W(S') + 9D$, so $9 a(S) \le W(S') + 9(a(S) - a(S')) + 9D \le W(S) + 9D$.

For the initial state $S_0$ ($a(S_0) = N$, $W(S_0) \le |C| + 5N$), this gives $9N \le |C| + 5N + 9D$, i.e., $|C| \ge 4N - 9D$. $\square$

---

## 5. Combining Both Halves and Explicit Asymptotic Remainder

For every integer $N \ge N_1$ (Corollary 2.3), Theorems 3.8 and 4.2 with $D = d(N) + 1$ give $C_{B_2}(f_N) \ge 4N - 9(d(N) + 1)$, where
$$d(N) = (N - rk) + r \cdot \max(r + 1, s) + r(r + 1) + kt + \left\lfloor \frac{kr}{t} \right\rfloor.$$
Using Corollary 2.3 ($N^{3/5} < k \le 4\ell N^{3/5}$, $r = \lfloor N/k \rfloor < N^{2/5}$, $t = \lceil \sqrt{r} \rceil \in [\sqrt{r}, \sqrt{r} + 1]$, $s = \lfloor k/\ell \rfloor \ge r + 1$):
1. $N - rk < k \le 4\ell N^{3/5}$.
2. $r \cdot \max(r + 1, s) = r \cdot s \le r \cdot (k/\ell) \le N/\ell$.
3. $r(r + 1) \le N^{4/5} + N^{2/5}$.
4. $kt \le k(\sqrt{r} + 1) \le \sqrt{kN} + k \le 2\sqrt{\ell}\, N^{4/5} + 4\ell N^{3/5}$.
5. $\lfloor kr/t \rfloor \le kr/\sqrt{r} = k\sqrt{r} \le \sqrt{kN} \le 2\sqrt{\ell}\, N^{4/5}$.

Since $\ell = \lfloor \lfloor \log_2 N \rfloor / 3 \rfloor = \lfloor (\log_2 N)/3 \rfloor \ge \frac{\log_2 N}{3} - 1$, for all $N \ge 2^{36}$ we have $\log_2 N \ge 36$, so $\ell \ge \frac{11}{36}\log_2 N$ and $N/\ell \le \frac{36}{11} \cdot \frac{N}{\log_2 N}$. The remaining terms of $d(N) + 1$ sum to at most
$$8\ell N^{3/5} + (1 + 4\sqrt{\ell}) N^{4/5} + N^{2/5} + 1 = O\!\left(N^{4/5}\sqrt{\log_2 N}\right).$$
Since $N^{4/5}\sqrt{\log_2 N} / (N/\log_2 N) = N^{-1/5}(\log_2 N)^{3/2} \to 0$, there exists $N_0 \ge \max(N_1, 2^{36})$ such that for every integer $N \ge N_0$ these lower-order terms are at most $\frac{8}{11} \cdot \frac{N}{\log_2 N}$. Thus for every integer $N \ge N_0$:
$$d(N) + 1 \le \left(\frac{36}{11} + \frac{8}{11}\right) \frac{N}{\log_2 N} = \frac{4N}{\log_2 N}, \qquad C_{B_2}(f_N) \ge 4N - 9(d(N) + 1) \ge 4N - \frac{36N}{\log_2 N}.$$
This establishes the declared `eventual_lower_bound` $4N - 36N/\log_2 N$ and its finite projection $(4, 1)$ unconditionally for all sufficiently large integer lengths $N$ for the single fixed total $\mathrm{P} \subseteq \mathrm{NP}$ family $\{f_N\}_{N \ge 0}$ in the full Li–Yang $B_2$ model. $\blacksquare$
