# Port Graphs, Compressor Expansion & Non-Port Fallback

> **Scope:** Self-contained distillation of `[42, Section 11]`, `[43, Sections 5, 6, 13]`, and the non-port branch (`Lemma 4.1`), supplying the Poincaré inequality for degree refresh in `spectral_compression.md`, the port-expansion interface in `resists.md`, and the complete non-port fallback when $\mathbb{F}_2$ has no ports.

## 1. Port Graphs & Spectral Poincaré Inequality

For a symmetric stochastic matrix $G$ on a finite vertex set $V$ and any assignment $i \mapsto x_i$ into a spectral space over $\mathbb{F}$ with distance $d$, define the mean squared edge length and mean squared pairwise distance:

$$
E_G(x) = \frac{1}{\lvert V \rvert} \sum_{i,j \in V} G_{ij}\, d(x_i, x_j)^2, \qquad V(x) = \frac{1}{\lvert V \rvert^2} \sum_{i,j \in V} d(x_i, x_j)^2.
$$

**Definition (`Definition 11.1`):** A field $\mathbb{F}$ **has ports** if it admits a family of regular, symmetric multigraphs of bounded degree and arbitrarily large power-of-two orders together with a uniform constant $\gamma > 0$ such that $V(x) \le \gamma\, E_G(x)$ for every graph in the family and every spectral placement $x$.

**Proposition (`Proposition 11.2`):** *If* a finite field $\mathbb{F}$ has a largest spectral flat dimension $k < \infty$, *then* $\mathbb{F}$ has ports.
*Proof:* Proved in full in `spectral_foundations.md` (§1). $\blacksquare$

## 2. Degree Refresh in Wire Compression

When $K$ positions are merged in `spectral_compression.md`, a vertex accumulates $D$ internal ports whose pairwise wire demands form a complete graph $K_D$. Replacing $K_D$ with a bounded-degree regular port graph $G$ of order $D$ (plus cyclic zero-width padding arcs so every port has in/out-degree $1 + d_H$) satisfies $\sum_{e \in K_D} p_e d_e^2 \le H \sum_{e \in E(G)} q_e d_e^2$ with $H \le \gamma$ **independent of** $D$. Invoking `Theorem 12.1` (`spectral_foundations.md` §2) restores bounded degree $d_0$ at constant energy factor $C_* = C_*(\gamma)$ independent of $D$.

## 3. Port-Based Compressor Interface for `resists.md`

For a closed `Net` of $P$ positions, max width $D$, and $t$ compressor blocks (`spectral_compression.md`):
1. **Shared-width decay:** Total shared arc width drops to $2^{-t} P D$.
2. **Local motif complexity:** Each final vertex $v$ contracts at most $C^t$ occurrences of bit strings (length $\le C^t(D+1)$), original factors, and scalar monomials in $\alpha$ (of degree $\le C^t(D+1)$) over $\mathbb{F}$.
3. **Admissible histories:** For $P, D \le V$ and $t = O(\log V)$, a nondeterministic RAM procedure using $O(P \operatorname{polylog}(2V))$ bit operations enumerates all admissible histories $\tau$ in bijection with valid compressor terms, enabling `resists.md` §2–3. $\blacksquare$

## 4. Non-Port Fallback (`Lemma 4.1`, with Proofs of `[43, Theorem 5.1, Corollary 5.2, Theorem 6.1]`)

If $\mathbb{F}_2$ does **not** admit ports, then `distinctPower` still obeys $V = \Omega(t \cdot m(n) \cdot w^\sigma)$ for any $0 < \sigma < 1/2$ directly without `Resists` or `Descent`. We prove the three ingredients in full.

### 4.1 Observable & Graph-Entropy Bound (`[43, Theorem 5.1, Corollary 5.2]`)

**Theorem (`Theorem 5.1`):** *Let $P, D$ be Markov kernels on a finite set $V$ with common stationary law $\pi$. Suppose $\beta \ge 1$ and $E_D(f) \le \beta E_P(f)$ for every placement $f$ in a class of Hadamard spaces without ports. For any labeling $L$ with $P$-entropy rate $a = \lim_{j\to\infty} H(L(X_0),\dots,L(X_{j-1}))/j$ and $(X,Y) \sim \pi \otimes D$, $H(L(Y)\mid X) \le C \beta (1 + a)$.*

*Proof:* Symmetrizing the $D$-step halves $H(L(Y)\mid X)$ at most by $2$ while preserving $E_D$. Fix $m \ge 1$, $r \ge \max\{2, \lceil 4/h \rceil\}$ where $h = H(L(Y)\mid X)$, $k = \lfloor r h / 4 \rfloor$, and $A = \mathbb{F}_2^k$ ($q = 2^k$). By the law of large numbers on $r$ independent $D$-steps and a random coloring $b : L(V)^r \to A$ (Chebyshev + union bound), there exists $B \subseteq V^r$ with $\pi^r(B) \ge 1/2$ such that $\Pr\{b(L_r(U')) = z \mid U = u\} \ge 1/(4q)$ for all $u \in B, z \in A$.
On $V^r \times A^m$ (stationary law $\pi^r \times \text{Unif}(A^m)$), define physical kernel $G$: with prob $1 - 1/r$, advance a uniform reservoir cell by $P$; with prob $1/r$, pick a uniform lamp $J \in [m]$ and add $b(L_r(U))$ to lamp $J$. Define demand kernel $D^*$: if $U \in B$, replace all $m$ lamps by independent uniform values; else hold. By the $\mathrm{CAT}(0)$ coordinate-exchange inequality $E d(F(S), F(S'))^2 \le \sum_i E d(F(S), F(S^{(i)}))^2$ (averaging the quadrilateral inequality over coordinate blocks) and comparing one lamp refresh via the 3-step path $(u,s) \to (u',s) \to (u', s+e_J z) \to (u, s+e_J z)$, we obtain $E_{D^*}(F) \le C m r \beta E_G(F)$.
Taking $T = 2\lceil m r \beta \rceil$ and applying the lazy Cesàro walk bound (`spectral_foundations.md`, §1.3) to placements depending only on the lamps gives $V(f) \le K \mathbb{E}\, d(f(s), f(s + Z))^2$, where $Z \in A^m$ is the net lamp displacement. Zeroing atoms of $Z$ with probability $< 2^{-H(Z)/\eta}$ ($\eta = 1/(8K)$) trims mass $\le \eta$, leaving at least $\frac{1}{2} \cdot 2^{mk}$ values covered by $\le 2^{H(Z)/\eta}$ translates, so $mk \le C' H(Z)$. Since $Z$ is determined by the schedule of $T$ steps and the stationary $P$-blocks in the $r$ cells (each of entropy $\le (1+a)j + M_0$), the chain rule gives $H(Z) \le C''((T+r)(1+a) + r M_0 + (T/r)\log(2m))$. Dividing by $mr$ and letting $r \to \infty$ then $m \to \infty$ yields $h \le C \beta (1 + a)$. $\blacksquare$

**Corollary (`Corollary 5.2`):** *If $\mu, \alpha$ are laws on ordered pairs with $E_\mu(f) \le \beta E_\alpha(f)$ in the class ($\beta \ge 0$) and the undirected support of $\alpha$ has max degree $d \ge 2$, then $H_\mu(Y \mid X) \le C'(1 + \beta)\log d$.*
*Proof:* Put $\mu_s = (\mu + \mu^\top)/2$, $\alpha_s = (\alpha + \alpha^\top)/2$ with marginals $\rho, \sigma$, and form $D = (\mu_s + \Delta_\sigma)/2$, $P = (\alpha_s + \Delta_\rho)/2$ sharing stationary law $(\rho+\sigma)/2$. Their energies are halved, $H_D(Y \mid X) \ge H_\mu(Y \mid X)/4$, and $H_P(Y \mid X) \le 1 + H_{\alpha_s}(Y \mid X)/2 \le 1 + \frac{1}{2}\log d$. Applying `Theorem 5.1` to the identity labeling gives the bound. $\blacksquare$

### 4.2 Non-Port $\ell_2$-Product Subclass (`[43, Theorem 6.1]`)

**Theorem (`Theorem 6.1`):** *If a nonempty isometry-invariant class $\mathcal{C}$ of Hadamard spaces—closed under positive rescaling, closed convex subspaces, and pointed ultralimits—has no ports, it contains a nonempty subclass $\mathcal{M}$ with the same closures and no ports that is also closed under finite $\ell_2$ products.*

*Proof:*
1. **Minimal non-port subclass $\mathcal{M}$:** Order non-port subclasses with the stated closures by inclusion. Along any decreasing chain, the intersection realizes every common finite table (by pointed ultralimit along an ultrafilter on the chain) and retains the unit two-point table. For any connected $D$-regular graph on $n$ vertices, `Corollary 5.2` (with $\mu$ uniform on pairs, so $H_\mu(Y\mid X) = \log_2 n$) bounds the Poincaré constant below by $c_0 \log n / \log(1+D)$; compactness of energy-1 tables preserves this witness in the intersection, so the intersection has no ports. Zorn's lemma gives a minimal non-port subclass $\mathcal{M}$.
2. **Power-realizable tables (`Lemmas 6.3–6.4`):** Call a distance table $d$ on $A$ *power-realizable* if for all $s \ge 1$ the $\ell_2$-product table on $A^s$ is allowed in $\mathcal{M}$. First, no fixed-degree family of unbounded order can have a uniform Poincaré bound $C_0$ on power-realizable tables of $\mathcal{M}$: otherwise, superposing scalar expanders and applying `Theorem 5.1` to cyclic-orbit words in $A^p$ would force $\beta \gtrsim p \log n / \log(2D)$; lifting via noise-operator $(2+\eta)$-moment contraction and minimizing $\sum 2^{-k} V_k$ yields a flat grid system (`Lemma 6.2`), whose single-coordinate profiles split into a Euclidean part and a power-realizable part, both obeying the $C_0$-bound—contradiction. Second, any power-realizable table admits a power-realizable midpoint extension (`Lemma 6.4`: insert $z$ coordinatewise into a power, permute coordinates, and minimize $\sum 2^{-k} V_k$ to force linked-pair flatness). Iterating midpoint extensions and taking a pointed ultralimit shows the spaces whose finite tables are all power-realizable form a non-port subclass; by minimality, every finite table of every space in $\mathcal{M}$ is power-realizable.
3. **Closure under $\ell_2$ products:** If two finite tables $T_1, T_2$ had disjoint avoiding subclasses in $\mathcal{M}$ (each with its own port family), superposing their port families would give ports for $\mathcal{M}$. Thus some space in $\mathcal{M}$ realizes both $T_1$ and $T_2$ simultaneously. By power-realizability, varying copies of $T_1$ in one coordinate block and $T_2$ in a disjoint block approximates their $\ell_2$ product at any diameter ratio, so $\mathcal{M}$ is closed under finite $\ell_2$ products. $\blacksquare$

### 4.3 Uniform Destinations Lower Bound (`Lemma 4.1`)

For any trivalent `Net` of size $m$ realizing `Tag(h, h)`$^{\otimes t}$ (volume $V$), pinning each list's tags to a uniform permutation routes $r = t N h$ payload bits with $q = N = 2^h$ uniform destinations. Attaching equality leaves and connecting components gives $\le O(V + t N h)$ edges with $r \mathbb{E}_\mu d \le m' \mathbb{E}_\alpha d$. Let $K$ be the compact convex set of squared-distance tables $D = d^2$ in the $\ell_2$-product subclass $\mathcal{M}$ with $\mathbb{E}_\alpha D \le 1$. For any law $\nu \le 2\mu$ ($\beta_\nu = \max_{D \in K} \mathbb{E}_\nu D$), `Corollary 5.2` gives $H_\nu(Y\mid X) \le C'(1 + \beta_\nu)\log 3$, while $\nu$-mass $\le 2/(rq)$ gives $H_\nu(Y\mid X) \ge \log_2(q/2)$, forcing $\beta_\nu \ge c \log q$. Bilinear minimax yields $D \in K$ with $\mathbb{E}_\nu D \ge c \log q$ for all $\nu \le 2\mu$, so $\mathbb{E}_\mu d \ge \frac{1}{2}\sqrt{c \log q}$ and $2V + O(t N h) \ge c' t N h \sqrt{h}$, giving $V = \Omega(t \cdot m(n) \cdot w^\sigma)$ for any $0 < \sigma < 1/2$. $\blacksquare$