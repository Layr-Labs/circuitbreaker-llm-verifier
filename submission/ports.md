# Port Graphs, Compressor Expansion & Non-Port Fallback

> **Scope:** Self-contained distillation of `[42, Section 11]`, `[43, Section 13]`, and the non-port branch (`Lemma 4.1`), supplying the Poincaré inequality for degree refresh in `spectral_compression.md`, the port-expansion interface in `resists.md`, and the direct $\Omega(n (\log n)^\sigma)$ fallback when $\mathbb{F}_2$ has no ports.

## 1. Port Graphs & Spectral Poincaré Inequality

For a symmetric stochastic matrix $G$ on a finite vertex set $V$ and any assignment $i \mapsto x_i$ into a spectral space over $\mathbb{F}$ with distance $d$, define the mean squared edge length and mean squared pairwise distance:

$$
E_G(x) = \frac{1}{\vert{}V\vert{}} \sum_{i,j \in V} G_{ij}\, d(x_i, x_j)^2, \qquad V(x) = \frac{1}{\vert{}V\vert{}^2} \sum_{i,j \in V} d(x_i, x_j)^2.
$$

**Definition (`Definition 11.1`):** A field $\mathbb{F}$ **has ports** if it admits a family of regular, symmetric multigraphs of bounded degree and arbitrarily large power-of-two orders together with a uniform constant $\gamma > 0$ such that

$$
V(x) \le \gamma\, E_G(x)
$$

for every graph in the family and every spectral placement $x$.

**Proposition (`Proposition 11.2`):** *If* a finite field $\mathbb{F}$ has a largest spectral flat dimension $k < \infty$, *then* $\mathbb{F}$ has ports.
*Proof:* Proved in full in `spectral_foundations.md` (§1): cube exclusion ($Q_{k+1}$) on the finite Grassmannian yields a uniform strict gap $B_m \le (m - \eta)B_1$ (`Lemma 11.3`), random linear maps into $E = \mathbb{F}_2^{\log_2 N}$ amplify sparse matrices with bound $C' \alpha^j$ ($\alpha < m$), and a balanced replacement product with lazy Cesàro walks stabilizes the Poincaré constant $\gamma$ at fixed power-of-two degree across all power-of-two orders (with loop removal via 2-copy crossing).

## 2. Degree Refresh in Wire Compression

When $K$ positions are merged in `spectral_compression.md`, a vertex accumulates $D$ internal ports whose pairwise wire demands form a complete graph $K_D$. Replacing $K_D$ with a bounded-degree regular port graph $G$ of order $D$ (plus cyclic zero-width padding arcs so every port has in/out-degree $1 + d_H$) satisfies the squared-distance comparison

$$
\sum_{e \in K_D} p_e d_e^2 \le H \sum_{e \in E(G)} q_e d_e^2
$$

with $H \le \gamma$ **independent of** $D$ by `Definition 11.1`. Invoking `Theorem 12.1` (`spectral_foundations.md` §2) converts this into an exact tensor identity restoring bounded degree $d_0$ at constant energy factor $C_* = C_*(\gamma)$ independent of $D$.

## 3. Port-Based Compressor Interface for `resists.md`

For a closed `Net` of $P$ positions, max width $D$, and $t$ compressor blocks (`spectral_compression.md`):

1. **Shared-width decay:** Total shared arc width drops to $2^{-t} P D$.
2. **Local motif complexity:** Each final vertex $v$ contracts at most $C^t$ occurrences of bit strings (length $\le C^t(D+1)$), original factors, and scalar monomials in $\alpha$ (of degree $\le C^t(D+1)$) over $\mathbb{F}$.
3. **Admissible histories:** For $P, D \le V$ and $t = O(\log V)$, a nondeterministic RAM procedure using $O(P \operatorname{polylog}(2V))$ bit operations and guessed bits enumerates all admissible histories $\tau$ in bijection with valid compressor terms, allowing `resists.md` to dispatch each position's contraction as a private $n^{20}$-step job while tallying $\alpha^{\sum_j e_j}$ publicly in $o(T_-)$ steps. $\blacksquare$

## 4. Non-Port Fallback (`Lemma 4.1`, Unlimited Spectral Flats)

If $\mathbb{F}_2$ does **not** admit ports (in particular, if it has no finite largest spectral flat dimension—which `[42, Theorem 1.2]` in fact proves for every field), then `distinctPower` still obeys the lower bound for any $0 < \sigma < 1/2$ directly without `Resists` or `Descent`:

1. **Uniform destinations (`Lemma 4.1`):** In a fixed trivalent topology of size $m$ with $r$ input bits and $r$ output bits that, for every permutation in a distribution, routes each input to a uniform destination in a set of size $q \ge 2$, monotonicity and additivity of spectral wire prices give $r \mathbb{E}_\mu d \le m \mathbb{E}_\alpha d$, where $\alpha$ is a uniform oriented edge and $\mu$ is a uniform input-destination pair.
2. **Minimax on non-port $\ell_2$-products:** By `[43, Theorem 6.1]`, there is a non-port subclass of Hadamard spectral spaces closed under isometry, rescaling, pointed ultralimits, and finite $\ell_2$ products. Its normalized squared-distance tables $K = \{D = d^2 : \mathbb{E}_\alpha D \le 1\}$ form a compact convex set. For any law $\nu \le 2\mu$ with $\beta_\nu = \max_{D \in K} \mathbb{E}_\nu D$, the graph-entropy bound (`[43, Corollary 5.2]`) gives $H_\nu(Y \mid X) \le C(1 + \beta_\nu)$ while $\nu$-mass $\le 2/(rq)$ gives $H_\nu(Y \mid X) \ge \log_2(q/2)$, forcing $\beta_\nu \ge c \log q$. Bilinear minimax yields a single $D \in K$ with $\mathbb{E}_\mu d \ge \frac{1}{2}\sqrt{c \log q}$ and $\mathbb{E}_\alpha d \le 1$, so $m = \Omega(r \sqrt{\log q})$.
3. **Application to `Tag(h, h)`$^{\otimes t}$:** Pinning each list's tags to a uniform permutation routes $r = t N h$ payload bits with $q = N = 2^h$ uniform destinations, giving $2V + O(t N h) \ge c t N h \sqrt{h}$ and hence $V = \Omega(t \cdot m(n) \cdot w^\sigma)$ for any $0 < \sigma < 1/2$. $\blacksquare$