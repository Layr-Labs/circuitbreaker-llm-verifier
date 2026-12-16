# Spectral Foundations: Part I Geometry, Port Graphs & Motif Conversion

> **Scope:** Self-contained proofs of the `[42]` spectral geometry and motif-conversion machinery used in `ports.md` and `spectral_compression.md`: Part I (`Corollary 3.4`, `Lemma 4.4`, `Theorem 4.3`, and the statement of `Lemma 2.2`), Part III `Proposition 11.2` (`[42, Section 11]`), and `Theorem 12.1` + `Lemma 12.2` (`[42, Section 12]`).

## 0. Part I Foundations: Geodesic Extension, $\mathrm{CAT}(0)$ Curvature & Strict Comparison

1. **Strict Spectral Comparison (`[42, Lemma 2.2]`, Strassen):** If $X, Y$ are nonzero tensors on $J$ and $F(X) < F(Y)$ for every spectral point $F$ on $J$, then there exists an integer $K \ge 1$ such that $K Y^{\otimes m} \ge X^{\otimes m}$ (restriction) for every $m \ge 1$.

2. **Geodesic Extension (`[42, Corollary 3.4]`):** *Every spectral space embeds with prices unchanged into a complete uniquely geodesic spectral space, with prices convex along simultaneous geodesics; in particular,* $d([a,b]_t, [c,e]_t) \le (1-t)d(a,c) + t d(b,e)$.
   *Proof:* Given $T^{\otimes n}$ with normalized price table $N(x) = H(T; x)$, pick a mark of dimension $q$ ($Q = q^n$) between sites $a, b$ at distance $d > 0$. On exterior degree $l$ of $\mathbb{F}^Q$, creation and contraction satisfy $D_j L_i + L_i D_j = \mathbf{1}_{i=j} I$. Adjoining an $ab$-wire of dimension $R = \binom{Q}{l}$ splits $T^{\otimes n}$ into two child nodes whose $ab$-slices can be implemented using $R_+ = \binom{Q}{l+1}$ or $R_- = \binom{Q}{l-1}$ at one endpoint, giving normalized child tables $(\min\{N_0, N_1 + c\}, N_1)$ and $(N_0, \min\{N_1, N_0 - c\})$ where $(d/n)\log_2(R_\pm / R) = \pm c + o(1)$. Choosing $c$ midway between the extremes of $N_0 - N_1$ halves the coordinate difference range at each split. After finitely many rounds per mark, every leaf table lies within $r\varepsilon$ of an additive function $c_0 + \sum_i f_i(x_i)$, whose expectation agrees under product and joint laws; independent relocation and passing $n \to \infty$, $\varepsilon \downarrow 0$ yields the geodesic extension and convexity. $\blacksquare$

3. $\mathrm{CAT}(0)$ **Curvature & Midpoint Inequality (`[42, Theorem 4.3, Lemma 4.4]`):** *Every complete geodesic spectral space* $X$ *is* $\mathrm{CAT}(0)$*, satisfying:*
   

   $$
   d(z, m)^2 \le \frac{1}{2} d(z, x)^2 + \frac{1}{2} d(z, y)^2 - \frac{1}{4} d(x, y)^2 \qquad (m = [x,y]_{1/2}), \tag{4.3}
   $$

   $$
   d(z, [x,y]_s)^2 \le (1-s) d(z,x)^2 + s d(z,y)^2 - s(1-s) d(x,y)^2, \tag{4.4}
   $$

   $$
   d(A,C)^2 + d(B,D)^2 \le d(A,B)^2 + d(B,C)^2 + d(C,D)^2 + d(D,A)^2. \tag{4.5}
   $$

   
   *Proof:* First, if two constant-speed rays $a, b$ from $o$ satisfy $d(a(r), b(r)) = c r$, then $H(u,v) = [a(u+v), b(u+v)]_{v/(u+v)}$ maps affine segments to geodesics by uniqueness and (3.4); its pullback seminorm is Euclidean (by homogeneity and parallelogram/rank-2 norm rigidity), so the sector is Euclidean. For arbitrary $x, y, z \in X$ with $m = [x,y]_{1/2}$, take a pointed ultralimit at $m$ rescaled by $j \to \infty$ (`[42, §2.3]`). By (3.4), $d(a(s), b(s))/s$ is nondecreasing, so the rescaled rays have linear separation and span Euclidean sectors with cosines $u, v$ against the $z$-ray. The triangle inequality between the opposite $x, y$-rays at parameter $T \to \infty$ via $z$ at parameter $1$ gives $u + v \le 0$. Monotonicity of distance ratios yields $d(z,x)^2 + d(z,y)^2 \ge 2(A^2 + B^2) - 2AB(u+v) \ge 2 d(z,m)^2 + \frac{1}{2} d(x,y)^2$, proving (4.3). Dyadic interpolation gives (4.4), and applying (4.3) on $AC$ with $z = B, D$ plus $d(B,D)^2 \le 2 d(B,m)^2 + 2 d(m,D)^2$ gives (4.5) (with equality forcing equal opposite sides). $\blacksquare$

## 1. Finite Fields with Bounded Flats Have Ports (`Proposition 11.2`)

Let $\mathcal{X}_{\mathbb{F}}$ be the class of complete $\mathrm{CAT}(0)$ spectral spaces over $\mathbb{F}$. Suppose $\mathbb{F}$ has a finite largest spectral flat dimension $k$; set $\ell = k + 1$, and let $Q_\ell = \{0,1\}^\ell$ carry the Euclidean metric (so squared distance equals Hamming distance). A symmetric stochastic matrix $G$ on $V$ has **bound** $\gamma$ if $V(x) \le \gamma E_G(x)$ for every $x : V \to X \in \mathcal{X}_{\mathbb{F}}$, where

$$
E_G(x) = \frac{1}{\lvert V \rvert} \sum_{i,j \in V} G_{ij}\, d(x_i, x_j)^2, \qquad V(x) = \frac{1}{\lvert V \rvert^2} \sum_{i,j \in V} d(x_i, x_j)^2.
$$

### 1.1 Strict Grassmannian Gap (`Lemma 11.3`)

Fix a power of two $m > \ell$, let $W = \mathbb{F}_2^{2m}$, and let $\mathcal{G}$ be the set of $m$-dimensional subspaces of $W$. For $x : \mathcal{G} \to X \in \mathcal{X}_{\mathbb{F}}$, let $B_r$ be the mean squared distance over ordered pairs $(U, V) \in \mathcal{G}^2$ with $\dim(U + V) = m + r$.

**Lemma (`Lemma 11.3`):** *There exists* $\eta > 0$*, independent of* $X \in \mathcal{X}_{\mathbb{F}}$ *and* $x$*, such that* $B_m \le (m - \eta) B_1$*.*

*Proof.*

1. **Quadrilateral subadditivity:** For $r, s > 0$ with $r + s \le m$, pick subspaces $K, R_0, R_1, S_0, S_1 \subseteq W$ in direct sum of dimensions $m - r - s, r, r, s, s$. The four $m$-spaces $K + R_i + S_j$ ($i, j \in \{0,1\}$) form a quadrilateral whose diagonals have sum-dimension $m+r+s$ and whose opposite sides have sum-dimensions $m+r$ and $m+s$. Averaging (4.5) over a uniform random automorphism of $W$ gives
   

   $$
   B_{r+s} \le B_r + B_s, \qquad B_r \le r B_1.
   $$

2. **Rigidity at equality (**$B_1 = 1, B_m = m$**):** Then $B_r = r$ for every $0 < r < m$, and every quadrilateral above has zero deficit (opposite sides have equal length). Fix $0 < r < m$ and independent columns $u_1, \dots, u_r, w_1, \dots, w_r \in W$ spanning $U, U'$, completed by $m - r$ independent columns spanning $S$. Replacing one column of $S$ by a vector outside $S + U + U'$ preserves $d(x_{S+U}, x_{S+U'})$ by equality of opposite sides in the $(r,1)$-quadrilateral. Because $2r < 2m$ and elementary $\mathbb{F}_2$-column operations fixing $U, U'$ are generated by such single-column replacements (moving any target inside the current span outside first), all completions $S$ yield the same distance. Similarly, changing one of the $2r$ columns $z$ to $z'$ outside their span preserves the distance (choose $S$ to contain $z + z'$ and apply the same connectivity). Since every pair with sum-dimension $m + r$ has such a presentation, every such pair has squared distance $B_r = r$. Choosing $\ell$ disjoint pairs and $m - \ell$ common columns ($\ell < m$) embeds $Q_\ell$ isometrically into $X$, contradicting cube exclusion.

3. **Uniform gap by compactness:** If $B_1 = 0$, then $B_m = 0$. If no uniform $\eta > 0$ existed, a sequence of maps rescaled to $B_1 = 1$ would satisfy $B_m \to m$. Since $B_r \le r B_1$, all finite distance arrays are bounded; passing to a convergent subsequence and taking its ultralimit (`[42, Section 2.3]`) produces a limiting map into a rescaled geodesic completion in $\mathcal{X}_{\mathbb{F}}$ with $B_1 = 1$ and $B_m = m$, contradicting Step 2. $\blacksquare$

### 1.2 Sparse Matrices on Rapidly Growing Sets (`[42, §11.1.2]`)

Decrease $\eta$ if necessary and pick $\varepsilon > 0$ so $1 < \alpha = (m - \eta)(1 + \varepsilon) < m$. We construct, for every power of two $D \ge 2$ and every $j \ge 0$, a symmetric stochastic matrix $G^{(j)}$ on $D m^j$ vertices with row support $\le C_j D$ and bound $\le C' \alpha^j$ ($C'$ independent of $j, D$).

* Base $j = 0$: the uniform matrix on $D$ vertices (bound $1$, support $D$).

* Inductive step from $N = D m^j$ (matrix $G_0$ of bound $\gamma$) to $\Omega = E^m$, where $E = \mathbb{F}_2^{\log_2 N}$: fix an ordered basis in each $U \in \mathcal{G}$. A uniform random linear map $\phi : W \to E$ assigns each $U \in \mathcal{G}$ a uniform vertex $v_U \in \Omega$ via its basis images. For complementary $(U, V)$, $(v_U, v_V)$ are independent; for adjacent $(U, V)$, they are independent conditioned on $\phi\vert{}_{U \cap V}$, each uniform in a fiber of size $N$. Applying `Lemma 11.3` and averaging over $\phi$ bounds $V(x)$ by $(m - \eta)$ times the average adjacent-pair expectation.

* Fix one ordered adjacency $(U, V)$ and choose fiber-wise bijections from $U$-fibers to $V$-fibers, assembling a permutation $\pi$ of $\Omega$. Let $G_{UV}$ place a copy of $G_0$ on each $U$-fiber, and let $P_\pi = \frac{1}{2}(\pi + \pi^{-1})$. For conditional vertices $a, b$, $\pi^{-1}(b)$ is uniform and independent of $a$ in $a$'s fiber, while $b$ is uniform on $\Omega$. Comparing through $\pi^{-1}(b)$ via $(x+y)^2 \le (1+\varepsilon)x^2 + (1+1/\varepsilon)y^2$ and averaging over fibers gives
  

  $$
  \mathbb{E}\, d(x_a, x_b)^2 \le (1+\varepsilon)\gamma\, E_{G_{UV}}(x) + (1 + 1/\varepsilon) E_{P_\pi}(x).
  $$

* Averaging over all ordered adjacencies (a fixed number depending only on $m$) and normalizing to be stochastic yields bound $\alpha \gamma + (m - \eta)(1 + 1/\varepsilon)$, which iterates to $C' \alpha^j$ with row support $\le C_j D$.

* Choosing a power of two $h \in [2 C_j D, 4 C_j D]$ (with $C_j \ge 1$), setting symmetric arc counts $\lceil h G^{(j)}_{uv}/2 \rceil$, and padding each row to $h$ with loops realizes $G^{(j)}$ as an $h$-regular multigraph with bound $\le 2 C' \alpha^j$.

### 1.3 Bounded-Degree Amplification & Power-of-Two / Loop Cleanup (`[42, §11.1.3]`)

1. **Lazy Cesàro walk bound:** Let $G$ have bound $\gamma \ge 1$, set $A = (I + G)/2$, and for even $t \ge 2$ set $S = t^{-1} \sum_{h=1}^t A^h$. Starting from $x_i^0 = x_i$, let $x_i^{g+1}$ be the barycenter of $(x_j^g)$ under row $i$ of $A$, and put $E_g = \lvert V \rvert^{-1} \sum_{i,j} A_{ij} d(x_i^{g+1}, x_j^g)^2$, $D_g = \lvert V \rvert^{-1} \sum_i d(x_i^g, x_i^0)^2$. By the $\mathrm{CAT}(0)$ barycenter inequality (mean squared distance at $z$ exceeds the minimum by $\ge d(z, \text{barycenter})^2$) applied backwards along a stationary length-$h$ walk, $E_{A^h}(x) \ge D_h + \sum_{g<h} E_g$. Summing over $h = 1, \dots, t$ ($D_0 = 0$) gives some $0 \le g < t/2$ with $D_g + (t/2)E_g \le 2 E_S(x)$. Comparing through $x_i^{g+1}$ gives $E_G(x^g) \le 4 E_g$ (since $A$ stays at $i$ with weight $1/2$), so
   

   $$
   V(x) \le 3\bigl(2 D_g + V(x^g)\bigr) \le 3(2 D_g + 4 \gamma E_g) \le \max\{12,\, 48\gamma/t\}\, E_S(x).
   $$

2. **Balanced replacement product:** Take the rounded graph $H$ from §1.2 on $Q = D m^j$ vertices with degree $h$ and bound $\beta = \max\{1, 2 C' \alpha^j\}$. Set $b = 2h$ and $t = m^j/4$ (even power of two for large $j$), and pick $D$ large enough that $t(2b)^t \mid Q$ (possible since $2b \le 16 C_j D$ and $t(16 C_j D)^t \le D^{4t} = Q$ for large $D$). Given any $b$-regular symmetric $G$ with bound $\gamma \ge 1$, replace each vertex $u$ by a cloud of $Q$ ports: with probability $1/2$ use $H$ inside each cloud, and with probability $1/2$ use a port involution realizing $S$ between clouds (all $A^i$ have denominators dividing $(2b)^t$, so $Q S_{uv} \in \mathbb{Z}$, allowing exact port pairing with $h$ parallel arcs per matching edge and $h$ arcs of $H$, restoring degree $b$). Letting $y_u$ be the barycenter of cloud $u$ and $V_0$ the mean squared distance to one's cloud barycenter, $V_0 \le \beta E_{\text{in}}$, $E_S(y) \le 3(2V_0 + E_{\text{match}})$, and $V(x) \le 3(2V_0 + V(y))$. Since $E_{\text{new}} = (E_{\text{in}} + E_{\text{match}})/2$, the new bound is $C_1 \beta(1 + C_0(1 + \gamma/t))$ for universal $C_0, C_1$. Because $C_1 C_0 \beta / t = O((\alpha/m)^j)$ and $\alpha < m$, fixing $j$ so $C_1 C_0 \beta / t < 1/2$ and then $D$ as above keeps the Poincaré bound uniformly bounded across all powers $Q^r$ at fixed degree $b$.

3. **Arbitrary powers of two and loop removal (`[42, p. 55]`):** Duplicate vertices evenly up to the next power of two, join duplicates to their representatives, and pad with holding arcs to a fixed power-of-two degree; routing pairs through representatives preserves the uniform Poincaré bound. To remove loops, take two copies, replace every holding arc by a crossing arc to the partner in the other copy, and add parallel partner edges equal to the previous degree (doubling the degree), again preserving the uniform bound. This proves `Proposition 11.2`. $\blacksquare$

## 2. Motif Conversion from Metric Inequalities (`Theorem 12.1`)

Fix a finite set of $\ge 2$ parties, a multiset $D$ of demand edges with positive rational masses $p_e$, and a connected spanning multigraph $S$ of supply edges with positive rational masses $q_e$. For nonnegative integer widths $b = (b_e)_{e \in D}$, let $W_D(b)$ be the product of identity tensors of dimensions $2^{b_e}$ on $e \in D$, and set $\Vert b\Vert_p^2 = \sum_{e \in D} b_e^2/p_e$, $\Vert c\Vert_q^2 = \sum_{e \in S} c_e^2/q_e$.

**Theorem (`Theorem 12.1`):** *If* $\sum_{e \in D} p_e d_e^2 \le H \sum_{e \in S} q_e d_e^2$ *holds for every spectral point over* $\mathbb{F}$*, then for every* $H' > H$ *and all* $b$ *there is an identity*

$$
W_D(b) = \sum_{\alpha} \Bigl(\bigotimes_v L_{v,\alpha}\Bigr) W_S(c_\alpha), \qquad \Vert c_\alpha\Vert_q^2 \le H' \Vert b\Vert_p^2 + O(1),
$$


*where* $L_{v,\alpha}$ *use finitely many scalars* $\kappa \in \mathbb{F}$ *satisfying fixed integer polynomial equations, each index* $\alpha$ *consists of* $O(1)$ *integers of magnitude* $O(M+1)$ *(*$M = \max_e b_e$*), and descriptions are computable in* $\operatorname{poly}(M+2)$ *time.*

*Proof.*

1. **Rational grid & strict spectral comparison:** For $b = 0$, use one unit term. Otherwise pick rational $R \in (\sqrt{H}, \sqrt{H'})$ and round $b/\Vert b\Vert_p$ coordinatewise upwards to a fixed fine rational grid, yielding one of finitely many vectors $z$ with $\Vert z\Vert_p \le 1 + \epsilon$ and $(1 + \epsilon)\sqrt{H} < R$. By weighted Cauchy–Schwarz and the hypothesis, for every spectral point $F$,
   

   $$
   \sum_{e \in D} z_e d_e < R \Bigl(\sum_{e \in S} q_e d_e^2\Bigr)^{1/2} = \max_{w \ge 0,\ \Vert w\Vert_q \le R} \sum_{e \in S} w_e d_e
   $$

   
   (the supply norm is strictly positive for any non-trivial wire point: a spanning-tree product of binary wires has spectral value $1$ while restricting to the two-copy diagonal of value $2$). By rational approximation and compactness of the spectrum, a finite list $W$ of nonnegative rational $w$ suffices for the strict inequality across all $z$ and $F$.

2. **Base identity & polynomial equations:** Choose a large common denominator $B$ for both grids. Every spectral point strictly orders $W_D(Bz)$ below $Y = \bigoplus_{w \in W} W_S(Bw)$. By strict spectral comparison (`Lemma 2.2`, §0), some fixed $K_z$ copies of $Y^{\otimes h}$ restrict to $W_D(hBz)$ for every $h \ge 1$. Expanding direct sums expresses $W_D(hBz)$ as an ordinary sum of local images of supply tensors, each of supply norm $\le hBR$, indexed by $s = \lceil \log_2(\max_z K_z) + h \log_2 \lvert W \rvert \rceil$ selector bits. Choose $B$ large and then $h$ large so $s/(hB)$ is arbitrarily small, and impose these finitely many base identities entrywise as integer polynomial equations in parameters $\kappa$ (which have a solution in $\mathbb{F}$).

3. **Scaling & supply-payload grouping:** For nonzero $b$, take $u = \lceil \Vert b\Vert_p / (hB) \rceil$ copies of the base identity at $z$; its demand widths $uhBz$ dominate $b$, and we pin surplus demand bits to $0$ at both ends. Group the $u$-tuples of base selectors by their total supply payload $v = (v_e)_{e \in S}$ (ranging over all integral $v \ge 0$ with $\Vert v\Vert_q \le u h B R$), assigning supply width $c_e = v_e + u s$ on edge $e$. At each party, read the $u s$ selector bits on every incident supply edge, verify that all incident edges carry the identical valid sequence of $u$ selectors and that the total payload equals $v$, split each incident payload into the $u$ base fields, and output the product of the selected base-map entries (or $0$ if any check fails). Since $S$ is connected, any surviving assignment of selector lists is globally constant across $S$, so summing the payload bits reproduces the $u$-fold product identity with each selector sequence counted once in its $v$-term.

4. **Energy & complexity bounds:** Writing $\mathbf{1}$ for the all-ones vector on $S$, $\Vert c\Vert_q \le u h B \bigl(R + \frac{s}{hB}\Vert\mathbf{1}\Vert_q\bigr)$. Taking $s/(hB)$ small enough that $R + \frac{s}{hB}\Vert\mathbf{1}\Vert_q < \sqrt{H'}$ and using $u h B \le \Vert b\Vert_p + hB$, squaring gives $\Vert c_\alpha\Vert_q^2 \le H' \Vert b\Vert_p^2 + O(1)$ (the strict gap absorbs the linear term). Each outer index $v$ has fixed coordinates of size $O(M+1)$, and evaluating an entry of $L_{v,\alpha}$ scans $u = O(M+1)$ fixed-size selectors in $O((M+2)^2 \operatorname{polylog}(M+2))$ bit operations. $\blacksquare$

## 3. Six-Party Energy Saving (`Lemma 12.2`)

Consider the six-party graph on $\{A, B, C, D, M, N\}$ with demand edges $AB$ (mass $r = 1/3$) and $CD$ (mass $1$), and supply groups $G_1 = \{AC, AM, CM, DN\}$ and $G_2 = \{BC, BN, CN, DM\}$ (Layout 1 contracts $G_1$ into $ACM$ and $DN$; Layout 2 contracts $G_2$ into $BCN$ and $DM$).

**Lemma (`Lemma 12.2`):** *There are positive rational supply masses* $q_e$ *summing to* $1 + r = 4/3$ *on each group* $G_1, G_2$ *such that*

$$
\frac{1}{3} d_{AB}^2 + d_{CD}^2 \le \frac{31}{16} \sum_{e \in G_1 \cup G_2} q_e d_e^2
$$


*for every six-point configuration in a* $\mathrm{CAT}(0)$ *space (and hence for every spectral wire pseudometric over* $\mathbb{F}$*).*

*Proof.* Embed the wire distances into a complete $\mathrm{CAT}(0)$ space (`Corollary 3.4` and `Theorem 4.3`, §0). Assign pairs $(AC, BC)$, $(AM, BN)$, $(CM, CN)$, $(DM, DN)$ effective weights $1/2, 1/4, 5/6, 1$, and let $E$ be their weighted sum of squared lengths. Set $U = [C, M]_{1/3}$ and $V = [C, N]_{1/3}$ (geodesic $1/3$-interpolants). By (4.4) scaled by $3/4$,

$$
\frac{1}{2} AC^2 + \frac{1}{4} AM^2 \ge \frac{3}{4} AU^2 + \frac{1}{6} CM^2, \qquad \frac{1}{2} BC^2 + \frac{1}{4} BN^2 \ge \frac{3}{4} BV^2 + \frac{1}{6} CN^2.
$$


Adding the remaining terms leaves $CM^2 + CN^2 + DM^2 + DN^2$ alongside $\frac{3}{4}(AU^2 + BV^2)$. At the midpoint $O$ of $MN$, the midpoint inequality (4.3) gives $CM^2 + CN^2 \ge 2 CO^2 + \frac{1}{2} MN^2$ and $DM^2 + DN^2 \ge 2 DO^2 + \frac{1}{2} MN^2$, whose sum is $\ge (CO + DO)^2 + MN^2 \ge CD^2 + MN^2$. Hence

$$
E \ge \frac{3}{4}(AU^2 + BV^2) + CD^2 + MN^2.
$$


By $\mathrm{CAT}(0)$ geodesic convexity (3.4), $UV \le MN/3$, so $AB \le AU + BV + MN/3$. Weighted Cauchy–Schwarz gives

$$
\frac{1}{3} AB^2 \le \frac{1}{3}\!\left(\frac{4}{3} + \frac{4}{3} + \frac{1}{9}\right)\!\left(\frac{3}{4}(AU^2 + BV^2) + MN^2\right) = \frac{25}{27}\!\left(\frac{3}{4}(AU^2 + BV^2) + MN^2\right) \le E - CD^2,
$$


so $\frac{1}{3} AB^2 + CD^2 \le E$. Since the effective weights in each group sum to $\frac{1}{2} + \frac{1}{4} + \frac{5}{6} + 1 = \frac{31}{12}$, dividing them by $\frac{31}{16}$ yields positive rational masses $q_e$ summing to $\frac{4}{3}$ per group and satisfying the claimed inequality. $\blacksquare$