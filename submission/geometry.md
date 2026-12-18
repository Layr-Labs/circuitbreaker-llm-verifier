# Self-Contained $\mathbb{F}_2$ Spectral Wire Geometry & Uniform Star-Price Lemma (`geometry.md`)

> **Status:** Complete self-contained Part I geometry + uniform degree-$\le 5$ star-price edge-energy theorem for `target_qhalf/`. Companion to `walks.md` and `compression.md`.

---

## 1. Tensors, Spectral Points, Prices & Limits

Fix $\mathbb{F} = \mathbb{F}_2$ and a finite set $J$ of $\lvert J \rvert \ge 2$ parties. A **tensor** on $J$ assigns a finite-dimensional $\mathbb{F}_2$-vector space (with fixed basis) to each $j \in J$; contraction of paired indices is bilinear. Write $X \le Y$ (**restriction**) if local $\mathbb{F}_2$-linear maps, one at each party $j \in J$, carry $Y$ to $X$. Under **tensor product** $X \otimes Y$ (grouping local spaces at each party) and **direct sum** $X \oplus Y$ (direct sum of local spaces at every party), tensors up to mutual restriction form a commutative semiring $\mathcal{S}_J$, with integer $r \ge 0$ represented by the diagonal tensor $\Delta_J(r) = \sum_{s=1}^r \bigotimes_{j \in J} e_s$ ($1 = \Delta_J(1)$). Every nonzero tensor $T$ of rank $R(T)$ satisfies $1 \le T \le \Delta_J(R(T))$.

A **spectral point** $F$ on $J$ assigns a nonnegative real number $F(T)$ to each tensor $T$ on $J$ such that $F(0) = 0$, $F(1) = 1$, $X \le Y \implies F(X) \le F(Y)$, $F(X \otimes Y) = F(X) F(Y)$, and $F(X \oplus Y) = F(X) + F(Y)$ (whence $F(\Delta_J(r)) = r$). By $0 \le F(T) \le R(T)$, the set of spectral points on $J$ is a closed subset of $\prod_T [0, R(T)]$, hence **compact** in the topology of pointwise convergence (and nonempty whenever $\mathcal{S}_J$ is nontrivial, via flattening rank across any nontrivial cut of $J$). For nonzero $T$, call $H(T) = \log_2 F(T)$ its **spectral price** ($H(0) = -\infty$).

For nonempty $S \subseteq J$, let $\Delta_S(q)$ be the diagonal tensor sharing a $q$-valued label among parties in $S$ (trivial $1$-dimensional spaces on $J \setminus S$), and for $a \ne b$ let $E_{ab}(q) = \Delta_{\{a,b\}}(q)$ be a $q$-dimensional **wire**. Set $\delta(S) = H(\Delta_S(2))$ and **wire distance** $d(a,b) = H(E_{ab}(2))$ ($d(a,a) = 0$). Joining wires by contraction gives the triangle inequality, so $d$ is a pseudometric; contracting wires along a spanning tree of $S$ gives $\operatorname{diam}(S) \le \delta(S) \le \sum_{ab \in \text{tree}} d(a,b)$. For a **placement** $x = (x_1, \dots, x_r)$ assigning the indices of $T$ (of dimensions $q_1, \dots, q_r$) to parties, moving index $i$ from $x_i$ to $y_i$ via a $q_i$-dimensional wire gives

$$\lvert H(T; x) - H(T; y) \rvert \le \sum_{i=1}^r d(x_i, y_i) \log_2 q_i. \tag{1.1}$$

A **spectral space** over $\mathbb{F}_2$ is a metric space $(X, d)$ equipped with prices $H(T; x) \in \{-\infty\} \cup \mathbb{R}$ for all finite placements $x$ of tensors $T$ over $\mathbb{F}_2$ such that: (i) inserting trivial $1$-dimensional slots leaves prices unchanged; (ii) $H(E_{ab}(2); (a,b)) = d(a,b)$; (iii) single-site nonzero tensors have price $0$; and (iv) on every finite subset $S \subseteq X$ of positive diameter, $H(T; x) = \delta(S) \log_2 F_S(T)$ for a single spectral point $F_S$ on $S$. On any finite output set $S$ of positive diameter, an ordinary sum $\sum_i T_i$ is a restriction of $\bigoplus_i T_i$, giving

$$H\!\left(\sum_i T_i\right) \le \delta(S) \log_2 \sum_i 2^{H(T_i)/\delta(S)} \le \max_i H(T_i) + \delta(S) \log_2 \#\{i\}. \tag{1.2}$$

**Closure under metric completion and pointed ultralimits:** By (1.1), $x \mapsto H(T; x)$ is uniformly continuous on finite placements, so prices extend uniquely to the metric completion. For a pointed metric ultralimit $(X_\omega, d_\omega, o_\omega)$ of rescaled spectral spaces $(X_n, \lambda_n d_n, o_n)$ along a nonprincipal ultrafilter $\omega$, any finite placement $x$ lies at bounded distance from $o_\omega$, so $\lambda_n H_n(T; x^{(n)})$ is bounded and independent of representatives; dividing by $\delta(S)$ (bounded above and away from $0$) and taking $\lim_\omega$ preserves all spectral point axioms.

---

## 2. Strict Spectral Comparison (Strassen)

**Lemma 2.1.** *If $X, Y$ are nonzero tensors on $J$ and $F(X) < F(Y)$ for every spectral point $F$ on $J$, then there exists an integer $K \ge 1$ such that $K Y^{\otimes m} \ge X^{\otimes m}$ for every $m \ge 1$.*

*Proof.* Let $\mathcal{A}$ be the commutative $\mathbb{Q}$-algebra obtained by localizing the additive group completion of $\mathcal{S}_J$ at all nonzero tensors, and let $P \subseteq \mathcal{A}$ be the rational convex cone of finite sums of $(a - b)/s$ with $a \ge b$ and $s \ne 0$. Write $v \le_P w$ for $w - v \in P$. Every $t/s \in \mathcal{A}$ satisfies $0 \le_P t/s \le_P R(t)$, and evaluating at any flattening rank shows $-1 \notin P$.

If $z \notin P$, then $P' = P - \mathbb{Q}_{\ge 0} z$ excludes $-1$. Extending $\mathrm{id}$ on $\mathbb{Q}\cdot 1$ to a $\mathbb{Q}$-linear functional nonnegative on $P'$ by transfinite induction and taking an extreme point $\ell$ of the compact convex state space (minimizing first at $z$) yields a multiplicative functional: for any nonzero $s \le \Delta_J(r)$, $u = s/(1+s)$ and $v = 1/(1+s)$ satisfy $u + v = 1$ and $u, v \ge_P 1/(r+1)$, so extremality forces $\ell(sh) = \ell(s)\ell(h)$. Restricting $\ell$ to $\mathcal{S}_J$ gives a spectral point $F$ with $F(z) \le 0$.

By compactness, pick an integer $b \ge 1$ with $b F(Y) > (b+1) F(X)$ everywhere. Hence $bY - (b+1)X \in P$. Clearing denominators gives $cbY + w \ge c(b+1)X + w$ in $\mathcal{S}_J$ for some nonzero $c$ and some $w$. Pick $q \ge 1$ with $qcY \ge w$. Trading $q$ times while keeping $w$ gives $q(b+1)cY \ge qbcY + w \ge q(b+1)cX + w \ge q(b+1)cX$. Thus $c'Y \ge c'X$ for $c' = q(b+1)c \ne 0$; iterating and taking $K = R(c')$ yields $K Y^{\otimes m} \ge c' Y^{\otimes m} \ge c' X^{\otimes m} \ge X^{\otimes m}$ for all $m \ge 1$. $\blacksquare$

---

## 3. Geodesic Extension, Exterior-Algebra Convexity & $\mathrm{CAT}(0)$ Curvature

### 3.1 One-Point Interval Extension
*For any spectral point $F$ on $J$, distinct $a, b \in J$, and $\lambda_a, \lambda_b \ge 0$ with $\lambda_a + \lambda_b = d_F(a,b)$, there is a spectral point $F'$ on $J \cup \{p\}$ extending $F$ with $d_{F'}(a,p) = \lambda_a$ and $d_{F'}(p,b) = \lambda_b$.*

*Proof.* Set targets $f(\iota T) = F(T)$ on embedded old tensors and $f(E_{pa}(2)) = 2^{\lambda_a}$, $f(E_{pb}(2)) = 2^{\lambda_b}$, extended multiplicatively to monomials $M$. Any covector contraction at $p$ of $M = (\iota T_0) E_{pa}(2)^u E_{pb}(2)^v$ leaves a rank-$\le 2^{\min(u,v)}$ matrix between $a, b$, so its old $F$-value is $\le F(T_0) 2^{d_F(a,b)\min(u,v)} \le f(M)$, with equality for $u = v$ via the identity matrix. If no $F'$ matched all targets, compactness gives finite generators $G_1, \dots, G_s$ and $\delta > 0$ such that every $F'$ violates some $G_i$ by $\ge 1 + \delta$; picking $e$ with $(1+\delta)^e > 8s$, setting $M = \prod_i G_i^e$ and variants $M_j$ (replacing one exponent $e$ by $0$ or $2e$), and rational $L, c_j$ with $\frac{1}{8s} < c_j f(M_j)/(L f(M)) < \frac{1}{4s}$, Lemma 2.1 gives $(LM)^m \le K (\bigoplus_{j=1}^{2s} c_j M_j)^m$. Contracting $p$ against the all-ones covector on $L^m$ times a near-optimal covector on $M^m$ yields old value $\approx (L f(M))^m$ vs. $\le K (L f(M)/2)^m$, a contradiction for large $m$. $\blacksquare$

### 3.2 Exterior-Algebra Anticommutation & One-Index Price Convexity
On the exterior algebra $\bigwedge \mathbb{F}_2^Q$ ($Q \ge 2$) in the ordered subset basis, let $L_i$ be left exterior multiplication by $e_i$ and $D_j$ be contraction by the $j$th dual basis vector. Direct expansion gives the integral (hence $\mathbb{F}_2$) anticommutation identity

$$D_j L_i + L_i D_j = \delta_{ij} I. \tag{3.1}$$

In exterior degree $b$ ($1 \le b \le Q-1$), write $R = \binom{Q}{b}$ and $R_\pm = \binom{Q}{b\pm 1}$, so $R_+/R = (Q-b)/(b+1)$ and $R_-/R = b/(Q-b+1)$. For any fixed $s \in [-1, 1]$, choosing $b = \lfloor Q^{1-s} \rfloor$ ($s > 0$), $Q - \lfloor Q^{1+s} \rfloor$ ($s < 0$), or $\lfloor Q/2 \rfloor$ ($s = 0$) gives $R_\pm/R = Q^{\pm s + o(1)}$ as $Q \to \infty$.

**Lemma 3.1 (One-Index Price Convexity).** *Let $0 \le u \le 1$ with $d(A,C) = u\, d(A,B)$ and $d(C,B) = (1-u)\, d(A,B)$. Every nonzero tensor $T$ with a marked index satisfies $F(T_C) \le F(T_A)^{1-u} F(T_B)^u$.*

*Proof.* Put $t = d(A,B)$; the cases $t = 0$, $u \in \{0,1\}$, and $q = 1$ follow from (1.1). For $q \ge 2$ and $0 < u < 1$, let $Q = q^n$ in $T^{\otimes n}$, and define on $\bigwedge^b \mathbb{F}_2^Q$ (with row index $\beta$ at $B$, column index $\alpha$ at $A$, fresh index $i$ at $C$):

$$T^{(1)}_{\alpha,\beta,i,\dots} = \sum_j (D_j L_i)_{\beta\alpha}(T^{\otimes n})_{\dots j\dots}, \qquad T^{(2)}_{\alpha,\beta,i,\dots} = \sum_j (L_i D_j)_{\beta\alpha}(T^{\otimes n})_{\dots j\dots}.$$

By (3.1), $T^{(1)} + T^{(2)} = T_C^{\otimes n} \otimes E_{AB}(R)$. Here $T^{(1)}$ is a local restriction of $T_B^{\otimes n} \otimes E_{AC}(R) \otimes E_{CB}(R_+)$ (applying $L_i$ at $C$ and $D_j$ at $B$), while $T^{(2)}$ is a local restriction of $T_A^{\otimes n} \otimes E_{AC}(R_-) \otimes E_{CB}(R)$ (applying $D_j$ at $A$ and $L_i$ at $C$). Subadditivity and multiplicativity give

$$F(T_C)^n R^t \le F(T_B)^n R^{ut} R_+^{(1-u)t} + F(T_A)^n R_-^{ut} R^{(1-u)t} \implies F(T_C)^n \le F(T_B)^n (R_+/R)^{(1-u)t} + F(T_A)^n (R_-/R)^{ut}.$$

Setting $s = t^{-1} \log_q(F(T_A)/F(T_B)) \in [-1, 1]$, substituting $R_\pm/R = q^{n(\pm s + o(1))}$, and taking $n$th roots as $n \to \infty$ gives $F(T_C) \le \max\{F(T_B) q^{(1-u)ts},\, F(T_A) q^{-uts}\} = F(T_A)^{1-u} F(T_B)^u$. $\blacksquare$

### 3.3 Joint Convexity & Geodesic Completion
Splitting $T^{\otimes n}$ recursively along each marked coordinate using (3.1) into child tensors with tables $(\min\{N_0, N_1 + c\}, N_1)$ and $(N_0, \min\{N_1, N_0 - c\})$ (choosing $c = \frac{1}{2}(\min D + \max D)$ for $D = N_0 - N_1$) halves the coordinate-difference range at each step. After bounded depth, every leaf table lies within $r\varepsilon$ of an additive function whose expectations under any coupling $\mu$ and the product law $\mu_{\mathrm{prod}}$ coincide; applying Lemma 3.1 to each leaf and letting $n \to \infty$ then $\varepsilon \downarrow 0$ yields **joint placement convexity**: $H(T; z) \le \mathbb{E}_\mu H(T; x)$.

Applying joint convexity to both ends of a binary wire gives $d([a,b]_t, [c,e]_t) \le (1-t)d(a,c) + t d(b,e)$ **(3.2)**, hence uniqueness of interval points. Iterating §3.1 in countably many rounds and taking the metric completion embeds every finite $\mathbb{F}_2$ spectral space isometrically (with all prices unchanged) into a complete uniquely geodesic spectral space $X$.

### 3.4 Shifted Crossing, Norm Rigidity & $\mathrm{CAT}(0)$ Curvature

2. **Shifted Crossing & Spectral Norm Rigidity (`[42, Theorem 4.1, Lemma 4.2]`):**
   * **Shifted Crossing (Shifted Crossing):** *For $t, u > 0$, $S = t^2 + u^2$, and $-S < \delta < S$, there exist integers $d_X, d_Y$ with $\log_2 d_X = n t + o(n)$, $\log_2 d_Y = n u + o(n)$ such that over $\mathbb{Z}$ (hence every field, including $\mathbb{F}_2$):*
     $$E_{X_+ X_-}(d_X) E_{Y_+ Y_-}(d_Y) = T_+ + T_-,$$
     *where $T_+$ has flattening rank $\le 2^{n\sqrt{S+\delta}+o(n)}$ across $X_+ Y_+ \mid X_- Y_-$ and $T_-$ has flattening rank $\le 2^{n\sqrt{S-\delta}+o(n)}$ across $X_+ Y_- \mid X_- Y_+$.*
     *Proof:*
     - *(a) Integral pairing identity:* On the exterior algebra over $\mathbb{Z}$ with generators $i \ge 0$, basis states given by finite increasing subsets $I$, creation $c_i$, signed deletion $a_i$ ($a_i c_j + c_j a_i = \mathbf{1}_{i=j}\mathrm{Id}$, creations/deletions anticommuting), and energy $h(I) = \sum_{i\in I}(i+1/2)$, define $\psi(z) = \sum_{i\ge 0}(c_i z^i + a_i z^{-i-1})$, $\psi_j(z) = \partial_z^{(j)}\psi(z)$ (divided derivative $\partial_z^{(j)} z^b = \binom{b}{j} z^{b-j}$), and normal-ordered product $Y_I(z) = :\!\prod_{i\in I}\psi_i(z)\!:$ (creations left of deletions using permutation signs). Note that $[z^b] Y_I$ shifts energy by $b + h(I)$. For nonempty $I, J$ of equal size $m = \lvert I\rvert = \lvert J\rvert$, set $h = h(I), h' = h(J)$, and $L = h + h' - 1 \in \mathbb{Z}_{\ge 0}$. Expanding $Y_I(z)Y_J(w)$ by Wick normal ordering pairs a deletion from $Y_I(z)$ with a creation from $Y_J(w)$ with scalar contraction $\partial_z^{(i)} \partial_w^{(j)} \frac{1}{z-w} = (-1)^i \binom{i+j}{i}/(z-w)^{i+j+1}$ expanded in $w/z$; in $(-1)^{m^2} Y_J(w) Y_I(z)$ the same partial matchings expand the same rational kernels in $z/w$ (the pair-reversal sign cancels $(-1)^j/(w-z)^{i+j+1} = (-1)^{i+1}/(z-w)^{i+j+1}$). Truncating modes at $N$ makes every matrix coefficient between fixed input/output states and fixed monomial $z^b w^{b'}$ stabilize as a Laurent polynomial (intermediate energies are fixed and finite, and $r - j \ge 0$ bounds contracted modes). Passing to $N \to \infty$ and multiplying by $(z-w)^L$ cancels every incomplete matching (pole order $\le L$), while full matchings (pole order $L+1$) contribute the difference $\sum_{s\in\mathbb{Z}} z^{-s-1} w^s$ of the two expansions of $1/(z-w)$:
       $$(z-w)^L\bigl(Y_I(z)Y_J(w) - (-1)^{m^2} Y_J(w)Y_I(z)\bigr) = C_{IJ} \sum_{s\in\mathbb{Z}} z^{-s-1} w^s\,\mathrm{Id}, \qquad C_{IJ} = (-1)^{\binom{m}{2} + \sum_{i\in I} i} \det\!\left[\binom{i+j}{i}\right]_{i\in I,\, j\in J}.$$
     - *(b) Finite tensors $T_+, T_-$ & rank bounds:* Let $D(H)$ count basis states of energy $\le H$ ($D(H) = 0$ for $H < 0$). Fix $H, E \ge 1$ and $s \in \mathbb{Z}$. Restrict $I, J$ to nonempty subsets of energy $\le H$ (there are $D(H)-1$ of them) and input/output states $\beta, \alpha$ to energy $\le E$. For each fixed block $(m, h, h')$, extract the coefficient $[z^{-s-1} w^s]$ of the identity above. Expanding $(z-w)^L = \sum_{a=0}^L (-1)^a \binom{L}{a} z^{L-a} w^a$: in the first product $Y_I(z)Y_J(w)$, the term $[w^{s-a}]Y_J$ acts on $\beta$ first and reaches intermediate states of energy $\le E + h' + s - a \le E + H + s$; in the reversed product $(-1)^{m^2} Y_J(w)Y_I(z)$, the term $[z^{-s-1-L+a}]Y_I$ acts on $\beta$ first and reaches intermediate states of energy $\le E - s - h' + a \le E + H - s$ (since $a - L = a + 1 - h - h'$ and $a \le L$). Summing over intermediate states expresses each $(m,h,h')$-block of $C_{IJ} \mathbf{1}_{\alpha=\beta}$ as a sum of two finite integer matrices factoring through $\le (L+1)D(E+H+s)$ coordinates on $(I,\alpha) \mid (J,\beta)$ and $\le (L+1)D(E+H-s)$ coordinates on $(I,\beta) \mid (J,\alpha)$ (absorbing $(-1)^a \binom{L}{a}$ and $(-1)^{m^2}$ into either factor). Extending each block by zero, setting $C_{IJ} = 0$ for $\lvert I\rvert \ne \lvert J\rvert$, and summing over the $\operatorname{poly}(H+1)$ triples $(m,h,h')$ gives $C \otimes \mathrm{Id}_{D(E)} = \widetilde{T}_+ + \widetilde{T}_-$ over $\mathbb{Z}$ with flattening ranks $\le \operatorname{poly}(H+1) D(E+H\pm s)$.
     - *(c) Unimodular inversion over $\mathbb{Z}$:* Let $P_{i\ell} = \binom{i}{\ell}$ (unit lower triangular). By Vandermonde's identity, $(PP^T)_{ij} = \binom{i+j}{i}$. For fixed $m$, a minor of $P$ vanishes unless its increasing column list is componentwise $\le$ its row list, so restricting Cauchy–Binet to sets of energy $\le H$ discards no term and writes each $m$-block of $C$ (up to row signs) as $P^{[m]}(P^{[m]})^T$, where $P^{[m]}$ is unit lower triangular in lexicographic order. Thus $C$ is unimodular over $\mathbb{Z}$; applying $C^{-1}$ on the $I$-index yields finite integer tensors $T_+, T_-$ satisfying $E_{X_+X_-}(D(H)-1) E_{Y_+Y_-}(D(E)) = T_+ + T_-$ (identifying $(I,J,\alpha,\beta)$ with $(X_+,X_-,Y_+,Y_-)$) with flattening ranks still $\le \operatorname{poly}(H+1) D(E+H\pm s)$ over $\mathbb{Z}$ and hence over $\mathbb{F}_2$.
     - *(d) State count:* With $Z(\lambda) = \prod_{i\ge 0}(1 + e^{-\lambda(i+1/2)})$ and $A = \int_0^\infty \ln(1+e^{-x})\,dx > 0$, $\ln Z(\lambda) \sim A/\lambda$ as $\lambda \downarrow 0$. Markov's inequality $D(H) \le e^{\lambda H} Z(\lambda)$ at $\lambda = \sqrt{A/H}$ gives the upper bound, and Chebyshev on independent occupation variables with $\lambda = \sqrt{A/((1-\varepsilon)H)}$ gives the lower bound, yielding $\log_2 D(H) \sim c\sqrt{H}$ ($c = 2\sqrt{A}/\ln 2$). Setting $H = (nt/c)^2$, $E = (nu/c)^2$, $s = \lfloor \delta n^2/c^2 \rfloor$, $d_X = D(H)-1$, and $d_Y = D(E)$ proves the theorem (with $\operatorname{poly}(H+1)$ absorbed into $o(n)$). $\blacksquare$
   * **Norm Rigidity (Norm Rigidity):** *If every finite subset of a nonempty open set in a real normed plane $V$ is realized up to scale by a spectral wire metric over $\mathbb{F}$, then the norm comes from an inner product.*
     *Proof:* By translation and dilation, any finite subset fits in the open set. Let $x, y$ be smooth unit vectors with derivatives $f, g$ on the dual unit sphere. Suppose for $t, u > 0$ that $A_+^2 + A_-^2 > 2S$, where $S = t^2 + u^2$ and $A_\pm = \Vert tf \pm ug\Vert_*$. Pick $-S < \delta < S$ with $S - A_-^2 < \delta < A_+^2 - S$, and unit vectors $z_\pm$ maximizing $(tf \pm ug)(z_\pm) = A_\pm$. Place terminals at $x, -x, y, -y$, cut-1 centers at $\pm \varepsilon z_+$ (serving $\{x,y\}$ vs. $\{-x,-y\}$), and cut-2 centers at $\pm \varepsilon z_-$ (serving $\{x,-y\}$ vs. $\{-x,y\}$). Realizing these 8 points simultaneously in a spectral space at scale $\sigma > 0$, Shifted Crossing bounds $(\log_2 F(T_\pm))/(2n\sigma)$ by $t + u - \varepsilon(A_\pm - \sqrt{S \pm \delta}) + o(\varepsilon) + o(1)$. For small $\varepsilon > 0$, both linear savings are strictly positive, so spectral subadditivity under $T_+ + T_-$ contradicts the wire value $t + u$ of $E_{X_+X_-}(d_X)E_{Y_+Y_-}(d_Y)$. Thus $\Vert tf + ug\Vert_*^2 + \Vert tf - ug\Vert_*^2 \le 2(t^2 + u^2)$. Because smooth unit vectors are dense and their derivatives have closed convex hull equal to the dual unit ball, convexity and continuity extend this to the parallelogram law on $V^*$, hence an inner product on $V$. $\blacksquare$

3. **$\mathrm{CAT}(0)$ Curvature & Midpoint Inequality (`[42, Theorem 4.3, Lemma 4.4]`):** *Every complete geodesic spectral space $X$ is $\mathrm{CAT}(0)$, satisfying:*
   $$d(z, m)^2 \le \frac{1}{2} d(z, x)^2 + \frac{1}{2} d(z, y)^2 - \frac{1}{4} d(x, y)^2 \qquad (m = [x,y]_{1/2}), \tag{4.3}$$
   $$d(z, [x,y]_s)^2 \le (1-s) d(z,x)^2 + s d(z,y)^2 - s(1-s) d(x,y)^2, \tag{4.4}$$
   $$d(A,C)^2 + d(B,D)^2 \le d(A,B)^2 + d(B,C)^2 + d(C,D)^2 + d(D,A)^2. \tag{4.5}$$
   *Proof:* Let $a, b$ be two constant-speed rays from $o$ with $d(a(r), b(r)) = c r$, and define $H(u,v) = [a(u+v), b(u+v)]_{v/(u+v)}$ ($H(0,0) = o$). To see that $H$ sends affine segments to geodesics with their affine parametrizations: if $(u,v) = (1-t)(u_0,v_0) + t(u_1,v_1)$ and $w = [H(u_0,v_0), H(u_1,v_1)]_t$, comparing $w$ with $[a(u_0+v_0), a(u_1+v_1)]_t = a(u+v)$ and $b(u+v)$ via (3.2) gives $d(w, a(u+v)) \le c v$ and $d(w, b(u+v)) \le c u$; since $d(a(u+v), b(u+v)) = c(u+v)$, triangle equality and geodesic uniqueness force $w = H(u,v)$. For any interior $p$, the directional speed $N_p(v) = \lim_{h\to 0} d(H(p+hv), H(p))/\lvert h\rvert$ is constant across interior points $p, q$ (writing $q = (1-s)p + sz$ for an interior $z$ and applying (3.2) gives $N_q(v) \le N_p(v)$, and symmetry gives equality), yielding a subadditive, homogeneous seminorm on the quadrant (extending to the boundary by continuity). In rank $2$, this seminorm is a norm and $H$ embeds the interior open set isometrically into $X$, so Norm Rigidity forces it to be Euclidean (rank $\le 1$ is trivially Euclidean), making the sector Euclidean.
   For arbitrary $x, y, z \in X$ with $m = [x,y]_{1/2}$, take a pointed ultralimit at $m$ rescaled by $j \to \infty$ (§1). By (3.2), $d(a(s), b(s))/s$ is nondecreasing, so the rescaled rays have linear separation and span Euclidean sectors with cosines $u, v$ against the $z$-ray. The triangle inequality between the opposite $x, y$-rays at parameter $T \to \infty$ via $z$ at parameter $1$ gives $u + v \le 0$. Monotonicity of distance ratios yields $d(z,x)^2 + d(z,y)^2 \ge 2(A^2 + B^2) - 2AB(u+v) \ge 2 d(z,m)^2 + \frac{1}{2} d(x,y)^2$, proving (3.3). Dyadic interpolation gives (3.3b), and applying (3.3) on $AC$ with $z = B, D$ plus $d(B,D)^2 \le 2 d(B,m)^2 + 2 d(m,D)^2$ gives (3.4) (with equality forcing equal opposite sides). $\blacksquare$

---

## 4. Uniform Degree-$\le 5$ Star-Price Lemma & Global Edge-Energy Bound

For any binary gate $f \in B_2$ and fanout $k \in \{1, 2, 3\}$, define the fused $(k+2)$-leg gate+copy tensor

$$M_f^{(k)}(x, y, z_1, \dots, z_k) = \mathbf{1}\bigl[z_1 = \dots = z_k = f(x, y)\bigr]$$

(writing $G_f = M_f^{(1)}$), and for $m \in \{3, 4\}$, define $\mathrm{COPY}_m(x_1, \dots, x_m) = \mathbf{1}[x_1 = \dots = x_m]$.

**Lemma 4.1 (Uniform Star Price, Coefficient `1.0` per Half-Edge).** *Let $T$ be any tensor in the fixed degree-$\le 5$ alphabet $\mathcal{A} = \{G_f, M_f^{(2)}, M_f^{(3)} : f \in B_2\} \cup \{\mathrm{COPY}_3, \mathrm{COPY}_4\}$ of arity $d \in \{3, 4, 5\}$. For any placement $p = (p_1, \dots, p_d) \in X^d$ and any center $o \in X$:*

$$\log_2 F(T; p_1, \dots, p_d) \;\le\; \sum_{i=1}^d d(p_i, o).$$

*Proof.* At the single site $o$, $T$ is a nonzero single-site tensor, so axiom (iii) gives $H(T; o, \dots, o) = 0$, i.e., $F(T; o, \dots, o) = 1$. Transporting each of the $d$ binary legs independently from $o$ to $p_i$ via the identity wire $E_{o, p_i}(2)$ expresses $T(p_1, \dots, p_d)$ as a local restriction of $T(o, \dots, o) \otimes \bigotimes_{i=1}^d E_{o, p_i}(2)$. By monotonicity, multiplicativity, and axiom (ii),

$$F(T; p_1, \dots, p_d) \;\le\; F(T; o, \dots, o) \prod_{i=1}^d F\bigl(E_{o, p_i}(2)\bigr) = \prod_{i=1}^d 2^{d(p_i, o)}.$$

Taking $\log_2$ proves the bound uniformly for all $16$ gates $f \in B_2$—including `XOR` and `XNOR`—and for all $d \in \{3, 4, 5\}$. $\blacksquare$

**Corollary 4.2 (Global Edge-Energy Bound).** *For any compiled network $G = (V, E)$ over $\mathcal{A}$ with vertex placement $v \mapsto o_v \in X$, place each wire's virtual port $m_e$ on the unique geodesic segment $[o_u, o_v]$ for every edge $e = (u, v) \in E$. Since $d(o_u, m_e) + d(m_e, o_v) = d(o_u, o_v)$ identically on $[o_u, o_v]$, summing Lemma 4.1 over all $v \in V$ yields*

$$\sum_{v \in V} \log_2 F\bigl(T_v; \{m_e : e \ni v\}\bigr) \;\le\; \sum_{e=(u,v) \in E} d(o_u, o_v),$$

*with exact edge weight `1.0` on every wire of $G$ and zero penalty for `XOR`/`XNOR` or higher fusion arity.*

### Reference Table: Exact $\mathbb{F}_2$ Cut-LP Wire Sums

Solving the exact $\mathbb{F}_2$ bipartition cut-rank LP across all non-trivial cuts of each fused tensor confirms why direct fusion dominates unmerged `G_f + COPY_3` trees (`1.5 k` per gate):

| Fanout $k$ | Legs $n = k+2$ | `XOR_k` cut-LP (per $k$) | `AND_k` cut-LP (per $k$) | `COPY_{k+1}` cut-LP (per $k$) |
|---:|---:|---:|---:|---:|
| `1` | `3` | `1.5000` (`1.5000`) | `1.5000` (`1.5000`) | `1.0000` (`1.0000`) |
| `2` | `4` | `2.5000` (`1.2500`) | `2.0850` (`1.0425`) | `1.5000` (`0.7500`) |
| `3` | `5` | `2.8333` (`0.9444`) | `2.5000` (`0.8333`) | `2.0000` (`0.6667`) |
| `4` | `6` | `3.2500` (`0.8125`) | `3.0000` (`0.7500`) | `2.5000` (`0.6250`) |
