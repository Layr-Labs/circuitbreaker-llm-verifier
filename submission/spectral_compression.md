# Wire-Network Energy Contraction (`Theorem 13.1`)

> **Scope:** Self-contained distillation of `[42, Sections 12–13]`, including the complete global six-party wiring construction (`Lemma 13.2`, `§13.3`, `§13.4`, `§13.5`), supplying the $O(dm/h^{2a})$ internal width bound used in `descent.md` and the $2^{-T}$ width decay used in `resists.md`.

---

## 1. Motif Conversion from Metric Inequalities (`Theorem 12.1`)

Fix a finite set of parties, a multiset $D$ of demand edges with positive rational masses $p_e$, and a connected spanning multigraph $S$ of supply edges with masses $q_e$. For integer widths $b = (b_e)_{e \in D}$, let $W_D(b)$ be the product of identity (wire-equality) tensors of dimension $2^{b_e}$ on $e \in D$, and define weighted width energies:
$$\|b\|_p^2 = \sum_{e \in D} \frac{b_e^2}{p_e}, \qquad \|c\|_q^2 = \sum_{e \in S} \frac{c_e^2}{q_e}.$$
For a spectral placement $F$ over $\mathbb{F}$ with wire pseudometric $d_e$, duality gives $\log_2 F(W_D(b)) = \sum_{e \in D} b_e d_e$.

**Theorem (`Theorem 12.1`):** If $\sum_{e \in D} p_e d_e^2 \le H \sum_{e \in S} q_e d_e^2$ holds for every spectral point over $\mathbb{F}$, then for every $H' > H$ and all $b$, there is an exact tensor-sum identity
$$W_D(b) = \sum_{\alpha} \Bigl(\bigotimes_v L_{v,\alpha}\Bigr) W_S(c_\alpha), \qquad \|c_\alpha\|_q^2 \le H' \|b\|_p^2 + O(1),$$
where the maps $L_{v,\alpha}$ use finitely many scalars $\kappa \in \mathbb{F}$ satisfying fixed integer polynomial equations, each index $\alpha$ has $O(M+1)$ magnitude ($M = \max_e b_e$), and descriptions are computable in $\operatorname{poly}(M+2)$ time.
*Proof:* Proved in full in `spectral_foundations.md` (§2) via rational-grid rounding, strict spectral comparison (`Lemma 2.2`), and $u$-copy supply-payload grouping.

---

## 2. Global Six-Party Wiring & Iterated Compression (`Theorem 13.1`)

Consider a directed loop-free multigraph of base degree $d \ge 4$ over lanes $x \in \{0,1\}^h$, with $P$ positions, base vertex label $x_u$, slot index, and lane displacement $\tau_e$ per base arc $e$, maximum arc width $W$, and total wire energy $L = \sum_e b_e^2 / p$ ($p = 1/(Pd)$).

### 2.1 Packing the Wire Slots (`[42, Lemma 13.2]`)

Fix $K = 2^{2d+1} d$ and $Q = 3K/4$.

1. **Greedy coloring & lane split:** Color the base graph greedily with $2d+1$ colors. Split the consumed lane coordinates as $(U, \hat{h}, j, g)$, where $U \in \{0,1\}^{2d+1}$ supplies one bit per color, $\hat{h}$ indexes the $d$ outgoing slots, $j \in \mathbb{F}_2^{\log_2 J}$ is a tag, and $g$ is the remaining lane. Mark a position **thick** if its base-color bit in $U$ is $1$, and **thin** otherwise. Along any base arc, endpoint colors are distinct, so the two endpoint tests use independent free bits of $U$ (independently of $\hat{h}$), and each of the four endpoint types occurs $K/4$ times per $(x, j, g)$ across $(U, \hat{h})$.
2. **Thick packing & thin $CD$-assignment:** For each $(x, j, g)$, merge all $K$ thick positions there into one new position with base $(x, j)$ and lane $g$, yielding $P' = P/K$ new positions. Concatenate the $K/4$ thick–thick wires of each base arc for fixed $(j, g)$ into one bundle $A \to B$. For every remaining wire, choose a thin end for $C$ and the other for $D$ (using original direction $C \to D$ on thin–thin wires), and assign each thin $(x, U, \hat{h}, j, g)$ to the bundle with source $(x, j + \phi_x, g)$ on outgoing slot $\hat{h}$. Each bundle receives $d(K/(2d)) = K/2$ originally outgoing and $d(K/(4d)) = K/4$ incoming-from-thick wires, totaling $Q = 3K/4$ $CD$-demands.
3. **Distinct bases via tag offsets:** Writing $L_x = \{0\} \cup \{\tau_f^{\text{tag}} : f \text{ leaves } x\}$, choosing offsets $\phi_x$ greedily so $\phi_x \notin \tau_e^{\text{tag}} + L_x$ and $\phi_x + \phi_y \notin \tau_e^{\text{tag}} + L_x + L_y$ (possible for any power of two $J > 2d((d+1) + (d+1)^2)$) ensures $A, B, D^* = \pi(D)$ always have distinct new bases in every motif. Every new position has $d$ incoming and $d$ outgoing bundles, so each of $A, B, D^*$ occurs exactly $dQ$ times per new position.

### 2.2 Shrinking Substep (`[42, §13.3]`)

Fix $31/16 < H' < 2$ in `Theorem 12.1` (using `Lemma 12.2` from `spectral_foundations.md` §3, with $r = 1/3$ and supply masses $q_e$ summing to $1+r = 4/3$ on each of $G_1, G_2$) and $0 < \delta_0 < 1$ so $\rho = H'/(2(1-\delta_0)) < 1$. For any sufficiently large power-of-two output degree $d'$:

1. **Bundle splitting & motif conversion:** Divide each bundle's $K/4$ thick–thick payload as evenly as possible into $Q = 3K/4$ integral pieces and pair each with one $CD$-demand. Giving $AB, CD$ masses $rp, p$ ($rQ = K/4$) preserves total bundle mass; even integer splitting adds at most $Q/4$ squared-width rounding per bundle, so demand energy is $\le L + O_d(P^2)$. Applying `Theorem 12.1` to each of the $P' d Q = O_d(P)$ motifs (additive $O(1/p)$ per motif) bounds total supply energy on $G_1 \cup G_2$ by $H' L + O_d(P^2)$.
2. **Global choice of Layout 1 vs. Layout 2:** Because `Theorem 12.1` holds before identifying parties, we pick one layout globally for the entire term list, choosing the group ($G_1$ or $G_2$) with smaller total supply energy (with deterministic tie-breaking). Layout 1 sends every thin position to $A$ of its bundle, places $M$ at $A$ and $N$ at $D^*$ (absorbing $G_1$ locally), and keeps $BC, BN, CN, DM$ as inter-site arcs; Layout 2 swaps $A \leftrightarrow B$ and $M \leftrightarrow N$. Keeping the cheaper layout halves supply energy to $\le \frac{1}{2} H' L + O_d(P^2)$.
3. **Degree regularization:** With new arc mass $p' = 1/(P' d') = pKd/d'$, replace each surviving type-$e$ arc by $m_e = \lfloor p q_e / p' \rfloor$ parallel arcs (taking $d'$ large enough that $m_e > 0$ and $m_e p' \ge (1-\delta_0) p q_e$); since each role occurs $dQ$ times, total degree per direction is $dQ \sum_e m_e \le dQp(1+r)/p' = d'$ (padded with cyclic zero-width arcs). Splitting each surviving width $b$ evenly across $m_e$ slots incurs at most $b^2/(m_e p') + m_e/(4p')$, giving
   $$L_{\text{new}} \le \rho L + O_{d,d'}(P^2), \qquad \rho = \frac{H'}{2(1-\delta_0)} < 1.$$

### 2.3 Degree Refresh via Ports (`[42, §13.4]`)

Let $d_H, \gamma_H$ be the degree and Poincaré constant of the loop-free port graphs in `ports.md` (§1), and fix a power-of-two base degree $d_0 \ge \max\{4, d_H + 1\}$. Choose the final shrinking step's output degree $D$ to be a port-graph order. Consuming $\log_2 D$ lane coordinates for port index $j$, each $(x, g)$ block of $D$ ports concatenates its $D$ old wires along each base arc $e$ into one external wire of mass $p' = 1/(Pd_0) = Dp/d_0$, costing $\le d_0 \sum_j b_j^2 / p$. Inside each block, tying old half-wires to the external segments creates two copies of all-pairs port demands of mass $p$ (total energy $\le 2L$), supplied by directed port-expander arcs of mass $p'$. By `ports.md` (§1–2), $\sum_{\text{int}} p d_e^2 \le (2\gamma_H d_0 / d_H) \sum_{\text{exp}} p' d_e^2$. Applying `Theorem 12.1` with $H' = 2\gamma_H d_0 / d_H + 1$ and padding each port to $1 + d_H$ arcs per direction restores degree $d_0$ with
$$L_{\text{new}} \le C_* L + O_D(P^2), \qquad C_* = d_0 + 2H' \text{ (independent of } D\text{)}.$$

### 2.4 Block Iteration, Width Decay & $C^T$ Local Complexity (`Theorem 13.1`, `[42, §13.5]`)

Choose a fixed integer $s_0$ with $C_* \rho^{s_0} \le 1/4$, and define one **compressor block** as $s_0$ shrinking substeps (with fixed power-of-two degrees ending at a port order $D$) followed by one degree refresh to $d_0$, consuming $b_0$ lane coordinates and dividing positions by $\kappa_0 > 2$. After block $i$ ($P_i = P_0 / \kappa_0^i$),
$$L_{i+1} \le \frac{1}{4} L_i + c P_i^2 \implies L_T \le 4^{-T}\!\left(L_0 + 4c P_0^2 \sum_{i=0}^{T-1} (4/\kappa_0^2)^i\right) = 4^{-T}\bigl(L_0 + O(P_0^2)\bigr).$$
By Cauchy–Schwarz ($\sum b_e \le \sqrt{L_T}$ for normalized masses), after $T$ blocks:
$$\sum_{e \text{ final}} b_e \le 2^{-T}\bigl(\sqrt{L_0} + O(P_0)\bigr).$$
In `descent.md` ($T = s = \lceil 2a \log h \rceil$, $P_0 = mLR$, $\sqrt{L_0} = O(PB)$, $d = BLR$), this yields total internal wire width $O(dm / h^{2a})$.

**Linear-in-$T$ exponential ($C^T$) field and motif bounds:** In each of the $s_0 + 1$ fixed substeps inside one block, every bundle concatenates at most $K$ (or $D$) incoming fields, `Theorem 12.1` produces supply widths $c_\alpha$ and index magnitudes bounded by $O(W + 1)$ where $W$ is the incoming max width, and each new position receives at most a fixed constant $C_1$ of immediate preimages, maps, and field descriptions. Iterating $W_{\text{next}} \le C_1(W + 1)$ across the $(s_0 + 1)T$ substeps yields max intermediate field length $\le C^T(W_0 + 1)$ and at most $C^T$ occurrences of original factors, bit fields, and scalar monomials (of degree $\le C^T(W_0 + 1)$) per final vertex, for a constant $C$ depending only on the fixed block parameters. $\blacksquare$

### 2.5 Admissible-History Enumeration (`[42, Lemma 13.3]`)

**Lemma (`Lemma 13.3`):** *Under `Theorem 13.1`, suppose $P_0 \le V$, $W_0 \le V^{O(1)}$, and $T = O(\log V)$. A nondeterministic RAM with $O(\log V)$-bit words enumerates all admissible histories $\tau$ in bijection with valid compressor terms in $O(P_0 \operatorname{polylog}(2V))$ bit operations.*

*Proof:* Store level, slot, and position records in direct-product arrays indexed by $O(\log V)$-bit addresses (disjoint address ranges per level; blank space needs no initialization, since positions $\le P_0$, levels $\le O(\log V)$, and all degrees/templates inside a compressor block are fixed so each position has at most $C_1$ records of $O(1)$ words per level). Represent each field by its `(source, offset, length)` triple; when concatenated fields are repartitioned, intersect the two interval lists to obtain the copied slices. Represent each local map by its motif, role, fixed template, demand widths, and term index (including the numerical data checking total payload widths on all motif edges, without writing out bit-level selectors). Each shrinking substep executes three $O(P_0 \operatorname{polylog}(2V))$-step scans:
1. *Coloring & bundle lists:* Scan the base graph to compute greedy $(2d+1)$-colors and tag offsets $\phi_x$, bin thick–thick and $CD$ arcs into bundle lists ordered by relative XOR lane coordinates, and record bundle slice offsets.
2. *Term guessing & global layout choice:* In fixed motif order, nondeterministically guess one admissible term index per motif (rejecting out-of-range/invalid grid or payload indices using fixed rational tables), accumulate the total supply energies of Layouts 1 and 2 in $O(\log V)$-bit cleared-denominator integers, and select the cheaper layout with deterministic tie-breaking.
3. *Placement & slot numbering:* Append each old position once to its selected destination's preimage list, generate surviving and zero-width padding slots, sort each position's incoming/outgoing slots by width-independent relative motif/role/subdivision keys, and write destination slot numbers and XOR displacements back to the base arc records.

Each degree refresh scans the $D$-port blocks in $O(P_0 \operatorname{polylog}(2V))$ steps, pairing the $D$ arcs per base arc, recording the internal port-motif terms (one per block, preserving exact `Theorem 13.1` field bounds $O_D(W+1)$), and padding deficits to $1 + d_H$ arcs in cyclic order with zero-width arcs. All operations use only comparisons, bit shifts, and $O(\log V)$-bit word arithmetic. Summing over $O(\log V)$ substeps gives $O(P_0 \operatorname{polylog}(2V))$ total operations (with an absolute constant polylogarithmic exponent), and accepting paths are in exact bijection with admissible histories $\tau$ and valid compressor terms. $\blacksquare$
