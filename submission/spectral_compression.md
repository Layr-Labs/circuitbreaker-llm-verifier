# Wire-Network Energy Contraction (`Theorem 13.1`)

> **Scope:** Self-contained distillation of `[42, Sections 12–13]`, supplying the $O(dm/h^{2a})$ internal width bound used in `descent.md` and the $2^{-T}$ width decay used in `resists.md`.

---

## 1. Motif Conversion from Metric Inequalities (`Theorem 12.1`)

Fix a finite set of parties, a multiset $D$ of demand edges with positive rational masses $p_e$, and a connected spanning multigraph $S$ of supply edges with masses $q_e$. For integer widths $b = (b_e)_{e \in D}$, let $W_D(b)$ be the product of identity (wire-equality) tensors of dimension $2^{b_e}$ on $e \in D$, and define weighted width energies:
$$\|b\|_p^2 = \sum_{e \in D} \frac{b_e^2}{p_e}, \qquad \|c\|_q^2 = \sum_{e \in S} \frac{c_e^2}{q_e}.$$
For a spectral placement $F$ over $\mathbb{F}$ with wire pseudometric $d_e$, duality gives $\log_2 F(W_D(b)) = \sum_{e \in D} b_e d_e$.

**Theorem (`Theorem 12.1`):** If $\sum_{e \in D} p_e d_e^2 \le H \sum_{e \in S} q_e d_e^2$ holds for every spectral point over $\mathbb{F}$, then for every $H' > H$ and all $b$, there is an exact tensor-sum identity
$$W_D(b) = \sum_{\alpha} \Bigl(\bigotimes_v L_{v,\alpha}\Bigr) W_S(c_\alpha), \qquad \|c_\alpha\|_q^2 \le H' \|b\|_p^2 + O(1),$$
where the maps $L_{v,\alpha}$ use finitely many scalars $\kappa \in \mathbb{F}$ satisfying fixed integer polynomial equations, each index $\alpha$ has $O(M+1)$ magnitude ($M = \max_e b_e$), and descriptions are computable in $\operatorname{poly}(M+1)$ time.
*Proof:* Proved in full in `spectral_foundations.md` (§2) via rational-grid rounding, strict spectral comparison (`[42, Lemma 2.2]`), and $u$-copy supply-payload grouping.

---

## 2. Iterated Compression (`Theorem 13.1`)

Consider a directed loop-free multigraph of base degree $d_0 \ge 4$ over lanes $x \in \{0,1\}^h$, with $P_0$ initial positions, maximum arc width $W_0$, and total wire energy $L_0 = \sum_e b_e^2 / p_e$.

1. **Shrinking substep:** Applying `Theorem 12.1` to the six-party motif (`Lemma 12.2`, proved in full in `spectral_foundations.md` §3 with constant $31/16 < H' < 2$) on $K$ merged positions contracts the position count by $K$ while shrinking wire energy by a fixed factor $\rho < 1$ (up to $O(P^2)$ rounding error from splitting widths across integral slots).
2. **Degree refresh via ports:** Merging $K$ positions raises degree to an expander order $D$. Replacing all-pairs port demands by sparse expander wires from `ports.md` restores base degree $d_0$ while inflating energy by a constant $C_*$ **independent of $D$**.
3. **Block iteration:** Choose a fixed integer $s_0$ with $C_* \rho^{s_0} \le 1/4$, and define one compressor block as $s_0$ shrinking substeps followed by one degree refresh (consuming $b_0$ lane coordinates and dividing positions by $\kappa_0 > 2$). After block $i$ ($P_i = P_0 / \kappa_0^i$),
   $$L_{i+1} \le \frac{1}{4} L_i + c P_i^2 \implies L_T \le 4^{-T}\!\left(L_0 + 4c P_0^2 \sum_{i=0}^{T-1} (4/\kappa_0^2)^i\right) = 4^{-T}\bigl(L_0 + O(P_0^2)\bigr).$$
4. **Width & descriptor bounds (`Lemma 13.3`):** By Cauchy–Schwarz ($\sum b_e \le \sqrt{L_T}$ for normalized masses), after $T$ blocks:
   $$\sum_{e \text{ final}} b_e \le 2^{-T}\bigl(\sqrt{L_0} + O(P_0)\bigr).$$
   In `descent.md` ($T = s = \lceil 2a \log h \rceil$, $P_0 = mLR$, $\sqrt{L_0} = O(PB)$, $d = BLR$), this yields total internal wire width $O(dm / h^{2a})$. Each intermediate field length grows by at most $C^{T}$ (or $C^{T^2}$ across all levels), and each final vertex uses at most $C^T$ motif occurrences. $\blacksquare$
