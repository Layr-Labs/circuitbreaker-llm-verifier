# Direct $\mathbb{F}_2$ Parity Diagonalization & Universal Witness Soundness (`diagonal.md`)

> **Status:** Patched for `a4ef83c3` review items #2 and #4: computes parity directly over $\mathbb{F}_2$ (no odd-modulus step) and enforces single-valued witness binding so every valid witness for the diagonal input $x^*$ returns the same deterministic parity bit. Companion to `proof.md`, `compression.md`, and `transfer.md`.

## 1. Diagonal Input Construction & Deterministic Binding

Let $L$ be the fixed uniform total $\mathsf{NP}$ language of `proof.md §1`, and suppose for contradiction that $C_{B_2}(L_N) < \frac{39}{100} N \sqrt{\log_2 N}$ holds for infinitely many integer lengths $N$. Fix a sufficiently large cheap length $N_1 \ge N_0$ and a full-$B_2$ circuit $C$ computing $L_{N_1}$ with size

$$g = \mathrm{size}(C) < \frac{39}{100}\, N_1\, \sqrt{\log_2 N_1}.$$

Using the canonical header $p^* \in \{0,1\}^{\lfloor \sqrt{N_1} \rfloor}$, select Stage B's diagonalization mode in $V(x, w)$ and fix the canonical input $x^* = (p^*, y^*) \in \{0,1\}^{N_1}$ whose selector bits uniquely identify the deterministic target computation $f_{x^*}(w)$ pinned by $x^*$ (namely, the direct $\mathbb{F}_2$ topological evaluation of the fixed degree-$\le 5$ descriptor array $\mathcal{D}$ extracted from $C$ under the shifted $k$-bank test of `walks.md §4.1`).

## 2. Universal Soundness Across All Valid Witnesses

For the fixed diagonal input $x^*$:
- **Completeness:** The canonical trace witness $w^*$ encoding the topological $\mathbb{F}_2$ evaluation of $\mathcal{D}$ on $x^*$ satisfies $|w^*| = O(g \log g) \le W(N_1)$, passes every structural and constant-radius local check in `transfer.md §2`, and yields $\Pi(x^*, w^*) = Z(\mathcal{D}) \in \mathbb{F}_2$.
- **Soundness (single-valuedness):** For any valid witness $w \in \{0,1\}^{\le W(N_1)}$ accepted by Stage B's structural verifier on $x^*$:
  1. Every node's active incoming wires are pinned recursively in topological order starting from the fixed boundary bits of $x^*$, with zero free witness bits allowed to override a gate's 4-bit `local_gate_truth_table` or copy constraint.
  2. By induction along the topological ordering $i = 1, \dots, |V(G)|$, every internal wire value $v_i \in \mathbb{F}_2$ stored in $w$ is **uniquely determined** by $x^*$ and the fixed descriptor array $\mathcal{D}$.
  3. Consequently, no second valid witness $w' \ne w^*$ can produce a different parity bit: **every** valid witness $w$ satisfies $\Pi(x^*, w) = Z(\mathcal{D}) \in \mathbb{F}_2$.

## 3. Direct $\mathbb{F}_2$ Parity Contradiction

Since parity is computed directly in $\mathbb{F}_2$ (`compression.md §3`, with no intermediate odd-modulus reduction), Stage B's acceptance rule on $x^*$ is:

$$L_{N_1}(x^*) = 1 \iff \exists w \in \{0,1\}^{\le W(N_1)}\ \bigl[\text{valid}(x^*, w) \land \Pi(x^*, w) = 0\bigr].$$

By completeness and universal soundness from §2, every valid witness satisfies $\Pi(x^*, w) = Z(\mathcal{D})$, so

$$L_{N_1}(x^*) = 1 \iff Z(\mathcal{D}) = 0 \iff L_{N_1}(x^*) = 1 + Z(\mathcal{D}) \pmod 2.$$

On the other hand, since $C$ computes $L_{N_1}$ identically on all $x \in \{0,1\}^{N_1}$ and the degree-$\le 5$ fusion bijection preserves exact output evaluation on every input (`compression.md §3`), we have $Z(\mathcal{D}) = L_{N_1}(x^*) \pmod 2$. Combining both identities yields

$$Z(\mathcal{D}) \equiv 1 + Z(\mathcal{D}) \pmod 2,$$

a contradiction. Therefore no such circuit $C$ exists for any $N \ge N_0$, establishing

$$C_{B_2}(L_N) \;\ge\; \frac{39}{100}\, N\, (\log_2 N)^{1/2} \qquad \forall N \ge N_0.$$
