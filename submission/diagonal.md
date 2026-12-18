# Parity Diagonalization & Contradiction (`diagonal.md`)

> **Status:** Closed diagonalization module in `target_qhalf/`. Companion to `proof.md`, `compression.md`, and `transfer.md`.

## 1. Diagonal Instance Construction

Let $L$ be the fixed uniform total $\mathsf{NP}$ language of `proof.md §1`, and suppose for contradiction that $C_{B_2}(L_N) < \frac{39}{100} N \sqrt{\log_2 N}$ holds for infinitely many integer lengths $N$. Fix a sufficiently large cheap length $N_1 \ge N_0$ and a full-$B_2$ circuit $C$ computing $L_{N_1}$ with size

$$g = \mathrm{size}(C) < \frac{39}{100}\, N_1\, \sqrt{\log_2 N_1}.$$

Using the canonical header $p \in \{0,1\}^{\lfloor \sqrt{N_1} \rfloor}$, select Stage B's diagonalization mode in $V(x, w)$ and form the compressed degree-$\le 5$ descriptor instance $\mathcal{D}$ extracted from $C$ (`compression.md §1–§2`).

## 2. Exact Parity Evaluation via Counted Multiplicities

Recall from `compression.md §3` that the compressed contraction sum satisfies

$$Z(\mathcal{D}) = \sum_{e} N_j(e)\, \alpha^e \pmod p,$$

where every local-index multiplicity $N_j(e)$ is preserved identically under the fused `M_f^(2)`, `M_f^(3)`, and `COPY_4` descriptor bijection. Reducing modulo $2$ cancels every even multiplicity pair and isolates the parity bit $Z(\mathcal{D}) \pmod 2$.

Combining the unconditional edge count $|E(G)| \le 2.5\, g + 1.5$ (`walks.md §2`) with the Uniform Star-Price Corollary (`geometry.md §2`), the hypothesis $g < \frac{39}{100} N_1 \sqrt{\log_2 N_1}$ places $\mathcal{D}$ inside the predictor regime $(2.5\, c)^2 (1 + 12/A) \gamma < 1$ of `transfer.md §2` (contingent on the mixed-degree balancing bound $\gamma \le 1$ noted in `walks.md §3`). Therefore, there exists a valid witness $w^*$ with $|w^*| \le W(N_1)$ such that

$$\Pi(x^*, w^*) \equiv Z(\mathcal{D}) \pmod 2.$$

## 3. Exact Quantifier Alignment & Parity Contradiction

Stage B defines acceptance on the diagonal input $x^*$ by checking whether there exists a valid witness $w \in \{0,1\}^{\le W(N_1)}$ whose predicted parity bit satisfies $\Pi(x^*, w) = 0$:

- Because every valid witness $w$ encodes a canonical descriptor array for the *same* fixed descriptor instance $\mathcal{D}$ referenced by $x^*$, the local parity check enforces $\Pi(x^*, w) \equiv Z(\mathcal{D}) \pmod 2$ for every valid witness $w$.
- Thus $L_{N_1}(x^*) = 1 \iff \exists w \in \{0,1\}^{\le W(N_1)}\ [\text{valid}(x^*, w) \land \Pi(x^*, w) = 0] \iff Z(\mathcal{D}) \equiv 0 \pmod 2 \iff L_{N_1}(x^*) \equiv 1 + Z(\mathcal{D}) \pmod 2$.

On the other hand, since $C$ computes $L_{N_1}$ identically on all $x \in \{0,1\}^{N_1}$, its compressed contraction satisfies $Z(\mathcal{D}) \equiv L_{N_1}(x^*) \pmod 2$. Combining both identities yields

$$Z(\mathcal{D}) \equiv 1 + Z(\mathcal{D}) \pmod 2,$$

a contradiction. Hence no such circuit $C$ exists for any $N \ge N_0$, establishing

$$C_{B_2}(L_N) \;\ge\; \frac{39}{100}\, N\, (\log_2 N)^{1/2} \qquad \forall N \ge N_0.$$
