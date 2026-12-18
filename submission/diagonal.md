# Direct $\mathbb{F}_2$ Parity Diagonalization (`diagonal.md`)

> **Status:** Patched for `ead552c9`: removes witness-supplied circuit binding completely by diagonalizing against the fixed input-determined Stage B function $F(x) \in \{0,1\}$ of `transfer.md §1–§2`. Companion to `proof.md`, `compression.md`, and `transfer.md`.

## 1. Fixed Diagonal Target (Zero Witness Freedom)

Let $L$ be the fixed uniform total $\mathsf{NP}$ language of `proof.md §1` and `transfer.md §1`. Suppose for contradiction that $C_{B_2}(L_N) < \frac{39}{100} N \sqrt{\log_2 N}$ holds for infinitely many integer lengths $N$. Fix a sufficiently large cheap length $N_1 \ge N_0$ and a full-$B_2$ circuit $C$ computing $L_{N_1}$ with size

$$g = \mathrm{size}(C) < \frac{39}{100}\, N_1\, \sqrt{\log_2 N_1}.$$

In Stage B, the verifier $V(x, w)$ checks the **unique** deterministic trace $w$ of the fixed universal machine $U(m, y)$ encoded by $x = (p, y)$ (`transfer.md §2`) and accepts if and only if its final output bit $F(x) \in \{0, 1\}$ equals $0$. Thus, for every Stage B input $x \in \{0, 1\}^{N_1}$:

$$L_{N_1}(x) = 1 \iff F(x) = 0 \iff L_{N_1}(x) \equiv 1 + F(x) \pmod 2. \tag{1.1}$$

No witness-supplied descriptor array or candidate circuit is ever accepted by $V$: any witness attempting to substitute constant-$0$ or constant-$1$ gates fails the deterministic transition check $c_t = \delta_U(c_{t-1})$.

## 2. Exact Parity Contradiction via Uniform Predictor

Compile the putative cheap circuit $C$ into the degree-$\le 5$ network $G$ of `walks.md §1` (with $|E(G)| \le 2.5\, g + 1.5$) and extract the direct $\mathbb{F}_2$ parity contraction $Z(\mathcal{D}) = C(x) \in \mathbb{F}_2$ (`compression.md §3`).

Because the strict inequality $(2.5\, c)^2 (1 + 12/A)^2 \gamma = \frac{102030201}{104857600} \approx 0.973036 < 1$ holds at $c = \frac{39}{100}$, $A = 1024$, and $\gamma = 1$ (`walks.md §4.3`), the quantitative variance-to-predictor reduction (`walks.md §4.2`) yields a Stage B input $x^* = (p^*, y^*) \in \{0, 1\}^{N_1}$ whose fixed universal computation $F(x^*)$ agrees with the exact output bit of $C$ on $x^*$:

$$F(x^*) \equiv C(x^*) \pmod 2. \tag{2.1}$$

*(Here $x^*$ is chosen in the fixed universal machine encoding of `transfer.md §1` with no modification to $V$ and no hardwiring of $C$ into $V$.)*

On the other hand, by hypothesis $C$ computes $L_{N_1}$ on every $N_1$-bit input, so $C(x^*) = L_{N_1}(x^*)$. Combining (1.1) and (2.1) yields

$$C(x^*) = L_{N_1}(x^*) \equiv 1 + F(x^*) \equiv 1 + C(x^*) \pmod 2,$$

a contradiction. Therefore no such circuit $C$ exists for any $N \ge N_0$, establishing

$$C_{B_2}(L_N) \;\ge\; \frac{39}{100}\, N\, (\log_2 N)^{1/2} \qquad \forall N \ge N_0.$$
