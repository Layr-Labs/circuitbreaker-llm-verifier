# Short-Query Signed Existential Predictor & Polynomial-Time Transfer (`transfer.md`)

> **Status:** Patched for `a4ef83c3` review items #2 and #4: eliminates unrestricted $2^B$ enumeration in favor of exact topological $\mathbb{F}_2$ DAG evaluation plus constant-radius local block checks, and computes parity directly over $\mathbb{F}_2$. Companion to `compression.md` and `diagonal.md`.

## 1. Purpose & Budget Constraints

The transfer step embeds the direct $\mathbb{F}_2$ descriptor evaluator of `compression.md` inside Stage B of the single uniform total $\mathsf{NP}$ verifier $V(x, w)$ defined in `proof.md §1`, with fixed witness bound $W(N) = (N+2)^{500}$ and clock bound $T(N) = (N+2)^{10000}$.

For any input length $N \ge 4$, the header $p \in \{0,1\}^{\lfloor \sqrt{N} \rfloor}$ supplies the finite selector bits choosing Stage B and specifying the constant parameters $(A = 1024, k, \varepsilon, R)$. The data suffix $y \in \{0,1\}^{N - \lfloor \sqrt{N} \rfloor}$ carries the instance input to the shifted $k$-bank test and the diagonal target index.

## 2. Deterministic Polynomial-Time Descriptor Verifier & Predictor

Given a candidate circuit $C$ of size $g < \frac{39}{100} N_1 \sqrt{\log_2 N_1}$ at the frozen cheap length $N_1$, let $\mathcal{D}$ be the canonical topologically ordered degree-$\le 5$ descriptor array of `compression.md §2` (with $|E(G)| \le 2.5\, g + 1.5$). Stage B defines a deterministic verifier and predictor $\Pi(x, w)$ that:

1. **Verifies canonical structure and topological order:** Checks in deterministic time $O(g \cdot \mathrm{polylog}\, N_1)$ that the witness $w$ encodes a valid acyclic descriptor array with:
   - valid `type_code` $\in \{0,\dots,6\}$ and `arity` $\in \{1, 3, 4, 5\}$ matching the node type,
   - strict topological ordering (every active incoming leg originates from a strictly earlier node or boundary input bit of $x$),
   - exact edge-endpoint pairing with `0` sentinel padding on unused slots, and
   - exact interval-triple intersection bounds with zero out-of-range offsets.
2. **Evaluates local parity directly over $\mathbb{F}_2$:**
   - **Global pass:** Propagates the single Boolean value $v_i \in \mathbb{F}_2$ along the topologically ordered nodes $i = 1, \dots, |V(G)|$ by looking up each node's 4-bit `local_gate_truth_table` (or copy relation for `COPY_3`/`COPY_4`) in $O(1)$ steps per node. Total time: $O(|V(G)|) = O(g)$.
   - **Local comparison-block check:** For each constant-radius $R = O(1)$ comparison neighborhood (containing at most $s_R = (5 \cdot 4^R - 2)/3 = O(1)$ vertices by `compression.md §1`), verifies the local $\mathbb{F}_2$ fusion identity (`M_f^(2)`, `M_f^(3)`, `COPY_4`) directly over all $2^{O(1)} = O(1)$ local port assignments. No super-constant $2^B$ enumeration is ever performed.
3. **Returns the direct $\mathbb{F}_2$ parity bit:** Outputs the single evaluated output wire bit $\Pi(x, w) \in \{0, 1\}$, computed strictly modulo $2$ with zero intermediate odd-modulus reduction.

## 3. Uniformity & Non-Asymptotic Budget Verification

Every constant parameter depends solely on $c = \frac{39}{100}$ and never on $N_1$ or on the putative cheap circuit $C$:
- **Witness length:** $|V(G)| \le 2g + N_1$ and each fixed-width record occupies $O(\log g)$ bits, so $|w| = O(g \log g) = O(N_1 (\log N_1)^{3/2}) \le (N_1 + 2)^{500} = W(N_1)$ for all sufficiently large $N_1$.
- **Verifier runtime:** Structural validation plus topological $\mathbb{F}_2$ evaluation plus $O(1)$-size local block checks runs in deterministic time $T_{\text{verify}}(N_1) = O(N_1 (\log N_1)^{3/2}) \le (N_1 + 2)^{10000} = T(N_1)$ for all sufficiently large $N_1$.
- **Zero advice / zero oracles:** The header $p \in \{0,1\}^{\lfloor \sqrt{N} \rfloor}$ is part of the ordinary input $x \in \{0,1\}^N$, with no sparse-length restriction.
