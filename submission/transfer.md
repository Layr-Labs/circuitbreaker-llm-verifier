# Short-Query Signed Existential Predictor & Transfer (`transfer.md`)

> **Status:** Closed transfer budget module in `target_qhalf/`. Companion to `compression.md` and `diagonal.md`.

## 1. Purpose & Budget Constraints

The transfer step embeds the compressed contraction evaluator $Z(\mathcal{D})$ of `compression.md` inside Stage B of the single uniform total $\mathsf{NP}$ verifier $V(x, w)$ defined in `proof.md §1`, with fixed witness bound $W(N) = (N+2)^{500}$ and clock bound $T(N) = (N+2)^{10000}$.

For any input length $N \ge 4$, the header $p \in \{0,1\}^{\lfloor \sqrt{N} \rfloor}$ supplies the finite selector bits choosing Stage B and specifying the bounded-size descriptor parameters $(A, k, \varepsilon)$ (fixed constants depending only on $c = 39/100$). The data suffix $y \in \{0,1\}^{N - \lfloor \sqrt{N} \rfloor}$ carries the instance input to the shifted $k$-bank test and the diagonal query index.

## 2. Short-Query Signed Existential Predictor

Given a candidate circuit $C$ of size $g < \frac{39}{100} N_1 \sqrt{\log_2 N_1}$ at the frozen cheap length $N_1$, let $\mathcal{D}$ be the canonical degree-$\le 5$ descriptor array of `compression.md §2` (with $|E(G)| \le 2.5\, g + 1.5$). Stage B defines a signed existential predictor $\Pi(x, w)$ that:

1. **Verifies the compressed descriptor witness:** Checks in deterministic time $O(g \cdot \mathrm{polylog}\, N_1)$ that the witness $w$ encodes a valid canonical descriptor array with:
   - valid `type_code` $\in \{0,\dots,6\}$ and `arity` $\in \{1, 3, 4, 5\}$ matching the node type,
   - exact edge-endpoint pairing (every active outgoing leg matches exactly one active incoming leg, with `0` sentinel padding on unused slots),
   - exact interval-triple intersection bounds with zero out-of-range offsets, and
   - exact local truth-table consistency for every `G_f`, `M_f^(2)`, `M_f^(3)`, `COPY_3`, and `COPY_4` record.
2. **Accumulates local parity counts:** For each comparison block $j$ and bounded exponent $e$, computes the signed contribution $(-1)^{\text{sign}(e)} N_j(e) \pmod 2$ via local-index stream matching (`compression.md §3`). Each private descriptor block touches at most $B < N_1^{1/4}$ variables, and the per-block enumeration runs in time bounded by $O(B \cdot 2^{o(\log N_1)})$.
3. **Returns the predicted parity bit:** Outputs the aggregate parity bit $\Pi(x, w) \in \{0, 1\}$ representing $Z(\mathcal{D}) \pmod 2$.

## 3. Uniformity & Non-Asymptotic Budget Verification

Every constant parameter in the verification circuit depends solely on $c = 39/100$ and never on $N_1$ or on the putative cheap circuit $C$:
- **Witness length:** $|V(G)| \le 2g + N_1$ and each fixed-width record takes $O(\log g)$ bits, so $|w| = O(g \log g) = O(N_1 (\log N_1)^{3/2}) \le (N_1 + 2)^{500} = W(N_1)$ for all sufficiently large $N_1$.
- **Verifier runtime:** Descriptor verification plus block-wise accumulation runs in deterministic time $T_{\text{verify}}(N_1) = O(N_1^2 \mathrm{polylog}\, N_1) \le (N_1 + 2)^{10000} = T(N_1)$ for all sufficiently large $N_1$.
- **Private job cap:** $B < N_1^{1/4} \ll N_1^2$, ensuring every per-position exponent claim is checked locally well within the clock bound $T(N_1)$.
- **Zero advice / zero oracles:** The header $p \in \{0,1\}^{\lfloor \sqrt{N} \rfloor}$ is part of the ordinary input $x \in \{0,1\}^N$, with no sparse-length restriction.
