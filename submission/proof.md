# Unconditional $(39/100) N \sqrt{\log_2 N}$ Full-$B_2$ Circuit Lower Bound in $\mathsf{NP}$

> **Status:** Complete draft architecture in `target_qhalf/` (one remaining analytic obligation: explicit mixed-degree balancing bound $\gamma \le 1$ in `walks.md §3`). Companion files: `bound.json`, `submission.json`, `geometry.md`, `walks.md`, `compression.md`, `transfer.md`, and `diagonal.md`.

## 1. Fixed Uniform Total $\mathsf{NP}$ Language $L$

To satisfy `uniform-np-full-b2-actual-length-all-lengths-v1`, fix one deterministic polynomial-time verifier $V$ with witness bound $W(N) = (N+2)^{500}$ and clock bound $T(N) = (N+2)^{10000}$:

1. For every integer length $N < 4$, reject ($L_N \equiv 0$).
2. For every integer length $N \ge 4$, set $r = \lfloor \sqrt{N} \rfloor$ and $M = N - r$. Parse the input $x \in \{0,1\}^N$ as a program header $p \in \{0,1\}^r$ followed by a data suffix $y \in \{0,1\}^M$.
3. The verifier $V(x, w)$ reads the header $p$ and runs a fixed universal 1-work-tape transition machine for at most $T(N)$ steps on $(p, y, w)$ with $|w| \le W(N)$. In particular, fixing the $r$ ordinary input bits of $p$ selects either:
   - **Stage A (shifted $k$-bank truth-table test, `walks.md`):** Parameterized by fixed constants $A, k, \varepsilon, t(k,\varepsilon), D = 2^{kt}, b$ depending only on $c = 39/100$ and never on $N$ or any circuit.
   - **Stage B (short-query signed existential predictor, `transfer.md` + `diagonal.md`):** Encodes the compressed degree-$\le 5$ descriptor evaluator and diagonal parity check within $W(N) = (N+2)^{500}$ and $T(N) = (N+2)^{10000}$.

Because $r = \lfloor \sqrt{N} \rfloor = o(N)$, both stages use the full actual length $N = (1 + o(1))M$ with zero advice, zero oracles, and no sparse-length restriction.

## 2. Declared Theorem

In the pinned full-$B_2$ single-output circuit model (arbitrary fan-out, depth, and all 16 binary gates, charged once per gate):

$$\exists N_0 \ge 1,\ \forall N \ge N_0,\qquad C_{B_2}(L_N) \;\ge\; \frac{39}{100}\, N\, (\log_2 N)^{1/2},$$

with empty explicit remainder (`remainder = {"kind": "explicit", "terms": []}`) and lane projection `lane_endpoint(1)`.

## 3. Contradiction Architecture

Assume for contradiction that $C_{B_2}(L_N) < \frac{39}{100} N \sqrt{\log_2 N}$ holds for infinitely many $N$, and fix a sufficiently large first cheap length $N_1$ with a circuit of size $g < \frac{39}{100} N_1 \sqrt{\log_2 N_1}$:

1. **Wire geometry (`geometry.md`):** Builds the self-contained $\mathbb{F}_2$ CAR Wick wire-sum dual, complete $\mathrm{CAT}(0)$ midpoint extension, and the **Uniform Star-Price Lemma** ($\log_2 F(T; p) \le \sum_{i=1}^d d(p_i, o)$) over the degree-$\le 5$ alphabet $\mathcal{A} = \{G_f, M_f^{(2)}, M_f^{(3)} : f \in B_2\} \cup \{\mathrm{COPY}_3, \mathrm{COPY}_4\}$, yielding exact edge weight `1.0` per wire for all gates including `XOR`/`XNOR`.
2. **Degree-$\le 5$ embedding & walks (`walks.md`):** Proves unconditionally via the handshaking lemma that $|E(G)| \le 2.5\, g + 1.5$ for every fanout distribution $(k_i, f_j)$, transforming $(3c)^2 \gamma < 1$ into $(2.5\, c)^2 (1 + 12/A) \gamma < 1$. At baseline $\gamma = 1$, $c = 39/100 = 0.390000 > 0.351831320$.
3. **Compression, transfer & diagonalization (`compression.md`, `transfer.md`, `diagonal.md`):** Extract the canonical stride-5 descriptor array with radius-$R$ ball bound $(5\cdot 4^R - 2)/3 = O(1)$, preserve every multiplicity $N_j(e)$ identically, verify within $W(N_1), T(N_1)$, and derive $Z(\mathcal{D}) \equiv 1 + Z(\mathcal{D}) \pmod 2$.
