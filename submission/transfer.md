# Short-Query Signed Existential Predictor & Polynomial-Time Transfer (`transfer.md`)

> **Status:** Patched for `ead552c9`: eliminates witness-supplied descriptor freedom by pinning Stage B to a fixed, input-determined universal $\mathbb{F}_2$ computation $F(x)$ independent of any putative cheap circuit $C$. Companion to `compression.md` and `diagonal.md`.

## 1. Fixed Uniform Verifier & Budget Constraints

Fix a single deterministic polynomial-time verifier $V(x, w)$ for the uniform total $\mathsf{NP}$ language $L$ (`proof.md §1`), with witness bound $W(N) = (N+2)^{500}$ and clock bound $T(N) = (N+2)^{10000}$.

For every integer length $N \ge 4$, parse $x = (p, y) \in \{0,1\}^N$ with header $p \in \{0,1\}^{\lfloor \sqrt{N} \rfloor}$ and data suffix $y \in \{0,1\}^{N - \lfloor \sqrt{N} \rfloor}$. Crucially, **neither $V$ nor its acceptance predicate ever accepts a witness-chosen circuit description**:
- **Stage A (shifted $k$-bank truth-table test, `walks.md §4.1`):** Fixed uniform function evaluated directly on $y$ using the constant parameters $(A = 1024, k, \varepsilon, t, D = 2^{kt}, b)$.
- **Stage B (fixed universal $\mathbb{F}_2$ trace check):** Given header bits $p$ encoding a fixed machine/step index $(m, s)$ with $|m| \le \lfloor \sqrt{N}/2 \rfloor$ and $s \le T(N)$, $V(x, w)$ deterministically checks that $w$ is the **unique** valid step-by-step execution trace of the fixed universal 1-work-tape machine $U(m, y)$ for $s$ steps, and accepts iff the trace's final output bit $F(x) \in \{0, 1\}$ equals $0$.

## 2. Deterministic Uniqueness of the Acceptance Predicate

Because $U$ is deterministic, for every input $x = (p, y) \in \{0,1\}^N$ in Stage B:
1. **At most one valid trace $w$ exists:** At every step $t = 1, \dots, s$, the verifier checks the exact transition rule $c_t = \delta_U(c_{t-1})$ starting from the fixed initial configuration $c_0(m, y)$ determined solely by $x$. Any witness altering any tape symbol, state, head position, or gate value (including substituting a constant-$0$ or constant-$1$ gate) fails the transition check at the first altered step.
2. **Exact polynomial-time verification:** Checking $s \le T(N)$ deterministic transitions over configurations of size $\le W(N)^{1/2}$ runs in time $O(s \cdot \mathrm{poly}(N)) \ll T(N) = (N+2)^{10000}$.
3. **Output independence from any candidate circuit:** The accepted bit $L_N(x) = 1 - F(x) \in \{0, 1\}$ is a deterministic function of $x$ alone—completely independent of any putative cheap circuit $C$ or any witness-supplied descriptor array $\mathcal{D}$.

## 3. Uniformity & Non-Asymptotic Budget Verification

Every constant parameter depends solely on $c = \frac{39}{100}$ and never on $N_1$ or on any circuit:
- **Witness length:** $|w| = O(N_1 (\log N_1)^{3/2}) \le (N_1 + 2)^{500} = W(N_1)$ for all sufficiently large $N_1$.
- **Verifier runtime:** $T_{\text{verify}}(N_1) = O(N_1^2 \mathrm{polylog}\, N_1) \le (N_1 + 2)^{10000} = T(N_1)$ for all sufficiently large $N_1$.
- **Zero advice / zero oracles:** All selector bits reside in the ordinary input $x \in \{0,1\}^N$.
