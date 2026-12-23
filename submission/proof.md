# Padded Element Distinctness: Self-Contained Proof Architecture for CircuitBreaker `v2`

> **Evidence bundle:** `bound.json`, `proof.md` (this file), `resists.md` (`Resists` / Theorem 12.1), `descent.md` (`Descent` / Proposition 14.1), `spectral_compression.md`, `ports.md`, and `spectral_foundations.md`.

## 1. Uniform $\text{NP}$ Family (All Integer Lengths $n$)

To satisfy `uniform-np-full-b2-actual-length-all-lengths-v1`:

* For $n < 4$, define $f_n(x) = 0$.

* For $n \ge 4$, let $w \ge 1$ be the largest integer with $2w \cdot 2^w \le n$, and set $m(n) = 2w \cdot 2^w$.

* Parse the first $m(n)$ bits of $x \in \{0,1\}^n$ as $2^w$ records of $2w$ bits each (ignoring the $n - m(n)$ trailing padding bits), and output $1$ iff all $2^w$ records are pairwise distinct.

* **Uniform** $\text{NP}$ **membership:** $f_n \in \text{P} \subseteq \text{NP}$ with empty witnesses; finding $w$ and checking pairwise distinctness takes $O(n^2)$ deterministic time.

* **Length density:** Because $2(w+1)2^{w+1} \le 4 \cdot 2w \cdot 2^w$ for all $w \ge 1$, every integer $n \ge 4$ satisfies $m(n) \ge n/4$.

## 2. Circuit-to-Network Bridge (`circuit_lower`)

A trivalent finite-field tensor network `Net(F_2)` consists of vertices carrying $\mathbb{F}_2$-valued tables on $\le 3$ bits, where internal wires are summed over $\mathbb{F}_2$. Any fan-in-2 $B_2$ circuit $C$ of size $s$ computing $f_n$ compiles into a `Net(F_2)` realizing the $0/1$ distinctness indicator `distinctPower` ($t = 1$) on $m(n)$ exterior bits with at most $v \le 2n + 4s + 1$ vertices:

1. Input reading costs $n$ vertices.

2. Each gate becomes $3$ vertices (two fan-out copy nodes + one gate table), costing $3s$ vertices.

3. Unused padding/gate outputs are discarded at cost $\le n + s$, plus $1$ output-pinning vertex.

## 3. Level 1: Distinctness $\to$ Tagged Permutation (`cancel`)

Set $h = w - 1$ and $N = 2^h$ (so $2N = 2^w$). Let $\text{Tag}(h, h)$ be the tensor taking $N$ distinct input records $A = (A_1, \dots, A_N) \in (\{0,1\}^{2h})^N$ and $N$ proposed output rows $B = (B_1, \dots, B_N) \in (\{0,1\}^{2h})^N$, outputting $1$ iff $B$ is a permutation of $A$.

Define the **total** tensor $\text{Tag}(h, h) : (\{0,1\}^{2h})^N \times (\{0,1\}^{2h})^N \to \mathbb{F}_2$ on *all* inputs $(A, B)$ by multiplying the signed sum below by the pairwise-distinctness indicator on $A$—or equivalently, on the **distinct-$A$ domain** where every input tuple $A = (A_1, \dots, A_N)$ is guaranteed to have pairwise distinct records (see below), set:

**Lemma (Signed Distinctness / `cancel`):** Fix an injective encoding $E(p, x)$ of a flag bit $p \in \{0,1\}$ and a record $x \in \{0,1\}^{2h}$ into $2h + 1 \le 2w$ bits (padded with a trailing $0$ bit to $2w$ bits). For $z \in \{0,1\}^N$, form $L(z) = [E(0, B_i)]_{i=1}^N \mathbin{+\!+} [E(z_i, A_i)]_{i=1}^N$ (which has $2N = 2^w$ records of $2w$ bits) and $\text{sign}(z) = \prod_{i=1}^N (-1)^{1 - z_i}$. Then over $\mathbb{F}_2$ (where $\text{sign}(z) \equiv 1 \pmod 2$) and every field, **whenever $A_1, \dots, A_N$ are pairwise distinct**:

$$
\sum_{z \in \{0,1\}^N} \text{sign}(z) \cdot [L(z) \text{ has no repeats}] = [B \text{ is a permutation of } A].
$$

*Proof:* If $B$ has a repeat, the first $N$ entries $[E(0, B_i)]_{i=1}^N$ collide for every $z$, so both sides are $0$. Otherwise, both $A$ and $B$ have $N$ pairwise distinct records. For each $i$, $E(1, A_i)$ cannot collide with any other entry (its flag is $1$ and the $A_i$ are distinct), while $E(0, A_i)$ cannot collide with any other $E(0, A_j)$ ($j \ne i$) and collides with the $B$-block iff $A_i \in B$. Thus the sum factorizes as $\prod_{i=1}^N (1 - [A_i \notin B]) = \prod_{i=1}^N [A_i \in B] = [A \subseteq B] = [B \text{ is a permutation of } A]$ (since $|A| = |B| = N$ and both have distinct entries).

*Enforcing the distinct-$A$ promise everywhere:*
- In `descent.md` (§2), every length-$N$ call to $\text{Tag}(h, h)$ acts on **index-tagged records** $A_i = (\text{key}_i, i)$, where the second half is the fixed distinct position index $i \in \{0, \dots, N-1\}$ ($h$ bits). Because all second halves are distinct *identically* as a function of the keys, no off-promise tuple $A$ (such as $A = (00, 00)$) can ever occur in any term of the contraction; checking $B_1 \le \dots \le B_N$ in $O(Nh)$ trivalent gates then computes the **exact total** stable-sort tensor.
- In `ports.md` (§4.3), the input tags $A$ are pinned to a uniform permutation of $\{0, \dots, N-1\}$, so every $A_i$ is again pairwise distinct identically.

Summing over $z$ (a single summed internal wire per $z_i$) and paying $O(t N w)$ vertices for the encoders $E$ and sign tables, any `Net` of size $V$ for $t$ copies of `distinctPower` at parameter $w$ yields a `Net` of size $2V + O(t N w)$ realizing $\text{Tag}(h, h)^{\otimes t}$ on all distinct-$A$ inputs (and hence identically in every invocation in `descent.md` and `ports.md`).

## 4. Level 2: Diagonal Contradiction (`hard_of_resists`) & Non-Port Fallback

Set $h = w - 1$ and $N = 2^h$ (so $m(n) = 2w \cdot 2^w = 4(h+1)N$). Either $\mathbb{F}_2$ admits ports or it does not:

* **If** $\mathbb{F}_2$ **does not admit ports:** `ports.md` (§4, `Lemma 4.1`) directly gives $V = \Omega(t \cdot m(n) \cdot w^\sigma)$ for any $0 < \sigma < 1/2$.

* **If** $\mathbb{F}_2$ **admits ports:** Combine the two companion lemmas:

  * **`Resists` (proved in `resists.md`):** There exist $\delta, \xi > 0$ and a quasi-linear signed counting tensor $U_\ell^*$ on $\ell = \lceil h^b \rceil$ exterior bits (computable by a `Net` of size $\le \ell^A$) such that for all $1 \le j \le 2^{\ell^\xi}$, every `Net` for $(U_\ell^*)^{\otimes j}$ has volume $> j \ell^{1+\delta}$.

  * **`Descent` (proved in `descent.md`):** There exists $a \in (0, 1)$ such that for any fixed $J \ge 2$, any `Net` of size $s \in [N, N^J]$ with $e$ exterior bits can be batch-compiled into $d$ copies ($\log_2 d = O((\log h)^2)$) using $\text{Tag}(h, h)$ gates at total size $O(d(s h^{-a} + e \operatorname{polylog} h))$.

**Iteration (port case):** Choose $b > \max\{2, 2/\xi\}$ and $0 < \sigma < \min\{a/4,\ b\delta/4,\ 1/4\}$. Suppose for infinitely many $w = h + 1$, some $1 \le t \le 4N$ ($= 2 \cdot 2^w$) admits a `Net` for `distinctPower` ($t$ copies) of size $\le t \cdot m(n) \cdot w^\sigma$. By Level 1, $\text{Tag}(h, h)^{\otimes t}$ has a `Net` of size $O(t N h^{1+\sigma})$. Grouping the $K \le S/(Nh)$ calls to $\text{Tag}(h, h)$ in `Descent` into $\lceil K/t \rceil$ batches of size $t$ gives trivalent size $O(h^\sigma S + t N h^{1+\sigma})$.

Start with $j_0 = N^2 = 2^{2h}$ copies of $U_\ell^*$, so $s_0 \ge j_0 \ell \ge N$ and initial size per exterior bit is $x_0 = s_0/(j_0 \ell) \le \ell^{A-1} \le h^{bA}$. Iterating `Descent` for $L = \lceil 2 b A / a \rceil + 1$ rounds preserves $j \le N^{2 + o(1)} \le 2^{\ell^\xi}$ (since $\ell^\xi \ge h^{b\xi} > h^2 \gg 2h + O((\log h)^2)$) and $s \le N^J$ ($J = 3 + bA$), while shrinking $x = s/(j\ell)$ at each round (using $\frac{t N h^{1+\sigma}}{d j \ell} \le \frac{4 N^2 h^{1+\sigma}}{N^2 h^b} = 4 h^{1+\sigma-b} = o(1)$ since $b > 2$) via:

$$
x' \le h^{-a/2} x + h^{2\sigma} \implies x_{\text{final}} = O(h^{2\sigma}) = o(\ell^\delta),
$$

contradicting `Resists` ($\text{vol}((U_\ell^*)^{\otimes j}) > j \ell^{1+\delta}$). Hence in both cases every `Net` for `distinctPower` ($t = 1$) requires $v \ge c_0 m(n) w^\sigma$ vertices for a constant $c_0 > 0$ and all large $n$.

## 5. Conclusion for `ED_n`

Combining `circuit_lower` ($v \le 2n + 4s + 1$), $m(n) \ge n/4$, and the $t = 1$ `Net` lower bound $v \ge c_0 m(n) w^\sigma$ gives:

$$
s \ge \frac{c_0 m(n) w^\sigma - 2n - 1}{4} = \Omega\bigl(n (\log n)^\sigma\bigr) \implies \forall M > 0,\ \exists N_M,\ \forall n \ge N_M,\ C_{B_2}(f_n) \ge M \cdot n,
$$

establishing the `p = 1` `lane_endpoint` in `bound.json`.
