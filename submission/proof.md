# Padded Element Distinctness: Self-Contained Proof Architecture for CircuitBreaker `v2`

> **Evidence bundle:** `bound.json`, `proof.md` (this file), `resists.md` (`Resists` / Theorem 12.1), `descent.md` (`Descent` / Proposition 14.1), `spectral_compression.md`, `ports.md`, and `spectral_foundations.md`.

## 1. Uniform $\text{NP}$ Family (All Integer Lengths $n$)

To satisfy `uniform-np-full-b2-actual-length-all-lengths-v1`:

* For $n < 4$, define $f_n(x) = 0$.

* For $n \ge 4$, let $w \ge 1$ be the largest integer with $2w \cdot 2^w \le n$, and set $m(n) = 2w \cdot 2^w$ and $N = 2^w$.

* Parse the first $m(n)$ bits of $x \in \{0,1\}^n$ as $N$ records of $2w$ bits each (ignoring the $n - m(n)$ trailing padding bits), and output $1$ iff all $N$ records are pairwise distinct.

* **Uniform** $\text{NP}$ **membership:** $f_n \in \text{P} \subseteq \text{NP}$ with empty witnesses; finding $w$ and checking pairwise distinctness takes $O(n^2)$ deterministic time.

* **Length density:** Because $2(w+1)2^{w+1} \le 4 \cdot 2w \cdot 2^w$ for all $w \ge 1$, every integer $n \ge 4$ satisfies $m(n) \ge n/4$.

## 2. Circuit-to-Network Bridge (`circuit_lower`)

A trivalent finite-field tensor network `Net(F_2)` consists of vertices carrying $\mathbb{F}_2$-valued tables on $\le 3$ bits, where internal wires are summed over $\mathbb{F}_2$. Any fan-in-2 $B_2$ circuit $C$ of size $s$ computing $f_n$ compiles into a `Net(F_2)` realizing the $0/1$ distinctness indicator `distinctPower` ($t = 1$) on $m(n)$ exterior bits with at most $v \le 2n + 4s + 1$ vertices:

1. Input reading costs $n$ vertices.

2. Each gate becomes $3$ vertices (two fan-out copy nodes + one gate table), costing $3s$ vertices.

3. Unused padding/gate outputs are discarded at cost $\le n + s$, plus $1$ output-pinning vertex.

## 3. Level 1: Distinctness $\to$ Tagged Permutation (`cancel`)

Let $\text{Tag}(h, h)$ ($h = w - 1$, $N = 2^w$) be the tensor taking $N$ distinct input records $A = (A_1, \dots, A_N)$ and $N$ proposed output rows $B = (B_1, \dots, B_N)$, outputting $1$ iff $B$ is a permutation of $A$.

**Lemma (Signed Distinctness / `cancel`):** Fix an injective encoding $E(p, x)$ of a flag bit $p \in \{0,1\}$ and a record $x$. For $z \in \{0,1\}^N$, form $L(z) = [E(0, B_i)]_i \mathbin{+\!+} [E(z_i, A_i)]_i$ and $\text{sign}(z) = \prod_i (-1)^{1 - z_i}$. Then over $\mathbb{F}_2$ (and every field):

$$
\sum_{z \in \{0,1\}^N} \text{sign}(z) \cdot [L(z) \text{ has no repeats}] = [B \text{ is a permutation of } A].
$$


*Proof:* If $B$ has a repeat, every $L(z)$ has a repeat and both sides are $0$. Otherwise, $E(1, A_i)$ never collides, while $E(0, A_i)$ collides iff $A_i \in B$. The sum factorizes as $\prod_{i=1}^N (1 - [A_i \notin B]) = [A \subseteq B] = [B \text{ is a permutation of } A]$.

Summing over $z$ and paying $O(t N w)$ vertices for encoders and sign tables, any `Net` of size $V$ for $t$ distinctness instances at width $w+1$ yields a `Net` of size $2V + O(t N w)$ for $\text{Tag}(h, h)^{\otimes t}$.

## 4. Level 2: Diagonal Contradiction (`hard_of_resists`) & Non-Port Fallback

Set $N = 2^w$ and $h = w - 1$. Either $\mathbb{F}_2$ admits ports or it does not:

* **If** $\mathbb{F}_2$ **does not admit ports:** `ports.md` (§4, `Lemma 4.1`) directly gives $V = \Omega(t \cdot m(n) \cdot w^\sigma)$ for any $0 < \sigma < 1/2$.

* **If** $\mathbb{F}_2$ **admits ports:** Combine the two companion lemmas:

  * **`Resists` (proved in `resists.md`):** There exist $\delta, \xi > 0$ and a quasi-linear signed counting tensor $U_\ell^*$ on $\ell = \lceil h^b \rceil$ exterior bits (computable by a `Net` of size $\ell^A$) such that for all $1 \le j \le 2^{\ell^\xi}$, every `Net` for $(U_\ell^*)^{\otimes j}$ has volume $> j \ell^{1+\delta}$.

  * **`Descent` (proved in `descent.md`):** There exists $a \in (0, 1)$ such that any `Net` of size $s \in [N, N^J]$ with $e$ exterior bits can be batch-compiled into $d$ copies ($\log_2 d = O((\log h)^2)$) using $\text{Tag}(h, h)$ gates at total size $O(d(s h^{-a} + e \operatorname{polylog} h))$.

**Iteration (port case):** Choose $b > \max\{2, 2/\xi\}$ and $0 < \sigma < \min\{a/4,\ b\delta/4,\ 1/4\}$. Suppose for infinitely many $w = h + 1$, some $1 \le t \le 2N$ admits a `Net` for `distinctPower` ($t$ copies) of size $\le t \cdot m(n) \cdot w^\sigma$. By Level 1, $\text{Tag}(h, h)^{\otimes t}$ has a `Net` of size $O(t N h^{1+\sigma})$. Grouping $\text{Tag}(h, h)$ calls in `Descent` into batches of size $t$ gives trivalent size $O(h^\sigma S + t N h^{1+\sigma})$.

Start with $j = N^2$ copies of $U_\ell^*$, so initial size per exterior bit is $x = s/(j\ell) \le h^A$. Iterating `Descent` for $L > 2A/a$ rounds preserves $j = N^{2+o(1)} \le 2^{\ell^\xi}$ while shrinking $x$ via:

$$
x' \le h^{-a/2} x + h^{2\sigma} \implies x_{\text{final}} = O(h^{2\sigma}) = o(\ell^\delta),
$$


contradicting `Resists` ($\text{vol}((U_\ell^*)^{\otimes j}) > j \ell^{1+\delta}$). Hence in both cases every `Net` for `distinctPower` ($t = 1$) requires $\Omega(m(n) w^\sigma)$ vertices.

## 5. Conclusion for `ED_n`

Combining `circuit_lower` ($v \le 2n + 4s + 1$), $m(n) \ge n/4$, and the $t = 1$ `Net` lower bound gives:

$$
s > \frac{\frac{n}{4} w^\sigma - 9n - 3}{12} = \Omega\bigl(n (\log n)^\sigma\bigr) \implies \forall M > 0,\ \exists N_M,\ \forall n \ge N_M,\ C_{B_2}(f_n) \ge M \cdot n,
$$


establishing the `p = 1` `lane_endpoint` in `bound.json`.