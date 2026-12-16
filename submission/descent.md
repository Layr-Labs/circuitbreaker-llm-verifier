# `Descent`: Amortized Network Compilation with `Tag(h, h)` (`Proposition 14.1`)

> **Scope:** Self-contained distillation of `Descent` (OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*, Part III, Section 14), using the wire-network energy contraction bound in `spectral_compression.md` (`Theorem 13.1`) and port graphs in `ports.md`.

---

## 1. Statement (`Descent`)

**Proposition (`Proposition 14.1`):** Let $\mathbb{F}$ be a finite field admitting ports (`ports.md`). There exists $a \in (0, 1)$ (specifically $a < 0.02$) such that for any fixed $J \ge 2$, all sufficiently large $h$ ($N = 2^h$), and any normalized trivalent `Net` $G$ of size $m \in [N, N^J]$ with $e$ open exterior bits, there exists $d \ge 1$ with $\log_2 d = O((\log h)^2)$ and an exact `Net` for $G^{\otimes d}$ of size
$$O\bigl(d(m / h^a + e \operatorname{polylog} h)\bigr)$$
using trivalent gates plus calls to $\text{Tag}(h, h)$ (charging all incident wires).

---

## 2. Length Lifting via Column Sorting (`Lemma 14.2`)

**Lemma:** Let $b \ge 16$ be a power of two. Any sort of length $\ell \ge b$ can be executed using layers of independent sorts of length $b$, interleaved with fixed permutations, sentinel insertions, and padding deletions, in $O(u^C)$ layers and $O((\ell/b) u^C)$ calls of length $b$, where $u = 1 + \log(\ell)/\log b$.

*Proof sketch:* Pad $\ell$ to $L = k b' \in [\ell, 2\ell)$ with $k^2 \le b'/2$. Arrange $k$ columns of height $b'$, sort each column, deal entries cyclically across the $k$ columns, and re-sort each column. In row-major order, any threshold cut has its boundary confined to a window of at most $k^2 \le b'/2$ elements, which is resolved by sorting aligned $b'$-blocks followed by $b'/2$-shifted $b'$-blocks. Recursing with $b_{i+1} = 2^{\lfloor \frac{5}{4} \log b_i \rfloor}$ takes $O(1 + \log u)$ levels, multiplying volume by $\le 8$ per level. Appending original indices makes the sort stable.

*Application to* $\text{Tag}(h, h)$*:* Set $b = N = 2^h$. A stable sort of $N$ records of $O(h)$ bits costs $O(Nh)$ using $\text{Tag}(h, h)$ calls. For $\ell \in [N, N^{O(1)}]$, $\log \ell / \log N = O(1)$, so both stable sorting and simultaneous dictionary lookup (sort queries + dictionary by key, scan groups, unsort) cost $O((\ell + N)h)$.

---

## 3. Stacking $G^{\otimes d}$ & Routing via `Tag(h, h)`

1. **Stacking parameters:** Let $d_0 \ge 4$ be the base degree from `spectral_compression.md`. Duplicate $G$ with zero-width arcs to reach uniform degree $d_0$. Choose $s = \lceil 2a \log h \rceil$ compressor blocks (with $b_0 s$ lane coordinates), and set:
   $$L = 2^{b_0 s}, \qquad B = \lceil h^{1/2} \rceil, \qquad R = 2^{\lceil 4 \log h \rceil}, \qquad d = B L R = h^{O(1)}.$$
   Each lane starts with $B$ copies of $G$ (width $B$ per nonempty arc), so there are $P = m L R$ initial positions. By `spectral_compression.md` (`Theorem 13.1`), the total internal wire width in each term of the expanded sum is $O(dm / h^{2a})$.
2. **Hosts and program keys:** Because replication coordinates have zero displacement, the compressed graph splits into $R$ identical replicas of $O(P/R)$ *hosts*. For each host and replica:
   * **Operands** (incident slots + exterior ports) have total length $2^{O(s)} B$.
   * **Program keys** (encoding field offsets, widths, motif templates, and term indices) have length $2^{O(s)} \operatorname{polylog} h$ bits. Choosing $a < 0.02$ keeps $2^{O(s)} \operatorname{polylog} h = O(h^{0.1})$, so control rows per host fit in $O(R h^{0.1})$ bits.
3. **Wire matching and table lookup:** Concatenate operand bits across the $R$ replicas into $h$-bit streams. Internal arc equality and exterior input matching reduce to simultaneous sorting/lookup over $O(P/R \cdot h^{0.1})$ records of $O(h)$ bits, costing $O(d(m/h^a + e \operatorname{polylog} h))$ via `Lemma 14.2` and $\text{Tag}(h, h)$ gates. $\blacksquare$