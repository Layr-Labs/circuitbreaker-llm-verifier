# `Descent`: Amortized Network Compilation with `Tag(h, h)` (`Proposition 14.1`)

> **Scope:** Self-contained distillation of `Descent` (`[42, Part III, Section 14]`), using the wire-network energy contraction bound in `spectral_compression.md` (`Theorem 13.1`) and port graphs in `ports.md`.

## 1. Statement (`Proposition 14.1`)

**Proposition (`Proposition 14.1`):** Let $\mathbb{F}$ be a finite field admitting ports (`ports.md`). There exists $a \in (0, 1)$ (specifically $a < 0.02$) such that for any fixed $J \ge 2$, all sufficiently large $h$ ($N = 2^h$), and any normalized trivalent `Net` $G$ of size $m \in [N, N^J]$ with $e$ open exterior bits, there exists $d \ge 1$ with $\log_2 d = O((\log h)^2)$ and an exact `Net` for $G^{\otimes d}$ of size

$$
O\bigl(d(m / h^a + e \operatorname{polylog} h)\bigr)
$$

using trivalent gates plus calls to $\text{Tag}(h, h)$ (charging all incident wires).

## 2. Length Lifting via Column Sorting (`Lemma 14.2`)

**Lemma:** Let $b \ge 16$ be a power of two. Any sort of length $\ell \ge b$ can be executed using layers of independent sorts of length $b$, interleaved with fixed permutations, sentinel insertions, and padding deletions, in $O(u^C)$ layers and $O((\ell/b) u^C)$ calls of length $b$, where $u = 1 + \log(\ell)/\log b$.

*Proof:* Pad $\ell$ to $L = k b' \in [\ell, 2\ell)$ with $k^2 \le b'/2$. Arrange $k$ columns of height $b'$, sort each column, deal entries cyclically across the $k$ columns, and re-sort each column. In row-major order, any threshold cut has its boundary confined to a window of at most $k^2 \le b'/2$ elements, which is resolved by sorting aligned $b'$-blocks followed by $b'/2$-shifted $b'$-blocks. Recursing with $b_{i+1} = 2^{\lfloor \frac{5}{4} \log b_i \rfloor}$ takes $O(1 + \log u)$ levels, multiplying volume by $\le 8$ per level. Appending original indices makes the sort stable. $\blacksquare$

*Application to* $\text{Tag}(h, h)$*:* Set $b = N = 2^h$. In each length-$N$ sort call, attach each item's fixed unique position index $i \in \{0, \dots, N-1\}$ to form $A_i = (\text{key}_i, i) \in \{0,1\}^{2h}$ (splitting $O(h)$-bit keys across $O(1)$ lexicographic radix passes if needed). Because the position indices $i$ are fixed and pairwise distinct, **every** input tuple $A = (A_1, \dots, A_N)$ lies inside the distinct-$A$ domain of `proof.md` §3 identically throughout contraction; checking $B_1 \le \dots \le B_N$ in $O(Nh)$ trivalent gates therefore realizes the exact total stable-sort tensor with zero off-promise inputs. A stable sort of $N$ records of $O(h)$ bits costs $O(Nh)$ using $\text{Tag}(h, h)$ calls. For $\ell \in [N, N^{O(1)}]$, $\log \ell / \log N = O(1)$, so both stable sorting and simultaneous dictionary lookup (sort queries + dictionary by key, scan groups, unsort) cost $O((\ell + N)h)$.

## 3. Stacking $G^{\otimes d}$, Control Keys & Local Contraction (`[42, §14.2]`)

1. **Stacking parameters:** Let $d_0 \ge 4$ be the base degree from `spectral_compression.md`. Duplicate $G$ with zero-width arcs to reach uniform degree $d_0$. Choose $s = \lceil 2a \log h \rceil$ compressor blocks (consuming $b_0 s$ lane coordinates), and set:

   $$
   L = 2^{b_0 s}, \qquad B = \lceil h^{1/2} \rceil, \qquad R = 2^{\lceil 4 \log h \rceil}, \qquad d = B L R = h^{O(1)}.
   $$

   Each lane starts with $B$ copies of $G$ (width $B$ per nonempty arc), so there are $P = m L R = d m / B$ initial positions. By `spectral_compression.md` (`Theorem 13.1`), the total internal wire width in each term of the expanded sum is $O(dm / h^{2a})$. Because replication coordinates have zero displacement, the compressed graph splits into $R$ identical replicas of $O(P/R)$ *hosts*, and each exterior bit of $G$ has $L R$ copies of width $B$, contributing $d e$ total exterior bits.

2. **Control circuits & program keys (`[42, p. 73]`):** Each layout pattern is specified by $O(s)$ binary choices (one per shrinking substep). A hardwired circuit template for each pattern computes the mass-cleared energy sums via balanced addition in $O(P \operatorname{polylog} h + h)$ gates and evaluates `Theorem 12.1` motif-index checks and slice intersections in $\operatorname{polylog} h$ gates per position, gathering all $2^{O(s)}$ local records at cost $P 2^{O(s)} \operatorname{polylog} h$ (plus $(P/R)2^{O(s)}O(h)$ for $O(h)$-bit exterior port names shared across replicas). Choosing $a < 0.02$ keeps $2^{O(s)} \operatorname{polylog} h = O(h^{0.1})$, so each host's program key (encoding field offsets, widths, motif templates, and term indices) fits in $O(h^{0.1})$ bits and its $R$-replica control array fits in $O(R h^{0.1})$ bits (plus $O(h^{1.1})$ stream headers per host).

3. **Explicit $S_*$ allocation, stream matching & local contraction (`[42, pp. 73–74]`):** Concatenate each host's incident operand bits across the $R$ replicas into $\lfloor h/2 \rfloor$-bit stream rows (padding the final row of each stream). Summing control rows ($O(P h^{0.1} + (P/R) h^{1.1})$ bits), internal stream bits ($O(dm/h^{2a})$), and exterior stream bits ($O(de)$), and noting that $B = \lceil h^{1/2} \rceil$, $R \ge h^4$, and $2a < 0.04 < 0.4$ give
   $$P h^{0.1} = \frac{d m}{B} h^{0.1} \le d m h^{-0.4} \le \frac{d m}{h^{2a}}, \qquad \frac{P}{R} h^{1.1} \le d m h^{-3.4} \le \frac{d m}{h^{2a}},$$
   the total allocated bit count is $O(S_*)$ where $S_* = d(m/h^{2a} + e)$. Each host allocation uses $O(R h^{0.6} + h^{1.1})$ bits, so packing hosts in order into bins of $h^8$ rows of $\lfloor h/2 \rfloor$ bits uses $O(S_*/h + h^8)$ rows ($h^8 \le m \le S_*$ since $m \ge 2^h$). Scattering control rows and verifying internal/exterior stream equalities via `Lemma 14.2` costs $O(S_* + Nh) = O(S_*)$.

   Within each host-replica bin, self-delimiting records of $O(h^{0.6})$ bits (program key + operand bits) are packed into $O(h^8)$ rows by a bit-RAM with $O(\log h)$-bit addresses; verifying the deterministic RAM trace via bitonic sorting adds $\operatorname{polylog} h$ overhead. Finally, each packed row's product of vertex factors is evaluated via a hardwired $\le \sqrt{N}$-entry lookup table (constant-size outputs over fixed $\mathbb{F}$) via `Lemma 14.2` in $O(S_*)$ total size, giving overall size
   $$O(S_* \operatorname{polylog} h) = O\bigl(d(m h^{-2a} \operatorname{polylog} h + e \operatorname{polylog} h)\bigr) = O\bigl(d(m h^{-a} + e \operatorname{polylog} h)\bigr). \qquad \blacksquare$$