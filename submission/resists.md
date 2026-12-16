# `Resists`: Exact Batch Lower Bound for $U_n^*$ (`Theorem 12.1`)

> **Scope:** Self-contained distillation of `Resists` (`[43, Part II, Sections 12–15]`), using the port-based compressor expansion in `ports.md` and `spectral_compression.md` over $\mathbb{F}_2$.

---

## 1. The Clocked Universal GapP Tensor $U_n^*$

Fix a self-delimiting binary encoding of multitape Turing machines. On input $x \in \{0,1\}^n$ (beginning with a program code), run the program with read access to $x$, allowing one fresh private guess bit per step, for $n^{100}$ simulated steps per branch. Valid halts return $+1, -1,$ or $0$; errors/timeouts return $0$. Let $U_n^*(x) \in \mathbb{Z}$ be the signed sum over all branches (reduced modulo $2$ in $\mathbb{F}_2$, or in any finite field $\mathbb{F}$ of characteristic $p$).

* **Polynomial-size `Net` for one copy:** A deterministic verifier checks the $n^{100}$ guess bits (forcing unused guess bits to $0$) using a uniform $\text{poly}(n)$-size bounded-fan-in circuit. Encoding each gate predicate as a trivalent table and summing over internal gate/guess bits gives an exact trivalent `Net` over $\mathbb{F}$ for $U_n^*$ of volume $n^{O(1)}$.

---

## 2. Two-Clock Port Compression (`[43, Theorem 14.1]` / `ports.md`)

Given a closed `Net` $G$ indexed by base vertices and lanes $x \in \{0,1\}^h$ (degree $d \ge 4$, $P$ positions, max width $D$, and $R$ wired processors):
* **Port compressor (`ports.md` & `spectral_compression.md`):** Applying $t = \lceil z \log n \rceil$ compressor blocks (with $C^t \le S^{1/4}$) replaces direct enumeration by a sum over admissible histories $\tau$ and reduced shared arc bits of total width $2^{-t} O(P(D+1)) \le U n^{-z} \operatorname{poly}(w)$, while each position $v$ evaluates a local contraction using at most $C^t$ motif occurrences of string width $\le (C^t)^2(D+S+1)\operatorname{poly}(w) < n^{1/4}$ over fixed prime-field scalars $\alpha$.
* **Public vs. private clocks:** Fix a public clock $U = T_+$ (with $w = \Theta(n^\rho)$ for small $\rho > 0$) and a smaller target clock $T_- = \Theta(n^{-2b}) T_+$ where $2b < \min\{a/2, z\}/2$:
  1. **Direct wiring:** A uniform generator builds the $R$-processor network for a program description $D$ in $O(R n \operatorname{poly}(w))$ steps, where each initial bucket/relay moves intact to a single final position.
  2. **Compressed evaluation:** The public machine guesses $\tau$, reduced arc bits, and per-position exponent claims, dispatches local motif records of length $B = (C^t)^2(D+S+1)w^q$ to private $n^{20}$-step jobs (which fit inside $U_n^*$'s $n^{100}$ clock since $C^t(B^2+S)w^{O(1)} \le n^{13a/4}w^{O(1)} < n^2$), and tallies the public exponent weights $\alpha^{\sum_j e_j}$ in total public time $(C^t P + R + U n^{-z})\operatorname{poly}(w) = O(U(n^{-3a/4} + n^{-z} + n^{-1-b})w^{O(1)}) = o(T_-)$ for sufficiently small $\rho > 0$.

---

## 3. Exact Batch Lower Bound (`[43, Theorem 12.1]`)

**Theorem (`Resists`):** Fix a finite field $\mathbb{F}$ of characteristic $p$ admitting ports (`ports.md`, `Proposition 11.2`). There exist $\sigma, \delta > 0$ such that for all sufficiently large $n$ and every $1 \le k \le 2^{n^\sigma}$, every trivalent `Net` over $\mathbb{F}$ realizing $(U_n^*)^{\otimes k}$ has volume $> k n^{1+\delta}$.

*Proof (`[43, Section 15]`):* Choose $b, \rho > 0$ as in §2 (decreasing $\rho$ below as needed), and set $0 < \delta < b/2$ and $0 < \sigma < \rho$. Suppose for contradiction that for some sufficiently large $n$ and some $1 \le k \le 2^{n^\sigma}$, a trivalent `Net` $B$ of volume $\le k n^{1+\delta}$ realizes $(U_n^*)^{\otimes k}$ over $\mathbb{F}$.

1. **Whole-batch processor count $R$:** Put
   $$R = k \cdot 2^{\lceil n^\rho \rceil}.$$
   Because $k$ divides $R$, the $R$ processors partition cleanly into $R/k = 2^{\lceil n^\rho \rceil} \ge 1$ **whole** batches of $k$ processors—regardless of whether $k$ is polynomial or superpolynomial (up to $2^{n^\sigma}$, covering $j = N^2 = 2^{2h} \le 2^{\ell^\xi}$ in `proof.md`). Set the public clock $T_+$ to match this $R$-processor scale ($T_+ = R n^{1+\Theta(b)}$ so $T_- = \Theta(n^{-2b}) T_+ \gg R n$).
2. **Embedding arbitrary nonuniform $B$ into $D$:** Reserve active fields in the description $D$ for: (i) a fixed constant-length public program code, (ii) the size parameters, and (iii) an explicit indexed table of the nonuniform network $B$ and all its local tensor entries in $\mathbb{F}$. Since $B$ has bounded degree, volume $\le k n^{1+\delta}$, and fixed $\mathbb{F}$, its indexed description takes $O(k n^{1+\delta})$ words. Because $\delta < b/2$ and $\sigma < \rho$, $k n^{1+\delta} = o(k \cdot 2^{n^\rho}) = o(R)$, so all active fields of $D$ fit inside $\lfloor R/10 \rfloor$ words for large $n$. Let $Z(D) \in \mathbb{F}_p$ be the scalar value of the $R$-processor wiring with its pins set to $D$.
3. **Uniform evaluator $E$ within $T_+$:** Fix a uniform evaluator $E$ that reads $D$ as literal data, generates the genuine $R$-processor wiring in $O(R n \operatorname{poly}(w))$ ticks, and replaces each consecutive group of $k$ processors by a copy of $B$ (preserving $Z(D)$). Each exterior slot has an $O(w)$-bit batch/leg identifier, so traversing all $R/k$ copies of $B$, guessing summed internal wire bits, and multiplying local entries takes $O(R n^{1+\delta} \operatorname{poly}(w))$ ticks. Since $\delta < b/2$ and $\rho$ is small, $E(D)$ fits inside $T_+$ without private jobs. Fixing an $\mathbb{F}_p$-linear map $\lambda : \mathbb{F} \to \mathbb{F}_p$ with $\lambda(1) = 1$ and guessing $\lceil \log_2 p \rceil$ bits to accept below $\lambda(u) \bmod p$ yields $\#E(D) \equiv Z(D) \pmod p$.
4. **Self-referential diagonalization within $T_-$:** Give the fixed constant-length public program in $D$ two branches: Branch 1 accepts once ($+1$); Branch 2 copies the $\lfloor R/10 \rfloor$ active words of $D$ (zero-padding the rest, costing $O(R)$ ticks) and runs the compressed simulation of $E$ on its own actual description $D$ using §2 (in $o(T_-)$ public ticks plus $n^{20}$-step private jobs), accepting with multiplicity equal to the tallied compressor monomial in $\mathbb{F}_p$. Together the two branches fit inside $T_-$, yielding $Z(D) \equiv 1 + \#E(D) \equiv 1 + Z(D) \pmod p$—a contradiction. $\blacksquare$
