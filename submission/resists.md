# `Resists`: Exact Batch Lower Bound for $U_n^*$ (`Theorem 12.1`)

> **Scope:** Self-contained distillation of `Resists` (OpenAI, *Circuit lower bounds for Hamiltonian cycle and the permanent*, Part II, Sections 12–15), using the port-based compressor expansion in `ports.md` and `spectral_compression.md` over $\mathbb{F}_2$.

---

## 1. The Clocked Universal GapP Tensor $U_n^*$

Fix a self-delimiting binary encoding of multitape Turing machines. On input $x \in \{0,1\}^n$ (beginning with a program code), run the program with read access to $x$, allowing one fresh private guess bit per step, for $n^{100}$ simulated steps per branch. Valid halts return $+1, -1,$ or $0$; errors/timeouts return $0$. Let $U_n^*(x) \in \mathbb{Z}$ be the signed sum over all branches (reduced modulo $2$ in $\mathbb{F}_2$, or in any finite field $\mathbb{F}$ of characteristic $p$).

* **Polynomial-size `Net` for one copy:** A deterministic verifier checks the $n^{100}$ guess bits (forcing unused guess bits to $0$) using a uniform $\text{poly}(n)$-size bounded-fan-in circuit. Encoding each gate predicate as a trivalent table and summing over internal gate/guess bits gives an exact trivalent `Net` over $\mathbb{F}$ for $U_n^*$ of volume $n^{O(1)}$.

---

## 2. Two-Clock Port Compression (`Theorem 14.1` / `ports.md`)

Given a closed `Net` $G$ indexed by base vertices and lanes $x \in \{0,1\}^h$ (degree $d \ge 4$, $P$ positions, max width $D$):
* **Port compressor (`ports.md` & `spectral_compression.md`):** A sequence of $t$ compressor blocks replaces direct enumeration by a sum over admissible histories $\tau$ and reduced shared arc bits of total width $2^{-t} P D$, while each position $v$ evaluates a local contraction using at most $C^t$ motif occurrences of string width $\le C^t(D+1)$ over fixed prime-field scalars $\alpha$.
* **Public vs. private clocks:** Fix a public program running in time $T_+ = n^{1+O(\rho)}$ (for small $\rho > 0$, $w = \Theta(n^\rho)$) and a smaller target clock $T_- = \Theta(n^{-2b}) T_+$.
  1. **Direct wiring:** A uniform generator builds the $R$-processor network for a program description $D$ in $O(R n \operatorname{poly}(w))$ steps.
  2. **Compressed evaluation:** Choosing $a, z, b > 0$ with $2b < \min\{a/2, z\}/2$ and small $\rho$, the public machine guesses the history $\tau$ and reduced arc bits, dispatches local motif records of length $B = (C^t)^2(D+S+1)w^q$ to private $n^{20}$-step jobs (which fit inside $U_n^*$'s $n^{100}$ clock), and tallies the public exponent weights $\alpha^{\sum_j e_j}$ in $o(T_-)$ public steps.

---

## 3. Exact Batch Lower Bound (`Theorem 12.1`)

**Theorem (`Resists`):** Fix a finite field $\mathbb{F}$ of characteristic $p$ admitting ports (`ports.md`, `Proposition 11.2`). There exist $\sigma, \delta > 0$ such that for all sufficiently large $n$ and every $1 \le k \le 2^{n^\sigma}$, every trivalent `Net` over $\mathbb{F}$ realizing $(U_n^*)^{\otimes k}$ has volume $> k n^{1+\delta}$.

*Proof:* Suppose a `Net` $B$ realizes $(U_n^*)^{\otimes k}$ with volume $\le k n^{1+\delta}$ for some $1 \le k \le 2^{n^\sigma}$.
1. **Substitute $B$ into $R$ processors:** Wire $R$ copies of $U_n^*$ (for $R \approx n^{O(1)}$) to evaluate a public program description $D$, giving scalar $Z(D) \in \mathbb{F}_p$. Replace each consecutive group of $k$ copies of $U_n^*$ by one copy of $B$.
2. **Evaluator $E(D)$:** Fix an $\mathbb{F}_p$-linear map $\lambda : \mathbb{F} \to \mathbb{F}_p$ with $\lambda(1) = 1$. An evaluator $E$ reads $D$ as data, generates the pins/links in $O(R n \operatorname{poly}(w))$ steps, traverses the $R/k$ copies of $B$ in $O(R n^{1+\delta} \operatorname{poly}(w))$ steps, and guesses $\lceil \log p \rceil$ bits to accept with multiplicity $\lambda(u) \bmod p$. Thus $\#E(D) \equiv Z(D) \pmod p$.
3. **Self-referential diagonalization:** Give the public program two branches: Branch 1 accepts once; Branch 2 runs the compressed simulation of $E$ on its own actual description $D$ using the $T_-$-clocked compressor. Because $\delta < b/2$ and $\rho$ is small, the compressed simulation fits inside $T_+$. Branch 2 contributes $Z(D) \pmod p$, while Branch 1 adds $+1$, yielding $Z(D) \equiv 1 + Z(D) \pmod p$—a contradiction. $\blacksquare$
