# C_B2(f_N) >= R*N eventually, R = 10^256 - 1, for list distinctness

All logarithms are base 2. `R` denotes the integer `10^256 - 1` (256 nines),
the declared coefficient. The declared guarantee is the version-2 eventual bound
with leading term `R*N`, exponent 1, log and loglog exponents 0, and an EMPTY
explicit remainder:

> **Main theorem.** For the fixed family `DIST` of Section 1 there is an integer
> `N0` such that `C_B2(f_N) >= R*N` for every integer `N >= N0`.

The declared finite projection is `(R, 1)`. It equals the leading term, so the
protected algebra in `expressions.py` accepts it.

**What is new here and what is not.** The only deep ingredient is a published
tensor-network lower bound (Theorem 2.2 of the OpenAI preprint cited in
Section 4). Its application to list distinctness in the full B2 model was first
submitted by others: e70d8290 (galarnon42, N*loglog N) and 0c1df0db
(Holindauer, R*N*(loglog N)^R). The main theorem is a WEAKER consequence of the
same source theorem. Under the protected comparator it is weaker than the
0c1df0db guarantee. This entry makes the consequence explicit on the finite
coefficient axis at exponent 1. The proof below is self-contained apart from
the cited Theorem 2.2. It includes its own conversion constants and its own
padding and threshold argument.

## 1. The fixed family, its evaluator and its NP verifier

For integers `w >= 1` put `n_w = 2w * 2^w`. Then `n_1 = 4`, `n_2 = 16`,
`n_3 = 48`, `n_4 = 128`, and `n_w` is strictly increasing in `w`.

**Definition (DIST).** For an input `x` of actual length `N = |x|`:

* If `N < 4`, then `f_N(x) = 0`. This includes `N = 0`, where `f_0 = 0`.
* If `N >= 4`, let `w = w(N)` be the largest integer `w >= 1` with `n_w <= N`.
  It exists because `n_1 = 4 <= N` and `n_w -> infinity`. Split the first `n_w`
  bits `x_1 ... x_{n_w}` into `M = 2^w` consecutive words
  `u_j = x_{(j-1)2w+1} ... x_{j*2w}` for `j = 1..M`, each of `2w` bits. Then
  `f_N(x) = 1` iff `u_1, ..., u_M` are pairwise distinct. The suffix
  `x_{n_w+1} ... x_N` is ignored.

The language is `L = { x : f_{|x|}(x) = 1 }`. Every length, including the small
lengths, is defined by this one rule, and it uses no advice.

**Evaluator `E`.** On input `x`, compute `N = |x|`. If `N < 4`, reject.
Otherwise compute `n_w` for `w = 1, 2, ...` until `n_{w+1} > N`. Since
`n_w >= 2^w`, there are at most `log N + 1` iterations, each on `O(log N)`-bit
integers. Then compare all `M(M-1)/2` pairs of words bit by bit. Since
`M <= N`, this takes `O(N^2 * log N)` bit operations. Accept iff no pair is
equal. `E` is one fixed deterministic polynomial-time algorithm for all `N`.

**NP verifier.** Take `W(N) = 0` and let `V(x, w)` accept iff `w` is the empty
string and `E(x)` accepts. If `x` is in `L`, the empty witness is accepted.
Conversely, if some `w` with `|w| <= 0` is accepted, then `w` is empty and
`E(x)` accepts, so `x` is in `L`. Thus `x in L` iff some `w` with
`|w| <= W(|x|)` has `V(x, w) = 1`, and `L` is in P, hence in NP. The same
language and algorithms serve every quantifier below.

For `N >= 4` write `D_w` for the Boolean function on `n_w` bits that is 1 iff the
`2^w` words of `2w` bits are pairwise distinct. Then
`f_N(x) = D_{w(N)}(x_1 ... x_{n_w})`.

## 2. Circuit model

We use the general B2 model of Li and Yang (ECCC TR21-023, 2021-02-20,
Sections 1.1, 2.1, 2.4 with footnotes 3-4, and 3.3). A circuit is a
deterministic acyclic graph with one output. Its sources are the `N` input
variables and, where a convention permits them, the constant nodes 0 and 1.
Every gate has exactly two input pins, each attached to an earlier node; the two
pins may be attached to the same node. A gate applies an arbitrary one of the 16
binary Boolean functions. Fan-out and depth are unrestricted, and subcircuits may
be shared. The output is one designated node: a gate, an input or a constant. The
size `s` is the number of gates, each counted once, including trivial or
degenerate gates. Inputs, constants, wires and output selection cost zero.
`C_B2(f)` is the least size of a circuit that computes `f` exactly on every
input.

The argument below treats constant nodes explicitly, as zero-cost sources. It
therefore applies verbatim whether or not constants are present. A negated
projection or any other unary or constant behaviour of a retained gate is just
one of the 16 truth tables and costs one gate. No other computational basis is
used, and no gate is uncharged. No gate is eliminated anywhere in this proof,
so no Li-Yang normalization step is needed: constants are zero-cost sources
encoded directly as unary vertices in Lemma 3.1.

## 3. Tensor networks over F_2 and the conversion lemma

We use the definitions of the cited source (Section 2.1 of the preprint in
Section 4), specialised to the field `k = F_2`.

* A *bit tensor of arity u* is a function `{0,1}^u -> k`.
* A *network* is a finite set of vertices, each carrying a bit tensor, together
  with a set of *wires*. Each wire pairs two argument positions, which may lie at
  different vertices. Each position that is not paired is a named *exterior bit*.
  For a fixed setting of the exterior bits, the network *represents* the value
  obtained by multiplying the vertex entries and summing over all settings of the
  paired (internal) bits.
* A network is *trivalent* if every vertex has arity at most 3.
* The *volume* counts the vertices and all wires, including one exterior wire per
  exterior bit. `vol_k(T)` is the minimum volume of a trivalent `k`-network that
  represents `T`.

**Lemma 3.1 (circuit to network).** Let `Gamma` be a B2 circuit with `s` gates
on `q` input variables that computes `g: {0,1}^q -> {0,1}`. Then the 0/1 table of
`g`, read in `F_2`, is represented by a trivalent `F_2`-network whose exterior
bits are exactly the `q` inputs, with

    volume <= 10 s + 3 q + 10.

*Proof.* Every source and gate of `Gamma` is a *node*. A *consumer occurrence* of
a node `z` is one of: an input pin of some gate attached to `z`, counted
separately for each pin, so a gate with both pins on `z` gives two occurrences;
or the output designation if the output is `z`. Write `d_z` for the number of
consumer occurrences of `z`. Summing over all nodes,
`sum_z d_z = 2s + 1`, because each of the `2s` pins and the single output
designation is attached to exactly one node.

Build the network as follows.

1. *Gate vertices.* For each gate `g` with function `phi_g`, create a vertex
   `G_g` of arity 3 with positions `(a, b, c)` and table
   `T_g(a,b,c) = 1` if `c = phi_g(a,b)`, else `0`. Position `a` is for the first
   pin, `b` for the second pin, and `c` is the gate's value.
2. *Constant vertices.* For each constant node `kappa` in `{0,1}` with
   `d_kappa >= 1`, create a vertex of arity 1 with table `[b = kappa]`. Its
   position is the constant's value.
3. *Value positions.* The value position of a gate is its `c`. The value position
   of a constant is the position from step 2. An input variable `x_i` has no
   vertex of its own; its value position is created in step 4.
4. *Distribution.* For each node `z`:
   * If `d_z >= 2`, build a binary tree of `d_z - 1` vertices of arity 3, each
     with the equality table `E(a,b,c) = [a = b = c]`. The tree has one root
     position and `d_z` leaf positions, and every edge inside it is a wire. A
     binary tree with `d_z - 1` internal ternary nodes has exactly `d_z + 1`
     free ends. If `z` is a gate or a constant, wire its value position to the
     root. If `z = x_i`, the root position is left unpaired and is the exterior
     bit `x_i`. Wire the `d_z` leaf positions one-to-one to the consumer
     occurrences of `z`.
   * If `d_z = 1` and `z` is a gate or a constant, wire its value position
     directly to its unique consumer occurrence. If `d_z = 1` and `z = x_i`,
     the consumer occurrence's position is left unpaired and is the exterior
     bit `x_i`.
   * If `d_z = 0` and `z = x_i`, create a vertex of arity 1 with the all-ones
     table. Its unpaired position is the exterior bit `x_i`. If `d_z = 0` and
     `z` is a gate, create an arity-1 all-ones vertex and wire it to `c`. If
     `d_z = 0` and `z` is a constant, nothing was created for it.
5. *Output.* The output designation is a consumer occurrence of the output
   node. Realise it as a vertex `P` of arity 1 with table `P(c) = [c = 1]`,
   created before step 4; its single position IS the position of this consumer
   occurrence. So step 4 wires that position to a leaf or value position, or,
   when the output node is an input `x_i` with `d = 1`, leaves it unpaired as
   the exterior bit `x_i`.

Every vertex has arity at most 3, so the network is trivalent. Every position is
paired exactly once or is one of the exterior bits `x_1 ... x_q`. Each exterior
bit is created exactly once in step 4.

*Correctness.* Fix the exterior bits to `y` in `{0,1}^q`. A setting of the
internal bits contributes a nonzero product only if every vertex table equals 1.
Equality trees force every copy of a node's value to equal the bit at its root.
For `x_i` that bit is `y_i`. A constant vertex forces `kappa`. A gate vertex
forces `c = phi_g(a,b)`, where `a, b` are copies of the values of its pin nodes.
Because `Gamma` is acyclic, induction in topological order shows that at most one
setting has all tables equal to 1: the one in which every node carries its true
value under `y`. That setting has all tables equal to 1 except possibly `P`,
whose entry is `[g(y) = 1]`. All-ones vertices contribute the factor 1. Hence the
represented value is `g(y)`, read in `F_2`, for every `y`. Repeated pins, shared
subcircuits, unused nodes, an output that is an input or a constant, and
degenerate gate functions are all covered by the construction.

*Counting.* Vertices:

* `s` gate vertices;
* at most `sum_z max(d_z - 1, 0) <= sum_z d_z = 2s + 1` equality vertices;
* at most 2 constant vertices;
* 1 output vertex;
* at most `s + q` all-ones vertices.

So `V <= 4s + q + 4`. Each vertex has at most 3 positions, and every position is
either one end of an internal wire or one of the `q` exterior bits. Hence
`2i + q <= 3V`, where `i` is the number of internal wires. The volume counts
`V` vertices, `i` internal wires and `q` exterior wires, so

    volume = V + i + q <= V + (3V - q)/2 + q = (5V + q)/2
           <= (5(4s + q + 4) + q)/2 = 10s + 3q + 10.   QED

**Lemma 3.2 (restriction to the prefix).** For `N >= 4` and `w = w(N)`,
`C_B2(f_N) >= C_B2'(D_w)`. Here `C_B2'` is B2 size in which constant source
nodes are permitted at zero cost.

*Proof.* In a circuit for `f_N`, replace every input `x_j` with `j > n_w` by the
constant node 0. No gate is added or removed. The result computes
`f_N(x_1..x_{n_w}, 0, ..., 0) = D_w(x_1..x_{n_w})`, because `f_N` ignores the
suffix. QED

Lemma 3.1 allows constant nodes, so combining Lemmas 3.1 and 3.2 gives, for
every `N >= 4` with `w = w(N)` and `s = C_B2(f_N)`,

    vol_{F_2}(D_w) <= 10 s + 3 n_w + 10.            (3.3)

## 4. The external premise: Theorem 2.2 of the 9/4 preprint

**Source.** OpenAI, *The matrix multiplication exponent is nine fourths*,
OpenAI Math Release preprint, November 24, 2026 edition. It is in the
repository `openai/math` at commit `92b516ef8e2abf66c3db7aa31438d3010bc7956f`,
path `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf`
(SHA-256 `ddde9ab7755596c6f0210c148985f9761f2c291582e4d0a045987ad1766e5a01`). The relevant parts are
Section 2.1, which defines networks, volume and `D_w`; Theorem 2.2; and
Section 4, which proves it.

**Theorem 2.2 (Volume of list distinctness), together with its surrounding
definitions in source Sections 2 and 2.1.** Fix a
finite field `k`. For `w >= 1` let `D_w` be the zero-one tensor for a list of
`2^w` words of `2w` bits each, with value one exactly when the words are
pairwise distinct; it has `n_w = 2w * 2^w` exterior bits. Let `vol_k` be the
minimum trivalent volume over `k`. Then there is a constant `sigma > 0`,
depending only on `k`, such that for all sufficiently large `w` and every
integer `1 <= t <= 2^w`,

    vol_k(D_w^{(x) t}) > t * n_w * w^sigma.

**How the hypotheses are met.** We take `k = F_2` and `t = 1`. Then
`1 <= t <= 2^w`, and `D_w^{(x)1} = D_w`. Our `D_w` (Section 1) is the source's
`D_w`: the same number of words, the same word length and the same predicate.
The order in which the `n_w` bits are listed is immaterial, since relabelling
exterior bits does not change volume. Our networks (Section 3) are the source's
trivalent `k`-networks, and our volume is its volume. So there are
`sigma = sigma(F_2) > 0` and `w_0` such that

    vol_{F_2}(D_w) > n_w * w^sigma     for every integer w >= w_0.   (4.1)

Only `sigma > 0` is used. The value of `sigma` is never needed, and `w_0` and
`sigma` depend on nothing but the fixed field `F_2`.

**Supplied source evidence.** The reviewer does not retrieve links. The
supporting arguments are therefore supplied verbatim, unmodified and with their
SHA-256 values, as five evidence files in this submission. All are LaTeX source
from `openai/math` at the commit above, used under the Apache License 2.0.

| Evidence file | Contents | Used for |
|---|---|---|
| `source-1-list-distinctness.md` | 9/4 preprint: `obstruction.tex` (statement of Theorem 2.2, `thm:many`, with the definitions of networks, volume and `D_w`), `background.tex` (Section 3, prices and wire distances), `list.tex` (Section 4, the complete proof of Theorem 2.2, including Lemma 4.1 `lem:uniform-demand`) | the theorem and its proof |
| `source-2-no-ports-geometry.md` | Hamiltonian-cycle companion: `entropy.tex` (graph-entropy bound, Corollary 5.2), `product.tex` (product theorem, Theorem 6.1 `prod:main`) | step (c) |
| `source-3-exact-batches.md` | Hamiltonian-cycle companion: `prices.tex`, `model.tex` (signed counting tensor and the statement of Theorem 12.1 `thm:batches`), `compress.tex` (Section 13, compression from ports), `gap.tex` (Theorem 14.1 `thm:gap`, clock gap), `batch.tex` (proof of Theorem 12.1) | step (d) |
| `source-4-ports-descent.md` | Euclidean-geometry companion: `port-graphs.tex` (Definition 11.1 `def:ports`), `catalysts.tex` (`def:tag`, tagged permutations), `exact.tex` (Proposition 14.1 `prop:oracle-descent` and its proof), `descent.tex` | steps (b) and (d) |
| `source-5-compressor.md` | Euclidean-geometry companion: `compressor.tex` and `compressor-appendix.tex` (`thm:conversion`, `thm:compressor`, the fixed wire identities used by the descent) | step (d) |

These are the results that the proof of Theorem 2.2 cites directly (source-1,
`list.tex`): `cor:graph-entropy`, `prod:main`, `thm:batches`, `def:ports`,
`def:tag` and `prop:oracle-descent`. They come with the main lemmas that their
own proofs invoke. Some deeper foundational results of the companions are cited
inside these files and are not reproduced because of the 256 KiB package limit:
the general calculus of prices and CAT(0) extensions (Euclidean-geometry
Sections 2-4), the width and sorting lemmas, and the trace encoding. They appear
inside the reproduced files as `\ext{G}{...}` and `\ext{P}{...}`
cross-references.

The steps below summarise how the supplied files fit together.

*(a) Reduction to tagged permutations (source Section 4.1).* Put `h = w - 1` and
`N' = 2^h`. The tagged-permutation tensor `Tag(h,h)` takes `N'` records
`(j_i, x_i)` and payloads `y_j`. It is 1 iff `i -> j_i` is a permutation `pi`
and `x_i = y_{j_i}` for all `i`. Two `D_w` tests check it.

* The first test checks the tags. It uses the words `(0, j_i, 0^{h+1})` padded
  by the distinct words `(1, j, 0^{h+1})`. There are `2N' = 2^w` words of length
  `2w`, and they are distinct iff the tags form a permutation.
* The second test checks the payloads. Its first `N'` words are
  `(j_i, 0, x_i, 0)`. At address `j` it sums two choices: the reserve word
  `(j, 1, 0^h, 0)` with weight 1, and the comparison word `(j, 0, y_j, 0)` with
  weight `-1`. For tags forming `pi`, the only possible collision at `j` is with
  the record `i = pi^{-1}(j)`. The signed sum is therefore
  `prod_j (1 - 1{x_{pi^{-1}(j)} != y_j}) = prod_j 1{x_{pi^{-1}(j)} = y_j}`, in
  every characteristic.

Copying, selector bits and pinning cost `O(N'h)` volume. Hence a realization of
`D_w^{(x)t}` of volume `V` gives `Tag(h,h)^{(x)t}` in volume
`2V + O(tN'h)`.

*(b) The dichotomy.* A field *has ports* (source Section 4.2;
*Euclidean geometry in the asymptotic spectrum of tensors*, same release,
Definition 11.1) if some bounded-degree regular graph family of unbounded order
satisfies a uniform nonlinear Poincare inequality
`V(x) <= gamma * E_G(x)` for every placement into every Hadamard spectral space
over the field. This depends only on the characteristic. Exactly one of "ports"
and "no ports" holds for `F_2`. The theorem is proved in both cases, so we need
not know which one applies.

*(c) No ports (source Lemma 4.1).* Pin each list's tags to a uniform
permutation. The network topology then realizes the permutation of
`r = tN'h` payload bits, and each input bit has `q = N'` equally likely
destinations. Give each exterior bit an equality leaf and connect the
components. Pick a placement in a port-free subclass of Hadamard spectral spaces
that is closed under products and ultralimits. Such a subclass comes from the
product theorem of *Circuit lower bounds for Hamiltonian cycle and the
permanent* (same release), Theorem 6.1. Monotonicity and additivity of prices
give `r * E_mu d <= m * E_alpha d`, with `m` proportional to network size. The
graph-entropy bound (same companion, Corollary 5.2) gives
`H_nu(Y|X) <= C(1 + beta_nu)`, while `H_nu(Y|X) >= log(q/2)`. A minimax over
the compact convex set of squared-distance tables yields a placement with
`E_mu d >= (1/2) sqrt(c log q)` and `E_alpha d <= 1`. Hence size is
`Omega(r sqrt(log q))`. So `2V + O(tN'h) >= c' tN'h sqrt(h)`, and since
`n_w = 4N'(h+1)`, (2.2) holds for every fixed `0 < sigma < 1/2`.

*(d) Ports (source Section 4.3).* The exact batch lower bound of the
Hamiltonian-cycle companion (Theorem 12.1) gives `delta, xi > 0` with
`vol_k((U*_l)^{(x) j}) > j * l^{1+delta}` for `1 <= j <= 2^{l^xi}`. Here
`U*_l` is a signed path-counting tensor of a clocked universal machine. The
descent with tagged-permutation gates (Euclidean-geometry companion,
Proposition 14.1) supplies `a > 0`. A network of size `s` with `e` exterior bits
becomes a network for `d` copies, of size `<= C d s h^{-a} + e (log h)^C`, built
from trivalent gates and `Tag(h,h)` tests. This holds for every network size in
a fixed polynomial range `N' <= s <= N'^J`, with `log2 d = O((log h)^2)`,
uniformly in the network.

Suppose a cheap realization of `D_w^{(x)t}` existed, with
`sigma < min{a/4, b*delta/4, 1/4}` and `b > max{2, 2/xi}`. By (a), batches of
`Tag` tests could be substituted at cost `O(tN'h^{1+sigma})`. Start from `N'^2`
copies of a polynomial-size network for `U*_l` with `l = ceil(h^b)`, and iterate
the descent `L > 2A/a` times. The size per exterior bit obeys
`x' <= h^{-a/2} x + h^{2 sigma}`, so it ends at `O(h^{2 sigma}) = o(l^delta)`.
This contradicts the exact batch lower bound. Hence (2.2) holds in this case
too, for a fixed `sigma > 0` depending on the field.

In both cases the source proves (2.2) for one fixed `sigma(k) > 0`, uniformly in
`t`. We use only the case `t = 1`.

**Status of the premise.** Theorem 2.2 is an external result of the cited
preprint. Its proof and its directly cited inputs are supplied verbatim as
evidence (table above), and the summary (a)-(d) shows how they combine. If the
premise were withdrawn, this entry would fall with it. Nothing below depends on `sigma` being explicit.

## 5. Length accounting and the eventual bound

**Lemma 5.1.** For every `N >= 4` with `w = w(N)`:

1. `n_w <= N < n_{w+1}`;
2. `n_w > N/4`;
3. `w -> infinity` as `N -> infinity`. Precisely, `w > log N - log log N - 2`
   for every `N >= 4`.

*Proof.* (1) is the definition of `w`. (2): `n_{w+1}/n_w = 2(w+1)/w <= 4` for
`w >= 1`, so `N < n_{w+1} <= 4 n_w`. (3): `w` is nondecreasing in `N` and
`w(n_v) = v` for every `v`, so `w` is unbounded and tends to infinity. For the
explicit form, `N < n_{w+1} = 2(w+1) 2^{w+1}` and `w + 1 <= log N`. Hence
`N < 4 log N * 2^w`, so `2^w > N/(4 log N)`, which gives
`w > log N - log log N - 2`. QED

**Proof of the main theorem.** Fix `N >= 4`, let `w = w(N)` and
`s = C_B2(f_N)`. By (3.3) and (4.1), whenever `w >= w_0`,

    n_w * w^sigma < vol_{F_2}(D_w) <= 10 s + 3 n_w + 10,

so

    s > ( n_w (w^sigma - 3) - 10 ) / 10.                 (5.2)

Let `w_1` be the least integer with `w_1 >= w_0` and `w_1^sigma >= 40R + 4`.
It exists because `sigma > 0`. Suppose `w >= w_1`. Then `w^sigma - 3 > 0`, so
by Lemma 5.1(2),

    s > ( (N/4)(w^sigma - 3) - 10 ) / 10
      >= ( (N/4)(40R + 1) - 10 ) / 10
      =  R*N + N/40 - 1
      >= R*N        whenever N >= 40.

By Lemma 5.1(3) there is `N1` such that `w(N) >= w_1` for every `N >= N1`. In
fact `w` is nondecreasing, so `N1 = n_{w_1}` works. Put
`N0 = max(N1, 40)`. Then `C_B2(f_N) >= R*N` for EVERY integer `N >= N0`. That
is the declared eventual bound with leading term `R*N` and empty remainder.
QED

**Quantifiers.** One family `DIST`, one evaluator and one verifier are fixed in
Section 1, before any constant is chosen. The constant `sigma` and threshold
`w_0` come from the cited theorem for the fixed field `F_2`. `R` is the declared
constant, and `N0` depends only on `sigma`, `w_0` and `R`. The bound holds at
every integer length `N >= N0`, not only at the distinguished lengths `n_w` and
not along a subsequence. Lengths `N` between `n_w` and `n_{w+1}` are covered by
Lemma 3.2 and Lemma 5.1(2), and the denominator is the full actual length `N`,
including the ignored suffix.

## 6. The declaration, its projection and the remainder

* `bound.json` declares `circuitbreaker-expression-v2` with guarantee
  `eventual_lower_bound`. Its leading term is `polynomial_log` with
  `c = R = 10^256 - 1` (256 nines over 1), `p = 1`, `q = 0`, `r = 0`, and its
  remainder is `explicit` with `terms = []`. The joint statement this renders
  is: there exists `N` such that `C_B2(f_n) >= R*n` for every integer `n >= N`.
  That is exactly the main theorem.
* The finite projection `(R, 1)` asserts `liminf C_B2(f_n)/n >= R`. It is
  implied by the eventual bound: for `n >= N0`, `C_B2(f_n)/n >= R`.
* No remainder is claimed. The theorem's own slack `N/40 - 1` is nonnegative for
  `N >= 40`, so the empty sum is justified at every `n >= N0`.
* Not claimed: any explicit positive exponent of `log N`, since `sigma` is not
  explicit; any practical threshold, since `N0` is astronomically large and
  non-explicit through `sigma`; and anything about NP versus P/poly.

**Relation to the expression comparator.** The guarantee `R*N` with an empty
remainder is implied by the guarantee `R*N*(loglog N)^R` of 0c1df0db, and the
comparator classifies this entry as weaker. The entry asserts the finite
coefficient at exponent 1 that the shared source theorem supports, with a
complete eventual (not merely liminf) statement and an empty remainder.
