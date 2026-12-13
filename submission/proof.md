# No ports in some characteristic (zero included) gives every log exponent below 1/2 (unscored conditional lemma)

**Scope.** This submission makes one unscored string claim. It has no `bound.json`, no coefficient or exponent
pair, and no lane or global endpoint. The claim is **explicitly conditional**. Its hypothesis is that there is
some field `k`, of any characteristic (zero or prime; for example `k = Q` or `k = F_p`), whose Hadamard
spectral spaces have no ports. This submission does not prove or
assume that hypothesis outright, and it claims no unconditional circuit lower bound.

**Sources.** All sources are OpenAI preprints dated November 24, 2026, taken from github.com/openai/math at
revision `3344da59991ed94f9ba711217b29c1d760badfa6`:

- [MM] *The matrix multiplication exponent is nine fourths*.
- [HC] *Circuit lower bounds for Hamiltonian cycle and the permanent*.
- [G] *Euclidean geometry in the asymptotic spectrum of tensors*.

Theorem numbers follow the PDFs. The supplied files reproduce the LaTeX byte for byte, inside fenced blocks.

## 1. Statement

`C(f)` is the minimum gate count of a Li-Yang full-B2 circuit for `f`. Such a circuit has one output and
fan-in-two gates with any of the 16 truth tables. Fan-out and depth are unrestricted, every gate counts, and
inputs and constants are free. Logarithms are base 2.

**Padded distinctness `L`.** For `w >= 1` put `n_w = 2w 2^w`. `D_w` reads `n_w` bits as `2^w` consecutive words
of `2w` bits, and outputs 1 iff the words are pairwise distinct.

- For input length `N < 4`, `L_N = 0`.
- Otherwise let `w = w(N)` be the largest `w >= 1` with `n_w <= N`. This is defined because `n_1 = 4`. Then
  `L_N` outputs `D_w` of the first `n_w` bits and ignores the rest.

One pairwise-comparison algorithm decides `L` in polynomial time at every length. So `L` is in NP with the
empty witness, although eligibility is not needed for an unscored claim.

**Ports, in the form used.** This is [MM, Section 4.2] (file `src-mm.md`, MM-3). A class of Hadamard spaces
*has ports* if it admits regular graphs (regular multigraphs, loops and parallel arcs allowed, as in [G, Definition 11.1] and
[HC, Section 2]) of unbounded order and common bounded degree with the following
property. For every placement of their vertices into any space of the class, the mean squared distance of two
independent uniform vertices is at most a fixed constant times the mean squared edge length. A field *has
ports* when its Hadamard spectral spaces have this property.

Here a Hadamard spectral space over a field `k` is a complete CAT(0) space carrying spectral prices for tensors
over `k` ([MM, Section 3], MM-2; [HC, Section 2], P-1). [MM] cites [G, Definition 11.1] for this notion (P-2). By
[G]'s own remark, Definition 11.1 agrees with it through [G, Theorem 4.3]. The proof below uses only the
Hadamard form, so Theorem 4.3 is not a premise.

**Claim.** *Suppose there is a field `k` (of any characteristic; in particular `k = Q` or `k = F_p`) that has no
ports, in the sense just stated: the class of Hadamard spectral spaces over `k` has no ports. Then for every rational `q` with `0 < q < 1/2` there
is `N_q` such that `C(L_N) >= N (log N)^q` for every integer `N >= N_q`.*

Equivalently, by contraposition: if for some rational `0 < q < 1/2` the inequality `C(L_N) < N (log N)^q`
holds for infinitely many `N`, then every field, of every characteristic including zero, has ports in this sense.

## 2. How the hypothesis meets each cited result

Let `k` be the field of the hypothesis, of characteristic `chi` (zero or prime). Let `X_k` be the class of all
Hadamard spectral spaces over `k`, and assume `X_k` has no ports. Every source statement used below is made for
an arbitrary field: the price axioms of [MM, Section 3] begin "Fix a field and a finite set S of at least two
sites" (MM-2), those of [HC, Section 2] begin "Fix a field K" (P-1), [MM, Lemma 4.1] begins "Let the field
have no ports" (MM-3), and [HC, Theorem 6.1] and [HC, Corollary 5.2] concern an abstract class of Hadamard
spaces. The only finite-field statements in the supplied sources ([MM, Section 2.1] "Fix a finite field k",
[MM, Proposition 2.3] and [MM, Section 4.3]) are not premises here; Section 2.1 is used only for the
definitions of networks, size and volume, which are field-independent.

1. **[HC, Theorem 6.1] (product theorem, `src-product.md`).** Its hypotheses are: `X_k` is a nonempty,
   isometry-invariant class of Hadamard spaces, closed under positive rescaling, closed convex subspaces and
   pointed ultralimits, and without ports. They hold for the following reasons.
   - *Nonempty.* A one-point space with all prices zero is in `X_k`.
   - *Isometry and rescaling.* Prices transport along isometries, and rescaling multiplies distances and
     prices by the same factor (P-1, "One can rescale the metric and all prices by a common positive factor").
   - *Closed convex subspaces.* A closed convex subset of a Hadamard space is Hadamard. Prices on finite subsets
     are restricted unchanged.
   - *Pointed ultralimits.* An ultralimit of CAT(0) spaces is a complete CAT(0) space (Bridson-Haefliger,
     Chapter II.3, Corollary 3.10 and Chapter I.5; these are stated for sequences, but the same argument, as in P-3, applies verbatim to
     pointed ultralimits over an arbitrary index set and nonprincipal ultrafilter). The prices pass to the limit by [G, Section 2 "Limits of
     spectral spaces"] (P-3), using the transport bound (price:transport) and
     `diam <= delta <= tree sum` (P-1).

   The conclusion is a nonempty subclass `M` with the same closure properties, no ports, and closure under
   finite `l2` products. [MM, Lemma 4.1] invokes exactly this.
2. **[HC, Corollary 5.2] (pair laws on a graph, `src-entropy.md`).** It needs "a class of Hadamard spaces
   without ports" and the energy comparison `E_mu(f) <= beta E_alpha(f)` for placements in that class. [MM,
   Lemma 4.1] applies it to `M` with `beta = beta_nu`, and the comparison holds by the definition of `beta_nu`
   (MM-3).
3. **Price bound inside [MM, Lemma 4.1].** For a network over `k` placed in a space of `M`, the wires supply
   the exterior tensor by restriction. This is the network price bound stated after [HC, Lemma 2.1] (P-1),
   which uses monotonicity and additivity of spectral points ([MM, Section 3], MM-2). So the sum of
   destination distances is at most the sum of internal edge lengths, giving `r E_mu d <= m E_alpha d`.
   Everything stays over the field `k` of the hypothesis, so no field comparison ([G, Lemma 2.3]) is used.

## 3. Lemma A: from a circuit to a network over any field

*Let `k` be any field and `f : {0,1}^m -> {0,1}` nonconstant. Then the 0/1 table of `f` over `k` has a
trivalent network of volume at most `5 C(f) + 3m + 5`.* Volume counts vertices plus all wires, with one wire for
each exterior index ([MM, Section 2.1], MM-1).

*Proof.* Start from a circuit with `C(f)` gates.

- **Normalize.** Substitute constants into the truth tables. A gate with one constant pin becomes a gate of its
  other pin, read on both pins. A gate that becomes constant is deleted, and its value is substituted onward.
  Then delete every gate that is unused and is not the output, and repeat. The result computes `f` with
  `s <= C(f)` gates and no constants. Because `f` is nonconstant, the output is a gate or an input.
- **Consumers.** A consumer is a gate pin, counted separately even when both pins read the same signal, or the
  output designation. There are `2s + 1` consumers. Signal `z` has `d_z` consumers, and only inputs can have
  `d_z = 0`.
- **The network.**
  1. Each gate `c = g(a,b)` becomes a ternary vertex with table `[c = g(a,b)]`.
  2. Each signal with `d_z >= 2` gets a tree of `d_z - 1` ternary equality vertices.
  3. The output consumer becomes a unary vertex `[c = 1]`.
  4. Each unused input gets a unary all-ones vertex.

  Each input index is an exterior bit.
- **Counting.** `sum over d_z >= 2 of (d_z - 1) = s + 1 - m + Z`, where `Z <= m` is the number of unused inputs.
  So the vertex count is `v = 2s + 2 - m + 2Z <= 2s + m + 2`. With `i` internal wires, `2i + m <= 3v`, so the
  volume is `v + i + m <= (5v + m)/2 <= 5s + 3m + 5`.
- **Exactness.** For each exterior assignment, induction in topological order shows that only the true
  evaluation has a nonzero product, and that product is `[f(x) = 1]`. Entries are 0 or 1, so this holds in
  every characteristic.

This is the construction quoted in MM-1 (proof of [MM, Proposition 2.3]: "use the zero-one table of each gate,
copy bits at fan-outs with equality tables, and pin the output to one"). QED

## 4. Lemma B: no ports gives every exponent below 1/2 for `D_w` (t = 1 case of [MM, Sections 4.1-4.2])

*Let the field `k` (any characteristic, including zero) have no ports in the sense of Section 1. For every fixed `0 < sigma < 1/2` there
is `w_0` such that `vol_k(D_w) > n_w w^sigma` for every `w >= w_0`.*

*Proof.* I check each step of MM-3 at `t = 1`. Put `h = w - 1` and `N = 2^h`, so `n_w = 2w 2^w = 4N(h+1)`.

1. **Tagged permutations from two distinctness tests ([MM, Section 4.1]).** Let `V` be the volume of a network
   for `D_w`.
   - *First test.* The `2N` words are `(0, j_i, 0^{h+1})` and the fixed words `(1, j, 0^{h+1})`, all of length
     `2w`. The test passes iff the tags `j_i` form a permutation `pi`.
   - *Second test.* The first `N` words are `(j_i, 0, x_i, 0)`. At address `j` in the second half there is a
     summed selector bit. It chooses between the reserve word `(j, 1, 0^h, 0)` with weight `+1` and the
     comparison word `(j, 0, y_j, 0)` with weight `-1`. Its value is
     `prod_j (1 - [x_{pi^{-1}(j)} != y_j]) = prod_j [x_{pi^{-1}(j)} = y_j]` in every characteristic. In
     characteristic 2, `-1 = +1`, and the factorization is unchanged.
   - *Extra volume.* Copying each of the `Nh` tag bits into both tests takes `O(Nh)` equality vertices. Each
     of the `N` selector bits is fanned to the `2w` positions of its word through `O(w)` multiplexing and
     equality vertices, plus one weight vertex. The `O(Nw)` constant positions are pinned by unary vertices.
     All of this has volume `O(Nh)`.

   So `Tag(h,h)` has a network of volume at most `2V + c_1 N h`, with `c_1` absolute.
2. **Pin the tags.** Pin the tags to a permutation `pi` by attaching unary pin vertices (or absorbing them into
   the adjacent tables). This adds at most `Nh` to the size, which is absorbed into `c_1`. The pinned network
   realizes the `r = Nh` independent payload wires joining bit `b` of `x_i` to bit `b` of `y_{pi(i)}`. Under
   a uniform `pi`, each payload input bit has a uniform destination among `N` output positions. So [MM,
   Lemma 4.1] applies with `q = N`.
3. **[MM, Lemma 4.1] (uniform destinations).** With no ports (Section 2), the topology has size at least
   `c_2 r sqrt(log q)` for all large `q`, where `c_2 > 0` is a constant. Its proof in MM-3 uses the premises
   checked in Section 2. It also uses compactness of the table set `K` (via the ultralimit closure) and of the
   laws `nu <= 2 mu`, together with a bilinear minimax theorem on compact convex sets (von Neumann/Sion).
4. **Conclude.** Size and volume agree up to an absolute factor for trivalent networks (MM-1). So
   `2V + c_1 N h >= c_3 N h^{3/2}` for some `c_3 > 0`, and `V >= (c_3/2) N h^{3/2} - (c_1/2) N h`. With
   `n_w = 4N(h+1)` and `h >= w/2`, for large `w` this gives
   `V >= (c_3/(16 sqrt 2)) n_w w^{1/2} - c_1 n_w/8 > n_w w^sigma` whenever `sigma < 1/2`. This is the conclusion of
   [MM, Section 4.2]: "this proves (2.2) for any fixed `0 < sigma < 1/2` and all sufficiently large `w`". QED

## 5. Lemma C: every length

*If `vol_k(D_w) > n_w w^sigma` for all `w >= w_0`, for some field `k` and fixed `sigma > 0`, then for every
`0 < q < sigma` there is `N_q` with `C(L_N) >= N (log N)^q` for all `N >= N_q`.*

*Proof.*

- **Reduce to `D_w`.** Fix `N` and `w = w(N)`. As `N -> infinity`, `w(N) -> infinity`. Fixing the ignored
  suffix to 0 and substituting constants turns a circuit for `L_N` into one for `D_w` with no more gates. So
  `C(L_N) >= C(D_w)`.
- **Apply Lemma A.** `D_w` is nonconstant, so Lemma A with `m = n_w` gives
  `C(D_w) >= (n_w w^sigma - 3 n_w - 5)/5`.
- **Compare `n_w` with `N`.** Maximality of `w` gives `N < n_{w+1} = n_w 2(w+1)/w <= 4 n_w`, so `n_w > N/4`.
  Since `w + 1 <= 2^w`, also `N < n_{w+1} <= 2^{2w+2}`, so `w > (log N)/2 - 1 >= (log N)/3` once
  `log N >= 6`.
- **Conclude.** For large `N` (so that `w^sigma >= 3`), `C(L_N) >= (N/20)((log N/3)^sigma - 3) - 1`. Divide by
  `N (log N)^q`. The ratio is at least `(1/20) 3^{-sigma} (log N)^{sigma-q} - 3/20 - 1/N`, which tends to
  infinity because `sigma > q`. So it exceeds 1 for all `N >= N_q`. QED

## 6. Proof of the Claim

Let `k` be a field with no ports (any characteristic) and fix rational `0 < q < 1/2`. Put `sigma = (q + 1/2)/2`, so that `q < sigma < 1/2`.
Lemma B gives `vol_k(D_w) > n_w w^sigma` for all large `w`. Lemma A holds over `k`, as over every field,
and Lemma C then gives `C(L_N) >= N (log N)^q` for all `N >= N_q`. QED

## 7. Premises and where they are supplied

| premise | status |
| --- | --- |
| Price axioms; monotonicity and additivity; network price bound; (price:transport); `diam <= delta <= tree` | proved in MM-2 and P-1 |
| Prices pass to metric completions and pointed ultralimits | proved in P-3 ([G] "Limits of spectral spaces"; its `eq:move` and `eq:span-price` are P-1's (price:transport) and the tree bound) |
| [HC, Theorem 6.1] product theorem | complete proof in `src-product.md`. Its internal steps: `prod:power-obstruction` uses [HC, Theorems 4.2 and 5.1] (`src-entropy.md`), Hoory-Linial-Wigderson expanders of every large order, and a noise-contraction estimate proved inline. `prod:extract` uses finite Ramsey and the Gram lemma proved inline. `prod:midextend` and the Zorn minimality step reuse the iteration of Theorem 4.2. |
| [HC, Corollary 5.2], Theorems 4.2 and 5.1 | complete proofs in `src-entropy.md` (Mendel-Naor nonlinear spectral calculus and Sturm barycenters cited as standard) |
| [MM, Lemma 4.1], the two-test construction, and the Section 4.2 conclusion | complete in MM-3 |
| Standard facts | Bridson-Haefliger II.2.9-2.11 (flat quadrilateral) and I.5 / II.3 (ultralimits of CAT(0) spaces); closed convex subsets of Hadamard spaces are Hadamard; bilinear minimax (von Neumann/Sion); finite Ramsey; Zorn; Cover-Thomas entropy identities |
| Not used | [MM, Section 4.3] (ports case); [HC, Part II], including Theorem 12.1; [G] descent and compressor; [G, Theorem 4.3] (curvature) and [G, Lemma 2.3]; Zariski closedness, joint convexity and Lemma price:diagonal in P-1 |

## 8. Remarks (commentary, not premises)

- **No explicit threshold.** `N_q` depends on the uncomputed constant `c_2` of [MM, Lemma 4.1]. That is
  harmless for an eventual statement with `q < sigma`.
- **Context for the conditional form.** In the ports case, [MM, Section 4.3] obtains `sigma` from the descent
  constant of [G, Proposition 14.1], for which the author found no explicit lower bound. That is why this
  lemma is conditional and unscored.
- **Characteristic zero and Weak ETH (context only, not a premise).** The hypothesis of the Claim is
  stated for an arbitrary field, so it may be met in characteristic zero (`k = Q`). OpenAI, *The logarithmic
  exponent of integer multiplication on tapes* (November 24, 2026), Theorem "Expansion and 3-SAT"
  (label `thm:noports`, file `graphs.tex`), states: "If characteristic zero admits ports, then for some
  `delta > 0` a deterministic algorithm decides 3-SAT on `v` variables in `2^{O(v^{1-delta})}` bit operations
  times a polynomial in the input length. In particular, under variable-count Weak ETH, characteristic zero
  does not admit ports." Its proof uses the enumerable contraction theorem [HC, Theorem `thm:closed`], whose
  proof is not supplied here. So this submission does **not** claim the Weak ETH consequence. It records only
  that, if that cited theorem holds, the Claim of Section 1 (with `k = Q`) would give: under variable-count
  Weak ETH, `C(L_N) >= N (log N)^q` for every rational `q < 1/2` and all large `N`. That reading is stated as
  context for the reader, outside every claim.
- **Relation to the predecessor.** Submission `4ae7329a-870a-4df6-8342-b82d630832d9` proves the same
  conclusion under the narrower hypothesis that some *prime* field `F_p` has no ports. Every premise used in
  that proof is stated for an arbitrary field (Section 2), and Lemma A builds 0/1 networks valid over every
  field. This version therefore states the hypothesis for every characteristic, including zero. The Lemma B
  (step 1) identity is a signed sum with weights `+1` and `-1`, which is exact over `Q` as well as over `F_p`.
