# A ports dichotomy for B2 circuit lower bounds (unscored supporting lemma)

**Scope.** This submission contains only unscored string claims. It declares no `bound.json`, no scored
coefficient/exponent pair, no endpoint, and no new eligible scored family. The single claim is an unconditional
*disjunction* of two circuit lower bounds. It is not offered as a main CircuitBreaker theorem. Its purpose is to record exactly how far the
November 24, 2026 OpenAI preprints go toward an explicit logarithmic exponent, and why the existential
constant in [MM, Theorem 2.2] currently prevents any explicit positive `log_exponent` claim.

Sources are the OpenAI Math Release preprints [MM], [G], [HC] (full titles in `sources.md`), all at the
immutable revision `3344da59991ed94f9ba711217b29c1d760badfa6` of `github.com/openai/math`. Every external
statement used is quoted verbatim in `sources.md` (items E1-E8); the reviewer does not need to retrieve links.

## 1. Definitions

**Circuits.** `C(f)` is the minimum number of gates of a Li-Yang full-B2 circuit for `f : {0,1}^n -> {0,1}`
(one output, fan-in-two gates with any of the 16 binary truth tables, unrestricted fan-out, inputs and
constants free). All logarithms are base 2.

**Padded distinctness `L`.** For `w >= 1` let `n_w = 2w * 2^w`. `D_w : {0,1}^{n_w} -> {0,1}` reads its input as
`2^w` consecutive words of `2w` bits each and outputs 1 iff the words are pairwise distinct. For an input of
length `N`: if `N < 4` output 0; otherwise let `w = w(N)` be the largest integer `w >= 1` with `n_w <= N`, output
`D_w` of the first `n_w` bits and ignore the other `N - n_w` bits. `L_N` denotes this slice. (This is the same
family used in earlier accepted entries; `L` is in P by pairwise comparison, so it is in NP with the empty
witness, but eligibility is not needed for an unscored lemma.)

**Signed path parity `u`.** Fix once and for all a self-delimiting program encoding as in [HC, Section 12.1] (one admitting
deterministic universal simulation with polynomial overhead); [HC, Theorem 12.1] holds for each such choice.
Let `U*_n : {0,1}^n -> Z` be the clocked universal GapP function of [HC, Section 12.1] (E6) for this encoding: the input begins with a self-delimiting program code; every branch is run for
`n^100` simulated steps with private random bits; a valid halt contributes +1, -1 or 0; `U*_n(x)` is the sum.
Define the Boolean function `u_n(x) = U*_n(x) mod 2`. Since `-1 = 1 mod 2`, `u_n(x)` is the parity of the
number of branches that halt validly with output +-1; `u` is a uniform language in `parity-P` (not claimed
to be in NP).

**Networks and ports.** Bit tensor networks, trivalency and volume are as in [MM, Section 2.1] (E1) and
[HC, Section 12.2] (E6): volume counts the vertices and all wires, one wire per unpaired exterior index.
`vol_k(T)` is the minimum trivalent volume of a network over the field `k` representing `T`.
"Has ports" is [G, Definition 11.1] (E5); this property depends only on the characteristic (E5, last
paragraph; also [HC, Section 2.2], E5b: "The condition for X_chi is precisely port admission by chi").

## 2. Lemma A (circuit to network, any field)

*Let `k` be any field and `f : {0,1}^m -> {0,1}` nonconstant. Then `f` (viewed as a 0/1 tensor over `k`) has
a trivalent network over `k` of volume at most `5 C(f) + 3m + 5`.*

*Proof.* Take a minimum circuit with `C(f)` gates. Constants can be eliminated without adding gates by
substituting them into gate truth tables (a gate with one constant pin becomes a gate of the same function of
its other pin, read on both pins; a gate that becomes constant is itself removed and substituted further),
and then every gate whose output is used by no gate and is not the output node is deleted, repeatedly. The
result is a circuit for `f` with `s <= C(f)` gates, no constant nodes and no unused gates; since `f` is
nonconstant its output node is a gate or an input. It suffices to prove the bound with this `s`. Signals are the `m` inputs and the `s` gate outputs. A *consumer* is a gate
pin occurrence (two per gate, counted separately even if both pins read one signal) or the output
designation; there are exactly `2s + 1` consumers. Let signal `z` have `d_z` consumers; only inputs can have
`d_z = 0`.

Build the network: (i) for each gate `g` with pins `a, b` and output `c`, one ternary vertex with table
`[c = g(a,b)]`; (ii) for each signal with `d_z >= 2`, a binary tree of `d_z - 1` ternary equality vertices
delivering one copy to each consumer (`d_z = 1`: a direct wire); (iii) the output consumer is a unary vertex
with table `[c = 1]`; (iv) each input with `d_z = 0` gets a unary all-one vertex so that its exterior index is
present. Each input's original index is its exterior bit. Vertex count:
`v = s + sum_{d_z>=2}(d_z - 1) + 1 + Z`, where `Z <= m` is the number of unused inputs. Since
`sum_z (d_z - 1) = (2s+1) - (m+s)`, we get `sum_{d_z>=2}(d_z-1) = s + 1 - m + Z`, so
`v = 2s + 2 - m + 2Z <= 2s + m + 2`. Every vertex has arity at most 3, so with `i` internal wires and `m`
exterior wires, `2i + m <= 3v`, and the volume is `v + i + m <= (5v + m)/2 <= 5s + 3m + 5`.

Correctness: fix the exterior bits `x`. The equality vertices force all copies of a signal to agree and the
gate vertices force each gate output to equal its gate applied to its inputs, so by induction in topological
order at most one internal assignment has a nonzero product, namely the true evaluation, whose product is
`[f(x) = 1]` (all used entries are 1 except the output pin). Unused inputs contribute the factor 1. Hence the
contraction equals `f(x)` in `k` for every `x`. (This is the construction sketched in [MM, proof of
Proposition 2.3], E2.) QED

## 3. Lemma B (no ports gives exponent 1/2 for distinctness)

*If a field `k` has no ports, then for every fixed `0 < sigma < 1/2` there is `w_0` with
`vol_k(D_w) > n_w w^sigma` for all `w >= w_0`.*

*Proof.* This is the case "Fields without ports" of [MM, Theorem 2.2], proved in [MM, Section 4.2] (E3), with
`t = 1`: Lemma 4.1 and the two-test construction of Section 4.1 give `2V + O(Nh) >= c N h sqrt(h)` with
`h = w - 1`, `N = 2^h`, and the paper concludes "this proves (2.2) for any fixed `0 < sigma < 1/2` and all
sufficiently large `w`". Section 4.2 is stated for an arbitrary field without ports ([MM, Section 3]: "Fix a
field"), not only finite ones. QED

## 4. Lemma C (ports in characteristic 2 give a polynomial bound for `u`)

*If `F_2` has ports, there is `delta > 0` with `C(u_n) >= n^{1+delta}` for all sufficiently large `n`.*

*Proof.* If `F_2` has ports, characteristic 2 admits ports (E5, E5b), so [HC, Section 12] applies with
`chi = 2` (its opening hypothesis, E6). [HC, Theorem 12.1] with `F = F_2` and `k = 1` gives `delta_0 > 0` such
that every trivalent bit network over `F_2` realizing `U*_n` has volume `> n^{1+delta_0}` for all large `n`.
Over `F_2` the tensor `U*_n` (integer coefficients mapped to the field, [HC, Section 12.1]) is exactly the
0/1 table of `u_n`. `u_n` is nonconstant for large `n` (programs that halt at once with +1, resp. 0, exist), so
Lemma A gives `5 C(u_n) + 3n + 5 >= vol_{F_2}(U*_n) > n^{1+delta_0}`. Take `delta = delta_0/2`: for large `n`,
`(n^{1+delta_0} - 3n - 5)/5 >= n^{1+delta}`. QED

## 5. From `D_w` to every length

**Lemma D.** *If `vol_k(D_w) > n_w w^sigma` for all `w >= w_0` (some field `k`, fixed `sigma > 0`), then for
every rational `0 < q < sigma`, `C(L_N) >= N (log N)^q` for all sufficiently large integers `N`.*

*Proof.* Fix large `N`, `w = w(N)`. Fixing the ignored `N - n_w` inputs of a circuit for `L_N` to 0 and
substituting constants yields a circuit for `D_w` with no more gates, so `C(L_N) >= C(D_w)`. `D_w` is
nonconstant, so Lemma A gives `C(D_w) >= (n_w w^sigma - 3 n_w - 5)/5`. Maximality of `w` gives
`N < n_{w+1} = n_w * 2(w+1)/w <= 4 n_w`, so `n_w > N/4`; also `N < n_{w+1} <= 2^{2w+2}`, so
`w > (log N)/2 - 1`, hence `w >= (log N)/3` for large `N`. Therefore
`C(L_N) >= (N/20)((log N/3)^sigma - 3) - 1`, and since `sigma > q`, the ratio
`((1/20)(log N/3)^sigma - 3/20 - 1/N) / (log N)^q` tends to infinity, so it exceeds 1 for all large `N`. QED

## 6. Claim 1 (unconditional dichotomy)

*At least one of the following holds: (A) for every rational `0 < q < 1/2`, `C(L_N) >= N (log N)^q` for all
sufficiently large integers `N`; (B) there is `delta > 0` with `C(u_n) >= n^{1+delta}` for all sufficiently
large `n`.*

*Proof.* Either `F_2` has ports or it does not. If it has no ports, Lemma B with `k = F_2` and any
`sigma in (q, 1/2)` followed by Lemma D gives (A). If it has ports, Lemma C gives (B). QED

## 7. What this does and does not give

- The claim yields no scored expression: (A) is not proved unconditionally, and (B) concerns a
  `parity-P` function that is not known to be in NP.
- Unconditionally, the existing entries' reading of [MM, Theorem 2.2] gives `C(L_N) >= c N (log N)^sigma`
  with existential `c, sigma > 0`. In the ports case [MM, Section 4.3] (first paragraph quoted in E4) obtains `sigma` from
  existential constants of [HC, Theorem 12.1] and [G, Proposition 14.1]; we found no explicit lower bound on
  `sigma` in these sources (this remark is commentary, not a premise). Hence no explicit positive `log_exponent` is claimed here.
- The dichotomy shows that the only obstruction to an explicit exponent arbitrarily close to 1/2 for `L` is the
  case that `F_2` has ports, and in that case the B2 complexity of `u_n` is already polynomially superlinear.
