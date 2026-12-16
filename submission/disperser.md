# Algebraic disperser argument for the payload

This file proves, in self-contained form, the binary case of the
Ben-Sasson–Kopparty affine disperser theorem (BK, *Affine Dispersers from
Subspace Polynomials*, author version 2010-03-12, Sections 3, 6 and 7),
specialized to prime field degree and to the exact symmetric-power family
used by proof.md. Dimensions of subspaces are always over F_2. We write k
for the field degree, r for the block count and t for the symmetric order.

**Theorem D.** Let K be the field of 2^k elements with k prime. Suppose
1 ≤ t < r and k·t ≥ r(r+1). Set w_i = r+2−i for i = 1,...,r. For any
nonzero F_2-linear functional π : K → F_2 define f : K^r → F_2 by

    f(a_1,...,a_r) = π( sum_{I ⊆ [r], |I| = t} prod_{i ∈ I} a_i^(2^(w_i) − 1) ).

Then f is nonconstant on every affine subspace of K^r of dimension strictly
greater than kr/t + kt + r(r+1).

## 1. Finite-field preliminaries

**Reduced representatives.** Every function K^r → K has a unique polynomial
representative in which each variable has degree < q := 2^k, obtained by
reducing modulo the ideals X_i^q − X_i (repeatedly replacing X_i^q by X_i).
Uniqueness follows by induction on r from the univariate root bound: a
nonzero univariate polynomial of degree < q cannot vanish at all q points of
K. Consequently, a reduced polynomial with a positive-degree monomial having
a nonzero coefficient is a nonconstant function (otherwise subtracting its
constant value would give a nonzero reduced polynomial vanishing everywhere).

**Binary weight.** For an exponent b in the reduced range 0,...,q−1 let
wt(b) be the number of 1s in its binary expansion; wt is the F_2-degree of
the monomial X^b in the sense of BK. When monomials X^(2^a) and X^(2^b) are
multiplied, the exponent is 2^a + 2^b; if a ≢ b (mod k) this is already
reduced with wt 2, and if a ≡ b the carry 2^a + 2^a = 2^(a+1) — with cyclic
wrap X^(2^k) = X — strictly reduces the number of power-of-two summands.
Iterating, a product of h such factors reduces to a monomial of weight at
most h, and weight exactly h forces the h chosen residues modulo k to be
distinct. In particular weight is subadditive under multiplication and under
reduction, and a Frobenius power merely cyclically shifts residues.

**Linearized polynomials.** A linearized polynomial is Σ_{j=0}^{k−1} a_j
X^(2^j), a_j ∈ K. By Frobenius these are F_2-linear maps K → K. The
coefficient space and the space of F_2-linear maps both have dimension k^2,
and the coefficient-to-function map is injective by the root bound (degree
≤ 2^(k−1) < q), hence bijective: linearized polynomials are exactly the
F_2-linear maps K → K. Adding a constant term gives exactly the affine
F_2-maps; these affine linearized polynomials are precisely the polynomials
of binary weight ≤ 1 in every monomial.

**Trace form of functionals.** Tr(z) = Σ_{h=0}^{k−1} z^(2^h) maps K → F_2:
Tr(z)^2 = Tr(z), so its values are fixed by Frobenius. It is not identically
zero, since its polynomial is nonzero of degree 2^(k−1) < q. The map
μ ↦ (z ↦ Tr(μ·z)) is F_2-linear and injective (if μ ≠ 0 then z ↦ μz is a
bijection, so Tr(μz) is not identically zero) between the k-dimensional
spaces K and its dual, hence bijective. So every nonzero linear π : K → F_2
is π(z) = Tr(μz) for a unique μ ≠ 0.

## 2. Subspace polynomials and their zero patterns

**Kernel and image polynomials.** For a linear subspace V ⊆ K of dimension
d let P_V(X) = prod_{v ∈ V} (X − v). This is a monic linearized polynomial
of degree 2^d: induction on d, with P_{0}(X) = X and, for b ∉ U,

    P_{U+⟨b⟩}(X) = prod_{u ∈ U} (X−u)(X−u−b) = P_U(X)·P_U(X+b)
                 = P_U(X)^2 + P_U(b)·P_U(X),

using linearity of P_U for the last equality. Its kernel on K is exactly V
(it has 2^d distinct roots there and degree 2^d), so as a linear map on K it
has rank k−d: its image V' := P_V(K) has dimension k−d. Let Q := P_{V'}, a
monic linearized polynomial of degree 2^(k−d). The composition Q(P_V(X)) is
monic of degree q and vanishes on K, so equals X^q − X. In the other
direction, the polynomial g(Y) := P_V(Q(Y)) − (Y^q − Y) satisfies
g(P_V(X)) = P_V(X^q−X) − (P_V(X)^q − P_V(X)) = 0 because P_V(X^q) =
P_V(X)^q (coefficients lie in K = F_q) and P_V is additive; since P_V is
nonconstant, deg g∘P_V = deg g · deg P_V forces g ≡ 0. Hence Q(K) ⊆ ker P_V
= V, and since Q's kernel on K contains V' of dimension k−d while Q has only
2^(k−d) roots, the kernel is exactly V' and the image Q(K) = V exactly. We
call Q the image-subspace polynomial of V: a monic linearized polynomial of
degree 2^(k−d) with Q(K) = V and Q(P_V(X)) = P_V(Q(X)) = X^q − X. Write
Q = Σ a_j X^(2^j) with coefficient indices taken cyclically modulo k.

**Zero runs.** There is no cyclic run of d consecutive zero coefficients
a_j. Otherwise a suitable Frobenius power Q'(X) := Q(X)^(2^h) mod (X^q−X),
which merely rotates coefficient indices (the coefficient of X^(2^v) in
Q(X)^(2^h) is a_{v−h}^(2^h)), would place that run at the final positions
k−d,...,k−1; then Q' is nonzero of degree ≤ 2^(k−d−1) but vanishes at all
2^(k−d) roots of Q, contradicting the root bound. Since the positions
k−d+1,...,k−1 are a zero run of length d−1 (deg Q = 2^(k−d)), both a_0 ≠ 0
and a_(k−d) ≠ 0 (monicity).

**Prime-degree exclusion.** Assume k is prime and d > 1. Then the final run
is the ONLY cyclic zero run of length d−1: every other cyclic zero run has
length at most d−2. Indeed, suppose positions j+1,...,j+d−1 (cyclically)
were all zero, with a_j ≠ 0, and the run not final. Shifting by a Frobenius
power 2^h with h := k−(j+d) mod n positions the run at k−d+1,...,k−1; since
the run is not final, h ≢ 0 (mod k), i.e. 0 < h < k. The shifted polynomial
Q' = Q(X)^(2^h) mod (X^q−X) has degree ≤ 2^(k−d) and vanishes at all
2^(k−d) roots of Q. By the root bound its degree is exactly 2^(k−d); if c
is its leading coefficient then Q' − cQ has degree < 2^(k−d) and the same
roots, so Q' = cQ as polynomials. Evaluating on K: Q(z)^(2^h) = c·Q(z) for
all z ∈ K, and since Q(K) = V, every w ∈ V satisfies w^(2^h) = c·w. Fix
nonzero z_0 ∈ V; then z_0^(2^h−1) = c, and for every z ∈ V the ratio z/z_0
satisfies (z/z_0)^(2^h) = cz/(cz_0) = z/z_0 — it is fixed by Frobenius^h.
The Frobenius automorphism of K has order k; since k is prime and
0 < h < k, the power h is coprime to k, so Frobenius^h generates the same
cyclic group: choosing a positive integer a with h·a ≡ 1 (mod k), Frobenius
itself also fixes z/z_0. The fixed field of Frobenius on K is F_2, so
z/z_0 ∈ F_2 for all z ∈ V, forcing dim V ≤ 1 — contradiction.

## 3. A nonzero coefficient for independent subspaces

Let V_1,...,V_t be linear subspaces of K of dimensions d_i > 1. Let
integers e_i satisfy 1 ≤ e_i < d_i − 1; write h_i := e_i + 1 and
δ_i := d_i − h_i > 0. Let Q_i be the image-subspace polynomial of V_i and
μ ≠ 0. Assume

    Σ_i δ_i > k − max_i d_i + 1.                                           (H)

**Claim I.** The reduced polynomial

    R(X_1,...,X_t) = Tr( μ · prod_i Q_i(X_i)^(2^(h_i) − 1) ) mod ⟨X_i^q − X_i⟩

has a nonzero coefficient at some monomial prod_i X_i^(b_i) with
wt(b_i) = h_i. In particular R is nonconstant as a function.

Note h_i < d_i ≤ k. Write Q_i = Σ_j a_{i,j} X^(2^j) and define the k×k
matrix T_i[u,v] := a_{i, (v−u) mod k}^(2^u) — by the rotation rule, the
coefficient of X^(2^v) in Q_i(X)^(2^u). With A_i := {0,...,e_i}, expand the
exponent 2^(h_i)−1 = Σ_{j=0}^{e_i} 2^j and the trace Tr(z) = Σ_{ρ=0}^{k−1}
z^(2^ρ): the coefficient c_M of M = prod_i X_i^(b_i), where
b_i = Σ_{v ∈ B_i} 2^v for a column set B_i of size h_i, is

    c_M = Σ_{ρ=0}^{k−1} μ^(2^ρ) · prod_i perm( T_i[A_i, B_i − ρ] )^(2^ρ),   (1)

where B_i − ρ shifts each element modulo k. Indeed, in the ρ-th trace
summand the coefficient of X_i^(b_i) in prod_{j∈A_i} Q_i(X_i)^(2^(j+ρ)) is
a sum over choices of one monomial X^(2^v) per factor; because wt(b_i) = h_i
equals the number of factors, the weight calculus of Section 1 forces a
bijection between the digits of b_i and the factors — no carries, distinct
columns — and the coefficient contributed by the bijection h : B_i → A_i is
prod_{v ∈ B_i} a_{i, v−h(v)−ρ}^(2^(h(v)+ρ)) = prod_{v} T_i[h(v)+ρ, v]^(2^ρ);
summing over bijections gives the permanent of the minor with rows A_i+ρ
and columns B_i, raised to 2^ρ, which equals perm(T_i[A_i, B_i−ρ])^(2^ρ).

We now construct sets B_i making the ρ = 0 summand nonzero and killing every
other summand through an all-zero column in one factor. Reorder the sources
so d_1 = max d_i. Let J be the first index with Σ_{i≤J} δ_i ≥ k − d_1 + 1
(it exists by (H)). For i ≤ J put ℓ_i := Σ_{j<i} δ_j; for i > J put ℓ_i := 0.
For i ≤ J minimality of J gives ℓ_i ≤ k − d_1 ≤ k − d_i, and the crossing
sum satisfies Σ_{i≤J} δ_i ≤ k − d_1 + δ_J ≤ k − d_1 + (d_1 − 2) = k − 2, so
no index arithmetic below wraps modulo k.

Per source write d = d_i, e = e_i, ℓ = ℓ_i, a_j = a_{i,j}.

* If a_ℓ ≠ 0 (this includes every i > J, since a_0 ≠ 0), take the ordered
  column set B = (ℓ, k−d+1, ..., k−d+e).
* If a_ℓ = 0 (so ℓ > 0 and, since a_(k−d) ≠ 0, also ℓ < k−d): let l be the
  largest index < ℓ with a_l ≠ 0 and j the smallest index > ℓ with a_j ≠ 0,
  so j ≤ k−d. The zero gap l+1,...,j−1 is a cyclic zero run disjoint from
  the final run, so by prime-degree exclusion its length z := j−l−1 ≤ d−2.
  With v := min(z, e), take B = (j, l+1, ..., l+v, k−d+v+1, ..., k−d+e);
  the final interval is empty when v = e.

These columns are distinct: in the second case j ≤ k−d, and l+v < j ≤ k−d,
while the final interval starts at k−d+v+1 > k−d.

**Triangularity (the ρ = 0 summand).** The (u, b) entry of T_i[A_i, B_i] is
a_(b−u)^(2^u), rows u = 0..e in order. In the first case, columns are
(ℓ, k−d+1, ..., k−d+e): the diagonal entries are a_ℓ ≠ 0 followed by copies
of a_(k−d) ≠ 0 (at entry u in column k−d+u the index is k−d), and entries
above the diagonal have indices in {k−d+1,...,k−1} — the final zero run.
In the second case the leading (v+1)×(v+1) block has diagonal a_j, a_l, ...,
a_l ≠ 0 and entries above the diagonal in the zero gap l+1,...,j−1; the
remaining diagonal entries are a_(k−d) ≠ 0 with entries above in the final
zero run. In both cases the minor is lower triangular with nonzero diagonal,
so perm(T_i[A_i, B_i]) ≠ 0 for every i, and the ρ = 0 summand of (1) is
μ · prod_i perm(...) ≠ 0.

**Killing the other summands.** For any column b ∈ B_i, the matrix
T_i[A_i, {b} − ρ] has entries a_(b−ρ−u) for u = 0..e_i; whenever

    ρ ∈ [b+1, b+δ_i]   (mod k),                                            (2)

all these indices lie in the final zero run [k−d_i+1, k−1] modulo k: with
ρ ∈ [b+1, b+δ_i] the window [b−ρ−e_i, b−ρ] of length e_i+1 lies in
[−(δ_i+e_i), −1] = [−(d_i−1), −1], which modulo k is contained in
[k−d_i+1, k−1] since δ_i + e_i = d_i − 1. Then the minor
T_i[A_i, B_i − ρ] contains an all-zero column, and its permanent vanishes.

The intervals (2) cover every ρ ∈ {1,...,k−1}:

* Source 1 has ℓ_1 = 0 and a_0 ≠ 0, so B_1 = {0} ∪ [k−d_1+1, k−d_1+e_1].
  Column 0 covers [1, δ_1]; the columns b ∈ [k−d_1+1, k−d_1+e_1] cover
  [b+1, b+δ_1] whose union over b is [k−d_1+2, k−d_1+e_1+δ_1] =
  [k−d_1+2, k−1], since e_1 + δ_1 = d_1 − 1.
* For each 1 < i ≤ J the source covers [ℓ_i + 1, ℓ_i + δ_i] =
  [ℓ_i+1, ℓ_{i+1}]: if a_(ℓ_i) ≠ 0, the column ℓ_i ∈ B_i alone suffices by
  (2). If a_(ℓ_i) = 0 and z < e, then B_i ⊇ [l+1, j] ∋ ℓ_i. If z ≥ e, the
  columns l+1,...,l+e cover the contiguous union [l+2, l+e+δ_i] =
  [l+2, l+d−1], which contains j because j = l+z+1 ≤ l+d−1 (since
  z ≤ d−2); adding column j extends coverage to j+δ_i; since l < ℓ_i < j
  the union [l+2, j+δ_i] ⊇ [ℓ_i+1, ℓ_i+δ_i].

Chaining, the first J sources cover [1, Σ_{i≤J} δ_i] ⊇ [1, k−d_1+1], which
meets the tail interval [k−d_1+2, k−1] of source 1. Sources with i > J only
add columns. Hence for every ρ ∈ {1,...,k−1} at least one minor in (1) has
an all-zero column and zero permanent, every nonzero-ρ summand of (1)
vanishes, and c_M equals the nonzero ρ = 0 summand. This proves Claim I. ∎

## 4. Decomposing an arbitrary affine subspace into blocks

Let A ⊆ K^r be an affine subspace with direction space V (linear) and base
point γ ∈ A. Order the rk coordinates block by block (block 1 first) and
put a basis of V in reduced row echelon form. Group the basis vectors by
the block in which each pivot lies. A vector pivoted in block i has the form
(0,...,0, u_i, u_{i+1},...,u_r); let Y_i ⊆ K be the span of the block-i
parts u_i over vectors pivoted in block i. Those parts stay in echelon form
inside block i (distinct pivot coordinates, zeros before), so they are
linearly independent; hence the coefficient tuple of any x ∈ V is recoverable
from the vector y_i := Σ c_ρ u_i(ρ) ∈ Y_i, and the maps

    σ_ij : Y_j → K,   σ_ij( Σ_{ρ pivoted in j} c_ρ u_j(ρ) )
         := Σ_{ρ pivoted in j} c_ρ u_i(ρ)      (i > j)

are well-defined and F_2-linear. Every x ∈ V satisfies x_i = y_i +
Σ_{j<i} σ_ij(y_j), so

    A = { ( γ_i + y_i + Σ_{j<i} σ_ij(y_j) )_{i=1..r} : y_i ∈ Y_i },
    dim A = Σ_i dim Y_i.                                                    (3)

This is ordinary linear algebra (Gaussian elimination), not a circuit direct
sum.

Now let A be any affine subspace of K^r with dim A = D > kr/t + kt + r(r+1).
For each i let V_i := Y_i, d_i := dim V_i, and let Q_i be the
image-subspace polynomial of V_i if d_i ≥ 1, and Q_i := 0 if V_i = {0}
(then Q_i(K) = {0} = V_i as well, though Q_i is not monic; this degenerate
case contributes only constants to the analysis below and the selected
blocks will have d_i ≥ 2 anyway). Each composition σ_ij ∘ Q_j is an
F_2-linear map K → K, hence a linearized polynomial Q_ij by Section 1. Set

    R_i(X_1,...,X_r) := γ_i + Q_i(X_i) + Σ_{j<i} Q_ij(X_j).

Then the polynomial map R : K^r → K^r has image exactly A. Define the
reduced polynomial

    h(X) := f(R(X)) mod ⟨X_i^q − X_i⟩_{i∈[r]}
          = Σ_{|I| = t} Tr( μ · prod_{i ∈ I} R_i(X)^(2^(w_i) − 1) ) mod ⟨...⟩,  (4)

using π(z) = Tr(μz) from Section 1. By the reduced-representative fact,
h(K^r) = f(A); to prove f nonconstant on A we exhibit a positive-degree
monomial of h with nonzero coefficient.

## 5. Selecting t high-dimension blocks

Let S := {i : d_i > r+1}. Since each d_i ≤ k and D > kt + r(r+1), we have
|S| ≥ t (otherwise D ≤ (t−1)k + r(r+1) ≤ kt + r(r+1) < D). Also
Σ_{i ∈ S} d_i ≥ D − r(r+1) > kr/t + kt, because indices outside S
contribute at most r+1 each. Choose I0 ⊆ S of size t with the largest d_i
(any ties broken arbitrarily); averaging over |S| ≤ r gives

    Σ_{i ∈ I0} (d_i − (r+1)) ≥ (t/r)·Σ_{i ∈ S} d_i − t(r+1)
    > (t/r)(kr/t + kt) − t(r+1) = k + kt²/r − t(r+1) ≥ k,                  (5)

using the hypothesis kt ≥ r(r+1). For i ∈ I0: e_i := r+1−i satisfies
1 ≤ e_i and w_i = e_i+1 = r+2−i ≤ r+1 < d_i, hence e_i ≤ d_i − 2, i.e.
1 ≤ e_i < d_i−1, and d_i ≥ r+2 ≥ 2 > 1. Since k is prime the only proper
subfield of K is F_2, of dimension 1 < d_i, so no V_i with i ∈ I0 lies in
an affine shift of a proper subfield — precisely the regime of Section 2's
prime-degree exclusion. Finally Σ_{i ∈ I0} δ_i with δ_i = d_i − w_i
satisfies Σ(d_i − w_i) ≥ Σ(d_i − (r+1)) > k > k − max_{i∈I0} d_i + 1, since
max d_i ≥ 2. Thus hypothesis (H) of Claim I holds for the family
{V_i : i ∈ I0} with exponents e_i, supplying a monomial

    M = prod_{i ∈ I0} X_i^(b_i),   wt(b_i) = w_i,                          (6)

with nonzero coefficient in the reduced polynomial

    g'(X) := Tr( μ · prod_{i ∈ I0} Q_i(X_i)^(2^(w_i) − 1) ) mod ⟨X_i^q − X_i⟩.

## 6. Triangular mixing does not alter that coefficient

Let g(X) := Tr( μ · prod_{i ∈ I0} R_i(X)^(2^(w_i) − 1) ) mod ⟨X_i^q − X_i⟩
— the I0-summand of (4). We claim the coefficient of M in g equals that in
g', hence is nonzero. Expand each exponent 2^(w_i)−1 as its w_i Frobenius
factors and expand the trace; it suffices to compare, for each trace shift,
the coefficient of M in prod_{i ∈ I0} R_i(X)^(2^{l+w}) against
prod_{i ∈ I0} Q_i(X_i)^(2^{l+w}) — we may absorb the extra shift into the
factor labels, so consider prod_i prod_{l=0}^{e_i} R_i(X)^(2^l) versus
prod_i prod_l Q_i(X_i)^(2^l). Each factor R_i^(2^l) is a sum of monomials of
binary weight ≤ 1 in each variable (affine linearized) — concretely, monomials
drawn from Q_i(X_i)^(2^l) (variable X_i), from Q_ij(X_j)^(2^l) (variable X_j,
j < i), and constants. Enumerate I0 = {i_1 < ... < i_t}. In any selection of
monomials producing M after reduction, consider block i_t first: only the
w_{i_t} factors of R_{i_t} mention X_{i_t} at all (factors of smaller-index
blocks never mention it); each contributes weight at most 1 in X_{i_t} by
subadditivity; and wt w_{i_t} is required. So every one of those factors
must select an X_{i_t}-term — which lies in the Q_{i_t}(X_{i_t}) part — and
no carries can occur among those selections, since carries strictly reduce
weight. Having frozen those selections, repeat the argument for i_{t−1}:
factors of blocks smaller than i_{t−1} never mention X_{i_{t−1}}, and the
already-frozen larger-block selections contribute only their diagonal
variable. Descending induction forces the diagonal Q_i(X_i) selection in
every factor of every selected block. The surviving selections and their
coefficients are identical in both products, so the coefficients of M in g
and g' agree. The mixing terms Q_ij and the constants γ_i — which encode the
affine dependencies among the blocks of A — do not change the coefficient.
∎

## 7. No other symmetric summand cancels it

Finally consider any J ⊆ [r] with |J| = t, J ≠ I0, and its summand in (4).
Expanding trace and exponents, the J-summand's factors are copies of
R_j^(2^l) for j ∈ J, exactly w_j = r+2−j factors per trace shift per block
j, each mentioning only variables X_1..X_j or constants. Suppose some
selection of monomials produced M after reduction, and let n_ji ≥ 0 count,
over the w_j factors of block j, how often the chosen monomial mentions
variable X_i (i ∈ I0). Then

    Σ_{i ∈ I0} n_ji ≤ w_j  for each j ∈ J   (supply),
    Σ_{j ∈ J} n_ji ≥ w_i  for each i ∈ I0   (demand, by weight subadditivity),
    n_ji > 0 ⟹ i ≤ j                        (R_j mentions only X_1..X_j).

Since w_i = r+2−i strictly decreases in i, i ≤ j implies w_i ≥ w_j, with
strict inequality when i < j. Now

    t = Σ_{i ∈ I0} w_i / w_i ≤ Σ_{i,j} n_ji / w_i ≤ Σ_{i,j} n_ji / w_j
      = Σ_{j ∈ J} (Σ_i n_ji) / w_j ≤ Σ_{j ∈ J} w_j / w_j = t,

where the second inequality compares termwise on the support of n (using
w_i ≥ w_j). Both ends equal t, so the middle inequality is an equality; but
if any used pair (j,i) had i < j then w_i > w_j would make that term
strictly smaller in the middle sum, a contradiction. Hence every used pair
has i = j. The demand for each i ∈ I0 is positive, so some j has n_ji > 0,
forcing j = i ∈ J: thus I0 ⊆ J, and |I0| = |J| gives I0 = J. Therefore no
summand other than I0 contributes to the coefficient of M in h. ∎

Combining Sections 5–7: the coefficient of M in h is nonzero, M has positive
degree, so h is a nonconstant function on K^r. Since h(K^r) = f(A), the
function f is nonconstant on A. This proves Theorem D. ∎

## 8. Application in proof.md

In proof.md, k is the prime supplied by the evaluator's length rule,
K = F_2[Z]/(Q) for an accepted prefix Q, and π is the constant-coordinate
functional (π(1) = 1, so π is nonzero). The evaluator's guards supply
r > t ≥ 1 and k·t ≥ r(r+1). The zero-padded payload embedding
F_2^m → F_2^{rk} = K^r is injective and linear, so every affine subspace of
the payload space of dimension d_N := floor(kr/t) + kt + r(r+1) + 1 maps to
an affine subspace of K^r of dimension d_N > kr/t + kt + r(r+1), to which
Theorem D applies. Hence the restricted payload function is nonconstant on
every affine subspace of dimension d_N of its m-bit cube — an affine
disperser for dimension d_N in the sense of elimination.md. No field-encoding
loss beyond the counted prefix k is suppressed.

**Source scope.** The argument above is the p = 2 case of BK, author
preprint 2010-03-12: Sections 3.1–3.4 (polynomial preliminaries, subspace
polynomials, the permanent coefficient formula Lemmas 3.13/Claim 3.12 and
its use Remark 3.14), Section 6 (Theorem 6.1 with Claims 6.2/6.3 and
Proposition 6.4), and Section 7 (Lemma 7.1, Lemma 7.2, Theorem 7.3 and
Claim 7.4). We specialized the zero-pattern argument to prime k (replacing
BK's general subfield hypothesis, which is vacuous there), proved Lemma 7.1
by echelon form, and replaced BK's power-sum induction in Claim 7.4 by the
equivalent weighted-capacity argument of Section 7. All steps are proved
above; only elementary finite-field algebra, root counting and linear
algebra are used. SHA-256 of the retrieved PDF is recorded in proof.md.
