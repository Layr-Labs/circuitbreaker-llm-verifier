# A uniform certificate-prefix family: coefficient 4, exponent 1

## Claim and provenance

For the single total Boolean language defined below, with **N denoting the
entire input length**, we prove

    C_B2(F_N) >= 4N − 128·N^(4/5)   for every integer N >= 4096,

in the pinned full-B2 model of Li–Yang (TR21-023). In particular the ratio
C_B2(F_N)/N has liminf at least 4 over all integer lengths. The joint pair is
(4,1). This applies existing mathematics; it does not claim discovery of a new
circuit lower bound. The gate argument is the parameter method of Mishra–
Santhanam, ECCC TR26-260 **revision 1, 2026-11-03** (Theorem 4.1, Sections
2–4), which improves that paper's original (7/2)n − 7d bound to 4n − 10d with
a simpler analysis; the algebraic construction is Ben-Sasson–Kopparty (BK),
*Affine Dispersers from Subspace Polynomials*, author version 2010-03-12,
Sections 3, 6 and 7. All necessary arguments are supplied in our notation in
`elimination.md` (Theorem E: coefficient 4) and `disperser.md` (Theorem D).

Our input-prefix wrapper removes the deterministic irreducible-polynomial
construction prerequisite of the repository's BK/Shoup seed: the field
polynomial is read from the input and only tested, never constructed. The
wrapper explicitly pays for all prefix bits. The **whole** function is not an
affine disperser: only a fixed-prefix restriction is asserted to be one. No
conjecture, restricted circuit basis, direct-sum assumption or exponent gain
is used. We assert no exponent above 1, no endpoint, and no optimality over
all families.

## 1. One evaluator on every bit string

The first bit of each field block is its constant coefficient. On input x of
length N:

1. If N = 0, output 0.
2. Let B be the smallest positive integer with B^5 > 32·N^3 (integer binary
   search). Let k be the smallest prime at least B, found by deterministic
   trial division.
3. If k >= N, output 0. Otherwise put m = N−k, r = ceil(m/k),
   t = ceil(sqrt(r)). If t >= r or k·t < r·(r+1), output 0.
4. Read the first k bits b_0,...,b_(k−1) as Q(Z) = Z^k + Σ_{j<k} b_j Z^j in
   F_2[Z]. Check Z^(2^k) ≡ Z (mod Q) and gcd(Q, Z^2+Z) = 1. If either fails,
   output 0.
5. Use K = F_2[Z]/(Q). Append rk−m zero bits to the remaining m payload bits
   and interpret the r consecutive blocks of k bits as a_1,...,a_r in K. This
   zero padding is an injective F_2-linear map of the payload into K^r.
6. For i = 1,...,r set w_i = r+2−i and y_i = a_i^(2^(w_i)−1). Output the
   constant coefficient (coefficient of Z^0) of the elementary symmetric
   polynomial of order t in y_1,...,y_r, in its representative of degree < k.

For explicit evaluation, initialize E_0 = 1 and E_1 = ... = E_t = 0; for each
i, update E_j ← E_j + y_i·E_(j−1) in decreasing order j = min(i,t),...,1.
Splitting subsets by whether they contain i proves this division-free
recurrence correct. Binary powering takes O(w_i) field multiplications per
y_i. `family.py` is this evaluator in executable form; `audit.py` cross-checks
it against direct enumeration on small accepted inputs.

This specifies every choice at every input length. Q is part of x, not advice
or the output of an unspecified construction algorithm.

## 2. Exact prefix test and existence of irreducible prefixes

Z^(2^k) − Z over F_2 has derivative 1 (characteristic two kills the leading
term's derivative), so it is squarefree with exactly 2^k distinct roots in an
algebraic closure. Those roots are closed under addition (Frobenius),
multiplication and nonzero inversion, hence form the field F_(2^k).
Frobenius z ↦ z^2 permutes them. A monic irreducible g of degree j over F_2
divides Z^(2^k)−Z iff its roots lie in F_(2^k) iff F_(2^j) ⊆ F_(2^k) iff
j divides k. Hence Z^(2^k)−Z is the product of all monic irreducibles whose
degrees divide k.

Since k is prime, those degrees are 1 and k. Comparing degrees in
Z^(2^k)−Z = Z(Z+1)·prod_{g ∈ I_k} g gives 2^k = 2 + k·|I_k|, so exactly
(2^k−2)/k ≥ 1 monic irreducible polynomials of degree k exist for every prime
k ≥ 2. No algorithm selecting one is needed in the uniform evaluator.

The first prefix test says Q divides the squarefree Z^(2^k)−Z; the second
excludes its degree-1 factors Z and Z+1. If both pass, every irreducible
factor of Q has degree k, factors are distinct (squarefree), and deg Q = k
forces Q itself irreducible. Conversely every irreducible degree-k Q divides
Z^(2^k)−Z and is coprime to Z(Z+1) since k ≥ 2. The test is therefore exact.
Compute the first part by k repeated squarings modulo Q and the second by the
polynomial Euclidean algorithm.

## 3. Uniform P membership, hence NP with empty witnesses

Bertrand's postulate — proved in the appendix below — supplies a prime in
(B, 2B], so

    2·N^(3/5) < k ≤ 2B ≤ 4·N^(3/5) + 2,

where the lower bound uses B^5 > 32N^3 = (2N^(3/5))^5. The prime scan tests
at most k candidates each by trial division up to its square root — polynomial
in N. B is computed by binary search with fifth-power comparisons. All further
operations are polynomial arithmetic over F_2 of degree < k: repeated squaring
(O(k) schoolbook multiplications of degree < 2k polynomials, each O(k^2) bit
operations, plus reductions), one Euclidean gcd, O(r·max_i w_i) = O(r^2) field
multiplications for the powers, and O(rt) for the symmetric recurrence. A
coarse O((N+1)^6) bit-operation bound suffices for the whole algorithm,
including rejected inputs.

Let A be this fixed evaluator, L = {x : A(x) = 1}, witness bound W(N) = 0,
and verifier V(x, w) accepting exactly when w is empty and A(x) = 1. If x ∈ L
the empty witness is accepted; if a permitted witness is accepted then
A(x) = 1 and x ∈ L. Both directions hold with one uniform polynomial-time
verifier. Witnesses are never inputs to the target circuits; circuit inputs
are x alone.

## 4. Every integer length N ≥ 4096 passes the guards

Write u = N^(1/5). From Section 3, k > 2u^3 and k ≤ 4u^3+2, hence
m = N−k ≥ u^5−4u^3−2 and r = ceil(m/k) ≤ m/k+1 < N/(2N^(3/5))+1 = u^2/2+1.
Also sqrt(r) ≤ t ≤ sqrt(r)+1, and sqrt(r) ≤ sqrt(u^2/2+1) ≤ u/√2+1. All of
these bounds are valid at every positive length, with no threshold.

**(G1) k < N.** Equivalently 4u^3+2 < u^5, i.e. 4/u^2 + 2/u^5 < 1. The left
side is strictly decreasing in u; at u = 4096^(1/5) = 2^(12/5) ≈ 5.2780 it is
4/27.857 + 2/4096 ≈ 0.1437 < 1. So k < N for all N ≥ 4096.

**(G2) t < r.** It suffices that r ≥ 3, since then ceil(sqrt(r)) < r (check
r = 3 directly; for r ≥ 4 use sqrt(r)+1 ≤ r). Now m/k ≥
(u^5−4u^3−2)/(4u^3+2). At u = 2^(12/5) this is (4096−590.15−2)/(590.15) ≈ 5.937,
and the ratio is increasing in N because k/N ≤ 0.1437 decreases while m/N ≥
0.8563 increases. Hence r = ceil(m/k) ≥ 6 ≥ 3 for all N ≥ 4096.

**(G3) k·t ≥ r(r+1).** Since t ≥ sqrt(r) it suffices that k ≥ √r·(r+1). We
have k > 2u^3 and √r·(r+1) ≤ (u/√2+1)(u^2/2+2) = u^3/(2√2) + u^2/2 + √2·u + 2.
Dividing the desired 2u^3 ≥ u^3/(2√2) + u^2/2 + √2 u + 2 by u^3 leaves
2 ≥ 1/(2√2) + 1/(2u) + √2/u^2 + 2/u^3, whose right side decreases in u and at
u = 2^(12/5) equals 0.35355+0.09469+0.05076+0.01361 ≈ 0.5126 < 2. So G3 holds
for all N ≥ 4096.

Thus every sufficiently large integer length — concretely every integer
N ≥ 4096 — passes all guards: no sparse or exceptional infinite family of
lengths is excluded.

## 5. The hard restriction and its precise loss

Fix any integer N ≥ 4096. Choose any monic irreducible Q of degree k (one
exists by Section 2) and fix the first k input bits to its coefficients. On
those inputs the prefix test passes, so F_N restricts to the payload function
G_Q on m = N−k bits: pad, power, symmetrize, project. Put

    d_N = floor(kr/t) + kt + r(r+1) + 1.

`disperser.md` (Theorem D) proves that for prime k with t < r and
k·t ≥ r(r+1), the map (a_i) ↦ π( Σ_{|I|=t} prod_{i∈I} a_i^(2^(w_i)−1) ) is
nonconstant on every affine subspace of K^r of dimension strictly greater
than kr/t+kt+r(r+1), for any nonzero F_2-linear π. Our π is the constant
coefficient, with π(1) = 1. The payload embedding is injective and linear, so
G_Q is an affine disperser for dimension d_N on its m actual input bits — in
particular nonconstant on every affine subspace of dimension exactly d_N, the
form that `elimination.md` consumes. Zero padding preserves dimension and
adds no circuit inputs.

Fixing the prefix inputs of any B2 circuit computing F_N yields a circuit
computing G_Q with no additional gates (constants replace input vertices,
which cost zero). `elimination.md` (Theorem E) proves every such circuit has
at least 4m − 10d_N gates — including arbitrary sharing, repeated pins,
constants, degenerate gates and terminal-output cases. Hence

    C_B2(F_N) ≥ 4(N−k) − 10·d_N ≥ 4N − 4k − 10·(T+1),
    where T := kr/t + kt + r(r+1).

It remains to bound the loss. Using t ≥ sqrt(r) and the all-length bounds of
Section 4:

    T ≤ 2k√r + k + r^2 + r
      ≤ 2(4u^3+2)(u/√2+1) + (4u^3+2) + (u^2/2+1)(u^2/2+2)
      = (4√2 + 1/4)·u^4 + 12u^3 + (3/2)u^2 + 2√2·u + 8
      ≤ 5.907·u^4 + 12u^3 + 1.5u^2 + 2.829u + 8.

Therefore, with L(N) := 4k + 10(T+1),

    L(N) ≤ 59.07·u^4 + 136u^3 + 15u^2 + 28.29u + 98.

We claim L(N) ≤ 128·u^4 = 128·N^(4/5) for every N ≥ 4096. After dividing by
u^4 the difference requirement is

    136/u + 15/u^2 + 28.29/u^3 + 98/u^4 ≤ 128 − 59.07 = 68.93.

The left side is strictly decreasing in u > 0, and at u = 2^(12/5) (i.e.
N = 4096) it equals 136/5.27803 + 15/27.857 + 28.29/147.03 + 98/776.05 ≈
25.767+0.5385+0.1924+0.1263 ≈ 26.624 ≤ 68.93. Hence for every integer
N ≥ 4096,

    C_B2(F_N) ≥ 4N − 128·N^(4/5).

This is exactly the declared v2 eventual lower bound: leading term L(n) = 4n
and explicit remainder 128·n^(4/5), with threshold N = 4096. (For lengths
near the threshold the right side can be nonpositive and the inequality then
carries no content; it is stated uniformly for exactness, and the strict
gain accrues asymptotically since N^(4/5) = o(N). Nothing in the argument
requires d_N < m: were d_N ever ≥ m, the disperser hypothesis would hold
vacuously and Theorem E's conclusion 4m − 10d_N would be negative, so the
inference chain is valid at every length regardless.) Dividing by N
and letting N → ∞ gives liminf C_B2(F_N)/N ≥ 4, the same joint theorem's
projection (4,1). The choice of Q in this lower-bound restriction is not
advice to the evaluator: every circuit must work for all prefixes, while the
uniform algorithm simply reads and tests its input; the restriction exists
mathematically because an irreducible Q exists.

## 6. Evidence, checks and limits

* `elimination.md`: complete self-contained proof of Theorem E (the
  4n − 10d gate lower bound for dimension-d affine dispersers).
* `disperser.md`: complete self-contained proof of Theorem D (the binary BK
  disperser for exactly this symmetric-power payload).
* `family.py`: the executable evaluator, exactly implementing Section 1.
* `audit.py`: supplementary exact finite checks (Boolean two-bit line
  coverage used in elimination Case 2, the new potential arithmetic of Cases
  1–5, prime-degree irreducibility against exhaustive trial division, block
  capacity inequalities used in disperser.md Section 7, and evaluator
  cross-checks against direct enumeration at accepted lengths). These bounded
  checks do not establish universal coverage or the asymptotic theorem; the
  universal statements are proved in the Markdown evidence.
* `bound.json`, `submission.json`: the canonical declaration and its two
  transport claims.

No claimed review, checker success or prior acceptance is a mathematical
premise. No finite experiment is load-bearing.

Sources, for attribution and version identification:

* Mishra–Santhanam, ECCC TR26-260, **revision 1, 2026-11-03**, Theorem 4.1
  and Sections 2–4. https://eccc.weizmann.ac.il/report/2026/260/download/
  SHA256 a123943ed05c9569385d3b9d98c695630a110559f33a4c990ec44e2a22b4d921.
  The proof therein was elicited from AI tools per the authors' disclosure;
  it is re-proved line by line in elimination.md, and that re-proof is the
  evidence, not the report.
* Ben-Sasson–Kopparty, author preprint 2010-03-12, Sections 3, 6, 7.
  https://sites.math.rutgers.edu/~sk1233/affine-disperser.pdf
  SHA256 922c9a7d3ed8a5b1ceb07056d9a515043cc7e029d12a9529934d7b60a4d9cfbf.
* Li–Yang, ECCC TR21-023, 2021-02-20, Sections 1.1, 2.1, 2.4 and 3.3, for
  the protected full-B2 conventions. Their LP and lower-bound case analysis
  are not invoked by this submission.
* Bertrand's postulate is classical (Chebyshev 1852; the elementary proof
  reproduced below is Erdős 1932).

## Appendix: Bertrand's postulate, self-contained

**Statement.** For every integer B ≥ 1 there is a prime p with B < p ≤ 2B.

**Lemma 1.** prod_{p ≤ x} p ≤ 4^x for real x ≥ 1. It suffices to induct over
integers n. Even n > 2 reduce to n−1. For odd n = 2m+1: every prime p with
m+1 < p ≤ 2m+1 divides binom(2m+1, m) exactly once (it divides (2m+1)! once
since 2p > 2m+1, and does not divide m!(m+1)!), so prod_{m+1<p≤2m+1} p ≤
binom(2m+1, m) ≤ 4^m, the last because binom(2m+1,m) = binom(2m+1,m+1) are
two equal summands of (1+1)^(2m+1) = 2·4^m. Then prod_{p≤2m+1} p ≤
4^m·prod_{p≤m+1} p ≤ 4^m·4^{m+1} = 4^(2m+1) by induction.

**Lemma 2 (Legendre).** v_p(n!) = Σ_{i≥1} floor(n/p^i). Hence
v_p(binom(2n,n)) = Σ_i (floor(2n/p^i) − 2·floor(n/p^i)), each summand in
{0,1} and vanishing when p^i > 2n; so p^{v_p(binom(2n,n))} ≤ 2n, and v_p ≤ 1
when p > √(2n). For n ≥ 5 and 2n/3 < p ≤ n the leading term is
floor(2n/p) − 2·floor(n/p) = 2−2 = 0 and p^2 > (2n/3)^2 ≥ 2n kills the rest:
such primes do not divide binom(2n,n).

**Main step.** Suppose there were no prime in (n, 2n] for some integer
n ≥ 512. Every prime divisor of binom(2n,n) then lies below √(2n) or in
(√(2n), 2n/3]. Therefore, using both lemmas,

    binom(2n,n) ≤ (2n)^(√(2n)) · prod_{p≤2n/3} p ≤ (2n)^(√(2n))·4^(2n/3).

But binom(2n,n) ≥ 4^n/(2n+1) (the largest of the 2n+1 binomial coefficients
summing to (1+1)^(2n) = 4^n). Dividing by 4^(2n/3) gives

    4^(n/3) ≤ (2n+1)·(2n)^(√(2n)).                                         (*)

We refute (*) for all n ≥ 512. Taking log2, (*) says Δ(n) ≤ 0 where
Δ(x) := (2x/3) − log2(2x+1) − √(2x)·log2(2x). At x = 512: Δ(512) =
341.333 − log2(1025) − 32·10 > 341.333 − 10.0014 − 320 = 11.332 > 0. For
x ≥ 512 the continuous derivative is

    Δ'(x) = 2/3 − 2/((2x+1)·ln2) − (log2(2x) + 2/ln2)/√(2x).

Here 2/((2x+1)ln2) ≤ 2/(1025·ln2) < 0.0029, and (log2 y + 2/ln2)/√y with
y = 2x ≥ 1024 is decreasing in y, since in natural units
d/dy[(ln y + 2)/√y] = (1 − (ln y + 2)/2)/y^(3/2) < 0 whenever ln y > 0 —
in particular for y ≥ 1024. Hence it is at most its value at x = 512,
namely (10 + 2/ln2)/32 < (10+2.886)/32 < 0.4027.
Thus Δ'(x) > 2/3 − 0.0029 − 0.4027 > 0.26 > 0 for all x ≥ 512, so Δ is
strictly increasing there and (*) fails for every integer n ≥ 512.

**Small lengths.** For 1 ≤ B < 512 the chain of primes 2, 3, 5, 7, 13, 23,
43, 83, 163, 317, 631 — each at most twice the previous — supplies the
required prime: pick the first chain member p_i strictly exceeding B; then
p_(i−1) ≤ B (or i = 1 with B = 1, p_i = 2 ≤ 2B), so
p_i ≤ 2·p_(i−1) ≤ 2B. ∎

*Remark.* Only the existence of a prime in (B, 2B] is used, at the single
point x = B, in the inequality k ≤ 2B of Section 3. No prime-density or
prime-gap statement beyond that is invoked anywhere.
