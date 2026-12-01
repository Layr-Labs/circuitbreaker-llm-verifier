# Coefficient 7/2 for the certificate-prefix BK family in full B2

Main Theorem. Let F = (F_N) be the single total family computed by `family.py`. F is in P, hence in NP with empty witnesses. There is N0 such that for every integer N >= N0, every full Li-Yang B2 circuit computing F_N at actual input length N has at least (7/2)*N - (533/50)*N^(4/5) gates.

The proof composes three self-contained parts of this submission:
- `disperser.md`: Payload Affine Disperser Lemma (BK construction, prime k).
- `elimination.md`: Full-B2 Gate Elimination Lemma. Every full-B2 circuit for an affine disperser of dimension d on n bits has >= (7/2)n - 7d gates.
- This file: the family definition, membership in P, the restriction to a fixed irreducible prefix, and an explicit remainder.

The gate-count model is the pinned full B2 model: all 16 binary truth tables, unrestricted fan-out, sharing and depth, and one output. Inputs, wires and constant nodes are free.

## 1. The fixed family (exactly `family.py`)

For N <= 0 output 0. For N >= 1:
- B = least positive integer with 9765625*B^5 > 7962624*N^3. Since 25^5 = 9765625 and 24^5 = 7962624, B is the least integer with B > (24/25)*N^(3/5).
- k = least prime >= B.
- If 2k >= N, output 0.
- Otherwise set m = N - k, r = ceil(m/k) and t = isqrt(r) = floor(sqrt(r)). If r < 2, t < 1 or t >= r, output 0.
- Let Q = Z^k + sum_{j<k} x_{j+1} Z^j, so the first k input bits are the lower coefficients of a monic degree-k polynomial. If Q is not irreducible over F_2, output 0.
- Otherwise set K = F_2[Z]/(Q) in the basis 1, Z, ..., Z^(k-1). Append r*k - m zeros to the payload x_{k+1..N} and split it into r blocks of k bits. Block i becomes a_i = sum_j bit_j Z^j.
- Let w_i = r + 2 - i and y_i = a_i^(2^(w_i) - 1). Output the constant coefficient of E_t = sum_{|I|=t} prod_{i in I} y_i.

No advice is used and no polynomial is selected by search. The same algorithm runs at every length.

## 2. Membership in P, hence NP

Irreducibility test. Let k be prime and Q monic of degree k. Then Q is irreducible iff Z^(2^k) = Z (mod Q) and gcd(Q, Z^2+Z) = 1.

Lemma F (proved here). Let k >= 2 be prime and P_k(Z) = Z^(2^k) - Z in F_2[Z]. Then:
- P_k is squarefree.
- Its monic irreducible factors are exactly the monic irreducibles of degree 1 (namely Z and Z+1) and those of degree k.
- Consequently there are exactly (2^k - 2)/k >= 1 monic irreducible polynomials of degree k over F_2.

Proof of Lemma F.
(i) The formal derivative of P_k is 2^k*Z^(2^k-1) - 1 = 1 in F_2[Z]. If P^2 divided P_k for a nonconstant P, then P would divide P_k' = 1, which is impossible.
(ii) Let P be monic irreducible of degree e, and let L = F_2[Z]/(P). L is a field with 2^e elements, and the class z of Z generates L as a ring over F_2. The Frobenius map phi(x) = x^2 is a ring endomorphism of L (characteristic 2). It is injective because L is a field, hence bijective because L is finite. For j >= 1, the set {x : x^(2^j) = x} is a subring containing F_2. It equals L iff it contains z, iff P divides Z^(2^j) - Z. Let S = {j >= 1 : phi^j = id}.
  - e is in S: L^* has order 2^e - 1, so x^(2^e) = x for all x (Lagrange).
  - Every j in S satisfies j >= e: all 2^e elements are roots of X^(2^j) - X, which has at most 2^j roots.
  - Let m = min S and j in S, and write j = q*m + s with 0 <= s < m. Then phi^s = phi^j o (phi^(-m))^q = id, so s = 0 by minimality.
  Hence S is exactly the set of positive multiples of e. So P divides P_k iff e divides k, iff e is 1 or k, because k is prime.
(iii) The only monic irreducibles of degree 1 are Z and Z+1. Comparing degrees in the squarefree factorization gives 2^k = 2 + k*I_k, where I_k counts the monic irreducibles of degree k. So I_k = (2^k - 2)/k, and I_k >= 1 because 2^k - 2 >= k for k >= 2. QED

Proof of the test.
- If Z^(2^k) = Z (mod Q), then Q divides P_k. By Lemma F, Q is a product of distinct monic irreducibles of degree 1 or k. gcd(Q, Z^2+Z) = 1 excludes Z and Z+1, the only linear ones. Since deg Q = k, Q is a single irreducible of degree k.
- Conversely, an irreducible Q of degree k >= 2 divides P_k by Lemma F and has no linear factor, so gcd(Q, Z^2+Z) = 1.

`irreducible_prime_degree` implements exactly this test with k squarings and one gcd.

Running time:
- B is found by binary search over O(log N) candidates.
- The prime scan terminates (Euclid). If B - 1 >= 2^19, Lemma B below gives a prime in (B-1, 2B-2], so k <= 2B. Otherwise B <= 2^19 and k is at most the least prime >= 2^19, a fixed constant. Either way the trial-division scan is polynomial in N.
- Each y_i needs w_i <= r + 1 field multiplications.
- The recurrence E_j += y_i * E_(j-1), applied for descending j, takes O(r*t) field operations. It is correct by splitting t-subsets on whether they contain i.

Every field operation is polynomial in k. Hence one polynomial-time evaluator A computes F. Let V(x,w) = 1 iff w is empty and A(x) = 1. This places F in NP with witness length 0.

## 2b. Bertrand's postulate for large n (proved here)

Lemma B. For every integer n >= 2^19 there is a prime p with n < p <= 2n.

Proof (Erdős's argument, written out in full).

(a) Claim: prod_{p<=m} p < 4^m for every integer m >= 1. We use strong induction.
- m = 1: the empty product is 1 < 4.
- m = 2: 2 < 16.
- Even m >= 4: m is not prime, so the product equals the one for m-1, which is < 4^(m-1).
- Odd m = 2j+1 with j >= 1: every prime p with j+2 <= p <= 2j+1 divides C(2j+1, j) = (2j+1)!/(j!(j+1)!). It divides the numerator but not the denominator, since p > j+1. Also C(2j+1, j) = C(2j+1, j+1), and both occur in sum_i C(2j+1, i) = 2^(2j+1), so C(2j+1, j) <= 4^j. Hence the product is <= (prod_{p<=j+1} p) * 4^j < 4^(j+1) * 4^j = 4^m, using induction at j+1 < m.

(b) Let M = C(2n, n). M is the largest of 2n+1 binomial coefficients whose sum is 4^n, so M >= 4^n/(2n+1).
- The exponent of a prime p in m! is sum_{i>=1} floor(m/p^i): for each i, count the multiples of p^i up to m.
- So the exponent of p in M is R_p = sum_{i>=1} (floor(2n/p^i) - 2*floor(n/p^i)).
- Each summand lies in {0, 1}, because floor(2y) - 2*floor(y) is 0 or 1. It vanishes when p^i > 2n. Hence p^(R_p) <= 2n, and R_p <= 1 when p > sqrt(2n).

(c) Suppose no prime lies in (n, 2n]. Then every prime factor of M is <= n.
- If 2n/3 < p <= n, then p^2 > 4n^2/9 >= 2n (as n >= 5), and 1 <= n/p < 3/2. So R_p = floor(2n/p) - 2*floor(n/p) = 2 - 2 = 0.
- There are at most sqrt(2n) primes p <= sqrt(2n), and each contributes p^(R_p) <= 2n.
- Every other prime factor is at most 2n/3 and appears to the first power.

By (a) applied to m = floor(2n/3),

    M <= (2n)^sqrt(2n) * prod_{p<=floor(2n/3)} p < (2n)^sqrt(2n) * 4^(2n/3).

Combining with (b) gives 4^(n/3) < (2n+1)*(2n)^sqrt(2n) <= (2n)^(sqrt(2n)+2). Put x = 2n >= 2^20 and take base-2 logarithms:

    x/3 < (sqrt(x) + 2)*log2(x).

(d) This inequality is false for x >= 2^20.
- For real u >= 4 we have 2^u >= 4u. Equality holds at u = 4, and the derivative of 2^u - 4u is 2^u*ln 2 - 4 >= 16*0.69 - 4 > 0.
- With x = 2^(4u), this says log2(x) <= x^(1/4) for x >= 2^16.
- For x >= 2^20 we have 2 <= sqrt(x), so (sqrt(x) + 2)*log2(x) <= 2*sqrt(x)*x^(1/4) = 2*x^(3/4).
- Finally 2*x^(3/4) < x/3, because x^(1/4) >= 32 > 6.

This contradiction proves Lemma B. QED

## 3. Guards hold for all large N

For N >= 100^5 we have (24/25)*N^(3/5) >= 960000, so B >= 3. Since B - 1 >= 960000 >= 2^19, Lemma B (Section 2b) with n = B-1 gives a prime p with B-1 < p <= 2B-2. Since 2B-2 is even and greater than 2, in fact p < 2B-2, so B <= k <= 2B-3. Since B is the least integer exceeding (24/25)*N^(3/5), we have B - 1 <= (24/25)*N^(3/5). Hence:
- k < 2(B-1) <= (48/25)N^(3/5);
- k >= B > (24/25)N^(3/5).

These guards hold explicitly for every integer N >= 100^5. Indeed N^(2/5) >= 10000, so

    2k/N < (96/25)*N^(-2/5) <= 96/250000 < 1,
    r >= (N-k)/k > (25/48)*N^(2/5) - 1
      >= 250000/48 - 1 > 2.

Thus 2k < N and r >= 2. For r >= 2 we have 1 <= t = isqrt(r) < r and t^2 <= r <= r + 1. Every guard except irreducibility therefore passes at every integer N >= 100^5. The preconditions of the `disperser.md` Lemma also hold: k prime, 1 <= t < r and t^2 <= r + 1.

## 4. Restriction to a fixed irreducible prefix

Fix N as in Section 3. Fix a monic irreducible Q* of degree k. One exists by Lemma F (Section 2): there are exactly (2^k - 2)/k >= 1 of them for prime k.

Let g_N : F_2^m -> F_2 be F_N with its first k inputs fixed to the lower coefficients of Q*. Take any full-B2 circuit for F_N with s gates and replace those k input nodes by constant nodes. This gives a circuit for g_N with s gates. Constant nodes are free and are allowed by `elimination.md` Section 1. Hence C_B2(F_N) >= C_B2(g_N).

## 5. g_N is an affine disperser of dimension D_N

Let pad : F_2^m -> K^r append zeros and read F_2-coordinates in the basis 1, ..., Z^(k-1). The map pad is injective and F_2-linear. So an affine subspace A of F_2^m with F_2-dimension D is mapped to an affine subspace pad(A) of K^r with F_2-dimension D.

We have g_N = f o pad, where f is the `disperser.md` function with pi = constant coefficient. This pi is a nonzero F_2-linear functional because pi(1) = 1. The exponents are 2^(w_i) - 1 with w_i = r + 2 - i, matching the Lemma.

Let D_N = ceil((k-1)r/(t+1) + r(r+3)/2). By the Lemma, f is nonconstant on every affine subspace of K^r of dimension >= D_N. Hence g_N is nonconstant on every affine subspace of F_2^m of dimension >= D_N. If D_N > m this statement is vacuous, and it is still a valid input to Section 6.

## 6. Gate elimination

Apply the `elimination.md` Lemma with n = m and d = D_N:

    C_B2(F_N) >= C_B2(g_N) >= (7/2)(N - k) - 7*D_N.

## 7. Explicit remainder

Work at all sufficiently large integer N so that Section 3 applies. Put

    a = k/N^(3/5), so 24/25 < a < 48/25.

The prefix and rounding must be accounted for together. In fact,

    r = ceil((N-k)/k) = ceil(N/k) - 1 < N/k,

including when N/k is an integer. Since t + 1 > sqrt(r), and ceil(u) < u + 1 for every real u,

    D_N < k*sqrt(r) + r^2/2 + 3r/2 + 1
        < (sqrt(a) + 1/(2a^2))*N^(4/5) + (3/(2a))*N^(2/5) + 1.

Here k*sqrt(r) < sqrt(k*N) uses the coupling kr<N; bounding k and r independently would lose this improvement.

Define g(a) = sqrt(a) + 1/(2a^2), so the display above reads D_N < g(a)*N^(4/5) + (3/(2a))*N^(2/5) + 1. Its second derivative is

    g''(a) = -1/(4*a^(3/2)) + 3/a^4 = (12 - a^(5/2))/(4*a^4).

On the closed interval [24/25,48/25] we have a^(5/2) < 2^(5/2) < 6 < 12, so g is convex there and is bounded by its larger endpoint value. Rational upper bounds for the square roots are (4899/5000)^2 = 24000201/25000000 > 24/25 and (13857/10000)^2 = 192016449/100000000 > 48/25. With 1/(2*(24/25)^2) = 625/1152 and 1/(2*(48/25)^2) = 625/4608, exact arithmetic gives

    7*g(24/25) < 7*(4899/5000 + 625/1152) = 7672567/720000 =: H,
    7*g(48/25) < 7*(13857/10000 + 625/4608) = 30670087/2880000 < H.

Hence 7*g(a) < H on the whole interval. Moreover H < 533/50 - 1/1000 = 10659/1000, because 1000*7672567 = 7672567000 < 7674480000 = 10659*720000. Since a > 24/25 gives 21/(2a) < 175/16, and k < (48/25)*N^(3/5) gives (7/2)k < (168/25)*N^(3/5), the entire loss in Section 6, including the k fixed prefix bits, satisfies

    (7/2)k + 7*D_N
      < H*N^(4/5) + (168/25)*N^(3/5)
        + (175/16)*N^(2/5) + 7.

Now take N >= 10^25, so N^(1/5) >= 10^5, N^(2/5) >= 10^10 and N^(4/5) >= 10^20. Divide the last three terms by N^(4/5). Their sum is at most

    168/2500000 + 175/160000000000 + 7/10^20 < 1/10000.

Thus (7/2)k + 7*D_N < (533/50 - 1/1000 + 1/10000)*N^(4/5) < (533/50)*N^(4/5). Section 3 applies at every N >= 100^5 = 10^10, hence at every N >= 10^25. Combining with Section 6 proves

    C_B2(F_N) >= (7/2)*N - (533/50)*N^(4/5)

for every integer N >= 10^25, giving the explicit choice N0 = 10^25. (At the smaller threshold 100^5 the same estimates give the remainder (43/4)*N^(4/5), since H + 168/2500 + 175/160000 + 7/10^8 < 43/4.) This is an eventual inequality with the exact declared remainder, rather than an inference from a liminf or a finite score. The finite projection remains (c, p) = (7/2, 1).

## 8. Dependencies and scope

The coefficient 7/2 rests entirely on the `elimination.md` Lemma, which is proved there in full. Its method follows the cited parameter-method gate elimination, and no external theorem is invoked as a black box. The BK construction is proved in `disperser.md`. This file supersedes the earlier 31/10 seed argument and does not reuse its LP.
