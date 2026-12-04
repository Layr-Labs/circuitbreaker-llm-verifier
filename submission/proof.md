# A full-B2 gate bound for a uniform prefix language

For one fixed total Boolean language in P, we prove that at every sufficiently large integer length N,

    C_B2(F_N) >= (7/2)N - (333/10)N^(3/4).

N counts every input bit. The algebraic and circuit arguments are supplied in `disperser.md` and `elimination.md` respectively.

## One algorithm defining the language

At N=0 return 0. Otherwise let B be the least positive integer with B^2 >= 2N and let k be the least prime at least B. Return 0 if N<=k. Set m=N-k, r=ceil(m/k), t=ceil(sqrt(r)). Return 0 if t>=r. Let p be the least prime at least r. Read the first k bits as the coefficients, in order of increasing degree, below the leading term of a monic degree-k polynomial Q over F_2. Return 0 if Q is reducible. In the polynomial basis of K=F_2[Z]/Q, interpret the remaining m bits as r consecutive k-bit blocks after appending rk-m zero bits at the right. The first bit in each block is its constant coefficient. Write the resulting field elements as a_1,...,a_r.

For a set I of t distinct indices from 1,...,r write S(I) for the ordinary integer sum of its indices. Include I if p divides S(I), in which case put h(I)=2t+2-S(I)/p. Return the constant coefficient of the field element

    sum_(included I) product_(i in I) a_i^(2^h(I)-1).

The empty sum is zero. These rules define the output on all strings. Only the proof fixes a prefix. The evaluator reads the prefix from its input.

## Prefix existence, verification and uniformity

In an algebraic closure of F_2 the polynomial Z^(2^k)-Z has 2^k distinct roots by its derivative. They form a field, being closed under addition, multiplication and inversion of nonzero elements. Squaring permutes them and its k-th iterate is the identity. Each orbit gives an irreducible polynomial over F_2 by taking the product of its linear factors. The coefficients are fixed by squaring, and a factor over F_2 would have to comprise a union of orbits. Thus this squarefree polynomial factors into irreducibles of degrees 1 and k since k is prime. There are only two degree-one roots, so a degree-k irreducible exists. Conversely, for any monic irreducible Q of degree k the quotient is a field with 2^k elements, all satisfying u^(2^k)=u by the finite multiplicative group order. Hence any such Q divides Z^(2^k)-Z.

It follows that a monic degree-k prefix passes exactly when Z^(2^k)=Z modulo Q and gcd(Q,Z^2+Z)=1. The latter excludes both linear factors, leaving a single irreducible of degree k. Perform the first test by k modular squarings and the second by polynomial Euclid. Compute B and t by integer square comparisons, and both least primes by scanning and trial division. Bertrand's theorem gives polynomial bounds on these scans. Field operations use polynomial representatives of degree less than k and take polynomial time.

To evaluate the sum, loop over s=1,...,t. Every included support occurs in one of these classes because 0<S(I)<=tr<=tp. In class s use h=2t+2-s and compute y_i=a_i^(2^h-1) by binary powering in O(h) field operations per block. Maintain entries E[c,j] for 0<=c<=t and 0<=j<=sp, initially zero except E[0,0]=1. When adding block i, for c from t down to 1 and each j>=i up to sp, add y_i E[c-1,j-i] to E[c,j]. After block i the entry is the sum of products on c-element subsets of the first i indices of ordinary sum j. Splitting those subsets by membership of i proves the invariant, including when a class is empty. Add E[t,sp] to the output accumulator and start a fresh table for the next class. All loop bounds and table sizes are polynomial in N. The empty-witness verifier accepts precisely when the witness is empty and the evaluator returns 1. No witness is presented to a circuit.

## The restricted payload and exact gate loss

Fix a length passing the size guards and fix a degree-k irreducible prefix. Padding is an injective linear map from the m payload bits into K^r and preserves affine dimension. Projection onto the constant coefficient is a nonzero F_2-linear functional. With integers

    L = t + ceil((p-1)/t),     u = 2t+2+floor(k/t),
    H = (L-1)k + ru,           d = H+1,

the lemma in `disperser.md` therefore shows that the restricted payload is nonconstant on every affine subspace of dimension d whenever d<=m. At dimension greater than H there are L blocks above the threshold u. The restricted-sumset argument selects t of those blocks with sum divisible by p. The degree h(I) and the ordinary sum together isolate a positive-degree coefficient after triangular mixing.

Any circuit for the total function computes the payload after fixing the k prefix inputs, without increasing its gate count. The bound of `elimination.md` for a dimension-d affine disperser on m bits is |C| >= (7/2)m - 7d. Its circuit model allows arbitrary acyclic sharing, all 16 binary tables and arbitrary depth. Its restriction and normalization arguments cover fixed pins, repeated pins, unary effects and terminal outputs. Thus the loss relative to (7/2)N is at most (7/2)k+7d, including the full cost in input length of the selected prefix.

## Bounding the loss at every sufficiently large length

Write a=sqrt(2). Then B/N^(1/2) tends to a. The classical prime number theorem pi(x)~x/log(x) implies that the least prime at least x is asymptotic to x. Indeed, for each fixed eta>0 the difference pi((1+eta)x)-pi(x) is asymptotic to eta*x/log(x), hence positive for all sufficiently large x. Apply this first at B and then at r. Since m=N-k and the ceiling in r changes m/k by less than one, the following limits hold along all integer N:

    k/N^(1/2) -> a,       r/N^(1/2) -> 1/a,
    p/r -> 1,            t/sqrt(r) -> 1.

In particular the guards N>k and 1<=t<r hold eventually. Since (p-1)/t is asymptotic to sqrt(r), (L-1)/sqrt(r) tends to 2. Dividing the exact expression for d by N^(3/4), the term (L-1)k tends after normalization to 2 sqrt(a), the term 2rt to 2/a^(3/2), and r floor(k/t) to sqrt(a). The terms 2r+1 vanish after normalization. Thus d=O(N^(3/4)), so 1<=d<=m eventually. The normalized gate loss has limit

    ((7/2)k+7d)/N^(3/4) -> 7(3 sqrt(a) + 2/a^(3/2)) = 28 * 2^(1/4).

This limit is strictly below 333/10, since 2*280^4 < 333^4. The strict inequality absorbs prime rounding, integer rounding, and the prefix term simultaneously for all sufficiently large N. Substitution into the gate inequality gives the stated eventual bound and its joint projection (7/2,1).

## Sources and scope

The image-polynomial argument follows Ben-Sasson and Kopparty, *Affine Dispersers from Subspace Polynomials*, author version 2010-03-12, Sections 3, 6 and 7. The supplied `disperser.md` proves the restricted-sumset fact it uses and derives the support isolation for this family. The gate argument follows Mishra and Santhanam, ECCC TR26-260, version 2026-10-19, Theorem 4.1 and Sections 2–4, as developed in `elimination.md`. The challenge's frozen candidate-3_5 fixture supplies the underlying binary coefficient argument, prefix construction and gate proof. Its recorded finite tests are not premises. The power 3/4 occurs in the subleading loss. The leading gate coefficient is 7/2 and the leading exponent is 1.
