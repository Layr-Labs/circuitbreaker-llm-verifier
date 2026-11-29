# A finite threshold for the prime-degree circuit lower bound

For the total family below and every integer N >= 2^90, at actual input length N and in the full binary basis, we prove

    C_B2(F_N) >= 4N - (2597/200) N^(4/5).

The nonlinear part of the argument concerns the payload after a valid prefix has been fixed. Part I gives the prefix cost and the uniform choice of degree. Parts II and III prove the two class lemmas used in Part I.

## Part I. Family, restriction and constants

### The evaluator

Put Y=N^(1/5). Use k equal to the smallest prime strictly greater than (6/5)Y^3. For N=0, or if k>=N, return zero. Otherwise put m=N-k, r=ceil(m/k), t=ceil(sqrt(r)). Return zero if t>=r or k<=r+1. Parse the first k bits as the coefficients in ascending order of a monic binary polynomial Q of degree k, omitting the leading 1. Return zero unless

    Z^(2^k) = Z mod Q   and   gcd(Q,Z^2+Z)=1.

Append rk-m zero bits to the payload. Parse its r blocks in the polynomial basis of K=F_2[Z]/Q with the constant bit first. Write the resulting elements as a_i for 1<=i<=r, and w_i=r+2-i. Put y_i=a_i^(2^(w_i)-1). The output is the constant coefficient of the sum of products of t distinct y_i, one product for each t-element subset.

To verify the prefix test, the roots in an algebraic closure of Z^(2^k)-Z are distinct by its derivative and form a field under addition, multiplication and inversion of nonzero elements. The k-fold Frobenius fixes each root. Every Frobenius orbit thus has size 1 or k since k is prime. Its orbit polynomial is irreducible over F_2 since Frobenius permutes the roots transitively and the coefficients are fixed. This gives the full factorization into irreducibles. Only 0 and 1 are fixed by the first Frobenius, and there are 2^k>2 roots. Consequently a degree-k irreducible exists. Each degree-k irreducible passes the test because its degree-k quotient field has 2^k elements and every element z satisfies z^(2^k)=z. Conversely a monic degree-k divisor satisfying the gcd test has only irreducible factors of degree k and hence is irreducible.

The scan for k uses integer tests 5^5 k^5>6^5 N^3 and trial division. The prime interval lemma below gives k=O(N^(3/5)) eventually. Existence for the finitely many remaining lengths follows from infinitude of the primes, so the scan has polynomial cost over all lengths. Compute t by integer square root and ceiling. The congruence test uses k modular squarings, and the gcd uses polynomial division. Each power defining y_i has at most r+1 binary digits in its exponent. To evaluate the subset sum start with E_0=1 and E_1 through E_t zero, and for each i update E_j to E_j+y_i E_(j-1) in descending order from min(i,t) to 1. Splitting subsets by whether they contain i proves the recurrence. All sizes, bit costs and numbers of operations are polynomial in N, including on rejected prefixes. Hence this is one fixed polynomial-time decision algorithm A. Set L={x:A(x)=1}, witness bound W(N)=0, and accept exactly when w is empty and A(x)=1. Membership supplies the empty witness, and acceptance implies membership. The target circuits receive x alone.

### An elementary interval for the degree

All logarithms in this paragraph are natural. For real x>=0 write T(x)=log(floor(x)!), taking 0!=1, and psi(x)=sum_(p^a<=x) log p over primes p and integers a>=1. Define

    J(x)=T(x)-T(x/2)-T(x/3)-T(x/5)+T(x/30),
    H(u)=floor(u)-floor(u/2)-floor(u/3)-floor(u/5)+floor(u/30).

Counting prime powers in each factorial gives J(x)=sum H(x/p^a) log p. The function H is periodic with period 30 because 1-1/2-1/3-1/5+1/30=0. On [0,30) it equals one exactly when floor(u) is in {1,2,3,4,5,7,8,9,11,13,14,17,19,23,29}, as direct substitution of the thirty residues shows. Everywhere else it is zero. In particular H=1 on [1,6). Thus psi(x)-psi(x/6)<=J(x)<=psi(x).

Write L(x)=log_2(2x) for x>=1 and B=(log 2)/2+(log 3)/3+(log 5)/5-(log 30)/30, with natural logarithms in B. Here 30B=14 log 2+9 log 3+5 log 5, so B>1/4, since log 3>log 2>1/2. For 0<=u<=x put F(u)=u log u-u, with F(0)=0. For m=floor(u)>=1 integral comparison puts T(u) between F(m)+1 and F(m)+1+log m. The derivative of F is log u, so |F(u)-F(m)|<=log x in this case. More precisely F(u)>=F(m), giving |T(u)-F(u)|<=1+log x. For 0<=u<1 the error is at most one. Each of the five factorials in J(x) thus has error at most 3L(x). Combining the five F terms cancels the x log x and -x terms, giving

    |J(x)-Bx| <= 15L(x)  for x>=1.

For the lower bound use psi(x)>=J(x). For the upper bound iterate psi(x)<=J(x)+psi(x/6) until the argument falls below 1. There are at most 1+log_6 x<=L(x) terms, and the sum of their arguments is at most 6x/5. Hence

    Bx-15L(x) <= psi(x) <= (6/5)Bx+15L(x)^2.

Let theta count only primes with the same log weights. For x>=2 the prime powers of exponent at least two have at most sqrt(x) possible bases, at most log_2 x exponents per base, and weight at most log x each. Thus 0<=psi(x)-theta(x)<=sqrt(x)L(x)^2. Take b=29/24, so b-6/5=1/120. Using L(bx)<=2L(x) and sqrt(b)<2 gives

    theta(bx)-theta(x) >= Bx/120 - 53 sqrt(x)L(x)^2.

Indeed the three errors are bounded by 15L(bx), sqrt(bx)L(bx)^2 and 15L(x)^2. At x=2^54 one has 53*480*55^2=76956000<2^27. The ratio L(x)^2/sqrt(x) decreases thereafter, since the derivative has the sign of 4-log(2x). Using B>1/4 proves that theta(bx)>theta(x) for every real x>=2^54. Hence there is a prime in (x,bx]. At N>=2^90 take x=(6/5)Y^3. Then x>=2^54 and the chosen prime satisfies 6/5 < c=k/Y^3 <=29/20.

### Dispersal on the payload

For N>=2^90 we have Y>=2^18. Then k<=29Y^3/20<N, and Y^2/c-1<=r=ceil(N/k-1)<N/k=Y^2/c. These bounds give r>=3 and k>Y^2+1>r+1. Thus 1<=t<r and both length guards pass. Let

    S=r(r+3)/2,    D0=S+k sqrt(r),    d=floor(D0).

For each valid Q, Part II proves the symmetric-polynomial function on K^r is nonconstant on every binary affine flat of dimension greater than D0. The padded map from m bits to K^r is injective and linear. It carries a payload flat of dimension greater than d to a flat of the same integer dimension, which exceeds D0. The constant coefficient is a nonzero linear functional since it takes 1 to 1. Part III applies to the restricted m-bit function G_Q and gives

    C_B2(G_Q) >= 4m-9(d+1).

For each such length, S<=(Y^4+3Y^2)/2 and k sqrt(r)<(3/2)Y^4. Thus D0<=3Y^4<m=Y^5-k for Y>=2^18. In particular the entire payload contains inputs of both output values for each irreducible Q. No algorithm selecting a hard Q is required.

### Charging essential prefix bits under restriction

Fix one valid Q at a sufficiently large length. For each individual prefix coordinate, toggling that coordinate changes Q(1) by one over F_2. Irreducibility in degree k>1 implies Q(1)=1. The neighboring prefix has 1 as a root, fails the gcd test and gives the constant-zero payload function. Write the valid prefix one bit at a time into any circuit for F_N. After any proper subset has been fixed, each still-unset prefix bit is essential: set all other prefix bits as in Q and use a payload on which G_Q=1. Flipping the remaining bit changes the output. Even after all prefix bits have been fixed the output varies with the payload.

Here is the gate count for a single such fixing. Allow signed wires and signed or constant output selection for this argument; edge signs compose into each consumer's binary table. Start with the original charged gates. Drop gates outside the output cone when convenient. Since the residual function depends on a payload bit and on the prefix bit to be fixed, its output cannot be that prefix literal or another unprocessed input literal. Essentiality implies that there is at least one immediate gate in the output cone reading the bit. Fixing its value makes that gate constant or unary in its other pin, even for repeated pins. Delete it and reroute all uses and the output to the constant or signed surviving input, absorbing signs. Each step therefore removes at least one gate from the current graph. Shared children are all rerouted and no gate is ever reintroduced. Part III directly applies to the final representation with signed terminal selection and constant nodes. Equivalently its signed edges can be pushed into child tables. Thus even if negated output selection was charged in the original model, its size obeys

    |C| >= k+4(N-k)-9(d+1) = 4N-3k-9(d+1).

This counts k separate deletions by sequential essentiality. It applies to arbitrary fan-out and does not assume disjoint subcircuits for the prefix and the payload.

### Obtaining the explicit remainder

The loss is at most 3k+9(S+k sqrt(r)+1). Using r<Y^2/c and k=cY^3 gives

    [3k+9(d+1)]/Y^4
      <= 9 h(c) + 3c/Y + 27/(2cY^2) + 9/Y^4,
    h(c)=sqrt(c)+1/(2c^2).

Since h'(c)=(c^(5/2)-2)/(2c^3), h first decreases and then increases. Its maximum on [6/5,29/20] is at an endpoint. Squaring the rational upper estimates 21909/20000 and 6021/5000 gives numbers strictly above 6/5 and 29/20 respectively. Substituting them for the square roots bounds 9h at the two endpoints by 259681/20000 and 54572949/4205000, respectively. The latter is smaller. The available margin is

    2597/200 - 259681/20000 = 19/20000.

Using c<=29/20 and 1/c<=5/6, the remaining terms are bounded by 5/Y+12/Y^2+9/Y^4<=26/Y. At Y>=2^18 this is less than 19/20000. This proves the stated loss for every integer N>=2^90 with all prefix bits included. For every real epsilon>0, every integer N at least max(2^90,ceil((2597/(200 epsilon))^5)) therefore satisfies C_B2(F_N)>=(4-epsilon)N. This proves the finite joint projection (4,1) for this fixed family.

## Part II. The algebraic disperser on field blocks

Here K has 2^k elements, k is prime, 1<=t=ceil(sqrt(r))<r and k>r+1. We prove the Part I bound D0 for the function there with any nonzero binary linear output pi. All dimensions and affine maps in this part are over F_2.

### II.1. Finite-field and polynomial preliminaries

Let q=2^k. A polynomial function on K^r has a unique representative with
each variable degree <q, obtained by reducing modulo X_i^q-X_i. Uniqueness
follows by induction on the number of variables using the root bound
for a univariate polynomial. Thus a nonzero positive-degree coefficient
in this representative proves that the function is nonconstant.

A linearized polynomial is sum_(j=0)^(k-1) a_j X^(2^j). These are exactly
the F_2-linear maps K->K. Each is linear by Frobenius. The coefficient
space and the space of linear maps both have F_2-dimension k^2. The map
from coefficients to functions is injective by the root bound, so is
surjective as well.

Tr(z)=sum_(h=0)^(k-1) z^(2^h) takes values in F_2. It is not zero as a
function: its nonzero polynomial has degree 2^(k-1)<q. For mu!=0 the
functional z->Tr(mu*z) is nonzero, since multiplication by mu is a
bijection. The resulting linear map from mu in K to the dual of K is
injective between two k-dimensional spaces, hence bijective. Therefore
pi(z)=Tr(mu*z) for a unique nonzero mu.

Let wt(b) be the number of 1s in the binary expansion of an exponent b
in the reduced range 0,...,q-1. Multiplication and reduction cannot increase
the total number of power-of-two factors: replace two equal powers by
one doubled power, with cyclic wrap at k because X^(2^k)=X. Each such
carry reduces the number of factors. Consequently an exponent formed
from h power-of-two factors has wt at most h. If h<k and the final weight
is h, there were no carries: the chosen residues modulo k were all
distinct. Taking a Frobenius power only cyclically shifts residues.
This also proves the subadditivity of binary degree used below, including
after reduction modulo X^q-X.

### II.2. Image polynomials and their zero patterns

For a linear subspace V of dimension d define P_V(X)=product_(v in V)(X-v).
This is a monic linearized polynomial of degree 2^d. For an induction proof,
start with P_{0}(X)=X; adjoining a vector b to U gives

    P_(U+<b>)(X)=P_U(X)*P_U(X+b)
                =P_U(X)^2+P_U(b)*P_U(X),

which is linearized. Its kernel on K is V, so its image V' has dimension
k-d. Let Q=P_{V'}. Then Q(P_V(X)) is monic of degree q and vanishes on K,
hence is X^q-X. Also P_V(Q(X))=X^q-X: composing their difference with
P_V and using P_V(X^q-X)=P_V(X)^q-P_V(X) proves the difference is zero
as a polynomial (a nonzero polynomial stays nonzero after nonconstant
polynomial substitution). It follows that Q(K) is contained in V; its
kernel dimension k-d shows its image dimension is d, so Q(K)=V.
Thus Q is a monic image polynomial of degree 2^(k-d), with 2^(k-d)
distinct roots. Write Q=sum a_j X^(2^j), with coefficients extended
periodically modulo k. We use this for d>=2.

If d=k, Q=X and its k cyclic coefficients consist of one 1 and k-1 zeros, so a run of k zeros is impossible. For d<k there is no cyclic run of d zero coefficients either. Otherwise a Frobenius
power of Q, reduced modulo X^q-X, moves that run to the final d
positions. The resulting nonzero polynomial would have degree at most
2^(k-d-1) and still have all 2^(k-d) roots of Q, a contradiction.
In particular a_0!=0 and a_(k-d)!=0; the latter is also monicity.
The interval k-d+1,...,k-1 is a zero run of length d-1.

For prime k and d>1, this is the **only** cyclic zero run of length d-1.
Indeed another such run can be shifted to the final positions by a
Frobenius power 2^h with 0<h<k. The shifted polynomial has degree at most
2^(k-d), has the same roots, and so is cQ for nonzero c (subtract leading
terms and use the root bound). Hence every z in V satisfies z^(2^h)=c*z.
Choose nonzero z0 in V; then every z/z0 is fixed by Frobenius^h and by
Frobenius^k. Since gcd(h,k)=1, it is fixed by Frobenius itself (use Bezout
on powers of this invertible automorphism), so z/z0 is in F_2.
That would force dim(V)<=1, a contradiction. Thus every zero gap other
than the final one has length at most d-2. This is the required
prime-degree subfield exclusion, with its proof.

### II.3. A nonzero coefficient for independent subspaces

Let V_1,...,V_t be linear subspaces of K of dimensions d_i>1. Let
1<=e_i<d_i-1, h_i=e_i+1, delta_i=d_i-h_i>0. Suppose

    sum_i delta_i > k-max_i d_i+1.

For image polynomials Q_i of V_i we prove that the reduced polynomial

    Tr(mu * product_i Q_i(X_i)^(2^(h_i)-1))

has a nonzero coefficient at a monomial product_i X_i^(b_i) with
wt(b_i)=h_i. Notice h_i<d_i<=k, so h_i<k.

Write Q_i=sum_j a_(i,j) X^(2^j). Define its k-by-k matrix T_i by

    T_i[u,v]=a_(i,v-u)^(2^u),

with indices modulo k. This is the coefficient of X^(2^v) in Q_i(X)^(2^u).
For A_i={0,...,e_i}, choose a column set B_i of size h_i and let
b_i=sum_(v in B_i)2^v. Expanding the h_i linearized factors and using the
no-carry observation, the coefficient of this monomial is

    sum_(rho=0)^(k-1) mu^(2^rho)
        * product_i perm(T_i[A_i,B_i-rho])^(2^rho).             (1)

A full-weight monomial can only use each column once, so the sum over
bijections is exactly the permanent. Constants or carries have smaller
binary degree and cannot contribute. In characteristic two permanent
equals determinant, although the following argument only needs unique
triangular contributions.

We construct B_i so the rho=0 summand in (1) is nonzero and every other
summand has a zero factor. Reorder these independent sources so d_1 is
maximum. Let J be the first index with sum_(i<=J)delta_i>=k-d_1+1.
It exists by the assumption. For i<=J put ell_i=sum_(j<i)delta_j;
for i>J put ell_i=0. For i<=J, ell_i<=k-d_1<=k-d_i and there is no
wraparound before or at the first crossing. In fact the crossing sum
is at most k-d_1+(d_J-e_J-1)<=k-2.

For each source abbreviate d=d_i,e=e_i,ell=ell_i and a_j=a_(i,j).
If a_ell!=0, take the ordered columns

    B=(ell, k-d+1, ..., k-d+e).

If a_ell=0, take adjacent nonzero coefficients a_l,a_j with
l<ell<j<=k-d. Put z=j-l-1, v=min(z,e), and take

    B=(j, l+1,...,l+v, k-d+v+1,...,k-d+e).

The final interval is empty if v=e. The zero gap is not the final gap,
so z<=d-2. These columns are distinct. In the second case, if z<e then
j<=k-d separates the first columns from the final interval; if z>=e
there is no final interval. In both cases the minor T[A,B] is lower
triangular with nonzero diagonal. For its first block the diagonal uses
a_j followed by copies of a_l under Frobenius; entries above it are in
the chosen zero gap. The remaining diagonal uses a_(k-d), and entries
above it are in the final zero gap. In the first case the diagonal uses
a_ell followed by a_(k-d). Thus each permanent at rho=0 is nonzero.

A column b of B becomes an all-zero column of T[A,B-rho] whenever

    rho in [b+1,b+delta_i] modulo k.                          (2)

Indeed the coefficient indices b-rho-u, for 0<=u<=e_i, all lie in
the final zero interval [k-d_i+1,k-1] modulo k.

The intervals (2) cover every rho=1,...,k-1 across the sources:
source 1, whose ell_1=0, covers [1,delta_1] and [k-d_1+2,k-1].
For each 1<i<=J they cover [ell_i+1,ell_i+delta_i], as follows.
If a_ell!=0, ell is a chosen column. If a_ell=0 and z<e, the chosen
columns include the entire interval [l+1,j], hence include ell. If z>=e,
the columns l+1,...,l+e give the contiguous covered interval
[l+2,l+d-1]. It reaches j, since j=l+z+1<=l+d-1. Adding column j extends
coverage through j+delta_i. This contains [ell+1,ell+delta_i].
There is no omitted gap since l<ell<j. Together the first J sources
therefore cover [1,sum_(i<=J)delta_i], meeting the tail interval from
source 1. Additional sources cannot spoil the zero-column property.

For each nonzero rho, at least one minor in (1) has a zero column.
Thus only the rho=0 term survives. It is a product of nonzero field
values, and hence is nonzero. This proves the independent-subspace
coefficient assertion with all its hypotheses.

### II.4. Decompose an arbitrary affine subspace into blocks

Let A be an affine subspace of K^r. Gaussian elimination on an F_2-basis,
respecting the order of blocks, gives linear subspaces V_i of K and
linear maps sigma_ij:V_j->K (j<i), with a fixed gamma in A, such that

    A={(gamma_i+z_i+sum_(j<i)sigma_ij(z_j))_(i=1)^r : z_i in V_i},
    dim(A)=sum_i dim(V_i).                                  (3)

For completeness, filter the direction space of A by successively
requiring its first 0,1,...,r blocks to vanish. Split each successive
quotient by choosing an F_2-basis. Its leading block images form V_i;
later coordinates of those basis vectors give the sigma_ji. Their direct
sum is the original direction space, proving (3) and the dimension sum.
This is ordinary linear Gaussian elimination, not a circuit direct sum.

Let Q_i map K onto V_i as above (Q_i=0 if V_i={0}). The compositions
sigma_ij composed with Q_j are linear maps on K, so have linearized
polynomial representations Q_ij. Set

    R_i(X)=gamma_i+Q_i(X_i)+sum_(j<i)Q_ij(X_j).

The map R:K^r->K^r has image A. Write d_i=dim(V_i) and D=dim(A).
We will exhibit a positive-degree coefficient of the reduced polynomial
f(R(X)).

### II.5. Selecting t blocks

Here t=ceil(sqrt(r)), k>r+1, and D>S+k sqrt(r), with S=sum_i w_i=r(r+3)/2. Let s_i=d_i-w_i. If at most t-1 surpluses were positive, then sum s_i<=(t-1)k, contradicting sum s_i=D-S>k sqrt(r)>(t-1)k. Choose the t indices with largest surpluses and call their set I0. Every selected surplus is positive, and their sum is at least t/r times the total sum of surpluses by averaging. Therefore

    sum_(i in I0)(d_i-w_i) > (t/r) k sqrt(r) >= k.

Take e_i=w_i-1 for each of these indices. The weights range from 2 to r+1, so e_i>=1. Positivity of s_i gives e_i<d_i-1. Since d_i<=k, the last displayed inequality implies the hypothesis in section 3. There is a monomial M=product_(i in I0) X_i^(b_i) of nonzero coefficient in the independent-source trace, with wt(b_i)=w_i for each i. The ordering by dimension used inside section 3 only constructs these exponents. The following sections use original block indices.

### II.6. Triangular mixing does not alter that coefficient

The same monomial has exactly the same coefficient when Q_i(X_i) is
replaced by R_i(X) in the I0 summand. Expand each exponent as its w_i
Frobenius factors, and expand the trace. Among selected indices, consider
the largest i first. No lower-index factor mentions X_i. Achieving binary
degree w_i in X_i requires all w_i factors from R_i to contribute an
X_i term, hence a term from Q_i(X_i), not a constant or an earlier
variable. Carries cannot increase degree. Having used those factors,
repeat for the next-largest selected index. Descending induction forces
the diagonal contribution in every block, proving equality of coefficients
for each trace summand and hence their sum. This does not assume the
block coordinates of A are independent.

### II.7. No other symmetric summand cancels it

The remaining point is isolation of M from summands indexed by J!=I0
with |J|=t. In a trace expansion of the J summand, index j supplies
w_j=r+2-j linearized factors, each mentioning only variables of index
<=j or a constant. Suppose a product choice could reduce to M. Let
n_ji count factors from j choosing variable i in I0. Necessarily

    sum_(i in I0)n_ji <= w_j,
    sum_(j in J)n_ji >= w_i for every i in I0,
    n_ji>0 implies i<=j.                                   (5)

The second inequality is binary-degree subadditivity, also valid after
reduction. Since w_i strictly decreases with i, i<=j implies w_i>=w_j.
A short weighted-capacity argument now replaces any implicit uniqueness
assumption:

    t <= sum_(i in I0,j in J) n_ji/w_i
       <= sum_(i in I0,j in J) n_ji/w_j <= t.                 (6)

The first inequality uses the demands in (5); the last uses the supplies.
If a positive n_ji has i<j, the middle inequality is strict, impossible.
Thus every used factor has i=j. Each target index has positive demand,
so I0 is contained in J. Their equal cardinalities imply J=I0.
Consequently no other symmetric summand contributes to M.

The coefficient of M in f(R(X)) is therefore the nonzero coefficient
from section 3. M has positive degree, so the reduced polynomial is
nonconstant. Since R(K^r)=A, f is nonconstant on A. This proves the lemma.

## Part III. Ternary-pair elimination in the full binary basis

**Theorem.** Let d be a nonnegative integer. Suppose f:F_2^n -> F_2 is
nonconstant on every affine subspace of dimension strictly greater than d.
Every circuit for f in the full binary basis has at least

    4n - 9(d+1)

gates. This includes arbitrary sharing, repeated pins, constants, unary
tables, degenerate gates and a single terminal output.

### III.1. State, semantics and potential

Start with any acyclic B2 circuit C for f. Count every retained gate,
including constant and unary gates, until its deletion. We allow a free
final constant or literal and negations on edges: an edge negation is
absorbed in the truth table of its child. Proving a lower bound in this
slightly more permissive output convention proves it in the pinned model.
The ten binary tables depending on both arguments are precisely the two
tables u+v+c and the eight tables (u+b)(v+c)+e over F_2.

A state consists of the following objects.

* There are m parameters u and an affine map Phi:F_2^m -> F_2^n that is
  injective on the entire parameter space, not just on the allowed domain.
* A set P of q disjoint unordered pairs of parameters is marked. A pair
  (p,r) has an excluded corner (e_p,e_r) in F_2^2. Its allowed set is the
  other three points. Dom is the Cartesian product of these sets and the
  unrestricted unpaired bits. Put a=m-q.
* The computation is a fair affine system A v = N u + c followed by an
  acyclic list of B2 gates. A is square and invertible. Each equation has
  at most three distinct nonconstant terms, after cancellation over F_2.
  Gates read parameters, auxiliary values v, or earlier gates; no gate
  feeds an equation. The output is a constant or a literal of an internal
  value. On Dom the output equals f(Phi(u)). Outside Dom no agreement is
  asserted. The affine system itself is uniquely solvable everywhere.

Let s be the number of equations plus acyclic gates. Degree counts
distinct child equations and gates, not pins or the output reference.
An equation is a child of every value appearing in it. Let I count the
unpaired parameters with positive degree, and set

    W = s + 5I + 3q.

Initially Phi is the identity, Dom=F_2^n, m=a=n, q=0, s=|C|, and
W_0<=|C|+5n. Always W>=0. Unused parameters are retained in Phi and m;
usage is never substituted for dimension.

For each pair, fixing p to its **safe value** 1-e_p leaves both values of
r allowed. Fix one member of each pair safely. The resulting affine
parameter subspace has dimension m-q=a, lies in Dom, and has an injective
affine image under Phi. Thus f(Phi(u)) is nonconstant on Dom whenever
a>d. This argument uses only affine dispersal.

Here and below Delta means new minus old. We run the algorithm only at

    a >= d+2.

At such a state the output cannot be affine in the parameters. On an
a-dimensional affine subspace just constructed, an affine Boolean
function is constant either everywhere or on a hyperplane of dimension
a-1>d. Its image would contradict the hypothesis on f. The same argument
excludes an output literal of an AND-type gate with affine parents: on
that subspace its factors are affine; a nonconstant factor can be set to
zero on a hyperplane, and if both factors are constant the output already
is constant. This also excludes parameter and auxiliary output literals,
including a parameter with no counted child. We will use the constant
output contradiction after restrictions even when the new a is d+1.

### III.2. Legal operations and their implementation

Restrictions are made by composing Phi with an injective affine map tau
from the new full parameter space to the old one. The new Phi remains
affine and injective. Every restriction below maps its new product domain
inside the old Dom. No nonlinear reparameterisation of Phi is used.

Fixing an unpaired bit to a constant removes one parameter, preserves q,
and decreases a by one. Fixing one member of a pair safely removes that
parameter and the pair, leaves its partner unrestricted, and preserves a.
Restricting a paired three-point set to a line through two of its allowed
points removes one parameter and its pair, also preserving a. Such a line
is implemented by fixing one coordinate or identifying the coordinates
up to a constant. Each implementation substitutes only constants or
literals into the computational representation, so creates no gates or
longer equations.

We also exchange an unpaired parameter x with an auxiliary Q having solved
expression Q=x+ell(u_without_x), with ell affine. Substitute
x=w+ell in Phi, rename Q as parameter w and x as an auxiliary, and leave
the list of equations and gates otherwise unchanged. This is an invertible
affine coordinate change. Because x was an unrestricted bit, for each
fixed assignment of the other parameters it is a bijection of that bit.
Consequently its new domain is exactly the same product of marked
three-point sets and unrestricted bits, with w replacing x; no constraint
on a pair is changed, even if ell mentions paired bits.

For completeness, if Q is column j of A and N_x is the column of x,
then the new auxiliary matrix replaces column j of A by N_x. Multiplying
by A^(-1) gives an identity matrix whose column j is A^(-1)N_x. Its
determinant is that vector's j-coordinate, namely 1. The matrix stays
invertible; equation sparsity is unchanged. We do not substitute the
dense ell in the computation. The old x was used, and Q has a nonzero
column in A, so the new unpaired w is used. Other parameters have the
same children. Thus an exchange alone has Delta I=Delta s=Delta q=0.

Rerouting replaces every use, including the output, of a value that has
become a constant or a literal of another value by that constant or
literal. It never makes a previously unused parameter used: any surviving
parameter receiving an occurrence was a parent of the deleted object and
therefore was already used. This observation concerns I, which has the
same weight at every positive degree. Increasing a used parameter's
fan-out has no potential cost.

Rerouting a gate to an input creates no cycle: a gate input precedes it
topologically, and subsequent substitutions still use earlier surviving
values. Parameter and auxiliary values precede the acyclic part. Cycles
inside the affine system are permitted, with unique solvability proved
by invertibility. No nonlinear gate ever feeds that system.

### III.3. Deletions and affine preparation

Each deletion below has Delta a=Delta q=0, Delta s=-1, and Delta I<=0,
so Delta W<=-1.

**D1.** Delete a constant or unary gate, a gate with a fixed or repeated
pin, or an AND-type gate whose affine parents have dependent linear
parts. Two dependent affine Boolean forms are constant or equal up to a
constant, so in the last case the output is a constant or a literal of
one of the existing parents. Reroute to it. This covers all sixteen truth
tables without retaining an uncharged extra operation.

**D2.** Delete a gate with no child unless it is the output. Its parents
can only lose occurrences. The terminal exclusions in section 1 prevent a
minimal AND or an affine value from being an exceptional output later.

**D3.** An equation with at most two terms has an auxiliary term, since
a zero row of A is impossible. Write it v=U+c, where U is zero or one
other value. Substitute this literal or constant in every occurrence of
v and delete v and the equation. Adding that row to the other rows using
v preserves determinant; afterwards v's column has one entry. Expanding
along that column proves the remaining matrix invertible. Term counts
cannot increase, and no unused parameter becomes used.

**D4.** If an unpaired isolated x has unique child equation E, its column
N_x is nonzero. Invertibility gives A^(-1)N_x!=0, so choose a dependent
auxiliary Q and exchange x with Q as in Section 2. The now auxiliary x
occurs only in E. It is not the output, by the affine-output exclusion.
Delete x and E without substitution. Expansion on its one-entry column
proves the remaining matrix invertible, and determines the removed x
uniquely from the surviving values. The old used unpaired x is replaced
by at most one used unpaired parameter Q, so Delta I<=0. This includes
the possibility that Q becomes unused after deleting E.

**M.** Move every affine gate whose parents are parameters or auxiliaries
into the affine system: replace J=b_1 t_1+b_2 t_2+c by its equation.
The auxiliary matrix becomes block triangular with an additional diagonal
1. One charged gate becomes one charged equation. Parameter usage does
not increase, so Delta W<=0 with m,s,q,a unchanged. Apply this in
topological order, then apply available deletions. It is finite because
each move removes a gate from the acyclic list.

The deletion arguments also justify the following batch counting rule.
After fixing a parameter, every original child gate has a constant pin
and every original child equation has at most two terms. Each can be
deleted. Literal substitutions never lengthen an equation or restore a
nonconstant fixed pin. If an object is removed during another scheduled
deletion, its deletion has already been counted; it is not counted twice.
Hence any specified set of distinct such objects supplies that many
deletions even with common parents, common descendants or cyclic affine
dependencies. Unscheduled simplifications can only help the estimates.

### III.4. Preliminary paired rows

Exhaust D1-D4 and M before the following rows. Restart after a paired
row. All operations in these rows preserve a and do not increase W.

**P0: an unused paired p.** Fix its partner r safely and remove the pair.
The newly unpaired p remains unused. Thus Delta m=Delta q=-1,
Delta I<=0, Delta s<=0, and Delta W<=-3. Any simplification of r's
children can be left to the next iteration.

**P2: a paired p with at least two children.** Fix p safely and delete
at least two distinct children by D1 or D3. The batch counting rule
applies to equations as well as gates. Its partner r is the only newly
unpaired parameter and contributes at most one to I. Consequently

    Delta m=-1, Delta q=-1, Delta s<=-2, Delta I<=1,
    Delta a=0, Delta W<=-2-3+5=0.

With P0 and P2 absent, every paired parameter has exactly one child.

**PC: partners p,r share their child H.** If H is a gate, its two pins
are p,r. Among the three allowed assignments, two give the same Boolean
value at H; restrict the pair to the affine line consisting of those
two points. Then H is constant. If H is an equation, after D3 closure
it has exactly three terms and reads v+p+r=c for an auxiliary v. Apply
the same pigeonhole argument to p+r; v becomes constant. Delete H by
D1 or D3 and reroute the constant. The one surviving coordinate of the
line is unused because p,r had no other child. Thus

    Delta m=-1, Delta q=-1, Delta s<=-1, Delta I<=0,
    Delta a=0, Delta W<=-1-3=-4.

This choice of a line is inside the allowed three-point set; an arbitrary
old-MS diagonal restriction is not being assumed legal.

**PE: an isolated paired p occurs in an equation E.** Its partner r has
a unique different child H, by PC. Fix r safely and delete H. H may be
a gate or an equation. H does not contain p, since p's only child was E,
so its literal rerouting cannot introduce p elsewhere. The newly unpaired
p still occurs only in E, unless E has already been removed, in which
case that is a second counted deletion. Otherwise apply D4 to p,E.
This removes E and replaces p by at most one used unpaired auxiliary.
The two distinct objects H,E are deleted, and only this new unpaired
parameter can add to I. Therefore

    Delta m=-1, Delta q=-1, Delta s<=-2, Delta I<=1,
    Delta a=0, Delta W<=-2-3+5=0.

In particular, after these rows every paired parameter is isolated and
absent from the affine system. Every parameter appearing in an equation
is unpaired and used. All these statements are syntactic and do not
assume that auxiliary dependencies are acyclic.

### III.5. Produce a minimal AND with parameter parents

Assume no earlier row applies and a>=d+2. If there were no acyclic gate,
the output would be affine, which is impossible. Choose the first gate
G in topological order. By M and D1 it is AND-type on two affine values
with independent linear parts. It is not the output by Section 1, and
D2 gives it a child.

**AR.** If a parent Q is auxiliary, choose an unpaired parameter x with
coefficient 1 in Q and exchange them. Such x exists: Q is nonconstant,
and every parameter occurring in the system is unpaired, by PE. A
parameter on which Q depends has a nonzero N column and so is used.
The exchange preserves the product domain, fairness and W by Section 2.
If G already has one parameter parent, choose x different from it. The
linear independence of the two parent forms guarantees such a coefficient
in Q. An invertible affine change preserves that independence. Thus at
most two exchanges make both parents parameters.

After each exchange recheck D1-D4, M and the paired rows; if a reducing
row applies, do it and end the iteration. Otherwise continue with G.
No gate operations or nonlinear ancestor relations have changed. In the
remaining state G has distinct parameter parents and at least one child,
and is not the output. There is no need to restructure children also
reading those parameters: I charges every used unpaired bit equally.

### III.6. Eliminate this AND: all parameter cases

Write G=(v+b)(w+c)+e. Each paired parent, if present, is isolated. A
paired parent cannot have its partner as the other parent of G, because
that would be PC. The two pairs below, when present, are distinct.

**AP1: one paired parent p and one unpaired parent w.** Let r be p's
partner, with unique child H. H is a gate, by PE, and H!=G, by PC.
Fix r safely, then fix w to c to force G constant. These two restrictions
remove one pair and two parameters, so Delta a=-1. Delete H and G.
The newly unpaired p becomes unused; the old used unpaired w is removed.
No other previously unused parameter becomes used. Thus Delta I<=-1.

There is a third distinct deletable gate, including every overlap:
choose a child K of G. If a child K!=H exists, G's constant value makes
K deletable. It may also read w or some other scheduled value; it still
has a fixed pin. If all children of G equal H, H reads G and r. Once
both are fixed, H is constant. If H is not output, D2 closure in the
starting state gives a child J of H. Acyclicity makes J distinct from
G,H, and H's constant value makes J deletable. If H is output, after
these restrictions the output is constant on a domain with a'=a-1>d,
contradicting Section 1. Thus this last possibility cannot occur at a
loop state. Early deletion of K or J already supplies the same third
distinct deletion. H's other parent may be G, a descendant of G, or an
unrelated value; the preceding split covers all possibilities.

Consequently

    Delta m=-2, Delta q=-1, Delta s<=-3, Delta I<=-1,
    Delta a=-1, Delta W<=-3-3-5=-11 <= -9.

**AP2: both parents p,w are paired.** Let r,h be their respective
partners, with unique child gates H_r,H_h. Neither child is G, since
the only parents of G are p,w. Fix r and h safely, making p,w unpaired,
then fix w to c to kill G. Both pairs and three parameters disappear,
so Delta a=-1. The surviving p is unused and w is removed. The old
paired coordinates had no I charge, and no other unpaired usage can
appear, so Delta I<=0.

If H_r!=H_h, the three distinct gates G,H_r,H_h are deletable. If
H_r=H_h=H, that gate reads r,h. It cannot read G as a third pin. It
becomes constant after the two safe fixings. A child K of G exists and
is distinct from G,H. The fixed G pin makes K deletable. This gives
three distinct deletions also in the shared-child case. A child of G
may equal one of H_r,H_h in the first case; those three gates were
already distinct and suffice. Literal rerouting, shared descendants,
and an output among these children do not change the count. Hence

    Delta m=-3, Delta q=-2, Delta s<=-3, Delta I<=0,
    Delta a=-1, Delta W<=-3-6=-9.

**GP: both parents x,y are unpaired.** A nondegenerate AND-type truth
table has one exceptional corner and the same value at its other three
corners. Add the new pair (x,y), excluding exactly that exceptional
corner, and restrict Dom to its three allowed points. Phi does not
change at all. The pairs remain disjoint. This is a domain restriction,
not a bijective quadratic change of coordinates.

On the new Dom, G is constant. Delete G and all its k>=1 distinct child
gates. Each child now has a constant pin and is a unary table or a
constant, even if its other parent is x or y, another child of G, or a
shared descendant. Process them topologically; if one was already
deleted by propagation it is counted once. No equation reads G. The
parents x,y were each used because they read into G, and now lose their
unpaired I charges. All other unpaired parameters were already used
before any literal rerouting to them. Thus

    Delta m=0, Delta q=1, Delta s<=-(1+k), Delta I<=-2,
    Delta a=-1, Delta W<=-(1+k)-10+3=-8-k <= -9.

These three cases cover all parameter-parent types and all eight
AND-type operations; their polarities only select safe or killing
constants and the exceptional corner. Every fixing is legal: AP1 fixes
an old unpaired w arbitrarily, AP2 fixes w only after its partner has
been fixed safely, and GP pairs only previously unpaired bits.

### III.7. Complete accounting, coverage and termination

For reference the upper bounds on changes used above are tabulated here.
The Delta I column bounds the total change of I, including every
rerouting and newly unpaired parameter. Negative bounds need no equality.

| Row | Delta s | Delta I | Delta q | Delta a | Delta W upper bound |
|---|---:|---:|---:|---:|---:|
| D1 | -1 | 0 | 0 | 0 | -1 |
| D2 | -1 | 0 | 0 | 0 | -1 |
| D3 | -1 | 0 | 0 | 0 | -1 |
| D4 | -1 | 0 | 0 | 0 | -1 |
| M | 0 | 0 | 0 | 0 | 0 |
| AR | 0 | 0 | 0 | 0 | 0 |
| P0 | 0 | 0 | -1 | 0 | -3 |
| P2 | -2 | 1 | -1 | 0 | 0 |
| PC | -1 | 0 | -1 | 0 | -4 |
| PE | -2 | 1 | -1 | 0 | 0 |
| AP1 | -3 | -1 | -1 | -1 | -11 |
| AP2 | -3 | 0 | -2 | -1 | -9 |
| GP, k>=1 | -(1+k) | -2 | 1 | -1 | -8-k |

For general nonnegative weights W=g*s+i*I+p*q, the corresponding
bounds are -g for each D row, 0 for M and AR, -p for P0,
-2g+i-p for P2 and PE, -g-p for PC, -3g-i-p for AP1,
-3g-2p for AP2, and -(1+k)g-2i+p for GP. At (g,i,p)=(1,5,3),
each reducing row satisfies Delta W<=9 Delta a and Delta a is 0 or -1.

While a>=d+2, do finite M preparation and the first available deletion
or paired row. If none applies, Section 5 supplies a minimal AND and at
most two affine exchanges, with the stated rechecks. Then exactly one
of AP1, AP2, GP applies. This proves universal coverage; it is not an
inference from finitely many tested local graphs.

Each reducing row preserves the state invariants, never increases m or
s, and strictly decreases the nonnegative integer m+s. In P0 even when
s is unchanged, m falls by one. GP decreases s, although m is unchanged.
Every other row either deletes an object or restricts parameters. The
preparations are finite: M removes acyclic gates and at most two AR
exchanges occur before a reducing row. There are therefore at most
n+|C| reducing iterations. Since coverage holds at every loop state,
the algorithm terminates with a_T<=d+1. If initially n<=d+1 the claimed
lower bound is already nonpositive.

Sum Delta W<=9 Delta a, including the nonincreasing preparations:

    |C|+5n >= W_0 >= W_T+9(n-a_T) >= 9(n-d-1).

Rearranging proves |C|>=4n-9(d+1). Each affine row was introduced
one-for-one from a charged gate, exchanges changed roles without extra
computation, and restrictions never added a gate. Thus this inequality
bounds the original gate count in the full B2 model, not a potential
mistaken for a gate count and not a formula or restricted-basis size.

## Source of the lemmas

The prime-degree trace construction in Part II follows Ben-Sasson and Kopparty, *Affine dispersers from subspace polynomials*, author preprint dated 2010-03-12, Lemmas 3.7, 3.10 and 3.13, Theorems 6.1 and 7.3, Lemma 7.2 and Claim 7.4. The prime-prefix evaluator and the specialized proof of the coefficient and mixing lemmas were supplied by Yukon submission f4f2c464-3045-4c32-a6e4-32478c05f343. Part II.5 uses the largest-surplus selection from the local working draft and proves the sufficient threshold used here.

Part III reproduces the ternary-pair argument of ArthurOstapenko, Yukon submission 5e9fcf7f-8338-4729-9faa-a18994661af6, evaluated source 4a61f024a4993592d97b49ca7d00979029b7fece. It adapts the fair affine representation in Mishra and Santhanam, ECCC TR26-260, original version dated 2026-10-19, Sections 2–4. The input and gate conventions are those of Li and Yang, ECCC TR21-023, 2021-02-20, Sections 1.1, 2.1, 2.4 and 3.3. The working draft already used the degree rule, the factorial identity and the prefix restriction to obtain an eventual loss 13 N^(4/5). Part I makes the estimates effective and tightens the loss to (2597/200) N^(4/5) from the stated length onward.
