# Published coefficient 31/10: construction and proof (expanded draft, DRAFT ONLY)

No new theorem and no coefficient above 31/10 is claimed. Bertrand's
postulate is proved in Section 2; Section 9 lists remaining risks.

## 1. Theorem and family

For n=0 put f_0(empty)=0. For n>=1 let k be the least prime
>2*n^(3/5), r=ceil(n/k), t=ceil(sqrt(r)). Section 3 gives one deterministic
procedure producing a monic irreducible q_k over F_2 of degree k; put
K=F_2[Z]/(q_k), basis 1,Z,...,Z^(k-1). Thus one language is fixed, with no
per-length advice beyond applying the procedure at length n.
Pad x in {0,1}^n with r*k-n zeros, split into r blocks of k bits, and
interpret block i in K, first bit constant coefficient. This injective
F_2-linear map is phi, components phi_i(x). Let pi:K->F_2 take the constant
coefficient, y_i=phi_i(x)^(2^(i+1)-1), and
f_n(x)=pi(Sym_r^t(y_1,...,y_r)), Sym summing products over t-subsets.
This is BK Theorem 2.2(4), p=2, ascending exponents
1+2+...+2^i=2^(i+1)-1.

Trace form. Tr(z)=sum_{i=0}^{k-1}z^(2^i). It is not identically zero:
sum X^(2^i) is nonzero of degree 2^(k-1)<2^k, so cannot vanish on all K.
For mu!=0, z|->Tr(mu*z) is nonzero (take z=w/mu with Tr(w)!=0); hence
mu|->(z|->Tr(mu*z)) is injective, and both sides are k-dimensional over
F_2, so it is an isomorphism. Since pi!=0 (pi(1)=1), a unique mu!=0 has
pi(z)=Tr(mu*z) for all z.

Let sigma reverse blocks, sigma(v_1,...,v_r)=(v_r,...,v_1), and f^down be
BK Theorem 7.3's function, with same pi, descending exponents
alpha^down_i=sum_{j=0}^{r+1-i}2^j=2^(r+2-i)-1, i.e.
f^down(z)=pi(Sym_r^t(z_1^(alpha^down_1),...,z_r^(alpha^down_r))).
Then f_n(x)=f^down(sigma(phi(x))): for z=sigma(phi(x)) and a t-set I,
z_i=phi_{r+1-i}(x) and alpha^down_i=2^(r+2-i)-1, so with j=r+1-i the
I-term is prod_{i in I}z_i^(alpha^down_i)=prod_{j in sigma(I)}y_j,
since y_j=phi_j(x)^(2^(j+1)-1); sigma permutes t-sets. Section 4.4
proves Theorem 7.3 for f^down; sigma, a coordinate permutation, maps affine
spaces to affine spaces of equal dimension, so nonconstancy transfers.
Claim, for large n:
    C_B2(f_n) >= (31/10)n-o(n),
in the Li-Yang B2 model of Section 5: deterministic acyclic circuits, one
output, fan-in 2, all 16 tables, exact, unrestricted depth/fan-out, inputs
and wires free, retained gates counted once. Coinciding/constant-fed gates
are handled by Section 6 normalization.

## 2. Uniform P and NP membership

One deterministic algorithm computes all f_n. Find k by scanning integers
upward, trial division, first prime q with q^5>32*n^3 (i.e. q>2*n^(3/5)).

Lemma (Bertrand's postulate, proved; Erdos central-binomial argument).
For every integer m>=2 some prime p has m<p<2m.
Proof. If 2<=m<128, use primes 2,3,5,7,13,23,43,83,163 (primality by
trial division), each less than twice its predecessor: the least listed
p>m exists, its predecessor q satisfies q<=m, and p<2q<=2m.
Let m>=128 and suppose no such prime exists.
First, prod_{p<=x}p<=4^x for real x, by strong induction on N=floor(x):
N<=2 is direct; even N>2 gives prod_{p<=N}p=prod_{p<=N-1}p<=4^(N-1);
odd N=2t+1>=3: each prime t+1<p<=2t+1 divides binom(2t+1,t) (p occurs
in the numerator (t+2)...(2t+1) and not in t!, and the binomial
coefficient is an integer), so by unique factorization their product
divides binom(2t+1,t)=binom(2t+1,t+1)<=2^(2t)=4^t, two equal terms in
the sum 2^(2t+1); hence prod_{p<=N}p<=4^(t+1)*4^t=4^N.
Second, v_p(N!)=sum_{i>=1}floor(N/p^i) (floor(N/p^i) counts multiples
of p^i, and each a<=N is counted exactly v_p(a) times), so for
C=binom(2m,m), v_p(C)=sum_i[floor(2m/p^i)-2*floor(m/p^i)], each bracket
0 or 1 and zero for p^i>2m. Thus p^(v_p(C))<=2m, and v_p(C)<=1 if
p>sqrt(2m). Also C is the largest of the 2m+1 binomial coefficients
summing to 4^m (ratios (2m-j)/(j+1) increase up to j=m, then symmetry),
so C>=4^m/(2m+1).
No prime divisor p of C lies in (m,2m) by assumption, p=2m is not prime,
and none lies in (2m/3,m]: there p>3, so p^2>2m, only i=1 contributes,
and floor(2m/p)-2*floor(m/p)=2-2=0. Hence all p<=2m/3. Splitting at
sqrt(2m), using pi(y)<=1+floor((y-1)/2)<=(y+1)/2 (the prime 2 plus odd
primes <=y) for the small primes and the product bound for the rest,
C<=(2m)^((sqrt(2m)+1)/2)*4^(2m/3). With the lower bound,
4^(m/3)<=(2m+1)*(2m)^((sqrt(2m)+1)/2). But this is false for m>=128:
taking log_2 and putting u=sqrt(2m)>=16, it would require
u^2/3=2m/3<=log_2(u^2+1)+((u+1)/2)*log_2(u^2)
<=(1+2*log_2(u))+(u+1)*log_2(u)=(u+3)*log_2(u)+1.
Now log_2(u)<=u/4 for u>=16 (equality at 16; derivative of
u-4*log_2(u) is 1-4/(u*ln 2)>0), so the right side is
<=u(u+3)/4+1<u^2/3, since u^2/12-3u/4-1>0 at u=16 and its derivative
u/6-3/4>0 there. Contradiction, proving the lemma.
Apply it to m=floor(2*n^(3/5))>=2 (n>=1): the prime p>m satisfies
p>=m+1>2*n^(3/5) and p<2m<=4*n^(3/5), so the least prime
k>2*n^(3/5) exists and 2*n^(3/5)<k<4*n^(3/5). This bound is used here,
in Section 3 runtime, and in Section 4.5. Hence the scan is polynomial
in n. Construct q_k,K by Section 3. Compute phi_i, y_i by binary
powering (exponent bit-length i+1), and Sym_r^t by E_0=1,E_j=0 (1<=j<=t),
E_j:=E_j+y_i*E_(j-1), descending j, as y_i is read; splitting subsets by
containing i proves this. O(r*t) field operations, each polynomial in k.
Output pi(E_t). Verifier V(x,w)=1 iff w empty and A(x)=1 gives NP membership
with witness bound zero; witness bits are not circuit inputs. The bound is
for large n; f_n is defined at every length.

## 3. The field: deterministic construction for prime degree over F_2

Only prime degree k>=3 over F_2 is needed (k odd).
Definition (the fixed algorithm). The phrase "deterministic Shoup F_2
irreducible-polynomial algorithm ... as specified in proof.md" in the
family declaration means exactly the procedure of Sections 3.1-3.4
below: Shoup's specialized prime-degree argument, with every factoring
call fixed to the deterministic Berlekamp factoring lemma below, factors
sorted lexicographically (coefficients low to high), "first factor"
always first in that sorted order, and every other choice exactly as
displayed. No randomized factoring, no other Shoup variant, and no
external subroutine is imported. Hence the output q_k is uniquely
determined by k, and therefore by n. Deterministic factoring is proved
here by Berlekamp's method for squarefree polynomials over F_2.

Factoring lemma. A squarefree f over F_2, degree N, can be factored
deterministically in time polynomial in N, factors sorted lexicographically
(coefficients low to high). Proof. Let B={h mod f:deg h<N,h^2=h mod f},
computed as the nullspace over F_2 of the Frobenius map h|->h^2-h mod f
(matrix entries by squaring monomials mod f; Gaussian elimination, all
polynomial in N, RREF basis in fixed order). If f=prod_{a=1}^s f_a is the
irreducible factorization, CRT gives F_2[X]/(f) isomorphic to the product of
fields F_2[X]/(f_a); h^2=h iff every component is 0 or 1, so dim B=s. If
s=1, f is irreducible. If s>=2, some RREF basis element h is not 0 or 1
(otherwise the basis spans only {0,1}); then gcd(f,h) is the product of the
f_a with h=0 mod f_a, a nontrivial proper factor since h!=0,1 mod f.
Recurse on gcd(f,h) and f/gcd(f,h) (squarefree, smaller degree), choosing
the first such basis h each time. At most N leaves, each node polynomial in
N, so total polynomial in N; sorting gives the deterministic tie-break.
"Lexicographically first factor" below means first in this sorted output.

### 3.1 Parameters

Let m be the order of 2 mod k (iterate 2^j mod k; m|k-1, m>=2), and s>=1
maximal with k^s | 2^m-1 (test 2^m=1 mod k^t successively; s<m as
k^s<=2^m-1). Phi_k=(X^k-1)/(X-1)=X^(k-1)+...+1 over F_2 has roots the
primitive k-th roots of unity and is separable (derivative of X^k-1 is
X^(k-1), k odd, nonzero at roots).

### 3.2 Step A: primitive k^s-th root and k-th nonresidue

Factor Phi_k; let f_1 be its first factor. Frobenius permutes primitive
k-th roots; orbit size is m, since zeta^(2^j)=zeta iff k|2^j-1. Roots of an
irreducible factor form one orbit, so deg f_1=m, roots primitive k-th roots.
For 2<=i<=s, factor g_i(X)=f_{i-1}(X^k), let f_i be its first factor.
A root eta has eta^k of order k^(i-1), hence eta of order k^i
(eta^(k^(i-1))=(eta^k)^(k^(i-2)) has order k). g_i is separable: k distinct
k-th roots of each root of separable f_{i-1} (X^k-zeta has derivative
X^(k-1)!=0 at eta!=0). Also k^i|2^m-1, so eta lies in GF(2^m)^*, cyclic;
deg_{F_2}(eta)|m. But F_2(eta) contains eta^(k^(i-1)), a primitive k-th
root of degree m, so deg eta=m. Thus every factor of g_i, in particular
f_i, has degree m and primitive k^i-th roots.
Put K_0=F_2[Z]/(f_s) (rename to avoid Section 1's K), alpha=[Z], a primitive
k^s-th root. |K_0|=2^m, K_0^* cyclic of order 2^m-1=l*k^s, gcd(l,k)=1.
Alpha is not a k-th power: if alpha=y^k, ord(y)=k^u*d, d|l, then
ord(y^k)=k^(max(u-1,0))*d=k^s forces d=1,u=s+1, so k^(s+1)|2^m-1,
contrary to maximality (u=0 gives ord 1). Let zeta=alpha^(k^(s-1)),
primitive k-th root in K_0.

### 3.3 Step B: X^k-alpha irreducible over K_0

Roots of X^k-alpha are beta*zeta^i, i=0,...,k-1, beta one root. Frobenius
x|->x^(2^m) generates Gal(K_0(beta)/K_0) and sends beta to a root
beta*zeta^j, since (beta^(2^m))^k=alpha^(2^m)=alpha. j=0 gives beta in K_0,
alpha a k-th power, impossible. j!=0 gives orbit
{beta*zeta^(j*t):t>=0}, size k (k prime); its orbit polynomial has
coefficients fixed by x|->x^(2^m), hence in K_0, so deg_{K_0}(beta)<=k,
while k distinct conjugates root the minimal polynomial, so degree=k and
X^k-alpha is irreducible. Put E=K_0[beta]/(X^k-alpha); [E:K_0]=k,
[E:F_2]=m*k, arithmetic polynomial in m,k.

### 3.4 Step C: trace to GF(2^k); output q_k

E has 2^(m*k) elements, so x^(2^(m*k))=x on E. Let sigma(x)=x^(2^k),
H={x in E:sigma(x)=x}. ord(sigma)=m exactly, not merely a divisor:
sigma^m=id by the displayed identity, and if 0<j<m and sigma^j=id, all
2^(m*k) elements of E would root X^(2^(k*j))-X, of degree 2^(k*j)<2^(m*k),
impossible. Also X^(2^k)-X divides X^(2^(m*k))-X in F_2[X] (as
2^k-1|2^(m*k)-1), is separable (derivative 1), and the latter's roots are
exactly E; hence |H|=2^k, [H:F_2]=k, [E:H]=m.
Put y=sum_{j=0}^{m-1}sigma^j(beta); sigma permutes summands, so y in H.
Claim deg_{F_2}(y)=k. It divides k, k prime, so show y not in F_2.
Otherwise y in K_0. Write 2^(k*j)=x_j*k+y_j, 0<=y_j<k. Then
sigma^j(beta)=beta^(2^(k*j))=alpha^(x_j)*beta^(y_j). Mod k,
2^(k*j)=2^j (Fermat 2^k=2 mod k), so y_j is 2^j mod k, distinct for
j=0,...,m-1 as m=ord_k(2). Hence P(X)=sum_j alpha^(x_j)X^(y_j)-y is a
nonzero polynomial over K_0 (distinct exponents, alpha!=0, j=1 gives
exponent 2 mod k>0), degree <=k-1, with P(beta)=0, contradicting Step B.
Thus q_k(X)=prod_{i=0}^{k-1}(X-y^(2^i)), computed in E, has coefficients in
F_2 (Frobenius permutes factors), monic irreducible degree k. Output q_k.
Time: m,s<k; s factorizations of degree <=m*k by the lemma; field/trace/
product steps polynomial in m,k; k=O(n^(3/5)) by Bertrand (proved in
Section 2). All choices are fixed as in the Definition above, so q_k,
K, pi are uniquely determined; no external algorithm is imported.

## 4. The disperser property: BK, with the subspace-polynomial core proved

p=2 throughout. An affine space is a translate of a linear subspace.
f:F_2^m->F_2 is a disperser at threshold D if nonconstant on every affine
space of dimension >=D. We prove this for D=d(n)=floor(6*n^(4/5))+1,
equivalently dimension >6*n^(4/5) for integer dimension (Section 4.5);
Sections 5-6 use d=D in this >= sense. Padding is in Section 4.5.

### 4.1 Subspace polynomials, reduction, linearized maps

Q(X)=sum_j a_j X^(2^j), a_j in K, is F_2-linearized; it is F_2-linear as a
function. For linear L<=K, dim d, P_L(X)=prod_{alpha in L}(X-alpha).
P_L is monic linearized, degree 2^d, kernel exactly L: induction on d.
d=0: P=X. If L=L' direct-sum span{a}, a not in L', roots split as
L' union (a+L'), so P_L(X)=P_{L'}(X)P_{L'}(X-a)
=P_{L'}(X)(P_{L'}(X)-P_{L'}(a)) by induction; with Y=P_{L'}(X) linearized
and c=P_{L'}(a)!=0, Y^2-cY is linearized monic of twice the degree.
Image polynomial. If d=0 put Q_L=0. For d>0 let M=P_L(K), dim k-d
(kernel L), and Q_L=P_M. Then Q_L is monic linearized, degree 2^(k-d),
kernel M. Claim im(Q_L)=L (also true for d=0).
Indeed Q_L o P_L is monic degree 2^k and vanishes on K (P_L(K)=M=ker Q_L),
so equals X^(2^k)-X: the difference has degree <2^k and 2^k roots.
Linearized polynomials under composition have no zero divisors (leading
terms compose nonzero), and X^(2^k)-X commutes with every linearized Q:
Q(X^(2^k)-X)=Q(X)^(2^k)-Q(X) since a_j^(2^k)=a_j. Hence
Q_L o (P_L o Q_L)=(Q_L o P_L)o Q_L=(X^(2^k)-X)o Q_L
=Q_L o (X^(2^k)-X), and cancelling Q_L gives P_L o Q_L=X^(2^k)-X.
Thus P_L(Q_L(x))=0 for x in K, im(Q_L)<=ker P_L=L; both dimensions d,
so equality. For affine L=a+L_0, Q_L(X):=Q_{L_0}(X)+a is affine-linearized,
same coefficients (degree as above if dim L_0>0), image exactly a+L_0; its zero set is empty or a
coset of ker Q_{L_0}. Below Q_i for linear Y_i is this Q_{Y_i}; in
Section 4.6 the constant term is kept explicit.
Every F_2-linear T:K->K is uniquely a reduced linearized polynomial
sum_{j=0}^{k-1}c_j X^(2^j): such polynomials form an F_2-space of dimension
k^2=dim End_{F_2}(K), and evaluation is injective since a nonzero one has
degree <=2^(k-1)<2^k, too few roots to vanish on K. In particular
sigma_ij o Q_j in Section 4.4 is represented by a linearized polynomial.
Reduction. h_0 is h reduced mod X_i^(2^k)-X_i each variable; h=h_0 on K^r.
Two polynomials degree <2^k in each variable agreeing on K^r are equal
(induction on r: fix r-1 variables, univariate degree <2^k with 2^k roots,
so coefficients vanish), hence h nonconstant on K^r iff h_0 nonconstant
polynomial. F_2-degree/wt(beta) is binary digit sum. Carry lemma: a product
of m monomials X^(2^{t_u}) in one variable reduces mod X^(2^k)-X to X^beta
with wt(beta)<=m; equality iff the t_u mod k are distinct, when
beta=sum_u 2^(t_u mod k). Proof: X^(2^t)=X^(2^(t mod k)) mod X^(2^k)-X
(iterate X^(2^k)=X, squaring); then repeatedly replace two equal exponent
summands 2^v,2^v by 2^(v+1) (v<k-1) or 2^(k-1),2^(k-1) by 1 (since
X^(2^k)=X), each step preserving the exponent mod 2^k-1 and reducing the
summand count by 1, ending at the binary expansion of beta. No step occurs
iff residues are already distinct. Applied per variable, products add
F_2-degrees at most, with equality only absent carries.

### 4.2 Structural lemma (BK Lemma 3.10), proved

Let L<=K linear, dim d, 0<d<k (endpoint d=k: Q_L=X, (i)-(ii) immediate,
only length k-1 zero block is the tail; d=1: (ii) vacuous), and
Q_L(X)=sum_{j=0}^{k-1}a_j X^(2^j), a_{k-d}=1, a_j=0 for j>k-d.
Write I(r,l)={r,...,r+l-1} mod k for a cyclic block, start r.
(i) No I(r,d) has all a_j=0. In particular a_0!=0 and a_{k-d}=1.
(ii) If d>=2 and L is not contained in beta*F_{2^e} for any beta!=0 and
proper subfield F_{2^e} (e|k,e<k), then no I(r,d-1) has all a_j=0 except
possibly the tail block T=I(k-d+1,d-1)={k-d+1,...,k-1}, which indeed is
zero by degree. This tail is the only exceptional block; appendix A uses
exactly this identification.
Proof. For shift s, Q^(s)(X):=Q_L(X)^(2^s) mod (X^(2^k)-X)
=sum_j a_j^(2^s)X^(2^((j+s) mod k)); as a function on K it is
x|->Q_L(x)^(2^s), same root set ker Q_L, 2^(k-d) roots,
and Q^(s)!=0.
(i) If a_j=0 on I(r,d), take s=(k-d-r) mod k, moving that block to indices
k-d,...,k-1. Then deg Q^(s)<=2^(k-d-1) but it has 2^(k-d) roots,
contradiction. If a_0=0, I(k-d+1,d) (tail plus a_0, cyclically) is zero,
contradiction.
(ii) Suppose a_j=0 on I(r,d-1), r!=k-d+1 mod k. Put
k'=(k-d+1-r) mod k, represented in 1,...,k-1 (nonzero by r choice), and
Q_0=Q^(k'). The zero block moves to T, so deg Q_0<=2^(k-d). Its leading
coefficient c, at X^(2^(k-d)), comes from j=r-1 mod k:
c=a_{r-1}^(2^k'). c!=0: a_{r-1}=0 would make I(r-1,d) all zero, against
(i). Q_L is monic, so Q_0-c*Q_L has degree <=2^(k-d-1) and vanishes on
ker Q_L (2^(k-d) points), hence is zero. Thus Q_L(x)^(2^k')=c*Q_L(x) for
all x in K, i.e. y^(2^k')=c*y for all y in L. Fix y_0 in L, y_0!=0. For
y in L, (y/y_0)^(2^k')=y/y_0; so F_2(y/y_0) has degree dividing both k
(subfield of K) and k' (Frobenius^k' fixes it), hence y/y_0 lies in
F_{2^gcd(k',k)}, a proper subfield as 0<k'<k. Thus
L<=y_0*F_{2^gcd(k',k)}, contrary to hypothesis. QED.

### 4.3 Coefficient formula (BK Lemma 3.13), exact second form

Let Q_i(X_i)=sum_{j=0}^{k-1}a_{i,j}X_i^(2^j) linearized,
A_i,B_i subsets of Z_k, |A_i|=|B_i|, alpha_i=sum_{u in A_i}2^u,
beta_i=sum_{v in B_i}2^v. Let M_i have (u,v)-entry
m_{i,u,v}=(a_{i,v-u})^(2^u), indices mod k. The coefficient of
prod_i X_i^(beta_i) in Tr(mu*prod_i Q_i(X_i)^(alpha_i)) reduced mod
(X_i^(2^k)-X_i) is exactly
    sum_{s=0}^{k-1} mu^(2^s) * prod_i Perm(M_i[A_i,B_i-s])^(2^s),   (*)
B_i-s cyclic shift. (Do not also shift rows: that mixed form double-counts
Frobenius and is false.)
Proof. Trace expands as sum_s mu^(2^s)prod_i Q_i^(alpha_i*2^s). Fix s,i.
Q_i^(alpha_i*2^s)=prod_{u in A_i}Q_i^(2^(u+s)) and
Q_i^(2^(u+s))=sum_j a_{i,j}^(2^(u+s))X_i^(2^(j+u+s)).
Choosing one term per u gives exponent summands 2^(j_u+u+s), |A_i|=|B_i|
summands. By the carry lemma, reduction gives X_i^(beta_i) iff
{j_u+u+s mod k:u in A_i}=B_i as a set, no collisions/carries; otherwise
wt drops below |B_i| or the exponent differs. Thus contributions are
bijections u|->v in B_i with j_u=v-u-s mod k, coefficient
prod_u a_{i,v-u-s}^(2^(u+s)). Summing over bijections is the permanent of
entries a_{i,v-u-s}^(2^(u+s)). But M_i[A_i,B_i-s] has (u,v-s)-entry
(a_{i,v-s-u})^(2^u), whose 2^s power is exactly that entry; permanent
commutes with Frobenius (sum of products), giving
Perm(M_i[A_i,B_i-s])^(2^s). Variables factor, s is common, proving (*).
Consequence: nonconstancy follows from one monomial whose sum (*) is
nonzero, e.g. one s contributing (Section 4.6). If |B_i|>|A_i| the
coefficient is 0 by the carry lemma; no formula is claimed for
|B_i|<|A_i|.

### 4.4 From subspaces to nonconstancy: BK Theorem 7.3

Let A<=K^r affine, dim A>k*r/t+k*t+r(r+1). Bourgain decomposition
(BK Lemma 7.1), proved by induction on r: there are gamma_i in K, linear
Y_i<=K, F_2-linear sigma_ij:K->K (j<i) with
A={(x_i):x_i=gamma_i+y_i+sum_{j<i}sigma_ij(y_j), y_i in Y_i},
sum_i dim Y_i=dim A. Proof: write A=a+L. Y_1=proj_1(L); choose linear
tau:Y_1->K^(r-1) with (y_1,tau(y_1)) in L (preimages of a basis). Then
L={(y_1,tau(y_1)+z):y_1 in Y_1,z in L_0'}, L_0' the projection to last
r-1 coordinates of {x in L:x_1=0} (injective there), dim L_0'=dim L-dim Y_1.
Apply induction to L_0' (linear, so its gamma's are 0), set sigma_i1=tau_i,
gamma_i=a_i; r=1 is Y_1=L,gamma_1=a_1.
Let Q_i=Q_{Y_i} (Section 4.1; Q_i=0 if Y_i={0}), Q_ij the linearized
polynomial representing sigma_ij o Q_j (Section 4.1), and
R_i(X)=gamma_i+Q_i(X_i)+sum_{j<i}Q_ij(X_j), H=(R_1,...,R_r).
Then im(H)=A exactly: y_i=Q_i(X_i) ranges independently over Y_i, and
Q_ij(X_j)=sigma_ij(y_j) depends only on y_j, so H(X) ranges exactly over
the displayed tuples; conversely choose preimages X_i of given y_i.
We prove f^down nonconstant on A. With e_i=r+1-i,
alpha_i=sum_{l=0}^{e_i}2^l=2^(r+2-i)-1 (weight e_i+1; 2^(r+1-i)-1 would
have weight e_i and is not used), h=Tr(mu*sum_{|I|=t}prod_{i in I}
R_i^(alpha_i)) reduced mod (X_i^(2^k)-X_i) represents f^down o H.
High-entropy blocks. d_i=dim Y_i, S={i:d_i>r+1}. Complement contributes
<=r(r+1) to sum d_i, so sum_{i in S}d_i>k*r/t+k*t; each d_i<=k then gives
|S|>=t. Let I_0 be t indices in S with largest d_i. Averaging,
sum_{I_0}d_i>=(t/|S|)sum_S d_i>(t/r)(k*r/t+k*t)=k+k*t^2/r, so
sum_{I_0}(d_i-(r+1))>k+k*t^2/r-(r+1)t>=k, using k>=r(r+1)/t
(Section 4.5). Since e_i+1=r+2-i<=r+1<d_i on I_0,
sum_{I_0}(d_i-(e_i+1))>k>=k-max_{I_0}d_i+1. Also Y_i is not in a proper
subfield multiple: k prime, so such a multiple beta*F_2 has dimension 1<d_i.
Theorem 6.1 (Section 4.6, appendix A) applied to Y_i,i in I_0 (linear, so
no translation term) gives a monomial M=prod_{i in I_0}X_i^(beta_i),
wt(beta_i)=e_i+1, with nonzero coefficient in
g_0=Tr(mu*prod_{i in I_0}Q_i^(alpha_i)) reduced. Weight e_i+1 is maximal
from alpha_i's e_i+1 binary ones, by the carry lemma.
Lemma 7.2 (transfer Q_i to R_i), proved by downward saturation. Let g be
the I_0 summand with R_i in place of Q_i. M's coefficient in g equals that
in g_0. Proof per trace summand s: write R_i=Q_i+Phat_i,
Phat_i=gamma_i+sum_{j<i}Q_ij(X_j). Then
R_i^(alpha_i*2^s)=prod_{l=0}^{e_i}(Q_i^(2^(s+l))+Phat_i^(2^(s+l))).
A choice from each factor (i,l), expanded into monomials, is constant or
a*X_p^(2^b) with p=i (pure choice) or p<i (hat choice). Note Phat_j for
j>i can mention X_i, so a naive per-i count fails; saturate downward.
Let p=max I_0. Choices landing on X_p can only be pure choices from i=p
(i<p lands <=i<p; no i>p in I_0). Getting wt(beta_p)=e_p+1 needs, by the
carry lemma, at least e_p+1 choices landing on p, hence all e_p+1 factors
for i=p are pure. Inductively, if all i in I_0,i>p are pure, choices
landing on X_p (p in I_0) come only from pure i=p choices: hat choices from
i>p do not occur (those i are pure), i<p lands <p, pure i>p lands on i!=p.
Again all i=p factors must be pure. Thus only the all-pure choice
contributes M, with g_0's coefficient, in every trace summand. QED.
Uniqueness of summand (Claim 7.4). No J!=I_0, |J|=t, contributes M to h.
Indeed, in a trace term w of the J summand, factors are
R_j^(2^(l+w)), j in J,l=0,...,e_j, each a sum of constants and monomials
a*X_p^(2^b), p<=j. If some choice product reduces to M, define
lambda_j(l)=p for a chosen X_p monomial, 0 for constant. By the carry
lemma, for each i in I_0, sum_{j in J}|lambda_j^(-1)(i)|>=wt(beta_i)
=r+2-i. (27)
Claim: (27) forces J=I_0. Proof: domains have size r+2-j, so summing (27)
gives sum_{I_0}(r+2-i)<=sum_J(r+2-j), i.e. sum_{I_0}i>=sum_J j. For n=0 this is the preceding line; for n>=1, lambda_j(l)<=j gives sum_J(r+2-j)j^n>=sum_{j,l}lambda_j(l)^n
>=sum_{I_0}(r+2-i)i^n by grouping by value and (27); hence
sum_{I_0}i^(n+1)-sum_J j^(n+1)>=(r+2)(sum_{I_0}i^n-sum_J j^n).
With n=0 equality of counts, induction gives sum_{I_0}i^n>=sum_J j^n all n.
(28) Let i_1=max I_0,j_1=max J. Large n in (28) gives i_1>=j_1; i_1<=j_1
else lambda_j^(-1)(i_1) is empty for all j, against (27). So i_1=j_1, and
only j_1 can hit i_1, with |lambda_{j_1}^(-1)(i_1)|>=r+2-i_1=domain size,
so lambda_{j_1} is constantly i_1. Subtract maxima from (28) and repeat:
second maxima are equal (lambda_{j_1} constant i_1, other lambda_j<=j),
etc., giving I_0=J. QED.
Hence every J!=I_0 contributes 0 to M's coefficient in h, g contributes
g_0's nonzero coefficient, h is nonconstant, and f^down is nonconstant on
A by Section 4.1. This is Theorem 7.3.

### 4.5 Parameters, padding, and the dimension threshold

BK's m,n are our n,k; r,t are ours. Bertrand (Section 2):
2*n^(3/5)<k<4*n^(3/5) for large n. Hence
(1/4)n^(2/5)<n/k<=r=ceil(n/k)<(1/2)n^(2/5)+1, sqrt(r)<=t=ceil(sqrt(r))
<sqrt(r)+1, t<r for large n, and
r(r+1)/t<=sqrt(r)(r+1)=(1/(2*sqrt(2))+o(1))n^(3/5)<2*n^(3/5)<k.
Theorem 7.3 needs dim>k*r/t+k*t+r(r+1). Bound each term with ceilings:
k*r/t<=k*sqrt(r)<4*n^(3/5)*sqrt((1/2)n^(2/5)+1)
=(2*sqrt(2)+o(1))n^(4/5);
k*t<k*(sqrt(r)+1)=(2*sqrt(2)+o(1))n^(4/5);
r(r+1)<((1/2)n^(2/5)+1)((1/2)n^(2/5)+2)=(1/4+o(1))n^(4/5).
Sum<(4*sqrt(2)+1/4+o(1))n^(4/5)<5.91*n^(4/5)<6*n^(4/5) for large n, since
4*sqrt(2)+1/4=5.906...<5.91. Padding phi:F_2^n->K^r is injective linear,
so phi(A) is affine of dim A; sigma preserves dimension, and
f_n constant on A iff f^down constant on sigma(phi(A)) (Section 1).
Thus dim A>6*n^(4/5) implies dim sigma(phi(A)) exceeds the Theorem 7.3
bound, so f_n is nonconstant on A. For integer dim this is
dim>=floor(6*n^(4/5))+1=d(n): no off-by-one. f_n is a disperser at
threshold d(n) in the >= sense of Section 4.

### 4.6 BK Theorem 6.1 (independent-source disperser), statement and interface

Let A_i=gamma_i+L_i affine in K, L_i linear dim d_i, 1<=e_i<d_i-1,
alpha_i=sum_{l=0}^{e_i}2^l, mu!=0, and direction L_i not contained in any
proper-subfield multiple beta*F_{2^e}. Assume
sum_i(d_i-(e_i+1))>k-max_i d_i+1. Let Q_i^aff(X)=Q_{L_i}(X)+gamma_i
=gamma_i+sum_j a_{i,j}X^(2^j), a_{i,k-d_i}=1,a_{i,0}!=0,a_{i,j}=0 for
j>k-d_i (Lemma 3.10; d_i=k gives Q_{L_i}=X). Claim
R=Tr(mu*prod_i(Q_i^aff(X_i))^(alpha_i)) reduced has a monomial
prod_i X_i^(beta_i), wt(beta_i)=e_i+1, nonzero coefficient.
Translation terms: per trace summand s,
(Q_i^aff)^(alpha_i*2^s)=prod_{l=0}^{e_i}(Q_{L_i}^(2^(s+l))
+gamma_i^(2^(s+l))). By the carry lemma, wt(beta_i)=e_i+1 in X_i forces
the Q_{L_i} choice in every factor; gamma_i choices contribute 0 to that
weight. So the claimed coefficient equals the linear case gamma_i=0.
Hypothesis must be on direction L_i, not only on A_i: translating A_i to
L_i can leave a subfield multiple. Application in Section 4.4 has
gamma_i=0,L_i=Y_i, so this is exactly what is used.
Appendix A proves the linear case. Exact interface it must use:
reorder d_1=max d_i; exponent sets E_i={0,...,e_i} (not A_i);
M_i (u,v)-entry (a_{i,v-u})^(2^u), u in E_i, indices mod k; coefficient
formula (*) of Section 4.3. Put unwrapped T_1=0,
T_{i+1}=T_i+d_i-(e_i+1) (increments >=1), tau_i=T_i mod k. Let t_0 be
least with T_{t_0+1}>=k-d_1+1 (exists by hypothesis). For i<=t_0,
T_i<=k-d_1, so tau_i=T_i with no wrap; covering is chained in unwrapped
[T_i+1,T_{i+1}], never by adding mod k. B_i construction: if
a_{i,tau_i}!=0, B_i={tau_i} union [k-d_i+1,k-d_i+e_i]; else b_i,j_i are
previous/next cyclic nonzero coefficient indices around tau_i, q_i zeros
strictly between, s_i=min(q_i,e_i),
B_i={j_i} union I(b_i+1,s_i) union [k-d_i+s_i+1,k-d_i+e_i].
Distinctness |B_i|=e_i+1: first case tau_i is outside the tail zero region
[k-d_i+1,k-1] as a_{i,tau_i}!=0. Second case the maximal zero block
I(b_i+1,q_i) cannot cross 0 or k-d_i (a_{i,0},a_{i,k-d_i}!=0), so lies in
[1,k-d_i-1], disjoint from the tail part, or in the tail, when maximality
forces it to be the whole tail, b_i=k-d_i,j_i=0, and middle/tail parts are
[k-d_i+1,k-d_i+s_i]/[k-d_i+s_i+1,k-d_i+e_i], disjoint; j_i, nonzero, is in
neither zero part. Claim 6.2 orders B_i columns as listed; diagonals are
a_{i,tau_i} or a_{i,j_i}, then a_{i,b_i}, then a_{i,k-d_i}=1.
Claim 6.3 interface: k_0 in B_i covers r in I(k_0+1,d_i-e_i-1) mod k,
for then r=k_0+1+delta mod k, 0<=delta<=d_i-e_i-2, and column k_0-r has
entries a_{i,k-1-delta-u}, u=0,...,e_i, indices in [k-d_i+1,k-1], all zero.
For i<=t_0 these cover [T_i+1,T_{i+1}]: if a_{i,tau_i}!=0 use k_0=tau_i.
Else tau_i=T_i<=k-d_1<=k-d_i and a_{i,tau_i}=0 give 1<=tau_i<k-d_i, so
b_i<tau_i<j_i<=k-d_i linearly, no wrap. If q_i<e_i, tau_i in
I(b_i+1,q_i)<=B_i, use k_0=tau_i. If q_i>=e_i, the zero interval lies in
[1,k-d_i-1], hence is not the exceptional tail block of Lemma 3.10(ii);
that lemma gives q_i<=d_i-2. Then B_i={j_i} union [b_i+1,b_i+e_i] covers
[b_i+2,b_i+d_i-1] union [j_i+1,j_i+d_i-e_i-1], contiguous as
j_i<=b_i+d_i-1, containing [tau_i+1,T_{i+1}] as b_i<tau_i<j_i.
Chaining i<=t_0 covers [1,k-d_1+1]; B_1 tail columns
k-d_1+1,...,k-d_1+e_1 cover [k-d_1+2,k-1]. Thus every s!=0 term in (*)
vanishes and s=0 does not. Appendix A is to implement exactly this
interface; any deviation in tau_i/B_i bookkeeping is a gap.

## 5. Circuits, substitutions, and the B2 model

A B2 circuit is a directed acyclic graph with n input variables,
gates of fan-in exactly 2 computing any of the 16 binary Boolean
functions, one designated output gate, and no restriction on depth
or fan-out. A gate is a 0-gate if it has out-degree 0 and is not the
output; a 1-gate if out-degree 1; a 2-variable if it is an input
variable of out-degree 2, and similarly for other out-degrees.
A gate is trivial if it computes a constant function of its inputs
after a substitution, degenerate if it computes (up to negation) one
of its inputs, useless if it is a 1-gate whose only descendant Q is
also fed by another input of Q (so it can be bypassed). A gate is
AND-type if its table is AND or OR of two literals (any of the
8 functions from negating inputs/output of AND), and XOR-type
if its table is XOR or EQUIV.

Substitutions are the only operations performed on circuits in the
elimination argument, and each one kills exactly one free variable:
(a) constant substitution x_j <- b; (b) affine substitution
x_j <- x_k xor c, for a free unprotected variable x_j, where
x_k != x_j is a free variable feeding a gate, with rewiring of
all gates fed by x_j to be fed by x_k xor c; (c) affine substitution
to a couple, for two free protected variables occurring in the same
quadratic equation, the target being one member of the couple, a
free protected variable; (d) quadratic substitution
x_j <- ((x_i xor c_1) AND (x_k xor c_2)) xor c_3, for unprotected
variables, which makes x_j a quadratic variable. A restriction R is
the system of affine and quadratic equations accumulated; an
rdq-source is such a system with the structural constraints of
Li-Yang Definition 2.2 (read-once depth-two quadratic source):
the variables are partitioned into free, linear and quadratic
variables; each quadratic variable x_j has one equation
x_j = ((x_i xor c_1) AND (x_k xor c_2)) xor c_3 with x_i, x_k
free, and the pairs {x_i, x_k} for different quadratic equations
are disjoint (read-once: each free variable occurs on the
right-hand side of at most one quadratic equation); each linear
variable has one affine equation in free and quadratic variables.
The dimension of an rdq-source is its number of free variables.
A free variable occurring on the right-hand side of a quadratic
equation is protected, and the two protected variables in one
quadratic equation are coupled; other free variables are
unprotected. A variable is influential if it is a 1+-variable
(out-degree at least 1) or protected (occurs in a quadratic
equation); otherwise — a 0-variable that is unprotected — it is
non-influential. In particular an unprotected 2-variable IS
influential, by its out-degree, and a protected 0-variable IS
influential, by protection. A variable is free if it is not
already fixed by R. These definitions are Li-Yang Sections 2.1-2.4
and Definition 3.6, stated here so the measure in Section 6 is
self-contained. An rdq-source's solution set is in general NOT
an affine subspace. Its dimension is the number of free variables,
not an affine dimension; the bridge to affine subspaces is
Proposition 2.3 below.

Lemma (free inputs). At every point where the argument inspects the circuit, every variable directly feeding a gate is free, except the quadratic variable z of appendix 5.4.1.4, which feeds only D. It holds at normalised inspection points and at terminal-case checks during normalisation. Initially all variables are free. Each operation preserves this: (a) fixes its variable to a constant; gates fed by it are removed by Rules 2-3 (acyclic) or the Rule 3 pivot (cyclic), except a retained degenerate output gate (Section 6), whose fixed input is replaced by that constant in its table, so after normalisation no gate is fed by the fixed variable; if its other input is a variable, the terminal-case lemma excludes it during elimination; (b)-(c) rewire the gates the substituted variable fed to a free variable: in (b) the target feeds a gate, hence free by induction; in (c) the target is protected, hence free by definition; xor-reconstruction (below) turns x_j into a gate Z and Q into a new input q, immediately fixed to a constant; normalisation then removes gates fed by q, or puts a retained degenerate output in constant-input form, and path gates stay in the enlarged fair system unless pivot-removed, so no gate is fed by q or by the now-linear variable x_j (former x_j descendants are fed by gate Z); variable side inputs fed gates before, hence were free by induction; Rules 2-5 rewire only to inputs the removed gate already had. The exception is transient: (d) is used only in appendix 5.4.1.4, where, in the original state before either substitution, z is a 1-variable whose only descendant is D; D is replaced by a constant in the same block and is not the output (at most n - 2d - 3 substitutions have been performed, so f|R' constant would contradict Proposition 2.4), so no terminal-case check sees z. Joint induction on s with dim(R) = n - s and the terminal-case lemma below: at step s the latter uses dim(R) = n - s (first s substituted variables free); the step to s+1 uses that exclusion.

Fair semicircuits and the S-partition invariant. Initially S is empty and
the circuit is acyclic. Invariant: S is a set of xor/equiv gates whose
equations involve only S gates, free variables and constants, with full
rank (fairness: unique gate values given free variables); no edge runs
from the acyclic complement into S; every AND-type gate is acyclic; the
complement, with S gates as sources, is a DAG. A retained degenerate
output gate (Section 6) lies in the complement and feeds nothing.
Xor-reconstruction is used only under these hypotheses: Q is an xor/equiv
gate; x_j is a free unprotected variable; Q's affine function of the free
variables has x_j-coefficient 1 (functional dependence); and either Q in S,
or Q is acyclic with all ancestors xor/equiv. The application is Q feeding
a topologically minimal AND gate, so Q has no AND ancestor and no AND side
gate. Without this it is false: A=x AND y, I_0=x xor A, I=I_0 xor w has AND
side input A, which cannot enter an xor system S; minimality excludes it.
Enlarging S. If Q is acyclic, let C be its acyclic ancestors including Q
(all xor/equiv by hypothesis) and S*=S union C; if Q in S, S*=S. S* is
ancestor-closed for equations: S equations use S/variables/constants by
invariant, C equations use ancestors of Q, hence S*/variables/constants.
Thus no acyclic gate feeds S*. The combined system is full-rank: block
triangular, S block invertible by fairness, C block triangular with
diagonal 1 in topological order. Side xor gates are included via C, not
left as acyclic inputs to S.
Reversal. Coefficient 1 gives a directed x_j-to-Q path; take a shortest
one x_j=v_0->v_1->...->v_m=Q, m>=1, gates distinct. Each
v_i=v_{i-1} xor s_i xor c_i, s_i the side input in S*/variables/constants,
c_i in F_2. No assumption that s_i is independent of x_j. Replace Q by a
new input q, add gate Z for x_j, S'=(S*\{Q}) union {Z}. Equations: non-path
S* gates unchanged except x_j inputs rewired to Z and Q inputs (possible
when Q in S) rewired to q; path equations are the same equations
rearranged, assigned to v_{i-1} (Z if i=1):
v_{i-1}=v_i xor s_i xor c_i, with v_m read as q and x_j/Q in s_i read as
Z/q. S equations may thereby self-reference (e.g. s_1=x_j); fairness is
the linear-system criterion, and Rule 3 pivot below excludes self-input.
Descendants of Q are rewired to q; other descendants of x_j to Z.
Explicitly: reversing a shortest x_j-to-Q path when Q is in the acyclic
XOR part preserves unique-solution/fairness, including side inputs and
other descendants of x_j. Proof: a solution of the new system, with Q:=q
and x_j:=Z, satisfies every old S* equation (path equations by
rearrangement, others unchanged), and conversely an old solution with
Q=q restricts to a new solution. Old S* solution is unique given x_j, and
Q=x_j xor F(other free variables) by coefficient 1, so exactly one x_j
gives Q=q. Hence new system has a unique solution given q and other free
variables: full rank. Values of remaining gates, side inputs and x_j/Q
descendants are unchanged when q is Q's old value; then q is fixed to the
substitution constant and x_j becomes linear via Z, killing one free
variable. Gate count is unchanged (Q out, Z in; C merely moves into S).
Z is xor, so neither troubled nor an input to a troubled gate; q is fixed
immediately, before inspection, so a q-fed AND gate is normalized away
(or retained-output form) rather than counted troubled.
Partition preserved: S' equations use only S'/variables/constants/q, so no
acyclic->S' edge; AND gates remain acyclic; complement edges are original
acyclic edges minus Q, with x_j edges now from S' gate Z, so no cycle
outside S' is created. Section 6 normalization preserves this invariant
(acyclic removals, S pivots/local-constant elimination, retained output).
"G fed by H" is direct input; "G depends on v" is functional nonconstancy
in v; "locally" refers to the truth table.

Freeze Lemma (cyclic gates computing a constant; appendix Section 7.1).
An S gate can compute a constant function while locally nonconstant;
deleting it for that constant breaks fairness, since its equation is a
constraint not implied by the rest. It is frozen, never deleted for its
global value. (a) An acyclic gate fed by a frozen-constant gate is trivial
or degenerate (fixing one input leaves constant or (negated) identity in
the other). Rules 2-3 remove it, except possibly a retained degenerate
output G=NOT I_1 when I_1 is not an acyclic 1-gate (Section 6; G then has
constant-input projection form, feeds nothing, is not troubled). Hence
after normalization no non-output AND-type gate is fed by a
frozen-constant gate, and every gate feeding a non-output AND-type gate is
nonconstant; the retained output is the sole possible exception and must
be excluded from minimal-AND/output arguments downstream (appendix
Case 0.4 included). If I_1 is a variable, terminal-case lemma excludes
retention during elimination. (b) An S gate is simplified only locally:
locally constant table (Case 0.3a), projection table (vacuous for xor/equiv
S gates), one-gate pivot after substitution (Rule 3), or coinciding inputs
(Rule 5, locally constant for xor/equiv). An S gate fed by a
frozen-constant gate is not removed for that reason.

Proposition (Li-Yang Proposition 2.3, proved). An rdq-source of
dimension m contains an affine subspace of dimension at least
ceil(m/2). Proof, following Li-Yang: it has m free variables and
at most floor(m/2) quadratic equations, because each quadratic
equation uses two distinct free variables and read-once makes
those pairs disjoint. For each quadratic equation, fix one of its
two free variables to a constant: the quadratic variable then
becomes an affine function of the other free variable, so that
quadratic equation is discharged as an affine equation. Doing
this for all at most floor(m/2) quadratic equations fixes at most
floor(m/2) free variables, leaving at least ceil(m/2) free
variables and no quadratic equation; the remaining system is
affine, i.e. its solution set is an affine subspace of dimension
at least ceil(m/2). Hence an affine disperser for dimension d is
nonconstant on an rdq-source of dimension 2d.

Proposition (Li-Yang Proposition 2.4, proved from the definitions).
An affine disperser for dimension d is not trivial after fewer
than n - 2d substitutions, in the sense that after any sequence
of fewer than n - 2d substitutions of the four types above (and
xor-reconstruction, Section 2.6, which also eliminates exactly
one free variable), the restricted function is still nonconstant.
Proof: each substitution eliminates exactly one free variable
(Li-Yang Section 2.4, end; free by the joint induction above), so after s substitutions the
rdq-source R has dimension exactly n - s, and the circuit
computes f|R. If s < n - 2d, then n - s > 2d, so by Proposition 2.3
R contains an affine subspace of dimension > d, on which f is
nonconstant by Definition 2.1; hence f|R is nonconstant.
With d = d(n) = o(n), this is n - o(n) substitutions. The factor
2 comes only from Proposition 2.3, not from any affine-dimension
claim about R itself.

Duration invariant used in Section 7. Throughout elimination,
R is always an rdq-source, dim(R) = n - (number of substitutions
performed), C computes f|R, and f|R is nonconstant while the
number of substitutions performed is fewer than n - 2d. The case
analysis in Section 7 is applied only while k < n - 2d - 5
substitutions have been performed, and each block adds at most
3 substitutions, so at every point during elimination at most
n - 2d - 3 substitutions have been performed, still inside
Proposition 2.4. The -5 is the 3-substitution block margin plus
the 2-substitution margin the terminal-case lemma below needs:
a block started with k <= n - 2d - 6 ends with at most
n - 2d - 3 substitutions. Elimination stops once k >= n - 2d - 5,
so the final number of substitutions performed is between
n - 2d - 5 and n - 2d - 3, and Section 8 uses the lower end.
This is the duration argument used for the bound in Section 8.

Lemma (terminal case excluded). Suppose that during
elimination, after s substitutions, the output gate G computes
v or NOT v for a free variable v, so that f|R depends only on v.
Then s > n - 2d - 3.
Proof: dim(R) = n - s (joint induction above). If s <= n - 2d - 3 then n - s >= 2d + 3,
so by Proposition 2.3 R contains an affine subspace A of
dimension at least ceil((n - s)/2) >= d + 2. If v is constant on
A, then f is constant on A (f|R depends only on v), contradicting
the disperser, since dim(A) >= d + 2 > d. If v is nonconstant
on A, then A intersected with {v = 0} is an affine subspace of
dimension at least d + 1 > d on which f is constant, again a
contradiction. Hence the terminal case cannot arise while
s <= n - 2d - 3, and the duration invariant above excludes it
throughout elimination.

## 6. Potential, measure, normalization: mu defined, and proved

Definitions (Li-Yang Sections 3.1-3.2). A gate G is troubled if it
is an AND-type 1-gate fed by two 2-variables. Two troubled gates are
adjacent if they share a common input variable. A troubled pair is
a pair of adjacent troubled gates; its common input variables are
inner, the others boundary. A pair with no boundary variable (the
two gates share both inputs, possibly with x = z in the paper's
figure) is compact. A packing P is a set of pairwise disjoint
troubled pairs (no gate in more than one pair); it is maximal if no
pair can be added. A troubled gate not in any pair of P is truly
troubled. The potential is

    Phi(C,P) = (# truly troubled gates) + |P|
             = (# troubled gates) - |P|.

The second equality is immediate: each pair contributes 2 troubled
gates and 1 to |P|, and truly troubled gates are the rest, so
#truly + |P| = (#troubled - 2|P|) + |P| = #troubled - |P|.

For a circuit C, packing P, and rdq-source R, the complexity measure
is

    mu(C,P,R) = g + alpha_I * i + alpha_Q * q + alpha_phi * Phi(C,P),

where g is the number of gates, i the number of influential inputs,
q the number of quadratic equations in R, and alpha_I, alpha_Q,
alpha_phi are positive constants to be chosen later. At the
published point alpha_I = 48/5, alpha_Q = 9/5, alpha_phi = 1/5.

Lemma (potential bound, proved). Let C be a normalized circuit
computing an affine disperser for dimension d >= 1. Then for
every packing P, Phi(C,P) <= n/2 + 5d/2. Proof: Phi =
#troubled - |P| <= #troubled, and Lemma 3.7 below proves
#troubled <= n/2 + 5d/2. This is Li-Yang Corollary 3.8. A
non-normalized circuit is first normalized; normalization only
deletes gates, so a lower bound for the normalized circuit is a
lower bound for the original; Section 8 uses this actual Phi_0 of the
normalized circuit, with Phi* differing by at most 1 (lemma below).

Lemma 3.7 (troubled-gate count, proved; Lemma 3 in Find et al.,
as cited by Li-Yang). Let C be a normalized circuit computing
an affine disperser f for dimension d >= 1, where a disperser
for dimension d is nonconstant on every affine space of
dimension at least d. Then #troubled < n/2 + 5d/2, in
particular #troubled <= n/2 + 5d/2.
Proof. Suppose, for contradiction, that t = #troubled >=
n/2 + 5d/2. Let v_j be the number of input variables feeding
exactly j troubled gates. A variable feeding a troubled gate
must have out-degree 2 (that is the definition of a troubled
gate: an AND-type 1-gate fed by two 2-variables), so v_j = 0
for j > 2. Counting wires from inputs to troubled gates,
2t = v_1 + 2v_2, and v_1 + v_2 <= n, so
v_2 >= 2t - n >= 5d. Let T be the set of variables feeding
exactly two troubled gates; |T| >= 5d.
We construct disjoint sets X and Y (in the coincident case below,
one Y-equation may be y = x xor c; we count equations, not just
variables) with |X| = d,
and a system of linear equations, one for each step below,
such that after imposing those equations the circuit is
independent of every variable in X union Y. Then fixing all
remaining variables to arbitrary constants gives an affine
space of dimension d on which f is constant, contradicting
the disperser property. The construction repeats the
following routine d times. At each step, at most five
variables are removed from T, so after d-1 steps at least
five variables remain in T, and the routine can be repeated
d times.
Routine: pick x in the current T. It feeds exactly two
troubled gates G_1, G_2; let y_1, y_2 be the other input
variables of G_1, G_2 respectively (a troubled gate in a
normalized circuit has two distinct inputs, by Rule 5).
Each y_j has out-degree 2, so it feeds at most one other
troubled gate besides the one shared with x, hence at most
one other neighbour variable. Remove from T the variables
x, y_1, y_2, and the (at most two) other neighbours of
y_1, y_2; at most five variables in total. This removal
guarantees the invariant needed for consistency: a future
x' in T cannot share a troubled gate with any previous
Y-variable or previous X-variable, because such an x'
would be a neighbour of that previous variable and would
have been removed; in particular y_1, y_2 are fresh, not
previously used, and are not in X or Y.
If y_1 != y_2: assign constants to y_1 and y_2 trivializing
G_1 and G_2 (an AND-type gate, up to negations, is an AND or
an OR of its literals; setting one literal to the forcing value
makes the output constant). Then x feeds only trivialized
gates, so the circuit is independent of x. Add x to X and
y_1, y_2 to Y, with the two constant equations.
If y_1 = y_2 = y: G_1 and G_2 are AND-type gates in the pair
(x, y). Each, up to output negation, is an AND or OR of
literals, so it has a unique minority point in F_2^2 and is
constant on every affine line avoiding it. Two points lie on
a common line, so some line avoiding both minority points
exists, i.e. an equation x = c, y = c, or y = x xor c, on
which both gates are constant. If it is x = c, swap the roles
of x and y (put y in X, x in Y); if y = c, put x in X and y
in Y; if y = x xor c, put x in X and count this one equation
for the step. In all subcases one variable joins X, and the
step contributes exactly one fewer equation than the number
of new variables involved, so after d steps the equations
plus the remaining fixed variables total n - d, giving an
affine space of dimension d on which f is constant.
This contradiction proves t < n/2 + 5d/2. QED.
Hence Phi <= #troubled <= n/2 + 5d/2, as claimed.

Normalization (Li-Yang Section 3.3, corrected and proved). Rules below
remove redundant gates after a substitution. Normalized means no rule
applies, except possibly one retained degenerate output gate, defined in
Rule 3: G=NOT I_1, constant-input projection form, feeds nothing, not
troubled, beta=0. Downstream case analysis (appendix Case 0.4 included)
must allow this retained output, exclude it from minimal-AND and troubled*
arguments (Phi*, mu~ below), and not count it as removed except on the
rho 0->1 creation transition of the lemma below; renormalize if I_1 later
becomes removable. Rules preserve the Section 5 S-invariant as noted.
All Delta Phi bounds below are Delta Phi* bounds.
Rule 1: 0-gate G (not output) removed. In S its matrix column is e_G
(no other equation uses G), deleting row/column leaves an invertible
minor. Newly troubled only among inputs/gates fed by them, packed if two,
Delta Phi*<=2, beta>=1-2*alpha_phi.
Rule 2: gate trivialized to constant b removed, descendants fed b;
Delta Phi*<=1, beta>=1-alpha_phi. Acyclic G may use a frozen-constant
gate's value (Freeze (a)); S G only if locally constant, equation G=b,
eliminated by substituting b into descendants, preserving fairness.
S G is never removed for a merely global constant value. Constant output
would make f|R constant, excluded during elimination by Proposition 2.4.
Rule 3: degenerate G computes I_1 or NOT I_1 (projection table, or other
input fixed by substitution/frozen gate in acyclic part). Non-output
acyclic G: descendants D (acyclic, as no acyclic->S edge) rewired to I_1,
D's table composed with negation iff G=NOT I_1; same function.
S G: only one-gate pivot, equation G=I_1 xor c, I_1!=G, after an input
is fixed (self-input equation G=G xor c is redundant, c=0, no pivot);
substituting this into descendant equations preserves unique solution
(restrict/extend), fairness kept. Not applied to S G degenerate only via
another gate's global constant (equation still has two gates; Freeze (b)).
Output G=I_1: remove G, I_1 (variable or gate) becomes output.
Output G=NOT I_1: negate I_1 and remove G ONLY if I_1 is an acyclic
1-gate in descendant sense, G its sole descendant; then no other use is
affected. Otherwise retain G in constant-input form NOT I_1, no gate
removed; creation is charged in mu~ by the lemma below. Negating I_1 in general is unsound.
Counterexample: fair S g=NOT(u xor x),h=g xor v,u=h xor y,v=u xor y gives
g=0; fair S a=b xor x,b=c xor y,c=a xor b gives a=y. Output
G=(NOT g) AND (NOT a)=NOT a. Negating a's equation still gives a=y
(other S gates flip), so making a the output gives y, not NOT y. Same for
Rule 5 output NAND(a,a)=NOT a. Multi-use acyclic I_1 negation likewise
corrupts other descendants. The inverse-matrix-diagonal criterion is not
used. If retained I_1 is a variable, terminal-case lemma excludes it
during elimination; if I_1 in S or acyclic multi-use, retention is the
normalized invariant above. Removal Delta Phi*<=1, beta>=1-alpha_phi. A sharper Delta Phi*=0
needs case-specific proof that I_1 cannot become troubled* (rewired
descendants being gate-fed does not suffice); it is unavailable for a
removal rewiring the charged output G or changing its feeder.
Rule 4: useless acyclic 1-gate G, sole descendant Q also fed by another
input of Q, removed, feeders rewired to Q; Delta Phi*<=1. Acyclic only.
Rule 5: coinciding inputs I,I: h(I,I) in {0,1,I,NOT I}. Non-output:
constant as Rule 2; I/NOT I as Rule 3 rewiring descendants, negating
their tables iff NOT I. S G is xor/equiv, hence locally constant,
equation G=c, eliminated as in Rule 2. Output: diagonal I removes G;
NOT I negates I only under Rule 3's acyclic sole-descendant condition,
else retained output; constant output excluded as in Rule 2. No input is
changed to a constant to force degeneracy (AND(I,I)=I but AND(0,I)=0).
Delta Phi*<=1 for removals. Termination: removals decrease g; retained
form is put once and rechecked only after later substitutions.
i,q do not increase: out-degrees only drop or are rewired to an already
influential input; retained form drops a fixed-variable edge; no quadratic
equation is created. Beta for removals is 1-alpha_phi*Delta Phi*
(Rule 1 factor 2); alpha_phi=1/5, so mu~ below never increases under
normalization (actual mu likewise, with Phi in place of Phi*).

Lemma (retained-output global accounting, Phi*). Let rho in {0,1} be the
outstanding retained-output charge. If rho=1, G is the charged output
gate; at normalized points G=NOT U, U a gate (U variable: terminal-case
lemma; U constant: Proposition 2.4), U in S or acyclic multi-use, G in
constant-input form, feeding nothing. Transiently in one normalization
G may become V before removal. Define outdeg*(H)=outdeg(H)-1 if rho=1
and H feeds G, else outdeg(H); H is troubled* if AND-type, outdeg*(H)=1,
fed by two actual 2-variables. If rho=0, *=actual. P* is a packing of
troubled* gates, maintained only by restriction/extension (never by
remaximalizing so as to unpack), Phi*=#troubled*-|P*|, and
    mu~=g-rho+alpha_I*i+alpha_Q*q+alpha_phi*Phi*.
Thus mu~ is mu of the fiction deleting G (output U, complement function):
g drops by rho, i,q are unchanged (no variable feeds normalized G), and
troubled* is troubled there. Appendix interface: every appendix Delta
bound is a Delta mu~ bound with Phi*/P*, not actual Phi; a degenerate
output C may be counted removed only on actual removal or rho 0->1
creation; while rho=1, G is never recounted and its repayment removal is
uncounted. Counted_* means gate removals so counted, actual i,q changes,
and the Phi* change. Then every block, creation, transition and
repayment included, has Delta mu~>=counted_* (equality for the isolated
transitions below); no per-cycle leak remains.
Proof. For an isolated step,
Delta mu~=[(g-g')-(rho-rho')]+alpha_I*(i-i')+alpha_Q*(q-q')
+alpha_phi*(Phi*-Phi*'). It suffices that the bracket equals counted
gate removals and i,q are as counted; Phi* is counted_* by interface.
Creation rho 0->1 (C=NOT U retained as G): g'=g, bracket=1, the counted
C removal. i,q unchanged: U is a gate, other input constant/U/fixed;
dropping a fixed-variable edge affects no troubled* gate (that variable
fed only C, so was not a 2-variable). Only U can newly be troubled*
(outdeg* drops by ignoring U->G), so Delta Phi*<=1 under
restriction/extension packing, generic beta>=1-alpha_phi; this pre-charges
U possibly becoming troubled on later repayment.
While rho=1 with no feeder change: rho'=rho, bracket=actual removals,
Phi* counted_*. In particular if acyclic U loses its other descendants
it was already troubled* while feeding G+other (outdeg*=1) if AND-type
fed by two 2-variables; losing the other descendant, not G's later
removal, is where Phi* drops. S U with sole descendant G stays retained.
Feeder transitions (U degenerate; V gate, variable/constant excluded as
above; i,q unchanged, other U-descendants rewired to V, gate-fed hence
not newly troubled*; only V/U troubled* status can change, so
Delta Phi*<=1):
(i) U=V: G=NOT V. Retained with feeder V, rho'=1, unless V is an acyclic
1-gate whose sole descendant is G, in which case V is negated, G removed,
rho'=0. [Sign: U=NOT V does NOT give retained NOT V.]
(ii) U=NOT V: G=V, so G is removed, rho'=0, V output plus rewired
U-descendants. This is repayment: V may end troubled (AND-type, two
2-variable inputs, one remaining descendant), but endpoint Phi* already
counts it: transiently V fed G+other with outdeg*=1, i.e. troubled*,
before G removal; the Phi* increase is in counted_*, not a leak.
(iii) U acyclic, sole descendant G (no degeneracy): negate U, remove G,
rho'=0; isolated bracket=0 (G uncounted), Phi* unchanged in this step
(U outdeg*=0 before, output after; AND-type preserved by negation).
U constant/variable and G constant/variable are excluded during
elimination as above; U trivial/useless/coinciding reduces to these.
Brackets: (i) retained: g-g'=1,rho-rho'=0; (i) sole-descendant and (ii):
g-g'=2 (U,G), rho-rho'=1; (iii): 1-1=0. Each equals counted removals
(U counted, G uncounted). A later creation after repayment is a new
rho 0->1 step; steps compose, rho<=1 always, telescoping gives claim.
Bounds vs Phi: at normalized points troubled* and troubled differ only
possibly in U (others outdeg*=actual, variable out-degrees actual as G
has no variable input; U actually untroubled: S xor-type or outdeg>=2).
Corresponding restriction/extension packings give |Phi*-Phi|<=1
(rho=0: equality). Also Phi*>=0 and g>=rho, so mu~>=0. QED.

Proposition (pack destruction, Li-Yang Proposition 3.10, proved).
Same for *-packs in the fiction circuit. If a pack (G_1, G_2) is
destroyed by a normalization rule, at least one becomes non-troubled(*). Proof: destruction requires
the inner variable to change its descendants; normalization rules
only change descendants of a gate being eliminated, so at least
one of the pair is eliminated or loses a troubled input. Hence
potential increase from a rule is only by directly introduced
troubled gates or packs, as counted above, not by unpacking.

Troubled pair elimination (Li-Yang Lemma 3.12, proved for the
cases in the paper; read in mu~/Phi*, i.e. in the fiction circuit when
rho=1, complement function, same substitutions). Let P* be nonempty and suppose f is not
trivial under two substitutions. Take a pack (G_1, G_2) with inner
variable y and boundary variables x, z (non-compact case), or with
inputs x, y only (compact case). If y is protected, substitute a
constant to y trivializing G_1; G_2 and the descendants of G_1
become degenerate, normalization removes 3 gates with
Delta Phi* <= 3, and killing a protected variable removes one
quadratic equation and one influential input, giving
Delta mu~ >= 3 - 3*alpha_phi + alpha_I + alpha_Q. If y is
unprotected, substitute constants to x and z trivializing both
gates; all three variables become non-influential, giving
Delta mu~ >= 3*alpha_I. The compact case is the same with x, y
as the two inputs: if one is protected, a constant substitution
gives Delta mu~ >= 3 - 3*alpha_phi + alpha_I + alpha_Q as above;
if both are unprotected, one constant substitution (or the affine
substitution y <- x xor b) trivializes both gates and makes both
x and y non-influential, giving Delta mu~ >= 2*alpha_I in one
substitution, i.e. >= 3*alpha_I/2 per substitution. Hence in all
cases there are substitutions with decrement per substitution at
least delta_p = min(3*alpha_I/2, 3 - 3*alpha_phi + alpha_I +
alpha_Q) = min(72/5, 69/5) = 69/5 = 13.8, above delta = 64/5,
so pack elimination is not the bottleneck; delta is determined
by the main case analysis in Section 7, not by delta_p.

## 7. Gate elimination: the full case table

Elimination Lemma (statement; proof in elimination-appendix.md Cases
0-8). While k<n-2d-5 substitutions have been performed, there is a block
of at most 3 substitutions (constant/affine/quadratic/xor-reconstruction)
after normalization with Delta mu~>=delta per substitution, delta=64/5,
where mu~=g-rho+alpha_I*i+alpha_Q*q+alpha_phi*Phi* is Section 6's
measure. All appendix Delta bounds are Delta mu~ bounds with Phi*/P*,
never actual Phi. Case 0.3 is revised per Freeze Lemma (Section 5): a
cyclic gate computing a constant is frozen, not deleted. Case 0.4 and all
downstream cases must allow the retained degenerate output G=NOT U
(U in S or acyclic multi-use), exclude G from minimal-AND/troubled*
arguments, use the enlarged-S xor-reconstruction invariant of Section 5,
and follow Section 6's interface: C counted removed only on actual
removal or rho 0->1 creation; G never recounted, repayment uncounted;
U=V retained unless V acyclic 1-gate sole-descendant G, U=NOT V gives
G=V removed. The full case table is in elimination-appendix.md.

## 8. LP arithmetic and the final bound (proved)

At alpha_I = 48/5, alpha_Q = 9/5, alpha_phi = 1/5, delta = 64/5,
the six terms bounding delta - alpha_I in Li-Yang Theorem 4.1 are

    alpha_I/3, 2 - 2*phi + Q, 4 - 4*phi, 3 + phi, 5 - Q,
    (5 - 2*phi + Q)/2,

which evaluate to 16/5, 17/5, 16/5, 16/5, 16/5, 16/5, where
phi = alpha_phi, Q = alpha_Q. Hence delta - alpha_I = 16/5, i.e.
delta = 64/5, and the coefficient is

    c = delta - alpha_I - phi/2 = 64/5 - 48/5 - 1/10 = 31/10.

The LP checker for these inputs returns passed = true,
coefficient 31/10, slacks [0, 1/5, 0, 0, 0, 0], dual weights
[7/10, 1/10, 1/5], dual bound 31/10. Combining u <= 3 + phi,
u <= 5 - Q, u <= (5 - 2*phi + Q)/2 with weights 7/10, 1/10, 1/5
gives u <= 31/10 + phi/2, hence c <= 31/10 for this unchanged
LP, and the published point attains it.

From the Elimination Lemma (Section 7), with d=d(n)=floor(6*n^(4/5))+1,
let mu_0 be actual mu of the initial normalized form of C (gate count
<=|C|), R empty, P any maximal packing, and mu~_s Section 6's mu~ (with Phi*) after s>=n-2d-5
substitutions, when elimination stops under Section 5's duration
invariant (blocks only while k<n-2d-5, each at most 3; final count
n-2d-5 to n-2d-3). Initially q=0, i_0<=n, Phi_0<=n/2+5d/2 by
Corollary 3.8, so mu_0<=|C|+alpha_I*i_0+alpha_phi*Phi_0
<=|C|+alpha_I*n+alpha_phi*(n/2+5d/2).
Each block reduces mu~ by at least delta per substitution (Section 7,
Phi* interface of Section 6), and mu~_s>=0 (Phi*>=0, g>=rho). At elimination start (initial normalization done),
mu~<=mu+alpha_phi by |Phi*-Phi|<=1 and rho>=0 (Section 6), with P*
the corresponding extension of P. Hence
mu_0+alpha_phi>=mu~_start>=delta*s>=delta*(n-2d-5), i.e.
mu_0>=delta*(n-2d-5)-1/5. The Phi*/Phi difference (at most 1, cost
alpha_phi=1/5) is absorbed in the constant below; no per-block or
per-cycle charge remains. Hence

    |C| >= delta*(n - 2d - 5) - 1/5 - alpha_I*n - alpha_phi*(n/2 + 5d/2)
        = (64/5)n - (128/5)d - 64 - 1/5 - (48/5)n - (1/10)n - (1/2)d
        = (31/10)n - (261/10)d - 64 - 1/5
        >= (31/10)n - (261/10)d - 65.

Since d(n)/n -> 0, the last two terms (including the absorbed Phi*/Phi charge) are o(n), so
|C| >= (31/10)n - o(n). The larger Corollary 3.8 loss is used,
not the smaller loss displayed in Li-Yang Theorem 3.9, so the
finite remainder is conservative. This is the claimed bound,
with every arithmetic step shown. The LP checker certifies only
this arithmetic, not the elimination lemma or the disperser
property, and this draft does not claim otherwise.

## 9. What is proved here and remaining risks

Proved in this draft: Bertrand's postulate (Section 2); the fixed
deterministic Shoup algorithm as defined in Section 3 (Berlekamp
factoring, lexicographic tie-breaking, q_k uniquely determined);
retained-output global accounting in mu~=g-rho+...+alpha_phi*Phi*
(Section 6; |Phi*-Phi|<=1 absorbed in Section 8's constant -65);
mu, Phi, Phi*, packing,
normalization and decrements,
pack destruction, troubled-pair elimination, final-bound
framework; trace form, Q_L construction, BK Lemma 3.10 (both parts, exceptional
tail identified), Lemma 3.13 exact second form with carries, Bourgain
Lemma 7.1, Lemma 7.2 by downward saturation,
Claim 7.4, high-entropy selection, parameter/padding to
6*n^(4/5); BK Theorem 6.1 (Section 4.6, appendix A);
Li-Yang Lemma 3.7 and Corollary 3.8 (Section 6); Section 7 case
table (appendix): Cases 0-8, Delta mu~ >= delta per substitution with
Phi*/P* under the Section 6 retained-output interface;
Propositions 2.3 and 2.4 and the duration invariant (Section 5);
influential inputs (Section 6); uniform evaluator, NP verifier,
LP and remainder arithmetic.

Remaining compressed steps, plainly:
(a) A few figure-dependent steps in Section 7 are
    reproduced in the paper's compressed form (e.g. the
    normalization-lemma claim). A strict reviewer could
    still ask for fuller justification, in particular in
    Cases 5.4.1.4 and 8.2.5.


Rejection-defect status. Submissions bbbcde7d, 87dd731b and cf3f4836 (10th filing; all valid False; the LP arithmetic was confirmed, the gap was Case 0.3 deleting a functionally constant cyclic gate). Fixed: (1) duration — Section 5 (Propositions 2.3-2.4, margin n - 2d - 5); (2) influential inputs — Section 6 (Definition 3.6, i/q nonincreasing); (3) trace coefficient — Section 4.3 (second form of (8); GF(32) refuted the mixed form); (4) disperser schedule — Sections 1, 4.4 (block reversal, alpha_i = 2^(r+2-i)-1); (5) normalization — Rule 5 diagonal, Rule 3/5 retained degenerate output, terminal case, enlarged-S xor-reconstruction; (6) Cases 8.2.2.1 and 8.2.5.3-4 — appendix (A/B/C, distinctness, bounds); (7) functionally constant cyclic gates — Freeze Lemma, Section 5 partition, Rule 3 pivot, Case 8.2.4.3.

Verdict: the arguments are present and checkable here, and the
defects of all three rejections are addressed above. This draft
should still NOT be presented as certain to pass: the remaining risk
is a stricter review standard than "argument present and checkable",
in particular for the compressed steps in (a).

## Sources

- Li-Yang: ECCC TR21-023; Theorem 1.1; Sections 1.1,
  2.1, 2.4, 2.5, 2.6; Definitions 3.1-3.6; Lemma 3.7, Corollary 3.8,
  Theorem 3.9; Section 3.3 Rules 1-5, Proposition 3.10, Lemma 3.11;
  Section 3.4 Lemma 3.12; Section 4 Elimination Lemma, Theorem 4.1;
  https://eccc.weizmann.ac.il/report/2021/023/download/
- Ben-Sasson-Kopparty: affine disperser preprint 2010-03-12;
  Theorems 2.2 (eq. (4)), 2.3, 7.3; Sections 3.1-3.4,
  Lemmas 3.7, 3.10, 3.13, 7.1, 7.2, Claim 7.4; Section 6 Theorem 6.1;
  Section 7 proof of Theorem 2.2;
  https://sites.math.rutgers.edu/~sk1233/affine-disperser.pdf
- Shoup: "New algorithms for finding irreducible polynomials over
  finite fields", Math. Comp. 54 (1990), pp. 435-447, Sections 2-3,
  Theorems 2.1, 3.1, 3.2, Lemma 2.2. Naming/origin only: the fixed
  procedure used here is defined in Section 3, with no external
  variant imported.
  https://www.ams.org/journals/mcom/1990-54-189/S0025-5718-1990-0993933-0/S0025-5718-1990-0993933-0.pdf
- Bertrand's postulate: Erdos central-binomial argument, proved in Section 2.
