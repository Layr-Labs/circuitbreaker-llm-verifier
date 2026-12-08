# Appendix: product-equation lemma (Kollar-Ronyai-Szabo type)

Lemma. Let $K$ be any field, $t\ge1$, $a_{ij}\in K$ ($1\le i,j\le t$)
with $a_{ij}$ distinct in $i$ for each fixed $j$, and $b_i\ne0$. Then

$$\prod_{j=1}^t(x_j-a_{ij})=b_i\qquad(i=1,\dots,t)$$

has at most $F(t)=(2t)^{2^t-1}$ solutions in $K^t$.

The bound is crude; only $\log F(t)=\exp(O(t))$ is used. The proof is:
a valuation argument proving finiteness for this special system, then a
general resultant induction bounding zeros of any finite system. Standard
facts used, stated where needed: existence of prime ideals avoiding a
multiplicative set; the valuation extension theorem (Chevalley);
Krull's generalised principal ideal theorem; dimension of integral
extensions; the generic fibre dimension theorem; the resultant criterion
for univariate polynomials of fixed degree with constant leading
coefficients. These are textbook results (e.g. Atiyah-Macdonald,
*Introduction to Commutative Algebra*, Ch. 5 and 11; Hartshorne,
*Algebraic Geometry*, I.7, II.3); everything specific to the system is
proved here.

Replacing $K$ by its algebraic closure only enlarges the solution set
and preserves the hypotheses, so assume $K$ algebraically closed, in
particular infinite. Put $f_i(x)=\prod_j(x_j-a_{ij})-b_i$, $\deg f_i=t$.

## 1. Finiteness via valuations

Let $I=(f_1,\dots,f_t)\subset R=K[x_1,\dots,x_t]$. We show
$I\cap K[x_j]\ne0$ for every $j$; then each coordinate of a solution is
a root of a fixed nonzero univariate polynomial, so there are finitely
many solutions.

Suppose $I\cap K[x_j]=0$ for some $j$. Let $S=K[x_j]\setminus\{0\}$.
Then $S\cap I=\varnothing$, so $S^{-1}(R/I)\ne0$ (otherwise some
$s\in S$ would lie in $I$), and there is a prime
$\mathfrak p\supset I$ with $\mathfrak p\cap S=\varnothing$, i.e.
$\mathfrak p\cap K[x_j]=0$. In the domain $A=R/\mathfrak p$ let
$\xi_k$ be the image of $x_k$; then

$$\prod_{k=1}^t(\xi_k-a_{ik})=b_i\ne0\qquad(i=1,\dots,t),\tag{1}$$

and $\xi_j$ is transcendental over $K$. On $K(\xi_j)\cong K(T)$ take the
valuation at infinity, trivial on $K^*$ with value $-1$ on $\xi_j$; by
the valuation extension theorem it extends to a valuation $v$ of
$F=\operatorname{Frac}(A)$, trivial on $K^*$, with $v(\xi_j)=-1$.
From (1), every factor $\xi_k-a_{ik}$ is nonzero and

$$\sum_{k=1}^t v(\xi_k-a_{ik})=v(b_i)=0\qquad\text{for all }i.\tag{2}$$

Let $P=\{k:v(\xi_k)<0\}$. If $k\in P$ then
$v(\xi_k-a_{ik})=v(\xi_k)$, independent of $i$ (since
$v(a_{ik})\in\{0,\infty\}>v(\xi_k)$); if $k\notin P$ then
$v(\xi_k-a_{ik})\ge0$. Hence (2) gives, for every $i$,

$$\sum_{k\notin P}v(\xi_k-a_{ik})=-\sum_{k\in P}v(\xi_k)=:C,$$

with $C$ independent of $i$ and $C>0$ if $P\ne\varnothing$. Assume
$P\ne\varnothing$. For each $i$ some $k\notin P$ has
$v(\xi_k-a_{ik})>0$; choose one such $k(i)$. For fixed $k\notin P$ this
happens for at most one $i$: if $v(\xi_k-a_{ik})>0$ and
$v(\xi_k-a_{i'k})>0$ with $i\ne i'$, then
$a_{i'k}-a_{ik}=(\xi_k-a_{ik})-(\xi_k-a_{i'k})$ has positive valuation,
contradicting that $a_{i'k}-a_{ik}$ is a nonzero constant (distinctness
in $i$ for fixed $k$), of valuation $0$. Thus $i\mapsto k(i)$ injects
$\{1,\dots,t\}$ into the complement of $P$, which has at most $t-1$
elements: impossible. So $P=\varnothing$, contradicting
$v(\xi_j)=-1$. Therefore $I\cap K[x_j]\ne0$ for all $j$ and the
solution set $Z$ is finite. Note the hypotheses used: $b_i\ne0$ in (2),
distinctness in the injectivity, and equality of the numbers of
equations and variables in the counting.

## 2. Crude bound for finite systems

Proposition. Let $K$ be algebraically closed, $m\ge1$, $D\ge1$, and
$f_1,\dots,f_m\in K[x_1,\dots,x_m]$ of degree $\le D$ with finite common
zero set $Z$. Then $|Z|\le B(m,D)$, where $B(1,D)=D$ and
$B(m,D)=D\cdot B(m-1,2D^2)$ for $m\ge2$.

Proof. Induction on $m$. For $m=1$: either $f_1=0$ and $Z=K$ is
infinite, or $|Z|\le\deg f_1\le D$ (empty if $f_1$ is a nonzero
constant). Let $m\ge2$; if $Z=\varnothing$ there is nothing to prove.
Replacing $D$ by $\max_i\deg f_i$ ($B$ is increasing in $D$; if the
maximum is $0$, finiteness forces $Z=\varnothing$), assume
$\max_i\deg f_i=D\ge1$ and $Z\ne\varnothing$.

Let $V=\operatorname{span}_K\{f_1,\dots,f_m\}$. Then $\dim V=m$:
otherwise $Z$ is the zero set of $r<m$ polynomials, nonempty, so by
Krull's generalised principal ideal theorem every component has
dimension $\ge m-r>0$, giving infinitely many $K$-points, contrary to
finiteness. Hence $f_1,\dots,f_m$ is a basis of $V$, and $p\in Z$ iff
every element of $V$ vanishes at $p$.

Coordinates: some $f_i$ has nonzero degree-$D$ homogeneous part $F_i$.
Choose $v\in K^m$ with $F_i(v)\ne0$ ($K$ infinite) and change
coordinates linearly sending the $x_m$-direction to $v$. For $g\in V$
the coefficient $\lambda(g)$ of $x_m^D$ in $g$ equals $F_g(v)$ where
$F_g$ is the degree-$D$ part of $g$; $\lambda:V\to K$ is a nonzero
linear functional. Fix $g_1\in V$ with $\lambda(g_1)\ne0$; $g_1$ has
degree exactly $D$ in $x_m$ with nonzero constant leading coefficient.

We choose $g_2,\dots,g_m\in V$ generically so that
$(g_1,\dots,g_m)$ is a basis of $V$ (same zero set $Z$),
$\lambda(g_i)\ne0$ for $i\ge2$, and the resultants
$R_i=\operatorname{Res}_{x_m}(g_1,g_i)\in K[x']$,
$x'=(x_1,\dots,x_{m-1})$, have finite common zero set. Both $g_1,g_i$
have degree $D$ in $x_m$ with nonzero constant leading coefficients, so
specialisation is exact: $R_i(x')=0$ iff $g_1(x',\cdot)$ and
$g_i(x',\cdot)$ have a common root. Also $\deg R_i\le2D^2$: the
Sylvester matrix is $2D\times2D$ with entries of degree $\le D$ in $x'$
(coefficients of $x_m^k$ have degree $\le D-k$), so each determinant
term has degree $\le2D^2$. Some $R_i$ may be identically zero; only
finiteness of the common zero set of all $R_i$ is needed.

Consider the incidence variety
$\mathcal I=\{(x',z_2,\dots,z_m,g_2,\dots,g_m):
g_1(x',z_i)=0,\ g_i(x',z_i)=0\ \forall i\ge2\}$
in $\mathbf A^{m-1}\times\mathbf A^{m-1}\times P$, where $P=V^{m-1}$,
$\dim P=m(m-1)$ (writing $g_i=\sum_c c_{ic}f_c$, the condition
$g_i(x',z_i)=0$ is polynomial in $(x',z_i,c_i)$). We claim
$\dim\mathcal I\le m(m-1)$. Stratify by $S\subseteq\{2,\dots,m\}$,
$S=\{i:p_i\in Z\}$, $p_i=(x',z_i)$. Fix $S$ and, for $i\notin S$, an
index $j(i)$ with $f_{j(i)}(p_i)\ne0$ (possible since $p_i\notin Z$).
On this piece project to
$Q=\{(x',z):g_1(p_i)=0\ \forall i,\ p_i\in Z\ (i\in S),\
f_{j(i)}(p_i)\ne0\ (i\notin S)\}$.
The fibre consists of $g_i\in V$ arbitrary for $i\in S$ (all of $V$
vanishes on $Z$) and $g_i$ in the hyperplane $\{g:g(p_i)=0\}$ for
$i\notin S$ (a genuine hyperplane since $p_i\notin Z$); explicitly
$\sum_c c_{ic}f_c(p_i)=0$ determines $c_{i,j(i)}$ from the other
coefficients, regularly on $Q$ since $f_{j(i)}(p_i)\ne0$. Hence the
piece is isomorphic to $Q\times\mathbf A^{(m-1)^2+|S|}$ (free
coefficients: $m$ for each $i\in S$, $m-1$ for each $i\notin S$).
If $S\ne\varnothing$, $x'$ lies in the finite projection of $Z$ and
each $z_i$ is a root of the degree-$D$ polynomial $g_1(x',\cdot)$, so
$Q$ is finite and the piece has dimension
$(m-1)^2+|S|\le m(m-1)$. If $S=\varnothing$,
$Q\subseteq Q_0=\{(x',z):g_1(x',z_i)=0\ \forall i\}$; the coordinate
ring of $Q_0$ is a quotient of
$K[x'][z_2,\dots,z_m]/(g_1(x',z_i))_i$, a finite free $K[x']$-module
(each $z_i$ satisfies the monic-up-to-constant polynomial
$g_1(x',z_i)/\lambda(g_1)$ of degree $D$), hence integral over $K[x']$
and of dimension $m-1$; so $\dim Q\le m-1$ and the piece has dimension
$\le(m-1)+(m-1)^2=m(m-1)$. Finitely many pieces cover $\mathcal I$,
proving $\dim\mathcal I\le\dim P$.

Project $\pi:\mathcal I\to P$. For each irreducible component
$\mathcal I_\alpha$: if $\pi|_{\mathcal I_\alpha}$ is not dominant, its
image lies in a proper closed subset of $P$; if dominant, by the
generic fibre dimension theorem there is a nonempty open
$U_\alpha\subset P$ over which fibres have dimension
$\dim\mathcal I_\alpha-\dim P\le0$. Intersecting the $U_\alpha$,
removing the finitely many proper closed images, and imposing the
nonempty open conditions $\lambda(g_i)\ne0$ and
$\det(g_1,\dots,g_m)\ne0$ relative to the basis $f_i$ (nonempty since
$g_1\ne0$ extends to a basis) gives a nonempty open subset of the
irreducible variety $P$; pick $(g_2,\dots,g_m)$ in it. Then the fibre
$\mathcal I_{(g_2,\dots,g_m)}$ is finite. If $x'$ is a common zero of
$R_2,\dots,R_m$, choosing a common root $z_i$ of $g_1(x',\cdot)$,
$g_i(x',\cdot)$ for each $i$ gives a point of that finite fibre; hence
$Z_R=\{x':R_i(x')=0\ \forall i\}$ is finite. By induction
$|Z_R|\le B(m-1,2D^2)$. Finally $(x',x_m)\in Z$ implies $x'\in Z_R$,
and for fixed $x'$ there are at most $D$ values of $x_m$ (roots of
$g_1(x',\cdot)$). Thus $|Z|\le D|Z_R|\le B(m,D)$. $\square$

## 3. Explicit bound

Apply the Proposition with $m=t$, $D=t$ to the system of Section 1,
whose zero set is finite. Unfolding the recursion with $D_0=t$,
$D_{k+1}=2D_k^2$ gives $|Z|\le\prod_{k=0}^{t-1}D_k$. Since
$D_k\le\tfrac12(2t)^{2^k}$ by induction,
$|Z|\le2^{-t}(2t)^{2^t-1}\le(2t)^{2^t-1}=F(t)$, bounding solutions in
the algebraic closure, hence in $K^t$, for any field $K$. $\square$
