# Appendix: cubic cutwidth bound

Theorem. Every connected loopless subcubic multigraph $G$ with $N$
vertices and $M$ edges has a vertex ordering of cutwidth

$$w\le\alpha_0(M-N)+\mathcal R(N),\qquad
\alpha_0=\frac{280709}{10^6}=0.280709,$$

where, with $L=1180000$, $K=4000000$,
$H_0=48000003\cdot48000000000000\cdot4^{1180000}+1$ and
$\mathcal R(N)=3\lceil\log_2\max(N,2)\rceil+7+\tfrac32H_0$.
In particular $1+1/\alpha_0>5703/1250$, since
$280709\cdot4453=1249997177<1250000000$.

The constant $H_0$ is enormous because the margin below is
$\approx3.5\cdot10^{-6}$; it is explicit and independent of $N$, so
$\mathcal R(N)=O(\log N)+O(1)=o(N)$.

Numeric witness. Let
$\kappa=\frac{3}{2\pi}\arccos\frac{1+2\sqrt2}{4}$ and
$\theta_1=0.293951$. The alternating Taylor bound (terms decreasing in
absolute value for $0<\theta_1<1$, remainder of the sign of the first
omitted term) gives, by direct rational arithmetic,

$$\cos\theta_1\le1-\frac{\theta_1^2}{2}+\frac{\theta_1^4}{24}
-\frac{\theta_1^6}{720}+\frac{\theta_1^8}{40320}
=0.957106601936\ldots<0.95710661,$$

while $\frac{1+2\sqrt2}{4}>0.95710678$ using $\sqrt2>1.41421356$
(square both sides). Hence
$\arccos\frac{1+2\sqrt2}{4}<\theta_1$, and with
$\pi>3.1415926535$ (from $\pi/4=\arctan\frac12+\arctan\frac13$ and
alternating-series bounds for $\arctan$, rational arithmetic),

$$\kappa<\frac{3\theta_1}{2\pi}<0.1403513.\tag{0.1}$$

## 1. Compression to a cubic kernel

Repeatedly merge adjacent vertices $u,v$ if $\deg u\le2$ or
$\deg v\le2$ or there are at least two parallel $uv$-edges; delete all
$uv$-edges and keep all other incident edges. If $m$ is the multiplicity
of $uv$, the merged degree is $\deg u+\deg v-2m$, at most $2$ if
$m\ge2$ and at most $3$ if $m=1$ and $\min(\deg u,\deg v)\le2$. Thus the
graph stays connected, loopless, subcubic, and the vertex count drops by
one. The terminal graph $H$ is either one vertex or connected with
every edge simple and both ends of degree $3$: a simple $3$-regular
graph. Let $h=|V(H)|$. Final clusters partition $V(G)$; original edges
between distinct final clusters are in bijection with edges of $H$
(never deleted during merges inside clusters). If $h>1$ there are
$N-h$ merges, each deleting at least one edge, and $|E(H)|=3h/2$, so
$M-\tfrac{3h}{2}\ge N-h$, i.e.

$$h\le2(M-N).\tag{1.1}$$

Each merge forms a cluster node; these form a binary merge tree inside
each final cluster. For every merge node $Y$, the number of original
boundary edges $e_G(Y,V(G)\setminus Y)$ equals the degree of the merged
vertex at formation time, hence is at most $3$; leaves also have degree
at most $3$.

## 2. Expansion ordering

Order final clusters by an ordering of $H$ to be chosen; inside each
final cluster recursively order the larger child cluster before the
smaller. Claim: a nonempty prefix $Q$ of a cluster $X$ is a disjoint
union of at most $\lceil\log_2|X|\rceil+1$ merge nodes. Indeed if
$X=A\cup B$, $|A|\ge|B|$, and $Q$ lies in $A$, use induction in $A$; if
$Q=A\cup Q'$ with $Q'$ a prefix of $B$, then $|B|\le|X|/2$ and induction
gives at most $1+\lceil\log_2|B|\rceil+1\le\lceil\log_2|X|\rceil+1$
nodes. Now let $P$ be a nonempty proper prefix of the full ordering:
whole final clusters $A$, plus a proper prefix $Q$ of the next final
cluster $C$, plus nothing from later clusters $B$. Inter-cluster cut
edges correspond to $H$-edges: $A$-$B$ edges are bounded by the $H$-cut
at $A$, and $A$-$(C\setminus Q)$ plus $Q$-$B$ edges are incident with
$C$ in $H$, at most $3$. Intra-$C$ cut edges are bounded by the sum of
boundary sizes of the partition nodes of $Q$, at most
$3(\lceil\log_2N\rceil+1)$. Therefore

$$\operatorname{cw}(G)\le\operatorname{cw}(H)
+3\lceil\log_2\max(N,2)\rceil+6.\tag{2.1}$$

It remains to order the simple cubic kernel $H$.

## 3. Gaussian field and adjacent correlation

Assume $h>1$. Let $Z_x$, $x\in V(H)$, be independent $N(0,1)$. For
$v\in V(H)$ define $c_v\in\mathbf R^{V(H)}$ by
$c_v(x)=2^{-\operatorname{dist}(v,x)/2}$ if
$\operatorname{dist}(v,x)\le L$, else $0$, and $a_v=c_v/\|c_v\|$.
Write $\sigma(u,v)=\langle c_u,c_v\rangle$.

Lemma 3.1. For every edge $uv$ of $H$,
$\langle a_u,a_v\rangle\ge\ell_L:=\frac{2\sqrt2}{3}(1-\frac1L)$.

Proof. Let $I=B_L(u)\cap B_L(v)$,
$A=\sum_{w\in I}c_u(w)^2$, $B=\sum_{w\in I}c_v(w)^2$. For $w\in I$,
$c_u(w)/c_v(w)\in[2^{-1/2},2^{1/2}]$ (distances from $u,v$ differ by at
most $1$), so $c_u(w)^2+c_v(w)^2\le\frac3{\sqrt2}c_u(w)c_v(w)$ (since for
$r=c_u(w)/c_v(w)\in[2^{-1/2},2^{1/2}]$,
$(c_u(w)^2+c_v(w)^2)/(c_u(w)c_v(w))=r+1/r\le3/\sqrt2$, maximum at the
endpoints). Summing,
$\sigma(u,v)\ge\frac{\sqrt2}{3}(A+B)\ge\frac{2\sqrt2}{3}\sqrt{AB}$.
Vertices in $B_L(u)\setminus I$ lie on the sphere of radius $L$ around
$u$ (distance $>L$ from $v$ and $\le L$ from $u$ forces distance
exactly $L$ from $u$). If $s_j$ is the $j$-sphere size around $u$, then
$s_{j+1}\le2s_j$ for $j\ge1$ (count edges between consecutive spheres:
each vertex in sphere $j+1$ has a neighbour in sphere $j$; each vertex
in sphere $j\ge1$ has a neighbour in sphere $j-1$, so at most $2$
neighbours in sphere $j+1$), hence sphere weights $s_j2^{-j}$ are
nonincreasing for $j\ge1$. Thus
$s_L2^{-L}\le\sigma(u,u)/L$ (the $L$ terms $j=1,\dots,L$ of
$\sigma(u,u)=\sum_j s_j2^{-j}$ are each $\ge s_L2^{-L}$), giving
$A\ge(1-1/L)\sigma(u,u)$, and similarly $B\ge(1-1/L)\sigma(v,v)$.
Dividing by $\sqrt{\sigma(u,u)\sigma(v,v)}$ proves the lemma. $\square$

For an edge $e=uv$ define the unit edge vector and Gaussian edge score
$b_e=(a_u+a_v)/\|a_u+a_v\|$, $X_e=\langle Z,b_e\rangle$; each $X_e$ is
standard normal. Order vertices of $H$ by
$Y_v=\operatorname{median}\{X_e:e\ni v\}$, ties broken arbitrarily.

## 4. Open vertices and the one-threshold bound

For a threshold $t$, call $v$ open if
$\min_{e\ni v}X_e\le t<\max_{e\ni v}X_e$; let $O_t$ be the number of
open vertices and $S_t=\{v:Y_v\le t\}$. Charging: $e_H(S_t)\le O_t$.
Indeed let $uv$ cross $S_t$, $u\in S_t$, $v\notin S_t$. Then at least
two edges at $u$ have score $\le t$ (median $\le t$) and at least two
edges at $v$ have score $>t$. If $X_{uv}\le t$, charge $uv$ to $v$; it
is the unique incident edge at $v$ with score $\le t$. If $X_{uv}>t$,
charge $uv$ to $u$; it is the unique incident edge at $u$ with score
$>t$. The charged vertex is open, and uniqueness makes the charging
injective.

Fix $v$ with neighbours $n_1,n_2,n_3$, incident edge vectors
$b_1,b_2,b_3$, correlations $\rho_{ij}=\langle b_i,b_j\rangle$, and
$\lambda_i=\langle a_v,a_{n_i}\rangle\ge\ell_L$ by Lemma 3.1.
Decompose $b_i=c_ia_v+d_iu_i$ with
$c_i=\langle b_i,a_v\rangle=\sqrt{(1+\lambda_i)/2}$ (since
$b_i\parallel a_v+a_{n_i}$ and
$\langle a_v+a_{n_i},a_v\rangle=1+\lambda_i$,
$\|a_v+a_{n_i}\|=\sqrt{2+2\lambda_i}$), $d_i=\sqrt{1-c_i^2}$, $u_i$ unit
orthogonal to $a_v$ (arbitrary if $d_i=0$). Then
$\rho_{ij}\ge c_ic_j-d_id_j\ge\ell_L>0$: indeed
$c_ic_j-d_id_j$ is increasing in each $\lambda$ (write
$c_i=\cos\theta_i$, $d_i=\sin\theta_i$ with
$\cos2\theta_i=\lambda_i$; then $c_ic_j-d_id_j=\cos(\theta_i+\theta_j)$
and $\theta_i$ decreases as $\lambda_i$ increases), so its minimum at
$\lambda_i=\lambda_j=\ell_L$ is
$\frac{1+\ell_L}{2}-\frac{1-\ell_L}{2}=\ell_L$. Moreover

$$\sum_{i<j}\rho_{ij}\ge\sum_{i<j}c_ic_j-\tfrac12\sum_i(1-c_i^2)
=\tfrac12\bigl(\sum_ic_i\bigr)^2-\tfrac32\ge\frac{3+9\ell_L}{4},$$

using $\sum_{i<j}d_id_j\langle u_i,u_j\rangle
=\tfrac12(\|\sum_id_iu_i\|^2-\sum_id_i^2)\ge-\tfrac12\sum_id_i^2$.
The displayed identity is
$\sum_{i<j}c_ic_j-\frac12\sum_i(1-c_i^2)
=\frac12(\sum c_i)^2-\frac32$ by expanding. And
$\sum_ic_i\ge3\sqrt{(1+\ell_L)/2}$ since each
$c_i=\sqrt{(1+\lambda_i)/2}\ge\sqrt{(1+\ell_L)/2}$, so
$\frac12(\sum c_i)^2-\frac32\ge\frac94(1+\ell_L)-\frac32
=\frac{3+9\ell_L}{4}$. Hence the average pairwise correlation satisfies

$$\bar\rho:=\tfrac13\sum_{i<j}\rho_{ij}\ge q_L:=\frac{1+3\ell_L}{4}
=\frac{1+2\sqrt2}{4}-\frac{\sqrt2}{2L}.\tag{4.1}$$

Pair lemma. If $U,V$ are standard normal with correlation
$\rho\in[0,1]$, then for every $t$,
$\mathbf P(\min(U,V)\le t<\max(U,V))\le\arccos\rho/\pi$.
Indeed $S=(U+V)/2$ and $D=(U-V)/2$ are independent centred Gaussians
(jointly Gaussian, covariance $(1-1)/4=0$). Straddling $t$ implies
$|S-t|\le|D|$. For fixed $D$, an interval of length $2|D|$ has maximal
mass under the symmetric unimodal density of $S$ when centred at $0$;
hence the probability is at most
$\mathbf P(|S|\le|D|)=\mathbf P(UV\le0)=\arccos\rho/\pi$ by Sheppard's
formula: writing $U=\langle Z,e_1\rangle$,
$V=\langle Z,\rho e_1+\sqrt{1-\rho^2}e_2\rangle$ with $Z$ standard
Gaussian in the plane, the direction of $Z$ is uniform on the circle
and $UV\le0$ iff the direction lies in two opposite sectors of total
angle $2\arccos\rho$ (trivial if $\rho=1$).

For the three scores at $v$, openness at $t$ means exactly two of the
three pairs straddle $t$ (check the sorted values, including ties:
with values $a\le b\le c$ and $a\le t<c$, exactly the pairs
$\{a,c\}$ and one of $\{a,b\},\{b,c\}$ straddle); otherwise none do.
Therefore

$$\mathbf P(v\text{ open at }t)
=\tfrac12\sum_{i<j}\mathbf P(\text{pair }ij\text{ straddles }t)
\le\frac1{2\pi}\sum_{i<j}\arccos\rho_{ij}
\le\frac{3}{2\pi}\arccos q_L=:\kappa_L\quad\text{for all }t,\tag{4.2}$$

by Jensen, since $\arccos$ is concave on $[0,1]$
($\arccos''x=-x/(1-x^2)^{3/2}\le0$) and $\bar\rho\ge q_L$ with
$\arccos$ decreasing. Moreover $\kappa_L\le\kappa+10^{-6}$: with
$q_\infty=(1+2\sqrt2)/4$, $1-q_\infty^2=(7-4\sqrt2)/16$ and
$\sqrt{7-4\sqrt2}\ge1.15$ (square: $7-4\sqrt2\ge1.3225\iff
5.6775\ge4\sqrt2\iff32.23\ldots\ge32$), so
$|\arccos'|=1/\sqrt{1-x^2}\le4/1.15<3.4783$ on $[q_L,q_\infty]$, and

$$\kappa_L-\kappa\le\frac{3}{2\pi}\cdot3.4783\cdot\frac{\sqrt2}{2L}
<\frac{1.18}{L}=10^{-6}$$

(using $\pi>3.14$, $\sqrt2<1.42$: $3\cdot3.4783\cdot1.42/(4\cdot3.14)
<1.18$). Thus $\mathbf E O_t\le(\kappa+10^{-6})h$ for every $t$.

## 5. Grid, tails, and concentration

Let $\tau_j=-3+j/K$, $0\le j\le6K$,
$N_j=\#\{v:\tau_j<Y_v\le\tau_{j+1}\}$,
$C_-=\#\{v:Y_v\le-3\}$, $C_+=\#\{v:Y_v>3\}$. Let $S$ be a nonempty
proper prefix of the $Y$-ordering, $t=\max_{v\in S}Y_v$.
If $t\le-3$, $e_H(S)\le3C_-$ (each vertex of $S$ has degree $3$ and
$S\subseteq\{Y\le-3\}$). If $t>3$, the complement lies in $\{Y>3\}$ and
$e_H(S)\le3C_+$. If $-3<t\le3$, choose $j$ with
$\tau_j<t\le\tau_{j+1}$; then $S_{\tau_j}\subseteq S$ and
$S\setminus S_{\tau_j}\subseteq\{\tau_j<Y\le\tau_{j+1}\}$; adding
vertices one at a time increases the cut by at most $3$ each, so

$$e_H(S)\le e_H(S_{\tau_j})+3N_j\le O_{\tau_j}+3N_j.\tag{5.1}$$

Expectations: $Y_v$ in an interval of length $1/K$ implies some incident
$X_e$ lies in that interval, so
$\mathbf E N_j\le3\varphi(0)h/K<1.197h/K$, where
$\varphi(0)=1/\sqrt{2\pi}<0.399$ (as $2\pi>6.28$,
$\sqrt{2\pi}>2.5$). Also $Y_v\le-3$ implies some incident $X_e\le-3$
(median $\le-3$ means at least two incident scores $\le-3$), and
$Y_v>3$ implies some incident $X_e>3$, so
$\mathbf E C_\pm\le3\Phi(-3)h\le0.0046h$, using
$\Phi(-3)\le\varphi(3)/3$: indeed
$\Phi(-3)=\int_3^\infty\varphi\le\int_3^\infty\frac{x}{3}\varphi(x)dx
=\varphi(3)/3$, and
$\varphi(3)=e^{-9/2}/\sqrt{2\pi}<0.0046$ since $e^{9/2}>87$
($e>2.7$, $2.7^4=53.1441$, $\sqrt{2.7}>1.64$, product $>87$) and
$\sqrt{2\pi}>2.5$, so $\varphi(3)<1/(87\cdot2.5)<0.0046$.

Each of $O_{\tau_j},N_j,C_-,C_+$ is a sum over $v$ of $[0,1]$-indicators
depending only on $Z$ in $B_{L+1}(v)$ (incident edge scores at $v$
depend on balls of radius $L$ around $v$ and its neighbours).
Indicators at distance $>2L+2$ are independent; otherwise covariance is
at most $1/4$. A ball of radius $2L+2$ in a cubic graph has size
$<3\cdot4^{L+1}$ (sphere $j\ge1$ has size $\le3\cdot2^{j-1}$). Hence
every such count $Q$ satisfies

$$\operatorname{Var}Q\le\tfrac34\cdot4^{L+1}h=3\cdot4^Lh.\tag{5.2}$$

We apply the union bound to the counts $O_{\tau_j},N_j$ for
$0\le j<6K$, plus $C_-,C_+$: $12K+2\le48000003$ counts. With deviation
$d=h/4000000$, Chebyshev and (5.2) give failure probability per count at
most $3\cdot4^Lh/d^2=48000000000000\cdot4^L/h$. Thus if $h\ge H_0$,
with positive probability all counts are within $d$ of their means.
For such an outcome, (5.1) gives in the grid case

$$e_H(S)\le(\kappa+10^{-6})h+d+3\Bigl(\frac{1.197h}{K}+d\Bigr)
\le(\kappa+2.9\cdot10^{-6})h,$$

since $3\cdot1.197/K<0.9\cdot10^{-6}$ and $4d/h=10^{-6}$. In the tail
cases $e_H(S)\le3(0.0046h+d)<0.014h$, smaller. By (0.1),

$$\operatorname{cw}(H)\le0.1403542\,h<\frac{\alpha_0}{2}h
\qquad(h\ge H_0),\tag{5.3}$$

since $\alpha_0/2=0.1403545$.

## 6. Assembly

If $h>1$ and $h\ge H_0$, by (1.1), (2.1), (5.3),
$\operatorname{cw}(G)\le\alpha_0(M-N)
+3\lceil\log_2\max(N,2)\rceil+6\le\alpha_0(M-N)+\mathcal R(N)$.
If $1<h<H_0$, use $\operatorname{cw}(H)\le3h/2<3H_0/2$ and
$M-N\ge h/2>0$; the same conclusion follows from (2.1) and the
definition of $\mathcal R(N)$. If $h=1$, $\operatorname{cw}(H)=0$ and
$M-N\ge-1$ by connectedness, so the extra $+1$ in $\mathcal R(N)$
absorbs the possible negative term $\alpha_0(M-N)$. Hence in all cases
$w\le\alpha_0(M-N)+\mathcal R(N)$. $\square$
