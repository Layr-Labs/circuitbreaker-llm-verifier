# A biased cut from two Gaussian modes

**Tree Theorem.** Set $T=-141987/400000$, $c_{
m cap}=119444667543/1000000000000$, $eta_{
m cap}=359013/500000000000$. On the infinite cubic tree there is an automorphism-equivariant finite-radius rule on i.i.d. vertex labels whose bit marginal $\mu$ satisfies $|\mu-1/2|<\beta_{\rm cap}$ and
$$
 c_0=\tfrac32\Pr(s_i\ne s_j)<c_{\rm cap}
$$
on every edge. Thus $\Pr(1,0)=\Pr(0,1)<c_{\rm cap}/3$ by reversal, since the two crossing orientations have equal probability for any bias.

We first construct an exactly stationary law on directed edges in a limiting Gaussian field. A coupling controls truncation to finite depth. The comparison of adjacent bits and the bias bound are in §3. Sections 4–8 prove the strict numerical inequalities needed there, with all integer computations specified by `cut_cert.py` and the finite data in `witness.b85`.

## 1. Gaussian modes

For $i\to j$ let $S_k$ be the $2^k$ vertices on the $i$ side of the deleted edge at distance $k$ from $i$. With independent standard normal vertex labels $\xi$ take
$$
 X^{(J)}_{i\to j}=J^{-1/2}\sum_{k=0}^{J-1}2^{-k/2}\sum_{w\in S_k}\xi_w .
$$
Each normalized shell is standard normal by orthogonal invariance of the joint Gaussian density. Opposite modes and distinct shells use disjoint labels. At the other neighbors $i_1,i_2$, shifting shells gives
$$
 (X^{(J)}_{i_1\to i}+X^{(J)}_{i_2\to i})/\sqrt2-X^{(J)}_{i\to j}
 =J^{-1/2}\big(2^{-J/2}\sum_{w\in S_J}\xi_w-\xi_i\big),
$$
of mean square $2/J$.

On a fixed finite subtree keep the entering modes, independent standard normals by disjointness. Rebuild interior modes recursively back to this frontier with zero defect. Each error, a fixed finite linear combination of defects, tends to zero in mean square. The rebuilt law is invariant and independent of $J$, unchanged on enlargement since old inputs are normalized sums from disjoint new ones. This gives weak convergence on fixed windows. This coupling varies with $J$ since shell modes from the same labels at $J,4J$ have covariance $1/2$.

Equivalently start at an edge with independent standard normal modes $x,y$. At the sender of $x$ take
$$
 x_{1,2}=(x\pm N)/\sqrt2,\qquad y_{1,2}=(y+x_{2,1})/\sqrt2
$$
for incoming and reverse modes on the other edges. Recurse on both sides with fresh independent standard normals $N$. Each split replaces a frontier normal and a fresh normal by an orthogonal pair, giving the stated law. Given edge modes the halves use independent innovations, and given also a split the children use independent further innovations.

Set $r=1/\sqrt2,\ \sigma=1-r,\ \kappa=2\sigma^2$, and
$$
 u=r(x+y),\quad v=r(x-y),\quad
 a=(u-\kappa v-T)/\sigma,\quad b=(u+\kappa v-T)/\sigma .
$$
Then $u=T+\sigma(a+b)/2$, $v=(1+r)(b-a)/2$. The first map is orthogonal and the second has determinant $2\kappa/\sigma^2=4$, giving measure $e^{-(u^2+v^2)/2}da\,db/(8\pi)$ for edge expectation $E$. A prime denotes reversal, swapping $a,b$. Open the edge iff $\max(a,b)>0$, equivalently $u+\kappa|v|>T$. The children have coordinates
$$
 (b,\ell\pm N),\qquad \ell=\sqrt2 b-a/2-\sigma T .
$$
Indeed $b-ra+T=u+v=\sqrt2 x$, $a-rb+T=\sqrt2 y$. At each indicated child these forms give $x\pm N,y+r(x\mp N)$ since $\ell-rb+T=x$, $b-r\ell+T=y+rx$.

## 2. Stationary trits and coupled depths

At each vertex take three independent lists of independent uniform marks, independent also of the Gaussians and of fresh continuous vertex keys. Assign lists to outgoing directions by the number of neighbor keys strictly smaller than the receiver's key. Ties are null, and conditional on tie-free keys these assignments only permute i.i.d. lists. Reserve independent vertex coins for calibration.

For a directed trit in $\{-1,0,1\}$ prescribe tails $F,U$ (positive and nonnegative) and comparison weights $p,q$, Borel in its modes. All vanish when closed. By §5, $0\le F\le U\le1$, $U/4000\le p,q\le1$. Put $D=U-F,G=1-U$. Depth zero thresholds a fresh uniform at $F,U$. A trit is the sum of its two indicators minus one. Each next depth uses the sum $M$ of the two incoming previous-depth trits excluding the receiver. Send raw $\operatorname{sgn} M$ when open, $-1$ otherwise.

For independent child draws given the split, $H=E_N F_1F_2$ counts $M=2$, even when closed (subscripts evaluate at the children). On open edges put
$$
 A=E_N(U_1U_2-D_1D_2),\quad B=E_N(U_1U_2+2F_1G_2),\quad J_0=E_N D_1D_2,
$$
$$
 P=2E_N(p_1D_2+q_1F_2),\quad Q=2E_N(p_1G_2+q_1D_2).
$$
Zero all five when closed. Thus $A,B$ are raw tails, $Z=B-A$ raw zero mass. Positive sums correspond to two nonnegatives excluding two zeros. Nonnegative sums also allow opposite nonzeros. Factors two use symmetry in $N$.

Map a fresh uniform affinely onto the raw interval $[0,A],[A,B],[B,1]$ in descending trit order. Interval lengths equal raw probabilities, so the draw is uniform. Threshold at $F,U$ (pass below threshold, always at threshold 1). Choose $k_F,k_U\in[0,1]$, at least one equal to 1. With probability $1-k_F$ replace positivity by nonnegativity times a Bernoulli $\alpha=F/U$. With probability $1-k_U$ replace negativity by nonpositivity times a Bernoulli $\beta=G/(1-F)$. Else keep both. Use zero for undefined ratios. These preserve the law by $U\alpha=F$, $(1-F)\beta=G$. Retain with probability $k$, else redraw from target. Use separate marks and §4 parameters depending only on modes. Split integration preserves Borel measurability by monotone class from boxes.

The conditional law given edge modes is prescribed at every depth by induction. Given also the split, the children use fixed modes and disjoint deeper randomness, so the raw calculation applies. The receiving half uses independent further randomness.

Reuse marks across depths. Suppose the two indicators at consecutive child depths disagree with conditional probabilities at most $tp,tq$ respectively given child modes. Change one child at a time. For other trit $-1,0,+1$, positive sum tests $0,I_F,I_U$ respectively and nonnegative sum tests $I_F,I_U,1$, with $I$ the changed child's indicators. Given the split the unchanged child is independent of that pair with prescribed law at either depth. This gives raw bounds $t(P,Q)$.

At threshold $s$ the common interval uniform gives nested events of decreasing probabilities. Weighting their adjacent jumps by $P,Q$ gives disagreement bound $t j(s)$ with
$$
 j(s)=\begin{cases}
 0&s=0,1,\\
 Ps/A&0<s\le A,\ s<1,\\
 P+(Q-P)(s-A)/Z&A<s<B,\\
 Q(1-s)/(1-B)&A<s,\ B\le s<1.
 \end{cases}
$$
The interior rows use fractions $(s/A,0,0),(1,(s-A)/Z,0),(1,1,(s-B)/(1-B))$. Null intervals are unreachable, allowing middle fraction zero at $0<s=A=B<1$.

Put $j_F^*=k_Fj(F)+(1-k_F)\alpha j(U)$, $j_U^*=k_Uj(U)+(1-k_U)\beta j(F)$. A resampled indicator needs the common coin to succeed to disagree, giving these new factors. Set
$$
 \lambda=999999999/1000000000,\quad k=\min(1,\lambda p/j_F^*,\lambda q/j_U^*)
$$
omitting zero denominators. The common full redraw agrees, giving bound $t\lambda(p,q)$. At depths zero and one, each disagreement is at most $2U$, so $t=8000$ suffices even at vanishing weights.

## 3. Crossings, exchangeability and fairness

Bits test positive sum of three incoming trits. On one edge compare ordinary depth $L$ with depth $L+1$ only across that edge, updating from the four side trits at depth $L$. Probability of any bit difference is at most $4\cdot8000\lambda^L$ by §2. This mixed pair law is independent of $L$ by §2. At each endpoint the incoming triple has its ordinary law since given edge modes the across input at either depth is independent of the side pair with unchanged law. Thus each triple is unconditionally exchangeable by tree symmetry, even with closed edges.

Put $e=F-A$, $g=U-B$, $g_-=(-g)_+$ and $w=\mathbf1_{\rm open}(A-H)$. On open edges $w,Z$ count sums 1 and 0. A one bit needs $M=2$, or $M=1$ with nonnegative reverse input, or $M=0$ with positive reverse input. Thus its density is
$$
 \mu=E[H(1-U')+AU'+ZF'].
$$
On closed edges $M=2$ is necessary. With raw across inputs on open edges, a crossing one to zero requires $M=2,M'\le-1$. Sums 1 or 0 would need $M'\ge0$ or $M'>0$, forcing the opposite bit one. Thus raw directed probability is at most $E[H(1-B')]$, covering closed edges since then $B'=0$.

For $s=F,U$ let $R_s=(1-kk_s)s(1-s)$ and $R=\max(R_F,R_U)$. With raw tail $z=A,B$ respectively, a retained threshold moves downward with probability $(z-s)_+$ by the common interval draw. When resampled, its covariance with the raw indicator is zero for full redraw and for partial redraw equals $\alpha(\min(A,U)-AU)$ or $\beta(\min(B,F)-BF)$ by conditioning on the draw. Both are nonnegative. Thus downward probability then is at most $z(1-s)\le(z-s)_++s(1-s)$. Total mismatch is the signed increase plus twice the downward mass, hence at most $|e|+2R_F$ or $g+2g_-+2R_U$.

A new directed crossing needs a bit rise at the tail or a bit fall at the head. By reversal these probabilities sum to the tail change probability, requiring a reverse positivity mismatch at $M=0$ or nonnegativity mismatch at $M=1$. Both mismatches vanish on closed edges, though $H$ need not vanish there. By conditional independence of halves and reversal the mixed cost $C=3\Pr(1,0)$ satisfies
$$
 C/3\le E[H(1-B')+Z'(|e|+2R_F)+w'(g+2g_-+2R_U)].
$$
Set $V=3E[H(1-U')+F'g]$. Within expectation $Hg'$ becomes $H'g$, and $(H'+w')g=A'g$ since $g=0$ on closed edges. Excluding refresh, the correction over $V/3$ thus integrates $Z'|e|-eg'+2w'g_-$ by reversal. Substitute $Z=D+e-g$. Then $-g'(|e|+e)\le2g_-'e_+$. Reverse this bound and use $w+e_+\le F+(-e)_+$. Writing $e_-=(-e)_+$, reversal cancels cross terms: $E[e'|e|]=E[e_+'e_+-e_-'e_-]\le E e_+^2$. Use $2e_-'g_-\le(e_-')^2+g_-^2$ and $Z'+w'\le1$ (disjoint sums), so $Z'R_F+w'R_U\le R$. Hence
$$
 C\le V+3E[D'|e|+2F'g_-+e^2+g_-^2]+6ER. \tag{1}
$$

By exchangeability $E[H(1-U')]=\Pr(+,+,-)=E[F'(Z-J_0)]/2$, since the latter product counts both permutations with the minus on a side input, and $F'=0$ when closed. This identity holds after integration. Substitution gives
$$
 V=3E[F'(U-(A+B+J_0)/2)],\qquad \mu=E[AU'+F'(3Z-J_0)/2]. \tag{2}
$$
Now the integrands in (2) and all charges in (1) vanish on closed edges. If just one coordinate is positive, both directions are open, as when both are positive.

Fix $L$ and couple shell and rebuilt modes as in §1 with common marks. Each test (boundary or update with fixed child trits) uses one mode pair and local marks with identical continuous law in both versions. Approximate each output event in probability by finite unions of rational boxes. Approximable sets form a sigma algebra by truncating countable unions to finite ones. Box tests agree in probability as $J\to\infty$ since differences vanish in probability and boundaries have zero mass. Both approximation errors use the same marginal law. Union bound over the finite window and send approximation errors to zero to get convergence for the actual tests.

At finite $L,J$ put $d=|\Pr(1)-1/2|$, $c_0=3\Pr(1,0)$. No fairness correction is made: the circuit argument uses only $\Pr(1,0)=\Pr(0,1)$ (reversal, valid for any bias) and that both raw masses have means $\mu n$ and $(1-\mu)n$ with $|\mu-1/2|\le d$, so both counts are at least $(1/2-d)n-o(n)$ by Chebyshev. The strict gaps $C_{\rm up}<c_{\rm cap}$ and $d_\mu<\beta_{\rm cap}$ at $(C,|\mu-1/2|)$ in §8 permit first large finite $L$, then large finite $J$, so that $c_0<c_{\rm cap}$ and $d<\beta_{\rm cap}$; the calibration coins are unused. Senders within $L+1$, shells or keys extending $\max(J-1,1)$ give radius $J+L+2$. Only $0<\lambda<1$ is used for the depth coupling, so $\lambda=1-10^{-9}$ is as valid as any smaller value; the finite depth $L$ it forces enters no coefficient.

### 3.1 One-hop, exact-product $3$-bridge closure (V18), and coin balancing

Set $A_v=\mathbf1[s_v=0,\sum_{u\sim v}s_u\ge2]$ and $B_v=\mathbf1[v\in C]$ for maximal $0$-bridge components $|C|=3$. Using reserved vertex coins (§2), thin $A_v$ at rate $p_{A,\rm lo}/p_A\in(0,1]$ to $\tilde A_v$ and each $C$ (via min-key coin) at rate $p_{B,\rm lo}/p_B\in(0,1]$ to $\tilde B_v$; set $\tilde s_v=\mathbf1[s_v\lor\tilde A_v\lor\tilde B_v]$ (radius $J+L+6$). Exact thinning gives $\tilde\mu=\mu+p_{A,\rm lo}+p_{B,\rm lo}$, $|\tilde\mu-1/2|\le\max(|\mu_{\rm lo}+p_{A,\rm lo}+p_{B,\rm lo}-1/2|,|\mu_{\rm hi}+p_{A,\rm lo}+p_{B,\rm lo}-1/2|)$, and $\tilde c_0-c_0\le-p_{A,\rm lo}-\frac13p_{B,\rm lo}$. For $p_B=9\,a_B$ (3 $s_x=1$ choices, 3 vertices/component, exact $M$-sub-bin Riemann bounds on $2\phi(n)\,dn$ and $4\times4$ factored $\phi(u)\phi(v)$ lower sums with $G_{16}$ peak $b_v$-splitting, $G_8$ $p_{A,{\rm ac}}$, and $G_8$ peak $H/Q$), $a_B$ sums three disjoint regimes: (i) $b_v<0,a_x>0$ ($M_x=2$, $Q_{\rm cl}^2+Q_{\rm op}Q_{\rm cl}$); (ii) $b_v<0,a_x<0$ ($M_x=2$, $Q_{\rm cl}^2+Q_{\rm op}Q_{\rm cl}$); (iii) $b_v\ge0,a_x>0$ ($M_x=2$, $t_{u\to v}=0$ via $Q_{\rm op}$/open-$u_1$ $Q_{\rm cl}$, $t_{w\to v}=-1$ via closed-$w_1,w_2$ $Q_{\rm cl}$). Ratios use Bernstein positivity $\min_{m_k>0}(f_k/m_k)\le f/m\le\max_{m_k>0}(f_k/m_k)$; closed $(u,u_2)$ gives $R_{\rm cl}\ge\mathbb E[(1-f_1)(1-f_2)]$, open $(u,u_2)$ gives $(F,U)$-monotone $R_{\rm op}\ge\mathbb E[(1-U_1)(1-F_2)+(U_1-F_1)(1-U_2)]$. `closure_lb` certifies $(p_{A,\rm lo},p_{B,\rm lo})$.

## 4. Refresh charge

Multiply probabilities, weights and comparisons by the same positive mass $m$. Write $f,u$ for weighted $F,U$ and reuse $p,q,A,B,P,Q,j$ in weighted units ($j(s)=m j_{\rm old}(s/m)$). Put $G=m-u$, $Z=B-A$, $W_F=f(m-f)/m$, $W_U=uG/m$, $W_0=\max(W_F,W_U)$. Use channel data $(t,\delta,b,h,c)$
$$
 (f,f-A,\lambda p,P-\lambda p,(Q-P)_+),\quad
 (G,B-u,\lambda q,Q-\lambda q,(P-Q)_+).
$$
Let $L$ be $(j(f)-b)_+$ or $(j(u)-b)_+$ respectively. When $t=0$ it vanishes. For $\delta<0$ the outer formula gives $L\le h_+$ and $(t-\delta)L=[ht+b\delta]_+$. For $\delta\ge0$ interpolate or bound beyond the interval by the larger jump, giving
$$
 L\le[h+c\min(1,\delta/Z)]_+,\quad
 tL\le[ht+b\delta]_++[ct/Z-b]_+\delta .
$$
The latter splits $ht+ct\delta/Z$ by adding and subtracting $b\delta$. With no positive lower bound on $Z$, including ties, replace the minimum by one and the second product term by $ct$, valid by $b\delta\ge0$.

In `r_excess`, $b,h,c,L$ have extra factor 1000000000. Use upper endpoints for $h,c,\delta,t$ in monotone bounds and lower endpoints for divisor $Z$ and subtracted $b$. The first product term uses an upper bound on the signed polynomial sum before clipping. Drop the second only for strictly negative upper $\delta$ or $c=0$. This bounds $(t-\min(0,\delta))L$, so divide by any positive lower bound on that factor to tighten $L$. Denote the resulting bounds for $L,tL$ by $E_s,S_s$ (undo the extra factor here).

Full refresh alone ($k_F=k_U=1$) costs $mR\le W_0\max_s E_s/(b_s+E_s)$, zero fraction for zero excess. For $u>0$, $d_F=b_F-b_U f/u>0$, take $k_0=\min(1,b_U/j(u))$ ignoring a zero denominator. If $k_0 j(f)>b_F$, mix in partial positivity redraw until $k_0 j_F^*=b_F$. The conditional branch gives $k_0 j(u)f/u\le b_F-d_F$, so the mixing probability is at most $\min(1,L_F/d_F)$. Otherwise use zero mixing. Final retention $k\ge k_0$, $mR\le(1-k)W_0+k(1-k_F)W_F$ and $W_F\le f$, so
$$
 mR\le W_0 E_U/(b_U+E_U)+\min(W_F,S_F/d_F).
$$
Interchange channels for nonnegativity using $m-f>0$, $d_U=b_U-b_F G/(m-f)>0$, $W_U\le G$. Minimize actual charge, breaking ties in order of no partial refresh, then redrawing positivity, then nonnegativity.

In `r_cost` lower-bound $d_s$ using smallest own budget and conditioning mass and largest other budget and tail. Without both positive lower bounds use $W_0$ for the partial term. Use $W_0$ also for a full term with positive excess but nonpositive lower budget. In `var` raise mass to its upper endpoint and maximize $x(m-x)/m$ up to the least of half this mass and both complementary tail upper bounds (use the smaller true tail for $x$). All cost divisions round up, with the common extra factor cancelling. Thus `refresh` may minimize the three resulting upper bounds.

## 5. Law and uniform error

Use $n=\mathrm{GRID}=12$, $D_0=2^{30}$, $E_0=2^{80}$.
`state` defines controls exactly. Strip the final LF from `witness.b85` and decode by Base85 then LZMA. Interleave sixteen byte planes into 20,556 knots of four little-endian words in `selection` order. Invert zigzag, sum cumulatively four times per channel per half-row and floor from denominators $(1048575,1048575,131071,131071)$ to denominator $D_0$. For each half, `weights` uses the source locations $(k+1/2)/16$ and target locations $x/n$. It clips the target in source index units to the outer knots extended by half a step, takes four consecutive knots as in the code and floors Lagrange weights at scale $D_0$. Interpolate first in the second coordinate (floor again at scale $D_0$), then the first, incorporating the exponential weight of §6 before the final floor. At an exact node the sole weight $D_0$ cancels a scale factor. The zero conditions in `state` and the subsequent integer filters `filt` across rows and `inverse` down columns are part of the definition. No interpolation or filter accuracy is assumed.

At fraction $s$ in $na$ or $nb$, weight centers $-1,0,1,2$ relative to the floor by
$$
 ((1-s)^3,4-6s^2+3s^3,1+3s+3s^2-3s^3,s^3)/6 .
$$
Take tensor products of these convex weights. Mass $S$ uses `m_ctrl` on the full lattice. Other channels use arrays for $-nb$ on the negative half and $nb$ on the positive, storing centers from $-1$. Absent controls are zero, stored ones satisfy $0\le f\le u\le m$, $m/4000\le p,q\le m$ by clipping to mass control $m$. Divide by $S$ to define $F,U,p,q$ (zero if $S=0$), then zero all four on closed edges. Convexity gives $p,q\ge U/4000$ globally. At zero take the positive trace before masking. Boundaries are null.

For $t=b-ra+T=u+v$ from §1 and $W(a,b)=M(t)=e^{-t^2/4}$, reversal gives $t'=u-v$ and the child arguments are $rt\pm N$. Thus
$$
 WW'=e^{-(u^2+v^2)/2},\qquad
 W(b,\ell+N)W(b,\ell-N)=W(a,b)e^{-N^2/2}.
$$
Use $m=W$ in §4, distinguishing the Gaussian coordinates $u,v$ of §1 from the weighted channel $u=WU$ by context. Weighting by $W$ turns child expectations into second-coordinate convolutions at $2\ell$ times $\gamma=1/\sqrt{2\pi}$. Reversed products include the root weight.

### Mass interpolation

Put $A_0=1/4,\ B_0=A_0^2/2+(1+r^4)/768$. Ideal lattice controls are
$M-A_0 M''/n^2+B_0 M^{(4)}/n^4$.
For offset $X$ from $s$ under these weights and $z=s(1-s)$,
$$
 m_1=m_3=0,\quad m_2=1/3,\quad m_4=1/3-z^2,\quad
 m_5=-2z(1-2s)(1+3z)/3,\quad m_6=1/3+10z^3
$$
where $m_i=EX^i$. Hence $|m_5|\le1/\sqrt{90}$ since
$(1+3z)^2\le1.6(1+4z)$ by convexity at $0,1/4$ and $64z^2(1-16z^2)\le1$.
Also $m_6<.49$, $|m_7|\le2m_6$. Binomial expansion for $\nu_i=E(X_b-rX_a)^i$ with independent offsets gives $\nu_1=\nu_3=0,\nu_2=2A_0$, and
$$
 \nu_4=.75-z_b^2-r^4 z_a^2,\quad
 |\nu_5|\le(1+r^5)/\sqrt{90}<.13,\quad
 \nu_6\le.49(1+r^6)+5(r^2+r^4)/3<2,
$$
$$
 |\nu_7|\le.98(1+r^7)+7(r^2+r^5)/9<4,\qquad
 \nu_8\le(2+2r)^2\nu_6<24.
$$
Taylor expansion at $t$ with increment $(X_b-rX_a)/n$ cancels orders 1–3. The coefficients of $M^{(j)}(t)n^{-j}$ are
$$
 \alpha_4=(1-32z_b^2+r^4(1-32z_a^2))/768,\quad
 \alpha_5=\nu_5/120,\quad
 \alpha_6=\nu_6/720-A_0\nu_4/24+B_0A_0,\quad
 \alpha_7=\nu_7/5040-A_0\nu_5/120 .
$$
The remainder is bounded by $\|M^{(8)}\|_\infty(\nu_8/40320+A_0\nu_6/720+B_0\nu_4/24)/n^8$.
Represent $M$ as the characteristic function of $Y\sim N(0,1/2)$. Indeed integration by parts gives $\phi'=-t\phi/2,\ \phi(0)=1$ for this characteristic function, with all derivatives justified by finite Gaussian moments. Its even moments of orders 4,6,8 are $3/4,15/8,105/16$ by integration by parts, giving derivative bounds and $E|Y|^7<3.51$ by Cauchy–Schwarz. With weight $Y^4$ the same inequality gives
$$
 |\alpha_4 M^{(4)}+\alpha_5 M^{(5)}/n|
 \le(3/4)\sqrt{\alpha_4^2+(5/2)(\alpha_5/n)^2}<.0015
$$
using $|\alpha_4|\le1.25/768$, $n\ge8$. As $|\alpha_6|<.0111$, $|\alpha_7|<.0011$ and the parenthesis in the remainder is below $.0024$, the rest costs less than $.04/n^6$.

### Integer rounding

In units of $1/E_0$, `PI` and `GAM` have errors below two. Indeed $\pi=16\arctan(1/5)-4\arctan(1/239)$ since $\tan(2\arctan(1/5))=5/12$ and doubling again gives $120/119$ in the first quadrant. Subtract $\pi/4$. Forty terms apiece leave under one guard unit by alternating series, floors cost at most 800 guard units, then rounding at scale $2^{10}$ costs half a unit. The derivative of $(2x)^{-1/2}$ has magnitude below $.1$ for $x>3$, and the integer square root floors once. `expneg` on $[0,32]$ divides by 1024 and uses degree 24, with Taylor error at most $32^{-25}/25!$ and accumulated Horner floors below $2\cdot2^{-128}$ by geometric series. The recurrence keeps all iterates in $[0,1]$, so each of ten squarings at most doubles the error and adds $2^{-128}$. Nearest rounding leaves error below $2/E_0$.

With $y=t^2/4$ the ideal control equals
$$
 e^{-y}\big[1-A_0(y-1/2)/n^2+B_0(y^2-3y+3/4)/n^4\big].
$$
Using $\lfloor\sqrt2 E_0\rfloor i$ for $|i|\le2^{20}$ and a separate integer root beyond costs under $2^{-60}$ in $t$ including both floors. At retained knots $|t|<10+2^{-60}$, so $y$ error is below $2^{-56}$. On $[0,26]$ the bracket lies in $(0,1.2)$ and the expression has absolute derivative below 2 by differentiation. Constants `_MA`, `_MB` differ from $E_0 A_0,E_0 B_0$ by under 10, so including floors and exponential error the pre-rounding error is below $2\cdot2^{-56}+10^4/E_0<2^{-50}$. Discarded knots have $y>24.99$, where each $y^j e^{-y},\ 0\le j\le2$ decreases. Bounding terms absolutely at 24.99 gives below $3\cdot10^{-11}$ since $\sum_{k=0}^{60}24.99^k/k!>10^{12}/15$. Thus all mass controls lie in $[0,2]$. Including final nearest rounding ($1/(2D_0)$), convexity gives
$$
 \|S-W\|_\infty\le\eta=\mathrm{MERR}/10^{12},\qquad
 \mathrm{MERR}=\lceil10^{12}(.0015/n^4+.04/n^6)\rceil+500=86234.
$$
The support of $S$ lies in $|t|\le10+2^{-60}+2(1+r)/n<10.5$, hence $\int S(a,b)\,db\le2\sqrt\pi+21\eta<3.545$. Replacing $W$ by $S$ times a fixed normalized channel costs at most $\eta$. Here $S$ times each normalized channel recovers its masked spline, even where $S=0$. Both replacements cost $\gamma\eta(2\sqrt\pi+3.545)<2.83\eta$ at most per convolved event, bounding it before expansion. For $P,Q$ double this since each pair of probabilities multiplying weights is disjoint. The allowance for one convolved event in trillionths is $\mathrm{RERR}=\lceil283\,\mathrm{MERR}/100\rceil=244043$.

### Local mass error

The bound $\eta$ is uniform. The same expansion gives a local bound, which `local` uses per base cell. Fix $(a,b)$ with argument $t$. The expansion above is pointwise at $t$: $S-W$ equals $\sum_{j=4}^7\alpha_jM^{(j)}(t)n^{-j}$ plus the remainder, plus the control errors already bounded above: final nearest rounding $1/(2D_0)<4.657\cdot10^{-10}$, discarded knots $<3\cdot10^{-11}$ and pre-rounding error $<2^{-50}$, in total below $4.96\cdot10^{-10}<500\cdot10^{-12}$. Keep the Taylor remainder and the rounding uniform, and bound orders 4–7 by the triangle inequality with $|\alpha_4|\le(1+r^4)/768=5/3072=C_4$, $|\alpha_5|\le .13/120=C_5$, $0<\alpha_6\le313/92160=C_6$, $|\alpha_7|<.0011=C_7$. Indeed substitution gives $720\alpha_6=491/256+5z_b^2+10z_b^3+(5z_a^2+10z_a^3)/8$, with $z_a,z_b\in[0,1/4]$. Thus:
$$
 |S-W|(a,b)\le\eta(t)=\sum_{k=4}^7\frac{C_k|M^{(k)}(t)|}{n^k}+\varepsilon_0,\qquad
 \varepsilon_0=\frac{.0024\cdot105/16}{n^8}+\frac{500}{10^{12}} ,
$$
where the first term of $\varepsilon_0$ is the remainder bound $\|M^{(8)}\|_\infty\cdot .0024/n^8$ with $\|M^{(8)}\|_\infty\le EY^8=105/16$.
With $M=e^{-s}$, $s=t^2/4$, differentiation gives $M^{(k)}=e^{-s}p_k(t)$ with $p_4=3/4-3s+s^2$, $p_5=\tfrac t2(-15/4+5s-s^2)$, $p_6=-\tfrac{15}8+\tfrac{45}{16}t^2-\tfrac{15}{32}t^4+\tfrac1{64}t^6$, $p_7=\tfrac{105}{16}t-\tfrac{105}{32}t^3+\tfrac{21}{64}t^5-\tfrac1{128}t^7$ (each $p_{k+1}=p_k'-\tfrac t2p_k$). On a bin $t\in[k/32,(k+1)/32]$ with $|t|\in[a_0,a_1]$ and $s\in[s_0,s_1]=[a_0^2/4,a_1^2/4]$, the factor $e^{-s}\le e^{-s_0}$, and each quadratic in $s$ attains its maximum modulus at an endpoint or at its vertex $3/2$, respectively $5/2$, if inside. `eta_bin` evaluates these maxima exactly in rationals, and bounds $|p_6|,|p_7|$ by interval arithmetic on $[a_0,a_1]$ (parity; each signed monomial takes extrema at endpoints). It bounds $e^{-v}\le(\operatorname{expneg}(y)+2)/E_0$ with $y=\min(\lfloor vE_0\rfloor,32E_0)$, by the error bound of `expneg` and monotonicity, and takes the ceiling at scale $U_0$.

On a base cell $nb\in[i,i+1]$, $na\in[j,j+1]$, we have $t=b-ra+T\in[\,i/n-r(j+1)/n+T,\ (i+1)/n-rj/n+T\,]$. `local` computes exact floors of $32$ times these endpoints, using $r\in[\mathcal R,\mathcal R+1]/(2E_0)$ with the extreme value that lowers, respectively raises, the endpoint. It uses all intersecting bins. By absolute endpoints, negative bins reflect to $-1-k$. The code clears denominators: $2^{6j}$ for the degree-$j$ polynomials on the $1/32$ grid, $2^{86}$ for rescaled arguments, Horner in their squares for even moments. Reversed quantities use $t'=a-rb+T$, the same with $i,j$ exchanged. Hence the direct allowance $\lceil U_0\eta\rceil$ of §7 may be replaced by $\max_k \texttt{eta\_bin}(k)+\lceil U_0\varepsilon_0\rceil$ over the bins of the cell, separately for the reversed slots. Subcells lie in their base cell.

For a convolved event at parent argument $t$ the children have arguments $rt\pm N$. Write $x=rt$, $S_\pm=W_\pm+\delta_\pm$ with $|\delta_\pm|\le\eta(x\pm N)$. Since $S_+S_--W_+W_-$ is even in $N$, each channel combination may be replaced by its symmetrization in the two children. For $A,J_0$ it already lies in $[0,1]$; for $B$ the symmetrization $U_1U_2+F_1G_2+F_2G_1\le U_1+U_2-U_1U_2\le1$; for $P,Q$ the symmetrizations $p_1D_2+p_2D_1+q_1F_2+q_2F_1$ and $p_1G_2+p_2G_1+q_1D_2+q_2D_1$ are at most 2, which is the doubling. Write $\omega\in[0,1]$ for the even channel after this scaling. By reflection the signed linear term is $2\gamma\int\omega\delta_+W_-\,dN$. The product costs at most $\gamma\eta\int|\delta_-|\,dN\le\gamma\eta(21\eta+4M(10.5)/10.5)<10^{-12}$ by the support of $S$ and integrating $|t|M(t)/10.5$ outside.

**Phase averaging.** For the child $(b,\ell+N)$ put $s=\{n(\ell+N)\}$ and $v=\{nb\}$ (fractional parts). At $n=12$ the density of $s$ is at most $577/576$. Indeed it is $h\sum_{j\in\mathbb Z}\phi(h(j+s)-\ell)$ with $h=1/12$ and standard normal density $\phi$. This trapezoidal sum differs from one by at most $h^2\int|\phi''|/8\le1/576$: integrate twice by parts on each interval $[a,a+h]$ with kernel $(y-a)(a+h-y)/2$ and use $|\phi''(y)|\le(y^2+1)\phi(y)$.

For $d(s)=1-32s^2(1-s)^2$, integration of the polynomials $d,m_5$ over $[0,1]$ gives first and second moments $(-1/15,31/63)$ and $(0,10/2079)$ respectively. Since $768\alpha_4=d(s)+d(v)/4$ and $120\alpha_5=m_5(s)-r^5m_5(v)$, bounding the density against each **whole square** yields
$$
 E\alpha_4^2\le\frac{577(31/63+1/30+1/16)}{576\cdot768^2}<10^{-6},\quad
 E\alpha_5^2\le\frac{577(10/2079+1/2880)}{576\cdot120^2}<(3/5000)^2 .
$$
Under uniform $s$, $z_b^2,z_b^3$ average $1/30,1/140$, so $\alpha_6$ averages at most $5953/1935360$. Thus $E\alpha_6^2\le(577/576)C_6(5953/1935360)<(13/4000)^2$. Set $(\widehat C_k)_{4:7}=(1/1000,3/5000,13/4000,C_7)$.
Since $W_+W_-=e^{-x^2/2}e^{-N^2/2}$, each linear term is $2e^{-x^2/2}n^{-k}E[\omega Y_k]$, with $Y_k=\alpha_k p_k(x+Z)$ evaluated at $N=Z$ standard normal. Cauchy–Schwarz gives $E|Y_k|\le\widehat C_k\sqrt{Q_k(x)}$, $Q_k=E[p_k(x+Z)^2]$, without independence. The Gaussian moments $EZ^{2m}=(2m-1)!!$ give
$$
 Q_4=\tfrac{x^8}{256}+\tfrac{x^6}{64}+\tfrac{9x^4}{128}+\tfrac{15x^2}{64}+\tfrac{105}{256},\quad
 Q_5=\tfrac{x^{10}}{1024}+\tfrac{5x^8}{1024}+\tfrac{15x^6}{512}+\tfrac{75x^4}{512}+\tfrac{525x^2}{1024}+\tfrac{945}{1024},
$$
$$
 Q_6=\tfrac{10395}{4096}+\tfrac{2835}{2048}x^2+\tfrac{1575}{4096}x^4+\tfrac{75}{1024}x^6+\tfrac{45}{4096}x^8+\tfrac{3}{2048}x^{10}+\tfrac{1}{4096}x^{12},
$$
$$
 Q_7=\tfrac{135135+72765x^2+19845x^4+3675x^6+525x^8+63x^{10}+7x^{12}+x^{14}}{16384},
$$
all increasing in $|x|$ (nonnegative coefficients of even powers). Also $2\gamma\varepsilon_0\int W=2\sqrt2\,\varepsilon_0<2.829\varepsilon_0$.

For $k=4$, centering $\omega$ at $1/2$ gives $2|E[\omega Y_4]|\le E|Y_4|+|EY_4|$. Put $P(y)=p_4(x+y),f=\phi P$. Expansion gives $E[P'(Z)^2]\le4Q_4,E[P''(Z)^2]\le12Q_4$ by coefficient comparison. Hence $\int|f''|\le(\sqrt2+4+\sqrt{12})\sqrt{Q_4}<9\sqrt{Q_4}$ by the product rule and Cauchy–Schwarz. Apply the same shifted trapezoid bound to $f$ at each $s$, then integrate against $\alpha_4$. Its uniform mean has modulus $\le19/46080$; $EP(Z)=(x^4-6x^2+3)/16$. Thus
$$
 |EY_4|\le(19/46080)|EP(Z)|+13\cdot10^{-6}\sqrt{Q_4}
$$
since $9C_4/1152<13\cdot10^{-6}$. In the convolution replace $\widehat C_4\sqrt{Q_4}$ by $(1013/2000000)\sqrt{Q_4}+(19/1474560)|x^4-6x^2+3|$ (last modulus bounded at endpoints and vertex in $x^2$).
 `rho_bin` bounds $e^{-x^2/2}\le e^{-x_0^2/2}$ and $Q_k(x)\le Q_k(x_1)$ for $|x|\in[x_0,x_1]=[a_0\mathcal R/(2E_0),\,a_1(\mathcal R+1)/(2E_0)]$, with square roots rounded up. Thus for $A,B,J_0$ the allowance $\lceil U_0\mathrm{RERR}/10^{12}\rceil$ may be replaced by $\max_k\texttt{rho\_bin}(k)+\lceil U_0(2.829\varepsilon_0+10^{-12})\rceil$, and for $P,Q$ by twice the bin term plus the doubled constant, rounded up. `local` takes the minimum with the uniform allowances, which remain valid.

## 6. Exact controls and convolution

### Two-table exponential

For the integer argument $t$ to `mass_pair`, use zero for both outputs when $|t|\ge10E_0$. Otherwise let $y=\lfloor t^2/(4E_0)\rfloor$, and put $v=\operatorname{expneg}(y)$ in the integer units of §5. Write $f$ here for the integer bracket in `mass_pair`. The scalar specification for the mass control and interpolation weight is
$$
 \left(\left\lfloor\frac{fv+2^{129}}{2^{130}}\right\rfloor,
       \left\lfloor\frac v{2^{50}}\right\rfloor\right).
$$
Indeed $E_0^2/D_0=2^{130}$ and $E_0/D_0=2^{50}$. The first integer specifies `m_ctrl` at the argument given there. To recover both integers decompose
$$
 y/E_0=i/16+j/4096+r_0/E_0,\qquad
 i=\lfloor y/2^{76}\rfloor,\quad j=\lfloor y/2^{68}\rfloor\bmod256,\quad 0\le r_0<2^{68}.
$$
The first two exponentials use `expneg` tables ($i<400$). At $x=r_0/E_0<2^{-12}$ the third uses $1-x+x^2/2-x^3/6+x^4/24$. Flooring $r_0^2/E_0$ inside the bracket costs at most $x^2/24$ scaled units, then the final floor of the positive term costs below one (consecutive floors of divisions by 24 and $2^{160}$ equal one floor). The Taylor error costs at most $E_0\,2^{-60}/120$. All three factors lie between 0 and $E_0$, by the recurrence and the displayed polynomial with its floors. Telescoping the product, including both table errors, the product floor and the comparison to $v$, gives
$$
 |w-v| < E_0\,2^{-60}/120+10 < 2^{14}
$$
for the candidate integer `w`.

The bracket satisfies $0<f<2E_0$. Indeed `_MA` is $E_0/4$ and `_MB` is between zero and $E_0/16$, so
$$
 |f-E_0|\le 26E_0/(4n^2)+(26^2+3\cdot26+2)E_0/(16n^4)+2<E_0.
$$
Replacing $v$ by $w$ moves the first numerator by less than $2^{95}$. For that quotient use margin $2^{100}$ and for the second use $2^{19}$. Each bit test adds the margin to the candidate numerator, reduces modulo its denominator and tests for residue below twice the margin. This catches every candidate close enough to a boundary for the quotient to change. Either test triggers exact recomputation of both integers with $v$. Thus the two-table evaluation incurs no additional error.

### Half-line splines

Write $i=\lfloor nb\rfloor,\ j=\lfloor na\rfloor$ for a base cell. Both children start at $b$. Their negative second half is closed exactly for $i<0$ in the cell interior. Use one flag for rows $i-1,\ldots,i+2$. Thus at $i=-1$ even rows 0 and 1 have that side suppressed, and at $i=0$ even row $-1$ keeps it. Mass always stays. Boundaries have zero measure. Direct stencils for `bounds` fit the stored first indices $[-7n-3,22n+3]$ and need second centers through $7n+1$ reflected or $22n+1$ positive.

In mesh units the centered spline at $j$ is $B(x-j+2)$ for
$$
 6B(x)=\sum_{k=0}^4(-1)^k\binom4k(x-k)_+^3 .
$$
Here $B$ denotes a basis function only in this construction. `packed_row` takes negative-side controls through center 1 and positive-side controls from 2. On $x>0$ only centers $-1,0,1$ require corrections, positive minus negative controls times $T_d(x)=B(x+3-d)\mathbf1_{x>0}$ for $d=0,1,2$. Put $T_3=B$. The bulk spans centers $2-P_0$ to $27n+2$, $P_0=16n+6$. This covers the mass since $-7n-1\le i_{\rm row}\le22n+1$ and active controls have $|j-r i_{\rm row}+nT|<10n+1$. Shorter negative nonmass arrays extend by zero.

`trunc_jumps` tabulates derivative jumps of $6T_d$ by differentiating the cubics. A unit jump of order $k$ contributes $(x-s)_+^k/k!$ at knot $s$ (a step for $k=0$). Two such terms convolve to the same form of order $k+l+1$ at the knot sum by integration, since $\int_0^1 t^k(1-t)^l dt=k!l!/(k+l+1)!$ by parts. Thus all convolutions are continuous, and orders 1–3 can jump only at zero, where both factors can have low-order jumps.

For types $u,v$, `profile` accumulates these products. After adding jumps its $d_k$ is $(7-k)!$ times derivative $k$ of $36(T_u*T_v)$ at a panel start from the right. Taylor translation by one gives $\sum_{h\ge k}\binom{7-k}{h-k}d_h$. Bernstein ordinate $r$ scaled by $7!$ on panel $l$ is $b_{r,l}=\sum_{k\le r}\binom rk d_k$ by binomial expansion. Inverting gives the ordinary powers used by `powers`, divided by 36. For indeterminate $Z$ define
$$
 P_k(Z)=\sum_{l=0}^{u+v+1}p_{k,l}Z^l,\qquad
 36p_{k,l}=\binom7k\sum_{r=0}^k(-1)^{k-r}\binom kr b_{r,l},\qquad
 J_k(Z)=P_k(Z)-Z\sum_{h=k}^7\binom hk P_h(Z).
$$
Here $J_k$ takes the right coefficient minus the translated left coefficient. The numerators defining $p$ are divisible by 36. For clarity, direct substitution gives the following finite checks. In each column loop over $k=0,\ldots,7$ and the indicated $l$, taking the maximum absolute remainder modulo 36, then sum absolute coefficients in $Z$ for each $P_k,J_k$ (extend $p$ by zeros and include the final shift in $J_k$). Symmetry fills all other columns.

| $(u,v)$ | 33 | 03 | 13 | 23 | 00 | 11 | 22 | 01 | 02 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| max remainder | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| max norm of $P_k$ | 5040 | 560 | 3234 | 4830 | 525 | 3990 | 4621 | 903 | 525 | 3367 |
| max norm of $J_k$, $4\le k\le7$ | 256 | 560 | 2240 | 560 | 350 | 2240 | 770 | 252 | 560 | 1890 |

### Products and signed digits

Take radix $\mathcal B=2^{96}$. With $nb=i+(1+x)/2$ the cubic weights times 48 have power rows `CF` in `series`. A bulk center $j$ uses exponent $j-2+P_0$ in $\mathcal B$. Apply profile multipliers $P_k(\mathcal B)$ to the products for the ten columns above. `colsprod` combines both orders off the diagonal, doubling for squares. `fullmul` removes common powers of two per operand and interpolates coefficients $C_0,\ldots,C_6$ of the bulk cubic product at $0,\pm1,\pm2,3,\infty$. Removing endpoints and dividing the even parts by argument squared gives $C_2+C_4,C_2+4C_4$ at 1,2. For odd parts divided by argument, $z_t=C_1+t^2 C_3+t^4 C_5$, so $w=(z_2-z_1)/3=C_3+5C_5$, $(z_3-z_1-8w)/40=C_5$. All divisions are exact on whole integers and the removed powers are restored. `shortmul` uses ordinary multiplication.

For consecutive rows with unchanged half-line flag, `tmul` reuses the preceding bulk product's right endpoint value, first derivative and half second derivative as the new left data. Indeed for each cubic in `series`, the three weight rows at $x=1$ are $(0,8,32,8),(0,-12,0,12),(0,6,-12,6)$, and at $-1$ the same three rows shifted one place left. The underlying four rows advance by one, so this identity survives linear combinations and products. The entries in `edges` (reset when the count changes) are updated in fixed product order in `raw56`; without an adjacent predecessor or when crossing to $i=0$, `fullmul` initializes all entries afresh.

After removing the common powers of two as above the left data remain divisible by the removed product factor since they are integer linear combinations of product coefficients. Write the rescaled data as $a_0,a_1,a_2$. The four products at $0,1,-2,\infty$ give $C_0,H,L,C_6$. Thus $E=(H+a_0)/2-C_0-C_6=C_2+C_4$, $O=(H-a_0)/2=C_1+C_3+C_5$. Expansion gives $T=(a_1-O)/2+E+3C_6=C_3+2C_5-C_4$, $V=(a_2-E-15C_6+3T)/2=C_4-2C_5$. Hence $C_3=T+V$ and $6C_5=C_0+4E+64C_6-2O-6C_3+12V-L$, determining the other coefficients by subtraction. The right data are $(H,a_1+4(E+C_4+3C_6),a_2+6C_3+20C_5)$. All divisions are exact, and the powers of two are restored on both the product and the stored data.

`poly` applies the first four columns by shifts and small multipliers. Explicitly, substituting the four unit inputs in order gives
$$
 [\operatorname{poly}(\mathbf e_m)]_k=P_k^{(u,v)}(\mathcal B),\quad
 (u,v)=(3,3),(0,3),(1,3),(2,3)
$$
respectively, by the displayed binomial formula. To check, write $b'=Za+d,\ c'=Zb'+c,\ d'=Zc'+b$ on input $(a,b,c,d)$. Compare coefficients of $Z^0,\ldots,Z^7$ with $p_{k,l}$, replacing each one-lane shift by $Z$. In particular the last four outputs are $(1-Z)^4$ times $35(b'+4c'+d'),21(b'-d'),7(b'-2c'+d'),a-3b'+3c'-d'$. The bulk-only branch in `pp_fast` gives the first column by the same substitution with $a=1$. Linearity proves the identities for signed inputs.

For spline channels $d=u-f,\ G=m-u$, `raw56` computes in order
$$
 u*u-d*d,\quad u*u+2f*G,\quad d*d,\quad 2(p*d+q*f),\quad 2(p*G+q*d)
$$
using convolution $*$. At $i<0$ and $lo+N\le0$ only negative panels and their predecessors are needed. Nonmass channels vanish on the negative half-line, so only $2f*m,2p*m$ in slots two and five survive. Sharing $(p+q)*d$ and adding $q*(f-d)$ or $p*(G-d)$ gives the last two after doubling. These are the weighted $A,B,J_0,P,Q$ before approximation errors, with multiplier $36\gamma/\mathrm{RAW}$ on reduced digits, where $\mathrm{RAW}=n\cdot181440(48D_0)^2$ includes the mesh Jacobian and $181440=36\cdot7!$.

Put $M=101D_0/100$. `packed_row` checks this bound for bulk mass controls. Both traces agree for mass at the three split centers. Thus controls of $m,f,u,d,G,p,q$ lie in $[0,M]$, and each trace correction is bounded by $M$ in magnitude. With $\mathcal R=\lfloor\sqrt2 E_0\rfloor$ (`ROOT`), nonzero mass requires
$$
 -10E_0<\left\lfloor\frac{2jE_0-i_{\rm row}\mathcal R}{2n}\right\rfloor+\lfloor TE_0\rfloor<10E_0 .
$$
Across four consecutive rows the allowed interval for $j$ has length at most $20n+3\mathcal R/(2E_0)+2n/E_0<20n+3$. Hence at most $m_*=20n+4\le324$ bulk positions contribute. For a fixed sum of locations there are at most $m_*$ bulk pairs. Each of the other fifteen ordered type pairs allows at most one pair, since a truncated coefficient has only one location.

The cubic row norms $(48,36,12,8)$ have self-convolution of maximum 3456 and sum 10816. After cancellation each event has multiplicity at most four. Thus a coefficient before profiles is bounded by $4M^2\,3456(m_*+15)$. A final signed digit and, respectively, the sum of absolute jump digits over all seven first powers at any order 4–7 are bounded by
$$
 4M^2\,3456(m_*+15)\,5040<2^{95}-1,\qquad
 4M^2\,10816(256m_*+15\cdot2240)<2^{95}-1.
$$
The inequalities hold even substituting 324. Zeroing locations before profiles preserves the estimates.

### Cropping and extraction

At any cut the lower signed digits contribute in absolute value at most $(2^{95}-1)/(\mathcal B-1)<1/2$ in units of the first retained digit. Adding half a unit and shifting therefore removes them exactly. A mask keeping $L$ digits gives the residue modulo $\mathcal B^L$, valid also for negative coefficients.

To extract panels $lo,\ldots,lo+N-1$, keep also $lo-1$ for jumps. Profile shifts run from 0 to at most 7. Thus `pp_fast` keeps $N+8$ positions beginning at $lo-8$ before profiles, offset by $2P_0$ for bulk pairs and $P_0$ for mixed pairs. It rounds off lower digits as above or shifts left for missing positions. `rowdata` checks $lo-8+2P_0>0$. Truncated pairs start at zero and are inserted directly. Their profiles occupy panels 0 through at most 5, so they can be omitted when $lo>7$ or $lo+N\le0$. Linear combinations, profile products and the one-lane jump shift preserve congruence modulo $\mathcal B^{N+8}$. Rounding off eight lower positions after these operations thus recovers exactly the required coefficients and jumps modulo $\mathcal B^N$.

In `jets` a per-lane bias $2^{95}$ isolates jump digits without carry or borrow. A clear high bit means negative, so complementing low bits then adding one gives the magnitude. The jump sum bound excludes carries between lanes. At zero the lower-order jumps use exact left and right coefficients by the same half-unit rounding and bias, followed by scalar translation. Multiplication by 36 restores the unreduced scale for all jumps. The same exact coefficients also give the signed first-order jumps at zero, one integer $J_{1,r}$ per first-coordinate power $r=0,\ldots,6$, in the unreduced scale; their absolute sum is the stored order-1 jump sum.

For a reduced panel digit $z$ the code first adds $2^{90}$ per lane and requires the top five bits of every lane to vanish. The first violation cannot be hidden by a lower borrow because preceding digits passed. A negative biased digit has residue above $2^{95}$ by the digit bound, and one at least $2^{91}$ is still below $\mathcal B$, so either fails. Hence $-2^{90}\le z<2^{90}$. Multiplying by 9 and adjusting the bias gives $0\le2^{95}+9z<\mathcal B$ independently in each lane. Flipping the high bit converts bias to two's complement. Reading the signed upper 64 bits with little-endian `4xq` gives exactly
$$
 \left\lfloor 9z/2^{32}\right\rfloor=\left\lfloor36z/2^{34}\right\rfloor,
$$
of magnitude at most $9\cdot2^{58}$. Thus each of the $7\cdot8=56$ unreduced input coefficients is floored only at the specified shift.

## 7. Polynomial enclosures

Write a dyadic subcell as
$$
 nb=i+\tfrac12+(d_x+x)/(2h),\qquad na=j+\tfrac12+(d_y+y)/(2h),
 \qquad |x|,|y|\le1,\quad |d_x|,|d_y|\le h-1,\quad h\in\{1,2,4,\dots,64\} .
$$
The output for each weighted quantity is an integer quartic (total degree through four, ordered by degree then by $y$-exponent) and a uniform error, at scale $U_0=\mathrm{UNIT}=2^{40}$. Write $\|p\|$ for the sum of absolute polynomial coefficients, bounding the sup norm on the square and submultiplicative. All `sumprod` calls use ordinary integer inputs of equal lengths, so intermediate packed sums are exact.

**Signed high-word lemma.** Suppose the signed digits $d_i$ of $\sum_{i=0}^{L-1}d_i2^{Ni}$ satisfy $|d_i|<2^{N-2}$. The whole integer fits $NL$ signed bits. At each lane the absolute contribution of all lower digits in that lane's units is below $2^{N-2}/(2^N-1)<1$. Before discarding guards the lane is congruent to $d_i-\epsilon_i$ modulo $2^N$, with $\epsilon_i=0$ or 1. The signed high 64 bits give
$$
 \left\lfloor(d_i-\epsilon_i)/2^{N-64}\right\rfloor .
$$
This differs from $d_i/2^{N-64}$ by at most one, even for a borrow at an exact multiple. The low $NL$ bits suffice for decoding, since higher positions do not affect them.

### Direct maps

At $h=1$, `direct_strip` packs the varying index $j$ in radix $2^{112}$. `cubic_powers` applies `CF` first across the strip, then along it, giving the tensor product of §5. Reversal exchanges which axis supplies the four initial vectors. Reflecting a negative second coordinate reverses its four controls by symmetry of the basis. If this coordinate varies, the strip is split at zero so each side uses its own trace. For $N$ columns the $N+3$ controls supply all four shifts. The cache in `base_direct` stores these freshly evaluated rows for the current law.

Controls fit unsigned 32 bits. Each digit after the first map has magnitude at most $48(2D_0)<2^{37}$. Thus rounding before each shift of $112k$ bits, $k=1,2,3$, exactly discards the lower digits by the geometric bound of §6. Tensor numerators have magnitude at most $48^2(2D_0)$. The multiplier to output units is $U_0/(48^2D_0)=4/9$, encoded as $\lfloor4\cdot2^{48}/9\rfloor$ with 48 guard bits. The resulting digit is bounded by $48^2(2D_0)\lfloor4\cdot2^{48}/9\rfloor<2^{110}$. By the lemma and the multiplier floor, the total error over the 16 coefficients is at most
$$
 16(1+48^2(2D_0)/2^{48})<100 .
$$

For smaller cells `directop` sets $d=2h$, $U=h+d_x+x$, $V=d-U$ and analogously for $y$. The four numerator rows expand
$$
 V^3,\quad 4d^3-6dU^2+3U^3,\quad 4d^3-6dV^2+3V^3,\quad U^3.
$$
The tensor denominator is $36d^6 D_0$. Transposing swaps the two coordinates and `direct` reverses negative-side slices. Each of $U/d,V/d$ has norm at most one, so each numerator divided by $d^3$ has norm at most 13. The 16 monomials use 104-bit lanes with 40 guards. Each exact digit after the dot product has magnitude at most
$$
 16(2D_0)\left(\frac{13^2\,2^{80}}{36D_0}+1\right)<2^{88}<2^{102}.
$$
Weight floors cost at most $16(2D_0)/2^{40}=1/32$ per coefficient. Together with decoding this costs at most $16(1+1/32)<100$.

In both cases $x^4,y^4$ have zero coefficients. Charge the absolute decoded coefficients for exponent pairs $(3,2),(2,3),(3,3)$ to the remainder, plus `M0` $=100+\lceil U_0\eta\rceil$, including the separately rounded-up mass allowance. `approx` lowers this per base cell to the local allowance of §5 ("Local mass error") plus 100.

### Choice of panel and jump correction

The child convolution argument in mesh units is
$$
 2n\ell=2\sqrt2\,nb-na-(2-\sqrt2)nT .
$$
`nominal` replaces $\sqrt2$ by $\mathcal R/E_0$, floors the fractional center term and subtracts the floored signed last product. With the affine variation in `rawop` the argument error is below $1000/E_0$, since $|nb|\le22n$ and $|nT|<6$. Use the polynomial from the panel containing this nominal center, whose integer and fractional parts are given by `divmod` with divisor $E_0$. The fractional numerator $t$ is independent of $j$ because $j$ contributes only $-jE_0$.

In mesh units `jumpweights` uses radius
$$
 \left(\left\lfloor(E_0+2\mathcal R+2)/(2h)\right\rfloor+2\right)/E_0 ,
$$
between $(1+2\sqrt2)/(2h)$ and this plus $3/E_0$, below 1.915. At a knot crossed by the nominal argument, the difference between neighboring panel polynomials is the jump polynomial about that knot. Telescope across all such knots. For each, use the radius minus the center-to-knot distance if positive, raised to each jump order, times the absolute jump sum from §6. This bounds the error since the first-coordinate variable $(d_x+x)/h$ has modulus at most one. Offsets $-3$ through 4 from the center panel suffice. Subcell centers are within 1.915 of the base center, so their integer parts differ by at most two. Base centers move by exactly one panel per decrement of $j$, making six padding panels on each side sufficient. Jump weights including the Gaussian multiplier use 144 guard bits and round upward by floor plus one. They multiply the untruncated jump sums. Reserve one output unit for the final right shift.

### Zero-knot absorption

Only the knot at zero carries jumps of orders 1–3, and its first-order jump dominates on the line where the child argument $\ell$ vanishes. When this knot lies $z$ panels from the center panel and is crossed, `approx` absorbs its first-order part instead of charging it. Write $u=t/E_0+Y$ for the panel variable, $\rho$ for the radius above and $u_0=t/E_0$, so that $|u-u_0|\le\rho$ on the subcell. Put $s=+1$ if $z\ge1$ (knot right of the center) and $s=-1$ otherwise, and $w=s(u-z)$. With the convention that $J_k$ is the right coefficient minus the translated left coefficient, by telescoping across the crossed knots the exact convolution on the far side equals the center polynomial plus $\sum_k(\pm J_k)(u-z)^k$ at this knot plus the jump terms of any intervening knots (orders 4–7, still charged as before), and its first-order part is exactly $J_1(X)\,w_+$ on both sides: for $s=-1$ the left polynomial is the center one minus $J_1(u-z)=J_1w$. The range of $w$ is $[-\alpha,\beta]$ with $\alpha,\beta>0$ (otherwise nothing is absorbed). Three rational quadratics approximate $w_+$ on it with exact uniform errors:

* $q=0$, error $\beta$;
* $q=\frac{\beta}{\alpha+\beta}w+\frac{D}{2}$ with $D=\alpha\beta/(\alpha+\beta)$: the secant through $(-\alpha,0),(\beta,\beta)$ lies above the convex $w_+$ by at most $D$ (attained at $w=0$), so the shifted secant has error $D/2$;
* $q=\frac{w^2}{2M}+\frac w2+\frac M{16}$ with $M=\max(\alpha,\beta)$: then $w_+-q=\frac{|w|}2-\frac{w^2}{2M}-\frac M{16}$ and $\frac{|w|}2-\frac{w^2}{2M}\in[0,M/8]$ for $|w|\le M$, so the error is $M/16$.

`kink` picks the smallest error $\varepsilon$ and rewrites $q$ as $c_0+c_1u+c_2u^2$ by substituting $w=s(u-z)$. For each first-coordinate power $r$, `approx` adds $\operatorname{round}(J_{1,r}c_k/2^{34})$ to the extracted digit $v_{rk}$, $k=0,1,2$, of the center panel. This is the same scale as the extracted digits of §6, and a runtime check (`require`) enforces $|v_{ik}|\le9\cdot2^{58}$ for every resulting digit, so all digit and decoding bounds of the raw map below hold unchanged. Each rounding moves a digit by at most $1/2$, in addition to the floor error below one already charged for the same digit as an input floor. With weight norm below $2^{46}3^7/2^{64}$ output units per digit (raw map) these 21 roundings cost below $21\cdot2^{45}3^7/2^{64}<1/10$, and one output unit is added to the remainder. The crossing charge for this knot then uses $\lceil\varepsilon\cdot\mathrm{GAM}\,U_0\,2^{144}/(E_0\mathrm{RAW})\rceil$ (floor plus one) times the absolute order-1 jump sum in place of the order-1 weight; orders 2–7 at this knot keep their weights. Since $|X|\le1$, the uniform error $|J_1(X)|\,|w_+-q(w)|\le\varepsilon\sum_r|J_{1,r}|$ bounds what is not absorbed. The truncation charges of the raw map and the quintic tail use the modified digits, so all remaining bounds apply verbatim to the modified panel polynomial. Knots where nothing is crossed are treated as before.

Argument rounding need not preserve panels. Each input spline is bounded by 2 and has variation below 3000 in its second coordinate. On either half its derivative in mesh units is a sum of adjacent differences times nonnegative quadratic splines of integral one by differentiating the basis. Fewer than 710 controls per extended row, differences bounded by 2, zero extensions and a trace jump of at most 2 suffice even counting both halves. By integrating translated differences, each convolution with multiplicities is Lipschitz in mesh units with constant $4\cdot2\cdot3000/n\le3000$. At scale $U_0$ argument error thus costs below one unit. Replacing $\gamma$ by `GAM` divided by $E_0$ costs below one more by the integral bound $4\cdot2\cdot3.545$ from §5.

### Raw map

Let $v_{ik}$ denote the 56 extracted integers, indexed here by powers $0\le i\le6$, $0\le k\le7$. Put
$$
 X=(d_x+x)/h,\qquad Y=(2\mathcal R x-E_0y)/(2hE_0),\qquad
 Q_*=\frac{\mathrm{GAM}\,U_0\,2^{98}}{E_0\,\mathrm{RAW}} .
$$
The exponent $98=34+64$ compensates the input shift and adds 64 guard bits. Since $2\mathrm{GAM}<E_0$ and $\mathrm{RAW}>2^{91}$, $Q_*<2^{46}$. Each target weight $Q_*X^i(t/E_0+Y)^k$ has norm below $2^{46}3^7$ by $\|X\|\le1,\ \|Y\|<2/h,\ 0\le t/E_0<1$. The input floors then cost in total below $56\cdot2^{46}3^7/2^{64}<1$ output unit, including all degrees.

For $h=1$ the retained weights with $i=6$ vanish (degree above five); both dot-product operands are traversed backwards through the other 48 entries. Only error weights for $i+k>5$ can be nonzero: `_TAIL` takes those 35 entries. For zero panels only jump and fixed allowances remain. `rawop` keeps 21 lanes, one per monomial of degree at most five in decreasing $x$-exponent $a$ then increasing $y$-exponent $b$. The bit offset `JX[a+b][b]` equals $128((5-a)(6-a)/2+b)$. For each input weight, bound higher degrees by the sum of absolute coefficients, permitting loss of cancellations.

* At $h=1$, $X=x$. For $0\le j\le k$ expand $\binom kj(t/E_0)^{k-j}Y^j$ by the binomial theorem. Multiply by $Q_*x^i$ and floor each coefficient, exactly the `base` calculation and subsequent shifts. Degrees $i+j>5$ use the absolute floor plus one for each coefficient.
* At $h\ge2$, $\|Y\|<1$. `basis` expands $Q_*X^iY^j$ with nine extra bits (shift $107=98+9$), flooring each coefficient. For a term using $x^l$ from $X^i$ and $y^b$ from $Y^j$ the exponent pair $(l+j-b,b)$ is distinct for fixed $i,j$. Degrees $l+j>5$ are bounded by absolute floors plus one. Translate using nonnegative weights $w_j=\binom kj(t/E_0)^{k-j}$ floored to 60 fractional bits. Since $\sum_j w_j\le128$, basis floors cost at most $128/2^9=1/4$ per retained coefficient. Translation floors applied to exact bases cost below $8Q_*/2^{60}<1/2048$ per coefficient or in total for the discarded norm. For that norm the stored basis bounds dominate the exact norms, so a final floor plus two suffices with the floored translation weights.

In the second branch each translated digit before shifting 69 bits has magnitude below $(128\cdot2^{46}+1)2^{69}<2^{123}$. Biasing each by $2^{58+69}=2^{127}$ therefore gives nonnegative digits below $2^{128}$. Right shift by 69, mask 59 low bits per lane and subtract $2^{58}$ per lane to obtain the signed floors as a packed sum. This last floor costs below one. Both branches thus have retained weight errors below two units per coefficient.

Using $|v_{ik}|\le9\cdot2^{58}$ from §6, each exact packed dot-product digit has magnitude at most
$$
 56(9\cdot2^{58})(2^{46}3^7+2)<2^{126}.
$$
The high-word lemma for $N=128$ now gives total error at most
$$
 21(1+2\cdot56\cdot9\cdot2^{58}/2^{64})<352 .
$$
`approx` restores degree order through four, charges all six decoded quintics by absolute value, and rounds up the dot product of discarded bounds with $|v_{ik}|$ divided by $2^{64}$. Its allowance 512 exceeds $352+1+1+2$, covering the retained errors, input floors, jump shift and the argument and Gaussian errors. `R0` adds $\lceil U_0\,\mathrm{RERR}/10^{12}\rceil$ to 512 for $A,B,J_0$, while `R1` doubles the mass allowance before rounding for $P,Q$. Per base cell `local` lowers both to the local convolution allowances of §5 plus 512.

## 8. Integration, exterior and conclusion

### Quartic estimates

The range bound uses $[0,1]$ for nonconstant even-even monomials and $[-1,1]$ otherwise. `_prod_coeffs` keeps total degrees through four, charging higher terms by absolute products and adding each input error times the other polynomial norm and the error product once. The uniform square mean of $x^iy^j$ is $1/((i+1)(j+1))$ for even-even powers and zero otherwise. Thus the mean at scale 45 uses weights $45,15,15,9,5,9$ for $(0,0),(2,0),(0,2),(4,0),(2,2),(0,4)$. `avgprod` returns $1575$ times the exact mean of the product of the two quartics, including the even-even monomials of total degree 6 and 8 (means $1/7,1/15,1/15,1/7,1/9,1/21,1/25,1/21,1/9$, all dividing 1575), and a ceiling of $1575$ times a remainder bound. For the remainders $E|x^iy^j|=1/((i+1)(j+1))$ gives $E|P|\le\sum|c_{ij}|/((i+1)(j+1))$ (denominators dividing 360), so $sE|P|+rE|Q|+rs$ bounds $|E[(P+e)(Q+d)]-E[PQ]|$ for arbitrary, spatially varying remainders $|e|\le r$, $|d|\le s$ (no cancellation or constancy of $e,d$ is assumed). `_prod_coeffs` retains the pointwise norm charge.

`moments` precomputes the entries $1575 E[P x^i y^j]$ with a zero remainder slot; `avgft` takes their dot product with the other polynomial, preserving the same error charge. In `one` the weighted variables of §4 are used, now with $J=WJ_0$, $e=f-A,\ g=u-B$. By (2) the product for $V$ uses $f'$ times
$$
 2g-J+Z=2u-A-B-J=(u-A)-(J-g)
$$
with factor $3/2$. This last form charges the uncertainty of $B$ only once. The density uses $(f'(3Z-J)+2Au')/2$, distributing the two over both mean and error. Since the reversed weight supplies $W'$, the Gaussian factor $WW'$ is included. At scale $360U_0^2$ the $V$ charge is $\lceil12(v+t)/35\rceil$ from the $1575$-scaled `avgprod` pair $(v,t)$; the density center is $\lfloor4(x+2w)/35\rfloor$ with radius $\lceil4(y+2r)/35\rceil+1$, the $+1$ covering the center floor. Keep the density center and radius separately.

For residuals of certain sign use signed means with error. Otherwise `l1` bounds 180 times the mean absolute value. Let $a,b,c$ be the absolute constant and linear coefficients with $b\ge c$ after exchanging axes. Symmetry allows each sign change. For independent uniform $X,Y$ on $[-1,1]$ and $c>0$,
$$
 180\,\mathbb E|a+bX+cY|
 =180a+\frac{15}{bc}\big((b+c-a)_+^3-(b-c-a)_+^3\big).
$$
Indeed use $|s|=s+2(-s)_+$, integrate the positive ramp twice and divide by four. The other two corner terms vanish. For $a\ge b+c$ use $180a$, and for $c=0,\ a<b$ one integration gives $90b+90a^2/b$. Round up and add 180 times the uniform remainder and the absolute higher coefficients weighted by $180/((i+1)(j+1))$, rounding $22.5$ up to 23.

Use $2g_-=|g|-g$ for uncertain sign. `ea` and `ga` then bound 360 times the cell means of $|e|,g_-$ in weighted units. Multiply by upper bounds for $u'-f',2f'$ for the first two charges in (1), except that where $e$ has one sign $E[(u'-f')|e|]=\pm E[(u'-f')e]$ and where $g\le0$, $E[2f'g_-]=-2E[f'g]$ are also bounded by `avgprod` at scale $360/1575=8/35$ (rounded up), and the minimum is taken. The §4 refresh return bounds $mR$ pointwise on the cell, so its charge uses $E[W']\le\lceil\mathrm{mean}(m')/45\rceil+t_{m'}$ in place of $\sup W'$ when smaller. For the square terms use one integrated weighted factor and one uniform unweighted bound. If $H$ bounds the weighted factor and $m_0$ lower-bounds mass in the same integer units, the unweighted factor is bounded by $\min(1,H/\max(1,m_0))$. For $m_0\le0$ this is 1 unless $H=0$, which forces zero since $W>0$. Multiply the squares and the separate residual diagnostics by an upper bound for $W'$.

### Domain and polar bound

`bounds` uses indices in $[-7n,22n)$ with at least one nonnegative and $|i-j|\le7n$. It covers all open points with $a,b<22$ and $|a-b|<7$, up to null boundaries. Put $\rho^2=u^2+v^2$ in §1 coordinates and $R_*=597/100$. Both coordinates $a,b$ have linear part of norm $\sqrt{12}$ and constant $-T/\sigma$. Thus $22+T/\sigma=20.785\ldots>R_*\sqrt{12}=20.680\ldots$ and $7(1+r)/2=5.974\ldots>R_*$ show that omitted open points have $\rho>R_*$.

On each base rectangle the sum and difference of $nb,na$ are within one of $s=i+j+1,d=i-j$. Squaring endpoints gives $292893<10^6\sigma<292894$ and $1707106<10^6(1+r)<1707107$. Since $|s|\le44n$ and $2\cdot10^6T=-711605.8$, we have $292894+(44+5.8)n<293893$ at $n=12$. Thus lower bounds for $2n\,10^6|u|,2n\,10^6|v|$ are
$$
 U_*=\max(0,|292893s-711600n|-293893),\qquad
 V_*=1707106\max(0,|d|-1).
$$
Thus `inner(i)` rejects only if $U_*^2+V_*^2>(20000n\cdot597)^2$, certifying $\rho>R_*$ throughout. For fixed $i$ the left side is convex in $j$ since each squared term is the square of a nonnegative convex function. Passing integers therefore fill the interval between first and last. Both index tests are symmetric, so the retained union and its complement are invariant under reversal.

For open points at radius $\rho\ge R_*$, $u/\rho>T/R_*-\kappa>-1/4$. The angular fraction is below $7/12$ since $\cos(7\pi/12)=-(\sqrt6-\sqrt2)/4<-1/4$. Integrating $\rho e^{-\rho^2/2}$ bounds the omitted open mass by
$$
 \frac7{12}e^{-R_*^2/2}
 \le\frac{7}{12E_0}\left(\operatorname{expneg}(\lfloor E_0\,597^2/20000\rfloor)+2\right).
$$
This uses monotonicity and §5. Round the right side up to a multiple $\tau$ of $10^{-12}$.

### Joint crossing charge

Return to unweighted §3 notation. Apply (2) globally before restricting the mixed-depth inequality. Reversing $Hg'$ gives $H'g$, so $C$ is bounded by three times the expectation of
$$
 F'[g+(Z-J_0)/2]+ Z'|e|-e'g+2w'g_-+2Z'R_F+2w'R_U .
$$
On the retained region every reversal leading to (1) still holds. Outside, combine $F'g-e'g=A'g$. Since $0\le w'\le A'$,
$$
 A'g+2w'g_-+2w'R_U\le A'(|U-B|+2U(1-U)).
$$
The other correction is at most $Z'(|F-A|+2F(1-F))$. For $0\le t,s\le1$,
$$
 |t-s|+2t(1-t)\le\max(t,1-t)+2t(1-t)\le9/8
$$
by completing the square on each half interval. Now $A'+Z'=B'\le1$ and $F'(Z-J_0)/2\le1/2$, giving $3(9/8+1/2)=39/8$ on open edges. All terms vanish on closed edges. Hence the joint exterior allowance is $39\tau/8$.

### Exact replay

Each visit in `integrate` either charges its nine integers with weight $4096/h^2$ (`AREA` $=4096$, exact for all dyadic $h\le64$), replaces the cell by all four children, charges the cell through its four quadrants (symbol 2, below), or halves the cell along $x$ or $y$ (symbols 4 and 5, below), each half then reading its own symbol recursively (0 charge, 4/5 halve again). The choice is read from a fixed table `SPLITBITS` (base85 of a raw-LZMA2 string of 3-bit symbols, packed from the low bits, one symbol per visit in row order and depth-first order: 0 charge, 1 replace by the four children without charging the parent, 2 quadrant charge, 4 halve along $x$, 5 halve along $y$); `split_bits` walks the visit structure of every row, checks the decoded length, rejects symbols 3, 6 and 7, refuses symbols 1 and 2 at $h=64$ and halving at odd weight, and records each row's charged cells and halving trees for `integrate`. The table was chosen offline and affects only accuracy and running time, since every leaf enclosure is a valid one-sided bound for its own subcell or piece and the four children, the four quadrants and the two halves each tile the parent exactly.

**Restrictions.** For a quadrant (symbol 2) substitute $x=(x'+s)/2,y=(y'+s')/2$, $s,s'=\pm1$ in each of the 13 quartics from §7. In the resulting $16Q$, the coefficient of $x'^ay'^b$ is $\sum_{i\ge a,j\ge b} c_{ij}\binom ia\binom jb s^{i-a}s'^{j-b}2^{4-i-j}$: scale by degree and Taylor shift twice. For a half (4 or 5) transform only one variable: e.g. for $x$, use $j=b$ and omit the factors $\binom jb s'^{j-b}2^{-j}$. In each substitution the uniform measure maps to the uniform measure on that piece, and the error bound remains valid. Flooring 15 coefficients adds at most 15 to it since monomials have modulus at most one. Thus `one` gives the same sort of nine charges on each piece.

`_q0` substitutes the first coordinate, applying the factors $2^{4-i-j}$ once; `_q1` translates the second then takes signed right shifts by four. For halves `_h0` and `_h1` apply the corresponding single-axis binomial sums with signed shifts by the indicated powers of two. All shifts round down.

Quadrants have weight $4096/(4h^2)$; each halving divides the current weight by two, guarded against odd weight. These pieces tile the parent, so summation is exact. Divide totals by $4096\cdot360U_0^2\cdot8\pi n^2$. For upper bounds use $(\mathrm{PI}-2)/E_0$ for nonnegative numerators and $(\mathrm{PI}+2)/E_0$ otherwise. Negation gives the lower density bound. In (2) the $V$ integrand is at most 3 and density lies in $[0,3/2]$ by $J_0\le Z,\ A+Z\le1$. The two residual diagnostics are bounded by 1 each, $R\le1/2$, and the three remaining charges by $1,2,3$. Add these individual allowances times $\tau$ and round outward at denominator $10^{12}$. The cost using these diagnostics includes at least the interior bound plus $(3+6/2+3(1+2+3))\tau=24\tau$. Hence one may subtract exactly $(24-39/8)\tau=153\tau/8$ from that sum. Writing $v,r,x,y,z$ for the rounded bounds on $V,ER,E[D'|e|],E[2F'g_-],E[e^2+g_-^2]$, respectively, gives
$$
 C\le C_{\rm up}=v+6r+3(x+y+z)-153\tau/8 .
$$

The two batches in proof.md partition all rows $-84,\ldots,263$. Compare each freshly integrated nine-integer subtotal to its checkpoint before summing. Only the joint sum is rounded by `finish`. The SHA-256 (including the terminal LF) of `witness.b85` is `7e1e27d19ebad9992388e909bd9e3fb1dd775c7067a26ecbf2b99531102048c5`. The table lists all rational fields of the Grid 12 output.

| Field | Rational value |
|---|---:|
| `T` | $-141987/400000$ |
| `tail_mass_up` | $1329/125000000000$ |
| `V_up` | $14942739957/125000000000$ |
| `mu_lo` | $124910085591/250000000000$ |
| `mu_hi` | $49964126821/100000000000$ |
| `abs_e_up` | $4817451/1000000000000$ |
| `neg_g_up` | $2259537/1000000000000$ |
| `R_up` | $52051/500000000000$ |
| `eD_up` | $770601/500000000000$ |
| `gF2_up` | $119439/200000000000$ |
| `squares_up` | $37943/1000000000000$ |
| `C_up` | $119574991659/1000000000000$ |
| `d_mu` | $89914409/250000000000$ |
| `fair_up` | $23986929859/200000000000$ |
| `p_closure_lo` | $15360563/200000000000$ |
| `p_bridge_lo` | $70598403/250000000000$ |
| `c_cert` | $119404057641/1000000000000$ |
| `b_cert` | $232319/500000000000$ |
| `L_plus_d` | $52113684588555858029/9950338136750000000$ |

The density endpoint deviation is $d_\mu=228199/500000000000$. The next strictly larger multiples of $10^{-12}$ above $C_{\rm up}$ and $d_\mu$ are $c_{\rm cap}$ and $\beta_{\rm cap}$, each strictly above the corresponding certified value. Section 3 therefore proves the Tree Theorem. `cut_cert.py` computes the last row as $1+(1/2-\beta_{\rm cap})/c_{\rm cap}+498696181/10000000000$. The replay independently checks this coefficient and runs both parts of `gain.py` for the increment proved in `proof.md`.
