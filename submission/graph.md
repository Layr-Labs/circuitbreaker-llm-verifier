# Fair cut from two modes
**Tree Theorem.** Set$T=-4437/12500$,$c_{cap}=11931711440871/100000000000000$,$\beta_{cap}=0$.On infinite cubic tree automorphism-equivariant finite-radius rule on i.i.d.vert. labels has bit marginal$\mu$satisfying$\mu=1/2$&
$$c_0=\frac32\Pr(s_i\ne s_j)<c_{cap}$$
on every edge.$\Pr(1,0)=\Pr(0,1)<c_{cap}/3$by reversal.
Directed-edge law,Gaussian limit;coupling controls truncation.Bits/bias §3;§§4–8 bounds.
## 1.Gaussian modes
For$i\to j$let$S_k$be$2^k$verts. on$i$side of deleted edge at distance$k$from$i$.W/ indep. standard normal vert. labels$\xi$take
$$X^{(J)}_{i\to j}=J^{-1/2}\sum_{k=0}^{J-1}2^{-k/2}\sum_{w\in S_k}\xi_w .$$
Each normalized shell standard normal(orthogonal invariance);opposite modes/shells:disjoint labels.At other neighbors$i_1,i_2$,shifting shells gives
$$
(X^{(J)}_{i_1\to i}+X^{(J)}_{i_2\to i})/\sqrt2-X^{(J)}_{i\to j}
=J^{-1/2}\big(2^{-J/2}\sum_{w\in S_J}\xi_w-\xi_i\big),
$$
of mean square$2/J$.
On fixed finite subtree keep entering modes(indep. normals,disjointness);rebuild interior modes to this frontier w/ zero defect.Errors:fixed finite defect combinations,$\to0$in mean square.Rebuilt law invariant,$J$-indep.,unchanged on enlargement(old inputs normalized sums of disjoint new ones):weak convergence on fixed windows.
Equivalently start at edge w/ indep. standard normal modes$x,y$.At sender of$x$take
$$x_{1,2}=(x\pm N)/\sqrt2,y_{1,2}=(y+x_{2,1})/\sqrt2$$
for incoming/reverse modes on other edges;recurse both sides,fresh indep. normals$N$.Each split:frontier+fresh normal$\to$orthogonal pair,giving stated law;halves/children use indep. innovations given edge modes/split.
Set$r=1/\sqrt2,\sigma=1-r,\kappa=2\sigma^2$&
$$
u=r(x+y),v=r(x-y),
a=(u-\kappa v-T)/\sigma,b=(u+\kappa v-T)/\sigma .
$$Then$u=T+\sigma(a+b)/2$,$v=(1+r)(b-a)/2$.First map:orthogonal&second has determinant$2\kappa/\sigma^2=4$,giving measure$e^{-(u^2+v^2)/2}dadb/(8\pi)$for edge expectation$E$.Prime denotes reversal,swapping$a,b$.Open edge iff$\max(a,b)>0$,equivalently$u+\kappa|v|>T$.Children have coordinates$$
(b,\ell\pm N),\ell=\sqrt2 b-a/2-\sigma T .
$$
Indeed$b-ra+T=u+v=\sqrt2 x$,$a-rb+T=\sqrt2 y$.At each indicated child these forms give$x\pm N,y+r(x\mp N)$as$\ell-rb+T=x$,$b-r\ell+T=y+rx$.
## 2.Stationary trits&coupled depths
At each vert. take three indep. lists of indep. uniform marks,indep. also of Gaussians&of fresh continuous vert. keys.Assign lists to outgoing directions by number of neighbor keys strictly smaller than receiver's key.Ties:null&cond. on tie-free keys these assignments only permute i.i.d.lists.Reserve indep. vert. coins for calibration.
For directed trit in$\{-1,0,1\}$prescribe tails$F,U$(pos.&nonneg.)&comparison weights$p,q$,Borel in its modes.All vanish when closed.By §5,$0\le F\le U\le1$,$U/4000\le p,q\le1$.Put$D=U-F,G=1-U$.Depth zero thresholds fresh uniform at$F,U$.Trit:sum of its two indicators minus one.Each next depth uses sum$M$of two incoming previous-depth trits excluding receiver.Send raw$\operatorname{sgn} M$when open,$-1$otherwise.
For indep. child draws given split,$H=E_N F_1F_2$counts$M=2$,even when closed(subscripts evaluate at children).On open edges put
$$A=E_N(U_1U_2-D_1D_2),B=E_N(U_1U_2+2F_1G_2),J_0=E_N D_1D_2,$$
$$P=2E_N(p_1D_2+q_1F_2),Q=2E_N(p_1G_2+q_1D_2).$$
Zero all five when closed.$A,B$:raw tails,$Z=B-A$raw zero mass.Pos. sums:two nonnegatives excluding two zeros.Nonneg. sums also allow opposite nonzeros.Factors two:symmetry in$N$.
Map fresh uniform affinely onto raw interval$[0,A],[A,B],[B,1]$,descending trit order.Interval lengths=raw probs.;draw uniform.Threshold$F,U$(pass below,always at 1).Choose$k_F,k_U\in[0,1]$,≥ one$=1$.W/ prob.$1-k_F$replace positivity by nonnegativity$\times$Bernoulli$\alpha=F/U$.W/ prob.$1-k_U$replace negativity by nonpositivity$\times$Bernoulli$\beta=G/(1-F)$.Else keep both;zero for undefined ratios.These preserve law by$U\alpha=F$,$(1-F)\beta=G$.Retain w/ prob.$k$,else redraw from target.Use separate marks&§4 parameters depending only on modes.Split integration preserves Borel measurability by monotone class from boxes.
Cond. law given edge modes:prescribed at every depth by induction.Given split too,children use fixed modes,disjoint deeper randomness;raw calculation applies.Receiving half:indep. further randomness.
Reuse marks across depths.Suppose indicators at consecutive child depths disagree w/ cond. probs. ≤$tp,tq$resp. given child modes.Change one child at time.For other trit$-1,0,+1$,pos. sum tests$0,I_F,I_U$resp.&nonneg. sum tests$I_F,I_U,1$,w/$I$changed child's indicators.Given split,unchanged child indep. of that pair,prescribed law at either depth:raw bounds$t(P,Q)$.
At threshold$s$common interval uniform gives nested events of decreasing probs.Weighting their adjacent jumps by$P,Q$gives disagreement bound$t j(s)$w/
$$
j(s)=\begin{cases}
0&s=0,1,\\
Ps/A&0<s\le A,s<1,\\
P+(Q-P)(s-A)/Z&A<s<B,\\
Q(1-s)/(1-B)&A<s,B\le s<1.
\end{cases}
$$
Interior rows use fractions$(s/A,0,0),(1,(s-A)/Z,0),(1,1,(s-B)/(1-B))$.Null intervals unreachable;middle fraction zero allowed at$0<s=A=B<1$.
Put$j_F^*=k_Fj(F)+(1-k_F)\alpha j(U)$,$j_U^*=k_Uj(U)+(1-k_U)\beta j(F)$.Resampled indicator needs common coin to succeed to disagree,giving these new factors.Set
$$\lambda=999999999/1000000000,k=\min(1,\lambda p/j_F^*,\lambda q/j_U^*)$$
omitting zero denominators.Common full redraw agrees,giving bound$t\lambda(p,q)$.Depths zero/one:disagreement ≤$2U$;$t=8000$suffices even at vanishing weights.
## 3.Crossings,exchangeability&fairness
Bits test pos. sum of three incoming trits.On one edge compare ordinary depth$L$w/ depth$L+1$only across that edge,updating from four side trits at depth$L$.Prob. of any bit difference is ≤$4\cdot8000\lambda^L$by §2.This mixed pair law:indep. of$L$by §2.At each endpoint incoming triple has its ordinary law as given edge modes across input at either depth:indep. of side pair w/ unchanged law.Each triple:unconditionally exchangeable by tree symmetry,even w/ closed edges.
Put$e=F-A$,$g=U-B$,$g_-=(-g)_+$&$w=\mathbf1_{open}(A-H)$.On open edges$w,Z$count sums 1&0.One bit needs$M=2$,or$M=1$w/ nonneg. reverse input,or$M=0$w/ pos. reverse input.Its density is
$$\mu=E[H(1-U')+AU'+ZF'].$$
On closed edges$M=2$:necessary.W/ raw across inputs on open edges,crossing one to zero requires$M=2,M'\le-1$.Sums 1 or 0 would need$M'\ge0$or$M'>0$,forcing opposite bit one.Raw directed prob. is ≤$E[H(1-B')]$,covering closed edges since then$B'=0$.
For$s=F,U$let$R_s=(1-kk_s)s(1-s)$&$R=\max(R_F,R_U)$.W/ raw tail$z=A,B$resp.,retained threshold moves downward w/ prob.$(z-s)_+$by common interval draw.When resampled,its covariance w/ raw indicator:zero for full redraw&for partial redraw equals$\alpha(\min(A,U)-AU)$or$\beta(\min(B,F)-BF)$by conditioning on draw.Both:nonneg.Downward prob. is ≤$z(1-s)\le(z-s)_++s(1-s)$.Total mismatch:signed increase plus twice downward mass,so ≤$|e|+2R_F$or$g+2g_-+2R_U$.
New directed crossing needs bit rise at tail or bit fall at head.By reversal these probs. sum to tail change prob.,requiring reverse positivity mismatch at$M=0$or nonnegativity mismatch at$M=1$.Both mismatches vanish on closed edges,though$H$need not vanish there.By cond. independence of halves&reversal mixed cost$C=3\Pr(1,0)$satisfies
$$C/3\le E[H(1-B')+Z'(|e|+2R_F)+w'(g+2g_-+2R_U)].$$
Set$V=3E[H(1-U')+F'g]$.Within expectation$Hg'$becomes$H'g$&$(H'+w')g=A'g$as$g=0$on closed edges.Excluding refresh,correction over$V/3$so integrates$Z'|e|-eg'+2w'g_-$by reversal.Substitute$Z=D+e-g$.Then$-g'(|e|+e)\le2g_-'e_+$.Reverse this bound&use$w+e_+\le F+(-e)_+$.Writing$e_-=(-e)_+$,reversal cancels cross terms:$E[e'|e|]=E[e_+'e_+-e_-'e_-]\le E e_+^2$.Use$2e_-'g_-\le(e_-')^2+g_-^2$&$Z'+w'\le1$(disjoint sums),so$Z'R_F+w'R_U\le R$.So
$$C\le V+3E[D'|e|+2F'g_-+e^2+g_-^2]+6ER.\tag{1}$$
By exchangeability$E[H(1-U')]=\Pr(+,+,-)=E[F'(Z-J_0)]/2$,as latter product counts both permutations w/ minus on side input&$F'=0$when closed.This identity holds after integration.Substitution gives
$$V=3E[F'(U-(A+B+J_0)/2)],\mu=E[AU'+F'(3Z-J_0)/2].\tag{2}$$
Now integrands in(2)&all charges in(1)vanish on closed edges.If just one coordinate:pos.,both directions:open,as when both:pos.
Fix$L$&couple shell&rebuilt modes as in §1 w/ common marks.Each test(boundary or update w/ fixed child trits)uses one mode pair&local marks w/ identical continuous law in both versions.Approximate each output event in prob. by finite unions of rational boxes.Approximable sets form sigma algebra by truncating countable unions to finite ones.Box tests agree in prob. as$J\to\infty$as differences vanish in prob.&boundaries have zero mass.Both approximation errors use same marginal law.Union bound over finite window&send approximation errors to zero to get convergence for actual tests.
### 3.1 Fair closure by supported forks and bridges
Work on the original finite-depth bit field $s$ of §3. Write $d(v)=\sum_{u\sim v}s_u$ and $U_*=\{v:s_v=0,d(v)\ge1\}$. Define all tests **before** any changes:

* $A_*$: zero with $d\ge2$. On it let $b_*=1$ for $d=2$ with the zero neighbour in $U_*$, else 0; set 0 off it.
* $C_*$: zero with $d=1$ and both zero neighbours in $U_*$.
* $L_*$: zero with $d=1$, one zero neighbour in $U_*$, the other a zero with $d=0$ whose two other neighbours are in $U_*$. Call the latter zero the bare fork of this limb.
* $G_*$ (bridge): zero with $d=0$, with one neighbour of degree $d=0$ and two **twigs**. Each twig is a zero with $d=1$ and its other zero neighbour in $U_*$. The degree-zero neighbour of the bridge is not used in the flip.
* $P_*$: vertices of $U_*$ with at least one neighbour in $U_*$.

Use proof §A.4 and §10 below. We need
$$E[\mathbf1_{A_*}(2d-3+b_*)]>a_*,\quad\Pr(C_*)>c_*,\quad\Pr(C_*\cup L_*)>c_*+f_*,\quad\Pr(G_*)>g_*,\quad\Pr(P_*)>p_*,$$
$$a_*+3c_*+5(f_*+g_*)<1/2-E s_v<p_*.$$
These strict bounds hold in the rebuilt model for all large depths by proof §A.4, `gain.py` and §§8–10. Put $R_{cl}=a_*+c_*+f_*+g_*$. First take depth large enough that the §3 crossing error in cost units is less than the positive gap $c_{cap}-(C_{up}-R_{cl})$, then take the shell length large enough to preserve all strict inequalities and $c_0<c_{cap}+R_{cl}$ by §3. Now use only this finite rule.

Mark $A_*,C_*,G_*$ at rates given by their payouts divided by the respective left sides above. Then mark remaining $C_*\cup L_*$ at rate $f_*/(\Pr(C_*\cup L_*)-c_*)$, thus adding density $f_*$ at cost ≤ five inclusions each. Use fresh independent coins. Form a **union** $F$ of marked vertices, each marked $A_*$ vertex's zero neighbour if $b_*=1$, both zero neighbours of each marked centre or limb, the two remaining neighbours of each such limb's bare fork, and both twigs and their other zero neighbours at each marked bridge. All are zeros. An $A_*$ mark sends $1+b_*\le 2d-3+b_*$ inclusions. Initially $\Pr(v\in F)\le a_*+3c_*+5(f_*+g_*)$: the mean number of inclusions received equals that sent by reversal of each path of length zero, one or two in the tree (interchanging endpoints by an automorphism). Also include both ends of each edge internal to $U_*$ with probability $t$ using independent edge marks, e.g. from the lower-key end, indexed by neighbour rank. At $t=1$ the union contains $P_*$. Its density is continuous in $t$ by conditioning on the initial field and choices, with at most three further trials affecting any vertex. Hence a constant $t\in[0,1]$ makes $\tilde s=s+\mathbf1_F$ exactly fair. This is still equivariant with fixed finite radius. Only existence of these constants for a distribution of cuts is needed.

For $v\in F$ write $d_F(v)$ for its number of neighbours in $F$. Reversal counts changes once at their flipped ends:
$$c_0-\tilde c_0=E[\mathbf1_F(2d-3+d_F)].$$
Indeed edges from $F$ to ones save one, those to unflipped zeros lose one, and internal edges do not change. Every included zero with $d=0$ is a bare fork with all three neighbours included or a marked bridge with at least two included (cost at most one). Every included $d=1$ has at least one included neighbour. Marked centres and limbs and the two twigs of each marked bridge have two, paying one each. A twig has a unique neighbour with $d=0$ among its zero neighbours, so identifies its bridge uniquely; unlike a limb its bridge has another $d=0$ neighbour. Thus these twig payments cannot coincide with each other or with any marked centre or limb. Their expected number per vertex is twice the marking density of bridges by edge reversal. Net bridge gain is therefore at least one per mark. Marked $A_*$ vertices pay at least $2d-3+b_*$ since $d_F\ge b_*$. This proves the decrease is at least $R_{cl}$ and $\tilde c_0<c_{cap}$ without requiring disjoint flip sets.
## 4.Refresh charge
Scale probs.,weights,comparisons by pos. mass$m$.Write$f,u$for weighted$F,U$&reuse$p,q,A,B,P,Q,j$in weighted units($j(s)=m j_{old}(s/m)$).Put$G=m-u$,$Z=B-A$,$W_F=f(m-f)/m$,$W_U=uG/m$,$W_0=\max(W_F,W_U)$.Use channel data$(t,\delta,b,h,c)$
$$
(f,f-A,\lambda p,P-\lambda p,(Q-P)_+),
(G,B-u,\lambda q,Q-\lambda q,(P-Q)_+).
$$Let$L$be$(j(f)-b)_+$or$(j(u)-b)_+$resp.When$t=0$it vanishes.For$\delta<0$outer formula gives$L\le h_+$&$(t-\delta)L=[ht+b\delta]_+$.For$\delta\ge0$interpolate or bound beyond interval by larger jump,giving$$
L\le[h+c\min(1,\delta/Z)]_+,
tL\le[ht+b\delta]_++[ct/Z-b]_+\delta .
$$
Latter splits$ht+ct\delta/Z$by adding&subtracting$b\delta$.W/ no pos. lower bound on$Z$,including ties,replace min by one&second product term by$ct$,valid by$b\delta\ge0$.
In`r_excess`,$b,h,c,L$have extra factor 1000000000.Use upper endpoints for$h,c,\delta,t$in monotone bounds&lower endpoints for divisor$Z$&subtracted$b$.First product term uses upper bound on signed poly. sum before clipping.Drop second only for strictly neg. upper$\delta$or$c=0$.This bounds$(t-\min(0,\delta))L$,so divide by any pos. lower bound on that factor to tighten$L$.Denote resulting bounds for$L,tL$by$E_s,S_s$(undo extra factor here).
Full refresh alone($k_F=k_U=1$)costs$mR\le W_0\max_s E_s/(b_s+E_s)$,zero fraction for zero excess.For$u>0$,$d_F=b_F-b_U f/u>0$,take$k_0=\min(1,b_U/j(u))$ignoring zero denominator.If$k_0 j(f)>b_F$,mix in partial positivity redraw until$k_0 j_F^*=b_F$.Cond. branch gives$k_0 j(u)f/u\le b_F-d_F$,so mixing prob. is ≤$\min(1,L_F/d_F)$.Otherwise use zero mixing.Final retention$k\ge k_0$,$mR\le(1-k)W_0+k(1-k_F)W_F$&$W_F\le f$,so
$$mR\le W_0 E_U/(b_U+E_U)+\min(W_F,S_F/d_F).$$
Interchange channels for nonnegativity via$m-f>0$,$d_U=b_U-b_F G/(m-f)>0$,$W_U\le G$.Minimize actual charge,breaking ties in order of no partial refresh,redrawing positivity,nonnegativity.
In`r_cost`lower-bound$d_s$via smallest own budget&conditioning mass&largest other budget&tail.W/o both pos. lower bounds use$W_0$for partial term.Use$W_0$also for full term w/ pos. excess but nonpositive lower budget.In`var`raise mass to its upper endpoint&maximize$x(m-x)/m$up to least of half this mass&both complementary tail upper bounds(use smaller true tail for$x$).All cost divisions round up,w/ common extra factor cancelling.`refresh`may minimize three resulting upper bounds.
## 5.Law&uniform error
Use$n={GRID}=12$,$D_0=2^{30}$,$E_0=2^{80}$.
`state`defines controls exactly.Strip LF from the first line of `witness.b85`;decode Base85/raw LZMA2. In channel-major `gJ` order (20556 knots/channel) read signed byte residuals then unsigned codes (255 escapes to trailing little-endian uint32 list). Invert zigzag, prefix-sum four times per half-row, reverse, multiply by 8,8,4,4 respectively and add residuals. Floor from denominators$(1048575,1048575,131071,131071)$to denominator$D_0$.Each half:`weights`uses source locations$(k+1/2)/16$,targets$x/n$.It clips target in source index units to outer knots extended by half step,takes four consecutive knots as in code&floors Lagrange weights at scale$D_0$.Interpolate first in second coordinate(floor again at scale$D_0$),first,incorporating exponential weight of §6 before final floor.At exact node sole weight$D_0$cancels scale factor.Before clipping at each positive mass control $b$, subtract from the filtered $F,U$ numerators respectively
$\lfloor(638712(x-\lceil b/4000\rceil)_++500000000)/10^9\rfloor$ with $x$ the corresponding filtered comparison weight $p,q$ before clipping. This rider (third line of `witness.b85`) defines the law, not an error estimate. `state`zero conditions&`filt`/`inverse`filters:definitional;no interpolation/filter accuracy assumed.
At fraction$s$in$na$or$nb$,weight centers$-1,0,1,2$relative to floor by
$$((1-s)^3,4-6s^2+3s^3,1+3s+3s^2-3s^3,s^3)/6 .$$
Take tensor products of these convex weights.Mass$S$uses`m_ctrl`on full lattice.Other channels use arrays for$-nb$on neg. half&$nb$on pos.,storing centers from$-1$.Absent controls:zero,stored ones satisfy$0\le f\le u\le m$,$m/4000\le p,q\le m$by clipping to mass control$m$.Divide by$S$to define$F,U,p,q$(zero if$S=0$),zero all four on closed edges.Convexity gives$p,q\ge U/4000$globally.At zero take pos. trace before masking.Boundaries:null.
For$t=b-ra+T=u+v$from §1&$W(a,b)=M(t)=e^{-t^2/4}$,reversal gives$t'=u-v$&child arguments are$rt\pm N$.So
$$
WW'=e^{-(u^2+v^2)/2},
W(b,\ell+N)W(b,\ell-N)=W(a,b)e^{-N^2/2}.
$$
Use$m=W$in §4,distinguishing Gaussian coordinates$u,v$of §1 from weighted channel$u=WU$by context.Weighting by$W$turns child expectations into second-coordinate convolutions at$2\ell$times$\gamma=1/\sqrt{2\pi}$.Reversed products include root weight.
### Mass interpolation
Put$A_0=1/4,B_0=A_0^2/2+(1+r^4)/768$.Ideal lattice controls are
$M-A_0 M''/n^2+B_0 M^{(4)}/n^4$.
For offset$X$from$s$under these weights&$z=s(1-s)$,
$$
m_1=m_3=0,m_2=1/3,m_4=1/3-z^2,
m_5=-2z(1-2s)(1+3z)/3,m_6=1/3+10z^3
$$
where$m_i=EX^i$.$|m_5|\le1/\sqrt{90}$as
$(1+3z)^2\le1.6(1+4z)$by convexity at$0,1/4$&$64z^2(1-16z^2)\le1$.
Also$m_6<.49$,$|m_7|\le2m_6$.Binomial expansion for$\nu_i=E(X_b-rX_a)^i$w/ indep. offsets gives$\nu_1=\nu_3=0,\nu_2=2A_0$&
$$
\nu_4=.75-z_b^2-r^4 z_a^2,
|\nu_5|\le(1+r^5)/\sqrt{90}<.13,
\nu_6\le.49(1+r^6)+5(r^2+r^4)/3<2,
$$
$$
|\nu_7|\le.98(1+r^7)+7(r^2+r^5)/9<4,
\nu_8\le(2+2r)^2\nu_6<24.
$$Taylor expansion at$t$w/ increment$(X_b-rX_a)/n$cancels orders 1–3.Coeffs of$M^{(j)}(t)n^{-j}$are$$
\alpha_4=(1-32z_b^2+r^4(1-32z_a^2))/768,
\alpha_5=\nu_5/120,
\alpha_6=\nu_6/720-A_0\nu_4/24+B_0A_0,
\alpha_7=\nu_7/5040-A_0\nu_5/120 .
$$
Remainder bounded by$\|M^{(8)}\|_\infty(\nu_8/40320+A_0\nu_6/720+B_0\nu_4/24)/n^8$.
Represent$M$as characteristic function of$Y\sim N(0,1/2)$;integration by parts gives$\phi'=-t\phi/2,\phi(0)=1$for it,derivatives justified by finite Gaussian moments.Its even moments of orders 4,6,8 are$3/4,15/8,105/16$by integration by parts,giving derivative bounds&$E|Y|^7<3.51$by Cauchy–Schwarz.W/ weight$Y^4$same ineq. gives
$$
|\alpha_4 M^{(4)}+\alpha_5 M^{(5)}/n|
\le(3/4)\sqrt{\alpha_4^2+(5/2)(\alpha_5/n)^2}<.0015
$$
via$|\alpha_4|\le1.25/768$,$n\ge8$.As$|\alpha_6|<.0111$,$|\alpha_7|<.0011$&parenthesis in remainder:below$.0024$,rest costs less than$.04/n^6$.
### Int. rounding
In$1/E_0$units,`PI`,`GAM`errors$<2$.Indeed$\pi=16\arctan(1/5)-4\arctan(1/239)$as$\tan(2\arctan(1/5))=5/12$&doubling again gives$120/119$in first quadrant.Subtract$\pi/4$.Forty terms apiece:$<1$guard unit(alternating series);floors$\le800$guard units;rounding at$2^{10}$:half unit.Derivative of$(2x)^{-1/2}$:$<.1$for$x>3$;int. root floors once.`expneg`on$[0,32]$divides by 1024&uses degree 24,w/ Taylor error ≤$32^{-25}/25!$&accumulated Horner floors below$2\cdot2^{-128}$by geometric series.Recurrence keeps all iterates in$[0,1]$,so each of ten squarings ≤ doubles error&adds$2^{-128}$.Nearest rounding leaves error below$2/E_0$.
W/$y=t^2/4$ideal control equals
$$e^{-y}\big[1-A_0(y-1/2)/n^2+B_0(y^2-3y+3/4)/n^4\big].$$
Via$\lfloor\sqrt2 E_0\rfloor i$for$|i|\le2^{20}$&separate int. root beyond costs under$2^{-60}$in$t$including both floors.Retained knots$|t|<10+2^{-60}$,so$y$error$<2^{-56}$.On$[0,26]$bracket in$(0,1.2)$;abs. derivative$<2$by differentiation.`_MA`,`_MB`differ from$E_0 A_0,E_0 B_0$by$<10$;w/ floors/exponential error,pre-rounding error$<2\cdot2^{-56}+10^4/E_0<2^{-50}$.Discarded knots:$y>24.99$,where each$y^j e^{-y},0\le j\le2$decreases.Bounding terms absolutely at 24.99 gives below$3\cdot10^{-11}$as$\sum_{k=0}^{60}24.99^k/k!>10^{12}/15$.All mass controls lie in$[0,2]$.Including final nearest rounding($1/(2D_0)$),convexity gives
$$
\|S-W\|_\infty\le\eta={MERR}/10^{12},
{MERR}=\lceil10^{12}(.0015/n^4+.04/n^6)\rceil+500=86234.
$$
Support of$S$lies in$|t|\le10+2^{-60}+2(1+r)/n<10.5$,so$\int S(a,b)db\le2\sqrt\pi+21\eta<3.545$.Replacing$W$by$S$times fixed normalized channel costs ≤$\eta$.Here$S$times each normalized channel recovers its masked spline,even where$S=0$.Both replacements cost$\gamma\eta(2\sqrt\pi+3.545)<2.83\eta$≤ per convolved event,bounding it before expansion.For$P,Q$double this as each pair of probs. multiplying weights:disjoint.Allowance for one convolved event in trillionths is${RERR}=\lceil283{MERR}/100\rceil=244043$.
### Local mass error
Bound$\eta$uniform;same expansion gives local bound used by`local`per base cell.Fix$(a,b)$w/ argument$t$.Expansion above:pointwise at$t$:$S-W$equals$\sum_{j=4}^7\alpha_jM^{(j)}(t)n^{-j}$plus remainder,plus control errors already bounded above:final nearest rounding$1/(2D_0)<4.657\cdot10^{-10}$,discarded knots$<3\cdot10^{-11}$&pre-rounding error$<2^{-50}$,in total below$4.96\cdot10^{-10}<500\cdot10^{-12}$.Keep Taylor remainder&rounding uniform&bound orders 4–7 by triangle ineq. w/$|\alpha_4|\le(1+r^4)/768=5/3072=C_4$,$|\alpha_5|\le .13/120=C_5$,$0<\alpha_6\le313/92160=C_6$,$|\alpha_7|<.0011=C_7$.Substitution gives$720\alpha_6=491/256+5z_b^2+10z_b^3+(5z_a^2+10z_a^3)/8$,w/$z_a,z_b\in[0,1/4]$.So:
$$
|S-W|(a,b)\le\eta(t)=\sum_{k=4}^7\frac{C_k|M^{(k)}(t)|}{n^k}+\varepsilon_0,
\varepsilon_0=\frac{.0024\cdot105/16}{n^8}+\frac{500}{10^{12}} ,
$$
first term of$\varepsilon_0$:remainder bound$\|M^{(8)}\|_\infty\cdot .0024/n^8$w/$\|M^{(8)}\|_\infty\le EY^8=105/16$.
W/$M=e^{-s}$,$s=t^2/4$,differentiation gives$M^{(k)}=e^{-s}p_k(t)$w/$p_4=3/4-3s+s^2$,$p_5=\frac t2(-15/4+5s-s^2)$,$p_6=-\frac{15}8+\frac{45}{16}t^2-\frac{15}{32}t^4+\frac1{64}t^6$,$p_7=\frac{105}{16}t-\frac{105}{32}t^3+\frac{21}{64}t^5-\frac1{128}t^7$(each$p_{k+1}=p_k'-\frac t2p_k$).On bin$t\in[k/32,(k+1)/32]$w/$|t|\in[a_0,a_1]$&$s\in[s_0,s_1]=[a_0^2/4,a_1^2/4]$,factor$e^{-s}\le e^{-s_0}$&each quadratic in$s$attains its max modulus at endpoint or at its vert.$3/2$,resp.$5/2$,if inside.`eta_bin`evaluates these maxima exactly in rationals&bounds$|p_6|,|p_7|$by interval arithmetic on$[a_0,a_1]$(parity;each signed monomial takes extrema at endpoints).It bounds$e^{-v}\le(\operatorname{expneg}(y)+2)/E_0$w/$y=\min(\lfloor vE_0\rfloor,32E_0)$,by error bound of`expneg`&monotonicity&takes ceiling at scale$U_0$.
On base cell$nb\in[i,i+1]$,$na\in[j,j+1]$,we have$t=b-ra+T\in[i/n-r(j+1)/n+T,(i+1)/n-rj/n+T]$.`local`computes exact floors of$32$times these endpoints,via$r\in[\mathcal R,\mathcal R+1]/(2E_0)$w/ extreme value that lowers,resp. raises,endpoint.It uses all intersecting bins.By abs. endpoints,neg. bins reflect to$-1-k$.Code clears denominators:$2^{6j}$for degree-$j$polys. on$1/32$grid,$2^{86}$for rescaled arguments,Horner in their squares for even moments.Reversed quantities use$t'=a-rb+T$,same w/$i,j$exchanged.Direct allowance$\lceil U_0\eta\rceil$of §7 may be replaced by$\max_k \texttt{eta\_bin}(k)+\lceil U_0\varepsilon_0\rceil$over bins of cell,separately for reversed slots.Subcells lie in their base cell.
Convolved event,parent argument$t$:children$rt\pm N$.Write$x=rt$,$S_\pm=W_\pm+\delta_\pm$w/$|\delta_\pm|\le\eta(x\pm N)$.As$S_+S_--W_+W_-$:even in$N$,each channel combination may be replaced by its symmetrization in two children.For$A,J_0$it already lies in$[0,1]$;for$B$symmetrization$U_1U_2+F_1G_2+F_2G_1\le U_1+U_2-U_1U_2\le1$;for$P,Q$symmetrizations$p_1D_2+p_2D_1+q_1F_2+q_2F_1$&$p_1G_2+p_2G_1+q_1D_2+q_2D_1$are ≤2,which:doubling.Write$\omega\in[0,1]$for even channel after this scaling.By reflection signed linear term is$2\gamma\int\omega\delta_+W_-dN$.Product costs ≤$\gamma\eta\int|\delta_-|dN\le\gamma\eta(21\eta+4M(10.5)/10.5)<10^{-12}$by support of$S$&integrating$|t|M(t)/10.5$outside.
**Phase averaging.** For child$(b,\ell+N)$put$s=\{n(\ell+N)\}$&$v=\{nb\}$(fractional parts).At$n=12$density of$s$is ≤$577/576$.It is$h\sum_{j\in\mathbb Z}\phi(h(j+s)-\ell)$w/$h=1/12$&standard normal density$\phi$.This trapezoidal sum differs from one by ≤$h^2\int|\phi''|/8\le1/576$:integrate twice by parts on each interval$[a,a+h]$w/ kernel$(y-a)(a+h-y)/2$&use$|\phi''(y)|\le(y^2+1)\phi(y)$.
For$d(s)=1-32s^2(1-s)^2$,integration of polys.$d,m_5$over$[0,1]$gives first&second moments$(-1/15,31/63)$&$(0,10/2079)$resp.As$768\alpha_4=d(s)+d(v)/4$&$120\alpha_5=m_5(s)-r^5m_5(v)$,bounding density against each **whole square** yields
$$
E\alpha_4^2\le\frac{577(31/63+1/30+1/16)}{576\cdot768^2}<10^{-6},
E\alpha_5^2\le\frac{577(10/2079+1/2880)}{576\cdot120^2}<(3/5000)^2 .
$$
Under uniform$s$,$z_b^2,z_b^3$average$1/30,1/140$,so$\alpha_6$averages ≤$5953/1935360$.$E\alpha_6^2\le(577/576)C_6(5953/1935360)<(13/4000)^2$.Set$(\widehat C_k)_{4:7}=(1/1000,3/5000,13/4000,C_7)$.
As$W_+W_-=e^{-x^2/2}e^{-N^2/2}$,each linear term is$2e^{-x^2/2}n^{-k}E[\omega Y_k]$,w/$Y_k=\alpha_k p_k(x+Z)$evaluated at$N=Z$standard normal.Cauchy–Schwarz gives$E|Y_k|\le\widehat C_k\sqrt{Q_k(x)}$,$Q_k=E[p_k(x+Z)^2]$,w/o independence.Gaussian moments$EZ^{2m}=(2m-1)!!$give
$$
Q_4=\frac{x^8}{256}+\frac{x^6}{64}+\frac{9x^4}{128}+\frac{15x^2}{64}+\frac{105}{256},
Q_5=\frac{x^{10}}{1024}+\frac{5x^8}{1024}+\frac{15x^6}{512}+\frac{75x^4}{512}+\frac{525x^2}{1024}+\frac{945}{1024},
$$
$$Q_6=\frac{10395}{4096}+\frac{2835}{2048}x^2+\frac{1575}{4096}x^4+\frac{75}{1024}x^6+\frac{45}{4096}x^8+\frac{3}{2048}x^{10}+\frac{1}{4096}x^{12},$$
$$Q_7=\frac{135135+72765x^2+19845x^4+3675x^6+525x^8+63x^{10}+7x^{12}+x^{14}}{16384},$$
all increasing in$|x|$(nonneg. coeffs of even powers).Also$2\gamma\varepsilon_0\int W=2\sqrt2\varepsilon_0<2.829\varepsilon_0$.
For$k=4$,centering$\omega$at$1/2$gives$2|E[\omega Y_4]|\le E|Y_4|+|EY_4|$.Put$P(y)=p_4(x+y),f=\phi P$.Expansion gives$E[P'(Z)^2]\le4Q_4,E[P''(Z)^2]\le12Q_4$by coeff comparison.$\int|f''|\le(\sqrt2+4+\sqrt{12})\sqrt{Q_4}<9\sqrt{Q_4}$by product rule&Cauchy–Schwarz.Apply same shifted trapezoid bound to$f$at each$s$,integrate against$\alpha_4$.Its uniform mean has modulus$\le19/46080$;$EP(Z)=(x^4-6x^2+3)/16$.So
$$|EY_4|\le(19/46080)|EP(Z)|+13\cdot10^{-6}\sqrt{Q_4}$$
as$9C_4/1152<13\cdot10^{-6}$.In convolution replace$\widehat C_4\sqrt{Q_4}$by$(1013/2000000)\sqrt{Q_4}+(19/1474560)|x^4-6x^2+3|$(last modulus bounded at endpoints&vert. in$x^2$).
`rho_bin`bounds$e^{-x^2/2}\le e^{-x_0^2/2}$&$Q_k(x)\le Q_k(x_1)$for$|x|\in[x_0,x_1]=[a_0\mathcal R/(2E_0),a_1(\mathcal R+1)/(2E_0)]$,w/ square roots rounded up.For$A,B,J_0$allowance$\lceil U_0{RERR}/10^{12}\rceil$may be replaced by$\max_k\texttt{rho\_bin}(k)+\lceil U_0(2.829\varepsilon_0+10^{-12})\rceil$&for$P,Q$by twice bin term plus doubled constant,rounded up.`local`takes min w/ uniform allowances,which remain valid.
## 6.Exact controls&convolution
### Two-table exponential
For int. argument$t$to`mass_pair`,use zero for both outputs when$|t|\ge10E_0$.Otherwise let$y=\lfloor t^2/(4E_0)\rfloor$&put$v=\operatorname{expneg}(y)$in int. units of §5.Write$f$here for int. bracket in`mass_pair`.Scalar specification for mass control&interpolation weight is
$$
(\lfloor\frac{fv+2^{129}}{2^{130}}\rfloor,
\lfloor\frac v{2^{50}}\rfloor).
$$Indeed$E_0^2/D_0=2^{130}$&$E_0/D_0=2^{50}$.First int. specifies`m_ctrl`at argument given there.To recover both integers decompose$$
y/E_0=i/16+j/4096+r_0/E_0,
i=\lfloor y/2^{76}\rfloor,j=\lfloor y/2^{68}\rfloor\bmod256,0\le r_0<2^{68}.
$$First two exponentials use`expneg`tables($i<400$).At$x=r_0/E_0<2^{-12}$third uses$1-x+x^2/2-x^3/6+x^4/24$.Flooring$r_0^2/E_0$inside bracket costs ≤$x^2/24$scaled units,final floor of pos. term costs below one(consecutive floors of divisions by 24&$2^{160}$equal one floor).Taylor error costs ≤$E_02^{-60}/120$.All three factors lie between 0&$E_0$,by recurrence&displayed poly. w/ its floors.Telescoping product,including both table errors,product floor&comparison to$v$,gives$$
|w-v| < E_02^{-60}/120+10 < 2^{14}
$$
for candidate int.`w`.
Bracket satisfies$0<f<2E_0$.Indeed`_MA`is$E_0/4$&`_MB`:between zero&$E_0/16$,so
$$|f-E_0|\le 26E_0/(4n^2)+(26^2+3\cdot26+2)E_0/(16n^4)+2<E_0.$$
Replacing$v$by$w$moves first numerator by less than$2^{95}$.For that quotient use margin$2^{100}$&for second use$2^{19}$.Each bit test adds margin to candidate numerator,reduces modulo its denominator&tests for residue below twice margin.This catches every candidate close enough to boundary for quotient to change.Either test triggers exact recomputation of both integers w/$v$.Two-table evaluation incurs no additional error.
### Half-line splines
Write$i=\lfloor nb\rfloor,j=\lfloor na\rfloor$for base cell.Both children start at$b$.Their neg. second half:closed exactly for$i<0$in cell interior.Use one flag for rows$i-1,\ldots,i+2$.At$i=-1$even rows 0&1 have that side suppressed&at$i=0$even row$-1$keeps it.Mass always stays.Boundaries have zero measure.Direct stencils for`bounds`fit stored first indices$[-7n-3,22n+3]$&need second centers through$7n+1$reflected or$22n+1$pos.
In mesh units centered spline at$j$is$B(x-j+2)$for
$$6B(x)=\sum_{k=0}^4(-1)^k\binom4k(x-k)_+^3 .$$
Here$B$:basis function only in this construction.`packed_row`takes neg-side controls through center 1&pos-side controls from 2.On$x>0$only centers$-1,0,1$require corrections,pos. minus neg. controls times$T_d(x)=B(x+3-d)\mathbf1_{x>0}$for$d=0,1,2$.Put$T_3=B$.Bulk spans centers$2-P_0$to$27n+2$,$P_0=16n+6$.This covers mass as$-7n-1\le i_{row}\le22n+1$&active controls have$|j-r i_{row}+nT|<10n+1$.Shorter neg. nonmass arrays extend by zero.
`trunc_jumps`tabulates derivative jumps of$6T_d$by differentiating cubics.Unit jump of order$k$contributes$(x-s)_+^k/k!$at knot$s$(step for$k=0$).Two such terms convolve to same form of order$k+l+1$at knot sum by integration,as$\int_0^1 t^k(1-t)^l dt=k!l!/(k+l+1)!$by parts.All convolutions:continuous&orders 1–3 can jump only at zero,where both factors can have low-order jumps.
For types$u,v$,`profile`accumulates these products;after jumps$d_k$is$(7-k)!$times derivative$k$of$36(T_u*T_v)$at panel start from right.Taylor translation by one gives$\sum_{h\ge k}\binom{7-k}{h-k}d_h$.Bernstein ordinate$r$scaled by$7!$on panel$l$is$b_{r,l}=\sum_{k\le r}\binom rk d_k$by binomial expansion.Inverting gives ordinary powers used by`powers`,divided by 36.For indeterminate$Z$define
$$
P_k(Z)=\sum_{l=0}^{u+v+1}p_{k,l}Z^l,
36p_{k,l}=\binom7k\sum_{r=0}^k(-1)^{k-r}\binom kr b_{r,l},
J_k(Z)=P_k(Z)-Z\sum_{h=k}^7\binom hk P_h(Z).
$$
Here$J_k$:right minus translated left coeff.Numerators defining$p$divisible by 36.Direct substitution gives finite checks.In each column loop over$k=0,\ldots,7$&indicated$l$,taking max abs. remainder modulo 36,sum abs. coeffs in$Z$for each$P_k,J_k$(extend$p$by zeros&include final shift in$J_k$).Symmetry fills all other columns.
|$(u,v)$|33|03|13|23|00|11|22|01|02|12|
|-|-:|-:|-:|-:|-:|-:|-:|-:|-:|-:|
|max remainder|0|0|0|0|0|0|0|0|0|0|
|max norm of$P_k$|5040|560|3234|4830|525|3990|4621|903|525|3367|
|max norm of$J_k$,$4\le k\le7$|256|560|2240|560|350|2240|770|252|560|1890|
### Products&signed digits
Take radix$\mathcal B=2^{96}$.W/$nb=i+(1+x)/2$cubic weights times 48 have power rows`CF`in`series`.Bulk center$j$uses exponent$j-2+P_0$in$\mathcal B$.Apply profile multipliers$P_k(\mathcal B)$to products for ten columns above.`colsprod`combines both orders off diagonal,doubling for squares.`fullmul`removes common powers of two per operand&interpolates coeffs$C_0,\ldots,C_6$of bulk cubic product at$0,\pm1,\pm2,3,\infty$.Removing endpoints&dividing even parts by argument squared gives$C_2+C_4,C_2+4C_4$at 1,2.For odd parts divided by argument,$z_t=C_1+t^2 C_3+t^4 C_5$,so$w=(z_2-z_1)/3=C_3+5C_5$,$(z_3-z_1-8w)/40=C_5$.All divisions:exact on whole integers&removed powers:restored.`shortmul`uses ordinary multiplication.
Consecutive rows,unchanged half-line flag:`tmul`reuses preceding bulk product's right endpoint value,first derivative&half second derivative as new left data.For each cubic in`series`,three weight rows at$x=1$are$(0,8,32,8),(0,-12,0,12),(0,6,-12,6)$&at$-1$same three rows shifted one place left.Underlying four rows advance by one,so this identity survives linear combinations&products.Entries in`edges`(reset when count changes):updated in fixed product order in`raw56`;w/o adjacent predecessor or when crossing to$i=0$,`fullmul`initializes all entries afresh.
After removing common powers of two,left data remain divisible by removed product factor(int. linear combinations of product coeffs).Write rescaled data as$a_0,a_1,a_2$.Four products at$0,1,-2,\infty$give$C_0,H,L,C_6$.$E=(H+a_0)/2-C_0-C_6=C_2+C_4$,$O=(H-a_0)/2=C_1+C_3+C_5$.Expansion gives$T=(a_1-O)/2+E+3C_6=C_3+2C_5-C_4$,$V=(a_2-E-15C_6+3T)/2=C_4-2C_5$.$C_3=T+V$&$6C_5=C_0+4E+64C_6-2O-6C_3+12V-L$,determining other coeffs by subtraction.Right data are$(H,a_1+4(E+C_4+3C_6),a_2+6C_3+20C_5)$.All divisions:exact&powers of two:restored on both product&stored data.
`poly`applies first four columns by shifts/small multipliers;substituting four unit inputs in order gives
$$
[\operatorname{poly}(\mathbf e_m)]_k=P_k^{(u,v)}(\mathcal B),
(u,v)=(3,3),(0,3),(1,3),(2,3)
$$
resp.,by displayed binomial formula.Write$b'=Za+d,c'=Zb'+c,d'=Zc'+b$on input$(a,b,c,d)$.Compare coeffs of$Z^0,\ldots,Z^7$w/$p_{k,l}$,replacing each one-lane shift by$Z$.In particular last four outputs are$(1-Z)^4$times$35(b'+4c'+d'),21(b'-d'),7(b'-2c'+d'),a-3b'+3c'-d'$.Bulk-only branch in`pp_fast`gives first column by same substitution w/$a=1$.Linearity proves identities for signed inputs.
For spline channels$d=u-f,G=m-u$,`raw56`computes in order
$$u*u-d*d,u*u+2f*G,d*d,2(p*d+q*f),2(p*G+q*d)$$
via convolution$*$.At$i<0$&$lo+N\le0$only neg. panels&their predecessors:needed.Nonmass channels vanish on neg. half-line,so only$2f*m,2p*m$in slots two&five survive.Sharing$(p+q)*d$&adding$q*(f-d)$or$p*(G-d)$gives last two after doubling.These:weighted$A,B,J_0,P,Q$before approximation errors,w/ multiplier$36\gamma/{RAW}$on reduced digits,where${RAW}=n\cdot181440(48D_0)^2$includes mesh Jacobian&$181440=36\cdot7!$.
Put$M=101D_0/100$.`packed_row`checks this bound for bulk mass controls.Both traces agree for mass at three split centers.Controls of$m,f,u,d,G,p,q$lie in$[0,M]$&each trace correction:bounded by$M$in magnitude.W/$\mathcal R=\lfloor\sqrt2 E_0\rfloor$(`ROOT`),nonzero mass requires
$$-10E_0<\lfloor\frac{2jE_0-i_{row}\mathcal R}{2n}\rfloor+\lfloor TE_0\rfloor<10E_0 .$$
Across four consecutive rows,allowed interval for$j$:length ≤$20n+3\mathcal R/(2E_0)+2n/E_0<20n+3$.So ≤$m_*=20n+4\le324$bulk positions contribute.For fixed sum of locations there are ≤$m_*$bulk pairs.Each of other fifteen ordered type pairs allows ≤ one pair,as truncated coeff has only one location.
Cubic row norms$(48,36,12,8)$:self-convolution max 3456,sum 10816.After cancellation,event multiplicity ≤ four.Coeff before profiles:bounded by$4M^23456(m_*+15)$.Final signed digit&,resp.,sum of abs. jump digits over all seven first powers at any order 4–7:bounded by
$$
4M^23456(m_*+15)5040<2^{95}-1,
4M^210816(256m_*+15\cdot2240)<2^{95}-1.
$$
Ineqs. hold even substituting 324.Zeroing locations before profiles preserves estimates.
### Cropping&extraction
At any cut,lower signed digits contribute ≤$(2^{95}-1)/(\mathcal B-1)<1/2$in units of first retained digit.Adding half unit,shifting removes them exactly.Mask keeping$L$digits gives residue modulo$\mathcal B^L$,valid also for neg. coeffs.
Extract panels$lo,\ldots,lo+N-1$;keep also$lo-1$for jumps.Profile shifts run from 0 to ≤7.`pp_fast`keeps$N+8$positions beginning at$lo-8$before profiles,offset by$2P_0$for bulk pairs&$P_0$for mixed pairs.It rounds off lower digits as above or shifts left for missing positions.`rowdata`checks$lo-8+2P_0>0$.Truncated pairs start at zero&:inserted directly.Their profiles occupy panels 0 through ≤5,so they can be omitted when$lo>7$or$lo+N\le0$.Linear combinations,profile products&one-lane jump shift preserve congruence modulo$\mathcal B^{N+8}$.Rounding off eight lower positions after these operations so recovers exactly required coeffs&jumps modulo$\mathcal B^N$.
In`jets`per-lane bias$2^{95}$isolates jump digits w/o carry or borrow.Clear high bit means neg.,so complementing low bits adding one gives magnitude.Jump sum bound excludes carries between lanes.At zero lower-order jumps use exact left&right coeffs by same half-unit rounding&bias,followed by scalar translation.Multiplication by 36 restores unreduced scale for all jumps.Same exact coeffs also give signed first-order jumps at zero,one int.$J_{1,r}$per first-coordinate power$r=0,\ldots,6$,in unreduced scale;their abs. sum:stored order-1 jump sum.
Reduced panel digit$z$:code adds$2^{90}$/lane,requires top five bits/lane vanish.First violation cannot be hidden by lower borrow because preceding digits passed.Neg. biased digit has residue above$2^{95}$by digit bound&one ≥$2^{91}$:still below$\mathcal B$,so either fails.So$-2^{90}\le z<2^{90}$.Multiplying by 9&adjusting bias gives$0\le2^{95}+9z<\mathcal B$indep. in each lane.Flipping high bit converts bias to two's complement.Reading signed upper 64 bits w/ little-endian`4xq`gives exactly
$$\lfloor 9z/2^{32}\rfloor=\lfloor36z/2^{34}\rfloor,$$
of magnitude ≤$9\cdot2^{58}$.Each of$7\cdot8=56$unreduced input coeffs:floored only at specified shift.
## 7.Poly. enclosures
Write dyadic subcell as
$$
nb=i+\frac12+(d_x+x)/(2h),na=j+\frac12+(d_y+y)/(2h),
 |x|,|y|\le1,|d_x|,|d_y|\le h-1,h\in\{1,2,4,\dots,64\} .
$$
Output per weighted quantity:int. quartic(total degree through four,ordered by degree then$y$-exponent),uniform error,scale$U_0={UNIT}=2^{40}$.Write$\|p\|$:sum of abs. poly. coeffs,bounding sup norm on square&submultiplicative.All`sumprod`calls use ordinary int. inputs of equal lengths,so intermediate packed sums:exact.
**Signed high-word lemma.** Suppose signed digits$d_i$of$\sum_{i=0}^{L-1}d_i2^{Ni}$satisfy$|d_i|<2^{N-2}$.Whole int. fits$NL$signed bits.At each lane abs. contribution of all lower digits in that lane's units:below$2^{N-2}/(2^N-1)<1$.Before discarding guards lane:congruent to$d_i-\epsilon_i$modulo$2^N$,w/$\epsilon_i=0$or 1.Signed high 64 bits give
$$\lfloor(d_i-\epsilon_i)/2^{N-64}\rfloor .$$
This differs from$d_i/2^{N-64}$by ≤ one,even for borrow at exact multiple.Low$NL$bits suffice for decoding,as higher positions do not affect them.
### Direct maps
At$h=1$,`direct_strip`packs varying index$j$in radix$2^{112}$.`cubic_powers`applies`CF`first across strip,along it,giving tensor product of §5.Reversal exchanges which axis supplies four initial vectors.Reflecting neg. second coordinate reverses its four controls by symmetry of basis.If this coordinate varies,strip:split at zero so each side uses its own trace.For$N$columns$N+3$controls supply all four shifts.Cache in`base_direct`stores these freshly evaluated rows for current law.
Controls fit unsigned 32 bits.Each digit after first map has magnitude ≤$48(2D_0)<2^{37}$.Rounding before each shift of$112k$bits,$k=1,2,3$,exactly discards lower digits by geometric bound of §6.Tensor numerators have magnitude ≤$48^2(2D_0)$.Multiplier to output units is$U_0/(48^2D_0)=4/9$,encoded as$\lfloor4\cdot2^{48}/9\rfloor$w/ 48 guard bits.Resulting digit:bounded by$48^2(2D_0)\lfloor4\cdot2^{48}/9\rfloor<2^{110}$.By lemma&multiplier floor,total error over 16 coeffs is ≤
$$16(1+48^2(2D_0)/2^{48})<100 .$$
For smaller cells`directop`sets$d=2h$,$U=h+d_x+x$,$V=d-U$&analogously for$y$.Four numerator rows expand
$$V^3,4d^3-6dU^2+3U^3,4d^3-6dV^2+3V^3,U^3.$$
Tensor denominator is$36d^6 D_0$.Transposing swaps two coordinates&`direct`reverses neg-side slices.Each of$U/d,V/d$has norm ≤ one,so each numerator divided by$d^3$has norm ≤13.The 16 monomials use 104-bit lanes w/ 40 guards.Each exact digit after dot product has magnitude ≤
$$16(2D_0)(\frac{13^22^{80}}{36D_0}+1)<2^{88}<2^{102}.$$
Weight floors cost ≤$16(2D_0)/2^{40}=1/32$per coeff.W/ decoding,costs ≤$16(1+1/32)<100$.
Both cases:$x^4,y^4$coeffs zero.Charge abs. decoded coeffs for exponent pairs$(3,2),(2,3),(3,3)$to remainder,plus`M0`$=100+\lceil U_0\eta\rceil$,including separately rounded-up mass allowance.`approx`lowers this per base cell to local allowance of §5("Local mass error")plus 100.
### Choice of panel&jump correction
Child convolution argument in mesh units is
$$2n\ell=2\sqrt2nb-na-(2-\sqrt2)nT .$$
`nominal`replaces$\sqrt2$by$\mathcal R/E_0$,floors fractional center term&subtracts floored signed last product.W/ affine variation in`rawop`argument error:below$1000/E_0$,as$|nb|\le22n$&$|nT|<6$.Use poly. from panel containing this nominal center,whose int.&fractional parts:given by`divmod`w/ divisor$E_0$.Fractional numerator$t$:indep. of$j$because$j$contributes only$-jE_0$.
In mesh units`jumpweights`uses radius
$$(\lfloor(E_0+2\mathcal R+2)/(2h)\rfloor+2)/E_0 ,$$
between$(1+2\sqrt2)/(2h)$&this plus$3/E_0$,below 1.915.At knot crossed by nominal argument,difference between neighboring panel polys.:jump poly. about that knot.Telescope across all such knots.For each,use radius minus center-to-knot distance if pos.,raised to each jump order,times abs. jump sum from §6.This bounds error as first-coordinate variable$(d_x+x)/h$has modulus ≤ one.Offsets$-3$through 4 from center panel suffice.Subcell centers:within 1.915 of base center,so their int. parts differ by ≤ two.Base centers move by exactly one panel per decrement of$j$,making six padding panels on each side sufficient.Jump weights including Gaussian multiplier use 144 guard bits&round upward by floor plus one.They multiply untruncated jump sums.Reserve one output unit for final right shift.
### Zero-knot absorption
Only knot zero carries jumps of orders 1–3;its first-order jump dominates where child argument$\ell$vanishes.When this knot lies$z$panels from center panel&:crossed,`approx`absorbs its first-order part instead of charging it.Write$u=t/E_0+Y$for panel variable,$\rho$for radius above&$u_0=t/E_0$,so that$|u-u_0|\le\rho$on subcell.Put$s=+1$if$z\ge1$(knot right of center)&$s=-1$otherwise&$w=s(u-z)$.W/ convention that$J_k$:right coeff minus translated left coeff,by telescoping across crossed knots exact convolution on far side equals center poly. plus$\sum_k(\pm J_k)(u-z)^k$at this knot plus jump terms of any intervening knots(orders 4–7,still charged as before)&its first-order part:exactly$J_1(X)w_+$on both sides:for$s=-1$left poly.:center one minus$J_1(u-z)=J_1w$.Range of$w$is$[-\alpha,\beta]$w/$\alpha,\beta>0$(otherwise nothing:absorbed).Three rational quadratics approximate$w_+$on it w/ exact uniform errors:
*$q=0$,error$\beta$;
*$q=\frac{\beta}{\alpha+\beta}w+\frac{D}{2}$w/$D=\alpha\beta/(\alpha+\beta)$:secant through$(-\alpha,0),(\beta,\beta)$lies above convex$w_+$by ≤$D$(attained at$w=0$),so shifted secant has error$D/2$;
*$q=\frac{w^2}{2M}+\frac w2+\frac M{16}$w/$M=\max(\alpha,\beta)$:then$w_+-q=\frac{|w|}2-\frac{w^2}{2M}-\frac M{16}$&$\frac{|w|}2-\frac{w^2}{2M}\in[0,M/8]$for$|w|\le M$,so error is$M/16$.
`kink`picks smallest error$\varepsilon$&rewrites$q$as$c_0+c_1u+c_2u^2$by substituting$w=s(u-z)$.For each first-coordinate power$r$,`approx`adds$\operatorname{round}(J_{1,r}c_k/2^{34})$to extracted digit$v_{rk}$,$k=0,1,2$,of center panel.This:same scale as extracted digits of §6&runtime check(`require`)enforces$|v_{ik}|\le9\cdot2^{58}$for every resulting digit,so all digit&decoding bounds of raw map below hold unchanged.Each rounding moves digit by ≤$1/2$,in addition to floor error below one already charged for same digit as input floor.W/ weight norm below$2^{46}3^7/2^{64}$output units per digit(raw map)these 21 roundings cost below$21\cdot2^{45}3^7/2^{64}<1/10$&one output unit:added to remainder.Crossing charge for this knot uses$\lceil\varepsilon\cdot{GAM}U_02^{144}/(E_0{RAW})\rceil$(floor plus one)times abs. order-1 jump sum in place of order-1 weight;orders 2–7 at this knot keep their weights.As$|X|\le1$,uniform error$|J_1(X)||w_+-q(w)|\le\varepsilon\sum_r|J_{1,r}|$bounds what:not absorbed.Truncation charges of raw map&quintic tail use modified digits,so all remaining bounds apply verbatim to modified panel poly.Knots where nothing:crossed:treated as before.
Argument rounding need not preserve panels.Input splines:bounded by 2,variation below 3000 in second coordinate.On either half,derivative in mesh units:sum of adjacent differences times nonneg. quadratic splines of integral one(differentiate basis).Fewer than 710 controls per extended row,differences bounded by 2,zero extensions,trace jump ≤2 suffice,counting both halves.Integrating translated differences,each convolution w/ multiplicities:Lipschitz(mesh units),constant$4\cdot2\cdot3000/n\le3000$.At scale$U_0$,argument error costs below one unit.Replacing$\gamma$by`GAM`/$E_0$costs below one more(integral bound$4\cdot2\cdot3.545$,§5).
### Raw map
Let$v_{ik}$denote 56 extracted integers,indexed here by powers$0\le i\le6$,$0\le k\le7$.Put
$$
X=(d_x+x)/h,Y=(2\mathcal R x-E_0y)/(2hE_0),
Q_*=\frac{{GAM}U_02^{98}}{E_0{RAW}} .
$$
Exponent$98=34+64$:input shift plus 64 guard bits.As$2{GAM}<E_0$&${RAW}>2^{91}$,$Q_*<2^{46}$.Each target weight$Q_*X^i(t/E_0+Y)^k$has norm below$2^{46}3^7$by$\|X\|\le1,\|Y\|<2/h,0\le t/E_0<1$.Input floors cost in total below$56\cdot2^{46}3^7/2^{64}<1$output unit.
For$h=1$retained weights w/$i=6$vanish(degree above five);both dot-product operands:traversed backwards through other 48 entries.Only error weights for$i+k>5$can be nonzero:`_TAIL`takes those 35 entries.Zero panels:only jump/fixed allowances.`rawop`keeps 21 lanes,one per monomial of degree ≤ five in decreasing$x$-exponent$a$increasing$y$-exponent$b$.Bit offset`JX[a+b][b]`equals$128((5-a)(6-a)/2+b)$.For each input weight,bound higher degrees by sum of abs. coeffs,permitting loss of cancellations.
* At$h=1$,$X=x$.For$0\le j\le k$expand$\binom kj(t/E_0)^{k-j}Y^j$by binomial theorem.Multiply by$Q_*x^i$&floor each coeff,exactly`base`calculation&subsequent shifts.Degrees$i+j>5$use abs. floor plus one for each coeff.
* At$h\ge2$,$\|Y\|<1$.`basis`expands$Q_*X^iY^j$w/ nine extra bits(shift$107=98+9$),flooring each coeff.For term via$x^l$from$X^i$&$y^b$from$Y^j$exponent pair$(l+j-b,b)$:distinct for fixed$i,j$.Degrees$l+j>5$:bounded by abs. floors plus one.Translate via nonneg. weights$w_j=\binom kj(t/E_0)^{k-j}$floored to 60 fractional bits.As$\sum_j w_j\le128$,basis floors cost ≤$128/2^9=1/4$per retained coeff.Translation floors applied to exact bases cost below$8Q_*/2^{60}<1/2048$per coeff or in total for discarded norm.For that norm stored basis bounds dominate exact norms,so final floor plus two suffices w/ floored translation weights.
Second branch:each translated digit before shifting 69 bits has magnitude below$(128\cdot2^{46}+1)2^{69}<2^{123}$;biasing by$2^{58+69}=2^{127}$gives nonneg. digits below$2^{128}$.Right shift 69,mask 59 low bits/lane,subtract$2^{58}$/lane:signed floors as packed sum;last floor costs below one.Both branches:retained weight errors below two units/coeff.
Via$|v_{ik}|\le9\cdot2^{58}$from §6,each exact packed dot-product digit has magnitude ≤
$$56(9\cdot2^{58})(2^{46}3^7+2)<2^{126}.$$
High-word lemma for$N=128$now gives total error ≤
$$21(1+2\cdot56\cdot9\cdot2^{58}/2^{64})<352 .$$
`approx`restores degree order through four,charges all six decoded quintics by abs. value&rounds up dot product of discarded bounds w/$|v_{ik}|$divided by$2^{64}$.Its allowance 512 exceeds$352+1+1+2$,covering retained errors,input floors,jump shift&argument&Gaussian errors.`R0`adds$\lceil U_0{RERR}/10^{12}\rceil$to 512 for$A,B,J_0$,while`R1`doubles mass allowance before rounding for$P,Q$.Per base cell`local`lowers both to local convolution allowances of §5 plus 512.
## 8.Integration,exterior&conclusion
### Quartic estimates
Range bound:$[0,1]$nonconstant even-even monomials,$[-1,1]$otherwise.`_prod_coeffs`keeps total degrees through four,charging higher terms by abs. products&adding each input error times other poly. norm&error product once.Uniform square mean of$x^iy^j$is$1/((i+1)(j+1))$for even-even powers&zero otherwise.Mean at scale 45 uses weights$45,15,15,9,5,9$for$(0,0),(2,0),(0,2),(4,0),(2,2),(0,4)$.`avgprod`returns$1575$times exact mean of product of two quartics,including even-even monomials of total degree 6&8(means$1/7,1/15,1/15,1/7,1/9,1/21,1/25,1/21,1/9$,all dividing 1575)&ceiling of$1575$times remainder bound.For remainders$E|x^iy^j|=1/((i+1)(j+1))$gives$E|P|\le\sum|c_{ij}|/((i+1)(j+1))$(denominators dividing 360),so$sE|P|+rE|Q|+rs$bounds$|E[(P+e)(Q+d)]-E[PQ]|$for arbitrary,spatially varying remainders$|e|\le r$,$|d|\le s$(no cancellation or constancy of$e,d$:assumed).`_prod_coeffs`retains pointwise norm charge.
`moments`precomputes entries$1575 E[P x^i y^j]$w/ zero remainder slot;`avgft`takes their dot product w/ other poly.,preserving same error charge.In`one`weighted variables of §4:used,now w/$J=WJ_0$,$e=f-A,g=u-B$.By(2)product for$V$uses$f'$times
$$2g-J+Z=2u-A-B-J=(u-A)-(J-g)$$
w/ factor$3/2$.This charges$B$uncertainty once.Density uses$(f'(3Z-J)+2Au')/2$,distributing two over both mean&error.Reversed weight supplies$W'$;Gaussian factor$WW'$included.At scale$360U_0^2$$V$charge is$\lceil12(v+t)/35\rceil$from$1575$-scaled`avgprod`pair$(v,t)$;density center is$\lfloor4(x+2w)/35\rfloor$w/ radius$\lceil4(y+2r)/35\rceil+1$,$+1$covering center floor.
Certain-sign residuals:signed means w/ error;else`l1`bounds$180\times$mean abs. value.Let$a,b,c$be abs. constant&linear coeffs w/$b\ge c$after exchanging axes.Symmetry allows each sign change.For indep. uniform$X,Y$on$[-1,1]$&$c>0$,
$$
180\mathbb E|a+bX+cY|
=180a+\frac{15}{bc}\big((b+c-a)_+^3-(b-c-a)_+^3\big).
$$
Use$|s|=s+2(-s)_+$;integrate pos. ramp twice,divide by four;other corners vanish.For$a\ge b+c$use$180a$&for$c=0,a<b$one integration gives$90b+90a^2/b$.Round up&add 180 times uniform remainder&abs. higher coeffs weighted by$180/((i+1)(j+1))$,rounding$22.5$up to 23.
Use$2g_-=|g|-g$for uncertain sign.`ea`&`ga`bound 360 times cell means of$|e|,g_-$in weighted units.Multiply by upper bounds for$u'-f',2f'$for first two charges in(1),except that where$e$has one sign$E[(u'-f')|e|]=\pm E[(u'-f')e]$&where$g\le0$,$E[2f'g_-]=-2E[f'g]$:also bounded by`avgprod`at scale$360/1575=8/35$(rounded up)&min:taken.The §4 refresh return bounds$mR$pointwise on cell,so its charge uses$E[W']\le\lceil{mean}(m')/45\rceil+t_{m'}$in place of$\sup W'$when smaller.For square terms use one integrated weighted factor&one uniform unweighted bound.If$H$bounds weighted factor&$m_0$lower-bounds mass in same int. units,unweighted factor:bounded by$\min(1,H/\max(1,m_0))$.For$m_0\le0$this is 1 unless$H=0$,which forces zero as$W>0$.Multiply squares&separate residual diagnostics by upper bound for$W'$.
### Domain&polar bound
`bounds`uses indices in$[-7n,22n)$w/ ≥ one nonneg.&$|i-j|\le7n$.It covers all open points w/$a,b<22$&$|a-b|<7$,up to null boundaries.Put$\rho^2=u^2+v^2$in §1 coordinates&$R_*=597/100$.Both coordinates$a,b$have linear part of norm$\sqrt{12}$&constant$-T/\sigma$.$22+T/\sigma=20.788\ldots>20.7>R_*\sqrt{12}$&$7(1+r)/2=5.974\ldots>R_*$show that omitted open points have$\rho>R_*$.
On each base rectangle sum&difference of$nb,na$:within one of$s=i+j+1,d=i-j$.Squaring endpoints gives$292893<10^6\sigma<292894$&$1707106<10^6(1+r)<1707107$.As$|s|\le44n$&$2\cdot10^6T=-709920$exactly,we have$292894+44n<293893$at$n=12$.Lower bounds for$2n10^6|u|,2n10^6|v|$are
$$
U_*=\max(0,|292893s-709920n|-293893),
V_*=1707106\max(0,|d|-1).
$$
`inner(i)`rejects only if$U_*^2+V_*^2>(20000n\cdot597)^2$,certifying$\rho>R_*$throughout.For fixed$i$left side:convex in$j$as each squared term:square of nonneg. convex function.Passing integers so fill interval between first&last.Both index tests:symmetric,so retained union&its complement:invariant under reversal.
For open points at radius$\rho\ge R_*$,$u+\kappa|v|>T$gives$u/\rho>T/R_*-\kappa$($T<0,\rho\ge R_*$).$\kappa=3-2\sqrt2<0.171573$&$T/R_*>-.067$,so $u/\rho>-.239>\cos(.58\pi)=-\sin(.08\pi)$ by $\sin x\ge x-x^3/6$ there. Angular fraction $<.58$. Integrating$\rho e^{-\rho^2/2}$bounds omitted open mass by
$$
\frac{58000}{100000}e^{-R_*^2/2}
\le\frac{58000}{100000E_0}(\operatorname{expneg}(\lfloor E_0597^2/20000\rfloor)+2).
$$
Round right side up (monotonicity,§5) to multiple$\tau$of$10^{-15}$.
### Joint crossing charge
Return to unweighted §3 notation.Apply(2)globally before restricting mixed-depth ineq.Reversing$Hg'$gives$H'g$,so$C$:bounded by three times expectation of
$$F'[g+(Z-J_0)/2]+ Z'|e|-e'g+2w'g_-+2Z'R_F+2w'R_U .$$
On retained region every reversal leading to(1)still holds.Outside,combine$F'g-e'g=A'g$.As$0\le w'\le A'$,
$$A'g+2w'g_-+2w'R_U\le A'(|U-B|+2U(1-U)).$$
Other correction is ≤$Z'(|F-A|+2F(1-F))$.For$0\le t,s\le1$,
$$|t-s|+2t(1-t)\le\max(t,1-t)+2t(1-t)\le9/8$$
by completing square on each half interval.Now$A'+Z'=B'\le1$&$F'(Z-J_0)/2\le1/2$,giving$3(9/8+1/2)=39/8$on open edges.All terms vanish on closed edges.So joint exterior allowance is$39\tau/8$.
### Exact replay
Each`integrate`visit charges nine integers,weight$4096/h^2$(`AREA`$=4096$,exact dyadic$h\le64$),or splits as below.`SPLITBITS`(line two of `witness.b85`, Base85/raw LZMA2 bytes,row/DFS order:0 charge,1 four children,2 quadrants,4/5 halve$x$/$y$);`split_bits`validates length,rejects 3/6/7,bars 1/2 at$h=64$&odd-weight halving.Choices affect only tightness/speed:leaf bounds:valid,splits tile parent.
**Restrictions.** For quadrant(symbol 2)substitute$x=(x'+s)/2,y=(y'+s')/2$,$s,s'=\pm1$in each of 13 quartics from §7.In resulting$16Q$,coeff of$x'^ay'^b$is$\sum_{i\ge a,j\ge b} c_{ij}\binom ia\binom jb s^{i-a}s'^{j-b}2^{4-i-j}$:scale by degree&Taylor shift twice.For half(4 or 5)transform only one variable:e.g.for$x$,use$j=b$&omit factors$\binom jb s'^{j-b}2^{-j}$.In each substitution uniform measure maps to uniform measure on that piece&error bound remains valid.Flooring 15 coeffs adds ≤15 to it as monomials have modulus ≤ one.`one`gives same sort of nine charges on each piece.
`_q0`substitutes first coordinate,applying factors$2^{4-i-j}$once;`_q1`translates second takes signed right shifts by four.For halves`_h0`&`_h1`apply corresponding single-axis binomial sums w/ signed shifts by indicated powers of two.All shifts round down.
Quadrant weight$4096/(4h^2)$;halving halves weight(odd guarded);pieces tile,summation exact.Divide by$4096\cdot360U_0^2\cdot8\pi n^2$;upper bounds use$({PI}-2)/E_0$(nonneg. numerators)else$({PI}+2)/E_0$;negation gives lower density.In(2)$V$integrand$\le3$,density in$[0,3/2]$by$J_0\le Z,A+Z\le1$.$g_-\le1$;entry four interior only (`gain.py`),$R\le1/2$,remaining charges$\le1,2,3$;add allowances$\times\tau$,round outward at$10^{15}$.Diagnostic cost$\ge$interior$+(3+3+18)\tau=24\tau$,so subtract$(24-39/8)\tau=153\tau/8$.W/$v,r,x,y,z$rounded$V,ER,E[D'|e|],E[2F'g_-],E[e^2+g_-^2]$bounds,
$$C\le C_{up}=v+6r+3(x+y+z)-153\tau/8 .$$
Two batches cover rows $-84..263$; `finish` follows subtotal checks. Line one of `witness.b85`, SHA-256 including LF:`16925135c6b0e38e8801e1c3854c01023b6a8423eb451e89f80391d0cd824dbc`.Grid 12:
|Field|Value|
|-|-:|
|$mu_lo$|$124855479875139/250000000000000$|
|$mu_hi$|$24971124889093/50000000000000$|
|`L_plus_d`|$625273992864569637390923/119317114408710000000000$|
Base row groups end at 0, 2 and 264. `replay.py` checks §A.4 and §3.1.
## 9. Mesh certificate (`flip` in gain.py)
Use $m=384$, $Q=3\cdot2^{18}$, $P=2^{24}$. In cell indices coordinates are multiplied by $m$. Before pairing, `single` at column $i=-7m/2,\ldots,m-1$ (stored in reverse order), row $j=-3m/2,\ldots,7m/2-1$, divided by $Q$, lower bounds the **mean** of $B(b,x)$ over the $x$-cell for **each** $b$ in cell $i$.

**From splines to cells.** Use $t\in(0,6)$ on both unmasked positive traces. Start with $2^{-30}$ numerator controls `law[j,1][1]`. Halve spans with the cubic refinement identities (substitute half-arguments in §5): take adjacent means between centres and $(1,6,1)/8$ at old centres. Floors are safe by positivity. Each step drops half a step per end: starting from $-19..44$ in $x$, $-1..73$ in $t$ at grid 12, five and four steps respectively retain the required one-centre halos. On each span with four consecutive controls $A,B,C,D$, Bernstein coefficients are $(A+4B+C,4B+2C,2B+4C,B+4C+D)/6$. Before refining $x$ take the floored **mean** over the $t$ span, $(A+11B+11C+D)/24$ (Bernstein ordinates average). Then take the Bernstein minimum in $x$, subtract $93/2^{30}$, clip at zero and floor at scale $G=49152$. For fixed $x$ put $v=(SF-93/2^{30})_+$ on $(0,6)$, zero elsewhere, using the mass spline $S$ of §5. Thus $v\le WF$. By Jensen entries lower bound cell means of $v$.

**Mean error.** Let $u$ be the step function of exact means, $h=2/m$. On $(0,6)$, $v$ has Lipschitz constant $L_0=5/8$ and on the line total variation $V\le3/2$. Indeed `variation` bounds adjacent control differences by $L_0/12$, their absolute sum including end jumps by $3/2$. These bounds persist under convex mixing in $x$. Differentiating §5 gives 12 times the differences blended by nonnegative quadratic spline weights summing to one, each integrating to $1/12$. For variation extend controls by zero: cutting off the resulting continuous spline cannot increase variation (each jump costs at most the discarded variation); positive-part subtraction is contractive. Also $TV(u)\le V$ by averaging translated samples. The primitive of $v-u$ from $-\infty$ resets at every cell end and has modulus at most $L_0 h^2/8$: at distance $t$ from the left it is $t(h-t)/h$ times a difference of means, bounded by $L_0h/2$ (couple uniform points in the two parts; mean distance $h/2$). Hence $v*v-u*u=(v-u)*(v+u)$ has modulus at most $2V L_0 h^2/8\le5/Q$ by integration by parts including jumps. Use the lower rows for $u*u$, deducting $5/Q$ after averaging.

**Averaging window.** Square each row as a polynomial in $t$-cell index in 40-bit lanes. Coefficients $k_c$ are at most the squared norm $<2^{40}$ by Cauchy–Schwarz and `norm`. `kwin` extracts only a window: terms above its last index cannot enter, and indices below $h_0-\text{row length}+1$ cannot reach its start $h_0$ even paired with the last entry. By triangle overlaps the convolution interpolates linearly with value proportional to $K[h-1]$ at mesh node $h$, where
$$K[2h]=k_c[h]+k_c[h-1],\qquad K[2h+1]=2k_c[h]$$
with zero extension. In these formulas take $k_c$ to be the **windowed** coefficients, setting every omitted coefficient to zero. In particular the first even slot may lack its predecessor $k_c[h-1]$. This only decreases a node value and hence its linear interpolant, so no full-convolution equality is needed at the window edges. For cells $i,j$ of $b,x$, put $y_j=ms(j/m)$ and $A=y_j-i-1$. At fixed $b$, $ms(x)-mb$ sweeps a length $L=2\sqrt2$ interval starting in $[A,A+1]$. It contains $[A+1,A+L]$ plus pieces of $[A,A+1]$ and $[A+L,A+L+1]$ of total length one. Thus use the integral on the common interval plus the **minimum** over both end intervals, divided by $L$. The minimum tests endpoints and inner knots (`mnv`). Writing $p,q$ for the fractional parts of $y_j,y_{j+1}$, the integral comprises the last $1-p$ of a segment (weights $(1-p)^2/2,(1-p^2)/2$), $d-2$ full segments ($d=\lfloor y_{j+1}\rfloor-\lfloor y_j\rfloor\in\{2,3\}$), and first $q$ of a segment (weights $q-q^2/2,q^2/2$). The code uses $p,q$ scaled by $E$ with error below 10000 scaled units. All weights have slopes at most one, so flooring at $S=4400000$ and subtracting one (clipping at zero; full halves exact) is safe. For the divisor use $L\le 2(\texttt{ROOT}+1)/E$.

The first window index is $h_0=\lfloor(\lfloor y_j\rfloor-1-m)/2\rfloor$; node $\lfloor y_j\rfloor$ for $i=m-1$ uses the slot of parity $(\lfloor y_j\rfloor-1)\bmod 2$ there. Subsequent lanes correspond to $i=m-2,m-3,\ldots$; shifts by whole lanes read later nodes. `Kmax` checks the expanded window of at most 1000 lanes: adding $2^{127}-740000000001$ per 128-bit lane sets bit 127 iff $k_c>740000000000$, without inter-lane carry. Hence $K\le1480000000000$, $SK<2^{63}$. In `mn` and `mn2`, the top bit of a lane of the packed difference selects the smaller input: both are below half the radix, and a borrow of one from below can affect the sign only in a tie. The selected bits expand to disjoint whole-lane masks by shift and subtraction. Weights including the endpoint minimum total at most $LS$ in the upper bound using the largest node, so `qs` is at most $2.82843\cdot S\cdot1480000000000<2^{64}$. Multiply by the floored reciprocal $c<2^{30}$ in code, using high and low 32-bit halves separately (products below $2^{62}$), add the high half of the low product into the high product, then discard 33 more bits: this gives $\lfloor qs\cdot c/2^{65}\rfloor$ in each lane, below $2^{29}$.

The $t$-cells have width $2/m$ and the two factors scale $G$. Thus divide the interpolated $K$ by $m G^2$ before the mean error deduction. The final shift by eight in `flat` gives scale $Q$ since $c/2^{73}\le Q/(m G^2 LS)$. In `mk` the minimum numerator $v$ (six times a Bernstein ordinate) produces $u=\lfloor(v+2^{17}-558)/2^{17}\rfloor<2^{17}$. Subtract one iff positive via bit 17 of $u+2^{17}-1$. This gives $\max(0,\lfloor(v-6\cdot93)/2^{17}\rfloor)$ since $6\cdot2^{30}/G=2^{17}$ and $93/2^{30}\ge\eta$. Controls below $2^{31}$ remain so under subdivision. Intermediate sums fit 40 bits, with shifts masked per lane. `norm` checks final entries below $2^{16}$. Subtract 5 per lane clipped at zero (`yy`), store in `single`, pair consecutive $x$ rows in `flat` by packed addition in 32-bit lanes (two 22-bit values fit).

The last Base85 line encodes `rider`, `sums` and `pay` (proof §A.4 order). First phase checks all sums and five strict lower bounds. Both phases are needed for the integral.
## 10. Two-twig bridges (before open extension in `gain.py`)
Use the notation and conditional density of proof §A.4. At a potential twig with parent coordinate $a<0$ and own coordinate $b<0$ require a witnessed one and an arm on its two other edges. Their roles are disjoint (one and zero). The closed parent and arm edges force the twig zero. Its conditional test probability multiplied by $W(a,b)$ is
$$I(a,b)=2\gamma^2\int B(b,x)D(b,s(b)-a-x)\,dx.$$
Indeed the conditional split costs $\gamma$, and the positive witness replaces $W$ by $\gamma B$. Put $I=0$ off this quadrant.

At the bridge, use coordinate $b<0$, two twigs with coordinates $a,x<0$ and remaining neighbour at $w=s(b)-a-x$. Require on the latter's split
$$|N|<q=(b+T-3rw)/2,\qquad r=1/\sqrt2.$$
This requires $w<0$. Both children at $y=(s(w)-b)/2\pm N$ then satisfy $y<(w+2\sigma T)/(2\sqrt2)<0$ by substitution, so $s(y)-w<0$. Each child thus has a closed parent edge and at least one other closed edge. Both are zero; so are the $w$ vertex and the bridge by their closed edges. The $w$ vertex therefore has $d=0$, while each twig has $d=1$ with the required eligible neighbour. The three choices of $w$ are disjoint. Innovations and marks on the three sides are independent given the incident coordinates; the closed-edge arguments use actual bits at any depth. Hence with $P_N(q)=\Pr(|N|<q)$ the following lower bounds $\Pr(G_*)$:
$$\frac{3\gamma}{8\pi}\int_{b<0} I(b,a)I(b,x) W(b,w) P_N(q)\,db\,da\,dx.$$

**Integer evaluation** (proof §A.4.3): For the closed term of `support` tabulate $I$ at scale $P$ in $d$-blocks on $[-4,0)\times[-2,0)$. For second coordinate starting at $i$ minimize the width-$d$ sums of `flat` across the $d$ cells (`r`). In $D$ use the column for that same block. When the first coordinate starts at $-4m+kd$ and integration block at $-X+ld$, the required row indices lie between
$$\left\lfloor\frac{\texttt{Rf}(i)+4m+X-2d+H}h\right\rfloor-(k+l)d/h\quad\text{and}\quad
\left\lfloor\frac{\texttt{Rf}(i+d)+4m+X+H}h\right\rfloor-(k+l)d/h,$$
where $H=7m/2$; the upper coordinate bound before flooring is strictly below the indicated numerator plus one. Use the minimum over that inclusive range or zero if outside. This gives `y` indexed by $k+l$. As for `band`, coefficient $\operatorname{len}(r)-1+k$ of the reversed block polynomial times `y` is the required dot product, with carry excluded by `supports`. Multiply by $2\gamma^2P/(mQP)$ and floor.

For each negative bridge block $i$ square the column of this table. At sum index $k$ the two twig blocks start at indices summing to $-4m+kd$. Use `kernel` as before. Since $mw<z-kd$ for $z=\texttt{Rf}(i+d)+1+4m$, a lower bound on $mq$ is $(i+mT-3r(z-kd))/2$. Code floors the constant term with $40000$ guard units in the numerator over $4E$ (covers root and division errors as $|z|<12000$), adds the slope rounded down, then floors and clips the index to $[0,5m]$ (negative gives zero probability). `prob` at index $j$ lower bounds $P_N(j/m)$ in units $1/P$: use $2\gamma/m$ times the sum of `W` at eight times $\lfloor\texttt{ROOT}\cdot l/E\rfloor+1\ge\sqrt2 l$, $1\le l\le j$, a lower rectangle sum for the normal density. Multiply this by the kernel and shift down by 24. The resulting `bridge` sum has factor $3d^3\gamma/(8\pi m^3P^3)$. Both twig axes are independent integration variables at fixed $b$, not an assumption of independent bits.