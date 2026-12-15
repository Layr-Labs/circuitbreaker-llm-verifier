# The bounded-local fair cut
The finite-local fair rule counts each edge once and has expected crossings below 12210720700673538970/10^20 per vertex. Transfer uses proof.md §1.

Use T=-293/800. Replay uses two endpoint tables with one decoder.
## 1. A globally compatible Gaussian source, including branched neighborhoods
Contract the perfect matching to anchors of a loopless 4-regular multigraph Q. Pair its four labeled incidences into two straight continuations, one per physical vertex. The marked universal tree has two lines at each anchor. Set t=41/57, a=28/57, delta=t-a, so t^2+2a^2=1.

Use weights t,a,a on independent inward Gaussian seeds. Shells and disjoint half-trees are independent, with unit depth variances. Sum J depths over sqrt(J). Boundary error sqrt(2/J) in L² gives the exact equivariant law along a covariance subsequence. The anchor score is half its four inward modes. Given B, independent standard Z,Y give B_f=tB+sqrt(2)aZ, W_0=sqrt(2)aB-tZ, B_l,r=(W_0±Y)/sqrt(2). Future half-trees separate given their entering modes.

Use rational two-state updates. Let independent standard Gaussians R,U be shared by both lines. Each line ell=±1 has an independent V~N(0,1/2). Start its rays with
```
D = a(R+ell U)/2 +/- aV,  E=((a+t)R+delta ell U)/2,  P=D+E.
```
At a fresh site draw W~N(0,1/2). Its anchor score is X=P-delta W. The straight continuing ray has new states
```
D_s=tD+2a^2 W,  P_s=tP+aD+2a^2 W.
```
For the perpendicular pair take another independent V~N(0,1/2); their two states are
```
D_o=a(D-tW) +/- aV,
P_o=tD+aP+(a^2-t^2-at)W +/- aV.
```
The three half-trees then use independent innovations. With entering B, D=aB and the forward/backward modes are tB+2aW and 2E-tB. Pair sums are 2(D-tW) perpendicular and 2(E+aW) straight. E weights its own pair by t/2 and the other by a/2. Zero equality mass gives threshold convergence on fixed balls.
### 1.1 Line and crossing covariances
Starting R coefficients in D,P are a/2,(2a+t)/2, updated by (x,y)->(tx,ty+ax). The line covariance is r(d)=(a+t/2)t^(d-1)+(d-1)a²t^(d-2)/2 at distance d>=1, with the second term zero at 1 and r(0)=1. The first R and next fresh W enter triangularly with nonzero diagonal, proving positive definiteness on each line block. The U coefficient is ell[r(d)-h(d)], h(d)=a t^(d-1), by the same update starting at ell t/2 in P. Opposite lines share only R,U, so their distance-i,j covariance is h(i)r(j)+h(j)r(i)-h(i)h(j).
## 2. First-pass energy
By §4 the optimum is the minimum vertex cover of the raw disagreement paths. Split endpoints cover the edge. On each path, greedy maximum matching from either end gives its cover size. With disagreement d_i and selection g_i=d_i(1-g_(i-1)), expand 25 times and drop the nonpositive remainder. For probability A_j(T) of j successive disagreements, stationarity gives
```
c1 ≤ S2(T)+A3(T)−A4(T)+A5(T)
      −(A6−A7)(T)−(A8−A9)(T)−(A10−A11)(T)−(A12−A13)(T)−(A14−A15)(T)−(A16−A17)(T)−(A18−A19)(T)
      −(A20−A21)(T)−(A22−A23)(T)−(A24−A25)(T),
S2(T)=P(X0>T,X2≤T)=A1−A2.
```
Consecutive disagreements XOR to endpoint disagreement with equally likely orientations. The boundary error lies in the first almost surely finite component (§4). Cubic NAE minimization gives the least update f(x,b)=sign(x+2b-1). Two equal pins reset the trit. Inputs x,y give C bits [x+f(y,b)>0] and [y+f(x,b)>0]. Use resets for finite ray and shell truncations.
### 2.1 Directed sign moments
An alternating word and its reversal of signs have centered mass 2^(1-m) times the even sign-moment sum with alternating weights. This gives S2(0), A3(0), A4(0), A5(0) on <=6 sites. Scale covariances at upper center i by v∈[0,1]. The isolated sign has mean zero. Covariance differentiation and two integrations by parts give each j≠i derivative (2/pi)G_ij M(v)/sqrt(1-v²G_ij²). The remaining conditional covariance given i,j at zero is
    G_kl-G_kj G_lj-[v²/(1-v²G_ij²)](G_ki-G_ij G_kj)(G_li-G_ij G_lj).
Normalize diagonals. Two signs give 2 asin(rho)/pi by angles.

Rational elimination bounds inverse diagonals by 20/3. The variational formula handles restriction, convexity handles interpolation to an isolated center, and Schur inversion plus variance normalization handle conditioning. Whiten the fixed block, then rotate to eigenvalues 1±sv, s²<=17/20. On the mapped 7/4 ellipse, Re v∈[-9/112,121/112], |Im v|<=33/112. Both Re eigenvalues are >=1/256, one >=1, and imaginary magnitudes <=9/32. Ratios |λ|/Re λ <=73,17/16 give absolute Gaussian integral <9 and normalized moments |λ|²/Re λ. Density differentiation gives magnitude <=(9s/2)sum(1/|λ|+1/Re λ)<4096. Positive inverse real parts justify analytic domination including nested integrals.

GL26 is exact through 51. Opposite signs certify 26 disjoint Legendre brackets. Mapped weights (1-x²)/(26²P25(x)²) use 2^-72 brackets. Chebyshev coefficients obey |a_k|<=8192(4/7)^k. Both rules are symmetric, so odd T_k cancel; at even k>=52 they differ on T_k by <=1+1/(k²-1) (norm one, exact mean -1/(k²-1)). Thus 8192(4/7)^52(1+1/2703)/(1-16/49) bounds integration error. Add it per level. Use Machin, integer roots, two half-angle reductions and 11 alternating arctangent terms.
### 2.2 Shift and longer tails
Let u=293/800 and kappa²=(1-r(2))/(1+r(2)). Conditioning at both boundaries gives -S2'(s)=phi(s)(2Phi(kappa s)-1). Integrate exp(-(s²+w²)/2)/pi over 0<=s<=u, 0<=w<=kappa s. Set w=kappa s v and use the odd degree-eleven exponential lower polynomial, a lower kappa, and an upper pi.

For m=4,5,6 put C_ij=r(|i-j|), K=C^-1, l=K1, D=1'K1, Z=l'Y for Y~N(0,C), and O the two alternating orthants. Density translation gives A(T)=exp(-D T²/2) E[1_O cosh(T Z)]. For one alternating sign vector s, let F(S,k) integrate Z^k over the signs left after pinning S at zero, with the marginal pinned density included. With J its complement, set
```
v_j=1−C_(j,S) C_(S,S)^-1 1,   d=D−1'C_(S,S)^-1 1.
F(S,k)=(k−1)d F(S,k−2) + sum_(j in J) s_j v_j F(S union {j},k−1).
```
Use zero correction for empty S and omit the first term for k=1. This is integration by parts using (l_J'y)g(y)=-sum_j v_j partial_j g(y), with boundary density included exactly. Thus M_(2k)=E[1_O Z^(2k)]=2F(empty,2k). At k=0 expand conditional orthants into sign moments and divide by (2pi)^(|S|/2) sqrt(det C_SS); nonempty S then has at least two pins and leaves at most four variables. The second-moment control checks overlap with a separate interval for D A(0)+A''(0), calculated by conditional boundary derivatives:
```
A''(0)=sum_(i≠j) s_i s_j sqrt((1−C_ij)/(1+C_ij))/pi
         ·P(remaining signs | Y_i=Y_j=0).
```
On face i the other conditional thresholds move at rate 1-C_ji, and the marginal density derivative vanishes at zero. The checker counts 62 contributions.

Whiten Y to radius R and direction. On O, Z²/R²<=beta. To get beta exactly let M=diag(s)K diag(s), v=diag(s)K1. Maximize the two signed linear forms ±v over y>=0, y'My<=1. On any nonzero maximizing support S the multiplier gives a positive multiple of M_SS^-1(±v_S). Retain nonnegative solutions, normalize in M_SS norm, and maximize the squared values. Radius and direction are independent and R² is chi-square with m degrees of freedom. Consequently M_(2k)<=M_(2l) beta^(k-l) prod_(j=l to k-1)(m+2j). The replay uses l=4 for m=4 and l=3 for m=6. For m=4,6 bound the nonconstant cosh sum by its first l upper terms and the decreasing geometric tail with ratio T² beta(m+2l)/((2l+1)(2l+2)). Write H for this upper sum and e+ for the degree-sixteen upper exponential. Then A(T)-A(0)<=(e+-1)A(0)_lo+e+H. For m=5 use (1-e-)A(0)_hi-e- times the lower nonconstant sum (five terms), with positive degree-fifteen e-.

For even m from 8 to 26 the discount is the sum of masses of the two opposite words with m-1 alternating pins and the last pin repeated. Apply the signed chart in §3.2 with rational scales. At m=8 use degree-five (three-node) Hermite for both words, or four-node per the TH7 rule (§3.2); the terminal recomputes each and checks it is at least the stored floor TAIL8/2^80 used in the bound. At m=10..18 use degree-five Hermite for both words (m>10: moment nodes; TH7 rule only at m=10). All else is degree three. The first floor is 374557840/10^12.
## 3. Tight gain at the active threshold
A raw pin is 1 when its score exceeds T. At one matched root, use the thresholded root R and four consecutive straight rays A,B (opposite directions of one line), C,D (opposite directions of the other). On a ray, truncate to six pins with largest external message +1. A pin b=1 sends 1 if its incoming message is not -1 and 0 otherwise; b=0 sends -1 if its incoming message is not +1 and 0 otherwise. This recursion is monotone in the incoming message. Write M, H, Z for the events that the resulting upper message is respectively -1, nonpositive, and exactly zero. Thus M and H imply the corresponding downward events for actual messages, though Z alone need not. We use Z for partitions of the *truncated* event only.

For two rays of the same endpoint at a positive root, the first-pass line optimization gives local improvement +1 when both messages are nonpositive and at least one is negative (Y), and nonnegative improvement when at least one is negative (N). These identities follow by substituting the 3 x 3 incoming trit pairs into the two adjoining edge bits [x+f(y,1)>0], [y+f(x,1)>0]. Since the two physical endpoints can change their shared matching bit only together, the nonnegative improvement for a pair equals 1[Y_1 N_2]+1[Y_2 N_1] if the root bit is 1. On dividing by two vertices and using line exchange, it suffices to lower-bound P(R>T, Y_AB, M_C or M_D). Starting with the largest boundary +1 makes this a lower bound for every deeper boundary. Other gains are not needed.

Use §1.1 for the marked covariance. To bound p=P(R>T,Y_AB,M_C), split Y_AB into (M_A,H_B) and (Z_A,M_B). Merge six-pin prefixes with equal trits to get 72 disjoint products, 54 under reflection. Disjoint eight-pin charts add cases that fail the six-pin test. For the added rows use directed triangular charts. Upper-bound the overlap of the two reflected events by §3.3. A negative ray needs a first zero and a zero among pins two and three; a nonpositive ray needs a zero among its first two. Thus the overlap enclosure still holds for the extra classes.
### 3.2 Signed Gaussian cylinders
For covariance G, precision K, signs s, and positive scales v, use U=diag(s_i v_i), z=T1 and X=z+UH with independent halfnormals H. Mass is prod(v_i)/(2^n sqrt(det G)) times E exp(L), with L=H'BH+l'H-z'Kz/2, B=(I-U'KU)/2, l=-U'Kz. A one-edge chart can use z=T1+Db and U=DA for sign diagonal D, b>=0 and nonnegative lower triangular A with positive diagonal. Its suborthant uses det A for the Jacobian. The replay checks chart data and scales lifted rows and columns together before inversion.

Put mu=E H, eta=H-mu, m_j=E eta^j, w=m_2. Raw moments begin at 1,sqrt(2/pi) and recur a_j=(j-1)a_(j-2). Then EL=w tr(B)+mu² sum B+mu sum l-z'Kz/2. Centered L is the sum of J_i=(2mu sum_j B_ij+l_i)eta_i+B_ii(eta_i²-w) and e_ij eta_i eta_j, e_ij=2B_ij. Variance sums EJ_i² and w²e_ij². The third moment sums EJ_i³, 6e_ij E(J_i eta_i)E(J_j eta_j), 3w e_ij²[E(J_i eta_i²)+E(J_j eta_j²)], m_3² e_ij³, and 6w³ e_ij e_ik e_jk over the corresponding indices. Every omitted term has a lone centered factor.

At distinct nodes x_i and Lagrange bases l_i, set h_i=[1+(1-2l_i'(x_i))(x-x_i)]l_i². The Hermite floor is sum exp(x_i)h_i, by remainder exp(ξ)prod(x-x_i)²/(2k)!>=0. Two nodes use the centered variance and third moment. Jensen gives floor one. Multiply by a lower exp(EL) and choose exp(x_i) endpoints by signs of lower E h_i.

The six-site cylinder (00,0,00) uses four nodes; six eight-site orientations use three or four; gain cylinders (00,100,00), (011,00,00), (00,0,0100), (0100,0,00) and the m=8 words use three. Seven ten-site gain cylinders (keys CH), other scaled gain rows of ≤18 sites (≤14 for the mixed-sign A+B<0 terms), §6.1 witnesses 0-2 and the m=10..18 discounts use three nodes, with 16-bit exponent blocks of four sites. Lower L coefficients to units 2^-30 on the nonnegative orthant (so L'<=L); moments are polynomials in mu=EH, bounded with directed sqrt(2/pi). Degrees five and seven use cumulants. Write M=2(L'-p0)=Σa_iH_i+Σ_ij Q_ijH_iH_j (all ordered i,j). By multilinearity κ_k(M) sums joint cumulants over ordered k-tuples of terms; tuples with q quadratic terms in given positions give C(k,q) equal orderings. Leonov–Shiryaev: a joint cumulant of products is the sum, over partitions of the factor legs connected with the term grouping, of products of block cumulants. By independence a block's cumulant is κ_|b|(H) if its legs share one index, else 0, so each connected partition gives Πκ_|b|(H) times a contraction with one unrestricted index per block, covering loops and coincident indices. Each run builds (no stored table) the connected diagrams for k<=5 (k<=7 if degree seven is used) by adding a stub, edge or loop to those of k-1 (one per colour cell of the parent; a missed class fails the count check), keeping one per isomorphism class (canonical form: least relabeling within colour-refinement cells; |Aut| = relabelings attaining it). A class is realised by k!2^q/(|Aut|·Πm!·2^loops) leg partitions (orbit-stabilizer; m counts equal factors), and the replay checks these sum to the number C_k of connected leg partitions, A_k=Σ_qC(k,q)Bell(2k-q)=Σ_jC(k-1,j-1)C_jA_(k-j); classes being distinct, every connected partition is counted exactly once (a missing class or wrong |Aut| changes the sum). It contracts by eliminating vertices of degree <=2; the six classes left with a degree-3 vertex reduce to K4, summed directly. κ_j(H) follow from E H^j; m_k=Σ_j C(k-1,j-1)κ_j m_(k-j), and p0 is restored binomially. Without given nodes, use the Gauss nodes of these moments rounded to 1/1024 (any distinct nodes are valid). In energy() and tail8 a degree-five value r>=TH7 (r>=TU without tilt; tail8 uses T8) becomes max(r, its four-node value). Four-bit exponents cover degree <=14. For |x|<=1/2 use degree-16 Horner with error <=36/(35·2^17·17!), then outward square after range halving.
### 3.3 A quantitative overlap upper
For A negative and B nonpositive cover the positive root and negative A1,Aa,Bb,C1,Cc,D1,Dd with a,c,d∈{2,3}, b∈{1,2}. In signed coordinates y>=0 let M=diag(sign)K diag(sign), C=T²1'K1, v=T diag(sign)K1-Te_0>0 and W=C-T²=v'M^-1v. Set r=v'y, p_i=v_i y_i/r. Then
    y'My=r²/W+2r²B(p), B=p'[diag(v)^-1 M diag(v)^-1-11'/W]p/2>=0.
Use Jacobian r^7/(7! prod v_i) for uniform simplex p. Integrate exp(-C/2-r-r²/(2W)+γrp_0-r²B)/((2pi)^4 sqrt(det G)) with γ=-T/v_0.

Let I_n=∫_0^∞ r^(n-1)exp(-r-r²/(2W))dr. Complete the square for I_1 and enclose its error integral by alternating 17/18. By parts I_2=W(1-I_1), I_(n+1)=W[(n-1)I_(n-1)-I_n]. Round outwards.

Round coefficients of B up in units ε=2^-32 to get B'. Since p>=0 and sum p_i=1, 0<=B'-B<=ε. Bound B^k above by (B')^k and below by (B')^k-kε(B')^(k-1). Clamp lower angular integrals at zero.

Group coefficients of (B')^k times prod e_i! by h=e_0 into A_h. The simplex mean is 7! prod e_i!/(7+|e|)!, giving tilt terms γ^j I_(8+2k+j) sum_h A_h binom(j+h,h)/(7+2k+j)!. For j>6 the tail ratios are <=γ sqrt(W/(8+j)) at k=0, else γ sqrt((8+2k+j)W)/(j+1). Use p_0<=1 and I_(n+1)^2<=I_n I_(n+2)<=nW I_n².

Interpolate exp(-X) at 0,0,0,h,h for X=r²B, h=d/c from lower third and upper fourth moments. Remainder -exp(-ξ)X³(X-h)²/120<=0. Decrease of ∫_0^1(1-s)²exp(-hs)ds gives negative cubic and positive quartic coefficients. Their sum at h=d/c is c[exp(-h)-1+h-h²/2]/h³. Reflect C,D.

Subtract 15 parent intersections. Ghosts have one A,C,D=01011 and others 00 with B=10, or B=1011 and A,C,D all 00 except <=1 0100 or two 010. They lie in the cover, but 01011 sends 0 and 1011 sends 1. Deduct their ten disjoint floors.

Active vertices minus active tree edges counts components. In six disjoint records B=10 and A,C,D start 0. Index 4+8i+2j+k needs zero pins 2+i,2+j,2+k on A,C,D. Counts (v,e): (4,0),(4,2) or (2,0), then four (2,0). Deduct components above one, then ghosts from the union. Reflect A,B.
## 4. Initial majority
Split sets are minimum covers of discordant paths (§2). The unique minimum cover of an odd path alternates inside. An endpoint leaves a same-size matching. Exclude it and induct. On even paths the positive cover permits all discordant C bits zero, as in the least optimizer. Isolated vertices are unsplit. Positive repeat mean and decaying covariance imply a repeat on either ray almost surely.

At a positive root let A,B and C,D indicate nearest negative pins on its line and partner line. Two zero root C bits require AB or a zeroed positive agreement edge. The latter splits both ends, forcing 0110 in one of two orientations. Mixed C bits require exactly one of A,B, and deletion of M requires C or D. Use (A+B-2AB)(C+D-CD)<=AC+AD+BC+BD-2AB(C+D). Pattern 11011 at a negative root forces two positive C bits by the odd-path rule. Thus majority is at least
```
Phi(−T)−y−2p_0110−4p_cross+4p_triple+p_11011,
y=P(R>T,A=B=1), p_cross=P(R>T,A=C=1), p_triple=P(R>T,A=B=C=1).
```
Given R=z, the pair has mean rz, variance v=1-r², rho=(r_neighbor-r²)/v, with r=97/114 and r_neighbor=529/722 or 2ar-a². Its lower tail averages Phi((T-rz)/sqrt(v(1+rho)/2)-sqrt((1-rho)/(1+rho))S) over S=|N(0,1)|. This decreases in z,S for z>=T. Use rectangles of width <=1/64 up to five, lower endpoints, directed upper masses and union tails. CDF midpoint mesh 1/1024 uses |phi''|<=1 and directed monotone brackets.

For 0110 at zero use the signed even moment expansion in §2.1. Its derivative is the sum over faces i of -s_i phi(0) times the conditional three-sign probability. Compute that probability by the three two-sign moments with covariance C_jk-C_ji C_ik. The derivative is positive. Prékopa log-concavity in the common threshold then gives p_0110(T)<=p_0110(0)<.0121. Use the halfnormal certificate in §3 for the two positive witnesses, with opposite root sign for 11011. The checker obtains:
```
y ≤ 25662444692/10^12, p_cross ≤ 11142921838/10^12,
p_0110 ≤ 12083713437/10^12, p_triple ≥ 1272902052/10^12,
p_11011 ≥ 14572880678/10^12,
initial majority after the matching repair ≥ 568158896063/10^12.
```
The additional motif debit leaves at least 542496451372/10^12. The repair calibration uses the pre-motif margin. The strict margins persist on finite neighborhoods by continuity of the Gaussian threshold distributions.
## 5. Simultaneous local erasure cannot increase the same edge-split energy
Let S be the positive edge set and E(S)=sum_v NAE. For a patch B choose the least minimizer among subsets of S agreeing outside B, which exists by submodular meet/join closure. Write C_B for its removal set. For any union D of earlier removals,
```
E(S − (D union C_B)) ≤ E(S−D)+E(S−C_B)−E(S−(D intersection C_B)).
```
The last set is feasible for patch B, so the last two costs sum to a nonpositive quantity. Thus independently activated patches, each minimized from the original S, can be intersected without raising cost. Transfer through a large-girth marked graph by extending the partial right translations on reduced words of length <=L to permutations. Evaluation at the empty word excludes any nontrivial relation of length <=L. Split each anchor along its marked M edge.
### Relaxed terminal majority
Free the internal edges and extend each disjoint boundary C ray by three straight vertices, freeing the joining C edges. Drop interior C ceilings, pin raw-negative interior M to zero, and fix extension M to its raw bit and far C to one. Fixed bits dominate actual ones. The meet is feasible for the actual patch and the join for the relaxed patch. With constant outside terms, submodularity and leastness bound actual root bits by the relaxed least minimizer.

Clamp the cost difference to {-1,0,1} by NAE's one-bit cost change. Four choices give sign(x+y). Joining M gives sign(x-1) when pinned, else sign(x+sign(y+z)), with straight x. Extend by sign(x+2b-1) from +1. L_k decreases and its full update is <=L_(k+1). Thus d updates of L_3 fit radius d+3.

At the root use its four trits z_i, pairs (0,1) and (2,3), and b=[R>T]. The least optimum bits are
```
m = b AND [sign(z0+z1)+sign(z2+z3)>0],
e_i = [z_i+sign(z_(i xor 1)+(b?sign(z_(i xor 2)+z_(i xor 3)):-1))>0].
```
A free bit is one exactly when it strictly saves cost. The majorities of (e0,e1,m) and (e2,e3,m) are monotone. Check all 162 literal cases.
### 5.1 Directed graph calculation
Positive monotone updates preserve increase in D,P. Store lower m and upper p. Round D then P up. Use maximal trits outside.

Let gamma=(t-a)/t=13/41, beta=2045/1148, and Y=P-gamma D. Write x=tD+2a²W, z=aD-atW, u=tx, and v=2az. Then u+v=D, x²+2z²=D²+2a²W², the two child second coordinates are x+tY and beta z+aY, and the raw pin score is Y+(t-a)v/(2a²t). Auxiliary first coordinates sum to 2z. A bin endpoint x_i looks up contrast Y+x_i-gamma D_i after rounding its first coordinate to D_i.

The stored first-coordinate step is h=1/d before striding. Bins have width h/2. At main index k, their indices sum to 2k+1. For bin midpoints u_i,v_j the lower mass is
    (ell/sqrt(pi)) exp(D²/(2a²)-ell²/12) exp(-u_i²/(2a²t²)) exp(-v_j²/(4a⁴)),
where ell=(h/2)/(2a²t). Jensen gives this lower mass by integrating exp(-W²) over an interval of width ell and using the mean of W². For auxiliary index k, the bin indices sum to 4k+1. With midpoints b_i,b_j and ell=(h/2)/a, the same argument gives the mass
    (ell/sqrt(pi)) exp(z²/a²-ell²/12) exp(-b_i²/(2a²)) exp(-b_j²/(2a²)).
Use upper bin endpoints and assign omitted mass to the maximal output.

Use degree-11 Taylor at b/256 and eight downward squarings. Scales are 11264, 2^40 and 16384. At the pin bin, multiply its lower pinned mass by the exact negative and nonpositive differences of the fixed-negative and unpinned matching laws. Check base-2^64 carries and split by residue. Drop unsigned input degrees only when their sums miss the output range. Unsigned auxiliary lanes keep fixed-width bytes and subtract coefficientwise.

Start with three straight sites and meet with the preceding law. A nonpositive child is negative with matching zero. A nonnegative child is positive with matching one. At $d=306$ use main, auxiliary and contrast (full radius, endpoint) pairs $(159,367),(171,389),(196,484)$ and outer stride five. Integrate to 789 and 966. Ten increasing-contrast sweeps retain skipped rows and advance <=509 levels each. Pack exterior suffixes separately. Skip unread auxiliary writes and rows outside the continuation stencils.

Connect consecutive tables u,v in (m,1-p) from the last sweep. Round the auxiliary squares and exact polarization down to quadratic Bernstein coefficients A00,A01,A11. Bilinear M includes the split pin. Cubic coefficients are M(u,A00), [2M(u,A01)+M(v,A00)]/3, [M(u,A11)+2M(v,A01)]/3, M(v,A11). Subtract the chord and check positivity for increasing coordinates. For the others use the verified start and monotone decrease of the true laws. Depth-12 midpoint subdivision gives residual >=1/(3 PATH_DEN 8^12) with PATH_DEN=121·2^74. Slopes <=16384 give progress >=1/(3 PATH_DEN 8^12·16384) per level. Twice its inverse plus 10·509+3 bounds the radius.

Decode double-unit knots by mixed differences and separable rational cubics. Read signed correction planes for the first table and packed unsigned fees for the second. Check both simplexes and digests.

At the root integrate independent unit Gaussians R,U on [-4,4]×[0,4] by U symmetry. At rectangle maxima one auxiliary pass bounds --,-0 | -+,00 | 0+ | ++. For ordered upper tails (A,B,C),(D,E,F) the pinned payoff is A+D, else 2(CE+BF-BE)+A(1-F)+(1-C)D. Check literal minima and nine simplex vertices. Assign omitted mass the maximal payoff. Round auxiliary rows up to multiples of six, capped at the last, increasing P at fixed D. Steps 1250/40000 double beyond magnitude 2 and give 8158/16384 < 1/2.
### 5.2 Exact fair marginal and cut density
Full activation gives majority below half. Use the pre-motif law of §4 and the calibration in §6.2. Strict margins persist under finite windows, and transitivity gives fair marginals.

If adjacent majorities differ, their shared edge is a minority at one endpoint. A split endpoint has only one minority edge, so expected crossings per vertex are at most expected splits, strictly below c.
## 6. Repair certificates
### 6.1 One-edge repair and marked covariances
120 disjoint six-prefix rows at 11 force a positive C edge of ordered degrees (1,2) and zero matching bits for all exterior trits. M stays one iff more ends have C degree two than zero. Permute each chart's coordinates and check its stored triangular transform. Witnesses 0, 1, 2 (ten, eleven, eleven sites; nodes MN) and all witnesses of at most 17 sites (§3.2 nodes) instead use the §3.2 degree-five Hermite chart on that transform. Pieces at stellar call indices M3 use it too. Selected witnesses (set MZ) add stellar pieces of their orthant outside the cone (§6.2), each with its two-node bound; further listed pieces credited unsubdivided; YM pieces subdivide as YY does (listed sub-piece subset, others 0). Twice the oriented mass gives ≥263997809/10^12 per vertex.

On a marked path (w_i,b_i)=(t,a²) straight or (a,at) turning. Covariance is (a+t/2) prod_i w_i + (1/2) sum_i b_i prod_{j!=i} w_j by the independent off-path modes. Diagonal one. Opposite-ray relabeling preserves covariance.
### 6.2 Adjacent-center repairs and longer tails
Expand (3d−d²)/2. The saving sums 4−d_u−d_v over deleted edges and one per adjacent deleted pair. Count singleton and certified nonnegative-flank center repairs once.

Recognize by the invariant degree test. C bits, C counts and M bits are nondecreasing in exterior trits. Test positive edges at minima, and saving >= 1 with nonnegative flanks at maxima (by monotonicity, saving at minima is at least saving at maxima). Symmetries preserve covariance and tests. Credit 328 disjoint images of 135 seeds. Check Jensen or the two-node lower bound per seed. Seed charts are b+LH (H halfnormal, L>=0 lower triangular with columns a_k, b>=0). Stellar subdivisions of orthant O at a_0..a_(n-1) tile b+O⊂O by b+cone(L) and pieces b+cone(a_0..a_p,e_p,e_k:k>p,k!=j), L_jp>0, lower triangular (G) in row order (<p,j,p,rest); add two-node bounds of charts b+G(h+μH), μ,h>=0, μ lower triangular. A piece is the image of O under x↦b+Gx, so for pieces in set YY subdivide h+O the same way with μ in place of L, keeping pivots p'>p and crediting a listed subset of sub-pieces (others 0); further listed pieces credited without subdivision; the composite of G and the new piece map stays lower triangular. Charts listed in R3 (call order; 1000 at seed 24) use the degree-five bound of §3.2 on their tilted form.

Delete k=1,2,3 successive positive C edges of weight −1 with positive nonnegative flanks. The k+1 pair terms yield net one. Charges stay disjoint with shared flanks. Lengths are exclusive at each start. Check 17 disjoint cylinders, counting either orientation once; credit the mass of all 17 (§3.2 degree-five chart), plus selected stellar pieces (as below) and further listed pieces unsubdivided; at listed stellar call indices the tilted form uses the §3.2 degree-five bound. The floor is 15718646177585161/2^72 per vertex.

Delete a positive M with its positive incident C edges of nonnegative weight if M weight plus their count is positive. All its M–C charges belong to it. In six old charts per orientation the low pair pays M, and each high pair earns one. Eight choices at density 1/2 give factor four. For 25 new charts fix core trits and check partner maxima. Exchange ends and opposite rays. Use disjoint new images outside old images. All 25 are checked, but listed charts (SM) take mass 0, a valid lower bound. Multiply mass by guaranteed gain and density 1/2. Add the selected stellar pieces (as above) of each chart's orthant; every piece subdivides as YY does, crediting a listed subset of sub-pieces (others 0); pieces listed in ZX are also credited, without subdivision. Matching pieces at a listed set of stellar call indices use the degree-five bound of §3.2 on their tilted form. Charts of ≤18 sites use the §3.2 degree-five chart.

Activate repairs at common p and delete their union. Each gains at least one on at most six vertices, covering one sixth of majority loss. Repair credit B=§6.1 bonus+§6.2 floors<.001 and initial majority exceeds .504 after the motif debit. If activation crosses half, the pre-repair majority above .568 gives gain >.068/6>B. Otherwise use terminal patches. Deletions preserve terminal domination. Finite windows retain strict margins.
