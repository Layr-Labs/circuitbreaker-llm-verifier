# 21047/59819
## Thm
For fix.NP language L below,at ev.large enough int.bit len N,
C_{B_2}(L_N)>c N sqrt(log_2 N);
c=21047/59819>0.35184473160.(T)
Rules.md nonuniform single-out.B_2,ret.gates counted;witnesses not inputs.
Based on FLYING-SNUFALUF 167c1010 (including newjordan a6524357, 13b68bc1 & the earlier sources). Here we reorient a set of entire two-block products at the first doubling and bound the resulting description cost directly.
## Lang
Let N be actual input len.Reject for N<4.Put
r=floor(sqrt N);M=N-r;
W(N)=(N+2)^500;T(N)=(N+2)^10000.
Use r prog.bits then M data bits;reject witnesses longer than W(N).Use read-only endmarked data&witness tapes(alphabet in ord.:left end,0,1,right end),and T(N)+1 work cells(alphabet blank,0,1).Start state zero,heads on both left ends&work cell one,work tape blank.
Prog.begins w/1^v0 for v>=1 nonhalting states.In lex.ord.of tuples of state 0,...,v-1&three scanned symbols,read 48v ents.Ea.gives two-bit work symbol,three two-bit moves in tape ord.(left,stay,right),and ceil( log_2(v+2))-bit next state.Inds.are zero-based&ints.big-endian.States v,v+1 halt accept.and rejecting resp.Require zeroes in rest of prog.field.Reject invalid inds.,trunc.,and any attempted move past boundary.Execute trans.by wrt.work symbol,moving heads&taking new state.Accept exct.on accept.halt w/i T(N)trans.Let L_N(x)=1 iff this verifier V accepts some witness for x.
Poly.simulation scanning all regions/tbl.ea.step w/bin.clock;fix.prog.fits eventu.by fixing 1st r input bits.
## T
Use k,t,b of walks §§1,5.Program one ignores witnesses&computes §1 test w/M_data=M in O((M+2)^4)trans.,eventu.fitting pref.&clock.
Program two verifies B_M of §T4 below on data(len param M).Use diag.§§1-2 below w/n=floor( M/2),k=floor( M^{1/200}).Reject for M<4 or k<2&on format or size errors.Check witness bound
W_B(M)=(1+(M+2)^100)(M+2)^300<=W(N).
Diag.§1 implements Q_k by bdd.trans.,squarings&endpt&parity eliminations,meeting §T1 by §T5 below.Use §T4 verifier there on all recs.Fix one;L is ind.of it.
### F
Let P=M+2.Check lens 1st(scan<=(W_B(M)+1)witness bits+endmarkers),O(log P)-bit counters.At active lens §T1-T4 searches need<=P^80 cands./trial divisors,bit-poly.arith.in log P;diag.§1 loops/conv.O(P^20)ops enumerating coords./states/bits/gates.Final alg.own P^100 clock w/supplied replies.
Per §T4 O(P^102)field certs.incl.prelim.lists,ea.<=4P trials,<=P^160 slots;per slot<=P^3 sample occs.,addrs.(<=P coords.,O(P^2)seed cells),prelim.scans,<=1 supplied M^2-bit prog.test.Even P^3 scans,O(P^4)pointer compars./eval.,coeff.loops:O(P^30)ops/slot.Sum w/o listing competing polys:O(P^1000)ops/words incl.gen./scans/trail/rejects;malformed sizes 1st.
Compile fix.-wd.bin.tracks,pos.marks,work list;scans<=quad.time/op,O(P^1000 log P)symbols->O(P^3100)trans.fit T(N)eventu.Honest accepts work;malformed/overlong never falsely accept:exct.B_M.
## T
If(T)fails infinitely often,take those lens w/s=C_{B_2}(L_N)<=cN sqrt(log_2 N).Pin prog.one&spare bits(<=one extra gate,§T4 below).This single topology for all controls gives graphs of walks.Apply compression on large enough such graph aft.fixing compar.and packing csts.Then diag.(1)below gives C_{B_2}(H_M)>n^(1+nu)eventu.for fix.nu>0.
But pinning prog.two gives C_{B_2}(B_M)<=s+1<=floor( M^{3/2})eventu.,hence by §T1 (T1)below,C_{B_2}(H_M)<=s+2=o(n^(1+nu))since n~ N/2.This contrad.proves(T),so C_{B_2}(L_N)/N->inf.
Decimals exct.;certify.py/walks_cert.py fin.ineqs.,both phases(entropy:rate;geom.:§7 margins,Z lens 18,19)must pass.Geometry recomputes drift,b_i,Kraft over unstored lens,assrts.entropy bds.(drift>=20.21055427292,b_i<=ir,Kraft<=le);entropy adds singles j>=16.
## P
Assume no compar.family.Use walks §§5-6 in orig.units.For dyadic s>=2 sample s/2 ind.adj.blks.of D.Put L_2=D and L_s=K^{s/4} for s>=4 where K is the oriented two-block law below. Let Q_s symmetrize L_s;project Q_s by start w/unif.frames&forgetting term.frames to obtain D_s.For elig.x^0 of §5,at fix.s as ord.grows we claim
L E_{D_s}(x^0)>=4sgamma G-o(1);G=t[(kappa-A/2)g(r)+(B/2)g(r')] per walks §6.(A1)
### A
Per blk.draw n,m~pi ind.Sum adj.pair rule(with deletion)&foll.alternative,normalizing aft.len avg.Sample overlap class of §6;at pos.new radius j use T_j (T^s_j if j>=16)w/wt (R_j/U_j)(xi_nm+a_n a_m(z+hsigma+F)/rho^2);at zero use wt zero.This gives D aft.multiplying by t.
Rel.to unif.labeled paths of these lens,resp.dens.bef.normalization are<=eight(col.wts.<=3(a+.07)or one,four poss.sign pairs)and,given class,2(chi+3b_*)by a_n<=1,z+hsigma+F<3h&orient.From ev.frame unif.choices project to mixtures of orig.col.words ind.of init.vert.and 1st frame(§6).Ea.blk.uses<=2(n+m+2)orig.steps since j<=n+m.Thus for any event Ac of input lens §5 fix.-word estimate bds.contribution on cps.by
C_sE_0[B_s^2{1}_Ac] E_1(x^0);C_s=[t(8+2(chi+3b_*))]^{s/2}.
Here B_s=2 sum_{l=1}^s(n_l+1)has fin.2nd moment by geometric decay under ind.sampling(subscript zero).Event prob.is<=C_s Pr_0(Ac).
### Orientation at the first doubling

Continue to denote the original one-block law by D. A block either has one matched component (law M in §E, including singles), or a mismatch joining two successive runs. Partition the original i.i.d. D blocks into disjoint ordered pairs starting with blocks 1 and 2. We will orient some WHOLE products of two matched components and no others.

Write S for exchanging both generators (all turn signs), R for reversing a word and negating its increments mod 3 without changing the sign of any individual turn, and J=SR=RS for the companion. Here R reverses the order of factors. By walks §6 the permutation of Rw is the inverse of that of w, on the full lift including inactive ranks. S commutes with reduction since it preserves which signs agree. Reversal also commutes with reduction since negation preserves addition. In particular J of a word of length l and first sign s starts at its terminal color with first sign (-1)^l s.

Each D block has the same law as its companion (including reversed order at a mismatch). Indeed Y has this property by the orientation and fair-sign rules, and so does every single component conditionally on radius, by the same reversal rules. For the adjacent pair part, reverse and exchange arms, transferring any one-arm flip to the corresponding arm. At a match the junction color stays fixed, the outward tags swap and the weights agree by symmetry. The deletion and subsequent reorientation respect this pairing by walks §6. At a mismatch the two labels have product weight on unequal colors. These symmetries include each of the two sublaws consisting of single components through length 15 and retained matches from original total length through 15.

Let M0 be the sum of those two sublaws, with the latter discarded on a deleted pair. All its words have prescribed first sign omega. A component's start color i, length n and MSB-first bit string x of increments (zero for 1, one for 2) therefore suffice. Among two successive M0 draws inside an aligned pair, require the terminal color of the first to be the start of the second. In the following table (i,n,x,m,y) gives the first component and the length and bits of the second. Bit strings are specified by integers including leading zeros to the given length.

 i n x m y
 0 2 0 2 3
 0 4 3 2 0
 0 3 7 3 0
 0 3 7 4 3
 0 3 7 4 2
 0 3 7 3 1
 0 4 3 4 3
 0 4 3 3 1
 0 4 3 4 2
 1 3 3 4 2
 2 4 11 4 2

Include also (Jv,Ju) whenever (u,v) is listed. Use set union, counting duplicates once. This selection uses only reduced component labels and membership in the two indicated sublaws. It does not use neighboring blocks, frames, graph order or a cutoff. On each selected pair replace uv by S(uv). Equivalently exchange all signs of both components after the old rules. Breaks between runs, and all their starting and terminal colors, are unchanged. As an example, the first listed pair changes the signed product (+1,-1,+2,-2) into (-1,+1,-2,+2), the latter already a possible M0 component from color zero.

The companion pair has identical probability. The new product is the inverse permutation of that old companion. Thus the selected part of the kernel is transposed, even for fixed companions or coincident resulting permutations. The new kernel K is a mixture of permutations, doubly stochastic, with sym(K)=sym(D²). This identity is needed at the first doubling only. Subsequent doublings take independent products of K.

The original generating lengths, classes and label probabilities are retained. For the domination above, fix the unsigned data for the two blocks. Pooling all sign choices onto any one final sign assignment costs at most the number of assignments relative to uniform signs. The factor of four per adjacent pair or two per single was already allowed above. Thus even the joint density after sign exchange is covered by C_s, and the same B_s controls lengths. The change is applied before the cutoff. As the selection is deterministic on labels, all conditioned branch weights are still rational after cancellation of the common t power.

### D
In partic.E_{Q_s}(y)=o(1)for all y w/i o(1)
in root mean square of copied x^0,by preceding bound
on cps.&double stochasticity.We prove(A1)at level
of Q_s on ev.such y.For s=2 this is walks(26)
aft.reverting to orig.units.To double take
A=L_s,B=L_s^top. Then Q_{2s}=sym(L_s²), including s=2. At ea.row,ind.draws
from A,B on y have mean sq.dist.>=twice
var.of their equal mixture.Test var.
ineq.of 1st law at draw of 2nd&then test
mixture at 1st barycen.Write m for midpt.
list betw.y&row barycenters of Q_s on y.
By walks(19)&var.ineq.,
E_{Q_2s}(y)=E_{A^top B}(y)>=2E_i v((Q_s)_i y)
>=2E_{Q_s}(m);\|m-y\|_2^2<=E_{Q_s}(y)/4.
The induc.hypothesis applies to m,proving bd.for
next power.On cps.lifted eng.is exct.projected
one,giving(A1).
### F
For fix.s choose int.cutoff C so that
theta_s=Pr(B_s<=C)>1-1/s;
C_sE_0[B_s^2{1}_{{B_s>C}}]<=1.
Use norm.prob.at left.Both bds.follow by sampling as above.Condition on B_s<=C;t^{s/2} cancels&all len,class&lbl.wts.are rat.Grouping by descr.Z_s below gives fin.rat.brs.ind.of graph.Symmetrize&project to D'_s.The tail bd.gives
E_{D_s}(x^0)<=theta_s E_{D'_s}(x^0)+E_1(x^0)<=E_{D'_s}(x^0)+E_1(x^0).
Ea.br.(Z_s&fair dir.)projects perm.or inv.,doubly stoch.with row supp.<=fix.frame count F,transposing by reversing dir.(unif.fibers).Binary entropy satis.theta_sH(Z_s| B_s<=C)<=H(Z_s)by concavity.
Apply walks(21)to(D'_s+K_1)/2,treating sym.K_1
as one br.of row supp.<=three.The br.cost is at most
1+1/2 log_2 3+1/2(1+log_2 F+H(Z_s)/theta_s).
The norm.lists have E_1=O(1/L),hence are elig.
Combining(A1)w/(21)&taking graph ord.to infinity at this
fix.s gives
sgamma G<=3+log_2(3F)+H(Z_s)/theta_s.(A2)
## E
### W
Countable probs.a_i,wts.b_i>=0 sum<=one,
H(a)=sum_{a_i>0}a_i log_2(1/a_i)<=sum_{a_i>0}a_i log_2(1/b_i).
Fin.right sum a_i ln(b_i/a_i)<=b_i-a_i incr.fin.supp.parts;costs converge monot.Fns.cannot increase entropy:message->outcome>=its mass.Prefix lens d:wts.2^(-d),disj.cylinders.
### T
For the reference D sequence without pair changes or truncation:excursions adj.signs,join mtch.cols.;record run start col./reduced word(maybe empty),determines prod.(walks §6).Infinite contin.:R^{(0)},R^{(1)} run laws fresh blk./inside mismatch,start masses B_i,1/3 resp.Mismatch pres.exc.marginals unif.ind.junction cols.;given 2nd start,earl.history no further cond.
Let Y be directed exc.law incl.init.mass 1/3 per col.On reduced words w/start cols.,sum surv.adj.match wts.(incl.t&both exc.probs.)&singles tR_j T_j (T^s_j for j>=16,walks §6)to get M.Let * concat.at equal cols.,reducing&sum.prods.by new words.Right mult.by A scales by 1-B_i at term.col.i (obtained by addition).Then
R^{(0)}=2tY/3+M A+M*R^{(0)};R^{(1)}=Y A+Y*R^{(0)}.(B1)
Internal mismatch mass2t/3 ends 1st run;else term.col.j,next ind.blk.starts j prob.B_j in row.B_j<.335:contin.ends a.s.,fin.mean len geometric/bdd.cond.blk.lens.
### E
Per subsequent blk.,independence gives start probs.(1-B_i)B_i,2t/9 at i in phases zero&one.Put
W_i=(1-B_i)B_i+2t/9;P_i=((1-B_i)R^{(0)}_i+2t R^{(1)}_i/3)/W_i.
The resp.cond.laws are R^{(0)}_i/B_i&3R^{(1)}_i:external break imposes no further cond.given start col.Finite entropies follow by coding len j w/j ones then zero,init.sign(fix.at zero len)&j magnitude bits.
For i!=j a break i->j has mean count per blk.
b_ij=B_i B_j+t/9
up to O(1)in tot.at boundary.External breaks use ind.blks.Internal mismatches have unif.junction cols.bef.mismatch test.Row sums are W_i.Use trans.wts.Q_ij=b_ij/W_i.Send count minus one in log_2 s bits,1st col.in two bits,then words using u_w/Z_i of Charges at their start col.i exc.for last,which uses above elementary code.Use Q from ea.terminal col.to next start.Weights sum to<=one by successive decoding.
At potential starts charge complete words in the infinite extension without conditioning on the run count. The initial and terminal boundary costs are bounded in mean by the argument below.
Put h=sum W_i(1+H(P_i))/2.Certify encloses B_i,W_i,Q_ij outward(B_i<0.5 assrt.).Ignoring O(1)end costs,saving per s from Q vs one bit is C_Q=sum_i W_i(1-H(Q_i))/2>=sum_i B_i^2(B_j-B_k)^2/(4 W_i ln 2)by -H_2''>=4/ln 2 (j,k other cols.,ln 2<=_LN2H from 50-digit Decimal,lower B_i,upper W_i).
### Expected price of a changed pair

All reference laws (B1), P_i and the estimates in Charges are for the old independent D blocks. Define Z_s to be the sequence of runs of the changed walk after reduction, recording even empty runs with their start color. Use the same code on old and changed sequences. At start i use probability u_w/Z_i from Charges, i.e. the nominal retained masses and floor weights. Use Q for breaks. The boundary conventions above still apply.

For the old walk the expected word cost is bounded using (B1) by counting starts in the infinite extension. In particular h_hi-C_Q bounds the cost per s of this specific code in the limit. Indeed the identity
 E_{P_i} log_2(Z_i/u_w)=log_2 Z_i+E_{P_i} c_w-E_{P_i}phi/16+E_{P_i}f/16
uses precisely the RHS bounded in Charges. Thus this argument does not require knowing the new marginal law. An orientation change in one run leaves its start and end fixed, so all normalizers and transition prices cancel in the difference.

Work on the two-sided sequence of independent aligned pairs. Blocks have finite second moments of total input length. A run continues over l external boundaries with probability at most .335^l given its initial endpoint, and similarly backwards by companion symmetry. Consequently each fixed block meets only almost surely finite runs. The expected number of blocks and sum of input lengths of runs meeting either boundary of a finite sample are bounded uniformly, by Cauchy and the summable geometric square roots. The same bounds hold after changes, as break locations and the input length envelope stay fixed. Prices are bounded above by 38+3 times word length plus a bounded normalizer by the floor formula, so boundary terms affect cost by O(1) in expectation. Below we may sum the infinite-run increments over the sample, since absolute increments are also at most a constant times one plus the run's input length. Charging this per block in either boundary run remains O(1) by Cauchy with the geometric tail (condition on its block count and use the sum of second moments). For large dyadic s there are s/4 aligned pairs.

Within each complete run telescope the cost changes from left to right. Fix one selected event at an aligned pair with old reduced product x:i→j of length n<=8 and probability p_x (label events separately even with equal x). To its right, until the first break, the old unmodified extension b has law
 J_j=(1-B_j)identity_j+R^{(0)}_j,
where identity_j is unit mass on the empty word at j. This follows from immediate failure to match or starting a fresh block with matching initial color. Similarly the original left extension has law Ja where a has law J_i (here J without subscript is the companion). Both statements include a possible internal mismatch. The extensions are independent given the event.

Earlier changes may have modified the actual left extension. Couple by the original draws; write it as Ja' by applying the involution. For it to differ, a previous selected pair must lie in the same run. Looking back across k intervening pairs requires two matching continuations per intervening pair with no internal break. The blocks before changes are independent, the pre-edit colors still apply and the total selection probability per pair is below 1e-5 (checked below). A union bound gives
 Pr(a'≠a | event)<=1e-5/(1-.335²).
This needs no independence of different changes within one run.

For a possible left and right label a,b put w=reduce((Ja)x b) and w'=reduce((Ja)(Sx)b). Their common initial color is the end of a. Use
 g_x(a,b)=log_2(u_{w'}/u_w),   L_x(a,b)=58+6n+(9/2)min(|a|,|b|,15).
Here g_x is saving in bits. We have
 |g_x|<=L_x+(9/2)(|b|-15)_+.
Indeed 0<=log_2(u_v/b_v)<=58 on every word: u_v<=Z_i<2, K_i<38, 11·19+f(19)=296 and above length 19 the ratio is one. In the log ratio of floors the additive score changes by -2phi(x), bounded by 22n in magnitude. Also | |w'|-|w| |<=2(n+min(|a|,|b|)), since multiplying any reduced word by a length-k word on either side changes its length by at most k (subadditivity applied also to its inverse). The penalty f has slope at most 36. These bounds give the claim.

Clip g_x symmetrically to [-L_x,L_x], denoting the result by h_x. Then g_x>=h_x-(9/2)(|b|-15)_+. By the definition of P_j and W_j<1-B_j, the expected penalty is at most 8 b_j since f(l)>=9(l-15)_+ and b_j bounds E_{P_j} f/16. Since L_x<=173.5, replacing the actual left extension a' by a in the expectation of h_x costs at most 347·1e-5/(1-.335²)<.004.

Take any finite lower masses q_i<=J_i and T_i(k)>=Pr_{J_i}(|a|>=k). For any finite set of contexts with |a|+|b|<=min(17-n,11), define
 D_x=sum q_i(a)q_j(b)(L_x+g_x) - (58+6n+(9/2)sum_{k=1}^{15}T_i(k)T_j(k)) -8 b_j-.004,
with the first sum over the chosen contexts. On them |b|<=15, so g_x=h_x. Everywhere L_x+h_x>=0. Independence before earlier changes and the tail-sum identity for a truncated minimum therefore give expected saving at least D_x. Summing the telescoping increments and using lower bounds only for positive savings proves
 H(Z_s)<=(h_hi-C_Q-C_pair)s+O(log s),   C_pair<=(1/4)sum_x p_x D_x.  (B2)
We use the checked positive lower value of each D_x below. This is a bound on the expected cost of the stated probability code and hence on entropy, including the count and first-color fields.

### Finite checks for (B2)

In certify.py the table selected is built before deleting M0. For each listed pair, dh gives the junction and final colors, ft the reversed complemented bits and bw the prescribed signs. The four fields of each key are the starting color, the two (length,sign bit,bits) triples and terminal color; sign bit zero means positive. The table value is the product of the two corresponding M0 masses. With the two component errors below 4.3e-9 relative (walks §7) and one multiplication, the factor 1+1e-7 covers the true total from above. This gives the stated strict bound on selection probability. For the final sum use factor 1-1e-7 on these products.

In eC of walks_cert.py, ext gives the q_i. At the empty word use only the immediate break with mass 1-B_hi[i]. At lengths 1 through 11 use the pooled F of (B1), before forming Z, for each sign and bit string. Multiply all these entries by 1-1e-8. They are lower masses by the retained recursion and the checked total rounding bound below 1e-9 in walks §7. The reciprocal convention for signs is converted at this lookup. Compute T_i(k) as 1+1e-12 minus the fsum of these lower masses at lengths below k, clipped below by zero. This covers summation and subtraction error on total mass at most one.

For each event and left and right extension pair of total length at most min(11,17-n), eC may omit products below 6e-08. This is lower summation regardless of borderline decisions. The routine mul reduces two signed alternating words by comparing the terminal generator and initial generator. If these agree, the number of cancellations is the common length of the reversed complemented suffix and the incoming prefix, found from the low differing bit or full overlap. If neither side is exhausted the first equal magnitudes merge to their complement. If the first word is exhausted the sign advances by its length in the second word. This gives both w and w'. A price lookup always uses the same start, the terminal color of a.

The price is min(K_i-(phi-f)/16,-log_2 phat) with infinite second term at zero and word lengths at most 17. Use the nominal stored masses with the same scaling as in Charges. A discarded mass smaller than 1e-16 cannot affect a lookup since b_w>=2^(-38-(11·17+f(17))/16)>1e-16. The score and cap parts are exact dyadics. The scalar log routine's error is below 2e-11 by walks §7, including the conversion of a scaled mass; 1e-9 is subtracted before clipping the bonus at zero. Terms use nonnegative products with at most four additional roundings. The fsum of under 500000 such terms has magnitude below 350, and the tail dot product has 15 entries in [0,1+1e-12]. Even charging 500010 sequential roundings at unit roundoff 2^-53 on magnitude 400 costs below 3e-8. The subtraction of 1e-6 per event covers these errors and the final subtractions. Each computed D_x lower bound is positive. The 1e-13 reserve after multiplication and summation covers the remaining fewer than 100 operations on terms below .01. No optimization or unproved enumeration of histories is needed to use this finite set.


### W
Sentinel-prefixed incr.bits,1st sign separ.(empty sign zero).Equal signs:match sfx./reversed pref.,unlike cancel,1st equal(least set bit masked complemented XOR)merge complement;advance surv.signs deleted pref.len.Otherwise concat.(walks §6).
### Excess
Retain exct.61-state 4-pending-letter Markov chain(H=0,...,22),aggregating comps.by 4-bit endpts.(s_init,fk_4,c_end,lk_4)at upper masses:
* Retained M_0,Y thru len 15 from fw()(times 1+delta).
* Y[16..28]:L=16 from bw[16],dh[16];L=17..28 via exct.mid-sum-mod-3 DP cnt_m w/fair 1st sign.
* Singles[16..26]:exct.4-bit pref./sfx.DP for psi(w)>0&psi(w)<0;ties psi(w)=0 routed conserv.to omitted oM[i][L].
* Matched[n,m<=16,16<=n+m<=20]:not reoriented by D (walks §6),so(s_1,fk_1,c_end,lk_2)is exct.;contract arm-1&arm-2 endpt.tensors acr.exct.cancel.depths 0<=k<k_m=3 if n,m>=8(else rj),routing deeper cancels.conserv.to upper len max(0,N-2k_m-1)in oM.
* Matched[max(n,m)>16,n+m<=60]:reoriented by psi(preserv.|reduce|);route exct.closed-form walks §6 red.-len distr.(1/2 at N,2^(-2-k)at N-2k-1,2^(-1-h')at |n-m|)to oM;Singles[27..60],Y[29..60] stay at N. For n,m<=16,N>20,reset via ppM[m][k],k=0..3:minimum over junction colors,k-bit prefixes&signs of outgoing mass with that prefix&sign ((2^(m-k)-|ce|)/2^(m+1),ce=prefix sign sum).Given incoming arm,matching sign&inverse k-bit suffix as prefix forces length<=N-2k-1(both arms remain).These nested cuts give stoch.upper length law by successive differences of 1,ppM,0 at N,N-1,N-3,N-5,N-7 in oM.Indeed thin the k=3 event to its stated mass then extend inside each larger event to its mass by auxiliary randomness on this pair.
* Analytic N>=61 tail:w/C_pi=max_{1<=n<=60}(Ph[n]/r^n)e_2 (exct.geom.decay for n>=10),exct.geom.sums s_0=sum_{N>=61}r^N,s_1=sum Nr^N,s_2=sum N^2 r^N bd.all n+m>=61 pairs&Singles[j>=61] (ev.n+m>=61 has max(n,m)>=31>16,so sigma=F=0,mult.<=chi+z/rho^2<1 assrt.).Placing max(M_61,L_61/(70-H_max))e_2 at bucket N=70 dominates both raw cont.mass&(N-H)_+ excess for all H<H_max.
Domination holds by splitting at omitted resets:inside ea.seg.,reduce(A_t)=reduce(seg.comps.)by assoc.,so |reduce(X+Y_t)|<=|X|+|A_t|<=acct.;omitted resets add L>=|reduce(C)| by subadd.,pres.pathwise bd.(resetting u to empty on omitted oM/oY steps at d=N+|u|&max.cont.over cols.).Raise lengths N in Pm to max(1,N),so H>0 uses earlier thresholds.H=0 uses sum over cols.to dominate max.For ea.H=0,...,22,183 lin.eqs.q=Sr+Rq(R>=0,row sums W<0.5 assrt.)bd.excesses;float iters.only propose q_s.Enclosure:je()builds R,Sr,bj by +,x of nonneg.upper-endpt.inputs(M0/Y masses x(1+delta),Ph/Kh/Rh upper,Bl/Wl lower,bw/dh exct.ints;walks §7)&previously cert.Gc/Qv(below),so exct.coeffs.are monot.in inputs.Only subtractions:hd-hvH(hd,hv nonneg.sums;code adds 1e-9(hd+hvH)),1-Bl(x(1+1e-9)in Js,av),tail 1-r,1-be(mY/mM x(1+1e-9));70-H etc.exct.Ea.coeff.summand passes<=5x10^5 binary64 roundings(<=6 aggregation stages,ea.adding<=65536 terms/cell:initial dict/arr.,Zh/L0,nl tree,d,R/Sr;assrt.mN bds.row keys),rel.err.<5x10^5x2^-53<6e-11,underflow<1e-300;hence exct.R,Sr<=(1+1e-9)(comp.)+1e-14 componentwise.Cert.is exact dyadic-int math.sumprod (as_integer_ratio common power-of-2 shift,bit-identical to exact Fr) residual dr=max_h[(1+1e-9)(Sr_h+sum_x R_hx q_s[x])+1e-14(1+sum_x q_s[x])-q_s[h]] (floats exct.,sum_x all 183),W=max_h[(1+1e-9)sum_x R_hx+183x1e-14] exct.Fr;q_s+max(dr,0)/(1-W)rounded up is a supersolution of exct.system(R>=0,W<1),then +rel.1e-9+1e-15 pad gives Gc[H],used recursively only aft.cert.Mixing over W_i (lower endpt)w/bj,av pads 1+1e-9 gives upper bds.e_i(q)on E_{P_i}[(|w|-q)_+].
### Charges
Use walks §7 notation.Score turn i->j by its sign times D_j-D_i,D=(0,7,11).Sum phi aft.blk.adjustment;equal-sign sums telescope so reductions pres.it.Write Phi for mass-weighted sum(absolutely convergent by fin.mean len).Then
sum_i W_iE_{P_i}phi=Phi(M)+4tPhi(Y)/3>=drift.
Set s_i=Phi(R^{(0)}_i).By term.marginals in(B1)&complementary stopping probs.,
sum s_i=2tPhi(Y)/3+Phi(M)+sum(B_i-2t/9)s_i&Phi(R^{(1)})=Phi(Y)+sum s_i/3;substitute in W_i P_i.
Retained M word masses carry rel.coeff.intvl.delta<4.3e-9 (t,R_j intvls.,float pads;word-mass round.in walks §7 Float round.);Phi(M)(M words of pair totals<=15&singles)is fsum-summed w/lower endpt where phi>0,upper where phi<0.For Y,S_n is exct.mean prescr.-sign score at len n<=16,checked>0 exct.in certify,summed w/lower pi_n;longer Y excursions have zero mean.Matched pairs of tot.above 15 (whether omitted or ret.)contribute mean phi>=arm means S_n+S_m (n,m<=16)times lower bd.on mtch.coeff.t(a-chi);all other omitted terms are dropped.Singles of len j=16..30 add tR_jE|psi_j| at lower endpts(R_j^- clamped at 0;E|psi_j| by int.DP counts in certify);longer ones nonneg.,dropped.Pairs w/an arm>16 (reoriented by psi,walks §6)have phi=|X+Y|,arm scores X,Y,long fair 1st sign ind.(wt 3(a-chi)),so E phi=E max(|X|,|Y|)=avg_d sum_{u>=0}(1-F^d_nF^d_m)(u),F^d_j CDF of int.|psi_j| at junction col.d (arms ind.given d;rev.symm.);over counted S_n<=E|psi_n|:certify adds 2t(a-chi)pi_npi_m(E max(|X|,|Y|)-E|psi_n|)(lower endpts),n<=16<m<=30.This gives drift>=20.21055427292
Put f(l)=9(l-15)_+ +13(l-16)_+ +3(l-17)_+ +6(l-18)_+ +4(l-20)_+ +(l-22)_+ (slope s_inf=36).By nonneg.linearity E_{P_i}f(|w|)/16<=b_i (ir[i] in certify).Set per-col.dyadic thrs.K_i=K_64[i]/64=(2423,2420,2422)/64,v=phi-f(|w|),b_w=2^(v/16-K_i)(exct.1/64 grid via iP64),u_w=max(phat_w,b_w),Z_i=sum_w u_w,d_i=1-sum_w phat_w.Then c_w=log_2(1/u_w)+v/16<=K_i,giving H(P_i)<=log_2 Z_i+sum_w phat_w c_w+K_i d_i-E_{P_i}phi/16+b_i&
2h<=sum_i W_i(1+sum_w phat_w c_w+K_i d_i+b_i+log_2 Z_i)-drift/16.
Upper log prices(walks §7);upper W_i,ku>0 checked in certify.
In certify,sum_w b_w per start col.bdd.by DP over len(to 72)/score phi(one pass via sign-negation symmetry J=+-1),plus geometric tail from len 73 (assrt.27-s_inf<0&ratio=2^((27-s_inf)/16)<0.85,using exct.1/(1-ratio)tail).Z_i=that bound+ret.excess sum_w(phat_w-b_w)_+;ents<tol dropped(tol 1e-16),mass added back as upper bd.on excess&charge(-log_2(tol)+(11L-f(L))/16>max K_i assrt.at ev.stored L).fsum;log/pow intvl.upper endpts(walks §7).Z_i-1<6e-6 checked.eps_h (gamma_1000 x measured magnitudes,wds.)assrt.<1e-7;h_hi=certified RHS for h plus eps_h before coding savings.
### C
By walks §7 compl.-run rate in(B2)&(A1)gain sat.
h_hi-C_Q-C_pair<=3.49151559759<gamma*3.890080609973<=gamma G,gamma=528863/589234.
Divide(A2)by s&let dyadic s->inf.Since theta_s>1-1/s&F is fix.,(B2)implies gamma G<=h_hi-C_Q-C_pair,a contrad.
## T
Section&eq.nums.restart.
Write M for len passed to §T1 below,n=floor(M/2),k=floor(M^{1/200}).This specifies alg.H_M on n bits bef.choosing any graphs,blks.or circs.,and proves that if walks graphs exist,some nu>0 obeys
C_{B_2}(H_M)>n^(1+nu)(1)
for all large enough M (nu plays no role in verifier).
## 1.
Let Q_k be fix.language of k-bit words(return 0 if k<2).Use big-endian unsigned ints.,l=ceil(log_2(k+2)).Read 3 l-bit fields:nonhalting state count 1<=v<=k,data len d<=k,assign.len h<=k;then determ.trans.tbl.below,d data bits&require rem.0 (reject trunc.or malformed encodings).Use tapes,alphabets,init.config.,trans.ents.,ordering,inds.&boundary conventions of V above,w/d data bits,h assign.bits y,k work cells&l bits/next state(tbl.uses 48v(8+l)bits).Return parity of assignments accepting w/i 2^k trans.(errors contribute 0).Enumeration w/bin.counters&(k+1)-bit clock takes O(k^2)space,while NP verifier uses tbls.
Use Boolean coords.for word,k bits for y (require trailing k-h zero)&3 O(k)-bit config.arrs.:heads one-hot on k+2,k+2,k poss.resp.(legal poss.only),2 bits/work cell,l state bits.Test eq.or 1 valid trans.betw.legal endpts.(halting states:eq.only).For parse,pad.,trans.,init.&accept.circs.,scan k poss.state rows testing only those<v,treating out-of-word bits as 0 w/sep.size chks.;enumerate v to locate data.Check ranges&head uniqueness(disjunction&pair exclusions),select scanned symbols by head bits&instr.by code eqs.,chk.all new poss.,cells&state.Even sep.word scans per offset&coord.w/ripple compars.&additions give poly.gen.&O(k^4)gates.
Square relation k times using shd.interm.arr.&OR-elimination of its bits(§T5 below).Check spec.init.&accept.configs.&eliminate endpts.by OR;include parse&pad.tests,then eliminate k bits of y one by one via XOR of restrs.to 0&1.Halting&eq.conventions give exct.bdd.reachability per padded assign.(OR tests existence,so waiting at interm.verts.creates no multiplicity;pad.gives 1 word/h-bit assign.).Convert Boolean tbl.ops to field rules via §T5 below disj.cps.&coord.merges:b=O(k)field coords.,J=O(k^5)stages(w/i §T1 size bds.).Last tbl.at query word&all rem.coords.0 gives Boolean answer(use cst.poly-basis monomial coord.).Fix 1 unif.impl.ind.of lower-bd.params.(incr.inds.,left folds from neutral csts.,elimination in coord.ord.suffice).
## 2.
Return 0 if n<64.Set w=64 ceil(log_2(n+2));word=w big-endian bits.The n-bit arg.starts w/4 words R,A,u,i:require R,A,u powers of 2<=n,u>=16,A<=u/16,0<=i<R;then A descr.words,trace fields below&zero pad.(reject malformed fields or lens not fitting).Interpretation:proc.i of R,whose descr.words occupy inds.i+Rj(0<=j<A)of cmn.RA-word descr.Dc(ea.proc.sees only its fragment).
### M
16 word regs.&word PC start at 0,phase 0,empty buffer,pad.flag 0.Instrs.=(op,x,y,z,b)(5 words,x,y,z<16),consec.opcodes from 0 in ord.:
* Load immediate b,cp.reg.y,add,subtr.,AND,XOR,left shf.,right shf.,unsigned<(last 7 use regs.y,z in ord.;result->x;arith.wraps mod 2^w,shfs.zero-fill,shf.>=w returns 0;compar.returns bit).
* Load descr.,load work,store work,store out.(addr.=reg.y,data=reg.x;loads write x,stores read x;out.allows only bit vals.).
* Jump to word b if reg.x=0,bin.choice wrt.chosen bit to reg.x,accept,reject.
Ignore unused operands;unl.halting/jumping,advance PC by 5 words.Reject PC overflow,unaligned fetches,out-of-region accesses,invalid opcodes&rejecting halts.Fetch 5 descr.words from PC in 5 consec.microsteps;exec.in 6th w/<=1 memory access.4 disj.addr.regions in ord.:descr.(RA),work(all w-bit addrs.),out.(Ru/16),dummy(1),all initially 0.Descr.writable only during init.;dummy accesses read 0 at addr.0.Let U=Ru,L=log_2 U;U rows 0..U-1,1 probe/row:
1.Rows 0..RA-1 write descr.at their row inds.
2.Rows RA.U-U/16-1 run microsteps(1st has init.state;require accept.halt in intvl.,then only canonical pad.rows;nonprobing steps&pad.use dummy accesses).
3.Last U/16 rows in ord.read all out.cells from 0.
### R
Probe tuple=5 words(region,addr.,chron.row num.,write flag,val.).Row vec.=V=31+5L(L+1)/2 words in ord.:16 pre-step regs.,PC,phase 0..5,5-word instr.buffer,pad.flag,choice bit,orig.probe tuple,1 probe tuple aft.ev.sorting layer,current-mem.-val.word for sorted row.Check all inactive fields 0:buffer holds only words already fetched in current instr.&clears on completion;choice bit 0 exc.at choice exec.;sim.pad.has pad.flag 1&no live state;init.&readout rows have no machine fields(incl.pad.flag 0).
At ev.orig.probe require row num.=chron.ind.,and write,pad.,choice flags bits.Check ea.row's probe&chron.trans.(incl.next pre-step state)using returned probe read val.;end of sim.intvl.must be pad.or accept.trans.;chk.init.data vs loc.descr.words.Global mem.chk.:sort orig.probes lex.by 1st 3 words&chk.both outs.of ev.compare-exchange via supplied tuples.In final sorted seq.,preceding current val.at new(region,addr.)is 0,o/w preceding row's current val.;read returns it&leaves unch.;write sets new current val.to written val.(adj.-row tests;chron.row nums.uniq.in sorted keys).
Sorting network doubles span s from 2 thru U;per span s,strides s/2,s/4,...,1 compare row r w/r XOR stride,keep.smaller tuple at smaller row if bit of val.s in r is 0,rev.o/w (L(L+1)/2 layers).Proof:thr.keys at any cut(commutes w/compare-exchange).At span start 2 halves are sorted in opp.dirs.(induc.),so bin.concatenation has 1s in cyclic intvl.Comparing antipodal poss.,half of minima is all-0 if<=1/2 bits are 1,o/w half of maxima is all-1;other half keeps cyclic intvl.of 1s (projecting shorter 1s/0s intvl.to half-size cycle).Induction on rem.strides sorts both halves&hence span in prescr.dir.,sorting ev.thr.&orig.keys.
### P
Proc.i chks.rows i+Rj(0<=j<u).Use distct.nonz.XOR masks=L 1-bit masks&L suffixes of 1s (2L-1 tot.,intersecting only at 1),covering ev.compar.&XOR betw.any 2 consec.rows.Per loc.row in ord.:2 loc.cps.of whole vec.,then send&receive vec.per mask in incr.ord.Check eq.of both loc.cps.&all sends;use receives as needed nbr.vecs.(unused receives ignored).Local trace=exct.4LuVw bits;last out.reads yield u/16 bits in ord.for out.addrs.i+Rj(0<=j<u/16).
For proof below,pair 2 loc.cps.bitwise;for mask s pair send from row i+Rj w/receive at proc.i XOR(s mod R),loc.row j XOR floor(s/R).Every trace bit is paired exct.once betw.distct.loc.slot types acr.procs.by fix.XOR ind.of proc.num.(incl.chron.carries since all masks have slots);slot&mate indexed in log^{O(1)}n bit ops.Pairing is used only in proof;fn.on indiv.arg.does loc.chks.on given fields.
### J
In this proc.'s u/16 out.bits parse job seq.:ea.starts w/bit 1,w-bit len&that many bits;start bit 0 forces entire rem.sfx.0 (empty list&exct.field end valid);reject trunc.or len>k.Right-zero-pad ea.job to len k&require Q_k=1 on ea.;return 1 iff all chks.pass.This is H_M.Fixed poly.runtime w/tbl.replies(even w/full rescan/word):e.g.R_time(M)=(M+2)^100 in §T4 below via direct loops on poss.,rows,layers,masks&word bits w/rejecting timeout(<=O((M+2)^2)/dim.,O(log^2(M+2))words/row,linear scans,<=n calls ea.wrt.<=O(M)addr.bits at active lens;school arith.&loops fit clock eventu.).
For fix.compatible headers&descr.fragments,sum.over pairs uses 1 bit var./pair.Pre-job chks.:successful global assign.=exct.accept.public machine path w/uniq.trace(pairs&eq.force all row cps.incl.unused receives;sort determ.on probe keys;sorted recursion forces ea.read to see last prior write or 0;time induc.forces genuine comput.given choice bits;forced pad.prevents halt multips.).Conversely ev.clock-meeting accept.path fills all row data,current vals.,messages&unused fields uniq.Malformed job list gives wt 0;well-formed gives F_2 wt=prod.of query bits(empty prod.1).
## 3.
Assume walks graphs exist(hypothesis for(1));fix b_0,C_2&all fin.maps from compression.Choose aux.params.(used only to build spec.descr.for contrad.):
sigma=1/200;beta=sigma/32;D_0=max(1,b_0,ceil(log_2 C_2));alpha=beta/(1024 D_0);nu=alpha/4.
At ev.large enough M set
t=ceil(alpha log_2 n);B_0=2^{floor(beta log_2 n)};R=B_0 2^{b_0 t};A=2^{floor((1-beta/2)log_2 n)};u=2^{floor((1-alpha/4)log_2 n)}
(B_0=bundle size;int.sizes from power compars.,or supplied in descr.).Then R=O(n^{beta+beta/1024}),C_2^t=O(n^{beta/1024}),A=o(u),u log^{O(1)}n=o(n),so §2 layout fits n bits/proc.incl.word facs.
Suppose circ.of size s<=n^(1+nu)computes H_M exct.Its topological descr.(both pins/gate,truth tbls.,out.ptr.)takes O(n+s)words;descr.capacity RA=Omega(n^{1+beta/2})suffices for circ.,fix.prog.below&params.(nu<beta/2).Put fix.instrs.at start,data at known locations,zero filler(code reads own csts.&data via descr.loads;descr.holds no query results).
For such Dc,fix R input fragments,headers&zero pad.(§2),leaving exct.paired vars.;for x_i at proc.i,
Z(Dc)=sum_{paired bits}prod_{i=0}^{R-1}H_M(x_i)in F_2.(2)
Substitute circ.at ea.proc.:gate=truth relation on 3 bit args.;per-use edge via eq.trees(walks §1)&unary accept pin;ea.input coord.gets site even if unused(used=eq.betw.supplied bit&signal;unused->all-1s unary arr.keep.exct.wt in(2);unused gate outs.same;direct circ.input gets accept pin;cst.out.uses 1 extra gate);fix.inputs incl.pad.use sep.lit.pins;paired args.joined betw.distct.sites->3-valent network on O(n+s)site types/proc.Acyclic eval.gives 1 consistent intern.assign.bef.out.test->closed val.=exct.(2)(no circ.-size additivity claimed).
Bundle low log_2 B_0 bits of proc.ind.at ev.site type,leaving b_0 t bin.lane coords.Intern.edge has shf.0;paired edge has §2 fix.XOR whose low part is in-bundle perm.absorbed at 1 endpt.&high part is lane displ.Init.facs. are rep. truth relations or pins(w/poss.perms.).Orient ea. undirected edge in 1 dir.&add opp.zero-wd. arc(no base loops:paired edges join distct. slot types,intern.edges distct. site occs.;subdivide by eq.if needed).Pad ev. vert.to d_0 both dirs.via disj. all-0-wd. all-1-fac. base cp. joined by deficit opp.zero pairs->pres. val.&gives P_0=O((n+s)R/B_0),W_0=B_0.
One prog.builds this network from descr.w/o visiting Rn bits:1 rec./gate,build use lists via linked recs.or pref. counts(<=2s+1 consumers besides terminations);gen.paired edges once/coord.via §2 slot formulas then instantiate R/B_0 high lanes;rep. facs.&fix.0-bundles get cst.-size tags&wd./XOR fields;headers&descr.pins use O(R(A+1)w)tot. varying lit. bits via indexed reads(incl.own prog.words;doesn't alter pairing/topology);inds.fit O(log n)bits.
## 4.
Fixed public prog.starts w/1 bin.choice:1 br. accepts w/o wrt.;other builds above network,computes t-blk. history(compression §§3-8),guesses ea. final shd. bit once&writes 1 private job/terminal(reject invalid outer choices).This gives 1 successful public path pre-job-test per admitted history&final labeling(global layout decisions determ.fns.of outer tuples;no intern.sel.guesses exc. prescr.shd./loc. vars.).
Job gives §1 prog.testing 1 loc. assign.,flattened term.descr.w/req.lit.&final-arg.bits&exct. count h of ind.hidden bits(summed lens,1 range/var.,w/o wrt. assign.).Fixed blk. fin.tbls. built into prog.(state count fix. bef.M grows->O(log(k+2))bits in l-bit encoding up to fix. fac.).Canonical ord. of fields&masks at both wire ends;loc. tests are exct. compression §8 (2 locally summed old dmn. args.=distct. vars.;shd. sup. betw.2 loc. roles at 1 host=1 var.;rep. uses read same var.).1 work tape suffices(scans over data,assign.,workspace+bin.counters;fix. tracks stored as consec.fix.-size strs.scanning for heads->poly.time,cst.space fac.).Hence Q_k gives exct. loc. contraction given size chks. below.
With H=O(log n)(compression §8),pre-pad.job len,hidden assign.len&charged operand wds. tog. are O(C_2^(2t)(B_0+1)log^{O(1)}n)=O(n^{beta+2beta/1024}log^{O(1)}n)=o(n^(2beta));quad. §8 space is o(n^(4beta))<k (4beta<sigma).Private prog.runtime/assign.is poly(n)<2^k eventu.;all state counts&len fields fit,unif.over admitted histories for fix. blk.
Public comput.writes only unpadded job(start bit&word len;pre-scan recs.for lens then emit).Total work incl.all written bits&choices is at most
O((C_2^t P_0+RA+2^(-t)P_0(B_0+1))log^{O(1)}n).(3)
1st term covers topology,history,rec.&job-header work(compression §8);2nd pays varying literals(1 terminal/old fac.,A>=1);3rd pays final lbls. incl.both end cps.((19)there).Intern.repetitions,sel.scans&bundled gate chks. run inside private test reconstructed from recs.
Dividing(3)by R gives exponents bef. logs<=1+nu-beta+beta/1024;1-beta/2;1+nu-alpha,all<1-alpha/4,so(3)=o(Ru).Greedily pack whole jobs into(u/16)-bit out. blks.(1/proc.):ea. job o(u),so closed blks. bef. last are>=1/2 full->o(R)+1<=R blks. eventu.Write bit j of blk. i to addr.i+Rj(§2;unwritten bits 0;no public k-bit charge/job).
RAM precision:fix. loops,bit ops,fin.tbls.,bin.int.ops&indexed r/w;fix. code/tbls. compile to fin.instrs.bef. choosing later len;extra regs.at fix. work addrs.Multiword mult.,compars.,intvl.intersections,shfs.,div./rem.&int.sqrt use bin.algs.in log^{O(1)}n instrs.on O(log n)-bit rec.nums.(csts.may depend on blk.;data may span words;addrs.index recs.,not multiword vals.).Work cells<=(3)*poly(log n)+I/O regions;consec.arrs.&compression §8 low-dim.inds.fit w-bit addrs.(Ru<=n^2 even w/logs).Fixed prog.reads n,M,circ.as data(not instr.stream),implementing proc.on §2 ops;even w/fetches,o(Ru)microsteps fit sim.intvl.Ru-RA-Ru/16 on admitted brs.(error/timeout->no accept.path).
## 5.
Install prog./circ./params.single Dc(§3),mtch.word layout prog.reads lit.pins(only cp.descr.literals data;no recursive H_M/transfer circ.).
Eval.(2)§2 trace:silent br.exct.1(uniq.trace,empty out.lists);other sums histories/final lbls.,ea.prod.proc.tests=prod.private-query loc.contractions=exct.§3 contraction rep.compression(18)=(2)by circ.correctness all n-bit args.Z(Dc)=1+Z(Dc)F_2 impossible,proves(1).Only suff.small circ.at contradicted len used;thr.aft.fix.fin.blk.ind.proposed circ.
## M
Here len means data-sfx. len in proof.
### T1.
Let N>=4 be input len;set L=ceil(log_2 N),m=40L,q=2^m,F=F_q,D=N^2,delta=N^(-4),rho=delta/128.Fix determ.poly-time gen.of ord. list of J>=1 poly.tbls.P_i:F^b->F (1<=i<=J),b>=1,a=(b+1)m,w/a,J<=N^{1/10} eventu.Ea.P_i has tot. deg.<=b;descrs.give val. rules(not expanded tbls.):at spec.addr.,its rule is a Boolean circ.of<=N ord.bin.gates&<=2 queries to earl. tbls.(ea. takes field-vec.addr.&spec.earl. ind.,returns m bits;2nd addr.may depend on 1st reply),w/cst.ports.Let H_N be determ.poly-time alg.on n=floor(N/2)bits making poly.many adaptive tbl. calls&returning 1 bit;time bd.counts gen.&wrt. queries,treating replies as supplied.Fix int.poly.upper bd.R(N)>=N on H_N's steps.All gens.&clocks are unif.
There is single tot.NP language B s.t.for all large enough N,
s=C_{B_2}(B_N)<=floor(N^{3/2})=>C_{B_2}(H_N)<=s+1.(T1)
Advice enters only in proving restr.of hypothetical small circ.works;B takes no advice,its param.bits are input bits,w/behavior def. on all settings.
Use 1st poly-basis coord.λ:F->F_2.Always pick lex.1st monic irred.of req.deg.over F_2 via trial division by all monic polys.of deg.<=half req.deg.(poly.time since deg.=O(log N)).Existence at deg.d:roots of T^{2^d}-T in splitting field are distct.(by deriv.)&form field(Frobenius).Ea. squaring orbit has size dividing d;its orbit poly.has coeffs.fix. by squaring hence bin.;any bin.poly.vanishing at a root vanishes on its orbit,so orbit poly.is irred.For d>=2,sum_{i=1}^{floor(d/2)}2^i<2^d bds.elements in smaller orbits;d=1 immediate.Uses only poly.division&nonzero deg.-k poly.having<=k roots.
### T2.
Suppose Boolean fn.f on bits is comp. by some D-bit prog.under fix. determ.poly-time eval.E(p,x)(below:reads padded bin.circ.).We build existential predicate U(y)w/D-bit pos.certs.&poly.chk. time s.t.
|E_y(-1)^{U(y)+f(y)}|>=delta.(T2)
Its descr.uses short param.choice&poly.list of genuine f-vals. at addrs.computable from those params.alone;only short choice is pinned in(T1),while list is audited.
Use D+1 blks. of w=32L+2m+1 addrs.&lbls.In blk. j,test T_j requires p predict 1st 32L lbls. at indicated addrs.;rem.lbls. specify gamma,beta in F&e in F_2.Test H_j requires p_j+λ(beta sum_{r=j+1}^D p_r gamma^(r-j-1))=e (j<=D),H_(D+1)=false.Put
B_i^*=[exists p in {0,1}^D:H_1,...,H_i,T_(i+1),...,T_(D+1)pass];W_j=B_(j-1)^*-B_j^*.
On genuine lbls.B_0^*=1,B_(D+1)^*=0,so sum_j W_j=1.
Fix all addrs.&lbls. outside blk. j;refresh blk. j lbls. to ind.fair bits.Let V={p passing H_1,...,H_(j-1),T_(j+1),...,T_(D+1)}.If |V|<=N^12,Pr[B_(j-1)^*=1]<=N^12*2^(-32L)by union bd.(even w/rep. addrs.);at j=D+1 triangular eqs.give |V|<=1.If |V|>N^12,ea. p in V passes H_j w/prob.1/2.Distinct members differ in coords.j.D by back subst.:if only in p_j,joint passage impossible;if tails differ,diff.poly.vanishes at gamma w/prob.<=D/q,off which mult.by unif.beta yields fair coord.bit&e is ind.,so joint passage prob.<=1/4+D/(4q).Passing count has var.<=|V|/4+|V|^2 D/(4q),so Pr[none passes]<=1/|V|+D/q.As W_j<=[B_(j-1)^*=1,B_j^*=0],cond.refreshed
E W_j<=2N^(-12).(T3)
Joint addr.distr.:take Q=2^{ceil(L/10)}>=a&aQ ind.fair bits indexed by row&col in F_Q (1st a distct. row inds.).Assign ea. addr.occ.a distct. deg.<=30 poly.over F_Q in coeff.-tuple ord.(Q^31>=(D+1)w eventu.).Addr.reads bits in cols given by poly.acr. succ.rows:ea. is unif.,any two share<=30 cells.
Avg.over arr.:by(T3)some blk. loses>=Delta=1/(D+1)-2N^(-12)in E W_j on refresh.Replacing lbls. in ord. gives pos.w/loss>=Delta/w (earl. refreshed bits stay ind.fair).Let y be its addr.,B_i^*(c)predicate forcing its lbl. to c.Loss=(1/2)E[(-1)^{f(y)}(B_(j-1)^*(0)-B_(j-1)^*(1)-B_j^*(0)+B_j^*(1))].Last diff.=0 at training pos.,1st=0 at hash pos.Writing bit=(1-(-1)^bit)/2,one rem.B_i^*(c)has |sign corr.|>=2Delta/w>=delta eventu.Fix exterior cells&earl. repl.bits by avg.in successful dir.;disting. addr.cells still range freely over y.
Params.(blk.,pos.,forced bit,earl. repl.bits,exterior arr. cells)take O(aQ+log N)bits.Ea. other genuine-lbl. addr.ranges over<=2^30 words as y varies;list their genuine f-vals. in bin.ord. of cmn. cells per occ.(duplicates allowed),ind.of y,tot. size<=2^30(D+1)w<=N^3 eventu.Given list,U=B_i^*(c)guesses 1 prog.&chks. determ.,proving(T2)w/promised format(no selection of prog.computing f needed).
### T3.
Apply §T2 to f(y,u)=λ(uP(y))on F^b*F for one of §T1 polys.P (deg.<=b),assuming short prog.exists;assume prelim.lbls. genuine.Set g(y,u)=(-1)^{U(y,u)},c(y,v)=|q^(-1)sum_{u in F}g(y,u)(-1)^{λ(uv)}|.For ea. y,sum_v c(y,v)^2=1:for u!=u',sum_v(-1)^{λ((u-u')v)}=0 by mult.bijection&nonzero lin.λ;expanding squares proves ident.By(T2),
E_y c(y,P(y))>=delta.(T4)
Let mu=E_{y,u}U(y,u);include floor(mu/rho)in params.,giving muhat in [mu-rho,mu] in rho-steps(O(log N)bits).Existential test only certifies enough pos.answers;verifier never computes this param.
For x in F^b,a trial specifies ind.unif.A in F^*,Z,V_1 in F^b,plus pinned P(Z).Set V_2=(Z-x-AV_1)/A^2,Y(t)=x+tV_1+t^2 V_2.For fix. x,(V_1,V_2)is ind.unif.cond.on any A,hence ind.of A.For distct. nonz.t,t',det[(t,t^2),(t',t'^2)]=tt'(t'-t)!=0 (valid in char.2),so Y(t),Y(t')are ind.unif.
To certify v:give univariate deg.<=2b poly.G&q^2-bit arr. tilde U(t,u)w/valid U(Y(t),u)witness per 1-entry,requiring
G(0)=v;G(A)=P(Z);q^(-2)sum_{t,u}tilde U(t,u)>=muhat-rho;q^(-1)sum_t|q^(-1)sum_u(-1)^{tilde U(t,u)+λ(uG(t))}|>=delta/2.(T5)
Here P(Z)is input param.;all tests use int.compars.aft. clearing denoms.
Completeness&soundness:exc. w/prob.<=
4/(q rho^2)+64/(q delta^2)+(32delta^(-2)*2b)/(q-1),(T6)
exists passing cert.for P(x)&none for any other val.Let d(y)=q^(-1)sum_u U(y,u).Avg.of d(Y(t))over t has bias<=1/q from mu&var.<=1/q (t=0 fix.,others pairwise ind.);same for c(Y(t),P(Y(t)))vs(T4).For large enough N,1/q<=min(rho/2,delta/8).By 2nd-moment deviation bd.,off 1st 2 probs.in(T6),true curve dens.in [mu-rho,mu+rho]&true avg.score of P(Y(T))>=3delta/4,so deg.<=2b poly.P(Y(T))&exct. bits pass.
Conversely,passing arr. only omits positives,omitting<=3rho of ents.(by dens.cond.),shifting any G's score<=6rho(tri.ineq.),so true score q^(-1)sum_t c(Y(t),G(t))>=delta/4.All deg.<=2b polys.meeting this form list of size l<=32delta^(-2):under<h,k>=q^(-1)sum_{t,v}h(t,v)k(t,v),c(Y(t),v)&ea. indic. [G(t)=v] have norm 1,distct. indicators have inner prod.<=2b/q (root bd.),so Cauchy on indic. sum gives(l delta/4)^2<=l+l(l-1)2b/q;2b/q<=delta^2/32 eventu.proves bd.List depends only on x,V_1,V_2&fix. predicate(ind.of A);P(Y(T))is ind.of A cond.on same data;ea. other list poly.matches it at unif.nonz.A w/prob.<=2b/(q-1),giving 3rd term of(T6)by union bd.(uses true list even if adversary picks guessed arrs. aft. seeing params.).
Simultaneous trials:(T6)<=1/64 eventu.Take T=a+ceil(log_2(J+1))+2 ind.trials/stage&require strict majority certifying same val.Per stage&request,Pr[>=T/2 bad]<=2^T(1/64)^(T/2)=2^(-2T).Across<=J 2^a requests,J 2^a 2^(-2T)<1 yields fix. choices for whole len giving completeness&soundness for all cov. requests at once(incl.adaptive).Anchors(mT bits/stage)sit in restr.&need no ind.chk. on arb. param.settings.
### T4.
One format for all N.Fixed-range ints.in big-endian bin.w/min.bits for stated max(>=1 bit).Field coords.0-based;tuples,rows,coeff.lists in natural lex./incr.ord.All designated pad.&unused rec.slots must be 0.Check syntax of all J param.recs.in both modes(even past audited pref.).In circ.eval.E,use h=ceil(log_2(D+a+3))bits/ind.:read gate count&out. ind.,then that many topological gate recs.(2 earl. inds.,4-bit truth tbl. in ord.00,01,10,11);num.2 csts.,inputs,then gates from 0;require trailing 0s in D bits;invalid descrs.eval.to 0.Circ.of o(D/log N)gates fits for all large enough N.
N-bit input:mode bit,n-bit payload,J fix. param.recs.,zero pad.Ea. rec.:§T2 blk.,pos.,forced bit;w bits of earl. repls.(unused tail 0);aQ arr. bits(disting. cells 0);dens.int.in [0,128N^4];T tuples(A,Z,V_1,P(Z))in field repr.w/A!=0.Verifier substitutes tested arg.into disting. cells;i of B_i^* is j-1 (training)or j (hash).Total rec.len is O(J(aQ+log N+Ta))=O(N^{3/10}+N^{1/10}log N)=o(N).
Mode 0 payload:tbl. ind.i,b-tuple,1 of m coord.bits,zero pad.Mode 1:arg.to H_N.Reject invalid formats.Return 0 on all inputs if N<4,gen.fails,§T1 syntactic list/rule size bds.fail,Q<a,Q^31<(D+1)w,2^30(D+1)w>N^3,or any stated field fails to fit(fin.many lens).
Verifier audits stages 1..i (mode 0)or 1..J (mode 1)in incr.ord.:generates §T2 prelim.list;to find lbl. at(y,u),runs stage rule at y answering ea. earl. query w/guessed field val.&§T3 strict-majority cert.using prev.stored list for that earl. stage,storing λ(uP(y))indexed by occ.&cmn.-cell assign.(even for rep. words).Earlier certs.use explicit D-bit prog.witnesses for(T5)&stored list,no further audits.After this 1 pass,mode 0 asks certified val. at spec.addr.&accepts iff spec.coord.=1;mode 1 runs H_N w/certified query replies&accepts iff out.=1.Witness=reply&cert.stream in determ.ord.;ea. cert.has T-bit mask of tested trials,then in trial ord.2b+1 field coeffs.&q^2 slots of 1+D bits/tested trial.Require 0 prog.slot for 0-entry;reject trunc.,failed tests,excess bits,malformed query,or timeout aft.R(N)final steps(even w/false replies).
Fixed witness bd.W(N)=(1+R(N))(N+2)^300:<=2JN^3+R(N)+1 certified vals.,ea. <=m+T+T((2b+1)m+q^2(D+1))bits.Since q<=N^80 (N>=4),m,b,J,a<=N at active lens,T<=4N,this fits W (reject longer witnesses).All tests are determ.poly-time in N (largest loops over poly.many trial poss.,supplied progs.,sample occs.;never enumerates all D-bit progs.).This defines membership on ev. param.setting via accept.witness existence;arb. settings carry no promised semantic link to tbls.
Why intended restrs.work:set S=floor(N^{3/2})+1.Call stage j cov. if 1 circ.of<=S gates on mode-0 payload computes ev. correct coord.of ev. stage<j on canonical queries(nonempty init.seg.).For cov. j,f_j(y,u)=λ(uP_j(y))has D-bit prog.:rule(<=N gates),2 batches of m cps. of pref. circ.wired to 2 queries w/csts.,O(m^2)gates for bilin.field-prod.coord.,tot.O(N+mS+m^2)=o(D/log N)gates(stage 1 needs no earl. replies;existence suffices;ea. f_j is fix. math.fn.ind.of params.).
Pick good §§T2-3 params.for all cov. stages(genuine anchors&dens.;other recs.any syntactically valid).On any audited cov. pref.,stored lists are forced correct&truthful audit exists:1st rule makes no earl. calls;once earl. lists are correct,simultaneous cert.forces exct. val. on ev. call(incl.adaptive)&supplies certs.(induc. holds incl.rep. addrs.&shd. uses).Hence final mode-0 query accepts exct. desired bit for all cov. stage.
Take exct. circ.of size s<=floor(N^{3/2})for B_N&pin these params.,pad.,mode 0:this single restr.computes all coords.of cov. seg.If 1st uncovered stage existed,this restr.would certify it cov.,contrad.;so all stages are cov.Same params.w/mode 1 force ev.H_N query correct:H_N=1 gives truthful accept.transcript,H_N=0 has none.Pinning mode,params.,pad.gives(T1).
For either restr.,substitute csts.&scan acyclic circ.in ord.:surv.node repr.as cst.,lit. of prev.signal,or ret.gate;eval.cst.cases&projs.on actual distct. live signals(rep. pins consistent);absorb lit. signs into 4-entry truth tbls.,retaining<=1 gate/old gate.Term.cst.uses free cst.or 1 cst.gate,direct lit. <=1 negated proj.,general ret.out. <=1 extra negation->tot. <=s+1 w/shd. descendants preserved.Same convention for cov.-stage test progs.
### T5.
Let k=k(N)be poly-time computable int.->inf w/k=N^{o(1)},e.g.2^{floor(sqrt(floor(log_2 N)))}.Any fix. poly-space Boolean query language on k-bit inputs can replace §T1 tbl. oracle(reply time excluded,wrt. query charged).Also valid for k=floor(N^{1/200})when query machine is fix. w/O(k^2)space as below.
Encode 1 config.in l=poly(k)bits(l=O(k^2)for O(k^2)space)on poly.bdd.work regions of fix. determ.multitape decider,incl.control data&one-hot head poss.,w/endmarked read-only input stored separ.(explicit sufficient tape bd.hardwired in gen.).Legality,eq.,start,accept.&bdd.trans.have unif.O(l^2)-gate circs.:chk. ranges&uniq. head poss.by pairwise tests,select scanned symbol via disjunction over poss.,apply fix. trans.tbl.,chk. changed symbols&shifted pointers at ev. cell;illegal trans.(incl.out-of-range motion)fail.
Use pointwise Boolean tbls. on l'=k+3l=O(l)Boolean coords.(input,2 candidate configs.,scratch interm.config.).Start w/eq.or 1 trans.on legal configs.Square reachability by conjoining 2 projected cps. sharing interm.config.;eliminate ea. bit of interm.config.by OR of 2 restrs.to 0&1 (ea. new pointwise tbl. ind.of that bit;scratch reusable).After l squarings all reachable endpts.are cov.(simple path<2^l steps).Check start&accept.endpt.,eliminate their coords.same way.Uses O(l^2)pointwise Boolean gates over projs.&restrs.,where projs.permute live coords.&substitute csts.w/o repeating a live coord.in 1 arg.(so 2 uses of shd. interm.config.lie in different args.).Coord.tbls.&csts.start list.
Make multilin.polys.on b=2l' field coords.,returning completed Boolean tbl. on 1st l',ind.of spare l'.For 1 bin.gate use disj. cps.X,Y of l' coords.for its 2 args.&apply uniq. bivariate multilin.interpolation of its truth tbl.(2 earl. calls&bdd.field ops;multilin.on sep.arrs.).For i=1..l' replace current poly.T by(1-X_i)T|_{X_i=Y_i=0}+X_i T|_{X_i=Y_i=1}:uses 2 calls,stays multilin.,becomes ind.of Y_i,agrees w/ident. on Boolean inputs.After l' steps tbl. is ready for further gates.Last tbl. at Boolean input w/spare coords.0 answers query.List has J=O(l^3)stages,deg.<=b,ea. rule<=2 earl. calls&O(bm+m^2)ord.gates via poly-basis field arith.;coeffs.&wirings poly-time gen.Subpower k meets all size conds.For k=floor(N^{1/200}),l=O(k^2)gives J=O(N^{3/100}),a=O(N^{1/100}log N),still sufficient.Degenerate lens use §T4 rejecting convention.
Language may depend on fix. decider,gen.&final alg.;proof makes no claim that long poly-space computs.are in NP.Conclusion is(T1),lower-bound transfer at orig.len when query len&prog.fit params.
