# Eventual coeff. 0.35183181624
## The theorem
For fixed NP language L below,at every large enough int.bit len N,
C_{B_2}(L_N)> c N sqrt(log_2 N);
c=4397897703/12500000000=0.35183181624.(T)
Use rules.md full nonuniform single-output B_2,counting ret. gates.Witnesses are not inputs.
Adapted from yukonautominer 80560dcc/ce0a77b6/d03881a1/f94c8927/9947fea5,carni-ships 002eee26/ce75a496 (lineage there);exact credits/threshold caching per yukonautominer a9410c62,per-length pruning/offset 43 per 73a5bd9f,grade-19/20 pool rule/faster log enclosure per 44e47e2a,stacked on ce75a496;window prefix<=12 at result len 18,zc regenerated.
## The total language
Let N be actual input len.Reject for N<4.Put
r=floor(sqrt N);M=N-r;
W(N)=(N+2)^500;T(N)=(N+2)^10000.
Use r prog. bits then M data bits;reject witnesses longer than W(N).Use read-only endmarked data and witness tapes (alphabet in order: left end,0,1,right end),and T(N)+1 work cells (alphabet blank,0,1).Start in state zero with heads on both left ends and work cell one,with work tape blank.
The prog. begins with 1^v0 for v>=1 nonhalting states.In lex. order of tuples of state 0,...,v-1 and three scanned symbols,read 48v ents.Each gives two-bit work symbol,three two-bit moves in tape order (left,stay,right),and ceil( log_2(v+2))-bit next state.Inds.are zero-based and ints.big-endian.States v,v+1 halt accept. and rejecting resp.Require zeroes in rest of prog. field.Reject invalid inds.,truncation,and any attempted move past boundary.Execute trans. by writing work symbol,moving heads and taking new state.Accept exact on accept. halt within T(N) trans..Let L_N(x)=1 iff this verifier V accepts some witness for x.
Simulation is poly.even scanning all allowed regions and trans. table at each step with binary clock.Each fixed prog. fits eventu. just by fixing first r ord. input bits.
## Two restr.
Use k,t,b of walks.md §§1,5.Program one ignores witnesses and computes §1 test with M_data=M in O((M+2)^4) trans.,eventu. fitting prefix and clock.
Program two verifies B_M of transfer.md §4 on data (len param M).Use diag. §§1–2 below with n=floor( M/2),k=floor( M^{1/200}).Reject for M<4 or k<2 and on format or size errors.Check witness bound
W_B(M)=(1+(M+2)^100)(M+2)^300<= W(N).
Diag. §1 implements Q_k by bdd. trans.,squarings and endpt and parity eliminations,meeting transfer §1 by its §5.Use §4 verifier there on all recs..Fix one;L is indep.of it.
### Fitting fixed clock
Let P=M+2.Check lens before using them (scan <=(W_B(M)+1) witness bits plus endmarkers).Use O(log P)-bit counters.At active lens both field searches in transfer.md need <=P^80 candidates and as many trial divisors per candidate,with bit-poly.arithmetic in log P.The indexed gate loops of diag. §1 below,incl.table conversion,fit O(P^20) ops by enumeration of coords.,states,bit tests and gate pairs.The final algorithm has its own P^100 clock with supplied replies.
As counted in transfer.md §4 there are O(P^102) field-value certifications incl.preliminary lists,each with <=4P trials of <=P^160 bit slots.Per slot enumerate <=P^3 sample occs. at active lens,compute addrs.(each design uses <=P coords.among O(P^2) seed cells),match preliminary labels by list scans and test at most one supplied M^2-bit prog. on occs..Even with full P^3 list scans,O(P^4) pointer compars. by gate scans per prog. evaluation and ord. coeff.loops for poly.and hash evaluations,O(P^30) ops per slot suffice.Sum contributions without listing competing polynomials.Thus O(P^1000) indexed ops and words suffice incl.generation,all scans,trailing bits and rejection paths.Check malformed sizes before looping.
Compile by fixed-width binary tracks with pos.marks and addressed work list.Scanning to bring bits to scratch space takes at most quadratic time per op in O(P^1000 log P) symbols.Hence O(P^3100) trans. incl.input scans fit T(N) eventu..Honest accept. streams work;malformed or overlong streams cannot give spurious acceptances.This implements exact B_M.
## The all-len implication
If (T) fails infinitely often,take those lens with s=C_{B_2}(L_N)<= cN sqrt(log_2 N).Pin prog. one and spare bits (at most one extra gate,transfer.md §4).This single topology for all controls gives graphs of walks.md.Apply compression.md on large enough such graph after fixing compar. and packing consts.Then diag.(1) below gives C_{B_2}(H_M)>n^(1+nu) eventu. for fixed nu>0.
But pinning prog. two gives C_{B_2}(B_M)<= s+1<=floor( M^{3/2}) eventu.,hence by transfer.md (1),C_{B_2}(H_M)<= s+2=o(n^(1+nu)) since n~ N/2.This contrad. proves (T),so C_{B_2}(L_N)/N->inf.
Decimals are exact.See certify for fin. ineqs.;its two input phases (entropy:rate ineqs.;geometry:§7 margins,Z sums of lens 18,19) must both pass.The geometry phase also recomputes drift,b_i and the Kraft sum over unstored lens and asserts the bounds the entropy phase uses (drift>=20.1460413,b_i<=ir,Kraft<=le constants in certify).
## Powers and fin. rat.branches
Assume no compar. family.Use walks.md §§5–6 in orig.units.For dyadic s>=2 sample s/2 indep.adj. blocks of D.Let Q_s symmetrize D^{s/2};project Q_s by start with unif.frames and forgetting term.frames to obtain D_s.For eligible x^0 of §5,at fixed s as order grows we claim
L E_{D_s}(x^0)>=4sgamma G-o(1);G=tkappa g.(A1)
### A sampling bound
Per block draw n,m~pi indep.Sum adj. pair rule (with deletion) and foll. alternative,normalizing after len avg..Sample overlap class of §6;at pos.new radius j use T_j with weight xi_nm+a_n a_m(z+hsigma+F)/rho^2;at zero use weight zero.This gives D after multiplying by t.
Rel.to unif.labeled paths of these lens,resp. dens. before normalization are at most eight (color weights <=3(a+.07) or one,four poss. sign pairs) and,given class,2(chi+3b_*) by a_n<=1,z+hsigma+F<3h and orient..From every frame unif.choices project to mixtures of orig.color words indep.of init.vertex and first frame (§6).Each block uses <=2(n+m+2) orig.steps since j<= n+m.Thus for any event Ac of input lens §5 fixed-word estimate bounds contribution on copies by
C_sE_0[B_s^2{1}_Ac] E_1(x^0);C_s=[t(8+2(chi+3b_*))]^{s/2}.
Here B_s=2 sum_{l=1}^s(n_l+1) has fin. second moment by geometric decay under indep.sampling (subscript zero).Event prob.is <=C_s Pr_0(Ac).
### Doubling
In partic.E_{Q_s}(y)=o(1) for every y within o(1)
in root mean square of copied x^0,by preceding bound
on copies and double stochasticity.We prove (A1) at level
of Q_s on every such y.For s=2 this is walks.md (26)
after reverting to orig.units.To double take
A=D^{s/2},B=(D^top)^{s/2}.At each row,indep.draws
from A,B on y have mean sq.dist.at least twice
the var.of their equal mixture.Test var.
ineq.of first law at draw of second and then test
the mixture at first barycen..Write m for midpt.
list betw. y and row barycenters of Q_s on y.
By walks.md (19) and var.ineq.,
E_{Q_2s}(y)=E_{A^top B}(y)>=2E_i v((Q_s)_i y)
>=2E_{Q_s}(m);\|m-y\|_2^2<= E_{Q_s}(y)/4 .
The induction hypothesis applies to m,proving bound for
the next power.On copies lifted energy is exact projected
one,giving (A1).
### Finite branches
For fixed s choose int.cutoff C so that
theta_s=Pr(B_s<= C)>1-1/s;
C_sE_0[B_s^2{1}_{{B_s>C}}]<=1 .
Use normalized prob.at left.Both bounds follow by sampling as above.Condition on B_s<= C;t^{s/2} cancels and all len,class and label weights are rat..Grouping by descr.Z_s below gives fin. rat.branches indep.of graph.Symmetrize and project to D'_s.The tail bound gives
E_{D_s}(x^0)<=theta_s E_{D'_s}(x^0)+E_1(x^0)<= E_{D'_s}(x^0)+E_1(x^0).
Each branch (Z_s and fair dir.) projects perm. or inv.,doubly stoch. with row support at most fixed frame count F,transposing by reversing dir.(unif.fibers).Binary entropy satis.theta_sH(Z_s| B_s<= C)<=H(Z_s) by concavity.
Apply walks.md (21) to (D'_s+K_1)/2,treating sym.K_1
as one branch of row support at most three.The branch cost is at most
1+1/2 log_2 3+1/2(1+log_2 F+H(Z_s)/theta_s).
The normalized lists have E_1=O(1/L),hence are eligible.
Combining (A1) with (21) and taking graph order to infinity at this
fixed s gives
sgamma G<=3+log_2(3F)+H(Z_s)/theta_s.(A2)
## Encoding prod.
### Weights on messages
For countable probs.a_i and weights b_i>=0 summing to at most one,
H(a)=sum_{a_i>0}a_i log_2(1/a_i)<=sum_{a_i>0}a_i log_2(1/b_i).
For fin. right side sum a_i ln(b_i/a_i)<= b_i-a_i on incr. fin. parts of support;both costs converge monotonically.Fns.cannot increase entropy as each message maps to outcome of at least its mass.Prefix codes of lens d give weights 2^(-d) by disjoint cylinders.
### Two ways to start run
Without truncation,take excursions with adj. signs,joining at matching colors.Record each run's start color and reduced word (possibly empty).This list determines prod. by walks.md §6.With infinite contin. let R^{(0)},R^{(1)} denote run laws from fresh block or inside mismatch resp.Include start-color masses B_i,1/3 resp.(walks.md §6).Mismatch pres. both exc. marginals by unif.indep.junction colors;given second start color earlier history imposes no further condition on that exc..
Let Y be directed exc. law incl.init.mass 1/3 per color.On reduced words with start colors,sum surv. adj. match weights (incl.t and both exc. probs.) and singles tR_j T_j to get M.Let * concatenate at equal colors,reducing and summing prods. by new words.Right mult.by A scales by 1-B_i at term.color i (obtained by addition).Then
R^{(0)}=2tY/3+M A+M*R^{(0)};R^{(1)}=Y A+Y*R^{(0)}. (B1)
Internal mismatch of mass 2t/3 ends first run.Otherwise,at term.color j next indep.block starts with j with prob.B_j already included in its row.Since B_j<.335,contin. ends almost surely,with fin. mean len by geometric bound and bdd. cond.mean block lens.
### Entropy charge
Per subsequent block,independence gives start probs.(1-B_i)B_i,2t/9 at i in phases zero and one.Put
W_i=(1-B_i)B_i+2t/9;P_i=((1-B_i)R^{(0)}_i+2t R^{(1)}_i/3)/W_i.
The resp. cond.laws are R^{(0)}_i/B_i and 3R^{(1)}_i: external break imposes no further condition given start color.Finite entropies follow by coding len j with j ones then zero,init.sign (fixed at zero len) and j magnitude bits.
For i!=j a break i->j has mean count per block
b_ij=B_i B_j+t/9
up to O(1) in total at the boundary.External breaks use indep.blocks.Internal mismatches have unif.junction colors before the mismatch test.Row sums are W_i.Use trans. weights Q_ij=b_ij/W_i.Send count minus one in log_2 s bits,first color in two bits,then words using P_i at their start color i except for last,which uses above elementary code.Use Q from each terminal color to next start.Weights sum to at most one by successive decoding.

At potential starts charge complete words in the infinite ext.,without conditioning on run count.Expected word cost is at most (s/2)sum W_i H(P_i)+O(1).First start has bdd. cost as mixture dominates its law up to a constant.Last partial word costs O(1) in mean since inclusion from l blocks back requires l further matches of prob. <=.335 each,so sum .335^l times mean block length.

Put h=sum W_i(1+H(P_i))/2.By certify,B_i are in (.332668072,.332668073),(.334379676,.334379677),(.332952250,.332952251) resp.,1.0179<t<1.018,so .448<W_i<.449 and .499<Q_ij<.501.Ignoring O(1) end costs,the saving per s from Q versus one bit is
sum_i W_i(1-H(Q_i))/2 >= sum_i B_i^2(B_j-B_k)^2/(4 W_i ln 2)>4499e-10
by -H_2'' >=4/ln 2.Here j,k are other colors,4ln 2<2.7726,W_i at certify upper endpts and |B_j-B_k|>(1427425,284177,1711603)*1e-9 resp.;certify asserts the sum.

Scan left to right,keeping first and last.Delete an interior empty word if next start differs from last ret. terminal.This pres. perm. by §6 of walks.md and keeps all trans. legal.Let Z_s throughout denote the ret. description,using above code.Each deletion saves word cost plus >=log_2(.499/.501^2)>.991 trans. bits,also for consec. deletions.Given history thru empty ending at i and break type,next color j!=i has law B_j/(1-B_i) externally or 1/2 internally by independence.Previous choices saw at most current start.Hence deletion prob. at color i is >=q_i=1-max_{j!=i}B_j/(1-B_i)>(.4989,.4997,.4987) (certify).Count on infinite contin. for starts in the sampled blocks,losing at most first and last opportunities.For p_i=P_i(empty),certify gives p_0>=952e-10,p_1>=342e-12,p_2>=2414e-10 (bg lower masses),all <.2 by ret. nonempty mass;-log_2 of these bounds >(23.32,31.44,21.98).As x(.991-log_2 x) increases there,additional saving per s up to O(1/s) is at least
sum_i q_iW_i p_i(.991-log_2 p_i)/2 >= .44819(.4989*952e-10*24.311+.4997*342e-12*32.431+.4987*2414e-10*22.971)/2>8797e-10 (W_i>=.44819 by B,t).
To avoid conditioning on the final cut,charge bdd. deletion credits at all colors on the infinite ext.,then remove at most two boundary credits.Thus H(Z_s)<=(h-1.3296e-6)s+O(log s),as 4499e-10+8797e-10=1.3296e-6.(B2)
### Word repr.
Use sentinel-prefixed incr. bits,first sign separ. (empty at sign bit zero).At equal signs match suffix against reversed prefix: unlike bits cancel;first equal bits (least set bit of masked complemented XOR) merge to their complement.Advance surv. suffix signs by deleted prefix len.Otherwise concatenate (walks.md §6).
### Excess via two pending turns
Retained M,Y components (orig.totals <=15,also,for non-special matched pairs of totals 16..19 with arms<=15,which D does not reorient (walks.md §6),the exact D-mass of each adj. word whose actual first sign is its prescribed sign,by the same routine;singles thru 15) aggregated by start/term.colors,len,first sign,first/last two magnitude bits,upper masses (coeff.intvl.below).Pending state u is last <=2 letters of reduced suffix (13:empty,one,two alternating).Appending ret. component word C,reduce pending+C:boundary cascade runs thru at most two pending letters;middle letters never merge: cascade from boundary consumes alternating letters in order and stops at first unlike/equal-bit merge,so cannot expose a middle letter before first two bits decide.Thus first/last two bits determine charge d=|reduce(pending+C)|-|u'| and new pending u' (last <=2 letters).For 0<=q<=19,G_0(i,u,q) bounds mean rem. phase-zero excess:ret. M at term.color j contributes (d-q)_+ plus,with stopping factor A_j=1-B_j (upper endpt),flushed excess (|u'|-(q-d)_+)_+,o/w continues G_0(j,u',(q-d)_+);terminating 2tY/3 charged (d+|u'|-q)_+ without contin.;empty components keep u,flush |u| on stopping (special-pair empty mass discarded in walks.md Omega accounting;non-special empty only at n=m=8,9 (N=16,18):that mass is entered here and also stays in the omitted remainder below).Omitted orig.len 16<=N<=60 (matched/singles phase zero,Y either phase) charged upper masses,pending reset to empty,maximising contin. over colors,at d=L+|u| with L>=adj. len:for non-special matched pairs,arms<=15,16<=N<=19 (their prescribed-sign part is the ret. M words above:its lower mass is removed from the gross N charge and not re-added,as the M upper masses dominate it;the other-sign part's lower mass is removed and re-added at its adj. len),the lower mass at each adj. len L=|reduce(C)|<=15 is t_lo pi_lo(n)pi_lo(m)(a-chi)/(3*2^N)(1-10^(-12)) times the count of arm-word pairs reducing to len L (walks.md §6 merge rule,same routine as ret. M);certify takes it from the ret. run,which uses one constant weight qk per (n,m) and one array per total N:lower=min over pairs of N of (lower coeff/qk),times fsum(cells at L)*(1-e_f-10^(-14)),e_f from walks.md float round. (a lower bound there);the rest of the upper mass (opposite ends,L=0,L>15) stays at L=N;other omitted words use L=N;len>60 tail <10^(-24) by geometric pi,R_j bounds,inside pads.Domination:split sequence at omitted resets.Inside a segment,accounted word A_t (committed+pending) has reduce(A_t)=reduce(segment components) by associativity,so actual |reduce(X+Y_t)|<=|X|+|A_t|<=accounted total;an omitted step raises accounted total by its charged L and actual by <=|reduce(C)| (subadditivity;adj. len<=orig.len N);captured masses are lower bounds at exact len and the rest sits at N>=every adj. len,so for all x accounted mass with L>=x dominates true mass with adj. len>=x,and the step couples with charged L>=|reduce(C)| pathwise.Thus accounted final len>=actual pathwise and threshold splitting bounds excess.For each q,39 equations in (i,u) with q'=q are solved as linear system (row sums checked <0.5;at q=0 omitted contin. is entered in matrix over all colors,an upper bound as G>=0),the float solve only proposes x;certify raises each float T_ab,h_a by rel. 10^(-10) (float sums of <=nT nonneg.terms of <=8 rounded ops,(nT+8)2^(-53)<10^(-11) asserted),checks rowsum<1/2,computes r=h+Tx-x exactly in rationals and uses x+max(r)_+/(1-rowsum) rounded up,an upper bound on the minimal solution sum_kT^kh>=G by monotonicity;then rel. 10^(-9) pad;smaller q' already bdd..Phase one G_1 is same charge for one Y component followed by phase zero.Mixing phases by (1-B_i),2t/3 over W_i (outward endpts) at q=15,16,18,19 gives upper bounds e_i(q) on E_{P_i}[(|w|-q)_+].
### Signed charges
Use walks.md §7 notation.Score turn i-> j by its sign times D_j-D_i,D=(0,7,11).Sum phi after block adjustment;equal-sign sums telescope so reductions preserve it.Write Phi for mass-weighted sum (absolutely convergent by fin. mean len).Then
sum_i W_iE_{P_i}phi=Phi(M)+4tPhi(Y)/3>=drift.
Set s_i=Phi(R^{(0)}_i).By term.marginals in (B1) and complementary stopping probs.,
sum s_i=2tPhi(Y)/3+Phi(M)+sum(B_i-2t/9)s_i and Phi(R^{(1)})=Phi(Y)+sum s_i/3;substitute in W_i P_i.
Retained M word masses carry rel.coeff.intvl.delta<4.3*10^(-9) (t,R_j intvls.,float pads;word-mass round. in walks.md §7 Float round.);Phi(M) (M words of pair totals<=15 and singles) is fsum-summed with lower endpt where phi>0,upper where phi<0.For Y,S_n is exact mean prescr.-sign score at len n<=15,checked >0 exact in certify,summed with lower pi_n;longer excursions have zero mean.Matched pairs of total above 15 (not reoriented by D,whether omitted or ret.) contribute nonneg.arm means S_n+S_m (n,m<=15) times lower bound on matched coeff.t(a-xi-f),with f bdd. by special-pair maximum;all other omitted terms are dropped.This gives drift>=20.
Put f(l)=26(l-15)_+ +2(l-16)_+ +7(l-19)_+. By nonnegative linearity E_{P_i}f(|w|)/16 <= b_i=(26e_i(15)+2e_i(16)+7e_i(19))/16 (ir[i] in certify).Set K=580/16, v=phi-f(|w|), b_w=2^{(v-580)/16}, u_w=max(phat_w,b_w), Z_i=sum_w u_w, d_i=1-sum_w phat_w.Then c_w=log_2(1/u_w)+v/16<=K. Using weights u_w/Z_i and charging residual mass at K gives H(P_i)<=log_2 Z_i+sum_w phat_w c_w+K d_i-E_{P_i}phi/16+b_i.With the drift bound,
2h<=sum_i W_i(1+sum_w phat_w c_w+580d_i/16+b_i+log_2 Z_i)-drift/16.
Upper log prices (walks.md §7);upper W_i,ku>0 checked in certify.
In certify,sum_w b_w per start color bdd. by DP over len (to 90)/score phi,both first signs,alternating signs,plus tail from len 91 (at length l>=91 use 2^(l+1) words and |phi|<=11l.The bound has ratio 2^{1+(11-35)/16}<3/4, so four times its first term suffices).Z_i=that bound+ret. excess sum_w(phat_w-b_w)_+;ents<10^(-14) dropped,mass added back as upper bound on excess and charge sum phat_wc_w (-log_2(5e-14)+max(v)/16>K at each stored len,|phi|<=11L).fsum;log/pow intvl.upper endpts (walks.md §7).Z_i-1<6*10^(-6) checked (Z_i may be <1). eps_h (gamma_1000 x measured magnitudes,widths;walks.md §7) asserted <10^(-7);h_hi=h+eps_h before coding savings.
### Completing compar.
By walks.md §7 compl.-run rate in (B2) and (A1) gain satisfy
h_hi-1.3296e-6<=3.480198128347-1.3296e-6<gamma*3.877185083029<=gamma G.
Divide (A2) by s and let dyadic s tend to infinity.Since
theta_s>1-1/s and F is fixed,(B2) implies gamma G<=h-1.3296e-6,
a contrad..
## The diag.comput.
Section and equation numbers restart.
Use M for len passed to transfer.md,n=floor( M/2),and k=floor( M^{1/200}).This file specifies algorithm H_M on n bits before any choices of graphs,blocks or circuits.It also proves that,if graphs of walks.md exist,some nu>0 satis.
C_{B_2}(H_M)>n^(1+nu) (1)
for every large enough M.The value of nu has no role in verifier.
## 1.The private Boolean query
Let Q_k be foll. fixed language of k-bit words.Return zero when k<2.Use big-endian unsigned ints.,and put l=ceil( log_2(k+2)).Read three l-bit fields for nonhalting state count 1<= v<= k,a data len d<= k,and assign.len h<= k.Next read determ. trans. table defined below,d bits of data,and require remainder to be zero.Reject truncation or malformed encodings.
Use tapes,alphabets,init.config.,trans. ents,ordering,inds.and boundary conventions of V above,with d data bits,h assign.bits y,k work cells and l bits per next state.Thus table uses 48v(8+l) bits.Return parity of assignments accept. within 2^k trans. (errors contribute zero).Enumeration with binary counters and a k+1-bit clock takes O(k^2) space,but NP verifier uses tables instead.
Use Boolean coords.for word,k bits for y (require trailing k-h zero),and three O(k)-bit config. arrays.Encode heads one-hot on k+2,k+2,k poss.resp.,using only legal poss.;take two bits per work cell and l state bits.Test eq. or one valid trans. betw. legal endpts (halting states have only eq.).For parse,pad.,trans.,init. and acceptance circuits scan k poss. state rows testing only those below v,treating out-of-word bits as zero with sep.size checks.Enumerate v to locate data.Check ranges and head uniqueness (disjunction and pair exclusions),select scanned symbols by head bits and instr. by code equalities,and check all new poss.,cells and state.Even sep.word scans per offset and coord.with ripple compars. and additions give poly.generation and O(k^4) gates.
Square relation k times using shared interm. array and OR-elimination of its bits as in transfer.md §5.Check spec.init.and accept. configurations and eliminate endpts by OR.Include parse and pad. tests,then eliminate k bits of y one by one by XOR of restr. to zero and one.The halting and eq. conventions make this exact bdd. reachability test on each padded assign..OR only tests existence,so waiting at interm. verts.creates no multiplicity.The pad. gives precisely one word per h-bit assign..Convert these Boolean table ops to field rules by disjoint copies and coord.merges of transfer.md §5.There are b=O(k) field coords.and J=O(k^5) stages,within size bounds of that file.The last table at query word and all rem. coords.zero gives Boolean answer.Use coord.of const.poly-basis monomial for that bit.
Fix one unif.impl. indep.of lower-bound params.(incr. inds.,left folds from neutral consts.and elimination in coord.order suffice).
## 2.A proc.and determ. trace test
Return zero if n<64.Put w=64ceil( log_2(n+2)).A word consists of w bits in big-endian order.The n-bit arg.starts with four words R,A,u,i.Require R,A,u to be powers of two <=n,u>=16,A<= u/16,and 0<= i<R.Next come A words of descr.,followed by trace fields below and zero pad..Reject malformed fields and lens that do not fit.The intended interpretation is proc.i of R.Across processors,proc.i's descr.words occupy inds.i+Rj,0<= j<A,of common RA-word descr.Dc.A single proc.knows only its own fragment.
### Machine checked by trace
All 16 word registers and word prog. counter start at zero,with phase zero,an empty buffer and pad. flag zero.Instructions are five words (op,x,y,z,b),with x,y,z<16.Use consec. opcodes start at zero in this order.
* Load immediate b,copy register y,add,subtract,AND,XOR,left shift,right shift,unsigned less than.The last seven ops use registers y,z in order.Results go to register x.Arithmetic wraps modulo 2^w,shifts fill with zero and shifts by >=w return zero.A compar. returns bit.
* Load descr.,load work,store work,store output.Addr.by contents of register y,with data in register x.Loads write x and stores read it.Only bit values are allowed in output area.
* Jump if register x is zero to word b,binary choice writing chosen bit to x,accept,reject.
Ignore unused operands.Unless halting or taking jump,advance by five words.Reject prog.-counter overflow,unaligned fetches,out-of-region accesses,invalid opcodes and rejecting halts.Fetch all five words from descr.start at counter in five consec. microsteps.Execute in sixth microstep,with at most one memory access.The four disjoint addr.regions,numbered in order,are descr.,work,output and dummy.Work has all w-bit addrs..The other sizes are RA,Ru/16,1,resp.for descr.,output and dummy.All are initially zero.The descr.can be written only during init..Dummy accesses are reads of zero at addr.zero.
Let U=Ru and L=log_2 U.There are U rows numbered 0,...,U-1.Each has single probe.
1.Rows 0,...,RA-1 write descr.at their row inds..
2.Rows RA,...,U-U/16-1 perform machine microsteps.The first has init.state.Require accept. halt within this intvl.and thereafter use only canonical pad. rows.Nonprobing steps and pad. use dummy accesses.
3.The last U/16 rows in order read all output cells start at zero.
### Row checks
A probe tuple is five words giving region,addr.,chron. row number,write flag,and value.Each row vector uses V=31+5L(L+1)/2 words.Its fields in order are 16 pre-step registers,counter,phase from 0 to 5,five-word instr. buffer,pad. flag,choice bit,orig.probe tuple,one probe tuple after every sorting layer,and current-memory-value word for sorted row.Initialize all inactive fields to zero and check this convention.In partic.buffer contains only words already fetched in current instr. and clears on completing it.The choice bit is zero except at execution of choice instr..Simulation pad. has pad. flag one and no live machine state.The init. and readout rows have no machine fields,incl.zero pad. flag.
At every orig.probe require row number to equal chron. index.Require write,pad. and choice flags to be bits.Check each row's probe and chron. trans.,incl.next pre-step state,using returned read value from its probe.The end of simulation intvl.must be pad. or accept. trans..Check init. data against corr.local descr.words.To check memory globally,sort orig.probes by first three words lexicographically.Check both outputs of every compare-exchange via supplied tuples.For final sorted seq.,preceding current value at new region-addr.is zero,and o/w is that of preceding row.A read must return it and leave it unch..A write sets new current value to written value.These tests use adjacent rows and chron. row numbers in sorted keys are unique.
The sorting network doubles span from 2 thru U.For span s use strides s/2,s/4,...,1,comparing row to row obtained by XOR with stride.Keep smaller tuple at smaller row if bit of value s in row number is zero,and rev.o/w.To verify sorting,threshold keys at any cut.Compare-exchanges commute with thresholding.At start of span,two halves are sorted in opp.dirs.by induction.Their binary concatenation has its ones in cyclic intvl..Comparing antipodal poss.,half of minima is all zero if at most half bits are ones,and o/w half of maxima is all one.The other half still has cyclic intvl.of ones,by projecting shorter intvl.of ones or zeroes to half-sized cycle.Induction on rem. strides sorts both halves and hence span in prescr.dir..This proves sort on every threshold and thus on orig.keys.It uses L(L+1)/2 layers.
### Pairing rows
Processor i checks its rows i+Rj,0<= j<u.Use dist. nonz. XOR masks consisting of L one-bit masks and L suffixes of ones.There are 2L-1 since they intersect just at 1.This covers each compar. and XOR betw. any two consec. rows.For each local row in order allocate two local copies of its whole vector,then send and receive vector for every mask in incr. order.Check eq. of both local copies and all sends.Use receives as necessary neighboring vectors when doing checks above.A receive not needed for check can be ignored.The local trace thus uses exact 4LuVw bits.The last output reads at this proc.yield u/16 bits in order,corr.to output addrs.i+Rj for 0<= j<u/16.
For proof below,pair two local copies bitwise.For mask s pair send from row i+Rj with corr.receive at proc.and local row
i{\rm xor}(s mod R);
j{\rm xor}floor( s/R).
All trace bits are paired exact once.Each pair is betw. dist. local slot types,joined across processors by fixed XOR indep.of proc.number.This holds for chron. carries too,since all masks always have slots.Any needed slot and its mate can be indexed in log^{O(1)}n bit ops.Pairing is used only in proof.The fn.on indiv. arg.does local checks on fields it is given.
### Jobs and correctness
In u/16 output bits of this proc.parse seq.of jobs.Each starts with one bit,then a w-bit len and that many bits.A zero in place of start marker means entire rem. suffix must be zero.Empty lists and exact end of field are valid.Reject truncation or len exceeding k.Pad each job on right with zero bits to len k here,and require Q_k=1 on each padded word.Return one if and only if all checks pass.This is H_M.It has fixed poly.running time with table replies,even if each access to word is full rescan.For example take R_time(M)=(M+2)^100 in transfer.md for final algorithm,using direct loops on poss.,rows,layers,masks and word bits,with rejecting timeout.Each dimension is <=O((M+2)^2),each row has O(log^2(M+2)) words,and indexed reads can use linear scans.There are <=n calls,each writing <=O(M) bits of addr.at active lens.School arithmetic and these loops take less than this clock eventu..
For fixed compatible headers and descr.fragments,summing over pairs means using one bit variable per pair.Before job checks,a successful global assign.is exact accept. public machine path with its unique trace.Pairs and eq. tests force all copies of every row,incl.unused receives.The sort is determ. on probe keys.The sorted recursion forces every read to see precisely last preceding write or zero.Induction in time hence forces genuine comput. given just its actual choice bits.The forced pad. prevents multips. on halts.Conversely every path meeting clock and accept. fills all row data,current values,messages and o/w unused fields uniquely.A malformed list of jobs gives path weight zero.For well-formed list,job checks make its weight over F_2 prod. of stated query bits,incl.empty prod. one.
## 3.Closing hypothetical circ.
Assume hypothesis for (1).Fix params.b_0,C_2 and all fin. maps from compression.md.Choose foll. aux. numbers,used only to construct special descr.for contrad.:
sigma=1/200;beta=sigma/32;
D_0=max(1,b_0,ceil( log_2 C_2));
alpha=beta/(1024D_0);nu=alpha/4 .
At every large enough M,use
\begin{split}
t&=ceil(alpha log_2 n);
B_0=2^{floor(beta log_2 n)};R=B_0 2^{b_0t},\\
A&=2^{floor((1-beta/2) log_2 n)};
u=2^{floor((1-alpha/4) log_2 n)}.
\end{split}
The letter B_0 here denotes bundle size.These are int.sizes obtainable by compars. of powers.They can equally be supplied in descr..We have
R=O(n^{beta+beta/1024});C_2^t=O(n^{beta/1024}),
;A=o(u);u log^{O(1)}n=o(n).
Hence layout of §2 fits n bits of each proc.,incl.all word factors.
Suppose one circ. of size s<= n^(1+nu) computes H_M exact.Its topological descr.with both pins of every gate,truth tables and output pointer takes O(n+s) words.Descr.capacity RA=Omega(n^{1+beta/2}) words suffices for this circ.,fixed prog. below and params.,since nu<beta/2.Place fixed instructions at start,data foll. them at known locations,with zero filler.Code can access its own consts.and data by descr.loads.The descr.does not contain results of any queries.
For any such Dc,fix R input fragments,headers and zero pad. as in §2,leaving exact paired variables.For arg.x_i at proc.i,set
Z(Dc)=sum_{paired bits}
prod_{i=0}^(R-1) H_M(x_i)
;in F_2.(2)
First substitute supposed circ. at each proc..A gate is its truth relation on three bit args.As in walks.md §1 give every use its own edge via eq. trees,and attach unary accept. pin.Give each input coord.its own site even if unused.A used input is eq. betw. its supplied bit and its signal.An unused input terminates at all-ones unary array,so free assignments still have exact weight in (2).Terminate unused gate outputs same way.Accept direct circ. input by attaching accept. pin to that use.A const.output can be realized by one additional gate.Fixed inputs,incl.pad.,use sep.literal pins.Paired args.are joined betw. their dist. sites.This is 3-valent network on O(n+s) site types per proc..Acyclic evaluation gives one consistent intern. assign.before output test.Thus closed value is exact (2),without any claim of additivity of circ. size.
Combine low log_2 B_0 bits of proc.index into bundle at every site type,leaving b_0t binary lane coords.An intern. edge has no shift.Every paired edge has fixed XOR by §2,whose low part is perm. within one bundle absorbed at one endpt and whose high part is lane displ..The init.factors are hence repeated truth relations or pins,with poss. perms..Orient each undirected edge in one dir.and add opp.arc at width zero.There are no base loops because every paired edge joins dist. slot types and all intern. edges use dist. site occs..If needed subdivide edge by eq..To pad every vertex to d_0 in both dirs.,add disjoint copy of base with all widths zero and all factors one.Join each vertex to its copy by as many opp.zero pairs as its deficit.This pres. value and gives
P_0=O((n+s)R/B_0);W_0=B_0.
One prog. can form this network from its descr.without visiting Rn indiv. bits.Read circ. using one record per gate and build its lists of uses by linked recs.or prefix counts.There are <=(2s+1) consumers apart from terminations.Use slot formulas of §2 to generate paired edges once per coord.,then instantiate R/B_0 high lanes.Repeated factors and fixed zero bundles have const.-size tags and width or XOR fields.The headers and descr.pins use O(R(A+1)w) varying literal bits in total,obtainable by indexed reads,incl.reads of very prog. words.These values do not change pairing or topology.Inds.for given sizes and arrays need O(log n) bits.
## 4.A prog. with two branches
The fixed public prog. starts with one binary choice.One branch accepts without writing anything.On other branch it constructs network just described,computes history of t blocks by compression.md §§3–8,guesses every final shared bit once,and writes one private job per term..Reject invalid outer choices.There is one successful public path before job tests for each admitted history and final labeling.In partic.all global layout decisions are determ. fns.of outer tuples.There is no guess of intern. sel. strings except as prescr.shared or local variables.
A job gives prog. from §1 that tests one local assign.,a flattened term.descr.with req. literal and final-arg.bits,and exact number h of indep.hidden bits.The latter is computed by summing lens,with one range per variable,without writing assign..The fixed fin. tables of block may be built into this prog..Its number of states is fixed before M grows.In l-bit state encoding it uses O(log(k+2)) bits up to fixed factor.Enumerate fields and masks in same canonical order at both ends of each wire.Local tests are exact those of compression.md §8.The two demand args.of old wire that are locally summed indep.are dist. variables.A shared supply betw. two local roles at one host uses single variable.Repeated uses read same variable.A single work tape suffices,using scans over data tape,assign.and workspace and binary counters for recs..If fixed number of tracks are wanted,represent them by consec. fixed-size strings on work tape and scan for their head poss..This changes time by poly.factor and space by const.factor.Hence Q_k gives exact local contr.,provided foll. size checks hold.
With H as in compression.md §8 we have H=O(log n).The job len before final zero pad.,hidden assign.len and all charged operand widths together are bdd. by
O(C_2^2t(B_0+1) log^{O(1)}n)
=O(n^{beta+2beta/1024} log^{O(1)}n)=o(n^2beta).
Even quadratic space bound in §8 of that file is o(n^4beta),which fits k since 4beta<sigma.The running time of private prog. on one assign.is poly.in n,hence below 2^k eventu..Every needed state count and len field fits.All these bounds are unif.over admitted histories for fixed block.
Only unpadded job,with its start bit and word len,is written by public comput..One may first scan recs.to determine lens and then emit recs..The total work counting every written bit and every choice is at most
O((C_2^t P_0+RA+2^(-t)P_0(B_0+1))
log^{O(1)}n).(3)
First term covers all topology,history,record and job-header work by compression.md §8.The second pays for all varying literal data,since each old factor has one term.and A>=1.The third pays for final labels,incl.both end copies,by (19) of that file.Internal computations such as repeating fixed template according to width,scanning sel. or checking all bits of bundled gate take place inside private test.The private interpreter can reconstruct all such repetitions from its recs..
Divide (3) by R.The three new powers,before logarithmic factors,have exponents at most
1+nu-beta+beta/1024;
1-beta/2;1+nu-alpha.
All are strictly below 1-alpha/4.Hence (3) is o(Ru).Pack succ.whole jobs greedily into output blocks of u/16 bits,each block assigned to one proc..Each job has len o(u),so every closed block before last is at least half full.The total number of blocks used is o(R)+1<= R eventu..Write bit j of block i to addr.i+Rj as in §2.Unwritten bits are zero.In partic.there is no public charge of k bits per job.
For precision concerning RAM,all steps described use fixed loops,bit ops,bdd. fin. tables,binary int.ops and indexed reads and writes.Fixed code,incl.any fin. table,can be compiled to fin. many instructions before choosing later len.Any needed extra registers can be stored at fixed work addrs..Int.mult.,compars. on several words,intvl.intersections,shifts,division with remainder and int.square-root compars. can be implemented by scans and elementary binary algorithms in log^{O(1)} n instructions on O(log n)-bit record numbers.The consts.in these bit lens can depend on block.Such data can occupy several words.Addrs.index actual recs.,not values represented by multiword lens.The constr.uses at most (3) times fixed poly.in log n work cells,plus its input and output regions.Consecutive arrays and explicit low-dimensional inds.of compression.md §8 fit w-bit addr.space,since Ru<= n^2,even after any fixed factor and these logarithms.The fixed prog. need not contain n,M or circ. in its instr. stream.These are read as data.This implements stated procedure on instr. set in §2.Even with instr. fetches o(Ru) microsteps fit in simulation intvl.of len Ru-RA-Ru/16.These estimates apply on all admitted branches.An error or timeout produces no accept. path.
## 5.Contradiction at each len
Install this prog.,hypothesized circ. and params.in single Dc as in §3.This uses same word layout prog. will read in forming literal pins.It only copies literals of its descr.as data.No recursive call to H_M or to circ. for transfer language occurs in prog..
Evaluate (2) by trace interpretation of §2.The silent branch contributes exact one because its unique trace has all output lists empty.On other branch sum over histories and final labels.For each one prod. of all proc.tests is prod. of local contr. values returned by private queries.By repeated (18) of compression.md this branch contributes exact contr. in §3.By assumed circ. correctness on every n-bit arg.,that contr. is (2) itself.We have proved
Z(Dc)=1+Z(Dc)
;in F_2 ,
which is impossible.This proves (1).The arg.used only existence of sufficiently small circ. at very len being contradicted.Every threshold after fixing fin. block is indep.of which circ. at that len was proposed.
