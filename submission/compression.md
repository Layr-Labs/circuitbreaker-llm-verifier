# Fixed finite maps and repeated compression
Assume walks.md.Use binary logarithms,binary-field arrays and conventions of geometry.md.
## 1.General conversion
Take any fixed connected supply graph on at least two sites with positive rational masses q_e,and fixed list of demanded pairs of positive rational masses p_i.Repeated demands,opposite directions and coincident endpoints are allowed,with separate arguments.Suppose for fixed H>=0 and every admissible d on these sites
sum_i p_i d_i^2<= H sum_e q_e d_e^2 . (15)
For any fixed rational H'>H we claim exact ordinary sum for every vector a of integral demand widths in which total supply width vector b of each outer term satisfies
sum_e b_e^2/q_e<= H'sum_i a_i^2/p_i+C_0 . (16)
Here C_0 is fixed,and outer index consists of just 1+|E| nonnegative integers bounded by constant times 1+max_i a_i.Admission and outer subdivision metadata require only polynomial work in log(2+max_i a_i),with all fixed tables allowed.Leaf-dependent payload subdivision is decoded inside local entry test.Local map entries require polynomial work in 2+max_i a_i.These are finite statements,with no assumption of uniform procedure to find initial tables.
For supply vector write \|v\|^2=sum v_e^2/q_e and for prices \|l\|_*^2=sum q_e l_e^2.Let x>=0 have sum x_i^2/p_i=1,and l>=0 have dual norm one.Apply geometry.md §1 with prices l/sum l.The dual claim and Cauchy using (15) give
(sum l)g(x)<=sqrt H .
Here x is aggregated by adding entries on identical unordered pairs,omitting local demands.A bounded rounding discrepancy for separate packets is handled by fixed number of extra path bits.For each finite implementation of scalar cost F=log sum_j2^{l* S_j/sum l},choose binary prefix code with lengths
s_j=ceil( F-l* S_j/sum l).
Indeed sum_j2^{-s_j}<=1,and sorting lengths increasingly and assigning consecutive dyadic intervals of those sizes gives such code.Its charged widths c_j=S_j+s_j\mathbf1 satisfy l* c_j<= (F+1) sum l.No common length across different summands is required.
Choose sqrt H<R_1<R_2<sqrt(H').The limiting cost definition,plus bounded path bits for strict rounding,gives finite implementation supplying widths strictly greater than m x_i at charged cost less than mR_1 on every branch,for some positive integer m.This finite witness works throughout neighborhood of (x,l).Compactness gives finitely many such witnesses covering two unit sets.Repeat witnesses to common multiple M of scales,concatenating prefix codes.For every attainable integer vector b^0_i=floor( Mx_i)+1,retain all witnesses dominating it and pin off excess demand bits.This finite list works for all dual unit prices,with some choice below MR_1 in every direction.Bound every charged branch norm by MB_0 for fixed B_0.
Concatenate choices adaptively.At accumulated charged widths v!=0 use price l_e=v_e/(q_e\|v\|),and at zero use fixed nonnegative dual unit price.Select any witnessing choice in list.For every possible branch increment c,
\|v+c\|^2<=\|v\|^2+2MR_1\|v\|+M^2B_0^2 .
After j choices this gives \|v\|/M<= jR_1+B_0sqrt j.Substitution shows that next squared bound exceeds recurrence by R_1^2+2(j+1)R_1B_0(sqrt(j+1)-sqrt j) in normalized units.Choose fixed j_0 giving final norm <=j_0MR_2.Hardwire resulting finite trees.Each tree sums to specified j_0 b^0 demands since below any branch remaining demands are identical,so induction and distributivity apply.Its leaf codes are prefix-free by successive decoding at known nodes,including unique empty code for singleton choice.
For actual demands let m_a^2=sum_i a_i^2/p_i.At zero use unit with only all-zero index.Otherwise use direction a/m_a and repeat its tree ceil( m_a/(j_0 M)) times.Pin unneeded bits.The resulting norm is <=R_2(m_a+j_0 M),giving (16) by completing square with H'>R_2^2.Take fixed rational upper bound for additive constant.
Use total selector length s and total payload widths (v_e)_e as outer index.For positive demand admit every nonnegative tuple satisfying (16) with b_e=s+v_e.Put common selector in first s bits on each edge.Check all incident copies for equality,decode exactly required number of leaf codes without trailing bits,and verify all totals at every site.The graph is connected,so shared selector is unique for each branch word.Impossible indices contribute zero.Each site now reads prescribed subdivisions and local table entries.This proves exactness.Integer comparisons after squaring determine direction floors and repetition count.Locating slot of stored templates requires only their fixed ordinals and lengths.Evaluating local entries can scan all selected blocks and verify selector,using even quadratic bit access times fixed polynomial in log of widths.All fixed local sums in finite template may be pretabulated.
## 2.A six-site replacement and arbitrary-size refresh
Use six sites A,B,C,D,M,N.On supply pairs
(AC,BC),(AM,BN),(CM,CN),(DM,DN)
give two members respectively same masses
(q_1,q_2,q_3,q_4)=16/31
(1/2,1/4,5/6,1).
The four sum to 4/3.For demands AB,CD use masses 1/3,1.We verify (15) with H=31/16.Embed price table as in geometry.md §§1–4 and abbreviate distances by their endpoints.Write U=[C,M]_{1/3},V=[C,N]_{1/3}.By (9)
1/2 AC^2+1/4 AM^2
>=3/4 AU^2+1/6 CM^2 ,
and likewise for B,N,V.The remaining coefficients,after multiplying masses by 31/16,leave CM^2+CN^2+DM^2+DN^2.By (8) at midpoint of MN these sum to >=(CD^2+MN^2).Finally (5) gives AB<= AU+BV+MN/3,whence
AB^2/3<=(25/27)(3(AU^2+BV^2)/4+MN^2)
by Cauchy.Thus §1 gives exactly six-site replacement with,for example,H'=63/32.
For second replacement take degree-four graph of any of unbounded power-of-two orders D from walks.md.Use one undirected supply per directed nonloop arc.The resulting connected graph has maximum degree at most eight.Give every supply mass one.Give every entry of a D-by-D matrix of ordered pair demands mass one,including diagonal entries implemented locally.By comparison of walks.md,for every admissible price table
sum_ijd(i,j)^2<= (Gamma D)/(4) sum_e d_e^2 .
Fix integer K_*>Gamma/4 independent of D.Apply §1 with H'=K_*D.For matrix w of integer demand widths,each term uses widths v_e satisfying
sum_e v_e^2<= K_*D sum_ijw_ij^2+C_D. (17)
Two independent copies of this construction realize two matrices with undirected supply degree <=16.Give every supply edge two opposite arcs,carrying its bits on one,zero on other.Take d_0=64 and pad internal degree to d_0-1 in each direction.Indeed deficits are from 47 to 63,their sum is even,and,for D>=4,none exceeds half sum.List deficit stubs consecutively by vertex and pair two halves in order.Each pair joins distinct vertices and adds two opposite arcs of width zero.One more incoming and outgoing slot per site is reserved for external use.The leading constant K_* and degree d_0 are independent of order.All finite tables and additive errors can depend on it.
## 3.Network convention
A base graph has d incoming and d outgoing arc slots per vertex,numbered separately.The degree is power of two,at least four.Parallel arcs are allowed and base loops are forbidden.Over each base x are positions (x,g) for g in common binary vector space.A base arc from x to y with displacement tau represents all arcs
(x,g)->(y,g+tau).
Each actual arc has its own nonnegative integer bit width and represents equality,regardless of direction.A local factor at each position takes one separate argument per incident arc.A closed value is sum over labels of product of all factors.For P positions,set p=1/(Pd) and
Lc=sum_f b_f^2/p ,
;sum_f b_f<=sqrt(Lc),
where b_f are actual widths.The second assertion is Cauchy since arc masses sum to one.For concatenation Cauchy also gives
(sum b_i)^2/sum p_i<=sum b_i^2/p_i.
For splitting integer b into l nearly equal parts,sum of squared widths is b^2/l+u(l-u)/l<= b^2/l+l/4,where u is remainder and first u parts receive extra bit.
Each substitution rewrites product of old equalities,on separate old endpoint variables a_v at each old position,in form
W((a_v)_v)=sum_iota sum_z prod_w
K_w,iota((a_v)_{pi_iota(v)=w},z|_w). (18)
Here w are new positions,iota lists admitted outer indices,and z consists of one shared string per new arc.Each K may include extra finite local sums.Multiplying in original factors and summing a_v moves every old factor whole to its new position pi_iota(v),exactly once.In particular this does not replicate literal data.An individual outer term is array before its local maps are grouped.Either of two valid groupings of that array may be selected deterministically without introducing further summand.
## 4.One step of packing
Reserve lane coordinates so positions are (x,U,h,j,g) where U in F_2^k,h ranges over d binary slot labels,j is tag in binary space of order J,and g is remaining lane.Use
k=ceil( log_2(2d+2));K=2^k d=4d^2;
Q=3K/4;J=least power of two above  2d((d+1)+(d+1)^2).
Greedily color base vertices in order with 2d+1 colors,possible since there are <=2d neighbors.Give different colors distinct nonzero vectors a_c of k bits.Call position thick if a_{c(x)}* U=1 and thin otherwise.On arc tests at its two endpoints use distinct nonzero linear forms in same source U,up to translation.Those forms are independent over binary field.Thus with h,j,g specified at either endpoint,each of four pairs of types occurs 2^(k-2) times on that base arc.
There are P'=P/K new positions with base (x,j) and lane g.Place K/2 thick positions of each fixed x,j,g there.At every outgoing slot,fixed source tag and remaining lane,concatenate K/4 thick-to-thick wires as bundle going between respective packed hosts A,B.The order is common to both ends.
Every other old wire is a CD demand.Take C thin,using source for thin-to-thin wire.Assign thin position (x,U,h,j,g) to outgoing bundle of slot h at x,source tag j+phi_x,remaining lane g.The offsets phi_x are fixed below.All its occurrences as C use that bundle.For fixed bundle possible C's have fixed slot,tag and remaining lane.Their outgoing demands number d 2^(k-1)=K/2,and their incoming demands from thick sources number d 2^(k-2)=K/4.This gives exactly Q demands.Split bundle into Q nearly equal pieces and pair them in order with these CD demands as AB parts of six-site substitutions.Slices may cross old wire boundaries.Both ends use same intervals.
In layout 1 put each thin position at A of its assigned bundle.In layout 2 put it at B instead.In either case D^* denotes host of other endpoint D under this rule,even if D itself is thin.Each new position hosts exactly K old positions in either layout.For layout 1 this follows by tag translation.For layout 2 each incoming bundle at that position brings 2^(k-1) thin positions with its assigned source slot,and there are d such bundles.
Choose offsets to ensure distinct new bases for A,B,D^* in both layouts.The old bases of A,B are distinct.With tau_e^j tag displacement of arc e,put
L_x={0}cup{tau_f^j:f  leaves  x}.
For a C at x with tag j,both A,B have tags in j+phi_x+L_x.At other end along any incidence e with neighbor y,a thick D has tag j+tau_e^j,and thin D moves to tag in j+tau_e^j+phi_y+L_y.It suffices to impose
phi_xnotintau_e^j+L_x;
phi_x+phi_ynotintau_e^j+L_x+L_y .
Process vertices in order.The first constraints at x and symmetric second constraints with already assigned neighbors exclude <=2d((d+1)+(d+1)^2) values.Use first available tag.
Each host occurs dQ times in each of roles A,B,D^*.For first two roles count outgoing and incoming bundles.For D^*,mixed incidences with thick D give 2dK/4=dK/2.Thin-to-thin destinations at fixed base,tag and remaining lane give dK/4 before placement,split equally over their slot labels.In layout 1 tags simply permute.In layout 2 each of d incoming bundles brings d 2^(k-2)=K/4 such incidences of one source slot.The sum in either layout is 3dK/4=dQ.
## 5.Energy and new slots
Use six-site parameters of §2 and r=1/3.The two parts of demand have masses rp,p.Since Qr=K/4,an equal real split of bundle would cost at most its original energy.The integral split adds <=Q/(4rp) per bundle.There are P'd bundles.Each CD keeps its mass.Thus total demand energy is <=(Lc+O_d(P^2)).Apply (16) with H'=63/32 to every substitution,independently choosing outer tuple of §1.With supply masses pq_e,total supply energy in every such term is at most
(63/32)Lc+O_d(P^2).
Indeed each term error is O(1/p) per substitution and there are P'dQ substitutions.These widths already include selectors.
Each of groups
S_1={AC,AM,CM,DN};S_2={BC,BN,CN,DM}
has total unscaled mass 1+r.In layout 1 put auxiliary M at A,N at D^*.Then S_1 is internal to hosts and S_2 goes respectively between BA,BD^*,AD^*,D^*A.In layout 2 put N at B,M at D^*.Then S_2 is internal,and S_1 goes between AB,AD^*,BD^*,D^*B.Use one layout globally,selecting smaller total surviving energy and breaking ties toward layout 1.At most half survives.This selection is made after outer tuples are fixed and is grouping of same array as in (18).Each old position has single host in that grouping across all of its incident roles.Internal supplies are summed once at that host.
Use zeta=1/128 and take any power of two
d'>= Kd/(zeta min_e q_e).
With p'=1/(P'd')=pKd/d',assign surviving occurrence of type e exactly l_e=floor( pq_e/p') parallel arcs oriented by fixed role order.Then l_e>0,l_ep'>=(1-zeta)pq_e.By equal role counts both in-count and out-count at every host are
dQ sum_{e surviving}l_e
<= dQp(1+r)/p'=d'.
Fill deficit with arcs of width zero taking each tag to next in cyclic order at same old base and remaining lane.All new arcs have distinct base endpoints.Split each surviving width v_e nearly equally over its arcs.Their energy is at most
(v_e^2)/(l_ep')+(l_e)/(4p')
<=(1)/(1-zeta)(v_e^2)/(pq_e)
+(l_e)/(4p').
Summing rounding errors over <=P'd' slots gives O_{d,d'}(P^2).This proves
Lc_new
<= rho_0Lc+O_{d,d'}(P^2);
rho_0=(63/32)/(2(1-1/128))=126/127.
The topology still has required displacements.Name every six-site substitution by source position and outgoing slot of its CD arc.Name surviving arc by this identifier,supply type and part number.Use separate names for dummy arcs.At endpoint express all remaining lanes in these names by XOR relative to that endpoint's lane.Order by these relative keys for incoming and outgoing slots separately,and use bundle source as reference in bundle lists.A common translation of remaining lanes preserves order and placements,once layout is fixed.Each slot at remaining lane zero therefore extends to one base arc with fixed displacement.Widths need not be translation invariant.All slice data are recovered from ordered lists and widths.
## 6.Restoring degree
At degree D supplied by §2,move log_2 D fresh lane bits into base as site indices.The position count P stays unchanged.All D sites at same old base and remaining lane form one group.A base arc induces bijection between two such groups by translation of indices and of remaining lane.Concatenate its D old wires in source-index order,using same order at destination.Send bundle as external wire from site indexed by outgoing slot to site indexed by incoming slot.Each site now has one incoming and one outgoing external wire.For p=1/(PD) and p'=1/(Pd_0)=Dp/d_0 each such wire costs
((sum_i b_i)^2)/(p')<= d_0 sum_i b_i^2/p .
Within group,equality ties connect old half-arguments at each site to proper segments at their slot sites.Use inverse index translation when locating received segments.Outgoing and incoming ties separately form two matrices indexed by site and slot.Diagonal ties are local.The total sum of squares of all entries is 2pLc since every old wire occurs twice.Realize two matrices independently using (17),with two outer tuples per group and with no layout choice.Summing external bundles after these ties restores old equalities exactly.Internal arcs have zero displacement on remaining lanes,external arcs keep appropriate displacement.Thus (18) holds and padded internal arcs complete degree to d_0.Internal energy is at most
(K_*D* 2pLc+2 C_D P/D)/p'
<= 2K_*d_0Lc+O_D(P^2).
The entire multiplier is C_*=d_0(1+2K_*),independent of D.
## 7.One fixed block
First choose s_0>=1 so C_*rho_0^{s_0}<=1/4.Starting with d_0,compute provisional degrees using least power allowed in §5 at each of s_0 packing steps.They are finite.Now choose available D as large as last provisional degree,raise only that last output degree to D,and restore it by §6.This fixes every graph,finite map,code and additive error for remainder of proof.No bound on choices is needed.
Writing K_i,J_i for successive parameters of §4,one block consumes
b_0=log_2 D+sum_{i=1}^{s_0} log_2(K_iJ_i)
lane bits,and divides position count by kappa=prod_i K_i>2.With t b_0 lane bits perform t blocks on successive coordinates.For every history of admitted outer choices,at block boundaries
P_i=P_0/kappa^i;
Lc_(i+1)<=Lc_i/4+cP_i^2
for fixed c,by composing finitely many bounds.Thus
Lc_t<=4^(-t)(Lc_0+
4cP_0^2 sum_{i<t}(4/kappa^2)^i).
With maximum initial width W_0,total final shared width is at most
F_t=O(2^(-t)P_0(W_0+1)),(19)
since sqrt(Lc_0)<= P_0d_0 W_0.Repeated substitution of (18) makes initial value sum over histories and final shared labels of product of independent local contractions,one per final position.
## 8.Recording one history without expanding private sums
Here are implementation bounds used in diagonal computation in proof.md.Take t>=1,exactly t b_0 lane bits initially,and
H=2+ceil( log_2(P_0+2))+t+
ceil( log_2(W_0+2)).
Use integer records of O(H) bits and random access to arrays of records by binary addresses.There is fixed C_2>=2,depending only on chosen block,with these properties.

* Starting from explicit base,shifts,widths and bounded-size codes for old factors,one nondeterministic procedure produces every admitted history by exactly one successful path.Apart from writing varying literal bits and final shared labels,it produces all terminal descriptions in O(C_2^t P_0 H^{O(1)}) bit or word operations with O(H)-bit addresses.
* Each terminal description has <=C_2^t records before literal and final-label payloads,and every field at any level,including hidden one,has length <=C_2^t(W_0+1).Thus terminal uses <=C_2^2t(W_0+1) hidden bits after enlarging C_2.A field is listed by interval and its length.The actual entries of its strings are separate data.
* Each old factor appears at just one terminal,so varying literal data are copied once in total.Each final shared bit needs only one guess and two endpoint occurrences.Writing those payloads takes at most their total length times polynomial in H.
We give details.Traverse base in index order for greedy choices.Each vertex has bounded number of neighbors and forbidden lists at each of finitely many types of steps.Create arrays for actual positions,bundles and slots indexed by base and lane.Enumerating in binary order allows direct addresses computed by fixed-length integer operations.Each remaining lane is bit vector of length <=t b_0.At packing step generate lists in §4 by these addresses,using both endpoint indices and shifts,and sort bounded lists by indicated relative keys.Create AB pieces by intersecting old intervals with new split intervals.One may list every pair of these bounded sets of intervals even when intersection is empty.For each CD record guess tuple of §1.At restoration there are exactly two such tuples for entire group,processed in site order.All these guesses have predetermined field lengths given entering widths.For instance use least binary width sufficient for bound from (16) on each component,with at least one bit,and reject invalid tuples or unused nonzero bits.Use one binary choice per requested bit.The zero case has unique code.Only outer totals are guessed here.The selectors within them are supply bits.
At packing step accumulate both scores sum b_e^2/q_e for possibly surviving groups before subdivision.Multiplication by common fixed denominator makes these integer sums.Use deterministic tie rule.Now create outgoing and incoming slot arrays according to chosen layout.Store map record with its template,role,complete local demand lengths,outer tuple,and references to its incident arguments.For restoration list permutations,ties and segment addresses in bounded group,recording both matrices.The §1 tests and ordering and subdivision computations use polynomially many operations in bit lengths of these numbers.
For any fixed step type there is constant upper bound on number of old positions at any new one,on number of argument fields and maps introduced there,and on number of records in immediate bundle or group.These constants include every slot of fixed final degree.Concatenations have bounded length ratios and (16) bounds each output width by constant times one plus largest entering width.This also bounds internal supplies and old arguments hidden at this step.By induction over fixed number of step types per block all field lengths are <=C_2^t(W_0+1) after fixed enlargement.Individual lengths,offsets,tuple entries and addresses thus use O(H) bits,as do scores even after summing O(P_0) terms.The arrays can use consecutive locations for vertices,slots and groups of each step,including dummy entries.With random access work for one such sweep is O(P_0 H^{O(1)}) including initialization.Only global scores require full reduction,by direct summation.Greedy choices need only previously written local data.
To flatten local computations,treat each old factor as child of exactly its new host.Store new maps,slices and sums with that host.The free arguments of old factors become separate local summation fields at two endpoints under (18).Each new supply which is internal to host is single local field.External supplies are read from their new argument slots using recorded subdivisions and in indicated order.A future substitution consumes those slots as corresponding old endpoint arguments.Consequently terminal has tree of previous factors and local maps with bounded branching and depth O(t).Each node uses bounded list of incident record references.A traversal,assigning local ordinals and intervals for hidden variables and using same interval at every occurrence of variable,gives <=C_2^t records for this terminal,after enlargement.A direct table indexed by global record names can store local ordinals during traversal and be cleared at just entries touched.References to lengths or to other roles' totals need only their numerical data.In particular enumeration of selected template leaves from selector is done in local entry test,never by descriptor sweep.This proves work and size bounds,since there are <=P_0 terminals.
For fixed final arguments terminal value is parity of all assignments to its independent local fields on which all listed factors equal one.Check assignment by reading old factors,joins of intervals,and maps of §1.Fixed maps within one finite template have finite binary lookup tables.A repeated map entry checks its selector code,subdivisions,pins and totals by scanning leaf sequence and strings,multiplying required entries.If edge is local,same string is used at both ends.No invalid code contributes.With sum of all record sizes,field lengths,and explicitly referenced operand widths denoted by J_*,these tests take polynomial time in J_*+H and <=O((J_*+H)^2) work cells,even with sequential scans for every lookup.Each record needs only counters,interval positions and current fixed template or its index.Records and labels can be scanned repeatedly instead of making separate copies per leaf.Here we require that original factor be checkable in polynomial time and at most quadratic space in arguments and its data.In application each is bundle of single binary truth relation,permutation,equality,literal test or unit.Its literal or permutation data are included explicitly or by fixed-index flags.The count of occurrences and maximum width give
J_*=O(C_2^2t(W_0+1)H^{O(1)})
under these original-factor conventions.These are resource bounds for selected fixed block,with finite constants allowed to depend on its tables.No enumeration of all graphs or of finite maps is required by language.
