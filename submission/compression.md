# Fixed fin. maps and repeated compression
Assume walks.md.Use binary logarithms,binary-field arrays and conventions of geometry.md.
## 1.General conversion
Take any fixed conn. supply graph on at least two sites with pos.rat.masses q_e,and fixed list of demanded pairs of pos.rat.masses p_i.Repeated demands,opp.dirs.and coincident endpts are allowed,with sep.args.Suppose for fixed H>=0 and every admiss.d on these sites
sum_i p_i d_i^2<= H sum_e q_e d_e^2 . (15)
For any fixed rat.H'>H we claim exact ord. sum for every vector a of integral demand widths in which total supply width vector b of each outer term satis.
sum_e b_e^2/q_e<= H'sum_i a_i^2/p_i+C_0 . (16)
Here C_0 is fixed,and outer index consists of just 1+|E| nonneg.ints.bdd. by const.times 1+max_i a_i.Admission and outer subdivision metadata require only poly.work in log(2+max_i a_i),with all fixed tables allowed.Leaf-dependent payload subdivision is decoded inside local entry test.Local map ents require poly.work in 2+max_i a_i.These are fin. statements,with no assumption of unif. procedure to find init.tables.
For supply vector write \|v\|^2=sum v_e^2/q_e and for prices \|l\|_*^2=sum q_e l_e^2.Let x>=0 have sum x_i^2/p_i=1,and l>=0 have dual norm one.Apply geometry.md §1 with prices l/sum l.The dual claim and Cauchy using (15) give
(sum l)g(x)<=sqrt H .
Here x is aggregated by adding ents on identical unordered pairs,omitting local demands.A bdd. rounding discrepancy for sep.packets is handled by fixed number of extra path bits.For each fin. impl. of scalar cost F=log sum_j2^{l* S_j/sum l},choose binary prefix code with lens
s_j=ceil( F-l* S_j/sum l).
sum_j2^{-s_j}<=1,and sorting lens increasingly and assigning consec. dyadic intvls. of those sizes gives such code.Its charged widths c_j=S_j+s_j\mathbf1 satisfy l* c_j<= (F+1) sum l.No common len across different summands is required.
Choose sqrt H<R_1<R_2<sqrt(H').The limiting cost definition,plus bdd. path bits for strict rounding,gives fin. impl. supplying widths strictly greater than m x_i at charged cost less than mR_1 on every branch,for some pos.int.m.This fin. witness works throughout neighborhood of (x,l).Compactness gives finitely many such witnesses covering two unit sets.Repeat witnesses to common multiple M of scales,concatenating prefix codes.For every attainable int.vector b^0_i=floor( Mx_i)+1,retain all witnesses dominating it and pin off excess demand bits.This fin. list works for all dual unit prices,with some choice below MR_1 in every dir..Bound every charged branch norm by MB_0 for fixed B_0.
Concatenate choices adaptively.At accumulated charged widths v!=0 use price l_e=v_e/(q_e\|v\|),and at zero use fixed nonneg.dual unit price.Select any witnessing choice in list.For every poss. branch incr. c,
\|v+c\|^2<=\|v\|^2+2MR_1\|v\|+M^2B_0^2 .
After j choices this gives \|v\|/M<= jR_1+B_0sqrt j.Substitution shows that next sq. bound exceeds recurrence by R_1^2+2(j+1)R_1B_0(sqrt(j+1)-sqrt j) in normalized units.Choose fixed j_0 giving final norm <=j_0MR_2.Hardwire result. fin. trees.Each tree sums to spec.j_0 b^0 demands since below any branch rem. demands are identical,so induction and distributivity apply.Its leaf codes are prefix-free by succ.decoding at known nodes,incl.unique empty code for singleton choice.
For actual demands let m_a^2=sum_i a_i^2/p_i.At zero use unit with only all-zero index.Otherwise use dir.a/m_a and repeat its tree ceil( m_a/(j_0 M)) times.Pin unneeded bits.The result. norm is <=R_2(m_a+j_0 M),giving (16) by completing square with H'>R_2^2.Take fixed rat.upper bound for additive const.
Use total selector len s and total payload widths (v_e)_e as outer index.For pos.demand admit every nonneg.tuple satisfying (16) with b_e=s+v_e.Put common selector in first s bits on each edge.Check all incident copies for eq.,decode exact required number of leaf codes without trailing bits,and verify all totals at every site.The graph is conn.,so shared selector is unique for each branch word.Impossible inds.contribute zero.Each site now reads prescr.subdivisions and local table ents.This proves exactness.Int.comparisons after squaring determine dir.floors and repetition count.Locating slot of stored templates requires only their fixed ordinals and lens.Evaluating local ents can scan all selected blocks and verify selector,using even quadratic bit access times fixed poly.in log of widths.All fixed local sums in fin. template may be pretabulated.
## 2.A six-site replacement and any-size refresh
Use six sites A,B,C,D,M,N.On supply pairs
(AC,BC),(AM,BN),(CM,CN),(DM,DN)
give two members resp.same masses
(q_1,q_2,q_3,q_4)=16/31
(1/2,1/4,5/6,1).
The four sum to 4/3.For demands AB,CD use masses 1/3,1.We verify (15) with H=31/16.Embed price table as in geometry.md §§1–4 and abbreviate dists.by their endpts.Write U=[C,M]_{1/3},V=[C,N]_{1/3}.By (9)
1/2 AC^2+1/4 AM^2
>=3/4 AU^2+1/6 CM^2 ,
and likewise for B,N,V.The rem. coeffs.,after multiplying masses by 31/16,leave CM^2+CN^2+DM^2+DN^2.By (8) at midpt. of MN these sum to >=(CD^2+MN^2).Finally (5) gives AB<= AU+BV+MN/3,whence
AB^2/3<=(25/27)(3(AU^2+BV^2)/4+MN^2)
by Cauchy.Thus §1 gives exact six-site replacement with,e.g.,H'=63/32.
For second replacement take degree-four graph of any of unbounded power-of-two orders D from walks.md.Use one undirected supply per directed nonloop arc.The result. conn. graph has maximum degree at most eight.Give every supply mass one.Give every entry of a D-by-D matrix of ordered pair demands mass one,incl.diag.ents implemented locally.By compar. of walks.md,for every admiss.price table
sum_ijd(i,j)^2<= (Gamma D)/(4) sum_e d_e^2 .
Fix int.K_*>Gamma/4 indep.of D.Apply §1 with H'=K_*D.For matrix w of int.demand widths,each term uses widths v_e satisfying
sum_e v_e^2<= K_*D sum_ijw_ij^2+C_D. (17)
Two indep.copies of this constr.realize two matrices with undirected supply degree <=16.Give every supply edge two opp.arcs,carrying its bits on one,zero on other.Take d_0=64 and pad intern. degree to d_0-1 in each dir..Deficits are from 47 to 63,their sum is even,and,for D>=4,none exceeds half sum.List deficit stubs consecutively by vertex and pair two halves in order.Each pair joins dist. verts. and adds two opp.arcs of width zero.One more incoming and outg.slot per site is reserved for external use.The leading const.K_* and degree d_0 are indep.of order.All fin. tables and additive errors can depend on it.
## 3.Network convention
A base graph has d incoming and d outg.arc slots per vertex,numbered separ..The degree is power of two,at least four.Parallel arcs are allowed and base loops are forbidden.Over each base x are poss.(x,g) for g in common binary vector space.A base arc from x to y with displ. tau represents all arcs
(x,g)->(y,g+tau).
Each actual arc has its own nonneg.int.bit width and represents eq.,regardless of dir..A local factor at each pos.takes one sep.arg.per incident arc.A closed value is sum over labels of prod. of all factors.For P poss.,set p=1/(Pd) and
Lc=sum_f b_f^2/p ,
;sum_f b_f<=sqrt(Lc),
where b_f are actual widths.The second assertion is Cauchy since arc masses sum to one.For concatenation Cauchy also gives
(sum b_i)^2/sum p_i<=sum b_i^2/p_i.
For splitting int.b into l nearly equal parts,sum of sq. widths is b^2/l+u(l-u)/l<= b^2/l+l/4,where u is remainder and first u parts receive extra bit.
Each subst. rewrites prod. of old equalities,on sep.old endpt variables a_v at each old pos.,in form
W((a_v)_v)=sum_iota sum_z prod_w
K_w,iota((a_v)_{pi_iota(v)=w},z|_w).(18)
Here w are new poss.,iota lists admitted outer inds.,and z consists of one shared string per new arc.Each K may include extra fin. local sums.Multiplying in orig.factors and summing a_v moves every old factor whole to its new pos.pi_iota(v),exact once.In partic.this does not replicate literal data.An indiv. outer term is array before its local maps are grouped.Either of two valid groupings of that array may be selected deterministically without introducing further summand.
## 4.One step of packing
Reserve lane coords.so poss.are (x,U,h,j,g) where U in F_2^k,h ranges over d binary slot labels,j is tag in binary space of order J,and g is rem. lane.Use
k=ceil( log_2(2d+2));K=2^k d=4d^2;
Q=3K/4;J=least power of two above 2d((d+1)+(d+1)^2).
Greedily color base verts. in order with 2d+1 colors,poss. since there are <=2d neighbors.Give different colors dist. nonz. vectors a_c of k bits.Call pos.thick if a_{c(x)}* U=1 and thin o/w.On arc tests at its two endpts use dist. nonz. linear forms in same source U,up to translation.Those forms are indep.over binary field.Thus with h,j,g spec.at either endpt,each of four pairs of types occurs 2^(k-2) times on that base arc.
There are P'=P/K new poss.with base (x,j) and lane g.Place K/2 thick poss.of each fixed x,j,g there.At every outg.slot,fixed source tag and rem. lane,concatenate K/4 thick-to-thick wires as bundle going betw. respective packed hosts A,B.The order is common to both ends.
Every other old wire is a CD demand.Take C thin,using source for thin-to-thin wire.Assign thin pos.(x,U,h,j,g) to outg.bundle of slot h at x,source tag j+phi_x,rem. lane g.The offsets phi_x are fixed below.All its occurrences as C use that bundle.For fixed bundle poss. C's have fixed slot,tag and rem. lane.Their outg.demands number d 2^(k-1)=K/2,and their incoming demands from thick sources number d 2^(k-2)=K/4.This gives exact Q demands.Split bundle into Q nearly equal pieces and pair them in order with these CD demands as AB parts of six-site substitutions.Slices may cross old wire boundaries.Both ends use same intvls..
In layout 1 put each thin pos.at A of its assigned bundle.In layout 2 put it at B instead.In either case D^* denotes host of other endpt D under this rule,even if D itself is thin.Each new pos.hosts exact K old poss.in either layout.For layout 1 this follows by tag translation.For layout 2 each incoming bundle at that pos.brings 2^(k-1) thin poss.with its assigned source slot,and there are d such bundles.
Choose offsets to ensure dist. new bases for A,B,D^* in both layouts.The old bases of A,B are dist..With tau_e^j tag displ. of arc e,put
L_x={0}cup{tau_f^j:f leaves x}.
For a C at x with tag j,both A,B have tags in j+phi_x+L_x.At other end along any incidence e with neighbor y,a thick D has tag j+tau_e^j,and thin D moves to tag in j+tau_e^j+phi_y+L_y.It suffices to impose
phi_xnotintau_e^j+L_x;
phi_x+phi_ynotintau_e^j+L_x+L_y .
Process verts. in order.The first constraints at x and sym.second constraints with already assigned neighbors exclude <=2d((d+1)+(d+1)^2) values.Use first available tag.
Each host occurs dQ times in each of roles A,B,D^*.For first two roles count outg.and incoming bundles.For D^*,mixed incidences with thick D give 2dK/4=dK/2.Thin-to-thin destinations at fixed base,tag and rem. lane give dK/4 before placement,split equally over their slot labels.In layout 1 tags simply permute.In layout 2 each of d incoming bundles brings d 2^(k-2)=K/4 such incidences of one source slot.The sum in either layout is 3dK/4=dQ.
## 5.Energy and new slots
Use six-site params.of §2 and r=1/3.The two parts of demand have masses rp,p.Since Qr=K/4,an equal real split of bundle would cost at most its orig.energy.The integral split adds <=Q/(4rp) per bundle.There are P'd bundles.Each CD keeps its mass.Thus total demand energy is <=(Lc+O_d(P^2)).Apply (16) with H'=63/32 to every subst.,indep.choosing outer tuple of §1.With supply masses pq_e,total supply energy in every such term is at most
(63/32)Lc+O_d(P^2).
Each term error is O(1/p) per subst. and there are P'dQ substitutions.These widths already include selectors.
Each of groups
S_1={AC,AM,CM,DN};S_2={BC,BN,CN,DM}
has total unscaled mass 1+r.In layout 1 put aux. M at A,N at D^*.Then S_1 is intern. to hosts and S_2 goes resp.betw. BA,BD^*,AD^*,D^*A.In layout 2 put N at B,M at D^*.Then S_2 is intern.,and S_1 goes betw. AB,AD^*,BD^*,D^*B.Use one layout globally,selecting smaller total surviving energy and breaking ties toward layout 1.At most half survives.This selection is made after outer tuples are fixed and is grouping of same array as in (18).Each old pos.has single host in that grouping across all of its incident roles.Internal supplies are summed once at that host.
Use zeta=1/128 and take any power of two
d'>= Kd/(zeta min_e q_e).
With p'=1/(P'd')=pKd/d',assign surviving occurrence of type e exact l_e=floor( pq_e/p') parallel arcs oriented by fixed role order.Then l_e>0,l_ep'>=(1-zeta)pq_e.By equal role counts both in-count and out-count at every host are
dQ sum_{e surviving}l_e
<= dQp(1+r)/p'=d'.
Fill deficit with arcs of width zero taking each tag to next in cyclic order at same old base and rem. lane.All new arcs have dist. base endpts.Split each surviving width v_e nearly equally over its arcs.Their energy is at most
(v_e^2)/(l_ep')+(l_e)/(4p')
<=(1)/(1-zeta)(v_e^2)/(pq_e)
+(l_e)/(4p').
Summing rounding errors over <=P'd' slots gives O_{d,d'}(P^2).This proves
Lc_new
<= rho_0Lc+O_{d,d'}(P^2);
rho_0=(63/32)/(2(1-1/128))=126/127.
The topology still has required displacements.Name every six-site subst. by source pos.and outg.slot of its CD arc.Name surviving arc by this identifier,supply type and part number.Use sep.names for dummy arcs.At endpt express all rem. lanes in these names by XOR rel.to that endpt's lane.Order by these rel.keys for incoming and outg.slots separ.,and use bundle source as reference in bundle lists.A common translation of rem. lanes pres. order and placements,once layout is fixed.Each slot at rem. lane zero hence extends to one base arc with fixed displ..Widths need not be translation invariant.All slice data are recovered from ordered lists and widths.
## 6.Restoring degree
At degree D supplied by §2,move log_2 D fresh lane bits into base as site inds..The pos.count P stays unch..All D sites at same old base and rem. lane form one group.A base arc induces bijection betw. two such groups by translation of inds.and of rem. lane.Concatenate its D old wires in source-index order,using same order at destination.Send bundle as external wire from site indexed by outg.slot to site indexed by incoming slot.Each site now has one incoming and one outg.external wire.For p=1/(PD) and p'=1/(Pd_0)=Dp/d_0 each such wire costs
((sum_i b_i)^2)/(p')<= d_0 sum_i b_i^2/p .
Within group,eq. ties connect old half-args.at each site to proper segs.at their slot sites.Use inv.index translation when locating received segs..Outg.and incoming ties separ. form two matrices indexed by site and slot.Diag.ties are local.The total sum of squares of all ents is 2pLc since every old wire occurs twice.Realize two matrices indep.using (17),with two outer tuples per group and with no layout choice.Summing external bundles after these ties restores old equalities exact.Internal arcs have zero displ. on rem. lanes,external arcs keep appropriate displ..Thus (18) holds and padded intern. arcs compl.degree to d_0.Internal energy is at most
(K_*D* 2pLc+2 C_D P/D)/p'
<= 2K_*d_0Lc+O_D(P^2).
The entire multiplier is C_*=d_0(1+2K_*),indep.of D.
## 7.One fixed block
First choose s_0>=1 so C_*rho_0^{s_0}<=1/4.Start with d_0,compute provisional degrees using least power allowed in §5 at each of s_0 packing steps.They are fin..Now choose available D as large as last provisional degree,raise only that last output degree to D,and restore it by §6.This fixes every graph,fin. map,code and additive error for remainder of proof.No bound on choices is needed.
Writing K_i,J_i for succ.params.of §4,one block consumes
b_0=log_2 D+sum_{i=1}^{s_0} log_2(K_iJ_i)
lane bits,and divides pos.count by kappa=prod_i K_i>2.With t b_0 lane bits perform t blocks on succ.coords.For every history of admitted outer choices,at block boundaries
P_i=P_0/kappa^i;
Lc_(i+1)<=Lc_i/4+cP_i^2
for fixed c,by composing finitely many bounds.Thus
Lc_t<=4^(-t)(Lc_0+
4cP_0^2 sum_{i<t}(4/kappa^2)^i).
With maximum init.width W_0,total final shared width is at most
F_t=O(2^(-t)P_0(W_0+1)),(19)
since sqrt(Lc_0)<= P_0d_0 W_0.Repeated subst. of (18) makes init.value sum over histories and final shared labels of prod. of indep.local contractions,one per final pos..
## 8.Recording one history without expanding private sums
Implementation bounds for proof.md diag.computation.Take t>=1,exact t b_0 lane bits initially,and
H=2+ceil( log_2(P_0+2))+t+
ceil( log_2(W_0+2)).
Use int.recs.of O(H) bits and random access to arrays of recs.by binary addrs..There is fixed C_2>=2,depending only on chosen block,with these properties.
* Start from explicit base,shifts,widths and bdd.-size codes for old factors,one nondeterministic procedure produces every admitted history by exact one successful path.Apart from writing varying literal bits and final shared labels,it produces all term.descrs.in O(C_2^t P_0 H^{O(1)}) bit or word ops with O(H)-bit addrs..
* Each term.descr.has <=C_2^t recs.before literal and final-label payloads,and every field at any level,incl.hidden one,has len <=C_2^t(W_0+1).Thus term.uses <=C_2^2t(W_0+1) hidden bits after enlarging C_2.A field is listed by intvl. and its len.The actual ents of its strings are sep.data.
* Each old factor appears at just one term.,so varying literal data are copied once in total.Each final shared bit needs only one guess and two endpt occurrences.Writing those payloads takes at most their total len times poly.in H.
Traverse base in index order for greedy choices.Each vertex has bdd. number of neighbors and forbidden lists at each of finitely many types of steps.Create arrays for actual poss.,bundles and slots indexed by base and lane.Enumerating in binary order allows direct addrs.computed by fixed-len int.ops.Each rem. lane is bit vector of len <=t b_0.At packing step generate lists in §4 by these addrs.,using both endpt inds.and shifts,and sort bdd. lists by indicated rel.keys.Create AB pieces by intersecting old intvls. with new split intvls..One may list every pair of these bdd. sets of intvls. even when intersection is empty.For each CD record guess tuple of §1.At restoration there are exact two such tuples for entire group,processed in site order.All these guesses have predetermined field lens given entering widths.For instance use least binary width sufficient for bound from (16) on each component,with at least one bit,and reject invalid tuples or unused nonz. bits.Use one binary choice per requested bit.The zero case has unique code.Only outer totals are guessed here.The selectors within them are supply bits.
At packing step accumulate both scores sum b_e^2/q_e for possibly surviving groups before subdivision.Multiplication by common fixed denominator makes these int.sums.Use determ. tie rule.Now create outg.and incoming slot arrays according to chosen layout.Store map record with its template,role,compl.local demand lens,outer tuple,and references to its incident args.For restoration list perms.,ties and seg.addrs.in bdd. group,recording both matrices.The §1 tests and ordering and subdivision computations use polynomially many ops in bit lens of these numbers.
For any fixed step type there is const.upper bound on number of old poss.at any new one,on number of arg.fields and maps introduced there,and on number of recs.in immediate bundle or group.These consts.include every slot of fixed final degree.Concatenations have bdd. len ratios and (16) bounds each output width by const.times one plus largest entering width.This also bounds intern. supplies and old args.hidden at this step.By induction over fixed number of step types per block all field lens are <=C_2^t(W_0+1) after fixed enlargement.Individual lens,offsets,tuple ents and addrs.thus use O(H) bits,as do scores even after summing O(P_0) terms.The arrays can use consec. locations for verts.,slots and groups of each step,incl.dummy ents.With random access work for one such sweep is O(P_0 H^{O(1)}) incl.initialization.Only global scores require full reduction,by direct summation.Greedy choices need only previously written local data.
To flatten local computations,treat each old factor as child of exact its new host.Store new maps,slices and sums with that host.The free args.of old factors become sep.local summation fields at two endpts under (18).Each new supply which is intern. to host is single local field.External supplies are read from their new arg.slots using recorded subdivisions and in indicated order.A future subst. consumes those slots as corr.old endpt args.Consequently term.has tree of previous factors and local maps with bdd. branching and depth O(t).Each node uses bdd. list of incident record references.A traversal,assigning local ordinals and intvls. for hidden variables and using same intvl. at every occurrence of variable,gives <=C_2^t recs.for this term.,after enlargement.A direct table indexed by global record names can store local ordinals during traversal and be cleared at just ents touched.References to lens or to other roles' totals need only their numerical data.In partic.enumeration of selected template leaves from selector is done in local entry test,never by descriptor sweep.This proves work and size bounds,since there are <=P_0 terminals.
For fixed final args.term.value is parity of all assignments to its indep.local fields on which all listed factors equal one.Check assign.by reading old factors,joins of intvls.,and maps of §1.Fixed maps within one fin. template have fin. binary lookup tables.A repeated map entry checks its selector code,subdivisions,pins and totals by scanning leaf seq.and strings,multiplying required ents.If edge is local,same string is used at both ends.No invalid code contributes.With sum of all record sizes,field lens,and explicitly referenced operand widths denoted by J_*,these tests take poly.time in J_*+H and <=O((J_*+H)^2) work cells,even with sequential scans for every lookup.Each record needs only counters,intvl. poss.and current fixed template or its index.Recs.and labels can be scanned repeatedly instead of making sep.copies per leaf.Here we require that orig.factor be checkable in poly.time and at most quadratic space in args.and its data.In application each is bundle of single binary truth relation,perm.,eq.,literal test or unit.Its literal or perm. data are included explicitly or by fixed-index flags.The count of occurrences and maximum width give
J_*=O(C_2^2t(W_0+1)H^{O(1)})
under these orig.-factor conventions.These are resource bounds for selected fixed block,with fin. consts.allowed to depend on its tables.No enumeration of all graphs or of fin. maps is required by language.
