# W
Use F_2 arrs.Logs are bin.exc.ln.
## 1.
Fix fin.site set.Wire of int.wd.b>=0 supplies eq.arr.on two b-bit args.(1 per end);all arrs.over F_2.Local map=any arr.on incid.sup.&demanded args.of 1 site;prod.of loc.maps summed over sup.lbls.implements arr.on rem.args.Equal-endpt.wires are handled locally;unused demanded bits set to 0 both ends;same-endpt.packets concat.;path carries eq.by imposing eq.at intern.sites.Sums of impls.are ord.arr.sums(no disj.-supp.req.);ops compose by distributing fin.sums.
Demanded wd.vec.A has 1 coord./unordered pair of distct.sites.Write D<-(S_1,...,S_k)if wire prod.D is implemented by sum of k>=1 terms using sup.vecs.S_j (parallel edges aggregated by adding wds.).Nonneg.d is admiss.if ev.such exct.ident.obeys
d*D<=log sum_j 2^{d*S_j}.(1)
In partic.paths give tri.ineq.
Fix conn.sup.graph,prices l_e>=0(parallel sep.lbls.allowed).Int.dmn.A:G(A)=inf log sum_j2^{l*S_j},impls.from graph(sup.vec.indiv.edges;sep.impl./summand).Concat.ind.sums adds costs:G nonneg.,incr./coord.(pinning),subadditive,fin.(paths).Real x>=0:g(x)=lim G(ceil(nx))/n;subadditive numerator,fix.blks.+rem.=>limit=infimum.Path bd.|g(x)-g(y)|<=C\|x-y\|_1(C max path cost).Int.homog.->rat.->real(continuity);g(z)=g(z_+)sublinear.
Dual claim.For ea.x>=0 exists admiss.d w/d_uv<=l_e on ev.sup.edge e=uv s.t.g(x)=d*x.
First,for any exct.ident.as in(1)&v>=0,
g(v+D)<=log sum_j 2^{g(v+S_j)}.(2)
Expand n cps.Br.word multips.n_j:implement ceil(n_j(v+S_j))via infima+word loc.maps;supplies>=ceil(nv)+word supplies(pin excess).Cost<=sum_jn_jg(v+S_j)+o(n)unif.(fin.errors<=εn_j+O_ε(1)).Sum exps./words,log,/n:prod.formula gives(2).
Q={p:p*z<=g(z) all z} compact(coords.>=0 via -e_i;path bds.),supp.fn.g:f(x)=g(x)on line thru x,extend linearly 1 dim./time under g;new w vals.in[sup_y(f(y)-g(y-w)),inf_y(g(y+w)-f(y))](ord.by subadd.;homog.verifies;x=0 no init.prescription).
Pick d in Q maximizing d*x+ε\|d\|_2^2 (ε>0)&set u=x+2ε d.For all p in Q,p*u<=d*u-ε\|p-d\|_2^2,hence d*z<=g(nu+z)-n g(u)<=d*z+\|z\|_2^2/(4nε).Put v=nu in(2),subtr.n g(u)&let n->inf to prove(1)for d.Subsequential limit as ε->0+ stays admiss.(closedness of ea.ineq.)&supports g at x;d_uv<=l_e by supplying that wire directly.
Midpoint ext.Given admiss.d,adjoin site M to graph of all old edges priced d+2 edges AM,BM priced d_AB/2.For dmn.=1 wire on ev.old pair+1 ea.on AM,BM,g eq.their tot.price:in any n-cp.impl.,tie 2 demanded packets at M for n extra AB bits on old sites;at M,sup.wds.a,b give matrix of rank<=2^{min(a,b)},implementable by min(a,b)-bit AB wire(matrix factorization)costing<=(a+b)d_AB/2;(1)on old sites gives lower bd.,upper direct.Dual claim at this dmn.yields admiss.ext.keep.all displayed edge prices(ea.bdd.above).If A=B use same point.
Homogeneous form.For any ident.on any site subset w/spanning tree of tot.d-len L,
d*D<=max_j d*S_j+L log k.(3)
Take n powers&group br.words by multips.(fix.tot.wd./pair in group).Send ceil(n log k)extra bits/tree edge to select word;ea.site chks.agreement&group membership,allots packet segs.in word ord.&uses prescr.loc.maps.Connectedness gives 1 cmn.sel./word;<=(n+1)^k groups;apply(1)&divide by n (1 site automatic).Idents.on formally distct.sites hold aft.identifying sites by pinning both args.of newly intern.dmns.to 0,grouping maps&sum.only intern.sup.lbls.(tree image conn.,has spanning subtree of cost<=L aft.dropping loops&cycles).Unlike(1),(3)persists under rescaling&limits of dist.mats.
## 2.
Binary ident.proves any 2 midpts.U of A_0,A_1&V of B_0,B_1 in metric obeying(3)sat.
d(U,V)<=(1/2)(d(A_0,B_0)+d(A_1,B_1)).(4)
In partic.midpts.are uniq.aft.quotienting dist.0.
Fix m>=1,Q=2^m.On subsets of [Q],L_i inserts i when absent(0 o/w)&D_j deletes j when present(0 o/w),so D_j L_i+L_i D_j=[i=j]I (chk.2 orders).At level b write R=C(Q,b),R_+-=C(Q,b+-1).For |s|<=m pick 1<=b<Q w/R_+-/R<=2^(+-s)(int.b in [(Q-2^s)/(1+2^s),(Q+1)/(1+2^s)] cap [1,Q-1]).Index 1st 2^{floor(log R)} level-b states w/floor(log R)bits,passing rem.bits of Q-bit packet unch.Restrict operator ident.to same end states;interm.levels need<=Q+-s+2 bits(incl.spare&rounding).
Start w/m-bit eq.whose ends are 2 movable marks.Per summand maintain tbl.z_ab bounding impl.cost w/marks at A_a,B_b aft.subtr.cost of aux.demanded wires so far(init.z_ab=m d(A_a,B_b)).Set p=d(A_0,A_1),q=d(B_0,B_1).
Splitting 1st mark adds fresh Q-bit aux.eq.on A_0,A_1:sum old mark j against(D_j L_i)_{beta,alpha} or(L_i D_j)_{beta,alpha},keep.i as new mark&aux.args.alpha,beta(sum=prev.arr.w/renamed mark*aux.eq.).Placing both ops at new mark allows old plcm.there,paying Qp.In 1st term(new mark at A_0),put deletion&old mark at A_1 w/interm.wire<=Q+s+2;in 2nd(new mark at A_1),old mark at A_0 w/<=Q-s+2.With rows z_0,z_1,aft.subtr.Qp 2 children get bds.(min(z_0,z_1+c),z_1)&(z_0,min(z_1,z_0-c)),c=ps,plus unif.error 2p (minima choose impls.of same arr.;keep rounding separ.).
Take c halfway betw.2 ents.of z_0-z_1 (s=0 if p=0).Diffs.start in [-mp,mp]&are clipped above/below at c,halving range,while w/i-row diffs.stay in [-mq,mq] (preserved by entw.min).After k splits ea.tbl.is<=orig.entw.,|mixed diff.|<=2mp/2^k&mean<=(m/2)(d(A_0,B_0)+d(A_1,B_1))+mp/2^(k+1).
One split puts 1st mark at U:1st br.uses old mark at A_1 (wds.Q,Q+s+2 along A_0,U,A_1),2nd uses A_0 (Q-s+2,Q);aft.subtr.Qp,cost shfs.are c/2,-c/2 up to rounding;take c=diff.of row means.In chosen row similarly put 2nd mark at V w/qs'=1st entry minus 2nd:last split makes either col cost its row mean,1st makes either row cost tbl.mean(shfs.valid by diff.bds.;0 shfs.at 0 dists.).
At ev.depth both aux.out.lens are ind.of choices,so sum.children restores full target(UV eq.+all aux.eqs.),all using same 6 poss.In(3)aux.charges cancel,rounding is O((k+1)(p+q)),sel.charge<=(k+2)L on fix.tree.Divide by m,let m->inf then k->inf for(4).
Fin.admiss.metric:insert pair midpts.,fin./round,countably many rounds;fin.subconfigs.obey(3).Quotient dist.0,compl.Cauchy;(4)extends midpt.op cont.,(3)ev.fin.config.by cont.Bisection=cst.-speed segs.(dyadic dists.forced tri.ineq./tot.len;uniq.dyadics hence everywhere).[x,y]_s fraction s,(4)subsegs.gives
d([x,y]_s,[z,w]_s)<=(1-s)d(x,z)+s d(y,w).(5)
Same holds for any limit of countably many lbls.w/designated midpt.lbls.if norm.fin.dists.converge&(3)holds bef.limit.
## 3.
For t,u>0,S=t^2+u^2,-S<delta<S,eq.on 2 wires X_+X_-,Y_+Y_- of wds.nt+o(n),nu+o(n)has 2-term decomposition:1st term has matrix rank<=2^{n sqrt(S+delta)+o(n)} acr.X_+Y_+|X_-Y_-,2nd<=2^{n sqrt(S-delta)+o(n)} acr.X_+Y_-|X_-Y_+ (no claim on both ranks of 1 term).
Use fin.subsets I of nonneg.ints.,eng.h(I)=sum_{i in I}(i+1/2),as basis states,w/insertion/deletion c_i,a_i:c's commute,a's commute,a_i c_j+c_j a_i=[i=j]I.Set psi(z)=sum_{r>=0}(c_r z^r+a_r z^(-r-1)),psi_i(z)=[v^i]psi(z+v)(int.binomial coeffs.,incl.neg.exps.,mod 2).Define Y_I(z)by expanding prod_{i in I}psi_i(z)&putting all insertions left of all deletions w/o commutation terms;coeff.of z^b in Y_I shfs.eng.by b+h(I)(ea.op shfs.by exp.+i+1/2).
For nonempty I,J of equal cardinality&L=h(I)+h(J)-1 (nonneg.int.),
(z+w)^L(Y_I(z)Y_J(w)+Y_J(w)Y_I(z))=C_IJ sum_{s in Z}z^(-s-1)w^s Id;C_IJ=det[C(i+j,i)]_{i in I,j in J}.(6)
Proof:reorder prod.of 2 blks.incl.ev.scalar term when deletion in 1st passes insertion in 2nd;ea.partial mtch.of contracted pairs occurs once by succ.commutations.Scalar for pair i,j is [v^i y^j]sum_{r>=0}(z+v)^(-r-1)(w+y)^r=[v^i y^j](z+v+w+y)^(-1)=C(i+j,i)(z+w)^(-i-j-1)expanded in w/z;rev.prod.gives same rat.fns.in z/w times same reordered unmatched fields.Non-full mtch.leaves>=1 member/blk.,so pole ord.<=L&mult.by(z+w)^L equates expansions(sum 0).Full mtch.leaves 1 inv.fac.whose 2 expansions add to bilateral series;in char.2 sum.over bijections gives det.
Stabilization:mode cutoff,coeffwise.Between fix.states 1 reordered blk.=fin.Laurent poly.(deletion modes input,insertion out.);prod.prescr.power fixes interm.eng.->fin.states;partial mtch.unmatched blk.fin.Laurent,prescr.rem.w-exp.bds.contracted modes(nonz.diff.insertion mode r exp.r-j>=0;z rev.ord.);fix.poly.mult.pres.stabilization->(6),no divergent sums.
Let D(H)=num.of states of eng.<=H (0 for H<0).For nonempty I,J of eng.<=H&out./input alpha,beta of eng.<=E,split into blks.of fix.cardinality&2 energies;extract [z^(-s-1)w^s] in(6)for int.s.For z^(L-a)w^a,1st prod.reaches interm.eng.<=E+h(J)+s-a<=E+H+s,rev.reaches<=E-s-h(J)+a<=E+H-s.Factoring thru interm.state decomposes C_IJ[alpha=beta] acr.(I,alpha)|(J,beta)&(I,beta)|(J,alpha)(extend by 0,C_IJ=0 on unequal sizes)w/ranks<=poly(H+1)D(E+H+-s)(half-int.energies,card.<=2H,0<=a<=2H).
C is invertible over F_2:P_ir=C(i,r)up to max mode obeys(PP^top)_ij=C(i+j,i)via(1+x)^(i+j).Equal-size minor of P vanishes unl.incr.col inds.<=incr.row inds.componentwise(triangularity),so only cols.of eng.<=H enter minors of PP^top.Multilin.expansion grouping distct.interm.inds.(rep.vanish)facs.C into restr.minor mat.&its transpose,unit lower triangular in lex.ord.Applying C^(-1)on I gives 2 eqs.w/o incr.either rank.
Asymptotics:log_2 D(H)~c sqrt H,c=2 sqrt(A)/ln 2,A=int_0^inf ln(1+e^(-x))dx.For λ>0,Z(λ)=prod_{i>=0}(1+e^{-λ(i+1/2)});under wts.e^{-λ h(I)}/Z(λ),occupancies are ind.w/probs.(1+e^{λ(i+1/2)})^(-1)(convergent prod.over fin.subsets).As λ->0+,midpt.Riemann sums give ln Z~A/λ,E h(I)~A/λ^2 (parts:int_0^inf x/(1+e^x)dx=A),Var h(I)=O(λ^(-3))(sum(i+1/2)^2 e^{-λ(i+1/2)};norm.tails bdd.by unit-intvl.sums of quad.*decaying exp.).Upper bd.:λ=sqrt(A/H)in D(H)<=e^{λ H}Z(λ).Lower bd.:λ=sqrt(A/((1-ε)H))(0<ε<1/2)puts prob.1-o(1)on [(1-2ε)H,H] (by var.bd.)->>=(1-o(1))Z(λ)e^{λ(1-2ε)H} states;let ε->0+.Setting H=(nt/c)^2,E=(nu/c)^2,s=floor(n^2 delta/c^2)&restr.D(H)-1,D(E)to largest powers of 2<=them proves factorization(restr.4 term.inds.cannot increase ranks).
In metric obeying(3),place terminals anywhere&centers z_+,w_+ (1st cut),z_-,w_- (2nd).Matrix factorization sends ea.term.arg.to its center via eq.&joins centers by rank wire;dividing(3)by n&taking limit gives
t d(X_+,X_-)+u d(Y_+,Y_-)<=max_{sigma=+-}{t[d(X_+,z_sigma)+d(X_-,w_sigma)]+u[d(Y_sigma,z_sigma)+d(Y_(-sigma),w_sigma)]+sqrt(S+sigma delta)d(z_sigma,w_sigma)}.(7)
## 4.
Normed planes.Open part obeys(7)=>ev.fin.config.transl./scaling,(7)whole plane.Unit x,y,uniq.unit-dual supporting f,g:\|x+hv\|=1+hf(v)+o(h)(maximizers x+hv->f compactness/uniq.;compare2).Supporting exist(§1);uniq.-supp.dirs.dense(quad.perturbation dual ball,unit-norm).
Put A_+-=\|tf+-ug\|_*;claim A_+^2+A_-^2<=2(t^2+u^2).Else A_+-^2<=(t+u)^2<=2S permits -S<delta<S w/A_+- >sqrt(S+-delta)both signs.With unit maximizing dirs.v_+-,terminals x,-x,y,-y&centers eta v_sigma,-eta v_sigma,RHS of(7)/2 is t+u-eta(A_sigma-sqrt(S+sigma delta))+o(eta)<t+u for small eta>0,contrad.
Closed convex hull uniq.supporting=dual unit ball(same supp.fn.dense hence everywhere;outside point str.separated nearest Euclidean pt.,diff.sq.dists.segs.).LHS convex(f,g):ineq.all unit dual;t,u any dual norms,sum/diff.=>parallelogram dual->Euclidean:Q(a)=\|a\|_*^2,(Q(a+b)-Q(a-b))/4 sym.,Q(a)diag.,midpt.-lin.a,hence lin.cont./0;\|x\|=max_{\|f\|_*<=1}f(x)Euclidean primal dual basis.
Sectors.Compl.space,(3),midpts.:cst.-speed rays a,b,cmn.origin,d(a(r),b(r))=cr.Quadrant F(u,v)=[a(u+v),b(u+v)]_{v/(u+v)} sends affine segs.to geodesics,same param.:interpolated image<=cv from a(u+v),<=cu from b(u+v)by(5),sum=dist.->uniq.Cont.(5)/cst.speed incl.0.
Dists.of F come from a seminorm:for interior p let N_p(w)=cst.speed along p+tw;for interior q=(1-s)p+sz(0<s<1,z interior),comparing interpolations from p+tw/(1-s)&p to z for small t gives N_q(w)<=N_p(w),swap->eq.Homog.&tri.ineq.on small segs.give cmn.seminorm&seg.assertion gives all dists.,extending to boundary by cont.Rank 2 obeys(7)on open part of its plane->Euclidean;rank<=1 Euclidean aft.quotienting.Hence sector dists.obey ord.cosine formula.
Midpoints.For any x,y,z&o=[x,y]_{1/2} we prove
d(z,x)^2+d(z,y)^2>=2d(z,o)^2+(1/2)d(x,y)^2.(8)
Use 3 segs.from o on [0,1];view at r/j w/dists.*j (rat.r>=0 exist for large ints.j)&adjoin countably many iterated midpt.lbls.(ea.fix.lbl.at bdd.dist.from origin by(5)).Diag.subseq.converges all pair dists.;by(3)&compl.arg.aft.(5),limit extends to compl.space w/(3)&uniq.segs.Orig.3 lines extend to rays by cont.;ea.pair has lin.sep.at equal params.since d(a(s),b(s))/s is nondec.in s>0 by(5)->limit at 0;at param 1 limiting dists.<=orig.endpt.dists.
Let A=d(x,o)=d(y,o),B=d(z,o)(pos.,0 cases immediate).First 2 limiting rays are opp.on 1 line;sector cosines u,v w/3rd ray.Comparing 1st 2 at T via 3rd at 1 gives 2TA<=sqrt((TA)^2+B^2-2TABu)+sqrt((TA)^2+B^2-2TABv);subtr.2TA&let T->inf->u+v<=0->sum of sq.limiting dists.to 3rd ray at 1>=2A^2+2B^2->(8).Bisection on subsegs.&continuity give for all s in [0,1]
d(z,[x,y]_s)^2<=(1-s)d(z,x)^2+s d(z,y)^2-s(1-s)d(x,y)^2.(9)
RHS is quad.whose midpt.correction on any subintvl.is exct.(8).
## 5.
Extend wire formalism to all-format F_2 arrs.,bin.logs.For x=(x_1,...,x_k)in metric space Y set J_Y(x)=inf_{z in Y}sum_{i=1}^k d(z,x_i);we turn this into lower bd.on sup.cost for bin.k-index truth arrs.(chosen separ.per tuple in tensor prod.).
### 5.1.
Tensor=fin.arr.w/1 loc.vec.space/site(multi-legs grouped by tensor prod.,unlisted site dim.1).Local image applies 1 lin.map/site.Price P on nonz.tensors is nonneg.,additive on tensor prods.,nonincreasing under loc.images w/nonz.out.,and for nonz.sums obeys
P(sum_j T_j)<=λ log sum_j 2^{P(T_j)/λ} (10)
for fix.0<λ<inf(ignoring 0 summands).Local basis changes harmless;scalar unit&nonz.prod.vecs.have price 0.Site dist.=price of bin.wire(pseudometric by wire concat.).For int.a>=0,leg of dim.<=2^a moves u->v at price incr.<=a d(u,v)(wire+loc.maps,zero-pad unused alphabet;rev.bd.too).Coincident sites are grouped;separating formal lbls.gives same vals.when mutual dists.=0 (both-dir.transp.bd.).
Every fin.admiss.wire tbl.d of §1 extends to price w/λ=1:fix fin.list of nonz.tensors incl.bin.wires on all distct.pairs.In §1 dual claim,use tensor multips.as dmns.&compl.graph wires priced d as supplies(impl.=ord.sum of loc.images of wire prods.).G,g,Q stay valid(monotonicity:project unwanted fac.onto nonz.ent.;finiteness w/fix.cost/coord.:prepare tensor at 1 site&deliver legs;subadd.,rounding error&limit unch.).For exct.ident.of list-tensor prods.,(2)stays valid(impl.prods.w/wires,compose loc.maps termwise)->exposed supp.yields nonneg.vec.obeying(10)(formal prod.price=dot prod.w/multips.).At supp.dir.1 on bin.wires,0 elsewhere,g=sum d (direct sup.&old admiss.bd.on powers),so wire ents.attain exct.d;loc.restrs.give monotonicity;both-dir.idents.betw.listed tensor&its prod.presentation give additivity whenever all facs.listed.
Use fin.site supports(pad others by trivial legs).Countably many fin.formats&F_2 tensors on countable sites;exhausting by fin.lists&taking diag.convergent subseq.gives simultaneous prices(ea.coord.bdd.by transp.from own site;ea.relation uses fin.many coords.&passes to limit),also on countable tbls.w/ev.fin.subtable admiss.Apply to countable midpt.ext.bef.compl.&extend to compl.by limits of fin.many leg locations(ind.of approx.by transp.bd.;identified points use same approx.location acr.relation);axioms persist.
Thus test spaces may be compl.midpt.spaces w/λ=1 price P on all fin.placements(covering ev.fin.admiss.wire tbl.).Other scales:on fin.conn.list w/spanning tree of len L>0,(10)holds w/λ=L regardless of init.scale.Expand n cps.,group by multips.n_j,send word sel.over tree at cost<=L ceil(log(n!/prod n_j!));1 prod.prod_j T_j^{otimes n_j}+loc.perms.rejecting invalid sels.gives exct.group sum.Orig.(10)adds o(n)for poly.many groups;sum n_j P(T_j)+L log(n!/prod n_j!)<=nL log sum 2^{P(T_j)/L} (multinomial);divide by n.Any pos.upper bd.replaces L (incl.L=0);(3)holds at ev.scale;exct.L=0 makes all list prices 0 by transp.
### 5.2.
Fix fin.old site list w/price P at scale λ>0.For nonz.enlarged tensor T (old+new site o),set B(T)=sup_{n>=1,l}(1/n)P(l(T^{otimes n}))over all fn.als l on joint new-site leg(0 outs.omitted).Indep.closure keeps sup unch.restr.n to multiples of any fix.pos.int.Every ext.price>=B(T);we prove eq.attained.
On fin.list of nonz.enlarged T_i (incl.T)&nonneg.rat.x_i w/d x_i int.,set b(x)=B(bigotimes_i T_i^{otimes d x_i})/d.Homog.on powers(multiples obs.)&superadditivity(ind.closures on cmn.multiples)hold.Adding 1 T_i raises B by [0,m_i],m_i=λ log prod_v dim(T_i)_v (lower:isolate nonz.coord.at all sites;upper:expand added cps.in coords.,leaving closure of others*prod.vecs.,(10)charges<=m_i/cp.).Thus b is Lipschitz&extends to nonneg.orthant as homog.concave fn.
At str.pos.rat.x,pick lin.majorant u*y>=b(y)w/u*x=b(x):apply §1 sublin.ext.to m*y_- - b(y_+)(subadd.:for c=y_++z_+-(y+z)_+=y_-+z_- - (y+z)_-,b((y+z)_+)>=b(y_+)+b(z_+)-m*c)&negate supporting minorant at x->u.Testing small +- increments gives same indiv.bds.on u_i.Old tensor gets exct.old price(passes untouched thru closures).Local image T_i->T_j gives u_i>=u_j (replace small rat.cps.of T_j by T_i,b nondec.;new-site loc.map absorbed into l).Prod.idents.give eq.of coord.sums(both repls.).
For T_i=sum_j T_j,expand n sigma cps.of T_i in nx(0<sigma<=x_i rat.,n cmn.multiples):under any closure,term w/counts a_j has price<=n u*x-n sigma u_i+sum_j a_j u_j (majorant);(10)on old sites over word expansion gives<=n u*x-n sigma u_i+n sigma λ log sum_j 2^{u_j/λ};sup/n is b(x)=u*x,so u obeys(10).Letting x->e_T&taking convergent subseq.gives relations&u_T=B(T);exhaust fin.lists(§5.1)for scale-λ ext.
Apply to T=1 bin.wire from ea.of k spec.old x_i to o:t-cp.closures are all bin.k-leg arrs.of dim.2^t (even w/coincident sites).Put R_t(P,x)=max_{A!=0}P(A;x)/t;R(P,x)=sup_{t>=1}R_t(P,x).This adjoins o w/sum_i d(o,x_i)=R(P,x)pres.all old prices;ev.old z gives R(P,x)<=sum_i d(z,x_i)(deliver all legs from z).
### 5.3.
For fix.k&ε>0,for all large enough ints.t,all test spaces&k-tuples,
R_t(P,x)>=(1-ε)J_Y(x).(11)
Threshold need not be comp.Compactness proof(only 0<ε<1&pos.tuple diam.needed,o/w immediate):suppose counterexamples t_j->inf.Scale ea.metric&price by 1/diam(possibly varying scales).Form countable list of orig.k lbls.&all fin.midpt.recipes:all dists.<=1 (joint convexity);restrict prices to formal lbls.(group coincident legs),unif.bdd.per tensor by transp.Diag.subseq.gives limiting dists.&P_*.On ev.fin.sublist price axioms hold at fin.pos.scale(e.g.site count,§5.1 tree estimate,avoiding unif.bds.on orig.scales)&(3)passes to ev.fix.config.Let Z=compl.of metric quotient of recipe list w/midpt.op via(4)(§4 sq.convexity holds).Since fix.recipes give candidate centers&are dense in Z,limsup_j J_{Y_j}(x_j)<=J_Z(x_*)(norm.).
Claim R(P_*,x_*)>=J_Z(x_*):apply §5.2 on ea.init.fin.sublist containing orig.tuple,adding o at sum R(P_*,x_*)(uses only orig.lbls.);extend ea.fin.tbl.to all fin.midpt.recipes incl.o ((10)at fin.scale->(1)aft.dividing by scale->§§1-2 midpt.constr.->rescale).Diag.subseq.converges all dists.(bdd.by sum+1&joint convexity).Limiting tbl.obeys(3)(homog.&closed);quotient&compl.gives compl.midpt.space w/sq.convexity containing Z&o.Embedded Z is closed&geodesically convex(prescr.midpts.,uniqueness,compl.).Project o to nearest p in Z (minimizing seq.Cauchy by(8));(9)on [p,w]_s w/minimality,/s,s->0+ gives d(o,w)^2>=d(o,p)^2+d(p,w)^2,so J_Z(x_*)<=sum_i d(p,x_{*,i})<=R(P_*,x_*).
Finally,for fix.a>=1&nonz.2^a-cubical A,pad floor(t_j/a)cps.to loc.dim.2^{t_j} (loc.left inv.):additivity&convergence give liminf_j R_{t_j}(P_j,x_j)>=P_*(A;x_*)/a.Taking sup over A,a contradicts failures since J_Z(x_*)>=1 (diam.=1).
## 6.
Work in any compl.metric space w/midpts.obeying(5)&(9)(equiv.midpt.versions+bisection).For fin.random X,barycen.b=bar X minimizes E d^2(X,b)=v(X)(minimizing seq.Cauchy&uniq.by(8)).Testing minimality along [b,z]_s in(9),/s,s->0+ gives E d^2(X,z)>=v(X)+d^2(b,z),hence 2v(X)<=E d^2(X,X')(ind.cp.X').
### C
Cone=such space w/tip 0,norm \|U\|=d(0,U),dilations tU(t>=0)composing multiplicatively(1U=U,0U=0)&prod.K(U,V)=(\|U\|^2+\|V\|^2-d^2(U,V))/2 homog.separ.in ea.arg.Thus \|tU\|=t\|U\|,|K(U,V)|<=\|U\|\|V\| (tri.ineq.)&|K(U,Z)-K(U,V)-K(W,Z)+K(W,V)|<=d(U,W)d(Z,V):sq.midpt.bd.at midpt.of U,V tested at W,Z+tri.ineq.betw.W,Z gives d^2(U,V)+d^2(W,Z)<=d^2(U,W)+d^2(V,Z)+d^2(U,Z)+d^2(V,W);swapping V,Z gives abs.diff.<=(d^2(U,W)+d^2(Z,V))/2;subdividing UW,ZV into n,m equal parts&sum.(telescoping),n/m->d(U,W)/d(Z,V)(0 dists.immediate).In partic.K(U,*)is \|U\|-Lipschitz.
For b=bar X in cone,minimizing on ray tb gives E K(X,b)=\|b\|^2;v(X)=E\|X\|^2-\|b\|^2;E K(X,Z)<=K(b,Z)(var.ineq.),so tip centr.iff E K(X,Z)<=0 for all Z.For M=[U,V]_{1/2} (minimizes 2-pt.avg.by tri.ineq.),\|M\|^2=(\|U\|^2+\|V\|^2)/2-d^2(U,V)/4&bisection makes(9)eq.at z=0.With U oplus V=2M,\|U oplus V\|^2=\|U\|^2+\|V\|^2+2K(U,V);K(U oplus V,Z)>=K(U,Z)+K(V,Z).
### T
At b use reps.U=(u,a),a>=0,U_s=[b,u]_{as} (small s>0).d_0(U,V)=lim_{s->0+}d(U_s,V_s)/s exists(ratio nondec.in s by(5));quotient dist.0&compl.Multiplying a by t>=0 scales dists.by t;tip has a=0;log_b u=(u,1)contracts dists.&pres.dists.from b.For p,q!=b,compar.cosine(d^2(b,p)+d^2(b,q)-d^2(p,q))/(2d(b,p)d(b,q))is nondec.as either approaches b along its seg.(by(9)),so limit is ind.of pos.rel.speeds->sep.homog.of K (extended by cont.incl.0).
For 2 reps.set m_s=[U_s,V_s]_{1/2},Z(s)=(m_s,1/s).For 0<t<s,(5)bds.dists.from Z(s)_t to U_t,V_t by t d(U_s,V_s)/(2s),so midpt.ineq.gives d_0(Z(s),Z(t))^2<=d^2(Z(s)_t,m_t)/t^2<=(1/4)(d^2(U_s,V_s)/s^2-d^2(U_t,V_t)/t^2);lim Z(s)is midpt.(endpt.dist.bds.).Testing orig.midpt.ineqs.at s,/s,limit gives both ineqs.(dist.to moving midpt./s bds.d_0 above;RHS fix.-rep dists.converge);joint convexity extends midpts.to compl.->req.cone.
If b=bar X,log_b X is tip-cent.:[b,X]_s keeps barycen.b (RMS dist.to any pt.>=sqrt(v(X))-(1-s)sqrt(v(X)));apply var.ineq.at U_s,/s^2,limit&dens.Also for any base b,x=bar Y=>E K(log_b x,log_b Y)>=\|log_b x\|^2 (contr.&orig.var.ineq.at b).
### P
In cone take unit e,t>0,k=K(X,e).For P_s=[te,X]_s,sq.radius ident.&d(te,P_s)=s d(te,X)give K(P_s,e)=t+s(k-t),so d^2(P_s,(t+-s)e)=s^2(d^2(te,X)+1 mp 2(k-t)).In tangent cone at te,outward/inward radial units E,-E have prods.k-t,t-k against log_{te}X;homog.&compl.make their prods.opp.against ev.pt.
K(*,E)is additive under oplus(using -E too).For signed radial multiple A,(V oplus A)oplus(-A)has norm \|V\|&prod.>=\|V\|^2 w/V,so=V;prod.ineq.on inv.gives exct.additivity against ev.test when adding A.Subtr.K(V,E)E yields perp.comp.in closed convex cone E^perp={Z:K(Z,E)=0};pair prods.split into real-coord.prods.+perp.prods.
Write log_{te}X_i=(k_i-t,U_i),k_i=K(X_i,e):norm pres.&dist.contr.give \|U_i\|^2=\|X_i\|^2-k_i^2;K(U_i,U_j)>=K(X_i,X_j)-k_i k_j.If te is barycen.under probs.p'_i,logs are cent.so U_i are tip-cent.at p' (test perp.dirs.)&sum p'_i k_i=t.
### S
Let D be self-adjoint in<u,v>_mu=sum_i mu_i u_i v_i on fin.index set w/mu_i>0,D_ij>=0 (i!=j).Call probs.p admiss.(0 probs.allowed)if sum p_i k_i=0=> <k,Dk>_mu<=0.For nonempty fin.family of admiss.probs.,take sup of J(X)=sum_{i,j}mu_i D_ij K(X_i,X_j)over sum_i mu_i\|X_i\|^2=1&all cones&lists tip-cent.for some family member.If>0,sup is attained&ev.maximizer is cent.for all member.
Proof:sup fin.(norm bds.).Take maximizing seq.cent.at 1 fix.member(subseq.);form all countably many midpt.&nonneg.rat.dilation exprs.from tip&list(unif.bdd.radii).Diag.subseq.converges all pair dists.;quotient&compl.;midpts.&rat.dilations descend&extend by cont.w/metric ineqs.&idents.;real dilations via d(sV,tV)=|s-t|\|V\|;centering passes on exprs.&dens.->limiting cone&list attain sup.
If<k,Dk>_mu>0,ev.admiss.p pairs w/k w/same strict sign:v=|k| gives<v,Dv>_mu>0 (off-diag.>=0);choose sign of k w/<v,Dk>_mu>=0;seg.from v to signed k has str.pos.form;ev.admiss.p pairs>0 w/v&cannot vanish on seg.
Suppose maximizer cent.at p has nonz.barycen.te at another member p'.Then sum p_i k_i<=0<sum p'_i k_i,so<k,Dk>_mu<=0.Perp.proj.gives U cent.at p' w/J(U)>=J(X)-<k,Dk>_mu>=J(X)>0 (diag.ents.give eq.),while weighted sq.norm drops str.;rescaling contradicts max.
Let pos.max be λ.If a centr.law omits i,varying X_i freely pres.centr.,so J-λ sum_j mu_j\|X_j\|^2 is maximal there(homog.).When λ>D_ii,for all V,λ K(X_i,V)>=sum_j D_ij K(X_j,V)(eq.at V=X_i):X_i maximizes 2 sum_{j!=i}D_ij K(X_j,V)-(λ-D_ii)\|V\|^2,so for b_i=sum_{j!=i}D_ij>0,X_i is nbr.barycen.(probs.D_ij/b_i)radially scaled by b_i/(λ-D_ii)(apply barycen.prod.idents.);if b_i=0 it is tip.
## 7.
### Ops
At a fixed marker use walks.md §6 law p. Choose a uniform slot, length law pi, then n+1 fair bits (end, turns) for short n<=K=16. Split tail mass p_*=1-sum_{n=1}^16 pi_n equally over eight indices. Bar averages over independent frame f including masks, s multiplies by signs, sigma denotes within-slot sign correlation.
In real L^2(p),let G,H resample in same,resp.unif.other slot;T=sGs,R=sHs,T_0=Tbar,Rbar=0.Thus G^2=G,GH=HG=H,H^2=(G+H)/2,likewise for T,R,with zero cross-prods.by balance.Put
(M_1,M_2,M_3,M_4)=(G+T,G-T,H+R,H-R).
These are sym.Markov kernels.All same-slot dens.below are rel.to G.Use exct.decimals
beta=.01157350293;chi=.07192891653;rho=1-beta;g=2/3;a=rho-g,
C=.1112421738,D=.56039009474,z=.01164884364,rp=.35162827684,nu=.99752697991;
tau=(1.00384478625,.9829385006,1.01584079069,.96776072225);
sc=(.99907417269,.9956067054,.99351334571,.99231272951,.99151458185,.99091644298,.99045447579,.98939853928,.98959785246,.98977214828).
Use groups 1,...,15 (15 for lens above fourteen),row&column lens n,m,slot cols.d,b.Tag word i by its 1st l_n col.increments out of slot(bits 0,1 for increments 1,2,high bit 1st),with wds.(1,2,3,3,3,3,3,2,1,0,0,0,0,0,0)by group(W_n=2^{l_n},58 states/col.,e=174 tot.).At fix.len in ev.frame tags alpha_i are unif.with signs balanced w/i ea.(two 1st ends per col.string).
Specify sym.tbls.Delta,J_d (write J_d also for its ents).Use lower triangles w/diag.in row ord.on(len,tag),lex.,per col.0,1,2.Outside stated ranges use zero.data/data24/int16:signed big-endian int32/int24/int16 (data24:cc,sk,ray,pulse;int32:psi,theta,fs,dirF;int16:codes diffs.cum.summed,arc0,c12,c34,ray2,fshi,skhi,cc6,cc8).Every int tbl.(all but flip)is byte-plane transposed(datap);tbls.are concatenated,raw-LZMA2 compressed&base-93 encoded as one string(14161 chars),split by stored lengths("LZMA2" below).
* Delta^d on spec.pairs S={(n,m):1<=n,m<=14,n+m<=15}:4245 sym.ents split into cc(n,m<=5,1395 ents,1e-7 units,data24),cc6 (6<=max(n,m)<=7,1848 ents,5e-6 units [2e5 grid],int16),cc8 (8<=n<=14,1<=m<=15-n,1002 ents,exception:lex.(d,n,m,tag_n,tag_m),1e-5 units [1e5 grid],int16);zero outside S.
* Walks spec.pairs are S&read same Delta^d;pairs w/n+m>=16 are non-spec.(Delta^d=0,xi=chi,f=0),so walks pair operator is P-xi G everywhere.
* J_d thru four:pulse in 1e-8 units by datap(513 ents,per col.lower tri.over rows(n,p),n<=4,p>=1),completing tag-zero ents by zero row&column means at ea.len pair.
Use billionths for psi,theta. Set psi_1 for zero pi mean. From theta in (color,group,tag) order subtract group means. Thus phi_j=psi_m+theta_bj has zero p-mean and bar(theta_bj)=0 per word. With density multipliers put
P=J_d M_2+aG+gH-(a-chi+Delta^d)T-gR;Cc=(C+phi_j)M_1+(D+2phi_j)M_3.
Write r_di=sum_mpi_mE_{alpha_j|m}Delta^d_ij,r'=sym(r_di),b'=sym((2rho-chi+r_di)phi_j),sym avg.with transpose(swap(d,i)&(b,j)).Then
Lc=P+sym((rho I-P)Cc)=J_d M_2+sum_j u_j M_j+tT+lR,
;t=Cr'-Delta^d+b';l=Dr'+2b'.
Indeed(J_d M_2)Cc=0 by centr.and tag balance,Delta^d T kills slot csts.,and left mult.by it scales rows of T,R by r_di.Also rho I-P kills phi_j(G+2H)(cst.down columns)&scales rows of phi_j(T+2R)by 2rho-chi+r_di by balance.The base algebra gives
u_1=rho C+chi(1-C)/2;u_2=a+gC-gD/2-u_1,
;u_3=(rho-chi/2)D;u_4=g-gC+gD/2-u_3.
Write W=sum u_jtau_j M_j,X'=sum(u_jtau_j^2+ε_j)M_j,with 10^11epsilon=(5,5,5,5).Using coeffs.in ord.G,H,T,R,put
s_0=2(W_G+W_H)/rho-1;e=(X'_G+X'_H)/s_0-rho;h=X'_T/s_0;b_*=h/rho^2.
For pairs 12,34 write u,u' for their u_i and v,v' for their tau_i. Use (b_0,j)=(t/2,J_d),(l/2,0) respectively. Put m_0=u+u', c=(uv+u'v')/m_0, g_0=(v-v')/m_0,
 U_+=u+b_0, U_-=u'-b_0+j, D_0=m_0 j_0^2/(m_0+j).
For states x,y in lex (color,group,tag) order form scores s_12 (symmetric), s_34 (ordered). Divide raw scores by class RMS, add contrast, divide by new class RMS. Use the final normalized score as j_0 including its sign. Fix ordered groups r,s for each class.
* 12, r,s<=3. Use 105 arc0 triples in lower triangle order, component d at shared color. Class fixes exact common tag prefix length, averaging over colors and ordered tag pairs.
* Other 12. Fix tags, average over colors. Raw (-1)^a uses bit a at d*1711+p*(115-p)//2+q of little-endian flip (642 bytes, zero for previous case), 0<=p<=q<58 sorted within-color state indices.
* 34. Raw ray[x]+ray[y]+ray2[x]-ray2[y] in state order (ray units 1, ray2 units 1000). Fix color difference mod 3 and average over cyclic rotations and independent uniform tags.
Contrast uses c12,c34 in 1e-4 units in lex order (min(r,8),min(s,8),b), sorting the first two for 12 only (72,128 entries). Sum coefficients times ((1,-1,0)/sqrt2,(1,1,-2)/sqrt6)_b over b=0,1 at first color.
For fixed words fair swaps (Corr.) give uniform colors given tags, uniform pairs within each prefix class through three and independent tags across slots given colors. Thus bar((m_0+j)D_0)=m_0.
certify starts from exact decimals and grids, encloses mm scores including roots by outward intervals and checks nonzero signs, positive denominators and U_+-. Gaussian solves use float trials, interval residuals (gamma_n rounding bounds) times inverse norm bounds from row dominance or ||Y||/(1-||I-YA||) for approximate inverse Y. Widths propagate through products, class averages, solves and margins tested at lower endpoints. Grid margins and abar-nu also use fractions. Put
 w=sgn(j_0)g_0 sqrt(D_0uu'U_+U_-);W_+-=cU_+-+- w;X_+-=c^2U_+-+-2cw+g_0^2D_0uu'U_mp+5e-11.
Then U_+- X_+--W_+-^2>0 is checked on intvl.lower endpt above floor 1.0e-12 (pair_det below).Exact grid chks.:special_f=(chi-max_S Delta^d)/2=3.08265e-7,min_S(chi-Delta^d)=6.1653e-7(Delta on 1e-7 grid,|Delta^d|<=.0996226),assrt.above floors 2e-7,6e-7.W sum changes by cj,X sum in frame mean by c^2jbar(var.term unch.in mean).Put r_T,r_R=4(W_+-uv)-2cj resp.,b_T=X_+-X_- -uv^2+u'v'^2 for 12.Below c denotes 12 val.Weighted kernel sums give Lc for U and
 W'=W+cJ_d G+(r_T T+r_R R)/2;bar(X'')=bar(X')+bar(D_f);D_f=b_T T+c^2J_d G
for W and averaged X by cross-slot sign independence. Tag balance and centering preserve row sums (X'' after averaging on frame-independent lists). Use actual lengths for correlations and Haar modes. Set
F(i,j)=sum_{k=0}^{min(n,m)} f_nm,k{1}_{i_{1:k}=j_{1:k}}(-1)^{i_(k+1)+j_(k+1)},
zero on the tail. Classes 0,1,t+2 (opposite ends, full overlap, divergence after t turns) give -f_0, sum f_k, sum_{k<=t}f_k-f_(t+1). Use lex (n,m,k), 0<=k<=m. Mirror fs,fshi for F. For F' also add sk,skhi and subtract their transposes.
* fs,sk in 1e-9 units, 1<=m<=n<=8 (strict m<n for sk), 156,112 entries.
* fshi,skhi in 1e-8 units, 9<=n<=12 and 2<=m<=4 (1<=m<=4 for skhi), 48,56 entries.
Also add dirF (1e-9 units, k=0,1 then m=8,...,15 within each k) to both (1,m),(m,1) for F, twice to (m,1) only for F'. Thus F'-F is skew. Both kill length functions by averaging bit k+1.
### C
Write x_M,w_M,y_M for E_p,f sum_j M(i,j)K(*,*)on pairs(X_i,X_j),(X_i,Y_fj),(Y_fi,Y_fj),resp.For lists in compl.cone of §6 w/X tip-cent.under p,put B=zG+hT_0+F.We claim
J=2rho w_I-(rho+e)x_I+x_B-rho y_I+y_P<=0.(12)
Define
E=(rho+e)I-hT_0-F;A=(X'_G-s_0 z)/(rho+e-z);A_H=X'_H/(rho+e-z),
N_0=bar(D_f)-s_0 F', U_c=N_0 E^(-1), U=AG+A_H H+U_c+(d_ppsi_n-psi_m)(G+2H),
 Q_f=W'+W'^*-rho(U+Cc).
Ordered 34 makes r_R asymmetric. certify symmetrizes aQ before forming off-diagonal Ax.
Here d_p=(rho+e)/(rho+e-z).In partic.U_c kills slot csts.in both dirs.,and U((rho+e)I-B)=bar(X'')-s_0 B-s_0(F'-F)+(rho+e)(psi_n-psi_m)(G+2H):B acts on csts.by z&on psi by zero.Set q=2W-rho(A+C,A_H+D,C,D)in base coords.(start at 0).Put d_0=max|Delta^d_ij|,f_*=max_nm sum_k|f_nm,k|.The script chks.
0<chi<.1;.27<a;|J_d|<.07;d_0<.1;Delta^d<chi;C+D<1,
and,wrt.p_psi=max(|psi|,|phi|),chks.p_psi<min(C,D/2),C+D+3p_psi<1&positivity of u_j,tau_j,A,A_H,C,D,s_0,e,h,z,rhobeta+e-z,and
z+hsigma+F>0;z+h+f_*<min(rho+e,3h);
min(A-d_*,A_H/2)>(1+d_p)p_psi;|A-A_H/2|+d_*+3(1+d_p)p_psi<s_0,
q_1n-2rhotheta_bj>|k_R|;d_*=max|U_c| (all short pairs/classes,long-long;below),
where q_0n=q_0-rho d_ppsi_n,q_1n=q_1-2rho d_ppsi_n.Thus
Q_f=(q_0n+2cJ_d)G+q_1nH+k_T T+k_R R-rho U_c-rhotheta_bj(G+2H);
k_T=q_2+r_T-rhophi_j;k_R=q_3+sym(r_R)-2rhophi_j.
Thus U>=0 by the d_* bound (see F), Cc>=0 by p_psi. For s=s_i s_j, P has densities chi-Delta^d or 2a+2J_d-chi+Delta^d within slot for s=1,-1, both positive, and g(1-s)>=0 across slots. B has density z+h sigma+F>0 (tail uses z>h/7), so norm<=row mass z by symmetry. Thus E>0, equal to (rho+e)I-B on H_0=ker G and (rho+e)I on slot constants.
For short overlaps let sigma_d condition sign correlation on color d and both tags. For each possible pair there use b=k_T sigma_d if |sigma_d|=1, else -|k_T|. Use -|k_T| also for every pair involving the tail, in both orders. With table groups capped at 15, certify checks
 (rho+e)(q_0n+2cJ_d+b-rhotheta_dj-rho U_c(n,m,class))>2e-8.
This and the q_1n test give Q_f>=0.
### Corr.
Keep formal paths even at repeated endpoints. Merge tail copies only within (slot,index,endpoint list over frames), finite by finiteness of frames and endpoints. Balanced copies give both arm marginals. Reversing turns and inactive-slot rank maps inverts frame transport. No independence of lists is used.

Fix f. Map i to x=(slot color,group,tag). States have mass w_x/3, w_x=group mass/W_group. Matrices act by sum_y M_xy w_y h_y, so * transposes densities. Put Dh(i)=h_x, Sh(i)=s_i h_x. At fixed slot and short length each end and increment string traces one path. The two ends at fixed string have opposite signs. Tail masks balance too. Hence
 D^*D=S^*S=I, D^*S=0, GS=0.
D^* averages on fibers, S^* first multiplies by s. Thus DMD^*, SMS^* have p-densities 3M_xy, 3s_i s_j M_xy. Slot constants lie in ran D.

On like/unlike color blocks take J,L_s,K_s respectively
 (J_d,0), (a-chi+Delta^d+J_d,g/2), (k_T,k_R/2).
By symmetry and absolute weighted row sums of L_s,J below rho-1e-4,rho/21 (L_s positive entrywise), A_s=rho I+L_s and A_d=rho I-J are positive. J kills group/color constants by tag centering. On H_0
 P_f=DJD^*-SL_s S^*,
 N_f=(rho I-P_f)^(-1)=(I+DT_d D^*-SVS^*)/rho,
 T_d=A_d^(-1)J, V=A_s^(-1)L_s.
Multiply using the isometries. This includes signed constants and gives I/rho on the orthogonal remainder. For K_f=k_T T+k_R R+2cJ_d G=S K_s S^*+2c DJD^* we get
 K_f N_f=S K_s A_s^(-1) S^*+2c D T_d D^*,
 K_f N_f K_f^*=S K_s A_s^(-1)K_s^* S^*+4c^2 D J T_d D^*.
certify solves A_s against L_s,K_s^t (Bm,Bn) by color, subtracting g/2 times the other two weighted solution sums from each RHS. Taking weighted sums gives system Bj. B5 gives T_d densities.

Average only after these products. Across slots signed terms vanish given colors and tags by independent end bits or masks. Unsigned corrections are color diagonal. Within slot write [M],[M sigma_d] for means of M_xy,M_xy s_i s_j relative to G, using uniform color and joint tags.
By walks §6 distinct formal turn vertices use distinct reduced prefixes of length <=17, hence independent fair swaps given color. Let L(k) be independent uniform increment strings conditioned to agree through k turns. Opposite ends give L(0) weighted for signs by -omega_i omega_j. Same end gives weight omega_i omega_j with L(min(n,m)) at full overlap or 2L(t)-L(t+1) at divergence after t (next increments under L(t) differ half the time, later swaps independent). Tag marginals give ch, signed ones cg. On any tail argument J,T_d vanish. Masks give zero correlation with short signs, 1 on equal indices and -1/7 otherwise by balance.
### Adm.
The scalar matrix of (12) with unit layer masses is
 Dc=((B-(rho+e)I,rho Av),(rho Av^*,P_f-rho I)),
Av averaging frames. On global and centered slot constants with frame-constant Y it is respectively
 ((z-rho-e,rho),(rho,0 or -1)),
since P_f acts by rho or rho-1. Frame fluctuations get 0 or -1. The first block has one positive direction, the second is negative definite by rho beta+e-z>0. On H_0 eliminating the negative Y block leaves -B_* with
 B_*=E-rho^2 bar N_f=eI+[v_d sigma_d-rho T_d]G-F,
 v_d=rho V_dd-h,
dd denoting diagonal color blocks. F proves B_*>0 below. Thus Dc has positive index one and either layer law is admissible by zeroing its global coordinate.

Test (0,Q_f^*delta_i), delta_i unit mass density. Frame-independent mass q_0n+q_1n kills the nullspace (global Y fluctuations). Positive inverse form suffices since modulo that kernel the inverse image then spans a positive line, leaving its Dc-orthogonal hyperplane nonpositive. Normalization preserves this.
Omit -rho theta_bj(G+2H) first. Global and centered slot squared norms are (q_0n+q_1n)^2 and 2(q_0n-q_1n/2)^2=2(q_0-q_1/2)^2. Inverting the two blocks gives
 3C_+(n)=(rho+e-z)((q_0n+q_1n)^2/rho^2-2(q_0-q_1/2)^2/(rho beta+e-z)).
The remaining row is that of L_f=K_f+J_0, J_0=-rho U_c. Eliminating Y and then X subtracts the diagonal at i of
 bar(L_f N_f L_f^*)+rho^2 bar(L_f N_f) B_*^(-1) bar(N_f L_f^*)
 =bar(K_f N_f K_f^*)+Z B_*^(-1) Z^*-N_0 E^(-1) N_0^*,
 Z=rho bar(K_f N_f)+J_0 E/rho=[w_d sigma_d+2c rho T_d-c^2 J_d]G+s_0 F',
 w_d=rho(K_s A_s^(-1))_dd-b_T.
Indeed rho bar(L_f N_f)=Z-J_0 B_*/rho. Expanding cancels mixed terms using rho^2 bar N_f=E-B_* and J_0 E=-rho N_0. Centered operators here extend by zero on slot constants.

Restore -3rho D theta. Put m_d=sum_{x in d}w_x theta_x, u_x=theta_x-m_d. Then sum_d m_d=0, Dm is a centered slot fluctuation, Du in H_0. Dm, Du and D T_d u have zero frame means by uniform colors and tags, group centering of theta and tag centering of T_d. Thus N_f Du=D(u+T_d u)/rho leaves the Schur cost unchanged. Direct cross terms vanish too since J_0 is fixed and K_f N_f Du=2c D T_d u. Using cost 1 for Dm and dividing all costs by 3 for G densities adds
 tax_ex=rho^2 sum_d m_d^2+rho sum_x w_x u_x(u+T_d u)_x.
Since s_i^2=1, az[r] adds to tax_ex a 1e-19 pad and the uniform mean over 3W_r group-r states of
 (K_s A_s^(-1)K_s^*+4c^2 J T_d)_xx.
### F
On length functions in H_0 (tail as one length), B_*=eI, Z=N_0=0 by sign balance, tag centering and bit averaging. Likewise on fluctuations within each tail index since averaged densities ignore its list. Tail contrasts decouple from short modes, so mixed U_c vanishes. On the seven contrasts T_0 has eigenvalue r=p_*/7 from mass p_*/8 and correlations 1,-1/7. Take v,w,b as color means of v_d,w_d,b_T at (15,15). Thus E=rho+e-hr>0, B_*=e+vr>0 by checks, Z=w T_0, U_c density b sigma/(rho+e-hr). Since T_0 has diagonal density 1, H_long=w^2 r/(e+vr), safely omitting nonnegative credit.

At short length n take the orthonormal contrasts
 h_nku=sqrt(2^k/pi_n) 1_{length n,prefix u} (-1)^{bit k+1}
for prefixes u of length 0<=k<=n (end first), spanning by sum_{k=0}^n 2^k=2^(n+1)-1. An overlap density R preserves k,u. For rows n<k or outside u the last sign cancels. Inside, factor out the row sign and subtract first difference at bit k+1 from agreement. With l=min(n,m), b(0)=0, b(k)=k+1 for k>0 the entry is sqrt(pi_n pi_m) R_k(n,m),
 R_k(n,m)=R(n,m,1)/2^(l+1)+sum_{t=k}^{l-1} R(n,m,t+2)/2^(t+2)-R(n,m,b(k))/2^(k+1).
In particular F_k=2^(-k)f_nm,k, likewise F'_k. Thus for n,m=max(1,k),...,16 and Lambda=diag(pi_n), the actual matrices of B_*,Z,E,N_0 are Lambda^(1/2) times respectively
 M_k=e Lambda^(-1)+R_k([v_d sigma_d-rho T_d])-F_k,
 Z_k=R_k([w_d sigma_d+2c rho T_d-c^2 J_d])+s_0 F'_k,
 E_k=(rho+e)Lambda^(-1)-h R_k(sigma)-F_k,
 N_{0,k}=R_k([b_T sigma_d+c^2 J_d])-s_0 F'_k
times Lambda^(1/2) on the right (certify orders lengths decreasingly). Solving E_k Lambda Y_k=N_{0,k}^t gives 2^k Y_k^t as U_c coefficients in the F prefix formula, bounding d_* over all classes with the tail above.

Only one prefix per depth contributes to the diagonal at i, with squared value 2^k/pi_n. Hence the pole cost is
 H_n=sum_{k=0}^n 2^k (Z_k M_k^(-1) Z_k^t)_nn.
The credit is the same formula with N_{0,k},E_k replacing Z_k,M_k. For any trial y (script uses computed Lambda Y_k midpoint products), completing the square gives
 N_{0,k} E_k^(-1) N_{0,k}^t >= N_{0,k} y+y^t N_{0,k}^t-y^t E_k y.
Using these lower bounds in the sum gives c_n with no solve error needed. certify checks M_k,E_k by interval Cholesky (pivots >.002,.1 respectively) and C_+(n)-az[min(n,15)]-H_n+c_n>1e-9 for all short lengths, C_+(15)-az[15]-H_long>1e-4. This proves the row tests given the numerical checks.
### P
Suppose(12)fails.Maximize J at x_I+y_I=1 cent.for either layer or any of norm.rows.By §6 a maximizer of val.λ>0 is cent.for all these laws.In partic.w_{Q_f}<=0 by testing row i at X_i.Both layer diagonals are neg.by dens.bounds(on Y diag.of P is<=(chi+d_0<rho)).Ea.entry can vary pres.other layer's centr.Thus §6 gives for any test point V
(rho+e+λ)K(X_i,V)>=(B K(X_*,V))_i+rho E_f K(Y_fi,V),
(rho+λ)K(Y_fi,V)>=(P K(Y_{f*},V))_i+rho K(X_i,V),
with eq.testing ea.entry at itself.Those equalities give
E_X=(rho+e+λ)x_I-x_B-rho w_I=0,E_Y=(rho+λ)y_I-y_P-rho w_I=0.
Test inst.at X_j,Y_fj w/wts.U^*(i,j),Cc(i,j)resp.,and avg.rows&frames.Using symmetry of prod.and U((rho+e)I-B)above(both skew terms pair to zero w/sym.cone prod.)gives nonneg.
U'=x_{X''}-s_0 x_B+λ x_U-rho w_U;
V'=(rho+λ)y_Cc-y_PCc-rho w_Cc.
On ea.pair of kernel M_j,use X_j d_X^2+U_j d_Y^2>=W_j F_XY by det.bound&four-dist.ineq.of walks.md §5 (both signs by reversal).Here subscripts on wts.refer to three pair-specific coeffs.,not list ents.Sum over four kernels.Dividing sum by two&expanding gives
Rc=(X'_G+X'_H)x_I+rho y_I-2(W_G+W_H)w_I-x_{X''}-y_Lc+w_{W'}+w_{W'^*}>=0 (two orientations;not 2w_{W'}).
Cancel using row sums,y_M=y_{sym(M)} for both M=Cc,PCc by symmetry of prod.,and definitions of Lc,Q_f:
0<=Rc+U'+V'-s_0E_X-E_Y-w_{Q_f}=λ(x_U+y_Cc-s_0x_I-y_I).
But x_G+2x_H<=0 by source centr.Hence x_U<=(|A-A_H/2|+d_*+3(1+d_p)p_psi)x_I&y_Cc<=(C+D+3p_psi)y_I by Cauchy on Markov kernels&dens.bounds.This makes right side neg.,a contrad.
