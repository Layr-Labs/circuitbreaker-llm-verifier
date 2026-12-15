# Fixed finite maps and a repeated compression

Assume the conclusion of walks.md. The task here is to compress a closed network of bit equalities and local factors over the binary field. We use the admissible prices and implementation convention of geometry.md. Each step gives an actual array identity, including the indices needed to sum the terms. At the end we specify the work for describing those terms separately from evaluating their entries. All logarithms are binary.

## 1. General conversion

Take any fixed connected supply graph on at least two sites with positive rational masses \(q_e\), and a fixed list of demanded pairs of positive rational masses \(p_i\). Repeated demands, opposite directions and coincident endpoints are allowed, with separate arguments. Suppose for a fixed \(H\ge0\) and every admissible \(d\) on these sites
\[
                     \sum_i p_i d_i^2\le H\sum_e q_e d_e^2 .      \tag{15}
\]
For any fixed rational \(H'>H\) we claim an exact ordinary sum for every vector \(a\) of integral demand widths in which the total supply width vector \(b\) of each outer term satisfies
\[
             \sum_e b_e^2/q_e\le H'\sum_i a_i^2/p_i+C_0 .       \tag{16}
\]
Here \(C_0\) is fixed, and the outer index consists of just \(1+|E|\) nonnegative integers bounded by a constant times \(1+\max_i a_i\). Admission and the outer subdivision metadata require only polynomial work in \(\log(2+\max_i a_i)\), with all fixed tables allowed. Leaf-dependent payload subdivision is decoded inside the local entry test. Local map entries require polynomial work in \(2+\max_i a_i\). These are finite statements, with no assumption of a uniform procedure to find the initial tables.

For a supply vector write \(\|v\|^2=\sum v_e^2/q_e\) and for prices \(\|l\|_*^2=\sum q_e l_e^2\). Let \(x\ge0\) have \(\sum x_i^2/p_i=1\), and \(l\ge0\) have dual norm one. Apply geometry.md §1 with prices \(l/\sum l\). The dual claim and Cauchy using (15) give
\[
                     (\sum l)g(x)\le\sqrt H .
\]
Here \(x\) is aggregated by adding entries on identical unordered pairs, omitting local demands. A bounded rounding discrepancy for separate packets is handled by a fixed number of extra path bits. For each finite implementation of scalar cost \(F=\log\sum_j2^{l\cdot S_j/\sum l}\), choose a binary prefix code with lengths
\[
                    s_j=\left\lceil F-l\cdot S_j/\sum l\right\rceil.
\]
Indeed \(\sum_j2^{-s_j}\le1\), and sorting lengths increasingly and assigning consecutive dyadic intervals of those sizes gives such a code. Its charged widths \(c_j=S_j+s_j\mathbf1\) satisfy \(l\cdot c_j\le (F+1)\sum l\). No common length across different summands is required.

Choose \(\sqrt H<R_1<R_2<\sqrt{H'}\). **Finite-neighborhood witness.** The limiting cost definition, plus bounded path bits for strict rounding, gives a finite implementation supplying integer widths strictly greater than \(m x_i\) at charged cost less than \(mR_1\) on **every** branch, for some positive integer \(m\): take \(m\) large enough that the geometry §1 cost bound, applied at the (possibly irrational) unit \(x\) and dual unit \(l\), yields integer demand widths \(W_i>mx_i\) with branch charged widths \(c_j\) satisfying \(l\cdot c_j<mR_1\), absorbing the \(+1\) prefix cost and the bounded rounding path bits into the strict slack \(R_1-\sqrt H\). This finite witness works throughout a neighborhood of \((x,l)\), since there are finitely many branches and both margins \(W_i-mx_i>0\) and \(mR_1-l\cdot c_j>0\) are strict and continuous in \((x',l')\). Compactness gives finitely many such witnesses covering the two unit sets. Repeat the witnesses to a common multiple \(M\) of the scales, concatenating prefix codes. For every attainable integer vector \(b^0_i=\lfloor Mx_i\rfloor+1\), retain all witnesses dominating it and pin off excess demand bits. This finite list works for all dual unit prices, with some choice below \(MR_1\) in every direction. Bound every charged branch norm by \(MB_0\) for a fixed \(B_0\).

Concatenate choices adaptively. At accumulated charged widths \(v\ne0\) use price \(l_e=v_e/(q_e\|v\|)\), and at zero use a fixed nonnegative dual unit price. Select the first choice in the fixed list that witnesses the bound in the current price direction (deterministic selection; arbitrary selection does not suffice). For every possible branch increment \(c\),
\[
           \|v+c\|^2\le\|v\|^2+2MR_1\|v\|+M^2B_0^2 .
\]
After \(j\) choices this gives \(\|v\|/M\le jR_1+B_0\sqrt j\). Substitution shows that the next squared bound exceeds the recurrence by \(R_1^2+2(j+1)R_1B_0(\sqrt{j+1}-\sqrt j)\) in normalized units. Choose fixed \(j_0\) giving final norm at most \(j_0MR_2\). Hardwire the resulting finite trees. Each tree sums to the specified \(j_0 b^0\) demands since below any branch the remaining demands are identical, so induction and distributivity apply. Its leaf codes are prefix-free by successive decoding at known nodes, including the unique empty code for a singleton choice.

For actual demands let \(m_a^2=\sum_i a_i^2/p_i\). At zero use the unit with only the all-zero index. Otherwise use the direction \(a/m_a\) and repeat its tree \(\lceil m_a/(j_0 M)\rceil\) times. Pin unneeded bits. The resulting norm is at most \(R_2(m_a+j_0 M)\), giving (16) by completing a square with \(H'>R_2^2\). Take a fixed rational upper bound for the additive constant.

Use the total selector length \(s\) and the total payload widths \((v_e)_e\) as the outer index. For positive demand admit every nonnegative tuple satisfying (16) with \(b_e=s+v_e\). Put the common selector in the first \(s\) bits on each edge. **Selector decoding** at a site does not assume \(s\) known in advance: decode the required number of prefix codes sequentially from one incident edge string; the consumed length is \(s\); then check the other incident selector copies agree on those \(s\) bits, check payload lengths, and verify **all** the totals \(v_e\) at every site. **Pinning convention:** supplied demand positions are identified with actual demand bits in increasing order, separately within each repetition, and excess supplied positions are pinned to zero, identically at both endpoints; local (coincident-endpoint) demands are implemented inside the site. The local test is parameterized by the full demand vector \(a\) (equivalently \(b^0\), the repetition count and the demand lengths), supplied in the iteration by the §8 records; the finite map is a family so parameterized, with polylogarithmic metadata. The graph is connected — essential here, and true in both applications below — so the shared selector is unique for each branch word. Impossible indices, and admitted tuples whose totals do not match the decoded history, contribute zero; each valid history contributes exactly once. Each site now reads the prescribed subdivisions and local table entries. This proves exactness. Integer comparisons after squaring determine the direction floors and repetition count. Locating a slot of the stored templates requires only their fixed ordinals and lengths. Evaluating local entries can scan all selected blocks and verify the selector, using even quadratic bit access times a fixed polynomial in the log of the widths. All fixed local sums in a finite template may be pretabulated.

## 2. A six-site replacement and an arbitrary-size refresh

Use the six sites \(A,B,C,D,M,N\). On supply pairs
\((AC,BC),(AM,BN),(CM,CN),(DM,DN)\)
give the two members respectively the same masses
\[
             (q_1,q_2,q_3,q_4)=\frac{16}{31}
                                  (1/2,1/4,5/6,1).
\]
The four sum to \(4/3\). For demands \(AB,CD\) use masses \(1/3,1\). We verify (15) with \(H=31/16\). Embed the price table as in geometry.md §§1–4 and abbreviate distances by their endpoints. Write \(U=[C,M]_{1/3}, V=[C,N]_{1/3}\). By (9)
\[
      \tfrac12 AC^2+\tfrac14 AM^2
                      \ge\tfrac34 AU^2+\tfrac16 CM^2 ,
\]
and likewise for \(B,N,V\), where \(V=[C,N]_{1/3}\) is on \(CN\), not on \(BN\). The remaining coefficients, after multiplying the masses by \(31/16\), leave \(CM^2+CN^2+DM^2+DN^2\). By (8) at the midpoint of \(MN\) these sum to at least \(CD^2+MN^2\). Finally (5) gives \(AB\le AU+BV+MN/3\), whence
\[
                   AB^2/3\le(25/27)(3(AU^2+BV^2)/4+MN^2)
\]
by Cauchy. Thus §1 gives exactly the six-site replacement with, for example, \(H'=63/32\).

For the second replacement take a degree-four graph of any of the unbounded power-of-two orders \(D\) from walks.md. Use one undirected supply **per directed nonloop arc**. The resulting connected graph has maximum degree at most eight. Give every supply mass one. Give every entry of a \(D\)-by-\(D\) matrix of ordered pair demands mass one, including diagonal entries implemented locally. By the comparison of walks.md, for every admissible price table
\[
                  \sum_{ij}d(i,j)^2\le \frac{\Gamma D}{4}\sum_e d_e^2 .
\]
Fix an integer \(K_*>\Gamma/4\) independent of \(D\). Apply §1 with \(H'=K_*D\). For matrix \(w\) of integer demand widths, each term uses widths \(v_e\) satisfying
\[
                  \sum_e v_e^2\le K_*D\sum_{ij}w_{ij}^2+C_D.       \tag{17}
\]
Two independent copies of this construction realize two matrices with undirected supply degree at most 16. Give every supply edge two opposite arcs, carrying its bits on one, zero on the other. Take \(d_0=64\) and pad the internal degree to \(d_0-1\) in each direction. Indeed the deficits are from 47 to 63, their sum is even, and, for \(D\ge4\), none exceeds half the sum. List deficit stubs consecutively by vertex and pair the two halves in order. Each pair joins distinct vertices and adds two opposite arcs of width zero. One more incoming and outgoing slot per site is reserved for external use. The leading constant \(K_*\) and degree \(d_0\) are independent of the order. All finite tables and additive errors can depend on it.

## 3. Network convention

A base graph has \(d\) incoming and \(d\) outgoing arc slots per vertex, numbered separately. The degree is a power of two, at least four. Parallel arcs are allowed and base loops are forbidden. Over each base \(x\) are positions \((x,g)\) for \(g\) in a common binary vector space. A base arc from \(x\) to \(y\) with displacement \(\tau\) represents all arcs
\[
                         (x,g)\longrightarrow(y,g+\tau).
\]
Each actual arc has its own nonnegative integer bit width and represents equality, regardless of direction. A local factor at each position takes one separate argument per incident arc. A closed value is the sum over labels of the product of all factors. For \(P\) positions, set \(p=1/(Pd)\) and
\[
                    \mathcal L=\sum_f b_f^2/p ,
                 \qquad \sum_f b_f\le\sqrt{\mathcal L},
\]
where \(b_f\) are actual widths. The second assertion is Cauchy since the arc masses sum to one. For concatenation Cauchy also gives
\((\sum b_i)^2/\sum p_i\le\sum b_i^2/p_i\).
For splitting an integer \(b\) into \(l\) nearly equal parts, the sum of squared widths is \(b^2/l+u(l-u)/l\le b^2/l+l/4\), where \(u\) is the remainder and the first \(u\) parts receive the extra bit.

Each substitution rewrites the product of old equalities, on **separate** old endpoint variables \(a_v\) at each old position, in the form
\[
           W((a_v)_v)=\sum_{\iota}\sum_z\prod_{w}
           K_{w,\iota}\big((a_v)_{\pi_\iota(v)=w},z|_w\big).        \tag{18}
\]
Here \(w\) are new positions, \(\iota\) lists the admitted outer indices, and \(z\) consists of one shared string per new arc. Each \(K\) may include extra finite local sums. Multiplying in the original factors and summing \(a_v\) moves every old factor whole to its new position \(\pi_\iota(v)\), exactly once. In particular this does not replicate literal data. An individual outer term is an array before its local maps are grouped. Either of two valid groupings of that array may be selected deterministically without introducing a further summand.

## 4. One step of packing

Reserve lane coordinates so the positions are \((x,U,h,j,g)\) where \(U\in\mathbb F_2^k\), \(h\) ranges over \(d\) binary slot labels, \(j\) is a tag in a binary space of order \(J\), and \(g\) is the remaining lane. Use
\[
 k=\lceil\log_2(2d+2)\rceil,\quad K=2^k d=4d^2,\quad
 Q=3K/4,\quad J=\text{least power of two above }2d((d+1)+(d+1)^2).
\]
Greedily color the base vertices in order with \(2d+1\) colors, possible since there are at most \(2d\) neighbors. Give different colors distinct nonzero vectors \(a_c\) of \(k\) bits. Call a position thick if \(a_{c(x)}\cdot U=1\) and thin otherwise. On an arc the tests at its two endpoints use distinct nonzero linear forms in the same source \(U\), up to a translation. Those forms are independent over the binary field. Thus with \(h,j,g\) specified at either endpoint, each of the four pairs of types occurs \(2^{k-2}\) times on that base arc.

There are \(P'=P/K\) new positions with base \((x,j)\) and lane \(g\). Place the \(K/2\) thick positions of each fixed \(x,j,g\) there. At every outgoing slot, fixed source tag and remaining lane, concatenate the \(K/4\) thick-to-thick wires as a bundle going between the respective packed hosts \(A,B\). The order is common to both ends.

Every other old wire is a \(CD\) demand. Take \(C\) thin, using the source for a thin-to-thin wire. Assign a thin position \((x,U,h,j,g)\) to the outgoing bundle of slot \(h\) at \(x\), source tag \(j+\phi_x\), remaining lane \(g\). The offsets \(\phi_x\) are fixed below. All its occurrences as \(C\) use that bundle. For a fixed bundle the possible \(C\)'s have a fixed slot, tag and remaining lane. Their outgoing demands number \(d\,2^{k-1}=K/2\), and their incoming demands from thick sources number \(d\,2^{k-2}=K/4\). This gives exactly \(Q\) demands. Split the bundle into \(Q\) nearly equal pieces and pair them in order with these \(CD\) demands as the \(AB\) parts of six-site substitutions. Slices may cross old wire boundaries. Both ends use the same intervals.

In layout 1 put each thin position at the \(A\) of its assigned bundle. In layout 2 put it at the \(B\) instead. In either case \(D^*\) denotes the host of the other endpoint \(D\) under this rule, even if \(D\) itself is thin. Each new position hosts exactly \(K\) old positions in either layout. For layout 1 this follows by tag translation. For layout 2 each incoming bundle at that position brings \(2^{k-1}\) thin positions with its assigned source slot, and there are \(d\) such bundles.

Choose the offsets to ensure distinct new bases for \(A,B,D^*\) in both layouts. The old bases of \(A,B\) are distinct. With \(\tau_e^j\) the tag displacement of arc \(e\), put
\[
                   L_x=\{0\}\cup\{\tau_f^j:f\text{ leaves }x\}.
\]
For a \(C\) at \(x\) with tag \(j\), both \(A,B\) have tags in \(j+\phi_x+L_x\). At the other end along any incidence \(e\) with neighbor \(y\), a thick \(D\) has tag \(j+\tau_e^j\), and a thin \(D\) moves to a tag in \(j+\tau_e^j+\phi_y+L_y\). It suffices to impose
\[
               \phi_x\notin\tau_e^j+L_x,\qquad
               \phi_x+\phi_y\notin\tau_e^j+L_x+L_y .
\]
Process vertices in order. The first constraints at \(x\) and the symmetric second constraints with already assigned neighbors exclude at most \(2d((d+1)+(d+1)^2)\) values. Use the first available tag.

Each host occurs \(dQ\) times in each of the roles \(A,B,D^*\). For the first two roles count outgoing and incoming bundles. For \(D^*\), mixed incidences with thick \(D\) give \(2dK/4=dK/2\). Thin-to-thin destinations at fixed base, tag and remaining lane give \(dK/4\) before placement, split equally over their slot labels. In layout 1 the tags simply permute. In layout 2 each of the \(d\) incoming bundles brings \(d\,2^{k-2}=K/4\) such incidences of one source slot. The sum in either layout is \(3dK/4=dQ\).
## 5. Energy and new slots

Use the six-site parameters of §2 and \(r=1/3\). The two parts of the demand have masses \(rp,p\). Since \(Qr=K/4\), an equal real split of a bundle would cost at most its original energy. The integral split adds at most \(Q/(4rp)\) per bundle. There are \(P'd\) bundles. Each \(CD\) keeps its mass. Thus total demand energy is at most \(\mathcal L+O_d(P^2)\). Apply (16) with \(H'=63/32\) to every substitution, independently choosing the outer tuple of §1. Here §1 is applied to the fixed **unscaled** six-site masses and the resulting energy inequality is then rescaled by \(p\); hence the per-substitution additive error is \(C_0/p\) with \(C_0\) independent of \(P\), and the total error is \(O_d(P^2)\). With supply masses \(pq_e\), total supply energy in **every** such term is at most
\[
                    (63/32)\mathcal L+O_d(P^2).
\]
Indeed each term error is \(O(1/p)\) per substitution and there are \(P'dQ\) substitutions. These widths already include the selectors.

Each of the groups
\[
         S_1=\{AC,AM,CM,DN\},\qquad S_2=\{BC,BN,CN,DM\}
\]
has total unscaled mass \(1+r\). In layout 1 put the auxiliary \(M\) at \(A\), \(N\) at \(D^*\). Then \(S_1\) is internal to hosts and \(S_2\) goes respectively between \(BA,BD^*,AD^*,D^*A\). In layout 2 put \(N\) at \(B\), \(M\) at \(D^*\). Then \(S_2\) is internal, and \(S_1\) goes between \(AB,AD^*,BD^*,D^*B\). Use **one layout globally**, selecting the smaller total surviving energy and breaking ties toward layout 1. At most half survives. This selection is made after the outer tuples are fixed and is a grouping of the same array as in (18). Each old position has a single host in that grouping across all of its incident roles. Internal supplies are summed once at that host.

Use \(\zeta=1/128\) and take any power of two
\[
                   d'\ge Kd/(\zeta\min_e q_e).
\]
With \(p'=1/(P'd')=pKd/d'\), assign a surviving occurrence of type \(e\) exactly \(l_e=\lfloor pq_e/p'\rfloor\) parallel arcs oriented by a fixed role order. Then \(l_e>0\), \(l_ep'\ge(1-\zeta)pq_e\). By the equal role counts both the in-count and out-count at every host are
\[
                 dQ\sum_{e\ \mathrm{surviving}}l_e
                    \le dQp(1+r)/p'=d'.
\]
Fill the deficit with arcs of width zero taking each tag to the next in a cyclic order at the same old base and remaining lane. All new arcs have distinct base endpoints. Split each surviving width \(v_e\) nearly equally over its arcs. Their energy is at most
\[
        \frac{v_e^2}{l_ep'}+\frac{l_e}{4p'}
                 \le\frac{1}{1-\zeta}\frac{v_e^2}{pq_e}
                       +\frac{l_e}{4p'}.
\]
Summing rounding errors over at most \(P'd'\) slots gives \(O_{d,d'}(P^2)\). This proves
\[
             \mathcal L_{\rm new}
                \le \rho_0\mathcal L+O_{d,d'}(P^2),\qquad
              \rho_0=\frac{63/32}{2(1-1/128)}=\frac{126}{127}.
\]

The topology still has the required displacements, by the following **relative-key slot-order lemma**. Name every six-site substitution by the source position and outgoing slot of its \(CD\) arc; name a surviving arc by this identifier, supply type and part number, with separate names for dummy arcs. At an endpoint express all remaining lanes in these names by XOR relative to that endpoint's lane (the **relative key**), order by relative keys for incoming and outgoing slots separately, and use the bundle source as reference in bundle lists. Then: (i) the set of relative keys of incident surviving/dummy arc occurrences at a host is independent of its remaining lane \(g\), because every name is built from source positions, slots, tags and displacements, all of which translate rigidly with \(g\); (ii) ordering by relative keys therefore gives the same outgoing slot at the source base and the same incoming slot at the destination base under any common lane translation; (iii) the destination base and lane displacement are determined by the relative key and substitution identifier alone; (iv) bundle demand order and split pairing are translation-equivariant, both ends using the same intervals. Hence each slot at remaining lane zero extends to one base arc with a fixed displacement. Widths need not be translation invariant. All slice data are recovered from the ordered lists and the widths. The base graph after a packing step depends on the globally chosen layout (two possibilities, same degree/position/lane parameters); the next step's coloring, offsets and lists are computed for the graph determined by the history, and §§4–6 apply to either layout graph. This history dependence is recorded in §8 and does not affect the energy or work bounds.

## 6. Restoring the degree

At degree \(D\) supplied by §2, move \(\log_2 D\) fresh lane bits into the base as site indices. The position count \(P\) stays unchanged. All \(D\) sites at the same old base and remaining lane form one group. A base arc induces a bijection between two such groups by translation of indices and of the remaining lane. Concatenate its \(D\) old wires in source-index order, using the same order at the destination. Send the bundle as an external wire from the site indexed by the outgoing slot to the site indexed by the incoming slot. Each site now has one incoming and one outgoing external wire. For \(p=1/(PD)\) and \(p'=1/(Pd_0)=Dp/d_0\) each such wire costs
\[
                \frac{(\sum_i b_i)^2}{p'}\le d_0\sum_i b_i^2/p .
\]

Within a group, equality ties connect old half-arguments at each site to the proper segments at their slot sites. Use the inverse index translation when locating the received segments. Outgoing and incoming ties separately form two matrices indexed by site and slot. Diagonal ties are local. The total sum of squares of all entries is \(2p\mathcal L\) since every old wire occurs twice. Realize the two matrices independently using (17), with **two outer tuples per group** and with no layout choice. Summing the external bundles after these ties restores the old equalities exactly. Internal arcs have zero displacement on remaining lanes, external arcs keep the appropriate displacement. Thus (18) holds and the padded internal arcs complete the degree to \(d_0\). Internal energy is at most
\[
            (K_*D\cdot 2p\mathcal L+2 C_D P/D)/p'
                 \le 2K_*d_0\mathcal L+O_D(P^2).
\]
The entire multiplier is \(C_*=d_0(1+2K_*)\), independent of \(D\).

## 7. One fixed block

First choose \(s_0\ge1\) so \(C_*\rho_0^{s_0}\le1/4\). Starting with \(d_0\), compute provisional degrees using the least power allowed in §5 at each of \(s_0\) packing steps. They are finite. Now choose an available \(D\) as large as the last provisional degree, raise **only that last output degree** to \(D\), and restore it by §6. This fixes every graph, finite map, code and additive error for the remainder of the proof. No bound on the choices is needed.

Writing \(K_i,J_i\) for the successive parameters of §4, one block consumes
\[
          b_0=\log_2 D+\sum_{i=1}^{s_0}\log_2(K_iJ_i)
\]
lane bits, and divides the position count by \(\kappa=\prod_i K_i>2\). With \(t b_0\) lane bits perform \(t\) blocks on successive coordinates. For every history of admitted outer choices, at the block boundaries
\[
       P_i=P_0/\kappa^i,\qquad
       \mathcal L_{i+1}\le\mathcal L_i/4+cP_i^2
\]
for a fixed \(c\), by composing the finitely many bounds. Thus
\[
 \mathcal L_t\le4^{-t}\left(\mathcal L_0+
                    4cP_0^2\sum_{i<t}(4/\kappa^2)^i\right).
\]
With maximum initial width \(W_0\), the total final shared width is at most
\[
                  F_t=O(2^{-t}P_0(W_0+1)),                       \tag{19}
\]
since \(\sqrt{\mathcal L_0}\le P_0d_0 W_0\). Repeated substitution of (18) makes the initial value a sum over histories and final shared labels of a product of independent local contractions, one per final position.
## 8. Recording one history without expanding the private sums

Here are the implementation bounds used in diagonal.md. Take \(t\ge1\), exactly \(t b_0\) lane bits initially, and
\[
            H=2+\lceil\log_2(P_0+2)\rceil+t+
                         \lceil\log_2(W_0+2)\rceil.
\]
Use integer records of \(O(H)\) bits and random access to arrays of records by binary addresses. There is a fixed \(C_2\ge2\), depending only on the chosen block, with these properties.

* Starting from the explicit base, shifts, widths and bounded-size codes for old factors, one nondeterministic procedure produces every admitted history by exactly one successful path. Apart from writing the varying literal bits and the final shared labels, it produces all the terminal descriptions in \(O(C_2^t P_0 H^{O(1)})\) bit or word operations with \(O(H)\)-bit addresses.
* Each terminal description has at most \(C_2^t\) records before literal and final-label payloads, and every field at any level, including a hidden one, has length at most \(C_2^t(W_0+1)\). Thus a terminal uses at most \(C_2^{2t}(W_0+1)\) hidden bits after enlarging \(C_2\). A field is listed by an interval and its length. The actual entries of its strings are separate data.
* Each old factor appears at just one terminal, so the varying literal data are copied once in total. Each final shared bit needs only one guess and two endpoint occurrences. Writing those payloads takes at most their total length times a polynomial in \(H\).

**Record schema.** A terminal description is a list of records in traversal order; every record has a fixed format determined by its step type: a type tag, the template index, the role, the complete local demand lengths, the outer tuple (each component in the least binary width sufficient for its bound from (16)/(17), at least one bit, length-prefixed so guess fields are self-delimiting), references (local ordinals) to incident arguments, and interval data (start, length) for every field. Field lengths are functions of the entering widths and the fixed block only, never of the guessed values; invalid tuples and nonzero unused bits are rejected. Flattening identifies variables as follows: the two demand half-arguments of an old wire are distinct local fields; an internal supply is a single local field shared by its two roles at the host; external half-arguments are consumed by later substitutions in recorded order; final shared arguments are fixed by the guessed final labels; repeated uses read the same field. We give the details. Traverse the base in index order for the greedy choices. Each vertex has a bounded number of neighbors and forbidden lists at each of the finitely many types of steps. Create arrays for actual positions, bundles and slots indexed by base and lane. Enumerating in binary order allows direct addresses computed by fixed-length integer operations. Each remaining lane is a bit vector of length at most \(t b_0\). At a packing step generate the lists in §4 by these addresses, using both endpoint indices and the shifts, and sort the bounded lists by the indicated relative keys. Create the \(AB\) pieces by intersecting old intervals with the new split intervals. One may list every pair of these bounded sets of intervals even when the intersection is empty. For each \(CD\) record guess the tuple of §1. At a restoration there are exactly two such tuples for the entire group, processed in site order. All these guesses have predetermined field lengths given the entering widths. For instance use the least binary width sufficient for the bound from (16) on each component, with at least one bit, and reject invalid tuples or unused nonzero bits. Use one binary choice per requested bit. The zero case has a unique code. Only the outer totals are guessed here. The selectors within them are supply bits.

At a packing step accumulate both scores \(\sum b_e^2/q_e\) for the possibly surviving groups before subdivision. Multiplication by a common fixed denominator makes these integer sums. Use the deterministic tie rule. Now create the outgoing and incoming slot arrays according to the chosen layout. Store a map record with its template, role, complete local demand lengths, outer tuple, and references to its incident arguments. For a restoration list the permutations, ties and segment addresses in the bounded group, recording both matrices. The §1 tests and the ordering and subdivision computations use polynomially many operations in the bit lengths of these numbers.

For any fixed step type there is a constant upper bound on the number of old positions at any new one, on the number of argument fields and maps introduced there, and on the number of records in an immediate bundle or group. These constants include every slot of the fixed final degree. Concatenations have bounded length ratios and (16) bounds each output width by a constant times one plus the largest entering width. This also bounds the internal supplies and old arguments hidden at this step. By induction over the fixed number of step types per block all field lengths are at most \(C_2^t(W_0+1)\) after a fixed enlargement. Individual lengths, offsets, tuple entries and addresses thus use \(O(H)\) bits, as do the scores even after summing \(O(P_0)\) terms. The arrays can use consecutive locations for the vertices, slots and groups of each step, including dummy entries. With random access the work for one such sweep is \(O(P_0 H^{O(1)})\) including initialization. Only the global scores require a full reduction, by direct summation. Greedy choices need only the previously written local data.

To flatten the local computations, treat each old factor as a child of exactly its new host. Store the new maps, slices and sums with that host. The free arguments of the old factors become separate local summation fields at the two endpoints under (18). Each new supply which is internal to a host is a single local field. External supplies are read from their new argument slots using the recorded subdivisions and in the indicated order. A future substitution consumes those slots as the corresponding old endpoint arguments. Consequently a terminal has a tree of previous factors and local maps with bounded branching and depth \(O(t)\). Each node uses a bounded list of incident record references. A traversal, assigning local ordinals and intervals for hidden variables and using the same interval at every occurrence of a variable, gives at most \(C_2^t\) records for this terminal, after enlargement. A direct table indexed by the global record names can store the local ordinals during a traversal and be cleared at just the entries touched. References to lengths or to other roles' totals need only their numerical data. In particular the enumeration of the selected template leaves from the selector is done in the local entry test, never by the descriptor sweep. This proves the work and size bounds, since there are at most \(P_0\) terminals.

For fixed final arguments the terminal value is the parity of all assignments to its independent local fields on which all the listed factors equal one. Check an assignment by reading the old factors, the joins of intervals, and the maps of §1. Fixed maps within one finite template have finite binary lookup tables. A repeated map entry checks its selector code, subdivisions, pins and totals by scanning the leaf sequence and strings, multiplying the required entries. If an edge is local, the same string is used at both ends. No invalid code contributes. With the sum of all record sizes, field lengths, and explicitly referenced operand widths denoted by \(J_*\), these tests take polynomial time in \(J_*+H\) and at most \(O((J_*+H)^2)\) work cells, even with sequential scans for every lookup. Each record needs only counters, interval positions and the current fixed template or its index. Records and labels can be scanned repeatedly instead of making separate copies per leaf. Here we require that an original factor be checkable in polynomial time and at most quadratic space in the arguments and its data. In the application each is a bundle of a single binary truth relation, permutation, equality, literal test or unit. Its literal or permutation data are included explicitly or by fixed-index flags. The count of occurrences and the maximum width give
\[
                  J_*=O(C_2^{2t}(W_0+1)H^{O(1)})
\]
under these original-factor conventions. These are resource bounds for the selected fixed block, with finite constants allowed to depend on its tables. No enumeration of all graphs or of the finite maps is required by the language.
