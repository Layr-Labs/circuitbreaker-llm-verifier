# Gate lower bound for affine dispersers: 4n − 10d

This file supplies, in self-contained form, the gate-elimination argument of
Mishra–Santhanam, ECCC TR26-260, **revision 1 (2026-11-03)**, Theorem 4.1 and
the machinery of its Sections 2–4, in the exact strength used by proof.md.
All algebra is over F_2; we write + for XOR and juxtaposition for AND.

**Theorem E.** Let f : F_2^n → F_2 be an affine disperser for dimension d,
that is, f is nonconstant on every affine subspace of F_2^n of dimension d
(and hence on every affine subspace of dimension at least d, since any such
subspace contains one of dimension d). Then every circuit over the full
binary basis B2 computing f has at least 4n − 10d gates.

## 1. Circuit model and alignment with the pinned conventions

We use the standard full-basis model, with the conventions of Find et al.
and Li–Yang, exactly as pinned by the challenge (TR21-023, Sections 1.1,
2.1, 2.4 footnotes 3–4 and 3.3). A fan-in-two Boolean circuit is an acyclic
directed graph whose vertices have indegree zero or two, the two edges into
a vertex being ordered. Indegree-zero vertices are input vertices labelled
by variables X_1,...,X_n or constants 0,1; they cost nothing. Indegree-two
vertices are gates, each labelled by one of the sixteen binary Boolean
operations; every gate is counted once, including degenerate ones. Both
wires entering a gate may exit from the same vertex (repeated pins). Fan-out
is unrestricted. One gate is designated the output; output selection costs
nothing. Circuits are nonuniform and must compute f exactly on every input.

Of the sixteen operations, two are constant, four are unary (depending on
exactly one input), two are XOR-type, and eight are AND-type. Every operation
has a unique multilinear expression h(t_1,t_2) = c + b_1 t_1 + b_2 t_2 +
b_12 t_1 t_2. XOR-type operations are t_1 + t_2 + c; AND-type operations are
(t_1+α)(t_2+β)+γ. An affine operation is any b_1 t_1 + b_2 t_2 + c (coefficients
may vanish); gates labelled by affine operations are affine gates. A literal
of a value t is t or t+1. Negations on wires are absorbed into the truth
tables of the gates reading those wires, at no cost; a retained negated
projection is a unary gate and is counted until deleted. We allow the output
to be a constant or a literal of any internal value; this only strengthens
the lower bound, since any circuit in the pinned model designates a gate as
output, and a gate literal is allowed here. Constant, unary and terminal-output
cases are all covered explicitly below (deletion D1, deletion D2, and Lemma T),
with no uncharged computational basis anywhere.

## 2. Fair semi-circuits, parameters and the potential

**Parameters.** During the elimination we maintain an injective affine map
Φ : F_2^m → F_2^n, written Φ(u) = b + Lu with L an n×m matrix, whose variables
u = (u_1,...,u_m) are called parameters, a circuit C reading the parameters,
and a set P of disjoint unordered pairs of parameters. A parameter belonging
to a pair is paired; its partner is the other member; all others are unpaired.
For a set of disjoint pairs P define

    Z(P) := { u ∈ F_2^m : p·r = 0 for every {p,r} ∈ P },

the assignments in which each pair has at least one zero member. Initially Φ
is the identity, m = n, and the parameters are the original inputs. The
invariant maintained throughout is

    C(u) = C_0(Φ(u))   for all u ∈ Z(P),                                        (I1)

where C_0 is the original circuit.

**Fair semi-circuits.** The computational representation is a fair
semi-circuit: the composition of an affine system and an acyclic part,
together with an output.

(i) The affine system consists of r ≥ 0 equations in the parameters and in r
further auxiliary variables v = (v_1,...,v_r), written A v = N u + c, where
A ∈ F_2^{r×r} (the auxiliary matrix), N ∈ F_2^{r×m} (the parameter matrix)
and c ∈ F_2^r. Every row of the concatenated matrix (A|N) has at most three
nonzero entries; equivalently every equation has at most three nonconstant
terms. Fairness means the system has a unique solution v for every parameter
assignment, which is equivalent to A being invertible; then v = A^{-1} N u +
A^{-1} c, so every auxiliary variable is an affine function of the parameters.

(ii) The acyclic part is an ordinary circuit whose gates are listed in a
topological order. Each gate is labelled by a B2 operation and each of its
two inputs is a constant, a parameter, an auxiliary variable, or an earlier
gate. No wires go back from the acyclic part to the affine system.

(iii) The output is a constant or a literal of a parameter, an auxiliary
variable, or a gate. No variable of an equation is designated as an output;
this is what permits exchanging the roles of auxiliary variables and
parameters (Section 3).

By fairness, every parameter assignment extends uniquely to all internal
values (parameters, auxiliary variables and gates). Any ordinary circuit is
a fair semi-circuit with an empty affine system; in particular the initial
state has s = |C_0|, m = a = n, q = 0.

**Moving affine gates into the system.** Suppose a gate J of the acyclic
part is labelled by an affine operation and each of its inputs is a constant,
parameter or auxiliary variable. Replace J by the equation J + b_1 t_1 +
b_2 t_2 = c and regard J as a new auxiliary variable. The new equation has at
most three nonconstant terms (if some coefficient b_i vanishes, or some input
is constant, the gate is unary or constant and is instead deleted by D1
below; otherwise there are exactly three). The new auxiliary matrix is block
triangular with lower-right entry 1, hence invertible; the old solution
extends uniquely with J taking its gate value; every use of J now refers to
the auxiliary variable, so the computed function is unchanged; one gate has
been replaced by one equation, so the size s is preserved. Applied in
topological order, this moves every affine gate with no AND-type ancestor
into the system: an affine gate whose inputs are internal values either has
all inputs in the system already, or reads an earlier affine gate with no
AND-type ancestor, which moved first, turning that input into an auxiliary
variable. Gates with an affine operation and an AND-type ancestor stay.

**States, degrees, weight.** The state consists of C, Φ and P. We track
s = |C| (equations plus acyclic gates), m (parameters), q = |P|, and
a := m − q. Parameters that are no longer read by C may remain in Φ and
still count in m. The parents of a gate are its inputs; the gate is a child
of each internal value it reads (a gate reading the same value twice counts
once). An equation is a child of each internal value appearing in it with a
nonzero coefficient. The degree deg(t) of an internal value is its number of
distinct children — a syntactic count of direct occurrences. A parameter of
degree zero is unused; of degree one, isolated. When a gate or auxiliary
variable becomes a constant or a literal of another internal value, we
replace all its occurrences by that constant or literal (rerouting). In every
deletion below, whenever we reroute to a literal of a parameter, that
parameter already occurs in the deleted object, so no degree-zero parameter
acquires an occurrence: a parameter unused before a deletion remains unused
afterwards (degrees of already-used parameters may rise, which the 0/6
weight does not distinguish). The weight of an unpaired parameter x is

    wt(x) = 0 if deg(x) = 0,   and   wt(x) = 6 if deg(x) >= 1.

Paired parameters carry no individual weight. The potential is

    W := s + 4q + sum_{x unpaired} wt(x)  >= 0.

Initially q = 0 and every parameter is unpaired of weight at most 6, so

    W_0 <= |C_0| + 6n.                                                        (I2)

For any quantity X we write ΔX = X' − X across one step, grouping several
operations into a step where convenient.

## 3. Changes of parameters and preservation of the representation

Four kinds of change are used. Each replaces Φ by Φ∘τ where τ expresses the
old parameters in terms of the new; since both are injective affine maps,
Φ∘τ is again injective affine of the displayed form, and in each case τ maps
Z(P') into Z(P), so invariant (I1) is maintained with C'(u) = C(τ(u)) on
Z(P').

* **AR (affine reparameterisation).** For an unpaired parameter x and an
  affine map φ, substitute x ← w + φ(u_{−x}) in Φ, where w is fresh. This is a
  bijection: m, q, a unchanged. It is implemented without touching equations
  or gates by exchanging roles of x and an auxiliary variable, as follows.
  Suppose an auxiliary variable Q has the solved expression Q = x + φ(u_{−x})
  (equivalently, the x-coordinate of the column A^{-1} N_x is 1 in the row of
  Q). Substitute x ← w + φ(u_{−x}) in Φ, rename Q as the new parameter w, and
  regard x as an auxiliary variable. No equation changes; concretely we
  exchange the column of x in N with the column of Q in A. For invertibility
  of the new auxiliary matrix A': with j the column index of Q and
  t⃗ = A^{-1} N_x, the coefficient of x in Q = x + φ(u_{−x}) is t_j = 1. Since
  A' is obtained from A by replacing its j-th column by N_x, we have A' = AB
  where B is the identity with its j-th column replaced by t⃗; det B = t_j = 1,
  so A' is invertible. Weights: x occurs in some equation (otherwise the
  column N_x, and hence A^{-1} N_x, would be zero, contradicting that Q
  depends on x), so wt(x) = 6 before; w occurs in some equation (the column
  of Q in the invertible A is nonzero), so wt(w) = 6 after. Every other
  parameter keeps its children. Hence Δm = Δq = Δa = Δs = 0 and ΔW = 0.

* **UF (fixing an unpaired parameter).** For unpaired x, impose x = c0 for a
  constant c0, or x = y + c0 for another parameter y: substitute in Φ and in
  every equation and gate (the substitution replaces one term by a constant
  or by a literal of a single term, so no equation gains nonconstant terms,
  and A is unchanged). m decreases by one, q unchanged, so Δa = −1. Only
  these two forms of UF are ever used; a general affine substitution into the
  system could expand one term into many and is never implemented — affine
  substitutions are instead performed only in Φ, via AR.

* **PF (fixing a paired parameter).** For {p,r} ∈ P, substitute p ← 0,
  r ← 0, or p ← r + 1 — these are the three affine lines in F_2^2 contained
  in pr = 0 — and remove the substituted parameter together with the pair.
  The substitution replaces one term by a constant or a literal of one term,
  preserving the three-term invariant, and A is unchanged. m and q each drop
  by one, so a is unchanged, and the new Z(P') lies inside the old Z(P)
  restricted to the chosen line.

* **PC (adding a new pair).** For distinct unpaired parameters x, y, add
  {x,y} to P. Φ is unchanged; Z(P) gains the constraint xy = 0. m unchanged,
  q rises by one, so Δa = −1.

**Rerouting preserves the representation.** Rerouting a gate does not touch
the affine system (no wires go back). Let v be an auxiliary variable
occurring in an equation with at most two nonconstant terms, written
v = U + c0 with U a parameter, an auxiliary variable, or 0. Replace every
occurrence of v by U + c0 and delete v together with its equation. No
equation gains nonconstant terms. For invertibility: replacing v by U + c0
in another equation amounts to adding the deleted row of (A|N|c) to that
row; restricted to A these are elementary row operations, preserving det A.
After all substitutions the column of v in A has a single nonzero entry, in
the deleted row; expanding the determinant along that column, the matrix
obtained by deleting that row and the column of v has determinant ±det A ≠ 0.
The same expansion argument applies verbatim when deleting an auxiliary
variable whose only occurrence is in a single equation, together with that
equation. In particular no other auxiliary variable loses its unique row
occurrence in such a deletion: if some column of A had its only nonzero
entry in the deleted row, the reduced matrix would retain a zero column,
contradicting its nonzero determinant.

## 4. Deletions

**(D1) Deleting a gate depending on at most one input.** If a gate J
computes a constant or a literal of one of its inputs, reroute every use of
J to that constant or literal and delete J. This covers every constant or
unary gate, every gate with a constant input, every gate whose two inputs
are identical, and every AND-type gate whose two inputs are parameters or
auxiliary variables whose linear parts (as affine functions of the
parameters) are dependent — for then (t_1+α)(t_2+β)+γ has t_2+β a constant
shift of t_1+α, and the product is affine in one input, hence constant or a
literal after rerouting through the affine system — more precisely the gate
then computes an affine function of one internal value, which is a constant
or a literal of it. In addition, if a gate becomes constant on all
assignments in Z(P), delete it by D1, rerouting to that constant. Δm = Δq =
Δa = 0, Δs = −1, and unused parameters stay unused, so ΔW ≤ −1.

**(D2) Deleting an unused gate.** A gate with no children that is not the
designated output is deleted. Δm = Δq = Δa = 0, Δs = −1, ΔW ≤ −1.

**(D3) Deleting a short equation.** An equation with at most two nonconstant
terms contains an auxiliary variable v (otherwise its row of A would be
zero, contradicting invertibility), so it reads v = U + c. Substitute v =
U + c at every occurrence of v and delete v and the equation. Invertibility
and the three-term invariant are preserved by Section 3. Δm = Δq = Δa = 0,
Δs = −1, ΔW ≤ −1.

**(D4) Unit parameter deletion.** Let x be an unpaired isolated parameter
whose unique child is an equation E. Since x occurs in E, the column N_x is
nonzero, hence A^{-1} N_x ≠ 0; choose an auxiliary variable Q whose
coordinate in A^{-1} N_x is 1, i.e. Q depends on x: Q = x + φ(u_{−x}). Apply
AR (Section 3): substitute x ← w + φ in Φ, rename Q as the new parameter w,
x becomes auxiliary. No equation changes, so auxiliary x still occurs only
in E. Note x is not the output: the output is never a literal of an
auxiliary variable at this point, because the iteration's initial check
(Section 6) would already have terminated the run — auxiliary variables are
affine functions of the parameters. Delete x together with E; invertibility
survives by the determinant expansion of Section 3. The old parameter x of
weight 6 is replaced by the new parameter w of weight at most 6, no other
unpaired parameter's weight rises, Δm = Δq = Δa = 0, Δs = −1, so ΔW ≤ −1.

## 5. Terminal outputs: Lemma T

**Lemma T.** Suppose a > d and the output of C is either (i) an affine
function of the parameters, or (ii) a literal of an AND-type gate whose two
parents are affine functions of the parameters. Then there is an affine
subspace U ⊆ Z(P) of dimension at least a − 1 ≥ d on which C is constant;
consequently S = Φ(U) is an affine subspace of F_2^n of dimension at least d
on which C_0 is constant.

**Proof.** Choose one parameter from each pair in P and fix it to zero:
this is an affine restriction to a subspace U_0 ⊆ Z(P) of dimension m − q =
a (the surviving parameters vary freely; the point is 0⃗ and the basis the
standard basis vectors of the surviving coordinates).

Case (i): output = ℓ(u) affine. If ℓ is constant on U_0, set U = U_0.
Otherwise pick a surviving coordinate j0 with λ_{j0} = 1 in ℓ = Σ λ_j u_j +
κ; the set {u ∈ U_0 : ℓ(u) = 0} = {u ∈ U_0 : u_{j0} = κ + Σ_{j≠j0} λ_j u_j}
is an affine subspace of dimension a − 1 (point κ e_{j0}, basis e_j + λ_j
e_{j0} for the other surviving j) on which the output is 0.

Case (ii): output = (ℓ_1+α)(ℓ_2+β)+γ with ℓ_1, ℓ_2 affine. If both ℓ_1+α and
ℓ_2+β are constant on U_0, the output is constant on U_0. Otherwise, say
ℓ_1+α is nonconstant on U_0; on the (a−1)-dimensional affine subspace
{u ∈ U_0 : ℓ_1(u)+α = 0} the output equals γ. Either way C is constant on an
affine subspace U ⊆ U_0 ⊆ Z(P) of dimension ≥ a−1 ≥ d. Since Φ is injective
affine, S = Φ(U) ⊆ F_2^n is affine of dimension dim(U) ≥ d, and by (I1),
C_0(Φ(u)) = C(u) is constant on U. ∎

Since f is an affine disperser for dimension d, no circuit computing f can
reach such a state: termination of the elimination at a Lemma-T state
contradicts the assumption that C_0 computes f.

## 6. One iteration of the elimination

Assume a > d and the output does not yet have a terminal form (i) or (ii)
— the check is syntactic: inspect whether the output is a constant or a
literal of a parameter or auxiliary variable, or a literal of an AND-type
gate whose parents are constants, parameters or auxiliary variables; such
values are affine functions of the parameters (auxiliary variables via
v = A^{-1} N u + A^{-1} c).

First, exhaust the **preliminary reductions**: repeatedly apply D1–D4 and
move affine gates into the affine system (Section 2) until none applies.
Moves preserve m, s, a and do not increase W; each deletion has Δa = 0 and
ΔW ≤ −1. After exhaustion: every gate has two distinct nonconstant inputs
with independent linear parts in the AND-on-affine-inputs case, equations
have exactly three nonconstant terms, every non-output gate has a child, and
no isolated unpaired parameter occurs in an equation.

Then perform the first applicable of the following cases. Cases 1–3 are
checked directly; if none applies we restructure the minimal AND (below) and
recheck them; otherwise exactly one of Cases 4–5 is performed.

**Case 1: some paired p has degree 0 or ≥ 2.** Let r be its partner.
If deg(p) = 0: use PF to fix r ← 0 and remove the pair. Then p becomes an
unpaired unused parameter (weight 0). Δm = −1, Δs = 0, Δq = −1, Δa = 0, and
no unpaired parameter gains weight, so ΔW ≤ −4.
If deg(p) ≥ 2: use PF to fix p ← 0, and delete two distinct children of p.
Each child is a gate (now with a constant input, so D1) or an equation (now
with at most two nonconstant terms, so D3). If one child disappears inside
the other's deletion, that disappearance is already a counted deletion and
the bookkeeping only improves. No parameter except the newly unpaired r can
gain weight, and r gains at most 6. Δm = −1, Δs ≤ −2, Δq = −1, Δa = 0, so
ΔW ≤ −4 − 2 + 6 = 0.
In both subcases Δa = 0 and ΔW ≤ 0 = 10Δa. If Case 1 never applies, every
paired parameter is isolated.

**Case 2: partners p, r have a common child H.** By Case 1, H is the unique
child of each. If H is a gate, its two inputs are p and r; any binary Boolean
operation takes the same value at at least two of the three points (0,0),
(0,1), (1,0) of pr = 0, and the line through two such points is exactly one
of p = 0, r = 0, p+r = 1. Restrict to that line by PF; H becomes constant on
Z(P') and is deleted by D1. If H is an equation, it has exactly three
nonconstant terms (else D3), among them p and r; the third is an auxiliary
variable v (the row of A is nonzero), so H reads v + p + r = c. Impose
p = r + 1 by PF; H reduces to v = c + 1 and is deleted by D3, rerouting v to
the constant. In both subcases the surviving parameter is now unused, only
constants are introduced by rerouting, Δm = −1, Δs = −1, Δq = −1, Δa = 0, so
ΔW ≤ −4 − 1 = −5 ≤ 10Δa. If Cases 1–2 never apply, every paired parameter is
isolated with a different child from its partner.

**Case 3: some paired p occurs in the affine system.** Its unique child H_p
is an equation; the unique child H_r of its partner r satisfies H_r ≠ H_p.
Use PF to fix r ← 0 and delete H_r (D1 if a gate, D3 if an equation). This
creates no new child of p since p does not occur in H_r; so p is now an
unpaired isolated parameter whose unique child is the equation H_p. If H_p
has at most two nonconstant terms, delete it by D3; otherwise apply D4 to p
and H_p. The weight bookkeeping: the pair contributes −4, the two deletions
−2, and p (previously weightless) or its D4-replacement has weight at most
+6; no other unpaired parameter gains weight. Δm = −1, Δs ≤ −2, Δq = −1,
Δa = 0, so ΔW ≤ −4 − 2 + 6 = 0 = 10Δa. If Cases 1–3 never apply, every
paired parameter is isolated, occurs only in the acyclic part, and has a
different child from its partner.

**Restructuring the minimal AND.** Suppose no preliminary reduction or Case
1–3 applies. The acyclic part has at least one gate (otherwise the output,
being a constant or a literal of a parameter or auxiliary variable, is an
affine function of the parameters — terminal form (i)). Let G be the first
gate in topological order. Its inputs are constants, parameters or auxiliary
variables; since D1 does not apply, they are distinct and nonconstant, with
independent linear parts. G is AND-type: an affine first gate would have
been moved into the system.

Suppose an input of G is an auxiliary variable Q. Q is a nonconstant affine
function of the parameters, so it depends on some parameter x; x occurs in
some equation (else the column N_x, hence A^{-1} N_x, would be zero). Since
Case 3 does not apply, x is unpaired, and deg(x) ≥ 1. Apply AR to exchange Q
and x (Section 3): substitute x ← w + φ in Φ where Q = x + φ(u_{−x}), rename
Q as the new parameter w; then w is a parent of G. As shown in Section 3,
ΔW = 0 and m, s, q, a are unchanged. The new parameter w has degree at least
two (it occurs in an equation and feeds G). Now move any newly eligible
affine gates into the system and recheck the preliminary reductions and Cases
1–3; if one applies, perform it and end the iteration. Otherwise, if the
second input of G is also auxiliary, repeat once more: it depends on a
parameter other than w, because the two inputs of G had independent linear
parts and an invertible affine change of parameters preserves independence —
with w itself now a parameter, the second input's linear part has a nonzero
coefficient somewhere other than at w. After at most two exchanges both
inputs of G are parameters, denoted x, y.

Write G = (x+α)(y+β)+γ. If the output is a literal of G, Lemma T(ii)
terminates the run. Otherwise G is not the output, has at least one child
(D2), and every child is a gate in the acyclic part (no wires go back).

**Case 4: both inputs x, y of G are unpaired.** Complement parameters as
needed so that G = xy + γ: if α = 1, substitute x ← w+1 in Φ and rename w as
x — every occurrence of x becomes x+1, absorbed into the constant term of
each equation and the truth table of each gate reading x; s, m, q, a and all
degrees are unchanged. Use PC to add the pair {x,y}. Every assignment in
Z(P') now satisfies xy = 0, so G = γ on Z(P'); delete G by D1 (rerouting to
the constant γ). Since G is not the output it has a child; every child is a
gate and now has a constant input, so delete one child of G by D1 as well.
Before the pairing, x and y each had weight 6 (both feed G); afterwards they
are paired and weightless, while the new pair contributes +4. The deleted
child is rerouted to a constant or to a literal of its other input, which
already occurs in it, so no unpaired parameter gains weight. Δm = 0,
Δs ≤ −2, Δq = +1, Δa = −1, hence

    ΔW <= −2 + 4 − 6 − 6 = −10 = 10Δa.

**Case 5: at least one input of G is paired.** By Cases 1–3 each paired
input of G has G as its unique child, and its partner has a unique child
which is a gate different from G. Let k ∈ {1,2} be the number of paired
inputs.

*k = 1.* Say x is unpaired, y is paired with partner r whose unique child is
the gate H_r ≠ G. Use PF to fix r ← 0, removing the pair {y,r}. Then use UF
to fix x ← α; G computes the constant γ and is deleted by D1. Since G was
the only child of y, the parameter y becomes unused. H_r now has the
constant input r = 0, so delete H_r by D1. No initially unpaired parameter
gains weight: G is rerouted to a constant, and H_r to a constant or to a
literal of its other input, which already occurs in it. The parameter x
loses its weight 6; y has weight 0 before (paired) and after (unused).
Δm = −2, Δs ≤ −2, Δq = −1, Δa = −1, hence

    ΔW <= −2 − 4 − 6 = −12 <= 10Δa.

*k = 2.* Let r_x, r_y be the partners of x, y. The pairs {x,r_x} and {y,r_y}
are distinct (otherwise x, y would be partners sharing the child G, which is
Case 2). Use PF twice to fix r_x ← 0 and r_y ← 0, removing both pairs; use UF
to fix x ← α, making G constant; delete G by D1 and delete H_{r_x} by D1
(constant input). y becomes unused; no initially unpaired parameter gains
weight. x and y contribute weight 0 before (paired) and after (x removed, y
unused). Δm = −3, Δs ≤ −2, Δq = −2, Δa = −1, hence

    ΔW <= −2 − 8 = −10 = 10Δa.

(The undeleted gate H_{r_y} acquires a constant input and is removed by D1 in
a later iteration, only improving the potential.)

## 7. Termination and the gate count

**Iteration lemma.** As long as a > d and the output is not in terminal
form, exactly one of Cases 1–5 applies after the preliminary reductions and
at most two AR exchanges: Cases 1–3 cover all bad configurations of paired
parameters; otherwise the minimal AND exists and is restructured, and Cases
4–5 cover its inputs exhaustively by paired status. Across one whole
iteration the preparatory moves satisfy ΔW ≤ 0 with Δa = 0, each deletion
has ΔW ≤ −1 with Δa = 0, and the performed case has Δa ∈ {0,−1} with
ΔW ≤ 10Δa. Hence every iteration satisfies

    ΔW <= 10Δa,   Δa ∈ {0,−1},   and m + s strictly decreases,            (I3)

the last because preparatory moves never increase m or s, Cases 1–3 and 5
decrease m, Case 4 decreases s, and deletions decrease s.

**Theorem E.** Suppose C_0 computes f with |C_0| < 4n − 10d. Run the
elimination from the initial state (Φ identity, P empty, empty affine
system, acyclic part C_0). Initially a_0 = n and W_0 ≤ |C_0| + 6n <
(4n − 10d) + 6n = 10(n − d) by (I2). Suppose the first t iterations all
returned new states; summing ΔW ≤ 10Δa and using W_t ≥ 0,

    0 <= W_t <= W_0 + 10(a_t − n) < 10(n − d) + 10(a_t − n) = 10(a_t − d),

so a_t > d and the iteration lemma applies again. Each iteration strictly
decreases the nonnegative integer m + s, whose initial value is n + |C_0|,
so within at most n + |C_0| iterations the output reaches a terminal form
with a > d. Lemma T then produces an affine subspace S ⊆ F_2^n of dimension
at least d on which C_0 is constant — but f is nonconstant on S, so C_0 does
not compute f. Contradiction. Therefore every B2 circuit computing f has at
least 4n − 10d gates. ∎

**Remarks.** (a) If d ≥ n the bound is nonpositive and there is nothing to
prove; the proof above applies when d < n. (b) The analysis's weights (6 for
a used unpaired parameter, 4 per pair, 1 per equation/gate) are exactly those
of the source; the tight steps are Cases 4 and 5(k=2) with ΔW = 10Δa. (c)
Everything is effective in polynomial time (Gaussian elimination over F_2,
constant-size truth-table inspection), but Theorem E as used in proof.md
needs only the stated size lower bound. (d) The proof covers degenerate,
constant and unary gates (D1), childless gates (D2), repeated pins (D1's
identical-inputs clause), gates constant only on the restricted assignment
set Z(P) (D1's final clause), and terminal outputs (Lemma T), with constants
costing zero throughout.

**Source.** Mishra–Santhanam, *Affine dispersers and gate elimination*
(ECCC TR26-260), revision 1 dated 2026-11-03, Theorem 4.1 and Sections 2–4
(definitions of fair semi-circuits, the pair constraint set Z(P), the
operations AR/UF/PF/PC, deletions D1–D4, Lemma 2.2, the preliminary Cases
1–3, the minimal-AND restructuring, Cases 4–5, and the telescoping bound),
https://eccc.weizmann.ac.il/report/2026/260/download/ — SHA-256 of the
retrieved revision-1 PDF is recorded in proof.md. All definitions and steps
above are restated and proved here in our notation; no external lemma is
used. The October 19, 2026 original version of the same paper, which uses a
different potential and additional pivot arguments for the weaker bound
(7/2)n − 7d, is not invoked.
