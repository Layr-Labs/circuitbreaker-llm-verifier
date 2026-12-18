# Finite-Comparison Port-Graph Compression & Direct $\mathbb{F}_2$ Descriptor Representation (`compression.md`)

> **Status:** Patched for `a4ef83c3` review item #2: parity contraction $Z(\mathcal{D})$ is evaluated **directly over $\mathbb{F}_2$ (mod $2$)** with zero intermediate odd-modulus reduction. Companion to `walks.md`, `transfer.md`, and `diagonal.md`.

## 1. Finite-Comparison Extraction at the Frozen Cheap Length $N_1$

Assume a circuit $C$ of size $g < \frac{39}{100} N_1 \sqrt{\log_2 N_1}$ computes $L_{N_1}$ on the uniform total $\mathsf{NP}$ language $L$ (`proof.md §1`). Compile $C$ into the degree-$\le 5$ tensor network $G = (V, E)$ over

$$\mathcal{A} = \bigl\{G_f,\, M_f^{(2)},\, M_f^{(3)} : f \in B_2\bigr\} \cup \{\mathrm{COPY}_3,\, \mathrm{COPY}_4\}$$

of `walks.md §1`, with $|E(G)| \le 2.5\, g + 1.5$ unconditionally.

For each admissible $\mathbb{F}_2$ spectral point $F$ on the complete $\mathrm{CAT}(0)$ completion $X$ (`geometry.md §1`), restrict to a finite family of comparison ports indexed by bounded-size neighborhoods of constant radius $R = O(1)$ around each vertex of $G$. Because every vertex has degree at most $5$, each radius-$R$ ball contains at most

$$s_R = 1 + 5 \sum_{j=0}^{R-1} 4^j = \frac{5 \cdot 4^R - 2}{3} = O(1)$$

vertices, keeping the local port alphabet of strictly constant size independent of $N_1$ for every fixed $(A, k, \varepsilon)$.

## 2. Canonical Descriptor Encoding

Every compiled tensor node $v \in V(G)$ and its incident edges are stored as a canonical fixed-width descriptor record inside a topologically ordered array indexed by local port labels:

1. **Node record:** `(type_code, local_gate_truth_table, arity, incident_edge_ids[0..4])`, where:
   - `type_code` $\in \{0,\dots,6\}$ distinguishes `INPUT`, `OUTPUT`, `G_f` (3-leg), `M_f^(2)` (4-leg), `M_f^(3)` (5-leg), `COPY_3` (3-leg), and `COPY_4` (4-leg).
   - `arity` $\in \{1, 3, 4, 5\}$ caps the active edge list; unused slots are padded with sentinel index `0` and ignored by evaluation.
   - `local_gate_truth_table` occupies $4$ bits (all $16$ functions in $B_2$) for `G_f`, `M_f^(2)`, and `M_f^(3)`, and is fixed to `0` for copy and boundary nodes.
2. **Interval descriptor triples:** Each contiguous slice of wire indices routed between adjacent banks is represented by a triple `(source, offset, length)`, with pairwise intersections computed in $O(1)$ word operations via $(\max(\text{start}_1, \text{start}_2), \min(\text{end}_1, \text{end}_2))$.
3. **Degree-refresh cyclic padding:** Where a bank boundary places a degree-3 (`G_f`, `COPY_3`) or degree-4 (`M_f^{(2)}`, `COPY_4`) node adjacent to a fixed-stride degree-5 transition table, isolated sentinel slots (`0`) normalize the lookup stride to $5$ with zero contribution to the $\mathbb{F}_2$ tensor contraction or the star-price edge sum.

## 3. Direct $\mathbb{F}_2$ Contraction & Exact Multiplicity Preservation

Define the compressed parity contraction directly over $\mathbb{F}_2$ (with **no** intermediate odd-modulus reduction):

$$Z(\mathcal{D}) = \bigoplus_{e} \bigl(N_j(e) \bmod 2\bigr)\, \alpha^e \in \mathbb{F}_2,$$

where $N_j(e)$ counts the exact integer number of valid local-index assignments in block $j$ with exponent weight $e$, accumulated directly via XOR (mod $2$). Because:
- every $M_f^{(2)}(x, y, z_1, z_2) = \mathbf{1}[z_1 = z_2 = f(x, y)]$ matches `G_f(x, y, z) · COPY_3(z, z_1, z_2)` summed over $z \in \{0, 1\}$,
- every $M_f^{(3)}(x, y, z_1, z_2, z_3) = \mathbf{1}[z_1 = z_2 = z_3 = f(x, y)]$ matches `M_f^{(2)}(x, y, z_1, w) · COPY_3(w, z_2, z_3)` summed over $w \in \{0, 1\}$, and
- every $\mathrm{COPY}_4(x, z_1, z_2, z_3) = \mathbf{1}[x = z_1 = z_2 = z_3]$ matches `COPY_3(x, z_1, w) · COPY_3(w, z_2, z_3)` summed over $w \in \{0, 1\}$,

the local-index bijection preserves every integer multiplicity $N_j(e)$ identically—hence preserves $N_j(e) \bmod 2$ identically without any intermediate odd-modulus distortion.

Every global evaluation of the topologically ordered descriptor DAG runs in deterministic time $O(g \cdot \mathrm{polylog}\, N_1)$ by direct gate-by-gate propagation over $\mathbb{F}_2$ (never exponential enumeration).
