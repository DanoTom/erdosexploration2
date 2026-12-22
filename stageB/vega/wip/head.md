# Sparse halves in graphs homomorphic to Vega graphs of every index, and to small triangle-free graphs

## 1. Statement and relation to the problem

**Erdős Problem #128 (open).** Let G be a graph with n vertices such that every set of at least ⌊n/2⌋ vertices
spans more than n²/50 edges. Must G contain a triangle? Equivalently (the *sparse halves conjecture*): every
triangle-free graph on n vertices has a set of at least ⌊n/2⌋ vertices spanning at most n²/50 edges.

For a graph G on n ≥ 1 vertices, a **sparse half** is a set of exactly ⌊n/2⌋ vertices of G spanning at most n²/50 edges. (Deleting vertices from a set never adds edges, so "at least" and "exactly" give the same conjecture.)
All graphs in this document are finite.

**Theorem A.** Let Υ be a Vega graph of any index i ≥ 2, that is, one of Υ_i, Υ_i − y, Υ_i − r_0, Υ_i − {y, r_0} in the notation of Bispo, Mendonça and Mota (arXiv:2612.17292, Section 2; the definition is repeated in Section 10.1 below).
Then every graph homomorphic to Υ has a sparse half.

This answers affirmatively the question in Section 6 of that paper: "does every graph homomorphic to a Vega graph contain a sparse half?" There is no condition on the degrees and no condition on n. The paper proves the statement for blow-ups with
minimum degree greater than n/3 (its Theorem 1.2; earlier Lin, Zenodo 23664492), and the case i = 2 was known (Section 11).

**Corollary B [CONDICIONAL]** (conditional on a theorem that we cite)**.** Assume the following theorem. (We read it in the arXiv preprint, version 1, of 15 June 2024; we did not check whether it has appeared in a journal.)

> (ŁPR) T. Łuczak, J. Polcyn, Chr. Reiher, *Strong Brandt–Thomassé theorems*, arXiv:2406.10745, Theorem 1.2: "A maximal triangle-free graph satisfies D₄ if and only if it is a blow-up of either an Andrásfai or a Vega graph."
> Here a graph H satisfies D₄ if for every m ∈ {1,2,3,4} and every sequence x_1, …, x_{3m} of (not necessarily distinct) vertices of H there is a vertex adjacent to x_i for at least m + 1 of the indices i.

Let H be a triangle-free graph with at least one vertex that satisfies D₄. Then every graph homomorphic to H, and in particular H itself, has a sparse half.
*Proof.* Add edges to H, on the same vertex set, until it is a maximal triangle-free graph H'. Adding edges keeps property D₄. By (ŁPR), H' is a blow-up of an Andrásfai graph Γ_i (i ≥ 1) or of a Vega graph in the sense of that paper, so H' has a homomorphism to that graph. It remains to see that this graph is a subgraph of some Υ_i of Theorem A.
In that paper Γ_i has the vertices 0, …, 3i−2, adjacent when their difference modulo 3i−1 lies in {i, …, 2i−1}. Send j ↦ r_j and i+j ↦ b_j for 0 ≤ j ≤ i−1, and 2i+j ↦ g_j for 0 ≤ j ≤ i−2. Two vertices of the same colour have difference at most i−1 or, modulo 3i−1, at least 2i, so they are not adjacent. For 0 ≤ j,k ≤ i−1: (i+k) − j lies in {i,…,2i−1} iff j ≤ k, and otherwise it lies in
{1,…,i−1}. For (2i+l) − (i+k) the condition is k ≤ l in the same way. And (2i+l) − j lies in {i+1, …, 2i−1} if l < j, and in {2i, …, 3i−2} if l ≥ j. These are the edges of the graph Γ_i of Section 10.1. For i ≥ 2 it is an induced subgraph of Υ_i, and Γ_1 is one edge, contained in Υ_2.
The Vega graph Υ_i^{00} of that paper is Γ_i plus a hexagon a v c u b w and two adjacent vertices x, y with x joined to a, b, c, y joined to u, v, w, and with {0,…,i−1}, {i,…,2i−1}, {2i,…,3i−2} joined to {a,u}, {b,v}, {c,w}. With a, b, c ↦ x_r, x_b, x_g and u, v, w ↦ y_r, y_b, y_g this is Υ_i. The other three Vega graphs there are obtained by deleting vertices, so they are also subgraphs of Υ_i. (There the deleted inner vertex is 2i−1, here it is r_0; the map j ↦ 2i−1−j modulo 3i−1 exchanges the two versions. The argument does not need this.)
So H' has a homomorphism to some Υ_i. Every graph homomorphic to H is homomorphic to H', hence to Υ_i. Apply Theorem A. ∎

Why this is labelled conditional: we did not check the proof of (ŁPR). What it says: a triangle-free graph on n vertices with minimum degree greater than n/3 satisfies D₄ by a counting argument, so the known result for minimum degree greater than n/3 (Bispo, Mendonça and Mota, arXiv:2612.17292, Theorem 1.1; earlier Lin, Zenodo 23664492) is a special case. (Σ_y |{i : x_i y ∈ E}| = Σ_i deg(x_i) > mn, so some y counts at least m + 1.) Property D₄ is kept when vertices are replaced by nonempty classes of any sizes, so it also holds for graphs in which some degrees are very small compared with n.

**Theorem 1.** Let F be one of the following graphs:
 (a) a triangle-free graph with at most 13 vertices;
 (b) the Clebsch graph, that is, the graph on the 16 vectors of 𝔽₂⁴ in which x and y are adjacent exactly when x + y ∈ {1000, 0100, 0010, 0001, 1111}.
Let G be a graph on n ≥ 1 vertices that admits a homomorphism to F. Then G has a set of exactly ⌊n/2⌋ vertices spanning at most n²/50 edges.

Here n is arbitrary and there is no degree condition. In other words, the sparse halves conjecture holds for every
graph G that is a subgraph of a blow-up of a triangle-free graph with at most 13 vertices, or of a blow-up of the Clebsch graph. The classes of the blow-up may have any sizes.

**Corollary 2.** Let Υ be a Vega graph of index 2, that is, one of Υ₂, Υ₂−y, Υ₂−r₀, Υ₂−{y,r₀}. Every graph homomorphic to Υ has a sparse half.
*Proof.* Υ has 13, 12, 12 or 11 vertices, and it is triangle-free (well known; `stageB/verify_all.py` checks it for the four graphs built from the definition in `stageB/named_graphs.py`). Apply Theorem 1(a). ∎

This is the case i = 2 of Theorem A, with a different certificate. **Corollary 2 is not new:** the case i = 2 was proved in Lean on Left to Solve on 12 December 2026, before this work (Section 11).

