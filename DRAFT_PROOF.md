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

**Corollary 3 [CONDICIONAL].** Assume the following published theorem.

> (NNŠ) R. Naserasr, Y. Nigussie, R. Škrekovski, *Homomorphisms of triangle-free graphs without a K₅-minor*, Discrete Math. 309 (2009), Theorem 16:
> "Every triangle-free graph in Forb_m(K₅) admits a homomorphism to H₅." Here Forb_m(K₅) is the class of graphs without a K₅-minor.

Let F be a finite triangle-free graph without a K₅-minor, for example any triangle-free planar graph. Then every graph homomorphic to F has a sparse half.
*Proof.* The paper defines H₅ as the Cayley graph on the group generated by five vectors that sum to 0 while no proper nonempty subset of them sums to 0, and it states that H₅ does not depend on the choice of the vectors and is the Clebsch graph. The vectors
1000, 0100, 0010, 0001, 1111 have this property and generate 𝔽₂⁴, so H₅ is the graph in Theorem 1(b). The hypotheses of (NNŠ) are exactly those on F. So F has a homomorphism to H₅. Compose G → F → H₅ and apply Theorem 1(b). ∎

Why this is labelled conditional: we did not check the proof of (NNŠ). It uses the Four Colour Theorem and a theorem of Guenin (planar 5-graphs are 5-edge-colourable), which the paper cites as "to appear"; we could not open that source.
What it says and what it does not: a large graph without a K₅-minor has few edges, so it has a sparse half for trivial reasons. The content is in the blow-ups: F may have any number of vertices, and its classes may have any sizes.

**Much of Theorem 1 was already known**, including all of part (b). Section 11 lists what was known and by whom.

**What this is not.** Theorem A and Theorem 1 are *special cases* of Problem #128. They do not solve the problem, and they do not improve the constant for general triangle-free graphs.

**How to read this document.** The proof of Theorem A is Section 4 (weights), Section 6 (large independent sets) and Section 10. The proof of Theorem 1 is Sections 4 to 9. The two proofs share only Sections 4 and 6.

## 2. Status

`PARTIAL` with respect to Problem #128. The proofs of Theorem A and Theorem 1 are complete, and they are computer-assisted: Proposition 17 and Proposition 7 are finite lists of exact certificates checked by programs.

## 3. Table of claims

The labels are: [DEMOSTRADO] = complete written proof; [CERTIFICADO] = exhaustive computation or certificate that another program can check; [CONDICIONAL] = depends on a named theorem or hypothesis.

| Claim | Label | Where it is checked |
|---|---|---|
| Lemma 1 (weights to graphs) | [DEMOSTRADO] | Section 4 |
| Lemma 2 (homomorphisms) | [DEMOSTRADO] | Section 4 |
| Lemma 4 (independent set of weight ≥ 2/5) | [DEMOSTRADO]; the argument is Razborov's | Section 6; polynomial identities also in `stageB/check_razborov_algebra.py` |
| **For Theorem A** | | |
| Lemma 8 (Vega graphs are words with eight outer vertices) | [DEMOSTRADO] | Section 10.1 |
| Lemma 9 (arcs of a circular order) | [DEMOSTRADO] | Section 10.2 |
| Lemma 10 (normal form) | [DEMOSTRADO] | Section 10.3 |
| Lemmas 11 and 12 (inequalities for the 26 numbers) | [DEMOSTRADO] | Section 10.3; formulas also compared with random weighted words in `stageB/vega/semantic_test.py` |
| Lemmas 13 and 14 (the halves) | [DEMOSTRADO] | Section 10.4; same test |
| Lemma 15 (symmetry), Lemma 16 (soundness of the certificate) | [DEMOSTRADO] | Sections 10.5 and 10.6 |
| Proposition 17 (the certificate exists) | [CERTIFICADO] | `stageB/vega/verify_vega.py`, files in `stageB/vega/certificate/` |
| Theorem A | [DEMOSTRADO], given Proposition 17 | Section 10.8 |
| Corollary B (graphs with property D₄) | [CONDICIONAL] on (ŁPR) | Section 1 |
| **For Theorem 1** | | |
| Lemma 3 (reduction to cores) | [DEMOSTRADO] | Section 5 |
| Lemma 5 (completeness of the enumeration) | [DEMOSTRADO] | Section 7 |
| There are exactly 41 cores with 3 to 13 vertices | [CERTIFICADO] | `stageB/enumerate_cores.py` |
| Lemma 6 (soundness of a cell certificate, symmetry included) | [DEMOSTRADO] | Section 8 |
| Proposition 7 (all 41 cores and the Clebsch graph have valid certificates) | [CERTIFICADO] | `stageB/verify_all.py`, `stageB/verify_cells.py`, files in `stageB/certificates/` |
| Theorem 1, Corollary 2 | [DEMOSTRADO], given the two [CERTIFICADO] rows | Sections 1 and 9 |
| Corollary 3 (graphs without a K₅-minor) | [CONDICIONAL] on (NNŠ) | Section 1 |

There are no conditional or numerical claims in the chain of proof of Theorem A, Theorem 1 and Corollary 2.

## 4. Notation and the weighted problem

All graphs are finite and simple. Let F be a graph with vertex set V and let w: V → [0,∞) be a weight function.
For X ⊆ V write w(X) = Σ_{v∈X} w_v, and N(v) for the neighbourhood of v. For f: V → [0,∞) put

  Q_F(f) = Σ_{uv∈E(F)} f_u f_v,

each edge being counted once. If w(V) = s, define

  β(F,w) = min { Q_F(f) : 0 ≤ f_v ≤ w_v for all v, Σ_v f_v = s/2 }.

The minimum exists: the set is nonempty (it contains w/2) and compact, and Q_F is continuous. A function f in this set
is called a *half* of w. For λ > 0 we have β(F,λw) = λ²β(F,w), since f ↦ λf maps halves of w to halves of λw.
We say that **F is good** if β(F,w) ≤ s²/50 for every weight function w: V → [0,∞), with s = w(V).

**Lemma 1 (from weights to graphs).** Let F be a good graph and s_v (v ∈ V(F)) nonnegative integers with sum n ≥ 1.
Let H be the blow-up of F with classes V_v of size s_v: vertices in different classes V_u, V_v are adjacent exactly
when uv ∈ E(F), and each class is independent. Then H has ⌊n/2⌋ vertices spanning at most n²/50 edges.

*Proof.*
1. Let m = ⌊n/2⌋ and let K be the set of all f with 0 ≤ f_v ≤ s_v and Σ f_v = m. It is nonempty and compact.
   Let μ = min_K Q_F.
2. μ ≤ n²/50. Since F is good, there is f with 0 ≤ f ≤ s, Σ f_v = n/2 and Q_F(f) ≤ n²/50. The function f' = (2m/n) f
   lies in K because 2m/n ≤ 1, and Q_F(f') ≤ Q_F(f) because (2m/n)² ≤ 1 and Q_F(f) ≥ 0.
3. μ is attained at an integer point. Among the minimisers of Q_F on K, choose f with the fewest non-integer
   coordinates. Suppose some coordinate is not an integer. The sum m is an integer, so there are two such coordinates
   u ≠ v. Consider g(τ) = Q_F(f + τ(e_u − e_v)), where e_u, e_v are unit vectors. The function f + τ(e_u − e_v) lies
   in K as long as f_u + τ ∈ [⌊f_u⌋, ⌈f_u⌉] and f_v − τ ∈ [⌊f_v⌋, ⌈f_v⌉], because s_u and s_v are integers. These
   conditions define an interval [τ₋, τ₊] with τ₋ < 0 < τ₊, and at each endpoint at least one of the coordinates u, v
   is an integer. The coefficient of τ² in g is −1 if uv ∈ E(F) and 0 otherwise, so g is concave. Hence
   min(g(τ₋), g(τ₊)) ≤ g(0) = μ. The endpoint where the smaller value is attained is a minimiser with fewer
   non-integer coordinates (all others are unchanged), a contradiction.
4. Let f be an integer minimiser. Choose f_v vertices in each class V_v. This gives m vertices, and they span
   Σ_{uv∈E(F)} f_u f_v = μ ≤ n²/50 edges. ∎

**Lemma 2 (homomorphisms).** If F is good and G is a graph on n ≥ 1 vertices with a homomorphism φ: G → F, then G has
⌊n/2⌋ vertices spanning at most n²/50 edges.

*Proof.* Put V_v = φ⁻¹(v) and s_v = |V_v|. Let H be the blow-up of F with these classes, on the vertex set V(G). If xy is
an edge of G, then φ(x)φ(y) is an edge of F, so xy is an edge of H. Hence E(G) ⊆ E(H), and any set of vertices spans at
most as many edges in G as in H. Lemma 1 gives the set. ∎

For Theorem A it remains to prove that **every Vega graph is good** (Section 10). For Theorem 1 it remains to prove that **every triangle-free graph F with at most 13 vertices is good, and that the Clebsch graph is good** (Sections 5 to 9).

## 5. Reduction to cores

A *maximal triangle-free* (mtf) graph is a triangle-free graph in which any two distinct non-adjacent vertices have a common neighbour.
Two distinct vertices are *twins* if they have the same neighbourhood; twins are non-adjacent, because a vertex is
not in its own neighbourhood. A *core* is an mtf graph without twins.

**Lemma 3.** If every core with at most k vertices is good, then every triangle-free graph with at least 1 and at most k vertices is good.

*Proof.* Let F be triangle-free with at most k vertices and w a weight function on V(F) with total s.
1. Adding an edge. Suppose x, y are distinct, non-adjacent and without a common neighbour. Then F' = F + xy is
   triangle-free. For every f ≥ 0, Q_F(f) ≤ Q_{F'}(f). So β(F,w) ≤ β(F',w).
2. After finitely many such steps we reach an mtf graph F₁ on the same vertices, with β(F,w) ≤ β(F₁,w).
3. Merging twins. Let u, u' be twins in an mtf graph F₁. Let F₂ = F₁ − u', w'_u = w_u + w_{u'}, and w' = w at the other vertices.
   The total is again s. Let f' be a half of w' with Q_{F₂}(f') = β(F₂,w'). Choose f_u ∈ [0,w_u] and f_{u'} ∈ [0,w_{u'}] with
   f_u + f_{u'} = f'_u, which is possible since 0 ≤ f'_u ≤ w_u + w_{u'}, and f = f' at the other vertices. Then f is a
   half of w. As u and u' are non-adjacent with equal neighbourhoods, Q_{F₁}(f) = Q_{F₂}(f'). So β(F₁,w) ≤ β(F₂,w').
4. F₂ is again mtf. It is triangle-free as an induced subgraph. Let x, y be distinct and non-adjacent in F₂. They have a
   common neighbour z in F₁. If z ≠ u', then z is in F₂. If z = u', then x and y are neighbours of u' and hence of u. Thus
   u is a common neighbour of x and y, u ∉ {x,y}, and u is in F₂.
5. Step 3 lowers the number of vertices, so repeating it ends in a core F* with at most k vertices, and with weights w* of
   total s such that β(F,w) ≤ β(F*,w*). By hypothesis β(F*,w*) ≤ s²/50. ∎

**Small cores.** A core with one vertex is K₁, and Q = 0. A core with two vertices is K₂, since two non-adjacent vertices
have no common neighbour. For K₂ with weights w₁ ≥ w₂ and total s, the half f = (s/2, 0) has Q = 0. So K₁ and K₂ are good.

## 6. Large independent sets (Razborov)

**Lemma 4.** Let F be a triangle-free graph and w a weight function with total 1. If some independent set I has
w(I) ≥ 2/5, then β(F,w) ≤ 1/50.

This is a weighted version of Corollary 3.7 of Razborov, *More about sparse halves in triangle-free graphs*
(arXiv:2104.09406). The proof below follows his proof of Theorem 3.6 and is included in full so that nothing is imported.

*Proof.* Let A be an independent set of maximum weight, a = w(A) ≥ 2/5. If a ≥ 1/2, choose f with 0 ≤ f ≤ w, supported
on A, with sum 1/2; then Q(f) = 0. Assume a < 1/2 from now on and put t = 1/2 − a, so 0 < t ≤ 1/10. For g: V → [0,∞) and X ⊆ V write g(X) = Σ_{v∈X} g_v.

*Step 1 (greedy extension).* For B ⊆ V and v ∉ B let e_B(v) = w(N(v) ∩ B). Start with B = A. While w(B) < 1/2 and some
v ∉ B has e_B(v) ≤ t, choose such a v and do the following.
 (i) If w(B) + w_v ≥ 1/2, stop with f = w on B, f_v = 1/2 − w(B), f = 0 elsewhere.
 (ii) Otherwise replace B by B ∪ {v}.
Each vertex v added with weight f_v contributes f_v e_B(v) ≤ t f_v to Q. In case (i), the total added weight is 1/2 − a = t, so
Q(f) ≤ t² ≤ 1/100 < 1/50 and we are done. So assume the process stops without case (i). Then we have a set B ⊇ A with, for b = w(B):

 (1) a ≤ b < 1/2; the sum of w_u w_v over edges uv inside B is at most t(b − a); and e_B(v) > t for every v ∉ B.

Write e(v) = e_B(v).

*Step 2 (the sets C and D).* Let C = {v ∉ B : e(v) > b/2}. C is independent: if u, v ∈ C were adjacent, N(u) ∩ B and
N(v) ∩ B would be disjoint because F is triangle-free, so e(u) + e(v) ≤ w(B) = b, contradicting e(u) + e(v) > b. By the choice of A,
w(C) ≤ a. Let D = V ∖ (B ∪ C). Then w(D) ≥ 1 − a − b =: d, and d > 0 since a, b < 1/2. Fix numbers 0 ≤ δ_x ≤ w_x for x ∈ D with
Σ_{x∈D} δ_x = d, and put δ_x = 0 for x ∉ D. For every x ∈ D

 (2) t < e(x) ≤ b/2.

Let c = 1/2 − b > 0. Note d − c = 1/2 − a = t > 0.

*Step 3 (case 1: some v ∈ B has δ(N(v)) ≥ c).* Choose g with 0 ≤ g ≤ δ, supported on N(v), with sum c. Let f = w on B and
f = g outside B. This is a half. N(v) is independent, so there is no contribution from edges inside the support of g. By (1) and (2),
Q(f) ≤ t(b − a) + (b/2)c =: C₁(b). Its derivative in b (for fixed a) is C₁'(b) = 3/4 − a − b ≤ 3/4 − 4/5 < 0, because
b ≥ a ≥ 2/5. So C₁(b) ≤ C₁(a) = (a/2)(1/2 − a).

*Step 4 (case 2: δ(N(v)) < c for every v ∈ B).* For v ∈ B let u = u(v) = δ(N(v)) and h = h(v) = c − u > 0, and
p = h/(d − u). Since u < c < d, the denominator is positive, and p ≤ 1 because h = c − u ≤ d − u. Define f^{(v)} = w on B,
δ on D ∩ N(v), pδ on D ∖ N(v), and 0 on C. The sum is b + u + p(d − u) = b + u + h = 1/2, and 0 ≤ f^{(v)} ≤ w, so f^{(v)} is a half.
Its cost Q(f^{(v)}) is the sum of these parts.
 - Edges inside B: at most t(b − a), by (1).
 - Edges between B and D ∩ N(v): exactly q(v) := Σ_{x∈D∩N(v)} δ_x e(x).
 - Edges between B and D ∖ N(v): Σ_{x∈D∖N(v)} pδ_x e(x) ≤ (b/2)h, by (2).
 - Edges inside D ∩ N(v): 0, since N(v) is independent.
 - Edges between D ∩ N(v) and D ∖ N(v): at most u·h, the product of the two total weights.
 - Edges inside D ∖ N(v): at most h²/4 by (3) below, applied to g = pδ restricted to D ∖ N(v), which has sum h.

 (3) *If F is triangle-free and g ≥ 0 has sum m, then Q(g) ≤ m²/4.* If m = 0 this is clear. For an edge xy, N(x) and N(y) are disjoint, so
 g(N(x)) + g(N(y)) ≤ m. Multiply by g_x g_y and sum over the edges: Σ_x g_x g(N(x))² ≤ m Q(g). By the Cauchy–Schwarz inequality,
 (Σ_x g_x g(N(x)))² ≤ m Σ_x g_x g(N(x))². The left side is (2Q(g))². So 4Q(g)² ≤ m²Q(g), which gives (3).

The parts depending on h satisfy, with h = c − u,

 (4) (b/2)h + uh + h²/4 = bc/2 + c²/4 + u(c − b)/2 − (3/4)u².

Now choose v ∈ B at random with probability w_v/b, and write E for the expectation. Let X = Σ_{x∈D} δ_x e(x) and y = E[u]. Exchanging sums,
 y = (1/b) Σ_{v∈B} w_v Σ_{x∈N(v)} δ_x = (1/b) Σ_{x∈D} δ_x e(x) = X/b, and
 E[q(v)] = (1/b) Σ_{v∈B} w_v Σ_{x∈D∩N(v)} δ_x e(x) = (1/b) Σ_{x∈D} δ_x e(x)².
By (2), (e(x) − t)(e(x) − b/2) ≤ 0, that is, e(x)² ≤ (t + b/2)e(x) − tb/2. Therefore

 (5) E[q(v)] ≤ (t + b/2)y − dt/2.

The right side of (4) is concave in u, so by Jensen's inequality its expectation is at most its value at u = y. Together,

 E[Q(f^{(v)})] ≤ Φ(y) := t(b − a) + (t + b/2)y − dt/2 + bc/2 + c²/4 + y(c − b)/2 − (3/4)y².

By (2), X ≤ db/2, so y ≤ d/2. We have Φ''(y) = −3/2 < 0 and Φ'(d/2) = (b − a)/4 ≥ 0. So Φ is nondecreasing on (−∞, d/2], and
Φ(y) ≤ Φ(d/2) =: S₁(b). For fixed a, S₁ is a quadratic polynomial in b with S₁'' = −3/8 < 0 and S₁'(a) = (1 − 3a)/2 < 0. So S₁ is decreasing
for b ≥ a, and S₁(b) ≤ S₁(a) = (a/2)(1/2 − a). Hence some v ∈ B has Q(f^{(v)}) ≤ (a/2)(1/2 − a).

*Step 5.* In both cases there is a half of cost at most (a/2)(1/2 − a). The derivative of this function of a is 1/4 − a < 0 for a ≥ 2/5, so it is at
most its value at a = 2/5, which is (1/5)(1/10) = 1/50. ∎

(The identities (4), Φ'(d/2) = (b−a)/4, S₁'' = −3/8, S₁'(a) = (1−3a)/2, S₁(a) = C₁(a) = (a/2)(1/2−a) and the
value 1/50 are re-checked exactly by `stageB/check_razborov_algebra.py`.)

## 7. The list of cores

**Lemma 5.** Let G be an mtf graph on n ≥ 2 vertices, v a vertex of G and D = N(v). There is an mtf graph H on V(G) ∖ {v} such that
G is obtained from H by deleting all edges of H with both ends in D and joining the new vertex v exactly to D.

*Proof.* G − v is triangle-free. Add edges to it as long as this creates no triangle. The result H is triangle-free and any two of its
non-adjacent vertices have a common neighbour in H, so H is mtf. Let xy be an edge of H that is not an edge of G. Since G is mtf, x and y have a common
neighbour z in G. If z ≠ v, then xz and yz are edges of G − v and so of H, and xyz is a triangle in H, a contradiction. So z = v and x, y ∈ D.
Conversely, no edge of G has both ends in D, because G is triangle-free. Hence E(G − v) is exactly the set of edges of H that do not have both ends in D. ∎

`stageB/enumerate_cores.py` starts from K₁ and, for n = 2, …, 13, runs over all mtf graphs H on n − 1 vertices (one from each isomorphism
class) and all sets D ⊆ V(H) with 1 ≤ |D| ≤ n/2. It keeps the resulting graphs that are mtf and in which v has minimum degree, one from each isomorphism class.
By Lemma 5, applied to a vertex v of minimum degree, this finds every mtf graph on n vertices up to isomorphism. Two facts justify the range of |D|:
an mtf graph on n ≥ 2 vertices has no isolated vertex (two non-adjacent vertices have a common neighbour), and a triangle-free graph has a
vertex of degree at most n/2 (if xy is an edge, N(x) and N(y) are disjoint). Replacing H by an isomorphic graph only relabels the results.

The numbers of mtf graphs found for n = 1, …, 13 are 1, 1, 1, 2, 3, 4, 6, 10, 16, 31, 61, 147, 392. They agree with OEIS A216783. The program asserts this agreement as a
cross-check; it can only make the program stop, and it is not used in the proof. The numbers of twin-free ones, the cores, are

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cores | 1 | 1 | 0 | 0 | 1 | 0 | 0 | 1 | 1 | 2 | 4 | 8 | 24 |

So there are 41 cores with 3 to 13 vertices. They include C₅ (n = 5), the Andrásfai graphs Γ₃ (n = 8) and Γ₄ (n = 11), the Petersen graph (n = 10), the Grötzsch graph
Υ₂−{y,r₀} (n = 11), Υ₂−y ≅ Υ₂−r₀ (n = 12) and Υ₂ (n = 13).

## 8. Cell certificates

Fix a triangle-free graph F with vertices 0, …, k−1. For an integer vector g = (g_0, …, g_{k−1}) and w ∈ ℝᵏ write g·w = Σ g_i w_i. Let s = s(w) = Σ w_i.
The files are described in `stageB/CERTIFICATE_FORMAT.md`. A certificate consists of a list of integer vectors, the *root forms*, a finite rooted binary tree, and data at its
leaves. Each inner node carries an integer vector h; one child adds the form h and the other adds −h. The *cell* of a node is the set of all w such that g·w ≥ 0 for all root forms
g and all forms g added on the path from the root to the node.

The verifier checks the following.

(V1) Root forms. The first k root forms are the unit vectors. Each other root form has one of two shapes:
 (a) 2s − 5w(I), for a set I that is independent in F;
 (b) w_a − w_b with a ≠ b. The forms of shape (b) are grouped by a; let a_1, …, a_r be the distinct values of a in order of appearance. For each form
 w_{a_i} − w_b, some automorphism of F fixes a_1, …, a_{i−1} and maps a_i to b.

(V2) Leaves. Let g_0, …, g_{m−1} be the forms of the leaf's cell. The leaf contains finitely many *strategies* j with rational weights L_j ≥ 0, Σ L_j = 1, and nonnegative rationals c_{ab}, d_l. A strategy is either
the function f^j(w) = w/2, or a pair (T,p) with T ⊆ V(F), p ∉ T, which stands for

  f^j(w) = w on T, f^j_p(w) = s/2 − w(T), f^j(w) = 0 elsewhere.

For a pair (T,p) the leaf contains nonnegative rational multipliers μ_a, ν_a such that all coefficients of the linear forms
s − 2w(T) − Σ μ_a (g_a·w) and 2w(T∪{p}) − s − Σ ν_a (g_a·w) are nonnegative. Finally, all coefficients (of w_i² and of w_i w_j, i < j) of the quadratic form

  R(w) = s²/50 − Σ_j L_j Q_F(f^j(w)) − Σ_{a,b} c_{ab} (g_a·w)(g_b·w) − Σ_l d_l (l·w)²

are nonnegative.

**Lemma 6 (soundness).** Suppose a triangle-free graph F has a certificate satisfying (V1) and (V2). Then F is good.

*Proof.*
1. Let w be a weight function on V(F) with total s. If s = 0, there is nothing to prove. By homogeneity (Section 4) and Lemma 4, applied to w/s, we may assume that w(I) < (2/5)s for every independent set I;
   otherwise β(F,w) ≤ s²/50 holds already. So all root forms of shape (a) are positive at w. The unit vectors give w_i ≥ 0.
2. Symmetry. For an automorphism π of F, let w^π be defined by (w^π)_v = w_{π(v)}. If f is a half of w^π, then v ↦ f_{π⁻¹(v)} is a half of w with the same cost. So β(F,w^π) = β(F,w). Also
   w^π(I) = w(π(I)) and π(I) is independent, so step 1 holds for w^π too. We claim that there is an automorphism π for which all forms of shape (b) are nonnegative at w^π.
   Let Γ_i be the group of automorphisms fixing a_1, …, a_i, and Γ_0 the group of all automorphisms. Put w⁰ = w. For i = 1, …, r choose π_i ∈ Γ_{i−1} for which (w^{i−1})_{π_i(a_i)} is as large as possible, and let
   w^i = (w^{i−1})^{π_i}, that is, (w^i)_v = (w^{i−1})_{π_i(v)}.
   - After step i, (w^i)_{a_i} ≥ (w^i)_{σ(a_i)} for every σ ∈ Γ_{i−1}: the right side is (w^{i−1})_{π_i(σ(a_i))} with π_iσ ∈ Γ_{i−1}, and the left side is the maximum of such values.
   - A later step i' > i keeps this property. Let w' = (w^i)^ρ with ρ ∈ Γ_i the composition of the later automorphisms (all of them lie in Γ_i, which is a group). Then w'_{a_i} = (w^i)_{a_i}, since ρ fixes a_i, and
     w'_{σ(a_i)} = (w^i)_{ρσ(a_i)} ≤ (w^i)_{a_i}, since ρσ ∈ Γ_{i−1}.
   At the end, w^r satisfies w_{a_i} ≥ w_{σ(a_i)} for all i and all σ ∈ Γ_{i−1}. By (V1)(b), these include all forms of shape (b). Replace w by w^r.
3. Now w lies in the root cell. At an inner node with vector h, h·w ≥ 0 or −h·w ≥ 0, so w lies in the cell of at least one child. Going down the finite tree, w lies in the cell of some leaf.
4. Let g_0, …, g_{m−1} be the forms of this leaf's cell, so g_a·w ≥ 0 for all a. For each strategy (T,p), the first condition on multipliers shows s − 2w(T) ≥ 0: it is a nonnegative combination of the numbers g_a·w plus a
   linear form with nonnegative coefficients evaluated at w ≥ 0. So f_p = s/2 − w(T) ≥ 0. In the same way 2w(T∪{p}) − s ≥ 0, so f_p ≤ w_p. The sum of f^j(w) is w(T) + s/2 − w(T) = s/2. Hence f^j(w) is a half of w. The function w/2 is
   a half of w without any condition.
5. R(w) ≥ 0 since w ≥ 0 and all coefficients of R are nonnegative. The products (g_a·w)(g_b·w) and the squares are nonnegative at w. So Σ_j L_j Q_F(f^j(w)) ≤ s²/50. Since L_j ≥ 0 and Σ L_j = 1, some j has Q_F(f^j(w)) ≤ s²/50.
   Therefore β(F,w) ≤ s²/50. ∎

**Proposition 7 (computer-checked).** Each of the 41 cores with 3 to 13 vertices, and the Clebsch graph, has a certificate satisfying (V1) and (V2).

*Verification.* `stageB/verify_all.py 13` enumerates the cores with `enumerate_cores.py`, checks that each of them is isomorphic to the graph of some file in `stageB/certificates/`, does the same for the Clebsch graph and the Vega graphs of index 2 built from their definitions (`stageB/named_graphs.py`), and checks (V1), (V2) and the tree structure of
every file with `verify_cells.py`. This program uses only the Python standard library and integer arithmetic. In a file, rational numbers are stored as integers with a common denominator, and the program compares coefficients as integers. It shares no
code with the programs that found the certificates. Before any arithmetic it checks that the file contains nothing but
integers, strings, lists and records of the expected shape. The self-test accepts a genuine certificate and must reject eleven tampered copies (for example: the constant 1/51 instead of 1/50 with the same data, a missing leaf, a wrong weight, a wrong product term, a negative multiplier,
missing validity multipliers, a dependent set in a root form, an unjustified symmetry form, floating-point entries, extra fields) and a forged file kept in `stageB/forged/`. The program does not trust the search in any way: floating-point numbers were used only to guess the certificates.
A second verifier, `stageB/second_verifier.py`, was written from scratch by a separate reviewer from the format description. It uses another method (exact evaluation at the points e_i and e_i + e_j). It is optional because it needs the package `networkx`.
A third one, `stageB/third_verifier.cpp`, was written in C++ by the referee of a second review. The three programs accept all 42 files.

*History.* An earlier version of `verify_cells.py` compared the unit vectors with `==` only. In Python 1.0 == 1, so floating-point entries could enter the arithmetic, and the reviewer built forged certificates that this version accepted.
The forged file is now part of the self-test. All certificates listed below were checked with the corrected program.

The certificates are the following. The names were found by an isomorphism test with the graph built from its definition.

| k | edges | graph6 | automorphisms | leaves | name | file |
|---|---|---|---|---|---|---|
| 5 | 5 | `` DUW `` | 10 | 1 | C₅ = Γ₂ | `k5_5470276c.jsonl.xz` |
| 8 | 12 | `` GCrb`o `` | 16 | 11 | Γ₃ | `k8_3a1d5d17.jsonl.xz` |
| 9 | 14 | `` H?q`qjo `` | 8 | 28 |  | `k9_8e24a34d.jsonl.xz` |
| 10 | 15 | `` ICOf@pSb? `` | 120 | 1 | Petersen | `k10_e0e36d63.jsonl.xz` |
| 10 | 17 | `` I?`FBqsF_ `` | 4 | 104 |  | `k10_f3fd97a0.jsonl.xz` |
| 11 | 19 | `` JCOf@pSb?{? `` | 24 | 121 |  | `k11_9d9e7f70.jsonl.xz` |
| 11 | 20 | `` J?BD@g]Qvo? `` | 10 | 508 | Υ₂−{y,r₀} (Grötzsch graph) | `k11_5593abda.jsonl.xz` |
| 11 | 21 | `` J?`F?|wlF_? `` | 4 | 601 |  | `k11_c5f05a50.jsonl.xz` |
| 11 | 22 | `` J?bFF`wN?{? `` | 22 | 133 | Γ₄ | `k11_21c06c5a.jsonl.xz` |
| 12 | 23 | `` K?`@F?{UckBw `` | 6 | 876 |  | `k12_e66c067a.jsonl.xz` |
| 12 | 23 | `` K?`@F@wlEcBw `` | 12 | 1102 |  | `k12_21362c88.jsonl.xz` |
| 12 | 24 | `` K?BD@g]UeQ^? `` | 2 | 2336 |  | `k12_304913dd.jsonl.xz` |
| 12 | 24 | `` K?BD@j_QvoBs `` | 4 | 1723 | Υ₂−y | `k12_c7d8e57d.jsonl.xz` |
| 12 | 24 | `` K?`DFAsNAsBw `` | 2 | 1558 |  | `k12_bed11a28.jsonl.xz` |
| 12 | 24 | `` K?`FAo]]DgSg `` | 8 | 1760 |  | `k12_2628806b.jsonl.xz` |
| 12 | 24 | `` K?`FE`wl?{Dg `` | 48 | 832 |  | `k12_a42d7c2f.jsonl.xz` |
| 12 | 25 | `` K?AFE_]JVoN_ `` | 4 | 1450 |  | `k12_d93a61c4.jsonl.xz` |
| 13 | 24 | `` L?`@?boNAsOwYO `` | 48 | 56 |  | `k13_0b892f68.jsonl.xz` |
| 13 | 25 | `` L?`@Cbod`wHWJO `` | 4 | 820 |  | `k13_f5a2aa73.jsonl.xz` |
| 13 | 26 | `` L?`DE`gl@YJODg `` | 52 | 1421 |  | `k13_93648bca.jsonl.xz` |
| 13 | 27 | `` L??EDagRQhFo~? `` | 4 | 4098 |  | `k13_c4284cd4.jsonl.xz` |
| 13 | 27 | `` L??FEagF`YIc~? `` | 12 | 1644 |  | `k13_61b96c64.jsonl.xz` |
| 13 | 27 | `` L?AA@BoNayRWBw `` | 6 | 3193 |  | `k13_da8e58f1.jsonl.xz` |
| 13 | 27 | `` L?ABAaJF`Y^?\G `` | 2 | 6622 |  | `k13_00e86e13.jsonl.xz` |
| 13 | 27 | `` L?ABCfGF`h^?ZO `` | 2 | 12756 |  | `k13_6bec6752.jsonl.xz` |
| 13 | 27 | `` L?ABE`cJO{^?eg `` | 2 | 9480 |  | `k13_3f150010.jsonl.xz` |
| 13 | 27 | `` L?BDA_NNAsTG}? `` | 2 | 7241 |  | `k13_04a8b07c.jsonl.xz` |
| 13 | 27 | `` L?BDB?{{AsRGBs `` | 12 | 3029 |  | `k13_49a80161.jsonl.xz` |
| 13 | 27 | `` L?`@EboUckDgBw `` | 2 | 7293 |  | `k13_7388ef5b.jsonl.xz` |
| 13 | 27 | `` L?`@F?kQ_}YSlC `` | 12 | 1912 |  | `k13_89eabbc4.jsonl.xz` |
| 13 | 27 | `` L?`@F?k]CkBwsg `` | 4 | 7830 |  | `k13_b5746117.jsonl.xz` |
| 13 | 28 | `` L??E@egTH{Xg~? `` | 4 | 2053 |  | `k13_f767b11e.jsonl.xz` |
| 13 | 28 | `` L?AADBoVTsFoBw `` | 1 | 8242 |  | `k13_851e41f5.jsonl.xz` |
| 13 | 28 | `` L?AAF@S}?}TSN_ `` | 1 | 19815 |  | `k13_4611cd96.jsonl.xz` |
| 13 | 28 | `` L?AAFBO^?}VOJg `` | 8 | 3255 |  | `k13_cc759c42.jsonl.xz` |
| 13 | 28 | `` L?ABE_lef_N_Bq `` | 1 | 14337 |  | `k13_0c1341ce.jsonl.xz` |
| 13 | 28 | `` L?ABEaYF`Y^?^? `` | 4 | 5749 |  | `k13_20f78333.jsonl.xz` |
| 13 | 28 | `` L?AEB@sLfoBwa[ `` | 2 | 6074 |  | `k13_917c2073.jsonl.xz` |
| 13 | 28 | `` L?AEBAX{BwFoBs `` | 2 | 6752 |  | `k13_f3488bf9.jsonl.xz` |
| 13 | 28 | `` L?`DAboU`w@{hS `` | 8 | 1667 | Υ₂ | `k13_a0413d10.jsonl.xz` |
| 13 | 29 | `` L?AAFBo^DsBwBw `` | 4 | 1787 |  | `k13_2376ea1e.jsonl.xz` |
| 16 | 40 | `` Or`HOm@OhHBBEGHCgPSAJ `` | 1920 | 11652 | Clebsch | `k16_clebsch.jsonl.xz` |

Total: 42 files, 161923 leaves.

(Υ₂−r₀ is isomorphic to Υ₂−y; the program finds the same file for both.)

## 9. Proof of Theorem 1

Every core with 3 to 13 vertices is good, by Proposition 7 and Lemma 6; K₁ and K₂ are good by the end of Section 5. So every triangle-free graph with 1 to 13 vertices is good, by Lemma 3. The Clebsch graph is good by Proposition 7 and Lemma 6; it is triangle-free, which the programs check. Lemma 2 gives Theorem 1. ∎
(If n ≥ 1 and G has a homomorphism to F, then F has at least one vertex.)

**Sharpness.** The constant 1/50 cannot be lowered in Theorem 1(a). This is well known and is not used here: for C₅ with weights 1/5 each, every half costs at least 1/50 (exact computation in `pilot/`), and the balanced blow-ups of C₅ show it for graphs.

## 10. Proof of Theorem A (Vega graphs of every index)

From the previous sections this section uses only Section 4 (the definitions, Lemma 1 and Lemma 2) and, from Section 6, Lemma 4 and statement (3) inside its proof. Letters such as g, h and N are local: each lemma says what they mean in it. "Good" and β are defined in Section 4. The idea is that a Vega graph is a finite word plus eight outer
vertices, and that cutting the word once, at half of its weight, leaves a bounded amount of information (26 numbers) that is enough to find a cheap half.

### 10.1 Words

Let ℤ/3 = {0,1,2} with addition modulo 3. A *word* is a finite sequence W = (t_1, …, t_N) with t_i ∈ ℤ/3; the t_i are its *letters* and t_i is the *type* of the letter in position i. The graph **F(W)** has N *inner* vertices, the positions 1, …, N, and eight *outer* vertices
A_0, A_1, A_2, U_0, U_1, U_2, x, y. Its edges are:

 (E1) inner positions p < q are adjacent exactly when t_q = t_p + 1;
 (E2) an inner position p is adjacent to A_k and to U_k for k = t_p, and to no other outer vertex;
 (E3) A_j and U_k are adjacent exactly when j ≠ k; x is adjacent to A_0, A_1, A_2 and y; y is adjacent to U_0, U_1, U_2 and x. There are no other edges between outer vertices.

(In the programs A_0, A_1, A_2, U_0, U_1, U_2 are called a, b, c, u, v, w.)

**Lemma 8.** (a) F(W) is triangle-free for every word W. (b) Every Vega graph of index i ≥ 2 is isomorphic to an induced subgraph of F(W_i), where W_i = (0,1,2,0,1,2,…,0,1) has length 3i − 1.

*Proof.*
(a) Three inner positions p < q < r cannot be pairwise adjacent: t_q = t_p + 1 and t_r = t_q + 1 give t_r = t_p + 2 ≠ t_p + 1. Two adjacent inner positions have different types, and an outer vertex is adjacent only to inner positions of one type, so no triangle has exactly
two inner vertices. The outer neighbours of an inner position of type k are A_k and U_k, which are not adjacent by (E3), so no triangle has exactly one inner vertex. For outer triangles: the outer neighbours of x are A_0, A_1, A_2, y, and no two of them are adjacent; the outer neighbours of y are
U_0, U_1, U_2, x, and no two of them are adjacent. So a triangle would lie inside {A_0,A_1,A_2,U_0,U_1,U_2}, but every edge there joins some A_j to some U_k.
(b) We use the definition in Section 2 of arXiv:2612.17292. The Andrásfai graph Γ_i has vertices r_0..r_{i−1}, b_0..b_{i−1}, g_0..g_{i−2}; the pairs with the same letter are not adjacent, and
r_j b_k is an edge iff j ≤ k, b_k g_l is an edge iff k ≤ l, g_l r_j is an edge iff l < j. The graph Υ_i is Γ_i plus vertices x_c, y_c for each colour c ∈ {r,b,g}, both joined to all vertices of colour c, with x_c y_d an edge iff c ≠ d, and two adjacent vertices x, y with x joined to x_r, x_b, x_g and y joined to y_r, y_b, y_g.
Send r_j, b_k, g_l to the positions 3j+1, 3k+2, 3l+3 of W_i. This is a bijection onto the positions 1, …, 3i−1, and the types are 0, 1, 2.
 Two positions of types 0 and 1 are adjacent iff the one of type 0 comes first: 3j+1 < 3k+2 iff j ≤ k. Positions of types 1 and 2 are adjacent iff the one of type 1 comes first: 3k+2 < 3l+3 iff k ≤ l. Positions of types 2 and 0 are adjacent iff the one of type 2 comes first: 3l+3 < 3j+1 iff l < j.
 Send x_r, x_b, x_g to A_0, A_1, A_2, send y_r, y_b, y_g to U_0, U_1, U_2, and x, y to x, y. By (E2) and (E3) this is an isomorphism from Υ_i to F(W_i). The other Vega graphs of index i are Υ_i − y, Υ_i − r_0 and Υ_i − {y, r_0}, which are induced subgraphs of Υ_i. ∎

So it is enough to prove that **F(W) is good for every word W** (Section 10.8).

### 10.2 Arcs of a circular order

**Lemma 9.** Let F be a graph, S a set of vertices with weights μ(v) ≥ 0 and total m = μ(S) > 0, and fix a cyclic order of S. Cut a circle of length m into consecutive half-open arcs K_v, v ∈ S, of lengths μ(v), in this cyclic order. For a real number t let v(t) be the vertex whose arc contains t modulo m.
Let g(t) be the largest number g ∈ [0, m] such that the vertices v(y), y ∈ [t, t+g), are pairwise non-adjacent, and let ḡ = (1/m)∫_0^m g(t) dt. Then for every h with 0 ≤ h ≤ m there is a function f with 0 ≤ f ≤ μ on S, f = 0 outside S, Σ f = h and

  Q_F(f) ≤ ½ · max(0, h − ḡ)².

*Proof.*
1. The maximum in the definition of g exists: if every g' < g has the property then so does g, because [t, t+g) is the union of the intervals [t, t+g'). Also g has period m. Put G(t) = t + g(t). G is nondecreasing: let t < t'. If t' ≥ G(t) then G(t') ≥ t' ≥ G(t). If t' < G(t) then [t', G(t)) is contained in
 [t, G(t)) and has length less than m, so g(t') ≥ G(t) − t' and G(t') ≥ G(t). In particular g is measurable.
2. For real x let f_x(v) be the length of {t ∈ [x, x+h] : v(t) = v}. Since h ≤ m, 0 ≤ f_x(v) ≤ μ(v), and Σ_v f_x(v) = h. Let c(x) = Q_F(f_x). This is the area of the set of pairs (t, t') with x ≤ t < t' ≤ x+h and v(t), v(t') adjacent. For such a pair t' ≥ G(t), because v(t) and v(t') are both met by [t, G(t)) if t' < G(t). Hence
 c(x) ≤ ∫_x^{x+h} max(0, x + h − G(t)) dt.
3. Since G is nondecreasing, the set of t ∈ [x, x+h] with G(t) < x+h is an interval that starts at x or is empty. Let V(x) ∈ [0, h] be its length. Then
 c(x) ≤ ∫_x^{x+V(x)} (x + h − t − g(t)) dt = hV(x) − V(x)²/2 − ∫_x^{x+V(x)} g(t) dt.
4. If h ≤ ḡ, some t has g(t) ≥ ḡ ≥ h, because ḡ is the mean of g. The vertices met by [t, t+h) are pairwise non-adjacent, and [t, t+h] has one more point, so c(t) = 0.
5. Let h > ḡ. Put x_0 = 0, V_j = V(x_j), x_{j+1} = x_j + V_j, and for N ≥ 1 let L = x_N = Σ_{j<N} V_j. By the Cauchy–Schwarz inequality Σ_{j<N} V_j² ≥ L²/N. The interval [0, L] contains ⌊L/m⌋ full periods and g ≥ 0, so ∫_0^L g ≥ ⌊L/m⌋·mḡ ≥ (L/m − 1)mḡ = Lḡ − mḡ. Adding step 3 for x_0, …, x_{N−1},
 Σ_{j<N} c(x_j) ≤ hL − L²/(2N) − Lḡ + mḡ = N[(h − ḡ)(L/N) − ½(L/N)²] + mḡ ≤ N·½(h − ḡ)² + mḡ,
 because αλ − λ²/2 ≤ α²/2 for all real α, λ. So some j has c(x_j) ≤ ½(h − ḡ)² + mḡ/N.
6. N was arbitrary, so inf c ≤ ½(h − ḡ)². The function c is continuous (each f_x(v) is a continuous function of x) and has period m, so the infimum is attained. ∎

### 10.3 Normal form and the 26 numbers

A *weighted word* is a word W with a weight function μ on the vertices of F(W). Let s be its total weight. It is in **normal form** if W is written as a concatenation W⁰W¹ such that the letters of W⁰ (*part 0*) and the letters of W¹ (*part 1*) have the same total weight, and each part contains at least one letter of each type.

**Lemma 10.** For every weighted word (W, μ) there is a weighted word (W', μ') in normal form with the same total weight and β(F(W'), μ') = β(F(W), μ).

*Proof.* We use two operations.
(i) *Splitting.* Replace a letter p by two consecutive letters p', p'' of the same type, with weights that add up to μ(p). In the new graph p' and p'' are not adjacent (equal types) and, by (E1) and (E2), each of them has the same neighbours as p had. If f' is a half of the new weights, then f(p) = f'(p') + f'(p''), f = f' elsewhere, is a half of the
old ones with the same cost. If f is a half of the old weights, put f'(p') = f(p)μ'(p')/μ(p) and f'(p'') = f(p)μ'(p'')/μ(p) (both 0 if μ(p) = 0): this is a half of the new weights with the same cost. So β does not change.
(ii) *Inserting a letter of weight 0* anywhere. The old graph is the new one minus a vertex p, and every half f' of the new weights has f'(p) = 0. So β does not change.
Let M be the total weight of the letters. If M = 0, cut W anywhere. If M > 0, let p be the first position with μ(1) + … + μ(p) ≥ M/2. If equality holds, cut after p; otherwise split p so that the letters up to p' have total weight exactly M/2, and cut between p' and p''. Finally insert in each part letters of weight 0 for the types that are missing. ∎

**Blocks.** Let (W⁰W¹, μ) be in normal form. Its vertices are divided into 14 *blocks*: the eight outer vertices, one block each, and for k ∈ ℤ/3, j ∈ {0,1} the block **(k,j)** of all letters of type k in part j. By (E1)–(E3) two different blocks B, D are in one of three relations:
 - *joined*: all pairs are adjacent. This holds for the pairs of outer vertices in (E3), for the outer block A_k or U_k and the inner block (k,j), and for the blocks (k,0) and (k+1,1);
 - *partial*: the blocks (k,j) and (k+1,j). A letter p of the first and a letter q of the second are adjacent iff p comes before q;
 - *unrelated*: no pair is adjacent. This holds for all the remaining pairs. In particular (k,1) and (k+1,0) are unrelated, because all letters of part 0 come before all letters of part 1.
There are no edges inside a block. We say that two blocks *touch* if they are joined or partial. There are 6 partial pairs.

Write w_B for the total weight of a block. For a function φ on the letters of an inner block P let E_P φ be its mean: Σ_{p∈P} μ(p)φ(p)/w_P if w_P > 0, and the arithmetic mean if w_P = 0 (P is not empty). For blocks P, Q that form a partial pair, in any order, let

  z_{P→Q} = E_P [ μ(N(p) ∩ Q) ].

The 14 numbers w_B and the 12 numbers z_{P→Q} are the **26 numbers** of the weighted word; ω ∈ ℝ²⁶ denotes the vector they form. All of them are ≥ 0, and s = Σ_B w_B. For a set of blocks 𝓑 write w(𝓑) for the sum of their weights.

**Lemma 11 (linear inequalities).** Suppose that a weighted word is in normal form and that every independent set of F(W) has weight at most 2s/5. Then the 26 numbers satisfy the following, where for each type k we put 𝒵_k = { {A_k, U_k}, {A_k, y}, {U_k, x} }.
 (L1) w_Q − z_{P→Q} ≥ 0 for every partial pair, in both orders.
 (L2) 2s − 5w(𝓘) ≥ 0 for every set 𝓘 of blocks no two of which touch.
 (L3) Σ_k w_{(k,1)} − Σ_k w_{(k,0)} = 0.
 (L4) For every inner block P = (k,j) and every Z ∈ 𝒵_k: 2s − 5( Σ w_Q + Σ z_{P→Q} + w(Z) ) ≥ 0, where the first sum is over the inner blocks Q joined to P and the second one over the inner blocks Q that form a partial pair with P.
 (L5) For every inner block P = (k,j) and every Z ∈ 𝒵_{k+2}: 4s − 5w_P − 10( Σ_{i>j} w_{(k,i)} + Σ_{i≤j} w_{(k+1,i)} − z_{P→(k+1,j)} + w(Z) ) ≥ 0.
 (L6) For every inner block P = (k,j) and every Z ∈ 𝒵_{k+1}: 4s − 5w_P − 10( Σ_{i<j} w_{(k,i)} + Σ_{i≥j} w_{(k−1,i)} − z_{P→(k−1,j)} + w(Z) ) ≥ 0.

*Proof.* (L1): each value μ(N(p)∩Q) is at most w_Q. (L2): the union of the blocks in 𝓘 is independent. (L3) is part of the normal form.
Note first that each Z ∈ 𝒵_k consists of two non-adjacent outer vertices by (E3), and that by (E2) the only inner positions adjacent to a vertex of Z are positions of type k.
(L4): let p ∈ P. The inner neighbours of p form an independent set, by Lemma 8(a). They have types k+1 and k−1, so no vertex of Z is adjacent to them. So the inner neighbours of p together with Z form an independent set, whose weight is at most 2s/5. The part of it in an inner block Q is w_Q if Q is joined to P, μ(N(p)∩Q) if the pair is
partial, and 0 if Q is unrelated to P. Take the mean over P and multiply by 5.
(L5): let p ∈ P. Consider the set I(p) of all positions q ≥ p of type k and all positions r < p of type k+1. It is independent: positions of the same type are not adjacent, and if r < p ≤ q with t_r = k+1 and t_q = k, then t_q = t_r + 1 would mean k = k+2, which is false. The types in I(p) are k and k+1, so by the remark no vertex of Z ∈ 𝒵_{k+2} is adjacent to
I(p). Hence μ(I(p)) + w(Z) ≤ 2s/5. The weight of I(p) is the sum of: Σ_{i>j} w_{(k,i)}, for the later parts; the weight λ(p) of the letters q ≥ p of P; Σ_{i<j} w_{(k+1,i)}, for the earlier parts; and the weight of the letters of (k+1,j) before p, which is w_{(k+1,j)} − μ(N(p) ∩ (k+1,j)) because the letters of type k+1 after p are exactly the neighbours of p in
that block. The mean of λ is at least w_P/2: if w_P > 0 it equals (1/w_P) Σ_{p≤q in P} μ(p)μ(q) = (w_P² + Σ_{p∈P} μ(p)²)/(2w_P) ≥ w_P/2, and if w_P = 0 then λ = 0 = w_P/2. Take the mean of μ(I(p)) + w(Z) ≤ 2s/5 over P and multiply by 10.
(L6): let p ∈ P. Consider the set of all positions q ≤ p of type k and all positions r > p of type k−1. It is independent: positions of the same type are not adjacent, and if q ≤ p < r with t_q = k and t_r = k−1, then t_r = t_q + 1 would mean k − 1 = k + 1, which is false. The types are k and k−1, so no vertex of Z ∈ 𝒵_{k+1} is adjacent to the set.
Its weight is the sum of Σ_{i<j} w_{(k,i)}, the weight λ'(p) of the letters q ≤ p of P, Σ_{i>j} w_{(k−1,i)}, and the weight of the letters of (k−1,j) after p, which is w_{(k−1,j)} − μ(N(p) ∩ (k−1,j)) because the letters of type k−1 before p are exactly the neighbours of p in that block. The mean of λ' is at least w_P/2 by the same formula, since
Σ_{q≤p in P} μ(p)μ(q) is the same sum. Take the mean over P and multiply by 10. ∎

**Lemma 12 (quadratic relations).** For every weighted word in normal form:
 (Q1) for j ∈ {0,1}: (Σ_k w_{(k,j)})² − 4 Σ_k w_{(k,j)} z_{(k,j)→(k+1,j)} ≥ 0;
 (Q2) w_P z_{P→Q} = w_Q z_{Q→P} for every partial pair, and both sides equal e(P,Q) := Σ μ(p)μ(q) over the edges pq with p ∈ P, q ∈ Q;
 (Q3) for j ∈ {0,1} and k ∈ ℤ/3, with A = (k,j), B = (k+1,j), D = (k+2,j): 2w_A w_B − w_A z_{A→B} − w_A z_{D→B} − w_B z_{D→A} ≥ 0.

*Proof.* (Q2): if w_P > 0, then w_P z_{P→Q} = Σ_{p∈P} μ(p)μ(N(p)∩Q) = e(P,Q). If w_P = 0, all weights in P are 0 and both w_P z_{P→Q} and e(P,Q) are 0. The definition of e is symmetric in P and Q.
(Q1): the graph induced on part j is triangle-free with total weight Σ_k w_{(k,j)}, and by (Q2) its cost Σ μ(p)μ(q) over edges is Σ_k w_{(k,j)} z_{(k,j)→(k+1,j)}. Apply (3) of Section 6.
(Q3): let d ∈ D, α = μ(N(d)∩A), β' = μ(N(d)∩B). There are no edges between N(d)∩A and N(d)∩B, because F(W) is triangle-free. So w_A w_B − e(A,B) ≥ αβ'. Also 0 ≤ α ≤ w_A and 0 ≤ β' ≤ w_B, so (w_A − α)(w_B − β') ≥ 0, that is, αβ' ≥ w_Aβ' + w_Bα − w_A w_B. Together 2w_A w_B − e(A,B) − w_Aβ' − w_Bα ≥ 0. Take the mean over D, and use (Q2) for e(A,B). ∎

### 10.4 The halves

**Lemma 13 (block halves).** Let a weighted word be in normal form.
(a) f = μ/2 is a half, of cost C(∗) = ¼( Σ w_B w_D + Σ w_P z_{P→Q} ), where the first sum is over all joined pairs {B,D} and the second one over the partial pairs, each taken once, in the order P = (k,j), Q = (k+1,j).
(b) Let T be a set of blocks, P a block not in T, and r = s/2 − w(T). If 0 ≤ r ≤ w_P, there is a half of cost
 C(T,P) = Σ_{joined {B,D}⊆T} w_B w_D + Σ_{partial {B,D}⊆T} w_B z_{B→D} + r( Σ_{B∈T joined to P} w_B + Σ_{B∈T partial with P} z_{P→B} ),
 where in the second sum each partial pair is taken once, in the order B = (k,j), D = (k+1,j).

*Proof.* (a) The cost of μ/2 is a quarter of the cost of μ; use (Q2). (b) Let f = μ on the blocks of T, f = (r/w_P)μ on P (f = 0 on P if w_P = 0; then r = 0), and f = 0 elsewhere. Then 0 ≤ f ≤ μ and Σ f = w(T) + r = s/2. The edges between two blocks of T contribute w_B w_D or e(B,D) = w_B z_{B→D}. The edges between P and a block B ∈ T contribute (r/w_P)w_P w_B = r w_B if the
pair is joined and (r/w_P)e(P,B) = r z_{P→B} if it is partial; if w_P = 0 both are 0, as r = 0. There are no edges inside P. ∎

**Lemma 14 (arc halves).** Let a weighted word be in normal form with s > 0. Let 𝒪 be a set of blocks and (B_1, …, B_q), q ≥ 1, a sequence of different blocks not in 𝒪, such that no two blocks of 𝒪 touch and no block of 𝒪 touches any B_a. Put m = Σ_a w_{B_a}. Define J ≥ 0 as the sum over a = 1, …, q of
the numbers J_a computed as follows. Start with J_a = ½ w_{B_a}². Go through the other blocks D of the sequence in cyclic order, starting after B_a and ending before B_a.
 – If D touches one of the blocks strictly between B_a and D (those already passed), or D is joined to B_a, or B_a = (k+1,j) and D = (k,j) for some k, j: stop.
 – If B_a = (k,j) and D = (k+1,j) for some k, j: add w_{B_a}w_D − w_{B_a}z_{B_a→D} to J_a and stop.
 – Otherwise add w_{B_a}w_D to J_a and continue.
Let C(𝒪; B_1,…,B_q) = s²/50 + (1/5)( m(3s/10 − w(𝒪)) − J ). If w(𝒪) ≤ 2s/5, w(𝒪) + m ≥ s/2 and C(𝒪; B_1,…,B_q) ≤ s²/50, then β(F(W), μ) ≤ s²/50.

*Proof.*
1. Let S be the union of the blocks B_a. Order S cyclically: first the letters of B_1, then those of B_2, and so on, and inside each inner block the letters in the order of the word. Put h = s/2 − w(𝒪). Then h ≥ s/10 > 0 and h ≤ m, so m > 0. Let g and ḡ be as in Lemma 9.
2. mḡ = ∫_0^m g ≥ J. It is enough to bound the integral of g over the arc of the circle that belongs to B_a from below by J_a. Let t be a point of the arc of a vertex p ∈ B_a, and let D_1, …, D_c be the blocks for which the procedure for B_a added a term, in this order. Follow the circle from t. First comes the rest of the arc of B_a, whose
 vertices are pairwise non-adjacent. Then come all of D_1, …, D_{c'}, where c' = c if no term of the second kind was added and c' = c − 1 if the last term D_c is of the second kind; none of these blocks touches B_a or an earlier one of them. In the second case, B_a = (k,j) and D_c = (k+1,j) with letters in word order, and D_c
 does not touch D_1, …, D_{c−1}. The letters of D_c before p come first in D_c. They are not adjacent to any letter q ≥ p of B_a, because in a partial pair the letter of type k must come first. So the interval that starts at t and ends after these letters meets only pairwise non-adjacent vertices. Its length is at most m, since the blocks are
 different and the part of B_a before t is not included. So g(t) is at least the length of the rest of B_a after t, plus Σ_{i≤c'} w_{D_i}, plus, in the second case, w_{D_c} − μ(N(p) ∩ D_c). Integrate over the arc of B_a, which has length w_{B_a}: the first term gives ½w_{B_a}², the second one gives Σ w_{B_a}w_{D_i}, and the third one gives
 Σ_{p∈B_a} μ(p)(w_{D_c} − μ(N(p)∩D_c)) = w_{B_a}w_{D_c} − w_{B_a}z_{B_a→D_c} by (Q2). The sum is J_a.
3. The assumption C ≤ s²/50 says m(3s/10 − w(𝒪)) ≤ J ≤ mḡ. Divide by m > 0: 3s/10 − w(𝒪) ≤ ḡ, that is, h − ḡ ≤ s/5. By Lemma 9 there is a function f on S with 0 ≤ f ≤ μ, Σ f = h and Q(f) ≤ ½(s/5)² = s²/50.
4. Add f = μ on the blocks of 𝒪. The sum is w(𝒪) + h = s/2, so this is a half. No vertex of a block in 𝒪 is adjacent to a vertex of 𝒪 or of S, so the cost is still at most s²/50. ∎

Note that C(𝒪; B_1,…,B_q) is not claimed to be the cost of a half. It is a quadratic form in the 26 numbers with the property stated in the lemma, which is all that is used.

### 10.5 Symmetry

**Lemma 15.** Let π be a permutation of ℤ/3 and ε ∈ {0,1}. Define a permutation γ = γ_{π,ε} of the 14 blocks: γ(k,j) = (π(k), j) if π is even and (π(k), 1−j) if π is odd; if ε = 0, γ(A_k) = A_{π(k)}, γ(U_k) = U_{π(k)}, γ(x) = x, γ(y) = y; if ε = 1, γ(A_k) = U_{π(k)}, γ(U_k) = A_{π(k)}, γ(x) = y, γ(y) = x. These 12 permutations form a group Γ. For every
weighted word in normal form with block weights w_B and every γ ∈ Γ there is a weighted word in normal form with isomorphic weighted graph whose block weights are w'_B = w_{γ(B)}.

*Proof.* The composition of γ_{π,ε} and γ_{π',ε'} is γ_{ππ',ε+ε'}, because the sign of a permutation is multiplicative. So Γ is closed under composition, and a finite set of permutations closed under composition is a group. It is enough to construct, for every γ, a weighted word in normal form with isomorphic weighted graph and block weights w''_{γ(B)} = w_B, and then use this for γ^{−1}.
Replace every letter t by π(t), and reverse the word if π is odd. If π is even, it is a shift, so π(k+1) = π(k)+1, and the order is kept: for positions p before q, π(t_q) = π(t_p)+1 iff t_q = t_p+1. If π is odd, then π(k) = c − k for some c, so π(k+1) = π(k) − 1. For p before q in the old word, q comes before p in the new word, and they are adjacent there
iff π(t_p) = π(t_q) + 1, that is, c − t_p = c − t_q + 1, that is, t_q = t_p + 1. So the inner adjacencies are kept in both cases. Move the outer weights by γ. By (E2) and (E3) the adjacencies with outer vertices and between them are kept: A_j and U_k are adjacent iff j ≠ k, and this relation is invariant under a permutation of the indices and under the exchange of the
letters A and U together with x and y. If π is even, take the images of parts 0 and 1 as parts 0 and 1; if π is odd, the image of part 1 comes first and becomes part 0. Both parts still have equal weight and contain all types. The image of the block B is the block γ(B). ∎

### 10.6 The certificate

A *form* is an integer vector g ∈ ℤ²⁶; it stands for the linear function g·ω of the 26 numbers. The certificate consists of a list of *root forms*, a finite rooted binary tree, a form at every inner node, and data at every leaf. Every inner node has exactly two children. Each node has a list of forms, defined from the root down: the list of the root of the tree is the list of root forms; if an inner node has the list L and carries the form h, one child has the list L, h and the other one has the list L, −h.
The *cell* of a node is the set of all ω ∈ ℝ²⁶ with g·ω ≥ 0 for every g in its list. The format is described in `stageB/vega/README.md`. The verifier `stageB/vega/verify_vega.py` checks:

(W1) *Root forms.* The first 26 are the unit vectors. Each other root form is, up to a positive factor, the left side of an inequality in (L1), (L2), (L4), (L5) or (L6), or plus or minus the left side of (L3), or has the shape w_A − w_B with blocks A ≠ B. The forms of this last shape are grouped by A; let A_1, …, A_ρ be the distinct values of A in order of appearance. For each form w_{A_i} − w_B some
element of Γ fixes A_1, …, A_{i−1} and maps A_i to B.

(W2) *Leaves.* Let g_0, …, g_{c−1} be the list of forms of the leaf, as defined above. The leaf contains finitely many *candidates* with rational weights λ_i ≥ 0, Σ λ_i = 1. A candidate is ∗ (Lemma 13(a)), a pair (T,P) (Lemma 13(b)) or a sequence (𝒪; B_1,…,B_q) as in Lemma 14. For a pair (T,P) the program checks that P is not in T. For a sequence it checks that q ≥ 1, that B_1, …, B_q are different from each other, that none of them is in 𝒪, that no two blocks of 𝒪 touch and that no block of 𝒪 touches a B_a.
 For (T,P) there are proofs that s − 2w(T) and 2w(T∪{P}) − s are nonnegative on the cell; for a sequence there is a proof that 2w(𝒪) + 2m − s is nonnegative on the cell. Here a *proof* that a form l is nonnegative on the cell consists of nonnegative rational numbers ν_a such that all 26 coefficients of l − Σ_a ν_a g_a are nonnegative.
 Finally all coefficients (of the monomials ω_i² and ω_iω_j, i < j) of the quadratic form
 R(ω) = s²/50 − Σ_i λ_i C_i − Σ c_{ab}(g_a·ω)(g_b·ω) − Σ d_{l,a}(l·ω)(g_a·ω) − Σ_i e_i X_i(ω) − Σ_l f_l (l·ω)²
 are nonnegative. Here C_i is the quadratic form of the i-th candidate; all of c_{ab}, d_{l,a}, e_i, f_l are nonnegative rational numbers; in the terms with d_{l,a} the form l comes with a proof that it is nonnegative on the cell; and the X_i are the left sides of (Q1) and (Q3) and the differences w_P z_{P→Q} − w_Q z_{Q→P}, with both signs, of (Q2).

**Lemma 16 (soundness).** If a certificate satisfying (W1) and (W2) exists, then F(W) is good for every word W.

*Proof.*
1. Let W be a word and μ a weight function on F(W) with total s. If s = 0 there is nothing to prove, so let s > 0. By Lemma 10 we may replace (W, μ) by a weighted word in normal form with the same s and β. If some independent set of F(W) has weight at least 2s/5, then β ≤ s²/50 by Lemma 4 applied to μ/s, since F(W) is triangle-free by Lemma 8(a). So assume
 that every independent set has weight less than 2s/5. This property, s and β depend only on the weighted graph up to isomorphism, so they do not change when Lemma 15 is applied.
2. *Symmetry.* For i = 0, …, ρ let Γ_i be the group of the elements of Γ that fix A_1, …, A_i. We apply Lemma 15 ρ times. In step i choose γ_i ∈ Γ_{i−1} for which w_{γ_i(A_i)} is as large as possible, where w are the block weights before step i, and pass to a normal form with block weights w'_B = w_{γ_i(B)}.
 After step i we have w'_{A_i} ≥ w'_{σ(A_i)} for all σ ∈ Γ_{i−1}, because w'_{σ(A_i)} = w_{γ_iσ(A_i)} and γ_iσ ∈ Γ_{i−1}. The later steps keep this: together they replace w' by w''_B = w'_{τ(B)} with τ ∈ Γ_i, so w''_{A_i} = w'_{A_i} and w''_{σ(A_i)} = w'_{τσ(A_i)} ≤ w'_{A_i} for σ ∈ Γ_{i−1}, because τσ ∈ Γ_{i−1}.
 At the end all forms w_{A_i} − w_B in (W1) are nonnegative.
3. Let ω be the vector of the 26 numbers of the weighted word obtained in step 2. It is in normal form and its independent sets have weight less than 2s/5. All root forms are nonnegative at ω: the unit vectors because the 26 numbers are nonnegative, the next ones by Lemma 11, and the last ones by step 2.
4. At an inner node with form h we have h·ω ≥ 0 or −h·ω ≥ 0. So we can go down the tree and reach a leaf all of whose forms are nonnegative at ω.
5. A form l with a proof is nonnegative at ω, because l·ω = Σ ν_a(g_a·ω) + (a form with nonnegative coefficients evaluated at ω ≥ 0). All coefficients of R are nonnegative, so R(ω) ≥ 0. The subtracted terms with c_{ab}, d_{l,a}, e_i, f_l are nonnegative at ω, by Lemma 12 for the X_i. Hence Σ λ_i C_i(ω) ≤ s²/50, and since the λ_i are nonnegative
 with sum 1, some candidate has C_i(ω) ≤ s²/50.
 If it is ∗ or (T,P), Lemma 13 gives a half of cost C_i(ω) ≤ s²/50; for (T,P), the proofs in the leaf show 0 ≤ s/2 − w(T) ≤ w_P. If it is a sequence, the proof in the leaf shows w(𝒪) + m ≥ s/2, the union of the blocks in 𝒪 is independent and so w(𝒪) ≤ 2s/5, and Lemma 14 applies. In all cases β ≤ s²/50. ∎

### 10.7 The computation

**Proposition 17 (computer-checked).** A certificate satisfying (W1) and (W2) exists: the files in `stageB/vega/certificate/`.

*Verification.* `python3 stageB/vega/verify_vega.py stageB/vega/certificate` checks (W1), (W2) and the tree structure. The tree has 9012 leaves. For convenience it is stored as one file with the root forms and the first splits and 277 files with subtrees; the program checks that these
subtrees are exactly the open ends of the first splits. The program is written with the Python standard library and integer arithmetic only: rational numbers are stored as integers with a common denominator, all quadratic forms are multiplied by 200, and anything in a file that is not an integer, a text or a list of the expected shape is rejected.
It builds the relation between blocks, the forms (L1)–(L6), the relations (Q1)–(Q3), the forms C_i and the group Γ from their definitions; it does not read them from the certificate. It shares no code with the programs that found the certificate, and these used floating-point numbers only to guess it.
The self-test (`--selftest`) accepts a genuine part and must reject 20 altered copies, for example with the constant 1/51 instead of 1/50 and the same data.

*Test of the formulas.* `stageB/vega/semantic_test.py` builds random weighted words in normal form, computes the 26 numbers from the definition, and compares, in exact rational arithmetic: the left sides of (L1)–(L6) and (Q1)–(Q3), which must be ≥ 0 after the terms with 2s are corrected for the heaviest independent set; the forms C(∗) and C(T,P), which must be equal to the cost of the half in
the graph; and the forms C(𝒪; B_1, …, B_q) against the cheapest arc. This is a test, not a part of the proof.

### 10.8 End of the proof of Theorem A

Let Υ be a Vega graph of index i ≥ 2 and let G be a graph on n ≥ 1 vertices with a homomorphism to Υ. By Lemma 8(b), Υ is isomorphic to a subgraph of F(W_i), so G has a homomorphism to F(W_i). By Proposition 17 and Lemma 16, F(W_i) is good. By Lemma 2, G has ⌊n/2⌋ vertices spanning at most n²/50 edges. ∎

## 11. What was known and what we did not find elsewhere

An independent audit (round 1, `audit/ronda-1/INFORME.md`) showed that an earlier version of this section claimed too much. The answer is in `RESPUESTA_AUDITORIA.md`.

### For Theorem A

Known before:
- The statement for blow-ups of Vega graphs of every index **with minimum degree greater than n/3**: Y.-M. Lin (Zenodo 23664492, 26 October 2026), and Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.2, December 2026), who ask for the statement without the degree condition in Section 6. The step `Erdos128.erdos_128.R2.H2` of Left to Solve, marked as proved in Lean (28 November 2026), also has minimum degree greater than n/3 as a hypothesis.
- The same kind of statement for the full graph Υ_i, every i ≥ 2, **with weighted degree at least n/3 in every row**: the GitHub repository `buildinsilencedev/erdos-128`, folder `vega-intact-ordinary`, 29–30 November 2026, a written proof with an exact verifier. It is earlier than Bispo, Mendonça and Mota (10 December 2026).
  We could not open this repository. The auditor read it (`audit/ronda-2/INFORME.md`, branch `claude/cool-knuth-5bzd8l`, commit `2294ae9`), but did not check its proof.
- **An announcement without a degree condition, close to Theorem A.** C. A. S. Bispo, W. Mendonça, G. O. Mota and R. F. Parente, *Erdős sparse halves conjecture for blow-ups of Vega graphs*, LAWCG 2024, abstract, p. 42 (https://www.lawcg.mat.br/lawcg24/LAWCG2024-annals.pdf):
  "We verify Erdős' conjecture to graphs homomorphic to any graph H_x = H − x obtained from any Vega graph H by removing some vertex x of H." The abstract outlines the method in three sentences (a sequence of graphs that ends in a subgraph of a blow-up of an Andrásfai graph) and gives no proof. It can be read in two ways.
  (1) x is an arbitrary vertex. Then the announcement implies all of Theorem A, because Υ_i is a subgraph of Υ_{i+1} − r_i: keep the names of the vertices, since the adjacency rules in Section 10.1 do not depend on i. (According to the auditor, `buildinsilencedev/erdos-128` observed this before.)
  (2) x is the vertex called x. Exchanging x_c with y_c for each colour c, and x with y, is an automorphism of Υ_i, so Υ_i − x is isomorphic to Υ_i − y. Then the announcement covers two of the four Vega graphs of each index in Theorem A, Υ_i − y and Υ_i − {y, r_0}, without a degree condition. It does not state the case of Υ_i or of Υ_i − r_0.
  We think that (2) is meant, because three of its four authors ask later, in December 2026, whether every graph homomorphic to a Vega graph contains a sparse half (arXiv:2612.17292, Section 6). This is an inference; only the authors can settle it.
  The final note of that paper describes the earlier work: the thesis of C. Bispo (*Metades esparsas em grafos livres de triângulos*, USP, 2024, Chapter 3) "developed a class-transfer reduction to the Andrásfai case and a large-index approach", and the LAWCG contribution "announced a vertex-deletion approach based on a sequence of reductions"; these ideas "evolved into the proof presented here", which has the degree condition.
- **Every index, with a condition on the independence number instead of the degrees.** C. Bispo, talk *Um passo em direção à Conjectura das Metades Esparsas para grafos com grau mínimo grande*, Coloquinho, IME-USP, 4 November 2025, slide 52
  (https://drive.google.com/uc?id=17MvsHTWmZ91tSuk_6UZ4wqpYeUrgizfg&export=download). Theorem of Bispo, Mendonça and Mota: let d ≥ 2 and µ, ν ∈ {0,1}, and let k = 9d − (6 + µ + ν). If H is a blow-up on n vertices of the Vega graph Υ_d^{µν} and α(H) ≤ (k−1)n/(3k−4), then H contains a sparse half.
  The bound on α(H) is between 0.343n and 0.347n for d = 2 and decreases to n/3 as d grows. These are slides, without a complete proof. Slide 56 lists as next steps larger independence number and minimum degree δ(G) ≤ n/3. Theorem A has no condition on α(H). (By Lemma 4 the case α(H) ≥ 2n/5 is also known.)
- The case i = 2 with arbitrary weights: step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1` of Left to Solve, proved in Lean by @DonnieFi with @tharunekam, 12 December 2026.
- The statement for every graph homomorphic to an Andrásfai graph (Bedenknecht, Mota, Reiher, Schacht, arXiv:1609.05712, Theorem 1.2). Averaging over intervals of a cyclic order is a method of that paper (its Section 3) for blow-ups of Andrásfai graphs.
- Lemma 4 (Razborov), and the use of weights and homomorphisms (Norin and Yepremyan, arXiv:1311.5818).

Not found elsewhere on 23 December 2026, before the later formal proof described below ("we found nothing" does not mean "it does not exist"):
- A proof of Theorem A for i ≥ 3 without a condition on the degrees or on the independence number. The LAWCG 2024 announcement above comes closest. The page of the corresponding step in Left to Solve (`Erdos128.erdos_128.R2.H2.R2.H2.R1.H2`, all i ≥ 3) said "No verified solution yet" that day. We searched arXiv, Zenodo, Hexagon, Left to Solve and the web.
- Lemma 9 in this form, and the reduction to the 26 numbers.

The GitHub repository `lean4human/L4H-20261212-210252-2F70-VegaHomomorphicSparseHalves` states the open question of Section 6 of arXiv:2612.17292; its README has no proof. We could not open it; the auditor read it (same report).

**Later formal proof.** J. Rusakiewicz proved the same statement (all indices, all four variants, no condition) in Lean 4 with Mathlib, with a different certificate (20 unknowns, 14,015 leaves): repository `jrusakie/erdos-128`, commit `c36bdea`, submission https://erdosproblemaday.com/submission/chhe6p of 24 December 2026. According to the review on that site, this repository had its complete certificate on 23 December at 02:27 UTC, about 21 hours earlier, and the Lean proof is the first kernel-checked one that the reviewer found. We have not opened that repository.

**The thesis of C. Bispo** (USP, 2024, doi:10.11606/D.45.2024.tde-21082025-115625). Neither we nor the auditor could open it (tried again on 24 December 2026). J. Rusakiewicz read it and describes it in the submission above: Proposition 3.1.3 treats the Vega graphs without the two centres, and Theorem 3.1.6 is stated for index at least 29; in that reading, the proof of Theorem 3.1.6 covers only graphs whose independence number is close to n/3, because it uses Claim 3.1.5. We know this only second-hand, and we do not know the exact hypotheses of Theorem 3.1.6. If it covers the full graphs Υ_i with no other hypothesis, its statement implies Theorem A, because Υ_i is a subgraph of Υ_{i+1}; what would then be new here is a complete proof. Its author asks the general question as open in December 2026.

Issue 114 of the GitHub repository `555tery/quandle-orbit-series` treats sparse halves; we saw only its title, which does not mention Vega graphs.

### For Theorem 1

Known before:
- **Theorem 1(b), the Clebsch graph with arbitrary weights:** I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph*, 17 December 2026 (https://hexagonmath.org/2612.03191; certificate in Zenodo 25311955), Theorem 1.1 and Corollary 1.2. That paper also describes the cases of equality. Our Corollary 3 follows from it in one line.
- **Corollary 2, Vega graphs of index 2 with arbitrary weights:** step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1` of Left to Solve (https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H1), proved in Lean by @DonnieFi with @tharunekam, 12 December 2026. `stageB/prior_coverage.py` checks that the graph in that step is isomorphic to Υ₂. The LAWCG 2024 announcement described above concerns at least the variants with 12 and 11 vertices.
- Graphs with at most 11 vertices: M. Núñez Gallego-Albertos states the result in the repository `Jotanune/erdos-128-formalization` and describes a certificate for one core with 12 vertices (`k12_304913dd` here). The account `faddat` announced all graphs with at most 12 vertices on 10 December 2026, without code; we know this only through the auditor.
- The conjecture for every graph homomorphic to an Andrásfai graph Γ_d (Bedenknecht, Mota, Reiher, Schacht, arXiv:1609.05712, Theorem 1.2). In the table: C₅ = Γ₂, Γ₃ and Γ₄. Norin and Yepremyan (arXiv:1311.5818) had proved it for graphs homomorphic to Γ₅ with minimum degree ≥ 5n/14, and already used weights and homomorphisms in this problem.
- Lemma 4: Razborov (arXiv:2104.09406, Theorem 3.6 and Corollary 3.7). Our text is a rewriting for real weights.
- All blow-ups of the Petersen graph, because every weight on it has an independent set of weight ≥ 2/5. This follows from Razborov's corollary; Italiano wrote it explicitly in a submission to erdosproblemaday.com (21 December 2026), with a weighted form of Lemma 4.
- Minimum degree > n/3, hence blow-ups of Vega graphs of every index under that condition: Y.-M. Lin (Zenodo 23664492, 26 October 2026), and later Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.2).
- The reduction to weighted problems and the enumeration of maximal triangle-free graphs by adding a vertex are standard ideas.

Not found elsewhere:
- Of the 41 cores in the table, **26** (4 with 12 vertices and 22 with 13) are not homomorphic to an Andrásfai graph, the Petersen graph, the Clebsch graph or Υ₂, and are not the core of the previous list. `stageB/prior_coverage.py` computes this. It also gives, for each of the 26, exact weights for which no independent set reaches 2/5 of the total, so Lemma 4 alone does not cover them. If the announcement of `faddat` is correct, 22 remain.
- The certificates of this repository. For the known cases they are independent proofs of known statements.

Sources we could not open: the thesis of C. Bispo (USP), and the GitHub repositories marked NO REVISADO in `PROBLEM.md`.

## 12. Limitations

- Theorem A and Theorem 1 are special cases. A triangle-free graph need not be homomorphic to a Vega graph or to a triangle-free graph with at most 13 vertices: graphs homomorphic to a Vega graph have chromatic number at most 4, and the chromatic number of a triangle-free graph can be arbitrarily large.
- Propositions 7 and 17 depend on the correctness of two short Python programs, of the Python interpreter and of the hardware. There is no Lean formalisation.
- The certificates are large and cannot be checked by hand. A reader can check the verifiers (about 200 and 300 lines) and the format descriptions instead.
- The certificates give no insight into why the inequality holds, and we do not describe the cases of equality.
- There is no claim about the 91 cores with 14 vertices.
- Theorem A has not been checked by a specialist.
