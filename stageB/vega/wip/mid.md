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

