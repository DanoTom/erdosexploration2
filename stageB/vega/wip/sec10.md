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

@@PROP17@@

### 10.8 End of the proof of Theorem A

Let Υ be a Vega graph of index i ≥ 2 and let G be a graph on n ≥ 1 vertices with a homomorphism to Υ. By Lemma 8(b), Υ is isomorphic to a subgraph of F(W_i), so G has a homomorphism to F(W_i). By Proposition 17 and Lemma 16, F(W_i) is good. By Lemma 2, G has ⌊n/2⌋ vertices spanning at most n²/50 edges. ∎

