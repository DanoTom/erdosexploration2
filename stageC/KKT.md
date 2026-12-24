# First-order conditions at a weight maximiser [DEMOSTRADO; elemental, sin revisión externa]

Notation of `RESEARCH.md` §1: F is a finite graph, w a weight vector with |w| = Σ w_v = 1, β(F,w) = min Q(f) over 0 ≤ f ≤ w, |f| = 1/2.
For a half f write D_v = Σ_{u~v} f_u. The lemma does not use that F is triangle-free,
and the proof only uses that w is a **local** maximiser.

**Lemma K.** Let w maximise β(F,·) over the simplex, with b = β(F,w), and assume w_v > 0 for every v (delete the other vertices).
Then there are finitely many optimal halves f¹,…,f^N, f^j being w on a set T_j, some value in [0, w] at one vertex p_j ∉ T_j
and 0 elsewhere, thresholds θ_j, and probabilities μ_j such that

1. D_v(f^j) ≤ θ_j for v ∈ T_j (the full vertices), D_v(f^j) ≥ θ_j for v ∉ T_j ∪ {p_j}, and D_{p_j}(f^j) = θ_j;
2. for **every** vertex v:  Σ_j μ_j [ θ_j/2 − 1{v ∈ T_j}·(θ_j − D_v(f^j)) ] = 2b.

*Proof.* For u in the open positive orthant let B(u) = min{Q(f) : 0 ≤ f ≤ u, |f| = |u|/2}. For T ⊂ V and p ∉ T put r = |u|/2 − u(T),
D_v^T(u) = Σ_{z∈T, z~v} u_z and q_{T,p}(u) = e_u(T) + r·D_p^T(u). Call (T,p) admissible at u if 0 ≤ r ≤ u_p. Then q_{T,p}(u) = Q(f) for the feasible
f equal to u on T and to r at p, and by Lemma P1 B(u) is the minimum of q_{T,p}(u) over admissible pairs.

Let P be the finite set of pairs (T,p) for which there are points u_n → w such that (T,p) is admissible and optimal at u_n and 0 < r(u_n) < u_{n,p}.
Let (T,p) ∈ P. At u_n the vertex p is strictly fractional, so moving a little mass from v ∈ T to p, or from p to v ∉ T ∪ {p}, is feasible, and the first-order
change of Q must be ≥ 0: D_v ≤ D_p for v ∈ T and D_v ≥ D_p for v ∉ T ∪ {p}. Let n → ∞: these inequalities hold at w with θ = D_p, the pair is
admissible at w and q_{T,p}(w) = B(w) = b. This is item 1.

*Gradient.* For (T,p) ∈ P let f be its half at w. Differentiating q_{T,p} at w gives, for v ∈ T,
D_v^T + r·1{v~p} − D_p^T + D_p^T/2 = θ/2 − (θ − D_v(f)), and θ/2 for v ∉ T. So g_{T,p} := ∇q_{T,p}(w) is the bracket in item 2.

*Claim.* For every δ ∈ ℝ^V with Σδ_v = 0 there is (T,p) ∈ P with ⟨g_{T,p}, δ⟩ ≤ 0. Since P is finite, the set of such δ is closed, so it is enough to
prove it for a dense set. Take δ such that, for all small ε > 0, no T satisfies (w+εδ)(T) = 1/2; this fails only when δ(T) = 0 for some T with
w(T) = 1/2, a finite union of proper subspaces of {Σδ = 0} unless T = ∅ or V, which do not have weight 1/2 (δ(T) vanishes identically on {Σδ=0} only for
those two). For such ε every optimal pair at u = w+εδ given by P1 has 0 < r < u_p: r = 0 or r = u_p would make T or T ∪ {p} a set of weight exactly 1/2. As there are
finitely many pairs, one pair (T,p) is optimal for a sequence ε → 0, hence (T,p) ∈ P, and
b ≥ B(w+εδ) = q_{T,p}(w+εδ) = b + ε⟨g_{T,p},δ⟩ + O(ε²), where the inequality is the maximality of w (|w+εδ| = 1). So ⟨g_{T,p},δ⟩ ≤ 0. ∎(claim)

Project {g_{T,p} : (T,p) ∈ P} orthogonally to 1 = (1,…,1). If the convex hull of the projections did not contain 0, a separating δ ⊥ 1 would have
⟨g,δ⟩ > 0 for all of them, against the claim. So Σ μ_j g_j = λ·1 for some probabilities μ_j. Each q_{T,p} is homogeneous of degree 2, so Euler's identity
gives ⟨g_j,w⟩ = 2q_j(w) = 2b, and λ = ⟨λ1,w⟩ = 2b. ∎

**Corollary.** With θ̄ = Σ μ_j θ_j: (a) θ_j ≥ 4b for all j; (b) Σ_j μ_j D_v(f^j) ≥ θ̄/2 + 2b ≥ 4b for every v; in particular every weighted degree is ≥ 4b.
*Proof.* (a) 2b = Σ_v f_v D_v ≤ θ_j·|f| = θ_j/2. (b) For v ∈ T_j, D_v(f^j) = θ_j − (θ_j − D_v(f^j)); for v ∉ T_j, D_v(f^j) ≥ θ_j. Hence
Σ_j μ_j D_v(f^j) ≥ θ̄ − Σ_j μ_j 1{v∈T_j}(θ_j − D_v(f^j)) = θ̄ − (θ̄/2 − 2b) by item 2, and θ̄ ≥ 4b by (a). The weighted degree of v is at least D_v(f^j) for each j. ∎

So, if the conjecture fails for some weighted graph, it fails for one whose weighted degrees all exceed 4/50.

**Numerical check** (`src/check_kkt.py`): the identity holds, with residual ≤ 2·10⁻⁶, at local maximisers found
numerically on C5, Petersen, the Möbius ladder C8(1,4), the circulant C13(1,5), and at a non-transitive one of the Grötzsch graph (β = 0.01875 = 3/160).
