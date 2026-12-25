# Window halves in abelian Cayley graphs [DEMOSTRADO; elemental, sin revisión externa]

**Setting.** Γ is a finite abelian group, n = |Γ|, and D ⊂ Γ∖{0} satisfies D = −D. G = Cay(Γ, D) has x ~ y iff y − x ∈ D.
G is triangle-free iff D is sum-free, D ∩ (D + D) = ∅. A character is a homomorphism χ: Γ → ℝ/ℤ; ‖t‖ is the distance from t to ℤ. Put

  T(χ) = (1/n) Σ_{s∈D} (1 − 2‖χ(s)‖).

**Lemma W.** For every nontrivial character χ, G has ⌊n/2⌋ vertices spanning at most n²·T(χ)/4 edges.
Sum-freeness is not used.

*Proof.* Let m ≥ 2 be the order of χ, so χ(Γ) = (1/m)ℤ/ℤ, and the classes C_c = {x : χ(x) = c/m}, c ∈ ℤ_m, all have n/m elements.
Define g: ℤ_m → [0,1]. If m is even, g = 1 on {0, …, m/2 − 1} and 0 elsewhere. If m is odd, with a = (m−1)/2, g = 1 on {0, …, a−1},
g(a) = 1/2 and g = 0 elsewhere. In both cases Σ_c g(c) = m/2.

*Claim.* For k ∈ ℤ_m let k' = min(k, m − k). Then Σ_c g(c)g(c+k) = m/2 − k' if k ≠ 0, and Σ_c g(c)² ≤ m/2.
The sum is the same for k and −k (substitute c → c − k), so take 1 ≤ k = k' ≤ m/2.
- m even: g is the indicator of an interval A of length m/2, and |A ∩ (A − k)| = m/2 − k for 0 ≤ k ≤ m/2.
- m odd, so k ≤ a: the c with g(c) = g(c+k) = 1 are 0, …, a−1−k (no wrap-around, since c + k ≤ m − 2): a − k of them.
  The only other nonzero term is c = a − k, where g(c)g(c+k) = 1·½; for c = a we have c + k ∈ {a+1, …, m−1}, where g = 0.
  Total a − k + ½ = m/2 − k. For k = 0, Σ g² = a + ¼ < m/2. ∎(claim)

Let w_x = 1/n and f_x = g(mχ(x))/n. Then 0 ≤ f ≤ w and Σ_x f_x = (n/m)(m/2)/n = 1/2. With k_s = mχ(s), so that ‖χ(s)‖ = k'_s/m,

  Q(f) = Σ_{xy∈E} f_x f_y = (1/2) Σ_x Σ_{s∈D} f_x f_{x+s} = (1/(2n²)) Σ_{s∈D} (n/m) Σ_c g(c)g(c+k_s) ≤ (1/(2n)) Σ_{s∈D} (1/2 − ‖χ(s)‖) = T(χ)/4.

So β(G, w) ≤ T(χ)/4 (notation of `RESEARCH.md` §1). As in the proof of Lemma P2, with h = ⌊n/2⌋/n we have β(G,w;h) ≤ β(G,w;1/2).
By Lemma P1 some optimal f at mass h equals w on a set T and r at one vertex p, with r = h − |T|/n a multiple of 1/n in [0, 1/n].
So r ∈ {0, 1/n}, and f is the indicator, divided by n, of a set of ⌊n/2⌋ vertices with at most n²·T(χ)/4 edges. ∎

**Fourier form.** 1 − 2‖t‖ = 1/2 + (4/π²) Σ_{k odd ≥ 1} cos(2πkt)/k². With λ(ψ) = (1/n) Σ_{s∈D} cos 2πψ(s) and d = |D|/n,

  T(χ) = d/2 + (4/π²) Σ_{k odd ≥ 1} λ(kχ)/k².

The bound is linear in the Fourier coefficients of 1_D along the odd multiples of one character. It is not a spectral bound: it uses the whole distribution of the phases χ(s), s ∈ D.

**Remark (sets inside a dilated middle third).** If ‖χ(s)‖ ≥ 1/3 for every s ∈ D, then T(χ) ≤ 1/18 + 1/(3m) + 2/m², which is ≤ 2/25 when m ≥ 19.
*Proof.* At most 2n/m elements of D have ‖χ(s)‖ = j/m. The sum is largest when D fills the values j ≥ m/3 closest to 1/3.
With r such values and x = 2r/m ≤ 1/3 + 2/m, T ≤ (2/m) Σ_{i<r} (1/3 − 2i/m) = x/3 − x²/2 + x/m ≤ 1/18 + 1/(3m) + 2/m². ∎

## Consequence and the open statement

By Lemma W, Erdős #128 holds for every triangle-free Cayley graph on an abelian group if the following holds.

**Conjecture C [CONJETURA].** For every finite abelian group Γ and every symmetric sum-free set D ⊂ Γ,

  min over nontrivial χ of Σ_{s∈D} (1 − 2‖χ(s)‖) ≤ (2/25)·|Γ|.

Equality holds when D is the preimage of {2, 3} under a homomorphism onto ℤ₅. Then G is a balanced blow-up of C5, and the bound is the sharp 1/50.

Only the range 4/25 < d ≤ 1/3 is needed:
- If d ≤ 4/25, a random set of ⌊n/2⌋ vertices spans in expectation at most e(G)/4 = d·n²/8 ≤ n²/50 edges [DEMOSTRADO].
- G is |D|-regular. If d > 1/3, then δ(G) > n/3, and Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.1) prove that such graphs have a sparse half [CONDICIONAL to that preprint, which we have not checked].

Evidence and failed attempts at a proof: `README.md` in this folder.

## Partial results on Conjecture C (25 Dec 2026, second part)

**Lemma E (one harmonic) [DEMOSTRADO].** Put c₁ = 0.4392 and c₀ = 1 − c₁. Then 1 − 2‖t‖ ≤ c₀ + c₁ cos 2πt for every real t.
Hence T(χ) ≤ c₀d + c₁λ(χ) for every character χ.

*Proof.* Both sides are even and 1-periodic. On [0, 1/2] their difference is g(t) = 2t − c₁(1 − cos 2πt).
On [0, 1/4], g is concave, with g(0) = 0 and g(1/4) = 1/2 − c₁ > 0, so g ≥ 0 there.
On [1/4, 1/2], g is convex, so its minimum is at the critical point t₀ = (π − arcsin(1/(πc₁)))/(2π) = 0.37098…, where g(t₀) = 0.000141… > 0. ∎

The largest admissible constant is c₁ = 0.4392836…: there the cosine touches the tent at t₀ = 0.371010. The rounded value keeps a margin.

**Corollary E1 [DEMOSTRADO].** For every finite abelian group and every symmetric sum-free D,

  min over nontrivial χ of T(χ) ≤ d·(1 − c₁/(1 − d)).

So Conjecture C holds when d ≤ 0.1698, and min_χ T(χ) ≤ 0.1138 whenever d ≤ 1/3.

*Proof.* Let χ run over all characters. As D = −D is sum-free, Σ_χ λ(χ)³ = n⁻²·#{(x, y, z) ∈ D³ : x + y + z = 0} = 0, and Parseval gives Σ_χ λ(χ)² = d.
Without the trivial character, Σ λ³ = −d³ and Σ λ² = d − d². So the smallest value satisfies λ_min·(d − d²) ≤ Σ λ³ = −d³, that is, λ_min ≤ −d²/(1 − d).
Lemma E at that character gives T ≤ (1 − c₁)d − c₁d²/(1 − d) = d(1 − c₁/(1 − d)).
This is at most 2/25 if and only if d² − (27/25 − c₁)d + 2/25 ≥ 0, which holds for d ≤ 0.16988 and for d ≥ 0.4709. ∎

For Erdős #128 this moves the trivial range of abelian Cayley graphs from d ≤ 4/25 (random half) to d ≤ 0.1698.

**Lemma M (middle interval) [DEMOSTRADO].** Let p be prime and D ⊂ ℤ_p symmetric with |D| = αp. Suppose aD ⊂ {|D|, |D| + 1, …, p − |D|} (mod p) for some a. Then T(a) ≤ α − (5/2)α² + α/p.

*Proof.* Write |x| for the distance from x to 0 in ℤ_p, and m = |D|/2. The m pairs ±x of aD have distinct values |x| in [2m, (p − 1)/2].
As 1 − 2|x|/p decreases in |x|, T(a) = (2/p)·Σ_pairs (1 − 2|x|/p) ≤ (2/p)·Σ_{j=0}^{m−1} (1 − 2(2m + j)/p) = α − (5/2)α² + α/p. ∎

**Corollary M1 [CONDICIONAL].** If p ≥ 14000 is prime and |D| ≥ 0.313p, some dilate has T ≤ 0.0682 < 2/25.
*Proof.* Candela, González-Sánchez and Grynkiewicz (arXiv:1909.07967, Theorem 3.5) give a with aD ⊂ [|D|, p − |D|].
We read that statement only through a summary of the paper, not verbatim, so it still has to be checked.
As α − (5/2)α² decreases for α ≥ 1/5, Lemma M gives T ≤ 0.313 − 2.5·0.313² + 0.34/14000 < 0.0682. ∎
Deshouillers and Lev (arXiv:0705.4536, Theorem 1) give the same containment for |D| > 0.318p, but only for p sufficiently large, with no explicit bound.

**Computation Z [CERTIFICADO by exhaustive search].** Conjecture C holds in ℤ_p for every prime p ≤ 151 (extended to p ≤ 181 in the third and fourth parts).
The search (`src/bb.cpp`, `bb2.cpp`, `bb3.cpp`) is a branch and bound in integer arithmetic over symmetric sum-free D with 1 ∈ D.
That is no loss: every nonempty D has a dilate containing 1, and min_χ T is invariant under dilation.
For p ≤ 131 it computes the exact maximum of min_χ T; for 137 ≤ p ≤ 151 it proves that no D exceeds 2/25. The values are in `README.md`.
It is a single program, in three versions with different bounds. They give the same maxima, and they agree with an independent enumeration of the maximal sum-free sets on all 72 abelian groups of order at most 44 and on ℤ_p for p ≤ 61.
The stronger versions also use two facts: |D| ≤ (p + 1)/3 (Cauchy–Davenport), and, for every character x and every w < p/4,
|xD ∩ [−w, w]| ≤ 2⌈w/2⌉, because xD ∩ [1, w] is a sum-free set of integers.

**Observation O (one harmonic is usually enough in ℤ_p) [NUMÉRICO, exhaustive].** Let p ≤ 131 be prime with p ∉ {5, 13, 29, 41}.
Then every symmetric sum-free D ⊂ ℤ_p has a character with c₀d + c₁λ(χ) ≤ 2/25; the largest value is 0.0773, at p = 101 (quintic residues).
For these p, Conjecture C follows from the most negative Fourier coefficient alone (Lemma E).
The search is `src/bbk.cpp`, the same branch and bound with cosine weights in floating point, rounded to 10⁻⁶; the margin is at least 0.0026.
It uses the optimal c₁ = 0.4392836; with c₁ = 0.4392 the values move by less than 10⁻⁴.
A local search (`src/lsk.cpp`) at six primes 211 ≤ p ≤ 1009 found nothing above 0.0701 (the sextic residues at p = 277 give 0.0720; see Observation Y). This suggests a purely spectral target:

**Conjecture S [CONJETURA].** For every prime p ≥ 43 and every symmetric sum-free D ⊂ ℤ_p, c₀d + c₁λ_min ≤ 2/25.

The same statement is false in ℤ₅, ℤ₁₃, ℤ₂₉ and ℤ₄₁ (up to 0.0846), and for the Clebsch graph on ℤ₂⁴ (0.0929).
So a proof must use the arithmetic of ℤ_p for large p, for instance Cauchy–Davenport.
The local root-system relaxations of this folder see all abelian groups at once, so they cannot prove S.
The identities that hold in every abelian group do not suffice either. Besides Parseval and Σ_χ λ³ = 0, one has Σ_χ λ(χ)λ(2χ) = |D ∩ 2D|/n = 0.
The three hold for a pseudo-spectrum with λ = d at the trivial character, −L at N characters, +u at their doubles and 0 elsewhere.
Its ρ = L/d is 0.273 at d = 0.2 and 0.405 at d = 0.25, while S needs 0.366 and 0.548 (`src/lemmaE.py`).
Corollary E1 is the case d ≤ 0.1698 of S.

**Question [CONJETURA].** Is max_D min_χ T(χ) = 1/18 + O(1/p) in ℤ_p? The middle third gives 1/18 + O(1/p), so the limit would be 1/18.
For 43 ≤ p ≤ 131 the exact maxima lie between 0.0605 and 0.0702, with no clear trend yet.
For 211 ≤ p ≤ 1009 the best sets found by local search have min_χ T = 1/18 + c/p with 1.06 ≤ c ≤ 1.47; these are only lower bounds for the maximum.
Cyclotomic sets give larger values: c = 2.44 at p = 277 and 2.65 at p = 313 (Observation Y), both with d = 1/6.
The worst sets have no single shape. At their best dilate, some are one block near p/2 (p = 307 to 701), others are one to four small pairs plus blocks above 0.2p (p = 113 to 211), and at p = 1009 three blocks.
Heuristically, the limit object for large p lives on tori, where there is no 5-torsion and so no pentagon. That would explain why ℤ_p stays well below 2/25.
**Answer (fourth part).** No: interval pairs ±[u, 2u − 1] with u ≈ p/√60 have min_χ T > 1/18 + 0.0029 for every prime 1000 < p ≤ 2000, and tend to 5/6 − √15/5 ≈ 0.0587 (Corollary K).

## Attacking Conjecture S (25 Dec 2026, third part)

Notation in ℤ_p as above: d = |D|/p, λ(r) = (1/p) Σ_{s∈D} cos(2πrs/p), L = −min_{r≠0} λ(r) and ρ = L/d.
Conjecture S asks for c₀d + c₁λ_min ≤ 2/25, which implies C through Lemma E. It holds for D exactly when ρ ≥ ρ_req(d) := (c₀ − 0.08/d)/c₁.
Corollary E1 gives ρ ≥ d/(1 − d). S needs up to 1.64 times that (at d ≈ 0.25), so the whole question is how negative the most negative coefficient must be.

**Lemma P (positive coefficients) [DEMOSTRADO].** Let D ⊂ ℤ_p be symmetric and sum-free with k = |D|. For every r ≠ 0,
Σ_{s∈D} cos(2πrs/p) ≤ sin(2πk/p)/sin(2π/p).
Equality holds for D = {±1, ±3, …, ±(k − 1)} and r = 1, which is sum-free for every even k ≤ (p + 1)/3.
*Proof.* rD is again symmetric and sum-free, so take r = 1. Let A be the set of s ∈ D with 1 ≤ s ≤ (p − 1)/2, so |A| = k/2.
If i + j = l in ℤ with i, j, l ∈ A, the same holds mod p, which is impossible. So A is a sum-free set of integers, and |A ∩ [1, w]| ≤ ⌈w/2⌉ for every w.
Hence the i-th smallest element of A is at least 2i − 1. As cos(2πx/p) decreases on [0, p/2] and 2i − 1 ≤ k − 1 < p/2,
Σ_{s∈D} cos(2πs/p) = 2 Σ_{a∈A} cos(2πa/p) ≤ 2 Σ_{i=1}^{k/2} cos(2π(2i − 1)/p) = sin(2πk/p)/sin(2π/p). ∎
So λ(r) ≤ M₀ := sin(2πd)/(p sin(2π/p)), which for p ≥ 43 is at most 1.0036 · sin(2πd)/(2π); for example M₀ < 0.76d at d = 0.2.

**Lemma Q (small doubling) [DEMOSTRADO].** Let σ = |D + D|/|D| and a = d³/σ − d⁴. Then L ≥ max(d²/(1 − d), F(M₀)), where F(M) = (a + Md³)/(d³ + Md(1 − d)).
*Proof.* All sums are over r ≠ 0. Let P_j be the sum of λ^j over the r with λ(r) > 0, and N_j the sum of |λ|^j over the r with λ(r) < 0.
Parseval gives P₂ + N₂ = d(1 − d), and sum-freeness gives P₃ − N₃ = −d³.
By Cauchy–Schwarz the additive energy is at least k⁴/|D + D|, that is Σ_{all r} λ⁴ ≥ d³/σ, so P₄ + N₄ ≥ a.
Let M = max(0, max_{r≠0} λ) ≤ M₀. Then P₄ ≤ MP₃, N₄ ≤ LN₃, P₃ ≤ MP₂ and N₃ ≤ LN₂.
So a ≤ (M + L)P₃ + Ld³, and P₃ + d³ = N₃ ≤ L(d(1 − d) − P₃/M) when M > 0. The second gives P₃ ≤ M(Ld(1 − d) − d³)/(M + L).
Putting it into the first, a ≤ MLd(1 − d) − Md³ + Ld³, which is L ≥ F(M); for M = 0 directly a ≤ N₄ ≤ Ld³.
F is monotone in M with limit d²/(1 − d), the bound of Corollary E1. If F decreases, F(M) ≥ F(M₀). If it increases, F(M₀) ≤ d²/(1 − d) ≤ L. ∎
Lemma Q proves S when |D + D| ≤ σ*(d)|D|, with σ* = 4.87, 3.29, 2.91, 2.43, 2.14, 2.04 at d = 0.17, 0.19, 0.20, 0.22, 0.24, 0.25 (rounded down; p ≥ 43).
For d ≥ 0.255 we have σ* < 2, while σ ≥ 2 − 1/k by Cauchy–Davenport, so there the condition is almost empty. It is useless for complete sets, D ∪ (D + D) = ℤ_p, which have the largest possible σ = (1 − d)/d.

**Computation R (all maximal sets for p ≤ 113) [CERTIFICADO for the counts and maxima, NUMÉRICO for the patterns].**
`src/zpstats.cpp` lists every maximal symmetric sum-free D ⊂ ℤ_p with 1 ∈ D for p = 13, 29, 41 and all 17 primes 43 ≤ p ≤ 113: 548,683 sets in total.
Maximal sets suffice for Conjecture C, because T(χ) can only grow when D grows. For each set it records |D|, |D + D|, completeness, λ_min, λ_max, min_χ T and the additive energy.
`src/profile.py` summarizes them in `results/zp_maximal_profile.txt`:
- The maximum of min_χ T agrees with Computation Z at all 20 primes, a third independent check.
- At every one of these primes, both min_χ T and c₀d + c₁λ_min are largest on a complete set. Over the maximal sets that are not complete,
  min_χ T ≤ 0.0613, and c₀d + c₁λ_min ≤ 0.0710 when d ≥ 0.17.
- No set violates Lemma P or Lemma Q; the smallest slack in Lemma Q is 0.028.
- The smallest ρ, by density (for 59 ≤ p ≤ 113; full table in the results file):

| d | 0.17–0.19 | 0.19–0.21 | 0.21–0.23 | 0.23–0.25 | 0.25–0.27 | 0.27–0.29 | 0.29–0.31 | 0.31–0.34 |
|---|---|---|---|---|---|---|---|---|
| smallest ρ found | 0.432 | 0.388 | 0.501 | 0.550 | 0.638 | 0.681 | 0.773 | 0.817 |
| ρ_req at the ends of the bin | 0.205–0.318 | 0.318–0.409 | 0.409–0.485 | 0.485–0.548 | 0.548–0.602 | 0.602–0.648 | 0.648–0.689 | 0.689–0.741 |
| d/(1 − d) (Corollary E1) | 0.205 | 0.235 | 0.266 | 0.299 | 0.333 | 0.370 | 0.408 | 0.449 |

Over all these sets with p ≥ 43 and d ≥ 0.17, ρ ≥ 1.96d, and ρ ≥ 2.28d once the quintic residues in ℤ₁₀₁ are set aside. Also ρ is at least 1.57 times the bound d/(1 − d) of Corollary E1.
The slack ρ − ρ_req(d) has median 0.28. Its minimum is 0.031, for the quintic residues (d = 0.198, ρ = 0.388); the next is 0.041, at p = 59.

**What the literature gives.** Deshouillers and Lev (arXiv:0705.4536, Sections 2 and 3, read in the HTML version) obtain their large Fourier coefficient from the same two identities,
Parseval and Σ Â³ = −k³. Their "standard argument" gives max |Â(z)| > α²p/(1 − α).
Their Lemma 1 adds a discreteness effect. A perfectly flat spectrum would need ((1 − α)/α)³/2 equal coefficients, counting ±z once, and that number is not an integer.
At α = 0.318 it raises the bound from 0.148p to 0.152p. Lev's lemma on points on arcs then turns the coefficient into a half-circle holding many elements.
We know no stronger lower bound in the range 0.17 < d < 0.313. So S there is a new statement about Fourier concentration of sum-free sets in ℤ_p:
the most negative coefficient must be 1.46 to 1.64 times the cubic bound (for 0.2 ≤ d ≤ 0.313).

**A negative result: windows do not help [NUMÉRICO].** Take the character of Corollary E1 and add the window fact |aD ∩ [−w, w]| ≤ 2⌈w/2⌉.
The largest possible T(a) is then a linear program over the distribution of |as|, s ∈ D (`src/winlp.py`).
It moves the E1 threshold from d ≤ 0.1698 only to about 0.176 (0.1764 at p = 1009). For p = 157 and p = 307 it adds no admissible size |D| at all, and for p = 211 and p = 401 it adds one.

**Observation Y (the extremal sets for small p are cyclotomic) [CERTIFICADO for the equalities, NUMÉRICO otherwise].**
Let H be a subgroup of ℤ_p^* with |H| ≥ 3, of index e, and let D be a union of cosets of H. Then T and λ are constant on the cosets of H, so min_χ T is a minimum over only e classes.
`src/cyc2.c` lists every symmetric sum-free D of this form with e ≤ 48. It decides sum-freeness with cyclotomic numbers:
D = ⋃_{c∈C} g^c H is sum-free iff #{u ∈ g^{j−i}H : 1 + u ∈ g^{l−i}H} = 0 for all i, j, l ∈ C. Results: `results/zp_cyclotomic.txt`.
- The exact maximum of min_χ T in ℤ_p is attained by such a set for p = 13, 29, 41, 71, 73, 97, 101 and 113 (|H| = 4, 4, 10, 14, 4, 4, 20, 8).
- The four primes where one harmonic is not enough are all of this kind:
  - p = 5: the pentagon, where H = {±1} is the trivial case.
  - p = 13: the cubic residues, up to dilation.
  - p = 29: two cosets of the subgroup of order 4.
  - p = 41: a coset of the quartic residues.
  So is the record 0.0773 of Observation O, the quintic residues in ℤ₁₀₁.
- For 151 < p ≤ 2000 (still with e ≤ 48) the cyclotomic records fall. The largest are min_χ T = 0.0644 and c₀d + c₁λ_min = 0.0720, both from the sextic residues at p = 277 (d = 1/6).
  Sets with d ≥ 0.17 occur only up to p = 281, and beyond p = 929 there are none with d ≥ 0.12.

`src/cyc_recheck.py` rechecks the records by brute force. They sharpen two remarks above.
First, the value 0.0701 found by local search at six primes between 211 and 1009 is not the maximum of c₀d + c₁λ_min in that range: the sextic residues give 0.0720 at p = 277.
Second, in the Question, min_χ T = 1/18 + c/p reaches c = 2.44 (p = 277) and c = 2.65 (p = 313), against 1.06–1.47 from the local search.
Both sets have d = 1/6 < 0.1698, where Corollary E1 already applies.

**Lemma Y (Weil) [DEMOSTRADO].** Let D ⊂ ℤ_p be sum-free with k = |D| = dp, and suppose D is a union of m cosets of a subgroup H of ℤ_p^*. Then |H| < √p (1 − d)/d.
*Proof.* Write Â(a) = Σ_{x∈D} exp(2πiax/p), and let e be the index of H. For a ≠ 0 the Gauss period η = Σ_{x∈H} exp(2πiax/p) equals (1/e) Σ_χ χ̄(a) G(χ).
The sum runs over the characters χ of ℤ_p^* with χ^e = 1, and G(χ) = Σ_{x≠0} χ(x) exp(2πix/p) is −1 for the trivial χ and has modulus √p otherwise.
So |η| ≤ (1 + (e − 1)√p)/e < √p, and |Â(a)| < m√p.
Sum-freeness gives 0 = Σ_a Â(a)²Â(−a) = k³ + Σ_{a≠0} Â(a)²Â(−a), so k³ < m√p Σ_{a≠0} |Â(a)|² = m√p (pk − k²). With k = m|H| this is |H| < √p (p − k)/k. ∎
For d ≥ 0.17 this gives |H| < 4.9√p, so multiplicative structure in a dense sum-free set can only come from a subgroup of order O(√p).
The records above have 4 ≤ |H| ≤ 46, against bounds between 8 and 89. Lemma Y is only a sanity bound: the records disappear much sooner than it requires.

**Computation Z, extended [CERTIFICADO].** Conjecture C holds in ℤ_p for every prime p ≤ 179.
For p = 157, 163 and 167 both `bb3 -u -w` and `bb2 -u` prove that no D exceeds floor(0.08p²)/p²; for p = 173 and 179, `bb3 -u -w` does (41 and 69 million nodes); the `bb2` run for 173 finished in the fourth part (`results/zp_threshold_157_plus.txt`).
The number of nodes grows by a factor of about 1.09 per unit of p (6.2 million at p = 151, 24.7 million at p = 167).

**Where this leaves Conjecture S.** The picture has three regimes.
- For small p the extremal sets are multiplicative, and all failures of the one-harmonic bound in ℤ_p are cyclotomic.
- For moderate p the worst sets are complete. For 43 ≤ p ≤ 113 every maximal set clears S, with slack ρ − ρ_req at least 0.031 and median 0.28; but S asks for up to 1.64 times the bound of Corollary E1.
- For large p, the local searches and the decline of the cyclotomic records point, heuristically, to additive (Bohr-type) sets. The fourth part identifies the rank-one ones: complete interval pairs ±(α, 2α), not the middle third.
A proof of S, or of C, for p > 181 and 0.1698 < d < 0.313 needs a Fourier-concentration theorem for sum-free sets in ℤ_p that is not in the literature we read.
It would have to see the arithmetic of ℤ_p, because the same inequalities fail in ℤ₂⁴ (Clebsch).

## Complete sets and the circle (25 Dec 2026, fourth part)

The third part found that the sets closest to failing C and S are complete: D + D = ℤ_p ∖ D. This part asks why, and what these sets look like when p is large.

**Lemma Q, short proof and optimality [DEMOSTRADO].** Let M ≥ max(0, λ_max) and L = −λ_min. Every term of Σ_{r≠0} λ(r)²(M − λ(r))(λ(r) + L) is ≥ 0.
Expanding with Parseval, the cubic identity and a = Σ_{r≠0} λ(r)⁴ gives a ≤ MLd(1 − d) − (M − L)d³, which is Lemma Q.
Conversely, ν = Σ_{r≠0} λ(r)² δ_{λ(r)} is a measure on [−L, M] with mass d(1 − d), first moment −d³ and second moment a.
For any numbers with d⁵/(1 − d) ≤ a ≤ MLd(1 − d) − (M − L)d³ there is such a measure with at most two atoms (the region allowed for the mean and the second moment of a measure on an interval is bounded by the parabola and the chord).
So no argument that uses only d, Σλ², Σλ³, Σλ⁴ and an upper bound for λ_max can prove more than Lemma Q.

**Computation Q (the four-moment barrier) [CERTIFICADO for the sets of Computation R].** `src/fourmoment.py` applies Lemma Q to each maximal set of Computation R with p ≥ 43 and d ≥ 0.17, using its true energy and its true λ_max (`results/zp_four_moment.txt`).
- For all 289,304 incomplete sets this already proves S (smallest margin 0.0002).
- For 1469 of the 250,517 complete sets it does not, although S holds for them (L − ρ_req·d ≥ 0.0098). They have 0.214 ≤ d ≤ 0.298.
- There are between 18 and 134 such sets at each prime, while the number of complete sets grows from 41 (p = 43) to 76,865 (p = 113).
So for some complete sets S needs information beyond d, the energy and λ_max.

**Why complete sets are the hard case [CERTIFICADO for these sets; the explanation is heuristic].** In every density bin, the smallest energy E/|D|³ among all maximal sets with 59 ≤ p ≤ 113 belongs to a complete set (table in `results/zp_four_moment.txt`).
Low energy means a flat spectrum, which is exactly what S forbids. Completeness itself adds little on the Fourier side.
It says 1_D ∗ 1_D ≥ 1 on ℤ_p ∖ (D ∪ {0}), where the average of 1_D ∗ 1_D is about d²p/(1 − d), near 0.05p at d = 0.2. So it can only matter where D + D is thin, at the edges of the sumset: this is information about positions, not moments.
The complete set with the largest gap in Computation Q is at p = 59, |D| = 14. At its best dilate, D ∩ [1, 29] = {8, 20, 21, 22, 23, 26, 27}: a block near p/2 and one satellite, 8, which removes 28 and 29 (= 8 + 20, 8 + 21) and 24 and 25 (= p − 8 − 27, p − 8 − 26).

**The circle.** If R ⊂ 𝕋 = ℝ/ℤ is symmetric and sum-free, so is D_p = {x ∈ ℤ_p : x/p ∈ R}, because (x + y mod p)/p ≡ x/p + y/p mod 1 [DEMOSTRADO].
For R a finite union of intervals, T_{D_p}(r) → T_R(r) := ∫_R (1 − 2‖ry‖) dy for each fixed r, by Riemann sums. So sum-free sets in the circle give sum-free sets in every ℤ_p, and they are the natural limit objects of rank one (Bohr sets of one frequency).

**Computation K (cell sets in the circle) [CERTIFICADO for this discretisation, NUMÉRICO for the circle].** For odd N, let cell c be the open interval ((c − 1/2)/N, (c + 1/2)/N).
A symmetric union of cells c ∈ ±A is sum-free in 𝕋 iff A ∩ (A + A + {−1, 0, 1}) = ∅ in ℤ_N. `src/torus.cpp` lists every maximal such A and computes min_{1≤m≤4N} T and S = c₀μ + c₁ min_m λ (`results/circle_cells.txt`).
Characters m > 4N do not matter: there T(m) ≥ 0.466μ and λ(m) ≥ −0.08μ, while Corollary E1, which also holds in 𝕋, gives some m with λ(m) ≤ −μ²/(1 − μ) < −0.08μ when μ ≥ 0.17.
- For N = 31, 45, 61, 75, 91, 105, 121, 127, 151 and 181 there are 17 to 1,881,989 maximal sets.
- At every N the set with the largest min T (among μ ≥ 0.17) is a single interval pair: a dilate of the middle third (N = 31, 45, 61, 75, 91, 121) or ±(α, ≈2α) with α ≈ 0.13 (N = 105, 127, 151, 181).
- With 0.17 ≤ μ < 0.31, the open range of S, the largest S is at most 0.0665, attained by the pair ±(α, ≈2α) at N = 181.

**Proposition K [DEMOSTRADO].** Let R* = ±(1/√60, 2/√60) ⊂ 𝕋. It is symmetric, sum-free and complete, of measure 1/√15 ≈ 0.258, and min_{m≥1} T_{R*}(m) = 5/6 − √15/5 ≈ 0.058737 > 1/18.
*Proof.* R_α = ±(α, 2α) is sum-free for α ≤ 1/6: R_α + R_α = (−α, α) ∪ ±(2α, 4α) misses R_α because 4α ≤ 1 − 2α. It is complete for α ≥ 1/8, since then ±(2α, 4α) covers (2α, 1 − 2α).
For 1/8 ≤ α ≤ 1/6 direct integration gives T(1) = 2α − 6α², T(2) = 20α² − 6α + 1/2 and T(3) = 30α² − 6α + 1/3. These meet at α² = 1/60, where T(2) = T(3) = 5/6 − √15/5 and T(1) ≈ 0.158.
For every m, 1 − 2‖t‖ = 1/2 + (4/π²) Σ_{j odd} cos(2πjt)/j² gives T(m) = α + (4/π²) Σ_{j odd} λ(jm)/j², with λ(n) = (sin 4πnα − sin 2πnα)/(πn), so |λ(n)| ≤ 2/(πn).
Hence T(m) ≥ α − 7ζ(3)/(π³m), which is at least 0.0612 for m ≥ 4. ∎
On [1/8, 1/6], T(3) increases, while T(2) decreases up to α = 0.15 and stays below 1/18 after that; so min(T(2), T(3)) is largest at α = 1/√60. A scan of 0.01 ≤ α ≤ 1/6 finds nothing better in the family (`src/rstar.py`, `results/circle_interval_pair.txt`).
In the same family S peaks at 0.0679 (α ≈ 0.1289), against 0.0658 for the middle third [NUMÉRICO].

**Corollary K (ℤ_p) [CERTIFICADO for the primes tested].** For every prime 100 < p ≤ 2000, one of the three sets ±[u, 2u − 1] with u = round(p/√60) − 1, round(p/√60) or round(p/√60) + 1 is sum-free and has min over all characters of T(χ) > 1/18.
The margin is at least 0.0005, and at least 0.0029 for p > 1000. At p = 5003, 10007 and 20011 the value is 0.05871, 0.05872 and 0.05874. At every prime tested it is attained at r = 2 or r = 3, as in the circle (`src/intervalpair.c`, `results/zp_interval_pair.txt`).
These sets never beat the exact maxima of Computation Z, and for p = 11, 13, 17, 19, 23 and 43 they are optimal.
This answers the Question of the second part: max_D min_χ T(χ) is not 1/18 + O(1/p). It is at least 1/18 + 0.0029 for every prime 1000 < p ≤ 2000, and we expect it to stay at least 5/6 − √15/5 − o(1) for all p.
That last statement is [CONJETURA]: the error estimate for characters r of every size is not written.

**Computation Z, extended again [CERTIFICADO].** `bb3 -u -w` proves p = 181 (85 million nodes), and `bb2 -u` confirms p = 173 (86 million nodes).
So Conjecture C holds in ℤ_p for every prime p ≤ 181, and for every p ≤ 173 two versions of the program agree (`results/zp_threshold_157_plus.txt`).

**Conjecture K [CONJETURA].** Every symmetric sum-free measurable R ⊂ 𝕋 has min_{m≥1} T_R(m) ≤ 5/6 − √15/5, with equality for R*. The evidence is Computation K. Partial results and a sharper statement are in the fifth part below.

**What this changes.** In the rank-one limit, the extremal sets for C and for S are complete interval pairs, with min T → 0.0587 and S ≈ 0.068, margins of 0.021 and 0.012 below 2/25.
The cyclotomic sets of small p (Observation Y) and the satellites seen at moderate p are finite-p effects on top of this.
Bohr sets of higher rank (sum-free sets in 𝕋^m, m ≥ 2) are not covered. A local search over cells in 𝕋² was not reliable (in the circle the same search missed the exact optimum by 0.01), so we report nothing for m ≥ 2.

## Conjecture K: partial results (25 Dec 2026, fifth part)

Notation: T_R(m) = ∫_R (1 − 2‖my‖) dy, μ = μ(R), v* = 5/6 − √15/5 ≈ 0.058737, R_a = ±(a, 2a), and M = (1/3, 2/3), the middle third.
For a symmetric R, T_R(m) = μ/2 + (4/π²) Σ_{j odd} λ_R(jm)/j², with λ_R(n) = ∫_R cos(2πny) dy.

**Lemma K0 [DEMOSTRADO].** Let R ⊂ 𝕋 be symmetric and measurable.
- (a) If R ⊂ R′, then T_R(m) ≤ T_{R′}(m) for every m, because 1 − 2‖t‖ ≥ 0. So Conjecture K only needs maximal sum-free sets.
- (b) min_m T_R(m) ≤ μ/2. For irrational y the averages (1/n) Σ_{m≤n} (1 − 2‖my‖) tend to ∫₀¹ (1 − 2‖t‖) dt = 1/2 (Weyl), so by dominated convergence (1/n) Σ_{m≤n} T_R(m) → μ/2. Hence Conjecture K holds when μ ≤ 2v* ≈ 0.1175.
- (c) For q ≥ 1 let S_q(R) = {x : qx ∈ R}. If R is sum-free, so is S_q(R), since q(x + y) = qx + qy. It has the same measure, and with g = gcd(m, q):
  T_{S_q(R)}(m) = μ/2 if q/g is even, and T_{S_q(R)}(m) = (1 − (g/q)²) μ/2 + (g/q)² T_R(m/g) if q/g is odd. In particular T_{S_q(R)}(m) = T_R(m/q) when q | m.

*Proof of (c).* 1_{S_q(R)}(x) = 1_R(qx), so λ_{S_q(R)}(n) is λ_R(n/q) when q | n and 0 otherwise. In the series for T(m), q | jm holds exactly when (q/g) | j. For odd j this needs q/g odd, and then j = (q/g)k with k odd. ∎

Two consequences, both [DEMOSTRADO]:
- **The extremal set is not unique.** By (b), each value in (c) is at least min_m T_R(m). So min_m T_{S_q(R)}(m) = min_m T_R(m), and every S_q(R*) attains v*. S_q(R*) consists of q pairs of arcs.
- **The witness character can be arbitrarily large.** For q ≥ 2 and m < q, T_{S_q(R*)}(m) ≥ (8/9) μ(R*)/2 ≈ 0.115. So no argument that only looks at a bounded set of characters can prove Conjecture K.

`src/preimage.py` checks the formula in (c) on R* by direct integration (error ≤ 10⁻¹⁵ for q ≤ 12, m < 200).

**Theorem K1 (one pair of arcs) [DEMOSTRADO].** Let R = ±(a, b) with 0 ≤ a < b ≤ 1/2 be sum-free. Then min_m T_R(m) ≤ v*, with equality only if R = R* up to a null set.
This covers every symmetric sum-free set that is a union of at most two arcs.

*Proof.* Step 1 (shape).
- (a, b) − (a, b) = (a − b, b − a) meets (a, b) unless b ≤ 2a.
- If a < 1/3 < b, the open set (2a, 2b) ⊂ R + R contains 2/3, and so does −(a, b) ⊂ R.

So either a ≥ 1/3, or b ≤ min(2a, 1/3).

Step 2 (reduction).
- If a ≥ 1/3, then R ⊂ M and T_R(1) ≤ T_M(1) = 2∫_{1/3}^{1/2} (1 − 2t) dt = 1/18.
- If a > 1/6 and b ≤ 1/3, then R ⊂ ±(1/6, 1/3) = S_2(M), so T_R(2) ≤ T_M(1) = 1/18 by Lemma K0.
- Otherwise a ≤ 1/6 and b ≤ 2a, so R ⊂ R_a.

Step 3 (the family R_a, 0 < a ≤ 1/6).
- For 1/12 ≤ a ≤ 1/6 we have 3a ≤ 1/2 ≤ 6a ≤ 1, and integration gives T(3) = 30a² − 6a + 1/3. On [1/12, 1/8] this is at most max(1/24, 5/96) = 5/96 < v*.
- On [1/8, 1/6], T(3) increases strictly (derivative 60a − 6 > 0). T(2) = 20a² − 6a + 1/2 decreases strictly up to a = 0.15 and is at most 1/18 on [0.15, 1/6]. Both equal v* at 1/√60 ∈ (1/8, 0.15). So min(T(2), T(3)) ≤ v*, with equality only at a = 1/√60.
- For 0 < a < 1/12, let j = ⌈1/(12a)⌉ ≥ 2, so that g = ja ∈ [1/12, 1/6). Substituting u = jt in ∫_a^{2a} (1 − 2‖jmt‖) dt gives T_{R_a}(jm) = T_{R_g}(m)/j, so min_m T_{R_a}(m) ≤ v*/2.

Step 4 (equality). If μ(R_a ∖ R) > 0, then T_R(m) < T_{R_a}(m) for every m, since 1 − 2‖my‖ > 0 for almost every y. With Steps 2 and 3, equality forces R = R_a with a = 1/√60. ∎

A grid check covers all 240,200 sum-free pairs with endpoints in (1/2400)ℤ and m < 400. Its largest min T is 0.058681, at the grid point next to R* (`src/k1check.py`).
It also checks the dilation step on 2000 values of a < 1/12.

**Corollary K1 in ℤ_p [DEMOSTRADO for p > 181; CERTIFICADO for p ≤ 1000].** Let p be prime and let D = ±P ⊂ ℤ_p be symmetric and sum-free, with P an arithmetic progression. Then:
- some character has T(χ) ≤ 2/25, which is Conjecture C for these D;
- if a dilate of D is ±[u, w] with 1 ≤ u ≤ w ≤ (p − 1)/2 and u ≥ p/12, then min_χ T(χ) ≤ v* + (p + 2)/p², which is < 0.0645 for p > 181.

*Proof for p > 181.* A progression is a dilate of an interval, and min_χ T is the same for all dilates. Since 0 ∉ D, we may take D = ±[u, w] with 1 ≤ u ≤ w ≤ (p − 1)/2.

Sum-freeness gives two conditions:
- If w ≥ 2u, then u + u ∈ D. So w ≤ 2u − 1.
- If 3u ≤ p ≤ 3w, then p = s + t + v with s, t, v ∈ [u, w], so s + t ≡ −v. So 3w < p or 3u > p.

Let Mid_p = {x : p/3 < x < 2p/3}. There are three cases:
- (i) If 3u > p, then D ⊂ Mid_p and T_D(1) ≤ T_{Mid_p}(1).
- (ii) If 3w < p and 2u − 1 > (p − 1)/3, then 2D ⊂ Mid_p, so T_D(2) = T_{2D}(1) ≤ T_{Mid_p}(1).
- (iii) Otherwise D ⊂ D_u = ±[u, 2u − 1] with u ≤ (p + 2)/6.

The function 1 − 2‖·‖ is 2-Lipschitz, so each term (1/p)(1 − 2‖rs/p‖) differs from the integral of 1 − 2‖ry‖ over [s/p, (s + 1)/p] by at most r/p².
- In cases (i) and (ii) this gives T_{Mid_p}(1) ≤ 1/18 + 1/(3p) + 2/p² < 0.0575.
- In case (iii), put a = u/p. If a < 1/12, then d ≤ 2u/p < 1/6 and Corollary E1 gives C.
- Otherwise in case (iii), T_{D_u}(r) ≤ T_{R_a}(r) + 2ur/p² ≤ T_{R_a}(r) + r(p + 2)/(3p²), with 1/12 ≤ a ≤ (p + 2)/(6p) < 0.1685. Here T_{R_a}(r) means the integral, even when R_a is not sum-free.
- Step 3 of Theorem K1 gives min(T_{R_a}(2), T_{R_a}(3)) ≤ v* on [1/12, 1/6]. On (1/6, 0.1685] the formula for T(2) still holds (it is valid up to a = 1/4) and gives at most 0.0569. So min_χ T ≤ v* + (p + 2)/p². ∎

`src/apcheck.c` computes min_χ T exactly in integers for every sum-free ±[u, w] and every prime 5 ≤ p ≤ 1000, 2,068,738 sets in all. Neither bullet fails.
It also confirms the characterization "w ≤ 2u − 1 and (3w < p or 3u > p)" against a direct test. The largest min_χ T is 2/25 at p = 5 (the pentagon), 0.0597 for 183 ≤ p ≤ 400 and 0.0591 for 401 ≤ p ≤ 1000.
The class is small, but the proof works for every p, without a computer for p > 181.

**Computation K2 (two and three pairs of arcs) [CERTIFICADO; floating point, rounding errors below 10⁻¹²].** `src/kpair.c` is a branch and bound over the endpoints of R = ∪_{i≤k} ±(a_i, b_i), with a_i, b_i ∈ [0, 1/2], where pair i is empty if b_i ≤ a_i, and a₁ ≤ … ≤ a_k.
A box of endpoints is closed in either of two ways:
- (i) The set ∪ ±(max a_i, min b_i), which lies inside every set of the box, is not sum-free.
- (ii) U = min(μ_out/2, min_{m≤64} T_out(m)) ≤ v* + ε. Here μ_out and T_out are computed on the merged union ∪ ±(min a_i, max b_i), which contains every set of the box (Lemma K0 (a) and (b)).

The results:
- k = 1, ε = 10⁻⁶: 528 boxes, none open, as Theorem K1 predicts.
- k = 2, ε = 10⁻⁵: 511 million boxes, none open. So every symmetric sum-free set whose part in (0, 1/2) is a union of at most two intervals has min_m T ≤ v* + 10⁻⁵.
- k = 3, ε = 2·10⁻³: 3.25 billion boxes, none open (12 minutes on four cores). So with at most three intervals in (0, 1/2), min_m T ≤ v* + 0.002.
- Negative control: with ε = −2·10⁻³ (a false claim, since R* reaches v*) and no box narrower than 2·10⁻³, open boxes remain in each of the 32 slices with a₁ < 1/3 and in none of the others. The worst of them contain R* with a short second pair. So the program does not close boxes it should keep.

Almost all the work is spent near R* with a second pair that can shrink to nothing. Such boxes can only be closed by the bound, which needs width about ε. That is why we stopped at ε = 10⁻⁵ for k = 2, where 10⁻⁶ would take about 50 times longer.
A first version added T over overlapping pairs and so could never close boxes where two pairs overlap. The merged union fixes that.

**Computation K3 (continuous refinement) [NUMÉRICO].** We took every maximal cell set of Computation K with min T ≥ 0.040 at N = 121 (391 sets), and with min T ≥ 0.045 at N = 151 (160 sets).
Each was turned into a union of intervals and its endpoints optimized: Nelder–Mead on min_{m≤200} T minus a penalty for sums, from three starts (`src/krefine.py`, using `src/torus_dump.cpp`).
None goes above v*. The best are R* (to 10⁻⁶), S₂(R*) = ±(α/2, α) ∪ ±(1/2 − α, 1/2 − α/2) with α = 1/√60 (to 3·10⁻⁵), and S₃(R*) (to 4·10⁻⁴). These are exactly the extremal sets of Lemma K0.

**Conjecture K, restated [CONJETURA].** Every symmetric sum-free measurable R ⊂ 𝕋 has min_m T_R(m) ≤ v*, with equality exactly for R* and its preimages S_q(R*), q ≥ 1, up to null sets.
Status:
- [DEMOSTRADO] for one pair of arcs (Theorem K1) and for μ ≤ 0.1175 (Lemma K0).
- [CERTIFICADO] to within 10⁻⁵ for two pairs and to within 2·10⁻³ for three (Computation K2).
- [DEMOSTRADO] for every set contained in some S_q(M), since then T(q) ≤ 1/18 by Lemma K0.

**What is missing.** A general proof has to handle sets with many arcs, and by Lemma K0 (c) it cannot rely on a bounded set of characters.
A natural route is structural. Show that a maximal sum-free set with 0.1175 < μ ≤ 1/3 is, up to some S_q, close to a union of few arcs, and then prove a stability version of Theorem K1. (The stability version is now in the sixth part.)
Near μ = 1/3 the containment in some S_q(M) would be enough. Lev ("On sum-free subsets of the torus group", Funct. Approx. 37 (2007)) is cited as describing sum-free subsets of 𝕋 of measure above an absolute constant α₀ < 1/3. We could not read the paper, so we use nothing from it.
Nothing here changes the status of Problem 128. In ℤ_p the new proved case is the progressions (Corollary K1); the complete sets of intermediate p are still open.

## A stable version of Theorem K1 (25 Dec 2026, sixth part)

Notation as in the fifth part, with α = 1/√60, g_m(t) = 1 − 2‖mt‖ and τ_m(c) = T_{R_c}(m) = 2∫_c^{2c} g_m.
For a symmetric R put E = R ∩ (0, 1/2), and let c and d be the essential infimum and supremum of E.
The question is whether Theorem K1 survives when R is only close to a pair of arcs. It does, in two senses, both proved below:
- near R* we only need R to keep almost all of R*, with no condition on what is added;
- near every other sum-free pair of arcs we need closeness in measure.

**Theorem K1⁺ [DEMOSTRADO].** Let R ⊂ 𝕋 be symmetric and sum-free, with 1/8 < c ≤ 0.14 and d ≤ 2c + 0.02. Then min(T_R(2), T_R(3)) ≤ v*, with equality only for R = R* up to a null set.
So inside ±(c, 2c + 0.02), no sum-free set beats the best pair of arcs, however many pieces it has.

*Proof.* If d ≤ 2c, then R ⊂ R_c and Theorem K1 applies. So assume 0 < λ := d − 2c ≤ 0.02.

Step 1 (the real line).
- E ⊂ (c, d) ⊂ (0, 0.3). If x, y, z ∈ E and x + y = z in ℝ, the same holds in 𝕋, so sum-freeness forbids this for almost all x, y.
- Such a solution needs z ≥ 2c and x, y ≤ z − c ≤ d − c.
- Put Lo = (c, d − c) and Hi = (2c, d); they are disjoint because d < 3c. Put L = E ∩ Lo and H = E ∩ Hi.
- The only constraint left is that x + y ∉ H for almost all x, y ∈ L.

Step 2 (the holes pay for H). Let G = Lo ∖ L. Then H ⊂ c + G up to a null set.
- For almost every x ∈ L, μ(H ∩ (x + L)) = 0. Since c is the essential infimum of E and E ∩ (c, c + λ) ⊂ L, such x exist arbitrarily close to c.
- For such an x, x + Lo ⊃ (x + c, d), so μ(H ∖ (x + G)) ≤ x − c.
- As x → c, μ((x + G) Δ (c + G)) → 0.

Step 3 (comparison with R_c).
- E ∩ (c, 2c) ⊂ (c, 2c) ∖ G, and g_m ≥ 0. So T_R(m) ≤ τ_m(c) − 2∫_G g_m + 2∫_H g_m ≤ τ_m(c) + 2∫_{H′} δ_m, where H′ = H − c ⊂ G and δ_m(t) = g_m(t + c) − g_m(t).
- On Lo ⊂ (1/8, 0.16) we have g₂(t) = 1 − 4t and g₃(t) = 1 − 6t. On Hi ⊂ (1/4, 0.3) we have g₂ = 4t − 1 and g₃ = 6t − 1.
- So δ₂(t) = 8t + 4c − 2 ≤ −m₂ and δ₃(t) = 12t + 6c − 2 ≤ M₃, with m₂ = 2 − 12c − 8λ > 0 and M₃ = 18c − 2 + 12λ > 0.
- With η = μ(H′): T₂ ≤ τ₂(c) − 2m₂η and T₃ ≤ τ₃(c) + 2M₃η.

Step 4 (two cases). Put σ = α + c. By the formulas of Proposition K, valid for 1/8 ≤ c ≤ 1/6, τ₂(c) − v* = (α − c)(6 − 20σ) and v* − τ₃(c) = (α − c)(30σ − 6).
- If c ≥ α, then T₂ ≤ τ₂(c) ≤ v*, because τ₂ decreases on [1/8, 0.15]. Equality needs c = α, η = 0 and E ⊇ (c, 2c) almost everywhere, that is R = R*.
- If c < α, then τ₃(c) < v*. If moreover T₃ ≥ v*, then 2M₃η ≥ v* − τ₃(c) > 0, and T₂ ≤ τ₂(c) − (m₂/M₃)(v* − τ₃(c)) = v* + (α − c)[(6 − 20σ) − (m₂/M₃)(30σ − 6)].
- The bracket is negative when m₂(30σ − 6) − M₃(6 − 20σ) > 0. This expression is linear in c (the c² terms cancel) and decreases in λ. At λ = 0.02 it is 0.102 at c = 1/8 and 0.036 at c = α. So min(T₂, T₃) < v* when c < α. ∎

The condition still holds up to λ ≈ 0.0215 (`src/kstab.py`). The numerical check below suggests the theorem is true on a much larger range.

**Corollary K1-local (R* is a strict local maximum) [DEMOSTRADO].** Let R be symmetric and sum-free with μ(R* ∖ R) ≤ 0.004. Then min(T_R(2), T_R(3)) ≤ v*, with equality only for R = R*. Nothing is assumed about R ∖ R*.

*Proof.* Let A = R* ∖ R, with μ(A) = 2a₁ ≤ 0.004, and let r = 1_{R*} ∗ 1_{R*}.
- For almost every x ∈ R ∖ R*, almost every y with y, x − y ∈ R* has y ∈ A or x − y ∈ A, since otherwise y, x − y and x are all in R.
- The set of such y has measure r(x) and is symmetric under y ↦ x − y. So r(x) ≤ 2μ(A) = 4a₁ for almost every x ∈ R ∖ R*.
- On [0, 1/2] ∖ (α, 2α), r(x) = 2(α − x) on [0, α], r(x) = x − 2α on [2α, 3α], and r(x) ≥ 8α − 1 ≈ 0.0328 on [3α, 1/2] (checked against a numerical convolution in `src/kstab.py`).
- Hence E ⊂ (α − 2a₁, 2α + 4a₁) up to a null set. Also c ≤ α + a₁, since otherwise (α, c) ⊂ A.
- So 1/8 < α − 0.004 ≤ c ≤ α + 0.002 < 0.14 and d − 2c ≤ 8a₁ ≤ 0.016, and Theorem K1⁺ applies. ∎

This is where completeness of R* enters: r vanishes only at the endpoints of the arcs, so whatever is added has to sit next to them.

**Lemma K1-near (near-extremal pairs are near R*) [DEMOSTRADO].** Let ±(a, b) be sum-free with min_m T ≥ v* − η, where η ≤ 0.003. Then:
- α − 0.62η ≤ a ≤ α + 2.4η;
- 0 ≤ 2a − b ≤ 7.2η;
- μ(R* ∖ ±(a, b)) ≤ 20η.

*Proof.* The cases of Theorem K1 other than ±(a, b) ⊂ R_a with 1/8 ≤ a < 0.15 give min T ≤ max(1/18, 5/96) < v* − 0.003. So we are in that case.
- On [1/8, α], τ₃ is convex, so it lies below its chord: v* − τ₃(a) ≥ 1.623(α − a). On [α, 0.15], τ₂ also lies below its chord: v* − τ₂(a) ≥ 0.418(a − α). This bounds a.
- For b, T₃ = τ₃(a) − 2∫_b^{2a} g₃ ≥ v* − η, with τ₃(a) ≤ v* + 5.23η. So 2∫_b^{2a} (6t − 1) dt ≤ 6.23η.
- Since 12a − 1 ≥ 0.5269, this forces 2a − b < 0.03, and then 2a − b ≤ 7.13η.
- Finally μ(R* ∖ ±(a, b)) ≤ 2[(a − α)⁺ + (2α − b)⁺] ≤ 19.2η. ∎

The grid in `src/kstab.py` covers 7380 sum-free pairs with 10⁻⁶ < v* − min T ≤ 0.003. On it the ratio μ(R* ∖ R₀)/(v* − min T) is at most 3.1, so the constant 20 is far from sharp.

**Corollary K1-neighbourhood [DEMOSTRADO].** Let R be symmetric and sum-free, and let μ(R Δ R₀) ≤ 1.9·10⁻⁴ for some sum-free pair of arcs R₀. Then min_m T_R(m) ≤ v*.

*Proof.* |T_R(m) − T_{R₀}(m)| ≤ μ(R Δ R₀) =: η₁ for every m.
- If min T_{R₀} ≤ v* − η₁, we are done.
- Otherwise Lemma K1-near gives μ(R* ∖ R₀) ≤ 20η₁. Then μ(R* ∖ R) ≤ 21η₁ ≤ 0.004, and Corollary K1-local applies. ∎

**Computation K4 (discretized exhaustive check of Theorem K1⁺) [CERTIFICADO for the discretization].** `src/klocal.c` takes c and λ, and cuts Lo = (c, c + λ) and Hi = (2c, 2c + λ) into n cells.
- For every union L of Lo cells it takes H to be every Hi cell not met by L + L (the best choice, since g_m ≥ 0) and the middle (c + λ, 2c) in full.
- The resulting set is sum-free. The program computes T(2), T(3) and min_{m≤64} T exactly.
- With λ = 0.02, n = 20 (all 2^20 sets L) and 15 values of c in (1/8, 0.14], the largest min(T₂, T₃) is v* − 4.6·10⁻⁷, at the cell version of R*. The same holds with all m ≤ 64.
- Outside the hypotheses of the theorem (λ = 0.05 with c = 0.11, 0.12, 0.129; c = 0.15 with λ = 0.03), the maximum still stays below v* (`results/circle_k_stable.txt`).

**What is still open.** Neighbourhoods of the other extremal sets S_q(R*), q ≥ 2, are not covered (they are in the seventh part). Nor are sum-free sets far from every pair of arcs, such as the many-arc maximal sets of Computation K; for those we only have numerical evidence.
For S_q(R*), the localization step would need the representation function of S_q(R*). It vanishes at more points, and the extra pieces can then sit in more places.

## Stability at every extremal set S_q(R*) (25 Dec 2026, seventh part)

The sixth part left open the neighbourhoods of S_q(R*), q ≥ 2, which are extremal too by Lemma K0 (c). They are covered now, for every q, by one idea: push R forward along x ↦ qx.

For a symmetric R and q ≥ 1, the push-forward is h_q(u) = (1/q)·#{k ∈ {0, …, q−1} : (u + k)/q ∈ R}. It is an even function 𝕋 → [0, 1]. For such a function h put T_h(m) = ∫_𝕋 h g_m, so that T_{1_R} = T_R.

**Lemma P (push-forwards) [DEMOSTRADO].** Let R be symmetric and sum-free, and q ≥ 1.
- (a) T_R(qm) = T_{h_q}(m) for every m ≥ 1.
- (b) Property P1: for almost every x with h_q(x) > 0 and almost every t, h_q(t) + h_q(x + t) ≤ 1.
- (c) For every symmetric S, r_{S_q(S)}(x) = r_S(qx), where r_S = 1_S ∗ 1_S.
- (d) The push-forward of S_q(S) is 1_S.

*Proof.* (a) The map y ↦ qy is q-to-1 and preserves measure, and g_{qm}(y) = g_m(qy). So ∫_R g_m(qy) dy = ∫ h_q g_m.

(b) Take y ∈ R. For almost every s, the points s and y + s are not both in R.
- The preimages of t are s_k = (t + k)/q, and the preimages of qy + t are exactly the points y + s_k.
- Averaging 1_R(s_k) + 1_R(y + s_k) ≤ 1 over k gives h_q(t) + h_q(qy + t) ≤ 1. This holds for almost every y ∈ R, and h_q(x) > 0 means exactly that x = qy for some y ∈ R.

(c) The same change of variables gives r_{S_q(S)}(x) = ∫ 1_S(qy) 1_S(qx − qy) dy = ∫ 1_S(z) 1_S(qx − z) dz.

(d) is immediate. ∎

For h = 1_E, P1 just says that E is sum-free. For functions with intermediate values it is weaker: h ≡ 1/2 satisfies P1 and has T_h(m) = 1/4 for every m. So P1 alone cannot give K on the whole circle; it is a local tool. (That h is not a push-forward, since ∫h = 1/2 exceeds the largest measure of a sum-free set, 1/3.)

**Theorem K1⁺, fractional form [DEMOSTRADO].** Let h : 𝕋 → [0, 1] be even with property P1, and let c and d be the essential infimum and supremum of {h > 0} ∩ (0, 1/2). If 1/8 < c ≤ 0.14 and d ≤ 2c + 0.02, then min(T_h(2), T_h(3)) ≤ v*, with equality only for h = 1_{R*}.

*Proof.* The proof of Theorem K1⁺ goes through with these changes; Lo, Hi, λ, m₂, M₃ and σ are as there.
- Step 1 is not needed. The case d ≤ 2c is the case η = 0 below.
- Step 2 becomes h(u) ≤ 1 − h(u − c) for almost every u ∈ Hi.
  - P1 with t = u − x gives h(u) + h(u − x) ≤ 1 for almost every u, and for almost every x with h(x) > 0.
  - Such x exist arbitrarily close to c, and h(· − x) → h(· − c) in L¹ as x → c.
- Step 3. Put φ(t) = h(t + c) for t ∈ Lo, so that 0 ≤ φ ≤ 1 − h on Lo. Since g_m ≥ 0 and Lo ⊂ (c, 2c),
  T_h(m) = 2∫_c^{2c} h g_m + 2∫_{Hi} h g_m ≤ τ_m(c) − 2∫_{Lo} (1 − h) g_m + 2∫_{Lo} φ(t) g_m(t + c) dt ≤ τ_m(c) + 2∫_{Lo} φ δ_m.
- Step 4 is unchanged, with η = ∫_{Lo} φ. Equality forces c = α, φ = 0 and h = 1 almost everywhere on (α, 2α), that is h = 1_{R*}. ∎

**Corollary K1-local at S_q(R*) [DEMOSTRADO].** Let q ≥ 1, and let R be symmetric and sum-free with μ(S_q(R*) ∖ R) ≤ 0.004. Then min(T_R(2q), T_R(3q)) ≤ v*, with equality only for R = S_q(R*).
Nothing is assumed about R ∖ S_q(R*). For q = 1 this is Corollary K1-local.

*Proof.* Put S = S_q(R*), ε = μ(S ∖ R) and h = h_q.
- Localization, exactly as in Corollary K1-local: for almost every x ∈ R ∖ S, r_S(x) ≤ 2ε.
- By Lemma P (c), r_{R*}(qx) ≤ 2ε. Since 2ε < 8α − 1, the formula for r_{R*} gives qx ∈ ±[α − ε, α] ∪ ±[2α, 2α + 2ε].
- If h(u) > 0, some preimage of u lies in R. A preimage inside S maps into R*. So {h > 0} ⊂ ±(α − ε, 2α + 2ε) up to a null set.
- If h = 0 on (α, c), then every preimage of ±(α, c) is missing from R. These preimages lie in S and have measure 2(c − α), so c ≤ α + ε/2.
- Hence 1/8 < α − 0.004 ≤ c ≤ α + 0.002 < 0.14 and d − 2c ≤ 4ε ≤ 0.016.
- By Lemma P (b), h has P1, so the fractional Theorem K1⁺ applies. Lemma P (a) turns T_h(2) and T_h(3) into T_R(2q) and T_R(3q).
- Equality forces h = 1_{R*}. Then R contains every preimage of R*, so R ⊇ S, and nothing else, so R ⊆ S. ∎

**Corollary K1-neighbourhood for the whole family [DEMOSTRADO].** Let R be symmetric and sum-free, and let μ(R Δ S_q(R₀)) ≤ 1.9·10⁻⁴ for some q ≥ 1 and some sum-free pair of arcs R₀. Then min_m T_R(m) ≤ v*.

*Proof.* Put η₁ = μ(R Δ S_q(R₀)). By Lemma P (a) and (d), T_{S_q(R₀)}(qm) = T_{R₀}(m).
- If T_{R₀}(m) ≤ v* − η₁ for some m, then T_R(qm) ≤ T_{S_q(R₀)}(qm) + η₁ ≤ v*.
- Otherwise Lemma K1-near gives μ(R* ∖ R₀) ≤ 20η₁.
  - Then μ(S_q(R*) ∖ S_q(R₀)) = μ(S_q(R* ∖ R₀)) ≤ 20η₁ and μ(S_q(R*) ∖ R) ≤ 21η₁ ≤ 0.004.
  - The corollary above applies. ∎

So K holds on a neighbourhood in measure of the whole family 𝓕 = {S_q(R₀) : q ≥ 1, R₀ a sum-free pair of arcs}, which contains every extremal set we know.
In other words, **Conjecture K now follows from a purely structural statement:** every sum-free R with min_m T_R(m) ≥ v* lies within measure 1.9·10⁻⁴ of 𝓕.
Computation K3 is consistent with this: every near-extremal set that the continuous refinement found converged to R*, S₂(R*) or S₃(R*).

**Computation K5 (checks).** Outputs in `results/circle_k_sq.txt`.
- [NUMÉRICO] `src/ksq.py` checks the pieces of Lemma P.
  - Lemma P (c) for q = 2, 3 on a grid of 120000 points: exact up to rounding.
  - P1 for the push-forwards (q = 2, 3, 4) of 36 random maximal sum-free cell sets: 7·10⁶ pairs, no violation.
  - T_R(qm) = ∫ h_q g_m to 10⁻⁹.
- [CERTIFICADO for the discretization] `src/klocal.c` with a fifth argument checks the fractional Theorem K1⁺.
  - h takes values in {0, ½, 1} on 15 Lo cells or {0, ¼, …, 1} on 10, and Hi is as large as P1 allows.
  - Over 7 values of c in (1/8, 0.14], the largest min(T₂, T₃) is v* − 4.6·10⁻⁷, at the cell version of R*.
  - It also stays below v* outside the hypotheses (λ = 0.05 with c = 0.11 or 0.12).
- [NUMÉRICO] `src/ksqsearch.c` runs simulated annealing over sum-free unions of 6000 cells.
  - It starts at the cell version of S_q(R*) and maximizes min(T(2q), T(3q)) subject to μ(S_q(R*) ∖ C) ≤ budget.
  - For q = 1, 2, 3 and budgets 0.004, 0.02 and 0.06, the best value stays below v*, by 5.6·10⁻⁵ to 1.7·10⁻⁴ (the cost of whole cells). At those sets min_{m≤64} T is the same number.
- Positive control: the same search for one character alone, with budget 0.02, reaches 0.064–0.072 > v* in all six cases (q = 1, 2, 3; T(2q) or T(3q)). So the search does move; what the theorem controls is the minimum of two characters.
- Limitation: even with budget 0.26, enough to remove R* entirely, the search stays near R*. It does not find M = (1/3, 2/3), whose min(T(2), T(3)) is 1/6. So these runs say nothing about sets far from 𝓕.

**What is still open.** The structural statement above, that is, sum-free sets far from 𝓕, such as the many-arc maximal sets of Computation K. For those we still only have numerical evidence. (The eighth part proves it for sets with at most four arcs.)

## Finite unions of arcs: Conjecture K exactly for at most four arcs (25 Dec 2026, eighth part)

The seventh part reduced Conjecture K to a structural statement: every sum-free R with min_m T_R(m) ≥ v* lies within measure 1.9·10⁻⁴ of 𝓕 = {S_q(R₀)}. This part proves that statement for every set whose part in (0, 1/2) has at most four components, in its strongest form. It also shows that finite unions of arcs are enough for the whole conjecture.

**Lemma A (approximation by finite unions of arcs) [DEMOSTRADO].** For every symmetric sum-free measurable R ⊂ 𝕋 and every δ′ > 0 there is a symmetric sum-free finite union of open arcs R′ with μ(R Δ R′) < δ′.

*Proof.* For δ > 0 let f_δ(x) = μ(R ∩ (x − δ, x + δ))/(2δ), which is continuous and even, and let R_δ = {f_δ > 3/4}, an open symmetric set.
- R_δ is sum-free. Take x, y ∈ R_δ and put A = (R − x) ∩ (−δ, δ) and B = (R − y) ∩ (−δ, δ), so μ(A), μ(B) > 3δ/2.
  - For |z| < δ, the sets A and z − B meet the interval J = (−δ, δ) ∩ (z − δ, z + δ), of length 2δ − |z|, in measure more than 3δ/2 − |z| each.
  - So μ(A ∩ (z − B)) > 3δ − 2|z| − (2δ − |z|) = δ − |z| > 0, and r = 1_R ∗ 1_R satisfies r(x + y + z) ≥ μ(A ∩ (z − B)) > 0.
  - Since R is sum-free, r = 0 almost everywhere on R. Hence R ∩ (x + y − δ, x + y + δ) is null, f_δ(x + y) = 0, and x + y ∉ R_δ.
- μ(R Δ R_δ) → 0 as δ → 0. By Lebesgue's differentiation theorem f_δ → 1_R almost everywhere, so 1_{R_δ} → 1_R almost everywhere; then use dominated convergence.
- R_δ is a countable union of disjoint open arcs, closed under x ↦ −x. Keep finitely many of them, still closed under x ↦ −x, carrying all of μ(R_δ) but δ′/2. A subset of a sum-free set is sum-free. ∎

Since |T_R(m) − T_{R′}(m)| ≤ μ(R Δ R′) for every m, the supremum of min_m T over all sum-free sets equals the supremum over sum-free finite unions of arcs. **So Conjecture K holds if and only if, for every k, it holds for the sets whose part in (0, 1/2) is a union of at most k intervals.** The computations of the fifth part, and the one below, are therefore steps of the conjecture itself, not only evidence for it.

**Three new rules for the branch and bound.** `src/kpair.c` (Computation K2) gets three optional rules; with all of them off it gives the same output as before, node for node.
- (iii) Local closure. Close a box if its inner set I = ∪ ±(max a_i, min b_i) loses at most 0.004 of some S_q(R*), q ≤ Q. Every set of the box contains I, so Corollary K1-local at S_q(R*) applies to every sum-free set of the box, whatever the rest of the box holds.
- Tightening. Every sum-free set R of the box contains I, so it misses I + I. The bound (ii) is computed on the outer union minus I + I.
- Canonical boxes. Search only exactly k nonempty disjoint ordered arcs, a₁ < b₁ ≤ a₂ < … < b_k, leaving fewer arcs to the runs with smaller k.

Rule (iii) replaces the slow part of Computation K2 (boxes near R* with a pair shrinking to nothing, which only the bound could close, at width about ε). The canonical boxes remove redundant representations: with k = 3 and pairs allowed inside one another, R* itself is reached on a 4-dimensional family of endpoint vectors, and no run finished.
Effect, for an exact run (ε = −10⁻¹⁰, so (ii) needs U < v*; WMIN = 10⁻⁸):

| k | rule (iii) | + tightening | + canonical boxes |
|---|---|---|---|
| 2 | 722,996 boxes | 146,050 | 46,394 |
| 3 | not finished in 9 minutes (4 cores) | one slice not finished in 2 minutes | 19.0 million boxes, 11 seconds |

**Computation K6 (Conjecture K exactly for at most four arcs) [CERTIFICADO; floating point, margins 10⁻¹⁰ and 10⁻¹²].** With ε = −10⁻¹⁰, Q = k, the tightening and canonical boxes, the runs for k = 1, 2, 3, 4 leave no box unresolved (`results/circle_k_exact.txt`).
Every box is closed in one of three ways: no sum-free set in it; U < v*; or rule (iii), where min(T(2q), T(3q)) ≤ v* with equality only at S_q(R*). Hence:

> Every symmetric sum-free R ⊂ 𝕋 whose part in (0, 1/2) is a union of at most four intervals has min_m T_R(m) ≤ v*, with equality only for R*, S₂(R*), S₃(R*) and S₄(R*).

This is the structural statement for this class in its strongest form: the only such sets with min T ≥ v* are the members of 𝓕 that have at most four arcs (each S_q(R*) has q arcs in (0, 1/2) and reaches v*, at m = 2q and 3q). It upgrades Computation K2, which gave v* + 10⁻⁵ for two arcs and v* + 2·10⁻³ for three.
- Controls. A different slicing (96 slices instead of 48) gives the same conclusion for k = 3.
- Negative control without the local rule: with ε = −2·10⁻³ (a false claim), Q = 0 and WMIN = 2·10⁻³, 8848 boxes stay open for k = 2. The worst one contains R* with a short piece next to it. So the tightening and the canonical boxes do not close boxes they should keep.
- Negative control with the local rule: with ε = −2·10⁻³, Q = 2 and WMIN = 10⁻⁴, 101 million boxes stay open for k = 2. The worst, at U = v* − 3.9·10⁻⁴, holds R* with a gap near 1/4, and its inner set loses exactly 0.0040 of R*, the edge of the local radius. So rule (iii) does not close anything beyond its radius.
- k = 4: 96 slices of a₁; two of them hit the 1500-second limit and were split into 20 slices each.
  One of those, a₁ ∈ [0.12891, 0.12917], hit it again: it holds every four-arc representation of R* (a₁ = α and three free junctions, a 3-dimensional family). It was split into 96 slices of b₁ (new optional arguments of `kpair.c`).
  The 229 runs together cover every canonical box and close all of them, about 10¹⁰ boxes in all, none open. For k = 4 the only cross-check is this re-splitting of the hard slices; no second slicing of the whole run was made.

**What is still open.** Conjecture K for unions of five or more arcs, and so, by Lemma A, the conjecture itself (the ninth part prepares five arcs). The cost grows fast with k: about 19 million boxes for k = 3 and 10¹⁰ for k = 4, a factor of about 500. A proof for all k needs an idea that does not count arcs.

## Ninth part: gap filling, where the cost lies, and competitors far from the family (25 Dec 2026)

The eighth part settled Conjecture K for at most four arcs, by a branch and bound whose cost grew about 500 times per extra arc. This part looks at where that cost comes from, adds one more rule, searches heuristically for counterexamples with many arcs, and prepares the five-arc run for a home computer. Outputs are in `results/circle_k_ninth.txt`.

**Lemma F (filling a gap) [DEMOSTRADO].** Let R ⊂ 𝕋 be a symmetric sum-free finite union of open arcs, and J ⊂ (0, 1/2) an open interval such that:
- J misses R + R;
- R misses J + J and J − J;
- ±J is sum-free.

Then R ∪ ±J is sum-free.

*Proof.* (R ∪ ±J) + (R ∪ ±J) is the union of R + R, R ± J and ±J ± J. We check each against R and ±J; everything is open, so "misses" means disjoint.
- R misses R + R by hypothesis.
- R meets R + J only if J meets R − R = R + R. The same holds for R − J, by symmetry.
- R misses ±J ± J: this is the second hypothesis and its negative.
- J meets R + R: excluded.
- J meets R + J only if R meets J − J. J meets R − J only if R meets J + J.
- J meets ±J ± J: excluded, since ±J is sum-free.
- The same holds for −J by symmetry. ∎

If J = (b_i, a_{i+1}) is the gap between two consecutive arcs of R, then R ∪ ±J has one arc fewer in (0, 1/2), and T_R(m) ≤ T_{R∪±J}(m) for every m. So the claim for k − 1 arcs gives min T_R ≤ v*. If J has positive length, then at a frequency where T_{R∪±J} = v* we have T_R < v* strictly, so the equality cases stay those of k − 1 arcs.

**Rule (iv) in `kpair.c` (`fill=1`).** Close a box if, for some i, the largest possible gap J = (lo b_i, hi a_{i+1}) satisfies the hypotheses of Lemma F with the outer union in place of R, with a margin of 10⁻¹². It is sound **given Computation K6 for k − 1 arcs**: for k = 5 it uses the certified result for four.
- Effect: k = 2 goes from 46,394 to 32,196 boxes, and k = 3 from 18.9 to 10.3 million (4 seconds; a second certification of K6 for three arcs, now resting on the one for two).
- For k = 4 the gain is only 1.2 to 1.4 times on the slices tried.

**Where the cost lies.** `stats=1` sorts the boxes by three features: whether the outer set covers some S_q(R*) up to 0.004, whether some gap is shorter than 0.01, and whether some arc is shorter than 0.01. On a costly four-arc slice (a₁ ≈ 0.012), 66% of the boxes have all three. They are near some S_q(R*), with a short arc and a short gap, in the shell between the local radius and the region where the bound (ii) closes boxes.
- A larger local radius would thin that shell. The same exact runs with radius 0.016 and 0.06 take 2.5 to 6 times fewer boxes for k = 4.
- This is a diagnostic only: only the radius 0.004 is proved, and the runs with larger radii certify nothing. The gain is real but modest, because the rest of the cost lies elsewhere (next item).

**Computation K7 (heuristic search over k arcs) [NUMÉRICO].** `src/karcs.c` anneals the 2k endpoints of R = ∪ ±(a_i, b_i), scoring each state by R₁ = R ∖ (R + R).
- R₁ is always sum-free: R₁ + R₁ ⊂ R + R, which R₁ misses. So every state is a genuine sum-free set, with no penalty term.
- The score is min(μ(R₁)/2, min_{m≤64} T_{R₁}(m)), and the best set is checked again with m ≤ 20,000.
- Plain mode, k = 4, 5, 6, 8, 10, 12, two seeds of 60 s each (random starts and starts at S_q(R*)): every run ends at R*, between 2·10⁻⁹ and 6·10⁻⁸ below v*. No counterexample.
- Far mode: only sets at distance at least δ from {S_q(R*) : q ≤ 12} (in measure of the symmetric difference), from random starts.
  - For δ = 0.004 the best set is R* with a gap near 1/4, on the boundary of the ball, 3.0·10⁻⁴ below v*. This matches the negative control of the eighth part.
  - For every δ from 0.02 to 0.2, with k = 4 and 8, the search finds sets far from the whole family, **only 4.7–4.8·10⁻⁴ below v***.
    - A = ±(0.0491, 0.0591) ∪ ±(0.1574, 0.2065) ∪ ±(0.2656, 0.3147), at distance 0.22, with T(2), T(8) and T(9) all within 5·10⁻⁶ of the minimum v* − 4.8·10⁻⁴.
    - B = ±(0.0629, 0.0801) ∪ ±(0.1623, 0.1816) ∪ ±(0.2617, 0.3246), at distance 0.27, balanced at m = 2, 5, 8 and 9.
  - Both have three arcs, so K6 covers them, consistently. Their arcs have different lengths, so neither is S_q of a pair of arcs: they are outside 𝓕.

**What the competitors mean.**
- *For a proof.* The structural statement of the seventh part is still consistent with everything found, but it is tight in a new way. Away from 𝓕, min T can come within 5·10⁻⁴ of v* at sets of a different shape, balanced at three or four frequencies at once. A stability argument of the form "far from 𝓕, min T ≤ v* − c" can have c at most about 4.8·10⁻⁴. A reduction from k to k − 1 arcs has to keep that margin.
- *For the search.* The costly region a₁ < 1/8 of the four-arc search (70% of its boxes) is where A and B live (a₁ ≈ 0.049 and 0.063), together with S₂(R*), S₃(R*) and S₄(R*). Near A and B the bound must prove U < v* with only 5·10⁻⁴ to spare, far from the family, so no local radius helps there.

**The cost of five arcs.**
- From k = 3 to 4 the whole search grew 530 times, and on four slices of 1920 the growth from 4 to 5 arcs (52–71 times) was like that from 3 to 4 (49–76 times).
- Assuming the whole search grows about as before, k = 5 needs about 5·10¹² boxes, uncertain by a factor of 3 either way.
- At about 10⁶ boxes per second per process, that is roughly a week on a 12-thread desktop.
- Knuth's random-descent estimator of the tree size does not help here: with 2·10⁶ descents per slice it still gave a quarter of the true size for k = 3. The tail is too heavy.

**A driver for long runs.** `kpair.c` gets two more options.
- `budget=SECONDS` stops the search and prints the boxes still on the stack, with 17 significant digits. `box=...` restarts from one of them. The boxes explored and the boxes printed partition the starting box exactly. Checked: a slice stopped after 0.5 s and continued from its 19 boxes gives 1,922,481 boxes, the same as one run.
- `local/kpair_runner.py` runs the jobs in parallel and keeps an append-only log, so a run can be paused and resumed, and verifies coverage at the end.
  - Checked by stopping a five-arc slice mid-run and resuming: the total is exactly 27,457,469 boxes, as in one run.
  - Its self-test compares exact box counts with reference runs. `local/LEEME.md` has the instructions, in Spanish.
- Since both builds give identical counts, the spot checks of a home run can compare exact numbers.

**What is still open.**
- Five arcs: the run is prepared but not done.
- An analytic understanding of the competitors A and B: are they isolated, or part of a family, and how close does that family come to v*?
- Conjecture K itself.
