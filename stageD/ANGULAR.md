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

**Computation Z [CERTIFICADO by exhaustive search].** Conjecture C holds in ℤ_p for every prime p ≤ 151.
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
A local search (`src/lsk.cpp`) for 211 ≤ p ≤ 1009 found nothing above 0.0701. This suggests a purely spectral target:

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
The worst sets have no single shape. At their best dilate, some are one block near p/2 (p = 307 to 701), others are one to four small pairs plus blocks above 0.2p (p = 113 to 211), and at p = 1009 three blocks.
Heuristically, the limit object for large p lives on tori, where there is no 5-torsion and so no pentagon. That would explain why ℤ_p stays well below 2/25.
