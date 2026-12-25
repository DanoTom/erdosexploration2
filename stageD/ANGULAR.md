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
