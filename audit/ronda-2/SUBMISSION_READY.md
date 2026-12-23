# Submission fields for erdosproblemaday.com/submit

Not sent. It is sent only by the repository owner, or with the owner's explicit confirmation.
`[DANO: completar]` marks what only the owner can fill in. AI model names and versions are left as `[MODEL …]` here and are given to the owner separately.
**Before sending:** the three minor attribution findings (R2-01, R2-02, R2-03 in `INFORME.md`) should be corrected in the draft, and `401dabf…` below replaced by the corrected commit.

## Erdős problem number

128

## What is this?

A verified partial result (a case, a bound, an exact value)

## Links (one per line)

```
https://github.com/DanoTom/erdosexploration2/tree/401dabf135dc80ef5aef05ae8e3f240a74e2f2ff
https://github.com/DanoTom/erdosexploration2/blob/401dabf135dc80ef5aef05ae8e3f240a74e2f2ff/DRAFT_PROOF.md
https://github.com/DanoTom/erdosexploration2/blob/7c09001bd68087a6d3059492a61266265eedc112/audit/ronda-2/INFORME.md
```

## The write-up

```
# Sparse halves in graphs homomorphic to Vega graphs of every index

**Label: PARTIAL.** This does not solve #128 and does not improve the constant for general triangle-free graphs. The proof is computer-assisted (exact integer certificate). No human mathematician has reviewed it and there is no Lean formalisation.

## Statement

A *sparse half* of a graph on n vertices is a set of ⌊n/2⌋ vertices spanning at most n²/50 edges. Problem #128 asks, equivalently, whether every triangle-free graph has one.

**Theorem A.** Let Υ be a Vega graph of any index i ≥ 2, that is, one of Υ_i, Υ_i − y, Υ_i − r_0, Υ_i − {y, r_0} in the notation of Bispo, Mendonça and Mota (arXiv:2612.17292, Section 2). Every graph homomorphic to Υ has a sparse half.

There is no condition on degrees, on the independence number, on n, or on the sizes of the classes. This answers yes to the question in Section 6 of that paper: "does every graph homomorphic to a Vega graph contain a sparse half?"

**Corollary B (conditional).** Given Theorem 1.2 of Łuczak, Polcyn and Reiher (arXiv:2406.10745), whose proof we did not check, every graph homomorphic to a nonempty triangle-free graph with their property D₄ has a sparse half.

## What was already known (not ours)

- Index 2, with arbitrary weights: proved in Lean on Left to Solve by @DonnieFi with @tharunekam, 12 December 2026 (step Erdos128.erdos_128.R2.H2.R2.H2.R1.H1).
- Every index, with minimum degree greater than n/3: Y.-M. Lin (Zenodo 23664492, October 2026); Bispo, Mendonça and Mota (arXiv:2612.17292, December 2026). For the full graphs Υ_i with weighted degrees at least n/3: the repository buildinsilencedev/erdos-128 (November 2026).
- Every index d ≥ 2, when the independence number is at most (k−1)n/(3k−4), k = 9d − 6 − µ − ν: stated by Bispo, Mendonça and Mota in slides of a talk by C. Bispo (IME-USP, 4 November 2025).
- Bispo, Mendonça, Mota and Parente (LAWCG 2024, p. 42) announced, without proof or degree condition, the case of "any graph H_x = H − x obtained from any Vega graph H by removing some vertex x". We read this as the vertex called x. If any vertex were allowed, it would imply Theorem A; the same authors ask the general question as open in December 2026.
- All graphs homomorphic to Andrásfai graphs: Bedenknecht, Mota, Reiher and Schacht (arXiv:1609.05712). The case of an independent set of size at least 2n/5: Razborov (arXiv:2104.09406), which we use, rewritten for weights.

**Not read:** C. Bispo's master's thesis (USP, 2024); the server was unreachable. From the later slides and paper by the same author we infer that it does not contain Theorem A. Corrections are welcome.

## What we believe is new

Theorem A for index i ≥ 3 with no extra condition, and its proof. We searched arXiv, Zenodo, Hexagon, Left to Solve, Palomar, GitHub and the web on 23 December 2026 and found no earlier proof. That is not a guarantee.

The repository also contains a secondary result (Theorem 1): the same statement for graphs homomorphic to a triangle-free graph with at most 13 vertices, or to the Clebsch graph. Much of it was known (Clebsch: I. Reznikov, hexagon:2612.03191). We found no earlier proof for 26 of the 41 cores.

## How the proof works

1. Pass to weights: it is enough to find, for all weights w of total s on the Vega graph, a fractional half of cost at most s²/50.
2. The inner vertices of a Vega graph form a word over Z/3, where an earlier letter p and a later letter q are adjacent iff t_q = t_p + 1. We prove the statement for all finite words, so the index disappears.
3. Cut the word at half its weight. This gives 14 blocks (8 outer vertices and 6 inner blocks) and 26 numbers: 14 weights and 12 mean degrees. They satisfy explicit linear and quadratic inequalities once every independent set has weight less than 2s/5 (otherwise Razborov's theorem applies).
4. Candidate halves are unions of blocks plus a fraction of one block, or an arc of a circular order of blocks (averaging lemma, Lemma 9). Their costs are bounded by quadratic forms in the 26 numbers.
5. A finite certificate (277 parts, 9012 leaves) proves in exact integer arithmetic that some candidate always costs at most s²/50. The constant is attained by the balanced blow-up of the pentagon, so there is no room for rounding.

## How to check it

Python 3 standard library only. The clone is about 260 MB.

    git clone https://github.com/DanoTom/erdosexploration2
    cd erdosexploration2
    git checkout 401dabf135dc80ef5aef05ae8e3f240a74e2f2ff
    python3 stageB/vega/verify_vega.py stageB/vega/certificate    # Theorem A, about 20 s on 4 cores
    bash verify.sh                                                # everything, about 2 minutes

The first command must print "ACCEPT: 277 parts, 9012 leaves, 123 root forms". The last line of the second must be "EVERYTHING VERIFIED".

What to read: Section 10 of DRAFT_PROOF.md (Lemmas 8 to 16, by hand) and stageB/vega/verify_vega.py (about 300 lines). The search programs do not need to be trusted.

## What checking was done

A separate AI session acted as referee. Its first report rejected an earlier version because of wrong novelty claims, which were corrected. In the second report it re-derived every lemma, wrote its own certificate checker before reading ours (it accepts the certificate), compared the two checkers on 2,100 random alterations with no disagreement, tested the statement end to end on random weighted words, and searched directly for counterexamples for indices 2, 3 and 4 without finding any. The author session and the referee session used the same family of AI models, so they may share blind spots. A check by a person or by a different model family would be valuable.
```

## Which AI did what (model and version), and what you checked yourself (at most 380 characters)

```
[MODEL A] (Claude Code) found the proof and certificate and wrote the text. A separate session of [MODEL B] refereed it: re-derived the lemmas, wrote its own exact checker, searched for prior work. I directed the project and passed reports between sessions. I did not verify the mathematics. [DANO: completar]
```

## Your name (optional)

`[DANO: completar]`

## Email (required, not published)

`[DANO: completar]`

## Consent to publish

`[DANO: completar]` — owner's decision. Unchecked means that the verdict arrives only by email.

## Bibliography

- C. Bispo, W. Mendonça, G. O. Mota, *Sparse halves above one third*, arXiv:2612.17292 (2026).
- Y.-M. Lin, *Sparse halves in triangle-free graphs of minimum degree greater than one third*, Zenodo 23664492 (2026).
- C. Bispo, W. Mendonça, G. O. Mota, R. F. Parente, *Erdős sparse halves conjecture for blow-ups of Vega graphs*, LAWCG 2024, p. 42.
- C. Bispo, *Um passo em direção à Conjectura das Metades Esparsas para grafos com grau mínimo grande*, slides, IME-USP, 4 November 2025.
- C. Bispo, *Metades esparsas em grafos livres de triângulos*, master's thesis, USP (2024). Not read.
- `buildinsilencedev/erdos-128`, folder `vega-intact-ordinary`, GitHub (November 2026).
- Left to Solve, step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1`, @DonnieFi with @tharunekam (12 December 2026).
- W. Bedenknecht, G. O. Mota, C. Reiher, M. Schacht, *On the local density problem for graphs of given odd-girth*, arXiv:1609.05712.
- A. A. Razborov, *More about sparse halves in triangle-free graphs*, arXiv:2104.09406.
- T. Łuczak, J. Polcyn, C. Reiher, *Strong Brandt–Thomassé theorems*, arXiv:2406.10745; *Andrásfai and Vega graphs in Ramsey–Turán theory*, arXiv:2002.01498.
- I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph*, hexagon:2612.03191 (2026).
