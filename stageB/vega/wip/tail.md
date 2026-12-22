## 11. What was known and what we did not find elsewhere

An independent audit (round 1, `audit/ronda-1/INFORME.md`) showed that an earlier version of this section claimed too much. The answer is in `RESPUESTA_AUDITORIA.md`.

### For Theorem A

Known before:
- The statement for blow-ups of Vega graphs of every index **with minimum degree greater than n/3**: Y.-M. Lin (Zenodo 23664492, 26 October 2026), and Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.2, December 2026), who ask for the statement without the degree condition in Section 6.
- The case i = 2 with arbitrary weights: step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1` of Left to Solve, proved in Lean by @DonnieFi with @tharunekam, 12 December 2026.
- The statement for every graph homomorphic to an Andrásfai graph (Bedenknecht, Mota, Reiher, Schacht, arXiv:1609.05712, Theorem 1.2). Averaging over intervals of a cyclic order is a method of that paper (its Section 3) for blow-ups of Andrásfai graphs.
- Lemma 4 (Razborov), and the use of weights and homomorphisms (Norin and Yepremyan, arXiv:1311.5818).

Not found elsewhere on 22 December 2026 ("we found nothing" does not mean "it does not exist"):
- Theorem A for i ≥ 3. The page of the corresponding step in Left to Solve (`Erdos128.erdos_128.R2.H2.R2.H2.R1.H2`, all i ≥ 3) said "open step" that day. We searched arXiv, Zenodo, Hexagon, Left to Solve and the web.
- Lemma 9 in this form, and the reduction to the 26 numbers.

Sources that we could **not** open and that could contain more: the GitHub repositories `buildinsilencedev/erdos-128` (a search engine describes it as covering all Vega graphs with weighted minimum degree at least 1/3) and
`lean4human/L4H-20261212-210252-2F70-VegaHomomorphicSparseHalves` (a search engine describes it as a statement of the open question of Section 6 of arXiv:2612.17292, without a proof), the thesis of C. Bispo (USP) and the LAWCG 2024 abstract of Bispo, Mendonça, Mota and Parente. The authors of the last two ask the question as open in December 2026.

### For Theorem 1

Known before:
- **Theorem 1(b), the Clebsch graph with arbitrary weights:** I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph*, 17 December 2026 (https://hexagonmath.org/2612.03191; certificate in Zenodo 25311955), Theorem 1.1 and Corollary 1.2. That paper also describes the cases of equality. Our Corollary 3 follows from it in one line.
- **Corollary 2, Vega graphs of index 2 with arbitrary weights:** step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1` of Left to Solve (https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H1), proved in Lean by @DonnieFi with @tharunekam, 12 December 2026. `stageB/prior_coverage.py` checks that the graph in that step is isomorphic to Υ₂.
- Graphs with at most 11 vertices: M. Núñez Gallego-Albertos states the result in the repository `Jotanune/erdos-128-formalization` and describes a certificate for one core with 12 vertices (`k12_304913dd` here). The account `faddat` announced all graphs with at most 12 vertices on 10 December 2026, without code; we know this only through the auditor.
- The conjecture for every graph homomorphic to an Andrásfai graph Γ_d (Bedenknecht, Mota, Reiher, Schacht, arXiv:1609.05712, Theorem 1.2). In the table: C₅ = Γ₂, Γ₃ and Γ₄. Norin and Yepremyan (arXiv:1311.5818) had proved it for graphs homomorphic to Γ₅ with minimum degree ≥ 5n/14, and already used weights and homomorphisms in this problem.
- Lemma 4: Razborov (arXiv:2104.09406, Theorem 3.6 and Corollary 3.7). Our text is a rewriting for real weights.
- All blow-ups of the Petersen graph, because every weight on it has an independent set of weight ≥ 2/5. This follows from Razborov's corollary; Italiano wrote it explicitly in a submission to erdosproblemaday.com (21 December 2026), with a weighted form of Lemma 4.
- Minimum degree > n/3, hence blow-ups of Vega graphs of every index under that condition: Y.-M. Lin (Zenodo 23664492, 26 October 2026), and later Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.2).
- The reduction to weighted problems and the enumeration of maximal triangle-free graphs by adding a vertex are standard ideas.

Not found elsewhere:
- Of the 41 cores in the table, **26** (4 with 12 vertices and 22 with 13) are not homomorphic to an Andrásfai graph, the Petersen graph, the Clebsch graph or Υ₂, and are not the core of the previous list. `stageB/prior_coverage.py` computes this. It also gives, for each of the 26, exact weights for which no independent set reaches 2/5 of the total, so Lemma 4 alone does not cover them. If the announcement of `faddat` is correct, 22 remain.
- The certificates of this repository. For the known cases they are independent proofs of known statements.

Sources we could not open: the thesis of C. Bispo (USP), the LAWCG 2024 proceedings, and three GitHub repositories listed in `RESPUESTA_AUDITORIA.md`.

## 12. Limitations

- Theorem A and Theorem 1 are special cases. A triangle-free graph need not be homomorphic to a Vega graph or to a triangle-free graph with at most 13 vertices: graphs homomorphic to a Vega graph have chromatic number at most 4, and the chromatic number of a triangle-free graph can be arbitrarily large.
- Propositions 7 and 17 depend on the correctness of two short Python programs, of the Python interpreter and of the hardware. There is no Lean formalisation.
- The certificates are large and cannot be checked by hand. A reader can check the verifiers (about 200 and 300 lines) and the format descriptions instead.
- The certificates give no insight into why the inequality holds, and we do not describe the cases of equality.
- There is no claim about the 91 cores with 14 vertices.
- Theorem A has not been checked by a specialist.
