## 10. What was known and what we did not find elsewhere

An independent audit (round 1, `audit/ronda-1/INFORME.md`) showed that an earlier version of this section claimed too much. The answer is in `RESPUESTA_AUDITORIA.md`.

Known before:
- **Theorem 1(b), the Clebsch graph with arbitrary weights:** I. Reznikov, *Sparse Halves of Graphs Homomorphic to the Clebsch Graph*, 17 December 2026 (https://hexagonmath.org/2612.03191; certificate in Zenodo 25311955), Theorem 1.1 and Corollary 1.2. That paper also describes the cases of equality. Our Corollary 3 follows from it in one line.
- **Corollary 2, Vega graphs of index 2 with arbitrary weights:** step `Erdos128.erdos_128.R2.H2.R2.H2.R1.H1` of Left to Solve (https://lefttosolve.com/p/Erdos128.erdos_128.R2.H2.R2.H2.R1.H1), proved in Lean by @DonnieFi with @tharunekam, 12 December 2026. `stageB/prior_coverage.py` checks that the graph in that step is isomorphic to Υ₂.
- Graphs with at most 11 vertices: M. Núñez Gallego-Albertos states the result in the repository `Jotanune/erdos-128-formalization` and describes a certificate for one core with 12 vertices (`k12_304913dd` here). The account `faddat` announced all graphs with at most 12 vertices on 10 December 2026, without code; we know this only through the auditor.
- The conjecture for every graph homomorphic to an Andrásfai graph Γ_d (Bedenknecht, Mota, Reiher, Schacht, arXiv:1609.05712, Theorem 1.2). In the table: C₅ = Γ₂, Γ₃ and Γ₄. Norin and Yepremyan (arXiv:1311.5818) had proved it for graphs homomorphic to Γ₅ with minimum degree ≥ 5n/14, and already used weights and homomorphisms in this problem.
- Lemma 4: Razborov (arXiv:2104.09406, Theorem 3.6 and Corollary 3.7). Our text is a rewriting for real weights.
- All blow-ups of the Petersen graph, because every weight on it has an independent set of weight ≥ 2/5. This follows from Razborov's corollary; Italiano wrote it explicitly in a submission to erdosproblemaday.com (21 December 2026), with a weighted form of Lemma 4.
- Minimum degree > n/3, hence blow-ups of Vega graphs of every index under that condition: Y.-M. Lin (Zenodo 23664492, 26 October 2026), and later Bispo, Mendonça and Mota (arXiv:2612.17292, Theorem 1.2).
- The reduction to weighted problems and the enumeration of maximal triangle-free graphs by adding a vertex are standard ideas.

Not found elsewhere ("we found nothing" does not mean "it does not exist"):
- Of the 41 cores in the table, **26** (4 with 12 vertices and 22 with 13) are not homomorphic to an Andrásfai graph, the Petersen graph, the Clebsch graph or Υ₂, and are not the core of the previous list. `stageB/prior_coverage.py` computes this. It also gives, for each of the 26, exact weights for which no independent set reaches 2/5 of the total, so Lemma 4 alone does not cover them. If the announcement of `faddat` is correct, 22 remain.
- The certificates of this repository. For the known cases they are independent proofs of known statements.

Sources we could not open: the thesis of C. Bispo (USP), the LAWCG 2024 proceedings, and three GitHub repositories listed in `RESPUESTA_AUDITORIA.md`.

## 11. Limitations

- Theorem 1 is a special case. A triangle-free graph need not be homomorphic to a triangle-free graph with at most 13 vertices (for example, because its chromatic number can be arbitrarily large).
- Proposition 7 depends on the correctness of a short Python program, of the Python interpreter and of the hardware. There is no Lean formalisation.
- The certificates are large and cannot be checked by hand. A reader can check the verifier (about 200 lines) and the format description instead.
- The certificates give no uniform argument, and there is no claim about the 91 cores with 14 vertices. For Vega graphs of index i ≥ 3 we have no proof.
