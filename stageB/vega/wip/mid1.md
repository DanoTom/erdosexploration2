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

