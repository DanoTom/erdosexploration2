# erdosexploration2 — Erdős Problem #128 (sparse halves in triangle-free graphs)

This repository is a research log for an attempt at an open Erdős problem. It is
organised so that every claim can be checked without trusting the author: code
that runs, exact certificates, and step-by-step written proofs. Every claim carries
one of the labels [DEMOSTRADO] (proved), [CERTIFICADO] (exhaustive or certificate-checked
computation), [CONDICIONAL] (conditional), [NUMÉRICO] (numerical evidence only) or [CONJETURA] (conjecture).
The working notes (`PROBLEM.md`, `RESEARCH.md`) are in Spanish.

**Status (2026-12-23):** partial result. The open problem itself is **not** solved. The first audit found no mathematical error and **rejected the novelty claims**; they were
corrected. Theorem A below was proved after that. The second audit (commit `401dabf`) found no error in it and approved it **for human review**, with three minor corrections of credits, which are made. Its report is `audit/ronda-2/INFORME.md`
in the branch `claude/cool-knuth-5bzd8l`. Both audits were done by a separate AI session. **No mathematician has reviewed the proof.**

**Update (2026-12-24):** [erdosproblemaday.com](https://erdosproblemaday.com/submission/0e5xnb) gave Theorem A the verdict VERIFIED as a partial result. Its reviewer (an AI) ran the certificate check but did not referee Lemmas 8 to 16. A later, separate Lean proof of the same statement by [Juan Rusakiewicz](https://erdosproblemaday.com/submission/chhe6p) confirms the theorem. This repository itself has no Lean proof.

> **Theorem A.** Every graph homomorphic to a Vega graph, of any index, has a sparse half: ⌊n/2⌋ vertices spanning at most n²/50 edges.

This answers yes to the question asked at the end of Bispo–Mendonça–Mota, arXiv:2612.17292. The case of index 2 was known (Left to Solve, 12 December 2026), and so was every
index under extra conditions: minimum degree greater than n/3 (Lin; Bispo, Mendonça and Mota), weighted degrees at least n/3 (`buildinsilencedev/erdos-128`), or a small independence number (Bispo, Mendonça and Mota, slides of a talk, November 2025).
Bispo, Mendonça, Mota and Parente announced in 2024, in an abstract without a proof, a case with no such condition: Vega graphs with one vertex removed. Depending on how the abstract is read, it covers part or all of Theorem A.
We found no earlier proof for index 3 or more without extra conditions. We could not open the thesis of C. Bispo (USP, 2024); according to J. Rusakiewicz it states a theorem for index at least 29, with a proof that seems to cover only part of the case. Details in section 11 of the draft.

> **Theorem 1.** Let F be a triangle-free graph with at most 13 vertices, or the Clebsch graph (16 vertices). Every graph homomorphic to F has a sparse half.

**Much of Theorem 1 was already known.** The Clebsch graph is due to Reznikov (17 December 2026). Of the 41 core graphs with at most 13 vertices, we found no earlier proof for 26. See section 11 of the draft and
`stageB/prior_coverage.py`.

The statements, their relation to the problem, the proofs and the table of claims are in [`DRAFT_PROOF.md`](DRAFT_PROOF.md). Both proofs are computer-assisted.

## Verify everything

One command, from a clean clone. It needs `python3` (3.8 or later) and no packages:

```bash
bash verify.sh
```

It checks the polynomial identities of Lemma 4, tests the verifier on a genuine certificate, eleven tampered copies and a forged file, enumerates all
cores with up to 13 vertices from scratch, and verifies one exact certificate for each of them and for the Clebsch graph. Then it tests the verifier for Theorem A on altered copies, verifies the certificate of Theorem A
(9012 leaves), and compares its formulas with random weighted words. The last
line must be `EVERYTHING VERIFIED`. It takes about 2 minutes on 4 idle cores. The clone downloads about 260 MB.

## The problem

Erdős Problem #128 (US$250): every triangle-free graph on n vertices has
⌊n/2⌋ vertices spanning at most n²/50 edges. This is the contrapositive of the
statement in [Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/blob/e67fd72ee1f47cc0f1056536be90f642ba124d55/FormalConjectures/ErdosProblems/128.lean).
The constant is sharp (balanced blow-ups of C5 and of the Petersen graph). The
question answered by Theorem A is the one posed at the end of Bispo–Mendonça–Mota,
arXiv:2612.17292: does every graph homomorphic to a Vega graph contain a sparse half?
See `PROBLEM.md` for the exact statements, the state of the art, the collision search and the goals.

## Layout

| Path | Content |
|---|---|
| `PROBLEM.md` | Problem, Lean statement and commit, readings, literature, collision table, candidate comparison, goals |
| `RESEARCH.md` | Status block, base lemmas, strategies, results table, failed attempts, next steps (Spanish) |
| `selection/filter.py` | Stage A1 filter of the community database (533 problems on 2026-12-22) |
| `selection/scan_activity.py`, `selection/activity_snapshot_2026-12-22.tsv` | Activity snapshot of the 533 problems (forum claims, tracker submissions, LLM-attempt tracker) |
| `DRAFT_PROOF.md` | The results, their complete proofs, table of claims, limitations |
| `verify.sh` | Single command that re-checks everything the proof relies on |
| `stageB/verify_cells.py`, `verify_all.py`, `enumerate_cores.py`, `named_graphs.py`, `check_razborov_algebra.py` | Independent checkers (standard library, exact arithmetic) |
| `stageB/prior_coverage.py` | Which cores were already covered by published results |
| `stageB/vega/` | Theorem A: exact verifier, certificate, format description, search programs |
| `stageB/second_verifier.py` | Optional second verifier, written from scratch by a separate reviewer (needs `networkx`) |
| `stageB/third_verifier.cpp` | Optional third verifier in C++, written by the referee of the second review; checks all files in about half a minute on 4 cores |
| `stageB/checkpoints/vega3/` | Unfinished direct attack on the Vega graph of index 3, superseded by Theorem A. It proves nothing and no claim uses it |
| `stageB/forged/` | A false certificate that must be rejected |
| `stageB/certificates/`, `stageB/CERTIFICATE_FORMAT.md` | One exact certificate per core, and the file format |
| `stageB/src/`, `stageB/count_mtf.py`, `stageB/results/` | Untrusted search programs, an extra cross-check of the core lists, logs |
| `stageC/` | Stage C (Spanish): flag-algebra attack on the general constant; numerical only, no new bound |
| `stageD/` | Stage D: window halves in abelian Cayley graphs (`ANGULAR.md`, proved) and the open Conjecture C, with exact evidence (Spanish README) |
| `pilot/` | Pilot reproducing known results: exhaustive check n ≤ 13 and exact weighted values |

## Reproduce Stage A

Stage A1 filter (needs Python 3 with PyYAML):

```bash
curl -sSL -o problems.yaml https://raw.githubusercontent.com/teorth/erdosproblems/main/data/problems.yaml
python3 selection/filter.py problems.yaml > filter_output.txt   # line 3 gives the count
```

On 2026-12-22 the filter kept 533 problems: 491 open, 26 falsifiable, 9 verifiable, 7 decidable. The file had
SHA-256 `cec86c5b…1a74` (teorth/erdosproblems commit `427829f`). The live file may change.

Pilot (needs bash, curl, gcc, make, python3 with numpy; about 30 s):

```bash
bash pilot/run_pilot.sh            # add --with-n13 for n = 13 (about 35 s on 4 cores)
```

It downloads nauty 2.8.9 (SHA-256 checked), builds `geng`, and checks:
1. the counts of triangle-free graphs against OEIS A006785;
2. that the C checker rejects K10 and accepts the C5 blow-up;
3. exhaustively, that every triangle-free graph on n ≤ 12 (or 13) vertices has a sparse half.
   This result is known; it tests the code;
4. the same for n ≤ 10, with an independent Python checker that shares no code with the C checker;
5. the exact weighted values β(C5) = β(Petersen) = 1/50 and β(Clebsch) = 1/64 at uniform
   weights, and a brute-force cross-check of the pipage formula on integer blow-ups.

Expected outputs are in `pilot/results/`.

## Rules followed here

- No claim leaves this repository (no submission to external trackers) without the owner's explicit confirmation.
- `audit/` is reserved for an independent auditing session; this session never writes there.
