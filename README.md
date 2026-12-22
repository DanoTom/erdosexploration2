# erdosexploration2 — Erdős Problem #128 (sparse halves in triangle-free graphs)

This repository is a research log for an attempt at an open Erdős problem. It is
organised so that every claim can be checked without trusting the author: code
that runs, exact certificates, and step-by-step written proofs. Every claim carries
one of the labels [DEMOSTRADO] (proved), [CERTIFICADO] (exhaustive or certificate-checked
computation), [CONDICIONAL] (conditional), [NUMÉRICO] (numerical evidence only) or [CONJETURA] (conjecture).
The working notes (`PROBLEM.md`, `RESEARCH.md`) are in Spanish.

**Status (2026-12-22):** Stage A (problem selection) is complete. Stage B (research)
has not started. No result on the open problem is claimed yet.

## The problem

Erdős Problem #128 (US$250): every triangle-free graph on n vertices has
⌊n/2⌋ vertices spanning at most n²/50 edges. This is the contrapositive of the
statement in [Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/blob/e67fd72ee1f47cc0f1056536be90f642ba124d55/FormalConjectures/ErdosProblems/128.lean).
The constant is sharp (balanced blow-ups of C5 and of the Petersen graph). The
working target is the question posed at the end of Bispo–Mendonça–Mota,
arXiv:2612.17292: does every graph homomorphic to a Vega graph contain a sparse half?
See `PROBLEM.md` for the exact statements, the state of the art, the collision search and the goals.

## Layout

| Path | Content |
|---|---|
| `PROBLEM.md` | Problem, Lean statement and commit, readings, literature, collision table, candidate comparison, goals |
| `RESEARCH.md` | Status block, base lemmas P1–P3 with proofs, strategies, planned experiments, failed attempts |
| `selection/filter.py` | Stage A1 filter of the community database (533 problems on 2026-12-22) |
| `selection/scan_activity.py`, `selection/activity_snapshot_2026-12-22.tsv` | Activity snapshot of the 533 problems (forum claims, tracker submissions, LLM-attempt tracker) |
| `pilot/` | Pilot reproducing known results: exhaustive check n ≤ 13 and exact weighted values |

## Reproduce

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
