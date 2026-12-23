# Vega graphs of every index: finite problem and certificate

Statement: every graph homomorphic to a Vega graph, of any index i ≥ 2, has a sparse half (Theorem A in `DRAFT_PROOF.md`, proof in its Section 10).
This folder has the computer-checked part, Proposition 17.

| File | What it is |
|---|---|
| `verify_vega.py` | exact verifier: standard library, integers only, no code in common with the search. **The only program the proof relies on** |
| `certificate/` | the certificate: `top.jsonl.xz` and the files `part-*.jsonl.xz` |
| `semantic_test.py` | compares the inequalities (L1), (L2), (L4)–(L6), the relations (Q1)–(Q3) and the costs of the halves (T,P) and of the arcs with random weighted words, in exact rational numbers. A test, not part of the proof |
| `second_verifier_vega.py` | optional second verifier, written from the proof and this format description by a separate reviewer before reading `verify_vega.py`; it uses another method (evaluation at 351 points) |
| `src/` | search programs (floating point) and converters to exact integers. Not trusted |

```bash
python3 stageB/vega/verify_vega.py stageB/vega/certificate
```

```bash
python3 stageB/vega/verify_vega.py --selftest stageB/vega/certificate
```

```bash
python3 -I stageB/vega/second_verifier_vega.py stageB/vega/certificate
```

## Format

The 26 variables are, in this order:
- 0–7: weights of the outer vertices a b c u v w x y (A_0 A_1 A_2 U_0 U_1 U_2 x y in the proof);
- 8–13: weights of the inner blocks (k,j), at position 8 + 2k + j (type k = 0,1,2; part j = 0,1);
- 14–25: mean degrees. For P = (k,j), Q = (k+1,j) and i = 14 + 2(3j + k): variable i is z_{P→Q} and variable i+1 is z_{Q→P}.

A form is a list of 26 integers. A cell is the set where all its forms are ≥ 0. Files are xz-compressed, one JSON record per line.

`top.jsonl.xz`: the first record is `{"root": [forms]}`. The others are `{"p": path, "h": form}`, the splits of the first levels. A path is a string of 0 and 1; child 0 adds the form h, child 1 adds −h.

`part-PATH.jsonl.xz`: the subtree below PATH (the program checks that the name agrees with the content). Records:
- split: `{"p", "h"}`, as above;
- leaf: `{"p", "D", ...}` with the optional lists below. The forms of the cell are numbered: first the root forms, then the forms of the splits on the path, in order. A *proof* that a form l is ≥ 0 on the cell is `[d, [a, m], ...]` with integers d > 0, m ≥ 0 such that d·l − Σ m·(form a) has no negative coefficient.
  - `s`: block halves `[T, P, n, proof1, proof2]`. T is a bit mask of blocks (bit = position 0–13), P a block. The proofs are for s − 2w(T) and 2w(T ∪ {P}) − s. `[-1, -1, n]` is the half μ/2.
  - `o`: arc halves `[O, [B_1, ..., B_q], n, proof]`. The proof is for 2w(O) + 2Σw(B_a) − s.
  - `h`: quadratic relations `[i, n]`. i = 0, 1: Mantel in part i. i = 2 + 2(3j + k) + ε: the equality w_P z_{P→Q} − w_Q z_{Q→P} for P = (k,j), Q = (k+1,j), with sign + (ε = 0) or − (ε = 1). i = 14..19: relation (Q3) for part j and type k, i = 14 + 3j + k.
  - `c`: products `[a, b, n]` of two forms of the cell.
  - `d`: products `[l, proof, a, n]` of a form l, with a proof that it is ≥ 0 on the cell, and the form a.
  - `q`: squares `[n, l]` written as `[n, l_0, ..., l_25]`.

  All n are integers ≥ 0. With N = the sum of the n in `s` and `o`, the program checks 4N = D, and that
  D·s² − Σ n·(200 × candidate) − 50·Σ n·(relations, products, squares) has no negative coefficient. Divided by 200N, this is the condition on R(ω) in (W2).

The programs check in addition that the blocks B_1, …, B_q are different and not in O, that P is not in T, and that every number in a file is an integer.

## How the certificate was found

1. `src/modellift.py > lift2.txt` writes the model; `src/start_cells.txt` has the 277 starting cells.
2. `src/vegasearch.cpp` closed 257 of them. It uses edge weights instead of mean degrees, so `src/exactify_vega.py` (exact integers) and `src/translate.py` (change of variables) convert its output.
3. `src/vegalift.cpp`, which works with the mean degrees, closed the other 20; `src/exactify_lift.py` converts them. When the optimum of a cell is exactly 1/50, `src/hi3.py` (HiGHS) finds the last basis.
   `src/face.py` and `src/multi.py` recognise the weighted pentagons that a cell touches; they give the squares that must vanish there. `src/exactify_lift.py` is the last version of the converter; most parts were converted by earlier versions of the same program (in the git history).
   The scripts in `src/tools/` joined the pieces of the long searches. They assume the working folders of that session and are kept as a record
4. `src/mktop_lift.py` writes `top.jsonl.xz`.

Why two engines: near the balanced pentagon the first formulation loses second-order terms (Cementerio in `RESEARCH.md`).
