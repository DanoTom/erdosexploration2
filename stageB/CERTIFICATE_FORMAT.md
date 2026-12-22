# Certificate format (cell certificates for β(F,w) ≤ 1/50)

One compressed file (.xz or .gz) per core graph F (triangle-free, vertices 0..k−1). Each line is one JSON object.
All numbers are integers. `s` denotes w_0+…+w_{k−1}; a *form* is an integer vector g, read as the linear form g·w.

1. **Header** `{"core": graph6, "root": [g_0, g_1, …]}`. The root cell is the cone {w : g·w ≥ 0 for every root form g}.
   The first k root forms are the coordinates. Each other root form is one of
   * `2s − 5w(I)` with I an independent set of F (entries 2 and −3): the condition w(I) ≤ (2/5)s;
   * `w_a − w_b` with b in the orbit of a (symmetry reduction, Lemma 6 of `DRAFT_PROOF.md`). If the
     representatives are a_1, a_2, … in order of appearance, the orbit of a_i is taken under the automorphisms
     of F that fix a_1, …, a_{i−1}.
2. **Split** `{"p": path, "h": h}`. The cell with this path is cut by the hyperplane h·w = 0. Child `path+"0"` adds
   the form h, child `path+"1"` adds −h. The root has path `""`.
3. **Leaf** `{"p": path, "D": D, "s": […], "c": […], "q": […]}`. Let g_0,…,g_{m−1} be the forms of the cell
   (root forms first, then one form per split along the path, in order).
   * `s`: strategies `[T, p, n, A, B]`. T is a bitmask and p ∉ T a vertex. The half is f = w on T,
     f_p = s/2 − w(T), f = 0 elsewhere. Its weight in the average is 4n/D, and the weights add up to 1.
     `A = [d, [a, m], …]` proves s − 2w(T) ≥ 0 on the cell: d(s − 2w(T)) − Σ m g_a has only nonnegative coefficients.
     `B` proves 2w(T ∪ {p}) − s ≥ 0 in the same way. T = −1 means the half f = w/2, which needs no proof.
   * `c`: products `[a, b, n]`, meaning (n/D)·(g_a·w)(g_b·w), n ≥ 0.
   * `q`: squares `[n, l_0, …, l_{k−1}]`, meaning (n/D)·(l·w)², n ≥ 0.
   * **Condition checked:** the quadratic form
     s²/50 − Σ (4n/D) Q_{T,p}(w) − Σ (n/D)(g_a·w)(g_b·w) − Σ (n/D)(l·w)²
     has only nonnegative coefficients, where Q_{T,p}(w) = Σ_{uv∈E(F)} f_u f_v.

On the cell every product, every square and every remaining coefficient times a monomial is nonnegative. So the weighted
average of the costs Q_{T,p}(w) is at most s²/50, and at least one of the listed halves costs at most s²/50.

`verify_cells.py` checks all of this with Python integers and the standard library only. `src/cellsearch.cpp` (floating
point) and `src/exactify.py` (rational reconstruction) only *produce* certificates and are not trusted.
