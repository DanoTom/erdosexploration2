# Vega graphs of every index: finite problem and certificate (work in progress)

Goal: every graph homomorphic to a Vega graph, of any index, has a sparse half (question in Section 6 of arXiv:2612.17292).
**Not finished: until `verify_vega.py` accepts a complete certificate, nothing here is proved.** The idea is in `RESEARCH.md`, section 9.

- `verify_vega.py`: exact verifier (standard library). It does not share code with the search.
- `src/model.py`, `src/vegasearch.cpp`: search (floating point). `src/exactify_vega.py`, `src/mktop.py`: conversion to exact integers. Not trusted.
- `src/explore/`: numerical experiments that led to the finite problem.
